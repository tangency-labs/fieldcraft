//! Format versions and the migration chain of `.fieldcraft` files.
//!
//! The manifest's `format` is `fieldcraft/<N>`, N an integer that grows by one with every change
//! to what a file holds or how ([`FORMAT_VERSION`] is the one this version writes). Parts with an
//! encoding of their own also carry its version: `mesh.bin` starts with `MCMESH03`.
//!
//! A file of any format up to [`FORMAT_VERSION`] is read: its parts are parsed (the JSON parts to
//! [`Value`], `mesh.bin` kept as bytes), then [`migrate`] applies the steps `N → N+1`, one after
//! the other, up to the current format, and only then are the parts deserialised into the
//! model's types, with every check a current file gets. A file of a later format is refused
//! before anything is deserialised ([`version`]), so the user is told to update FieldCraft rather
//! than about a field this version does not know.
//!
//! **Rules for steps.**
//! - A step is a pure function of the parts: no clock, no file system, no settings. The same
//!   file always migrates to the same model.
//! - Each step takes format N exactly as it was released to format N+1 and sets the manifest's
//!   `format` to N+1. It has its own tests.
//! - **A step is never edited once released** (a FieldCraft release has written format N+1).
//!   Files that went through it are already out there, and later steps were written against its
//!   output. A mistake is fixed by a new step and a new format number.
//! - Steps change the parts' content, never the package (the ZIP, the parts' names, the
//!   manifest's `parts` sizes and hashes): those are checked against the bytes on disk before
//!   any step runs.

use serde_json::Value;

use crate::{Error, FORMAT_VERSION, Result, invalid};

mod v2_to_v3;

pub use v2_to_v3::{format_2_defaults, format_2_typed_bodies};

/// The format tag's prefix (`fieldcraft/<N>`).
const TAG_PREFIX: &str = "fieldcraft/";

/// Longest generator name quoted in a message.
const MAX_GENERATOR_LEN: usize = 64;

/// A file's parts as read, before they are deserialised: what migration steps work on.
#[derive(Debug, Clone, PartialEq)]
pub struct Parts {
    /// `fieldcraft.json`.
    pub manifest: Value,
    /// `model.json`: the definition.
    pub model: Value,
    /// `mesh.bin`, whose own magic says its encoding's version.
    pub mesh: Vec<u8>,
    /// `journal.json`.
    pub journal: Value,
    /// What the steps tell the user about the file (a change in what it means, not only in how
    /// it is written); none for most files.
    pub notes: Vec<String>,
}

/// One step: format N to N+1.
type Step = fn(&mut Parts) -> Result<()>;

/// `STEPS[i]` takes format `i + 1` to `i + 2`.
const STEPS: [Step; FORMAT_VERSION as usize - 1] = [v1_to_v2, v2_to_v3::v2_to_v3, v3_to_v4, v4_to_v5, v5_to_v6, v6_to_v7, v7_to_v8];

/// The format version a manifest declares, checked before anything else in it is read: a later
/// format than this version reads is [`Error::Version`] (naming the program that wrote it), a
/// missing or malformed tag [`Error::Invalid`].
pub fn version(manifest: &Value) -> Result<u32> {
    let not_ours = || invalid(format!("not a FieldCraft file: `fieldcraft.json` has no `{TAG_PREFIX}<N>` format tag"));
    let Some(tag) = manifest.get("format").and_then(Value::as_str) else { return not_ours() };
    let Some(number) = tag.strip_prefix(TAG_PREFIX) else { return not_ours() };
    if number.is_empty() || !number.bytes().all(|b| b.is_ascii_digit()) || number.starts_with('0') {
        return not_ours();
    }
    // Too many digits for a u32 is a later format still.
    match number.parse::<u32>() {
        Ok(n) if n <= FORMAT_VERSION => Ok(n),
        _ => Err(Error::Version(newer_message(manifest, number))),
    }
}

/// The message for a file of a later format: who made it, its format and what this version reads.
fn newer_message(manifest: &Value, number: &str) -> String {
    let number: String = number.chars().take(12).collect();
    let generator = manifest
        .get("generator")
        .and_then(Value::as_str)
        // Printable ASCII only: no control, bidirectional or other format characters reach the
        // message (a generator is `FieldCraft <version>`).
        .map(|g| g.chars().filter(|c| c.is_ascii_graphic() || *c == ' ').take(MAX_GENERATOR_LEN).collect::<String>())
        .filter(|g| !g.trim().is_empty());
    let made_by = match generator {
        Some(g) => format!("made by {g}"),
        None => "made by a later FieldCraft".to_string(),
    };
    format!(
        "this model was {made_by} (format {number}); FieldCraft {} reads formats up to {FORMAT_VERSION}. Update FieldCraft to open it.",
        env!("CARGO_PKG_VERSION")
    )
}

/// Bring `parts` from the format their manifest declares to the current one
/// ([`FORMAT_VERSION`]); returns the format they were in.
pub fn migrate(parts: &mut Parts) -> Result<u32> {
    let from = version(&parts.manifest)?;
    for (i, step) in STEPS.iter().enumerate().skip(from as usize - 1) {
        step(parts)?;
        let reached = i as u32 + 2;
        if parts.manifest.get("format").and_then(Value::as_str) != Some(tag(reached).as_str()) {
            return invalid(format!("the migration to format {reached} did not reach it"));
        }
    }
    Ok(from)
}

/// Run the one step that takes `parts`, of format `from`, to `from + 1` (for tests of a step on
/// real files; [`migrate`] runs the chain).
pub fn step(parts: &mut Parts, from: u32) -> Result<()> {
    let run = from.checked_sub(1).and_then(|i| STEPS.get(i as usize)).ok_or_else(|| Error::Version(format!("no step from format {from}")))?;
    run(parts)
}

/// The format tag of version `n`.
pub fn tag(n: u32) -> String {
    format!("{TAG_PREFIX}{n}")
}

fn set_format(parts: &mut Parts, n: u32) -> Result<()> {
    match parts.manifest.as_object_mut() {
        Some(m) => {
            m.insert("format".into(), Value::String(tag(n)));
            Ok(())
        }
        None => invalid("`fieldcraft.json` is not a JSON object"),
    }
}

/// Format 1 → 2 (FieldCraft 0.7). Format 2 brought format versioning and migration; the parts
/// hold the same content, so only the tag changes. Released: never edit.
fn v1_to_v2(parts: &mut Parts) -> Result<()> {
    set_format(parts, 2)
}

/// Format 3 → 4 (#1049). Format 4 adds an optional `unit` to an imported mesh's source (a mesh
/// file read in a unit of its own); a format 3 file has none, which means millimetres, so only
/// the tag changes. A later format is how FieldCraft 0.8 refuses a file that may carry one,
/// with its "update FieldCraft" message.
fn v3_to_v4(parts: &mut Parts) -> Result<()> {
    set_format(parts, 4)
}

/// Format 4 → 5. External result frames and their display parameters are optional, and so are the
/// frictionless and cylindrical boundary conditions (#980). A format 4 file has none of them, so
/// only the tag changes.
fn v4_to_v5(parts: &mut Parts) -> Result<()> {
    set_format(parts, 5)
}

/// Format 5 → 6. Adds optional assembly `instances` metadata to `model.json`; format 5 files
/// have none, so only the tag changes.
fn v5_to_v6(parts: &mut Parts) -> Result<()> {
    set_format(parts, 6)
}

/// Format 6 → 7. The results move from `results.bin` into the packed `results/` entries with the
/// manifest's aggregate. A format 6 file keeps its `results.bin` (read as it was written), so only
/// the tag changes here.
fn v6_to_v7(parts: &mut Parts) -> Result<()> {
    set_format(parts, 7)
}

/// Format 7 → 8 (#1033, #1536). Format 8 adds optional stress-life fatigue data to a material and
/// fatigue assessments to the model, and `mesh.bin` becomes `MCMESH03` with a table of beams that
/// have their own orientation, and the model may list instance patterns (#1542); a format 7 file has none of them, so its `MCMESH02` part gains a
/// zero count of oriented beams after its five counts and every other byte stays. FieldCraft
/// 0.11 wrote format 7 and refuses fields it does not know: a later format is how it refuses a
/// file that may carry them, with its "update FieldCraft" message.
fn v7_to_v8(parts: &mut Parts) -> Result<()> {
    const COUNTS_END: usize = 8 + 5 * 8;
    if parts.mesh.get(..8) != Some(crate::mesh::MAGIC_02.as_slice()) || parts.mesh.len() < COUNTS_END {
        return invalid("`mesh.bin` of format 7 must start with MCMESH02 and its five counts");
    }
    let mut mesh = Vec::with_capacity(parts.mesh.len() + 8);
    mesh.extend_from_slice(crate::mesh::MAGIC);
    mesh.extend_from_slice(parts.mesh.get(8..COUNTS_END).unwrap_or_default());
    mesh.extend_from_slice(&0u64.to_le_bytes());
    mesh.extend_from_slice(parts.mesh.get(COUNTS_END..).unwrap_or_default());
    parts.mesh = mesh;
    set_format(parts, 8)
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;
    use crate::FORMAT;

    /// An empty mesh in the encoding of `format`: MCMESH01 (formats 1 and 2) and MCMESH02 (3 to 7)
    /// have five zero counts, MCMESH03 (8) six.
    fn parts(format: &str) -> Parts {
        let n = format.strip_prefix(TAG_PREFIX).and_then(|n| n.parse::<u32>().ok()).unwrap_or(0);
        let (magic, counts) = match n {
            0..3 => (b"MCMESH01", 5),
            3..8 => (b"MCMESH02", 5),
            _ => (crate::mesh::MAGIC, 6),
        };
        let mut mesh = magic.to_vec();
        mesh.resize(mesh.len() + 8 * counts, 0);
        Parts { manifest: json!({"format": format, "generator": "FieldCraft 0.7.0"}), model: json!({}), mesh, journal: json!([]), notes: Vec::new() }
    }

    #[test]
    fn the_tag_and_the_number_agree() {
        assert_eq!(FORMAT, tag(FORMAT_VERSION));
        assert_eq!(STEPS.len() + 1, FORMAT_VERSION as usize);
    }

    #[test]
    fn versions_are_read_from_the_tag() {
        for n in 1..=FORMAT_VERSION {
            assert_eq!(version(&json!({"format": tag(n)})).unwrap(), n);
        }
        for bad in [
            json!({}),
            json!({"format": 2}),
            json!({"format": "fieldcraft/"}),
            json!({"format": "fieldcraft/0"}),
            json!({"format": "fieldcraft/01"}),
            json!({"format": "fieldcraft/-1"}),
            json!({"format": "fieldcraft/2.0"}),
            json!({"format": "solidcraft/2"}),
            json!({"format": " fieldcraft/2"}),
            json!([]),
        ] {
            assert!(matches!(version(&bad), Err(Error::Invalid(_))), "{bad}");
        }
    }

    #[test]
    fn a_later_format_names_its_generator_and_what_this_version_reads() {
        let later = FORMAT_VERSION + 1;
        let e = version(&json!({"format": tag(later), "generator": "FieldCraft 9.1.0"})).unwrap_err();
        let Error::Version(m) = e else { panic!("{e:?}") };
        assert!(m.contains("made by FieldCraft 9.1.0") && m.contains(&format!("(format {later})")), "{m}");
        assert!(m.contains(&format!("reads formats up to {FORMAT_VERSION}")) && m.ends_with("Update FieldCraft to open it."), "{m}");
        // A hostile generator is cut short and loses its control characters; a missing one is
        // a later FieldCraft; a number past u32 is a later format too.
        let e = version(
            &json!({"format": "fieldcraft/99999999999999999999999", "generator": format!("x\u{1b}[2J\u{202e}\u{200b}{}", "y".repeat(10_000))}),
        )
        .unwrap_err();
        let Error::Version(m) = e else { panic!("{e:?}") };
        assert!(m.len() < 400 && m.is_ascii() && !m.contains('\u{1b}'), "{m}");
        let e = version(&json!({"format": tag(later)})).unwrap_err();
        assert!(e.to_string().contains("made by a later FieldCraft"), "{e}");
    }

    #[test]
    fn v1_to_v2_changes_only_the_tag() {
        let mut p = parts("fieldcraft/1");
        let before = p.clone();
        v1_to_v2(&mut p).unwrap();
        assert_eq!(p.manifest, json!({"format": "fieldcraft/2", "generator": "FieldCraft 0.7.0"}));
        assert_eq!((&p.model, &p.mesh, &p.journal), (&before.model, &before.mesh, &before.journal));
        assert!(v1_to_v2(&mut Parts { manifest: json!([]), ..before }).is_err());
    }

    #[test]
    fn v3_to_v4_changes_only_the_tag() {
        let mut p = parts("fieldcraft/3");
        let before = p.clone();
        v3_to_v4(&mut p).unwrap();
        assert_eq!(p.manifest["format"], "fieldcraft/4");
        let mut manifest = p.manifest.clone();
        manifest["format"] = before.manifest["format"].clone();
        assert_eq!(manifest, before.manifest);
        assert_eq!((&p.model, &p.mesh, &p.journal), (&before.model, &before.mesh, &before.journal));
        assert!(v3_to_v4(&mut Parts { manifest: json!([]), ..before }).is_err());
    }

    #[test]
    fn v4_to_v5_changes_only_the_tag() {
        let mut p = parts("fieldcraft/4");
        p.manifest["geometry"] = json!({"meshes": [{"path": "plate.stl", "unit": "in"}]});
        let mut expected = p.clone();
        expected.manifest["format"] = json!("fieldcraft/5");
        step(&mut p, 4).unwrap();
        assert_eq!(p, expected);
    }

    #[test]
    fn v5_to_v6_changes_only_the_tag() {
        let mut p = parts("fieldcraft/5");
        let mut expected = p.clone();
        expected.manifest["format"] = json!("fieldcraft/6");
        step(&mut p, 5).unwrap();
        assert_eq!(p, expected);
    }

    #[test]
    fn v6_to_v7_changes_only_the_tag() {
        let mut p = parts("fieldcraft/6");
        let mut expected = p.clone();
        expected.manifest["format"] = json!("fieldcraft/7");
        step(&mut p, 6).unwrap();
        assert_eq!(p, expected);
    }

    /// Step 7 → 8 keeps `model.json` and the journal, and rewrites the mesh as MCMESH03 with a zero
    /// count of oriented beams inserted after the five counts; a part that is not MCMESH02 is refused.
    #[test]
    fn v7_to_v8_inserts_no_oriented_beams_into_the_mesh() {
        let mut p = parts("fieldcraft/7");
        p.model = json!({"materials": {"Steel": {"elastic": {"type": "isotropic", "young": 2.1e11, "poisson": 0.3}}}});
        // Five counts, then one table byte standing for the records after them.
        p.mesh[8..16].copy_from_slice(&1u64.to_le_bytes());
        p.mesh.push(0xAB);
        let mut expected = p.clone();
        expected.manifest["format"] = json!("fieldcraft/8");
        expected.mesh = [b"MCMESH03".as_slice(), &1u64.to_le_bytes(), &[0u8; 32], &[0u8; 8], &[0xABu8]].concat();
        step(&mut p, 7).unwrap();
        assert_eq!(p, expected);
        for bad in [parts("fieldcraft/2").mesh, b"MCMESH02".to_vec(), Vec::new()] {
            let mut p = Parts { mesh: bad, ..parts("fieldcraft/7") };
            assert!(step(&mut p, 7).is_err());
        }
    }

    #[test]
    fn the_chain_runs_from_any_version_to_the_current_one() {
        for n in 1..=FORMAT_VERSION {
            let mut p = parts(&tag(n));
            assert_eq!(migrate(&mut p).unwrap(), n);
            assert_eq!(p.manifest["format"], FORMAT);
        }
        for bad in ["fieldcraft/0", "fieldcraft/x", &tag(FORMAT_VERSION + 1)] {
            let mut p = parts(bad);
            assert!(migrate(&mut p).is_err(), "{bad}");
            assert_eq!(p, parts(bad), "a refused file is left as it was");
        }
    }
}
