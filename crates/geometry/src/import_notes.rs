//! What opening a CAD exchange file found, in plain words (#1480).
//!
//! SolidCraft's STEP and IGES readers note what they repaired or left out as they read, one line
//! per finding and solid ("solid 'Housing': 2 edges lie off their faces' surfaces by more than
//! 0.01 mm: their tolerances are the gaps they have (up to 1.076e-2 mm)"). Those lines are exact
//! but written for the reader's developers. [`ImportNotes::explain`] groups them by kind across
//! the solids and says, for each kind, what happened, whether it matters and what to do, with
//! lengths in the model's display units. A line it does not know is kept as the reader wrote it,
//! so nothing the reader said is ever hidden; every note keeps its original lines in `details`.

use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::{Quantity, Typed};
use serde::Serialize;

/// What the reader said on opening a file, as it said it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ImportNotes {
    /// The reader's warnings, verbatim (one repeated ends with `(×n)`).
    pub reader: Vec<String>,
    /// Bodies the file marks invisible: they are part of the geometry all the same.
    pub hidden: Vec<String>,
    /// What FieldCraft itself says of the opened file (its part instances), already in plain
    /// words: given as warnings beside the notes.
    pub warnings: Vec<String>,
}

/// How much a note matters.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Level {
    /// The reader dealt with it: nothing to do.
    Info,
    /// Something may be missing or wrong: look before meshing.
    Check,
}

/// One kind of finding, across every solid it concerns.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Note {
    pub level: Level,
    /// What happened, whether it matters and what to do, in a few plain sentences.
    pub text: String,
    /// The solids it concerns, in the order the file has them (empty: the file as a whole).
    pub solids: Vec<String>,
    /// The reader's own lines behind it.
    pub details: Vec<String>,
}

/// The kinds of finding with a plain explanation, in the order notes are given.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    NotImported,
    LeftOut,
    Unplaced,
    NeedsRepair,
    Unmeshed,
    FacesLeftOut,
    AsSurfaces,
    OpenBody,
    Hidden,
    EdgesOff,
    Repaired,
    Duplicates,
    NoValue(String),
    Other(String),
}

/// What the topology reader notes when it mends a solid as it reads it (solidcore-step's
/// `topology.rs`): each is a repair made, not a defect left.
const REPAIRS: [&str; 10] = [
    "edges the file writes twice",
    "slits of no area left out",
    "split where they pass through a face's pole",
    "seam edges added",
    "closed on themselves",
    "inner loops written the way",
    "line edges whose vertices lie off their LINE",
    "run against their same_sense",
    "faces turned over",
    "made one",
];

/// One reader line taken apart.
struct Line<'a> {
    solid: Option<&'a str>,
    body: &'a str,
    times: u64,
}

fn parse(line: &str) -> Line<'_> {
    let (rest, times) = match line.strip_suffix(')').and_then(|l| l.rsplit_once(" (×")) {
        Some((rest, n)) => match n.parse::<u64>() {
            Ok(n) => (rest, n.max(1)),
            Err(_) => (line, 1),
        },
        None => (line, 1),
    };
    let named = rest.strip_prefix("solid '").and_then(|r| r.split_once("': "));
    let numbered = || rest.strip_prefix("solid #").and_then(|r| r.split_once(": ")).filter(|(n, _)| n.chars().all(|c| c.is_ascii_digit()));
    match named {
        Some((solid, body)) => Line { solid: Some(solid), body, times },
        None => match numbered() {
            // A solid without a name goes by its record's number.
            Some((n, body)) => Line { solid: rest.get("solid ".len()..n.len() + "solid #".len()), body, times },
            None => Line { solid: None, body: rest, times },
        },
    }
}

fn kind(l: &Line) -> Kind {
    let b = l.body;
    if let Some(name) = b.strip_prefix("property `").and_then(|r| r.split_once("` has no text value")).map(|(n, _)| n) {
        Kind::NoValue(name.to_string())
    } else if b.contains("edges lie off their faces' surfaces") {
        Kind::EdgesOff
    } else if b.contains("could not be meshed and are not shown") {
        Kind::Unmeshed
    } else if b.starts_with("not imported: ") {
        Kind::NotImported
    } else if b.starts_with("left out: face ") {
        Kind::FacesLeftOut
    } else if b.starts_with("imported as surfaces") {
        Kind::AsSurfaces
    } else if b.starts_with("imported as an open body") {
        Kind::OpenBody
    } else if b.starts_with("needs repair before it can be modelled") {
        Kind::NeedsRepair
    } else if b.contains("the rest are left out") || b.contains("nested too deeply") {
        Kind::LeftOut
    } else if b.starts_with("component placement") && b.contains("placed at the origin") {
        Kind::Unplaced
    } else if b.contains("entity ids are defined twice") {
        Kind::Duplicates
    } else if l.solid.is_some() && REPAIRS.iter().any(|r| b.contains(r)) {
        Kind::Repaired
    } else {
        Kind::Other(b.to_string())
    }
}

/// The number a line starts with ("2 edges …"), 1 when it starts with none.
fn leading(body: &str) -> u64 {
    body.split_whitespace().next().and_then(|w| w.parse::<u64>().ok()).unwrap_or(1)
}

/// The largest gap an edges-off line gives ("(up to 1.076e-2 mm)"), in the geometry frame's
/// millimetres, the reader's own.
fn gap_mm(body: &str) -> Option<f64> {
    let (_, rest) = body.rsplit_once("(up to ")?;
    rest.split_whitespace().next()?.parse::<f64>().ok().filter(|g| g.is_finite() && *g >= 0.0)
}

/// `n` with two significant figures, without an exponent: 0.020, 1.1, 250.
fn figures(n: f64) -> String {
    if !n.is_finite() || n == 0.0 {
        return format!("{n}");
    }
    let decimals = (1.0 - n.abs().log10().floor()).clamp(0.0, 12.0) as usize;
    format!("{n:.decimals$}")
}

fn plural(n: u64, one: &str, many: &str) -> String {
    if n == 1 { format!("1 {one}") } else { format!("{n} {many}") }
}

/// "A", "A and B", "A, B and C"; more than [`NAMED`] end "and n more".
fn listed(names: &[String]) -> String {
    const NAMED: usize = 4;
    let shown: Vec<&str> = names.iter().take(NAMED).map(String::as_str).collect();
    let rest = names.len().saturating_sub(NAMED);
    match (shown.split_last(), rest) {
        (None, _) => String::new(),
        (Some((last, [])), 0) => (*last).to_string(),
        (Some((last, first)), 0) => format!("{} and {last}", first.join(", ")),
        (Some(_), more) => format!("{} and {more} more", shown.join(", ")),
    }
}

/// "solid A" or "3 solids (A, B and C)".
fn solids_phrase(solids: &[String]) -> String {
    match solids {
        [one] => format!("solid {one}"),
        _ => format!("{} solids ({})", solids.len(), listed(solids)),
    }
}

/// The lines of one kind, gathered.
#[derive(Default)]
struct Group {
    solids: Vec<String>,
    details: Vec<String>,
    /// The count the lines give (edges, faces, entries…), summed.
    count: u64,
    /// The largest gap given, in millimetres.
    gap: Option<f64>,
}

impl ImportNotes {
    /// Whether there is anything to say.
    pub fn is_empty(&self) -> bool {
        self.reader.is_empty() && self.hidden.is_empty() && self.warnings.is_empty()
    }

    /// The notes, one per kind of finding, the ones to check first; lengths in `units`.
    pub fn explain(&self, units: &DisplaySystem) -> Vec<Note> {
        let mut groups: std::collections::BTreeMap<Kind, Group> = std::collections::BTreeMap::new();
        for raw in &self.reader {
            let line = parse(raw);
            let k = kind(&line);
            // An entry without a value is counted by how often it came; the others by the
            // number they start with ("2 edges …"), each time they came.
            let each = match k {
                Kind::NoValue(_) | Kind::FacesLeftOut | Kind::Other(_) => 1,
                _ => leading(line.body),
            };
            let g = groups.entry(k).or_default();
            if let Some(s) = line.solid.filter(|s| !g.solids.iter().any(|x| x == s)) {
                g.solids.push(s.to_string());
            }
            g.details.push(raw.clone());
            g.count = g.count.saturating_add(each.saturating_mul(line.times));
            if let Some(gap) = gap_mm(line.body) {
                g.gap = Some(g.gap.map_or(gap, |m: f64| m.max(gap)));
            }
        }
        if !self.hidden.is_empty() {
            let g = groups.entry(Kind::Hidden).or_default();
            g.solids = self.hidden.clone();
            g.count = self.hidden.len() as u64;
            g.details = self.hidden.iter().map(|b| format!("body '{b}' is marked invisible in the file")).collect();
        }
        let length = |mm: f64| {
            let shown = Typed::new(mm, "mm").express(Quantity::Length, units).unwrap_or(mm);
            format!("{} {}", figures(shown), units.symbol(Quantity::Length))
        };
        let mut notes: Vec<Note> = groups.into_iter().map(|(k, g)| note(k, g, &length)).collect();
        notes.sort_by_key(|n| n.level == Level::Info);
        notes
    }
}

fn note(kind: Kind, g: Group, length: &dyn Fn(f64) -> String) -> Note {
    let solids = solids_phrase(&g.solids);
    let n = g.count;
    let (level, text) = match kind {
        Kind::NoValue(name) => {
            let entries = if n == 1 {
                format!("1 `{name}` entry in the file has no value, so it was left out.")
            } else {
                format!("{n} `{name}` entries in the file have no value, so they were left out.")
            };
            let advice = if name.to_lowercase().contains("material") {
                " The geometry is complete. FieldCraft does not take materials from CAD files: assign them in FieldCraft as usual."
            } else {
                " The geometry is complete; nothing to do."
            };
            (Level::Info, format!("{entries}{advice}"))
        }
        Kind::EdgesOff => {
            let gap = g.gap.map_or_else(|| "a small distance".to_string(), length);
            let place = if g.solids.is_empty() { String::new() } else { format!(" in {solids}") };
            (
                Level::Info,
                format!(
                    "{}{place} lie up to {gap} away from the surfaces they bound: the CAD system exported them slightly inaccurately. \
                     FieldCraft widened those edges' tolerance to bridge the gaps, so the solids stay closed. Nothing to do unless \
                     the parts have details as small as {gap}; if meshing one of these solids fails, look at these edges first.",
                    plural(n, "edge", "edges")
                ),
            )
        }
        Kind::Repaired => (
            Level::Info,
            format!(
                "The reader fixed small inconsistencies in how the file describes {solids}, such as edges written twice or \
                 faces facing the wrong way. Nothing to do; the details list each fix."
            ),
        ),
        Kind::Duplicates => (
            Level::Info,
            "The file defines some of its records twice; the first definition of each was used. Usually harmless: if a body \
             looks wrong, export the file again."
                .to_string(),
        ),
        Kind::Hidden => (
            Level::Check,
            format!(
                "{} hidden in the CAD model {} included: {}. If {} not part of the analysis, leave {} out when meshing.",
                plural(n, "body", "bodies"),
                if n == 1 { "was" } else { "were" },
                listed(&g.solids),
                if n == 1 { "it is" } else { "they are" },
                if n == 1 { "it" } else { "them" },
            ),
        ),
        Kind::Unmeshed => (
            Level::Check,
            format!(
                "{} of {solids} could not be turned into triangles and {} missing from the view. Meshing {} will likely fail: \
                 repair those faces in the CAD system and export the file again.",
                plural(n, "face", "faces"),
                if n == 1 { "is" } else { "are" },
                if g.solids.len() == 1 { "this solid" } else { "these solids" },
            ),
        ),
        Kind::NotImported => (
            Level::Check,
            format!(
                "{} could not be imported (the details say why) and {} missing from the model. Repair {} in the CAD system \
                 and export the file again, or compare the body list with the CAD assembly.",
                capitalised(&solids),
                if g.solids.len() == 1 { "is" } else { "are" },
                if g.solids.len() == 1 { "it" } else { "them" },
            ),
        ),
        Kind::FacesLeftOut => (
            Level::Check,
            format!(
                "{} of {solids} {} left out because the file describes {} inconsistently (the details say where), so the \
                 solid has gaps there and will not volume-mesh. Repair those faces in the CAD system and export the file again.",
                plural(n, "face", "faces"),
                if n == 1 { "was" } else { "were" },
                if n == 1 { "it" } else { "them" },
            ),
        ),
        Kind::AsSurfaces => (
            Level::Check,
            format!(
                "{} could not be read as a closed solid, because the file's geometry is inconsistent there (the details say \
                 where), and came in as surfaces. Repair {} in the CAD system and export the file again to volume-mesh {}.",
                capitalised(&solids),
                if g.solids.len() == 1 { "it" } else { "them" },
                if g.solids.len() == 1 { "it" } else { "them" },
            ),
        ),
        Kind::OpenBody => (
            Level::Check,
            format!(
                "{} {}: {} surfaces do not close into a solid. A volume mesh needs a closed solid, so as {} \
                 {} can only be shell-meshed; to volume-mesh {}, close {} in the CAD system and export the file again.",
                capitalised(&solids),
                if g.solids.len() == 1 { "was imported as an open body" } else { "were imported as open bodies" },
                if g.solids.len() == 1 { "its" } else { "their" },
                if g.solids.len() == 1 { "it is" } else { "they are" },
                if g.solids.len() == 1 { "it" } else { "they" },
                if g.solids.len() == 1 { "it" } else { "them" },
                if g.solids.len() == 1 { "it" } else { "them" },
            ),
        ),
        Kind::NeedsRepair => (
            Level::Check,
            format!(
                "{} not a valid closed solid (the details say why). Repair {} in the CAD system and export the file again \
                 before meshing.",
                if g.solids.len() == 1 { format!("{} is", capitalised(&solids)) } else { format!("{} are", capitalised(&solids)) },
                if g.solids.len() == 1 { "it" } else { "them" },
            ),
        ),
        Kind::LeftOut => (
            Level::Check,
            "Parts of the file were not read (the details say which), so the model may be missing bodies. Compare the body \
             list with the CAD assembly before meshing."
                .to_string(),
        ),
        Kind::Unplaced => (
            Level::Check,
            format!(
                "{} could not be placed and {} at the origin instead. Check {} position before meshing.",
                plural(n, "component", "components"),
                if n == 1 { "sits" } else { "sit" },
                if n == 1 { "its" } else { "their" },
            ),
        ),
        Kind::Other(body) if g.solids.is_empty() => (Level::Check, format!("The file reader noted: {body}")),
        Kind::Other(body) => (Level::Check, format!("The file reader noted for {solids}: {body}")),
    };
    Note { level, text, solids: g.solids, details: g.details }
}

fn capitalised(s: &str) -> String {
    let mut c = s.chars();
    c.next().map_or_else(String::new, |f| f.to_uppercase().chain(c).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::units::Preset;

    /// The notes SolidCraft's reader gave on a customer's STEP assembly (#1480), verbatim.
    fn assembly() -> ImportNotes {
        let edges = |solid: &str, n: u32, gap: &str| {
            format!(
                "solid '{solid}': {n} edges lie off their faces' surfaces by more than 0.01 mm: their tolerances are the gaps they have (up to {gap} mm)"
            )
        };
        ImportNotes {
            reader: vec![
                "property `material property` has no text value; skipped (×63)".into(),
                edges("Volumenkörper1", 1, "1.004e-2"),
                edges("Volumenkörper1", 2, "1.076e-2"),
                edges("Volumenkörper2", 2, "2.011e-2"),
                edges("Volumenkörper8", 2, "1.081e-2"),
            ],
            ..Default::default()
        }
    }

    #[test]
    fn the_same_finding_across_solids_is_one_note_in_plain_words() {
        let notes = assembly().explain(&DisplaySystem::new(Preset::MmTonneS));
        assert_eq!(notes.len(), 2, "{notes:#?}");
        let edges = &notes[0];
        assert_eq!(edges.level, Level::Info);
        assert_eq!(edges.solids, ["Volumenkörper1", "Volumenkörper2", "Volumenkörper8"]);
        assert!(
            edges.text.starts_with("7 edges in 3 solids (Volumenkörper1, Volumenkörper2 and Volumenkörper8) lie up to 0.020 mm away"),
            "{}",
            edges.text
        );
        assert!(!edges.text.contains("e-2"), "no exponents: {}", edges.text);
        assert_eq!(edges.details.len(), 4);
        let material = &notes[1];
        assert_eq!(material.level, Level::Info);
        assert!(material.text.starts_with("63 `material property` entries in the file have no value"), "{}", material.text);
        assert!(material.text.contains("assign them in FieldCraft"), "{}", material.text);
    }

    #[test]
    fn lengths_follow_the_display_units() {
        let notes = assembly().explain(&DisplaySystem::new(Preset::MKgS));
        assert!(notes[0].text.contains("up to 0.000020 m away"), "{}", notes[0].text);
    }

    #[test]
    fn what_needs_a_look_comes_first_and_unknown_lines_are_kept() {
        let notes = ImportNotes {
            reader: vec![
                "property `colour` has no text value; skipped".into(),
                "solid 'Shaft': 3 face(s) could not be meshed and are not shown".into(),
                "component placement #44: not a placement (placed at the origin) (×2)".into(),
                "solid #812: 2 faces turned over: their loops disagree with their same_sense".into(),
                "something new the reader says".into(),
            ],
            hidden: vec!["Sketch body".into()],
            ..Default::default()
        }
        .explain(&DisplaySystem::new(Preset::MmTonneS));
        let levels: Vec<Level> = notes.iter().map(|n| n.level).collect();
        assert_eq!(levels, [Level::Check, Level::Check, Level::Check, Level::Check, Level::Info, Level::Info], "{notes:#?}");
        assert!(notes[0].text.starts_with("2 components could not be placed"), "{}", notes[0].text);
        assert!(notes[1].text.starts_with("3 faces of solid Shaft could not be turned into triangles"), "{}", notes[1].text);
        assert!(notes[2].text.starts_with("1 body hidden in the CAD model was included: Sketch body."), "{}", notes[2].text);
        assert_eq!(notes[3].text, "The file reader noted: something new the reader says");
        assert_eq!(notes[4].solids, ["#812"]);
        assert!(notes[5].text.starts_with("1 `colour` entry in the file has no value"), "{}", notes[5].text);
        assert!(notes[5].text.ends_with("nothing to do."), "{}", notes[5].text);
    }

    /// What the reader says of solids it could not read whole, from another customer assembly.
    #[test]
    fn solids_read_in_part_say_what_is_missing() {
        let mut reader: Vec<String> = (1000..1003).map(|n| format!("solid #{n}: imported as an open body (the shell is not closed)")).collect();
        reader.extend([
            "solid 'Frame': left out: face #102920: pcurves failed on 1 of 1 faces; first: face #102920: an edge lies 44.032241653904805 mm off the face's surface".to_string(),
            "solid 'Frame': left out: face #107325: edge #70780: a vertex lies 10.00000000000004 mm off its curve".into(),
            "solid 'Frame': imported as surfaces: face #107325: edge #70780: a vertex lies 10.00000000000004 mm off its curve".into(),
            "solid 'Lid': not imported: the record's geometry disagrees: portable B-rep: face 30 loop 1: loop encloses no (u, v) area".into(),
        ]);
        let notes = ImportNotes { reader, ..Default::default() }.explain(&DisplaySystem::new(Preset::MmTonneS));
        let texts: Vec<&str> = notes.iter().map(|n| n.text.as_str()).collect();
        assert_eq!(notes.len(), 4, "{texts:#?}");
        assert!(notes.iter().all(|n| n.level == Level::Check));
        assert!(texts[0].starts_with("Solid Lid could not be imported"), "{}", texts[0]);
        assert!(texts[1].starts_with("2 faces of solid Frame were left out"), "{}", texts[1]);
        assert!(texts[2].starts_with("Solid Frame could not be read as a closed solid"), "{}", texts[2]);
        assert!(texts[3].starts_with("3 solids (#1000, #1001 and #1002) were imported as open bodies"), "{}", texts[3]);
        assert!(texts.iter().all(|t| !t.contains("pcurves") && !t.contains("B-rep")), "{texts:#?}");
    }

    #[test]
    fn hostile_lines_never_panic() {
        let lines = ["", "(×", " (×99999999999999999999999)", "solid '", "solid ': x", "solid #: x", "x (up to nan mm)", "x (up to -1 mm)", "(×0)"];
        let notes = ImportNotes { reader: lines.iter().map(|s| s.to_string()).collect(), hidden: vec![String::new()], ..Default::default() }
            .explain(&DisplaySystem::new(Preset::MmTonneS));
        assert!(!notes.is_empty());
        assert_eq!(figures(0.0), "0");
        assert_eq!(figures(f64::NAN), "NaN");
        assert_eq!(figures(1234.0), "1234");
    }
}
