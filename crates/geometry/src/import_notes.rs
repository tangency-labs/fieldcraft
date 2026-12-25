//! What opening a CAD exchange file found, in plain words (#1480).
//!
//! SolidCraft's STEP reader reports what it repaired or left out by kind and part
//! (`StepImport::report.issues`, "for a summary in words"), each with the line its `warnings`
//! give ("solid 'Housing': 2 edges lie off their faces' surfaces by more than 0.01 mm: their
//! tolerances are the gaps they have (up to 1.076e-2 mm)"). Those lines are exact but written for
//! the reader's developers. [`ImportNotes::explain`] groups the issues by their kind across the
//! parts and says, for each kind, what happened, whether it matters and what to do, with lengths
//! in the model's display units. The level and the grouping come from the kind SolidCraft gives;
//! the line is read only to split the file-wide kind further (a property without a value,
//! records defined twice, a component left unplaced or parts left out) and for the numbers a
//! repair states (edges off their faces: how many, the largest gap). A finding it has no words
//! for is kept as the reader wrote it, so nothing the reader said is ever hidden; every note keeps
//! its original lines in `details`.

use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::{Quantity, Typed};
use serde::Serialize;

/// What the reader said on opening a file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ImportNotes {
    /// The reader's findings by kind and part, in the order of its warnings.
    pub issues: Vec<ReaderIssue>,
    /// Lines of the reader's warnings no finding stands for (an IGES file's conversion), verbatim.
    pub lines: Vec<String>,
    /// Bodies the file marks invisible: they are part of the geometry all the same.
    pub hidden: Vec<String>,
    /// What FieldCraft itself says of the opened file (its part instances), already in plain
    /// words: given as warnings beside the notes.
    pub warnings: Vec<String>,
}

/// What a reader finding is about: SolidCraft's `IssueKind`, one for one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReaderKind {
    /// The part could not be read from the file: it is not in the design.
    NotImported,
    /// The kernel refuses the part's B-rep: it is not in the design.
    Refused,
    /// No solid could be made of the part: it came in as surfaces of its faces.
    ImportedAsSurfaces,
    /// A face of the part could not be read or made, and is left out.
    FaceLeftOut,
    /// The part's shell is not closed: it came in as an open body.
    OpenBody,
    /// Faces of the part could not be meshed and are not shown.
    FacesNotShown,
    /// Modelling operations on the part fail until it is repaired.
    NeedsRepair,
    /// Something was repaired on the way.
    Repaired,
    /// The file's length unit is not known: its sizes were taken as millimetres.
    UnitAssumed,
    /// The same of an assembly file whose parts are files of their own: the places it puts them in
    /// were taken as millimetres.
    PositionUnitAssumed,
    /// The file as a whole.
    File,
}

/// One reader finding, as SolidCraft reports it.
#[derive(Clone, Debug, PartialEq)]
pub struct ReaderIssue {
    pub kind: ReaderKind,
    /// The part it concerns, by its name in the file (or `#item` for one without a name);
    /// `None`: the file as a whole.
    pub part: Option<String>,
    /// Faces it concerns: one for a face left out, the count for faces not shown, else 0.
    pub faces: usize,
    /// How many times it came.
    pub times: usize,
    /// The line the reader's warnings give it.
    pub detail: String,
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

/// The kinds of note, in the order they are given.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    UnitAssumed,
    PositionUnitAssumed,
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

/// The note a finding belongs to, and what it adds to the note's count.
fn kind(issue: &ReaderIssue) -> (Kind, u64) {
    let d = issue.detail.as_str();
    let times = issue.times.max(1) as u64;
    match issue.kind {
        ReaderKind::NotImported | ReaderKind::Refused => (Kind::NotImported, 1),
        ReaderKind::ImportedAsSurfaces => (Kind::AsSurfaces, 1),
        ReaderKind::FaceLeftOut => (Kind::FacesLeftOut, issue.faces.max(1) as u64),
        ReaderKind::OpenBody => (Kind::OpenBody, 1),
        ReaderKind::FacesNotShown => (Kind::Unmeshed, issue.faces.max(1) as u64),
        ReaderKind::NeedsRepair => (Kind::NeedsRepair, 1),
        ReaderKind::UnitAssumed => (Kind::UnitAssumed, 1),
        ReaderKind::PositionUnitAssumed => (Kind::PositionUnitAssumed, 1),
        ReaderKind::Repaired => match edges_off(d) {
            Some(edges) => (Kind::EdgesOff, edges.saturating_mul(times)),
            None => (Kind::Repaired, 1),
        },
        ReaderKind::File => {
            if let Some(name) = d.strip_prefix("property `").and_then(|r| r.split_once("` has no text value")).map(|(n, _)| n) {
                (Kind::NoValue(name.to_string()), times)
            } else if d.contains("entity ids are defined twice") {
                (Kind::Duplicates, 1)
            } else if d.starts_with("component placement") && d.contains("placed at the origin") {
                (Kind::Unplaced, times)
            } else if d.contains("the rest are left out") || d.contains("nested too deeply") {
                (Kind::LeftOut, 1)
            } else {
                (Kind::Other(d.to_string()), 1)
            }
        }
    }
}

/// How many edges a repair says lie off their faces ("… 2 edges lie off their faces' surfaces
/// …"); `None` for another repair.
fn edges_off(detail: &str) -> Option<u64> {
    let (before, _) = detail.split_once(" edges lie off their faces' surfaces")?;
    Some(before.rsplit(' ').next().and_then(|w| w.parse::<u64>().ok()).unwrap_or(1))
}

/// The largest gap an edges-off line gives ("(up to 1.076e-2 mm)"), in the geometry frame's
/// millimetres, the reader's own.
fn gap_mm(detail: &str) -> Option<f64> {
    let (_, rest) = detail.rsplit_once("(up to ")?;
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
        self.issues.is_empty() && self.lines.is_empty() && self.hidden.is_empty() && self.warnings.is_empty()
    }

    /// The notes, one per kind of finding, the ones to check first; lengths in `units`.
    pub fn explain(&self, units: &DisplaySystem) -> Vec<Note> {
        let mut groups: std::collections::BTreeMap<Kind, Group> = std::collections::BTreeMap::new();
        // What the reader repaired in a solid it still could not close is a detail of that note: a
        // note of its own would say there is nothing to do.
        let as_surfaces: std::collections::BTreeSet<&str> =
            self.issues.iter().filter(|i| i.kind == ReaderKind::ImportedAsSurfaces).filter_map(|i| i.part.as_deref()).collect();
        for issue in &self.issues {
            let (k, count) = match kind(issue) {
                (Kind::Repaired, _) if issue.part.as_deref().is_some_and(|p| as_surfaces.contains(p)) => (Kind::AsSurfaces, 0),
                found => found,
            };
            let g = groups.entry(k).or_default();
            if let Some(part) = issue.part.as_ref().filter(|p| !g.solids.contains(p)) {
                g.solids.push(part.clone());
            }
            let repeats = if issue.times > 1 { format!(" (×{})", issue.times) } else { String::new() };
            g.details.push(format!("{}{repeats}", issue.detail));
            g.count = g.count.saturating_add(count);
            if let Some(gap) = gap_mm(&issue.detail) {
                g.gap = Some(g.gap.map_or(gap, |m: f64| m.max(gap)));
            }
        }
        for line in &self.lines {
            let g = groups.entry(Kind::Other(line.clone())).or_default();
            g.details.push(line.clone());
            g.count = g.count.saturating_add(1);
        }
        if !self.hidden.is_empty() {
            let g = groups.entry(Kind::Hidden).or_default();
            g.solids = self.hidden.clone();
            g.count = self.hidden.len() as u64;
            g.details = self.hidden.iter().map(|b| format!("body '{b}' is marked invisible in the file")).collect();
        }
        // A length the display system cannot express stays in the reader's millimetres, so the
        // number and its unit always agree.
        let length = |mm: f64| match Typed::new(mm, "mm").express(Quantity::Length, units) {
            Ok(shown) => format!("{} {}", figures(shown), units.symbol(Quantity::Length)),
            Err(_) => format!("{} {}", figures(mm), Typed::new(mm, "mm").unit),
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
        Kind::UnitAssumed => (
            Level::Check,
            "The file's length unit is not one the reader knows (the details name it), so its sizes were taken as millimetres. \
             Measure a known length before meshing: if it is wrong, export the file again in millimetres, metres or inches."
                .to_string(),
        ),
        Kind::PositionUnitAssumed => (
            Level::Check,
            "The assembly's length unit is not one the reader knows (the details name it), so the places of its parts were taken \
             as millimetres; the parts' own sizes are right. Check a known distance between two parts before meshing: if it is \
             wrong, export the assembly again in millimetres, metres or inches."
                .to_string(),
        ),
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

    fn issue(kind: ReaderKind, part: Option<&str>, faces: usize, times: usize, detail: &str) -> ReaderIssue {
        ReaderIssue { kind, part: part.map(str::to_string), faces, times, detail: detail.to_string() }
    }

    /// The findings SolidCraft's reader gave on a customer's STEP assembly (#1480), lines verbatim.
    fn assembly() -> ImportNotes {
        let edges = |solid: &str, n: u32, gap: &str| {
            let line = format!(
                "solid '{solid}': {n} edges lie off their faces' surfaces by more than 0.01 mm: their tolerances are the gaps they have (up to {gap} mm)"
            );
            issue(ReaderKind::Repaired, Some(solid), 0, 1, &line)
        };
        ImportNotes {
            issues: vec![
                issue(ReaderKind::File, None, 0, 63, "property `material property` has no text value; skipped"),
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
        assert_eq!(material.details, ["property `material property` has no text value; skipped (×63)"]);
    }

    #[test]
    fn lengths_follow_the_display_units() {
        let notes = assembly().explain(&DisplaySystem::new(Preset::MKgS));
        assert!(notes[0].text.contains("up to 0.000020 m away"), "{}", notes[0].text);
    }

    /// The level and the grouping come from the reader's kind, whatever its line says: SolidCraft's
    /// other labels (a body of the records route, a product's tessellated item) group with the rest.
    #[test]
    fn the_reader_kind_decides_the_note_not_the_wording() {
        let notes = ImportNotes {
            issues: vec![
                issue(ReaderKind::NotImported, Some("#2"), 0, 1, "body 2: not imported: no faces"),
                issue(ReaderKind::Refused, Some("Lid"), 0, 1, "product 'P', tessellated item #9: not imported: a new wording"),
                issue(ReaderKind::OpenBody, Some("Pad"), 0, 1, "Pad: imported as an open body"),
            ],
            ..Default::default()
        }
        .explain(&DisplaySystem::new(Preset::MmTonneS));
        assert_eq!(notes.len(), 2, "{notes:#?}");
        assert!(notes[0].text.starts_with("2 solids (#2 and Lid) could not be imported"), "{}", notes[0].text);
        assert!(notes[1].text.starts_with("Solid Pad was imported as an open body"), "{}", notes[1].text);
        assert!(notes.iter().all(|n| n.level == Level::Check));
    }

    #[test]
    fn what_needs_a_look_comes_first_and_unknown_lines_are_kept() {
        let notes = ImportNotes {
            issues: vec![
                issue(ReaderKind::File, None, 0, 1, "property `colour` has no text value; skipped"),
                issue(ReaderKind::FacesNotShown, Some("Shaft"), 3, 1, "solid 'Shaft': 3 face(s) could not be meshed and are not shown"),
                issue(ReaderKind::File, None, 0, 2, "component placement #44: not a placement (placed at the origin)"),
                issue(ReaderKind::Repaired, Some("#812"), 0, 1, "solid #812: 2 faces turned over: their loops disagree with their same_sense"),
                issue(ReaderKind::File, None, 0, 1, "something new the reader says"),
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
        let mut issues: Vec<ReaderIssue> = (1000..1003)
            .map(|n| {
                issue(ReaderKind::OpenBody, Some(&format!("#{n}")), 0, 1, &format!("solid #{n}: imported as an open body (the shell is not closed)"))
            })
            .collect();
        issues.extend([
            issue(ReaderKind::FaceLeftOut, Some("Frame"), 1, 1, "solid 'Frame': left out: face #102920: pcurves failed on 1 of 1 faces"),
            issue(ReaderKind::FaceLeftOut, Some("Frame"), 1, 1, "solid 'Frame': left out: face #107325: edge #70780: a vertex lies off its curve"),
            issue(
                ReaderKind::ImportedAsSurfaces,
                Some("Frame"),
                0,
                1,
                "solid 'Frame': imported as surfaces: face #107325: a vertex lies off its curve",
            ),
            issue(ReaderKind::Refused, Some("Lid"), 0, 1, "solid 'Lid': not imported: portable B-rep: face 30 loop 1: loop encloses no (u, v) area"),
        ]);
        let notes = ImportNotes { issues, ..Default::default() }.explain(&DisplaySystem::new(Preset::MmTonneS));
        let texts: Vec<&str> = notes.iter().map(|n| n.text.as_str()).collect();
        assert_eq!(notes.len(), 4, "{texts:#?}");
        assert!(notes.iter().all(|n| n.level == Level::Check));
        assert!(texts[0].starts_with("Solid Lid could not be imported"), "{}", texts[0]);
        assert!(texts[1].starts_with("2 faces of solid Frame were left out"), "{}", texts[1]);
        assert!(texts[2].starts_with("Solid Frame could not be read as a closed solid"), "{}", texts[2]);
        assert!(texts[3].starts_with("3 solids (#1000, #1001 and #1002) were imported as open bodies"), "{}", texts[3]);
        assert!(texts.iter().all(|t| !t.contains("pcurves") && !t.contains("B-rep")), "{texts:#?}");
    }

    /// A length unit the reader had to assume is said first, for sizes and for places apart.
    #[test]
    fn an_assumed_unit_is_to_be_checked() {
        let notes = ImportNotes {
            issues: vec![
                issue(ReaderKind::NotImported, Some("#2"), 0, 1, "body 2: not imported: no faces"),
                issue(ReaderKind::PositionUnitAssumed, Some("frame.step"), 0, 1, "unknown length unit 'CUBIT'"),
                issue(ReaderKind::UnitAssumed, None, 0, 1, "unknown length unit 'CUBIT'"),
            ],
            ..Default::default()
        }
        .explain(&DisplaySystem::new(Preset::MmTonneS));
        assert_eq!(notes.len(), 3, "{notes:#?}");
        assert!(notes[0].text.starts_with("The file's length unit") && notes[1].text.starts_with("The assembly's length unit"), "{notes:#?}");
        assert!(notes.iter().all(|n| n.level == Level::Check));
        assert_eq!((notes[0].details.len(), &notes[1].solids), (1, &vec!["frame.step".to_string()]));
    }

    /// A repair of a solid that came in as surfaces is one of that note's details; another
    /// solid's keeps its own note.
    #[test]
    fn a_repair_of_a_solid_left_open_is_a_detail_of_it() {
        let notes = ImportNotes {
            issues: vec![
                issue(ReaderKind::Repaired, Some("Pad"), 0, 1, "solid 'Pad': 2 faces turned over"),
                issue(ReaderKind::ImportedAsSurfaces, Some("Pad"), 0, 1, "solid 'Pad': read as surfaces"),
                issue(ReaderKind::Repaired, Some("Lid"), 0, 1, "solid 'Lid': 1 face turned over"),
            ],
            ..ImportNotes::default()
        };
        let notes = notes.explain(&DisplaySystem::default());
        assert_eq!(notes.len(), 2, "{notes:#?}");
        assert_eq!((notes[0].level, &notes[0].solids, notes[0].details.len()), (Level::Check, &vec!["Pad".to_string()], 2));
        assert_eq!((notes[1].level, &notes[1].solids), (Level::Info, &vec!["Lid".to_string()]));
    }

    #[test]
    fn hostile_findings_never_panic() {
        let details = ["", "(×", " edges lie off their faces' surfaces", "x (up to nan mm)", "x (up to -1 mm)", "property `"];
        let kinds = [ReaderKind::File, ReaderKind::Repaired, ReaderKind::FaceLeftOut, ReaderKind::FacesNotShown];
        let issues = details.iter().flat_map(|d| kinds.iter().map(move |k| issue(*k, Some(""), usize::MAX, usize::MAX, d))).collect();
        let notes = ImportNotes { issues, lines: vec![String::new()], hidden: vec![String::new()], ..Default::default() }
            .explain(&DisplaySystem::new(Preset::MmTonneS));
        assert!(!notes.is_empty());
        assert_eq!(figures(0.0), "0");
        assert_eq!(figures(f64::NAN), "NaN");
        assert_eq!(figures(1234.0), "1234");
    }
}
