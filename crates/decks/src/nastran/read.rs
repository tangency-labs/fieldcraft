//! Reading Nastran bulk data: the entries this crate writes for solids, shells, beams, rods,
//! supports, loads, rigid elements, masses and springs, in linear static (SOL 101) and normal modes
//! (SOL 103) runs. Entries are described in the public Quick Reference Guide and, the classic ones,
//! in *The NASTRAN User's Manual (Level 17.0)*, NASA SP-222(04), 1979.
//!
//! - **Points.** `GRID` positions through `CORD2R`, `CORD2C` and `CORD2S`, each system defined in
//!   another or in the basic one: with A its origin, B on its z axis and C in its x–z plane,
//!   e_z ∥ B − A, e_y ∥ e_z × (C − A), e_x = e_y × e_z.
//! - **Names.** Bulk data has numbers only. Materials, sections, couplings, reference points and
//!   loads take the name in the comment our writer puts before them (`material Steel: MAT1 1`),
//!   steps their `SUBTITLE`; without one they are named by entry and number (`MAT1-1`).
//! - **Properties.** One section per property and, where the elements differ, per formulation or
//!   shell offset. A beam's orientation is read back from its vector v as v × t, t along the beam
//!   (the writer's v = t × o for the orientation o). A property of a membrane alone (`PSHELL`
//!   without MID2) is plane stress when the whole model is flat at z = 0.
//! - **Supports and loads.** Each `SPC` set and `GRID` permanent constraint becomes one boundary
//!   condition per pattern of values, each load set one load per kind and value: entries on the same
//!   node or face are summed first. `LOAD` combinations scale the loads they name.
//!
//! **Nothing is dropped silently.** Every other entry and case control command is listed with its
//! line ([`Read::unread`]), and the ones that change the stiffness, mass, supports or loads
//! ([`Unread::affects`]) make the result [`Read::incomplete`]: it is not the deck's model.
//!
//! The model is built in the deck's numbers and converted to SI at the end, through the unit table.

mod lex;

use std::collections::{BTreeMap, BTreeSet, btree_map};

use fieldcraft_model::progress;
use fieldcraft_model::units::{DisplaySystem, Preset};
use fieldcraft_model::{
    BeamProfile, BeamTheory, BoundaryCondition, Coupling, CouplingKind, Direction, Distribution, Dofs, Elastic, ElementFace, ElementKind,
    Formulation, Integration, Load, Mass, Material, Model, PointMass, Procedure, ReferencePoint, Section, SectionKind, Set, Spring, Step, Target,
};

use super::FORMAT;
pub use crate::abaqus::read::{Limits, MAX_INPUT_BYTES};
use crate::{Error, Result};
use lex::{Entry, entries, upper};

type Vec3 = [f64; 3];

/// Entries listed as not read; their count is given in full.
pub const MAX_UNREAD_SHOWN: usize = 100;
/// Boundary conditions, loads, sections or springs one deck may become: each is a definition with a
/// set, which a list shows; a nodal load that differs at every node of a large mesh is not one.
const MAX_DEFINITIONS: usize = 20_000;
/// The modes of an `EIGRL` that gives a range and no number, which asks for all in the range.
const ALL_MODES: u32 = 100;
/// Relative difference under which two numbers of a deck are the same: a small field keeps six or
/// seven digits.
const SAME: f64 = 1e-5;

/// Something in the deck that the model does not hold.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unread {
    /// The entry or command, with what of it was not read when the rest was (`GRID CD`).
    pub entry: String,
    pub line: usize,
    /// It changes the stiffness, the mass, the supports or the loads.
    pub affects: bool,
}

/// A deck as a new model.
#[derive(Debug, Clone)]
pub struct Read {
    pub model: Model,
    /// The first [`MAX_UNREAD_SHOWN`], those that change the model first, then by line.
    pub unread: Vec<Unread>,
    pub unread_count: usize,
    /// Something not read changes the stiffness, mass, supports or loads.
    pub incomplete: bool,
    pub warnings: Vec<String>,
}

fn error(line: usize, message: impl Into<String>) -> Error {
    Error::Line { format: FORMAT, line, message: message.into() }
}

/// A model error at a line of the deck.
fn at<T>(line: usize, r: fieldcraft_model::Result<T>) -> Result<T> {
    r.map_err(|e| error(line, e.to_string()))
}

/// The numbers of the entries still to read whose name starts with `letters`: what stands for them
/// has no section, and the entry is listed.
/// Whether an entry `PARAM,name,value` can change the results. Those here cannot: output, printed checks, automatic
/// constraints of what has no stiffness, and what stops a solve that meets a singular matrix. `COUPMASS` has its own
/// warning. Any other, known or not, counts: `INREL` for one replaces the supports by inertia.
fn param_affects(name: &str, value: &str) -> bool {
    const HARMLESS: [&str; 14] = [
        "POST", "POSTEXT", "AUTOSPC", "COUPMASS", "GRDPNT", "PRGPST", "PRTMAXIM", "OGEOM", "OUNIT1", "OUNIT2", "USETPRT", "TINY", "MAXRATIO",
        "BAILOUT",
    ];
    if name.eq_ignore_ascii_case("WTMASS") {
        // It scales the masses.
        return !value.is_empty() && lex::real(value) != Some(1.0);
    }
    !HARMLESS.iter().any(|h| name.eq_ignore_ascii_case(h))
}

/// Property entries that are not read, of the elements that are.
const OTHER_PROPERTIES: [&str; 14] =
    ["PCOMP", "PCOMPG", "PCOMPS", "PCOMPLS", "PLSOLID", "PLPLANE", "PSHLN1", "PSHLN2", "PSLDN1", "PBCOMP", "PBMSECT", "PBRSECT", "PBEMN1", "PRODN1"];

fn numbers(by: &BTreeMap<&str, Vec<&Entry<'_>>>, letters: &str) -> BTreeSet<u32> {
    by.iter().filter(|(n, _)| n.starts_with(letters)).flat_map(|(_, l)| l).filter_map(|e| e.id(0).ok().flatten()).collect()
}

fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn length(a: Vec3) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn unit(a: Vec3) -> Option<Vec3> {
    let n = length(a);
    (n > 0.0 && n.is_finite()).then(|| a.map(|c| c / n))
}

fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= SAME * a.abs().max(b.abs())
}

/// Vectors compared by their bits, −0 as 0: equal values share a definition.
fn bits(v: Vec3) -> [u64; 3] {
    v.map(|c| (c + 0.0).to_bits())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Shape {
    Rectangular,
    Cylindrical,
    Spherical,
}

/// A coordinate system in the basic one: its origin and axes.
#[derive(Debug, Clone, Copy)]
struct System {
    shape: Shape,
    origin: Vec3,
    axes: [Vec3; 3],
}

impl System {
    const BASIC: System = System { shape: Shape::Rectangular, origin: [0.0; 3], axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] };

    /// A vector of rectangular components.
    fn vector(&self, v: Vec3) -> Vec3 {
        [0, 1, 2].map(|k| v[0] * self.axes[0][k] + v[1] * self.axes[1][k] + v[2] * self.axes[2][k])
    }

    /// A point of this system's coordinates: x, y, z; r, θ, z; or r, θ from the z axis, φ about it
    /// (degrees).
    fn point(&self, p: Vec3) -> Vec3 {
        let turn = |degrees: f64| (libm::sin(degrees.to_radians()), libm::cos(degrees.to_radians()));
        let local = match self.shape {
            Shape::Rectangular => p,
            Shape::Cylindrical => {
                let (s, c) = turn(p[1]);
                [p[0] * c, p[0] * s, p[2]]
            }
            Shape::Spherical => {
                let ((st, ct), (sp, cp)) = (turn(p[1]), turn(p[2]));
                [p[0] * st * cp, p[0] * st * sp, p[0] * ct]
            }
        };
        if self.origin == [0.0; 3] && self.axes == System::BASIC.axes {
            return local;
        }
        let v = self.vector(local);
        [0, 1, 2].map(|k| self.origin[k] + v[k])
    }
}

/// What a property entry says of its elements.
#[derive(Debug, Clone, Copy)]
enum Property {
    Solid { incompatible: Option<bool>, reduced: Option<bool> },
    Shell { thickness: f64 },
    Membrane { thickness: f64 },
    Beam { profile: BeamProfile, theory: BeamTheory },
    Rod { area: f64 },
}

/// An element entry, its nodes in the model's order.
struct Element {
    kind: ElementKind,
    nodes: Vec<u32>,
    property: u32,
    line: usize,
    /// A shell's offset from its nodes to its mid-surface.
    offset: f64,
    /// A beam's orientation vector or the grid it points to.
    toward: Option<Toward>,
}

#[derive(Clone, Copy)]
enum Toward {
    Vector(Vec3),
    Grid(u32),
}

/// The case control: its solution and its cases, each the set numbers it selects.
#[derive(Default)]
struct Cases {
    solution: Option<(u32, usize)>,
    /// What stands above the first subcase, which every one takes.
    common: Case,
    subcases: Vec<Case>,
}

#[derive(Debug, Default, Clone)]
struct Case {
    line: usize,
    id: u32,
    title: Option<String>,
    spc: Option<u32>,
    load: Option<u32>,
    method: Option<u32>,
}

/// Case control commands that only choose output or text, by their first four letters.
const OUTPUT_COMMANDS: [&str; 34] = [
    "TITL", "SUBT", "LABE", "ECHO", "DISP", "VECT", "PRES", "STRE", "STRA", "ELST", "SPCF", "MPCF", "OLOA", "FORC", "ELFO", "ESE", "EKE", "EDE",
    "GPFO", "GPST", "GPKE", "SET", "SETP", "LINE", "MAXL", "PAGE", "VELO", "ACCE", "SVEC", "MEFF", "NOUT", "WEIG", "SURF", "VOLU",
];

/// Bulk entries that change nothing in the runs read here.
const HARMLESS: [&str; 6] = ["MATS1", "TABLES1", "PLOTEL", "MATT1", "TABLEM1", "EIGR"];

struct Reader<'a> {
    model: Model,
    limits: Limits,
    /// Set members made so far.
    members: usize,
    /// Labels expanded from the cards' lists and ranges so far.
    expanded: usize,
    definitions: usize,
    names: BTreeMap<(&'a str, u32), &'a str>,
    systems: BTreeMap<u32, System>,
    unread: Vec<Unread>,
    warnings: Vec<String>,
}

/// Read a deck in the consistent units `units`, within `limits`.
pub fn read_limited(text: &str, units: Preset, limits: Limits) -> Result<Read> {
    if text.len() > MAX_INPUT_BYTES {
        return Err(Error::Limit(format!("the deck is larger than {MAX_INPUT_BYTES} bytes")));
    }
    // A tab moves to the next multiple of eight columns.
    if text.contains('\t') {
        return parse(&untabbed(text)?, units, limits);
    }
    parse(text, units, limits)
}

fn untabbed(text: &str) -> Result<String> {
    let extra = text.bytes().filter(|b| *b == b'\t').count().saturating_mul(7);
    if text.len().saturating_add(extra) > MAX_INPUT_BYTES {
        return Err(Error::Limit(format!("the deck is larger than {MAX_INPUT_BYTES} bytes with its tabs as spaces")));
    }
    let mut out = String::with_capacity(text.len() + extra);
    let mut column = 0usize;
    for c in text.chars() {
        match c {
            '\t' => {
                let to = (column / 8 + 1) * 8;
                out.extend(std::iter::repeat_n(' ', to - column));
                column = to;
            }
            '\n' => {
                out.push(c);
                column = 0;
            }
            _ => {
                out.push(c);
                column += 1;
            }
        }
    }
    Ok(out)
}

fn parse(text: &str, units: Preset, limits: Limits) -> Result<Read> {
    let is_begin = |l: &str| {
        let mut words = l.split_whitespace();
        words.next().is_some_and(|w| w.eq_ignore_ascii_case("BEGIN")) && words.next().is_some_and(|w| w.eq_ignore_ascii_case("BULK"))
    };
    // A file without `BEGIN BULK` is bulk data alone.
    let start = text.lines().position(is_begin).map(|i| i + 1);
    let mut r = Reader {
        model: Model::default(),
        limits,
        members: 0,
        expanded: 0,
        definitions: 0,
        names: BTreeMap::new(),
        systems: BTreeMap::new(),
        unread: Vec::new(),
        warnings: Vec::new(),
    };
    r.comments(text, units);
    let cases = match start {
        Some(n) => r.control((1usize..).zip(text.lines()).take(n.saturating_sub(1)))?,
        None => Cases::default(),
    };
    let bulk = entries((1usize..).zip(text.lines()).skip(start.unwrap_or(0)))?;
    let mut by: BTreeMap<&str, Vec<&Entry>> = BTreeMap::new();
    for e in &bulk {
        by.entry(e.name.as_ref()).or_default().push(e);
    }
    r.build(&mut by, cases)?;

    let system = DisplaySystem::new(units);
    let model = r.model.converted(&|q, v| system.to_si(q, v).ok())?;
    let (unread_count, incomplete) = (r.unread.len(), r.unread.iter().any(|u| u.affects));
    r.unread.sort_by(|a, b| (!a.affects, a.line).cmp(&(!b.affects, b.line)).then_with(|| a.entry.cmp(&b.entry)));
    r.unread.truncate(MAX_UNREAD_SHOWN);
    Ok(Read { model, unread: r.unread, unread_count, incomplete, warnings: r.warnings })
}

impl<'a> Reader<'a> {
    fn missed(&mut self, entry: impl Into<String>, line: usize, affects: bool) {
        self.unread.push(Unread { entry: entry.into(), line, affects });
    }

    fn warn(&mut self, text: impl Into<String>) {
        let text = text.into();
        if !self.warnings.contains(&text) {
            self.warnings.push(text);
        }
    }

    /// The names our writer leaves in comments (`$ material Steel: MAT1 1`), and its units.
    fn comments(&mut self, text: &'a str, units: Preset) {
        for line in text.lines() {
            let Some(c) = line.strip_prefix("$ ") else { continue };
            if let Some(given) = c.strip_prefix("units: ") {
                if given.trim() != units.label() {
                    self.warn(format!("the deck says its units are {}, and it was read in {}", given.trim(), units.label()));
                }
                continue;
            }
            let Some((what, rest)) =
                ["material ", "section ", "coupling ", "reference point ", "load "].iter().find_map(|w| Some((w.trim_end(), c.strip_prefix(*w)?)))
            else {
                continue;
            };
            let Some((name, entry)) = rest.split_once(": ") else { continue };
            let Some(id) = entry.split_whitespace().nth(1).and_then(|s| s.parse().ok()) else { continue };
            // The longest comment a line holds may be cut inside its number.
            if line.len() < 80 && fieldcraft_model::check_name(what, name).is_ok() {
                self.names.entry((what, id)).or_insert(name);
            }
        }
    }

    /// The deck's name for `what` number `id` or `fallback`, with a number after it when `taken`.
    fn name(&self, what: &str, id: u32, fallback: String, taken: impl Fn(&str) -> bool) -> String {
        let first = self.names.get(&(what, id)).map_or(fallback, |n| (*n).to_string());
        if !taken(&first) {
            return first;
        }
        (2u32..).map(|k| format!("{first}-{k}")).find(|n| !taken(n)).unwrap_or(first)
    }

    /// Count `more` expanded labels against the limit, before they are made.
    fn expand(&mut self, more: usize, line: usize) -> Result<()> {
        self.expanded = self.expanded.saturating_add(more);
        if self.expanded > self.limits.members {
            return Err(error(line, format!("the deck's lists and ranges hold more than {} labels", self.limits.members)));
        }
        Ok(())
    }

    /// [`Entry::labels`] within what is left of the deck's budget.
    fn labels(&mut self, e: &Entry<'_>, from: usize) -> Result<Vec<u32>> {
        let out = e.labels(from, self.limits.members.saturating_sub(self.expanded))?;
        self.expand(out.len(), e.line)?;
        Ok(out)
    }

    /// Count a definition and `members` of its set against the limits.
    fn count(&mut self, members: usize, line: usize) -> Result<()> {
        self.definitions += 1;
        if self.definitions > MAX_DEFINITIONS {
            return Err(error(line, format!("the deck needs more than {MAX_DEFINITIONS} sections, supports, loads and springs of its own")));
        }
        self.members = self.members.saturating_add(members);
        if self.members > self.limits.members {
            return Err(error(line, format!("the deck's sets hold more than {} members", self.limits.members)));
        }
        Ok(())
    }

    /// A new set named `name`, or `name-2` and so on when there is one.
    fn set(&mut self, name: &str, set: Set, line: usize) -> Result<String> {
        self.count(set.nodes.len() + set.elements.len() + set.faces.len(), line)?;
        let taken = |n: &str| self.model.sets().contains_key(n);
        let name = if taken(name) { (2u32..).map(|k| format!("{name}-{k}")).find(|n| !taken(n)).unwrap_or_default() } else { name.to_string() };
        at(line, self.model.add_set(&name, set))?;
        Ok(name)
    }

    /// The executive and case control sections.
    fn control(&mut self, lines: impl Iterator<Item = (usize, &'a str)>) -> Result<Cases> {
        let mut out = Cases::default();
        let mut executive = true;
        // A command goes on over the next line after a comma.
        let mut goes_on = false;
        for (number, whole) in lines {
            let text = whole.split('$').next().unwrap_or("").trim();
            if text.is_empty() {
                continue;
            }
            let capitals = upper(text);
            let is_text = ["TITL", "SUBT", "LABE"].iter().any(|w| capitals.starts_with(w));
            if std::mem::replace(&mut goes_on, !executive && !is_text && text.ends_with(',')) {
                continue;
            }
            if executive {
                let mut words = capitals.split([' ', ',', '=']).filter(|w| !w.is_empty());
                match words.next() {
                    Some("CEND") => executive = false,
                    Some("SOL") => {
                        let solution = match words.next() {
                            Some("101" | "SESTATIC" | "SESTATICS") => Some(101),
                            Some("103" | "SEMODES") => Some(103),
                            _ => None,
                        };
                        match solution {
                            Some(s) => out.solution = Some((s, number)),
                            None => self.missed(capitals.chars().take(40).collect::<String>(), number, true),
                        }
                    }
                    // Names, limits and files.
                    None | Some("ID" | "TIME" | "DIAG" | "NASTRAN" | "APP" | "INIT" | "ASSIGN" | "GEOMCHECK" | "ECHOON" | "ECHOOFF") => {}
                    Some(word) => self.missed(word.chars().take(20).collect::<String>(), number, true),
                }
                continue;
            }
            if capitals.starts_with("PARAM") {
                let mut words = capitals.split([',', '=', ' ']).filter(|w| !w.is_empty()).skip(1);
                let (name, value) = (words.next().unwrap_or(""), words.next().unwrap_or(""));
                self.missed("case control PARAM", number, param_affects(name, value));
                continue;
            }
            let (left, right) = capitals.split_once('=').map_or((capitals.as_ref(), ""), |(a, b)| (a.trim(), b.trim()));
            let key = left.split(['(', ' ']).next().unwrap_or("");
            // A command without `=` may give its value after a blank.
            let value = if right.is_empty() { left.split_once(' ').map_or("", |(_, v)| v.trim()) } else { right };
            if key == "SUBCASE" {
                if out.subcases.len() >= fieldcraft_model::steps::MAX_STEPS {
                    return Err(error(number, format!("more than {} subcases", fieldcraft_model::steps::MAX_STEPS)));
                }
                let id = value.parse().map_err(|_| error(number, "SUBCASE needs a number"))?;
                out.subcases.push(Case { line: number, id, ..out.common.clone() });
                continue;
            }
            let case = out.subcases.last_mut().unwrap_or(&mut out.common);
            let id = || {
                value
                    .parse::<u32>()
                    .map(Some)
                    .map_err(|_| error(number, format!("{key} = `{}` is not a set number", value.chars().take(20).collect::<String>())))
            };
            match key {
                "SPC" => case.spc = id()?,
                "LOAD" => case.load = id()?,
                "METHOD" => case.method = id()?,
                // In the deck's own letters.
                "SUBTITLE" => case.title = text.split_once('=').map(|(_, t)| t.trim().to_string()),
                // Plot requests, to the end.
                k if k.starts_with("OUTPUT") => break,
                k if OUTPUT_COMMANDS.contains(&k.get(..4).unwrap_or(k)) => {}
                k => {
                    let shown: String = k.chars().take(20).collect();
                    self.missed(format!("case control {shown}"), number, true);
                }
            }
        }
        Ok(out)
    }

    fn build(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>, cases: Cases) -> Result<()> {
        self.coordinate_systems(by)?;
        let (grids, permanent) = self.grids(by)?;
        let elements = self.elements(by)?;
        // A rigid element's independent grid is a reference point, unless an element holds it.
        let held: BTreeSet<u32> = elements.values().flat_map(|e| e.nodes.iter().copied()).collect();
        let points = self.reference_points(by, &grids, &held)?;
        for (label, xyz) in &grids {
            if !points.contains_key(label) {
                self.model.set_node(*label, *xyz)?;
            }
        }
        for (label, e) in &elements {
            progress::check()?;
            at(e.line, self.model.set_element(*label, e.kind, e.nodes.clone()))?;
        }
        self.sections(by, &grids, &elements)?;
        let beams: BTreeSet<u32> = elements.values().filter(|e| e.kind.is_beam()).flat_map(|e| e.nodes.iter().copied()).collect();
        // A flat model of membranes is held in its plane, where a beam also bends out of it unless
        // its grids hold components 3 to 5 (as our writer's do).
        let planar = self.model.sections().values().any(|s| matches!(s.kind, SectionKind::PlaneStress { .. }));
        let free = beams.iter().any(|g| permanent.get(g).is_none_or(|(mask, _)| mask & 0b01_1100 != 0b01_1100));
        if planar
            && free
            && let Some(beam) = elements.values().find(|e| e.kind.is_beam())
        {
            self.missed("beams' motion out of the plane of a flat membrane model", beam.line, true);
        }
        self.rigid_elements(by, &points)?;
        self.masses(by, &grids, &points)?;
        self.springs(by, &points)?;
        let supports = self.supports(by, &grids, &points, &permanent, &beams)?;
        let loads = self.loads(by, &grids, &points, &cases)?;
        self.steps(by, cases, &supports, &loads)?;
        for (name, list) in by.iter() {
            for e in list {
                let affects = if *name == "PARAM" { param_affects(e.text(0), e.text(1)) } else { !HARMLESS.contains(name) };
                // Output and solution settings that every deck has are no news.
                let usual = *name == "PARAM" && ["POST", "AUTOSPC", "COUPMASS", "GRDPNT", "PRGPST", "WTMASS"].iter().any(|p| e.is(0, p));
                if affects || !usual {
                    let what = if *name == "PARAM" { format!("PARAM {}", e.text(0)) } else { (*name).chars().take(20).collect() };
                    self.missed(what, e.line, affects);
                }
            }
        }
        Ok(())
    }

    /// `CORD2R`, `CORD2C` and `CORD2S`, resolved from the basic system outwards.
    fn coordinate_systems(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>) -> Result<()> {
        let mut raw: BTreeMap<u32, (Shape, &Entry)> = BTreeMap::new();
        for (name, shape) in [("CORD2R", Shape::Rectangular), ("CORD2C", Shape::Cylindrical), ("CORD2S", Shape::Spherical)] {
            for e in by.remove(name).unwrap_or_default() {
                let id = e.need_id(0)?;
                if raw.insert(id, (shape, e)).is_some() {
                    return Err(error(e.line, format!("coordinate system {id} is defined twice")));
                }
            }
        }
        for &first in raw.keys() {
            // The systems this one stands on that are not known yet, the nearest first.
            let mut chain: Vec<u32> = Vec::new();
            let mut seen = BTreeSet::new();
            let mut next = Some(first);
            while let Some(id) = next.filter(|id| !self.systems.contains_key(id)) {
                let Some((_, e)) = raw.get(&id) else {
                    let line = chain.last().and_then(|c| raw.get(c)).map_or(0, |(_, e)| e.line);
                    return Err(error(line, format!("coordinate system {id} is not in the deck")));
                };
                if !seen.insert(id) {
                    return Err(error(e.line, format!("coordinate system {id} is defined in itself, through others or directly")));
                }
                chain.push(id);
                next = e.id(1)?;
            }
            for id in chain.into_iter().rev() {
                let Some((shape, e)) = raw.get(&id) else { continue };
                let base = self.system(e.id(1)?, e.line)?;
                let [a, b, c] = [base.point(e.vector(2)?), base.point(e.vector(5)?), base.point(e.vector(8)?)];
                let axes = unit(sub(b, a)).and_then(|z| {
                    let y = unit(cross(z, sub(c, a)))?;
                    Some([cross(y, z), y, z])
                });
                let axes = axes.ok_or_else(|| error(e.line, format!("coordinate system {id}: its three points lie on one line")))?;
                self.systems.insert(id, System { shape: *shape, origin: a, axes });
            }
        }
        Ok(())
    }

    /// A coordinate system by number, the basic one for none.
    fn system(&self, id: Option<u32>, line: usize) -> Result<System> {
        match id {
            None => Ok(System::BASIC),
            Some(id) => self.systems.get(&id).copied().ok_or_else(|| error(line, format!("coordinate system {id} is not in the deck"))),
        }
    }

    /// The grids' positions, and their permanent constraints.
    #[allow(clippy::type_complexity)]
    fn grids(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>) -> Result<(BTreeMap<u32, Vec3>, BTreeMap<u32, (u8, usize)>)> {
        let list = by.remove("GRID").unwrap_or_default();
        if list.len() > self.limits.nodes {
            return Err(Error::Limit(format!("the deck has {} grids, over the limit of {}", list.len(), self.limits.nodes)));
        }
        let mut out = BTreeMap::new();
        let mut permanent = BTreeMap::new();
        for (count, e) in list.into_iter().enumerate() {
            if count.is_multiple_of(1024) {
                progress::check()?;
            }
            let id = e.need_id(0)?;
            let xyz = self.system(e.id(1)?, e.line)?.point(e.vector(2)?);
            if !xyz.iter().all(|c| c.is_finite()) {
                return Err(error(e.line, format!("grid {id} has no finite position")));
            }
            if out.insert(id, xyz).is_some() {
                return Err(error(e.line, format!("grid {id} is defined twice")));
            }
            // Its displacements in a system of its own (−1: a fluid point).
            if !matches!(e.int(5)?, None | Some(0)) {
                self.missed("GRID CD", e.line, true);
            }
            if !matches!(e.int(6)?, None | Some(0)) {
                permanent.insert(id, (e.components(6)?, e.line));
            }
        }
        Ok((out, permanent))
    }

    fn elements(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>) -> Result<BTreeMap<u32, Element>> {
        use ElementKind as K;
        // Each entry's kinds by their grid counts, and whether it is a shell or a line.
        let table: [(&str, &[ElementKind]); 11] = [
            ("CTETRA", &[K::Tet4, K::Tet10]),
            ("CPENTA", &[K::Wedge6]),
            ("CPYRAM", &[K::Pyramid5, K::Pyramid13]),
            ("CHEXA", &[K::Hex8, K::Hex20]),
            ("CTRIA3", &[K::Tri3]),
            ("CQUAD4", &[K::Quad4]),
            ("CTRIA6", &[K::Tri6]),
            ("CQUAD8", &[K::Quad8]),
            ("CBAR", &[K::Beam2]),
            ("CBEAM", &[K::Beam2]),
            ("CROD", &[K::Rod2]),
        ];
        let mut out: BTreeMap<u32, Element> = BTreeMap::new();
        for (name, kinds) in table {
            for (count, e) in by.remove(name).unwrap_or_default().into_iter().enumerate() {
                if count.is_multiple_of(1024) {
                    progress::check()?;
                }
                let label = e.need_id(0)?;
                // A blank property number is the element's own.
                let property = e.id(1)?.unwrap_or(label);
                let largest = kinds.last().map_or(0, |k| k.node_count());
                let solid = kinds.first().is_some_and(|k| k.dimension() == 3);
                let count = if solid { e.len().saturating_sub(2) } else { largest };
                let Some(kind) = kinds.iter().copied().find(|k| k.node_count() == count) else {
                    self.missed(format!("{name} with {count} grids"), e.line, true);
                    continue;
                };
                let given = (0..count).map(|i| e.id(2 + i)).collect::<Result<Vec<_>>>()?;
                let Some(given) = given.into_iter().collect::<Option<Vec<u32>>>() else {
                    // Mid-side grids may be left out one by one.
                    self.missed(format!("{name} without all its grids"), e.line, true);
                    continue;
                };
                // `order` gives the model's place of each Nastran position.
                let mut nodes = vec![0u32; count];
                for (place, node) in super::order(kind).iter().zip(&given) {
                    if let Some(n) = nodes.get_mut(*place) {
                        *n = *node;
                    }
                }
                let mut element = Element { kind, nodes, property, line: e.line, offset: 0.0, toward: None };
                if kind.is_beam() {
                    if (8..16).any(|i| !e.real(i).is_ok_and(|v| v.is_none_or(|v| v == 0.0))) || !(e.is_blank(7) || e.is(7, "GGG")) {
                        self.missed(format!("{name} pin flags and offsets"), e.line, true);
                    }
                    // A whole number is a grid, unless a second component follows it.
                    let grid = e.text(4).bytes().all(|b| b.is_ascii_digit()) && !e.is_blank(4) && e.is_blank(5) && e.is_blank(6);
                    element.toward = Some(if grid { Toward::Grid(e.need_id(4)?) } else { Toward::Vector(e.vector(4)?) });
                } else if kind.dimension() == 2 {
                    // The offset, and the first of the corner thicknesses with their count.
                    let (offset, corners) = match kind {
                        K::Tri3 => (6, 10..13),
                        K::Quad4 => (7, 10..14),
                        K::Tri6 => (9, 10..13),
                        _ => (15, 10..14),
                    };
                    element.offset = e.real_or(offset, 0.0)?;
                    if corners.into_iter().any(|i| !e.is_blank(i)) {
                        self.missed(format!("{name} corner thicknesses"), e.line, true);
                    }
                }
                if out.len() >= self.limits.elements {
                    return Err(Error::Limit(format!("the deck has more than {} elements", self.limits.elements)));
                }
                if out.insert(label, element).is_some() {
                    return Err(error(e.line, format!("element {label} is defined twice")));
                }
            }
        }
        Ok(out)
    }

    /// The independent grids of `RBE2` and the dependent ones of `RBE3` that no element holds, as
    /// reference points by label.
    fn reference_points(
        &mut self,
        by: &BTreeMap<&str, Vec<&Entry<'_>>>,
        grids: &BTreeMap<u32, Vec3>,
        held: &BTreeSet<u32>,
    ) -> Result<BTreeMap<u32, String>> {
        let mut out = BTreeMap::new();
        for (name, field) in [("RBE2", 1), ("RBE3", 2)] {
            for e in by.get(name).into_iter().flatten() {
                let label = e.need_id(field)?;
                let xyz = *grids.get(&label).ok_or_else(|| error(e.line, format!("{name}: grid {label} is not in the deck")))?;
                if held.contains(&label) || out.contains_key(&label) {
                    continue;
                }
                let name = self.name("reference point", label, format!("GRID-{label}"), |n| self.model.reference_points().contains_key(n));
                at(e.line, self.model.add_reference_point(&name, ReferencePoint { xyz, label }))?;
                out.insert(label, name);
            }
        }
        Ok(out)
    }

    /// The `MAT1` materials, by number.
    fn materials(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>) -> Result<BTreeMap<u32, String>> {
        let mut out = BTreeMap::new();
        for e in by.remove("MAT1").unwrap_or_default() {
            let id = e.need_id(0)?;
            // Two of E, G and ν give the third.
            let (young, shear, poisson) = (e.real(1)?, e.real(2)?, e.real(3)?);
            let (young, poisson) = match (young, shear, poisson) {
                (Some(e), None, Some(nu)) => (e, nu),
                (Some(e), Some(g), None) if g != 0.0 => (e, e / (2.0 * g) - 1.0),
                (None, Some(g), Some(nu)) => (2.0 * g * (1.0 + nu), nu),
                (Some(young), Some(g), Some(nu)) => {
                    if !same(young, 2.0 * g * (1.0 + nu)) {
                        self.missed("MAT1 G", e.line, true);
                    }
                    (young, nu)
                }
                _ => return Err(error(e.line, format!("MAT1 {id} needs two of E, G and NU"))),
            };
            if e.real(5)?.is_some_and(|a| a != 0.0) || e.real(7)?.is_some_and(|d| d != 0.0) {
                self.missed("MAT1 expansion and damping", e.line, false);
            }
            let density = e.real(4)?.filter(|rho| *rho != 0.0);
            let name = self.name("material", id, format!("MAT1-{id}"), |n| self.model.materials().contains_key(n));
            let material = Material { elastic: Some(Elastic::Isotropic { young, poisson }), density, ..Material::default() };
            at(e.line, self.model.add_material(&name, material))?;
            if out.insert(id, name).is_some() {
                return Err(error(e.line, format!("material {id} is defined twice")));
            }
        }
        Ok(out)
    }

    /// A property entry's meaning, or `None` when part of it has none here.
    fn property(&mut self, e: &Entry<'_>) -> Result<Option<Property>> {
        let zero = |i: usize| -> Result<bool> { Ok(e.real(i)?.is_none_or(|v| v == 0.0)) };
        let positive = |i: usize| -> Result<f64> {
            let v = e.need_real(i)?;
            if v > 0.0 { Ok(v) } else { Err(error(e.line, format!("{}: field {} must be above 0", e.name, i + 2))) }
        };
        Ok(match e.name.as_ref() {
            "PSOLID" => {
                if !(e.is_blank(6) || e.is(6, "SMECH")) {
                    return Ok(None);
                }
                let (network, scheme) = (e.text(3), e.text(5));
                let any = |text: &str, words: &[&str]| words.iter().any(|w| text.eq_ignore_ascii_case(w));
                if any(scheme, &["REDUCED", "0"]) && !any(network, &["", "BUBBLE", "0"]) {
                    self.missed("PSOLID reduced shear integration (read as the standard one)", e.line, true);
                }
                let reduced = match network {
                    "2" => Some(true),
                    "3" => Some(false),
                    n if any(n, &["TWO"]) => Some(true),
                    n if any(n, &["THREE"]) => Some(false),
                    n if any(n, &["", "BUBBLE", "0"]) => None,
                    _ => return Ok(None),
                };
                Some(Property::Solid { incompatible: any(network, &["BUBBLE", "0"]).then_some(true), reduced })
            }
            "PSHELL" => {
                let thickness = positive(2)?;
                // MID2 of −1 is plane strain.
                if e.int(3)?.is_some_and(|m| m < 0) {
                    return Ok(None);
                }
                let (membrane, bending, shear) = (e.id(1)?, e.id(3)?, e.id(5)?);
                let whole =
                    e.real(4)?.is_none_or(|v| same(v, 1.0)) && e.real(6)?.is_none_or(|v| same(v, 5.0 / 6.0)) && zero(7)? && e.id(10)?.is_none();
                match (membrane, bending) {
                    (Some(_), None) if zero(7)? => Some(Property::Membrane { thickness }),
                    (Some(m), Some(b)) if m == b && whole && shear.is_none_or(|s| s == m) => {
                        if shear.is_none() {
                            // Nastran leaves the flexibility out; the shells here have it.
                            self.missed("PSHELL without MID3 (no transverse shear flexibility)", e.line, true);
                        }
                        Some(Property::Shell { thickness })
                    }
                    _ => None,
                }
            }
            "PROD" => {
                let area = positive(2)?;
                (zero(3)? && zero(5)?).then_some(Property::Rod { area })
            }
            "PBAR" => {
                let (area, i1, i2, torsion) = (positive(2)?, positive(3)?, positive(4)?, positive(5)?);
                let factors = (e.real(16)?.filter(|k| *k != 0.0), e.real(17)?.filter(|k| *k != 0.0));
                let general = |k1: f64, k2: f64| BeamProfile::General { area, iy: i1, iz: i2, torsion, shear_y: k2 * area, shear_z: k1 * area };
                match factors {
                    _ if !(zero(6)? && zero(18)?) => None,
                    (None, None) => Some(Property::Beam { profile: general(1.0, 1.0), theory: BeamTheory::EulerBernoulli }),
                    (Some(k1), Some(k2)) if k1 > 0.0 && k2 > 0.0 => Some(Property::Beam { profile: general(k1, k2), theory: BeamTheory::Timoshenko }),
                    _ => None,
                }
            }
            "PBEAM" => {
                let (area, i1, i2, torsion) = (positive(2)?, positive(3)?, positive(4)?, positive(6)?);
                let mut uniform = zero(5)? && zero(7)?;
                // End B, when it is given, must be end A again; with its stress points it takes a
                // line more.
                // The station's line follows end A's stress points, which may be left out.
                let station = |i: usize| e.text(i).starts_with(|c: char| c.is_ascii_alphabetic());
                let s = if station(8) { 8 } else { 16 };
                let mut k = 16;
                if station(s) {
                    uniform &= e.real(s + 1)?.is_some_and(|x| same(x, 1.0)) && zero(s + 5)? && zero(s + 7)?;
                    for (i, a) in [(s + 2, area), (s + 3, i1), (s + 4, i2), (s + 6, torsion)] {
                        uniform &= e.real(i)?.is_none_or(|v| same(v, a));
                    }
                    k = if e.is(s, "YES") { s + 16 } else { s + 8 };
                }
                // Stations between the ends: a beam that varies.
                if station(k) {
                    return Ok(None);
                }
                let (k1, k2) = (e.real_or(k, 1.0)?, e.real_or(k + 1, 1.0)?);
                let rest = (k + 2..e.len()).map(&zero).collect::<Result<Vec<_>>>();
                uniform &= rest.is_ok_and(|r| r.into_iter().all(|z| z)) && k1 >= 0.0 && k2 >= 0.0 && (k1 > 0.0) == (k2 > 0.0);
                // No shear factor: no shear flexibility.
                let (theory, [k1, k2]) = if k1 > 0.0 { (BeamTheory::Timoshenko, [k1, k2]) } else { (BeamTheory::EulerBernoulli, [1.0; 2]) };
                let profile = BeamProfile::General { area, iy: i1, iz: i2, torsion, shear_y: k2 * area, shear_z: k1 * area };
                uniform.then_some(Property::Beam { profile, theory })
            }
            "PBARL" | "PBEAML" => {
                let d = |i: usize| positive(8 + i);
                let shape = upper(e.text(3));
                let (count, profile) = match shape.as_ref() {
                    "BAR" => (2, Some(BeamProfile::Rectangle { width: d(0)?, height: d(1)? })),
                    "ROD" => (1, Some(BeamProfile::Circle { radius: d(0)? })),
                    "TUBE" => {
                        let (outer, inner) = (d(0)?, e.real_or(9, 0.0)?);
                        (
                            2,
                            Some(if inner > 0.0 {
                                BeamProfile::Pipe { radius: outer, thickness: outer - inner }
                            } else {
                                BeamProfile::Circle { radius: outer }
                            }),
                        )
                    }
                    "I" => {
                        let [height, bottom, top, web, low, high] = [d(0)?, d(1)?, d(2)?, d(3)?, d(4)?, d(5)?];
                        (6, (same(bottom, top) && same(low, high)).then_some(BeamProfile::I { height, width: bottom, web, flange: low }))
                    }
                    "BOX" => {
                        let [width, height, level, upright] = [d(0)?, d(1)?, d(2)?, d(3)?];
                        (4, same(level, upright).then_some(BeamProfile::Box { width, height, thickness: level }))
                    }
                    _ => return Ok(None),
                };
                // After the dimensions: a mass per length, then the stations of a tapered beam.
                if !e.ends_at(8 + count) && !(zero(8 + count)? && e.ends_at(9 + count)) {
                    return Ok(None);
                }
                profile.map(|profile| Property::Beam { profile, theory: BeamTheory::Timoshenko })
            }
            _ => None,
        })
    }

    /// Materials, properties and the sections of their elements.
    fn sections(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>, grids: &BTreeMap<u32, Vec3>, elements: &BTreeMap<u32, Element>) -> Result<()> {
        let materials = self.materials(by)?;
        let other_materials = numbers(by, "MAT");
        let mut properties: BTreeMap<u32, (Option<Property>, Option<u32>, usize)> = BTreeMap::new();
        for name in ["PSOLID", "PSHELL", "PROD", "PBAR", "PBEAM", "PBARL", "PBEAML"] {
            for e in by.remove(name).unwrap_or_default() {
                let id = e.need_id(0)?;
                // A PSHELL of bending alone has no MID1: it is not read, like its other forms.
                let material = if name == "PSHELL" { e.id(1)? } else { Some(e.need_id(1)?) };
                let mut property = self.property(e)?;
                if let Some(material) = material
                    && !materials.contains_key(&material)
                {
                    if !other_materials.contains(&material) {
                        return Err(error(e.line, format!("{name} {id}: material {material} is not in the deck")));
                    }
                    property = None;
                }
                if property.is_none() {
                    self.missed(name, e.line, true);
                }
                if properties.insert(id, (property, material, e.line)).is_some() {
                    return Err(error(e.line, format!("property {id} is defined twice")));
                }
            }
        }
        let other_properties: BTreeSet<u32> = OTHER_PROPERTIES.iter().flat_map(|name| numbers(by, name)).collect();

        // A flat model of membranes, with beams and rods in its plane.
        let flat = grids.values().all(|p| p[2] == 0.0)
            && elements.values().all(|e| {
                matches!(properties.get(&e.property), Some((Some(Property::Membrane { .. } | Property::Beam { .. } | Property::Rod { .. }), ..)))
            });
        // The elements of each property, apart where its section differs: by formulation, offset.
        let mut groups: BTreeMap<(u32, u64), (SectionKind, Formulation, usize, Vec<u32>)> = BTreeMap::new();
        let mut orientations: BTreeMap<u32, Vec3> = BTreeMap::new();
        for (label, e) in elements {
            let Some((property, _, line)) = properties.get(&e.property) else {
                if other_properties.contains(&e.property) {
                    continue;
                }
                return Err(error(e.line, format!("element {label}: property {} is not in the deck", e.property)));
            };
            let Some(property) = property else { continue };
            let mut formulation = Formulation::default();
            let (tag, kind) = match (*property, e.kind.dimension()) {
                (Property::Solid { incompatible, reduced }, 3) => {
                    let tag = match e.kind {
                        // Blank is the entry's default, the bubble functions.
                        ElementKind::Hex8 if incompatible == Some(true) || reduced.is_none() => {
                            formulation.incompatible_modes = true;
                            2
                        }
                        ElementKind::Hex20 if reduced == Some(true) => {
                            formulation.integration = Integration::Reduced;
                            1
                        }
                        _ => 0,
                    };
                    (tag, SectionKind::Solid {})
                }
                (Property::Shell { thickness }, 2) => {
                    let offset = if e.offset == 0.0 { 0.0 } else { -e.offset / thickness };
                    (offset.to_bits(), SectionKind::Shell { thickness, offset, points: 5 })
                }
                (Property::Membrane { thickness }, 2) if flat && e.offset == 0.0 => (0, SectionKind::PlaneStress { thickness }),
                (Property::Beam { profile, theory }, 1) if e.kind.is_beam() => {
                    let place = |n: usize| e.nodes.get(n).and_then(|l| grids.get(l)).copied();
                    let (Some(a), Some(b)) = (place(0), place(1)) else {
                        return Err(error(e.line, format!("element {label}: one of its grids is not in the deck")));
                    };
                    let v = match e.toward {
                        Some(Toward::Grid(g)) => {
                            sub(*grids.get(&g).ok_or_else(|| error(e.line, format!("element {label}: grid {g} is not in the deck")))?, a)
                        }
                        Some(Toward::Vector(v)) => v,
                        None => [0.0; 3],
                    };
                    let orientation = unit(sub(b, a)).and_then(|t| unit(cross(unit(v)?, t)));
                    let orientation =
                        orientation.ok_or_else(|| error(e.line, format!("element {label}: its orientation vector is zero or along the beam")))?;
                    orientations.insert(*label, orientation);
                    formulation.beam_theory = theory;
                    (0, SectionKind::Beam { profile, orientation })
                }
                (Property::Rod { area }, 1) if !e.kind.is_beam() => (0, SectionKind::Rod { area }),
                (Property::Membrane { .. }, 2) => {
                    self.missed("PSHELL of a membrane alone, outside a flat model", *line, true);
                    continue;
                }
                _ => return Err(error(e.line, format!("element {label} ({}) cannot have property {}", e.kind.name(), e.property))),
            };
            groups.entry((e.property, tag)).or_insert_with(|| (kind, formulation, *line, Vec::new())).3.push(*label);
        }
        for ((property, _), (kind, formulation, line, members)) in groups {
            let material = properties.get(&property).and_then(|p| p.1).and_then(|m| materials.get(&m)).cloned().unwrap_or_default();
            let name = self.name("section", property, format!("P-{property}"), |n| self.model.sections().contains_key(n));
            for label in &members {
                if let (Some(o), SectionKind::Beam { orientation, .. }) = (orientations.get(label), &kind)
                    && o != orientation
                {
                    at(line, self.model.set_beam_orientation(*label, *o))?;
                }
            }
            let set = self.set(&name, Set { elements: members, ..Set::default() }, line)?;
            at(line, self.model.add_section(&name, Section { set, material, kind, formulation, reference_point: None }))?;
        }
        Ok(())
    }

    /// `RBE2`, and `RBE3` with one weight for every grid.
    fn rigid_elements(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>, points: &BTreeMap<u32, String>) -> Result<()> {
        for name in ["RBE2", "RBE3"] {
            for e in by.remove(name).unwrap_or_default() {
                let id = e.need_id(0)?;
                let rigid = name == "RBE2";
                let Some(point) = points.get(&e.need_id(if rigid { 1 } else { 2 })?).cloned() else {
                    self.missed(format!("{name} on a grid of an element"), e.line, true);
                    continue;
                };
                let dofs = Dofs::from_bits(e.components(if rigid { 2 } else { 3 })?);
                // A real number ends the grids: an expansion coefficient, or the next weight.
                let from = if rigid { 3 } else { 6 };
                let end = (from..e.len())
                    .find(|&i| e.text(i).contains('.') || e.text(i).starts_with(|c: char| c.is_ascii_alphabetic()) && !e.is(i, "THRU"));
                let plain = match end {
                    None => true,
                    Some(i) => rigid && e.ends_at(i + 1) && e.real(i).is_ok_and(|a| a == Some(0.0)),
                };
                let weighted = !rigid && !(e.components(5)? == 0b111 && e.need_real(4)? > 0.0);
                if !plain || weighted {
                    self.missed(name, e.line, true);
                    continue;
                }
                let mut grids = e.clone();
                grids.fields.truncate(end.unwrap_or(usize::MAX));
                let mut nodes = self.labels(&grids, from)?;
                nodes.sort_unstable();
                nodes.dedup();
                if nodes.is_empty() || nodes.iter().any(|n| points.contains_key(n)) {
                    self.missed(format!("{name} between points"), e.line, true);
                    continue;
                }
                let kind = if rigid { CouplingKind::Kinematic } else { CouplingKind::Distributing };
                let coupling = self.name("coupling", id, format!("{name}-{id}"), |n| self.model.couplings().contains_key(n));
                let set = self.nodes(&coupling, nodes, e.line)?;
                at(e.line, self.model.add_coupling(&coupling, Coupling { reference_point: point, set, kind, dofs }))?;
            }
        }
        Ok(())
    }

    /// A set of nodes that are in the model.
    fn nodes(&mut self, name: &str, nodes: Vec<u32>, line: usize) -> Result<String> {
        if let Some(n) = nodes.iter().find(|n| self.model.node(**n).is_none()) {
            return Err(error(line, format!("grid {n} is not in the deck")));
        }
        self.set(name, Set { nodes, ..Set::default() }, line)
    }

    /// One grid as a target: its reference point, or a set of it alone.
    fn target(&mut self, name: &str, grid: u32, points: &BTreeMap<u32, String>, line: usize) -> Result<Target> {
        match points.get(&grid) {
            Some(p) => Ok(Target::ReferencePoint(p.clone())),
            None => Ok(Target::Set(self.nodes(name, vec![grid], line)?)),
        }
    }

    /// `CONM2` at its grid, and `CONM1` of a mass and an inertia about it.
    fn masses(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>, grids: &BTreeMap<u32, Vec3>, points: &BTreeMap<u32, String>) -> Result<()> {
        for name in ["CONM1", "CONM2"] {
            for e in by.remove(name).unwrap_or_default() {
                let id = e.need_id(0)?;
                let m = |i: usize| e.real_or(i, 0.0);
                let system = e.int(2)?;
                let turned = !matches!(system, None | Some(0));
                // With CID -1, CONM2's X is the centre of gravity itself in the basic system,
                // and the inertia is in that system.
                let basic = name == "CONM2" && system == Some(-1);
                let (mass, inertia, whole) = if name == "CONM1" {
                    // The lower triangle, row by row: M11; M21, M22; …; M61 … M66.
                    let coupled = [4, 6, 7, 9, 10, 11, 13, 14, 15, 18, 19, 20].iter().map(|&i| m(i)).collect::<Result<Vec<_>>>()?;
                    let mass = [m(3)?, m(5)?, m(8)?];
                    // The rotations' block is the inertia tensor.
                    (mass, [m(12)?, m(17)?, m(23)?, m(16)?, m(21)?, m(22)?], coupled.iter().all(|c| *c == 0.0) && !turned)
                } else {
                    // The products of inertia enter the mass matrix with a minus sign.
                    let j = [m(8)?, m(10)?, m(13)?, 0.0 - m(9)?, 0.0 - m(11)?, 0.0 - m(12)?];
                    let x = e.vector(4)?;
                    let at_grid = if basic { grids.get(&e.need_id(1)?).is_some_and(|p| (0..3).all(|k| same(x[k], p[k]))) } else { x == [0.0; 3] };
                    ([m(3)?; 3], j, at_grid && (basic || !turned || j.iter().all(|c| *c == 0.0)))
                };
                if !whole {
                    self.missed(name, e.line, true);
                    continue;
                }
                let any = |v: &[f64]| v.iter().any(|c| *c != 0.0);
                if !any(&mass) && !any(&inertia) {
                    continue;
                }
                let own = format!("{name}-{id}");
                let target = self.target(&own, e.need_id(1)?, points, e.line)?;
                let isotropic = mass[0] == mass[1] && mass[1] == mass[2];
                let mass = any(&mass).then_some(if isotropic { Mass::Isotropic(mass[0]) } else { Mass::Directional(mass) });
                at(e.line, self.model.add_mass(&own, PointMass { target, mass, inertia: any(&inertia).then_some(inertia) }))?;
            }
        }
        Ok(())
    }

    /// `CELAS2` and `CDAMP2` along one component.
    fn springs(&mut self, by: &mut BTreeMap<&str, Vec<&Entry<'_>>>, points: &BTreeMap<u32, String>) -> Result<()> {
        for name in ["CELAS2", "CDAMP2"] {
            for e in by.remove(name).unwrap_or_default() {
                let id = e.need_id(0)?;
                let value = e.need_real(1)?;
                let end = |g: usize| -> Result<Option<(u32, u8)>> { e.id(g)?.map(|n| Ok((n, e.components(g + 1)?))).transpose() };
                let (first, second) = match (end(2)?, end(4)?) {
                    (Some(a), b) => (a, b),
                    (None, Some(b)) => (b, None),
                    (None, None) => return Err(error(e.line, format!("{name} {id} has no grid"))),
                };
                let one = first.1.count_ones() == 1 && second.is_none_or(|s| s.1 == first.1);
                let damped = name == "CELAS2" && e.real(6)?.is_some_and(|g| g != 0.0);
                if damped {
                    self.missed("CELAS2 GE", e.line, false);
                }
                if !one || value <= 0.0 {
                    self.missed(name, e.line, true);
                    continue;
                }
                let own = format!("{name}-{id}");
                let direction = Direction::Dof(first.1.trailing_zeros() as u8 + 1);
                let a = self.target(&own, first.0, points, e.line)?;
                let b = second.map(|s| self.target(&format!("{own}-b"), s.0, points, e.line)).transpose()?;
                let spring = if name == "CELAS2" {
                    Spring::Spring { first: a, second: b, direction, stiffness: value }
                } else {
                    Spring::Dashpot { first: a, second: b, direction, coefficient: value }
                };
                at(e.line, self.model.add_spring(&own, spring))?;
            }
        }
        Ok(())
    }

    /// The boundary conditions of each `SPC` set, those of the grids' permanent constraints under
    /// `None`.
    fn supports(
        &mut self,
        by: &mut BTreeMap<&str, Vec<&Entry<'_>>>,
        grids: &BTreeMap<u32, Vec3>,
        points: &BTreeMap<u32, String>,
        permanent: &BTreeMap<u32, (u8, usize)>,
        beams: &BTreeSet<u32>,
    ) -> Result<BTreeMap<Option<u32>, Vec<String>>> {
        type Values = [Option<f64>; 6];
        let planar = self.model.sections().values().any(|s| matches!(s.kind, SectionKind::PlaneStress { .. }));
        // Each set: its first line, and its grids' values.
        let mut sets: BTreeMap<Option<u32>, (usize, BTreeMap<u32, Values>)> = BTreeMap::new();
        let mut hold = |this: &mut Self, set: Option<u32>, line: usize, grid: u32, mask: u8, value: f64| -> Result<()> {
            if !grids.contains_key(&grid) {
                return Err(error(line, format!("grid {grid} is not in the deck")));
            }
            let entry = sets.entry(set).or_insert_with(|| (line, BTreeMap::new()));
            // A flat model has no motion out of its plane to hold; all six is a clamp.
            let mask = if planar && value == 0.0 && mask != 0b11_1111 { mask & 0b10_0011 } else { mask };
            if mask == 0 {
                return Ok(());
            }
            for (k, slot) in entry.1.entry(grid).or_insert([None; 6]).iter_mut().enumerate().filter(|(k, _)| mask & (1u8 << *k) != 0) {
                if slot.is_some_and(|had| had != value) {
                    this.missed(format!("a second value of grid {grid} component {}", k + 1), line, true);
                } else {
                    *slot = Some(value);
                }
            }
            Ok(())
        };
        for (grid, (mask, line)) in permanent {
            // The writer's flat models hold the rotation of every grid without a beam. A beam's
            // grid and a reference point can turn, so theirs is a support.
            if !(planar && mask & 0b10_0011 == 0b10_0000 && !beams.contains(grid) && !points.contains_key(grid)) {
                hold(self, None, *line, *grid, *mask, 0.0)?;
            }
        }
        for e in by.remove("SPC1").unwrap_or_default() {
            let (set, mask) = (e.need_id(0)?, e.components(1)?);
            for grid in self.labels(e, 2)? {
                hold(self, Some(set), e.line, grid, mask, 0.0)?;
            }
        }
        for e in by.remove("SPC").unwrap_or_default() {
            let set = e.need_id(0)?;
            for i in [1, 4] {
                if let Some(grid) = e.id(i)? {
                    hold(self, Some(set), e.line, grid, e.components(i + 1)?, e.real_or(i + 2, 0.0)?)?;
                }
            }
        }
        let mut out: BTreeMap<Option<u32>, Vec<String>> = BTreeMap::new();
        for (set, (line, values)) in sets {
            // Grids with the same values share a condition; a reference point has its own.
            let mut alike: BTreeMap<(Option<u32>, [Option<u64>; 6]), (Values, Vec<u32>)> = BTreeMap::new();
            for (grid, v) in values {
                let key = v.map(|c| c.map(|c| (c + 0.0).to_bits()));
                alike.entry((points.contains_key(&grid).then_some(grid), key)).or_insert_with(|| (v, Vec::new())).1.push(grid);
            }
            // A set may hold nothing that moves.
            out.entry(set).or_default();
            let own = set.map_or("GRID-PS".to_string(), |s| format!("SPC-{s}"));
            for ((point, _), (values, nodes)) in alike {
                let name = self.name("", 0, own.clone(), |n| self.model.boundary_conditions().contains_key(n));
                let target = match point {
                    Some(p) => self.target(&name, p, points, line)?,
                    None => Target::Set(self.nodes(&name, nodes, line)?),
                };
                self.count(0, line)?;
                let bc =
                    if values == [Some(0.0); 6] { BoundaryCondition::Fixed { target } } else { BoundaryCondition::Displacement { target, values } };
                at(line, self.model.add_boundary_condition(&name, bc))?;
                out.entry(set).or_default().push(name);
            }
        }
        // Unions of the sets above. One with the number of such a set stands in its place.
        let mut unions: BTreeMap<u32, Vec<String>> = BTreeMap::new();
        for e in by.remove("SPCADD").unwrap_or_default() {
            let id = e.need_id(0)?;
            let mut all = Vec::new();
            for set in self.labels(e, 1)? {
                let part = out.get(&Some(set)).ok_or_else(|| error(e.line, format!("SPCADD {id}: set {set} has no SPC or SPC1")))?;
                self.expand(part.len(), e.line)?;
                all.extend(part.iter().cloned());
            }
            if unions.insert(id, all).is_some() {
                return Err(error(e.line, format!("SPCADD {id} is defined twice")));
            }
        }
        out.extend(unions.into_iter().map(|(id, all)| (Some(id), all)));
        Ok(out)
    }

    /// The loads of each set number a case selects; the sets no case selects are made as they are.
    fn loads(
        &mut self,
        by: &mut BTreeMap<&str, Vec<&Entry<'_>>>,
        grids: &BTreeMap<u32, Vec3>,
        points: &BTreeMap<u32, String>,
        cases: &Cases,
    ) -> Result<BTreeMap<u32, Vec<String>>> {
        let mut parts: BTreeMap<u32, LoadSet> = BTreeMap::new();
        for name in ["FORCE", "MOMENT"] {
            for e in by.remove(name).unwrap_or_default() {
                let (set, grid) = (e.need_id(0)?, e.need_id(1)?);
                if !grids.contains_key(&grid) {
                    return Err(error(e.line, format!("grid {grid} is not in the deck")));
                }
                let system = self.system(e.id(2)?, e.line)?;
                let part = parts.entry(set).or_insert_with(|| LoadSet::at(e.line));
                if system.shape != Shape::Rectangular {
                    self.missed(format!("{name} in a curved system"), e.line, true);
                    continue;
                }
                let (size, along) = (e.real_or(3, 0.0)?, system.vector(e.vector(4)?));
                let sum = if name == "FORCE" { &mut part.forces } else { &mut part.moments };
                let sum = sum.entry(grid).or_insert([0.0; 3]);
                *sum = [0, 1, 2].map(|k| sum[k] + size * along[k]);
            }
        }
        for e in by.remove("PLOAD4").unwrap_or_default() {
            let (set, first) = (e.need_id(0)?, e.need_id(1)?);
            let pressure = e.real_or(2, 0.0)?;
            let part = parts.entry(set).or_insert_with(|| LoadSet::at(e.line));
            let uniform = (3..6).map(|i| e.real(i)).collect::<Result<Vec<_>>>()?.into_iter().all(|p| p.is_none_or(|p| p == pressure));
            if !uniform || !e.ends_at(8) {
                self.missed("PLOAD4 that varies or has a direction", e.line, true);
                continue;
            }
            // A run of shells, or one face of a solid.
            let last = if e.is(6, "THRU") { e.need_id(7)? } else { first };
            if last < first || (last - first) as usize >= self.limits.members {
                return Err(error(e.line, format!("PLOAD4: {first} THRU {last} is not a range of elements")));
            }
            self.expand((last - first) as usize + 1, e.line)?;
            for label in first..=last {
                let Some(element) = self.model.element(label) else {
                    // A range may pass numbers that are not used.
                    if last == first {
                        self.missed("PLOAD4 on an element not read", e.line, true);
                    }
                    continue;
                };
                let (face, p) = if element.kind.dimension() == 2 {
                    // Along the element's normal: into its back, or out of its front.
                    if pressure < 0.0 { (Some(1), -pressure) } else { (Some(2), pressure) }
                } else {
                    (loaded_face(element.kind, &element.nodes, e.id(6)?, e.id(7)?), pressure)
                };
                let face = face.ok_or_else(|| error(e.line, format!("PLOAD4: grids G1 and G3 name no face of element {label}")))?;
                *part.pressures.entry((label, face)).or_insert(0.0) += p;
            }
        }
        for e in by.remove("GRAV").unwrap_or_default() {
            let set = e.need_id(0)?;
            let system = self.system(e.id(1)?, e.line)?;
            let part = parts.entry(set).or_insert_with(|| LoadSet::at(e.line));
            if system.shape != Shape::Rectangular {
                self.missed("GRAV in a curved system", e.line, true);
                continue;
            }
            let (size, along) = (e.real_or(2, 0.0)?, system.vector(e.vector(3)?));
            part.gravity = [0, 1, 2].map(|k| part.gravity[k] + size * along[k]);
        }
        for e in by.remove("RFORCE").unwrap_or_default() {
            let set = e.need_id(0)?;
            let system = self.system(e.id(2)?, e.line)?;
            let point = match e.id(1)? {
                Some(g) => *grids.get(&g).ok_or_else(|| error(e.line, format!("grid {g} is not in the deck")))?,
                None => [0.0; 3],
            };
            let part = parts.entry(set).or_insert_with(|| LoadSet::at(e.line));
            if system.shape != Shape::Rectangular || e.real(8)?.is_some_and(|a| a != 0.0) || part.spin.is_some() {
                self.missed("RFORCE", e.line, true);
                continue;
            }
            // The speed is A |R| revolutions per time unit about R.
            let axis = system.vector(e.vector(4)?);
            let speed = 2.0 * std::f64::consts::PI * e.real_or(3, 0.0)? * length(axis);
            if let Some(axis) = unit(axis).filter(|_| speed != 0.0) {
                part.spin = Some((speed, point, axis));
            }
        }
        // Loads this reader has no part of: a set of them alone still exists.
        for (name, list) in by.iter() {
            if ["PLOAD", "PLOAD1", "PLOAD2", "FORCE1", "FORCE2", "MOMENT1", "MOMENT2", "SPCD", "TEMP", "TEMPD", "ACCEL", "ACCEL1", "SLOAD"]
                .contains(name)
            {
                for e in list {
                    if let Some(set) = e.id(0)? {
                        parts.entry(set).or_insert_with(|| LoadSet::at(e.line));
                    }
                }
            }
        }
        // Each combination as its factors and sets.
        let mut combined: BTreeMap<u32, Vec<(f64, u32)>> = BTreeMap::new();
        for e in by.remove("LOAD").unwrap_or_default() {
            let id = e.need_id(0)?;
            let whole = e.need_real(1)?;
            let mut list = Vec::new();
            for i in (2..e.len()).step_by(2) {
                if e.is_blank(i) && e.is_blank(i + 1) {
                    continue;
                }
                let part = e.need_id(i + 1)?;
                if !parts.contains_key(&part) {
                    return Err(error(e.line, format!("LOAD {id}: load set {part} is not in the deck")));
                }
                list.push((whole * e.need_real(i)?, part));
            }
            if parts.contains_key(&id) || combined.insert(id, list).is_some() {
                return Err(error(e.line, format!("load set {id} is defined twice")));
            }
        }
        // What the cases select; a set that only combinations scale is made scaled.
        let selected = cases.subcases.iter().chain([&cases.common]).filter_map(|c| c.load.map(|l| (l, c.line)));
        let mut wanted: BTreeMap<u32, Vec<(f64, u32)>> = BTreeMap::new();
        for (id, line) in selected {
            let list = match combined.get(&id) {
                Some(list) => list.clone(),
                None if parts.contains_key(&id) => vec![(1.0, id)],
                None => return Err(error(line, format!("load set {id} is not in the deck"))),
            };
            wanted.insert(id, list);
        }
        let used: BTreeSet<u32> = wanted.values().flatten().map(|(_, p)| *p).collect();
        for id in parts.keys().filter(|p| !used.contains(p)) {
            wanted.insert(*id, vec![(1.0, *id)]);
        }
        let mut made: BTreeMap<(u32, u64), Vec<String>> = BTreeMap::new();
        let mut out = BTreeMap::new();
        for (id, list) in wanted {
            let mut names = Vec::new();
            for (factor, set) in list.into_iter().filter(|(f, _)| *f != 0.0) {
                let Some(part) = parts.get(&set) else { continue };
                let key = (set, factor.to_bits());
                let loads = match made.entry(key) {
                    btree_map::Entry::Occupied(e) => e.into_mut(),
                    btree_map::Entry::Vacant(e) => e.insert(self.load_set(set, part, factor, points)?),
                };
                names.extend(loads.iter().cloned());
            }
            let before = names.len();
            names.sort_unstable();
            names.dedup();
            // A step lists a load once.
            if names.len() < before {
                self.missed("LOAD that names a set twice", parts.values().next().map_or(0, |p| p.line), true);
            }
            out.insert(id, names);
        }
        Ok(out)
    }

    /// The loads of one set, `factor` times.
    fn load_set(&mut self, set: u32, part: &LoadSet, factor: f64, points: &BTreeMap<u32, String>) -> Result<Vec<String>> {
        let mut out = Vec::new();
        let mut loads: Vec<Load> = Vec::new();
        let line = part.line;
        let own = self.names.get(&("load", set)).map_or(format!("LOAD-{set}"), |n| (*n).to_string());
        for (values, moment) in [(&part.forces, false), (&part.moments, true)] {
            // Nodes with the same vector share a load; a reference point has its own.
            let mut alike: BTreeMap<(Option<u32>, [u64; 3]), (Vec3, Vec<u32>)> = BTreeMap::new();
            for (grid, v) in values {
                let v = v.map(|c| c * factor);
                if v.iter().any(|c| *c != 0.0) {
                    alike.entry((points.contains_key(grid).then_some(*grid), bits(v))).or_insert_with(|| (v, Vec::new())).1.push(*grid);
                }
            }
            for ((point, _), (vector, nodes)) in alike {
                let target = match point {
                    Some(p) => self.target(&own, p, points, line)?,
                    None => Target::Set(self.nodes(&own, nodes, line)?),
                };
                let distribution = Distribution::PerNode;
                loads.push(if moment { Load::Moment { target, vector, distribution } } else { Load::Force { target, vector, distribution } });
            }
        }
        let mut alike: BTreeMap<u64, Vec<ElementFace>> = BTreeMap::new();
        for (&(element, face), p) in &part.pressures {
            if *p * factor != 0.0 {
                alike.entry((p * factor).to_bits()).or_default().push(ElementFace { element, face });
            }
        }
        for (magnitude, faces) in alike {
            let set = self.set(&own, Set { faces, ..Set::default() }, line)?;
            loads.push(Load::Pressure { set, magnitude: f64::from_bits(magnitude) });
        }
        let acceleration = part.gravity.map(|g| g * factor);
        if acceleration.iter().any(|g| *g != 0.0) {
            loads.push(Load::Gravity { acceleration, set: None });
        }
        if let Some((speed, point, axis)) = part.spin {
            // The force grows with the square of the speed.
            if factor > 0.0 {
                loads.push(Load::Centrifugal { angular_velocity: speed * factor.sqrt(), point, axis, set: None });
            } else {
                self.missed("RFORCE with a negative factor", line, true);
            }
        }
        for load in loads {
            self.count(0, line)?;
            let taken = |n: &str| self.model.loads().contains_key(n);
            let name = if taken(&own) { (2u32..).map(|k| format!("{own}-{k}")).find(|n| !taken(n)).unwrap_or_default() } else { own.clone() };
            at(line, self.model.add_load(&name, load))?;
            out.push(name);
        }
        Ok(out)
    }

    /// One step per subcase.
    fn steps(
        &mut self,
        by: &mut BTreeMap<&str, Vec<&Entry<'_>>>,
        cases: Cases,
        supports: &BTreeMap<Option<u32>, Vec<String>>,
        loads: &BTreeMap<u32, Vec<String>>,
    ) -> Result<()> {
        let mut methods: BTreeMap<u32, (Procedure, bool)> = BTreeMap::new();
        for e in by.remove("EIGRL").unwrap_or_default() {
            let id = e.need_id(0)?;
            let (min_hz, max_hz, modes) = (e.real(1)?, e.real(2)?, e.id(3)?);
            // Without a number and an upper end it is the lowest mode.
            let count = modes.unwrap_or(if max_hz.is_some() { ALL_MODES } else { 1 });
            if !e.ends_at(4) {
                self.missed("EIGRL MSGLVL, MAXSET, SHFSCL or NORM", e.line, false);
            }
            let procedure = Procedure::Frequency { modes: count, min_hz, max_hz };
            if methods.insert(id, (procedure, modes.is_none() && max_hz.is_some())).is_some() {
                return Err(error(e.line, format!("EIGRL {id} is defined twice")));
            }
        }
        let Some((solution, line)) = cases.solution else {
            if !cases.subcases.is_empty() {
                self.warn("the deck has cases but no solution read here (SOL 101 or 103), so they became no steps");
            }
            return Ok(());
        };
        // Nastran's masses are lumped unless COUPMASS is 0 or more.
        let coupled = by.get("PARAM").is_some_and(|l| l.iter().any(|e| e.is(0, "COUPMASS") && e.int(1).ok().flatten().is_some_and(|v| v >= 0)));
        if solution == 103 && !coupled {
            self.warn("the deck asks for lumped mass (no PARAM,COUPMASS of 0 or more); a frequency solve here uses consistent mass unless given \"mass\": \"lumped\"");
        }
        let list = if cases.subcases.is_empty() { vec![Case { line, id: 1, ..cases.common }] } else { cases.subcases };
        for case in list {
            let procedure = if solution == 101 {
                Procedure::Static {}
            } else {
                let id = case.method.ok_or_else(|| error(case.line, "a modes case needs METHOD"))?;
                let (procedure, all) = methods.get(&id).ok_or_else(|| error(case.line, format!("METHOD {id}: there is no EIGRL {id}")))?;
                if *all {
                    self.warn(format!("EIGRL {id} asks for every mode in its range; the step asks for the lowest {ALL_MODES}"));
                }
                procedure.clone()
            };
            let title: String = case.title.unwrap_or_default();
            let name = if fieldcraft_model::check_name("step", &title).is_ok() { title } else { format!("Subcase-{}", case.id) };
            let name = self.name("", 0, name, |n| self.model.step(n).is_some());
            let mut step = Step::new(name, procedure);
            step.boundary_conditions.extend(supports.get(&None).into_iter().flatten().cloned());
            if let Some(set) = case.spc {
                let list = supports.get(&Some(set)).ok_or_else(|| error(case.line, format!("SPC set {set} is not in the deck")))?;
                step.boundary_conditions.extend(list.iter().cloned());
            }
            if let Some(set) = case.load.filter(|_| solution == 101) {
                step.loads.extend(loads.get(&set).into_iter().flatten().cloned());
            }
            at(case.line, self.model.add_step(step, None))?;
        }
        Ok(())
    }
}

/// What the entries of one load set add up to.
struct LoadSet {
    line: usize,
    forces: BTreeMap<u32, Vec3>,
    moments: BTreeMap<u32, Vec3>,
    pressures: BTreeMap<(u32, u8), f64>,
    gravity: Vec3,
    /// Speed, a point on the axis and its direction.
    spin: Option<(f64, Vec3, Vec3)>,
}

impl LoadSet {
    fn at(line: usize) -> LoadSet {
        LoadSet { line, forces: BTreeMap::new(), moments: BTreeMap::new(), pressures: BTreeMap::new(), gravity: [0.0; 3], spin: None }
    }
}

/// The face of a solid that `PLOAD4` names: a tetrahedron's by a corner on it and the corner off it,
/// any other quadrilateral one by two corners across it, a triangular one by a corner alone. A pyramid's
/// base corners are each on two of its triangles, so a triangle is named by the two ends of its edge on the
/// base, and the base by one corner alone.
fn loaded_face(kind: ElementKind, nodes: &[u32], g1: Option<u32>, g3: Option<u32>) -> Option<u8> {
    let corners = kind.corner_count();
    let place = |g: Option<u32>| nodes.iter().take(corners).position(|n| Some(*n) == g);
    let (a, b) = (place(g1)?, place(g3));
    if g3.is_some() && b.is_none() {
        return None;
    }
    let pyramid = matches!(kind, ElementKind::Pyramid5 | ElementKind::Pyramid13);
    // Its last corner, the apex, is on no edge of the base.
    if pyramid && [Some(a), b].contains(&Some(corners - 1)) {
        return None;
    }
    let tetrahedron = matches!(kind, ElementKind::Tet4 | ElementKind::Tet10);
    let face = kind.faces().iter().position(|f| {
        let ring: Vec<usize> = f.iter().copied().take_while(|&i| i < corners).collect();
        let Some(i) = ring.iter().position(|&c| c == a) else { return false };
        if pyramid {
            return match b {
                Some(b) => ring.len() == 3 && b != a && ring.contains(&b),
                None => ring.len() == 4,
            };
        }
        match (tetrahedron, b, ring.len()) {
            (true, Some(b), _) => !ring.contains(&b),
            (false, Some(b), 4) => ring.get((i + 2) % 4) == Some(&b),
            (false, None, 3) => true,
            _ => false,
        }
    })?;
    u8::try_from(face + 1).ok()
}
