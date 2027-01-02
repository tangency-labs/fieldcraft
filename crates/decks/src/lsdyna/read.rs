//! Read one implicit linear static case from an LS-DYNA keyword deck in long format.
//!
//! The subset is what [`super::write`] emits for a solid model with nodal forces, from the public
//! LS-DYNA Keyword User's Manual (R14, Vol. I and II) entries of the keywords below, in any record
//! order: `*KEYWORD long=y`, `*TITLE`, `*CONTROL_UNITS`, `*NODE`, `*ELEMENT_SOLID` and
//! `*ELEMENT_SOLID_H20`, `*PART`, `*SECTION_SOLID`, `*HOURGLASS`, `*MAT_ELASTIC` (`*MAT_001`),
//! `*SET_NODE_LIST`, `*DEFINE_CURVE`, `*BOUNDARY_SPC_SET` and `_NODE` (with `_ID`),
//! `*LOAD_NODE_SET` and `_POINT`, `*CONTROL_IMPLICIT_GENERAL`, `*CONTROL_IMPLICIT_SOLUTION`,
//! `*CONTROL_TERMINATION`, the output requests `*DATABASE_BINARY_D3PLOT`, `*DATABASE_SPCFORC` and
//! `*DATABASE_EXTENT_BINARY`, and `*END`.
//!
//! A keyword deck says what is solved, so nothing in it is skipped: any other keyword, and any
//! field with a value that is not read, is an error at its line. A blank field reads as zero in
//! fixed format, which is how the manual's defaults are asked for, so zero and blank are alike.
//! The output requests are checked and otherwise left out: they do not change what is solved.
//!
//! The case is linear, so its result at the end time depends on the loads there alone: a nodal
//! force becomes its scale factor times its curve at the end time. Curves are not extrapolated.
//! Node and element ids are the model's labels. Parts, materials and node sets are named by their
//! titles, made valid and unique, and [`Read::names`] pairs each id with its name.

mod lex;

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::units::{DisplaySystem, Preset, Quantity};
use fieldcraft_model::{
    BoundaryCondition, Distribution, Elastic, ElementKind, Formulation, Integration, Load, MAX_NAME_LEN, Material, Model, Procedure, Section,
    SectionKind, Set, Step, Target, progress,
};

use super::elements::{self, Hourglass};
use crate::Result;
pub use crate::abaqus::read::{Limits, MAX_INPUT_BYTES};
use crate::abaqus::read::{SourceStep, Unknown};
use lex::{Block, Card, Cards, error};

/// What a deck's own number for something became.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Named {
    /// `part`, `material` or `node_set`.
    pub kind: &'static str,
    pub id: u32,
    pub name: String,
}

/// A name made from a card (a load, a condition or a node set made for it, or a step), with the card's line.
#[derive(Debug, Clone)]
pub struct Generated {
    /// `boundary_condition`, `load`, `node_set` or `step`.
    pub kind: &'static str,
    pub name: String,
    pub line: usize,
}

/// A deck read into a new model, in SI.
#[derive(Debug, Clone)]
pub struct Read {
    pub model: Model,
    pub names: Vec<Named>,
    /// The names the reader made from the cards that have no id of their own: a condition, a load
    /// and the sets they hold, and the step where the deck's title is not its name as it stands.
    pub generated: Vec<Generated>,
    /// The output requests, which are checked and left out.
    pub unread: Vec<Unknown>,
    /// The deck's one step: its title, or without one its end time, to its last block.
    pub step: SourceStep,
    /// Whether the deck states its units (`*CONTROL_UNITS`, checked against the ones asked for).
    pub units_declared: bool,
    pub warnings: Vec<String>,
}

struct PartRecord<'a> {
    title: &'a str,
    section: u32,
    material: u32,
    hourglass: Option<u32>,
    line: usize,
}

struct MaterialRecord<'a> {
    title: &'a str,
    material: Material,
    line: usize,
}

struct ElementRecord {
    label: u32,
    part: u32,
    kind: ElementKind,
    nodes: Vec<u32>,
    line: usize,
}

struct SetRecord<'a> {
    title: &'a str,
    nodes: Vec<u32>,
    line: usize,
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum On {
    Set(u32),
    Node(u32),
}

struct Support<'a> {
    on: On,
    heading: &'a str,
    held: [bool; 6],
    line: usize,
}

struct Force {
    on: On,
    /// 0, 1 or 2.
    axis: usize,
    curve: u32,
    factor: f64,
    /// Which `*LOAD_NODE` keyword it is under: one keyword's rows on a set are one load.
    block: usize,
    line: usize,
}

struct Curve {
    points: Vec<[f64; 2]>,
    line: usize,
}

/// Everything the deck defines, before its references are followed (records come in any order).
#[derive(Default)]
struct Deck<'a> {
    /// The title and the line of its keyword.
    title: Option<(&'a str, usize)>,
    units_declared: Option<()>,
    /// Each node's place and its line.
    nodes: BTreeMap<u32, ([f64; 3], usize)>,
    elements: Vec<ElementRecord>,
    parts: BTreeMap<u32, PartRecord<'a>>,
    sections: BTreeMap<u32, (i32, usize)>,
    hourglasses: BTreeMap<u32, usize>,
    materials: BTreeMap<u32, MaterialRecord<'a>>,
    sets: BTreeMap<u32, SetRecord<'a>>,
    curves: BTreeMap<u32, Curve>,
    supports: Vec<Support<'a>>,
    forces: Vec<Force>,
    first_increment: Option<f64>,
    linear: Option<()>,
    /// The end time and its line.
    end_time: Option<(f64, usize)>,
    /// Members of node sets, over all of them.
    members: usize,
    outputs: Vec<Unknown>,
    /// The line of the last block.
    last_line: usize,
}

/// Read a deck whose numbers are in the consistent system `units`. A `*CONTROL_UNITS` that says
/// otherwise is refused.
pub fn read_limited(text: &str, units: Preset, limits: Limits) -> Result<Read> {
    let blocks = lex::blocks(text)?;
    let mut deck = Deck::default();
    for (index, block) in blocks.iter().enumerate() {
        progress::check()?;
        deck.block(index, block, units, limits)?;
    }
    deck.build(&DisplaySystem::new(units), limits)
}

/// Store the only one there may be.
fn once<T>(slot: &mut Option<T>, value: T, block: &Block<'_>) -> Result<()> {
    if slot.replace(value).is_some() {
        return Err(error(block.line, format!("a second {}", block.keyword)));
    }
    Ok(())
}

fn define<T>(map: &mut BTreeMap<u32, T>, what: &str, id: u32, value: T, line: usize) -> Result<()> {
    if map.insert(id, value).is_some() {
        return Err(error(line, format!("{what} {id} is defined twice")));
    }
    Ok(())
}

/// A field that scales, whose default (zero or blank) is 1.
fn scale(v: f64) -> f64 {
    if v == 0.0 { 1.0 } else { v }
}

impl<'a> Deck<'a> {
    fn block(&mut self, index: usize, block: &Block<'a>, units: Preset, limits: Limits) -> Result<()> {
        let mut cards = block.cards();
        self.last_line = block.line;
        // `_TITLE` puts a title card before each definition.
        let (keyword, titled) = match block.keyword.strip_suffix("_TITLE") {
            Some(k) => (k, true),
            None => (block.keyword.as_str(), false),
        };
        match keyword {
            "*TITLE" if !titled => {
                let title = cards.text("the title")?;
                once(&mut self.title, (title, block.line), block)?;
            }
            "*CONTROL_UNITS" if !titled => {
                control_units(cards.card("the units")?, units)?;
                once(&mut self.units_declared, (), block)?;
            }
            "*NODE" if !titled => {
                while let Some(c) = cards.next()? {
                    if self.nodes.len() >= limits.nodes {
                        return Err(error(c.line, format!("more than {} nodes", limits.nodes)));
                    }
                    let id = c.id(0, "node")?;
                    c.only(4)?;
                    define(&mut self.nodes, "node", id, ([c.real(1)?, c.real(2)?, c.real(3)?], c.line), c.line)?;
                }
            }
            "*ELEMENT_SOLID" | "*ELEMENT_SOLID_H20" if !titled => self.solids(&mut cards, keyword == "*ELEMENT_SOLID_H20", limits)?,
            // The heading is always there.
            "*PART" if !titled => {
                while !cards.is_done() {
                    let title = cards.text("the part's heading")?;
                    let c = cards.card("the part")?;
                    c.zero(3, 4)?;
                    c.only(5)?;
                    let hourglass = if c.int(4)? == 0 { None } else { Some(c.id(4, "hourglass")?) };
                    let part = PartRecord { title, section: c.id(1, "section")?, material: c.id(2, "material")?, hourglass, line: c.line };
                    define(&mut self.parts, "part", c.id(0, "part")?, part, c.line)?;
                }
            }
            "*SECTION_SOLID" => {
                while !cards.is_done() {
                    if titled {
                        cards.text("the section's title")?;
                    }
                    let c = cards.card("the section")?;
                    c.only(2)?;
                    let elform = i32::try_from(c.int(1)?).map_err(|_| error(c.line, "invalid ELFORM"))?;
                    // Blank is form 1.
                    define(&mut self.sections, "section", c.id(0, "section")?, (if elform == 0 { 1 } else { elform }, c.line), c.line)?;
                }
            }
            "*HOURGLASS" => {
                while !cards.is_done() {
                    if titled {
                        cards.text("the hourglass control's title")?;
                    }
                    let c = cards.card("the hourglass control")?;
                    c.only(3)?;
                    // As `Hourglass::Solid` is written: any other changes the stiffness of form 1.
                    if c.int(1)? != 6 || c.real(2)? != 1.0 {
                        return Err(error(c.line, "hourglass control other than type 6 (IHQ) with coefficient 1 (QM) is not read"));
                    }
                    define(&mut self.hourglasses, "hourglass control", c.id(0, "hourglass")?, c.line, c.line)?;
                }
            }
            "*MAT_ELASTIC" | "*MAT_001" => {
                let title = if titled { cards.text("the material's title")? } else { "" };
                let c = cards.card("the material")?;
                c.only(4)?;
                let (density, young, poisson) = (c.real(1)?, c.real(2)?, c.real(3)?);
                if density <= 0.0 {
                    return Err(error(c.line, "the material needs a positive density (RO)"));
                }
                let material = Material { elastic: Some(Elastic::Isotropic { young, poisson }), density: Some(density), ..Material::default() };
                define(&mut self.materials, "material", c.id(0, "material")?, MaterialRecord { title, material, line: c.line }, c.line)?;
            }
            "*SET_NODE_LIST" => {
                let title = if titled { cards.text("the set's title")? } else { "" };
                let c = cards.card("the node set")?;
                c.only(1)?;
                let mut nodes = Vec::new();
                while let Some(list) = cards.next()? {
                    list.only(8)?;
                    for i in 0..8 {
                        // An empty place in the list is no node.
                        if list.int(i)? == 0 {
                            continue;
                        }
                        self.members += 1;
                        if self.members > limits.members {
                            return Err(error(list.line, format!("the node sets have more than {} members", limits.members)));
                        }
                        nodes.push(list.id(i, "node")?);
                    }
                }
                if nodes.is_empty() {
                    return Err(error(c.line, "the node set is empty"));
                }
                define(&mut self.sets, "node set", c.id(0, "node set")?, SetRecord { title, nodes, line: c.line }, c.line)?;
            }
            "*DEFINE_CURVE" => {
                if titled {
                    cards.text("the curve's title")?;
                }
                self.curve(&mut cards)?;
            }
            "*BOUNDARY_SPC_SET" | "*BOUNDARY_SPC_SET_ID" | "*BOUNDARY_SPC_NODE" | "*BOUNDARY_SPC_NODE_ID" if !titled => {
                while !cards.is_done() {
                    let heading = if keyword.ends_with("_ID") { cards.heading("the support's id")? } else { "" };
                    let c = cards.card("the support")?;
                    c.zero(1, 2)?;
                    c.only(8)?;
                    let mut held = [false; 6];
                    for (i, held) in (2..).zip(&mut held) {
                        *held = match c.int(i)? {
                            0 => false,
                            1 => true,
                            v => return Err(error(c.line, format!("a constraint is 0 or 1, not {v}"))),
                        };
                    }
                    let on = if keyword.contains("_NODE") { On::Node(c.id(0, "node")?) } else { On::Set(c.id(0, "node set")?) };
                    self.supports.push(Support { on, heading, held, line: c.line });
                }
            }
            "*LOAD_NODE_SET" | "*LOAD_NODE_POINT" if !titled => {
                while let Some(c) = cards.next()? {
                    c.only(4)?;
                    let axis = match c.int(1)? {
                        1 => 0,
                        2 => 1,
                        3 => 2,
                        v => return Err(error(c.line, format!("a nodal load on degree of freedom {v} is not read (1, 2 and 3 are forces)"))),
                    };
                    let on = if keyword == "*LOAD_NODE_SET" { On::Set(c.id(0, "node set")?) } else { On::Node(c.id(0, "node")?) };
                    self.forces.push(Force { on, axis, curve: c.id(2, "load curve")?, factor: scale(c.real(3)?), block: index, line: c.line });
                }
            }
            "*CONTROL_IMPLICIT_GENERAL" if !titled => {
                let c = cards.card("the implicit controls")?;
                c.only(2)?;
                if c.int(0)? != 1 {
                    return Err(error(c.line, "only an implicit analysis (IMFLAG 1) is read"));
                }
                let first = c.real(1)?;
                if first <= 0.0 {
                    return Err(error(c.line, "the implicit analysis needs a positive first increment (DT0)"));
                }
                once(&mut self.first_increment, first, block)?;
            }
            "*CONTROL_IMPLICIT_SOLUTION" if !titled => {
                let c = cards.card("the implicit solution")?;
                c.only(1)?;
                if c.int(0)? != 1 {
                    return Err(error(c.line, "only a linear solution (NSOLVR 1) is read"));
                }
                once(&mut self.linear, (), block)?;
            }
            "*CONTROL_TERMINATION" if !titled => {
                let c = cards.card("the termination")?;
                c.only(1)?;
                let end = c.real(0)?;
                if end <= 0.0 {
                    return Err(error(c.line, "the end time (ENDTIM) must be positive"));
                }
                once(&mut self.end_time, (end, c.line), block)?;
            }
            "*DATABASE_BINARY_D3PLOT" | "*DATABASE_SPCFORC" if !titled => {
                let c = cards.card("the output interval")?;
                c.real(0)?;
                c.only(1)?;
                self.output(block);
            }
            "*DATABASE_EXTENT_BINARY" if !titled => {
                let c = cards.card("the output extent")?;
                c.zero(0, 3)?;
                c.int(3)?;
                c.only(4)?;
                self.output(block);
            }
            k if k.starts_with("*INCLUDE") => {
                return Err(error(block.line, format!("{k}: included files are not followed; put their records in the deck")));
            }
            k if k.starts_with("*CASE") => {
                return Err(error(block.line, format!("{k}: a deck of several cases is not read; write one step to a deck")));
            }
            k if k.starts_with("*MAT_") => return Err(error(block.line, format!("{k}: only *MAT_ELASTIC is read"))),
            k if k.starts_with("*CONTACT") => return Err(error(block.line, format!("{k}: contact is not read"))),
            _ => return Err(error(block.line, format!("{} is not read, and leaving it out could change the analysis", block.shown()))),
        }
        cards.finish()
    }

    fn solids(&mut self, cards: &mut Cards<'a>, h20: bool, limits: Limits) -> Result<()> {
        while let Some(c) = cards.next()? {
            if self.elements.len() >= limits.elements {
                return Err(error(c.line, format!("more than {} elements", limits.elements)));
            }
            let label = c.id(0, "element")?;
            c.only(2)?;
            let mut nodes = Vec::new();
            for _ in 0..if h20 { 2 } else { 1 } {
                let list = cards.card("the element's nodes")?;
                list.only(10)?;
                for i in 0..10 {
                    if list.int(i)? == 0 && !h20 && i >= 8 {
                        continue;
                    }
                    nodes.push(list.id(i, "node")?);
                }
            }
            let kinds: &[ElementKind] = match nodes.len() {
                20 => &[ElementKind::Hex20],
                10 => &[ElementKind::Tet10],
                _ => &[ElementKind::Tet4, ElementKind::Pyramid5, ElementKind::Wedge6, ElementKind::Hex8],
            };
            let (kind, nodes) = kinds
                .iter()
                .find_map(|&k| Some((k, elements::from_connectivity(k, &nodes)?)))
                .ok_or_else(|| error(c.line, format!("the nodes of element {label} do not make a tetrahedron, pyramid, wedge or hexahedron")))?;
            self.elements.push(ElementRecord { label, part: c.id(1, "part")?, kind, nodes, line: c.line });
        }
        Ok(())
    }

    fn curve(&mut self, cards: &mut Cards<'a>) -> Result<()> {
        let c = cards.card("the curve")?;
        c.zero(1, 2)?;
        c.only(6)?;
        let (sfa, sfo, offa, offo) = (scale(c.real(2)?), scale(c.real(3)?), c.real(4)?, c.real(5)?);
        let mut points = Vec::<[f64; 2]>::new();
        while let Some(p) = cards.next()? {
            p.only(2)?;
            // Offsets go on before the scale factors (*DEFINE_CURVE, SFA and OFFA).
            let point = [sfa * (p.real(0)? + offa), sfo * (p.real(1)? + offo)];
            if !point.iter().all(|v| v.is_finite()) || points.last().is_some_and(|last| last[0] >= point[0]) {
                return Err(error(p.line, "the curve's abscissa values must be finite and rise from point to point"));
            }
            points.push(point);
        }
        if points.len() < 2 {
            return Err(error(c.line, "the curve needs at least two points"));
        }
        define(&mut self.curves, "curve", c.id(0, "curve")?, Curve { points, line: c.line }, c.line)
    }

    /// Note an output request, which is left out.
    fn output(&mut self, block: &Block<'_>) {
        self.outputs.push(Unknown { keyword: block.keyword.trim_start_matches('*').to_string(), line: block.line });
    }

    /// Follow the references and make the model.
    fn build(self, units: &DisplaySystem, limits: Limits) -> Result<Read> {
        // The generated node sets count against the same member budget as the deck's own.
        let mut members = self.members;
        let mut charge = |count: usize, line: usize| -> Result<()> {
            members = members.saturating_add(count);
            if members > limits.members {
                return Err(error(line, format!("the node sets have more than {} members", limits.members)));
            }
            Ok(())
        };
        let missing = |what: &str| crate::Error::Read { format: super::FORMAT, message: format!("the deck has no {what}") };
        let first = self.first_increment.ok_or_else(|| missing("*CONTROL_IMPLICIT_GENERAL, so it is an explicit analysis"))?;
        self.linear.ok_or_else(|| missing("*CONTROL_IMPLICIT_SOLUTION, whose default is a nonlinear solution"))?;
        let (end, end_line) = self.end_time.ok_or_else(|| missing("*CONTROL_TERMINATION"))?;
        if self.elements.is_empty() {
            return Err(missing("solid elements"));
        }
        let mut warnings = Vec::new();
        if self.units_declared.is_none() {
            warnings.push(format!("the deck has no *CONTROL_UNITS; its numbers were read in {}", units.preset().label()));
        }
        if first < end {
            warnings.push(format!("the deck solves increments of {first} up to time {end}; only the state at the end time is kept"));
        }
        let si = |q: Quantity, v: f64, line: usize| units.to_si(q, v).map_err(|e| error(line, e.to_string()));

        let mut model = Model::default();
        model.set_display_units(Some(units.clone()));
        for (&label, (xyz, line)) in &self.nodes {
            let mut p = *xyz;
            for x in &mut p {
                *x = si(Quantity::Length, *x, *line)?;
            }
            model.set_node(label, p).map_err(|e| error(*line, e))?;
        }

        let mut names = Vec::new();
        let mut generated = Vec::new();
        let mut taken = Names::default();
        let mut material_names = BTreeMap::new();
        for (&id, m) in &self.materials {
            let name = taken.unique(m.title, "Material", id);
            let mut material = m.material.clone();
            if let Some(Elastic::Isotropic { young, .. }) = &mut material.elastic {
                *young = si(Quantity::Pressure, *young, m.line)?;
            }
            material.density = material.density.map(|d| si(Quantity::Density, d, m.line)).transpose()?;
            model.add_material(&name, material).map_err(|e| error(m.line, e))?;
            names.push(Named { kind: "material", id, name: name.clone() });
            material_names.insert(id, name);
        }

        let mut by_part = BTreeMap::<u32, (Vec<u32>, BTreeSet<ElementKind>)>::new();
        let mut labels = BTreeSet::new();
        for (index, e) in self.elements.into_iter().enumerate() {
            if index.is_multiple_of(256) {
                progress::check()?;
            }
            if !labels.insert(e.label) {
                return Err(error(e.line, format!("element {} is defined twice", e.label)));
            }
            if !self.parts.contains_key(&e.part) {
                return Err(error(e.line, format!("element {} is in part {}, which the deck does not define", e.label, e.part)));
            }
            if let Some(n) = e.nodes.iter().find(|n| !self.nodes.contains_key(n)) {
                return Err(error(e.line, format!("element {} names node {n}, which the deck does not define", e.label)));
            }
            let (elements, kinds) = by_part.entry(e.part).or_default();
            elements.push(e.label);
            kinds.insert(e.kind);
            model.set_element(e.label, e.kind, e.nodes).map_err(|why| error(e.line, why))?;
        }

        // A section no part uses is still read, so its ELFORM must be one the reader knows.
        for &(elform, line) in self.sections.values() {
            if !solid_elform_known(elform) {
                return Err(error(line, format!("ELFORM {elform} is not read for any solid element")));
            }
        }

        let mut taken = Names::default();
        // One warning for all of them: the first one's number, and how many.
        let mut empty_parts = None;
        for (&id, p) in &self.parts {
            let &(elform, section_line) = self
                .sections
                .get(&p.section)
                .ok_or_else(|| error(p.line, format!("part {id} names section {}, which the deck does not define", p.section)))?;
            let material = material_names
                .get(&p.material)
                .ok_or_else(|| error(p.line, format!("part {id} names material {}, which the deck does not define", p.material)))?;
            if let Some(h) = p.hourglass
                && !self.hourglasses.contains_key(&h)
            {
                return Err(error(p.line, format!("part {id} names hourglass control {h}, which the deck does not define")));
            }
            let Some((elements, kinds)) = by_part.remove(&id) else {
                let (_, count) = empty_parts.get_or_insert((id, 0usize));
                *count += 1;
                continue;
            };
            charge(elements.len(), p.line)?;
            let formulation = formulation(&kinds, elform, p.hourglass.map(|_| Hourglass::Solid)).ok_or_else(|| {
                let kinds: Vec<&str> = kinds.iter().map(|k| k.name()).collect();
                let control = if p.hourglass.is_some() { "with" } else { "without" };
                error(
                    section_line,
                    format!("ELFORM {elform} {control} hourglass control is not read for the {} elements of part {id}", kinds.join(", ")),
                )
            })?;
            let name = taken.unique(p.title, "Part", id);
            model.add_set(&name, Set { elements, ..Set::default() }).map_err(|e| error(p.line, e))?;
            let section = Section { set: name.clone(), material: material.clone(), kind: SectionKind::Solid {}, formulation, reference_point: None };
            model.add_section(&name, section).map_err(|e| error(p.line, e))?;
            names.push(Named { kind: "part", id, name });
        }
        if let Some((id, count)) = empty_parts {
            let more = if count > 1 { format!(" (and {} more)", count - 1) } else { String::new() };
            warnings.push(format!("part {id}{more} has no elements and was left out"));
        }

        let mut set_names = BTreeMap::new();
        for (id, set) in self.sets {
            if let Some(n) = set.nodes.iter().find(|n| !self.nodes.contains_key(n)) {
                return Err(error(set.line, format!("node set {id} names node {n}, which the deck does not define")));
            }
            let name = taken.unique(set.title, "Nodes", id);
            model.add_set(&name, Set { nodes: set.nodes, ..Set::default() }).map_err(|e| error(set.line, e))?;
            names.push(Named { kind: "node_set", id, name: name.clone() });
            set_names.insert(id, name);
        }
        let target = |on: On, line: usize| match on {
            On::Set(id) => set_names
                .get(&id)
                .cloned()
                .map(Some)
                .ok_or_else(|| error(line, format!("node set {id} is used here, and the deck does not define it"))),
            On::Node(n) if self.nodes.contains_key(&n) => Ok(None),
            On::Node(n) => Err(error(line, format!("node {n} is used here, and the deck does not define it"))),
        };

        // A deck without a title has its step at the end time.
        let (title, title_line) = self.title.unwrap_or(("", end_line));
        let mut step = Step::new(Names::default().unique(title, "Static", 1), Procedure::Static {});
        let source =
            SourceStep { name: step.name.clone(), read: true, generated: step.name != title, line: title_line, end: self.last_line.max(title_line) };
        if source.generated {
            generated.push(Generated { kind: "step", name: step.name.clone(), line: title_line });
        }

        // Supports on nodes that hold the same directions under one heading are one condition.
        let mut supports = Vec::<(Option<String>, &str, [bool; 6], Vec<u32>, usize)>::new();
        let mut on_nodes = BTreeMap::<(&str, [bool; 6]), usize>::new();
        let mut empty_supports = 0usize;
        for s in &self.supports {
            // The target is checked first: a row that holds nothing still must name a defined node or set.
            let resolved = target(s.on, s.line)?;
            if !s.held.contains(&true) {
                empty_supports += 1;
                continue;
            }
            match (resolved, s.on) {
                (None, On::Node(n)) => {
                    let at = *on_nodes.entry((s.heading, s.held)).or_insert(supports.len());
                    match supports.get_mut(at) {
                        Some(group) => group.3.push(n),
                        None => supports.push((None, s.heading, s.held, vec![n], s.line)),
                    }
                }
                (set, _) => supports.push((set, s.heading, s.held, Vec::new(), s.line)),
            }
        }
        if empty_supports > 0 {
            warnings.push(format!("{empty_supports} support row(s) hold nothing and were left out"));
        }
        let mut condition_names = Names::default();
        for (index, (set, heading, held, nodes, line)) in (1u32..).zip(supports) {
            let name = condition_names.unique(heading, "Support", index);
            let set = match set {
                Some(set) => set,
                None => {
                    charge(nodes.len(), line)?;
                    let set = taken.unique(&name, "Nodes", index);
                    generated.push(Generated { kind: "node_set", name: set.clone(), line });
                    model.add_set(&set, Set { nodes, ..Set::default() }).map_err(|e| error(line, e))?;
                    set
                }
            };
            let target = Target::Set(set);
            let condition = if held == [true; 6] {
                BoundaryCondition::Fixed { target }
            } else {
                BoundaryCondition::Displacement { target, values: held.map(|h| h.then_some(0.0)) }
            };
            model.add_boundary_condition(&name, condition).map_err(|e| error(line, e))?;
            generated.push(Generated { kind: "boundary_condition", name: name.clone(), line });
            step.boundary_conditions.insert(name);
        }

        // Rows on one set under one keyword are one force. Rows on nodes add up node by node, and
        // the nodes with the same total are one force.
        let mut on_sets = BTreeMap::<(usize, On), ([f64; 3], usize)>::new();
        let mut on_nodes = BTreeMap::<u32, ([f64; 3], usize)>::new();
        // Each curve is evaluated at the end time once, however many rows use it.
        let mut at_ends = BTreeMap::<u32, f64>::new();
        for f in &self.forces {
            target(f.on, f.line)?;
            let at_end = match at_ends.get(&f.curve) {
                Some(value) => *value,
                None => {
                    let curve = self.curves.get(&f.curve).ok_or_else(|| error(f.line, format!("load curve {} is not defined", f.curve)))?;
                    let value = curve
                        .at(end)
                        .ok_or_else(|| error(curve.line, format!("curve {} does not reach the end time {end}; it is not extrapolated", f.curve)))?;
                    at_ends.insert(f.curve, value);
                    value
                }
            };
            let value = si(Quantity::Force, f.factor * at_end, f.line)?;
            let (vector, _) = match f.on {
                On::Set(_) => on_sets.entry((f.block, f.on)).or_insert(([0.0; 3], f.line)),
                On::Node(n) => on_nodes.entry(n).or_insert(([0.0; 3], f.line)),
            };
            if let Some(component) = vector.get_mut(f.axis) {
                *component += value;
            }
        }
        let mut forces = Vec::<(Option<String>, Vec<u32>, [f64; 3], usize)>::new();
        for ((_, on), (vector, line)) in on_sets {
            forces.push((target(on, line)?, Vec::new(), vector, line));
        }
        let mut same = BTreeMap::<[u64; 3], usize>::new();
        for (node, (vector, line)) in on_nodes {
            // Adding zero makes the two zeros one key.
            let at = *same.entry(vector.map(|v| (v + 0.0).to_bits())).or_insert(forces.len());
            match forces.get_mut(at) {
                Some(group) => group.1.push(node),
                None => forces.push((None, vec![node], vector, line)),
            }
        }
        let mut load_names = Names::default();
        // One warning for all of them: the first one's line, and how many.
        let mut zero_forces = None;
        for (index, (set, nodes, vector, line)) in (1u32..).zip(forces) {
            if vector == [0.0; 3] {
                let (_, count) = zero_forces.get_or_insert((line, 0usize));
                *count += 1;
                continue;
            }
            let name = load_names.unique("", "Force", index);
            let set = match set {
                Some(set) => set,
                None => {
                    charge(nodes.len(), line)?;
                    let set = taken.unique("", "ForceNodes", index);
                    generated.push(Generated { kind: "node_set", name: set.clone(), line });
                    model.add_set(&set, Set { nodes, ..Set::default() }).map_err(|e| error(line, e))?;
                    set
                }
            };
            let load = Load::Force { target: Target::Set(set), vector, distribution: Distribution::PerNode };
            model.add_load(&name, load).map_err(|e| error(line, e))?;
            generated.push(Generated { kind: "load", name: name.clone(), line });
            step.loads.insert(name);
        }
        if let Some((line, count)) = zero_forces {
            let more = if count > 1 { format!(" (and {} more)", count - 1) } else { String::new() };
            warnings.push(format!("the nodal force at line {line}{more} is zero at the end time and was left out"));
        }
        model.add_step(step, None)?;
        Ok(Read { model, names, generated, unread: self.outputs, step: source, units_declared: self.units_declared.is_some(), warnings })
    }
}

impl Curve {
    /// The value at `x`, on the straight line between its points; `None` outside them.
    fn at(&self, x: f64) -> Option<f64> {
        self.points.windows(2).find_map(|pair| match pair {
            &[[x0, y0], [x1, y1]] if (x0..=x1).contains(&x) => {
                let width = x1 - x0;
                // `rise` times the part of the interval from `a` to `b`. The width can overflow where the ratio is
                // finite: only then of halves, which the smallest numbers lose.
                let part = |rise: f64, a: f64, b: f64| {
                    if width.is_finite() { proportion(rise, b - a, width) } else { proportion(rise, b / 2.0 - a / 2.0, x1 / 2.0 - x0 / 2.0) }
                };
                Some(if x == x1 {
                    y1
                } else if x == x0 {
                    y0
                } else if (y0 < 0.0) != (y1 < 0.0) {
                    // The difference of values of opposite signs can overflow; shares of them cannot.
                    part(y0, x, x1) + part(y1, x0, x)
                } else if x / 2.0 - x0 / 2.0 <= x1 / 2.0 - x / 2.0 {
                    // From the nearer point: a small value is not lost in a large one at the other end.
                    y0 + part(y1 - y0, x0, x)
                } else {
                    y1 - part(y1 - y0, x, x1)
                })
            }
            _ => None,
        })
    }
}

/// a b / c for |b| ≤ |c|, c not 0. Neither a b nor b / c is made on the way, either of which a number may not hold
/// where it holds the result.
fn proportion(a: f64, b: f64, c: f64) -> f64 {
    let [(a, i), (b, j), (c, k)] = [a, b, c].map(libm::frexp);
    libm::ldexp(a * b / c, i + j - k)
}

/// Whether the writer maps `elform` for some solid element, with or without an hourglass control.
fn solid_elform_known(elform: i32) -> bool {
    const SOLID: [ElementKind; 6] =
        [ElementKind::Tet4, ElementKind::Tet10, ElementKind::Pyramid5, ElementKind::Wedge6, ElementKind::Hex8, ElementKind::Hex20];
    SOLID.iter().any(|kind| [None, Some(Hourglass::Solid)].into_iter().any(|h| formulation(&BTreeSet::from([*kind]), elform, h).is_some()))
}

/// The formulation the writer maps to this ELFORM for every one of `kinds`.
fn formulation(kinds: &BTreeSet<ElementKind>, elform: i32, hourglass: Option<Hourglass>) -> Option<Formulation> {
    let plain = Formulation::default();
    [
        plain,
        Formulation { integration: Integration::Reduced, ..plain },
        Formulation { incompatible_modes: true, ..plain },
        Formulation { hybrid: true, ..plain },
    ]
    .into_iter()
    .find(|f| {
        kinds.iter().all(|&kind| elements::elform(kind, &SectionKind::Solid {}, *f, "").is_ok_and(|e| e.elform == elform && e.hourglass == hourglass))
    })
}

fn control_units(c: Card<'_>, units: Preset) -> Result<()> {
    let expected = super::control_units(units);
    let mut declared = Vec::new();
    for i in 0..expected.len() {
        declared.push(c.field(i));
    }
    c.only(expected.len())?;
    let same = |words: &[&str; 4]| words.iter().zip(&declared).all(|(a, b)| a.eq_ignore_ascii_case(b));
    if same(&expected) {
        return Ok(());
    }
    let hint = match Preset::ALL.into_iter().find(|p| same(&super::control_units(*p))) {
        Some(p) => format!("read it with units {}", p.label()),
        None => "none of the unit presets matches".into(),
    };
    Err(error(c.line, format!("the deck declares its units as {}, not {}; {hint}", declared.join(", "), units.label())))
}

/// Names given so far in one kind of definition.
#[derive(Default)]
struct Names {
    taken: BTreeSet<String>,
    /// The last number tried after a name, so many equal titles do not search from the start.
    last: BTreeMap<String, u32>,
}

impl Names {
    /// The title if it can be a name, else the nearest that can, else `fallback` and the id; with
    /// a number when it is taken.
    fn unique(&mut self, title: &str, fallback: &str, id: u32) -> String {
        let title = title.trim();
        let base = match fieldcraft_model::check_name("imported", title) {
            Ok(()) => title.to_string(),
            Err(_) => fieldcraft_model::suggest_name(title).unwrap_or_else(|| format!("{fallback}-{id}")),
        };
        let mut name = base.clone();
        if self.taken.contains(&name) {
            // Room for a hyphen and any u32.
            let stem: String = base.chars().take(MAX_NAME_LEN - 11).collect();
            let last = self.last.entry(stem.clone()).or_insert(1);
            while self.taken.contains(&name) {
                *last = last.saturating_add(1);
                name = format!("{stem}-{last}");
            }
        }
        self.taken.insert(name.clone());
        name
    }
}

#[cfg(test)]
mod tests;
