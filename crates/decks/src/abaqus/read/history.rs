//! Linear history import for the procedures emitted by the Abaqus writer.
//!
//! This module mirrors only the writer's current static, frequency and buckling records,
//! including surface pressures, element pressures and the gravity, body force and centrifugal
//! distributed loads. It does not interpret amplitudes, pipe pressures, constraints, discrete
//! elements, contacts or raw
//! source text; those records remain in `Read::unknown` for their own changes.
//!
//! # Format sources
//!
//! Dassault Systemes, *Abaqus 6.11 Keywords Reference Manual*: the `*STEP`, `*STATIC`,
//! `*FREQUENCY`, `*BUCKLE`, `*BOUNDARY`, `*CLOAD`, `*DLOAD`, `*DSLOAD` and `*TRANSFORM` entries. *Abaqus 6.11 Analysis
//! User's Manual*: 1.2.1 "Input syntax rules", 1.3.1 "Defining a model in Abaqus", 2.1.5
//! "Transformed coordinate systems", 6.1.2 "General and linear perturbation procedures", 32.3.1
//! "Boundary conditions in Abaqus/Standard and Abaqus/Explicit" and 32.4.1 "Applying loads:
//! overview". Each rule below names where it comes from; the ones the documentation does not
//! state are FieldCraft's own conservative choices, which leave a block unread rather than guess.
//!
//! - Model data ends at the first `*STEP` (1.3.1), so a model-level `*BOUNDARY` after a step is
//!   not model data. Keywords, parameters and labels are case-insensitive (1.2.1).
//! - `OP=MOD`, the default, modifies or adds; `OP=NEW` releases every definition of that kind
//!   in effect; one step uses the same `OP` on every block of a kind (`*BOUNDARY`, `*CLOAD`,
//!   `*DLOAD` and `*DSLOAD` entries, the last two as the own choice below; 32.3.1 "Removing boundary conditions"; 32.4.1 "Modifying
//!   loads").
//! - A general step starts from the end of the last general step; a perturbation step's
//!   boundary conditions and loads do not affect later steps (6.1.2; 32.3.1 "Boundary condition
//!   propagation"; 32.4.1).
//! - Several loads of one kind on the same target in one step add; a later step redefines a
//!   load only through the same target spelling and type, and a node loaded through a set in
//!   one step and by its label in another receives the sum (32.4.1).
//! - A boundary condition is modified only through the same node or node set it was given on;
//!   respecifying it through another target is an error (32.3.1 "Modifying boundary
//!   conditions"). A type-format and a direct-format condition on one degree of freedom conflict
//!   in model data (32.3.1 "Using the type format").
//! - Concentrated loads and boundary conditions at a node with a `*TRANSFORM` are given in its
//!   local system (2.1.5).
//! - A `*DSLOAD` row names a surface, the load type and its magnitude; `P` is a uniform pressure
//!   (`*DSLOAD` entry). A `*DLOAD` row names an element set or element, the load type and its
//!   values: `GRAV` the magnitude and the direction of the acceleration, `BX`, `BY` and `BZ` a
//!   body force per unit volume along the global axes, `CENTRIF` the square of the angular
//!   velocity, a point on the axis and the axis direction (`*DLOAD` entry).
//! - `*BUCKLE` defaults to `EIGENSOLVER=SUBSPACE`; its data line starts with the number of
//!   eigenvalues under either solver (`*BUCKLE` entry). A buckling step's base state is the end
//!   of the last general step (6.1.2).
//!
//! FieldCraft's own choices, not stated in the documentation:
//! - A degree of freedom held at zero through several targets is read, because the writer emits
//!   it for a clamp and a symmetry plane that share nodes; a non-zero value through a second
//!   target stays unread.
//! - The type-format and direct-format conflict, and a change from one boundary type to
//!   another, are applied to history data too: changing between them needs `OP=NEW`.
//! - A frequency step's boundary magnitudes count as zero when checking target overlap; the
//!   eigenproblem uses only which degrees of freedom are held.
//! - A buckling step after any general step stays unread, with or without loads, because
//!   `Procedure::Buckle` has no preloaded base state.
//! - A `*BUCKLE` without `EIGENSOLVER` is read as Lanczos only when its data line holds just the
//!   number of modes, where the two solvers' requests coincide.
//! - An unnamed step is named `ImportedStepN`, avoiding every step name in the input.
//! - `*DLOAD` element pressures: `P` on axisymmetric shells (positive along
//!   Abaqus's counter-clockwise normal, Analysis User's Guide 2016 §29.6.9) and `Pn` on edge n of
//!   2D continua (§34.4.3), each target and edge one edge set; other pressure types stay unread.
//! - Rows on a reference point (its node label or a one-node set) become loads and conditions on
//!   `Target::ReferencePoint`: a load is `Total`, the whole vector on the point. A symmetry there is not
//!   mapped and stays unread.
//! - Body and surface loads are read on named sets only: a `*DSLOAD` surface or `*DLOAD` element
//!   set given by element label, and `*DLOAD` rows of other types (pipe pressures, `BR`, face
//!   loads), stay unread. So do `BX`, `BY` and `BZ` in a model with an axisymmetric section,
//!   whose elements take `BR` and `BZ` (the writer's spelling), which the reader does not map.
//! - A `GRAV` direction must be a unit vector, to the rounding of the writer's normalisation, and
//!   a `CENTRIF` row needs a non-negative ω² and a non-zero axis, so the acceleration and angular
//!   velocity are read without rescaling the input. A zero ω² removes the centrifugal load, as
//!   zero removes any other load.
//! - Repeating a distributed load of one type on one target in one step stays unread, as for
//!   `*CLOAD`.
//! - `OP=NEW` on `*DLOAD` releases the element pressures and the body loads; on `*DSLOAD` it releases
//!   the surface pressures. One does not release the other's loads; the documentation does not
//!   state the interaction.
//! - A row on a node set holding mesh nodes and a reference node (such as the set of every node)
//!   splits by direction, FieldCraft's own choice: directions 1-2 apply to the mesh nodes and 3-5
//!   (out-of-plane translation, rotations about X and Y) to the reference point. The vendor's
//!   numbering of the reference node's own directions is not relied on; a row on the node's label
//!   or a one-node set applies every direction to the point.

use super::{Block, Limits, Read, canonical, check_work, error, label, lex, number, quantity, row_fields};
use crate::{Error, Result};
use fieldcraft_model::units::{DisplaySystem, Preset, Quantity};
use fieldcraft_model::{BoundaryCondition, Distribution, ElementEdge, Extent, Load, Model, Procedure, SectionKind, Set, Step, Symmetry, Target};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// Directions a row on a node set of mesh nodes and a reference point applies to the point: the
/// out-of-plane translation and the two in-plane rotations of generalized plane strain. Other
/// directions go to the mesh nodes.
const REFERENCE_POINT_DOFS: std::ops::RangeInclusive<u8> = 3..=5;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Family {
    Boundary,
    Force,
    /// `*DLOAD` element pressures; the key's code is [`ELEMENT_PRESSURE`] plus the loaded edge.
    Pressure,
    /// `*DSLOAD` surface pressures; the key's code is [`PRESSURE`].
    Surface,
    /// `*DLOAD` body loads; the key's code is one of [`GRAV`], [`BX`], [`BY`], [`BZ`], [`CENTRIF`].
    Body,
}

/// `*DLOAD` element pressures: the code is this plus the loaded edge (an axisymmetric shell's `P`
/// on its meridian, edge 1; a 2D continuum's `Pn` on edge n).
const ELEMENT_PRESSURE: u8 = 10;
const PRESSURE: u8 = 1;
const GRAV: u8 = 2;
const BX: u8 = 3;
const BY: u8 = 4;
const BZ: u8 = 5;
const CENTRIF: u8 = 6;
/// How far a `GRAV` direction's length may be from 1. The writer's normalisation errs by about 3.5u and
/// the reader's norm by about 2.5u (u = ε/2), about 6u = 3ε in all, within this 8ε.
const UNIT_DIRECTION: f64 = 8.0 * f64::EPSILON;

#[derive(Clone, Copy, PartialEq)]
enum BoundaryKind {
    Displacement,
    /// The input's `PINNED` shorthand.  The model representation is still a zero
    /// displacement on DOFs 1--3, but history must keep this spelling distinct
    /// from a direct DOF row so that changes require `OP=NEW`.
    Pinned,
    Fixed,
    Symmetry(Symmetry),
    Antisymmetry(Symmetry),
}

#[derive(Clone)]
struct Driven {
    value: f64,
    line: usize,
    boundary: Option<BoundaryKind>,
    members: usize,
    initial: Option<usize>,
    /// The values after the first: a `GRAV` direction, or a `CENTRIF` point and axis.
    data: [f64; 6],
}

type StateKey = (Family, String, u8);
type State = BTreeMap<StateKey, Driven>;

#[derive(Clone, Copy, Default)]
struct BoundaryOverlap {
    target: u32,
    nonzero: bool,
    multiple_zero: bool,
}

type BoundaryNodes = BTreeMap<(u32, u8), BoundaryOverlap>;

#[derive(Default)]
struct TargetIds {
    names: BTreeMap<String, u32>,
}

impl TargetIds {
    fn id(&mut self, target: &str) -> u32 {
        let next = self.names.len() as u32;
        *self.names.entry(target.to_string()).or_insert(next)
    }
}

#[derive(Clone, Default)]
struct HistoryState {
    values: State,
    /// Active boundary overlap information by resolved node/DOF. The target ID is assigned once
    /// per spelling; only the conflict facts needed by the next block are retained here.
    boundary_nodes: Arc<BoundaryNodes>,
    members: usize,
}

impl HistoryState {
    fn boundary_only(&self) -> Self {
        let values: State =
            self.values.iter().filter(|((family, _, _), _)| *family == Family::Boundary).map(|(key, driven)| (key.clone(), driven.clone())).collect();
        let members = values.values().map(|driven| driven.members).sum();
        Self { values, boundary_nodes: Arc::clone(&self.boundary_nodes), members }
    }
}

fn unsupported(line: usize, message: impl Into<String>) -> Error {
    Error::Unsupported { format: "Abaqus analysis import", what: format!("line {line}: {}", message.into()) }
}

fn allow(block: &Block<'_>, keys: &[&str]) -> Result<()> {
    if let Some(key) = block.params.keys().find(|key| !keys.contains(&key.as_str())) {
        return Err(unsupported(block.line, format!("*{} parameter {key}", block.keyword)));
    }
    Ok(())
}

fn value<'a>(block: &'a Block<'_>, key: &str, default: &'a str) -> Result<&'a str> {
    match block.params.get(key) {
        None => Ok(default),
        Some(Some(value)) if !value.is_empty() => Ok(value),
        _ => Err(error(block.line, format!("{key} requires a value"))),
    }
}

fn target_name(value: &str, line: usize) -> Result<String> {
    let value = lex::unquote(value, line)?;
    if let Ok(label) = value.parse::<u32>() {
        return Ok(label.to_string());
    }
    Ok(value.to_ascii_uppercase())
}

/// The sets read from the deck: each name in upper case, mapped to its spelling in the model.
/// Built once before the history is read, so a row naming a set is one lookup.
type InputSets = BTreeMap<String, String>;

fn actual_set_name<'a>(input_sets: &'a InputSets, target: &str, kind: &str, line: usize) -> Result<&'a str> {
    input_sets.get(&target.to_ascii_uppercase()).map(String::as_str).ok_or_else(|| error(line, format!("missing {kind} {target}")))
}

/// The name of the reference point whose node has `label`, if one does.
fn reference_point_named(model: &Model, label: u32) -> Option<String> {
    model.reference_points().iter().find(|(_, point)| point.label == label).map(|(name, _)| name.clone())
}

/// Reference-point labels indexed by node label for O(log R) membership checks.
fn reference_point_labels(model: &Model) -> BTreeMap<u32, String> {
    model.reference_points().iter().map(|(name, point)| (point.label, name.clone())).collect()
}

fn members(model: &Model, input_sets: &InputSets, references: &BTreeMap<String, Vec<u32>>, target: &str, line: usize) -> Result<Vec<u32>> {
    let target = lex::unquote(target, line)?;
    if let Ok(label) = target.parse::<u32>() {
        if model.node(label).is_some() || reference_point_named(model, label).is_some() {
            return Ok(vec![label]);
        }
        return Err(error(line, format!("missing node label {label}")));
    }
    let upper = target.to_ascii_uppercase();
    let mut nodes = Vec::new();
    let in_input = input_sets.get(&upper);
    if let Some(set_name) = in_input
        && let Some(set) = model.set(set_name)
    {
        nodes.extend(&set.nodes);
    }
    let in_refs = references.get(&upper);
    if let Some(ref_nodes) = in_refs {
        nodes.extend(ref_nodes);
    }
    if in_input.is_none() && in_refs.is_none() {
        return Err(error(line, format!("missing node set {target}")));
    }
    nodes.sort_unstable();
    nodes.dedup();
    if nodes.is_empty() {
        return Err(error(line, format!("target {target} has no nodes")));
    }
    Ok(nodes)
}

fn remove_family(state: &mut HistoryState, family: Family) {
    let removed: usize = state.values.iter().filter(|((current, _, _), _)| *current == family).map(|(_, driven)| driven.members).sum();
    if family == Family::Boundary {
        Arc::make_mut(&mut state.boundary_nodes).clear();
    }
    state.values.retain(|(current, _, _), _| *current != family);
    state.members = state.members.saturating_sub(removed);
}

fn insert(state: &mut HistoryState, key: StateKey, driven: Driven, limits: Limits, line: usize) -> Result<bool> {
    let members = driven.members;
    let new = !state.values.contains_key(&key);
    if new && state.members.saturating_add(members) > limits.members {
        return Err(error(line, "analysis membership limit reached"));
    }
    if new {
        state.members = state.members.saturating_add(members);
    }
    state.values.insert(key, driven);
    Ok(new)
}

fn apply(
    block: &Block<'_>,
    state: &mut HistoryState,
    model: &Model,
    input_sets: &InputSets,
    references: &BTreeMap<String, Vec<u32>>,
    limits: Limits,
    seen: &mut BTreeSet<StateKey>,
    target_ids: &mut TargetIds,
    clear_family: bool,
    initial: Option<usize>,
    frequency: bool,
    transformed_nodes: &BTreeSet<u32>,
) -> Result<()> {
    let boundary = block.keyword == "BOUNDARY";
    allow(block, if boundary { &["OP", "TYPE"][..] } else { &["OP"][..] })?;
    if boundary && canonical(value(block, "TYPE", "DISPLACEMENT")?) != "DISPLACEMENT" {
        return Err(unsupported(block.line, "boundary velocity and acceleration are not mapped"));
    }
    let op = canonical(value(block, "OP", "MOD")?);
    if !matches!(op.as_str(), "MOD" | "NEW") {
        return Err(error(block.line, "OP must be NEW or MOD"));
    }
    if clear_family {
        remove_family(state, if boundary { Family::Boundary } else { Family::Force });
    }
    let mut work = 0usize;
    for row in &block.rows {
        check_work(work)?;
        work = work.saturating_add(1);
        let fields = row_fields(row.text, row.line)?;
        if boundary {
            let target_text = fields.first().map(String::as_str).unwrap_or_default();
            if !(2..=4).contains(&fields.len()) {
                return Err(error(row.line, "BOUNDARY expects target, DOF/type and optional magnitude"));
            }
            let kind = canonical(fields.get(1).map(String::as_str).unwrap_or_default());
            let (dofs, value, boundary_kind) = if let Ok(first) = kind.parse::<u8>() {
                let last = fields
                    .get(2)
                    .filter(|value| !value.is_empty())
                    .map(|value| value.parse::<u8>().map_err(|_| error(row.line, "invalid boundary last DOF")))
                    .transpose()?
                    .unwrap_or(first);
                if !(1..=6).contains(&first) || last < first || last > 6 {
                    return Err(unsupported(row.line, "only structural DOFs 1..6 are mapped"));
                }
                let value = fields.get(3).filter(|value| !value.is_empty()).map(|value| number(value, row.line)).transpose()?.unwrap_or(0.0);
                ((first..=last).collect::<Vec<_>>(), value, BoundaryKind::Displacement)
            } else {
                if fields.len() != 2 {
                    return Err(error(row.line, "a named boundary has no magnitude"));
                }
                let boundary_kind = match kind.as_str() {
                    "ENCASTRE" => BoundaryKind::Fixed,
                    "XSYMM" => BoundaryKind::Symmetry(Symmetry::X),
                    "YSYMM" => BoundaryKind::Symmetry(Symmetry::Y),
                    "ZSYMM" => BoundaryKind::Symmetry(Symmetry::Z),
                    "XASYMM" => BoundaryKind::Antisymmetry(Symmetry::X),
                    "YASYMM" => BoundaryKind::Antisymmetry(Symmetry::Y),
                    "ZASYMM" => BoundaryKind::Antisymmetry(Symmetry::Z),
                    "PINNED" => BoundaryKind::Pinned,
                    _ => return Err(unsupported(row.line, format!("boundary type {kind}"))),
                };
                let dofs = match boundary_kind {
                    BoundaryKind::Fixed => vec![1, 2, 3, 4, 5, 6],
                    BoundaryKind::Symmetry(plane) => plane.dofs().list(),
                    BoundaryKind::Antisymmetry(plane) => plane.antisymmetric_dofs().list(),
                    BoundaryKind::Displacement => vec![1, 2, 3],
                    BoundaryKind::Pinned => vec![1, 2, 3],
                };
                (dofs, 0.0, boundary_kind)
            };
            let target = target_name(target_text, row.line)?;
            let target_id = target_ids.id(&target);
            let target_nodes = members(model, input_sets, references, target_text, row.line)?;
            for dof in dofs {
                let key = (Family::Boundary, target.clone(), dof);
                if !seen.insert(key.clone()) {
                    return Err(unsupported(row.line, "duplicate boundary definition for the same target and DOF in one step"));
                }
                for node in &target_nodes {
                    if let Some(old) = state.boundary_nodes.get(&(*node, dof)) {
                        let overlap_value = if frequency { 0.0 } else { value };
                        let conflict = old.multiple_zero && overlap_value != 0.0
                            || old.target != target_id && (old.nonzero && !frequency || overlap_value != 0.0);
                        if conflict {
                            return Err(unsupported(row.line, "boundary targets overlap with a nonzero value"));
                        }
                    }
                }
                if let Some(previous) = state.values.get(&key)
                    && previous.boundary != Some(boundary_kind)
                {
                    let message = match (previous.boundary, Some(boundary_kind)) {
                        (Some(BoundaryKind::Pinned), Some(BoundaryKind::Displacement))
                        | (Some(BoundaryKind::Displacement), Some(BoundaryKind::Pinned)) => {
                            "type-format and direct-format boundary changes require OP=NEW"
                        }
                        _ => "boundary type changes require OP=NEW",
                    };
                    return Err(unsupported(row.line, message));
                }
                let driven = Driven { value, line: row.line, boundary: Some(boundary_kind), members: target_nodes.len(), initial, data: [0.0; 6] };
                insert(state, key, driven, limits, row.line)?;
                if target_nodes.iter().any(|node| transformed_nodes.contains(node)) {
                    return Err(unsupported(row.line, "history target is covered by a *TRANSFORM local coordinate system"));
                }
                for node in &target_nodes {
                    check_work(work)?;
                    work = work.saturating_add(1);
                    let nodes = Arc::make_mut(&mut state.boundary_nodes);
                    if let Some(overlap) = nodes.get_mut(&(*node, dof)) {
                        if overlap.target == target_id {
                            overlap.nonzero = if frequency { false } else { value != 0.0 };
                        } else {
                            overlap.multiple_zero = true;
                            overlap.target = target_id;
                        }
                    } else {
                        nodes.insert(
                            (*node, dof),
                            BoundaryOverlap { target: target_id, nonzero: if frequency { false } else { value != 0.0 }, multiple_zero: false },
                        );
                    }
                }
            }
        } else {
            if fields.len() != 3 {
                return Err(error(row.line, "CLOAD expects node/set, DOF and magnitude"));
            }
            let dof = fields
                .get(1)
                .and_then(|value| value.parse::<u8>().ok())
                .filter(|dof| (1..=6).contains(dof))
                .ok_or_else(|| error(row.line, "CLOAD DOF must be 1..6"))?;
            let magnitude = number(fields.get(2).map(String::as_str).unwrap_or_default(), row.line)?;
            let target_text = fields.first().map(String::as_str).unwrap_or_default();
            let target = target_name(target_text, row.line)?;
            let target_nodes = members(model, input_sets, references, target_text, row.line)?;
            let key = (Family::Force, target, dof);
            if !seen.insert(key.clone()) {
                return Err(unsupported(row.line, "duplicate CLOAD definition for the same target and DOF in one step"));
            }
            let driven = Driven { value: magnitude, line: row.line, boundary: None, members: target_nodes.len(), initial, data: [0.0; 6] };
            insert(state, key, driven, limits, row.line)?;
            if target_nodes.iter().any(|node| transformed_nodes.contains(node)) {
                return Err(unsupported(row.line, "history target is covered by a *TRANSFORM local coordinate system"));
            }
        }
    }
    Ok(())
}

/// The section kind of every element a section holds, built once per step that has `*DLOAD`.
type ElementSections = BTreeMap<u32, SectionKind>;

fn element_sections(model: &Model) -> ElementSections {
    let mut out = BTreeMap::new();
    for section in model.sections().values() {
        for element in model.resolve_set_partial(&section.set).map(|set| set.elements).unwrap_or_default() {
            out.entry(element).or_insert(section.kind);
        }
    }
    out
}

/// The edge of a 2D continuum's `Pn` load type (`P1`…`P4`).
fn element_face(kind: &str) -> Option<u8> {
    kind.strip_prefix('P').and_then(|n| n.parse::<u8>().ok()).filter(|n| (1..=4).contains(n))
}

/// The elements a `*DLOAD` row names: one label or an element set.
fn pressed_elements(model: &Model, input_sets: &InputSets, target: &str, line: usize) -> Result<Vec<u32>> {
    if let Ok(label) = target.parse::<u32>() {
        return model.element(label).map(|_| vec![label]).ok_or_else(|| error(line, format!("missing element {label}")));
    }
    let set_name = input_sets.get(&target.to_ascii_uppercase()).ok_or_else(|| error(line, format!("missing element set {target}")))?;
    let elements = model.set(set_name).map(|set| set.elements.clone()).unwrap_or_default();
    if elements.is_empty() {
        return Err(error(line, format!("target {target} has no elements")));
    }
    Ok(elements)
}

/// Read one `*DLOAD` element-pressure row (`P` on an axisymmetric shell, `Pn` on a 2D continuum
/// edge) into the history state.
fn apply_element_pressure(
    line: usize,
    fields: &[String],
    kind: &str,
    state: &mut HistoryState,
    model: &Model,
    input_sets: &InputSets,
    sections: &ElementSections,
    limits: Limits,
    seen: &mut BTreeSet<StateKey>,
) -> Result<()> {
    if fields.len() != 3 {
        return Err(error(line, "*DLOAD expects an element or element set, a load type and a magnitude"));
    }
    let shell = kind == "P";
    let edge = if shell { 1 } else { element_face(kind).ok_or_else(|| unsupported(line, format!("*DLOAD load type {kind}")))? };
    let magnitude = number(fields.get(2).map(String::as_str).unwrap_or_default(), line)?;
    let target = target_name(fields.first().map(String::as_str).unwrap_or_default(), line)?;
    let elements = pressed_elements(model, input_sets, &target, line)?;
    for (index, label) in elements.iter().enumerate() {
        check_work(index)?;
        let kind_of = model.element(*label).map(|e| e.kind).ok_or_else(|| error(line, format!("missing element {label}")))?;
        let fits = match sections.get(label) {
            Some(SectionKind::AxisymmetricShell { .. }) => shell,
            Some(section) if section.is_continuum_2d() => !shell && super::super::edge_id(kind_of, edge).is_some(),
            _ => false,
        };
        if !fits {
            return Err(unsupported(
                line,
                format!("*DLOAD {kind} on element {label}: only P on axisymmetric shells and Pn on an edge of a 2D continuum are mapped"),
            ));
        }
    }
    let key = (Family::Pressure, target, ELEMENT_PRESSURE + edge);
    if !seen.insert(key.clone()) {
        return Err(unsupported(line, format!("duplicate *DLOAD {kind} for the same target in one step")));
    }
    let driven = Driven { value: magnitude, line, boundary: None, members: elements.len(), initial: None, data: [0.0; 6] };
    insert(state, key, driven, limits, line).map(|_| ())
}

/// Read one `*DSLOAD` or `*DLOAD` block into the history state. A `*DLOAD` row is an element
/// pressure where the model's edge pressure means the same: `P` on an axisymmetric shell's meridian,
/// positive along Abaqus's positive normal (node 1 → node 2 turned 90° counter-clockwise; Analysis
/// User's Guide 2016 §29.6.9), the side the model's edge pressure pushes toward; `Pn` on edge n of a
/// 2D continuum, positive against that facet's outward normal (§34.4.3), as the model's. Any other
/// load type or element leaves the step unread.
fn apply_distributed(
    block: &Block<'_>,
    state: &mut HistoryState,
    model: &Model,
    input_sets: &InputSets,
    sections: &ElementSections,
    limits: Limits,
    seen: &mut BTreeSet<StateKey>,
    clear: &[Family],
    axisymmetric: bool,
) -> Result<()> {
    let surface = block.keyword == "DSLOAD";
    allow(block, &["OP"])?;
    for family in clear {
        remove_family(state, *family);
    }
    let mut work = 0usize;
    for row in &block.rows {
        check_work(work)?;
        work = work.saturating_add(1);
        let fields = row_fields(row.text, row.line)?;
        let kind = canonical(fields.get(1).map(String::as_str).unwrap_or_default());
        if !surface && (kind == "P" || element_face(&kind).is_some()) {
            apply_element_pressure(row.line, &fields, &kind, state, model, input_sets, sections, limits, seen)?;
            continue;
        }
        let target_text = fields.first().map(String::as_str).unwrap_or_default();
        let (code, expected) = match (surface, kind.as_str()) {
            (true, "P") => (PRESSURE, 3),
            (true, _) => return Err(unsupported(row.line, format!("*DSLOAD load type {kind}"))),
            (false, "GRAV") => (GRAV, 6),
            (false, "BX") => (BX, 3),
            (false, "BY") => (BY, 3),
            (false, "BZ") => (BZ, 3),
            (false, "CENTRIF") => (CENTRIF, 9),
            (false, _) => return Err(unsupported(row.line, format!("*DLOAD load type {kind}"))),
        };
        if fields.len() != expected {
            return Err(error(row.line, format!("*{} {kind} expects {expected} fields", block.keyword)));
        }
        let mut values = [0.0; 7];
        for (slot, text) in values.iter_mut().zip(fields.iter().skip(2)) {
            *slot = number(text, row.line)?;
        }
        let [magnitude, data @ ..] = values;
        let target = target_name(target_text, row.line)?;
        if target.parse::<u32>().is_ok() {
            return Err(unsupported(row.line, "distributed loads on element labels are not mapped"));
        }
        let set_name = actual_set_name(input_sets, &target, if surface { "surface" } else { "element set" }, row.line)?;
        let set = model.set(set_name).ok_or_else(|| error(row.line, format!("missing set {target}")))?;
        let members = if surface { set.faces.len().saturating_add(set.edges.len()) } else { set.elements.len() };
        if members == 0 {
            let what = if surface { "faces or edges" } else { "elements" };
            return Err(error(row.line, format!("target {target} has no {what}")));
        }
        match code {
            GRAV => {
                let norm = data.iter().take(3).map(|value| value * value).sum::<f64>().sqrt();
                if !norm.is_finite() || (norm - 1.0).abs() > UNIT_DIRECTION {
                    return Err(unsupported(row.line, "GRAV direction must be a unit vector"));
                }
            }
            BX | BY | BZ if axisymmetric => {
                return Err(unsupported(row.line, "global body force components in an axisymmetric model are not mapped"));
            }
            CENTRIF => {
                // Checked here as well as in `Load::validate` so the warning names the row.
                let axis = data.iter().skip(3).map(|value| value * value).sum::<f64>();
                if magnitude < 0.0 || axis == 0.0 || !axis.is_finite() {
                    return Err(unsupported(row.line, "CENTRIF needs a non-negative squared angular velocity and a non-zero axis"));
                }
            }
            _ => {}
        }
        let key = (if surface { Family::Surface } else { Family::Body }, target, code);
        if !seen.insert(key.clone()) {
            return Err(unsupported(row.line, format!("duplicate *{} {kind} for the same target in one step", block.keyword)));
        }
        let driven = Driven { value: magnitude, line: row.line, boundary: None, members, initial: None, data };
        insert(state, key, driven, limits, row.line)?;
    }
    Ok(())
}

fn family_mode(body: &[Block<'_>], keyword: &str) -> Result<Option<bool>> {
    let mut found = false;
    let mut has_new = false;
    let mut all_new = true;
    for block in body.iter().filter(|block| block.keyword == keyword) {
        let op = canonical(value(block, "OP", "MOD")?);
        if !matches!(op.as_str(), "MOD" | "NEW") {
            return Err(error(block.line, "OP must be NEW or MOD"));
        }
        found = true;
        has_new |= op == "NEW";
        all_new &= op == "NEW";
    }
    if has_new && !all_new {
        return Err(unsupported(
            body.iter().find(|block| block.keyword == keyword).map(|block| block.line).unwrap_or_default(),
            format!("*{keyword} mixes OP=NEW and OP=MOD in one step"),
        ));
    }
    Ok(found.then_some(has_new))
}

fn prepare(
    block: &Block<'_>,
    body: &[Block<'_>],
    state: &HistoryState,
    model: &Model,
    input_sets: &InputSets,
    references: &BTreeMap<String, Vec<u32>>,
    limits: Limits,
    target_ids: &mut TargetIds,
    transformed_nodes: &BTreeSet<u32>,
) -> Result<(Procedure, HistoryState)> {
    allow(block, &["NAME", "NLGEOM"])?;
    if canonical(value(block, "NLGEOM", "NO")?) != "NO" {
        return Err(unsupported(block.line, "nonlinear geometry"));
    }
    if !block.rows.is_empty() {
        return Err(unsupported(block.line, "step description rows are not mapped"));
    }
    let boundary_mode = family_mode(body, "BOUNDARY")?;
    let force_mode = family_mode(body, "CLOAD")?;
    let dsload_mode = family_mode(body, "DSLOAD")?;
    let dload_mode = family_mode(body, "DLOAD")?;
    let mut procedure = None;
    let mut has_force_block = false;
    for part in body {
        match part.keyword.as_str() {
            "STATIC" => {
                allow(part, &[])?;
                if procedure.is_some() {
                    return Err(error(part.line, "multiple analysis procedures in one STEP"));
                }
                if part.rows.len() > 1 {
                    return Err(error(part.line, "STATIC has at most one data row"));
                }
                if let Some(row) = part.rows.first() {
                    let values = row_fields(row.text, row.line)?;
                    if values.len() > 4 {
                        return Err(error(row.line, "STATIC expects at most four increment/time entries"));
                    }
                    for value in values.iter().filter(|value| !value.is_empty()) {
                        if number(value, row.line)? <= 0.0 {
                            return Err(error(row.line, "STATIC increments/time must be positive"));
                        }
                    }
                }
                procedure = Some(Procedure::Static {});
            }
            "FREQUENCY" | "BUCKLE" => {
                allow(part, &["EIGENSOLVER"])?;
                if canonical(value(part, "EIGENSOLVER", "LANCZOS")?) != "LANCZOS" {
                    return Err(unsupported(part.line, "non-Lanczos eigen extraction"));
                }
                if procedure.is_some() {
                    return Err(error(part.line, "multiple analysis procedures"));
                }
                let row = part.rows.first().ok_or_else(|| error(part.line, "eigen extraction needs a mode count"))?;
                if part.rows.len() != 1 {
                    return Err(error(row.line, "eigen extraction needs one data row"));
                }
                let values = row_fields(row.text, row.line)?;
                let modes = label(values.first().map(String::as_str).unwrap_or_default(), row.line)?;
                if modes > fieldcraft_model::steps::MAX_MODES {
                    return Err(error(row.line, "mode count exceeds limit"));
                }
                let bound = |index: usize| values.get(index).filter(|value| !value.is_empty()).map(|value| number(value, row.line)).transpose();
                procedure = Some(if part.keyword == "FREQUENCY" {
                    if values.len() > 3 {
                        return Err(unsupported(row.line, "additional frequency controls"));
                    }
                    Procedure::Frequency { modes, min_hz: bound(1)?, max_hz: bound(2)? }
                } else {
                    if values.len() > 1 {
                        return Err(unsupported(row.line, "buckling shift and extraction controls"));
                    }
                    Procedure::Buckle { modes, shift: None }
                });
            }
            "BOUNDARY" => {}
            "CLOAD" | "DSLOAD" | "DLOAD" => has_force_block = true,
            "OUTPUT" | "NODEOUTPUT" | "ELEMENTOUTPUT" | "NODEPRINT" | "ELPRINT" | "ENERGYOUTPUT" | "PREPRINT" => {}
            _ => return Err(unsupported(part.line, format!("*{} in STEP", part.keyword))),
        }
    }
    let procedure = procedure.ok_or_else(|| unsupported(block.line, "STEP has no supported procedure"))?;
    if matches!(procedure, Procedure::Frequency { .. }) && has_force_block {
        return Err(unsupported(block.line, "CLOAD, DSLOAD and DLOAD have no effect in a frequency step"));
    }
    let sections = if dload_mode.is_some() { element_sections(model) } else { ElementSections::new() };
    let frequency = matches!(procedure, Procedure::Frequency { .. });
    let mut next = state.clone();
    let mut seen = BTreeSet::new();
    let mut boundary_cleared = false;
    let mut force_cleared = false;
    let mut dsload_cleared = false;
    let mut dload_cleared = false;
    let axisymmetric = model.sections().values().any(|section| section.kind.extent() == Some(Extent::Revolved));
    for part in body {
        match part.keyword.as_str() {
            "BOUNDARY" => {
                let clear = boundary_mode == Some(true) && !boundary_cleared;
                apply(part, &mut next, model, input_sets, references, limits, &mut seen, target_ids, clear, None, frequency, transformed_nodes)?;
                boundary_cleared |= clear;
            }
            "CLOAD" => {
                let clear = force_mode == Some(true) && !force_cleared;
                apply(part, &mut next, model, input_sets, references, limits, &mut seen, target_ids, clear, None, false, transformed_nodes)?;
                force_cleared |= clear;
            }
            "DSLOAD" | "DLOAD" => {
                let (mode, done, families): (_, _, &[Family]) = if part.keyword == "DSLOAD" {
                    (dsload_mode, &mut dsload_cleared, &[Family::Surface])
                } else {
                    (dload_mode, &mut dload_cleared, &[Family::Pressure, Family::Body])
                };
                let clear = mode == Some(true) && !*done;
                apply_distributed(
                    part,
                    &mut next,
                    model,
                    input_sets,
                    &sections,
                    limits,
                    &mut seen,
                    if clear { families } else { &[] },
                    axisymmetric,
                )?;
                *done |= clear;
            }
            _ => {}
        }
    }
    Ok((procedure, next))
}

fn reserve_model_names(model: &Model) -> BTreeSet<String> {
    model.sets().keys().chain(model.boundary_conditions().keys()).chain(model.loads().keys()).map(|name| name.to_ascii_uppercase()).collect()
}

fn allocate_name(reserved: &mut BTreeSet<String>, sequence: &mut usize, line: usize) -> Result<String> {
    for _ in 0..=fieldcraft_model::MAX_DEFINITIONS {
        *sequence = sequence.saturating_add(1);
        let name = format!("InpAnalysis{sequence}");
        if reserved.insert(name.to_ascii_uppercase()) {
            return Ok(name);
        }
    }
    Err(error(line, "analysis name allocation limit reached"))
}

#[derive(Clone)]
struct BoundaryNode {
    kind: BoundaryKind,
    values: [Option<f64>; 6],
    targets: BTreeSet<String>,
    line: usize,
}

#[derive(Clone)]
struct BoundaryGroup {
    kind: BoundaryKind,
    values: [Option<f64>; 6],
    nodes: BTreeSet<u32>,
    targets: BTreeSet<String>,
    line: usize,
}

#[derive(Clone)]
struct LoadNode {
    vector: [f64; 3],
    targets: BTreeSet<String>,
    line: usize,
}

#[derive(Clone)]
struct LoadGroup {
    moment: bool,
    vector: [f64; 3],
    nodes: BTreeSet<u32>,
    targets: BTreeSet<String>,
    line: usize,
}

fn boundary_key(kind: BoundaryKind) -> u8 {
    match kind {
        BoundaryKind::Displacement => 0,
        BoundaryKind::Pinned => 1,
        BoundaryKind::Fixed => 2,
        BoundaryKind::Symmetry(Symmetry::X) => 3,
        BoundaryKind::Symmetry(Symmetry::Y) => 4,
        BoundaryKind::Symmetry(Symmetry::Z) => 5,
        BoundaryKind::Symmetry(Symmetry::Normal(_)) => 6,
        BoundaryKind::Antisymmetry(Symmetry::X) => 7,
        BoundaryKind::Antisymmetry(Symmetry::Y) => 8,
        BoundaryKind::Antisymmetry(Symmetry::Z) => 9,
        BoundaryKind::Antisymmetry(Symmetry::Normal(_)) => 10,
    }
}

fn optional_bits(value: Option<f64>) -> u64 {
    value.map(|value| value.to_bits().wrapping_add(1)).unwrap_or(0)
}

fn target_key(target: &Target) -> String {
    match target {
        Target::Set(name) => format!("set:{name}"),
        Target::ReferencePoint(name) => format!("reference:{name}"),
    }
}

fn boundary_identity(boundary: &BoundaryCondition) -> String {
    match boundary {
        BoundaryCondition::Fixed { target } => format!("fixed:{}", target_key(target)),
        BoundaryCondition::PerfectConductor { target } => format!("perfect_conductor:{}", target_key(target)),
        BoundaryCondition::Conductor { target, conductivity, permeability } => {
            format!("conductor:{}:{conductivity:?}:{permeability:?}", target_key(target))
        }
        BoundaryCondition::WaveguidePort { target, port } => format!("waveguide_port:{}:{port}", target_key(target)),
        BoundaryCondition::LumpedPort { target, port, resistance, direction } => {
            format!("lumped_port:{}:{port}:{resistance:?}:{direction:?}", target_key(target))
        }
        BoundaryCondition::Frictionless { target } => format!("frictionless:{}", target_key(target)),
        BoundaryCondition::Cylindrical { target, origin, axis, radial, axial, tangential } => {
            let bits = origin.iter().chain(axis).map(|v| format!("{:016x}", v.to_bits()));
            let components = [radial, axial, tangential].into_iter().map(|v| format!("{:016x}", optional_bits(*v)));
            format!("cylindrical:{}:{}", bits.chain(components).collect::<Vec<_>>().join(":"), target_key(target))
        }
        BoundaryCondition::Absorbing { target } => format!("absorbing:{}", target_key(target)),
        BoundaryCondition::MatchedLayer { target, reflection } => format!("matched_layer:{}:{reflection:?}", target_key(target)),
        BoundaryCondition::Symmetry { target, plane } | BoundaryCondition::Antisymmetry { target, plane } => {
            let kind = if matches!(boundary, BoundaryCondition::Antisymmetry { .. }) { "antisymmetry" } else { "symmetry" };
            let plane = match plane {
                Symmetry::X => "x".to_string(),
                Symmetry::Y => "y".to_string(),
                Symmetry::Z => "z".to_string(),
                Symmetry::Normal(normal) => format!("normal:{}", bits(normal)),
            };
            format!("{kind}:{plane}:{}", target_key(target))
        }
        BoundaryCondition::Displacement { target, values } => {
            let values = values.iter().map(|value| format!("{:016x}", optional_bits(*value))).collect::<Vec<_>>().join(":");
            format!("displacement:{values}:{}", target_key(target))
        }
        BoundaryCondition::Temperature { target, value } => format!("temperature:{:016x}:{}", value.to_bits(), target_key(target)),
        BoundaryCondition::MagneticPotential { target, value } => {
            format!("magnetic_potential:{:016x}:{}", value.to_bits(), target_key(target))
        }
    }
}

fn load_identity(load: &Load) -> Option<String> {
    match load {
        Load::Force { target, vector, distribution } => Some(format!("force:{}:{}:{distribution:?}", target_key(target), bits(vector))),
        Load::Moment { target, vector, distribution } => Some(format!("moment:{}:{}:{distribution:?}", target_key(target), bits(vector))),
        Load::Pressure { set, magnitude } => Some(format!("pressure:{set}:{:016x}", magnitude.to_bits())),
        Load::Gravity { acceleration, set } => Some(format!("gravity:{set:?}:{}", bits(acceleration))),
        Load::BodyForce { set, vector } => Some(format!("body_force:{set}:{}", bits(vector))),
        Load::Centrifugal { angular_velocity, point, axis, set } => {
            Some(format!("centrifugal:{set:?}:{:016x}:{}:{}", angular_velocity.to_bits(), bits(point), bits(axis)))
        }
        _ => None,
    }
}

fn bits([x, y, z]: &[f64; 3]) -> String {
    format!("{:016x}:{:016x}:{:016x}", x.to_bits(), y.to_bits(), z.to_bits())
}

/// A load whose magnitude is zero: the history state removes it instead of
/// adding an empty definition.
fn is_zero_load(load: &Load) -> bool {
    match load {
        Load::Force { vector, .. } | Load::Moment { vector, .. } | Load::Gravity { acceleration: vector, .. } | Load::BodyForce { vector, .. } => {
            vector.iter().all(|value| *value == 0.0)
        }
        Load::Pressure { magnitude, .. } => *magnitude == 0.0,
        Load::Centrifugal { angular_velocity, .. } => *angular_velocity == 0.0,
        _ => false,
    }
}

#[derive(Clone, Copy)]
enum LoadSource {
    Set,
    Node,
}

fn load_identity_for(load: &Load, source: LoadSource) -> Option<String> {
    // The model target may be the same set after materialization, but the
    // input target spelling is part of CLOAD identity: a set row and a node
    // row add instead of collapsing into one definition.
    let source = match source {
        LoadSource::Set => "set",
        LoadSource::Node => "node",
    };
    Some(format!("{source}:{}", load_identity(load)?))
}

struct SetIndex {
    by_name: BTreeMap<String, (String, Vec<u32>)>,
    by_nodes: BTreeMap<Vec<u32>, String>,
}

impl SetIndex {
    fn from_model(model: &Model) -> Self {
        let mut index = Self { by_name: BTreeMap::new(), by_nodes: BTreeMap::new() };
        for name in model.sets().keys() {
            let nodes = model.resolve_set_partial(name).map(|set| set.nodes).unwrap_or_default();
            index.insert(name, &nodes);
        }
        index
    }

    fn insert(&mut self, name: &str, nodes: &[u32]) {
        self.by_name.insert(name.to_ascii_uppercase(), (name.to_string(), nodes.to_vec()));
        self.by_nodes.entry(nodes.to_vec()).or_insert_with(|| name.to_string());
    }

    fn named(&self, identity: &str, nodes: &[u32]) -> Option<String> {
        self.by_name.get(identity).filter(|(_, current)| current == nodes).map(|(name, _)| name.clone())
    }

    fn alias_named(&mut self, identity: &str, name: &str, nodes: &[u32]) {
        self.by_name.insert(identity.to_string(), (name.to_string(), nodes.to_vec()));
    }
}

struct DefinitionIndex {
    boundaries: BTreeMap<String, String>,
    loads: BTreeMap<String, String>,
}

impl DefinitionIndex {
    fn from_model(model: &Model) -> Self {
        let boundaries = model.boundary_conditions().iter().map(|(name, boundary)| (boundary_identity(boundary), name.clone())).collect();
        let loads = model.loads().iter().filter_map(|(name, load)| load_identity_for(load, LoadSource::Set).map(|key| (key, name.clone()))).collect();
        Self { boundaries, loads }
    }

    /// The name of an existing load with the same identity, or a new name with
    /// the load staged for adding.
    fn load_name(
        &mut self,
        load: Load,
        source: LoadSource,
        reserved: &mut BTreeSet<String>,
        sequence: &mut usize,
        staged: &mut Vec<(String, Load)>,
        line: usize,
    ) -> Result<String> {
        let key = load_identity_for(&load, source).ok_or_else(|| error(line, "internal load mapping produced no identity"))?;
        if let Some(name) = self.loads.get(&key) {
            return Ok(name.clone());
        }
        let name = allocate_name(reserved, sequence, line)?;
        self.loads.insert(key, name.clone());
        staged.push((name.clone(), load));
        Ok(name)
    }
}

struct Materialized {
    sets: Vec<(String, Set)>,
    boundaries: Vec<(String, BoundaryCondition)>,
    loads: Vec<(String, Load)>,
    step: Step,
    sequence: usize,
}

fn restore_target(
    index: &mut SetIndex,
    identities: &BTreeSet<String>,
    nodes: &[u32],
    line: usize,
    sequence: &mut usize,
    reserved: &mut BTreeSet<String>,
    staged: &mut Vec<(String, Set)>,
) -> Result<String> {
    let named_target = identities.iter().any(|identity| identity.parse::<u32>().is_err());
    for identity in identities {
        if identity.parse::<u32>().is_ok() {
            continue;
        }
        if let Some(name) = index.named(identity, nodes) {
            return Ok(name);
        }
    }
    if !named_target && let Some(name) = index.by_nodes.get(nodes) {
        return Ok(name.clone());
    }
    let name = allocate_name(reserved, sequence, line)?;
    let set = Set { nodes: nodes.to_vec(), ..Set::default() };
    index.insert(&name, nodes);
    for identity in identities.iter().filter(|identity| identity.parse::<u32>().is_err()) {
        index.alias_named(identity, &name, nodes);
    }
    staged.push((name.clone(), set));
    Ok(name)
}

fn cached_members(
    model: &Model,
    input_sets: &InputSets,
    references: &BTreeMap<String, Vec<u32>>,
    cache: &mut BTreeMap<String, Vec<u32>>,
    target: &str,
    line: usize,
) -> Result<Vec<u32>> {
    if let Some(nodes) = cache.get(target) {
        return Ok(nodes.clone());
    }
    let nodes = members(model, input_sets, references, target, line)?;
    cache.insert(target.to_string(), nodes.clone());
    Ok(nodes)
}

fn set_boundary_dof(values: &mut [Option<f64>; 6], kind: BoundaryKind, dof: u8, driven: &Driven, units: &DisplaySystem) -> Result<()> {
    if matches!(kind, BoundaryKind::Displacement) {
        let kind_quantity = if dof <= 3 { Quantity::Length } else { Quantity::Angle };
        let value = quantity(units, kind_quantity, driven.value, driven.line)?;
        let slot = values.get_mut(usize::from(dof - 1)).ok_or_else(|| error(driven.line, "boundary DOF is outside the stored values"))?;
        *slot = Some(value);
    }
    Ok(())
}

fn materialize(
    model: &Model,
    input_sets: &InputSets,
    references: &BTreeMap<String, Vec<u32>>,
    mut step: Step,
    state: &HistoryState,
    units: &DisplaySystem,
    mut sequence: usize,
    frequency: bool,
    set_index: &mut SetIndex,
    definitions: &mut DefinitionIndex,
    reserved: &mut BTreeSet<String>,
    target_cache: &mut BTreeMap<String, Vec<u32>>,
) -> Result<Materialized> {
    let mut boundary_nodes: BTreeMap<(u8, u32), BoundaryNode> = BTreeMap::new();
    let mut boundary_targets: BTreeMap<(String, u8), BoundaryGroup> = BTreeMap::new();
    let mut load_nodes: BTreeMap<(bool, u32), LoadNode> = BTreeMap::new();
    let mut load_targets: BTreeMap<(String, bool), LoadGroup> = BTreeMap::new();
    // Keyed by the row's target spelling too, as `boundary_targets` is: a label row and a set row on
    // the same point stay two conditions, so neither value is dropped.
    let mut point_boundaries: BTreeMap<(String, u8, u32), BoundaryNode> = BTreeMap::new();
    let mut point_loads: BTreeMap<(bool, u32), LoadNode> = BTreeMap::new();
    let mut staged_sets: Vec<(String, Set)> = Vec::new();
    let mut distributed: Vec<(usize, Load)> = Vec::new();
    let mut body_forces: BTreeMap<&str, (usize, [f64; 3])> = BTreeMap::new();
    let point_names = reference_point_labels(model);
    let mut work = 0usize;
    for ((family, target, dof), driven) in &state.values {
        check_work(work)?;
        work = work.saturating_add(1);
        if *family == Family::Pressure {
            // A zero pressure removes the load: no set is staged for it.
            if frequency || driven.value == 0.0 {
                continue;
            }
            let (line, edge) = (driven.line, dof.saturating_sub(ELEMENT_PRESSURE));
            // One edge set per target and edge, shared by every step that loads it.
            let identity = format!("ELEMENT-PRESSURE:{target}:{edge}");
            let set = match set_index.named(&identity, &[]) {
                Some(name) => name,
                None => {
                    let edges = pressed_elements(model, input_sets, target, line)?.into_iter().map(|element| ElementEdge { element, edge }).collect();
                    let name = allocate_name(reserved, &mut sequence, line)?;
                    set_index.alias_named(&identity, &name, &[]);
                    staged_sets.push((name.clone(), Set { edges, ..Set::default() }));
                    name
                }
            };
            distributed.push((line, Load::Pressure { set, magnitude: quantity(units, Quantity::Pressure, driven.value, line)? }));
            continue;
        }
        if matches!(family, Family::Surface | Family::Body) {
            if frequency {
                continue;
            }
            let line = driven.line;
            let [d0, d1, d2, d3, d4, d5] = driven.data;
            let component = match *dof {
                BX => Some(0),
                BY => Some(1),
                BZ => Some(2),
                _ => None,
            };
            if let (Family::Body, Some(component)) = (family, component) {
                let entry = body_forces.entry(target.as_str()).or_insert((line, [0.0; 3]));
                let slot = entry.1.get_mut(component).ok_or_else(|| error(line, "body force component is outside the vector"))?;
                *slot = quantity(units, Quantity::ForcePerVolume, driven.value, line)?;
                continue;
            }
            let set = actual_set_name(input_sets, target, if *family == Family::Surface { "surface" } else { "element set" }, line)?.to_string();
            let load = match (family, *dof) {
                (Family::Surface, _) => Load::Pressure { set, magnitude: quantity(units, Quantity::Pressure, driven.value, line)? },
                (_, GRAV) => {
                    let mut acceleration = [0.0; 3];
                    for (slot, direction) in acceleration.iter_mut().zip([d0, d1, d2]) {
                        *slot = quantity(units, Quantity::Acceleration, driven.value * direction, line)?;
                    }
                    Load::Gravity { acceleration, set: Some(set) }
                }
                (_, CENTRIF) => {
                    let length = |value: f64| quantity(units, Quantity::Length, value, line);
                    Load::Centrifugal {
                        angular_velocity: quantity(units, Quantity::AngularVelocity, driven.value.sqrt(), line)?,
                        point: [length(d0)?, length(d1)?, length(d2)?],
                        axis: [d3, d4, d5],
                        set: Some(set),
                    }
                }
                _ => return Err(error(line, "internal distributed load code is not mapped")),
            };
            distributed.push((line, load));
            continue;
        }
        let nodes = cached_members(model, input_sets, references, target_cache, target, driven.line)?;
        let (ref_nodes, mesh_nodes): (Vec<u32>, Vec<u32>) =
            if point_names.is_empty() { (Vec::new(), nodes) } else { nodes.into_iter().partition(|node| point_names.contains_key(node)) };
        // A set holding both mesh nodes and a reference point splits its rows by direction.
        let (ref_nodes, mesh_nodes) = if ref_nodes.is_empty() || mesh_nodes.is_empty() {
            (ref_nodes, mesh_nodes)
        } else if REFERENCE_POINT_DOFS.contains(dof) {
            (ref_nodes, Vec::new())
        } else {
            (Vec::new(), mesh_nodes)
        };
        match family {
            Family::Boundary => {
                let Some(kind) = driven.boundary else { continue };
                for label in ref_nodes {
                    let entry = point_boundaries.entry((target.clone(), boundary_key(kind), label)).or_insert_with(|| BoundaryNode {
                        kind,
                        values: [None; 6],
                        targets: BTreeSet::new(),
                        line: driven.line,
                    });
                    entry.targets.insert(target.clone());
                    set_boundary_dof(&mut entry.values, kind, *dof, driven, units)?;
                }
                for node in mesh_nodes {
                    if target.parse::<u32>().is_ok() {
                        let key = (boundary_key(kind), node);
                        let entry = boundary_nodes.entry(key).or_insert_with(|| BoundaryNode {
                            kind,
                            values: [None; 6],
                            targets: BTreeSet::new(),
                            line: driven.line,
                        });
                        entry.targets.insert(target.clone());
                        set_boundary_dof(&mut entry.values, kind, *dof, driven, units)?;
                    } else {
                        let key = (target.clone(), boundary_key(kind));
                        let entry = boundary_targets.entry(key).or_insert_with(|| BoundaryGroup {
                            kind,
                            values: [None; 6],
                            nodes: BTreeSet::new(),
                            targets: BTreeSet::new(),
                            line: driven.line,
                        });
                        entry.nodes.insert(node);
                        entry.targets.insert(target.clone());
                        set_boundary_dof(&mut entry.values, kind, *dof, driven, units)?;
                    }
                }
            }
            Family::Force if !frequency => {
                let moment = *dof > 3;
                let kind_quantity = if moment { Quantity::Moment } else { Quantity::Force };
                let component = usize::from((*dof - 1) % 3);
                let value = quantity(units, kind_quantity, driven.value, driven.line)?;
                for label in ref_nodes {
                    let entry = point_loads.entry((moment, label)).or_insert_with(|| LoadNode {
                        vector: [0.0; 3],
                        targets: BTreeSet::new(),
                        line: driven.line,
                    });
                    entry.targets.insert(target.clone());
                    let slot = entry.vector.get_mut(component).ok_or_else(|| error(driven.line, "load DOF is outside the stored vector"))?;
                    *slot += value;
                }
                if !mesh_nodes.is_empty() {
                    if target.parse::<u32>().is_ok() {
                        for node in mesh_nodes {
                            let entry = load_nodes.entry((moment, node)).or_insert_with(|| LoadNode {
                                vector: [0.0; 3],
                                targets: BTreeSet::new(),
                                line: driven.line,
                            });
                            entry.targets.insert(target.clone());
                            let slot = entry.vector.get_mut(component).ok_or_else(|| error(driven.line, "load DOF is outside the stored vector"))?;
                            *slot += value;
                        }
                    } else {
                        let entry = load_targets.entry((target.clone(), moment)).or_insert_with(|| LoadGroup {
                            moment,
                            vector: [0.0; 3],
                            nodes: BTreeSet::new(),
                            targets: BTreeSet::new(),
                            line: driven.line,
                        });
                        entry.nodes.extend(mesh_nodes);
                        entry.targets.insert(target.clone());
                        let slot = entry.vector.get_mut(component).ok_or_else(|| error(driven.line, "load DOF is outside the stored vector"))?;
                        *slot += value;
                    }
                }
            }
            Family::Force | Family::Pressure | Family::Surface | Family::Body => {}
        }
    }
    for (target, (line, vector)) in body_forces {
        let set = actual_set_name(input_sets, target, "element set", line)?.to_string();
        distributed.push((line, Load::BodyForce { set, vector }));
    }

    let mut boundary_groups: BTreeMap<(u8, [u64; 6]), BoundaryGroup> = BTreeMap::new();
    for ((_, node), entry) in boundary_nodes {
        let key = (boundary_key(entry.kind), entry.values.map(optional_bits));
        let group = boundary_groups.entry(key).or_insert_with(|| BoundaryGroup {
            kind: entry.kind,
            values: entry.values,
            nodes: BTreeSet::new(),
            targets: BTreeSet::new(),
            line: entry.line,
        });
        group.nodes.insert(node);
        group.targets.extend(entry.targets);
    }
    let mut load_groups: BTreeMap<(bool, [u64; 3]), LoadGroup> = BTreeMap::new();
    for ((moment, node), entry) in load_nodes {
        let key = (moment, entry.vector.map(f64::to_bits));
        let group = load_groups.entry(key).or_insert_with(|| LoadGroup {
            moment,
            vector: entry.vector,
            nodes: BTreeSet::new(),
            targets: BTreeSet::new(),
            line: entry.line,
        });
        group.nodes.insert(node);
        group.targets.extend(entry.targets);
    }

    let mut sets = staged_sets;
    let mut boundaries = Vec::new();
    let mut loads = Vec::new();
    let mut boundary_groups: Vec<BoundaryGroup> = boundary_groups.into_values().collect();
    boundary_groups.extend(boundary_targets.into_values());
    for group in boundary_groups {
        let nodes: Vec<u32> = group.nodes.into_iter().collect();
        let set_name = restore_target(set_index, &group.targets, &nodes, group.line, &mut sequence, reserved, &mut sets)?;
        let target = Target::Set(set_name);
        let boundary = match group.kind {
            BoundaryKind::Fixed => BoundaryCondition::Fixed { target },
            BoundaryKind::Symmetry(plane) => BoundaryCondition::Symmetry { target, plane },
            BoundaryKind::Antisymmetry(plane) => BoundaryCondition::Antisymmetry { target, plane },
            BoundaryKind::Displacement => BoundaryCondition::Displacement { target, values: group.values },
            BoundaryKind::Pinned => BoundaryCondition::Displacement { target, values: [Some(0.0), Some(0.0), Some(0.0), None, None, None] },
        };
        let key = boundary_identity(&boundary);
        let name = if let Some(name) = definitions.boundaries.get(&key) {
            name.clone()
        } else {
            let name = allocate_name(reserved, &mut sequence, group.line)?;
            definitions.boundaries.insert(key, name.clone());
            boundaries.push((name.clone(), boundary));
            name
        };
        step.boundary_conditions.insert(name);
    }
    let load_groups: Vec<(LoadSource, LoadGroup)> = load_targets
        .into_values()
        .map(|group| (LoadSource::Set, group))
        .chain(load_groups.into_values().map(|group| (LoadSource::Node, group)))
        .collect();
    for (source, group) in load_groups {
        if group.vector.iter().all(|value| *value == 0.0) {
            continue;
        }
        let nodes: Vec<u32> = group.nodes.into_iter().collect();
        let set_name = restore_target(set_index, &group.targets, &nodes, group.line, &mut sequence, reserved, &mut sets)?;
        let target = Target::Set(set_name);
        let load = if group.moment {
            Load::Moment { target, vector: group.vector, distribution: Distribution::PerNode }
        } else {
            Load::Force { target, vector: group.vector, distribution: Distribution::PerNode }
        };
        step.loads.insert(definitions.load_name(load, source, reserved, &mut sequence, &mut loads, group.line)?);
    }
    for (line, load) in distributed {
        if !is_zero_load(&load) {
            step.loads.insert(definitions.load_name(load, LoadSource::Set, reserved, &mut sequence, &mut loads, line)?);
        }
    }
    for ((_, _, label), entry) in point_boundaries {
        let Some(point) = reference_point_named(model, label) else {
            return Err(error(entry.line, format!("reference node {label} is not a reference point")));
        };
        let target = Target::ReferencePoint(point);
        let boundary = match entry.kind {
            BoundaryKind::Fixed => BoundaryCondition::Fixed { target },
            BoundaryKind::Displacement => BoundaryCondition::Displacement { target, values: entry.values },
            BoundaryKind::Pinned => BoundaryCondition::Displacement { target, values: [Some(0.0), Some(0.0), Some(0.0), None, None, None] },
            BoundaryKind::Symmetry(_) | BoundaryKind::Antisymmetry(_) => {
                return Err(unsupported(entry.line, "a symmetry boundary on a reference point"));
            }
        };
        let key = boundary_identity(&boundary);
        let name = if let Some(name) = definitions.boundaries.get(&key) {
            name.clone()
        } else {
            let name = allocate_name(reserved, &mut sequence, entry.line)?;
            definitions.boundaries.insert(key, name.clone());
            boundaries.push((name.clone(), boundary));
            name
        };
        step.boundary_conditions.insert(name);
    }
    for ((moment, label), entry) in point_loads {
        if entry.vector.iter().all(|value| *value == 0.0) {
            continue;
        }
        let Some(point) = reference_point_named(model, label) else {
            return Err(error(entry.line, format!("reference node {label} is not a reference point")));
        };
        let target = Target::ReferencePoint(point);
        let load = if moment {
            Load::Moment { target, vector: entry.vector, distribution: Distribution::Total }
        } else {
            Load::Force { target, vector: entry.vector, distribution: Distribution::Total }
        };
        let Some(key) = load_identity_for(&load, LoadSource::Node) else {
            return Err(error(entry.line, "internal load mapping did not produce a force or moment"));
        };
        let name = if let Some(name) = definitions.loads.get(&key) {
            name.clone()
        } else {
            let name = allocate_name(reserved, &mut sequence, entry.line)?;
            definitions.loads.insert(key, name.clone());
            loads.push((name.clone(), load));
            name
        };
        step.loads.insert(name);
    }
    Ok(Materialized { sets, boundaries, loads, step, sequence })
}

fn rollback(model: &mut Model, loads: &[String], boundaries: &[String], sets: &[String]) {
    for name in loads.iter().rev() {
        let _ = model.remove_load(name);
    }
    for name in boundaries.iter().rev() {
        let _ = model.remove_boundary_condition(name);
    }
    for name in sets.iter().rev() {
        let _ = model.remove_set(name);
    }
}

fn commit(model: &mut Model, plan: Materialized, line: usize) -> Result<()> {
    let Materialized { sets, boundaries, loads, step, .. } = plan;
    let mut added_sets = Vec::new();
    let mut added_boundaries = Vec::new();
    let mut added_loads = Vec::new();
    for (name, set) in sets {
        if let Err(add_error) = model.add_set(&name, set) {
            rollback(model, &added_loads, &added_boundaries, &added_sets);
            return Err(error(line, add_error.to_string()));
        }
        added_sets.push(name);
    }
    for (name, boundary) in boundaries {
        if let Err(add_error) = model.add_boundary_condition(&name, boundary) {
            rollback(model, &added_loads, &added_boundaries, &added_sets);
            return Err(error(line, add_error.to_string()));
        }
        added_boundaries.push(name);
    }
    for (name, load) in loads {
        if let Err(add_error) = model.add_load(&name, load) {
            rollback(model, &added_loads, &added_boundaries, &added_sets);
            return Err(error(line, add_error.to_string()));
        }
        added_loads.push(name);
    }
    if let Err(add_error) = model.add_step(step, None) {
        rollback(model, &added_loads, &added_boundaries, &added_sets);
        return Err(error(line, add_error.to_string()));
    }
    Ok(())
}

fn cancelled(error: &Error) -> bool {
    matches!(error, Error::Model(fieldcraft_model::Error::Cancelled))
}

fn with_line(error: Error, line: usize) -> Error {
    match error {
        Error::Unsupported { .. } | Error::Parse { .. } => error,
        other => unsupported(line, other.to_string()),
    }
}

fn report_unread(read: &mut Read, error: Error, line: usize, suffix: &str) -> Result<()> {
    if cancelled(&error) {
        return Err(error);
    }
    read.warnings.push(format!("{}; {suffix}", with_line(error, line)));
    Ok(())
}

fn rebuild_unknown(read: &mut Read, consumed: &BTreeSet<usize>) {
    let remaining: Vec<_> = read.unknown_all.iter().filter(|unknown| !consumed.contains(&unknown.line)).cloned().collect();
    read.unknown_count = remaining.len();
    read.unknown = remaining.iter().take(super::MAX_UNKNOWN_SHOWN).cloned().collect();
    read.unknown_all = remaining;
}

/// Import the supported linear history blocks and remove only those blocks from the unread report.
pub(super) fn import(text: &str, read: &mut Read, preset: Preset, limits: Limits) -> Result<()> {
    let blocks = lex::blocks(text, super::MAX_RECORDS)?;
    let input_sets: InputSets = read.model.sets().keys().map(|name| (name.to_ascii_uppercase(), name.clone())).collect();
    let references = read.reference_sets.clone();
    let unresolved_transform_line = read.transforms.iter().find(|transform| transform.target.is_none()).map(|transform| transform.line);
    if let Some(line) = unresolved_transform_line {
        report_unread(
            read,
            unsupported(line, "*TRANSFORM NSET cannot be resolved; local coordinate coverage is unknown"),
            line,
            "all history remains unread",
        )?;
        return Ok(());
    }
    let transform_targets: BTreeMap<String, usize> =
        read.transforms.iter().filter_map(|transform| transform.target.clone().map(|target| (target, transform.line))).collect();
    let mut transformed_nodes = BTreeSet::new();
    for (target, line) in transform_targets {
        let upper = target.to_ascii_uppercase();
        let mesh_nodes = input_sets.get(&upper).and_then(|name| read.model.set(name)).map(|set| set.nodes.as_slice()).unwrap_or_default();
        let ref_nodes = references.get(&upper).map(Vec::as_slice).unwrap_or_default();
        if mesh_nodes.is_empty() && ref_nodes.is_empty() {
            report_unread(
                read,
                unsupported(line, "*TRANSFORM NSET cannot be resolved; local coordinate coverage is unknown"),
                line,
                "all history remains unread",
            )?;
            return Ok(());
        }
        transformed_nodes.extend(mesh_nodes);
        transformed_nodes.extend(ref_nodes);
    }
    let mut consumed = BTreeSet::new();
    let mut state = HistoryState::default();
    let mut target_ids = TargetIds::default();
    let mut sequence = 0usize;
    let mut history_members = 0usize;
    let mut set_index = SetIndex::from_model(&read.model);
    let mut definitions = DefinitionIndex::from_model(&read.model);
    let mut reserved = reserve_model_names(&read.model);
    let mut target_cache = BTreeMap::new();
    let units = DisplaySystem::new(preset);
    let mut initial_seen = BTreeSet::new();
    let mut initial_new_cleared = false;
    let mut seen_step = false;
    let reserved_step_names: BTreeSet<String> = blocks
        .iter()
        .filter(|candidate| candidate.keyword == "STEP")
        .filter_map(|candidate| candidate.params.get("NAME").and_then(|value| value.as_deref()))
        .filter_map(|raw| lex::unquote(raw, 0).ok())
        .filter(|name| !name.is_empty())
        .map(|name| name.to_ascii_uppercase())
        .collect();
    let mut imported_step_names: BTreeSet<String> = read.model.steps().iter().map(|step| step.name.to_ascii_uppercase()).collect();
    let mut generated_step_sequence = read.model.steps().len() + 1;
    let mut seen_general_step = false;
    let mut index = 0usize;
    while index < blocks.len() {
        let Some(block) = blocks.get(index) else { break };
        if block.keyword == "BOUNDARY" {
            if seen_step {
                report_unread(
                    read,
                    unsupported(block.line, "model-level *BOUNDARY appears after a *STEP"),
                    block.line,
                    "this and subsequent steps remain unread",
                )?;
                break;
            }
            let op = match value(block, "OP", "MOD") {
                Ok(value) => canonical(value),
                Err(error) => {
                    report_unread(read, error, block.line, "this and subsequent steps remain unread")?;
                    return Ok(());
                }
            };
            let clear = op == "NEW" && !initial_new_cleared;
            if let Err(error) = apply(
                block,
                &mut state,
                &read.model,
                &input_sets,
                &references,
                limits,
                &mut initial_seen,
                &mut target_ids,
                clear,
                Some(block.line),
                false,
                &transformed_nodes,
            ) {
                report_unread(read, error, block.line, "all history remains unread")?;
                return Ok(());
            }
            initial_new_cleared |= clear;
            if state
                .values
                .iter()
                .any(|((family, _, _), driven)| *family == Family::Boundary && driven.initial == Some(block.line) && driven.value != 0.0)
            {
                report_unread(
                    read,
                    unsupported(block.line, "initial boundaries must be zero"),
                    block.line,
                    "this and subsequent steps remain unread",
                )?;
                return Ok(());
            }
            index += 1;
            continue;
        }
        if block.keyword != "STEP" {
            index += 1;
            continue;
        }
        let Some(end) = (index.saturating_add(1)..blocks.len()).find(|at| blocks.get(*at).is_some_and(|candidate| candidate.keyword == "ENDSTEP"))
        else {
            report_unread(read, error(block.line, "STEP has no END STEP"), block.line, "this and subsequent steps remain unread")?;
            break;
        };
        let Some(body) = blocks.get(index.saturating_add(1)..end) else {
            report_unread(read, error(block.line, "STEP scope is invalid"), block.line, "this and subsequent steps remain unread")?;
            break;
        };
        let raw_name = match value(block, "NAME", "") {
            Ok(value) => value,
            Err(error) => {
                report_unread(read, error, block.line, "this and subsequent steps remain unread")?;
                break;
            }
        };
        let explicit_name = match lex::unquote(raw_name, block.line) {
            Ok(name) => name,
            Err(error) => {
                report_unread(read, error, block.line, "this and subsequent steps remain unread")?;
                break;
            }
        };
        let step_name = if explicit_name.is_empty() {
            loop {
                let candidate = format!("ImportedStep{generated_step_sequence}");
                generated_step_sequence = generated_step_sequence.saturating_add(1);
                let key = candidate.to_ascii_uppercase();
                if !reserved_step_names.contains(&key) && !imported_step_names.contains(&key) {
                    break candidate;
                }
            }
        } else {
            explicit_name
        };
        let step_key = step_name.to_ascii_uppercase();
        if imported_step_names.contains(&step_key) {
            report_unread(
                read,
                unsupported(block.line, "step name already exists (names differing only by case are the same)"),
                block.line,
                "this and subsequent steps remain unread",
            )?;
            break;
        }
        let (procedure, next) = match prepare(block, body, &state, &read.model, &input_sets, &references, limits, &mut target_ids, &transformed_nodes)
        {
            Ok(value) => value,
            Err(error) => {
                report_unread(read, error, block.line, "this and subsequent steps remain unread")?;
                break;
            }
        };
        if matches!(procedure, Procedure::Buckle { .. }) && seen_general_step {
            report_unread(
                read,
                unsupported(block.line, "buckling after a general analysis step is not mapped"),
                block.line,
                "this and subsequent steps remain unread",
            )?;
            break;
        }
        let mut step = Step::new(step_name, procedure.clone());
        let visible = if matches!(procedure, Procedure::Frequency { .. }) { next.boundary_only() } else { next.clone() };
        history_members = history_members.saturating_add(visible.members);
        if history_members > limits.members {
            report_unread(read, error(block.line, "history member limit reached"), block.line, "this and subsequent steps remain unread")?;
            break;
        }
        let attempt = (|| {
            if let Procedure::Frequency { min_hz, max_hz, .. } = &mut step.procedure {
                for bound in [min_hz.as_mut(), max_hz.as_mut()].into_iter().flatten() {
                    let current = *bound;
                    *bound = quantity(&units, Quantity::Frequency, current, block.line)?;
                }
            }
            let plan = materialize(
                &read.model,
                &input_sets,
                &references,
                step,
                &visible,
                &units,
                sequence,
                matches!(procedure, Procedure::Frequency { .. }),
                &mut set_index,
                &mut definitions,
                &mut reserved,
                &mut target_cache,
            )?;
            let next_sequence = plan.sequence;
            commit(&mut read.model, plan, block.line)?;
            Ok::<usize, Error>(next_sequence)
        })();
        let next_sequence = match attempt {
            Ok(next_sequence) => next_sequence,
            Err(error) => {
                report_unread(read, error, block.line, "this and subsequent steps remain unread")?;
                break;
            }
        };
        sequence = next_sequence;
        imported_step_names.insert(step_key);
        let initial_used: BTreeSet<usize> = visible.values.values().filter_map(|driven| driven.initial).collect();
        consumed.extend(initial_used);
        if matches!(procedure, Procedure::Static {}) {
            state = next;
            seen_general_step = true;
        }
        seen_step = true;
        consumed.insert(block.line);
        if let Some(end_block) = blocks.get(end) {
            consumed.insert(end_block.line);
        }
        consumed.extend(
            body.iter()
                .filter(|part| matches!(part.keyword.as_str(), "STATIC" | "FREQUENCY" | "BUCKLE" | "BOUNDARY" | "CLOAD" | "DSLOAD" | "DLOAD"))
                .map(|part| part.line),
        );
        index = end.saturating_add(1);
    }
    rebuild_unknown(read, &consumed);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::{Limits, Read, read_analysis_limited, read_in};
    use super::*;
    use fieldcraft_model::{BeamProfile, Elastic, ElementKind, Formulation, Material, Model, ReferencePoint, Section, SectionKind};
    use std::collections::{BTreeMap, BTreeSet};
    use std::panic::{AssertUnwindSafe, catch_unwind};

    const MODEL: &str = "*NODE\n1,0,0,0\n2,1,0,0\n*ELEMENT,TYPE=T3D2,ELSET=Bar\n1,1,2\n*NSET,NSET=Bar\n1,2\n*NSET,NSET=Root\n1\n*NSET,NSET=Tip\n2\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Bar,MATERIAL=Steel\n1\n";
    const MULTI_MODEL: &str = "*NODE\n1,0,0,0\n2,1,0,0\n3,2,0,0\n4,3,0,0\n*ELEMENT,TYPE=T3D2,ELSET=Bar\n1,1,2\n2,2,3\n3,3,4\n*NSET,NSET=Bar\n1,2,3,4\n*NSET,NSET=Root\n1\n*NSET,NSET=Tip\n3,4\n*NSET,NSET=Mid\n2,3\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Bar,MATERIAL=Steel\n1\n";
    const ROUNDTRIP_MODEL: &str = "*NODE\n1,0,0,0\n2,1,0,0\n3,2,0,0\n4,3,0,0\n*ELEMENT,TYPE=T3D2,ELSET=Bar\n1,1,2\n2,2,3\n3,3,4\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Bar,MATERIAL=Steel\n1\n";
    const INVARIANT_MODEL: &str = "*NODE\n1,0,0,0\n2,1,0,0\n3,2,0,0\n4,3,0,0\n*ELEMENT,TYPE=T3D2,ELSET=Bar\n1,1,2\n2,2,3\n3,3,4\n*NSET,NSET=Root\n1\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Bar,MATERIAL=Steel\n1\n";
    const SOLID_MODEL: &str = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n*ELEMENT,TYPE=C3D4,ELSET=Solid\n1,1,2,3,4\n*NSET,NSET=Base\n1,2,3\n*SURFACE,NAME=Top,TYPE=ELEMENT\nSolid,S2\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Solid,MATERIAL=Steel\n,\n";
    const INVARIANT_BEAM_MODEL: &str = "*NODE\n1,0,0,0\n2,1,0,0\n3,2,0,0\n4,3,0,0\n*ELEMENT,TYPE=B31,ELSET=Bar\n1,1,2\n2,2,3\n3,3,4\n*NSET,NSET=Root\n1\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*BEAM SECTION,ELSET=Bar,MATERIAL=Steel,SECTION=CIRC\n0.1\n0,1,0\n";

    fn assert_model_data_unchanged(deck: &str) {
        let base = read_in(deck, Preset::MKgS).unwrap();
        let got = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.nodes(), base.model.nodes());
        assert_eq!(got.model.elements(), base.model.elements());
        assert_eq!(got.model.materials(), base.model.materials());
        assert_eq!(got.model.sections(), base.model.sections());
        assert_eq!(got.transforms, base.transforms);
        for (name, set) in base.model.sets() {
            assert_eq!(got.model.set(name), Some(set), "source set {name}");
        }
    }

    fn roundtrip_base() -> Model {
        let mut model = read_in(ROUNDTRIP_MODEL, Preset::MKgS).unwrap().model;
        for (name, nodes) in
            [("Left", vec![1]), ("Right", vec![4]), ("SymX", vec![1, 2]), ("SymY", vec![2, 3]), ("Tip", vec![3, 4]), ("Mid", vec![2])]
        {
            model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        }
        model
    }

    fn roundtrip_set(name: &str) -> Target {
        Target::Set(name.into())
    }

    fn roundtrip_force(target: &str, x: f64) -> Load {
        Load::Force { target: roundtrip_set(target), vector: [x, 0.0, 0.0], distribution: Distribution::PerNode }
    }

    fn roundtrip_step(model: &mut Model, name: &str, boundaries: &[&str], loads: &[&str]) {
        roundtrip_step_with(model, name, Procedure::Static {}, boundaries, loads);
    }

    fn roundtrip_step_with(model: &mut Model, name: &str, procedure: Procedure, boundaries: &[&str], loads: &[&str]) {
        let mut step = Step::new(name, procedure);
        for boundary in boundaries {
            step.boundary_conditions.insert((*boundary).into());
        }
        for load in loads {
            step.loads.insert((*load).into());
        }
        model.add_step(step, None).unwrap();
    }

    fn roundtrip_moment_model() -> Model {
        let mut model = Model::default();
        model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        model.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        model.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        model.add_set("Bar", Set { elements: vec![1], ..Set::default() }).unwrap();
        model.add_set("Root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        model.add_set("Tip", Set { nodes: vec![2], ..Set::default() }).unwrap();
        model
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 210000.0, poisson: 0.3 }), density: Some(1.0), ..Material::default() },
            )
            .unwrap();
        model
            .add_section(
                "Section",
                Section {
                    set: "Bar".into(),
                    material: "Steel".into(),
                    kind: SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.5 }, orientation: [0.0, 1.0, 0.0] },
                    formulation: Default::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        model.add_boundary_condition("Fix", BoundaryCondition::Fixed { target: roundtrip_set("Root") }).unwrap();
        model
            .add_load("Moment", Load::Moment { target: roundtrip_set("Tip"), vector: [0.0, 5.0, 0.0], distribution: Distribution::PerNode })
            .unwrap();
        roundtrip_step(&mut model, "Moment", &["Fix"], &["Moment"]);
        model
    }

    fn roundtrip_target_nodes(model: &Model, target: &Target) -> Vec<u32> {
        match target {
            Target::Set(name) => model.resolve_set_partial(name).map(|set| set.nodes).unwrap_or_default(),
            Target::ReferencePoint(_) => Vec::new(),
        }
    }

    fn roundtrip_boundary_signatures(model: &Model, names: &BTreeSet<String>) -> BTreeSet<String> {
        names
            .iter()
            .filter_map(|name| model.boundary_condition(name))
            .map(|boundary| match boundary {
                BoundaryCondition::Fixed { target } => format!("fixed:{:?}", roundtrip_target_nodes(model, target)),
                BoundaryCondition::Symmetry { target, plane } => {
                    format!("symmetry:{plane:?}:{:?}", roundtrip_target_nodes(model, target))
                }
                BoundaryCondition::Antisymmetry { target, plane } => {
                    format!("antisymmetry:{plane:?}:{:?}", roundtrip_target_nodes(model, target))
                }
                BoundaryCondition::Displacement { target, values } => {
                    format!("displacement:{:?}:{values:?}", roundtrip_target_nodes(model, target))
                }
                BoundaryCondition::Temperature { target, value } => {
                    format!("temperature:{:?}:{value:?}", roundtrip_target_nodes(model, target))
                }
                BoundaryCondition::PerfectConductor { target } => format!("perfect_conductor:{:?}", roundtrip_target_nodes(model, target)),
                BoundaryCondition::Conductor { target, conductivity, permeability } => {
                    format!("conductor:{:?}:{conductivity:?}:{permeability:?}", roundtrip_target_nodes(model, target))
                }
                BoundaryCondition::WaveguidePort { target, port } => format!("waveguide_port:{:?}:{port}", roundtrip_target_nodes(model, target)),
                BoundaryCondition::LumpedPort { target, port, resistance, direction } => {
                    format!("lumped_port:{:?}:{port}:{resistance:?}:{direction:?}", roundtrip_target_nodes(model, target))
                }
                BoundaryCondition::Frictionless { target } => format!("frictionless:{:?}", roundtrip_target_nodes(model, target)),
                BoundaryCondition::Cylindrical { target, origin, axis, radial, axial, tangential } => {
                    format!("cylindrical:{origin:?}:{axis:?}:{radial:?}:{axial:?}:{tangential:?}:{:?}", roundtrip_target_nodes(model, target))
                }
                BoundaryCondition::Absorbing { target } => format!("absorbing:{:?}", roundtrip_target_nodes(model, target)),
                BoundaryCondition::MatchedLayer { target, reflection } => {
                    format!("matched_layer:{:?}:{reflection:?}", roundtrip_target_nodes(model, target))
                }
                BoundaryCondition::MagneticPotential { target, value } => {
                    format!("magnetic_potential:{:?}:{value:?}", roundtrip_target_nodes(model, target))
                }
            })
            .collect()
    }

    /// The element sets a whole-model load acts on: the writer spells it as one row per section set.
    fn roundtrip_element_sets(model: &Model, set: &Option<String>) -> Vec<String> {
        match set {
            Some(set) => vec![set.clone()],
            None => model.sections().values().map(|section| section.set.clone()).collect(),
        }
    }

    fn roundtrip_vector(vector: &[f64; 3]) -> String {
        vector.iter().map(|value| format!("{value:.12e}")).collect::<Vec<_>>().join(",")
    }

    fn roundtrip_load_signatures(model: &Model, names: &BTreeSet<String>) -> BTreeSet<String> {
        let mut totals: BTreeMap<(bool, u32), [f64; 3]> = BTreeMap::new();
        let mut distributed = BTreeSet::new();
        let mut pressures: BTreeMap<(u32, u8), f64> = BTreeMap::new();
        for load in names.iter().filter_map(|name| model.load(name)) {
            let (moment, target, vector, distribution) = match load {
                Load::Force { target, vector, distribution } => (false, target, vector, distribution),
                Load::Moment { target, vector, distribution } => (true, target, vector, distribution),
                Load::Pressure { set, magnitude } => {
                    let edges = model.resolve_set_partial(set).map(|set| set.edges).unwrap_or_default();
                    if edges.is_empty() {
                        distributed.insert(format!("pressure:{set}:{magnitude:.12e}"));
                    }
                    // An element pressure's set name is the reader's; its edges and magnitude are the contract.
                    for edge in edges {
                        *pressures.entry((edge.element, edge.edge)).or_default() += magnitude;
                    }
                    continue;
                }
                Load::BodyForce { set, vector } => {
                    distributed.insert(format!("body_force:{set}:{}", roundtrip_vector(vector)));
                    continue;
                }
                Load::Gravity { acceleration, set } => {
                    for set in roundtrip_element_sets(model, set) {
                        distributed.insert(format!("gravity:{set}:{}", roundtrip_vector(acceleration)));
                    }
                    continue;
                }
                Load::Centrifugal { angular_velocity, point, axis, set } => {
                    for set in roundtrip_element_sets(model, set) {
                        distributed.insert(format!(
                            "centrifugal:{set}:{angular_velocity:.12e}:{}:{}",
                            roundtrip_vector(point),
                            roundtrip_vector(axis)
                        ));
                    }
                    continue;
                }
                _ => continue,
            };
            let nodes = roundtrip_target_nodes(model, target);
            for node in &nodes {
                let entry = totals.entry((moment, *node)).or_default();
                match distribution {
                    Distribution::PerNode => entry.iter_mut().zip(vector).for_each(|(out, value)| *out += value),
                    Distribution::Total => {
                        let share = 1.0 / nodes.len() as f64;
                        entry.iter_mut().zip(vector).for_each(|(out, value)| *out += value * share);
                    }
                }
            }
        }
        totals
            .into_iter()
            .map(|((moment, node), vector)| format!("{moment}:{node}:{vector:?}"))
            .chain(pressures.into_iter().map(|((element, edge), p)| format!("pressure:{element}:{edge}:{p:?}")))
            .chain(distributed)
            .collect()
    }

    fn roundtrip_solid_base() -> Model {
        let mut model = read_in(SOLID_MODEL, Preset::MKgS).unwrap().model;
        model.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Base") }).unwrap();
        model
    }

    fn roundtrip_solid(loads: &[(&str, Load)], procedure: Procedure) -> Model {
        let mut model = roundtrip_solid_base();
        for (name, load) in loads {
            model.add_load(name, load.clone()).unwrap();
        }
        let names: Vec<&str> = loads.iter().map(|(name, _)| *name).collect();
        roundtrip_step_with(&mut model, "S1", procedure, &["Clamp"], &names);
        model
    }

    fn roundtrip_history_lines(text: &str) -> Vec<String> {
        let lines: Vec<&str> = text.lines().collect();
        let start = lines.iter().position(|line| line.starts_with("*BOUNDARY") || line.starts_with("*STEP")).unwrap_or(lines.len());
        lines[start..].iter().filter(|line| !line.trim_start().starts_with("**")).map(|line| (*line).to_string()).collect()
    }

    fn assert_writer_history_roundtrip(label: &str, model: &Model) -> Read {
        let written = crate::abaqus::write(model, Preset::MKgS).unwrap_or_else(|error| panic!("{label}: writer refused input: {error}"));
        let imported = read_analysis_limited(&written, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(imported.model.steps().len(), model.steps().len(), "{label}: writer steps must all be imported");
        let history_unread: Vec<_> = imported
            .unknown_all
            .iter()
            .filter(|unknown| {
                !matches!(unknown.keyword.as_str(), "OUTPUT" | "NODEOUTPUT" | "ELEMENTOUTPUT" | "NODEPRINT" | "ELPRINT" | "ENERGYOUTPUT" | "PREPRINT")
            })
            .map(|unknown| format!("{}@{}", unknown.keyword, unknown.line))
            .collect();
        assert!(history_unread.is_empty(), "{label}: supported writer history stayed unread: {history_unread:?}");
        assert_eq!(imported.model.nodes(), model.nodes(), "{label}: nodes");
        assert_eq!(imported.model.elements(), model.elements(), "{label}: elements");
        assert_eq!(imported.model.materials(), model.materials(), "{label}: materials");
        assert_eq!(imported.model.sections().len(), model.sections().len(), "{label}: section count");
        for (original, imported_step) in model.steps().iter().zip(imported.model.steps()) {
            assert_eq!(original.name, imported_step.name, "{label}: step name");
            assert_eq!(format!("{:?}", original.procedure), format!("{:?}", imported_step.procedure), "{label}: procedure");
            assert_eq!(
                roundtrip_boundary_signatures(model, &original.boundary_conditions),
                roundtrip_boundary_signatures(&imported.model, &imported_step.boundary_conditions),
                "{label}: boundary signatures",
            );
            assert_eq!(
                roundtrip_load_signatures(model, &original.loads),
                roundtrip_load_signatures(&imported.model, &imported_step.loads),
                "{label}: load signatures",
            );
        }
        let rewritten = crate::abaqus::write(&imported.model, Preset::MKgS).unwrap_or_else(|error| panic!("{label}: rewrite refused: {error}"));
        assert_eq!(roundtrip_history_lines(&rewritten), roundtrip_history_lines(&written), "{label}: history text changed after read/write");
        imported
    }

    #[test]
    fn writer_history_roundtrip_matrix_preserves_each_targeted_object() {
        let mut two_fixed = roundtrip_base();
        two_fixed.add_boundary_condition("ClampLeft", BoundaryCondition::Fixed { target: roundtrip_set("Left") }).unwrap();
        two_fixed.add_boundary_condition("ClampRight", BoundaryCondition::Fixed { target: roundtrip_set("Right") }).unwrap();
        two_fixed.add_load("Push", roundtrip_force("Mid", 5.0)).unwrap();
        roundtrip_step(&mut two_fixed, "S1", &["ClampLeft", "ClampRight"], &["Push"]);

        let mut clamp_and_symmetry = roundtrip_base();
        clamp_and_symmetry.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Left") }).unwrap();
        clamp_and_symmetry.add_boundary_condition("Sym", BoundaryCondition::Symmetry { target: roundtrip_set("SymX"), plane: Symmetry::X }).unwrap();
        clamp_and_symmetry.add_load("Push", roundtrip_force("Right", 5.0)).unwrap();
        roundtrip_step(&mut clamp_and_symmetry, "S1", &["Clamp", "Sym"], &["Push"]);

        let mut two_symmetries = roundtrip_base();
        two_symmetries.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Right") }).unwrap();
        two_symmetries.add_boundary_condition("SymA", BoundaryCondition::Symmetry { target: roundtrip_set("SymX"), plane: Symmetry::X }).unwrap();
        two_symmetries.add_boundary_condition("SymB", BoundaryCondition::Symmetry { target: roundtrip_set("SymY"), plane: Symmetry::Y }).unwrap();
        two_symmetries.add_load("Push", roundtrip_force("Mid", 5.0)).unwrap();
        roundtrip_step(&mut two_symmetries, "S1", &["Clamp", "SymA", "SymB"], &["Push"]);

        let mut added_displacement = roundtrip_base();
        added_displacement.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Left") }).unwrap();
        added_displacement
            .add_boundary_condition(
                "Pull",
                BoundaryCondition::Displacement { target: roundtrip_set("Right"), values: [Some(0.001), None, None, None, None, None] },
            )
            .unwrap();
        added_displacement.add_load("Push", roundtrip_force("Mid", 5.0)).unwrap();
        roundtrip_step(&mut added_displacement, "S1", &["Clamp"], &["Push"]);
        roundtrip_step(&mut added_displacement, "S2", &["Clamp", "Pull"], &[]);

        let mut released_fixed = roundtrip_base();
        released_fixed.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Left") }).unwrap();
        released_fixed.add_boundary_condition("Hold", BoundaryCondition::Fixed { target: roundtrip_set("Right") }).unwrap();
        released_fixed.add_load("Push", roundtrip_force("Mid", 5.0)).unwrap();
        roundtrip_step(&mut released_fixed, "S1", &["Clamp", "Hold"], &["Push"]);
        roundtrip_step(&mut released_fixed, "S2", &["Clamp"], &["Push"]);

        let mut added_symmetry = roundtrip_base();
        added_symmetry.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Right") }).unwrap();
        added_symmetry.add_boundary_condition("SymA", BoundaryCondition::Symmetry { target: roundtrip_set("SymX"), plane: Symmetry::X }).unwrap();
        added_symmetry.add_boundary_condition("SymB", BoundaryCondition::Symmetry { target: roundtrip_set("SymY"), plane: Symmetry::Y }).unwrap();
        added_symmetry.add_load("Push", roundtrip_force("Mid", 5.0)).unwrap();
        roundtrip_step(&mut added_symmetry, "S1", &["Clamp", "SymA"], &["Push"]);
        roundtrip_step(&mut added_symmetry, "S2", &["Clamp", "SymA", "SymB"], &["Push"]);

        let mut shared_load_nodes = roundtrip_base();
        shared_load_nodes.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Left") }).unwrap();
        shared_load_nodes.add_load("A", roundtrip_force("Tip", 10.0)).unwrap();
        shared_load_nodes.add_load("B", roundtrip_force("Right", 5.0)).unwrap();
        roundtrip_step(&mut shared_load_nodes, "S1", &["Clamp"], &["A", "B"]);

        let mut frequency_boundary = roundtrip_base();
        frequency_boundary.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Left") }).unwrap();
        frequency_boundary.add_boundary_condition("Modal", BoundaryCondition::Fixed { target: roundtrip_set("Right") }).unwrap();
        roundtrip_step(&mut frequency_boundary, "Base", &["Clamp"], &[]);
        roundtrip_step_with(
            &mut frequency_boundary,
            "Modes",
            Procedure::Frequency { modes: 3, min_hz: Some(1.0), max_hz: Some(4.0) },
            &["Clamp", "Modal"],
            &[],
        );

        let mut first_buckling = roundtrip_base();
        first_buckling.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: roundtrip_set("Left") }).unwrap();
        first_buckling.add_load("Push", roundtrip_force("Mid", 5.0)).unwrap();
        roundtrip_step_with(&mut first_buckling, "Buckling", Procedure::Buckle { modes: 2, shift: None }, &["Clamp"], &["Push"]);

        let pressure = Load::Pressure { set: "Top".into(), magnitude: 2.5e5 };
        let gravity = Load::Gravity { acceleration: [0.0, 0.0, -9.81], set: Some("Solid".into()) };
        let whole_gravity = Load::Gravity { acceleration: [1.0, -2.0, -9.81], set: None };
        let body_force = Load::BodyForce { set: "Solid".into(), vector: [3.0, 0.0, -4.0] };
        let centrifugal = Load::Centrifugal { angular_velocity: 2.0, point: [0.0, 0.5, 0.0], axis: [0.0, 0.0, 1.0], set: Some("Solid".into()) };
        let mut cleared_distributed = roundtrip_solid(&[("Press", pressure.clone()), ("Weight", gravity.clone())], Procedure::Static {});
        roundtrip_step(&mut cleared_distributed, "S2", &["Clamp"], &[]);
        let mut changed_distributed = roundtrip_solid(&[("Press", pressure.clone())], Procedure::Static {});
        changed_distributed.add_load("Spin", centrifugal.clone()).unwrap();
        roundtrip_step(&mut changed_distributed, "S2", &["Clamp"], &["Spin"]);

        for (label, model) in [
            ("surface pressure", roundtrip_solid(&[("Press", pressure.clone())], Procedure::Static {})),
            ("gravity on a set", roundtrip_solid(&[("Weight", gravity.clone())], Procedure::Static {})),
            ("whole-model gravity", roundtrip_solid(&[("Weight", whole_gravity)], Procedure::Static {})),
            ("body force", roundtrip_solid(&[("Body", body_force)], Procedure::Static {})),
            ("centrifugal", roundtrip_solid(&[("Spin", centrifugal)], Procedure::Static {})),
            ("cleared distributed loads", cleared_distributed),
            ("changed distributed loads", changed_distributed),
            ("buckling under pressure", roundtrip_solid(&[("Press", pressure)], Procedure::Buckle { modes: 2, shift: None })),
            ("two fixed targets", two_fixed),
            ("clamp and symmetry", clamp_and_symmetry),
            ("two shared-node symmetries", two_symmetries),
            ("added displacement", added_displacement),
            ("released fixed", released_fixed),
            ("added symmetry", added_symmetry),
            ("shared-node loads", shared_load_nodes),
            ("frequency boundary", frequency_boundary),
            ("first buckling", first_buckling),
            ("beam moment", roundtrip_moment_model()),
        ] {
            let imported = assert_writer_history_roundtrip(label, &model);
            if label == "two fixed targets" {
                let targets: BTreeSet<Vec<u32>> = imported.model.steps()[0]
                    .boundary_conditions
                    .iter()
                    .filter_map(|name| imported.model.boundary_condition(name))
                    .filter_map(|boundary| match boundary {
                        BoundaryCondition::Fixed { target } => Some(roundtrip_target_nodes(&imported.model, target)),
                        _ => None,
                    })
                    .collect();
                assert_eq!(targets, [vec![1], vec![4]].into_iter().collect());
            }
        }
    }

    #[test]
    fn reads_writer_style_static_frequency_history_and_rejects_loaded_buckling() {
        let deck = format!(
            "{MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Static, NLGEOM=NO\n*STATIC\n1.0, 1.0\n*BOUNDARY\nRoot, ENCASTRE\n*CLOAD, OP=NEW\n2, 1, 10\n*END STEP\n*STEP, NAME=Modes\n*FREQUENCY, EIGENSOLVER=LANCZOS\n3\n*BOUNDARY\nRoot, ENCASTRE\n*END STEP\n*STEP, NAME=Buckle\n*BUCKLE, EIGENSOLVER=LANCZOS\n2\n*BOUNDARY\nRoot, ENCASTRE\n*CLOAD\n2, 1, 10\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 2);
        assert!(matches!(got.model.steps()[0].procedure, Procedure::Static {}));
        assert!(matches!(got.model.steps()[1].procedure, Procedure::Frequency { modes: 3, .. }));
        assert!(got.model.steps()[0].loads.len() == 1 && got.model.steps()[1].loads.is_empty());
        assert!(got.warnings.iter().any(|warning| warning.contains("buckling after a general analysis step")), "{:?}", got.warnings);
    }

    #[test]
    fn step_names_are_case_insensitive_and_generated_names_avoid_future_names() {
        let duplicate =
            format!("{MODEL}*STEP, NAME=Run\n*STATIC\n*END STEP\n*STEP, NAME=run\n*STATIC\n*END STEP\n*STEP, NAME=After\n*STATIC\n*END STEP\n");
        let got = read_analysis_limited(&duplicate, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().iter().map(|step| step.name.as_str()).collect::<Vec<_>>(), ["Run"]);
        assert!(got.warnings.iter().any(|warning| warning.contains("already exists") && warning.contains("case")), "{:?}", got.warnings);

        let generated = format!("{MODEL}*STEP\n*STATIC\n*END STEP\n*STEP, NAME=importedstep2\n*STATIC\n*END STEP\n");
        let got = read_analysis_limited(&generated, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 2);
        assert_ne!(got.model.steps()[0].name.to_ascii_uppercase(), "IMPORTEDSTEP2");
        assert_eq!(got.model.steps()[1].name, "importedstep2");
        assert!(crate::abaqus::write(&got.model, Preset::MKgS).is_ok());
    }

    #[test]
    fn buckling_after_an_unloaded_general_step_stays_unread() {
        let deck = format!(
            "{MODEL}*STEP, NAME=Base\n*STATIC\n*END STEP\n*STEP, NAME=Buckle\n*BUCKLE\n2\n*END STEP\n*STEP, NAME=After\n*STATIC\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(got.warnings.iter().any(|warning| warning.contains("buckling after a general analysis step")), "{:?}", got.warnings);
    }

    #[test]
    fn static_writer_roundtrip_keeps_history_lines() {
        let mut read = read_in(MODEL, Preset::MKgS).unwrap().model;
        read.add_set("Clamp", Set { nodes: vec![1], ..Set::default() }).unwrap();
        read.add_boundary_condition("InpAnalysis1", BoundaryCondition::Fixed { target: Target::Set("Clamp".into()) }).unwrap();
        read.add_load(
            "InpAnalysis2",
            Load::Force { target: Target::Set("Tip".into()), vector: [10.0, 0.0, 0.0], distribution: Distribution::PerNode },
        )
        .unwrap();
        let mut step = Step::new("Static", Procedure::Static {});
        step.boundary_conditions.insert("InpAnalysis1".into());
        step.loads.insert("InpAnalysis2".into());
        read.add_step(step, None).unwrap();
        let written = crate::abaqus::write(&read, Preset::MKgS).unwrap();
        let imported = read_analysis_limited(&written, Preset::MKgS, Limits::default()).unwrap();
        let rewritten = crate::abaqus::write(&imported.model, Preset::MKgS).unwrap();
        assert_eq!(written, rewritten);
        assert_eq!(imported.model.elements(), read.elements());
        assert_eq!(imported.model.steps().len(), read.steps().len());
        assert_eq!(imported.model, read);
    }

    #[test]
    fn frequency_writer_roundtrip_keeps_the_modal_step() {
        let mut read = read_in(MODEL, Preset::MKgS).unwrap().model;
        read.add_boundary_condition("InpAnalysis1", BoundaryCondition::Fixed { target: Target::Set("Root".into()) }).unwrap();
        let mut step = Step::new("Modes", Procedure::Frequency { modes: 3, min_hz: Some(1.0), max_hz: Some(4.0) });
        step.boundary_conditions.insert("InpAnalysis1".into());
        read.add_step(step, None).unwrap();
        let written = crate::abaqus::write(&read, Preset::MKgS).unwrap();
        let imported = read_analysis_limited(&written, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(crate::abaqus::write(&imported.model, Preset::MKgS).unwrap(), written);
        assert_eq!(imported.model, read);
    }

    #[test]
    fn buckle_writer_roundtrip_keeps_the_concentrated_load() {
        let mut read = read_in(MODEL, Preset::MKgS).unwrap().model;
        read.add_boundary_condition("InpAnalysis1", BoundaryCondition::Fixed { target: Target::Set("Root".into()) }).unwrap();
        read.add_load(
            "InpAnalysis2",
            Load::Force { target: Target::Set("Tip".into()), vector: [10.0, 0.0, 0.0], distribution: Distribution::PerNode },
        )
        .unwrap();
        let mut step = Step::new("Buckling", Procedure::Buckle { modes: 2, shift: None });
        step.boundary_conditions.insert("InpAnalysis1".into());
        step.loads.insert("InpAnalysis2".into());
        read.add_step(step, None).unwrap();
        let written = crate::abaqus::write(&read, Preset::MKgS).unwrap();
        let imported = read_analysis_limited(&written, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(crate::abaqus::write(&imported.model, Preset::MKgS).unwrap(), written);
        assert_eq!(imported.model, read);
    }

    #[test]
    fn multi_node_targets_keep_per_node_values_without_multiplication() {
        let deck =
            format!("{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Loads\n*STATIC\n*CLOAD\nTip, 1, 10\nTip, 2, 20\nTip, 5, 3\n*END STEP\n");
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.boundary_conditions().len(), 1);
        assert_eq!(got.model.loads().len(), 2);
        assert!(got.model.loads().values().any(|load| matches!(
            load,
            Load::Force { target: Target::Set(set), vector, distribution: Distribution::PerNode }
                if set == "Tip" && *vector == [10.0, 20.0, 0.0]
        )));
        assert!(got.model.loads().values().any(|load| matches!(
            load,
            Load::Moment { target: Target::Set(set), vector, distribution: Distribution::PerNode }
                if set == "Tip" && *vector == [0.0, 3.0, 0.0]
        )));
    }

    #[test]
    fn state_is_per_target_and_dof_across_mod_and_new_steps() {
        let deck = format!(
            "{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=S1\n*STATIC\n*CLOAD\nTip, 1, 10\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*CLOAD\n4, 1, 5\n*END STEP\n*STEP, NAME=S3\n*STATIC\n*CLOAD, OP=NEW\n3, 2, 7\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 3);
        assert_eq!(got.model.steps()[0].loads.len(), 1);
        assert_eq!(got.model.steps()[1].loads.len(), 2);
        assert_eq!(got.model.steps()[2].loads.len(), 1);
        let s2: Vec<_> = got.model.steps()[1].loads.iter().filter_map(|name| got.model.load(name)).collect();
        assert!(
            s2.iter().any(
                |load| matches!(load, Load::Force { target: Target::Set(target), vector, .. } if target == "Tip" && *vector == [10.0, 0.0, 0.0])
            )
        );
        assert!(s2.iter().any(|load| matches!(load, Load::Force { vector, .. } if *vector == [5.0, 0.0, 0.0])));
        let s3: Vec<_> = got.model.steps()[2].loads.iter().filter_map(|name| got.model.load(name)).collect();
        assert!(s3.iter().all(|load| matches!(load, Load::Force { vector, .. } if *vector == [0.0, 7.0, 0.0])));
    }

    #[test]
    fn linear_perturbation_changes_do_not_leak_to_the_next_static_step() {
        let deck = format!(
            "{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Base\n*STATIC\n*END STEP\n*STEP, NAME=Modes\n*FREQUENCY\n2\n*BOUNDARY\nTip, 1, 1, 0.5\n*END STEP\n*STEP, NAME=After\n*STATIC\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 3);
        assert_eq!(got.model.steps()[0].boundary_conditions, got.model.steps()[2].boundary_conditions);
        assert_ne!(got.model.steps()[1].boundary_conditions, got.model.steps()[2].boundary_conditions);
    }

    #[test]
    fn buckling_load_changes_do_not_replace_the_general_step_state() {
        let deck = format!(
            "{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Base\n*STATIC\n*CLOAD\n4, 1, 10\n*END STEP\n*STEP, NAME=Buckle\n*BUCKLE\n2\n*CLOAD\n4, 1, -1\n*END STEP\n*STEP, NAME=After\n*STATIC\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(got.warnings.iter().any(|warning| warning.contains("buckling after a general analysis step")), "{:?}", got.warnings);
    }

    fn scale_deck(nodes: usize, displacement: bool) -> String {
        let mut deck = String::from("*NODE\n");
        for node in 1..=nodes {
            deck.push_str(&format!("{node},{node},0,0\n"));
        }
        deck.push_str("*ELEMENT,TYPE=T3D2,ELSET=Bar\n");
        for element in 1..nodes {
            deck.push_str(&format!("{element},{element},{}\n", element + 1));
        }
        deck.push_str(&format!("*NSET,NSET=All,GENERATE\n1,{nodes},1\n"));
        deck.push_str("*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Bar,MATERIAL=Steel\n1\n*BOUNDARY\n1,1,3\n*STEP,NAME=Scale\n*STATIC\n");
        if displacement {
            deck.push_str("*BOUNDARY\n");
            for node in 2..=nodes {
                deck.push_str(&format!("{node},2,2,{}\n", 1e-6 * node as f64));
            }
        } else {
            deck.push_str("*CLOAD\n");
            for node in 2..=nodes {
                deck.push_str(&format!("{node},1,{}\n", 0.001 * node as f64));
            }
        }
        deck.push_str("*END STEP\n");
        deck
    }

    #[test]
    fn distinct_node_values_scale_without_quadratic_grouping() {
        for displacement in [false, true] {
            let got = read_analysis_limited(&scale_deck(2_048, displacement), Preset::MKgS, Limits::default()).unwrap();
            if displacement {
                assert_eq!(got.model.boundary_conditions().len(), 2_048);
            } else {
                assert_eq!(got.model.loads().len(), 2_047);
            }
        }
    }

    #[test]
    fn set_rows_resolve_to_the_models_spelling_by_lookup() {
        // One single-node set per node, each loaded by its own row in another case: every row
        // names a set, which is the path that once scanned every set for every row.
        let nodes = 2_048;
        let mut deck = scale_deck(nodes, false);
        let step = deck.find("*STEP").unwrap();
        deck.truncate(step);
        for node in 1..=nodes {
            deck.push_str(&format!("*NSET,NSET=Point{node}\n{node}\n"));
        }
        deck.push_str("*STEP,NAME=Points\n*STATIC\n*CLOAD\n");
        for node in 1..=nodes {
            deck.push_str(&format!("POINT{node},1,{node}\n"));
        }
        deck.push_str("*END STEP\n");
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert_eq!(got.model.loads().len(), nodes);
        for load in got.model.loads().values() {
            let Load::Force { target: Target::Set(name), .. } = load else { panic!("a set force") };
            assert!(name.starts_with("Point"), "{name} keeps the model's spelling");
        }
    }

    #[test]
    #[ignore = "heavy: exercises distinct-value grouping at production scale"]
    fn distinct_node_values_large_scale_regression() {
        for displacement in [false, true] {
            let got = read_analysis_limited(&scale_deck(32_000, displacement), Preset::MKgS, Limits::default()).unwrap();
            assert_eq!(got.model.steps().len(), 1);
        }
    }

    #[test]
    fn history_members_share_the_global_limit_across_steps() {
        let mut deck = MODEL.to_string();
        for dof in 1..=6 {
            deck.push_str(&format!("*STEP, NAME=S{dof}\n*STATIC\n*CLOAD\n2, {dof}, {dof}\n*END STEP\n"));
        }
        let limits = Limits { members: 20, ..Limits::default() };
        let got = read_analysis_limited(&deck, Preset::MKgS, limits).unwrap();
        assert_eq!(got.model.steps().len(), 5);
        assert!(got.warnings.iter().any(|warning| warning.contains("history member limit")), "{:?}", got.warnings);
        assert!(got.unknown.iter().any(|unknown| unknown.keyword == "STEP"));
    }

    #[test]
    fn duplicate_targets_are_reported_without_guessing() {
        let additive = format!("{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Same\n*STATIC\n*CLOAD\nTip, 1, 10\n4, 1, 5\n*END STEP\n");
        let got = read_analysis_limited(&additive, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(got.model.loads().values().any(|load| matches!(load, Load::Force { vector, .. } if *vector == [10.0, 0.0, 0.0])));
        assert!(got.model.loads().values().any(|load| matches!(load, Load::Force { vector, .. } if *vector == [5.0, 0.0, 0.0])));

        for history in [
            "*STEP, NAME=Same\n*STATIC\n*CLOAD\nTip, 1, 10\nTip, 1, 5\n*END STEP\n",
            "*STEP, NAME=Same\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0.001\nMid, 1, 1, 0.002\n*END STEP\n",
        ] {
            let deck = format!("{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n{history}");
            let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
            assert!(got.model.steps().is_empty());
            assert!(got.warnings.iter().any(|warning| warning.contains("duplicate") || warning.contains("overlap")), "{:?}", got.warnings);
            assert_model_data_unchanged(&deck);
        }
    }

    #[test]
    fn identical_conditions_and_loads_are_shared_between_steps() {
        let deck = format!(
            "{MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=S1\n*STATIC\n*CLOAD\n2, 1, 10\n*END STEP\n*STEP, NAME=F\n*FREQUENCY\n2\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 3);
        assert_eq!(got.model.boundary_conditions().len(), 1);
        assert_eq!(got.model.loads().len(), 1);
        assert_eq!(got.model.steps()[0].boundary_conditions, got.model.steps()[1].boundary_conditions);
        assert_eq!(got.model.steps()[1].boundary_conditions, got.model.steps()[2].boundary_conditions);
        assert_eq!(got.model.steps()[0].loads, got.model.steps()[2].loads);
    }

    #[test]
    fn history_mapping_errors_stay_unread_and_preserve_model_data() {
        for bad in [
            format!("{MODEL}*STEP,NAME=Bad\n*STATIC\n1,1\n*BOUNDARY\nMissing,1,1,0\n*END STEP\n"),
            format!("{MODEL}*STEP,NAME=Bad\n*FREQUENCY\n0\n*END STEP\n"),
            format!("{MODEL}*STEP,NAME=Bad\n*STATIC\n1e400,1\n*END STEP\n"),
            format!("{MODEL}*STEP,NAME=Bad\n*STATIC\n*CLOAD\n2,0,1\n*END STEP\n"),
            format!("{MODEL}*STEP,NAME=Bad\n*STATIC\n*CLOAD\n999999999,1,1\n*END STEP\n"),
            format!("{MODEL}*STEP,NAME=Bad\n*STATIC\n*CLOAD\n,\n*END STEP\n"),
        ] {
            let got = read_analysis_limited(&bad, Preset::MKgS, Limits::default()).unwrap();
            assert!(got.model.steps().is_empty());
            assert!(got.warnings.iter().all(|warning| warning.contains("line")), "{:?}", got.warnings);
            assert_model_data_unchanged(&bad);
        }
        let huge_modes = format!("{MODEL}*STEP,NAME=Bad\n*FREQUENCY\n100001\n*END STEP\n");
        let got = read_analysis_limited(&huge_modes, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty() && got.warnings.iter().any(|warning| warning.contains("mode count")), "{:?}", got.warnings);
        let duplicate = format!("{MODEL}*STEP,NAME=Same\n*STATIC\n*END STEP\n*STEP,NAME=Same\n*STATIC\n*END STEP\n");
        let got = read_analysis_limited(&duplicate, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(got.warnings.iter().any(|warning| warning.contains("already exists") && warning.contains("line")));
        assert_model_data_unchanged(&duplicate);
        let outside_unsupported = format!("{MODEL}*BOUNDARY\nRoot, XMIRROR\n*STEP,NAME=Bad\n*STATIC\n*END STEP\n");
        let got = read_analysis_limited(&outside_unsupported, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty() && got.warnings.iter().any(|warning| warning.contains("XMIRROR")));
        assert_model_data_unchanged(&outside_unsupported);
        let unsupported = format!("{MODEL}*STEP,NAME=Bad\n*STATIC\n*DYNAMIC\n*END STEP\n");
        assert_model_data_unchanged(&unsupported);
        let good = format!("{MODEL}*STEP,NAME=Good\n*STATIC\n1,1\n*CLOAD\n2,1,2\n*END STEP\n");
        for at in 0..=good.len() {
            let _ = read_analysis_limited(&good[..at], Preset::MKgS, Limits::default());
        }
    }

    #[test]
    fn target_identity_replaces_only_the_same_concentrated_load() {
        let deck = format!(
            "{MULTI_MODEL}*STEP, NAME=S1\n*STATIC\n*CLOAD\nTip, 1, 10\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*CLOAD\nTip, 1, 5\n*END STEP\n*STEP, NAME=S3\n*STATIC\n*CLOAD\n4, 1, 5\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        let first: Vec<_> = got.model.steps()[0].loads.iter().filter_map(|name| got.model.load(name)).collect();
        let second: Vec<_> = got.model.steps()[1].loads.iter().filter_map(|name| got.model.load(name)).collect();
        let third: Vec<_> = got.model.steps()[2].loads.iter().filter_map(|name| got.model.load(name)).collect();
        assert!(first.iter().any(|load| matches!(load, Load::Force { vector, .. } if *vector == [10.0, 0.0, 0.0])));
        assert!(second.iter().any(|load| matches!(load, Load::Force { vector, .. } if *vector == [5.0, 0.0, 0.0])));
        assert!(third.iter().any(|load| matches!(load, Load::Force { vector, .. } if *vector == [5.0, 0.0, 0.0])));
        assert!(third.iter().filter(|load| matches!(load, Load::Force { vector, .. } if *vector == [5.0, 0.0, 0.0])).count() == 2);
    }

    #[test]
    fn zero_boundary_targets_can_overlap_and_named_targets_remain_distinct() {
        let deck = format!(
            "{MULTI_MODEL}*NSET, NSET=SymX\n1,2\n*NSET, NSET=SymY\n2,3\n*BOUNDARY\nRoot, ENCASTRE\nSymX, XSYMM\n*STEP, NAME=S1\n*STATIC\n*CLOAD\n4, 1, 1\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nSymY, YSYMM\n*END STEP\n*STEP, NAME=S3\n*STATIC\n*BOUNDARY\nSymX, XSYMM\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 3);
        assert_eq!(got.model.steps()[0].boundary_conditions.len(), 2);
        assert_eq!(got.model.steps()[1].boundary_conditions.len(), 3);
        assert_eq!(got.model.steps()[2].boundary_conditions.len(), 3);
        assert!(
            got.model.boundary_conditions().values().any(|bc| matches!(bc, BoundaryCondition::Fixed { target: Target::Set(name) } if name == "Root"))
        );
        assert!(
            got.model
                .boundary_conditions()
                .values()
                .any(|bc| matches!(bc, BoundaryCondition::Symmetry { target: Target::Set(name), plane: Symmetry::X } if name == "SymX"))
        );
        assert!(
            got.model
                .boundary_conditions()
                .values()
                .any(|bc| matches!(bc, BoundaryCondition::Symmetry { target: Target::Set(name), plane: Symmetry::Y } if name == "SymY"))
        );
    }

    #[test]
    fn named_loads_stay_separate_and_same_name_element_members_are_not_history_nodes() {
        let deck = "*NODE\n1,0,0,0\n2,1,0,0\n3,2,0,0\n4,3,0,0\n*ELEMENT,TYPE=T3D2,ELSET=Bar\n1,1,2\n2,2,3\n3,3,4\n*NSET,NSET=Mix\n1\n*ELSET,ELSET=Mix\n3\n*NSET,NSET=Root\n2\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Bar,MATERIAL=Steel\n1\n*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nMix, 2, 2\n*CLOAD\nMix, 1, 5\n*END STEP\n";
        let got = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        let load = got.model.loads().values().next().expect("one load");
        assert!(
            matches!(load, Load::Force { target: Target::Set(name), vector, .. } if name.starts_with("InpAnalysis") && *vector == [5.0, 0.0, 0.0])
        );
        let generated = got.model.sets().values().find(|set| set.nodes == [1]);
        assert!(generated.is_some(), "history target must contain only the node-set members");
        let generated_name = got.model.sets().iter().find(|(_, set)| set.nodes == [1]).map(|(name, _)| name).expect("generated history set");
        let boundary_target = got.model.boundary_conditions().values().find_map(|boundary| match boundary {
            BoundaryCondition::Displacement { target: Target::Set(name), .. } => Some(name),
            _ => None,
        });
        let load_target = got.model.loads().values().find_map(|load| match load {
            Load::Force { target: Target::Set(name), .. } => Some(name),
            _ => None,
        });
        assert_eq!(boundary_target, Some(generated_name));
        assert_eq!(load_target, Some(generated_name));
    }

    #[test]
    fn multiple_new_blocks_accumulate_and_mixed_modes_are_rejected() {
        let good = format!(
            "{MODEL}*STEP, NAME=Good\n*STATIC\n*BOUNDARY, OP=NEW\nRoot, ENCASTRE\n*BOUNDARY, OP=NEW\nTip, 1, 1, 0.2\n*CLOAD, OP=NEW\n2, 1, 3\n*CLOAD, OP=NEW\n1, 2, 4\n*END STEP\n"
        );
        let got = read_analysis_limited(&good, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert_eq!(got.model.steps()[0].loads.len(), 2);
        assert_eq!(got.model.steps()[0].boundary_conditions.len(), 2);

        let mixed = format!("{MODEL}*STEP, NAME=Bad\n*STATIC\n*BOUNDARY, OP=NEW\nRoot, ENCASTRE\n*BOUNDARY\nTip, 1, 1, 0.2\n*END STEP\n");
        let got = read_analysis_limited(&mixed, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty());
        assert!(got.warnings.iter().any(|warning| warning.contains("mixes OP=NEW and OP=MOD")), "{:?}", got.warnings);
    }

    #[test]
    fn history_members_are_limited_before_expanding_a_boundary_row() {
        let limits = Limits { members: 16, ..Limits::default() };
        let deck = "*NODE\n1,0,0,0\n2,1,0,0\n3,2,0,0\n4,3,0,0\n5,4,0,0\n6,5,0,0\n7,6,0,0\n8,7,0,0\n*NSET,NSET=Big\n1,2,3,4,5,6,7,8\n*STEP, NAME=TooLarge\n*STATIC\n*BOUNDARY\nBig, ENCASTRE\n*END STEP\n";
        let got = read_analysis_limited(deck, Preset::MKgS, limits).unwrap();
        assert!(got.model.steps().is_empty());
        assert!(got.warnings.iter().any(|warning| warning.contains("analysis membership limit")), "{:?}", got.warnings);
        assert_model_data_unchanged(deck);
    }

    #[test]
    fn generated_names_avoid_case_insensitive_source_names_and_resolved_sets() {
        let deck = format!(
            "{MULTI_MODEL}*NSET, NSET=inpanalysis1\n1\n*ELSET, ELSET=Mix\n1\n*NSET, NSET=Mix\n1\n*STEP, NAME=Names\n*STATIC\n*BOUNDARY\nMix, 1, 1, 0.1\n*CLOAD\n4, 1, 1\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        let mix = got.model.set("Mix").expect("source set is retained");
        assert_eq!(mix.nodes, vec![1]);
        assert_eq!(got.model.boundary_conditions().len(), 1);
        let generated: Vec<_> = got.model.sets().keys().filter(|name| name.to_ascii_lowercase().starts_with("inpanalysis")).collect();
        assert!(generated.iter().any(|name| name.eq_ignore_ascii_case("inpanalysis2")));
        assert!(!got.model.sets().keys().any(|name| name == "InpAnalysis1"));
        assert!(
            matches!(got.model.boundary_conditions().get("InpAnalysis3"), Some(BoundaryCondition::Displacement { target: Target::Set(name), .. }) if name == "InpAnalysis2")
        );
    }

    #[test]
    fn unused_initial_boundaries_remain_unread_but_used_ones_are_consumed() {
        let no_step = format!("{MODEL}*BOUNDARY\nRoot, ENCASTRE\n");
        let got = read_analysis_limited(&no_step, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty());
        assert!(got.unknown.iter().any(|unknown| unknown.keyword == "BOUNDARY"));

        let unsupported = format!("{MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Bad\n*DYNAMIC\n*END STEP\n");
        let got = read_analysis_limited(&unsupported, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty());
        assert!(got.unknown.iter().any(|unknown| unknown.keyword == "BOUNDARY"));

        let used = format!("{MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Good\n*STATIC\n*END STEP\n");
        let got = read_analysis_limited(&used, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(!got.unknown.iter().any(|unknown| unknown.keyword == "BOUNDARY"));
    }

    #[test]
    fn unread_count_and_first_hundred_entries_are_rebuilt_after_history_consumption() {
        let mut deck = MODEL.to_string();
        for index in 0..50 {
            deck.push_str(&format!("*UNKNOWNBEFORE{index}\n"));
        }
        deck.push_str("*STEP, NAME=Good\n*STATIC\n*END STEP\n");
        for index in 0..75 {
            deck.push_str(&format!("*UNKNOWNAFTER{index}\n"));
        }
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert_eq!(got.unknown_count, 125);
        assert_eq!(got.unknown.len(), 100);
        assert!(got.unknown.iter().all(|unknown| unknown.keyword.starts_with("UNKNOWN")));
    }

    #[derive(Clone, Copy)]
    enum InvariantSet {
        SingleNode,
        TwoNodes,
    }

    #[derive(Clone, Copy)]
    enum InvariantPosition {
        Same,
        Later,
        New,
        Persistent,
    }

    #[derive(Clone)]
    struct ReplayLoadRow {
        target: String,
        nodes: Vec<u32>,
        dof: u8,
        value: f64,
    }

    fn invariant_case(
        set_kind: InvariantSet,
        set_first: bool,
        same_value: bool,
        position: InvariantPosition,
        moment: bool,
    ) -> (String, Vec<(bool, Vec<ReplayLoadRow>)>) {
        let set_nodes = match set_kind {
            InvariantSet::SingleNode => vec![4],
            InvariantSet::TwoNodes => vec![3, 4],
        };
        let set_block = format!("*NSET,NSET=Tip\n{}\n", set_nodes.iter().map(u32::to_string).collect::<Vec<_>>().join(","));
        let set_row = ReplayLoadRow { target: "Tip".into(), nodes: set_nodes.clone(), dof: if moment { 5 } else { 1 }, value: 5.0 };
        let node_rows: Vec<_> = if matches!(set_kind, InvariantSet::TwoNodes) {
            set_nodes
                .iter()
                .map(|node| ReplayLoadRow {
                    target: node.to_string(),
                    nodes: vec![*node],
                    dof: if moment { 5 } else { 1 },
                    value: if same_value { 5.0 } else { 7.0 },
                })
                .collect()
        } else {
            vec![ReplayLoadRow { target: "4".into(), nodes: vec![4], dof: if moment { 5 } else { 1 }, value: if same_value { 5.0 } else { 7.0 } }]
        };
        let (first_rows, second_rows) = if set_first { (vec![set_row.clone()], node_rows) } else { (node_rows, vec![set_row.clone()]) };
        let format_rows = |rows: &[ReplayLoadRow]| rows.iter().map(|row| format!("{}, {}, {}\n", row.target, row.dof, row.value)).collect::<String>();
        let mut history = Vec::new();
        let mut steps = Vec::new();
        match position {
            InvariantPosition::Same => {
                let rows = first_rows.iter().chain(second_rows.iter()).cloned().collect();
                history.push((false, rows));
                steps.push(format!(
                    "*STEP, NAME=S1\n*STATIC\n*CLOAD\n{}*END STEP\n",
                    format_rows(&first_rows.iter().chain(second_rows.iter()).cloned().collect::<Vec<_>>())
                ));
            }
            InvariantPosition::Later => {
                history.push((false, first_rows.clone()));
                history.push((false, second_rows.clone()));
                steps.push(format!("*STEP, NAME=S1\n*STATIC\n*CLOAD\n{}*END STEP\n", format_rows(&first_rows)));
                steps.push(format!("*STEP, NAME=S2\n*STATIC\n*CLOAD\n{}*END STEP\n", format_rows(&second_rows)));
            }
            InvariantPosition::New => {
                history.push((false, first_rows.clone()));
                let rows = first_rows.iter().chain(second_rows.iter()).cloned().collect::<Vec<_>>();
                history.push((true, rows.clone()));
                steps.push(format!("*STEP, NAME=S1\n*STATIC\n*CLOAD\n{}*END STEP\n", format_rows(&first_rows)));
                steps.push(format!("*STEP, NAME=S2\n*STATIC\n*CLOAD, OP=NEW\n{}*END STEP\n", format_rows(&rows)));
            }
            InvariantPosition::Persistent => {
                history.push((false, first_rows.clone()));
                history.push((false, second_rows.clone()));
                history.push((false, Vec::new()));
                steps.push(format!("*STEP, NAME=S1\n*STATIC\n*CLOAD\n{}*END STEP\n", format_rows(&first_rows)));
                steps.push(format!("*STEP, NAME=S2\n*STATIC\n*CLOAD\n{}*END STEP\n", format_rows(&second_rows)));
                steps.push("*STEP, NAME=S3\n*STATIC\n*END STEP\n".into());
            }
        }
        let model = if moment { INVARIANT_BEAM_MODEL } else { INVARIANT_MODEL };
        let deck = format!("{model}{set_block}*BOUNDARY\nRoot, ENCASTRE\n{}", steps.concat());
        (deck, history)
    }

    fn replay_load_totals(history: &[(bool, Vec<ReplayLoadRow>)]) -> Vec<BTreeMap<(bool, u32), [f64; 3]>> {
        let mut active: BTreeMap<(String, u8), (Vec<u32>, f64)> = BTreeMap::new();
        let mut totals = Vec::new();
        for (clear, rows) in history {
            if *clear {
                active.clear();
            }
            for row in rows {
                active.insert((row.target.clone(), row.dof), (row.nodes.clone(), row.value));
            }
            let mut step = BTreeMap::new();
            for ((_, dof), (nodes, value)) in &active {
                let moment = *dof > 3;
                let component = usize::from((*dof - 1) % 3);
                for node in nodes {
                    step.entry((moment, *node)).or_insert([0.0; 3])[component] += value;
                }
            }
            totals.push(step);
        }
        totals
    }

    fn imported_load_totals(model: &Model, step: usize) -> BTreeMap<(bool, u32), [f64; 3]> {
        let mut totals = BTreeMap::new();
        for name in &model.steps()[step].loads {
            let (moment, target, vector, distribution) = match model.load(name) {
                Some(Load::Force { target, vector, distribution }) => (false, target, vector, distribution),
                Some(Load::Moment { target, vector, distribution }) => (true, target, vector, distribution),
                _ => continue,
            };
            let nodes = roundtrip_target_nodes(model, target);
            for node in &nodes {
                let entry = totals.entry((moment, *node)).or_insert([0.0; 3]);
                match distribution {
                    Distribution::PerNode => entry.iter_mut().zip(vector).for_each(|(out, value)| *out += value),
                    Distribution::Total => {
                        let share = 1.0 / nodes.len() as f64;
                        entry.iter_mut().zip(vector).for_each(|(out, value)| *out += value * share);
                    }
                }
            }
        }
        totals
    }

    fn assert_totals_match(label: &str, expected: &BTreeMap<(bool, u32), [f64; 3]>, actual: &BTreeMap<(bool, u32), [f64; 3]>) {
        assert_eq!(actual.keys().collect::<Vec<_>>(), expected.keys().collect::<Vec<_>>(), "{label}: affected nodes");
        for (key, values) in expected {
            let got = actual.get(key).expect("key checked above");
            for (expected, actual) in values.iter().zip(got) {
                assert!((expected - actual).abs() < 1e-12, "{label}: {key:?}: expected {expected}, got {actual}");
            }
        }
    }

    fn assert_analysis_write_roundtrip(label: &str, first: &Read) {
        if first.model.steps().is_empty() {
            return;
        }
        let written =
            crate::abaqus::write(&first.model, Preset::MKgS).unwrap_or_else(|error| panic!("{label}: writer refused a readable history: {error}"));
        let reread = read_analysis_limited(&written, Preset::MKgS, Limits::default())
            .unwrap_or_else(|error| panic!("{label}: writer output was not readable: {error}"));
        assert_eq!(reread.model.steps().len(), first.model.steps().len(), "{label}: step count");
        for (index, (original, imported)) in first.model.steps().iter().zip(reread.model.steps()).enumerate() {
            assert_eq!(imported.name, original.name, "{label}: step {index} name");
            assert_eq!(format!("{:?}", imported.procedure), format!("{:?}", original.procedure), "{label}: step {index} procedure");
            assert_eq!(
                roundtrip_boundary_signatures(&first.model, &original.boundary_conditions),
                roundtrip_boundary_signatures(&reread.model, &imported.boundary_conditions),
                "{label}: step {index} boundary signatures",
            );
            assert_totals_match(
                &format!("{label}: step {index} load totals"),
                &imported_load_totals(&first.model, index),
                &imported_load_totals(&reread.model, index),
            );
        }
    }

    #[test]
    fn load_and_boundary_targets_preserve_per_node_sums_by_input_spelling() {
        for set_kind in [InvariantSet::SingleNode, InvariantSet::TwoNodes] {
            for set_first in [true, false] {
                for same_value in [true, false] {
                    for position in [InvariantPosition::Same, InvariantPosition::Later, InvariantPosition::New, InvariantPosition::Persistent] {
                        for moment in [false, true] {
                            let (deck, history) = invariant_case(set_kind, set_first, same_value, position, moment);
                            let expected = replay_load_totals(&history);
                            let imported = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
                            assert_eq!(imported.model.steps().len(), expected.len());
                            assert!(imported.unknown_all.is_empty(), "history was left unread: {:?}", imported.unknown_all);
                            for (step, expected) in expected.iter().enumerate() {
                                assert_totals_match("read", expected, &imported_load_totals(&imported.model, step));
                            }
                            let rewritten = crate::abaqus::write(&imported.model, Preset::MKgS).unwrap();
                            let reread = read_analysis_limited(&rewritten, Preset::MKgS, Limits::default()).unwrap();
                            assert_eq!(reread.model.steps().len(), expected.len());
                            for (step, expected) in expected.iter().enumerate() {
                                assert_totals_match("write/read", expected, &imported_load_totals(&reread.model, step));
                            }
                        }
                    }
                }
            }
        }

        let deck = format!(
            "{INVARIANT_MODEL}*NSET,NSET=Tip\n3,4\n*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, ENCASTRE\n4, 1, 1, 0\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY, OP=NEW\nTip, ENCASTRE\n4, 1, 1, 0\n*END STEP\n*STEP, NAME=S3\n*STATIC\n*END STEP\n"
        );
        let imported = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(imported.model.steps().len(), 3);
        let expected = |step: usize| {
            let mut values = BTreeMap::new();
            if step == 0 {
                for node in [1, 3, 4] {
                    for dof in 1..=6 {
                        values.insert((node, dof), 0.0);
                    }
                }
            } else {
                for node in [3, 4] {
                    for dof in 1..=6 {
                        values.insert((node, dof), 0.0);
                    }
                }
            }
            values
        };
        fn boundary_totals(model: &Model, step: usize) -> BTreeMap<(u32, u8), f64> {
            let mut totals = BTreeMap::new();
            for name in &model.steps()[step].boundary_conditions {
                let Some(boundary) = model.boundary_condition(name) else { continue };
                let (target, values) = match boundary {
                    BoundaryCondition::Fixed { target } => (target, [Some(0.0); 6]),
                    BoundaryCondition::Symmetry { target, .. } | BoundaryCondition::Antisymmetry { target, .. } => {
                        let mut values = [None; 6];
                        for dof in boundary.dofs().list() {
                            values[usize::from(dof - 1)] = Some(0.0);
                        }
                        (target, values)
                    }
                    BoundaryCondition::Displacement { target, values } => (target, *values),
                    BoundaryCondition::Temperature { target, value } => (target, [Some(*value), None, None, None, None, None]),
                    BoundaryCondition::MagneticPotential { .. }
                    | BoundaryCondition::PerfectConductor { .. }
                    | BoundaryCondition::Conductor { .. }
                    | BoundaryCondition::WaveguidePort { .. }
                    | BoundaryCondition::LumpedPort { .. }
                    | BoundaryCondition::Frictionless { .. }
                    | BoundaryCondition::Cylindrical { .. }
                    | BoundaryCondition::Absorbing { .. }
                    | BoundaryCondition::MatchedLayer { .. } => {
                        continue;
                    }
                };
                for node in roundtrip_target_nodes(model, target) {
                    for (index, value) in values.into_iter().enumerate() {
                        if let Some(value) = value {
                            totals.insert((node, (index + 1) as u8), value);
                        }
                    }
                }
            }
            totals
        }
        for step in 0..3 {
            assert_eq!(boundary_totals(&imported.model, step), expected(step));
        }

        let mixed = format!(
            "{MULTI_MODEL}*NSET,NSET=Mix\n4\n*ELSET,ELSET=Mix\n1\n*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=S1\n*STATIC\n*CLOAD\nMix, 1, 5\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*CLOAD\n4, 1, 5\n*END STEP\n"
        );
        let mixed_read = read_analysis_limited(&mixed, Preset::MKgS, Limits::default()).unwrap();
        assert!(mixed_read.unknown_all.is_empty(), "{:?}", mixed_read.unknown_all);
        assert_totals_match(
            "same node and element set, step 1",
            &BTreeMap::from([((false, 4), [5.0, 0.0, 0.0])]),
            &imported_load_totals(&mixed_read.model, 0),
        );
        assert_totals_match(
            "same node and element set, step 2",
            &BTreeMap::from([((false, 4), [10.0, 0.0, 0.0])]),
            &imported_load_totals(&mixed_read.model, 1),
        );
        let mixed_reread =
            read_analysis_limited(&crate::abaqus::write(&mixed_read.model, Preset::MKgS).unwrap(), Preset::MKgS, Limits::default()).unwrap();
        assert_totals_match(
            "same node and element set, write/read step 2",
            &BTreeMap::from([((false, 4), [10.0, 0.0, 0.0])]),
            &imported_load_totals(&mixed_reread.model, 1),
        );

        let conflict = format!("{INVARIANT_MODEL}*NSET,NSET=Tip\n4\n*STEP, NAME=Bad\n*STATIC\n*BOUNDARY\nTip, 1, 1, 1\n4, 1, 2\n*END STEP\n");
        let rejected = read_analysis_limited(&conflict, Preset::MKgS, Limits::default()).unwrap();
        assert!(rejected.model.steps().is_empty());
        assert!(rejected.warnings.iter().any(|warning| warning.contains("overlap")), "{:?}", rejected.warnings);
    }

    #[test]
    fn transformed_nodes_keep_local_history_unread_without_changing_model_data() {
        let transform = "*TRANSFORM,NSET=Tip,TYPE=R\n0,1,0,-1,0,0\n";
        let history = |body: &str| format!("*STEP, NAME=S1\n*STATIC\n{body}*END STEP\n");
        let assert_unread = |deck: &str, marker: &str| {
            let base = read_in(deck, Preset::MKgS).unwrap();
            let got = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
            assert_eq!(got.model.nodes(), base.model.nodes());
            assert_eq!(got.model.elements(), base.model.elements());
            assert_eq!(got.model.materials(), base.model.materials());
            assert_eq!(got.model.sections(), base.model.sections());
            assert_eq!(got.model.sets(), base.model.sets());
            assert_eq!(got.transforms, base.transforms);
            assert!(got.model.steps().is_empty(), "{marker}: {:?}", got.model.steps());
            assert!(got.unknown.iter().any(|unknown| unknown.keyword == "TRANSFORM"));
            assert!(got.warnings.iter().any(|warning| warning.contains(marker)), "{marker}: {:?}", got.warnings);
        };

        assert_unread(&format!("{MODEL}{transform}{}", history("*CLOAD\nTip, 1, 10\n")), "local coordinate system");
        assert_unread(&format!("{MODEL}{transform}{}", history("*CLOAD\n2, 1, 10\n")), "local coordinate system");
        assert_unread(&format!("{MODEL}{transform}*BOUNDARY\nTip, ENCASTRE\n{}", history("")), "local coordinate system");
        assert_unread(&format!("{MODEL}*TRANSFORM,NSET=Missing,TYPE=R\n0,1,0,-1,0,0\n{}", history("*CLOAD\nRoot, 1, 10\n")), "cannot be resolved");

        let unaffected = format!("{MODEL}{transform}{}", history("*CLOAD\nRoot, 1, 10\n"));
        let got = read_analysis_limited(&unaffected, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(got.unknown.iter().any(|unknown| unknown.keyword == "TRANSFORM"));
        assert!(got.warnings.is_empty(), "{:?}", got.warnings);
    }

    #[test]
    fn frequency_boundary_overlap_uses_zero_only_for_conflicts_and_keeps_values() {
        let model = format!("{MODEL}*NSET,NSET=Other\n2\n");
        let before_and_after = format!(
            "{model}*STEP, NAME=Before\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0.5\n*END STEP\n*STEP, NAME=Modes\n*FREQUENCY\n2\n*BOUNDARY\nOther, 1, 1, 0\n*END STEP\n*STEP, NAME=After\n*STATIC\n*END STEP\n"
        );
        let got = read_analysis_limited(&before_and_after, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 3);
        assert_eq!(got.model.steps()[0].boundary_conditions, got.model.steps()[2].boundary_conditions);
        let frequency_values: Vec<_> = got.model.steps()[1]
            .boundary_conditions
            .iter()
            .filter_map(|name| got.model.boundary_condition(name))
            .filter_map(|boundary| match boundary {
                BoundaryCondition::Displacement { values, .. } => Some(*values),
                _ => None,
            })
            .collect();
        assert!(frequency_values.iter().any(|values| values[0] == Some(0.5)), "{frequency_values:?}");
        assert!(frequency_values.iter().any(|values| values[0] == Some(0.0)), "{frequency_values:?}");

        let frequency_own = format!(
            "{model}*STEP, NAME=Modes\n*FREQUENCY\n2\n*BOUNDARY\nTip, 1, 1, 0.5\nOther, 1, 1, 0\n*END STEP\n*STEP, NAME=After\n*STATIC\n*END STEP\n"
        );
        let got = read_analysis_limited(&frequency_own, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 2);
        assert_eq!(got.model.steps()[0].boundary_conditions.len(), 2);
        assert!(
            got.model.steps()[0]
                .boundary_conditions
                .iter()
                .filter_map(|name| got.model.boundary_condition(name))
                .any(|boundary| matches!(boundary, BoundaryCondition::Displacement { values, .. } if values[0] == Some(0.5)))
        );
        assert!(
            got.model.steps()[0]
                .boundary_conditions
                .iter()
                .filter_map(|name| got.model.boundary_condition(name))
                .any(|boundary| matches!(boundary, BoundaryCondition::Displacement { values, .. } if values[0] == Some(0.0)))
        );
        assert!(got.model.steps()[1].boundary_conditions.is_empty());

        let static_control = format!("{model}*STEP, NAME=Bad\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0.5\nOther, 1, 1, 0\n*END STEP\n");
        let rejected = read_analysis_limited(&static_control, Preset::MKgS, Limits::default()).unwrap();
        assert!(rejected.model.steps().is_empty());
        assert!(rejected.warnings.iter().any(|warning| warning.contains("overlap")), "{:?}", rejected.warnings);
    }

    #[test]
    fn pinned_and_direct_boundary_formats_have_distinct_history_state() {
        let assert_type_change_unread = |deck: &str, expected_steps, marker: &str| {
            let got = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
            assert_eq!(got.model.steps().len(), expected_steps, "{:?}", got.warnings);
            assert!(got.warnings.iter().any(|warning| warning.contains(marker)), "{:?}", got.warnings);
        };

        assert_type_change_unread(
            &format!(
                "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0.5\n*END STEP\n"
            ),
            1,
            "type-format and direct-format",
        );
        assert_type_change_unread(
            &format!(
                "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0.5\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n"
            ),
            1,
            "type-format and direct-format",
        );
        assert_type_change_unread(
            &format!("{MODEL}*BOUNDARY\nTip, PINNED\n*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0.5\n*END STEP\n"),
            0,
            "type-format and direct-format",
        );
        assert_type_change_unread(
            &format!(
                "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n*STEP, NAME=Modes\n*FREQUENCY\n2\n*BOUNDARY\nTip, 1, 1, 0.5\n*END STEP\n"
            ),
            1,
            "type-format and direct-format",
        );
        assert_type_change_unread(
            &format!(
                "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n*STEP, NAME=Buckle\n*BUCKLE\n2\n*BOUNDARY\nTip, 1, 1, 0.5\n*END STEP\n"
            ),
            1,
            "type-format and direct-format",
        );
        assert_type_change_unread(
            &format!(
                "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0\n*END STEP\n"
            ),
            1,
            "type-format and direct-format",
        );
        assert_type_change_unread(
            &format!(
                "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n"
            ),
            1,
            "type-format and direct-format",
        );

        let op_new = format!(
            "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY, OP=NEW\nTip, 1, 1, 0.5\n*END STEP\n"
        );
        let got = read_analysis_limited(&op_new, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 2, "{:?}", got.warnings);

        let same_type = format!(
            "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nTip, PINNED\n*END STEP\n"
        );
        let got = read_analysis_limited(&same_type, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 2, "{:?}", got.warnings);

        let type_cases: [(&str, &[u8], Option<u8>); 8] = [
            ("PINNED", &[1, 2, 3], Some(5)),
            ("ENCASTRE", &[1, 2, 3, 4, 5, 6], None),
            ("XSYMM", &[1, 5, 6], Some(2)),
            ("YSYMM", &[2, 4, 6], Some(1)),
            ("ZSYMM", &[3, 4, 5], Some(1)),
            ("XASYMM", &[2, 3, 4], Some(1)),
            ("YASYMM", &[1, 3, 5], Some(2)),
            ("ZASYMM", &[1, 2, 6], Some(3)),
        ];
        for (label, controlled, uncontrolled) in type_cases {
            let controlled = controlled[0];
            let deck = format!(
                "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, {label}\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nTip, {controlled}, {controlled}, 0.1\n*END STEP\n"
            );
            assert_type_change_unread(&deck, 1, "require OP=NEW");
            if let Some(uncontrolled) = uncontrolled {
                let deck = format!(
                    "{MODEL}*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, {label}\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nTip, {uncontrolled}, {uncontrolled}, 0.1\n*END STEP\n"
                );
                let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
                assert_eq!(got.model.steps().len(), 2, "{label}: {:?}", got.warnings);
            }
        }
    }

    #[test]
    fn shared_node_zero_boundary_rows_roundtrip_for_type_and_pinned_forms() {
        let model = format!("{MULTI_MODEL}*NSET,NSET=End\n4\n");
        for (label, type_row, written_type, written_direct) in
            [("ENCASTRE", "Tip, ENCASTRE", "Tip, ENCASTRE", "End, 1, 1, 0.0"), ("PINNED", "Tip, PINNED", "Tip, 1, 1, 0.0", "End, 1, 1, 0.0")]
        {
            let deck = format!(
                "{model}*BOUNDARY\n{type_row}\n*STEP, NAME=S1\n*STATIC\n*END STEP\n*STEP, NAME=S2\n*STATIC\n*BOUNDARY\nEnd, 1, 1, 0\n*END STEP\n"
            );
            let first = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
            assert_eq!(first.model.steps().len(), 2, "{label}: {:?}", first.warnings);
            let written = crate::abaqus::write(&first.model, Preset::MKgS).unwrap();
            assert!(written.contains(written_type), "{label}: missing {written_type:?} in {written}");
            assert!(written.contains(written_direct), "{label}: missing {written_direct:?} in {written}");
            assert_analysis_write_roundtrip(label, &first);
        }
    }

    /// The antisymmetry types read as antisymmetry about their plane, and are written back so.
    #[test]
    fn antisymmetry_types_roundtrip() {
        for (label, plane) in [("XASYMM", Symmetry::X), ("YASYMM", Symmetry::Y), ("ZASYMM", Symmetry::Z)] {
            let deck = format!("{MULTI_MODEL}*BOUNDARY\nTip, {label}\n*STEP, NAME=S1\n*STATIC\n*CLOAD\n1, 1, 1\n*END STEP\n");
            let first = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
            assert_eq!(first.model.steps().len(), 1, "{label}: {:?}", first.warnings);
            let held: Vec<_> = first.model.boundary_conditions().values().collect();
            assert!(matches!(held.as_slice(), [BoundaryCondition::Antisymmetry { plane: p, .. }] if *p == plane), "{label}: {held:?}");
            let written = crate::abaqus::write(&first.model, Preset::MKgS).unwrap();
            assert!(written.contains(&format!("Tip, {label}")), "{written}");
            assert_analysis_write_roundtrip(label, &first);
        }
    }

    #[test]
    fn generated_history_sets_are_not_valid_input_targets() {
        let deck = format!(
            "{MULTI_MODEL}*STEP, NAME=First\n*STATIC\n*CLOAD\n4, 1, 5\n*END STEP\n*STEP, NAME=GeneratedTarget\n*STATIC\n*CLOAD\nInpAnalysis1, 1, 3\n*END STEP\n"
        );
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(got.model.sets().keys().any(|name| name.eq_ignore_ascii_case("InpAnalysis1")));
        assert!(got.warnings.iter().any(|warning| warning.contains("missing node set InpAnalysis1")), "{:?}", got.warnings);
    }

    #[test]
    fn model_boundary_after_first_step_stops_history_without_mutating_the_model() {
        let deck = format!("{MODEL}*STEP, NAME=First\n*STATIC\n*END STEP\n*BOUNDARY\nTip, ENCASTRE\n*STEP, NAME=Later\n*STATIC\n*END STEP\n");
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(got.model.boundary_conditions().is_empty());
        assert!(got.warnings.iter().any(|warning| warning.contains("after a *STEP")), "{:?}", got.warnings);
    }

    #[test]
    fn repeated_transforms_keep_only_names_and_resolve_each_input_set_once() {
        let nodes = 2_048;
        let transforms = 6_000;
        let mut deck = String::from("*NODE\n");
        for node in 1..=nodes {
            deck.push_str(&format!("{node},{node},0,0\n"));
        }
        deck.push_str("*ELEMENT,TYPE=T3D2,ELSET=Bar\n");
        for element in 1..nodes {
            deck.push_str(&format!("{element},{element},{}\n", element + 1));
        }
        deck.push_str(&format!("*NSET,NSET=All,GENERATE\n1,{nodes},1\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Bar,MATERIAL=Steel\n1\n"));
        for _ in 0..transforms {
            deck.push_str("*TRANSFORM,NSET=All,TYPE=R\n0,1,0,-1,0,0\n");
        }
        let base = read_in(&deck, Preset::MKgS).unwrap();
        assert_eq!(base.transforms.len(), transforms);
        assert!(base.transforms.iter().all(|transform| transform.target.as_deref() == Some("ALL")));
        let with_history = format!("{deck}*STEP, NAME=Covered\n*STATIC\n*CLOAD\nAll, 1, 1\n*END STEP\n");
        let got = read_analysis_limited(&with_history, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty());
        assert!(got.warnings.iter().any(|warning| warning.contains("local coordinate system")), "{:?}", got.warnings);
    }

    fn next_mutation_value(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    fn toggle_pinned_row(lines: &mut [String]) -> bool {
        let candidate = lines.iter().position(|line| {
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('*') {
                return false;
            }
            let fields: Vec<_> = trimmed.split(',').map(|field| field.trim().to_owned()).collect();
            if fields.len() == 2 && fields[1].eq_ignore_ascii_case("PINNED") {
                return true;
            }
            if !(3..=4).contains(&fields.len()) || fields[1] != "1" || fields[2] != "3" {
                return false;
            }
            fields.get(3).is_none_or(|value| value.is_empty() || value == "0" || value == "0.0")
        });
        let Some(index) = candidate else { return false };
        let fields: Vec<_> = lines[index].split(',').map(|field| field.trim().to_owned()).collect();
        if fields.get(1).is_some_and(|value| value.eq_ignore_ascii_case("PINNED")) {
            lines[index] = format!("{}, 1, 3", fields[0]);
        } else {
            lines[index] = format!("{}, PINNED", fields[0]);
        }
        true
    }

    fn mutate_deck(source: &str, state: &mut u64) -> String {
        let mut lines: Vec<String> = source.lines().map(str::to_owned).collect();
        let history_start = lines.iter().position(|line| line.trim_start().to_ascii_uppercase().starts_with("*STEP")).unwrap_or(lines.len());
        let history_len = lines.len().saturating_sub(history_start);
        match next_mutation_value(state) % 9 {
            0 if history_len > 1 => {
                let index = history_start + (next_mutation_value(state) as usize) % history_len;
                lines.remove(index);
            }
            1 if history_len > 0 => {
                let index = history_start + (next_mutation_value(state) as usize) % history_len;
                lines.insert(index, lines[index].clone());
            }
            2 if history_len > 1 => {
                let first = history_start + (next_mutation_value(state) as usize) % history_len;
                let second = history_start + (next_mutation_value(state) as usize) % history_len;
                lines.swap(first, second);
            }
            3 => {
                let keep = if history_len == 0 { lines.len() } else { history_start + (next_mutation_value(state) as usize) % (history_len + 1) };
                lines.truncate(keep);
            }
            4 if history_len > 0 => {
                let index = history_start + (next_mutation_value(state) as usize) % history_len;
                let mut fields: Vec<String> = lines[index].split(',').map(str::to_owned).collect();
                if fields.len() == 1 {
                    fields.push("BAD".into());
                }
                let field = (next_mutation_value(state) as usize) % fields.len();
                fields[field] = match next_mutation_value(state) % 6 {
                    0 => "0".into(),
                    1 => "1".into(),
                    2 => "BAD".into(),
                    3 => "Tip".into(),
                    4 => "Other".into(),
                    _ => "999999999".into(),
                };
                lines[index] = fields.join(",");
            }
            5 => {
                let candidate = lines.iter().position(|line| {
                    let upper = line.to_ascii_uppercase();
                    upper.starts_with("*STEP") && upper.contains("NAME=")
                });
                if let Some(index) = candidate {
                    let upper = lines[index].to_ascii_uppercase();
                    if let Some(name_start) = upper.find("NAME=") {
                        let start = name_start + "NAME=".len();
                        let end = upper[start..].find(',').map_or(lines[index].len(), |offset| start + offset);
                        let mut toggled = false;
                        let name: String = lines[index][start..end]
                            .chars()
                            .map(|character| {
                                if !toggled && character.is_ascii_alphabetic() {
                                    toggled = true;
                                    if character.is_ascii_lowercase() { character.to_ascii_uppercase() } else { character.to_ascii_lowercase() }
                                } else {
                                    character
                                }
                            })
                            .collect();
                        lines[index].replace_range(start..end, &name);
                    }
                }
            }
            6 => {
                let candidate = lines.iter().position(|line| {
                    let upper = line.to_ascii_uppercase();
                    upper.starts_with("*STEP") && upper.contains("NAME=")
                });
                if let Some(index) = candidate {
                    let fields: Vec<_> =
                        lines[index].split(',').filter(|field| !field.trim_start().to_ascii_uppercase().starts_with("NAME=")).collect();
                    lines[index] = fields.join(",");
                }
            }
            7 => {
                let candidate =
                    lines.iter().position(|line| matches!(line.trim().to_ascii_uppercase().as_str(), "*STATIC" | "*FREQUENCY" | "*BUCKLE"));
                if let Some(index) = candidate {
                    lines[index] = match lines[index].trim().to_ascii_uppercase().as_str() {
                        "*STATIC" => "*FREQUENCY".into(),
                        "*FREQUENCY" => "*BUCKLE".into(),
                        _ => "*STATIC".into(),
                    };
                }
            }
            8 if toggle_pinned_row(&mut lines) => {}
            8 => {
                let candidate = lines.iter().position(|line| {
                    let upper = line.trim_start().to_ascii_uppercase();
                    upper.starts_with("*BOUNDARY") || upper.starts_with("*CLOAD") || upper.starts_with("*DSLOAD") || upper.starts_with("*DLOAD")
                });
                if let Some(index) = candidate {
                    let fields: Vec<_> = lines[index].split(',').map(str::to_owned).collect();
                    if fields.iter().any(|field| field.trim().eq_ignore_ascii_case("OP=NEW")) {
                        lines[index] = fields.into_iter().filter(|field| !field.trim().eq_ignore_ascii_case("OP=NEW")).collect::<Vec<_>>().join(",");
                    } else {
                        lines[index].push_str(", OP=NEW");
                    }
                }
            }
            _ => {}
        }
        lines.join("\n")
    }

    #[test]
    fn fixed_seed_mutations_never_panic_and_keep_model_data_when_both_reads_succeed() {
        let seeds = [
            format!(
                "{MODEL}*TRANSFORM,NSET=Tip,TYPE=R\n0,1,0,-1,0,0\n*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=S1\n*STATIC\n*CLOAD\n2, 1, 5\n*END STEP\n"
            ),
            format!(
                "{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nTip, 1, 1, 0.2\n*CLOAD\n4, 1, 3\n*END STEP\n*STEP, NAME=Modes\n*FREQUENCY\n2\n*BOUNDARY\nMid, 1, 1, 0\n*END STEP\n"
            ),
            format!(
                "{INVARIANT_MODEL}*NSET,NSET=LoadSet\n2,3\n*TRANSFORM,NSET=LoadSet,TYPE=R\n0,1,0,-1,0,0\n*STEP, NAME=S1\n*STATIC\n*BOUNDARY\nRoot, ENCASTRE\n*CLOAD\nLoadSet, 1, 7\n*END STEP\n"
            ),
            format!("{MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP\n*STATIC\n*END STEP\n*STEP, NAME=importedstep2\n*STATIC\n*END STEP\n"),
            format!(
                "{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Base\n*STATIC\n*END STEP\n*STEP, NAME=Buckle\n*BUCKLE\n2\n*END STEP\n*STEP, NAME=After\n*STATIC\n*END STEP\n"
            ),
            format!("{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Modes\n*FREQUENCY\n2\n*END STEP\n*STEP, NAME=After\n*STATIC\n*END STEP\n"),
            format!(
                "{INVARIANT_BEAM_MODEL}*NSET,NSET=Tip\n4\n*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Both\n*STATIC\n*CLOAD\nTip, 1, 5\nTip, 5, 2\n*END STEP\n"
            ),
            format!("{MULTI_MODEL}*BOUNDARY\nRoot, ENCASTRE\n*STEP, NAME=Pinned\n*STATIC\n*BOUNDARY\nTip, PINNED\n*CLOAD\n4, 1, 3\n*END STEP\n"),
            format!(
                "{SOLID_MODEL}*BOUNDARY\nBase, ENCASTRE\n*STEP, NAME=Loads\n*STATIC\n*DSLOAD\nTop, P, 5\n*DLOAD\nSolid, GRAV, 9.81, 0, 0, -1\nSolid, BX, 2\nSolid, CENTRIF, 4, 0, 0, 0, 0, 0, 1\n*END STEP\n*STEP, NAME=Clear\n*STATIC\n*DLOAD, OP=NEW\n*END STEP\n"
            ),
        ];
        const MUTATIONS_PER_SEED: usize = 500;
        for (seed_index, seed) in seeds.iter().enumerate() {
            let mut state = 0x1400_0000_0000_0001_u64 + seed_index as u64;
            for mutation in 0..MUTATIONS_PER_SEED {
                let deck = mutate_deck(seed, &mut state);
                let pure = catch_unwind(AssertUnwindSafe(|| read_in(&deck, Preset::MKgS)));
                assert!(pure.is_ok(), "pure reader panicked for seed {seed_index}, mutation {mutation}");
                let pure = pure.unwrap();
                let analysis = catch_unwind(AssertUnwindSafe(|| read_analysis_limited(&deck, Preset::MKgS, Limits::default())));
                assert!(analysis.is_ok(), "analysis reader panicked for seed {seed_index}, mutation {mutation}");
                if let Ok(base) = pure {
                    let analysis = analysis.unwrap();
                    assert!(
                        analysis.is_ok(),
                        "analysis reader failed after pure read for seed {seed_index}, mutation {mutation}: {:?}",
                        analysis.err()
                    );
                    let got = analysis.unwrap();
                    assert_eq!(got.model.nodes(), base.model.nodes(), "nodes differ for seed {seed_index}, mutation {mutation}");
                    assert_eq!(got.model.elements(), base.model.elements(), "elements differ for seed {seed_index}, mutation {mutation}");
                    assert_eq!(got.model.materials(), base.model.materials(), "materials differ for seed {seed_index}, mutation {mutation}");
                    assert_eq!(got.model.sections(), base.model.sections(), "sections differ for seed {seed_index}, mutation {mutation}");
                    for (name, set) in base.model.sets() {
                        assert_eq!(got.model.set(name), Some(set), "input set {name} differs for seed {seed_index}, mutation {mutation}");
                    }
                    assert_analysis_write_roundtrip(&format!("seed {seed_index}, mutation {mutation}"), &got);
                }
            }
        }
    }

    #[test]
    fn unsupported_history_stays_reported_without_creating_a_partial_step() {
        let deck = format!("{MODEL}*STEP,NAME=Later\n*STATIC\n1,1\n*DLOAD\nBar, BR, 1\n*END STEP\n");
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty());
        assert!(got.unknown.iter().any(|unknown| unknown.keyword == "DLOAD"));
    }

    fn solid_history(steps: &str) -> Read {
        let deck = format!("{SOLID_MODEL}*BOUNDARY\nBase, ENCASTRE\n{steps}");
        read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap()
    }

    fn step_loads(read: &Read, step: usize) -> Vec<Load> {
        read.model.steps()[step].loads.iter().filter_map(|name| read.model.load(name)).cloned().collect()
    }

    #[test]
    fn distributed_loads_map_to_pressure_gravity_body_force_and_centrifugal() {
        let got = solid_history(
            "*STEP, NAME=Loads\n*STATIC\n*DSLOAD\nTop, P, 5\n*DLOAD\nSolid, GRAV, 9.81, 0, 0, -1\nSolid, BX, 2\nSolid, BZ, -3\nSolid, CENTRIF, 4, 0, 1, 0, 0, 0, 1\n*END STEP\n*STEP, NAME=Keep\n*STATIC\n*END STEP\n*STEP, NAME=Clear\n*STATIC\n*DLOAD, OP=NEW\n*END STEP\n",
        );
        assert!(got.unknown_all.is_empty(), "{:?}", got.unknown_all);
        let loads = step_loads(&got, 0);
        assert_eq!(loads.len(), 4, "{loads:?}");
        assert!(loads.contains(&Load::Pressure { set: "Top".into(), magnitude: 5.0 }));
        assert!(loads.contains(&Load::Gravity { acceleration: [0.0, 0.0, -9.81], set: Some("Solid".into()) }));
        assert!(loads.contains(&Load::BodyForce { set: "Solid".into(), vector: [2.0, 0.0, -3.0] }));
        assert!(loads.contains(&Load::Centrifugal {
            angular_velocity: 2.0,
            point: [0.0, 1.0, 0.0],
            axis: [0.0, 0.0, 1.0],
            set: Some("Solid".into())
        }));
        assert_eq!(got.model.steps()[1].loads, got.model.steps()[0].loads, "loads carry over to a step that does not change them");
        assert_eq!(step_loads(&got, 2), vec![Load::Pressure { set: "Top".into(), magnitude: 5.0 }], "OP=NEW clears only its own family");
    }

    #[test]
    fn distributed_loads_change_by_type_and_target_and_zero_removes_them() {
        let got = solid_history(
            "*STEP, NAME=First\n*STATIC\n*DSLOAD\nTop, P, 5\n*DLOAD\nSolid, BX, 2\n*END STEP\n*STEP, NAME=Second\n*STATIC\n*DSLOAD\nTop, P, 0\n*DLOAD\nSolid, BY, 1\n*END STEP\n",
        );
        assert!(got.unknown_all.is_empty(), "{:?}", got.unknown_all);
        assert_eq!(step_loads(&got, 1), vec![Load::BodyForce { set: "Solid".into(), vector: [2.0, 1.0, 0.0] }]);
    }

    #[test]
    fn global_body_force_in_an_axisymmetric_model_stays_unread() {
        let deck = "*NODE\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n*ELEMENT,TYPE=CAX4,ELSET=Ring\n1,1,2,3,4\n*NSET,NSET=Base\n1,2\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=Ring,MATERIAL=Steel\n,\n*BOUNDARY\nBase, ENCASTRE\n*STEP, NAME=Loads\n*STATIC\n*DLOAD\nRing, BX, 1\n*END STEP\n";
        let got = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty(), "no partial step");
        assert!(got.unknown.iter().any(|unknown| unknown.keyword == "DLOAD"), "{:?}", got.unknown);
    }

    #[test]
    fn zero_spin_in_a_later_step_switches_the_centrifugal_load_off() {
        let got = solid_history(
            "*STEP, NAME=Spin\n*STATIC\n*DLOAD\nSolid, CENTRIF, 4, 0, 0, 0, 0, 0, 1\n*END STEP\n*STEP, NAME=Stop\n*STATIC\n*DLOAD\nSolid, CENTRIF, 0, 0, 0, 0, 0, 0, 1\n*END STEP\n",
        );
        assert!(got.unknown_all.is_empty(), "{:?}", got.unknown_all);
        assert_eq!(got.model.steps().len(), 2);
        assert_eq!(step_loads(&got, 0).len(), 1);
        assert!(step_loads(&got, 1).is_empty(), "zero spin removes the load");
    }

    #[test]
    fn hostile_distributed_rows_stay_unread_without_a_partial_step() {
        for (label, rows) in [
            ("pipe pressure", "*DLOAD\nSolid, PI, 1, 0.1"),
            ("BR load type", "*DLOAD\nSolid, BR, 1"),
            ("face load", "*DLOAD\nSolid, P2, 1"),
            ("non-unit gravity direction", "*DLOAD\nSolid, GRAV, 9.81, 0, 0, -2"),
            ("zero gravity direction", "*DLOAD\nSolid, GRAV, 9.81, 0, 0, 0"),
            ("non-finite gravity", "*DLOAD\nSolid, GRAV, 9.81, 0, 0, NaN"),
            ("negative spin", "*DLOAD\nSolid, CENTRIF, -4, 0, 0, 0, 0, 0, 1"),
            ("zero axis", "*DLOAD\nSolid, CENTRIF, 4, 0, 0, 0, 0, 0, 0"),
            ("duplicate type", "*DLOAD\nSolid, BX, 1\nSolid, BX, 2"),
            ("duplicate pressure", "*DSLOAD\nTop, P, 1\n*DSLOAD\nTop, P, 2"),
            ("element label", "*DLOAD\n1, BX, 1"),
            ("missing value", "*DLOAD\nSolid, BX"),
            ("extra value", "*DSLOAD\nTop, P, 1, 2"),
            ("short gravity", "*DLOAD\nSolid, GRAV, 9.81, 0, 0"),
            ("non-pressure surface load", "*DSLOAD\nTop, TRSHR, 1"),
            ("surface without faces", "*DSLOAD\nSolid, P, 1"),
            ("set without elements", "*DLOAD\nBase, BX, 1"),
            ("missing set", "*DLOAD\nOther, BX, 1"),
            ("unknown parameter", "*DLOAD, AMPLITUDE=Ramp\nSolid, BX, 1"),
            ("bad OP", "*DSLOAD, OP=ADD\nTop, P, 1"),
            ("mixed OP", "*DLOAD, OP=NEW\nSolid, BX, 1\n*DLOAD\nSolid, BY, 1"),
        ] {
            let got = solid_history(&format!("*STEP, NAME=S1\n*STATIC\n{rows}\n*END STEP\n"));
            assert!(got.model.steps().is_empty(), "{label}: {:?}", got.model.steps());
            assert!(got.model.loads().is_empty(), "{label}: {:?}", got.model.loads());
            assert!(got.unknown_all.iter().any(|unknown| matches!(unknown.keyword.as_str(), "DLOAD" | "DSLOAD")), "{label}: {:?}", got.unknown_all);
            assert_model_data_unchanged(&format!("{SOLID_MODEL}*BOUNDARY\nBase, ENCASTRE\n*STEP, NAME=S1\n*STATIC\n{rows}\n*END STEP\n"));
        }
    }

    #[test]
    fn distributed_loads_have_no_effect_in_a_frequency_step() {
        let got = solid_history("*STEP, NAME=Modes\n*FREQUENCY\n2\n*DSLOAD\nTop, P, 1\n*END STEP\n");
        assert!(got.model.steps().is_empty());
        assert!(got.warnings.iter().any(|warning| warning.contains("no effect in a frequency step")), "{:?}", got.warnings);
    }

    #[test]
    fn source_fixture_has_the_expected_model_types() {
        let got = read_in(MODEL, Preset::MKgS).unwrap();
        assert_eq!(got.model.element(1).map(|e| e.kind), Some(ElementKind::Rod2));
        assert_eq!(got.model.material("Steel").map(|m| m.elastic), Some(Some(Elastic::Isotropic { young: 210000., poisson: 0.3 })));
        assert!(got.model.sections().values().any(|section| matches!(section.kind, SectionKind::Rod { .. })));
    }

    /// Quad4 plate over [1, 3] x [0, 1] in generalized plane strain about reference point RP (node 900).
    fn reference_point_plate() -> Model {
        let mut model = Model::default();
        for (i, x) in [1.0, 2.0, 3.0].iter().enumerate() {
            model.set_node(i as u32 + 1, [*x, 0.0, 0.0]).unwrap();
            model.set_node(i as u32 + 4, [*x, 1.0, 0.0]).unwrap();
        }
        model.set_element(1, ElementKind::Quad4, vec![1, 2, 5, 4]).unwrap();
        model.set_element(2, ElementKind::Quad4, vec![2, 3, 6, 5]).unwrap();
        model.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        model.add_set("left", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
        model
            .add_material(
                "Steel",
                Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), density: Some(7.85e-9), ..Material::default() },
            )
            .unwrap();
        model.add_reference_point("RP", ReferencePoint { xyz: [2.0, 0.5, 0.0], label: 900 }).unwrap();
        let kind = SectionKind::GeneralizedPlaneStrain { thickness: 1.0 };
        let formulation = Formulation::default();
        model
            .add_section("plate", Section { set: "all".into(), material: "Steel".into(), kind, formulation, reference_point: Some("RP".into()) })
            .unwrap();
        model
    }

    #[test]
    fn reference_point_loads_and_conditions_read_back() {
        let mut model = reference_point_plate();
        let point = Target::ReferencePoint("RP".into());
        model.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
        let fix = BoundaryCondition::Displacement { target: point.clone(), values: [None, None, None, Some(0.0), None, None] };
        model.add_boundary_condition("rpfix", fix).unwrap();
        model.add_load("pull", Load::Force { target: point.clone(), vector: [0.0, 0.0, 7.0], distribution: Distribution::Total }).unwrap();
        model.add_load("bend", Load::Moment { target: point, vector: [3.0, -2.0, 0.0], distribution: Distribution::Total }).unwrap();
        let mut step = Step::new("Load", Procedure::Static {});
        step.boundary_conditions.extend(["hold".to_string(), "rpfix".to_string()]);
        step.loads.extend(["pull".to_string(), "bend".to_string()]);
        model.add_step(step, None).unwrap();
        let imported = assert_writer_history_roundtrip("reference point", &model);
        let imported_step = &imported.model.steps()[0];
        let on_point = Target::ReferencePoint("RP900".into());
        let loads: Vec<&Load> = imported_step.loads.iter().filter_map(|name| imported.model.load(name)).collect();
        assert!(loads.contains(&&Load::Force { target: on_point.clone(), vector: [0.0, 0.0, 7.0], distribution: Distribution::Total }), "{loads:?}");
        assert!(
            loads.contains(&&Load::Moment { target: on_point.clone(), vector: [3.0, -2.0, 0.0], distribution: Distribution::Total }),
            "{loads:?}"
        );
        let conditions: Vec<&BoundaryCondition> =
            imported_step.boundary_conditions.iter().filter_map(|name| imported.model.boundary_conditions().get(name)).collect();
        let rx_only = BoundaryCondition::Displacement { target: on_point, values: [None, None, None, Some(0.0), None, None] };
        assert!(conditions.contains(&&rx_only), "{conditions:?}");
    }

    /// The writer's edge pressures on generalized plane strain elements (`*DSLOAD` P on element-edge surfaces, one pushing and one pulling, one dropped in the second step) read back on the same edges with the same signed magnitudes, beside a force on the reference point.
    #[test]
    fn generalized_plane_strain_pressures_round_trip() {
        let mut model = reference_point_plate();
        let edges = |elements: &[u32], edge: u8| elements.iter().map(|element| ElementEdge { element: *element, edge }).collect::<Vec<_>>();
        model.add_set("right", Set { edges: edges(&[2], 2), ..Set::default() }).unwrap();
        model.add_set("top", Set { edges: edges(&[1, 2], 3), ..Set::default() }).unwrap();
        model.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
        model.add_load("push", Load::Pressure { set: "right".into(), magnitude: 5.0 }).unwrap();
        model.add_load("suck", Load::Pressure { set: "top".into(), magnitude: -3.0 }).unwrap();
        let point = Target::ReferencePoint("RP".into());
        model.add_load("caps", Load::Force { target: point, vector: [0.0, 0.0, 7.0], distribution: Distribution::Total }).unwrap();
        roundtrip_step(&mut model, "Both", &["hold"], &["push", "suck", "caps"]);
        roundtrip_step(&mut model, "Push", &["hold"], &["push", "caps"]);
        let read = assert_writer_history_roundtrip("generalized plane strain pressures", &model);
        let pressures = |step: usize| -> BTreeSet<String> {
            let signatures = roundtrip_load_signatures(&read.model, &read.model.steps()[step].loads);
            signatures.into_iter().filter(|signature| signature.starts_with("pressure:")).collect()
        };
        let expected = |rows: &[&str]| rows.iter().map(|row| (*row).to_string()).collect::<BTreeSet<_>>();
        assert_eq!(pressures(0), expected(&["pressure:2:2:5.0", "pressure:1:3:-3.0", "pressure:2:3:-3.0"]));
        assert_eq!(pressures(1), expected(&["pressure:2:2:5.0"]));
    }

    #[test]
    fn reference_point_by_node_set_reads_a_point_load() {
        let deck = "*NODE\n1,1.,0.,0.\n2,2.,0.,0.\n3,2.,1.,0.\n4,1.,1.,0.\n900,1.,0.5,0.\n*ELEMENT,TYPE=CPEG4,ELSET=all\n1,1,2,3,4\n*NSET,NSET=RPSET\n900\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000.,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=all,MATERIAL=Steel,REF NODE=RPSET\n2.\n*STEP,NAME=Load\n*STATIC\n*CLOAD\nRPSET,3,5.\n*END STEP\n";
        let imported = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
        assert!(imported.warnings.is_empty(), "{:?}", imported.warnings);
        let loads: Vec<&Load> = imported.model.steps()[0].loads.iter().filter_map(|name| imported.model.load(name)).collect();
        let expected = Load::Force { target: Target::ReferencePoint("RP900".into()), vector: [0.0, 0.0, 5.0], distribution: Distribution::Total };
        assert_eq!(loads, vec![&expected]);
    }

    #[test]
    fn reference_point_rows_never_join_mesh_node_groups() {
        let deck = "*NODE\n1,1.,0.,0.\n2,2.,0.,0.\n3,2.,1.,0.\n4,1.,1.,0.\n900,1.,0.5,0.\n*ELEMENT,TYPE=CPEG4,ELSET=all\n1,1,2,3,4\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000.,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=all,MATERIAL=Steel,REF NODE=900\n2.\n*STEP,NAME=Load\n*STATIC\n*CLOAD\n1,1,2.\n900,1,2.\n*END STEP\n";
        let imported = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
        assert!(imported.warnings.is_empty(), "{:?}", imported.warnings);
        let loads: Vec<&Load> = imported.model.steps()[0].loads.iter().filter_map(|name| imported.model.load(name)).collect();
        assert_eq!(loads.len(), 2, "{loads:?}");
        let on_point = loads.iter().filter(|load| matches!(load, Load::Force { target: Target::ReferencePoint(_), .. })).count();
        let on_set = loads.iter().filter(|load| matches!(load, Load::Force { target: Target::Set(_), .. })).count();
        assert_eq!((on_point, on_set), (1, 1), "{loads:?}");
    }

    #[test]
    fn symmetry_on_a_reference_point_stays_unread() {
        let deck = "*NODE\n1,1.,0.,0.\n2,2.,0.,0.\n3,2.,1.,0.\n4,1.,1.,0.\n900,1.,0.5,0.\n*ELEMENT,TYPE=CPEG4,ELSET=all\n1,1,2,3,4\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000.,0.3\n*DENSITY\n1\n*SOLID SECTION,ELSET=all,MATERIAL=Steel,REF NODE=900\n2.\n*STEP,NAME=Sym\n*STATIC\n*BOUNDARY\n900,XSYMM\n*END STEP\n";
        let imported = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
        assert!(imported.model.steps().is_empty());
        assert!(imported.unknown_all.iter().any(|unknown| unknown.keyword == "BOUNDARY"), "{:?}", imported.unknown_all);
        assert!(imported.warnings.iter().any(|warning| warning.contains("reference point")), "{:?}", imported.warnings);
    }

    /// A frequency step's label row and one-node-set row on the same reference point both stay, each with its value.
    #[test]
    fn reference_point_rows_keep_their_own_values_in_a_frequency_step() {
        let model = "*NODE\n1, 0., 0.\n2, 2., 0.\n3, 2., 1.\n4, 0., 1.\n*NODE\n900, 1., 0.5, 0.\n*NSET, NSET=RPSET\n900\n*ELEMENT, TYPE=CPEG4, ELSET=all\n1, 1, 2, 3, 4\n*MATERIAL, NAME=Steel\n*ELASTIC\n210000., 0.3\n*DENSITY\n7.85e-9\n*SOLID SECTION, ELSET=all, MATERIAL=Steel, REF NODE=RPSET\n1.\n";
        let deck = format!("{model}*STEP, NAME=Modes\n*FREQUENCY\n2\n*BOUNDARY\n900, 4, 4, 0.5\nRPSET, 4, 4, 0\n*END STEP\n");
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1, "{:?}", got.warnings);
        let values: Vec<_> = got.model.steps()[0]
            .boundary_conditions
            .iter()
            .filter_map(|name| got.model.boundary_condition(name))
            .filter_map(|boundary| match boundary {
                BoundaryCondition::Displacement { target: Target::ReferencePoint(_), values } => Some(values[3]),
                _ => None,
            })
            .collect();
        assert!(values.contains(&Some(0.5)) && values.contains(&Some(0.0)), "{values:?}");
    }

    #[test]
    fn wider_node_set_holding_reference_point_reaches_both_mesh_and_point() {
        let model = "*NODE\n1, 0., 0.\n2, 2., 0.\n3, 2., 1.\n4, 0., 1.\n*NODE\n900, 1., 0.5, 0.\n*NSET, NSET=NALL\n1, 2, 3, 4, 900\n*ELEMENT, TYPE=CPEG4, ELSET=all\n1, 1, 2, 3, 4\n*MATERIAL, NAME=Steel\n*ELASTIC\n210000., 0.3\n*DENSITY\n1\n*SOLID SECTION, ELSET=all, MATERIAL=Steel, REF NODE=900\n2.\n";
        let deck =
            format!("{model}*STEP, NAME=Load\n*STATIC\n*BOUNDARY\nNALL, 1, 1, 0.\nNALL, 3, 3, 0.25\n*CLOAD\nNALL, 3, 5.\nNALL, 4, 2.\n*END STEP\n");
        let got = read_analysis_limited(&deck, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.warnings.is_empty(), "{:?}", got.warnings);
        assert_eq!(got.model.set("NALL").map(|s| s.nodes.clone()), Some(vec![1, 2, 3, 4]));
        let step = &got.model.steps()[0];
        let bcs: Vec<&BoundaryCondition> = step.boundary_conditions.iter().filter_map(|n| got.model.boundary_condition(n)).collect();
        let mesh_vals = [Some(0.0), None, None, None, None, None];
        let point_vals = [None, None, Some(0.25), None, None, None];
        assert!(bcs.contains(&&BoundaryCondition::Displacement { target: Target::Set("NALL".into()), values: mesh_vals }), "{bcs:?}");
        assert!(bcs.contains(&&BoundaryCondition::Displacement { target: Target::ReferencePoint("RP900".into()), values: point_vals }), "{bcs:?}");
        // Directions 3-5 reach the point only; none of them becomes a load on the mesh nodes.
        let loads: Vec<&Load> = step.loads.iter().filter_map(|n| got.model.load(n)).collect();
        let force = Load::Force { target: Target::ReferencePoint("RP900".into()), vector: [0.0, 0.0, 5.0], distribution: Distribution::Total };
        let moment = Load::Moment { target: Target::ReferencePoint("RP900".into()), vector: [2.0, 0.0, 0.0], distribution: Distribution::Total };
        assert_eq!(loads, vec![&force, &moment]);

        // Nonzero boundary conflict between NALL (via its reference node) and 900 directly stays unread.
        let conflict = format!("{model}*STEP, NAME=Bad\n*STATIC\n*BOUNDARY\nNALL, 3, 3, 0.25\n900, 3, 3, 0.5\n*END STEP\n");
        let bad = read_analysis_limited(&conflict, Preset::MKgS, Limits::default()).unwrap();
        assert!(bad.model.steps().is_empty());
        assert!(bad.warnings.iter().any(|w| w.contains("overlap")), "{:?}", bad.warnings);
    }

    /// An axisymmetric shell: two SAX1 meridians at r = 2 over z ∈ [0, 1], the base held.
    fn axisymmetric_shell() -> Model {
        let mut m = Model::default();
        for (l, xyz) in [(1, [2.0, 0.0, 0.0]), (2, [2.0, 0.5, 0.0]), (3, [2.0, 1.0, 0.0])] {
            m.set_node(l, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.set_element(2, ElementKind::Beam2, vec![2, 3]).unwrap();
        m.add_set("shell", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("wall", Set { edges: vec![ElementEdge { element: 1, edge: 1 }, ElementEdge { element: 2, edge: 1 }], ..Set::default() }).unwrap();
        m.add_set("upper", Set { edges: vec![ElementEdge { element: 2, edge: 1 }], ..Set::default() }).unwrap();
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        let section = Section {
            set: "shell".into(),
            material: "Steel".into(),
            kind: SectionKind::AxisymmetricShell { thickness: 0.01 },
            formulation: Formulation::default(),
            reference_point: None,
        };
        m.add_section("shell", section).unwrap();
        m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m
    }

    /// The writer's axisymmetric shell pressures (`*DLOAD` P per element, a sign each way, changed between steps) read back on the same edges with the same signed magnitudes.
    #[test]
    fn axisymmetric_shell_element_pressures_round_trip() {
        let mut m = axisymmetric_shell();
        m.add_load("inner", Load::Pressure { set: "wall".into(), magnitude: 5.0 }).unwrap();
        m.add_load("outer", Load::Pressure { set: "upper".into(), magnitude: -3.0 }).unwrap();
        roundtrip_step(&mut m, "Both", &["hold"], &["inner", "outer"]);
        roundtrip_step(&mut m, "Inner", &["hold"], &["inner"]);
        let read = assert_writer_history_roundtrip("axisymmetric shell pressures", &m);
        let signatures = roundtrip_load_signatures(&read.model, &read.model.steps()[0].loads);
        assert_eq!(signatures, BTreeSet::from(["pressure:1:1:5.0".to_string(), "pressure:2:1:2.0".to_string()]));
    }

    /// A deck of one CPE4, CPEG3 (with its reference node) and CPE8 with a `*DLOAD` row in place of `LOAD`.
    fn plane_pressure_deck(load: &str) -> String {
        format!(
            "*NODE\n1, 0., 0.\n2, 1., 0.\n3, 1., 1.\n4, 0., 1.\n5, 2., 0.\n6, 2., 1.\n7, 3., 0.\n8, 3., 1.\n9, 2.5, 0.\n10, 3., 0.5\n11, 2.5, 1.\n12, 2., 0.5\n*NODE\n900, 1.5, 0.5, 0.\n*ELEMENT, TYPE=CPE4, ELSET=quad\n1, 1, 2, 3, 4\n*ELEMENT, TYPE=CPEG3, ELSET=tri\n2, 2, 5, 3\n*ELEMENT, TYPE=CPE8, ELSET=quad8\n3, 5, 7, 8, 6, 9, 10, 11, 12\n*ELEMENT, TYPE=T2D2, ELSET=bar\n4, 1, 4\n*NSET, NSET=base\n1, 2, 5, 7, 9\n*MATERIAL, NAME=Steel\n*ELASTIC\n210000., 0.3\n*SOLID SECTION, ELSET=quad, MATERIAL=Steel\n1.\n*SOLID SECTION, ELSET=tri, MATERIAL=Steel, REF NODE=900\n1.\n*SOLID SECTION, ELSET=quad8, MATERIAL=Steel\n1.\n*STEP\n*STATIC\n*BOUNDARY\nbase, ENCASTRE\n*DLOAD\n{load}\n*END STEP\n"
        )
    }

    /// `Pn` on 2D continua (CPE4 by set, CPEG3 and CPE8 by label) is a pressure on edge n with the deck's sign; rows the model cannot mean the same stay unread with a warning.
    #[test]
    fn plane_element_face_pressures_read_on_their_edge() {
        for (row, edge) in [("quad, P3, 2.5", (1, 3)), ("2, P3, 2.5", (2, 3)), ("3, P2, -2.5", (3, 2))] {
            let got = read_analysis_limited(&plane_pressure_deck(row), Preset::MKgS, Limits::default()).unwrap();
            // The truss (element 4) has no section on purpose: it is the element-without-section row below.
            assert!(got.warnings.iter().all(|w| w.contains("have no section")), "{row}: {:?}", got.warnings);
            let signatures = roundtrip_load_signatures(&got.model, &got.model.steps()[0].loads);
            let sign = if row.contains('-') { "-2.5" } else { "2.5" };
            assert_eq!(signatures, BTreeSet::from([format!("pressure:{}:{}:{sign}", edge.0, edge.1)]), "{row}");
        }
        for (row, why) in [
            ("quad, P, 2.5", "only P on axisymmetric shells"),
            ("2, P4, 2.5", "only P on axisymmetric shells"),
            ("4, P1, 2.5", "only P on axisymmetric shells"),
            ("quad, P5, 2.5", "load type P5"),
            ("quad, BR, 2.5", "load type BR"),
            ("99, P1, 2.5", "missing element 99"),
            ("nowhere, P1, 2.5", "missing element set"),
            ("quad, P1, 2.5\nquad, P1, 3.5", "duplicate"),
        ] {
            let got = read_analysis_limited(&plane_pressure_deck(row), Preset::MKgS, Limits::default()).unwrap();
            assert!(got.model.steps().is_empty(), "{row}");
            assert!(got.warnings.iter().any(|w| w.contains(why)), "{row}: {:?}", got.warnings);
            assert!(got.model.loads().is_empty() && !got.model.sets().keys().any(|name| name.starts_with("InpAnalysis")), "{row}: nothing staged");
        }
        // A `GRAV` row on a plane element set is read as gravity.
        let got = read_analysis_limited(&plane_pressure_deck("quad, GRAV, 9.81, 0, -1, 0"), Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1, "{:?}", got.warnings);
        let loads: Vec<_> = got.model.steps()[0].loads.iter().filter_map(|name| got.model.load(name)).cloned().collect();
        assert_eq!(loads, vec![Load::Gravity { acceleration: [0.0, -9.81, 0.0], set: Some("quad".into()) }]);
        // A zero pressure on its first appearance is no load and stages no set.
        let got = read_analysis_limited(&plane_pressure_deck("quad, P3, 0."), Preset::MKgS, Limits::default()).unwrap();
        assert_eq!(got.model.steps().len(), 1);
        assert!(got.model.loads().is_empty() && !got.model.sets().keys().any(|name| name.starts_with("InpAnalysis")));
        // A frequency step takes no pressure.
        let frequency = plane_pressure_deck("quad, P3, 2.5").replace("*STATIC", "*FREQUENCY\n2");
        let got = read_analysis_limited(&frequency, Preset::MKgS, Limits::default()).unwrap();
        assert!(got.model.steps().is_empty() && got.warnings.iter().any(|w| w.contains("frequency")), "{:?}", got.warnings);
    }

    /// Hostile `*DLOAD` rows never panic: odd field counts, non-numbers, huge labels and empty targets are errors or unread steps.
    #[test]
    fn hostile_element_pressure_rows_never_panic() {
        for row in [
            "",
            ",",
            "quad",
            "quad, P3",
            "quad, P3, x",
            "quad, P3, nan",
            "quad, P3, 1e400",
            "0, P1, 1",
            "4294967295, P1, 1",
            "quad, P0, 1",
            "quad, P99999, 1",
            "quad, p3, 1, 2",
        ] {
            let deck = plane_pressure_deck(row);
            let outcome = catch_unwind(AssertUnwindSafe(|| read_analysis_limited(&deck, Preset::MKgS, Limits::default())));
            assert!(outcome.is_ok(), "{row:?} panicked");
        }
    }
}
