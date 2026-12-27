//! Flat model-data import, designed from the public Abaqus keyword reference.
//!
//! Syntax: Dassault Systemes, *Abaqus 2017 Analysis User's Guide*, "Input syntax rules", and the
//! *NODE, *ELEMENT, *NSET, *ELSET, *SURFACE, *MATERIAL, *ELASTIC, *DENSITY, *HYPERELASTIC,
//! *PLASTIC and section entries of the *Abaqus 2017 Keywords Reference Guide*. Material scope:
//! *Abaqus 2025 Materials Guide*, "Material data definition"; the hyperelastic forms are in
//! [`hyperelastic`] and the rate-independent `*PLASTIC` forms are in [`plastic`].
//! Only original handwritten or FieldCraft-writer-generated decks are used in tests.
//! The model-data reader does not import assembly, includes, raw-keyword passthrough, or history;
//! [`read_analysis_limited`] adds the writer's supported linear history. Numbers in a deck have no
//! intrinsic units: callers choose a consistent preset; the model stores SI.
//! Recognized material behaviors keep the active material even when their data are reported
//! unread. Other model options and unrecognized keywords end that context.
//! CPEG sections name their reference node (`REF NODE=`), which becomes a reference point; SAX
//! sections take an odd Simpson point count of at least three, which a closed-form section equals
//! (*SOLID SECTION, *SHELL SECTION; Analysis User's Guide 2016 §28.1.3, §29.6.9).

mod history;
mod hyperelastic;
mod lex;
mod plastic;
mod types;

use crate::Result;
use fieldcraft_model::progress;
use fieldcraft_model::units::{Preset, Quantity};
use fieldcraft_model::{
    BeamProfile, DisplaySystem, Elastic, ElementEdge, ElementFace, Hyperelastic, Material, Model, ReferencePoint, Section, SectionKind, Set,
};
use lex::{Block, canonical, error, fields, unquote};
use std::collections::{BTreeMap, BTreeSet};
use types::{Family, Type};

/// Maximum accepted deck size (512 MiB, the hard cap for hostile input): a finite-element model
/// of a few million elements is a deck of this order. The text is read once and the lexer
/// borrows its lines, so the peak is roughly two to three times this before the model is built.
/// Only decks use it: other readers keep their own caps.
pub const MAX_INPUT_BYTES: usize = 512 * 1024 * 1024;
/// Maximum number of keyword and data records, bounding the lexer before any model data is
/// built. A mesh line is about 40 bytes, so a deck at [`MAX_INPUT_BYTES`] holds about 13 million
/// records; each costs 24 bytes of borrowed row.
pub const MAX_RECORDS: usize = 16_000_000;
pub const MAX_UNKNOWN_SHOWN: usize = 100;
const MAX_SET_DEPTH: usize = 128;
/// Constant properties/sections need at most ten entries today; bound before collecting data.
const MAX_PROPERTY_VALUES: usize = 32;
/// Integration points of a shell section when the data omit them (Abaqus Keywords Reference,
/// `*SHELL SECTION`: the default is five, with Simpson's rule).
const DEFAULT_SHELL_POINTS: f64 = 5.0;
/// Initial length between the bounding planes of a generalized plane strain section when the
/// data omit it: one unit (Abaqus Analysis User's Guide, §28.1.3), in the deck's own units.
const DEFAULT_GPS_LENGTH: f64 = 1.0;

/// An unread option; line is its original one-based physical keyword line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unknown {
    pub keyword: String,
    pub line: usize,
}

/// A model-level coordinate transform stays out of the model, but history import must know
/// which node labels it covers before it maps local concentrated loads or boundary data.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct TransformRecord {
    pub line: usize,
    pub target: Option<String>,
}

/// A new model. The result of [`read_limited`] has no history; the analysis variant adds the
/// supported linear steps. Unknown output is bounded; `unknown_count` counts all options.
#[derive(Debug, Clone)]
pub struct Read {
    pub model: Model,
    pub unknown: Vec<Unknown>,
    pub(crate) unknown_all: Vec<Unknown>,
    pub unknown_count: usize,
    pub warnings: Vec<String>,
    pub(crate) transforms: Vec<TransformRecord>,
    /// Node-set names (upper case) that hold generalized plane strain reference nodes, mapped to
    /// those reference nodes' labels (sorted).
    pub(crate) reference_sets: BTreeMap<String, Vec<u32>>,
}

/// Storage and work bounds, checked before each node, element or set member is stored. A host
/// with a smaller budget passes its own, so a small file cannot request an enormous model or
/// set expansion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    pub nodes: usize,
    pub elements: usize,
    /// Global cap on set and surface memberships and on set expansion work, not per set.
    pub members: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self { nodes: fieldcraft_model::MAX_NODES, elements: fieldcraft_model::MAX_ELEMENTS, members: fieldcraft_model::MAX_ELEMENTS }
    }
}

/// Read a deck whose numbers are explicitly interpreted in SI.
pub fn read(text: &str) -> Result<Read> {
    read_in(text, Preset::MKgS)
}

/// Read a deck in the caller's chosen consistent units, converting each quantity at insertion.
pub fn read_in(text: &str, preset: Preset) -> Result<Read> {
    read_limited(text, preset, Limits::default())
}

/// [`read_in`] within the caller's storage and work bounds.
pub fn read_limited(text: &str, preset: Preset, limits: Limits) -> Result<Read> {
    parse(text, preset, limits)
}

/// Read model data and the linear history written by the Abaqus writer: static, frequency and
/// buckling steps, their boundary conditions and concentrated loads. A history mapping problem
/// leaves that step and subsequent steps in the unread-keyword report with a warning; it does not
/// turn an otherwise readable model into an error or partially mutate it.
pub fn read_analysis_limited(text: &str, preset: Preset, limits: Limits) -> Result<Read> {
    let mut read = parse(text, preset, limits)?;
    history::import(text, &mut read, preset, limits)?;
    Ok(read)
}

/// Cooperate with the host without a thread-local lookup for every small token.
fn check_work(index: usize) -> Result<()> {
    if index.is_multiple_of(256) {
        progress::check()?;
    }
    Ok(())
}

fn number(s: &str, line: usize) -> Result<f64> {
    let value = s.replace(['d', 'D'], "E").parse::<f64>().map_err(|_| error(line, format!("invalid number `{s}`")))?;
    if !value.is_finite() {
        return Err(error(line, format!("non-finite number `{s}`")));
    }
    Ok(value)
}
fn label(s: &str, line: usize) -> Result<u32> {
    let n = s.parse::<u32>().map_err(|_| error(line, format!("invalid label `{s}`")))?;
    if n == 0 || n > fieldcraft_model::MAX_LABEL {
        return Err(error(line, format!("label {n} is outside 1..={}", fieldcraft_model::MAX_LABEL)));
    }
    Ok(n)
}
fn named(value: &str, line: usize) -> Result<String> {
    let name = unquote(value, line)?;
    fieldcraft_model::check_name("imported", &name).map_err(|e| error(line, e.to_string()))?;
    Ok(name)
}
fn key(value: &str, line: usize) -> Result<String> {
    Ok(named(value, line)?.to_ascii_uppercase())
}
fn row_fields(text: &str, line: usize) -> Result<Vec<String>> {
    let mut values = fields(text, line)?;
    while values.last().is_some_and(|s| s.is_empty()) {
        values.pop();
    }
    Ok(values)
}
fn values(block: &Block<'_>) -> Result<Vec<f64>> {
    let mut out = Vec::new();
    for (index, row) in block.rows.iter().enumerate() {
        check_work(index)?;
        for token in row_fields(row.text, row.line)? {
            if out.len() >= MAX_PROPERTY_VALUES {
                return Err(error(row.line, "constant property/section exceeds 32 numeric entries"));
            }
            out.push(number(&token, row.line)?);
        }
    }
    Ok(out)
}
fn quantity(units: &DisplaySystem, q: Quantity, value: f64, line: usize) -> Result<f64> {
    units.to_si(q, value).map_err(|e| error(line, e.to_string()))
}
fn name_entry(names: &mut BTreeMap<String, String>, name: &str, line: usize) -> Result<String> {
    let canonical = name.to_ascii_uppercase();
    if let Some(old) = names.get(&canonical) {
        if old != name {
            return Err(error(line, format!("names `{old}` and `{name}` differ only in case")));
        }
    } else {
        if names.len() >= fieldcraft_model::MAX_DEFINITIONS {
            return Err(error(line, "definition limit reached"));
        }
        names.insert(canonical.clone(), name.to_string());
    }
    Ok(canonical)
}

#[derive(Debug, Clone)]
enum Member {
    Label(u32, usize),
    Ref(String, usize),
}
#[derive(Default)]
struct RawSet {
    members: Vec<Member>,
    line: usize,
}
struct ElementRecord {
    label: u32,
    typ: Type,
    nodes: Vec<u32>,
    line: usize,
}
struct Surface {
    name: String,
    line: usize,
    rows: Vec<(String, String, usize)>,
}
struct SectionRecord {
    set: String,
    material: String,
    keyword: String,
    params: BTreeMap<String, Option<String>>,
    values: Vec<f64>,
    line: usize,
}

fn append_member(set: &mut RawSet, member: Member, budget: &mut usize, limit: usize, line: usize) -> Result<()> {
    *budget = budget.saturating_add(1);
    check_work(*budget)?;
    if *budget > limit {
        return Err(error(line, "expanded set member limit reached"));
    }
    set.members.push(member);
    Ok(())
}

fn expand(
    name: &str,
    raw: &BTreeMap<String, RawSet>,
    cache: &mut BTreeMap<String, Vec<u32>>,
    active: &mut BTreeSet<String>,
    depth: usize,
    work: &mut usize,
    limit: usize,
    line: usize,
) -> Result<Vec<u32>> {
    progress::check()?;
    if depth > MAX_SET_DEPTH {
        return Err(error(line, "set nesting limit reached"));
    }
    if let Some(found) = cache.get(name) {
        *work = work.saturating_add(found.len());
        if *work > limit {
            return Err(error(line, "set expansion work limit reached"));
        }
        return Ok(found.clone());
    }
    let definition = raw.get(name).ok_or_else(|| error(line, format!("missing set `{name}`")))?;
    if !active.insert(name.to_string()) {
        return Err(error(line, format!("set `{name}` contains a reference cycle")));
    }
    let mut out = BTreeSet::new();
    for (index, member) in definition.members.iter().enumerate() {
        check_work(index)?;
        match member {
            Member::Label(value, at) => {
                *work = work.saturating_add(1);
                if *work > limit {
                    return Err(error(*at, "set expansion work limit reached"));
                }
                out.insert(*value);
            }
            Member::Ref(other, at) => {
                for (index, label) in expand(other, raw, cache, active, depth + 1, work, limit, *at)?.into_iter().enumerate() {
                    check_work(index)?;
                    out.insert(label);
                }
            }
        }
        if out.len() > limit {
            return Err(error(definition.line, "expanded set member limit reached"));
        }
    }
    active.remove(name);
    let mut labels = Vec::with_capacity(out.len());
    for (index, label) in out.into_iter().enumerate() {
        check_work(index)?;
        labels.push(label);
    }
    let out = labels;
    *work = work.saturating_add(out.len());
    if *work > limit {
        return Err(error(line, "set expansion work limit reached"));
    }
    cache.insert(name.to_string(), out.clone());
    Ok(out)
}

/// Classification only: these options remain unread unless handled in `parse`. Keeping their
/// context does not import their physics. Unknown keywords still close the context, since an
/// extension could introduce a different scope. The list includes every material behavior our
/// writer emits, plus common mechanical and thermal behaviors from the public keyword reference.
fn material_behavior(keyword: &str) -> bool {
    matches!(
        keyword,
        "ELASTIC"
            | "DENSITY"
            | "HYPERELASTIC"
            | "PLASTIC"
            | "POTENTIAL"
            | "RATEDEPENDENT"
            | "SPECIFICHEAT"
            | "INELASTICHEATFRACTION"
            | "CONDUCTIVITY"
            | "EXPANSION"
            | "CREEP"
            | "VISCOELASTIC"
            | "DAMPING"
            | "DAMAGEINITIATION"
            | "DAMAGEEVOLUTION"
            | "DEPVAR"
            | "USERMATERIAL"
    )
}

/// Refuse a deck of `len` bytes when it is larger than `max` (a parameter, so tests need no
/// huge text).
fn check_input_size(len: usize, max: usize) -> Result<()> {
    if len > max {
        return Err(error(1, format!("input exceeds {} MiB", max >> 20)));
    }
    Ok(())
}

fn parse(text: &str, preset: Preset, limits: Limits) -> Result<Read> {
    let member_limit = limits.members;
    check_input_size(text.len(), MAX_INPUT_BYTES)?;
    let blocks = lex::blocks(text, MAX_RECORDS)?;
    let units = DisplaySystem::new(preset);
    let mut model = Model::default();
    model.set_display_units(Some(units.clone()));
    let mut names = BTreeMap::new();
    let mut mat_names = BTreeMap::new();
    let mut materials: BTreeMap<String, (Material, usize)> = BTreeMap::new();
    // The `*PLASTIC` line of each material that has one, read or not.
    let mut plastic_lines: BTreeMap<String, usize> = BTreeMap::new();
    // First unread plasticity modifier (`*RATE DEPENDENT` or `*POTENTIAL`) seen in each material.
    let mut plastic_modifiers: BTreeMap<String, (&'static str, usize)> = BTreeMap::new();
    // The `*HYPERELASTIC` line of each material that has one, read or not, and any parsed pair
    // held aside until finalisation so `*ELASTIC` or `*PLASTIC` in either order never collides.
    let mut hyperelastic_lines: BTreeMap<String, usize> = BTreeMap::new();
    let mut hyperelastic_parsed: BTreeMap<String, (Elastic, Hyperelastic)> = BTreeMap::new();
    let (mut nsets, mut elsets): (BTreeMap<String, RawSet>, BTreeMap<String, RawSet>) = (BTreeMap::new(), BTreeMap::new());
    let mut node_from_element_sets = Vec::new();
    let mut elements = Vec::new();
    let mut element_labels = BTreeSet::new();
    let mut surfaces = Vec::new();
    let mut sections = Vec::new();
    let (mut unknown, mut unknown_all, mut unknown_count) = (Vec::new(), Vec::new(), 0usize);
    let mut transform_targets = Vec::new();
    let mut warnings = Vec::new();
    let (mut surface_warnings, mut plastic_warnings) = (0usize, 0usize);
    // Retain the earliest MAX_UNKNOWN_SHOWN warnings by source line so deferred conflict warnings
    // stay in line order, are not displaced by later blocks, and memory stays bounded.
    let mut hyperelastic_warnings: BTreeMap<usize, String> = BTreeMap::new();
    let push_hyperelastic_warning = |map: &mut BTreeMap<usize, String>, at: usize, msg: String| {
        if map.len() < MAX_UNKNOWN_SHOWN || map.last_key_value().is_some_and(|(&last, _)| at < last) {
            map.insert(at, msg);
            if map.len() > MAX_UNKNOWN_SHOWN {
                map.pop_last();
            }
        }
    };
    let (mut material, mut history) = (None, None);
    // Last opened material, kept across unrecognized keywords until a recognized non-material
    // option so a later `*RATE DEPENDENT` or `*POTENTIAL` still leaves `*PLASTIC` unread.
    let mut last_material: Option<String> = None;
    let mut budget = 0usize;
    for block in &blocks {
        progress::check()?;
        let k = block.keyword.as_str();
        let line = block.line;
        if ["INCLUDE", "SYSTEM", "PART", "ASSEMBLY", "INSTANCE", "ENDPART", "ENDASSEMBLY", "ENDINSTANCE"].contains(&k) {
            return Err(error(line, format!("*{k} is not supported by the flat model-data reader")));
        }
        if k == "STEP" {
            if history.is_some() {
                return Err(error(line, "nested *STEP is not valid; history is not imported"));
            }
            history = Some(line);
            material = None;
            last_material = None;
        }
        if k == "ENDSTEP" && history.is_none() {
            return Err(error(line, "*END STEP without an open *STEP"));
        }
        let ignored = history.is_some() || k == "ENDSTEP";
        if ignored {
            unknown_count += 1;
            let record = Unknown { keyword: k.to_string(), line };
            unknown_all.push(record.clone());
            if unknown.len() < MAX_UNKNOWN_SHOWN {
                unknown.push(record);
            }
            if k == "ENDSTEP" {
                history = None;
            }
            continue;
        }
        if k == "TRANSFORM" {
            let target = block.value("NSET").and_then(|value| unquote(value, line).ok()).map(|name| name.to_ascii_uppercase());
            transform_targets.push((line, target));
        }
        if k != "MATERIAL" && !material_behavior(k) {
            material = None;
            if matches!(
                k,
                "HEADING" | "NODE" | "ELEMENT" | "NSET" | "ELSET" | "SURFACE" | "SOLIDSECTION" | "SHELLSECTION" | "BEAMSECTION" | "TRANSFORM"
            ) {
                last_material = None;
            }
        }
        match k {
            "HEADING" => {
                block.only(&[])?;
            }
            "NODE" => {
                block.only(&["NSET", "SYSTEM"])?;
                if block.value("SYSTEM").is_some_and(|s| canonical(s) != "R") {
                    return Err(error(line, "*NODE coordinate-system transforms are unsupported; Cartesian SYSTEM=R only"));
                }
                let set = block.value("NSET").map(|s| named(s, line)).transpose()?.map(|name| name_entry(&mut names, &name, line)).transpose()?;
                for (index, row) in block.rows.iter().enumerate() {
                    check_work(index)?;
                    let f = row_fields(row.text, row.line)?;
                    if f.is_empty() || f.len() > 4 {
                        return Err(error(row.line, "*NODE needs a label and up to three coordinates; omitted coordinates are zero"));
                    }
                    let l = label(f.first().map(String::as_str).unwrap_or_default(), row.line)?;
                    if model.node(l).is_some() {
                        return Err(error(row.line, format!("duplicate node {l}")));
                    }
                    if model.nodes().len() >= limits.nodes {
                        return Err(error(row.line, format!("node limit of {} reached", limits.nodes)));
                    }
                    let mut xyz = [0.; 3];
                    for (i, value) in f.iter().skip(1).enumerate() {
                        if let Some(x) = xyz.get_mut(i) {
                            *x = quantity(&units, Quantity::Length, if value.is_empty() { 0. } else { number(value, row.line)? }, row.line)?;
                        }
                    }
                    model.set_node(l, xyz).map_err(|e| error(row.line, e.to_string()))?;
                    if let Some(name) = &set {
                        let raw = nsets.entry(name.clone()).or_default();
                        raw.line = line;
                        append_member(raw, Member::Label(l, row.line), &mut budget, member_limit, row.line)?;
                    }
                }
            }
            "ELEMENT" => {
                block.only(&["TYPE", "ELSET"])?;
                let typ = Type::parse(block.required("TYPE")?, line)?;
                let set = block.value("ELSET").map(|s| named(s, line)).transpose()?.map(|name| name_entry(&mut names, &name, line)).transpose()?;
                let mut pending: Option<ElementRecord> = None;
                for (index, row) in block.rows.iter().enumerate() {
                    check_work(index)?;
                    let mut f = row_fields(row.text, row.line)?.into_iter();
                    if pending.is_none() {
                        let l = label(&f.next().unwrap_or_default(), row.line)?;
                        if !element_labels.insert(l) {
                            return Err(error(row.line, format!("duplicate element {l}")));
                        }
                        if element_labels.len() > limits.elements {
                            return Err(error(row.line, format!("element limit of {} reached", limits.elements)));
                        }
                        pending = Some(ElementRecord { label: l, typ, nodes: Vec::new(), line: row.line });
                    }
                    if let Some(e) = pending.as_mut() {
                        for n in f {
                            e.nodes.push(label(&n, row.line)?);
                            if e.nodes.len() > typ.kind.node_count() {
                                return Err(error(row.line, format!("element {} has too many nodes", e.label)));
                            }
                        }
                    }
                    if pending.as_ref().is_some_and(|e| e.nodes.len() == typ.kind.node_count()) {
                        if let Some(e) = pending.take() {
                            if let Some(name) = &set {
                                let raw = elsets.entry(name.clone()).or_default();
                                raw.line = line;
                                append_member(raw, Member::Label(e.label, e.line), &mut budget, member_limit, e.line)?;
                            }
                            elements.push(e);
                        }
                    } else if !row.text.ends_with(',') {
                        return Err(error(row.line, "unfinished element connectivity needs a trailing-comma continuation"));
                    }
                }
                if let Some(e) = pending {
                    return Err(error(e.line, format!("element {} has incomplete connectivity", e.label)));
                }
                if block.rows.is_empty() {
                    return Err(error(line, "*ELEMENT has no data"));
                }
            }
            "NSET" | "ELSET" => {
                block.only(if k == "NSET" { &["NSET", "GENERATE", "ELSET"] } else { &["ELSET", "GENERATE"] })?;
                let name = named(block.required(k)?, line)?;
                let name = name_entry(&mut names, &name, line)?;
                if k == "NSET" && block.value("ELSET").is_some() {
                    if block.params.contains_key("GENERATE") || !block.rows.is_empty() {
                        return Err(error(line, "NSET from ELSET has no data or GENERATE"));
                    }
                    node_from_element_sets.push((name, key(block.required("ELSET")?, line)?, line));
                    continue;
                }
                let raw = if k == "NSET" { nsets.entry(name).or_default() } else { elsets.entry(name).or_default() };
                raw.line = line;
                for (index, row) in block.rows.iter().enumerate() {
                    check_work(index)?;
                    let f = row_fields(row.text, row.line)?;
                    if block.params.contains_key("GENERATE") {
                        if f.len() < 2 || f.len() > 3 {
                            return Err(error(row.line, "GENERATE needs first,last,optional increment"));
                        }
                        let start = label(f.first().map(String::as_str).unwrap_or_default(), row.line)?;
                        let end = label(f.get(1).map(String::as_str).unwrap_or_default(), row.line)?;
                        let increment = f
                            .get(2)
                            .map(|s| {
                                let increment = s.parse::<u32>().map_err(|_| error(row.line, format!("invalid GENERATE increment `{s}`")))?;
                                if increment == 0 {
                                    return Err(error(row.line, "GENERATE increment must not be zero"));
                                }
                                if increment > fieldcraft_model::MAX_LABEL {
                                    return Err(error(row.line, format!("GENERATE increment exceeds {}", fieldcraft_model::MAX_LABEL)));
                                }
                                Ok(increment)
                            })
                            .transpose()?
                            .unwrap_or(1);
                        if end < start || (end - start) % increment != 0 {
                            return Err(error(row.line, "GENERATE needs an ascending exactly divisible range"));
                        }
                        let count = u64::from((end - start) / increment) + 1;
                        if count > member_limit.saturating_sub(budget) as u64 {
                            return Err(error(row.line, "GENERATE exceeds set member limit"));
                        }
                        for i in 0..count {
                            append_member(
                                raw,
                                Member::Label((u64::from(start) + i * u64::from(increment)) as u32, row.line),
                                &mut budget,
                                member_limit,
                                row.line,
                            )?;
                        }
                    } else {
                        for value in f {
                            let member = if value.bytes().next().is_some_and(|c| c.is_ascii_digit() || c == b'-' || c == b'+') {
                                Member::Label(label(&value, row.line)?, row.line)
                            } else {
                                Member::Ref(key(&value, row.line)?, row.line)
                            };
                            append_member(raw, member, &mut budget, member_limit, row.line)?;
                        }
                    }
                }
            }
            "SURFACE" => {
                block.only(&["TYPE", "NAME"])?;
                if block.value("TYPE").is_some_and(|t| canonical(t) != "ELEMENT") {
                    unknown_count += 1;
                    let record = Unknown { keyword: k.to_string(), line };
                    unknown_all.push(record.clone());
                    if unknown.len() < MAX_UNKNOWN_SHOWN {
                        unknown.push(record);
                    }
                    if surface_warnings < MAX_UNKNOWN_SHOWN {
                        surface_warnings += 1;
                        warnings.push(format!(
                            "line {line}: *SURFACE TYPE={} is unread; only element-based surfaces are imported",
                            block.value("TYPE").unwrap_or_default()
                        ));
                    }
                    continue;
                }
                let name = named(block.required("NAME")?, line)?;
                name_entry(&mut names, &name, line)?;
                let mut rows = Vec::new();
                for (index, row) in block.rows.iter().enumerate() {
                    check_work(index)?;
                    let f = row_fields(row.text, row.line)?;
                    if f.len() != 2 {
                        return Err(error(row.line, "an element surface needs an element/set and face identifier"));
                    }
                    rows.push((f.first().cloned().unwrap_or_default(), canonical(f.get(1).map(String::as_str).unwrap_or_default()), row.line));
                }
                surfaces.push(Surface { name, line, rows });
            }
            "MATERIAL" => {
                block.only(&["NAME"])?;
                if !block.rows.is_empty() {
                    return Err(error(line, "*MATERIAL has no data lines"));
                }
                let name = named(block.required("NAME")?, line)?;
                let name = name_entry(&mut mat_names, &name, line)?;
                if materials.insert(name.clone(), (Material::default(), line)).is_some() {
                    return Err(error(line, "duplicate material"));
                }
                material = Some(name.clone());
                last_material = Some(name);
            }
            "ELASTIC" | "DENSITY" => {
                let name = material.as_ref().ok_or_else(|| error(line, format!("*{k} outside a supported *MATERIAL block")))?;
                block.only(if k == "ELASTIC" { &["TYPE"] } else { &[] })?;
                let v = values(block)?;
                let m = materials.get_mut(name).ok_or_else(|| error(line, "missing active material"))?;
                if k == "DENSITY" {
                    if v.len() != 1 || m.0.density.is_some() {
                        return Err(error(line, "constant *DENSITY needs exactly one value and one definition"));
                    }
                    m.0.density = Some(quantity(&units, Quantity::Density, v.first().copied().unwrap_or_default(), line)?);
                } else {
                    if m.0.elastic.is_some() {
                        return Err(error(line, "duplicate *ELASTIC"));
                    }
                    let typ = canonical(block.value("TYPE").unwrap_or("ISOTROPIC"));
                    m.0.elastic = Some(match typ.as_str() {
                        "ISOTROPIC" if v.len() == 2 => Elastic::Isotropic {
                            young: quantity(&units, Quantity::Pressure, v.first().copied().unwrap_or_default(), line)?,
                            poisson: v.get(1).copied().unwrap_or_default(),
                        },
                        "ENGINEERINGCONSTANTS" if v.len() == 9 => {
                            let mut young = [0.; 3];
                            let mut poisson = [0.; 3];
                            let mut shear = [0.; 3];
                            for i in 0..3 {
                                if let Some(x) = young.get_mut(i) {
                                    *x = quantity(&units, Quantity::Pressure, v.get(i).copied().unwrap_or_default(), line)?;
                                }
                                if let Some(x) = poisson.get_mut(i) {
                                    *x = v.get(i + 3).copied().unwrap_or_default();
                                }
                                if let Some(x) = shear.get_mut(i) {
                                    *x = quantity(&units, Quantity::Pressure, v.get(i + 6).copied().unwrap_or_default(), line)?;
                                }
                            }
                            Elastic::EngineeringConstants { young, poisson, shear }
                        }
                        _ => return Err(error(line, format!("unsupported or incomplete constant *ELASTIC TYPE={typ}"))),
                    });
                }
            }
            "SOLIDSECTION" | "SHELLSECTION" | "BEAMSECTION" => {
                block.only(match k {
                    "SHELLSECTION" => &["ELSET", "MATERIAL", "OFFSET"],
                    "BEAMSECTION" => &["ELSET", "MATERIAL", "SECTION"],
                    _ => &["ELSET", "MATERIAL", "REFNODE"],
                })?;
                let set = key(block.required("ELSET")?, line)?;
                let material = key(block.required("MATERIAL")?, line)?;
                sections.push(SectionRecord { set, material, keyword: k.to_string(), params: block.params.clone(), values: values(block)?, line });
            }
            "HYPERELASTIC" => {
                // Only the writer's three compressible forms are read; anything else stays unread
                // with its reason (`hyperelastic`), so reading hyperelasticity never fails a deck.
                let outcome = match &material {
                    None => Err("*HYPERELASTIC outside a supported *MATERIAL block".to_string()),
                    Some(name) if hyperelastic_lines.contains_key(name) => Err("a second *HYPERELASTIC in one material".to_string()),
                    Some(name) => {
                        hyperelastic_lines.insert(name.clone(), line);
                        hyperelastic::read(block, &units)?.map(|pair| (name.clone(), pair))
                    }
                };
                match outcome {
                    Ok((name, pair)) => {
                        hyperelastic_parsed.insert(name, pair);
                    }
                    Err(reason) => {
                        unknown_count += 1;
                        let record = Unknown { keyword: k.to_string(), line };
                        unknown_all.push(record.clone());
                        if unknown.len() < MAX_UNKNOWN_SHOWN {
                            unknown.push(record);
                        }
                        push_hyperelastic_warning(&mut hyperelastic_warnings, line, format!("line {line}: {reason}; *HYPERELASTIC is unread"));
                    }
                }
            }
            "PLASTIC" => {
                // Only a form the model holds exactly is read; anything else stays unread with
                // its reason (`plastic`), so reading plasticity never fails a deck.
                if block.params.contains_key("RATE")
                    && let Some(name) = material.as_ref().or(last_material.as_ref())
                {
                    plastic_modifiers.entry(name.clone()).or_insert(("*PLASTIC, RATE", line));
                }
                let outcome = match &material {
                    None => Err("*PLASTIC outside a supported *MATERIAL block".to_string()),
                    Some(name) if plastic_lines.contains_key(name) => Err("a second *PLASTIC in one material".to_string()),
                    Some(name) => {
                        plastic_lines.insert(name.clone(), line);
                        plastic::read(block, &units)?.map(|p| (name.clone(), p))
                    }
                };
                match outcome {
                    Ok((name, p)) => {
                        let m = materials.get_mut(&name).ok_or_else(|| error(line, "missing active material"))?;
                        m.0.plastic = Some(p);
                    }
                    Err(reason) => {
                        unknown_count += 1;
                        let record = Unknown { keyword: k.to_string(), line };
                        unknown_all.push(record.clone());
                        if unknown.len() < MAX_UNKNOWN_SHOWN {
                            unknown.push(record);
                        }
                        if plastic_warnings < MAX_UNKNOWN_SHOWN {
                            plastic_warnings += 1;
                            warnings.push(format!("line {line}: {reason}; *PLASTIC is unread"));
                        }
                    }
                }
            }
            _ => {
                if let Some(name) = material.as_ref().or(last_material.as_ref()) {
                    let label = match k {
                        "RATEDEPENDENT" => Some("*RATE DEPENDENT"),
                        "POTENTIAL" => Some("*POTENTIAL"),
                        _ => None,
                    };
                    if let Some(label) = label {
                        plastic_modifiers.entry(name.clone()).or_insert((label, line));
                    }
                }
                unknown_count += 1;
                let record = Unknown { keyword: k.to_string(), line };
                unknown_all.push(record.clone());
                if unknown.len() < MAX_UNKNOWN_SHOWN {
                    unknown.push(record);
                }
            }
        }
    }
    if let Some(line) = history {
        return Err(error(line, "*STEP has no matching *END STEP; history is not imported"));
    }
    let mut types = BTreeMap::new();
    for (index, e) in elements.into_iter().enumerate() {
        check_work(index)?;
        let nodes: Vec<u32> = super::node_order(e.typ.kind).iter().filter_map(|&i| e.nodes.get(i).copied()).collect();
        model.set_element(e.label, e.typ.kind, nodes).map_err(|err| error(e.line, err.to_string()))?;
        types.insert(e.label, (e.typ, e.line));
    }
    // Hyperelasticity and plasticity unread at this point join the report in line order, sorted
    // once below.
    let mut material_unread = Vec::new();
    for (name, (mut m, line)) in materials {
        progress::check()?;
        let spelling = mat_names.get(&name).ok_or_else(|| error(line, "missing material spelling"))?;
        if let Some((elastic, hyper)) = hyperelastic_parsed.remove(&name) {
            let reason = if m.elastic.is_some() {
                Some(format!("hyperelasticity of material `{spelling}` cannot be combined with *ELASTIC"))
            } else if plastic_lines.contains_key(&name) {
                Some(format!("hyperelasticity of material `{spelling}` cannot be combined with *PLASTIC"))
            } else {
                Material { elastic: Some(elastic), hyperelastic: Some(hyper), ..Material::default() }
                    .validate()
                    .err()
                    .map(|e| format!("hyperelasticity of material `{spelling}`: {e}"))
            };
            if let Some(reason) = reason {
                let at = hyperelastic_lines.get(&name).copied().ok_or_else(|| error(line, "missing *HYPERELASTIC line"))?;
                material_unread.push(Unknown { keyword: "HYPERELASTIC".into(), line: at });
                unknown_count += 1;
                push_hyperelastic_warning(&mut hyperelastic_warnings, at, format!("line {at}: {reason}; *HYPERELASTIC is unread"));
            } else {
                m.elastic = Some(elastic);
                m.hyperelastic = Some(hyper);
            }
        }
        // The model's von Mises plasticity is built on isotropic elastic constants and has no rate
        // dependence or anisotropic yield potential; without those invariants the `*PLASTIC` stays
        // unread rather than failing the material or guessing.
        if m.plastic.is_some() {
            let reason = if !matches!(m.elastic, Some(Elastic::Isotropic { .. })) {
                Some(format!("plasticity of material `{spelling}` needs isotropic *ELASTIC constants"))
            } else if let Some((modifier, mod_line)) = plastic_modifiers.get(&name) {
                Some(format!("plasticity of material `{spelling}` is modified by {modifier} at line {mod_line}"))
            } else {
                None
            };
            if let Some(reason) = reason {
                m.plastic = None;
                let at = plastic_lines.get(&name).copied().ok_or_else(|| error(line, "missing *PLASTIC line"))?;
                material_unread.push(Unknown { keyword: "PLASTIC".into(), line: at });
                unknown_count += 1;
                if plastic_warnings < MAX_UNKNOWN_SHOWN {
                    plastic_warnings += 1;
                    warnings.push(format!("line {at}: {reason}; *PLASTIC is unread"));
                }
            }
        }
        model.add_material(spelling, m).map_err(|e| error(line, e.to_string()))?;
    }
    warnings.extend(hyperelastic_warnings.into_values());
    if !material_unread.is_empty() {
        unknown_all.append(&mut material_unread);
        unknown_all.sort_by_key(|u| u.line);
        unknown = unknown_all.iter().take(MAX_UNKNOWN_SHOWN).cloned().collect();
    }
    let mut work = 0usize;
    let mut expanded_elements = BTreeMap::new();
    let mut active = BTreeSet::new();
    for (name, raw) in &elsets {
        let labels = expand(name, &elsets, &mut expanded_elements, &mut active, 0, &mut work, member_limit, raw.line)?;
        for (index, l) in labels.iter().enumerate() {
            check_work(index)?;
            if model.element(*l).is_none() {
                return Err(error(raw.line, format!("element set `{name}` names missing element {l}")));
            }
        }
    }
    for (name, elset, line) in node_from_element_sets {
        progress::check()?;
        let elements = expanded_elements.get(&elset).ok_or_else(|| error(line, format!("missing element set `{elset}`")))?;
        let raw = nsets.entry(name).or_default();
        raw.line = line;
        for l in elements {
            if let Some(e) = model.element(*l) {
                for n in &e.nodes {
                    append_member(raw, Member::Label(*n, line), &mut budget, member_limit, line)?;
                }
            }
        }
    }
    let mut expanded_nodes = BTreeMap::new();
    for (name, raw) in &nsets {
        let labels = expand(name, &nsets, &mut expanded_nodes, &mut active, 0, &mut work, member_limit, raw.line)?;
        for (index, l) in labels.iter().enumerate() {
            check_work(index)?;
            if model.node(*l).is_none() {
                return Err(error(raw.line, format!("node set `{name}` names missing node {l}")));
            }
        }
    }
    let mut reference_sets = BTreeMap::new();
    let reference_by_line = reference_nodes(&mut model, &sections, &types, &expanded_elements, &mut expanded_nodes, &mut reference_sets, &surfaces)?;
    let mut sets: BTreeMap<String, Set> = BTreeMap::new();
    for (name, labels) in &expanded_nodes {
        progress::check()?;
        sets.entry(name.clone()).or_default().nodes = labels.clone();
    }
    for (name, labels) in &expanded_elements {
        progress::check()?;
        sets.entry(name.clone()).or_default().elements = labels.clone();
    }
    for surface in surfaces {
        progress::check()?;
        let name = surface.name.to_ascii_uppercase();
        let set = sets.entry(name).or_default();
        for (target, face, line) in surface.rows {
            progress::check()?;
            let labels = if target.bytes().next().is_some_and(|c| c.is_ascii_digit()) {
                vec![label(&target, line)?]
            } else {
                expanded_elements
                    .get(&key(&target, line)?)
                    .cloned()
                    .ok_or_else(|| error(line, format!("surface `{}` names missing element set `{target}`", surface.name)))?
            };
            budget = budget.saturating_add(labels.len());
            if budget > member_limit {
                return Err(error(line, "surface expansion limit reached"));
            }
            for (index, l) in labels.into_iter().enumerate() {
                check_work(index)?;
                let (typ, _) = types.get(&l).ok_or_else(|| error(line, format!("surface `{}` names missing element {l}", surface.name)))?;
                let shell = typ.family == Family::Shell;
                let id = if shell {
                    match face.as_str() {
                        "SPOS" => 1,
                        "SNEG" => 2,
                        _ => return Err(error(line, "shell surfaces need SPOS or SNEG")),
                    }
                } else {
                    face.strip_prefix('S')
                        .and_then(|v| v.parse::<u8>().ok())
                        .filter(|v| *v > 0)
                        .ok_or_else(|| error(line, format!("invalid surface face `{face}`")))?
                };
                let valid = if matches!(typ.family, Family::Stress | Family::Strain | Family::GeneralizedStrain | Family::Axis) {
                    if super::edge_id(typ.kind, id).is_some() {
                        set.edges.push(ElementEdge { element: l, edge: id });
                        true
                    } else {
                        false
                    }
                } else if super::face_id(typ.kind, id).is_some() {
                    set.faces.push(ElementFace { element: l, face: id });
                    true
                } else {
                    false
                };
                if !valid {
                    return Err(error(line, format!("element {l} has no face/edge `{face}`")));
                }
            }
        }
        if set.is_empty() {
            return Err(error(surface.line, format!("empty surface `{}`", surface.name)));
        }
    }
    let transforms = transform_targets.into_iter().map(|(line, target)| TransformRecord { line, target }).collect();
    for (name, set) in sets {
        progress::check()?;
        let spelling = names.get(&name).ok_or_else(|| error(1, "missing set spelling"))?;
        model.add_set(spelling, set).map_err(|e| error(1, e.to_string()))?;
    }
    let mut has_planar = false;
    let mut assigned = BTreeMap::new();
    for section in sections {
        progress::check()?;
        let line = section.line;
        let labels = expanded_elements
            .get(&section.set)
            .filter(|l| !l.is_empty())
            .ok_or_else(|| error(line, format!("section names missing/empty element set `{}`", section.set)))?;
        let mut typ = None;
        for (index, label) in labels.iter().enumerate() {
            check_work(index)?;
            if let Some(previous) = assigned.insert(*label, line) {
                return Err(error(line, format!("element {label} has overlapping section assignments (previous line {previous})")));
            }
            let (current, _) = types.get(label).ok_or_else(|| error(line, format!("section names missing element {label}")))?;
            if typ.is_some_and(|old: Type| old.family != current.family || old.formulation != current.formulation) {
                return Err(error(line, format!("section on `{}` mixes element types/formulations", section.set)));
            }
            typ = Some(*current);
        }
        let typ = typ.ok_or_else(|| error(line, "section has no elements"))?;
        if matches!(typ.family, Family::Stress | Family::Strain | Family::GeneralizedStrain | Family::Axis | Family::AxisymmetricShell) {
            has_planar = true;
        }
        let kind = section_kind(&section, typ, &units)?;
        let reference_point = reference_by_line.get(&line).cloned();
        let material = mat_names
            .get(&section.material)
            .filter(|name| model.material(name).is_some())
            .ok_or_else(|| error(line, format!("section names missing material `{}`", section.material)))?;
        let set = names.get(&section.set).ok_or_else(|| error(line, "missing section set spelling"))?;
        let name = format!("Section{}", model.sections().len() + 1);
        model
            .add_section(&name, Section { set: set.clone(), material: material.clone(), kind, formulation: typ.formulation, reference_point })
            .map_err(|e| error(line, e.to_string()))?;
    }
    let mut unassigned = 0usize;
    for (index, (label, (typ, line))) in types.iter().enumerate() {
        check_work(index)?;
        if !has_planar && typ.family == Family::PlanarRod {
            return Err(error(
                *line,
                "T2D trusses without a planar continuum section cannot retain their 2D constraint in this model; import refused",
            ));
        }
        if has_planar && typ.family == Family::Rod {
            return Err(error(*line, "T3D trusses with a planar continuum would gain a different global constraint; import refused"));
        }
        if !has_planar && typ.family == Family::PlanarBeam {
            return Err(error(*line, "B21 beams without a planar continuum section cannot retain their 2D constraint in this model; import refused"));
        }
        if has_planar && typ.family == Family::Beam {
            return Err(error(*line, "B31 and B33 beams with a planar continuum would gain a different global constraint; import refused"));
        }
        unassigned += usize::from(!assigned.contains_key(label));
    }
    progress::check()?;
    if unassigned != 0 {
        warnings.push(format!(
            "{unassigned} mesh elements have no section: their input family/formulation is not stored on the mesh element. Assign compatible sections before analysis; reduced/hybrid/shell/plane context is not retained without them."
        ));
    }
    Ok(Read { model, unknown, unknown_all, unknown_count, warnings, transforms, reference_sets })
}

/// Generalized plane strain reference nodes. Each `*SOLID SECTION` of such elements names its
/// reference node by label or by a one-node set. The node leaves the mesh and becomes the
/// reference point `RP<label>` at its coordinates. Any node set holding reference nodes keeps only
/// its mesh nodes (or is removed from `expanded_nodes` when empty of mesh nodes), while
/// `reference_sets` records the reference nodes each set held so history rows on that set reach
/// those reference points as well. Returns each such section's point name by its line.
fn reference_nodes(
    model: &mut Model,
    sections: &[SectionRecord],
    types: &BTreeMap<u32, (Type, usize)>,
    expanded_elements: &BTreeMap<String, Vec<u32>>,
    expanded_nodes: &mut BTreeMap<String, Vec<u32>>,
    reference_sets: &mut BTreeMap<String, Vec<u32>>,
    surfaces: &[Surface],
) -> Result<BTreeMap<usize, String>> {
    let mut points: BTreeMap<u32, (String, [f64; 3], usize)> = BTreeMap::new();
    let mut by_line = BTreeMap::new();
    for section in sections.iter().filter(|s| s.keyword == "SOLIDSECTION") {
        progress::check()?;
        let line = section.line;
        let first = expanded_elements.get(&section.set).and_then(|labels| labels.first());
        let Some(typ) = first.and_then(|l| types.get(l)).map(|(t, _)| *t) else { continue };
        if typ.family != Family::GeneralizedStrain {
            continue;
        }
        let value = section
            .params
            .get("REFNODE")
            .and_then(|v| v.as_deref())
            .ok_or_else(|| error(line, "*SOLID SECTION of generalized plane strain elements needs REF NODE="))?;
        let node = if value.bytes().next().is_some_and(|c| c.is_ascii_digit()) {
            label(value, line)?
        } else {
            match expanded_nodes.get(&key(value, line)?).map(Vec::as_slice) {
                Some([only]) => *only,
                Some(_) => return Err(error(line, format!("REF NODE node set `{value}` must hold exactly one node"))),
                None => return Err(error(line, format!("REF NODE names missing node set `{value}`"))),
            }
        };
        let xyz = model.node(node).ok_or_else(|| error(line, format!("reference node {node} is not a node of the model")))?.xyz;
        let name = format!("RP{node}");
        by_line.insert(line, name.clone());
        points.entry(node).or_insert((name, xyz, line));
    }
    let mut empty = Vec::new();
    for (name, nodes) in expanded_nodes.iter_mut() {
        let refs: Vec<u32> = nodes.iter().copied().filter(|n| points.contains_key(n)).collect();
        let Some(line) = refs.first().and_then(|n| points.get(n)).map(|(_, _, line)| *line) else { continue };
        if expanded_elements.contains_key(name) || surfaces.iter().any(|s| s.name.eq_ignore_ascii_case(name)) {
            return Err(error(line, format!("reference node set `{name}` also names elements or a surface")));
        }
        nodes.retain(|n| !points.contains_key(n));
        reference_sets.insert(name.clone(), refs);
        if nodes.is_empty() {
            empty.push(name.clone());
        }
    }
    for name in &empty {
        expanded_nodes.remove(name);
    }
    for (node, (_, _, line)) in &points {
        model.remove_node(*node).map_err(|e| error(*line, format!("generalized plane strain reference node {node} cannot leave the mesh: {e}")))?;
    }
    for (node, (name, xyz, line)) in points {
        model.add_reference_point(&name, ReferencePoint { xyz, label: node }).map_err(|e| error(line, e.to_string()))?;
    }
    Ok(by_line)
}

/// The point count of a shell's `*SHELL SECTION` data: an integer in 1..=MAX_SHELL_POINTS, five
/// when absent (the Abaqus default).
fn shell_points(values: &[f64], line: usize) -> Result<u32> {
    let points = values.get(1).copied().unwrap_or(DEFAULT_SHELL_POINTS);
    if points.fract() != 0.0 || points < 1.0 || points > f64::from(fieldcraft_model::sections::MAX_SHELL_POINTS) {
        return Err(error(line, "invalid shell integration point count"));
    }
    Ok(points as u32)
}

fn section_kind(raw: &SectionRecord, typ: Type, units: &DisplaySystem) -> Result<SectionKind> {
    let v = &raw.values;
    let line = raw.line;
    let len = |value: f64| quantity(units, Quantity::Length, value, line);
    if raw.keyword == "SHELLSECTION" && typ.family == Family::AxisymmetricShell {
        if v.is_empty() || v.len() > 2 {
            return Err(error(line, "*SHELL SECTION of axisymmetric shells needs the thickness and optional point count"));
        }
        // Simpson's rule (the default and the only rule read) needs an odd count of at least three
        // (`*SHELL SECTION` data line); only then does it give the closed-form section's resultants.
        let points = shell_points(v, line)?;
        if points < 3 || points.is_multiple_of(2) {
            return Err(error(line, "an axisymmetric shell's Simpson point count must be odd and at least 3"));
        }
        if raw.params.get("OFFSET").and_then(|x| x.as_deref()).map(|x| number(x, line)).transpose()?.unwrap_or_default() != 0.0 {
            return Err(error(line, "an axisymmetric shell's nodes are its mid-surface; OFFSET is not read"));
        }
        return Ok(SectionKind::AxisymmetricShell { thickness: len(v.first().copied().unwrap_or_default())? });
    }
    if raw.keyword == "SOLIDSECTION" && typ.family == Family::GeneralizedStrain {
        if v.len() > 3 {
            return Err(error(line, "generalized plane strain *SOLID SECTION takes at most three values: length, initial angles"));
        }
        if v.iter().skip(1).any(|angle| *angle != 0.0) {
            return Err(error(line, "initial rotations of the bounding planes (REF NODE data) are not supported: the model starts them parallel"));
        }
        let thickness = len(v.first().copied().unwrap_or(DEFAULT_GPS_LENGTH))?;
        return Ok(SectionKind::GeneralizedPlaneStrain { thickness });
    }
    if raw.keyword == "BEAMSECTION" {
        if !matches!(typ.family, Family::Beam | Family::PlanarBeam) {
            return Err(error(line, "*BEAM SECTION needs B31, B33 or B21 elements"));
        }
        let shape = canonical(raw.params.get("SECTION").and_then(|v| v.as_deref()).ok_or_else(|| error(line, "*BEAM SECTION needs SECTION="))?);
        let count = match shape.as_str() {
            "RECT" | "PIPE" => 2,
            "CIRC" => 1,
            "I" => 7,
            "BOX" => 6,
            _ => return Err(error(line, format!("unsupported beam section {shape}"))),
        };
        if v.len() != count && v.len() != count + 3 {
            return Err(error(line, "beam section needs geometric data and an optional three-component orientation"));
        }
        let mut dims = Vec::new();
        for x in v.iter().take(count) {
            dims.push(len(*x)?);
        }
        let at = |i| dims.get(i).copied().unwrap_or_default();
        let profile = match shape.as_str() {
            "RECT" => BeamProfile::Rectangle { width: at(0), height: at(1) },
            "PIPE" => BeamProfile::Pipe { radius: at(0), thickness: at(1) },
            "CIRC" => BeamProfile::Circle { radius: at(0) },
            "I" => {
                if v.first().copied().unwrap_or_default() != v.get(1).copied().unwrap_or_default() / 2.0 || at(2) != at(3) || at(4) != at(5) {
                    return Err(error(line, "only centred doubly symmetric I profiles are supported"));
                }
                BeamProfile::I { height: at(1), width: at(2), flange: at(4), web: at(6) }
            }
            _ => {
                if dims.iter().skip(3).any(|x| *x != at(2)) {
                    return Err(error(line, "only equal-thickness BOX profiles are supported"));
                }
                BeamProfile::Box { width: at(0), height: at(1), thickness: at(2) }
            }
        };
        let orientation = if v.len() == count {
            [0., 0., -1.]
        } else {
            [v.get(count).copied().unwrap_or_default(), v.get(count + 1).copied().unwrap_or_default(), v.get(count + 2).copied().unwrap_or_default()]
        };
        return Ok(SectionKind::Beam { profile, orientation });
    }
    if raw.keyword == "SHELLSECTION" {
        if typ.family != Family::Shell || v.is_empty() || v.len() > 2 {
            return Err(error(line, "*SHELL SECTION needs shell elements, thickness and optional point count"));
        }
        let points = shell_points(v, line)?;
        let offset = raw.params.get("OFFSET").and_then(|x| x.as_deref()).map(|x| number(x, line)).transpose()?.unwrap_or_default();
        return Ok(SectionKind::Shell { thickness: len(v.first().copied().unwrap_or_default())?, offset, points });
    }
    if matches!(typ.family, Family::Beam | Family::PlanarBeam | Family::Shell | Family::AxisymmetricShell) {
        return Err(error(line, "*SOLID SECTION does not match these elements"));
    }
    if v.len() > 1 {
        return Err(error(line, "constant *SOLID SECTION accepts at most one attribute"));
    }
    let attribute = v.first().copied().unwrap_or(1.0);
    let amount = match typ.family {
        Family::Stress | Family::Strain => len(attribute)?,
        Family::Rod | Family::PlanarRod => quantity(units, Quantity::Area, attribute, line)?,
        _ => attribute,
    };
    Ok(typ.section(amount))
}

#[cfg(test)]
mod hyperelastic_tests;
#[cfg(test)]
mod plastic_tests;
#[cfg(test)]
mod tests;
