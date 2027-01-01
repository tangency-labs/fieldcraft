//! Surface-based `*COUPLING` (`*KINEMATIC` and `*DISTRIBUTING`) and `*SURFACE, TYPE=NODE`
//! import, designed from the public Abaqus keyword reference.
//!
//! Format sources (Dassault Systèmes):
//! - *Abaqus Keywords Reference Guide*, `*COUPLING` (`CONSTRAINT NAME`, `REF NODE`, `SURFACE`;
//!   `ORIENTATION` and `INFLUENCE RADIUS` are not supported yet), `*KINEMATIC`, `*DISTRIBUTING`
//!   (`WEIGHTING METHOD=UNIFORM`, the default), and `*SURFACE` (`TYPE=NODE`, `NAME`; optional
//!   nodal weight factor, defaulting to `0.0` in Abaqus/Standard when omitted).
//! - *Abaqus Analysis User's Guide*, "Coupling constraints" (kinematic and distributing coupling
//!   definitions; DOF ranges `first, last` with omitted data defaulting to `1..=6`; `*DISTRIBUTING`
//!   requires translations `1..=3` whenever any rotation `4..=6` is coupled).
//!
//! What is imported:
//! - `*COUPLING` immediately followed by `*KINEMATIC` or `*DISTRIBUTING` (`WEIGHTING METHOD=UNIFORM`
//!   or omitted).
//! - `REF NODE=` naming a node label or one-node `*NSET` that is not used by any element, not
//!   already a coupled surface node, and not in a set that also names elements or a surface; the
//!   node leaves `model.nodes()` and becomes `ReferencePoint` `RP<label>` (reusing an existing
//!   reference point when shared with a generalized plane strain section or an earlier coupling).
//! - `SURFACE=` naming an element-based surface (`*SURFACE, TYPE=ELEMENT`) or a node-based
//!   surface (`*SURFACE, TYPE=NODE`):
//!   - For `*KINEMATIC`, any non-empty DOF subset of `1..=6` is imported; non-negative weights on a
//!     node-based surface are ignored (negative weights stay unread).
//!   - For `*DISTRIBUTING`, translations `1..=3` must all be coupled (alongside any subset of
//!     rotations `4..=6`), matching FieldCraft's writer (Abaqus requires `1..=3` whenever a
//!     rotation is coupled; FieldCraft requires `1..=3` on every distributing coupling). An
//!     element-based surface with faces is imported directly (rejecting off-face nodes/elements and
//!     2D edge-only surfaces into the unread report). A node-based surface is matched first against
//!     existing element-based surfaces' consistent nodal weights `∫ Nᵢ dA` (recovering the writer's
//!     quadratic corner negative weights and omitted zero-weight nodes on round-trip), and
//!     otherwise imported as a node-only set only when all weights are explicitly given, strictly
//!     positive and equal.
//!
//! Everything else stays unread in `Read::unknown` with a line-numbered warning and never fails
//! the flat model import.

use super::lex::{Block, canonical, error, unquote};
use super::{Limits, MAX_UNKNOWN_SHOWN, Unknown, check_work, key, label, named, number, quantity, row_fields};
use crate::Result;
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{Coupling, CouplingKind, DisplaySystem, Dofs, Model, ReferencePoint, Set};
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

/// Longest identifier Abaqus accepts for a surface name (Abaqus Keywords Reference Guide,
/// "Input syntax rules"). `abaqus::write` emits up to `MAX_NAME_LEN + 6` characters for
/// `<coupling>-nodes` node surfaces, so node-surface lookup accepts up to 80 characters while new
/// model sets still enforce [`fieldcraft_model::MAX_NAME_LEN`].
const MAX_ABAQUS_SURFACE_NAME: usize = 80;

/// Multiplier on `f64::EPSILON` when comparing a node surface's weights against `∫ Nᵢ dA` of an
/// element-based surface.
///
/// The writer scales coordinates via `crate::express` (`|δx| ≤ u r_f` per component, where
/// `u = ε / 2 = 2^-53` is IEEE-754 binary64 unit roundoff and `f64::EPSILON == 2u`), integrates
/// `∫ Nᵢ dA` in [`fieldcraft_model::nodal::integrate_face`] (`m ≤ 8` nodes, `q ≤ 9` Gauss points),
/// and formats each coordinate and weight with shortest-roundtrip `f64` (`{v:?}`, zero extra error).
/// On import, `quantity` scales coordinates (`≤ u r_f`) and weights (`≤ u |w|`) back to SI and
/// integrates again. Applying forward error analysis (Higham, N. J., *Accuracy and Stability of
/// Numerical Algorithms*, 2nd ed., 2002, §3.1 eq. (3.5) and §4.2 eq. (4.3)) on a face `f` with
/// maximum coordinate magnitude `r_f` and bounding extent `d_f`:
/// - Coordinate-offset term (`u r_f d_f`): write+read scaling contributes `2u r_f`; each `m`-term
///   tangent sum `∂x/∂ξ`, `∂x/∂η` contributes `≤ m u r_f` per side (`2·8u = 16u` for `m = 8`),
///   giving `18u r_f` per tangent component; across two tangents and two products per cross-product
///   component that is `72u`, and `√3 · 72u ≈ 125u ≈ 62.4ε` for the Euclidean norm (flat `quad8`
///   measured L1 sensitivity is `≈ 2.1 · (2 + m) u ≈ 10.4ε`).
/// - Area term (`u A_f`): cross product (`2u`), Euclidean norm (`4u`, 3 muls + 2 adds + sqrt),
///   quadrature weight (`1u`), and `q ≤ 9` Gauss-point sum (`9u`) give `16u` per side (`32u`
///   writer+reader), plus `1u` weight scaling and `~9u` (`≤ 1e-15 ≈ 4.5ε`) from the 15-digit
///   6-point triangle constants (Dunavant, D. A., *Int. J. Numer. Meth. Eng.* 21:1129–1148, 1985),
///   totalling `≈ 42u = 21ε`.
///
/// Rounding the `62.4ε` vector-norm bound up to the next power of two gives `128.0` (`2^7`), a
/// `~2×` margin on that bound and `> 5×` on the `u A_f` term.
const WEIGHT_MATCH_EPSILONS: f64 = 128.0;

/// A parsed `*SURFACE, TYPE=NODE` block before coupling resolution.
pub(super) struct RawNodeSurface {
    pub line: usize,
    pub name: Option<(String, String)>,
    pub rows: Vec<(String, Option<f64>, usize)>,
    pub error: Option<String>,
}

struct NodeSurface {
    line: usize,
    spelling: String,
    nodes: BTreeMap<u32, Option<f64>>,
    duplicate_node: Option<u32>,
    first_negative: Option<(u32, f64)>,
    single_nset: Option<(String, String)>,
    error: Option<String>,
    materialized_set: Option<String>,
    consumed: bool,
}

struct CachedSurfaceWeights {
    weights: BTreeMap<u32, f64>,
    area: f64,
    abs_weight_sum: f64,
    tol: f64,
    min_nonzero_weight: f64,
    has_off_face_nodes: bool,
}

enum SurfacePlan {
    Reuse(String),
    CreateNodeSet { name: String, upper: String, nodes: Vec<u32> },
}

enum RefPointPlan {
    Reuse(String),
    Create { name: String, node: u32, xyz: [f64; 3], with_node: Vec<(String, Set)> },
}

/// Validate an Abaqus surface identifier (up to [`MAX_ABAQUS_SURFACE_NAME`] ASCII characters,
/// matching FieldCraft's character rule).
fn surface_name(raw: &str, line: usize) -> std::result::Result<String, String> {
    let name = unquote(raw, line).map_err(|e| e.to_string())?;
    let mut chars = name.chars();
    let ok = !name.is_empty()
        && name.len() <= MAX_ABAQUS_SURFACE_NAME
        && chars.next().is_some_and(|c| c.is_ascii_alphabetic())
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-');
    if ok {
        Ok(name)
    } else {
        fieldcraft_model::check_name("imported", &name).map_err(|e| e.to_string())?;
        Ok(name)
    }
}

fn looks_numeric(token: &str) -> bool {
    token.bytes().next().is_some_and(|c| c.is_ascii_digit() || c == b'-' || c == b'+')
}

/// Parse a `*SURFACE, TYPE=NODE` block without failing flat mesh import on malformed entries.
pub(super) fn parse_node_surface(block: &Block<'_>) -> Result<RawNodeSurface> {
    let line = block.line;
    let mut err: Option<String> = None;
    for (param, value) in &block.params {
        if !matches!(param.as_str(), "TYPE" | "NAME") {
            err = Some(format!("*SURFACE parameter {param} is not supported for TYPE=NODE"));
            break;
        }
        if value.as_ref().is_none_or(String::is_empty) {
            err = Some(format!("*SURFACE needs {param}=value, not a bare parameter"));
            break;
        }
    }
    let name = if err.is_none() {
        match block.value("NAME") {
            Some(raw) => match surface_name(raw, line) {
                Ok(spelling) => Some((spelling.to_ascii_uppercase(), spelling)),
                Err(reason) => {
                    err = Some(reason);
                    None
                }
            },
            None => {
                err = Some("*SURFACE needs NAME=".into());
                None
            }
        }
    } else {
        None
    };
    let mut rows = Vec::new();
    if err.is_none() {
        if block.rows.is_empty() {
            err = Some("empty *SURFACE TYPE=NODE".into());
        } else {
            for (index, row) in block.rows.iter().enumerate() {
                check_work(index)?;
                let f = match row_fields(row.text, row.line) {
                    Ok(f) => f,
                    Err(e) => {
                        err = Some(e.to_string());
                        break;
                    }
                };
                let Some(target) = f.first().cloned() else {
                    err = Some(format!("data line {}: *SURFACE TYPE=NODE expects node/set and optional weight", row.line));
                    break;
                };
                if f.len() > 2 {
                    err = Some(format!("data line {}: *SURFACE TYPE=NODE expects node/set and optional weight", row.line));
                    break;
                }
                if target.is_empty() {
                    err = Some(format!("data line {}: *SURFACE TYPE=NODE needs a node label or node set", row.line));
                    break;
                }
                let weight = if let Some(raw_w) = f.get(1) {
                    match number(raw_w, row.line) {
                        Ok(w) => Some(w),
                        Err(e) => {
                            err = Some(format!("data line {}: {e}", row.line));
                            break;
                        }
                    }
                } else {
                    None
                };
                rows.push((target, weight, row.line));
            }
        }
    }
    Ok(RawNodeSurface { line, name, rows, error: err })
}

struct Context<'a> {
    model: &'a mut Model,
    units: &'a DisplaySystem,
    names: &'a mut BTreeMap<String, String>,
    expanded_nodes: &'a BTreeMap<String, Vec<u32>>,
    expanded_elements: &'a BTreeMap<String, Vec<u32>>,
    reference_sets: &'a mut BTreeMap<String, Vec<u32>>,
    element_surface_names: &'a BTreeSet<String>,
    used_by_elements: &'a BTreeSet<u32>,
    rp_by_label: BTreeMap<u32, String>,
    sets_by_node: BTreeMap<u32, Vec<String>>,
    surface_weights_cache: BTreeMap<String, Option<CachedSurfaceWeights>>,
    slave_nodes: BTreeSet<u32>,
    coupling_names: BTreeMap<String, String>,
}

/// Resolve all `*SURFACE, TYPE=NODE` and `*COUPLING` (`*KINEMATIC`/`*DISTRIBUTING`) definitions
/// after mesh nodes, elements, sets, element surfaces, sections and CPEG reference points are
/// present in `model`.
pub(super) fn resolve(
    blocks: &[Block<'_>],
    raw_couplings: &[(usize, usize)],
    raw_node_surfaces: Vec<RawNodeSurface>,
    element_surface_names: &BTreeSet<String>,
    model: &mut Model,
    units: &DisplaySystem,
    names: &mut BTreeMap<String, String>,
    expanded_nodes: &BTreeMap<String, Vec<u32>>,
    expanded_elements: &BTreeMap<String, Vec<u32>>,
    reference_sets: &mut BTreeMap<String, Vec<u32>>,
    limits: Limits,
    budget: &mut usize,
    extra_unknown: &mut Vec<Unknown>,
    warnings: &mut Vec<String>,
    surface_warnings: &mut usize,
    coupling_warnings: &mut usize,
) -> Result<()> {
    let mut node_surfaces: BTreeMap<String, NodeSurface> = BTreeMap::new();
    let mut unread_surfaces: Vec<(usize, String)> = Vec::new();
    let mut duplicate_surfaces: BTreeSet<String> = BTreeSet::new();

    for raw in raw_node_surfaces {
        fieldcraft_model::progress::check()?;
        let Some((upper, spelling)) = raw.name else {
            unread_surfaces.push((raw.line, raw.error.unwrap_or_else(|| "only element-based surfaces are imported".into())));
            continue;
        };
        if element_surface_names.contains(&upper) || node_surfaces.contains_key(&upper) || duplicate_surfaces.contains(&upper) {
            duplicate_surfaces.insert(upper);
            unread_surfaces.push((raw.line, format!("duplicate *SURFACE `{spelling}`")));
            continue;
        }
        // Do not reject case-only overlap with an unrelated set name here: `abaqus::write` only
        // reserves names that own surfaces when emitting `<coupling>-nodes`, so a distributing or
        // single-NSET node surface that resolves to an existing set never creates a model set.
        // Model-set name collisions are checked in `plan_node_set`.
        if let Some(reason) = raw.error {
            node_surfaces.insert(
                upper,
                NodeSurface {
                    line: raw.line,
                    spelling,
                    nodes: BTreeMap::new(),
                    duplicate_node: None,
                    first_negative: None,
                    single_nset: None,
                    error: Some(reason),
                    materialized_set: None,
                    consumed: false,
                },
            );
            continue;
        }
        let mut nodes: BTreeMap<u32, Option<f64>> = BTreeMap::new();
        let mut duplicate_node: Option<u32> = None;
        let mut first_negative: Option<(u32, f64)> = None;
        let mut err: Option<String> = None;
        let single_nset = if raw.rows.len() == 1
            && let Some((target, _, row_line)) = raw.rows.first()
            && !looks_numeric(target)
            && let Ok(upper_ref) = key(target, *row_line)
            && let Some(orig) = names.get(&upper_ref)
        {
            Some((upper_ref, orig.clone()))
        } else {
            None
        };
        for (target, weight, row_line) in raw.rows {
            let labels = if looks_numeric(&target) {
                match label(&target, row_line) {
                    Ok(l) => vec![l],
                    Err(e) => {
                        err = Some(e.to_string());
                        break;
                    }
                }
            } else {
                let set_key = match key(&target, row_line) {
                    Ok(k) => k,
                    Err(e) => {
                        err = Some(e.to_string());
                        break;
                    }
                };
                // Check `reference_sets` even when `expanded_nodes` also holds the set: a mixed
                // set carrying a generalized plane strain reference node loses that node from
                // `expanded_nodes` earlier, so silently expanding only the mesh nodes would drop
                // the reference node from the coupling surface.
                if reference_sets.contains_key(&set_key) {
                    err = Some(format!("node surface `{spelling}` references reference point set `{target}`"));
                    break;
                }
                match expanded_nodes.get(&set_key) {
                    Some(labels) => labels.clone(),
                    None => {
                        err = Some(format!("node surface `{spelling}` names missing node set `{target}`"));
                        break;
                    }
                }
            };
            *budget = budget.saturating_add(labels.len());
            if *budget > limits.members {
                return Err(error(row_line, "surface expansion limit reached"));
            }
            for (index, l) in labels.into_iter().enumerate() {
                check_work(index)?;
                if first_negative.is_none()
                    && let Some(w) = weight
                    && w < 0.0
                {
                    first_negative = Some((l, w));
                }
                if nodes.insert(l, weight).is_some() && duplicate_node.is_none() {
                    duplicate_node = Some(l);
                }
            }
        }
        if err.is_none() && nodes.is_empty() {
            err = Some(format!("empty node surface `{spelling}`"));
        }
        node_surfaces.insert(
            upper,
            NodeSurface {
                line: raw.line,
                spelling,
                nodes,
                duplicate_node,
                first_negative,
                single_nset,
                error: err,
                materialized_set: None,
                consumed: false,
            },
        );
    }

    let mut used_by_elements = BTreeSet::new();
    let mut rp_by_label = BTreeMap::new();
    let mut sets_by_node: BTreeMap<u32, Vec<String>> = BTreeMap::new();
    let mut face_surface_names = Vec::new();
    if !raw_couplings.is_empty() {
        for (index, e) in model.elements().values().enumerate() {
            check_work(index)?;
            used_by_elements.extend(&e.nodes);
        }
        for (rp_name, rp) in model.reference_points() {
            rp_by_label.insert(rp.label, rp_name.clone());
        }
        for (set_name, set) in model.sets() {
            if !set.faces.is_empty() && set.edges.is_empty() {
                face_surface_names.push(set_name.clone());
            }
            for (index, &n) in set.nodes.iter().enumerate() {
                check_work(index)?;
                sets_by_node.entry(n).or_default().push(set_name.clone());
            }
        }
    }
    let mut ctx = Context {
        model,
        units,
        names,
        expanded_nodes,
        expanded_elements,
        reference_sets,
        element_surface_names,
        used_by_elements: &used_by_elements,
        rp_by_label,
        sets_by_node,
        surface_weights_cache: BTreeMap::new(),
        slave_nodes: BTreeSet::new(),
        coupling_names: BTreeMap::new(),
    };

    for &(header_idx, sub_idx) in raw_couplings {
        fieldcraft_model::progress::check()?;
        let header = blocks.get(header_idx).ok_or_else(|| error(0, format!("coupling header block index {header_idx} out of range")))?;
        let sub = blocks.get(sub_idx).ok_or_else(|| error(0, format!("coupling sub-block index {sub_idx} out of range")))?;
        if let Err(reason) = apply_coupling(header, sub, &mut ctx, &mut node_surfaces, &duplicate_surfaces, &face_surface_names)? {
            extra_unknown.push(Unknown { keyword: header.keyword.clone(), line: header.line });
            extra_unknown.push(Unknown { keyword: sub.keyword.clone(), line: sub.line });
            if *coupling_warnings < MAX_UNKNOWN_SHOWN {
                *coupling_warnings += 1;
                warnings.push(format!("line {}: {reason}; *COUPLING is unread", header.line));
            }
        }
    }

    for (upper, ns) in node_surfaces {
        if !ns.consumed {
            let reason = if duplicate_surfaces.contains(&upper) {
                format!("duplicate *SURFACE `{}`", ns.spelling)
            } else {
                ns.error.unwrap_or_else(|| "only element-based surfaces and surfaces of imported couplings are imported".into())
            };
            unread_surfaces.push((ns.line, reason));
        }
    }
    unread_surfaces.sort_by_key(|(line, _)| *line);
    for (line, reason) in unread_surfaces {
        extra_unknown.push(Unknown { keyword: "SURFACE".into(), line });
        if *surface_warnings < MAX_UNKNOWN_SHOWN {
            *surface_warnings += 1;
            warnings.push(format!("line {line}: *SURFACE TYPE=NODE is unread; {reason}"));
        }
    }
    Ok(())
}

/// Apply one `*COUPLING` + `*KINEMATIC`/`*DISTRIBUTING` pair. The outer error is only host
/// cancellation; any unsupported or malformed coupling returns `Ok(Err(reason))` without mutating
/// the model.
fn apply_coupling(
    header: &Block<'_>,
    sub: &Block<'_>,
    ctx: &mut Context<'_>,
    node_surfaces: &mut BTreeMap<String, NodeSurface>,
    duplicate_surfaces: &BTreeSet<String>,
    face_surface_names: &[String],
) -> Result<std::result::Result<(), String>> {
    let line = header.line;
    if !header.rows.is_empty() {
        return Ok(Err("*COUPLING takes no data lines".into()));
    }
    for (param, value) in &header.params {
        match param.as_str() {
            "CONSTRAINTNAME" | "REFNODE" | "SURFACE" => {
                if value.as_ref().is_none_or(String::is_empty) {
                    return Ok(Err(format!("*COUPLING needs {param}=value, not a bare parameter")));
                }
            }
            "ORIENTATION" => return Ok(Err("*COUPLING ORIENTATION is not supported yet".into())),
            "INFLUENCERADIUS" => return Ok(Err("*COUPLING INFLUENCE RADIUS is not supported yet".into())),
            other => return Ok(Err(format!("*COUPLING parameter {other} is not supported"))),
        }
    }
    let Some(raw_name) = header.value("CONSTRAINTNAME") else {
        return Ok(Err("*COUPLING needs CONSTRAINT NAME=".into()));
    };
    let name = match named(raw_name, line) {
        Ok(n) => n,
        Err(e) => return Ok(Err(e.to_string())),
    };
    let name_upper = name.to_ascii_uppercase();
    if let Some(old) = ctx.coupling_names.get(&name_upper) {
        if old != &name {
            return Ok(Err(format!("coupling names `{old}` and `{name}` differ only in case")));
        }
        return Ok(Err(format!("duplicate coupling `{name}`")));
    }

    let Some(raw_ref) = header.value("REFNODE") else {
        return Ok(Err("*COUPLING needs REF NODE=".into()));
    };
    let ref_node = match resolve_ref_node(raw_ref, line, ctx) {
        Ok(n) => n,
        Err(reason) => return Ok(Err(reason)),
    };
    if ctx.slave_nodes.contains(&ref_node) {
        return Ok(Err(format!("coupling `{name}` REF NODE {ref_node} is already a coupled surface node")));
    }

    let Some(raw_surface) = header.value("SURFACE") else {
        return Ok(Err("*COUPLING needs SURFACE=".into()));
    };
    let surf_key = match surface_name(raw_surface, line) {
        Ok(s) => s.to_ascii_uppercase(),
        Err(reason) => return Ok(Err(reason)),
    };
    if duplicate_surfaces.contains(&surf_key) {
        return Ok(Err(format!("coupling `{name}` names duplicate surface `{raw_surface}`")));
    }

    let kind = match parse_sub_kind(sub) {
        Ok(k) => k,
        Err(reason) => return Ok(Err(reason)),
    };
    let dofs = match parse_dofs(sub, &name, kind)? {
        Ok(d) => d,
        Err(reason) => return Ok(Err(reason)),
    };

    let (surface_plan, target_nodes, mark_consumed) =
        match plan_surface(&name, raw_surface, &surf_key, kind, ref_node, ctx, node_surfaces, face_surface_names)? {
            Ok(planned) => planned,
            Err(reason) => return Ok(Err(reason)),
        };

    // Validate all model limits and reference-point preconditions before mutating `ctx.model`.
    if ctx.model.couplings().len() >= fieldcraft_model::MAX_DEFINITIONS {
        return Ok(Err("coupling definition limit reached".into()));
    }
    if matches!(surface_plan, SurfacePlan::CreateNodeSet { .. }) && ctx.model.sets().len() >= fieldcraft_model::MAX_DEFINITIONS {
        return Ok(Err("set definition limit reached".into()));
    }
    let rp_plan = match plan_reference_point(ref_node, ctx) {
        Ok(planned) => planned,
        Err(reason) => return Ok(Err(reason)),
    };

    let mut created_set: Option<String> = None;
    let target_set = match surface_plan {
        SurfacePlan::Reuse(existing) => existing,
        SurfacePlan::CreateNodeSet { name: set_name, upper, nodes } => {
            if let Err(e) = ctx.model.add_set(&set_name, Set { nodes, ..Set::default() }) {
                return Ok(Err(e.to_string()));
            }
            ctx.names.insert(upper, set_name.clone());
            // Nodes of `set_name` are added to `ctx.slave_nodes` below, so none of them can later
            // be promoted to a reference point; `ctx.sets_by_node` therefore needs no update.
            created_set = Some(set_name.clone());
            set_name
        }
    };
    let rp_name = match commit_reference_point(rp_plan, line, ctx) {
        Ok(rp) => rp,
        Err(reason) => return Ok(Err(reason)),
    };
    if let Err(e) = ctx.model.add_coupling(&name, Coupling { reference_point: rp_name, set: target_set, kind, dofs }) {
        return Ok(Err(format!("coupling `{name}`: {e}")));
    }
    ctx.coupling_names.insert(name_upper, name);
    ctx.slave_nodes.extend(target_nodes);
    if let Some(ns) = node_surfaces.get_mut(&surf_key) {
        if let Some(set_name) = created_set {
            ns.materialized_set = Some(set_name);
        }
        if mark_consumed {
            ns.consumed = true;
        }
    }
    Ok(Ok(()))
}

fn resolve_ref_node(raw: &str, line: usize, ctx: &Context<'_>) -> std::result::Result<u32, String> {
    let node = if looks_numeric(raw) {
        label(raw, line).map_err(|e| e.to_string())?
    } else {
        let set_key = key(raw, line).map_err(|e| e.to_string())?;
        if ctx.expanded_elements.contains_key(&set_key) || ctx.element_surface_names.contains(&set_key) {
            return Err(format!("REF NODE set `{raw}` also names elements or a surface"));
        }
        let mut combined = BTreeSet::new();
        if let Some(nodes) = ctx.expanded_nodes.get(&set_key) {
            combined.extend(nodes);
        }
        if let Some(refs) = ctx.reference_sets.get(&set_key) {
            combined.extend(refs);
        }
        match combined.len() {
            0 => return Err(format!("REF NODE names missing node set `{raw}`")),
            1 => combined.into_iter().next().ok_or_else(|| "missing reference node".to_string())?,
            _ => return Err(format!("REF NODE node set `{raw}` must hold exactly one node")),
        }
    };
    if ctx.used_by_elements.contains(&node) {
        return Err(format!("reference node {node} is used by an element"));
    }
    if ctx.model.node(node).is_none() && !ctx.rp_by_label.contains_key(&node) {
        return Err(format!("reference node {node} is not a node of the model"));
    }
    Ok(node)
}

fn parse_sub_kind(sub: &Block<'_>) -> std::result::Result<CouplingKind, String> {
    if sub.keyword == "KINEMATIC" {
        if let Some(param) = sub.params.keys().next() {
            return Err(format!("*KINEMATIC parameter {param} is not supported"));
        }
        return Ok(CouplingKind::Kinematic);
    }
    for (param, value) in &sub.params {
        match param.as_str() {
            "WEIGHTINGMETHOD" => {
                let raw = value.as_deref().filter(|s| !s.is_empty()).ok_or_else(|| "*DISTRIBUTING WEIGHTING METHOD needs a value".to_string())?;
                if canonical(raw) != "UNIFORM" {
                    return Err(format!("*DISTRIBUTING WEIGHTING METHOD={raw} is not supported yet"));
                }
            }
            other => return Err(format!("*DISTRIBUTING parameter {other} is not supported")),
        }
    }
    Ok(CouplingKind::Distributing)
}

fn parse_dofs(sub: &Block<'_>, name: &str, kind: CouplingKind) -> Result<std::result::Result<Dofs, String>> {
    let mut mask = 0u8;
    if sub.rows.is_empty() {
        mask = Dofs::all().bits();
    } else {
        for (index, row) in sub.rows.iter().enumerate() {
            check_work(index)?;
            let f = match row_fields(row.text, row.line) {
                Ok(f) => f,
                Err(e) => return Ok(Err(e.to_string())),
            };
            if f.is_empty() {
                if sub.rows.len() == 1 {
                    mask = Dofs::all().bits();
                    break;
                }
                return Ok(Err(format!("data line {}: empty coupling DOF row", row.line)));
            }
            if f.len() > 2 {
                return Ok(Err(format!("data line {}: coupling DOF row expects first and optional last DOF", row.line)));
            }
            let Some(first_raw) = f.first().map(String::as_str) else {
                return Ok(Err(format!("data line {}: coupling first DOF is missing", row.line)));
            };
            if first_raw.is_empty() {
                return Ok(Err(format!("data line {}: coupling first DOF is missing", row.line)));
            }
            let Some(first) = first_raw.parse::<u8>().ok().filter(|d| (1..=6).contains(d)) else {
                return Ok(Err(format!("data line {}: coupling DOF `{first_raw}` must be in 1..=6", row.line)));
            };
            let last = if let Some(last_raw) = f.get(1) {
                let Some(last) = last_raw.parse::<u8>().ok().filter(|d| (1..=6).contains(d)) else {
                    return Ok(Err(format!("data line {}: coupling last DOF `{last_raw}` must be in 1..=6", row.line)));
                };
                last
            } else {
                first
            };
            if last < first {
                return Ok(Err(format!("data line {}: coupling DOF range {first}..={last} is descending", row.line)));
            }
            for d in first..=last {
                mask |= 1 << (d - 1);
            }
        }
    }
    let dofs = Dofs::from_bits(mask);
    if dofs.is_empty() {
        return Ok(Err(format!("coupling `{name}` couples no degree of freedom")));
    }
    if kind == CouplingKind::Distributing && !(1..=3).all(|d| dofs.contains(d)) {
        return Ok(Err(format!("*DISTRIBUTING coupling `{name}` leaves a translation DOF (1-3) unconstrained; translations 1-3 are required")));
    }
    Ok(Ok(dofs))
}

fn plan_surface(
    name: &str,
    raw_surface: &str,
    surf_key: &str,
    kind: CouplingKind,
    ref_node: u32,
    ctx: &mut Context<'_>,
    node_surfaces: &BTreeMap<String, NodeSurface>,
    face_surface_names: &[String],
) -> Result<std::result::Result<(SurfacePlan, Vec<u32>, bool), String>> {
    if ctx.element_surface_names.contains(surf_key) {
        let Some(spelling) = ctx.names.get(surf_key).cloned() else {
            return Ok(Err(format!("missing surface `{raw_surface}`")));
        };
        let Some(set) = ctx.model.set(&spelling) else {
            return Ok(Err(format!("missing surface `{raw_surface}`")));
        };
        let resolved = match ctx.model.resolve_set(&spelling) {
            Ok(r) => r,
            Err(e) => return Ok(Err(format!("surface `{spelling}`: {e}"))),
        };
        if resolved.nodes.is_empty() {
            return Ok(Err(format!("surface `{spelling}` has no nodes")));
        }
        // Only the surface's own face/edge nodes belong to `*SURFACE, TYPE=ELEMENT`; if a
        // same-name `*NSET` or `*ELSET` added nodes off those faces/edges, leave the coupling
        // unread rather than silently coupling extra mesh nodes.
        let mut surface_nodes = BTreeSet::new();
        for (index, &face) in set.faces.iter().enumerate() {
            check_work(index)?;
            if let Some(nodes) = ctx.model.face_nodes(face) {
                surface_nodes.extend(nodes);
            }
        }
        for (index, &edge) in set.edges.iter().enumerate() {
            check_work(index)?;
            if let Some(nodes) = ctx.model.edge_nodes(edge) {
                surface_nodes.extend(nodes);
            }
        }
        let edges_only_or_mixed = set.faces.is_empty() || !set.edges.is_empty();
        if resolved.nodes.iter().any(|n| !surface_nodes.contains(n)) {
            return Ok(Err(format!("surface `{spelling}` mixes element faces/edges with nodes not on that surface")));
        }
        if let Err(reason) = check_surface_nodes(name, &resolved.nodes, ref_node, ctx.model)? {
            return Ok(Err(reason));
        }
        if kind == CouplingKind::Distributing {
            if edges_only_or_mixed {
                return Ok(Err(format!("*DISTRIBUTING on 2D element-edge surface `{spelling}` is not supported yet")));
            }
            if cached_surface_weights(ctx, &spelling)?.is_none() {
                return Ok(Err(format!("surface `{spelling}` faces have no positive area")));
            }
        }
        return Ok(Ok((SurfacePlan::Reuse(spelling), resolved.nodes, false)));
    }

    let Some(ns) = node_surfaces.get(surf_key) else {
        return Ok(Err(format!("coupling `{name}` names missing surface `{raw_surface}`")));
    };
    if let Some(reason) = &ns.error {
        return Ok(Err(reason.clone()));
    }
    let ns_nodes: Vec<u32> = ns.nodes.keys().copied().collect();
    if let Err(reason) = check_surface_nodes(name, &ns_nodes, ref_node, ctx.model)? {
        return Ok(Err(reason));
    }

    if kind == CouplingKind::Kinematic {
        if let Some((bad_node, w)) = ns.first_negative {
            return Ok(Err(format!("coupling `{name}` uses node surface `{}` with negative weight {w} at node {bad_node}", ns.spelling)));
        }
        if let Some((nset_upper, existing_spelling)) = &ns.single_nset
            && !ctx.reference_sets.contains_key(nset_upper)
            && ctx.model.resolve_set(existing_spelling).is_ok_and(|r| r.nodes == ns_nodes)
        {
            return Ok(Ok((SurfacePlan::Reuse(existing_spelling.clone()), ns_nodes, true)));
        }
        if let Some(existing) = &ns.materialized_set
            && ctx.model.set(existing).is_some()
        {
            return Ok(Ok((SurfacePlan::Reuse(existing.clone()), ns_nodes, true)));
        }
        let plan = match plan_node_set(&ns.spelling, surf_key, ns_nodes.clone(), ctx) {
            Ok(p) => p,
            Err(reason) => return Ok(Err(reason)),
        };
        return Ok(Ok((plan, ns_nodes, true)));
    }

    if let Some(dup) = ns.duplicate_node {
        return Ok(Err(format!("node surface `{}` lists node {dup} more than once under *DISTRIBUTING", ns.spelling)));
    }
    if let Some((nset_upper, existing_spelling)) = &ns.single_nset
        && !ctx.reference_sets.contains_key(nset_upper)
        && let Some(existing) = ctx.model.set(existing_spelling)
        && existing.faces.is_empty()
        && existing.edges.is_empty()
        && existing.elements.is_empty()
        && existing.nodes == ns_nodes
    {
        if let Err(reason) = validate_uniform_positive_weights(name, ns) {
            return Ok(Err(reason));
        }
        return Ok(Ok((SurfacePlan::Reuse(existing_spelling.clone()), ns_nodes, true)));
    }

    if let Some(matched) = match_element_surface(ns, surf_key, ref_node, ctx, face_surface_names)? {
        let nodes = match ctx.model.resolve_set(&matched) {
            Ok(r) => r.nodes,
            Err(e) => return Ok(Err(format!("surface `{matched}`: {e}"))),
        };
        return Ok(Ok((SurfacePlan::Reuse(matched), nodes, true)));
    }

    if let Err(reason) = validate_uniform_positive_weights(name, ns) {
        return Ok(Err(reason));
    }
    if let Some(existing) = &ns.materialized_set
        && ctx.model.set(existing).is_some()
    {
        return Ok(Ok((SurfacePlan::Reuse(existing.clone()), ns_nodes, true)));
    }
    let plan = match plan_node_set(&ns.spelling, surf_key, ns_nodes.clone(), ctx) {
        Ok(p) => p,
        Err(reason) => return Ok(Err(reason)),
    };
    Ok(Ok((plan, ns_nodes, true)))
}

fn check_surface_nodes(name: &str, nodes: &[u32], ref_node: u32, model: &Model) -> Result<std::result::Result<(), String>> {
    for (index, &n) in nodes.iter().enumerate() {
        check_work(index)?;
        if n == ref_node {
            return Ok(Err(format!("coupling `{name}` surface contains its own REF NODE {ref_node}")));
        }
        if model.node(n).is_none() {
            return Ok(Err(format!("coupling `{name}` surface node {n} is missing or already a reference point")));
        }
    }
    Ok(Ok(()))
}

fn validate_uniform_positive_weights(name: &str, ns: &NodeSurface) -> std::result::Result<(), String> {
    let mut reference: Option<f64> = None;
    for (&node, &w) in &ns.nodes {
        let Some(w) = w else {
            return Err(format!(
                "coupling `{name}` uses *DISTRIBUTING node surface `{}` omitting weight at node {node} (defaults to 0.0 in Abaqus/Standard)",
                ns.spelling
            ));
        };
        if w < 0.0 {
            return Err(format!(
                "coupling `{name}` uses node surface `{}` with negative weight {w} at node {node} matching no element-based surface",
                ns.spelling
            ));
        }
        if w == 0.0 {
            return Err(format!(
                "coupling `{name}` uses node surface `{}` with zero weight at node {node} matching no element-based surface",
                ns.spelling
            ));
        }
        if let Some(first) = reference {
            if w != first {
                return Err(format!(
                    "coupling `{name}` uses node surface `{}` with non-uniform weights matching no element-based surface",
                    ns.spelling
                ));
            }
        } else {
            reference = Some(w);
        }
    }
    Ok(())
}

fn compute_surface_weights(model: &Model, name: &str) -> Result<Option<CachedSurfaceWeights>> {
    let Some(set) = model.set(name) else { return Ok(None) };
    if set.faces.is_empty() || !set.edges.is_empty() {
        return Ok(None);
    }
    let Ok(weights) = model.surface_weights(&set.faces) else { return Ok(None) };
    let area: f64 = weights.values().sum();
    if !(area > 0.0 && area.is_finite()) {
        return Ok(None);
    }
    let abs_weight_sum: f64 = weights.values().map(|w| w.abs()).sum();
    let Ok(resolved) = model.resolve_set(name) else { return Ok(None) };
    let has_off_face_nodes = resolved.nodes.iter().any(|n| !weights.contains_key(n));
    let mut coord_scale = 0.0_f64;
    // A node can genuinely have zero consistent nodal weight only when every incident face on the
    // surface is a 6-node quadratic triangle (`tri6`) and the node sits at one of its 3 corners
    // (`0..3`); Dunavant quadrature round-off can leave those corner weights slightly positive.
    let mut tri6_corner_only: BTreeSet<u32> = weights.keys().copied().collect();
    for (index, &face) in set.faces.iter().enumerate() {
        check_work(index)?;
        let Some(nodes) = model.face_nodes(face) else { return Ok(None) };
        if nodes.len() == 6 {
            for n in nodes.get(3..).unwrap_or_default() {
                tri6_corner_only.remove(n);
            }
        } else {
            for n in &nodes {
                tri6_corner_only.remove(n);
            }
        }
        let Some(first) = nodes.first().and_then(|n| model.node(*n)).map(|n| n.xyz) else { return Ok(None) };
        let mut r_f = 0.0_f64;
        let mut d_f = 0.0_f64;
        for &n in &nodes {
            let Some(xyz) = model.node(n).map(|p| p.xyz) else { return Ok(None) };
            for (&c, &f) in xyz.iter().zip(&first) {
                r_f = r_f.max(c.abs());
                d_f = d_f.max((c - f).abs());
            }
        }
        coord_scale += r_f * d_f;
    }
    if !coord_scale.is_finite() {
        return Ok(None);
    }
    let tol = WEIGHT_MATCH_EPSILONS * f64::EPSILON * (area + coord_scale);
    let min_nonzero_weight =
        weights.iter().filter(|&(n, w)| *w != 0.0 && !tri6_corner_only.contains(n)).map(|(_, &w)| w.abs()).fold(f64::INFINITY, f64::min);
    Ok(Some(CachedSurfaceWeights { weights, area, abs_weight_sum, tol, min_nonzero_weight, has_off_face_nodes }))
}

fn cached_surface_weights<'c>(ctx: &'c mut Context<'_>, name: &str) -> Result<Option<&'c CachedSurfaceWeights>> {
    let slot = match ctx.surface_weights_cache.entry(name.to_string()) {
        Entry::Occupied(e) => e.into_mut(),
        Entry::Vacant(e) => {
            let computed = compute_surface_weights(ctx.model, name)?;
            e.insert(computed)
        }
    };
    Ok(slot.as_ref())
}

fn match_element_surface(
    ns: &NodeSurface,
    surf_key: &str,
    ref_node: u32,
    ctx: &mut Context<'_>,
    face_surface_names: &[String],
) -> Result<Option<String>> {
    let mut surf_weights: BTreeMap<u32, f64> = BTreeMap::new();
    let mut surf_sum = 0.0_f64;
    let mut surf_abs_sum = 0.0_f64;
    for (&node, &w) in &ns.nodes {
        // In Abaqus/Standard an omitted weight on a node-based surface defaults to 0.0, which
        // matches quadratic triangle corner nodes whose consistent nodal weight `∫ Nᵢ dA` is 0.
        let w = w.unwrap_or(0.0);
        let Ok(w_si) = quantity(ctx.units, Quantity::Area, w, ns.line) else { return Ok(None) };
        surf_weights.insert(node, w_si);
        surf_sum += w_si;
        surf_abs_sum += w_si.abs();
    }
    if !(surf_sum > 0.0 && surf_sum.is_finite()) {
        return Ok(None);
    }

    let mut matched: Vec<String> = Vec::new();
    for (index, cand_name) in face_surface_names.iter().enumerate() {
        check_work(index)?;
        let Some(cand) = cached_surface_weights(ctx, cand_name)? else { continue };
        if cand.has_off_face_nodes || cand.weights.contains_key(&ref_node) {
            continue;
        }
        // Accept complete, exact weight matches even when the minimum nonzero weight falls below
        // `cand.tol` (e.g. a small quadratic face far from the origin written verbatim).
        let exact_match = surf_weights.len() == cand.weights.len()
            && cand.weights.iter().all(|(node, &w_cand)| surf_weights.get(node).is_some_and(|&w| w == w_cand));
        if exact_match {
            matched.push(cand_name.clone());
            continue;
        }
        // Refuse tolerance-based face inference when `tol` is not strictly below the smallest
        // nonzero weight that cannot be a zero-weight flat `tri6` corner; otherwise coordinate
        // uncertainty on a small face far from the origin can hide a missing positive-weight node
        // as zero.
        if !(cand.tol < cand.min_nonzero_weight && cand.min_nonzero_weight.is_finite()) {
            continue;
        }
        let n = cand.weights.len();
        if surf_weights.len() > n {
            continue;
        }
        // Triangle inequality on Σ (w_surf_i - w_cand_i): `n * cand.tol` bounds the `n` per-node
        // differences, and `(n - 1) * f64::EPSILON * (surf_abs_sum + cand.abs_weight_sum)` bounds
        // the recursive summation rounding of `surf_sum` and `cand.area` (`γ_{n-1} ≤ (n-1)ε` for
        // `n ≤ 2^51`, Higham 2002, §4.2 eq. (4.3)).
        let sum_tol = (n as f64) * cand.tol + (n.saturating_sub(1) as f64) * f64::EPSILON * (surf_abs_sum + cand.abs_weight_sum);
        if (surf_sum - cand.area).abs() > sum_tol {
            continue;
        }
        if surf_weights.keys().any(|n| !cand.weights.contains_key(n)) {
            continue;
        }
        let matches_all = cand.weights.iter().all(|(node, &w_cand)| {
            let w_surf = surf_weights.get(node).copied().unwrap_or(0.0);
            (w_surf - w_cand).abs() <= cand.tol
        });
        if matches_all {
            matched.push(cand_name.clone());
        }
    }
    if matched.is_empty() {
        return Ok(None);
    }
    let preferred = matched.iter().find(|n| surf_key.starts_with(&n.to_ascii_uppercase())).cloned();
    Ok(preferred.or_else(|| matched.into_iter().next()))
}

fn unique_set_name(spelling: &str, taken: &mut BTreeSet<String>) -> String {
    let suffix = "-nodes";
    // Reserve room for `-nodes` and an optional `-<u32>` disambiguator within `MAX_NAME_LEN`.
    let max_prefix = fieldcraft_model::MAX_NAME_LEN.saturating_sub(suffix.len() + 11);
    let prefix = spelling.get(..spelling.len().min(max_prefix)).unwrap_or(spelling);
    crate::unique_name(&format!("{prefix}{suffix}"), taken)
}

fn plan_node_set(spelling: &str, upper: &str, nodes: Vec<u32>, ctx: &Context<'_>) -> std::result::Result<SurfacePlan, String> {
    if let Some(existing_name) = ctx.names.get(upper) {
        if !ctx.reference_sets.contains_key(upper)
            && let Some(existing) = ctx.model.set(existing_name)
            && existing.elements.is_empty()
            && existing.faces.is_empty()
            && existing.edges.is_empty()
            && existing.nodes == nodes
        {
            return Ok(SurfacePlan::Reuse(existing_name.clone()));
        }
        if existing_name != spelling {
            return Err(format!("names `{existing_name}` and `{spelling}` differ only in case"));
        }
        fieldcraft_model::check_name("imported", spelling).map_err(|e| e.to_string())?;
        let mut taken: BTreeSet<String> = ctx.names.keys().cloned().collect();
        let fresh = unique_set_name(spelling, &mut taken);
        let fresh_upper = fresh.to_ascii_uppercase();
        return Ok(SurfacePlan::CreateNodeSet { name: fresh, upper: fresh_upper, nodes });
    }
    fieldcraft_model::check_name("imported", spelling).map_err(|e| e.to_string())?;
    Ok(SurfacePlan::CreateNodeSet { name: spelling.to_string(), upper: upper.to_string(), nodes })
}

fn plan_reference_point(node: u32, ctx: &Context<'_>) -> std::result::Result<RefPointPlan, String> {
    if let Some(existing) = ctx.rp_by_label.get(&node) {
        return Ok(RefPointPlan::Reuse(existing.clone()));
    }
    if ctx.model.reference_points().len() >= fieldcraft_model::MAX_DEFINITIONS {
        return Err("reference point definition limit reached".into());
    }
    let xyz = ctx.model.node(node).ok_or_else(|| format!("reference node {node} is not a node of the model"))?.xyz;
    let rp_name = format!("RP{node}");
    if ctx.model.reference_point(&rp_name).is_some() {
        return Err(format!("duplicate reference point `{rp_name}`"));
    }
    let with_node: Vec<(String, Set)> =
        ctx.sets_by_node.get(&node).into_iter().flatten().filter_map(|n| ctx.model.set(n).map(|s| (n.clone(), s.clone()))).collect();
    for (set_name, _) in &with_node {
        let upper = set_name.to_ascii_uppercase();
        if ctx.expanded_elements.contains_key(&upper) || ctx.element_surface_names.contains(&upper) {
            return Err(format!("reference node set `{set_name}` also names elements or a surface"));
        }
    }
    Ok(RefPointPlan::Create { name: rp_name, node, xyz, with_node })
}

fn commit_reference_point(plan: RefPointPlan, line: usize, ctx: &mut Context<'_>) -> std::result::Result<String, String> {
    let (rp_name, node, xyz, with_node) = match plan {
        RefPointPlan::Reuse(existing) => return Ok(existing),
        RefPointPlan::Create { name, node, xyz, with_node } => (name, node, xyz, with_node),
    };
    for (set_name, mut set) in with_node {
        set.nodes.retain(|&n| n != node);
        let upper = set_name.to_ascii_uppercase();
        let entry = ctx.reference_sets.entry(upper).or_default();
        if !entry.contains(&node) {
            entry.push(node);
            entry.sort_unstable();
        }
        if set.is_empty() {
            ctx.model.remove_set(&set_name).map_err(|e| format!("line {line}: {e}"))?;
        } else {
            ctx.model.replace_set(&set_name, set).map_err(|e| format!("line {line}: {e}"))?;
        }
    }
    ctx.model.remove_node(node).map_err(|e| format!("coupling reference node {node} cannot leave the mesh: {e}"))?;
    ctx.model.add_reference_point(&rp_name, ReferencePoint { xyz, label: node }).map_err(|e| e.to_string())?;
    ctx.sets_by_node.remove(&node);
    ctx.rp_by_label.insert(node, rp_name.clone());
    Ok(rp_name)
}
