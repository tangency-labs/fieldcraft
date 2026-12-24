//! Model definition commands: create, edit and delete sets, materials, sections, reference
//! points, couplings, point masses, springs and dashpots, boundary conditions, loads, fluid
//! domains, amplitudes and steps, and the step activity table.
//!
//! Each definition's parameters are its JSON form in the model (the same form a model
//! file stores), plus its `name`. `create` fails when the name is taken, `edit` replaces an
//! existing definition, `delete` refuses while another definition refers to it.

use fieldcraft_model::{
    AbsorbingLayer, ActuatorDisk, Amplitude, BoundaryCondition, BoxFace, Connector, Coupling, FaceCondition, FluidBoundary, FluidDomain, FluidRegion,
    Load, Material, Model, Owner, PointMass, ReferencePoint, Section, Set, Spring, Step, Strength, ThermalCondition,
};
use serde::de::DeserializeOwned;
use serde_json::{Value, json};

use fieldcraft_io::{Item, ItemKind};
use fieldcraft_model::rename::Kind as RenameKind;

use super::{name, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// The parameters other than `name`, read as a definition's JSON form.
fn fields<T: DeserializeOwned>(p: &Value, what: &str) -> Result<T> {
    let mut obj = p.as_object().cloned().ok_or_else(|| EngineError::Params(format!("the parameters of a {what} are a JSON object")))?;
    obj.remove("name");
    if what == "set" {
        refuse_stale(&obj, what)?;
    }
    serde_json::from_value(Value::Object(obj)).map_err(|e| EngineError::Params(format!("{what}: {e}")))
}

/// The element faces a set form's parameters (`params`, as the form holds them: bare numbers in
/// the session's input units) would load: the set resolved against the current mesh with its
/// `side`, before OK. `None` while the parameters name no side or are not a set yet (the form
/// says what is missing); `Err` says why the side cannot be decided, as `model.set.create` would.
pub fn side_preview(s: &Session, params: &Value) -> Option<std::result::Result<Vec<fieldcraft_model::ElementFace>, String>> {
    params.get("side").filter(|v| !v.is_null())?;
    let si = match crate::units::convert_params(super::forms::SET, params, s.input_units(), crate::units::si()) {
        Ok(si) => si,
        Err(e) => return Some(Err(e.to_string())),
    };
    let set = match fields::<Set>(&si, "set") {
        Ok(set) => set,
        Err(e) => return Some(Err(e.to_string())),
    };
    // Nothing picked yet: nothing to preview.
    if set.is_empty() {
        return None;
    }
    let set = match set.normalized() {
        Ok(set) => set,
        Err(e) => return Some(Err(e.to_string())),
    };
    // A missing member is the form's to say; only the side's own refusal stops the preview.
    let name = params.get("name").and_then(Value::as_str);
    Some(s.model.resolve_draft(name, &set).map(|resolved| resolved.faces))
}

/// Refuse a set or region `obj` given as stale. The mark a remesh leaves on a set of labels
/// ([`fieldcraft_model::Set::stale`]) is the model's own: a definition given here is new, and its labels mean the mesh
/// of now.
fn refuse_stale(obj: &serde_json::Map<String, Value>, what: &str) -> Result<()> {
    if obj.contains_key("stale") {
        return Err(EngineError::Params(format!(
            "{what}: `stale` is set by a remesh, not by a command: leave it out, and defining the {} again clears it",
            if what == "set" { "set" } else { "region" }
        )));
    }
    Ok(())
}

/// How a definition that may own a region names its owner ([`Owner`]); `None` for kinds that
/// take no inline region.
type RegionOwner = Option<fn(String) -> Owner>;

/// Take an inline region out of `obj`: `"region": {set members}` or `"sets": [names]` (their
/// union). `None` when neither is there.
fn take_region(obj: &mut serde_json::Map<String, Value>, what: &str) -> Result<Option<Set>> {
    match (obj.remove("region"), obj.remove("sets")) {
        (None, None) => Ok(None),
        (Some(_), Some(_)) => Err(EngineError::Params(format!("{what}: give `region` or `sets`, not both"))),
        (Some(region), None) => {
            if let Some(given) = region.as_object() {
                refuse_stale(given, &format!("{what}: region"))?;
            }
            let set: Set = serde_json::from_value(region).map_err(|e| EngineError::Params(format!("{what}: region: {e}")))?;
            if set.owner.is_some() {
                return Err(EngineError::Params(format!("{what}: a region has no `owner`")));
            }
            Ok(Some(set))
        }
        (None, Some(sets)) => {
            let sets: Vec<String> =
                serde_json::from_value(sets).map_err(|e| EngineError::Params(format!("{what}: `sets` is a list of set names: {e}")))?;
            Ok(Some(Set::of_sets(sets)))
        }
    }
}

/// The parameters with an inline region (`"target": {"region": …}` or `{"sets": […]}`, or
/// `"region"` / `"sets"` in place of `"set"`) replaced by the set the definition owns for it: its
/// existing one when it has one, otherwise a new set `<name>-region`. Parameters without one come
/// back unchanged.
fn inline_region(s: &mut Session, p: &Value, owner: RegionOwner, what: &str) -> Result<Value> {
    let Some(owner) = owner else { return Ok(p.clone()) };
    let n = name(p)?;
    let owner = owner(n.to_string());
    let mut obj = p.as_object().cloned().ok_or_else(|| EngineError::Params(format!("the parameters of a {what} are a JSON object")))?;
    let mut in_target = false;
    let mut region = None;
    if let Some(Value::Object(target)) = obj.get_mut("target") {
        region = take_region(target, what)?;
        if region.is_some() {
            if !target.is_empty() {
                return Err(EngineError::Params(format!("{what}: a target is one of `set`, `reference_point`, `region` and `sets`")));
            }
            in_target = true;
        }
    }
    if region.is_none() {
        region = take_region(&mut obj, what)?;
        if region.is_some() && obj.contains_key("set") {
            return Err(EngineError::Params(format!("{what}: give `set`, `region` or `sets`, not two of them")));
        }
    }
    let Some(mut set) = region else { return Ok(p.clone()) };
    set.owner = Some(owner.clone());
    // An edit that says nothing of the shell side keeps the region's, as one naming the set does.
    let says_side =
        p.get("side").is_some() || [p.get("region"), p.pointer("/target/region")].into_iter().flatten().any(|region| region.get("side").is_some());
    if !says_side {
        set.side = s.model.owned_set(&owner).and_then(|old| s.model.set(old)).and_then(|old| old.side);
    }
    let owned = s.model.owned_set(&owner).map(str::to_string);
    let set_name = put_region(s, &owner, n, owned, set)?;
    if in_target {
        obj.insert("target".into(), json!({"set": set_name}));
    } else {
        obj.insert("set".into(), json!(set_name));
    }
    Ok(Value::Object(obj))
}

/// Store `set` as the region of `owner` (the definition called `n`) and return its name: `owned`,
/// the set it owns already, while no other definition uses that one. A set shared with another
/// definition is given up as a named set, unchanged, and the region gets a new one
/// (`<n>-region`), so the other definition keeps what it acts on.
fn put_region(s: &mut Session, owner: &Owner, n: &str, owned: Option<String>, set: Set) -> Result<String> {
    if let Some(old) = owned {
        if s.model.set_users(&old).iter().all(|u| *u == owner.to_string()) {
            s.model.replace_set(&old, set)?;
            return Ok(old);
        }
        if let Some(mut given_up) = s.model.set(&old).cloned() {
            given_up.owner = None;
            s.model.replace_set(&old, given_up)?;
        }
    }
    let name = s.model.free_set_name(&format!("{n}-region"))?;
    s.model.add_set(&name, set)?;
    Ok(name)
}

/// The commands that take a region inline ([`inline_region`]).
pub(crate) const INLINE_REGION_COMMANDS: &[&str] = &[
    "model.load.create",
    "model.load.edit",
    "model.boundary_condition.create",
    "model.boundary_condition.edit",
    "model.section.create",
    "model.section.edit",
];

/// Whether `params` give a region inline: `region` or `sets` at the top, or in `target`.
pub(crate) fn has_inline_region(params: &Value) -> bool {
    let inline = |v: Option<&Value>| v.and_then(Value::as_object).is_some_and(|o| o.contains_key("region") || o.contains_key("sets"));
    inline(Some(params)) || inline(params.get("target"))
}

/// A load's `side` (pressures and tractions on shells, #1357): taken out of the parameters and
/// given to the region the load acts on, so a region picked in the load form loads the side
/// chosen there. Only the load's own region takes it: a named set is shared, and its side is set
/// in its own form (`model.set.edit`). Left out, the region keeps its side; null clears it.
fn region_side(s: &mut Session, p: &Value, owner: RegionOwner, what: &str) -> Result<Value> {
    let Some(side) = p.get("side") else { return Ok(p.clone()) };
    // Only these push on faces: what other kinds and definitions act on has no loaded side.
    let presses = what == "load" && matches!(p.get("type").and_then(Value::as_str), Some("pressure" | "traction"));
    let Some(owner) = owner.filter(|_| presses) else {
        return Err(EngineError::Params(format!("{what}: `side` is for a pressure or traction on shells")));
    };
    let side: Option<fieldcraft_model::ShellSide> =
        serde_json::from_value(side.clone()).map_err(|e| EngineError::Params(format!("{what}: side: {e}")))?;
    let mut obj = p.as_object().cloned().ok_or_else(|| EngineError::Params(format!("the parameters of a {what} are a JSON object")))?;
    obj.remove("side");
    let n = name(p)?;
    let set_name = obj
        .get("set")
        .and_then(Value::as_str)
        .ok_or_else(|| EngineError::Params(format!("{what} `{n}`: `side` needs the region it is for (`set` or `region`)")))?
        .to_string();
    let mut set = s.model.set(&set_name).cloned().ok_or_else(|| EngineError::Params(format!("{what} `{n}`: set `{set_name}` does not exist")))?;
    let owner = owner(n.to_string());
    if set.owner.as_ref() != Some(&owner) {
        return Err(EngineError::Params(format!(
            "{what} `{n}`: set `{set_name}` is a named set that other definitions may share: give it its side in its own form (model.set.edit), or pick the region in this form"
        )));
    }
    if set.side == side {
        return Ok(Value::Object(obj));
    }
    set.side = side;
    let region = put_region(s, &owner, n, Some(set_name), set)?;
    obj.insert("set".into(), json!(region));
    Ok(Value::Object(obj))
}

/// After an edit: drop the region `owner` no longer uses.
fn prune_region(s: &mut Session, p: &Value, owner: RegionOwner) -> Result<()> {
    if let Some(owner) = owner {
        s.model.prune_owned_sets(&owner(name(p)?.to_string()));
    }
    Ok(())
}

/// Create, edit and delete commands for one kind of definition.
macro_rules! definition_commands {
    ($what:literal, $ty:ty, $id:literal, $label:literal, $doc:literal, $form:expr, $delete_form:expr, $add:ident, $replace:ident, $remove:ident,
     $CREATE:ident, $EDIT:ident, $DELETE:ident, requires: $requires:expr, exists: $exists:ident) => {
        definition_commands!($what, $ty, $id, $label, $doc, $form, $delete_form, $add, $replace, $remove, $CREATE, $EDIT, $DELETE,
            requires: $requires, exists: $exists, region: None);
    };
    ($what:literal, $ty:ty, $id:literal, $label:literal, $doc:literal, $form:expr, $delete_form:expr, $add:ident, $replace:ident, $remove:ident,
     $CREATE:ident, $EDIT:ident, $DELETE:ident, requires: $requires:expr, exists: $exists:ident, region: $region:expr) => {
        pub const $CREATE: CommandSpec = CommandSpec {
            id: concat!("model.", $id, ".create"),
            label: concat!("New ", $label),
            params: concat!($doc, " — fails if the name is taken"),
            form: Some($form),
            kind: CommandKind::Model,
            requires: $requires,
            run: |s: &mut Session, p: &Value| {
                let p = &inline_region(s, p, $region, $what)?;
                let n = name(p)?;
                s.model.$add(n, fields::<$ty>(p, $what)?)?;
        Ok(json!({"name": n}))
            },
        };
        pub const $EDIT: CommandSpec = CommandSpec {
            id: concat!("model.", $id, ".edit"),
            label: concat!("Edit ", $label),
            params: concat!($doc, " — replaces the existing definition of that name"),
            form: Some($form),
            kind: CommandKind::Model,
            requires: &[Requirement::$exists],
            run: |s: &mut Session, p: &Value| {
                let p = &inline_region(s, p, $region, $what)?;
                let n = name(p)?;
                s.model.$replace(n, fields::<$ty>(p, $what)?)?;
                prune_region(s, p, $region)?;
        Ok(json!({"name": n}))
            },
        };
        pub const $DELETE: CommandSpec = CommandSpec {
            id: concat!("model.", $id, ".delete"),
            label: concat!("Delete ", $label),
            params: r#"{"name": "…"} — refused while another definition refers to it"#,
            form: Some($delete_form),
            kind: CommandKind::Model,
            requires: &[Requirement::$exists],
            run: |s: &mut Session, p: &Value| {
                s.model.$remove(name(p)?)?;
                Ok(Value::Null)
            },
        };
    };
}

/// The parameters other than `name` and `amplitude`, read as a definition's JSON form, and the
/// amplitude it names (`None` when left out, null or empty).
fn fields_and_amplitude<T: DeserializeOwned>(p: &Value, what: &str) -> Result<(T, Option<String>)> {
    let mut obj = p.as_object().cloned().ok_or_else(|| EngineError::Params(format!("the parameters of a {what} are a JSON object")))?;
    obj.remove("name");
    // Their form has no units for the engine to convert, and nobody types them.
    if obj.get("type").and_then(Value::as_str) == Some("nodal_forces") {
        return Err(EngineError::invalid("type", "nodal forces are carried over from a solved flow: model.load.from_fluid"));
    }
    let amplitude = match obj.remove("amplitude") {
        None | Some(Value::Null) => None,
        Some(Value::String(a)) if a.is_empty() => None,
        Some(Value::String(a)) => Some(a),
        Some(other) => return Err(EngineError::Params(format!("{what}: `amplitude` is the name of an amplitude, got {other}"))),
    };
    let value = serde_json::from_value(Value::Object(obj)).map_err(|e| EngineError::Params(format!("{what}: {e}")))?;
    Ok((value, amplitude))
}

/// [`definition_commands`] for a definition that may follow an amplitude (loads, boundary
/// conditions): `amplitude` names it, and an edit that leaves it out follows none.
macro_rules! attached_definition_commands {
    ($what:literal, $ty:ty, $id:literal, $label:literal, $doc:literal, $form:expr, $delete_form:expr, $add:ident, $replace:ident, $remove:ident,
     $attach:ident, $CREATE:ident, $EDIT:ident, $DELETE:ident, requires: $requires:expr, exists: $exists:ident, region: $region:expr) => {
        pub const $CREATE: CommandSpec = CommandSpec {
            id: concat!("model.", $id, ".create"),
            label: concat!("New ", $label),
            params: concat!($doc, " — fails if the name is taken"),
            form: Some($form),
            kind: CommandKind::Model,
            requires: $requires,
            run: |s: &mut Session, p: &Value| {
                let p = &inline_region(s, p, $region, $what)?;
                let p = &region_side(s, p, $region, $what)?;
                let n = name(p)?;
                let (value, amplitude) = fields_and_amplitude::<$ty>(p, $what)?;
                s.model.$add(n, value)?;
                s.model.$attach(n, amplitude.as_deref())?;
        Ok(json!({"name": n}))
            },
        };
        pub const $EDIT: CommandSpec = CommandSpec {
            id: concat!("model.", $id, ".edit"),
            label: concat!("Edit ", $label),
            params: concat!($doc, " — replaces the existing definition of that name"),
            form: Some($form),
            kind: CommandKind::Model,
            requires: &[Requirement::$exists],
            run: |s: &mut Session, p: &Value| {
                let p = &inline_region(s, p, $region, $what)?;
                let p = &region_side(s, p, $region, $what)?;
                let n = name(p)?;
                let (value, amplitude) = fields_and_amplitude::<$ty>(p, $what)?;
                // Let go of the old amplitude first: the new kind may take none.
                s.model.$attach(n, None)?;
                s.model.$replace(n, value)?;
                s.model.$attach(n, amplitude.as_deref())?;
                prune_region(s, p, $region)?;
        Ok(json!({"name": n}))
            },
        };
        pub const $DELETE: CommandSpec = CommandSpec {
            id: concat!("model.", $id, ".delete"),
            label: concat!("Delete ", $label),
            params: r#"{"name": "…"} — refused while another definition refers to it"#,
            form: Some($delete_form),
            kind: CommandKind::Model,
            requires: &[Requirement::$exists],
            run: |s: &mut Session, p: &Value| {
                s.model.$remove(name(p)?)?;
                Ok(Value::Null)
            },
        };
    };
}

pub const MATERIAL_PHASE_CHANGE: CommandSpec = CommandSpec {
    id: "model.material.phase_change",
    label: "Phase Change",
    params: r#"{"name": "Aluminium", "phase_change": {"latent_heat": 3.97e11, "solidus": 655, "liquidus": 660} | null} — the latent heat released between the liquidus and the solidus (equal for a pure substance; null removes it); needs the material's specific heat. A fluid domain of the material melts and freezes, and stops flowing where it has frozen"#,
    form: Some(super::forms::MATERIAL_PHASE_CHANGE),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run: |s: &mut Session, p: &Value| {
        change_material(s, p, |m, p| {
            m.phase_change = req(p, "phase_change")?;
            Ok(())
        })
    },
};

definition_commands!(
    "set",
    Set,
    "set",
    "Set",
    r#"{"name": "root", "geometry": [{"body": "Body1", "face": "F2:top"}, {"body": "Body1", "edge": "…"}, {"body": "Body1", "vertex": "…"}, {"body": "Body1"}], "nodes": [labels], "elements": [labels], "faces": [{"element": 1, "face": 3}], "edges": [{"element": 1, "edge": 2}], "sets": ["left", "right"], "side"?: {"type": "inside"} | {"type": "outside"} | {"type": "towards", "point": [x, y, z]} | {"type": "away_from", "point": [x, y, z]} | {"type": "towards_axis", "point": [x, y, z], "direction": [dx, dy, dz]} | {"type": "away_from_axis", …} | {"type": "positive"} | {"type": "negative"}} — any of the member lists (element edges: where a 2D model's surface loads act; `sets`: every member of these sets, a union one level deep); `side` makes each shell element of the set (by geometry or label) add its face on that side, so a pressure or traction on it acts there (not contact, which shells do not take yet; plane stress, plane strain and axisymmetric elements are not shells): inside/outside of the volume the shells enclose (openings allowed; a flat region is refused), towards or away from a point or an axis, or face 1/2 by the element's own normal; decided again after every remesh; geometry members resolve against the mesh's geometry tags after every remesh (a face name also selects its split pieces `name#0`, `name#1`, …)"#,
    super::forms::SET,
    super::forms::SET_DELETE,
    add_set,
    replace_set,
    remove_set,
    SET_CREATE,
    SET_EDIT,
    SET_DELETE,
    requires: &[],
    exists: Set
);

pub const SET_FROM_REGION: CommandSpec = CommandSpec {
    id: "model.set.from_region",
    label: "Save Region as Set",
    params: r#"{"kind": "load" | "boundary_condition" | "section", "of": "push", "name": "pad"} — the region a definition was given inline (its `region` or `sets`) becomes the named set `name`: listed with the other sets, usable by other definitions, and kept when the definition is deleted. The definition then targets the set"#,
    form: Some(super::forms::SET_FROM_REGION),
    kind: CommandKind::Model,
    requires: &[],
    run: |s: &mut Session, p: &Value| {
        let of: String = req(p, "of")?;
        let owner = match req::<String>(p, "kind")?.as_str() {
            "load" => Owner::Load(of),
            "boundary_condition" => Owner::BoundaryCondition(of),
            "section" => Owner::Section(of),
            other => return Err(EngineError::Params(format!("kind `{other}` owns no region: load, boundary_condition or section"))),
        };
        let n = name(p)?;
        s.model.save_region_as_set(&owner, n)?;
        Ok(json!({"name": n}))
    },
};

definition_commands!(
    "material",
    Material,
    "material",
    "Material",
    r#"{"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3} | {"type": "engineering_constants", "young": [E1, E2, E3], "poisson": [ν12, ν13, ν23], "shear": [G12, G13, G23]}, "density": 7.85e-9, "fluid": {"type": "newtonian", "viscosity": 1.0e-9} (dynamic viscosity) | {"type": "power_law", "consistency": K, "index": n, "reference_shear_rate"?: 1 (default 1/s)} (η = K (γ̇/γ̇_ref)^(n−1): K is the viscosity at the reference rate) | {"type": "carreau_yasuda", "zero_shear_viscosity": η₀, "infinite_shear_viscosity"?: η∞ (default 0, at most η₀), "time_constant": λ, "a"?: 2, "index": n} (η = η∞ + (η₀ − η∞) (1 + (λγ̇)^a)^((n−1)/a)) | {"type": "cross", "zero_shear_viscosity": η₀, "time_constant": λ, "index": n (0 < n < 1)} (η = η₀ / (1 + (λγ̇)^(1−n))) | {"type": "cross_wlf", "d1", "d2" (temperature), "a1", "a2" (temperature difference), "critical_stress": τ*, "index": n (0 < n < 1)} (η = η₀ / (1 + (η₀ γ̇/τ*)^(1−n)), η₀ = D1 exp(−A1 (T − D2) / (A2 + T − D2)); needs heat in the fluid domain) (γ̇ the local shear rate; n from 0 to 5; a fluid needs a density), "plastic": {…} (see model.material.plasticity), "damage": {…}, "erosion": {…} (see model.material.damage), "hyperelastic": {"type": "neo_hookean"} | {"type": "mooney_rivlin", "c01": 0.1} (C10 = μ/2 − C01) | {"type": "yeoh", "c20": -0.01, "c30": 0.001} (C10 = μ/2) (large strain in nonlinear steps, from the isotropic constants: μ = E/(2(1 + ν)), κ = E/(3(1 − 2ν)); without it an elastic material is St Venant–Kirchhoff there), "thermal": {"conductivity": 0.05 | [kx, ky, kz], "specific_heat": 4.6e8, "expansion": 1.2e-5 | [αx, αy, αz], "reference_temperature": 20 (zero thermal strain; default 0 °C)} (heat transfer and thermal strain; each key optional), "electromagnetic": {"permittivity": 1, "permeability": 1} (relative εᵣ and μᵣ, for cavity steps; each defaults to 1), "pvt": {…} (see model.material.pvt), "phase_change": {…} (see model.material.phase_change), "fatigue": {…} (stress-life data, see model.material.fatigue), "temperature_dependent": {"conductivity": [[20, 0.05], [200, 0.045]], "specific_heat": [[T, c], …], "density": [[T, ρ], …], "viscosity": [[T, μ], …]} (each optional, 2 to 256 rows of rising temperature, linear between them; each needs its constant, which the solvers that do not follow the table use)} — numbers in the display units (model.units), or with their unit ("210 GPa")"#,
    super::forms::MATERIAL,
    super::forms::MATERIAL_DELETE,
    add_material,
    replace_material,
    remove_material,
    MATERIAL_CREATE,
    MATERIAL_EDIT,
    MATERIAL_DELETE,
    requires: &[],
    exists: Material
);

/// Material `n`, or the error that it does not exist.
fn material<'a>(s: &'a Session, n: &str) -> Result<&'a Material> {
    s.model.material(n).ok_or_else(|| EngineError::Params(format!("material `{n}` does not exist")))
}

/// A copy of material `name` with `change` applied, put back through the model's validation.
fn change_material(s: &mut Session, p: &Value, change: impl FnOnce(&mut Material, &Value) -> Result<()>) -> Result<Value> {
    let n = name(p)?;
    let mut m = material(s, n)?.clone();
    change(&mut m, p)?;
    s.model.replace_material(n, m)?;
    Ok(json!({"name": n}))
}

pub const MATERIAL_STRENGTH: CommandSpec = CommandSpec {
    id: "model.material.strength",
    label: "Material strength",
    params: r#"{"name": "Steel", "yield": 235, "ultimate"?: 360} - explicit yield and optional ultimate tensile strengths in display stress units; does not change plasticity. Read by the safety_factor contour (yield) and by the fatigue assessment (model.fatigue.set: the ultimate strength for Goodman, Gerber and the static check, the yield strength for Soderberg and the yield check)"#,
    form: Some(super::forms::MATERIAL_STRENGTH),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run: |s: &mut Session, p: &Value| {
        change_material(s, p, |m, p| {
            m.strength = Some(fields::<Strength>(p, "material strength")?);
            Ok(())
        })
    },
};

pub const MATERIAL_FATIGUE: CommandSpec = CommandSpec {
    id: "model.material.fatigue",
    label: "Fatigue Data",
    params: r#"{"name": "Steel", "fatigue": {"curve": {"type": "basquin", "coefficient": σf′, "exponent": b} (σ_a = σf′ (2N)^b in reversals, -1 < b < 0; the cycle form S = A N^b has A = σf′ 2^b) | {"type": "table", "points": [{"cycles": 1e3, "amplitude": 500}, {"cycles": 1e6, "amplitude": 250}, …]} (2 to 64 points, cycles rising from 0.5 and amplitudes falling, straight lines on log-log axes, the end segments extended beyond them), "endurance_limit"?: Se (infinite life at and below it; the safety factor is against it)} | null} — the stress-life (S-N) data of a material for fully reversed cycles of smooth specimens (null removes it): read only by the fatigue post-processing (model.fatigue.set, results.fatigue), so results stay current. The strengths the assessment needs are the material's own, set with model.material.strength: the ultimate strength (Goodman, Gerber, and the static check of the peak stress) and the yield strength (Soderberg, and the check for yield). The data is the user's: FieldCraft ships none. Stresses in the display units"#,
    form: Some(super::forms::MATERIAL_FATIGUE),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run: |s: &mut Session, p: &Value| {
        change_material(s, p, |m, p| {
            // The strengths are the material's own (`strength`), so that it has one yield strength.
            if let Some(key) = ["ultimate_strength", "yield_strength"].into_iter().find(|k| p.get("fatigue").is_some_and(|f| f.get(*k).is_some())) {
                return Err(EngineError::Params(format!(
                    "fatigue: `{key}` is not fatigue data: give the material's strengths with model.material.strength (\"yield\", \"ultimate\"), which the fatigue assessment reads"
                )));
            }
            m.fatigue = req(p, "fatigue")?;
            Ok(())
        })
    },
};

pub const MATERIAL_PLASTICITY: CommandSpec = CommandSpec {
    id: "model.material.plasticity",
    label: "Plasticity",
    params: r#"{"name": "Steel", "plastic": {"type": "bilinear", "yield_stress": 250, "hardening_modulus": 1000, "hardening": "isotropic|kinematic"} | {"type": "table", "points": [{"strain": 0, "stress": 250}, {"strain": 0.1, "stress": 300}]} | {"type": "johnson_cook", "a": 792, "b": 510, "n": 0.26, "c": 0.014, "m": 1.03, "reference_strain_rate": 1, "room_temperature": 294, "melt_temperature": 1793, "specific_heat": 4.77e8, "taylor_quinney": 0.9} | null} — von Mises plasticity of an isotropic material (null removes it); explicit dynamics uses it, the linear solver the elastic constants alone"#,
    form: Some(super::forms::MATERIAL_PLASTICITY),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run: |s: &mut Session, p: &Value| {
        change_material(s, p, |m, p| {
            m.plastic = req(p, "plastic")?;
            Ok(())
        })
    },
};

pub const MATERIAL_PVT: CommandSpec = CommandSpec {
    id: "model.material.pvt",
    label: "PVT",
    params: r#"{"name": "PP", "pvt": {"type": "tait", "melt": {"b1": 1.23e-3, "b2": 9.0e-7, "b3": 8.0e7, "b4": 4.5e-3}, "solid": {"b1": 1.14e-3, "b2": 4.0e-7, "b3": 1.5e8, "b4": 3.5e-3}, "b5": 400, "b6": 2.5e-7, "b7": 5.0e-5, "b8": 0.1, "b9": 4.0e-8} | null} — specific volume against temperature and pressure by the modified two-domain Tait equation, v = v0 (1 − 0.0894 ln(1 + p/B)) + vt with v0 = b1 + b2 (T − b5), B = b3 exp(−b4 (T − b5)) per domain (melt above T_t = b5 + b6 p, solid at and below), vt = b7 exp(b8 (T − b5) − b9 p) in the solid (b7–b9 default 0: an amorphous polymer); null removes it. Numbers in the display units (b1, b7 specific volume; b2 per degree; b3 pressure; b4, b8 per degree; b5 temperature; b6 temperature per pressure; b9 per pressure), or with their unit. Evaluate it with model.material.specific_volume"#,
    form: Some(super::forms::MATERIAL_PVT),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run: |s: &mut Session, p: &Value| {
        change_material(s, p, |m, p| {
            m.pvt = req(p, "pvt")?;
            Ok(())
        })
    },
};

pub const MATERIAL_SPECIFIC_VOLUME: CommandSpec = CommandSpec {
    id: "model.material.specific_volume",
    label: "Specific Volume",
    params: r#"{"name": "PP", "temperature": 200, "pressure": 50} — a material's specific volume and density at a temperature and pressure (pressure default 0): from its PVT behaviour (`model`: "tait", with the transition temperature at that pressure and the `domain`, melt or solid), else its constant density (`model`: "constant"); refused for a state outside the Tait equation's range"#,
    form: Some(super::forms::MATERIAL_SPECIFIC_VOLUME),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run: |s: &mut Session, p: &Value| {
        let n = name(p)?;
        let m = material(s, n)?;
        let temperature: f64 = req(p, "temperature")?;
        let pressure: f64 = opt(p, "pressure")?.unwrap_or(0.0);
        let mut reply = json!({"name": n, "temperature": temperature, "pressure": pressure});
        match &m.pvt {
            Some(pvt) => {
                let state = pvt.evaluate(temperature, pressure).map_err(|e| EngineError::Params(format!("material `{n}`: {e}")))?;
                reply["model"] = json!("tait");
                reply["specific_volume"] = json!(state.specific_volume);
                reply["density"] = json!(state.density);
                reply["transition_temperature"] = json!(state.transition_temperature);
                reply["domain"] = json!(state.domain);
            }
            None => {
                let rho = m.density.ok_or_else(|| EngineError::Params(format!("material `{n}` has neither a density nor PVT behaviour")))?;
                reply["model"] = json!("constant");
                reply["specific_volume"] = json!(1.0 / rho);
                reply["density"] = json!(rho);
            }
        }
        Ok(reply)
    },
};

pub const MATERIAL_DAMAGE: CommandSpec = CommandSpec {
    id: "model.material.damage",
    label: "Damage",
    params: r#"{"name": "Steel", "damage": {"type": "johnson_cook", "d1": 0.05, "d2": 3.44, "d3": -2.12, "d4": 0.002, "d5": 0.61} | null, "erosion": {"plastic_strain": 1.0} | null} — damage to failure and element erosion of a plastic material (each key optional; null removes it); a failed element is eroded in explicit dynamics"#,
    form: Some(super::forms::MATERIAL_DAMAGE),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run: |s: &mut Session, p: &Value| {
        change_material(s, p, |m, p| {
            // Absent leaves a field as it is; null removes it.
            let (damage, erosion) = (opt(p, "damage")?, opt(p, "erosion")?);
            if damage.is_none() && erosion.is_none() {
                return Err(EngineError::Params("give `damage`, `erosion` or both".into()));
            }
            if let Some(d) = damage {
                m.damage = d;
            }
            if let Some(e) = erosion {
                m.erosion = e;
            }
            Ok(())
        })
    },
};

definition_commands!(
    "section",
    Section,
    "section",
    "Section",
    r#"{"name": "web", "set": "all" (or "region": {set members}, owned by the section, or "sets": ["web", "flange"], their union), "material": "Steel", "kind": {"type": "solid"} | {"type": "shell", "thickness": 2, "offset": 0 (-0.5..=0.5 of the thickness), "points": 5} | {"type": "beam", "profile": {"type": "rectangle", "width", "height"} | {"type": "circle", "radius"} | {"type": "pipe", "radius", "thickness"} | {"type": "i", "height", "width", "web", "flange"} | {"type": "box", "width", "height", "thickness"} | {"type": "general", "area", "iy", "iz", "torsion", "shear_y", "shear_z"} (section properties in the local axes: iy = ∫ z² dA, iz = ∫ y² dA, shear areas along local 1 and 2), "orientation": [x, y, z]} | {"type": "rod", "area": 10} | {"type": "plane_stress", "thickness": 1} | {"type": "plane_strain", "thickness": 1 (default)} | {"type": "generalized_plane_strain", "thickness": 1 (default)} (with "reference_point": "RP", whose Z motion and rotations about X and Y are the bounding planes' relative motion: εzz = (w + θx (y − y_RP) − θy (x − x_RP)) / thickness; an axial force and moments about X and Y act on it) | {"type": "axisymmetric", "twist": false} (2D: elements in the XY plane; axisymmetric about Y with x the radius, forces totals over the circumference; with the twist flag set to true the hoop displacement is added as degree of freedom 3, for torsion: forces and tractions may then have a Z (hoop) component and a moment [0, T, 0] on a set is a torque about the axis) | {"type": "axisymmetric_shell", "thickness": 2} (beam2 meridians of a shell of revolution about Y in an axisymmetric model, nodes on the mid-surface; the normal is node 1 → node 2 turned clockwise, and a positive pressure pushes against it), "formulation": {"integration": "full|reduced", "incompatible_modes": false, "hybrid": false, "beam_theory": "timoshenko|euler_bernoulli" (beam sections)}}"#,
    super::forms::SECTION,
    super::forms::SECTION_DELETE,
    add_section,
    replace_section,
    remove_section,
    SECTION_CREATE,
    SECTION_EDIT,
    SECTION_DELETE,
    requires: &[Requirement::Material, Requirement::Set],
    exists: Section,
    region: Some(Owner::Section)
);

/// The section kind (its `type`) that fits the elements `set` resolves to, for a section form to
/// start on (#1355): `solid` for solid elements, `beam` or `rod` for line elements, and `shell`
/// for triangles and quadrilaterals, unless the model is already 2D: a model is 2D because of its
/// sections, not where its nodes lie, so they then take the kind of its first plane stress, plane
/// strain or axisymmetric section. `None` when the set holds no element or elements of more than
/// one kind of section.
pub fn fitting_section_kind(s: &Session, set: &Set) -> Option<&'static str> {
    use fieldcraft_model::{ElementKind as K, SectionKind as S};
    let m = &s.model;
    let mut kinds = m.resolve_members(set).elements.into_iter().filter_map(|label| m.element(label)).map(|e| e.kind);
    let kind = |k: K| match k {
        K::Beam2 | K::Beam3 => "beam",
        K::Rod2 | K::Rod3 => "rod",
        _ if k.dimension() == 2 => "shell",
        _ => "solid",
    };
    let fitting = kind(kinds.next()?);
    if kinds.any(|k| kind(k) != fitting) {
        return None;
    }
    if fitting != "shell" {
        return Some(fitting);
    }
    let planar = m.sections().values().find_map(|sec| match sec.kind {
        S::PlaneStress { .. } => Some("plane_stress"),
        S::PlaneStrain { .. } => Some("plane_strain"),
        S::GeneralizedPlaneStrain { .. } => Some("generalized_plane_strain"),
        S::Axisymmetric { .. } => Some("axisymmetric"),
        _ => None,
    });
    Some(planar.unwrap_or("shell"))
}

pub const SECTION_COMPUTE: CommandSpec = CommandSpec {
    id: "model.section.compute",
    label: "Section Properties",
    params: r#"{"outline": [[y, z], ...], "holes": [[[y, z], ...], ...], "size": 1.0, "max_elements": 400000} — the properties of a beam section given by its outline, in the section's local axes (y along local 1, the profile's width; z along local 2, its height): the outer loop and optional holes, each three or more points in order round it (either way; a last point repeating the first is dropped). Exact by Green's theorem: `area`, `centroid`, the second moments about the centroid `iy` = ∫ z² dA, `iz` = ∫ y² dA and `iyz` = ∫ y z dA, and `principal` {`angle` from local 1 to the major axis, `i11` ≥ `i22`}. From Saint-Venant's warping function, solved on quadratic triangles of about `size`: the torsion constant `torsion` (J, from above), the `shear_centre` (Trefftz) and the warping constant `warping` (I_w, about the shear centre). `mesh` is the mesh solved; `convergence` is how much a solve on twice the size differs (`torsion` relative, `warping` and `shear_centre` absolute). A doubly symmetric section's numbers are a `general` profile's (its shear areas are not computed yet). Changes nothing in the model. Refusals name loop 0 (the outline) or loop k (hole k) and the point: fewer than three points, a crossing, touching or overlapping edge, a repeated point, a hole outside the outline or inside another hole; `max_elements` caps the finer mesh (4..=4000000)"#,
    form: Some(super::forms::SECTION_COMPUTE),
    kind: CommandKind::Model,
    requires: &[],
    run: section_compute,
};

pub const BEAM_ORIENTATION: CommandSpec = CommandSpec {
    id: "model.beam.orientation",
    label: "Beam Orientation",
    params: r#"{"element": 1, "orientation": [x, y, z]} — sets a per-element orientation vector for a beam2 or beam3 element, overriding its section's orientation in the solver, Nastran and LS-DYNA (Abaqus refuses one that differs from its section's); refused on any other element kind; one undo step"#,
    form: Some(super::forms::BEAM_ORIENTATION),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: beam_orientation,
};

pub const BEAM_ORIENTATION_CLEAR: CommandSpec = CommandSpec {
    id: "model.beam.orientation.clear",
    label: "Clear Beam Orientation",
    params: r#"{"element": 1} — removes a per-element beam orientation override so the element uses its section's orientation; one undo step"#,
    form: Some(super::forms::BEAM_ORIENTATION_CLEAR),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: beam_orientation_clear,
};

fn beam_orientation(s: &mut Session, p: &Value) -> Result<Value> {
    let elem = super::label(p, "element")?;
    let orientation = super::xyz(p, "orientation")?;
    s.model.set_beam_orientation(elem, orientation)?;
    Ok(json!({"element": elem, "orientation": orientation}))
}

fn beam_orientation_clear(s: &mut Session, p: &Value) -> Result<Value> {
    let elem = super::label(p, "element")?;
    let cleared = s.model.clear_beam_orientation(elem);
    Ok(json!({"element": elem, "cleared": cleared}))
}

/// A section outline's `[y, z]` points (a last point that repeats the first dropped); the
/// solver refuses loops of fewer than three points by name.
fn section_loop(v: &Value, what: &str) -> Result<Vec<[f64; 2]>> {
    let max = fieldcraft_solver::section::MAX_POINTS;
    let bad = || EngineError::Params(format!("`{what}` must be a list of at most {max} [y, z] points"));
    let raw = v.as_array().filter(|a| a.len() <= max + 1).ok_or_else(bad)?;
    let mut points = raw
        .iter()
        .map(|p| match p.as_array().map(Vec::as_slice) {
            Some([y, z]) => y.as_f64().zip(z.as_f64()).map(|(y, z)| [y, z]).filter(|c| c.iter().all(|v| v.is_finite())),
            _ => None,
        })
        .collect::<Option<Vec<_>>>()
        .ok_or_else(bad)?;
    if points.len() > 3 && points.first() == points.last() {
        points.pop();
    }
    if points.len() > max {
        return Err(bad());
    }
    Ok(points)
}

fn section_compute(s: &mut Session, p: &Value) -> Result<Value> {
    use fieldcraft_solver::section;

    let mut loops = vec![section_loop(p.get("outline").ok_or_else(|| EngineError::Params("give the section's `outline`".into()))?, "outline")?];
    if let Some(h) = p.get("holes") {
        let list = h.as_array().ok_or_else(|| EngineError::Params("`holes` must be a list of outlines".into()))?;
        // Counted before any hole is converted: empty holes add no points to the total below.
        if list.len() > section::MAX_HOLES {
            return Err(EngineError::Solver(fieldcraft_solver::Error::Limit(format!(
                "the outline has {} holes; the limit is {}",
                list.len(),
                section::MAX_HOLES
            ))));
        }
        let max = section::MAX_POINTS;
        let mut points = loops.iter().map(Vec::len).sum::<usize>();
        for hole in list {
            let hole = section_loop(hole, "holes")?;
            // Refused as the total passes the cap, not once every hole is stored.
            points += hole.len();
            if points > max {
                return Err(EngineError::Solver(fieldcraft_solver::Error::Limit(format!(
                    "the outline has more than {max} points; the limit is {max}"
                ))));
            }
            loops.push(hole);
        }
    }
    let size: f64 = req(p, "size")?;
    let max_elements = super::mesh::optional_count(p, "max_elements", 400_000, 4..=4_000_000)?;
    let opts = section::Options { size, max_elements, max_factor_entries: fieldcraft_solver::Limits::default().max_factor_entries };
    let threads = s.limits.threads.clamp(1, fieldcraft_parallel::MAX_THREADS);
    let r = super::solve::with_threads(threads, || section::compute(&loops, &opts)).map_err(|e| match e {
        section::Error::Mesh(e) => EngineError::Mesh(e),
        section::Error::Solve(e) => EngineError::Solver(e),
    })?;
    let g = r.geometric;
    let (angle, i11, i22) = g.principal();
    Ok(json!({
        "area": g.area,
        "centroid": g.centroid,
        "iy": g.iy,
        "iz": g.iz,
        "iyz": g.iyz,
        "principal": {"angle": angle, "i11": i11, "i22": i22},
        "torsion": r.fine.torsion,
        "shear_centre": r.fine.shear_centre,
        "warping": r.fine.warping,
        "mesh": {"size": size, "elements": r.fine.elements, "nodes": r.fine.nodes},
        "convergence": {
            "elements": r.coarse.elements,
            "torsion": r.torsion_change(),
            "warping": r.warping_change(),
            "shear_centre": r.shear_centre_change(),
        },
    }))
}

definition_commands!(
    "reference point",
    ReferencePoint,
    "reference_point",
    "Reference Point",
    r#"{"name": "RP", "xyz": [x, y, z], "label": 0} — label: its node label in decks (default: the highest free label, kept through remeshes)"#,
    super::forms::REFERENCE_POINT,
    super::forms::REFERENCE_POINT_DELETE,
    add_reference_point,
    replace_reference_point,
    remove_reference_point,
    REFERENCE_POINT_CREATE,
    REFERENCE_POINT_EDIT,
    REFERENCE_POINT_DELETE,
    requires: &[],
    exists: ReferencePoint
);

definition_commands!(
    "coupling",
    Coupling,
    "coupling",
    "Coupling",
    r#"{"name": "pad", "reference_point": "RP", "set": "hole", "kind": "kinematic|distributing", "dofs": [1, 2, 3, 4, 5, 6] (default all)}"#,
    super::forms::COUPLING,
    super::forms::COUPLING_DELETE,
    add_coupling,
    replace_coupling,
    remove_coupling,
    COUPLING_CREATE,
    COUPLING_EDIT,
    COUPLING_DELETE,
    requires: &[Requirement::ReferencePoint, Requirement::Set],
    exists: Coupling
);

definition_commands!(
    "point mass",
    PointMass,
    "mass",
    "Point Mass",
    r#"{"name": "motor", "target": {"set": "…"} | {"reference_point": "…"}, "mass": 2.5 | [mx, my, mz] (per global direction), "inertia": [I11, I22, I33, I12, I13, I23] (tensor about the node in global axes; needs rotations: a reference point)} — at every node of the target, each with the full value"#,
    super::forms::MASS,
    super::forms::MASS_DELETE,
    add_mass,
    replace_mass,
    remove_mass,
    MASS_CREATE,
    MASS_EDIT,
    MASS_DELETE,
    requires: &[Requirement::Target],
    exists: Mass
);

definition_commands!(
    "spring",
    Spring,
    "spring",
    "Spring or Dashpot",
    r#"{"name": "mount", "type": "spring", "stiffness": 1000 | "type": "dashpot", "coefficient": 5, "first": {"set": "…"} | {"reference_point": "…"}, "second": (optional; without it each node of `first` connects to the ground; with it each end is one node), "direction": {"dof": 1..6} (4–6: torsional) | {"vector": [x, y, z]} | "line" (along the two ends, two-point only)} — dashpots act in explicit dynamic and harmonic steps; static and frequency steps ignore them"#,
    super::forms::SPRING,
    super::forms::SPRING_DELETE,
    add_spring,
    replace_spring,
    remove_spring,
    SPRING_CREATE,
    SPRING_EDIT,
    SPRING_DELETE,
    requires: &[Requirement::Target],
    exists: Spring
);

definition_commands!(
    "connector",
    Connector,
    "connector",
    "Connector",
    r#"{"name": "pin", "kind": "rigid|hinge|slider|cylindrical|spherical|planar|bushing", "first": {"set": "…"} | {"reference_point": "…"}, "second": (optional; without it `first` connects to ground), "axis": [x, y, z] (optional local axis 1; default [1, 0, 0]), "axis2": [x, y, z] (optional vector in the 1–2 plane), "stiffness": [k1, k2, k3, kr1, kr2, kr3] (optional local stiffness on unconstrained DOFs), "damping": [c1, c2, c3, cr1, cr2, cr3] (optional local damping on unconstrained DOFs)}"#,
    super::forms::CONNECTOR,
    super::forms::CONNECTOR_DELETE,
    add_connector,
    replace_connector,
    remove_connector,
    CONNECTOR_CREATE,
    CONNECTOR_EDIT,
    CONNECTOR_DELETE,
    requires: &[Requirement::Target],
    exists: Connector
);

attached_definition_commands!(
    "boundary condition",
    BoundaryCondition,
    "boundary_condition",
    "Boundary Condition",
    r#"{"name": "clamp", "type": "fixed", "target": {"set": "root"} | {"reference_point": "RP"} | {"region": {"geometry": [{"body": "Body1", "face": "F2"}], "nodes": [...], …} (the members model.set.create takes, owned by the boundary condition: no set is listed, it goes when the boundary condition is deleted; model.set.from_region names it)} | {"sets": ["left", "right"]} (their union)} | {"name", "type": "displacement", "target", "values": [u1, u2, u3, ur1, ur2, ur3] (null leaves a degree of freedom free)} | {"name", "type": "symmetry", "target", "plane": "x|y|z" | {"normal": [nx, ny, nz]} (the plane's normal; an inclined plane holds n · u = 0 and the rotations about its in-plane axes)} | {"name", "type": "perfect_conductor", "target": {"set": "…"} (element faces: E × n = 0)} | {"name", "type": "conductor", "target": {"set": "…"}, "conductivity": 5.8e7 (electrical conductivity: S/m in every preset, or with its unit, "58 MS/m"), "permeability": 1 (relative, default 1)} (element faces of an unmeshed metal wall: cavity steps hold it as a perfect conductor and give each mode's quality factor from the power it absorbs through its surface resistance; driven steps take it by its surface impedance) | {"name", "type": "waveguide_port", "target": {"set": "…"}, "port": 1} (the element faces of a waveguide's or a coaxial line's cross-section where a driven step's mode enters and leaves: TE₁₀ of a rectangle, TEM of a ring whose two rims are on conductors; ports numbered 1 to 64) | {"name", "type": "lumped_port", "target": {"set": "…"}, "port": 1, "resistance": 50 (the reference resistance: Ω in every preset, or with its unit), "direction": [x, y, z] (along the gap, from one conductor to the other: the way the port's voltage is counted)} (element faces of a flat rectangle on the model's boundary, its two ends across `direction` on conductors: a source of that resistance that feeds a driven step across the gap; small against the wavelength; numbered together with the waveguide ports) | {"name", "type": "absorbing", "target": {"set": "…"}} (element faces of the model's outer boundary where a driven step's waves leave as into open space) | {"name", "type": "matched_layer", "target": {"set": "…"}, "reflection": 1e-6} (elements of a shell around the rest of the model's box where a driven step's waves decay; reflection between 0 and 1, at normal incidence there and back) | {"name", "type": "frictionless", "target": {"set": "…"}} (element faces, flat or curved, or a 2D model's element edges: the motion normal to them is held at zero, along them free) | {"name", "type": "cylindrical", "target": {"set": "…"}, "origin": [x, y, z] (a point on the axis), "axis": [ax, ay, az], "radial": 0, "axial": null, "tangential": 0} (each node held about the axis in any of its radial, axial and tangential displacements, at zero or a value; null or left out is free; a node on the axis holds only its axial one); "amplitude": "ramp" (optional, a displacement or a temperature: its value times the amplitude's factor at each time of an explicit dynamic or transient heat step; refused in steps without a time) — active in the steps that list it (model.step.activate)"#,
    super::forms::BOUNDARY_CONDITION,
    super::forms::BOUNDARY_CONDITION_DELETE,
    add_boundary_condition,
    replace_boundary_condition,
    remove_boundary_condition,
    set_boundary_condition_amplitude,
    BOUNDARY_CONDITION_CREATE,
    BOUNDARY_CONDITION_EDIT,
    BOUNDARY_CONDITION_DELETE,
    requires: &[Requirement::Target],
    exists: BoundaryCondition,
    region: Some(Owner::BoundaryCondition)
);

attached_definition_commands!(
    "load",
    Load,
    "load",
    "Load",
    r#"Every "set" of a load may instead be "region": {set members} or "sets": [names], and a "target": {"region": …} or {"sets": […]}: a region owned by the load (no set is listed, it goes with the load; model.set.from_region names it), or the union of the sets. {"name": "push", "type": "force|moment", "target": {"set": "…"} | {"reference_point": "…"}, "vector": [x, y, z], "distribution": "total" (default: the vector is the total, split by area over the set's faces, or equally over its nodes) | "per_node" (at every node: depends on the mesh)} | {"name", "type": "traction", "set", "vector" (per area, on the set's faces)} | {"name", "type": "pressure", "set", "magnitude" (positive pushes in)} (a pressure or traction may also give "side": as model.set.create's, for its own region (one given inline or picked in its form): the side of its shell elements it acts on; null clears it, left out keeps it) | {"name", "type": "gravity", "acceleration": [x, y, z], "set" (optional, default the whole model)} | {"name", "type": "body_force", "set", "vector" (per volume)} | {"name", "type": "pipe_pressure", "set" (beam elements whose profile is a pipe with a bore), "internal", "external" (the pressures inside and around the pipes, default 0, not both zero; they stress the wall and act on the pipes' closed ends)} | {"name", "type": "hydrostatic_pressure", "set" (element faces), "density" (the liquid's), "level" (the free surface's height along the up direction), "gravity" (optional, default the model's gravity load's magnitude), "up": [x, y, z] (optional, default opposite to the model's gravity load): pressure ρ g max(0, level − x·normalized(up)) pushing into the faces} | {"name", "type": "bearing_load", "set" (cylindrical element faces), "origin": [x, y, z] (on the axis), "axis": [x, y, z], "force": [x, y, z] (normal to the axis): radial compressive pressure cos φ (a + b sin φ) on the half of the faces the force points to (p₀ cos φ when symmetric), balancing the force with zero transverse resultant and refused if tension is needed} | {"name", "type": "remote_load", "set" (faces, edges or nodes), "point": [x, y, z], "force": [x, y, z], "moment": [x, y, z] (default 0, not both zero): nodal forces whose total force and moment about the point are these} | {"name", "type": "centrifugal", "angular_velocity" (rad per time unit), "point": [x, y, z] (on the axis), "axis": [x, y, z], "set" (optional)} | {"name", "type": "surface_flux", "set", "flux" (heat per area into the set's faces)} | {"name", "type": "convection", "set", "film" (film coefficient h), "sink" (surrounding temperature): heat flux h (sink − T) into the set's faces} | {"name", "type": "radiation", "set", "emissivity" (0 < ε ≤ 1), "ambient" (the surroundings' temperature): heat flux ε σ (T⁴ − ambient⁴) out of the set's faces, to the surroundings only (no view factors between faces)} | {"name", "type": "heat_source", "set", "power" (heat per volume in the set's elements)} | {"name", "type": "temperature", "target": {"set": "…"} | {"reference_point": "…"}, "value" (a temperature that strains the material in stress steps)} | {"name", "type": "temperature_field", "target": {"set": "…"}, "expression": "sqrt(x^2 + y^2) + z" (the temperature at each node from its coordinates: + - * / ^, parentheses, pi, sqrt, abs, exp, ln, log10, sin, cos, tan, asin, acos, atan, atan2, min, max, pow; radians), "length_unit": "mm", "temperature_unit": "°C" (the units the expression is written in; left out, the input units') (a temperature that varies over the part and strains it in stress steps)} | {"name", "type": "dipole", "point": [x, y, z], "moment": [x, y, z] (current moment I·l in A·m)} | {"name", "type": "plane_wave", "direction": [x, y, z], "field": [x, y, z] (E₀ in V/m at the origin, normal to the direction; the step solves for the scattered field)} — electromagnetic sources drive driven steps; heat loads act in heat transfer and coupled steps; 2D models: in-plane vectors, surface loads on element edges; "amplitude": "ramp" (optional, forces, moments, tractions, pressures, gravity, body forces, surface fluxes and heat sources: the load times the amplitude's factor at each time of an explicit dynamic or transient heat step; refused in steps without a time); active in the steps that list it (model.step.activate)"#,
    super::forms::LOAD,
    super::forms::LOAD_DELETE,
    add_load,
    replace_load,
    remove_load,
    set_load_amplitude,
    LOAD_CREATE,
    LOAD_EDIT,
    LOAD_DELETE,
    requires: &[],
    exists: Load,
    region: Some(Owner::Load)
);

definition_commands!(
    "amplitude",
    Amplitude,
    "amplitude",
    "Amplitude",
    r#"{"name": "ramp", "type": "tabular", "points": [{"time": 0, "value": 0}, {"time": 1, "value": 1}] (1 to 1000000 points, times rising strictly; linear between them, held at the first and last values outside them)} | {"name", "type": "smooth_step", "start_time": 0, "start_value": 0, "end_time": 1, "end_value": 1} (a0 + (a1 − a0)(10ξ³ − 15ξ⁴ + 6ξ⁵), ξ = (t − t0) / (t1 − t0) clamped to [0, 1]: no jump in rate or acceleration at either end) | {"name", "type": "periodic", "frequency": 6.283 (ω, radians per time unit), "start_time": 0 (t0, default 0), "a0": 0, "terms": [{"a": 0, "b": 1}] (1 to 64 terms: A0 + Σₙ Aₙ cos nω(t − t0) + Bₙ sin nω(t − t0); A0 before t0)} — a time history of a factor that scales the loads and boundary conditions naming it (their `amplitude`) in explicit dynamic and transient heat transfer steps; steps without a time (static, nonlinear static, buckling, steady heat) refuse it"#,
    super::forms::AMPLITUDE,
    super::forms::AMPLITUDE_DELETE,
    add_amplitude,
    replace_amplitude,
    remove_amplitude,
    AMPLITUDE_CREATE,
    AMPLITUDE_EDIT,
    AMPLITUDE_DELETE,
    requires: &[],
    exists: Amplitude
);

pub const AMPLITUDE_IMPORT_CSV: CommandSpec = CommandSpec {
    id: "model.amplitude.import_csv",
    label: "Import Amplitudes from CSV",
    params: r#"{"path": "loads.csv", "time"?: "time", "channels"?: ["Fx", {"column": "Fz", "name": "push_z"}], "prefix"?: "run1_", "time_unit"?: "s", "separator"?: "auto" | "," | ";" | "tab", "decimal"?: "auto" | "." | ",", "replace"?: false} — reads a CSV file with one time column (first column when `time` is left out) and named channel columns, creating one tabular amplitude per chosen channel (every non-time column when `channels` is left out; up to 1000000 points per curve). Supports `,`, `;`, and tab separators and `.` or `,` decimal marks; refuses non-increasing times, NaN/non-finite values, or missing columns with the line number; converts times from `time_unit` (default "s") to seconds. Replies {amplitudes: [{name, column, points, value_range}], points, time_column, time_range, time_unit, separator, decimal}"#,
    form: Some(super::forms::AMPLITUDE_IMPORT_CSV),
    kind: CommandKind::Model,
    requires: &[],
    run: amplitude_import_csv,
};

fn amplitude_import_csv(s: &mut Session, p: &Value) -> Result<Value> {
    use fieldcraft_io::csv::{self, CsvOptions, DecimalMark, Separator};
    use fieldcraft_io::roots::Access;
    use fieldcraft_model::units::{Quantity, Unit};

    #[derive(serde::Deserialize)]
    #[serde(deny_unknown_fields)]
    struct NamedChannel {
        column: String,
        name: String,
    }

    #[derive(serde::Deserialize)]
    #[serde(untagged)]
    enum ChannelSpec {
        Column(String),
        Named(NamedChannel),
    }

    let path = super::file_param(s, p, "path", Access::Read)?;
    let time_col_raw: Option<String> = opt(p, "time")?;
    let time_col = time_col_raw.as_deref().map(str::trim).filter(|t| !t.is_empty());

    let channel_specs: Option<Vec<ChannelSpec>> = opt(p, "channels")?;
    if let Some(specs) = &channel_specs {
        if specs.is_empty() {
            return Err(EngineError::invalid("channels", "select at least one channel (or leave `channels` out to import all channels)"));
        }
        if specs.len() > csv::MAX_COLUMNS {
            return Err(EngineError::invalid("channels", format!("at most {} channels may be selected", csv::MAX_COLUMNS)));
        }
    }
    let wanted_cols: Option<Vec<&str>> = channel_specs.as_ref().map(|specs| {
        specs
            .iter()
            .map(|c| match c {
                ChannelSpec::Column(col) => col.trim(),
                ChannelSpec::Named(named) => named.column.trim(),
            })
            .collect()
    });
    let explicit_names: Option<Vec<Option<&str>>> = channel_specs.as_ref().map(|specs| {
        specs
            .iter()
            .map(|c| match c {
                ChannelSpec::Column(_) => None,
                ChannelSpec::Named(named) => Some(named.name.as_str()),
            })
            .collect()
    });

    let prefix_raw: Option<String> = opt(p, "prefix")?;
    let prefix = prefix_raw.as_deref().filter(|v| !v.is_empty());

    let time_unit_raw: Option<String> = opt(p, "time_unit")?;
    let time_unit = time_unit_raw
        .as_deref()
        .map(str::trim)
        .filter(|u| !u.is_empty())
        .map(Unit::parse)
        .transpose()
        .map_err(|e| EngineError::invalid("time_unit", e.to_string()))?;
    if let Some(unit) = &time_unit {
        Quantity::Time.to_si(0.0, unit).map_err(|e| EngineError::invalid("time_unit", e.to_string()))?;
    }

    let separator = match opt::<String>(p, "separator")?.as_deref() {
        None | Some("auto") => Separator::Auto,
        Some("," | "comma") => Separator::Comma,
        Some(";" | "semicolon") => Separator::Semicolon,
        Some("\t" | "tab") => Separator::Tab,
        Some(other) => return Err(EngineError::invalid("separator", format!("expected `auto`, `,`, `;`, or `tab`, got `{other}`"))),
    };
    let decimal = match opt::<String>(p, "decimal")?.as_deref() {
        None | Some("auto") => DecimalMark::Auto,
        Some("." | "dot") => DecimalMark::Dot,
        Some("," | "comma") => DecimalMark::Comma,
        Some(other) => return Err(EngineError::invalid("decimal", format!("expected `auto`, `.`, or `,`, got `{other}`"))),
    };
    let replace = opt::<bool>(p, "replace")?.unwrap_or(false);

    let existing_points: usize = if replace {
        0
    } else {
        s.model
            .amplitudes()
            .values()
            .filter_map(|a| match a {
                Amplitude::Tabular { points } => Some(points.len()),
                _ => None,
            })
            .fold(0usize, usize::saturating_add)
    };
    let bytes = super::file::read_file(&path, csv::MAX_BYTES)?;
    let opts = CsvOptions {
        time_column: time_col,
        channels: wanted_cols.as_deref(),
        separator,
        decimal,
        max_points: fieldcraft_model::MAX_AMPLITUDE_POINTS,
        max_total_points: csv::MAX_TOTAL_POINTS.saturating_sub(existing_points),
    };
    let mut parsed = csv::read_amplitude_csv_bytes(&bytes, &opts)?;

    if let Some(unit) = time_unit.as_ref().filter(|u| !u.is_si()) {
        for ch in &mut parsed.channels {
            for (row_idx, pt) in ch.points.iter_mut().enumerate() {
                let converted = Quantity::Time.to_si(pt.time, unit).map_err(|e| EngineError::Params(format!("line {}: {e}", row_idx + 2)))?;
                if !converted.is_finite() {
                    return Err(EngineError::Params(format!("line {}: time is out of range in seconds", row_idx + 2)));
                }
                pt.time = converted;
            }
        }
    }

    let mut prepared: Vec<(String, String, Amplitude, bool, [f64; 2], usize)> = Vec::with_capacity(parsed.channels.len());
    let mut new_count = 0usize;
    for (idx, ch) in parsed.channels.into_iter().enumerate() {
        let explicit = explicit_names.as_ref().and_then(|list| list.get(idx).copied().flatten());
        let amp_name = match explicit {
            Some(custom) => custom.to_string(),
            None => match prefix {
                Some(pre) => format!("{pre}{}", ch.column),
                None => ch.column.clone(),
            },
        };
        fieldcraft_model::check_name("amplitude", &amp_name)?;
        if prepared.iter().any(|(existing, ..)| existing == &amp_name) {
            return Err(EngineError::Params(format!("amplitude `{amp_name}` would be created more than once")));
        }
        let exists = s.model.amplitude(&amp_name).is_some();
        if exists && !replace {
            return Err(EngineError::Model(fieldcraft_model::Error::Invalid(format!("amplitude `{amp_name}` already exists"))));
        }
        if !exists {
            new_count += 1;
        }
        let (mut v_min, mut v_max) = (f64::INFINITY, f64::NEG_INFINITY);
        for pt in &ch.points {
            v_min = v_min.min(pt.value);
            v_max = v_max.max(pt.value);
        }
        let count = ch.points.len();
        let amp = Amplitude::Tabular { points: ch.points.into() };
        amp.validate().map_err(|e| EngineError::Params(format!("amplitude `{amp_name}`: {e}")))?;
        prepared.push((amp_name, ch.column, amp, exists, [v_min, v_max], count));
    }
    if s.model.amplitudes().len().saturating_add(new_count) > fieldcraft_model::MAX_DEFINITIONS {
        return Err(EngineError::Model(fieldcraft_model::Error::Limit(format!(
            "a model holds at most {} of each kind of definition",
            fieldcraft_model::MAX_DEFINITIONS
        ))));
    }

    let time_range = prepared
        .first()
        .and_then(|(_, _, amp, ..)| match amp {
            Amplitude::Tabular { points } => points.first().zip(points.last()).map(|(a, b)| [a.time, b.time]),
            _ => None,
        })
        .unwrap_or([0.0, 0.0]);
    let point_count = prepared.first().map_or(0, |(_, _, _, _, _, n)| *n);

    let mut next = s.model.clone();
    let mut summary = Vec::with_capacity(prepared.len());
    for (amp_name, col_name, amp, exists, value_range, count) in prepared {
        if exists {
            next.replace_amplitude(&amp_name, amp)?;
        } else {
            next.add_amplitude(&amp_name, amp)?;
        }
        summary.push(json!({"name": amp_name, "column": col_name, "points": count, "value_range": value_range}));
    }
    check_amplitude_text_budget(&next, fieldcraft_io::MAX_TEXT_PART_BYTES)?;
    s.model = next;

    Ok(json!({
        "amplitudes": summary,
        "points": point_count,
        "time_column": parsed.time_column,
        "time_range": time_range,
        "time_unit": time_unit.as_ref().map_or("s", Unit::symbol),
        "separator": parsed.separator.label(),
        "decimal": parsed.decimal.symbol(),
    }))
}

struct LimitedCounter {
    written: u64,
    limit: u64,
}

impl std::io::Write for LimitedCounter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.written = self.written.saturating_add(buf.len() as u64);
        if self.written > self.limit {
            return Err(std::io::Error::other("text part size limit exceeded"));
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

fn check_amplitude_text_budget(model: &fieldcraft_model::Model, text_part_cap: u64) -> Result<()> {
    let mut counter = LimitedCounter { written: 0, limit: text_part_cap };
    if serde_json::to_writer_pretty(&mut counter, &model.without_mesh()).is_err() {
        let cap_mb = text_part_cap >> 20;
        return Err(EngineError::Model(fieldcraft_model::Error::Limit(format!(
            "the model's tabular amplitudes would push `model.json` over {cap_mb} MB ({text_part_cap} bytes) so a saved file could not be reopened; import fewer channels or downsample"
        ))));
    }
    Ok(())
}

definition_commands!(
    "fluid domain",
    FluidDomain,
    "fluid_domain",
    "Fluid Domain",
    r#"{"name": "Flow", "material": "Water" (a density and fluid behaviour), "min": [x, y, z], "max": [x, y, z], "spacing": 1.0 (cubic cells; every extent a whole number of spacings), "faces": {"x_min": {"type": "velocity", "velocity": [u, v, w], "profile": "uniform|parabolic"}, "x_max": {"type": "pressure", "pressure": 0, "outflow": "uniform|convective|characteristic" (default uniform: the face at the pressure, the flow crossing it normally; convective: each cell at the pressure, the flow leaving as it arrives, with reversed cells held normal: for outlets a wake or vortices reach; characteristic: as uniform, but partially non-reflecting, letting outgoing pressure waves leave while its pressure relaxes to the given one; one face at most, CPU only, no checkpoints), "sigma": 0.25 (characteristic only: the relaxation, above 0 and at most 1)}, "y_min": {"type": "wall"} | {"type": "moving_wall", "velocity": [u, v, w] (in the face's plane)} | {"type": "slip"} | {"type": "symmetry"} (a symmetry plane of a half model: the slip face's flow and no heat through it, in the fluid and in the conducting solids it cuts, so its thermal condition stays adiabatic; a parabolic inlet peaks at it; solve.fluid adds the whole model's totals) | {"type": "periodic"} (in opposite pairs), …} (default walls), "obstacles": ["Body1"] (solid bodies of the design or imported surfaces, by name), "surfaces": [{"face": {"body": "Body1", "face": "F2:top"}, "condition": {"type": "moving_wall", "velocity": [u, v, w]}}] (obstacle faces are walls unless listed), "initial_velocity": [u, v, w], "acceleration": [x, y, z] (gravity or a driving force per mass), "tolerance": 0.1 (obstacle triangulation; default a tenth of the spacing), "thermal": {"initial_temperature": 20, "gravity": [0, -9810, 0], "expansion": 2.1e-4 (β per temperature; buoyancy needs both, Boussinesq), "faces": {"y_min": {"type": "temperature", "value": 80} | {"type": "flux", "value": 1000 (heat per area into the fluid)} | {"type": "adiabatic"}, …} (default adiabatic; a velocity inlet carries its held temperature in, a pressure outlet lets heat leave), "surfaces": [{"face": {"body": "Body1", "face": "F2:top"}, "condition": {"type": "temperature", "value": 80}}] (obstacle faces are adiabatic unless listed), "solids": [{"body": "Sink", "material": "Aluminium" (a density, a conductivity: isotropic or [kx, ky, kz] along the box's axes, and a specific heat), "power": 5 (heat generated, spread over its volume; default 0; a body that reaches a symmetry plane is part of one body continued across it, and its power is that whole body's), "limit": 95 (optional: the highest temperature it may reach, a junction or case limit; the fluid solve reports its peak against it), "radiation": {"emissivity": 0.9 (0 < ε ≤ 1), "ambient": 20 (the surroundings' temperature)} (optional: its faces that touch the fluid radiate ε σ (T⁴ − ambient⁴) to the surroundings through the fluid, no view factors between faces; the solve reports each solid's radiated power; CPU backend only so far)}] (obstacles that conduct heat, coupled to the fluid across their faces, which take no thermal condition; a step run to steady state scales their heat capacity down, which the steady temperatures do not depend on), "contacts": [{"bodies": ["Die", "Lid"] (two touching conducting solids), "resistance": 1e-5 (per area: temperature drop over heat flux)} | {"bodies", "thickness": 0.05, "conductivity": 5 (a paste's or pad's layer: resistance thickness / conductivity)}] (thermal interface layers, not resolved in the lattice: each face between the two bodies' cells adds the resistance in series; solids not listed touch perfectly)} (heat in the fluid, carried by the flow and diffused with the material's conductivity and specific heat; left out, the flow is isothermal), "porous": [{"name": "Vent", "min": [x, y, z], "max": [x, y, z] (the cells whose centres it contains), "axis": "x|y|z" (the flow's direction through it), "resistance": {"type": "darcy_forchheimer", "permeability": K (length²), "inertial": C₂ (per length; default 0)} | {"type": "loss_coefficient", "coefficient": k (Δp = k ρ u²/2 across the zone)}}] (vents, grilles, filters, perforated plates: a force per volume −(μ/K) u − (ρ C₂/2)|u| u), "fans": [{"name": "Fan", "min": [x, y, z], "max": [x, y, z], "direction": "+x|-x|+y|-y|+z|-z", "curve": [[Q, Δp], …] (volume flow increasing from 0, pressure rise not increasing; linear between points; beyond the last point the fan holds its end value, so it never brakes the flow past free delivery), "relaxation": 0.01 (how far the rise moves toward the curve per time step)}] (the pressure rise pushes the fan's cells; the solve reports each fan's operating point and each vent's flow; a fan that reaches a symmetry plane is part of one fan continued across it, and its curve is that whole fan's), "actuator_disks": [{"name": "Rotor", "center": [x, y, z], "axis": [nx, ny, nz] (thrust direction, normalised), "radius": R, "hub_radius": 0 (optional inner cutout < radius), "thickness": h, "thrust": T (axial force along axis), "torque": 0 (optional shaft swirl torque about axis, right-hand rule)}] (cylindrical rotor/propeller momentum-source zones using Guo et al. 2002 forcing, CPU only); fans, porous zones and actuator disks stay off the inlet and outlet layers, "baffles": [{"name": "Sheet", "axis": "x|y|z" (the sheet's normal), "position": 5 (on a lattice face inside the box), "conductance": 500 (per area: conductivity / thickness; 0 insulates; used with heat), "min": [x, y, z], "max": [x, y, z] (both or neither: the sheet is the part of its plane inside this box, whose sides along the sheet lie on lattice faces; left out, the whole plane)}] (thin walls: zero-thickness no-slip sheets; with heat, the heat crosses them through the conductance and the solve reports each side's temperature and heat flux; where a sheet meets a moving box wall the links through its edge take the wall's motion; closed boxes (no inlets or outlets, no periodic faces normal to a sheet), sheets clear of obstacles, laminar, without phase change or a free surface, CPU only), "refinement": [{"level": 1, "min": [x, y, z], "max": [x, y, z]}] (boxes of finer cells, one per level; see model.fluid_domain.refine), "free_surface": {"liquid": [{"min": [x, y, z], "max": [x, y, z]}]} (a free surface: the cells whose centres the `liquid` regions contain hold liquid at the start, the rest of the box is gas at zero gauge pressure, and velocity inlets inject liquid, so `liquid` may be empty for a filling; the liquid moves through the gas as a collapsing column, a filling cavity or a wave; walls, slip and periodic faces and velocity inlets, isothermal Newtonian fluid, CPU only; no surface tension); numbers in the display units (model.units), or with their unit ("2 m/s")}"#,
    super::forms::FLUID_DOMAIN,
    super::forms::FLUID_DOMAIN_DELETE,
    add_fluid_domain,
    replace_fluid_domain,
    remove_fluid_domain,
    FLUID_DOMAIN_CREATE,
    FLUID_DOMAIN_EDIT,
    FLUID_DOMAIN_DELETE,
    requires: &[Requirement::Material],
    exists: FluidDomain
);

definition_commands!(
    "fluid region",
    FluidRegion,
    "fluid_region",
    "Fluid Region",
    r#"{"name": "Wake", "material": "Air" (a density and a Newtonian viscosity), "bodies": ["Wake"] (optional: the bodies whose hex8 and wedge6 elements are the cells; empty: every such element), "boundaries": [{"faces": [{"body": "Wake", "face": "left"}], "condition": {"type": "wall"} | {"type": "moving_wall", "velocity": [u, v, w]} | {"type": "rotating_wall", "spin": [x, y, z], "about": [x, y, z]} | {"type": "inflow", "velocity": [u, v, w], "gust": 0.05 (optional, above 0 and at most 0.5 of the speed: a start-up kick that breaks a symmetric flow's symmetry)} | {"type": "outflow", "pressure": 0}}] (faces not listed are walls at rest), "periodic": [{"a": [{"body", "face"}], "b": [{"body", "face"}]}] (two face groups matched across a translation), "depth": "auto" (a mesh one cell deep between two parallel planes is two-dimensional, its plane faces paired periodic) | "three_dimensional", "initial_velocity": [u, v, w], "acceleration": [x, y, z], "mach": 0.01 (above 0 and at most 0.3: the artificial sound speed's Mach number); numbers in the display units (model.units), or with their unit ("2 m/s")}"#,
    super::forms::FLUID_REGION,
    super::forms::FLUID_REGION_DELETE,
    add_fluid_region,
    replace_fluid_region,
    remove_fluid_region,
    FLUID_REGION_CREATE,
    FLUID_REGION_EDIT,
    FLUID_REGION_DELETE,
    requires: &[Requirement::Material],
    exists: FluidRegion
);

pub const FLUID_BOUNDARY: CommandSpec = CommandSpec {
    id: "model.fluid_domain.boundary",
    label: "Inlet, Outlet or Wall",
    params: r#"{"domain": "Flow", "at": "x_min" (a box face) | {"body": "Body1", "face": "F2:top"} (an obstacle face), "condition": {"type": "velocity", "velocity": [u, v, w], "profile": "uniform|parabolic"} | {"type": "pressure", "pressure": 0, "outflow": "uniform|convective|characteristic", "sigma": 0.25 (characteristic only)} | {"type": "wall"} | {"type": "moving_wall", "velocity": [u, v, w]} | {"type": "slip"} | {"type": "symmetry"} (a symmetry plane: slip flow, and its thermal condition set adiabatic for the fluid and the solids it cuts) | {"type": "periodic"}} — sets one boundary's condition (obstacle faces take walls and moving walls); the reply's `warnings` name the inputs that are not symmetric about the domain's symmetry planes"#,
    form: Some(super::forms::FLUID_BOUNDARY),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidDomain],
    run: fluid_boundary,
};

fn fluid_boundary(s: &mut Session, p: &Value) -> Result<Value> {
    let domain: &str = req(p, "domain")?;
    let at: FluidBoundary = req(p, "at")?;
    let condition: FaceCondition = req(p, "condition")?;
    s.model.set_fluid_boundary(domain, at, condition)?;
    let warnings = s.model.fluid_domain(domain).map(FluidDomain::symmetry_warnings).unwrap_or_default();
    let mut reply = json!({"domain": domain});
    if !warnings.is_empty() {
        reply["warnings"] = json!(warnings);
    }
    Ok(reply)
}

pub const FLUID_THERMAL_BOUNDARY: CommandSpec = CommandSpec {
    id: "model.fluid_domain.thermal_boundary",
    label: "Temperature or Heat Flux",
    params: r#"{"domain": "Flow", "at": "x_min" (a box face) | {"body": "Body1", "face": "F2:top"} (an obstacle face), "condition": {"type": "temperature", "value": 80} | {"type": "flux", "value": 1000 (heat per area into the fluid)} | {"type": "adiabatic"}} — sets one boundary's thermal condition; the domain needs `thermal` settings (model.fluid_domain.edit)"#,
    form: Some(super::forms::FLUID_THERMAL_BOUNDARY),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidDomain],
    run: fluid_thermal_boundary,
};

fn fluid_thermal_boundary(s: &mut Session, p: &Value) -> Result<Value> {
    let domain: &str = req(p, "domain")?;
    let at: FluidBoundary = req(p, "at")?;
    let condition: ThermalCondition = req(p, "condition")?;
    s.model.set_fluid_thermal_boundary(domain, at, condition)?;
    Ok(json!({"domain": domain}))
}

pub const FLUID_COMPONENT_LIMIT: CommandSpec = CommandSpec {
    id: "model.fluid_domain.limit",
    label: "Temperature Limit",
    params: r#"{"domain": "Flow", "body": "Die" (a conducting solid of the domain), "limit": 95 (the highest temperature it may reach, a junction or case limit; left out, none)} — sets one conducting solid's temperature limit; the fluid solve reports each solid's peak, its margin to the limit and whether it passes, and whether every component does (`components_ok`)"#,
    form: Some(super::forms::FLUID_COMPONENT_LIMIT),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidDomain],
    run: fluid_component_limit,
};

fn fluid_component_limit(s: &mut Session, p: &Value) -> Result<Value> {
    let domain: &str = req(p, "domain")?;
    let body: &str = req(p, "body")?;
    let limit: Option<f64> = opt(p, "limit")?;
    s.model.set_component_limit(domain, body, limit)?;
    Ok(json!({"domain": domain, "body": body}))
}

pub const FLUID_ABSORBING_LAYER: CommandSpec = CommandSpec {
    id: "model.fluid_domain.absorbing_layer",
    label: "Absorbing Layer (preview)",
    params: r#"{"domain": "Flow", "face": "x_max", "width": 0.5 (a whole number of spacings from the face into the box), "reflection": 0.01 (the fraction of a wave's amplitude it may send back, above 0 and below 1), "reference_velocity": [u, v, w] (pressure faces only: the far-field velocity it pulls toward), "remove": true (clears the face's layer; the other keys are then left out)} — an absorbing layer next to a velocity or pressure face (Xu & Sagaut 2013): the layer is stored in the model, but the fluid solve refuses a domain that has one (not supported yet), so no solve runs it yet; the cells inside it are not physical flow"#,
    form: Some(super::forms::FLUID_ABSORBING_LAYER),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidDomain],
    run: fluid_absorbing_layer,
};

fn fluid_absorbing_layer(s: &mut Session, p: &Value) -> Result<Value> {
    let domain: &str = req(p, "domain")?;
    let face: BoxFace = req(p, "face")?;
    if opt::<bool>(p, "remove")? == Some(true) {
        s.model.set_absorbing_layer(domain, face, None)?;
    } else {
        let layer =
            AbsorbingLayer { face, width: req(p, "width")?, reflection: req(p, "reflection")?, reference_velocity: opt(p, "reference_velocity")? };
        s.model.set_absorbing_layer(domain, face, Some(layer))?;
    }
    Ok(json!({"domain": domain, "face": face.name()}))
}

pub const FLUID_REFINE: CommandSpec = CommandSpec {
    id: "model.fluid_domain.refine",
    label: "Refinement Box",
    params: r#"{"domain": "Flow", "level": 1 (1: half the domain's spacing, 2: a quarter, …; one box per level, each inside the level above), "min": [x, y, z], "max": [x, y, z] (the box, on cell faces of the level above; each face on the domain box's face or at least 2 cells of the level above inside it), "remove": true (removes that level's box; min and max are then left out)} — a box of finer cells (ratio 2 per level, the time step halved with the spacing; Qi, Klimach & Roller 2019); the fluid solve refuses a refined domain as not supported yet"#,
    form: Some(super::forms::FLUID_REFINE),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidDomain],
    run: fluid_refine,
};

fn fluid_refine(s: &mut Session, p: &Value) -> Result<Value> {
    let domain: &str = req(p, "domain")?;
    let level: u32 = req(p, "level")?;
    if opt::<bool>(p, "remove")? == Some(true) {
        s.model.set_fluid_refinement(domain, level, None)?;
    } else {
        let min: [f64; 3] = req(p, "min")?;
        let max: [f64; 3] = req(p, "max")?;
        s.model.set_fluid_refinement(domain, level, Some((min, max)))?;
    }
    Ok(json!({"domain": domain, "level": level}))
}

pub const FLUID_ACTUATOR_DISK: CommandSpec = CommandSpec {
    id: "model.fluid_domain.actuator_disk",
    label: "Actuator Disk",
    params: r#"{"domain": "Flow", "name": "Rotor", "center": [x, y, z], "axis": [nx, ny, nz] (thrust direction, normalised by the solver), "radius": R (outer radius > 0), "hub_radius": 0 (optional inner cutout, 0 <= hub_radius < radius), "thickness": h (axial disk thickness > 0), "thrust": T (total axial thrust force along axis; negative opposes axis), "torque": 0 (optional shaft swirl torque about axis, right-hand rule), "remove": true (removes the named actuator disk; the other keys are then left out)} — adds, replaces or removes a cylindrical actuator-disk momentum-source zone on a fluid domain for propeller and rotor downwash simulation (Guo et al. 2002 discrete forcing; CPU backend)"#,
    form: Some(super::forms::FLUID_ACTUATOR_DISK),
    kind: CommandKind::Model,
    requires: &[Requirement::FluidDomain],
    run: fluid_actuator_disk,
};

fn fluid_actuator_disk(s: &mut Session, p: &Value) -> Result<Value> {
    let domain: &str = req(p, "domain")?;
    let name: String = req(p, "name")?;
    if opt::<bool>(p, "remove")? == Some(true) {
        s.model.set_actuator_disk(domain, &name, None)?;
    } else {
        let disk = ActuatorDisk {
            name: name.clone(),
            center: req(p, "center")?,
            axis: req(p, "axis")?,
            radius: req(p, "radius")?,
            hub_radius: opt::<f64>(p, "hub_radius")?.unwrap_or(0.0),
            thickness: req(p, "thickness")?,
            thrust: req(p, "thrust")?,
            torque: opt::<f64>(p, "torque")?.unwrap_or(0.0),
        };
        s.model.set_actuator_disk(domain, &name, Some(disk))?;
    }
    Ok(json!({"domain": domain, "name": name}))
}

pub const STEP_CREATE: CommandSpec = CommandSpec {
    id: "model.step.create",
    label: "New Step",
    params: r#"{"name": "Bend", "procedure": {"type": "static"} | {"type": "nonlinear_static", "continues_from": "Preload" (optional: an earlier nonlinear static step to continue from, carrying its displacements, stresses, plastic history and contact state), "nonlinear_geometry": true, "initial_increment": 0.1, "min_increment": 1e-5, "max_increment": 1.0 (fractions of the step), "max_increments": 100, "max_iterations": 16 (per increment), "tolerances": {"force": 1e-6, "displacement": 1e-5, "energy": 1e-10}, "line_search": false, "load_path": [[0, 0], [0.5, 1], [1, 0]] (optional: the load factor against the step fraction, piecewise linear from [0, 0] to fraction 1; increments end at its points), "load_paths": {"preload": [[0, 0], [0.5, 1], [1, 1]], "service": [[0, 0], [0.5, 0], [1, 1]]} (optional, not with load_path: single loads of the step on their own paths, the rest ramping from 0 to 1; not for temperature and heat loads or follower pressures)} (for an independent step the loads and prescribed displacements are the load factor times their values, it ramps from 0 to 1 without a load path; a step with `continues_from` starts from the predecessor's end state: a load or prescribed displacement it keeps stays at the predecessor's achieved value, a newly active one ramps from zero to its value, a removed one ramps down from the achieved value to zero, and a removed temperature field returns to the material's reference temperature) | {"type": "frequency", "modes": 10, "min_hz": 0, "max_hz": 500} | {"type": "harmonic", "start_hz": 10, "stop_hz": 200, "points": 50 (default 1; with 1, start_hz = stop_hz), "spacing": "linear|log" (default linear), "damping": {"alpha": 0 (mass-proportional; 1/s in SI), "beta": 0 (stiffness-proportional; s in SI), "structural": 0 (η, the stiffness's loss factor)}, "phases": [{"load": "push", "phase": 1.5708 (radians in SI)}] (optional: a load of the step not listed has phase 0)} (numbers in the active display system `model.units`; the steady-state response to the step's loads acting as F cos(ωt + phase), solved directly at each frequency by solve.harmonic; the boundary conditions hold at zero) | {"type": "buckle", "modes": 5, "shift"?: 0} | {"type": "heat_transfer", "transient"?: {"end_time": 10, "increment": 0.5, "theta": 1, "initial_temperature": 20}} (steady without `transient`) | {"type": "coupled_temperature_displacement"} (steady heat and the static equilibrium of its thermal strains) | {"type": "fluid", "domain": "Flow", "end_time": 1.0 | "steps": 1000, "time_step": (default: chosen for Mach 0.087 and τ ≤ 1), "frames": 10, "vorticity_range": 2 (optional: the saved vorticity contour range, ± this multiple of U/D, the reference speed over its length; none is the automatic range), "collision": "trt" (default) | "regularized" (recursive regularised: stable with τ close to ½) | "mrt" (multiple relaxation times, d'Humières et al. 2002, with Malaspinas & Sagaut's rates; refused below τ 0.50354, lattice viscosity 1.1801e-3, where it is linearly unstable at rest) | "hrr" (hybrid recursive regularised, Jacob, Malaspinas & Sagaut 2018: the regularised collision's stress blended with the finite-difference strain rate's, σ P + (1 − σ)(−2ρ c_s² τ S), a hyperviscosity that damps the shortest waves), "walls": "halfway" (default: every obstacle wall halfway between a fluid cell and a solid one, a staircase on curved walls) | "interpolated" (each link into an obstacle bounces back where the obstacle's surface crosses it, Bouzidi, Firdaouss & Lallemand 2001: curved walls second order; not mass conservative; the box's faces, thin walls and heat stay halfway; links with the surface nearer than half a link and no fluid cell behind them keep halfway and are reported in `wall_links`; the linear interpolation's wall moves with τ, so keep τ ≤ 1; not with a wall model or a free surface; on the CPU and the GPU) | "interpolated_quadratic" (the same crossings, the characteristic read from three nodes in line, Bouzidi et al.'s quadratic interpolation; a link on a moving wall or without the fluid cells in line keeps the linear form, counted in `wall_links` and warned; the same refusals; on the CPU and the GPU), "magic": 0.1875 (the two-relaxation-time Λ), "trace_bulk_one": false (hrr only, refused with another collision: relaxes the non-equilibrium density mode at the bulk rate 1 in every cell, bulk viscosity 1/9 lattice units; for steady and low-Mach flows, not for aeroacoustics or compressible transients; CPU and GPU), "sigma": 0.99 (hrr's σ, above 0 and at most 1, default 0.99; 1 is "regularized"; or "dynamic": per cell and step from the turbulence model's eddy viscosity so that the hyperviscous dissipation matches it (Jacob et al. eqs. 48–50), the model then not in τ; needs `turbulence`), "inlet_ramp": 2.0 (optional: the time over which every velocity face rises from the initial field to its velocity, as ½ (1 − cos(π t / T)); it rises from the initial field, which keeps the start from sending a pressure wave of ρ c_s U, 2/Ma dynamic pressures, through the box: with T₀ = 4 L / c_s for a box of length L between the velocity face and the pressure face, a ramp of m T₀ leaves a residual pressure coefficient of about (4/π)(2/Ma) |cos(π m)| / |4m² − 1| in the fundamental, so the time is chosen against the tolerance needed (the manual states the envelope)), "turbulence": {"type": "smagorinsky", "constant": 0.1, "prandtl": 0.9, "van_driest": 26, "wall_model": "musker"} | {"type": "vreman", "constant": 0.18, "prandtl": 0.9, "wall_model": "musker"} | {"type": "spalart_allmaras", "prandtl": 0.9, "inflow_ratio": 3 (ν̃/ν at inflows and initially, 0 to 100), "wall_model": "spalart_allmaras_bounce" (optional)} (optional: Spalart–Allmaras (1994) in its negative form (Allmaras et al. 2012), a Reynolds-averaged eddy viscosity ν̃ f_v1 from ν̃ transported on the lattice cells with each cell's exact wall distance, replacing a subgrid model; its only wall model is its own law; the dynamic σ and interpolated walls are refused as not supported yet, and no van_driest; on the GPU heat, fans and porous zones are refused too (`backend: "cpu"` runs them); Smagorinsky's subgrid eddy viscosity (C Δx)² |S|, C above 0 and at most 0.5; or Vreman's (Vreman 2004), c √(B_β / α:α) from the finite-difference velocity gradient α with c = 2.5 C_s², `constant` C_s above 0 and at most 0.5, zero in laminar shear, no van_driest; with heat the turbulent diffusivity ν_t / Pr_t, Pr_t 0.1 to 10, default 0.9; van_driest (optional, none by default) damps the length scale near no-slip walls, C Δx (1 − exp(−y⁺/A⁺)) with A⁺ its value from 1 to 100, 26 is usual, y⁺ from each wall cell's friction velocity by Spalding's law; wall_model "musker" (optional, none by default) rebuilds each fluid cell next to a no-slip wall from Musker's boundary-layer profile sampled at the second cell (Malaspinas & Sagaut 2014), for grids whose first cell lies above the viscous sublayer (y⁺ 30 to 100); or "spalding_bounce" is Han, Ooka & Kikumoto's wall-function bounce as their eq. 14 states it (2021): the outermost cell layer at each plane no-slip box face at rest is the wall (through its centres: a channel 2δ wide is 2δ + Δx high), bounces back and sends into the fluid the specular images of its incoming diagonals less Spalding's stress at the node one cell above (the box periodic along its walls; no obstacles, moving walls or heat); or "spalart_allmaras_bounce", the same on-node wall with the Spalart–Allmaras model's own constant-stress law (Spalart & Allmaras, AIAA-92-0439, eqs. 7–9: u⁺ the integral of 1/(1 + κy⁺ f_v1(κy⁺)), ν̃ = κ u_τ y at the first interior node; `spalart_allmaras` turbulence only); or "spalding_bounce_matched" (the same wall with Spalding's law read four cells from the wall and Malaspinas & Sagaut's mixing-length eddy viscosity on the three rows below; the same restrictions, no van_driest, the box at least 9 cells across its walls); "spalding_bounce_halfway", our halfway variant, reflects the populations at plane no-slip box faces at rest and gives each wall the stress of Spalding's law at its wall cells' own velocity, exactly (a moving wall is refused; Han et al.'s channel is not reproduced with it: its "mrt" run is void, below the collision's stability bound, docs/verification.md); it lets the fluid's own τ go down to 0.5001 (0.50354 with "mrt"); the reply's eddy_viscosity_ratio is the largest ν_t / ν; the subgrid models, van_driest, the wall models, hrr and its dynamic σ run on the CPU and the GPU, Spalart–Allmaras within the refusals above), "steady": {"tolerance": 1e-3, "window": (flow time the change is measured over, sampled 8 times; default a twentieth of the step), "min_time": 0, "divergence": (optional relative change that stops the run as diverged), "monitors": [{"type": "mass_flow", "face": "x_max"} | {"type": "force", "faces": ["x_min", {"body": "Body1", "face": "F3"}]} | {"type": "heat", "faces": […]} | {"type": "mean_temperature"}], "averaging": {"start": 0.5} (optional, for a turbulent flow that never stops fluctuating: from this flow time on, each quantity's running mean is what must settle, the start-up before it never counts, and solve.fluid's `stop.averages` reports each one's mean, root mean square about it and extremes)} (optional: stop once the velocity residual, the temperature residual with heat, and every monitor vary by less than the tolerance (relative change per window) for two windows in a row; end_time / steps is then the most it runs)} | {"type": "explicit_dynamic", "end_time": 0.001, "dt_scale": 0.9, "max_increments": 10000000, "output_interval", "history_interval", "history_nodes": "set", "initial_velocities": [{"set", "velocity": [vx, vy, vz]}], "rigid_walls": [{"set", "point", "normal", "friction": {"static": 0.3, "kinetic": 0.2, "decay": 10} (Coulomb; default frictionless)}], "hourglass": {"type": "viscous|stiffness", "coefficient": 0.1}, "bulk_viscosity": {"linear": 0.06, "quadratic": 1.5}, "mass_scaling": {"target_increment": 1e-6, "set": "…" (optional, default every element)} (opt-in: elements below the target increment get the density that reaches it; the added mass is reported)} | {"type": "implicit_dynamic", "end_time": 0.1, "increment": 1e-4, "hht_alpha": 0 (−1/3 to 0: 0 is Newmark's average acceleration, which damps no mode; below 0 the HHT-α method damps the modes the increment does not resolve), "damping": {"alpha": 0 (mass-proportional, 1/s), "beta": 0 (stiffness-proportional, s)} (Rayleigh, besides the dashpots), "output_interval" (default a twentieth of the step), "history_interval" (default a thousandth), "history_nodes": "set", "initial_velocities": [{"set", "velocity": [vx, vy, vz]}]} (linear transient dynamics, solved by solve.implicit_dynamic in ⌈end_time / increment⌉ equal increments: the step's loads act in full from t = 0⁺, the boundary conditions hold at zero, the model starts undeformed), "output": ["displacement", "reaction_force", "stress", "strain"] (default by procedure), "boundary_conditions": [names], "loads": [names] (active in this step; an independent step starts undeformed and nothing carries over from another step), "before": "step" (default: last)}"#,
    form: Some(super::forms::STEP_CREATE),
    kind: CommandKind::Model,
    requires: &[],
    run: step_create,
};

pub const STEP_EDIT: CommandSpec = CommandSpec {
    id: "model.step.edit",
    label: "Edit Step",
    params: r#"{"name": "Bend", "procedure", "output", "boundary_conditions", "loads"} — as model.step.create; what is left out keeps its value"#,
    form: Some(super::forms::STEP_EDIT),
    kind: CommandKind::Model,
    requires: &[Requirement::Step],
    run: step_edit,
};

pub const STEP_DELETE: CommandSpec = CommandSpec {
    id: "model.step.delete",
    label: "Delete Step",
    params: r#"{"name": "Bend"}"#,
    form: Some(super::forms::STEP_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::Step],
    run: |s, p| s.model.remove_step(name(p)?).map(|_| Value::Null).map_err(Into::into),
};

pub const STEP_ACTIVATE: CommandSpec = CommandSpec {
    id: "model.step.activate",
    label: "Activate in Step",
    params: r#"{"step": "Bend", "boundary_conditions": [names], "loads": [names], "active": true} — switches the listed items on (or off with false) in that step only"#,
    form: Some(super::forms::STEP_ACTIVATE),
    kind: CommandKind::Model,
    requires: &[Requirement::Step],
    run: step_activate,
};

pub const RENAME: CommandSpec = CommandSpec {
    id: "model.rename",
    label: "Rename",
    params: r#"{"kind": "set" | "material" | "section" | "step" | "boundary_condition" | "load" | "reference_point" | "coupling" | "contact" | "tie" | "point_mass" | "spring" | "connector" | "fluid_domain" | "datum" | "amplitude", "from": "end", "to": "Tip"} — renames the definition and every reference to it (sets in sections, couplings, contacts, ties, discrete elements, boundary conditions, loads and explicit steps; materials in sections and fluid domains; reference points; boundary conditions and loads in the steps they are active in; steps in imperfections; fluid domains in fluid steps; datum planes in partitions). A name already taken is refused; the viewport's hidden items follow the new name"#,
    form: Some(super::forms::RENAME),
    kind: CommandKind::Model,
    requires: &[],
    run: rename,
};

/// `model.rename`'s kinds, as the command takes them.
pub const RENAME_KINDS: &[(&str, RenameKind)] = &[
    ("set", RenameKind::Set),
    ("material", RenameKind::Material),
    ("section", RenameKind::Section),
    ("step", RenameKind::Step),
    ("boundary_condition", RenameKind::BoundaryCondition),
    ("load", RenameKind::Load),
    ("reference_point", RenameKind::ReferencePoint),
    ("coupling", RenameKind::Coupling),
    ("contact", RenameKind::Contact),
    ("tie", RenameKind::Tie),
    ("bond", RenameKind::Bond),
    ("point_mass", RenameKind::PointMass),
    ("spring", RenameKind::Spring),
    ("connector", RenameKind::Connector),
    ("fluid_domain", RenameKind::FluidDomain),
    ("datum", RenameKind::Datum),
    ("amplitude", RenameKind::Amplitude),
];

fn rename(s: &mut Session, p: &Value) -> Result<Value> {
    let kind: &str = req(p, "kind")?;
    let from: &str = req(p, "from")?;
    let to: &str = req(p, "to")?;
    let Some((_, k)) = RENAME_KINDS.iter().find(|(id, _)| *id == kind) else {
        let kinds: Vec<&str> = RENAME_KINDS.iter().map(|(id, _)| *id).collect();
        return Err(EngineError::Params(format!("`kind` is one of {}", kinds.join(", "))));
    };
    s.model.rename(*k, from, to)?;
    // What the viewport hides follows the new name.
    let item = match k {
        RenameKind::Datum => Some(ItemKind::Datum),
        RenameKind::BoundaryCondition => Some(ItemKind::BoundaryCondition),
        RenameKind::Load => Some(ItemKind::Load),
        RenameKind::ReferencePoint => Some(ItemKind::ReferencePoint),
        RenameKind::Coupling => Some(ItemKind::Coupling),
        _ => None,
    };
    if let Some(kind) = item
        && s.view.hidden.remove(&Item { kind, name: from.to_string() })
    {
        s.view.hidden.insert(Item { kind, name: to.to_string() });
    }
    Ok(json!({"kind": kind, "from": from, "name": to}))
}

pub const ACTIVITY: CommandSpec = CommandSpec {
    id: "model.activity",
    label: "Step Table",
    params: "{}",
    form: Some(&[]),
    kind: CommandKind::Model,
    requires: &[],
    run: |s, _| Ok(activity(&s.model)),
};

fn step_create(s: &mut Session, p: &Value) -> Result<Value> {
    let n = name(p)?;
    let mut step = Step::new(n, req(p, "procedure")?);
    if let Some(o) = opt(p, "output")? {
        step.output = o;
    }
    step.boundary_conditions = opt(p, "boundary_conditions")?.unwrap_or_default();
    step.loads = opt(p, "loads")?.unwrap_or_default();
    s.model.add_step(step, opt(p, "before")?)?;
    Ok(json!({"name": n}))
}

fn step_edit(s: &mut Session, p: &Value) -> Result<Value> {
    let n = name(p)?;
    let mut step = s.model.step(n).cloned().ok_or_else(|| EngineError::Params(format!("no step `{n}`")))?;
    if let Some(procedure) = opt(p, "procedure")? {
        step.set_procedure(procedure);
    }
    if let Some(o) = opt(p, "output")? {
        step.output = o;
    }
    if let Some(b) = opt(p, "boundary_conditions")? {
        step.boundary_conditions = b;
    }
    if let Some(l) = opt(p, "loads")? {
        step.loads = l;
    }
    s.model.replace_step(step)?;
    Ok(json!({"name": n}))
}

fn step_activate(s: &mut Session, p: &Value) -> Result<Value> {
    let step: &str = req(p, "step")?;
    let active = opt(p, "active")?.unwrap_or(true);
    let bcs: Vec<&str> = opt(p, "boundary_conditions")?.unwrap_or_default();
    let loads: Vec<&str> = opt(p, "loads")?.unwrap_or_default();
    if bcs.is_empty() && loads.is_empty() {
        return Err(EngineError::Params("list `boundary_conditions` or `loads` to switch".into()));
    }
    for b in &bcs {
        s.model.set_boundary_condition_active(step, b, active)?;
    }
    for l in &loads {
        s.model.set_load_active(step, l, active)?;
    }
    Ok(activity(&s.model))
}

/// The step × boundary-condition/load table: the steps in order, and for each item the steps it
/// is active in.
fn activity(m: &Model) -> Value {
    let row =
        |active: &dyn Fn(&Step) -> bool| -> Value { m.steps().iter().filter(|s| active(s)).map(|s| s.name.as_str()).collect::<Vec<_>>().into() };
    let bcs: serde_json::Map<String, Value> =
        m.boundary_conditions().keys().map(|n| (n.clone(), row(&|s| s.boundary_conditions.contains(n)))).collect();
    let loads: serde_json::Map<String, Value> = m.loads().keys().map(|n| (n.clone(), row(&|s| s.loads.contains(n)))).collect();
    json!({
        "steps": m.steps().iter().map(|s| json!({"name": s.name, "procedure": s.procedure.name()})).collect::<Vec<_>>(),
        "boundary_conditions": bcs,
        "loads": loads,
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use fieldcraft_model::Set;
    use serde_json::{Value, json};

    use super::fitting_section_kind;

    use crate::Session;

    /// A two-element bar tagged with body `Bar` and faces `left` and `right`.
    pub(crate) fn tagged_bar(s: &mut Session) {
        for (i, x) in [0.0, 1.0, 2.0].into_iter().enumerate() {
            for (j, (y, z)) in [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)].into_iter().enumerate() {
                s.execute("mesh.node.add", &json!({"label": 1 + i * 4 + j, "xyz": [x, y, z]})).unwrap();
            }
        }
        // Node (i, y, z) = 1 + 4i + 2y + z.
        let n = |i: u32, y: u32, z: u32| 1 + 4 * i + 2 * y + z;
        for e in 0..2 {
            let nodes = [n(e, 0, 0), n(e + 1, 0, 0), n(e + 1, 1, 0), n(e, 1, 0), n(e, 0, 1), n(e + 1, 0, 1), n(e + 1, 1, 1), n(e, 1, 1)];
            s.execute("mesh.element.add", &json!({"label": e + 1, "kind": "hex8", "nodes": nodes})).unwrap();
        }
        s.execute("mesh.tag", &json!({"geometry": {"body": "Bar"}, "elements": [1, 2]})).unwrap();
        s.execute("mesh.tag", &json!({"geometry": {"body": "Bar", "face": "left"}, "faces": [{"element": 1, "face": 6}]})).unwrap();
        s.execute("mesh.tag", &json!({"geometry": {"body": "Bar", "face": "right"}, "faces": [{"element": 2, "face": 4}]})).unwrap();
    }

    /// Only a remesh marks a set stale: the set commands refuse the mark, whatever it says, and
    /// an edit without it clears it (#1599).
    #[test]
    fn a_command_cannot_mark_a_set_stale_or_keep_the_mark() {
        let mut s = Session::default();
        tagged_bar(&mut s);
        let e = s.execute("model.set.create", &json!({"name": "s", "nodes": [1], "stale": "anything"})).unwrap_err();
        assert!(e.to_string().contains("`stale`"), "{e}");
        assert!(s.model.set("s").is_none());
        s.execute("model.set.create", &json!({"name": "s", "nodes": [1]})).unwrap();
        s.model.mark_sets_stale(&["s".to_string()], "a remesh replaced the mesh they were on");
        for stale in [json!("a remesh replaced the mesh they were on"), json!(null)] {
            assert!(s.execute("model.set.edit", &json!({"name": "s", "nodes": [1, 2], "stale": stale})).is_err());
        }
        assert!(s.model.set("s").is_some_and(|set| set.stale.is_some() && set.nodes == [1]), "a refused edit changes nothing");
        s.execute("model.set.edit", &json!({"name": "s", "nodes": [1, 2]})).unwrap();
        assert!(s.model.set("s").is_some_and(|set| set.stale.is_none()));
        // Nor may a region given in a definition's own target; a remesh marks that region, and giving it again clears it.
        let hold = |region: Value| json!({"name": "hold", "type": "fixed", "target": {"region": region}});
        let e = s.execute("model.boundary_condition.create", &hold(json!({"nodes": [1], "stale": "anything"}))).unwrap_err();
        assert!(e.to_string().contains("`stale`"), "{e}");
        assert!(s.model.sets().len() == 1 && s.model.boundary_conditions().is_empty(), "a refused region leaves no set");
        s.execute("model.boundary_condition.create", &hold(json!({"nodes": [1]}))).unwrap();
        let of = |s: &Session| s.model.owned_set(&fieldcraft_model::Owner::BoundaryCondition("hold".into())).map(str::to_string).unwrap();
        let region = of(&s);
        s.model.mark_sets_stale(std::slice::from_ref(&region), "a remesh replaced the mesh they were on");
        assert!(s.execute("model.boundary_condition.edit", &hold(json!({"nodes": [1, 2], "stale": null}))).is_err());
        s.execute("model.boundary_condition.edit", &hold(json!({"nodes": [1, 2]}))).unwrap();
        assert!(s.model.set(&of(&s)).is_some_and(|set| set.stale.is_none() && set.nodes == [1, 2]));
    }

    /// #1166: a material with temperature tables (every library entry with curves) opens in its
    /// form and is edited, its tables unchanged.
    #[test]
    fn a_material_with_temperature_tables_can_be_edited() {
        let mut s = Session::default();
        for entry in ["air", "EN10025-S355"] {
            s.execute("model.material.library.add", &json!({"entry": entry, "name": entry})).unwrap();
            let before = s.model.material(entry).unwrap().temperature_dependent.clone().unwrap();
            let mut shown =
                crate::units::shown_params("model.material.edit", &serde_json::to_value(s.model.material(entry)).unwrap(), s.units()).unwrap();
            shown["name"] = json!(entry);
            assert_eq!(crate::schema::problems(super::super::forms::MATERIAL, &shown).len(), 0, "{shown}");
            s.execute("model.material.edit", &shown).unwrap();
            let after = s.model.material(entry).unwrap().temperature_dependent.clone().unwrap();
            assert_eq!(before.tables().count(), after.tables().count());
            for ((what, a), (_, b)) in before.tables().zip(after.tables()) {
                assert_eq!(a.0.len(), b.0.len(), "{what}");
                for (p, q) in a.0.iter().zip(&b.0) {
                    assert!((0..2).all(|i| (p[i] - q[i]).abs() <= 1e-12 * p[i].abs()), "{what}: {p:?} {q:?}");
                }
            }
        }
        // Rows in the display units: °C and mW/(mm·K) here.
        let base = json!({"name": "Bar", "density": 7.85e-9, "thermal": {"conductivity": 50}});
        let with = |table: serde_json::Value| {
            let mut p = base.clone();
            p["temperature_dependent"] = json!({"conductivity": table});
            p
        };
        s.execute("model.material.create", &with(json!([[0, 50], [100, "45 W/(m·K)"]]))).unwrap();
        let k = s.model.material("Bar").unwrap().temperature_dependent.clone().unwrap().conductivity.unwrap();
        assert!((k.0[0][0] - 273.15).abs() < 1e-9 && (k.0[0][1] - 50.0).abs() < 1e-9 && (k.0[1][1] - 45.0).abs() < 1e-9, "{k:?}");
        for bad in [json!([]), json!([[0, 50]]), json!([[100, 50], [0, 45]]), json!([[0, -1], [1, 1]]), json!([[0], [1]]), json!("x")] {
            assert!(s.execute("model.material.edit", &with(bad.clone())).is_err(), "{bad}");
        }
    }

    #[test]
    fn explicit_material_strength_command() {
        let mut s = Session::default();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.material.strength", &json!({"name": "Steel", "yield": "235 MPa", "ultimate": "360 MPa"})).unwrap();
        let strength = s.model.material("Steel").unwrap().strength.unwrap();
        assert_eq!(strength.yield_strength, 235e6);
        assert_eq!(strength.ultimate, Some(360e6));
        for bad in [json!(0), json!(-1), json!(1e308)] {
            assert!(s.execute("model.material.strength", &json!({"name": "Steel", "yield": bad})).is_err());
        }
        assert!(s.execute("model.material.strength", &json!({"name": "Missing", "yield": 235})).is_err());
        assert_eq!(s.model.material("Steel").unwrap().strength, Some(strength));
    }

    /// Hydrostatic, bearing and remote loads take their numbers in the display units and store
    /// SI: in mm-t-s-N-MPa 1e-9 t/mm³ is 1000 kg/m³, 500 mm is 0.5 m, 9810 mm/s² is 9.81 m/s²,
    /// 10 N is 10 N and 1000 N·mm is 1 N·m; directions keep their numbers.
    #[test]
    fn assembly_loads_store_si() {
        use fieldcraft_model::Load;
        let mut s = Session::default();
        tagged_bar(&mut s);
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        s.execute("model.set.create", &json!({"name": "end", "faces": [{"element": 2, "face": 4}]})).unwrap();
        let water =
            json!({"name": "water", "type": "hydrostatic_pressure", "set": "end", "density": 1e-9, "level": 500, "gravity": 9810, "up": [0, 0, 2]});
        s.execute("model.load.create", &water).unwrap();
        let pin = json!({"name": "pin", "type": "bearing_load", "set": "end", "origin": [0, 500, 0], "axis": [1, 0, 0], "force": [0, 0, 10]});
        s.execute("model.load.create", &pin).unwrap();
        s.execute("model.load.create", &json!({"name": "far", "type": "remote_load", "set": "end", "point": [1000, 0, 0], "moment": [0, 0, 1000]}))
            .unwrap();
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
        let Some(Load::HydrostaticPressure { density, level, gravity: Some(g), up: Some(up), .. }) = s.model.load("water").cloned() else {
            panic!("{:?}", s.model.load("water"))
        };
        assert!(close(density, 1000.0) && close(level, 0.5) && close(g, 9.81) && up == [0.0, 0.0, 2.0]);
        let Some(Load::BearingLoad { origin, axis, force, .. }) = s.model.load("pin").cloned() else { panic!("{:?}", s.model.load("pin")) };
        assert!(close(origin[1], 0.5) && axis == [1.0, 0.0, 0.0] && close(force[2], 10.0));
        let Some(Load::RemoteLoad { point, force, moment, .. }) = s.model.load("far").cloned() else { panic!("{:?}", s.model.load("far")) };
        assert!(close(point[0], 1.0) && force == [0.0; 3] && close(moment[2], 1.0));
        // Refused with the reason: a force along the bearing's axis, a remote load of nothing.
        let along = json!({"name": "bad", "type": "bearing_load", "set": "end", "origin": [0, 0, 0], "axis": [1, 0, 0], "force": [5, 0, 0]});
        assert!(s.execute("model.load.create", &along).is_err());
        assert!(s.execute("model.load.create", &json!({"name": "bad", "type": "remote_load", "set": "end", "point": [0, 0, 0]})).is_err());
    }

    /// A set's shell side takes its point in the display units and stores SI (1000 mm is
    /// 1 m); its axis direction keeps its numbers. A zero axis is refused.
    #[test]
    fn a_shell_side_point_is_stored_si() {
        use fieldcraft_model::ShellSide;
        let mut s = Session::default();
        tagged_bar(&mut s);
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let side = json!({"type": "towards_axis", "point": [1000, 0, 500], "direction": [0, 0, 2]});
        s.execute("model.set.create", &json!({"name": "wall", "elements": [1], "side": side})).unwrap();
        let Some(ShellSide::TowardsAxis { point, direction }) = s.model.set("wall").and_then(|set| set.side) else {
            panic!("{:?}", s.model.set("wall"))
        };
        assert!((point[0] - 1.0).abs() < 1e-12 && point[1] == 0.0 && (point[2] - 0.5).abs() < 1e-12, "{point:?}");
        assert_eq!(direction, [0.0, 0.0, 2.0]);
        let zero = json!({"name": "bad", "elements": [1], "side": {"type": "towards_axis", "point": [0, 0, 0], "direction": [0, 0, 0]}});
        assert!(s.execute("model.set.create", &zero).is_err());
    }

    /// The set form's preview resolves its picks with the side before OK, reading the point in
    /// the display units (500 mm below a plate at 1 m, not 500 m above it); a point in the plate's
    /// plane gives the side's own refusal, and no side or no picks give no preview.
    #[test]
    fn a_set_side_preview_reads_the_form_in_display_units() {
        use fieldcraft_model::ElementFace;
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for (label, xyz) in [(1, [0, 0, 1000]), (2, [1000, 0, 1000]), (3, [0, 1000, 1000]), (4, [1000, 1000, 1000])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        // Element 1's normal points up, element 2's down.
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tri3", "nodes": [1, 2, 3]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 2, "kind": "tri3", "nodes": [2, 3, 4]})).unwrap();
        let below = json!({"name": "S", "elements": [1, 2], "side": {"type": "towards", "point": [300, 300, 500]}});
        let faces = super::side_preview(&s, &below).unwrap().unwrap();
        assert_eq!(faces, vec![ElementFace { element: 1, face: 2 }, ElementFace { element: 2, face: 1 }]);
        let in_plane = json!({"name": "S", "elements": [1, 2], "side": {"type": "towards", "point": [300, 300, 1000]}});
        let why = super::side_preview(&s, &in_plane).unwrap().unwrap_err();
        assert!(why.contains("face neither way"), "{why}");
        // More missing labels than the summary lists still leave the side's refusal.
        let labels: Vec<u32> = (1..=2).chain(100..121).collect();
        let many_missing = json!({"name": "S", "elements": labels, "side": {"type": "towards", "point": [300, 300, 1000]}});
        let why = super::side_preview(&s, &many_missing).unwrap().unwrap_err();
        assert!(why.contains("face neither way"), "{why}");
        assert!(super::side_preview(&s, &json!({"name": "S", "elements": [1, 2]})).is_none());
        // An edit is previewed as it will be: the elements it adds to a plane stress section's set
        // are no shells, as they will not be after OK.
        s.execute("model.set.create", &json!({"name": "P", "elements": [1]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        let plate = json!({"name": "plate", "set": "P", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 2}});
        s.execute("model.section.create", &plate).unwrap();
        let edited = |name: &str| super::side_preview(&s, &json!({"name": name, "elements": [1, 2], "side": {"type": "positive"}})).unwrap().unwrap();
        assert_eq!(edited("P"), vec![]);
        assert_eq!(edited("other"), vec![ElementFace { element: 2, face: 1 }]);
        assert!(super::side_preview(&s, &json!({"name": "S", "side": {"type": "positive"}})).is_none());
    }

    /// A pressure picked in its own form chooses the side of its shells there (#1357): the side
    /// goes to the load's own region, in the display units, and the region then loads one face
    /// of each shell. An edit that leaves it out keeps it, null clears it, and a named set, which
    /// other definitions may share, takes its side only in its own form.
    #[test]
    fn a_pressure_chooses_the_side_of_its_own_region() {
        use fieldcraft_model::{ElementFace, Owner, ShellSide};
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for (label, xyz) in [(1, [0, 0, 1000]), (2, [1000, 0, 1000]), (3, [0, 1000, 1000]), (4, [1000, 1000, 1000])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        // Element 1's normal points up, element 2's down.
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tri3", "nodes": [1, 2, 3]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 2, "kind": "tri3", "nodes": [2, 3, 4]})).unwrap();
        let below = json!({"type": "towards", "point": [300, 300, 500]});
        let p = json!({"name": "p", "type": "pressure", "region": {"elements": [1, 2]}, "side": below, "magnitude": 1});
        s.execute("model.load.create", &p).unwrap();
        let region = s.model.owned_set(&Owner::Load("p".into())).unwrap().to_string();
        let Some(ShellSide::Towards { point }) = s.model.set(&region).and_then(|set| set.side) else { panic!("{:?}", s.model.set(&region)) };
        assert!((point[2] - 0.5).abs() < 1e-12, "{point:?}");
        let faces = s.model.resolve_set(&region).unwrap().faces;
        assert_eq!(faces, vec![ElementFace { element: 1, face: 2 }, ElementFace { element: 2, face: 1 }]);
        // Left out, the side stays; null clears it.
        s.execute("model.load.edit", &json!({"name": "p", "type": "pressure", "set": region, "magnitude": 2})).unwrap();
        assert!(s.model.set(&region).and_then(|set| set.side).is_some());
        s.execute("model.load.edit", &json!({"name": "p", "type": "pressure", "set": region, "side": null, "magnitude": 2})).unwrap();
        assert!(s.model.set(&region).and_then(|set| set.side).is_none());
        // A named set is refused, and the model is unchanged.
        s.execute("model.set.create", &json!({"name": "plate", "elements": [1, 2]})).unwrap();
        let named = json!({"name": "q", "type": "pressure", "set": "plate", "side": {"type": "inside"}, "magnitude": 1});
        let e = s.execute("model.load.create", &named).unwrap_err().to_string();
        assert!(e.contains("its own form"), "{e}");
        assert!(s.model.load("q").is_none() && s.model.set("plate").and_then(|set| set.side).is_none());
        // Even one the set already has: whether a load may give one does not depend on its value.
        s.execute("model.set.edit", &json!({"name": "plate", "elements": [1, 2], "side": {"type": "positive"}})).unwrap();
        for side in [json!({"type": "positive"}), json!(null)] {
            let same = json!({"name": "q", "type": "pressure", "set": "plate", "side": side, "magnitude": 1});
            assert!(s.execute("model.load.create", &same).is_err(), "{same}");
        }
        // Only pressures and traction take a side: gravity on a region of its own does not.
        let gravity = json!({"name": "g", "type": "gravity", "acceleration": [0, 0, -1], "region": {"elements": [1]}, "side": {"type": "inside"}});
        assert!(s.execute("model.load.create", &gravity).is_err());
        let bc = json!({"name": "b", "type": "fixed", "target": {"region": {"elements": [1]}}, "side": {"type": "inside"}});
        assert!(s.execute("model.boundary_condition.create", &bc).is_err());
    }

    /// A region given inline reads its own side's point in the display units; picked again without
    /// a side it keeps the side it had; and when another load acts on the region too, a new side
    /// goes to a region of the load's own and leaves the other what it loads.
    #[test]
    fn an_inline_region_keeps_its_side_and_shares_none() {
        use fieldcraft_model::{Owner, ShellSide};
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        for (label, xyz) in [(1, [0, 0, 1000]), (2, [1000, 0, 1000]), (3, [0, 1000, 1000]), (4, [1000, 1000, 1000])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 1, "kind": "tri3", "nodes": [1, 2, 3]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 2, "kind": "tri3", "nodes": [2, 3, 4]})).unwrap();
        let region_of = |s: &Session, load: &str| s.model.load(load).and_then(|l| l.set()).unwrap().to_string();
        let below = json!({"type": "towards", "point": [300, 300, 500]});
        let p = json!({"name": "p", "type": "pressure", "region": {"elements": [1, 2], "side": below}, "magnitude": 1});
        s.execute("model.load.create", &p).unwrap();
        let region = region_of(&s, "p");
        let point = |s: &Session, set: &str| match s.model.set(set).and_then(|set| set.side) {
            Some(ShellSide::Towards { point }) => point,
            other => panic!("{other:?}"),
        };
        assert!((point(&s, &region)[2] - 0.5).abs() < 1e-12, "500 mm is 0.5 m");
        // A force's target takes one the same way.
        let f = json!({"name": "f", "type": "force", "target": {"region": {"elements": [1], "side": below}}, "vector": [0, 0, 1]});
        s.execute("model.load.create", &f).unwrap();
        assert!((point(&s, &region_of(&s, "f"))[2] - 0.5).abs() < 1e-12);

        // Picked again without a side: kept.
        s.execute("model.load.edit", &json!({"name": "p", "type": "pressure", "region": {"elements": [1]}, "magnitude": 1})).unwrap();
        let region = region_of(&s, "p");
        assert_eq!(s.model.set(&region).unwrap().elements, vec![1]);
        assert!((point(&s, &region)[2] - 0.5).abs() < 1e-12);

        // Another load on the same region keeps its side when `p` takes another.
        s.execute("model.load.create", &json!({"name": "q", "type": "pressure", "set": region, "magnitude": 1})).unwrap();
        let edit = json!({"name": "p", "type": "pressure", "set": region, "side": {"type": "negative"}, "magnitude": 1});
        s.execute("model.load.edit", &edit).unwrap();
        assert_eq!(region_of(&s, "q"), region);
        point(&s, &region);
        let own = region_of(&s, "p");
        assert_ne!(own, region);
        let set = s.model.set(&own).unwrap();
        assert_eq!((set.side, set.owner.clone()), (Some(ShellSide::Negative {}), Some(Owner::Load("p".into()))));
        // Cleared with the region itself.
        let clear = json!({"name": "p", "type": "pressure", "region": {"elements": [1], "side": null}, "magnitude": 1});
        s.execute("model.load.edit", &clear).unwrap();
        assert!(s.model.set(&region_of(&s, "p")).unwrap().side.is_none());
    }

    #[test]
    fn a_beam_section_takes_a_beam_theory() {
        let mut s = Session::default();
        let script = json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [100, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "members", "elements": [1]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "frame", "set": "members", "material": "Steel",
                "kind": {"type": "beam", "profile": {"type": "circle", "radius": 5}, "orientation": [0, 0, 1]},
                "formulation": {"beam_theory": "euler_bernoulli"}}},
        ]);
        s.run_script(&script).unwrap();
        assert_eq!(s.model.section("frame").unwrap().formulation.beam_theory, fieldcraft_model::BeamTheory::EulerBernoulli);
        let solid = json!({"name": "frame", "set": "members", "material": "Steel", "kind": {"type": "solid"}, "formulation": {"beam_theory": "euler_bernoulli"}});
        let e = s.execute("model.section.edit", &solid).unwrap_err().to_string();
        assert!(e.contains("euler_bernoulli beam theory is for beam sections"), "{e}");
        assert_eq!(
            s.model.section("frame").unwrap().formulation.beam_theory,
            fieldcraft_model::BeamTheory::EulerBernoulli,
            "the refused edit changed nothing"
        );
    }

    /// Amplitudes by command: times typed in the display units (milliseconds here) are stored in
    /// seconds, a load follows one by name, an edit keeps what it is given, renames follow it,
    /// removal is refused while it is followed, and a static step refuses it at the check.
    #[test]
    fn amplitudes_by_command() {
        use fieldcraft_model::{Amplitude, AmplitudePoint};
        let mut s = Session::default();
        defined_bar(&mut s);
        s.execute("model.units", &json!({"system": "mm-kg-ms-kN-GPa"})).unwrap();
        // 500 ms is 0.5 s; "2 s" keeps its own unit.
        let ramp = json!({"name": "ramp", "type": "tabular", "points": [{"time": 0, "value": 0}, {"time": 500, "value": 1}]});
        s.execute("model.amplitude.create", &ramp).unwrap();
        let Some(Amplitude::Tabular { points }) = s.model.amplitude("ramp") else { panic!("{:?}", s.model.amplitude("ramp")) };
        assert_eq!(points.len(), 2);
        assert_eq!(points[0], AmplitudePoint { time: 0.0, value: 0.0 });
        assert!((points[1].time - 0.5).abs() < 1e-15 && points[1].value == 1.0, "{points:?}");
        let soft = json!({"name": "soft", "type": "smooth_step", "start_time": 0, "start_value": 0, "end_time": "2 s", "end_value": 1});
        s.execute("model.amplitude.create", &soft).unwrap();
        assert!(matches!(s.model.amplitude("soft"), Some(Amplitude::SmoothStep { end_time, .. }) if *end_time == 2.0));
        let bad = json!({"name": "bad", "type": "tabular", "points": [{"time": 1, "value": 0}, {"time": 1, "value": 1}]});
        let e = s.execute("model.amplitude.create", &bad).unwrap_err().to_string();
        assert!(e.contains("amplitude `bad`") && e.contains("strictly increasing"), "{e}");
        // The pressure follows the ramp; an unknown amplitude or a condition that holds is refused.
        let press = |amplitude: serde_json::Value| json!({"name": "press", "type": "pressure", "set": "end", "magnitude": 2, "amplitude": amplitude});
        s.execute("model.load.edit", &press(json!("ramp"))).unwrap();
        assert_eq!(s.model.load_amplitude("press"), Some("ramp"));
        assert!(s.execute("model.load.edit", &press(json!("nope"))).is_err());
        assert_eq!(s.model.load_amplitude("press"), Some("ramp"), "the refused edit changed nothing");
        let clamp = json!({"name": "clamp", "type": "fixed", "target": {"set": "root"}, "amplitude": "ramp"});
        let e = s.execute("model.boundary_condition.edit", &clamp).unwrap_err().to_string();
        assert!(e.contains("prescribed displacement or temperature"), "{e}");
        // Removal is refused while it is followed; a rename follows to the load.
        let e = s.execute("model.amplitude.delete", &json!({"name": "ramp"})).unwrap_err().to_string();
        assert!(e.contains("load `press`"), "{e}");
        s.execute("model.rename", &json!({"kind": "amplitude", "from": "ramp", "to": "Ramp2"})).unwrap();
        assert_eq!(s.model.load_amplitude("press"), Some("Ramp2"));
        // A static step that activates it is refused at the check.
        s.execute("model.step.activate", &json!({"step": "Bend", "loads": ["press"]})).unwrap();
        let e = s.model.resolve().unwrap_err().to_string();
        assert!(e.contains("load `press` follows amplitude `Ramp2`") && e.contains("static step has no time"), "{e}");
        // An edit that leaves the amplitude out follows none; then the amplitude can go.
        s.execute("model.load.edit", &json!({"name": "press", "type": "pressure", "set": "end", "magnitude": 2})).unwrap();
        assert_eq!(s.model.load_amplitude("press"), None);
        s.execute("model.amplitude.delete", &json!({"name": "Ramp2"})).unwrap();
        assert!(s.model.amplitude("Ramp2").is_none());
    }

    pub(crate) fn defined_bar(s: &mut Session) {
        tagged_bar(s);
        let script = json!([
            {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Bar", "face": "left"}]}},
            {"command": "model.set.create", "params": {"name": "end", "geometry": [{"body": "Bar", "face": "right"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}},
            {"command": "model.section.create", "params": {"name": "bar", "set": "all", "material": "Steel", "kind": {"type": "solid"}, "formulation": {"incompatible_modes": true}}},
            {"command": "model.reference_point.create", "params": {"name": "RP", "xyz": [3, 0.5, 0.5]}},
            {"command": "model.coupling.create", "params": {"name": "pad", "reference_point": "RP", "set": "end", "kind": "kinematic"}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"reference_point": "RP"}, "vector": [0, 0, -100]}},
            {"command": "model.load.create", "params": {"name": "press", "type": "pressure", "set": "end", "magnitude": 2}},
            {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
            {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 6}, "boundary_conditions": ["clamp"]}},
        ]);
        s.run_script(&script).unwrap();
    }

    /// Shear-dependent fluids take their constants in the display units (or with their own) and
    /// store them in SI; the edit form shows them back as typed.
    #[test]
    fn shear_dependent_fluids_store_si_and_show_in_display_units() {
        use fieldcraft_model::Fluid;
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-kg-ms-kN-GPa"})).unwrap();
        let fluid = |s: &Session, name: &str| s.model.material(name).and_then(|m| m.fluid);
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
        let create = |s: &mut Session, name: &str, fluid: serde_json::Value| {
            s.execute("model.material.create", &json!({"name": name, "density": "1000 kg/m^3", "fluid": fluid})).unwrap();
        };
        // GPa·ms is 1e6 Pa·s; 1/ms is 1000/s; ms is 1e-3 s.
        create(&mut s, "Paint", json!({"type": "power_law", "consistency": "12 Pa*s", "index": 0.4, "reference_shear_rate": 2}));
        create(
            &mut s,
            "Blood",
            json!({"type": "carreau_yasuda", "zero_shear_viscosity": 5.6e-8, "infinite_shear_viscosity": "3.45e-3 Pa*s", "time_constant": 3313, "index": 0.3568}),
        );
        create(&mut s, "Melt", json!({"type": "cross", "zero_shear_viscosity": "1000 Pa*s", "time_constant": "0.2 s", "index": 0.3}));
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let Some(Fluid::PowerLaw { consistency, index, reference_shear_rate: Some(rate) }) = fluid(&s, "Paint") else {
            panic!("{:?}", fluid(&s, "Paint"))
        };
        assert!(close(consistency, 12.0) && index == 0.4 && close(rate, 2000.0));
        let Some(Fluid::CarreauYasuda { zero_shear_viscosity, infinite_shear_viscosity, time_constant, a, .. }) = fluid(&s, "Blood") else {
            panic!()
        };
        assert!(close(zero_shear_viscosity, 0.056) && close(infinite_shear_viscosity, 3.45e-3) && close(time_constant, 3.313) && a == 2.0);
        let Some(Fluid::Cross { zero_shear_viscosity, time_constant, .. }) = fluid(&s, "Melt") else { panic!() };
        assert!(close(zero_shear_viscosity, 1000.0) && close(time_constant, 0.2));
        // Cross-WLF: an absolute temperature (with the scale's offset) and a difference (without).
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let wlf = json!({"type": "cross_wlf", "d1": 1e6, "d2": 100, "a1": 28, "a2": 51.6, "critical_stress": 0.03, "index": 0.3});
        create(&mut s, "Pc", wlf.clone());
        let Some(Fluid::CrossWlf { d1, d2, a2, critical_stress, .. }) = fluid(&s, "Pc") else { panic!() };
        assert!(close(d1, 1e12) && close(d2, 373.15) && close(a2, 51.6) && close(critical_stress, 3e4), "{:?}", fluid(&s, "Pc"));
        let shown = crate::units::shown_params("model.material.create", &serde_json::to_value(s.model.material("Pc")).unwrap(), s.units()).unwrap();
        for key in ["d1", "d2", "a1", "a2", "critical_stress"] {
            assert!(close(shown["fluid"][key].as_f64().unwrap(), wlf[key].as_f64().unwrap()), "{key}: {shown}");
        }
        // Constants out of range are refused by name.
        for (bad, says) in [
            (json!({"type": "power_law", "consistency": 1, "index": 6}), "index"),
            (
                json!({"type": "carreau_yasuda", "zero_shear_viscosity": 1, "infinite_shear_viscosity": 2, "time_constant": 1, "index": 0.5}),
                "infinite-shear",
            ),
            (json!({"type": "cross", "zero_shear_viscosity": 1, "time_constant": 1, "index": 1.2}), "index"),
            (json!({"type": "power_law", "consistency": "1 m", "index": 0.5}), "consistency"),
        ] {
            let e = s.execute("model.material.create", &json!({"name": "Bad", "density": 1, "fluid": bad})).unwrap_err().to_string();
            assert!(e.contains(says), "{bad}: {e}");
        }
    }

    /// A rename rewrites the references, checks clean, is undone in one step, follows the hidden
    /// state and refuses a name in use (#290).
    #[test]
    fn rename_keeps_the_model_whole_and_undoes() {
        let mut s = Session::default();
        defined_bar(&mut s);
        s.execute("view.hide", &json!({"items": [{"kind": "load", "name": "push"}]})).unwrap();
        s.execute("model.rename", &json!({"kind": "set", "from": "end", "to": "Tip"})).unwrap();
        s.execute("model.rename", &json!({"kind": "load", "from": "push", "to": "Push"})).unwrap();
        s.execute("model.rename", &json!({"kind": "step", "from": "Bend", "to": "Load"})).unwrap();
        assert!(s.model.sets().get("end").is_none() && !s.model.set_users("Tip").is_empty());
        assert!(s.model.step("Load").is_some_and(|st| st.loads.contains("Push")));
        assert!(s.view.is_hidden(fieldcraft_io::ItemKind::Load, "Push") && !s.view.is_hidden(fieldcraft_io::ItemKind::Load, "push"));
        assert_eq!(s.execute("model.check", &json!({})).unwrap()["ready"], true);
        let e = s.execute("model.rename", &json!({"kind": "set", "from": "Tip", "to": "root"})).unwrap_err().to_string();
        assert!(e.contains("already exists"), "{e}");
        assert!(s.execute("model.rename", &json!({"kind": "partition", "from": "a", "to": "b"})).is_err());
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.step("Bend").is_some() && s.model.step("Load").is_none());
    }

    #[test]
    fn a_script_defines_a_model_that_checks_clean() {
        let mut s = Session::default();
        defined_bar(&mut s);
        let check = s.execute("model.check", &json!({})).unwrap();
        assert_eq!(check["ready"], true, "{check}");
        // `press` is defined but in no step: a warning, not an error.
        assert_eq!(check["warnings"], 1, "{check}");
        assert!(check["diagnostics"][0]["subject"] == "load `press`", "{check}");

        let r = s.execute("model.set.resolve", &json!({"name": "end"})).unwrap();
        assert_eq!(r["nodes"], json!({"count": 4, "labels": [9, 10, 11, 12]}));
        assert_eq!(r["faces"]["labels"], json!([{"element": 2, "face": 4}]));

        let table = s.execute("model.step.activate", &json!({"step": "Bend", "loads": ["press"]})).unwrap();
        assert_eq!(table["loads"]["press"], json!(["Bend"]));
        assert_eq!(table["boundary_conditions"]["clamp"], json!(["Bend", "Modes"]));
        assert_eq!(s.execute("model.check", &json!({})).unwrap()["warnings"], 0);
        let off = s.execute("model.step.activate", &json!({"step": "Bend", "loads": ["press", "push"], "active": false})).unwrap();
        assert_eq!(off["loads"], json!({"press": [], "push": []}));

        let info = s.execute("model.info", &json!({})).unwrap();
        assert_eq!((info["display_units"].as_str(), info["own_units"].as_bool()), (Some("mm-t-s-N-MPa"), Some(true)));
        assert_eq!(info["definitions"]["sets"], 3);
        assert_eq!(info["definitions"]["steps"], 2);
    }

    #[test]
    fn edits_and_deletes_keep_the_model_consistent() {
        let mut s = Session::default();
        defined_bar(&mut s);
        let journal = s.journal.len();

        // Refused: a taken name, a missing reference, a referenced item, a typo in a field.
        assert!(s.execute("model.set.create", &json!({"name": "all", "nodes": [1]})).is_err());
        assert!(s.execute("model.section.create", &json!({"name": "x", "set": "nope", "material": "Steel", "kind": {"type": "solid"}})).is_err());
        let e = s.execute("model.set.delete", &json!({"name": "end"})).unwrap_err().to_string();
        assert!(e.contains("coupling `pad`") && e.contains("load `press`"), "{e}");
        assert!(
            s.execute("model.material.create", &json!({"name": "Al", "elastic": {"type": "isotropic", "young": 70000, "poison": 0.33}})).is_err()
        );
        assert!(s.execute("model.step.edit", &json!({"name": "Bend", "loads": ["nope"]})).is_err());
        assert!(s.execute("model.step.create", &json!({"name": "Late", "procedure": {"type": "static"}, "before": "nope"})).is_err());
        assert_eq!(s.journal.len(), journal, "refusals change nothing");

        // Edits replace; the step keeps its table entries unless told otherwise.
        s.execute(
            "model.material.edit",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200000, "poisson": 0.29}, "density": 7.8e-9}),
        )
        .unwrap();
        s.execute("model.step.edit", &json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 12, "max_hz": 1000}})).unwrap();
        assert!(s.model.step("Modes").unwrap().boundary_conditions.contains("clamp"));
        s.execute(
            "model.step.create",
            &json!({"name": "Pre", "procedure": {"type": "static"}, "before": "Bend", "boundary_conditions": ["clamp"], "loads": ["press"]}),
        )
        .unwrap();
        assert_eq!(s.model.steps().iter().map(|st| st.name.as_str()).collect::<Vec<_>>(), ["Pre", "Bend", "Modes"]);

        // A load listed by a step is not deleted until no step lists it.
        assert!(s.execute("model.load.delete", &json!({"name": "press"})).unwrap_err().to_string().contains("step `Pre`"));
        s.execute("model.step.activate", &json!({"step": "Pre", "loads": ["press"], "active": false})).unwrap();
        s.execute("model.load.delete", &json!({"name": "press"})).unwrap();
        s.execute("model.coupling.delete", &json!({"name": "pad"})).unwrap();
        s.execute("model.set.delete", &json!({"name": "end"})).unwrap();
        s.execute("model.step.delete", &json!({"name": "Pre"})).unwrap();
        assert!(s.execute("model.step.delete", &json!({"name": "Pre"})).is_err());
    }

    /// Loads, boundary conditions and sections take a region inline or several sets: no set is
    /// listed for them, an edit keeps or drops the region, and deleting the definition deletes it
    /// (#1583).
    #[test]
    fn inline_regions_and_unions_of_sets_need_no_set_of_their_own() {
        let mut s = Session::default();
        defined_bar(&mut s);
        let right = json!({"geometry": [{"body": "Bar", "face": "right"}]});
        s.execute("model.boundary_condition.create", &json!({"name": "hold", "type": "fixed", "target": {"region": right}})).unwrap();
        let owned = fieldcraft_model::Owner::BoundaryCondition("hold".into());
        assert_eq!(s.model.owned_set(&owned), Some("hold-region"));
        assert_eq!(s.model.boundary_condition("hold").and_then(|b| b.target().set()), Some("hold-region"));
        assert_eq!(s.model.resolve_set("hold-region").unwrap().nodes, vec![9, 10, 11, 12]);

        // A set-keyed load and a section take `region` or `sets` in place of `set`.
        s.execute("model.load.create", &json!({"name": "both", "type": "pressure", "sets": ["root", "end"], "magnitude": 1})).unwrap();
        assert_eq!(s.model.resolve_set("both-region").unwrap().faces.len(), 2);
        s.execute(
            "model.section.edit",
            &json!({"name": "bar", "region": {"geometry": [{"body": "Bar"}]}, "material": "Steel", "kind": {"type": "solid"}}),
        )
        .unwrap();
        assert_eq!(s.model.section("bar").map(|x| x.set.as_str()), Some("bar-region"));

        // An edit with a new region keeps the set's name; one naming a set drops the region.
        let left = json!({"geometry": [{"body": "Bar", "face": "left"}]});
        s.execute("model.boundary_condition.edit", &json!({"name": "hold", "type": "fixed", "target": {"region": left}})).unwrap();
        assert_eq!(s.model.resolve_set("hold-region").unwrap().nodes, vec![1, 2, 3, 4]);
        s.execute("model.boundary_condition.edit", &json!({"name": "hold", "type": "fixed", "target": {"set": "hold-region"}})).unwrap();
        assert!(s.model.set("hold-region").is_some(), "the form sends its own region back");
        s.execute("model.boundary_condition.edit", &json!({"name": "hold", "type": "fixed", "target": {"set": "root"}})).unwrap();
        assert!(s.model.set("hold-region").is_none());

        // Refused, with nothing changed: two targets at once, a missing set, an owner given.
        let journal = s.journal.len();
        let sets = s.model.sets().len();
        assert!(s.execute("model.load.create", &json!({"name": "x", "type": "pressure", "set": "end", "sets": ["root"], "magnitude": 1})).is_err());
        assert!(s.execute("model.load.create", &json!({"name": "x", "type": "pressure", "region": left, "sets": ["root"], "magnitude": 1})).is_err());
        assert!(s.execute("model.load.create", &json!({"name": "x", "type": "pressure", "sets": ["nope"], "magnitude": 1})).is_err());
        let rp = json!({"reference_point": "RP", "sets": ["root"]});
        assert!(s.execute("model.boundary_condition.create", &json!({"name": "x", "type": "fixed", "target": rp})).is_err());
        let with_owner = json!({"nodes": [1], "owner": {"load": "x"}});
        assert!(s.execute("model.load.create", &json!({"name": "x", "type": "pressure", "region": with_owner, "magnitude": 1})).is_err());
        assert_eq!((s.journal.len(), s.model.sets().len()), (journal, sets), "refusals change nothing");

        // A named set tagged with a definition's name, but used by another, is not overwritten by
        // that definition's region: it is given up as a named set and the region gets its own.
        s.execute("model.set.create", &json!({"name": "tagged", "nodes": [1], "owner": {"load": "pin"}})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "other", "type": "fixed", "target": {"set": "tagged"}})).unwrap();
        s.execute("model.load.create", &json!({"name": "pin", "type": "pressure", "region": right, "magnitude": 1})).unwrap();
        assert_eq!(s.model.set("tagged").map(|x| (x.nodes.clone(), x.is_owned())), Some((vec![1], false)));
        let pin = fieldcraft_model::Owner::Load("pin".into());
        assert_ne!(s.model.owned_set(&pin), Some("tagged"));
        assert_eq!(s.model.load("pin").and_then(|l| l.set()), s.model.owned_set(&pin));
        // A set a union includes cannot become a definition's region: the union could not load.
        s.execute("model.set.create", &json!({"name": "both-ends", "sets": ["root", "end"]})).unwrap();
        let root = s.model.set("root").cloned().unwrap();
        let owned = fieldcraft_model::Set { owner: Some(pin.clone()), ..root.clone() };
        assert!(s.model.replace_set("root", owned).is_err(), "model.set.edit's replace refuses it");
        assert_eq!(s.model.set("root"), Some(&root));

        // Saved as a set, a region is a set of the model's own; deleting a definition deletes its region.
        s.execute("model.set.from_region", &json!({"kind": "load", "of": "both", "name": "ends"})).unwrap();
        assert!(s.model.set("ends").is_some_and(|x| !x.is_owned()));
        assert!(s.execute("model.set.from_region", &json!({"kind": "load", "of": "both", "name": "again"})).is_err());
        s.execute("model.load.create", &json!({"name": "drop", "type": "pressure", "region": right, "magnitude": 1})).unwrap();
        s.execute("model.load.delete", &json!({"name": "drop"})).unwrap();
        assert!(s.model.set("drop-region").is_none());
        s.undo().unwrap();
        assert!(s.model.set("drop-region").is_some(), "undo brings the region back with its load");
        assert!(s.model.check().iter().all(|d| d.severity != fieldcraft_model::Severity::Error), "{:?}", s.model.check());
    }

    /// A model with no set or reference point yet takes a boundary condition and a section on an
    /// inline region, and a union set (keys their forms do not show); without one they still
    /// need a set (#1583).
    #[test]
    fn an_inline_region_needs_no_set_of_the_models() {
        let mut s = Session::default();
        tagged_bar(&mut s);
        assert!(s.model.sets().is_empty() && s.model.reference_points().is_empty());
        assert!(s.execute("model.boundary_condition.create", &json!({"name": "c", "type": "fixed", "target": {"set": "nope"}})).is_err());
        let left = json!({"geometry": [{"body": "Bar", "face": "left"}]});
        s.execute("model.boundary_condition.create", &json!({"name": "c", "type": "fixed", "target": {"region": left}})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute(
            "model.section.create",
            &json!({"name": "bar", "region": {"geometry": [{"body": "Bar"}]}, "material": "Steel", "kind": {"type": "solid"}}),
        )
        .unwrap();
        s.execute("model.set.create", &json!({"name": "right", "geometry": [{"body": "Bar", "face": "right"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "ends", "sets": ["c-region", "right"]})).unwrap_err();
        s.execute("model.set.from_region", &json!({"kind": "boundary_condition", "of": "c", "name": "left"})).unwrap();
        s.execute("model.set.create", &json!({"name": "ends", "sets": ["left", "right"]})).unwrap();
        assert_eq!(s.model.resolve_set("ends").unwrap().faces.len(), 2);
        // A key no command reads is still refused.
        let e = s.execute("model.material.create", &json!({"name": "Al", "sets": ["left"]})).unwrap_err().to_string();
        assert!(e.contains("no parameter `sets`"), "{e}");
    }

    /// Saving a region as a set names the set the definition targets, not another set merely
    /// tagged with the same owner (#1583).
    #[test]
    fn saving_a_region_names_the_set_the_definition_targets() {
        let mut s = Session::default();
        tagged_bar(&mut s);
        let left = json!({"geometry": [{"body": "Bar", "face": "left"}]});
        s.execute("model.boundary_condition.create", &json!({"name": "c", "type": "fixed", "target": {"region": left}})).unwrap();
        let right = json!([{"body": "Bar", "face": "right"}]);
        // "a" sorts before "c-region": the first set tagged with the owner is not its region.
        s.execute("model.set.create", &json!({"name": "a", "geometry": right, "owner": {"boundary_condition": "c"}})).unwrap();
        let region = s.model.set("c-region").cloned().unwrap();
        s.execute("model.set.from_region", &json!({"kind": "boundary_condition", "of": "c", "name": "left"})).unwrap();
        assert_eq!(s.model.boundary_condition("c").and_then(|b| b.target().set()), Some("left"));
        assert_eq!(s.model.set("left").map(|x| (&x.geometry, x.is_owned())), Some((&region.geometry, false)));
        assert!(s.model.set("c-region").is_none());
        assert_eq!(s.model.set("a").map(|x| x.geometry.len()), Some(1), "the other tagged set is left alone");
    }

    /// A step that continues from another is appended with its link kept, and inserting it before
    /// its predecessor is refused with the step list unchanged.
    #[test]
    fn a_continuing_step_cannot_be_inserted_before_its_predecessor() {
        let mut s = Session::default();
        defined_bar(&mut s);
        let nonlinear = |extra: serde_json::Value| {
            let mut p = json!({"type": "nonlinear_static", "nonlinear_geometry": false});
            p.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
            p
        };
        let names = |s: &Session| s.model.steps().iter().map(|st| st.name.clone()).collect::<Vec<_>>();
        s.execute(
            "model.step.create",
            &json!({"name": "Preload", "procedure": nonlinear(json!({})), "boundary_conditions": ["clamp"], "loads": ["push"]}),
        )
        .unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Service", "procedure": nonlinear(json!({"continues_from": "Preload"})), "boundary_conditions": ["clamp"]}),
        )
        .unwrap();
        let link = |s: &Session| match s.model.step("Service").map(|st| &st.procedure) {
            Some(fieldcraft_model::Procedure::NonlinearStatic(n)) => n.continues_from.clone(),
            other => panic!("{other:?}"),
        };
        assert_eq!(link(&s), Some("Preload".to_string()));
        let before = names(&s);
        let journal = s.journal.len();
        let refused = s.execute(
            "model.step.create",
            &json!({"name": "Early", "procedure": nonlinear(json!({"continues_from": "Preload"})), "before": "Preload", "boundary_conditions": ["clamp"]}),
        );
        assert!(refused.unwrap_err().to_string().contains("does not come before it"));
        assert_eq!((names(&s), s.journal.len()), (before, journal), "a refusal changes nothing");
        // An unrelated step may go before the predecessor.
        s.execute(
            "model.step.create",
            &json!({"name": "Pre", "procedure": {"type": "static"}, "before": "Preload", "boundary_conditions": ["clamp"]}),
        )
        .unwrap();
        assert_eq!(link(&s), Some("Preload".to_string()));
    }

    #[test]
    fn the_check_names_the_bad_items_and_sets_follow_a_retag() {
        let mut s = Session::default();
        defined_bar(&mut s);
        // Point the section at a face set: it has no elements, and the elements lose their section.
        s.execute("model.section.edit", &json!({"name": "bar", "set": "root", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap();
        assert_eq!(check["ready"], false);
        let messages: Vec<String> = check["diagnostics"]
            .as_array()
            .unwrap()
            .iter()
            .map(|d| format!("{}: {}", d["subject"].as_str().unwrap(), d["message"].as_str().unwrap()))
            .collect();
        assert!(messages.contains(&"section `bar`: set `root` has no elements".to_string()), "{messages:#?}");
        assert!(messages.contains(&"model: elements 1, 2 have no section".to_string()), "{messages:#?}");
        // The Checks card's Show selects the same elements.
        assert_eq!(s.model.unsectioned_elements(), vec![1, 2]);

        // Clearing the tags leaves geometry sets unresolved, and says so.
        s.execute("mesh.tag.clear", &json!({})).unwrap();
        let e = s.execute("model.set.resolve", &json!({"name": "root"})).unwrap_err().to_string();
        assert!(e.contains("face left of body Bar is not on the mesh (the mesh carries no geometry tags)"), "{e}");
    }

    #[test]
    fn plasticity_and_damage_edit_a_material() {
        let mut s = Session::default();
        defined_bar(&mut s);
        let bilinear = json!({"type": "bilinear", "yield_stress": 250, "hardening_modulus": 1000});
        s.execute("model.material.plasticity", &json!({"name": "Steel", "plastic": bilinear})).unwrap();
        assert!(s.model.material("Steel").unwrap().plastic.is_some());
        // Damage needs plasticity; D4 and D5 need Johnson–Cook: refused, the model unchanged.
        let before = s.model.clone();
        let jc_damage = json!({"type": "johnson_cook", "d1": 0.05, "d2": 3.44, "d3": -2.12, "d4": 0.002, "d5": 0.61});
        assert!(s.execute("model.material.damage", &json!({"name": "Steel", "damage": jc_damage})).is_err());
        assert_eq!(s.model, before);
        s.execute(
            "model.material.damage",
            &json!({"name": "Steel", "damage": {"type": "johnson_cook", "d1": 0.3, "d2": 0, "d3": 0}, "erosion": {"plastic_strain": 0.5}}),
        )
        .unwrap();
        let m = s.model.material("Steel").unwrap();
        assert!(m.damage.is_some() && m.erosion.is_some());
        s.execute("model.material.damage", &json!({"name": "Steel", "erosion": null})).unwrap();
        assert!(s.model.material("Steel").unwrap().erosion.is_none() && s.model.material("Steel").unwrap().damage.is_some());
        // Removing plasticity under damage is refused.
        assert!(s.execute("model.material.plasticity", &json!({"name": "Steel", "plastic": null})).is_err());
        for bad in
            [json!({"name": "Steel"}), json!({"name": "Nope", "plastic": null}), json!({"name": "Steel", "plastic": {"type": "table", "points": []}})]
        {
            assert!(s.execute("model.material.plasticity", &bad).is_err(), "{bad}");
        }
        assert!(s.execute("model.material.damage", &json!({"name": "Steel"})).is_err());
    }

    /// The model crate's constructed polypropylene-like set (realistic unfilled-PP densities),
    /// typed in mm-t-s-N-MPa with °C: specific volumes in mm³/t, b3 in MPa, b5 in °C, b6 in
    /// °C/MPa, b9 in 1/MPa (b1m = 1.23e-3 m³/kg = 1.23e9 mm³/t, b6 = 2.5e-7 K/Pa = 0.25 °C/MPa).
    fn pp_pvt() -> serde_json::Value {
        json!({"type": "tait",
               "melt": {"b1": 1.23e9, "b2": 9.0e5, "b3": 80, "b4": 4.5e-3},
               "solid": {"b1": "1.14e-3 m³/kg", "b2": 4.0e5, "b3": "150 MPa", "b4": 3.5e-3},
               "b5": 126.85, "b6": 0.25, "b7": 5.0e7, "b8": 0.1, "b9": 0.04})
    }

    #[test]
    fn pvt_behaviour_is_stored_in_si_evaluated_and_saved() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        s.execute("model.material.create", &json!({"name": "PP", "elastic": {"type": "isotropic", "young": 1500, "poisson": 0.4}})).unwrap();
        s.execute("model.material.pvt", &json!({"name": "PP", "pvt": pp_pvt()})).unwrap();
        let Some(fieldcraft_model::Pvt::Tait { melt, solid, b5, b6, b7, b8, b9 }) = s.model.material("PP").unwrap().pvt else { panic!("no PVT") };
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
        assert!(close(melt.b1, 1.23e-3) && close(melt.b2, 9.0e-7) && close(melt.b3, 8.0e7) && close(melt.b4, 4.5e-3), "{melt:?}");
        assert!(close(solid.b1, 1.14e-3) && close(solid.b3, 1.5e8), "{solid:?}");
        assert!(close(b5, 400.0) && close(b6, 2.5e-7) && close(b7, 5.0e-5) && close(b8, 0.1) && close(b9, 4.0e-8));

        // 200 °C at zero pressure: the melt's b1 + b2 (T − b5) = 1.295835e-3 m³/kg (772 kg/m³),
        // shown in mm³/t and t/mm³; at 100 MPa the transition is 126.85 + 25 °C.
        let r = s.execute("model.material.specific_volume", &json!({"name": "PP", "temperature": 200})).unwrap();
        assert_eq!((r["model"].as_str(), r["domain"].as_str()), (Some("tait"), Some("melt")), "{r}");
        assert!(close(r["specific_volume"].as_f64().unwrap(), 1.295835e9), "{r}");
        assert!(close(r["density"].as_f64().unwrap(), 1.0 / 1.295835e9), "{r}");
        assert_eq!(r["units"]["specific_volume"], "mm³/t", "{r}");
        let r = s.execute("model.material.specific_volume", &json!({"name": "PP", "temperature": 150, "pressure": 100})).unwrap();
        assert_eq!(r["domain"], "solid", "{r}");
        assert!((r["transition_temperature"].as_f64().unwrap() - 151.85).abs() < 1e-9, "{r}");

        // A transition below 0 °C is valid (the model only needs it above 0 K), and the form
        // sets no minimum on b5 that the UI or MCP schema would flag it with.
        let mut cold = pp_pvt();
        cold["b5"] = json!(-20);
        s.execute("model.material.pvt", &json!({"name": "PP", "pvt": cold})).unwrap();
        assert!(matches!(s.model.material("PP").unwrap().pvt, Some(fieldcraft_model::Pvt::Tait { b5, .. }) if close(b5, 253.15)));
        let b5 = crate::schema::field_at(crate::cmd::forms::MATERIAL_PVT, "pvt/b5").map(|f| &f.kind);
        assert!(matches!(b5, Some(crate::schema::Kind::Number { min: None, .. })), "{b5:?}");
        s.execute("model.material.pvt", &json!({"name": "PP", "pvt": pp_pvt()})).unwrap();

        // Hostile: bad coefficients, states outside the range, a missing material; nothing changes.
        let journal = s.journal.len();
        let before = s.model.clone();
        for bad in [json!({"b5": -300}), json!({"b6": -1}), json!({"b9": "nan"}), json!({"b10": 1})] {
            let mut pvt = pp_pvt();
            for (k, v) in bad.as_object().unwrap() {
                pvt[k] = v.clone();
            }
            assert!(s.execute("model.material.pvt", &json!({"name": "PP", "pvt": pvt})).is_err(), "{bad}");
        }
        let mut pvt = pp_pvt();
        pvt["melt"]["b3"] = json!(0);
        assert!(s.execute("model.material.pvt", &json!({"name": "PP", "pvt": pvt})).is_err());
        for p in [
            json!({"temperature": -300}),
            json!({"temperature": 200, "pressure": -1}),
            json!({"temperature": 200, "pressure": 1e30}),
            json!({"temperature": "hot"}),
        ] {
            let mut q = p.clone();
            q["name"] = json!("PP");
            assert!(s.execute("model.material.specific_volume", &q).is_err(), "{p}");
        }
        assert!(s.execute("model.material.pvt", &json!({"name": "Nope", "pvt": pp_pvt()})).is_err());
        assert!(s.execute("model.material.specific_volume", &json!({"name": "Nope", "temperature": 20})).is_err());
        assert_eq!((s.journal.len(), &s.model), (journal, &before));

        // Saved and reopened, the PVT behaviour is the same, bit for bit.
        let dir = std::env::temp_dir().join(format!("fieldcraft-pvt-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("pp.fieldcraft");
        s.execute("file.save_as", &json!({"path": path})).unwrap();
        let mut t = Session::default();
        t.execute("file.open", &json!({"path": path})).unwrap();
        assert_eq!(t.model.material("PP"), s.model.material("PP"));
        let _ = std::fs::remove_dir_all(&dir);

        // Without PVT behaviour the evaluation gives the constant density; null removes it.
        s.execute("model.material.pvt", &json!({"name": "PP", "pvt": null})).unwrap();
        assert!(s.execute("model.material.specific_volume", &json!({"name": "PP", "temperature": 20})).is_err(), "no density either");
        s.execute("model.material.create", &json!({"name": "Steel", "density": 7.85e-9})).unwrap();
        let r = s.execute("model.material.specific_volume", &json!({"name": "Steel", "temperature": 20, "pressure": 5})).unwrap();
        assert_eq!(r["model"], "constant");
        assert!(close(r["density"].as_f64().unwrap(), 7.85e-9) && close(r["specific_volume"].as_f64().unwrap(), 1.0 / 7.85e-9), "{r}");
    }

    /// A box section's properties by command, in the display units, leave the model unchanged.
    #[test]
    fn a_section_outline_gives_its_properties_in_the_display_units() {
        let mut s = Session::default();
        let p = json!({"outline": [[0, 0], [20, 0], [20, 60], [0, 60], [0, 0]], "holes": [[[2, 2], [18, 2], [18, 58], [2, 58]]], "size": 1});
        let r = s.execute("model.section.compute", &p).unwrap();
        let close = |key: &str, want: f64, tol: f64| {
            let got = r.pointer(key).and_then(serde_json::Value::as_f64).unwrap_or(f64::NAN);
            assert!((got - want).abs() <= tol * want.abs().max(1.0), "{key}: {got} vs {want}: {r}");
        };
        let b = fieldcraft_model::BeamProfile::Box { width: 20.0, height: 60.0, thickness: 2.0 }.properties(0.3);
        close("/area", b.area, 1e-13);
        close("/iy", b.iy, 1e-13);
        close("/iz", b.iz, 1e-13);
        close("/iyz", 0.0, 1e-9);
        close("/centroid/0", 10.0, 1e-13);
        close("/centroid/1", 30.0, 1e-13);
        close("/principal/angle", 0.0, 1e-13);
        close("/principal/i11", b.iy, 1e-13);
        close("/principal/i22", b.iz, 1e-13);
        close("/shear_centre/0", 10.0, 1e-6);
        close("/shear_centre/1", 30.0, 1e-6);
        // Bredt's thin-wall J (the box profile's) holds to first order in t/b (Pilkey 2002, ch. 6):
        // t/b = 2/20 = 0.1 here.
        close("/torsion", b.torsion, 0.1);
        assert!(r["torsion"].as_f64().unwrap() < b.iy + b.iz);
        assert!(
            r["warping"].as_f64().unwrap() > 0.0 && r["mesh"]["elements"].as_u64().unwrap() > 4 * r["convergence"]["elements"].as_u64().unwrap() - 1
        );
        assert!(r["convergence"]["torsion"].as_f64().unwrap() < 1e-2, "{r}");
        assert_eq!(r["units"]["second_moment_of_area"], "mm⁴", "{r}");
        assert_eq!(r["units"]["warping_constant"], "mm⁶", "{r}");
        assert_eq!(r["units"]["area"], "mm²", "{r}");
        assert_eq!(r["mesh"]["size"], 1.0, "{r}");
        assert!(s.model.sections().is_empty() && s.model.nodes().is_empty(), "nothing in the model changes");
        // Typed with units: the same section in centimetres gives the same numbers.
        let cm = json!({"outline": [["0 cm", "0 cm"], ["2 cm", "0 cm"], ["2 cm", "6 cm"], ["0 cm", "6 cm"]], "holes": [[["0.2 cm", "0.2 cm"], ["1.8 cm", "0.2 cm"], ["1.8 cm", "5.8 cm"], ["0.2 cm", "5.8 cm"]]], "size": "0.1 cm"});
        let again = s.execute("model.section.compute", &cm).unwrap();
        assert!((again["iy"].as_f64().unwrap() - b.iy).abs() < 1e-9 * b.iy, "{again}");
    }

    /// Outlines that are not sections, and work beyond the caps, are refused by name.
    #[test]
    fn hostile_section_outlines_are_refused_by_name() {
        let mut s = Session::default();
        let square = json!([[0, 0], [10, 0], [10, 10], [0, 10]]);
        let many = vec![[0.0, 0.0]; fieldcraft_solver::section::MAX_POINTS + 2];
        // Two holes within the cap each, over it together: refused before the second is stored.
        let half = vec![[5.0, 5.0]; fieldcraft_solver::section::MAX_POINTS / 2 + 1];
        for (params, says) in [
            (json!({"outline": [[0, 0], [1, 0]], "size": 1}), "at least 3"),
            (json!({"outline": [[0, 0], [2, 2], [2, 0], [0, 2]], "size": 0.5}), "cross"),
            (json!({"outline": [[0, 0], [1, 0], [2, 0]], "size": 1}), "overlap"),
            (json!({"outline": [[0, 0], [1, 0], [1, 0], [0, 1]], "size": 1}), "zero-length edge"),
            (json!({"outline": square, "holes": [[[20, 20], [21, 20], [21, 21]]], "size": 1}), "outside the outer loop"),
            (json!({"outline": square, "holes": [[[1, 1], [12, 1], [1, 5]]], "size": 1}), "cross"),
            (json!({"outline": [[0, 0], [1e308, 0], [0, 1]], "size": 1}), "loop 0 point 1"),
            (json!({"outline": [[0, 0], ["NaN", 0], [0, 1]], "size": 1}), "outline"),
            (json!({"outline": many, "size": 1}), "100000"),
            (json!({"outline": square, "holes": [half, half], "size": 1}), "more than 100000 points"),
            (json!({"outline": square, "holes": vec![json!([]); fieldcraft_solver::section::MAX_HOLES + 1], "size": 1}), "holes; the limit is"),
            (json!({"outline": square, "size": 0.1, "max_elements": 1000}), "the coarser mesh"),
            (json!({"outline": square, "size": 0.01, "max_elements": 1000}), "at least 1000 segments"),
            (json!({"outline": square, "size": 1e-6, "max_elements": 1000}), "divisions exceed the limit"),
            (json!({"outline": square, "size": 1, "max_elements": 3}), "max_elements"),
            (json!({"outline": square, "size": 0}), "size"),
            (json!({"outline": square, "size": -1}), "size"),
            (json!({"outline": square}), "size"),
            (json!({"size": 1}), "outline"),
            (json!({"outline": square, "holes": {"a": 1}, "size": 1}), "holes"),
        ] {
            let e = s.execute("model.section.compute", &params).unwrap_err().to_string();
            assert!(e.contains(says), "{params}: {e}");
        }
    }

    /// A tube's computed properties as a general profile give a cantilever P L³/(3 E I) and T L/(G J) (Timoshenko & Gere).
    #[test]
    fn computed_section_properties_give_a_cantilever_its_closed_form_deflections() {
        let (outer, inner, sides) = (50.0_f64, 40.0_f64, 256);
        let ring = |r: f64| -> Vec<[f64; 2]> {
            (0..sides).map(|k| 2.0 * std::f64::consts::PI * f64::from(k) / f64::from(sides)).map(|a| [r * libm::cos(a), r * libm::sin(a)]).collect()
        };
        let mut s = Session::default();
        let props = s.execute("model.section.compute", &json!({"outline": ring(outer), "holes": [ring(inner)], "size": 2})).unwrap();
        let get = |k: &str| props[k].as_f64().unwrap();
        assert!(get("iyz").abs() < 1e-9 * get("iy") && (get("iy") - get("iz")).abs() < 1e-9 * get("iy"), "{props}");
        assert!(props["shear_centre"][0].as_f64().unwrap().abs() < 1e-6 && props["shear_centre"][1].as_f64().unwrap().abs() < 1e-6, "{props}");
        let general = json!({"type": "general", "area": get("area"), "iy": get("iy"), "iz": get("iz"), "torsion": get("torsion"),
            // Euler–Bernoulli beams take no shear strain, so the shear areas only need to be valid;
            // A/2 is a thin circular tube's (shear coefficient 1/2, Timoshenko & Gere).
            "shear_y": 0.5 * get("area"), "shear_z": 0.5 * get("area")});
        let (length, young, poisson): (f64, f64, f64) = (500.0, 210_000.0, 0.3);
        let (py, pz, torque) = (1000.0, -2000.0, 5.0e5);
        let script = json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [250, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [length, 0, 0]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "beam2", "nodes": [1, 2]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "beam2", "nodes": [2, 3]}},
            {"command": "model.set.create", "params": {"name": "tube", "elements": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "root", "nodes": [1]}},
            {"command": "model.set.create", "params": {"name": "tip", "nodes": [3]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": young, "poisson": poisson}}},
            {"command": "model.section.create", "params": {"name": "tube", "set": "tube", "material": "Steel",
                "kind": {"type": "beam", "profile": general, "orientation": [0, 1, 0]}, "formulation": {"beam_theory": "euler_bernoulli"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "force", "type": "force", "target": {"set": "tip"}, "vector": [0, py, pz], "distribution": "per_node"}},
            {"command": "model.load.create", "params": {"name": "torque", "type": "moment", "target": {"set": "tip"}, "vector": [torque, 0, 0], "distribution": "per_node"}},
            {"command": "model.step.create", "params": {"name": "Tip", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["force", "torque"]}},
            {"command": "solve.static", "params": {"step": "Tip"}},
            {"command": "solve.probe", "params": {"step": "Tip", "nodes": [3]}},
        ]);
        let replies = s.run_script(&script).unwrap();
        let probe = replies.last().unwrap();
        let at = |pointer: &str| probe.pointer(pointer).and_then(serde_json::Value::as_f64).unwrap();
        let i = std::f64::consts::PI * (outer.powi(4) - inner.powi(4)) / 4.0;
        let shear = young / (2.0 * (1.0 + poisson));
        for (got, want, what) in [
            (at("/nodes/0/displacement/1"), py * length.powi(3) / (3.0 * young * i), "u_y"),
            (at("/nodes/0/displacement/2"), pz * length.powi(3) / (3.0 * young * i), "u_z"),
            (at("/nodes/0/rotation/0"), torque * length / (shear * 2.0 * i), "θ_x"),
        ] {
            assert!((got - want).abs() < 1e-3 * want.abs(), "{what}: {got} vs the tube's {want}");
        }
    }

    #[test]
    fn connector_commands_round_trip_and_convert_units() {
        let mut s = Session::default();
        s.execute("model.reference_point.create", &json!({"name": "A", "xyz": [0, 0, 0]})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "B", "xyz": [100, 0, 0]})).unwrap();
        // Default display system is mm-t-s: translational stiffness in N/mm (10 N/mm = 10 000 N/m),
        // rotational stiffness in N·mm/rad (2000 N·mm/rad = 2 N·m/rad).
        s.execute(
            "model.connector.create",
            &json!({
                "name": "J1",
                "kind": "bushing",
                "first": {"reference_point": "A"},
                "second": {"reference_point": "B"},
                "axis": [1, 0, 0],
                "stiffness": [10, 20, 30, 2000, 3000, 4000],
                "damping": [1, 2, 3, 500, 600, 700]
            }),
        )
        .unwrap();
        let c = s.model.connector("J1").unwrap();
        let k = c.stiffness.unwrap();
        let d = c.damping.unwrap();
        assert!((k[0] - 10_000.0).abs() < 1e-8 && (k[3] - 2.0).abs() < 1e-9, "{k:?}");
        assert!((d[0] - 1_000.0).abs() < 1e-8 && (d[3] - 0.5).abs() < 1e-9, "{d:?}");

        s.execute(
            "model.connector.edit",
            &json!({"name": "J1", "kind": "hinge", "first": {"reference_point": "A"}, "second": {"reference_point": "B"}, "axis": [0, 0, 1]}),
        )
        .unwrap();
        assert_eq!(s.model.connector("J1").unwrap().kind, fieldcraft_model::ConnectorKind::Hinge);
        s.execute("model.rename", &json!({"kind": "connector", "from": "J1", "to": "Pin"})).unwrap();
        assert!(s.model.connector("Pin").is_some());
        s.execute("model.connector.delete", &json!({"name": "Pin"})).unwrap();
        assert!(s.model.connectors().is_empty());
    }

    /// A section form starts on the kind that fits its set's elements (#1355): solid, beam, rod,
    /// shell for triangles and quadrilaterals (flat ones in the XY plane too, as a plate's), the
    /// model's own 2D kind once it has a 2D section, none for a mix.
    #[test]
    fn the_fitting_section_kind_follows_the_elements() {
        let mut s = Session::default();
        let cube = json!([[0, 0, 10], [1, 0, 10], [1, 1, 10], [0, 1, 10], [0, 0, 11], [1, 0, 11], [1, 1, 11], [0, 1, 11]]);
        s.execute("mesh.block", &json!({"body": "Solid", "kind": "hex8", "corners": cube, "divisions": [1, 1, 1]})).unwrap();
        let square = json!([[5, 0, 0], [6, 0, 0], [6, 1, 0], [5, 1, 0]]);
        s.execute("mesh.block", &json!({"body": "Plate", "kind": "quad4", "corners": square, "divisions": [2, 2]})).unwrap();
        for (label, xyz) in [(901, [20, 0, 0]), (902, [21, 0, 0]), (903, [22, 0, 0])] {
            s.execute("mesh.node.add", &json!({"label": label, "xyz": xyz})).unwrap();
        }
        s.execute("mesh.element.add", &json!({"label": 901, "kind": "beam2", "nodes": [901, 902]})).unwrap();
        s.execute("mesh.element.add", &json!({"label": 902, "kind": "rod2", "nodes": [902, 903]})).unwrap();
        let body = |b: &str| Set::of_geometry(vec![fieldcraft_model::GeometryRef::body(b).unwrap()]);
        let elements = |e: &[u32]| Set { elements: e.to_vec(), ..Set::default() };
        assert_eq!(fitting_section_kind(&s, &body("Solid")), Some("solid"));
        assert_eq!(fitting_section_kind(&s, &body("Plate")), Some("shell"), "a flat plate in the XY plane is a shell");
        assert_eq!(fitting_section_kind(&s, &elements(&[901])), Some("beam"));
        assert_eq!(fitting_section_kind(&s, &elements(&[902])), Some("rod"));
        assert_eq!(fitting_section_kind(&s, &elements(&[901, 902])), None, "a beam and a rod take two sections");
        let solid = s.model.resolve_members(&body("Solid")).elements;
        let plate = s.model.resolve_members(&body("Plate")).elements;
        assert_eq!(fitting_section_kind(&s, &elements(&[solid[0], plate[0]])), None);
        assert_eq!(fitting_section_kind(&s, &body("Nowhere")), None, "no element");
        assert_eq!(fitting_section_kind(&s, &Set::default()), None);
        // A plane strain section makes the model 2D: its 2D elements start on that kind.
        s.execute("model.material.create", &json!({"name": "M", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0.3}})).unwrap();
        s.execute("model.set.create", &json!({"name": "half", "elements": [plate[0]]})).unwrap();
        s.execute("model.section.create", &json!({"name": "slice", "set": "half", "material": "M", "kind": {"type": "plane_strain"}})).unwrap();
        assert_eq!(fitting_section_kind(&s, &body("Plate")), Some("plane_strain"));
    }

    /// A free bar under a temperature that rises linearly along it, T = 20 + 0.5 x (°C, x in
    /// mm), as a `temperature_field`: a linear field in an unconstrained body is compatible, so
    /// it is stress-free, and the displacement is the quadratic field
    /// u = α b (x²/2 − (y² + z²)/2, x y, x z) (b = 0.5 K/mm; the cross-sections curve), which
    /// hex20 elements represent exactly. Written in metres and kelvin it gives the same.
    #[test]
    fn a_temperature_field_strains_a_free_bar_without_stress() {
        let run = |load: serde_json::Value| {
            let mut s = Session::default();
            let script = json!([
                {"command": "model.units", "params": {"system": "mm-t-s-N-MPa"}},
                {"command": "mesh.block", "params": {"body": "Bar", "kind": "hex20", "corners": [[0,0,0],[200,0,0],[200,20,0],[0,20,0],[0,0,20],[200,0,20],[200,20,20],[0,20,20]], "divisions": [10, 2, 2], "faces": {"3": "y0", "1": "z0"}, "vertices": {"1": "origin"}}},
                {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Bar"}]}},
                {"command": "model.set.create", "params": {"name": "y0", "geometry": [{"body": "Bar", "face": "y0"}]}},
                {"command": "model.set.create", "params": {"name": "z0", "geometry": [{"body": "Bar", "face": "z0"}]}},
                {"command": "model.set.create", "params": {"name": "origin", "geometry": [{"body": "Bar", "vertex": "origin"}]}},
                {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "thermal": {"expansion": 1.2e-5, "reference_temperature": 20}}},
                {"command": "model.section.create", "params": {"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
                {"command": "model.boundary_condition.create", "params": {"name": "symy", "type": "symmetry", "target": {"set": "y0"}, "plane": "y"}},
                {"command": "model.boundary_condition.create", "params": {"name": "symz", "type": "symmetry", "target": {"set": "z0"}, "plane": "z"}},
                {"command": "model.boundary_condition.create", "params": {"name": "x", "type": "displacement", "target": {"set": "origin"}, "values": [0, null, null, null, null, null]}},
                {"command": "model.load.create", "params": load},
                {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "static"}, "boundary_conditions": ["symy", "symz", "x"], "loads": ["warm"]}}
            ]);
            for step in script.as_array().unwrap() {
                s.execute(step["command"].as_str().unwrap(), &step["params"]).unwrap();
            }
            let r = s.execute("solve.static", &json!({"step": "Heat"})).unwrap();
            let p = s.execute("solve.probe", &json!({"step": "Heat", "at": [[200.0, 20.0, 20.0], [100.0, 10.0, 0.0]]})).unwrap();
            let u = |i: usize| -> [f64; 3] { std::array::from_fn(|k| p["nodes"][i]["displacement"][k].as_f64().unwrap()) };
            (r["max_von_mises"]["value"].as_f64().unwrap(), u(0), u(1), s)
        };
        let ab = 1.2e-5 * 0.5;
        let exact = |[x, y, z]: [f64; 3]| [ab * (x * x / 2.0 - (y * y + z * z) / 2.0), ab * x * y, ab * x * z];
        let typed = json!({"name": "warm", "type": "temperature_field", "target": {"set": "all"}, "expression": "20 + 0.5 * x"});
        let si = json!({"name": "warm", "type": "temperature_field", "target": {"set": "all"}, "expression": "293.15 + 500 * x", "length_unit": "m", "temperature_unit": "K"});
        for load in [typed, si] {
            let (mises, tip, mid, s) = run(load.clone());
            // The stresses of a compatible field are rounding: E α ΔT is 252 MPa here.
            assert!(mises < 1e-6, "{load}: von Mises {mises} MPa");
            for (got, at) in [(tip, [200.0, 20.0, 20.0]), (mid, [100.0, 10.0, 0.0])] {
                for (g, e) in got.iter().zip(exact(at)) {
                    assert!((g - e).abs() < 1e-9, "{load}: {got:?} against {:?} at {at:?}", exact(at));
                }
            }
            // The load keeps the units it was typed in.
            let Some(fieldcraft_model::Load::TemperatureField { length_unit, temperature_unit, .. }) = s.model.load("warm") else { panic!("{load}") };
            assert_eq!((length_unit.as_str(), temperature_unit.as_str()), if load.get("length_unit").is_some() { ("m", "K") } else { ("mm", "°C") });
        }
    }

    #[test]
    fn temperature_fields_that_cannot_be_read_are_refused() {
        let mut s = Session::default();
        tagged_bar(&mut s);
        s.execute("model.set.create", &json!({"name": "all", "geometry": [{"body": "Bar"}]})).unwrap();
        for bad in [
            json!({"name": "t", "type": "temperature_field", "target": {"set": "all"}, "expression": "20 + "}),
            json!({"name": "t", "type": "temperature_field", "target": {"set": "all"}, "expression": "w"}),
            json!({"name": "t", "type": "temperature_field", "target": {"set": "all"}, "expression": "x", "length_unit": "kg"}),
            json!({"name": "t", "type": "temperature_field", "target": {"set": "all"}, "expression": "x", "temperature_unit": "parsec"}),
            json!({"name": "t", "type": "temperature_field", "target": {"set": "all"}}),
            json!({"name": "t", "type": "temperature_field", "target": {"set": "all"}, "expression": "1+".repeat(2000)}),
            json!({"name": "t", "type": "temperature_field", "target": {"set": "all"}, "expression": format!("{}x", "(".repeat(5000))}),
        ] {
            assert!(s.execute("model.load.create", &bad).is_err(), "{bad}");
        }
        assert!(s.model.load("t").is_none());
    }

    /// Two cantilevers of one rectangular section, the second turned a quarter turn by its own
    /// orientation, bend about the stiff and the soft axis: each tip deflects P L³ / (3 E I)
    /// (Euler–Bernoulli, exact for an end load). The decks carry the override, and changing it
    /// makes the solved result stale.
    #[test]
    fn per_element_beam_orientation_solves_and_writes_per_element_decks() {
        let (force, length, young, width, height): (f64, f64, f64, f64, f64) = (100.0, 1.0, 2.1e11, 0.02, 0.1);
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s.model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        s.model.set_node(2, [length, 0.0, 0.0]).unwrap();
        s.model.set_node(3, [0.0, 1.0, 0.0]).unwrap();
        s.model.set_node(4, [length, 1.0, 0.0]).unwrap();
        s.model.set_element(1, fieldcraft_model::ElementKind::Beam2, vec![1, 2]).unwrap();
        s.model.set_element(2, fieldcraft_model::ElementKind::Beam2, vec![3, 4]).unwrap();
        s.execute("model.set.create", &json!({"name": "beams", "elements": [1, 2]})).unwrap();
        s.execute("model.set.create", &json!({"name": "fix", "nodes": [1, 3]})).unwrap();
        s.execute("model.set.create", &json!({"name": "tip1", "nodes": [2]})).unwrap();
        s.execute("model.set.create", &json!({"name": "tip2", "nodes": [4]})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": young, "poisson": 0.3}, "density": 7850.0}),
        )
        .unwrap();
        s.execute(
            "model.section.create",
            &json!({
                "name": "B",
                "set": "beams",
                "material": "Steel",
                "kind": {"type": "beam", "profile": {"type": "rectangle", "width": width, "height": height}, "orientation": [0, 1, 0]},
                "formulation": {"beam_theory": "euler_bernoulli"}
            }),
        )
        .unwrap();
        // Element 2's width (local 1) along Z: it bends in Z about its soft axis.
        s.execute("model.beam.orientation", &json!({"element": 2, "orientation": [0, 0, 1]})).unwrap();
        assert!(s.execute("model.beam.orientation", &json!({"element": 2, "orientation": [0, 0, 0]})).is_err());
        s.execute("model.boundary_condition.create", &json!({"name": "Fix", "target": {"set": "fix"}, "type": "fixed"})).unwrap();
        s.execute("model.load.create", &json!({"name": "F1", "target": {"set": "tip1"}, "type": "force", "vector": [0, 0, -force]})).unwrap();
        s.execute("model.load.create", &json!({"name": "F2", "target": {"set": "tip2"}, "type": "force", "vector": [0, 0, -force]})).unwrap();
        s.execute("model.step.create", &json!({"name": "S", "procedure": {"type": "static"}, "loads": ["F1", "F2"], "boundary_conditions": ["Fix"]}))
            .unwrap();

        s.execute("solve.static", &json!({"step": "S"})).unwrap();
        let probe = s.execute("solve.probe", &json!({"step": "S", "nodes": [2, 4]})).unwrap();
        let uz = |i: usize| probe.pointer(&format!("/nodes/{i}/displacement/2")).and_then(serde_json::Value::as_f64).unwrap();
        let tip = |second_moment: f64| -force * length.powi(3) / (3.0 * young * second_moment);
        // I = w h³/12 about the stiff axis, h w³/12 about the soft one: a ratio of (h/w)² = 25.
        for (got, want) in [(uz(0), tip(width * height.powi(3) / 12.0)), (uz(1), tip(height * width.powi(3) / 12.0))] {
            // One Hermite element is exact here; the tolerance is the solve's rounding.
            assert!((got - want).abs() <= 1e-9 * want.abs(), "tip {got} against P L³/(3 E I) = {want}");
        }

        assert_eq!(s.latest_result("S").map(|(_, current)| current), Some(true));
        s.execute("model.beam.orientation", &json!({"element": 2, "orientation": [0, 0, 2]})).unwrap();
        assert_eq!(s.latest_result("S").map(|(_, current)| current), Some(false), "a changed orientation is a step input");

        // The decks, on the default (Timoshenko) section LS-DYNA writes.
        let timoshenko = json!({
            "name": "B",
            "set": "beams",
            "material": "Steel",
            "kind": {"type": "beam", "profile": {"type": "rectangle", "width": width, "height": height}, "orientation": [0, 1, 0]},
            "formulation": {}
        });
        s.execute("model.section.edit", &timoshenko).unwrap();
        let preset = fieldcraft_model::units::Preset::MKgS;
        let nastran = fieldcraft_decks::nastran::write(&s.model, preset).unwrap();
        assert!(nastran.contains("CBEAM"));
        let lsdyna = fieldcraft_decks::lsdyna::write(&s.model, preset).unwrap();
        assert!(lsdyna.text.contains("*ELEMENT_BEAM_ORIENTATION"));
        assert!(fieldcraft_decks::abaqus::write(&s.model, preset).is_err());
        s.execute("model.beam.orientation.clear", &json!({"element": 2})).unwrap();
        assert!(s.model.beam_orientation(2).is_none());
        assert!(fieldcraft_decks::abaqus::write(&s.model, preset).is_ok());
    }

    #[test]
    fn amplitude_import_csv_handles_channels_units_locales_and_hostile_files() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-amp-csv-test-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        // Semicolon-separated, decimal-comma CSV with milliseconds time and custom channel names.
        let eu_path = dir.join("eu.csv");
        std::fs::write(&eu_path, "\u{FEFF}temps;Force X;Fy\r\n0,0;0,0;10,0\r\n500,0;2,5;20,0\r\n1000,0;5,0;30,0\r\n").unwrap();

        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-kg-ms-kN-GPa"})).unwrap();
        let reply = s
            .execute(
                "model.amplitude.import_csv",
                &json!({
                    "path": eu_path.to_string_lossy(),
                    "time": "temps",
                    "channels": [{"column": "Force X", "name": "Force_X"}, "Fy"],
                    "prefix": "Test_",
                    "time_unit": "ms",
                }),
            )
            .unwrap();
        assert_eq!(reply["points"], 3);
        assert_eq!(reply["separator"], ";");
        assert_eq!(reply["decimal"], ",");
        assert_eq!(reply["time_unit"], "ms");
        // Stored in SI seconds (0.0 .. 1.0 s), replied in display time units (0.0 .. 1000.0 ms).
        assert_eq!(reply["time_range"], json!([0.0, 1000.0]));
        assert_eq!(reply["units"]["time"], "ms");
        let fx = s.model.amplitude("Force_X").unwrap();
        let fy = s.model.amplitude("Test_Fy").unwrap();
        assert!((fx.value(0.5) - 2.5).abs() < 1e-12);
        assert!((fy.value(0.75) - 25.0).abs() < 1e-12);

        // Collision fails unless replace: true; undo restores previous state cleanly.
        assert!(
            s.execute(
                "model.amplitude.import_csv",
                &json!({"path": eu_path.to_string_lossy(), "time": "temps", "channels": ["Fy"], "prefix": "Test_"}),
            )
            .is_err()
        );
        std::fs::write(&eu_path, "temps;Fy\n0;99\n1000;199\n").unwrap();
        s.execute(
            "model.amplitude.import_csv",
            &json!({
                "path": eu_path.to_string_lossy(),
                "time": "temps",
                "channels": ["Fy"],
                "prefix": "Test_",
                "time_unit": "ms",
                "replace": true,
            }),
        )
        .unwrap();
        assert_eq!(s.model.amplitude("Test_Fy").unwrap().value(0.0), 99.0);
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.amplitude("Test_Fy").unwrap().value(0.0), 10.0);

        // Hostile CSVs fail atomically with line numbers and leave the model untouched.
        let bad_path = dir.join("bad.csv");
        for (content, expect) in [
            ("", "line 1:"),
            ("0,1\n1,2\n", "line 1:"),
            ("t,A,B\n0,1,2\n0,3,4\n", "line 3:"),
            ("t,A,B\n0,1,2\n1,NaN,4\n", "line 3:"),
            ("t,A,B\n0,1,2\n1,3\n", "line 3:"),
        ] {
            std::fs::write(&bad_path, content).unwrap();
            let before = s.model.clone();
            let err =
                s.execute("model.amplitude.import_csv", &json!({"path": bad_path.to_string_lossy(), "prefix": "Bad_"})).unwrap_err().to_string();
            assert!(err.contains(expect), "{err}");
            assert_eq!(s.model, before);
        }
        // Valid first channel + invalid second channel name must fail atomically without inserting the first.
        let multi_bad_path = dir.join("multi_bad.csv");
        std::fs::write(&multi_bad_path, "t,Good,1bad\n0,1,2\n1,3,4\n").unwrap();
        let before = s.model.clone();
        assert!(s.execute("model.amplitude.import_csv", &json!({"path": multi_bad_path.to_string_lossy()})).is_err());
        assert_eq!(s.model, before);

        // Missing column fails on line 1 without mutating the model.
        std::fs::write(&bad_path, "t,Fx\n0,1\n1,2\n").unwrap();
        let before = s.model.clone();
        let missing_col =
            s.execute("model.amplitude.import_csv", &json!({"path": bad_path.to_string_lossy(), "channels": ["Fz"]})).unwrap_err().to_string();
        assert!(missing_col.contains("line 1:") && missing_col.contains("Fz"), "{missing_col}");
        assert_eq!(s.model, before);

        // Omitting `time_unit` defaults to seconds even when the session display unit is ms, and tab separator works.
        let tab_path = dir.join("tab.tsv");
        std::fs::write(&tab_path, "t\tTabAmp\n0.0\t10.0\n0.5\t20.0\n").unwrap();
        let tab_reply = s.execute("model.amplitude.import_csv", &json!({"path": tab_path.to_string_lossy(), "separator": "tab"})).unwrap();
        assert_eq!(tab_reply["separator"], "tab");
        assert_eq!(tab_reply["time_unit"], "s");
        assert_eq!(tab_reply["time_range"], json!([0.0, 500.0]));
        assert_eq!(s.model.amplitude("TabAmp").unwrap().value(0.25), 15.0);

        assert!(s.execute("model.amplitude.import_csv", &json!({"path": eu_path.to_string_lossy(), "channels": []})).is_err());
        assert!(s.execute("model.amplitude.import_csv", &json!({"path": eu_path.to_string_lossy(), "time_unit": "MPa"})).is_err());

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn amplitude_csv_300k_points_saves_reopens_and_measures_size() {
        use std::fmt::Write as _;

        let dir = std::env::temp_dir().join(format!("fieldcraft-amp-csv-300k-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let n = 300_000usize;
        let mut csv = String::with_capacity(n * 24);
        csv.push_str("time,Fx,Fz\n");
        for i in 0..n {
            let t = i as f64 * 0.001;
            let fx = (i as f64) * 0.01;
            let fz = -(i as f64) * 0.005;
            let _ = writeln!(csv, "{t:.3},{fx:.2},{fz:.3}");
        }
        let csv_path = dir.join("machine_5min_1khz.csv");
        std::fs::write(&csv_path, csv.as_bytes()).unwrap();

        let mut s = Session::default();
        let reply = s.execute("model.amplitude.import_csv", &json!({"path": csv_path.to_string_lossy()})).unwrap();
        assert_eq!(reply["points"], n);
        assert_eq!(reply["amplitudes"].as_array().map(Vec::len), Some(2));

        let model_path = dir.join("recording.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path.to_string_lossy()})).unwrap();
        let saved_bytes = std::fs::metadata(&model_path).unwrap().len();
        println!("amplitude_csv 300k x 2 channels .fieldcraft size: {saved_bytes} bytes ({:.2} MiB)", saved_bytes as f64 / (1024.0 * 1024.0));
        assert!(saved_bytes > 0 && saved_bytes < fieldcraft_io::MAX_FILE_BYTES, "saved size: {saved_bytes} bytes");

        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path.to_string_lossy()})).unwrap();
        for ch in ["Fx", "Fz"] {
            let before = s.model.amplitude(ch).unwrap();
            let after = reopened.model.amplitude(ch).unwrap();
            assert_eq!(after, before, "channel `{ch}` round-tripped identically (saved size {saved_bytes} bytes)");
            assert_eq!(after.value(150.0005), before.value(150.0005));
            assert_eq!(after.value(299.999), before.value(299.999));
        }

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn amplitude_text_budget_rejects_oversized_models_before_saving() {
        use fieldcraft_model::{Amplitude, AmplitudePoint, Model};

        let mut model = Model::default();
        let pts: Vec<AmplitudePoint> = (0..30).map(|i| AmplitudePoint { time: f64::from(i), value: f64::from(i) }).collect();
        model.add_amplitude("C1", Amplitude::Tabular { points: pts.into() }).unwrap();
        let err = super::check_amplitude_text_budget(&model, 512).unwrap_err().to_string();
        assert!(err.contains("model.json") && err.contains("reopened"), "{err}");
    }

    #[test]
    fn amplitude_import_csv_counts_existing_model_points_in_parse_budget() {
        use fieldcraft_model::{Amplitude, AmplitudePoint, AmplitudePoints, MAX_AMPLITUDE_POINTS};
        use std::fmt::Write as _;

        let mut s = Session::default();
        let shared = AmplitudePoints::from_vec((0..MAX_AMPLITUDE_POINTS).map(|i| AmplitudePoint { time: i as f64, value: 1.0 }).collect());
        for i in 0..4 {
            s.model.add_amplitude(&format!("Existing{i}"), Amplitude::Tabular { points: shared.clone() }).unwrap();
        }

        let dir = std::env::temp_dir().join(format!("fieldcraft-amp-csv-budget-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let csv_path = dir.join("wide.csv");
        let channels = 200usize;
        let mut csv = String::from("t");
        for c in 0..channels {
            let _ = write!(csv, ",c{c}");
        }
        csv.push('\n');
        let tail = ",1".repeat(channels);
        for r in 0..60 {
            let _ = writeln!(csv, "{r}{tail}");
        }
        std::fs::write(&csv_path, csv.as_bytes()).unwrap();

        let err = s.execute("model.amplitude.import_csv", &json!({"path": csv_path.to_string_lossy()})).unwrap_err().to_string();
        assert!(err.contains("line ") && err.contains("budget"), "{err}");
        assert_eq!(s.model.amplitudes().len(), 4);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
