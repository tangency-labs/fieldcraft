//! Body selection for the tetrahedral mesher, previews and replacement checks.
use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::{Entity, GeometryRef, Model, Set};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::cmd::hex;
use crate::{EngineError, Result, Session};

pub(in crate::cmd) const MAX_PAIRS: usize = hex::MAX_BODIES;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(in crate::cmd) struct Interface {
    pub(super) name: String,
    pub(super) a: GeometryRef,
    pub(super) b: GeometryRef,
}

pub(in crate::cmd) enum Mode {
    Automatic(Vec<Interface>),
    Independent,
    Together(Vec<Interface>),
}

pub(super) fn mode(p: &Value) -> Result<Mode> {
    let Some(mode) = p.get("meshing") else { return Ok(Mode::Automatic(Vec::new())) };
    if let Some(key) = mode.as_object().and_then(|object| object.keys().find(|k| !matches!(k.as_str(), "type" | "interfaces"))) {
        return Err(EngineError::Params(format!("unknown body meshing parameter `{key}`")));
    }
    match mode.get("type").and_then(Value::as_str) {
        Some("automatic") if mode.get("interfaces").is_none_or(|v| v.as_array().is_some_and(Vec::is_empty)) => Ok(Mode::Automatic(Vec::new())),
        Some("independent") if mode.get("interfaces").is_none() => Ok(Mode::Independent),
        Some(kind @ ("automatic" | "together")) => {
            let rows = mode
                .get("interfaces")
                .and_then(Value::as_array)
                .filter(|r| (1..=MAX_PAIRS).contains(&r.len()))
                .ok_or_else(|| EngineError::Params(format!("select 1 to {MAX_PAIRS} CAD face pairs to mesh together")))?;
            let mut used = BTreeSet::new();
            let mut pairs = Vec::with_capacity(rows.len());
            for row in rows {
                let mut pair: Interface =
                    serde_json::from_value(row.clone()).map_err(|e| EngineError::Params(format!("invalid material interface: {e}")))?;
                fieldcraft_model::check_name("interface set", &pair.name)?;
                if pair.a.body == pair.b.body || !matches!((&pair.a.entity, &pair.b.entity), (Entity::Face(_), Entity::Face(_))) {
                    return Err(EngineError::Params(format!("interface `{}` needs one CAD face from each of two distinct bodies", pair.name)));
                }
                // A fixed visit order also fixes the chosen surface orientation and output labels.
                if pair.b < pair.a {
                    std::mem::swap(&mut pair.a, &mut pair.b);
                }
                for face in [&pair.a, &pair.b] {
                    if !used.insert(face.clone()) {
                        return Err(EngineError::Params(format!("ambiguous interface `{}`: {face} already belongs to a pair", pair.name)));
                    }
                }
                pairs.push(pair);
            }
            pairs.sort_by(|l, r| (&l.a, &l.b).cmp(&(&r.a, &r.b)));
            Ok(if kind == "together" { Mode::Together(pairs) } else { Mode::Automatic(pairs) })
        }
        _ => Err(EngineError::Params(
            "choose automatic, independent, or together body meshing. Independent meshing does not accept interface pairs".into(),
        )),
    }
}

/// Replacement, size previews and actual meshing must agree on which bodies will change.
pub(in crate::cmd) fn selection(s: &Session, p: &Value) -> Result<(Mode, Vec<String>)> {
    let mode = mode(p)?;
    let mut names = match &mode {
        Mode::Together(pairs) if p.get("body").is_none() && p.get("bodies").is_none() && p.get("surface").is_none() => {
            participants(pairs).into_iter().collect()
        }
        _ => hex::targets(s, p)?,
    };
    if names.len() > hex::MAX_BODIES {
        return Err(EngineError::Params(format!("select at most {} bodies", hex::MAX_BODIES)));
    }
    if let Mode::Together(pairs) = &mode {
        names.sort();
        if !names.iter().eq(participants(pairs).iter()) {
            return Err(EngineError::Params("the selected bodies must match the material interface participants exactly".into()));
        }
    }
    if let Mode::Automatic(pairs) = &mode
        && participants(pairs).iter().any(|name| !names.contains(name))
    {
        return Err(EngineError::Params("each named interface must belong to the selected bodies".into()));
    }
    Ok((mode, names))
}

fn participants(pairs: &[Interface]) -> BTreeSet<String> {
    pairs.iter().flat_map(|i| [&i.a.body, &i.b.body]).cloned().collect()
}

pub(in crate::cmd) fn targets(s: &Session, p: &Value) -> Result<Vec<String>> {
    selection(s, p).map(|(_, names)| names)
}

/// A geometry set selects entire CAD faces. An automatic merge can cover only part of
/// a face, so compare the complete element-face lists before publishing a name.
pub(in crate::cmd) fn name_interfaces(model: &mut Model, mode: &Mode, interfaces: &mut Vec<Value>, warnings: &mut Vec<String>) -> Result<()> {
    let pairs = match mode {
        Mode::Automatic(pairs) | Mode::Together(pairs) if !pairs.is_empty() => pairs,
        _ => return Ok(()),
    };
    let strict = matches!(mode, Mode::Together(_));
    let tags = model.classification();
    let selected: BTreeMap<_, _> = pairs.iter().flat_map(|i| [&i.a, &i.b]).map(|face| (face, tags.tags_selected_by(face))).collect();
    let mut by_tag: BTreeMap<u32, Vec<Vec<u32>>> = selected.values().flatten().map(|&tag| (tag, Vec::new())).collect();
    for (&element, c) in tags.elements() {
        for (&face, &tag) in &c.faces {
            if let Some(keys) = by_tag.get_mut(&tag) {
                let mut nodes = model.face_nodes(fieldcraft_model::ElementFace { element, face }).ok_or_else(|| EngineError::Internal {
                    command: "mesh.tet.generate".into(),
                    message: format!("missing face {face} of element {element}"),
                })?;
                nodes.sort_unstable();
                keys.push(nodes);
            }
        }
    }
    let facets = |face: &GeometryRef| {
        let mut keys: Vec<_> = selected.get(face).into_iter().flatten().filter_map(|t| by_tag.get(t)).flatten().collect();
        keys.sort_unstable();
        keys
    };
    let mut sets = BTreeMap::<&str, Vec<GeometryRef>>::new();
    let mut incomplete = BTreeSet::new();
    let mut named = Vec::new();
    for pair in pairs {
        let (a, b) = (&pair.a, &pair.b);
        let faces = facets(a);
        let matches = !faces.is_empty() && faces == facets(b);
        let body_names = [a.body.as_str(), b.body.as_str()];
        let face_names = [a.entity.name().unwrap_or_default(), b.entity.name().unwrap_or_default()];
        let entry = if strict {
            if !matches {
                return Err(EngineError::Internal { command: "mesh.tet.generate".into(), message: format!("lost shared faces of {}", pair.name) });
            }
            let mut entry = hex::interface(body_names, face_names);
            entry["joined"] = json!("merged");
            entry["nodes"] = json!(faces.iter().flat_map(|f| f.iter()).collect::<BTreeSet<_>>().len());
            interfaces.push(entry);
            interfaces.len().checked_sub(1)
        } else {
            interfaces.iter().position(|row| {
                (0..2).any(|i| {
                    row["bodies"][i] == body_names[0]
                        && row["bodies"][1 - i] == body_names[1]
                        && row["faces"][i] == face_names[0]
                        && row["faces"][1 - i] == face_names[1]
                })
            })
        };
        if let Some(index) = entry.filter(|&index| matches && interfaces.get(index).is_some_and(|row| row["joined"] == "merged")) {
            named.push((index, pair.name.as_str(), faces.len()));
            sets.entry(&pair.name).or_default().extend([a.clone(), b.clone()]);
        } else {
            incomplete.insert(pair.name.as_str());
            warnings.push(format!("{} ({a} and {b}): the complete faces do not match, so the interface set was not created", pair.name));
        }
    }
    for (index, name, triangles) in named {
        if !incomplete.contains(name)
            && let Some(entry) = interfaces.get_mut(index)
        {
            entry["name"] = json!(name);
            entry["triangles"] = json!(triangles);
        }
    }
    for (name, refs) in sets {
        if incomplete.contains(name) {
            continue;
        }
        let set = Set::of_geometry(refs).normalized()?;
        match model.set(name) {
            Some(old) if *old != set => return Err(EngineError::Params(format!("interface set {name} already selects different entities"))),
            Some(_) => (),
            None => model.add_set(name, set)?,
        }
    }
    Ok(())
}
