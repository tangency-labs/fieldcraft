//! Where the model names the design's geometry, and renaming a face, edge or vertex everywhere.
//!
//! Definitions refer to the design's entities by persistent name (`F2:top`, `F2:side:l1|F2:top`).
//! When the design is opened again, a name the design no longer has leaves the definition
//! naming nothing; [`Model::name_uses`] lists every such use so the opener can say which, and
//! [`Model::rename_entity`] moves every use of a name, and the mesh's tags, to the entity's new
//! name. The uses: sets, edge and face seeds, size controls, mesh plans, face merges and splits, fluid
//! domains' obstacle faces, fluid regions' bodies, boundaries and periodic sides, and fluid steps' monitors; boundary conditions, loads, contacts and
//! ties reach geometry through their sets. Defeatures name features by id, which do not change.
//! Midsurfaces name the faces of a solid they take out of the design, so the opener cannot look
//! them up there: a wall that is gone is an error of its midsurface, listed with the design's.

use crate::geometry::{Entity, GeometryRef};
use std::collections::{BTreeMap, BTreeSet};

use crate::{Error, FluidBoundary, Model, Procedure, Result, SizeRegion};

/// One place the model names a design entity.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameUse {
    /// What names it, for messages: ``set `cut` ``, ``edge seed``, ``size control `Hole` ``, …
    pub owner: String,
    pub reference: GeometryRef,
}

/// What each entity a model names becomes in another design: one entity, or the several it is cut
/// into there ([`Model::remap_entities`]).
pub type EntityMap = BTreeMap<GeometryRef, Vec<GeometryRef>>;

/// The entity an owner that takes only one follows `from` to.
fn single<'a>(owner: &str, from: &GeometryRef, map: &'a EntityMap) -> Result<Option<&'a GeometryRef>> {
    match map.get(from).map(Vec::as_slice) {
        None => Ok(None),
        Some([to]) => Ok(Some(to)),
        Some(several) => {
            Err(Error::Invalid(format!("{owner} takes one {}, and {from} maps to {}: define it again", from.entity.kind(), several.len())))
        }
    }
}

/// Each of `items` followed to every entity its own maps to (`entity` gives it), in order.
/// Counts the uses that moved into `moved`.
fn spread<T: Clone>(items: &mut Vec<T>, map: &EntityMap, moved: &mut usize, entity: impl Fn(&mut T) -> Option<&mut GeometryRef>) {
    let mut out = Vec::with_capacity(items.len());
    for mut item in items.drain(..) {
        let Some(targets) = entity(&mut item).and_then(|r| map.get(r)) else {
            out.push(item);
            continue;
        };
        *moved += 1;
        for to in targets {
            let mut copy = item.clone();
            if let Some(r) = entity(&mut copy) {
                *r = to.clone();
            }
            out.push(copy);
        }
    }
    *items = out;
}

/// The first entity `refs` names twice.
fn twice<'a>(refs: impl IntoIterator<Item = &'a GeometryRef>) -> Option<&'a GeometryRef> {
    let mut seen = BTreeSet::new();
    refs.into_iter().find(|r| !seen.insert(*r))
}

/// The face references a fluid boundary list holds.
fn boundary_faces(faces: &[FluidBoundary]) -> impl Iterator<Item = &GeometryRef> {
    faces.iter().filter_map(|f| match f {
        FluidBoundary::Surface(r) => Some(r),
        FluidBoundary::Box(_) => None,
    })
}

/// `name` as a reference to a face of `body` (invalid names are skipped: nothing can match them).
fn face_use(owner: &str, body: &str, name: &str, out: &mut Vec<NameUse>) {
    if let Ok(reference) = GeometryRef::face(body, name) {
        out.push(NameUse { owner: owner.to_string(), reference });
    }
}

impl Model {
    /// Every place a definition names a design entity, in a fixed order (the mesh's own tags are
    /// [`crate::Classification::entities`]).
    pub fn name_uses(&self) -> Vec<NameUse> {
        let mut out = Vec::new();
        let mut push = |owner: String, r: &GeometryRef| out.push(NameUse { owner, reference: r.clone() });
        for (name, set) in &self.sets {
            for r in &set.geometry {
                push(format!("set `{name}`"), r);
            }
        }
        for seed in &self.seeds {
            push(format!("{} seed", seed.on.entity.kind()), &seed.on);
        }
        for (name, c) in &self.size_controls {
            if let SizeRegion::Geometry(refs) = &c.region {
                for r in refs {
                    push(format!("size control `{name}`"), r);
                }
            }
        }
        for (name, d) in &self.fluid_domains {
            let owner = format!("fluid domain `{name}`");
            for s in &d.surfaces {
                push(owner.clone(), &s.face);
            }
            for s in d.thermal.iter().flat_map(|t| &t.surfaces) {
                push(owner.clone(), &s.face);
            }
        }
        for (name, region) in &self.fluid_regions {
            // An invalid name is skipped: nothing can match it.
            for r in region.bodies.iter().filter_map(|b| GeometryRef::body(b).ok()) {
                push(format!("fluid region `{name}`"), &r);
            }
            for r in region.faces().flatten() {
                push(format!("fluid region `{name}`"), r);
            }
        }
        for step in &self.steps {
            if let Procedure::Fluid { steady: Some(steady), .. } = &step.procedure {
                for m in &steady.monitors {
                    if let crate::FlowMonitor::Force { faces } | crate::FlowMonitor::Heat { faces } = m {
                        for r in boundary_faces(faces) {
                            push(format!("step `{}` monitor", step.name), r);
                        }
                    }
                }
            }
        }
        for (name, plan) in &self.mesh_plans {
            let owner = format!("mesh plan `{name}`");
            for f in plan.features.iter().flat_map(|f| &f.faces).chain(plan.rings.iter().flat_map(|r| &r.faces)) {
                face_use(&owner, &plan.body, f, &mut out);
            }
        }
        for m in &self.face_merges {
            let owner = format!("face merge `{}`", m.name);
            for f in m.faces.iter().chain(&m.into) {
                face_use(&owner, &m.body, f, &mut out);
            }
        }
        for s in &self.face_splits {
            face_use(&format!("face split `{}`", s.name), &s.body, &s.face, &mut out);
        }
        out
    }

    /// Rename entity `from` to `to` (a face, edge or vertex of the same body, as the design names
    /// it now) in every use [`Model::name_uses`] lists and in the mesh's tags, so the mesh and
    /// every definition follow it. Only exact uses of `from` move (not the names of its pieces).
    /// Refused, changing nothing, when `to` is already a tag of the mesh or what a seed seeds:
    /// two names would then become one, which the caller must decide. Returns the uses moved.
    pub fn rename_entity(&mut self, from: &GeometryRef, to: &GeometryRef) -> Result<usize> {
        let (Some(old), Some(new)) = (from.entity.name(), to.entity.name()) else {
            return Err(Error::Invalid("only faces, edges and vertices are renamed".into()));
        };
        if from.body != to.body || from.entity.kind() != to.entity.kind() {
            return Err(Error::Invalid(format!("{from} cannot become {to}: a rename keeps the body and the kind")));
        }
        if from == to {
            return Ok(0);
        }
        let tagged = self.classification.entities().contains(from);
        if tagged && self.classification.entities().contains(to) {
            return Err(Error::Invalid(format!("the mesh is tagged with both {from} and {to}")));
        }
        if self.seeds.iter().any(|s| &s.on == from) && self.seeds.iter().any(|s| &s.on == to) {
            return Err(Error::Invalid(format!("both {from} and {to} are seeded")));
        }
        let uses = self.name_uses();
        if let Some(u) = uses.iter().find(|u| &u.reference == from && uses.iter().any(|v| v.owner == u.owner && &v.reference == to)) {
            return Err(Error::Invalid(format!("{} names both {from} and {to}", u.owner)));
        }
        // The definitions as renamed must read back from a file, as `fieldcraft_io::read` replays
        // them through the same checks; tried on a copy without the mesh, which they don't need.
        let mut trial = self.definitions();
        trial.rename_in_definitions(from, to, old, new);
        if let Err(e) = trial.reads_back() {
            return Err(Error::Invalid(format!("renaming {from} to {to} would leave a model that cannot be read back ({e})")));
        }
        let moved = self.rename_in_definitions(from, to, old, new);
        if tagged {
            self.classification.rename_entity(from, to);
        }
        Ok(moved)
    }

    /// Whether a file of the definitions would read back.
    fn reads_back(&self) -> Result<()> {
        let v = serde_json::to_value(self).map_err(|e| Error::Invalid(e.to_string()))?;
        <Model as serde::Deserialize>::deserialize(v).map(|_| ()).map_err(|e| Error::Invalid(e.to_string()))
    }

    /// Follow every definition from the entities it names to those `map` gives for them, all at
    /// once, so two names may swap ([`Model::name_uses`] lists the uses). An entity that maps to
    /// several is replaced by all of them where a definition takes a list: a set's geometry (a
    /// force on the set keeps its resultant, a pressure its value), a size control's, a fluid
    /// domain's surfaces, a fluid region's bodies, rows and periodic sides, and a monitor's faces, each
    /// surface with its own condition. Two entities of one set, size control or row may become one,
    /// named once. Refused, changing nothing: what
    /// takes one entity (a seed, a mesh plan's, a face merge's or a split's face) and would get
    /// several; two seeds or two fluid conditions on one entity; a face of a mesh plan, merge or
    /// split on another body (they belong to a body); a change of kind. The mesh's tags stay as
    /// they are: a mesh of the design before is not one of this. Returns the uses moved.
    pub fn remap_entities(&mut self, map: &EntityMap) -> Result<usize> {
        let (after, moved) = self.remapped(map)?;
        self.sets = after.sets;
        self.seeds = after.seeds;
        self.size_controls = after.size_controls;
        self.fluid_domains = after.fluid_domains;
        self.fluid_regions = after.fluid_regions;
        self.steps = after.steps;
        self.mesh_plans = after.mesh_plans;
        self.face_merges = after.face_merges;
        self.face_splits = after.face_splits;
        Ok(moved)
    }

    /// What [`Model::remap_entities`] would move, or why it would refuse, leaving the model as it is
    /// (`&mut` only to copy the definitions without the mesh).
    pub fn check_remap(&mut self, map: &EntityMap) -> Result<usize> {
        self.remapped(map).map(|(_, moved)| moved)
    }

    /// The definitions as `map` moves them, and the uses moved.
    fn remapped(&mut self, map: &EntityMap) -> Result<(Model, usize)> {
        for (from, to) in map {
            if to.is_empty() {
                return Err(Error::Invalid(format!("{from} maps to nothing")));
            }
            if let Some(other) = to.iter().find(|t| t.entity.kind() != from.entity.kind()) {
                return Err(Error::Invalid(format!("{from} cannot become {other}: they are not of one kind")));
            }
            if let Some(again) = twice(to) {
                return Err(Error::Invalid(format!("{from} maps to {again} twice")));
            }
        }
        let mut after = self.definitions();
        let moved = after.remap_definitions(map)?;
        after.reads_back().map_err(|e| Error::Invalid(format!("the mapped model could not be read back ({e})")))?;
        Ok((after, moved))
    }

    fn remap_definitions(&mut self, map: &EntityMap) -> Result<usize> {
        let mut moved = 0;
        // A list of entities names each once, also where two became one.
        let listed = |refs: &mut Vec<GeometryRef>, moved: &mut usize| {
            if refs.iter().any(|r| map.contains_key(r)) {
                spread(refs, map, moved, |r| Some(r));
                let mut seen = BTreeSet::new();
                refs.retain(|r| seen.insert(r.clone()));
            }
        };
        for set in self.sets.values_mut() {
            listed(&mut set.geometry, &mut moved);
        }
        for c in self.size_controls.values_mut() {
            if let SizeRegion::Geometry(refs) = &mut c.region {
                listed(refs, &mut moved);
            }
        }
        for region in self.fluid_regions.values_mut() {
            region.faces_mut().for_each(|faces| listed(faces, &mut moved));
            // Its cells are those of whole bodies, named once each.
            let onto = |body: &String| GeometryRef::body(body).ok().and_then(|r| map.get(&r));
            if region.bodies.iter().any(|b| onto(b).is_some()) {
                let mut bodies: Vec<String> = Vec::new();
                for body in std::mem::take(&mut region.bodies) {
                    let to = onto(&body).map(|to| to.iter().map(|r| r.body.clone()).collect());
                    moved += usize::from(to.is_some());
                    for b in to.unwrap_or_else(|| vec![body]) {
                        if !bodies.contains(&b) {
                            bodies.push(b);
                        }
                    }
                }
                region.bodies = bodies;
            }
        }
        for seed in &mut self.seeds {
            if let Some(to) = single(&format!("the seed on {}", seed.on), &seed.on, map)? {
                seed.on = to.clone();
                moved += 1;
            }
        }
        if let Some(r) = twice(self.seeds.iter().map(|s| &s.on)) {
            return Err(Error::Invalid(format!("two seeds would be on {r}: delete one of them first")));
        }
        self.seeds.sort_by(|a, b| a.on.cmp(&b.on));
        for (name, d) in &mut self.fluid_domains {
            spread(&mut d.surfaces, map, &mut moved, |s| Some(&mut s.face));
            let mut clash = twice(d.surfaces.iter().map(|s| &s.face));
            if let Some(t) = &mut d.thermal {
                spread(&mut t.surfaces, map, &mut moved, |s| Some(&mut s.face));
                clash = clash.or(twice(t.surfaces.iter().map(|s| &s.face)));
            }
            if let Some(r) = clash {
                return Err(Error::Invalid(format!("fluid domain `{name}` would have two conditions on {r}")));
            }
        }
        for step in &mut self.steps {
            if let Procedure::Fluid { steady: Some(steady), .. } = &mut step.procedure {
                for m in &mut steady.monitors {
                    if let crate::FlowMonitor::Force { faces } | crate::FlowMonitor::Heat { faces } = m {
                        spread(faces, map, &mut moved, |f| match f {
                            FluidBoundary::Surface(r) => Some(r),
                            FluidBoundary::Box(_) => None,
                        });
                        // Two faces that map to one target are one face to the monitor: a repeat
                        // would be a second wall group on it, which the solver refuses.
                        let mut seen = BTreeSet::new();
                        faces.retain(|f| match f {
                            FluidBoundary::Surface(r) => seen.insert(r.clone()),
                            FluidBoundary::Box(_) => true,
                        });
                    }
                }
            }
        }
        // Faces held as plain names beside their body.
        let mut follow = |owner: &str, body: &str, name: &mut String| -> Result<()> {
            let Ok(from) = GeometryRef::face(body, name.as_str()) else { return Ok(()) };
            let Some(to) = single(owner, &from, map)? else { return Ok(()) };
            if to.body != body {
                return Err(Error::Invalid(format!("{owner} belongs to body {body} and cannot follow {from} to {to}: define it again there")));
            }
            if let Some(new) = to.entity.name() {
                *name = new.to_string();
                moved += 1;
            }
            Ok(())
        };
        for (name, plan) in &mut self.mesh_plans {
            let (owner, body) = (format!("mesh plan `{name}`"), plan.body.clone());
            for f in plan.features.iter_mut().flat_map(|f| &mut f.faces).chain(plan.rings.iter_mut().flat_map(|r| &mut r.faces)) {
                follow(&owner, &body, f)?;
            }
        }
        for m in &mut self.face_merges {
            let owner = format!("face merge `{}`", m.name);
            for f in m.faces.iter_mut().chain(&mut m.into) {
                follow(&owner, &m.body, f)?;
            }
        }
        for s in &mut self.face_splits {
            follow(&format!("face split `{}`", s.name), &s.body, &mut s.face)?;
        }
        Ok(moved)
    }

    /// The model without its mesh (nodes, elements and their tags): its definitions alone.
    fn definitions(&mut self) -> Model {
        let nodes = std::mem::take(&mut self.nodes);
        let elements = std::mem::take(&mut self.elements);
        let classification = std::mem::take(&mut self.classification);
        let copy = self.clone();
        self.nodes = nodes;
        self.elements = elements;
        self.classification = classification;
        copy
    }

    /// [`Model::rename_entity`] in the definitions (not the mesh's tags); the uses moved.
    fn rename_in_definitions(&mut self, from: &GeometryRef, to: &GeometryRef, old: &str, new: &str) -> usize {
        let mut moved = 0;
        let mut swap = |r: &mut GeometryRef| {
            if r == from {
                *r = to.clone();
                moved += 1;
            }
        };
        for set in self.sets.values_mut() {
            set.geometry.iter_mut().for_each(&mut swap);
        }
        for seed in &mut self.seeds {
            swap(&mut seed.on);
        }
        self.seeds.sort_by(|a, b| a.on.cmp(&b.on));
        for c in self.size_controls.values_mut() {
            if let SizeRegion::Geometry(refs) = &mut c.region {
                refs.iter_mut().for_each(&mut swap);
            }
        }
        for d in self.fluid_domains.values_mut() {
            d.surfaces.iter_mut().for_each(|s| swap(&mut s.face));
            for s in d.thermal.iter_mut().flat_map(|t| &mut t.surfaces) {
                swap(&mut s.face);
            }
        }
        for region in self.fluid_regions.values_mut() {
            region.faces_mut().flatten().for_each(&mut swap);
        }
        for step in &mut self.steps {
            if let Procedure::Fluid { steady: Some(steady), .. } = &mut step.procedure {
                for m in &mut steady.monitors {
                    if let crate::FlowMonitor::Force { faces } | crate::FlowMonitor::Heat { faces } = m {
                        for f in faces {
                            if let FluidBoundary::Surface(r) = f {
                                swap(r);
                            }
                        }
                    }
                }
            }
        }
        // Faces held as plain names beside their body.
        if matches!(from.entity, Entity::Face(_)) {
            let mut rename = |body: &str, name: &mut String| {
                if body == from.body && name == old {
                    *name = new.to_string();
                    moved += 1;
                }
            };
            for plan in self.mesh_plans.values_mut() {
                let body = plan.body.clone();
                for f in plan.features.iter_mut().flat_map(|f| &mut f.faces).chain(plan.rings.iter_mut().flat_map(|r| &mut r.faces)) {
                    rename(&body, f);
                }
            }
            for m in &mut self.face_merges {
                for f in m.faces.iter_mut().chain(&mut m.into) {
                    rename(&m.body, f);
                }
            }
            for s in &mut self.face_splits {
                rename(&s.body, &mut s.face);
            }
        }
        moved
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Divisions, FaceMerge, FaceSplit, Seed, SeedConstraint, Set, SizeControl};

    fn face(n: &str) -> GeometryRef {
        GeometryRef::face("B", n).unwrap()
    }

    fn edge(n: &str) -> GeometryRef {
        GeometryRef::new("B", Entity::Edge(n.into())).unwrap()
    }

    #[test]
    fn a_rename_moves_every_use_and_the_mesh_tag() {
        let mut m = Model::default();
        m.add_set("cut", Set::of_geometry(vec![face("F9:face:4"), face("F1:top")])).unwrap();
        m.set_size_control("Fine", SizeControl { region: SizeRegion::Geometry(vec![face("F9:face:4")]), size: 1.0, growth: None }).unwrap();
        m.set_seed(Seed::new(face("F9:face:4"), Divisions::Count(3), None, SeedConstraint::Exact).unwrap()).unwrap();
        m.add_face_merge(FaceMerge { name: "M".into(), body: "B".into(), faces: vec!["F9:face:4".into(), "F1:top".into()], into: None }).ok();
        m.add_datum("D", crate::Datum::Plane { point: [0.0; 3], normal: [0.0, 0.0, 1.0] }).unwrap();
        m.add_face_split(FaceSplit { name: "S".into(), body: "B".into(), face: "F9:face:4".into(), datum: "D".into() }).unwrap();
        let tag = m.geometry_tag(&face("F9:face:4")).unwrap();
        let before = m.name_uses();
        assert!(before.iter().any(|u| u.owner == "set `cut`" && u.reference == face("F9:face:4")));
        assert!(before.iter().any(|u| u.owner == "face seed" && u.reference == face("F9:face:4")));
        let moved = m.rename_entity(&face("F9:face:4"), &face("F9:section")).unwrap();
        let after = m.name_uses();
        // Every use of the old name moved, nothing else did.
        assert_eq!(moved, before.iter().filter(|u| u.reference == face("F9:face:4")).count(), "{before:?}");
        assert!(after.iter().all(|u| u.reference != face("F9:face:4")), "{after:?}");
        assert_eq!(after.len(), before.len());
        assert_eq!(m.classification().entity(tag), Some(&face("F9:section")));
        assert_eq!(m.geometry_tag(&face("F9:section")).unwrap(), tag);
    }

    /// A merge of `A` and `C` would list `C` twice after `A` became `C`: the file saves, and then
    /// never reads back ("face `C` is listed twice"). Refused, changing nothing.
    #[test]
    fn a_rename_onto_a_name_its_owner_lists_already_is_refused() {
        let mut m = Model::default();
        m.add_face_merge(FaceMerge { name: "M".into(), body: "B".into(), faces: vec!["A".into(), "C".into()], into: None }).unwrap();
        let before = m.clone();
        let e = m.rename_entity(&face("A"), &face("C")).unwrap_err().to_string();
        assert!(e.contains("face merge `M` names both"), "{e}");
        assert_eq!(m, before);
        // The read-back check stands behind it: a merge whose list holds the new name twice.
        let mut definitions = m.definitions();
        definitions.rename_in_definitions(&face("A"), &face("C"), "A", "C");
        let v = serde_json::to_value(&definitions).unwrap();
        assert!(<Model as serde::Deserialize>::deserialize(v).is_err());
    }

    /// The two holes of a plate, named the other way round in the next design, swap in one go, and
    /// a face cut in two is both halves in a set.
    #[test]
    fn a_map_swaps_names_and_spreads_a_split_face() {
        let mut m = Model::default();
        m.add_set("support", Set::of_geometry(vec![face("H1")])).unwrap();
        m.add_set("load", Set::of_geometry(vec![face("H2"), face("top")])).unwrap();
        m.set_seed(Seed::new(face("H1"), Divisions::Count(3), None, SeedConstraint::Exact).unwrap()).unwrap();
        let map =
            EntityMap::from([(face("H1"), vec![face("H2")]), (face("H2"), vec![face("H1")]), (face("top"), vec![face("top:a"), face("top:b")])]);
        let before = m.clone();
        assert_eq!(m.check_remap(&map).unwrap(), 4);
        assert_eq!(m, before);
        assert_eq!(m.remap_entities(&map).unwrap(), 4);
        assert_eq!(m.sets()["support"].geometry, [face("H2")]);
        assert_eq!(m.sets()["load"].geometry, [face("H1"), face("top:a"), face("top:b")]);
        assert_eq!(m.seeds()[0].on, face("H2"));
        // Both faces of a set onto one: named once.
        m.remap_entities(&EntityMap::from([(face("top:a"), vec![face("top")]), (face("top:b"), vec![face("top")])])).unwrap();
        assert_eq!(m.sets()["load"].geometry, [face("H1"), face("top")]);
    }

    /// A fluid region's boundary rows and periodic sides follow a map and a rename, and two rows
    /// that would come onto one face are refused.
    #[test]
    fn a_fluid_region_follows_its_faces() {
        let mut m = Model::default();
        let water = crate::Material { fluid: Some(crate::Fluid::Newtonian { viscosity: 1e-3 }), density: Some(1e3), ..Default::default() };
        m.add_material("Water", water).unwrap();
        let region: crate::FluidRegion = serde_json::from_value(serde_json::json!({
            "material": "Water",
            "boundaries": [
                {"faces": [face("in")], "condition": {"type": "inflow", "velocity": [1, 0, 0]}},
                {"faces": [face("out")], "condition": {"type": "outflow", "pressure": 0}},
            ],
            "periodic": [{"a": [face("low")], "b": [face("high")]}],
        }))
        .unwrap();
        m.add_fluid_region("Duct", region).unwrap();
        assert_eq!(m.name_uses().iter().filter(|u| u.owner == "fluid region `Duct`").count(), 4);
        let map = EntityMap::from([(face("in"), vec![face("in:a"), face("in:b")]), (face("low"), vec![face("left")])]);
        assert_eq!(m.remap_entities(&map).unwrap(), 2);
        assert_eq!(m.rename_entity(&face("high"), &face("right")).unwrap(), 1);
        // The bodies whose cells it fills follow a row of their own.
        let mut two = m.fluid_region("Duct").unwrap().clone();
        two.bodies = vec!["Old".into(), "Kept".into()];
        m.replace_fluid_region("Duct", two).unwrap();
        let body = |n: &str| GeometryRef::body(n).unwrap();
        assert!(m.name_uses().iter().any(|u| u.owner == "fluid region `Duct`" && u.reference == body("Old")));
        let map = EntityMap::from([(body("Old"), vec![body("Kept"), body("New")])]);
        assert_eq!(m.remap_entities(&map).unwrap(), 1);
        assert_eq!(m.fluid_region("Duct").unwrap().bodies, ["Kept", "New"]);
        let region = m.fluid_region("Duct").unwrap();
        assert_eq!(region.boundaries[0].faces, [face("in:a"), face("in:b")]);
        assert_eq!((&region.periodic[0].a, &region.periodic[0].b), (&vec![face("left")], &vec![face("right")]));
        let before = m.clone();
        let e = m.remap_entities(&EntityMap::from([(face("out"), vec![face("in:a")])])).unwrap_err().to_string();
        assert!(e.contains("named twice"), "{e}");
        assert_eq!(m, before);
    }

    #[test]
    fn a_map_that_leaves_no_sound_model_is_refused() {
        let mut m = Model::default();
        for n in ["A", "C"] {
            m.set_seed(Seed::new(face(n), Divisions::Count(3), None, SeedConstraint::Exact).unwrap()).unwrap();
        }
        m.add_face_merge(FaceMerge { name: "M".into(), body: "B".into(), faces: vec!["D".into(), "E".into()], into: None }).unwrap();
        let before = m.clone();
        let elsewhere = GeometryRef::face("Other", "D").unwrap();
        for (from, to, why) in [
            ("A", vec![face("C")], "two seeds"),
            ("A", vec![face("X"), face("Y")], "takes one face"),
            ("A", vec![edge("X|Y")], "not of one kind"),
            ("A", vec![], "nothing"),
            ("A", vec![face("X"), face("X")], "twice"),
            ("D", vec![elsewhere], "belongs to body B"),
            ("D", vec![face("E")], "read back"),
        ] {
            let e = m.remap_entities(&EntityMap::from([(face(from), to)])).unwrap_err().to_string();
            assert!(e.contains(why), "{why}: {e}");
            assert_eq!(m, before, "{why}");
        }
    }

    #[test]
    fn a_rename_that_would_join_two_names_is_refused() {
        let mut m = Model::default();
        m.geometry_tag(&face("A")).unwrap();
        m.geometry_tag(&face("B")).unwrap();
        assert!(m.rename_entity(&face("A"), &face("B")).is_err());
        assert!(m.rename_entity(&face("A"), &edge("A|C")).is_err());
        assert_eq!(m.classification().entities(), &[face("A"), face("B")]);
    }
}
