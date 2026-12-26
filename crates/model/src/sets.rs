//! Named sets: regions of the model that sections, couplings, boundary conditions and loads
//! apply to.
//!
//! A set is defined by geometry names, explicit labels or both; it is resolved against the
//! current mesh into nodes, elements and element faces ([`ResolvedSet`]). Defining sets by
//! geometry is the norm: the definition outlives the mesh, so a remesh (or an edit of the design
//! followed by a remesh) keeps every set, section and load in place. Explicit labels are for
//! meshes with no geometry, such as one read from a deck.
//!
//! What each member contributes:
//! - a body: the elements of the body's dimension filling it (3D solids on the body, 2D elements
//!   on its faces when it has no 3D elements, 1D elements on its edges when it has neither), their
//!   nodes, and the element faces on the body's faces;
//! - a face: the element faces on it, the shell elements filling it, and their nodes;
//! - an edge: the element edges on it (what 2D models load), their nodes, the line elements
//!   filling it, and their nodes;
//! - a vertex: the node on it;
//! - node labels: those nodes; element labels: those elements and their nodes; element faces:
//!   those faces and their nodes; element edges: those edges and their nodes;
//! - other sets (`sets`): every member of each, so a set can be the union of others. One level
//!   only: a set that includes others cannot itself be included.
//!
//! A shell element has two faces, one per side, so a set of shells (by geometry or by label)
//! holds no element faces until it names a `side` ([`ShellSide`]): each of its shell elements
//! then also contributes its face on that side, decided again on every remesh, so a pressure or
//! traction on the set acts there (`crate::shell_side`). A union's side is for the shells of the
//! sets it includes too, in place of any side of their own; without one, each included set keeps
//! its own. Plane stress, plane strain and axisymmetric elements are not shells: their surface
//! loads act on the set's edges.
//!
//! A set may be **owned** by the load, boundary condition or section it was made for
//! ([`Owner`]): the region picked for that one definition, given inline in its command instead of
//! as a named set. It resolves like any other set, but lists of sets leave it out, it is deleted
//! with its owner and it follows its owner's renames.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::check::ResolvedSet;
use crate::mesh::check_label;
use crate::shell_side::ShellSide;
use crate::{
    ElementEdge, ElementFace, Entity, Error, GeometryRef, MAX_ELEMENTS, MAX_NODES, Model, Result, context, insert_new, not_in_use, remove_existing,
    replace_existing,
};

/// Most geometry references in one set.
pub const MAX_SET_REFERENCES: usize = 100_000;

/// Most other sets one set includes.
pub const MAX_SET_INCLUDES: usize = 256;

/// The definition a set was made for alone (its inline region).
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Owner {
    Load(String),
    BoundaryCondition(String),
    Section(String),
}

impl std::fmt::Display for Owner {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Owner::Load(n) => write!(f, "load `{n}`"),
            Owner::BoundaryCondition(n) => write!(f, "boundary condition `{n}`"),
            Owner::Section(n) => write!(f, "section `{n}`"),
        }
    }
}

/// A set's definition. Members are kept sorted and without repeats.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Set {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub geometry: Vec<GeometryRef>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub nodes: Vec<u32>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub elements: Vec<u32>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub faces: Vec<ElementFace>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub edges: Vec<ElementEdge>,
    /// Why the labels it lists no longer mean what they did: the mesh they were on was replaced
    /// by a remesh, whose new elements and nodes may carry the same labels ([`Model::mark_sets_stale`]).
    /// `None` while they still name what they were made on. Defining the set again clears it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stale: Option<String>,
    /// The loaded side of the set's shell elements: with it, each shell element of the set also
    /// contributes its face on that side. The faces of solid elements are not affected.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub side: Option<ShellSide>,
    /// Other sets whose members this one includes (a union).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sets: Vec<String>,
    /// The definition this set was made for alone; `None` for a named set of the model's own.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub owner: Option<Owner>,
}

impl Set {
    /// A set of geometry entities.
    pub fn of_geometry(geometry: Vec<GeometryRef>) -> Set {
        Set { geometry, ..Set::default() }
    }

    /// The union of other sets.
    pub fn of_sets(sets: Vec<String>) -> Set {
        Set { sets, ..Set::default() }
    }

    pub fn is_empty(&self) -> bool {
        self.geometry.is_empty()
            && self.nodes.is_empty()
            && self.elements.is_empty()
            && self.faces.is_empty()
            && self.edges.is_empty()
            && self.sets.is_empty()
    }

    /// Whether the set was made for one definition alone (and is hidden from lists of sets).
    pub fn is_owned(&self) -> bool {
        self.owner.is_some()
    }

    /// Check the definition's size and labels, and sort its members.
    pub fn normalized(mut self) -> Result<Set> {
        if self.is_empty() {
            return Err(Error::Invalid("a set needs geometry, nodes, elements, element faces, element edges or other sets".into()));
        }
        if self.sets.len() > MAX_SET_INCLUDES {
            return Err(Error::Limit(format!("a set includes at most {MAX_SET_INCLUDES} other sets")));
        }
        if self.geometry.len() > MAX_SET_REFERENCES {
            return Err(Error::Limit(format!("a set names at most {MAX_SET_REFERENCES} geometry entities")));
        }
        if self.nodes.len() > MAX_NODES || self.elements.len() > MAX_ELEMENTS || self.faces.len() > MAX_ELEMENTS || self.edges.len() > MAX_ELEMENTS {
            return Err(Error::Limit("a set lists at most as many members as a model holds".into()));
        }
        for &l in &self.nodes {
            check_label("node", l)?;
        }
        for &l in self.elements.iter().chain(self.faces.iter().map(|f| &f.element)).chain(self.edges.iter().map(|e| &e.element)) {
            check_label("element", l)?;
        }
        if let Some(f) = self.faces.iter().find(|f| f.face == 0) {
            return Err(Error::Invalid(format!("element {} face 0: faces are numbered from 1", f.element)));
        }
        if let Some(e) = self.edges.iter().find(|e| e.edge == 0) {
            return Err(Error::Invalid(format!("element {} edge 0: edges are numbered from 1", e.element)));
        }
        if let Some(side) = &self.side {
            side.validate()?;
        }
        for v in [&mut self.nodes, &mut self.elements] {
            v.sort_unstable();
            v.dedup();
        }
        self.faces.sort_unstable();
        self.faces.dedup();
        self.edges.sort_unstable();
        self.edges.dedup();
        self.geometry.sort();
        self.geometry.dedup();
        self.sets.sort();
        self.sets.dedup();
        Ok(self)
    }
}

impl Model {
    pub fn sets(&self) -> &BTreeMap<String, Set> {
        &self.sets
    }

    pub fn set(&self, name: &str) -> Option<&Set> {
        self.sets.get(name)
    }

    pub fn add_set(&mut self, name: &str, set: Set) -> Result<()> {
        let set = set.normalized().map_err(|e| context("set", name, e))?;
        self.check_includes(name, &set).map_err(|e| context("set", name, e))?;
        insert_new(&mut self.sets, "set", name, set)
    }

    pub fn replace_set(&mut self, name: &str, set: Set) -> Result<()> {
        let set = set.normalized().map_err(|e| context("set", name, e))?;
        self.check_includes(name, &set).map_err(|e| context("set", name, e))?;
        replace_existing(&mut self.sets, "set", name, set)
    }

    /// The sets `set` (to be called `name`) includes exist, are not owned by a definition and
    /// include no others; if `set` includes others, no set includes `name` (one level); and if
    /// `set` is owned, no set includes `name` (a definition's region is never included).
    fn check_includes(&self, name: &str, set: &Set) -> Result<()> {
        if let Some(owner) = &set.owner
            && let Some(by) = self.sets.iter().find(|(_, s)| s.sets.iter().any(|x| x == name)).map(|(n, _)| n)
        {
            return Err(Error::Invalid(format!("set `{by}` includes this set, so it cannot become the region of {owner}")));
        }
        for included in &set.sets {
            if included == name {
                return Err(Error::Invalid("a set cannot include itself".into()));
            }
            let other = self.sets.get(included).ok_or_else(|| Error::NotFound(format!("set `{included}`")))?;
            if let Some(owner) = &other.owner {
                return Err(Error::Invalid(format!("set `{included}` is the region of {owner}; save it as a set of its own to include it")));
            }
            if !other.sets.is_empty() {
                return Err(Error::Invalid(format!("set `{included}` includes other sets; a set can include only sets that do not")));
            }
        }
        if !set.sets.is_empty()
            && let Some(by) = self.sets.iter().find(|(_, s)| s.sets.iter().any(|x| x == name)).map(|(n, _)| n)
        {
            return Err(Error::Invalid(format!("set `{by}` includes this set, so it cannot include others")));
        }
        Ok(())
    }

    /// How diagnostics name set `name`: as a set, or, for a set a definition owns, as the region
    /// of that definition ("the region of load `push`").
    pub fn set_subject(&self, name: &str) -> String {
        match self.sets.get(name).and_then(|s| s.owner.as_ref()) {
            Some(owner) => format!("the region of {owner}"),
            None => format!("set `{name}`"),
        }
    }

    /// The name of the set `owner` owns, if any.
    pub fn owned_set(&self, owner: &Owner) -> Option<&str> {
        self.sets.iter().find(|(_, s)| s.owner.as_ref() == Some(owner)).map(|(n, _)| n.as_str())
    }

    /// Remove every set `owner` owns (when the definition is deleted, or no longer uses it).
    /// A set still used by another definition is kept and given up: it becomes a named set.
    pub fn remove_owned_sets(&mut self, owner: &Owner) {
        let owned: Vec<String> = self.sets.iter().filter(|(_, s)| s.owner.as_ref() == Some(owner)).map(|(n, _)| n.clone()).collect();
        for name in owned {
            if self.set_users(&name).is_empty() {
                self.sets.remove(&name);
            } else if let Some(s) = self.sets.get_mut(&name) {
                s.owner = None;
            }
        }
    }

    /// After an edit gave `owner` another target: each set it owns but no longer targets goes,
    /// or, while another definition uses it, becomes a named set of the model's own.
    pub fn prune_owned_sets(&mut self, owner: &Owner) {
        let dropped: Vec<String> =
            self.sets.iter().filter(|(n, s)| s.owner.as_ref() == Some(owner) && !self.owner_targets(owner, n)).map(|(n, _)| n.clone()).collect();
        for name in dropped {
            if self.set_users(&name).is_empty() {
                self.sets.remove(&name);
            } else if let Some(s) = self.sets.get_mut(&name) {
                s.owner = None;
            }
        }
    }

    /// Whether the definition `owner` names targets set `set`.
    fn owner_targets(&self, owner: &Owner, set: &str) -> bool {
        match owner {
            Owner::Load(n) => self.loads.get(n).is_some_and(|l| l.set() == Some(set)),
            Owner::BoundaryCondition(n) => self.boundary_conditions.get(n).is_some_and(|b| b.target().set() == Some(set)),
            Owner::Section(n) => self.sections.get(n).is_some_and(|s| s.set == set),
        }
    }

    /// Set `name` with the members of the sets it includes merged into its own (`sets` left
    /// empty): for a reader of its members rather than of its resolution, such as a grid solve
    /// that takes whole faces. `None` when there is no such set.
    pub fn flat_set(&self, name: &str) -> Option<Set> {
        let set = self.sets.get(name)?;
        if set.sets.is_empty() {
            return Some(set.clone());
        }
        let mut flat = Set { sets: Vec::new(), ..set.clone() };
        for included in set.sets.iter().filter_map(|n| self.sets.get(n)) {
            flat.geometry.extend(included.geometry.iter().cloned());
            flat.nodes.extend_from_slice(&included.nodes);
            flat.elements.extend_from_slice(&included.elements);
            flat.faces.extend_from_slice(&included.faces);
            flat.edges.extend_from_slice(&included.edges);
        }
        flat.geometry.sort();
        flat.geometry.dedup();
        for v in [&mut flat.nodes, &mut flat.elements] {
            v.sort_unstable();
            v.dedup();
        }
        flat.faces.sort_unstable();
        flat.faces.dedup();
        flat.edges.sort_unstable();
        flat.edges.dedup();
        Some(flat)
    }

    /// Turn the region `owner` owns into a named set of the model's own called `name`, listed
    /// with the other sets and kept when `owner` goes. Only the set `owner` targets is its
    /// region: another set merely tagged with `owner` is left alone.
    pub fn save_region_as_set(&mut self, owner: &Owner, name: &str) -> Result<()> {
        let old = self
            .sets
            .iter()
            .find(|(n, s)| s.owner.as_ref() == Some(owner) && self.owner_targets(owner, n))
            .map(|(n, _)| n.clone())
            .ok_or_else(|| Error::NotFound(format!("a region of {owner} (it targets a named set already)")))?;
        if old != name {
            self.rename(crate::rename::Kind::Set, &old, name)?;
        }
        if let Some(s) = self.sets.get_mut(name) {
            s.owner = None;
        }
        Ok(())
    }

    /// A set name that is free, made from `base` (a valid name): `base`, else `base-2`, `base-3`,
    /// …; an error when every one up to `base-999999` is taken.
    pub fn free_set_name(&self, base: &str) -> Result<String> {
        let base: String = base.chars().take(crate::MAX_NAME_LEN.saturating_sub(8)).collect();
        if !self.sets.contains_key(&base) {
            return Ok(base);
        }
        for i in 2..1_000_000u32 {
            let name = format!("{base}-{i}");
            if !self.sets.contains_key(&name) {
                return Ok(name);
            }
        }
        Err(Error::Limit(format!("every set name from `{base}` to `{base}-999999` is taken")))
    }

    /// The sets that list, by label, a node or an element of `removed` (after a remesh they
    /// name labels that are gone or now mean other mesh entities; sets by geometry re-resolve).
    pub fn sets_using(&self, removed: &crate::BodyMesh) -> Vec<String> {
        let element = |e: &u32| removed.elements.contains(e);
        self.sets
            .iter()
            .filter(|(_, s)| {
                s.nodes.iter().any(|n| removed.nodes.contains(n))
                    || s.elements.iter().any(element)
                    || s.faces.iter().any(|f| element(&f.element))
                    || s.edges.iter().any(|e| element(&e.element))
            })
            .map(|(name, _)| name.clone())
            .collect()
    }

    /// Mark sets `names` stale for `why` (a remesh replaced the mesh their labels were on): the
    /// check refuses them while a definition uses them, as their labels now name other elements.
    pub fn mark_sets_stale(&mut self, names: &[String], why: &str) {
        for name in names {
            if let Some(s) = self.sets.get_mut(name) {
                s.stale = Some(why.to_string());
            }
        }
    }

    pub fn remove_set(&mut self, name: &str) -> Result<()> {
        not_in_use("set", name, self.set_users(name))?;
        remove_existing(&mut self.sets, "set", name).map(|_| ())
    }

    /// The definitions that refer to a set, as `kind \`name\`` strings.
    pub fn set_users(&self, set: &str) -> Vec<String> {
        let mut users = self.set_model_users(set);
        users.extend(self.sets.iter().filter(|(_, s)| s.sets.iter().any(|x| x == set)).map(|(n, s)| match &s.owner {
            Some(owner) => owner.to_string(),
            None => format!("set `{n}`"),
        }));
        users
            .extend(self.boundary_conditions.iter().filter(|(_, b)| b.target().set() == Some(set)).map(|(n, _)| format!("boundary condition `{n}`")));
        users.extend(self.loads.iter().filter(|(_, l)| l.set() == Some(set)).map(|(n, _)| format!("load `{n}`")));
        users.extend(self.steps.iter().filter(|s| s.procedure.sets().any(|x| x == set)).map(|s| format!("step `{}`", s.name)));
        users
    }

    /// The users of a set that act in every step (sections, couplings, contacts, ties, bonds,
    /// point masses and springs): all but boundary conditions, loads and steps, which act only in
    /// the steps that list them ([`Model::step_inputs`]).
    fn set_model_users(&self, set: &str) -> Vec<String> {
        let mut users = Vec::new();
        users.extend(self.sections.iter().filter(|(_, s)| s.set == set).map(|(n, _)| format!("section `{n}`")));
        users.extend(self.couplings.iter().filter(|(_, c)| c.set == set).map(|(n, _)| format!("coupling `{n}`")));
        users.extend(self.contact_users(set));
        users.extend(self.tie_users(set));
        users.extend(self.bond_users(set));
        users.extend(self.cyclic_symmetries.iter().filter(|(_, c)| c.low == set || c.high == set).map(|(n, _)| format!("cyclic symmetry `{n}`")));
        users.extend(self.discrete_users(|t| t.set() == Some(set)));
        users
    }

    /// The sets solving `step` reads: those a definition acting in every step refers to, or one
    /// of the step's own boundary conditions and loads, or its procedure; and every set a union
    /// among them includes (read wherever the union is). One pass over the sets.
    pub(crate) fn step_sets(&self, step: &crate::Step) -> std::collections::BTreeSet<&str> {
        let mut used: std::collections::BTreeSet<&str> =
            self.sets.keys().filter(|n| self.step_uses_set_directly(step, n)).map(String::as_str).collect();
        let included: Vec<&str> = used.iter().filter_map(|n| self.sets.get(*n)).flat_map(|s| s.sets.iter().map(String::as_str)).collect();
        used.extend(included);
        used
    }

    /// Whether `step` reads set `set` by name, not through a union ([`Model::step_sets`]).
    fn step_uses_set_directly(&self, step: &crate::Step, set: &str) -> bool {
        !self.set_model_users(set).is_empty()
            || step.boundary_conditions.iter().any(|n| self.boundary_conditions.get(n).is_some_and(|b| b.target().set() == Some(set)))
            || step.loads.iter().any(|n| self.loads.get(n).is_some_and(|l| l.set() == Some(set)))
            || step.procedure.sets().any(|x| x == set)
    }

    /// Resolve one set against the current mesh. The error names every member that is not on
    /// the mesh.
    pub fn resolve_set(&self, name: &str) -> Result<ResolvedSet> {
        let set = self.sets.get(name).ok_or_else(|| Error::NotFound(format!("set `{name}`")))?;
        let (resolved, missing) = self.resolve_definition(set);
        if missing.is_empty() { Ok(resolved) } else { Err(Error::NotFound(format!("set `{name}`: {}", missing.join("; ")))) }
    }

    /// Resolve one set against the current mesh, leaving out the members that are not on it
    /// (for display: a set with a missing member still shows what it has). `None` when there is
    /// no set called `name`.
    pub fn resolve_set_partial(&self, name: &str) -> Option<ResolvedSet> {
        self.sets.get(name).map(|set| self.resolve_definition(set).0)
    }

    /// Resolve a set definition that need not be in the model (one a form is about to make),
    /// leaving out the members that are not on the mesh.
    pub fn resolve_members(&self, set: &Set) -> ResolvedSet {
        self.resolve_definition(set).0
    }

    /// Resolve a definition (one of the model's sets), and list the members that are not on the
    /// mesh and why a shell side could not be decided.
    pub fn resolve_definition(&self, set: &Set) -> (ResolvedSet, Vec<String>) {
        let (resolved, mut missing, refusal) = self.resolve_as(None, set);
        missing.extend(refusal);
        (resolved, missing)
    }

    /// Resolve a definition not in the model yet (a form's preview), as it would once it is set
    /// `name`: a section on that set takes the draft's elements, not the stored ones. Members that
    /// are not on the mesh are left out; the error says why the shell side cannot be decided.
    pub fn resolve_draft(&self, name: Option<&str>, set: &Set) -> std::result::Result<ResolvedSet, String> {
        let (resolved, _, refusal) = self.resolve_as(name, set);
        refusal.map_or(Ok(resolved), Err)
    }

    /// Resolve `set`, standing in for the stored set `name` if one is given: what it holds, the
    /// members that are not on the mesh (summarised), and why its shell side cannot be decided.
    fn resolve_as(&self, name: Option<&str>, set: &Set) -> (ResolvedSet, Vec<String>, Option<String>) {
        let (mut resolved, mut missing) = self.resolve_own(set);
        let mut refusal = None;
        let sided = set.side.is_some() || set.sets.iter().any(|n| self.set_or(name, set, n).is_some_and(|s| s.side.is_some()));
        let planar = if sided { self.planar_elements(name, set) } else { BTreeSet::new() };
        // A union: add each included set's own members (one level, checked when the set was made).
        for n in &set.sets {
            let Some(included) = self.set_or(name, set, n) else {
                missing.note(|| format!("set `{n}` does not exist"));
                continue;
            };
            let (r, m) = self.resolve_own(included);
            missing.include(n, m);
            if set.side.is_none()
                && let Some(side) = &included.side
            {
                match self.side_faces(&r.elements, side, &planar) {
                    Ok(on_side) => resolved.faces.extend(on_side),
                    Err(m) => refusal = refusal.or(Some(format!("set `{n}`: {m}"))),
                }
            }
            resolved.nodes.extend(r.nodes);
            resolved.elements.extend(r.elements);
            resolved.faces.extend(r.faces);
            resolved.edges.extend(r.edges);
        }
        for v in [&mut resolved.nodes, &mut resolved.elements] {
            v.sort_unstable();
            v.dedup();
        }
        // The set's side, once it has every element it is for. Its faces add no nodes: they are
        // their elements'.
        if let Some(side) = &set.side {
            match self.side_faces(&resolved.elements, side, &planar) {
                Ok(on_side) => resolved.faces.extend(on_side),
                Err(m) => refusal = Some(m),
            }
        }
        resolved.faces.sort_unstable();
        resolved.faces.dedup();
        resolved.edges.sort_unstable();
        resolved.edges.dedup();
        // Summarised once over the whole union, so the count matches resolving the members directly.
        (resolved, missing.into_messages(), refusal)
    }

    /// The stored set `n`, or `draft` when it stands in for that one ([`Model::resolve_as`]).
    fn set_or<'a>(&'a self, name: Option<&str>, draft: &'a Set, n: &str) -> Option<&'a Set> {
        if name == Some(n) { Some(draft) } else { self.sets.get(n) }
    }

    /// The elements of plane stress, plane strain and axisymmetric sections. They are 2D too, but
    /// their surface loads act on their edges: only the other 2D elements are shells. Read from the
    /// sections' sets and the sets those include by their members alone, never their sides, which
    /// ask for these elements.
    fn planar_elements(&self, name: Option<&str>, draft: &Set) -> BTreeSet<u32> {
        let mut planar = BTreeSet::new();
        for section in self.sections.values().filter(|s| s.kind.is_continuum_2d()) {
            let Some(set) = self.set_or(name, draft, &section.set) else { continue };
            planar.extend(self.resolve_own(set).0.elements);
            for included in set.sets.iter().filter_map(|n| self.set_or(name, draft, n)) {
                planar.extend(self.resolve_own(included).0.elements);
            }
        }
        planar
    }

    /// The faces on `side` of the shells among `elements`, or why the side cannot be decided.
    fn side_faces(&self, elements: &[u32], side: &ShellSide, planar: &BTreeSet<u32>) -> std::result::Result<Vec<ElementFace>, String> {
        let shells: Vec<u32> =
            elements.iter().copied().filter(|l| !planar.contains(l) && self.elements.get(l).is_some_and(|e| e.kind.dimension() == 2)).collect();
        self.shell_side_faces(&shells, side)
    }

    /// Resolve a definition's own members: not the sets it includes, nor the faces its side adds
    /// ([`Model::resolve_as`]). The missing members are counted in full and named up to
    /// [`Missing::NAMED`].
    fn resolve_own(&self, set: &Set) -> (ResolvedSet, Missing) {
        let c = &self.classification;
        let mut nodes = Vec::new();
        let mut elements = Vec::new();
        let mut faces = Vec::new();
        let mut edges = Vec::new();
        let mut missing = Missing::default();

        // Geometry: mark the selected tags by role, then make one pass over the tagged elements.
        let n = c.entities().len();
        let (mut regions, mut face_tags, mut edge_tags, mut vertex_tags) = (vec![false; n], vec![false; n], vec![false; n], vec![false; n]);
        let mark = |marks: &mut Vec<bool>, tag: u32| {
            if let Some(m) = marks.get_mut(tag as usize) {
                *m = true;
            }
        };
        let not_on_mesh = |r: &GeometryRef| {
            if c.is_empty() { format!("{r} is not on the mesh (the mesh carries no geometry tags)") } else { format!("{r} is not on the mesh") }
        };
        for r in &set.geometry {
            if r.entity == Entity::Body {
                let Some(dim) = c.body_dimension(&r.body) else {
                    missing.note(|| not_on_mesh(r));
                    continue;
                };
                // A body resolves to elements of its own dimension (3D solids on the body,
                // 2D/sheet bodies on their faces, 1D/wire bodies on their edges) and, for
                // solids, the tagged faces of the body's skin.
                for (i, e) in c.entities().iter().enumerate() {
                    if e.body != r.body {
                        continue;
                    }
                    let Ok(t) = u32::try_from(i) else { continue };
                    if e.entity.dimension() == dim {
                        mark(&mut regions, t);
                    }
                    if e.entity.dimension() == 2 {
                        mark(&mut face_tags, t);
                    }
                }
                continue;
            }
            let tags = c.tags_selected_by(r);
            if tags.is_empty() {
                missing.note(|| not_on_mesh(r));
                continue;
            }
            for t in tags {
                match &r.entity {
                    Entity::Vertex(_) => mark(&mut vertex_tags, t),
                    Entity::Edge(_) => {
                        mark(&mut regions, t);
                        mark(&mut edge_tags, t);
                    }
                    Entity::Face(_) => {
                        mark(&mut regions, t);
                        mark(&mut face_tags, t);
                    }
                    Entity::Body => mark(&mut regions, t),
                }
            }
        }
        let on = |marks: &[bool], tag: u32| marks.get(tag as usize).copied().unwrap_or(false);
        if !set.geometry.is_empty() {
            for (&label, tags) in c.elements() {
                let Some(element) = self.elements.get(&label) else { continue };
                if tags.region.is_some_and(|t| on(&regions, t)) {
                    elements.push(label);
                    nodes.extend_from_slice(&element.nodes);
                }
                for (&face, &t) in &tags.faces {
                    if on(&face_tags, t) {
                        faces.push(ElementFace { element: label, face });
                    }
                }
                for (&edge, &t) in &tags.edges {
                    if on(&edge_tags, t) {
                        edges.push(ElementEdge { element: label, edge });
                    }
                }
            }
            nodes.extend(c.nodes().iter().filter(|(_, t)| on(&vertex_tags, **t)).map(|(n, _)| n));
        }

        // Explicit labels.
        for &n in &set.nodes {
            if self.nodes.contains_key(&n) {
                nodes.push(n);
            } else {
                missing.note(|| format!("node {n} is not in the mesh"));
            }
        }
        for &l in &set.elements {
            match self.elements.get(&l) {
                Some(e) => {
                    elements.push(l);
                    nodes.extend_from_slice(&e.nodes);
                }
                None => missing.note(|| format!("element {l} is not in the mesh")),
            }
        }
        for &f in &set.faces {
            match self.elements.get(&f.element) {
                Some(e) if usize::from(f.face) <= e.kind.faces().len() => faces.push(f),
                Some(e) => missing.note(|| format!("element {} ({}) has no face {}", f.element, e.kind.name(), f.face)),
                None => missing.note(|| format!("element {} is not in the mesh", f.element)),
            }
        }
        for &g in &set.edges {
            match self.elements.get(&g.element) {
                Some(e) if usize::from(g.edge) <= e.kind.edges().len() => edges.push(g),
                Some(e) => missing.note(|| format!("element {} ({}) has no edge {}", g.element, e.kind.name(), g.edge)),
                None => missing.note(|| format!("element {} is not in the mesh", g.element)),
            }
        }
        elements.sort_unstable();
        elements.dedup();
        faces.sort_unstable();
        faces.dedup();
        edges.sort_unstable();
        edges.dedup();
        for f in &faces {
            if let Some(e) = self.elements.get(&f.element) {
                let local = usize::from(f.face).checked_sub(1).and_then(|i| e.kind.faces().get(i)).copied().unwrap_or_default();
                nodes.extend(local.iter().filter_map(|&i| e.nodes.get(i)));
            }
        }
        for g in &edges {
            nodes.extend(self.edge_nodes(*g).unwrap_or_default());
        }
        nodes.sort_unstable();
        nodes.dedup();
        (ResolvedSet { nodes, elements, faces, edges }, missing)
    }

    /// The node labels of an element edge, in the edge's order ([`crate::ElementKind::edges`]:
    /// its ends, then the mid-side node of a quadratic element).
    pub fn edge_nodes(&self, edge: ElementEdge) -> Option<Vec<u32>> {
        let e = self.elements.get(&edge.element)?;
        let local = e.kind.edges().get(usize::from(edge.edge).checked_sub(1)?)?;
        local.iter().map(|&i| e.nodes.get(i).copied()).collect()
    }

    /// The node labels of an element face, in the face's order ([`crate::ElementKind::faces`]).
    pub fn face_nodes(&self, face: ElementFace) -> Option<Vec<u32>> {
        let e = self.elements.get(&face.element)?;
        let local = e.kind.faces().get(usize::from(face.face).checked_sub(1)?)?;
        local.iter().map(|&i| e.nodes.get(i).copied()).collect()
    }
}

/// The members of a set that are not on the mesh: the first few named, all of them counted. A set
/// can miss a great many (a mesh replaced under its labels), so the rest are never written out.
#[derive(Default)]
struct Missing {
    named: Vec<String>,
    count: usize,
}

impl Missing {
    /// How many are named; the others are counted.
    const NAMED: usize = 20;

    /// Count one more, named by `message` while there is room.
    fn note(&mut self, message: impl FnOnce() -> String) {
        if self.named.len() < Self::NAMED {
            self.named.push(message());
        }
        self.count += 1;
    }

    /// Add what an included set called `name` misses.
    fn include(&mut self, name: &str, other: Missing) {
        let room = Self::NAMED.saturating_sub(self.named.len());
        self.named.extend(other.named.into_iter().take(room).map(|m| format!("set `{name}`: {m}")));
        self.count += other.count;
    }

    /// The named ones, then how many more.
    fn into_messages(self) -> Vec<String> {
        let mut messages = self.named;
        let more = self.count.saturating_sub(messages.len());
        if more > 0 {
            messages.push(format!("and {more} more"));
        }
        messages
    }
}
