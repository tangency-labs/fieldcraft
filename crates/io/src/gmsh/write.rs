//! ASCII MSH 4.1 export of a volume mesh, from the Gmsh Reference Manual, sections 10.1 and 10.2:
//! <https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format>. No Gmsh implementation is used.
//! `docs/formats/msh.md` describes the file for its reader.
//!
//! Node and element labels are the file's tags, gaps included. An MSH element belongs to one
//! entity and an entity to any number of physical groups, so the elements are split into one
//! entity per combination of the chosen sets: overlapping sets stay whole. A boundary face is a
//! surface element of its own, which needs a tag the model does not have: these follow the
//! largest element label, and [`Summary::boundary`] maps each back to its element face.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::Path;

use fieldcraft_model::units::{Quantity, Unit};
use fieldcraft_model::{ElementFace, ElementKind, MAX_COORD, MAX_DEFINITIONS, MAX_ELEMENTS, MAX_LABEL, Model};

use crate::{Error, Result, invalid, model_error};

/// The caps of the VOL export, for the same memory reason: the tables here grow with the mesh.
const MAX_CELLS: usize = 2_000_000;
const MAX_POINTS: usize = 2_000_000;
/// Bytes one physical tag takes on an entity line (ten digits and a space).
const TAG_BYTES: usize = 11;
/// Bytes an entity line takes besides its tags: the bounds and the counts.
const ENTITY_LINE_BYTES: usize = 256;

/// What the reader takes at most, so that every file written here can be read again.
pub(super) struct Caps {
    /// Physical groups of both dimensions.
    pub groups: usize,
    /// Physical tags of the entities, and elements and element faces in the groups.
    pub members: usize,
    pub bytes: u64,
}

const READER: Caps = Caps { groups: MAX_DEFINITIONS, members: MAX_ELEMENTS, bytes: super::MAX_BYTES };

/// A physical group of the file. A tag is only unique within its dimension.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct Group {
    pub dimension: u8,
    pub tag: u32,
    pub name: String,
    /// The group's volume or surface elements in the file.
    pub elements: usize,
}

/// A surface element the export made, and the element faces it stands for: one on the outside
/// of the mesh, two on an interior face. Its nodes are ordered as the first of them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Boundary {
    pub tag: u32,
    pub sides: Vec<ElementFace>,
}

#[derive(Debug)]
pub struct Summary {
    pub nodes: usize,
    pub elements: usize,
    pub groups: Vec<Group>,
    pub boundary: Vec<Boundary>,
}

/// Write `model`'s linear volume mesh with coordinates in `unit`. `volumes` are element sets and
/// `surfaces` face sets; each becomes a physical group of dimension 3 or 2, numbered from 1 in
/// the order given. Everything is checked before `path` is touched.
pub fn write(path: &Path, model: &Model, volumes: &[String], surfaces: &[String], unit: &Unit) -> Result<Summary> {
    write_within(path, model, volumes, surfaces, unit, &READER)
}

pub(super) fn write_within(path: &Path, model: &Model, volumes: &[String], surfaces: &[String], unit: &Unit, caps: &Caps) -> Result<Summary> {
    let mesh = Mesh::new(model, volumes, surfaces, unit, caps)?;
    #[cfg(not(target_arch = "wasm32"))]
    crate::fs::write_output_stream(path, |out| mesh.serialize(out, caps.bytes))?;
    #[cfg(target_arch = "wasm32")]
    {
        let mut bytes = Vec::new();
        mesh.serialize(&mut bytes, caps.bytes)?;
        crate::fs::write_output(path, &bytes)?;
    }
    Ok(mesh.summary)
}

/// MSH element type numbers. These kinds have the model's own node order.
fn volume_code(kind: ElementKind) -> Option<u8> {
    match kind {
        ElementKind::Tet4 => Some(4),
        ElementKind::Hex8 => Some(5),
        ElementKind::Wedge6 => Some(6),
        _ => None,
    }
}

/// A face of an element, whichever way round it is listed. Labels start at 1, so the zero that
/// pads a triangle is no node.
fn face_key(nodes: &[u32]) -> [u32; 4] {
    let mut key = [0; 4];
    for (slot, &node) in key.iter_mut().zip(nodes) {
        *slot = node;
    }
    key.sort_unstable();
    key
}

#[derive(Default)]
struct Face {
    /// Every element face at this place, in element order.
    sides: Vec<ElementFace>,
    /// The surface groups that hold it, with how many of its sides each selects.
    groups: BTreeMap<u32, usize>,
}

/// One elementary entity: the elements that are in the same physical groups, by element type.
#[derive(Default)]
struct Entity {
    blocks: BTreeMap<u8, Vec<(u32, Vec<u32>)>>,
    bounds: Option<([f64; 3], [f64; 3])>,
}

impl Entity {
    fn add(&mut self, code: u8, tag: u32, nodes: Vec<u32>, points: &BTreeMap<u32, [f64; 3]>) -> Result<()> {
        for node in &nodes {
            let p = *points.get(node).ok_or_else(|| Error::Invalid(format!("element {tag} names node {node}, which is not in the mesh")))?;
            let (low, high) = self.bounds.get_or_insert((p, p));
            for ((low, high), x) in low.iter_mut().zip(high.iter_mut()).zip(p) {
                *low = low.min(x);
                *high = high.max(x);
            }
        }
        self.blocks.entry(code).or_default().push((tag, nodes));
        Ok(())
    }
}

/// Entities keyed by the physical tags they carry; their entity tags count up in this order.
type Entities = BTreeMap<Vec<u32>, Entity>;

/// An output that refuses what goes past its room.
struct Bounded<'a> {
    out: &'a mut dyn Write,
    left: u64,
    full: bool,
}

impl Write for Bounded<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.len() as u64 > self.left {
            self.full = true;
            return Err(std::io::Error::other("the file is full"));
        }
        let n = self.out.write(bytes)?;
        self.left -= n as u64;
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.out.flush()
    }
}

struct Mesh<'a> {
    unit: &'a Unit,
    points: BTreeMap<u32, [f64; 3]>,
    volumes: Entities,
    surfaces: Entities,
    summary: Summary,
}

fn groups(dimension: u8, names: &[String]) -> Result<Vec<Group>> {
    let mut groups = Vec::<Group>::new();
    let mut seen = BTreeSet::new();
    for (tag, name) in (1..).zip(names) {
        if !seen.insert(name) {
            return invalid(format!("set `{name}` is listed twice"));
        }
        groups.push(Group { dimension, tag, name: name.clone(), elements: 0 });
    }
    Ok(groups)
}

impl<'a> Mesh<'a> {
    fn new(model: &Model, volume_sets: &[String], surface_sets: &[String], unit: &'a Unit, caps: &Caps) -> Result<Self> {
        if volume_sets.len().saturating_add(surface_sets.len()) > caps.groups {
            return Err(Error::Limit(format!("an MSH file holds up to {} physical groups, volumes and surfaces together", caps.groups)));
        }
        // What the reader counts against its limit: an entity's tags, and each element or element face in a group.
        let mut members = 0usize;
        let mut charge = |n: usize| {
            members = members.saturating_add(n);
            if members > caps.members {
                return Err(Error::Limit(format!("the physical sets hold more than the {} memberships an MSH file can be read with", caps.members)));
            }
            Ok(())
        };
        if model.elements().is_empty() {
            return invalid("the mesh has no elements");
        }
        if model.elements().len() > MAX_CELLS || model.nodes().len() > MAX_POINTS {
            return Err(Error::Limit(format!("MSH export supports up to {MAX_CELLS} elements and {MAX_POINTS} nodes")));
        }
        if !model.ties().is_empty() {
            return invalid("MSH export requires a conforming mesh; the model has mesh ties");
        }
        for (&label, element) in model.elements() {
            if volume_code(element.kind).is_none() {
                return invalid(format!("MSH export supports tet4, wedge6 and hex8, but element {label} is {}", element.kind.name()));
            }
        }
        let mut points = BTreeMap::new();
        for (&label, node) in model.nodes() {
            let mut xyz = node.xyz;
            for x in &mut xyz {
                *x = Quantity::Length.express(*x, unit).map_err(|e| Error::Invalid(format!("node {label}: {e}")))?;
                // The reader checks each coordinate as written, in the file's unit.
                if !(x.abs() <= MAX_COORD) {
                    return invalid(format!("node {label}: coordinate {x:e} {} is past the reader's limit ±{MAX_COORD}", unit.symbol()));
                }
            }
            points.insert(label, xyz);
        }

        let mut volume_groups = groups(3, volume_sets)?;
        let mut memberships = BTreeMap::<u32, Vec<u32>>::new();
        for group in &mut volume_groups {
            let resolved = model.resolve_set(&group.name).map_err(|e| model_error("MSH volume group", e))?;
            if resolved.elements.is_empty() {
                return invalid(format!("set `{}` has no elements, so it cannot be a physical volume", group.name));
            }
            group.elements = resolved.elements.len();
            charge(group.elements)?;
            for element in resolved.elements {
                memberships.entry(element).or_default().push(group.tag);
            }
        }
        let mut volumes = Entities::new();
        for (&label, element) in model.elements() {
            let Some(code) = volume_code(element.kind) else { continue };
            let signature = memberships.remove(&label).unwrap_or_default();
            volumes.entry(signature).or_default().add(code, label, element.nodes.clone(), &points)?;
        }

        let mut surface_groups = groups(2, surface_sets)?;
        let mut faces = selected_faces(model, &surface_groups, &mut charge)?;
        let last = model.elements().keys().next_back().copied().unwrap_or(0);
        if u32::try_from(faces.len()).ok().and_then(|n| last.checked_add(n)).is_none_or(|tag| tag > MAX_LABEL) {
            return Err(Error::Limit(format!(
                "the {} boundary elements are numbered after element {last}, which passes the largest tag {MAX_LABEL}; renumber the mesh first",
                faces.len()
            )));
        }
        // By element face, so the order does not depend on which nodes the face happens to have.
        let mut ordered = Vec::new();
        while let Some((_, face)) = faces.pop_first() {
            ordered.push(face);
        }
        ordered.sort_unstable_by(|a, b| a.sides.cmp(&b.sides));
        let mut surfaces = Entities::new();
        let mut boundary = Vec::new();
        for (tag, face) in (last + 1..).zip(ordered) {
            let nodes =
                face.sides.first().and_then(|&side| model.face_nodes(side)).ok_or_else(|| Error::Invalid("a selected face has no nodes".into()))?;
            for tag in face.groups.keys() {
                // Groups are in the order of their tags.
                if let Ok(at) = surface_groups.binary_search_by_key(tag, |g| g.tag)
                    && let Some(group) = surface_groups.get_mut(at)
                {
                    group.elements += 1;
                }
            }
            let code = if nodes.len() == 3 { 2 } else { 3 };
            surfaces.entry(face.groups.into_keys().collect()).or_default().add(code, tag, nodes, &points)?;
            boundary.push(Boundary { tag, sides: face.sides });
        }
        // Each entity is one line of the file, which the reader refuses past its length limit.
        for entities in [&surfaces, &volumes] {
            if entities.keys().any(|tags| tags.len() * TAG_BYTES + ENTITY_LINE_BYTES > super::MAX_LINE) {
                return invalid("an entity belongs to too many physical sets to fit one MSH entity line");
            }
            for tags in entities.keys() {
                charge(tags.len())?;
            }
        }
        volume_groups.append(&mut surface_groups);
        let summary = Summary { nodes: points.len(), elements: model.elements().len(), groups: volume_groups, boundary };
        Ok(Self { unit, points, volumes, surfaces, summary })
    }

    fn serialize(&self, out: &mut dyn Write, room: u64) -> Result<()> {
        let mut out = Bounded { out, left: room, full: false };
        self.records(&mut out).map_err(|e| {
            if out.full {
                Error::Limit(format!("the MSH file would be larger than the {room} bytes it can be read with"))
            } else {
                Error::Io(format!("writing the MSH file: {e}"))
            }
        })
    }

    fn records(&self, out: &mut dyn Write) -> std::io::Result<()> {
        writeln!(out, "$MeshFormat\n4.1 0 8\n$EndMeshFormat")?;
        writeln!(
            out,
            "$Comments\nWritten by FieldCraft. The format has no length unit; these coordinates are in {}.\n$EndComments",
            self.unit.symbol()
        )?;
        if !self.summary.groups.is_empty() {
            writeln!(out, "$PhysicalNames\n{}", self.summary.groups.len())?;
            for group in &self.summary.groups {
                writeln!(out, "{} {} \"{}\"", group.dimension, group.tag, group.name)?;
            }
            writeln!(out, "$EndPhysicalNames")?;
        }

        writeln!(out, "$Entities\n0 0 {} {}", self.surfaces.len(), self.volumes.len())?;
        for entities in [&self.surfaces, &self.volumes] {
            for (tag, (physical, entity)) in (1..).zip(entities) {
                let (low, high) = entity.bounds.unwrap_or_default();
                write!(out, "{tag}")?;
                for x in low.iter().chain(&high) {
                    write!(out, " {x:e}")?;
                }
                write!(out, " {}", physical.len())?;
                for tag in physical {
                    write!(out, " {tag}")?;
                }
                // The bounding entities are not known, and none are claimed.
                writeln!(out, " 0")?;
            }
        }
        writeln!(out, "$EndEntities")?;

        let ends = |mut keys: std::collections::btree_map::Keys<'_, u32, [f64; 3]>| {
            let first = keys.next().copied().unwrap_or(0);
            (first, keys.next_back().copied().unwrap_or(first))
        };
        let (first, last) = ends(self.points.keys());
        let count = self.points.len();
        writeln!(out, "$Nodes\n1 {count} {first} {last}\n3 1 0 {count}")?;
        for label in self.points.keys() {
            writeln!(out, "{label}")?;
        }
        for [x, y, z] in self.points.values() {
            writeln!(out, "{x:e} {y:e} {z:e}")?;
        }
        writeln!(out, "$EndNodes")?;

        let blocks = || {
            [(2, &self.surfaces), (3, &self.volumes)].into_iter().flat_map(|(dimension, entities)| {
                (1u32..)
                    .zip(entities.values())
                    .flat_map(move |(tag, entity)| entity.blocks.iter().map(move |(code, records)| (dimension, tag, code, records)))
            })
        };
        let tags = || blocks().flat_map(|(_, _, _, records)| records.iter().map(|(tag, _)| *tag));
        let count = self.summary.elements + self.summary.boundary.len();
        writeln!(out, "$Elements\n{} {count} {} {}", blocks().count(), tags().min().unwrap_or(0), tags().max().unwrap_or(0))?;
        for (dimension, entity, code, records) in blocks() {
            writeln!(out, "{dimension} {entity} {code} {}", records.len())?;
            for (tag, nodes) in records {
                write!(out, "{tag}")?;
                for node in nodes {
                    write!(out, " {node}")?;
                }
                writeln!(out)?;
            }
        }
        writeln!(out, "$EndElements")?;

        // The whole map, however long: the command's reply lists only the first of it.
        if !self.summary.boundary.is_empty() {
            writeln!(out, "$Comments\nSurface element tag, then the volume element and its FieldCraft face number for each side.")?;
            for made in &self.summary.boundary {
                write!(out, "{}", made.tag)?;
                for side in &made.sides {
                    write!(out, " {} {}", side.element, side.face)?;
                }
                writeln!(out)?;
            }
            writeln!(out, "$EndComments")?;
        }
        Ok(())
    }
}

/// The faces the groups select, each once, with every element face that lies there. `charge` counts each group's
/// faces before they are kept: all of its memberships, as a group has both sides of an interior face or neither.
fn selected_faces(model: &Model, groups: &[Group], charge: &mut dyn FnMut(usize) -> Result<()>) -> Result<BTreeMap<[u32; 4], Face>> {
    let mut faces = BTreeMap::<[u32; 4], Face>::new();
    for group in groups {
        let resolved = model.resolve_set(&group.name).map_err(|e| model_error("MSH surface group", e))?;
        if resolved.faces.is_empty() {
            return invalid(format!("set `{}` has no element faces, so it cannot be a physical surface", group.name));
        }
        charge(resolved.faces.len())?;
        for side in resolved.faces {
            let nodes = model.face_nodes(side).ok_or_else(|| Error::Invalid(format!("element {} has no face {}", side.element, side.face)))?;
            *faces.entry(face_key(&nodes)).or_default().groups.entry(group.tag).or_default() += 1;
        }
    }
    if faces.is_empty() {
        return Ok(faces);
    }
    for (&element, e) in model.elements() {
        for (face, _) in (1u8..).zip(e.kind.faces()) {
            let side = ElementFace { element, face };
            if let Some(found) = model.face_nodes(side).and_then(|nodes| faces.get_mut(&face_key(&nodes))) {
                found.sides.push(side);
            }
        }
    }
    for face in faces.values() {
        let Some(first) = face.sides.first() else { continue };
        if face.sides.len() > 2 {
            return invalid(format!("face {} of element {} is shared by {} elements", first.face, first.element, face.sides.len()));
        }
        // A surface element has no side, so it would come back as both.
        for (tag, &selected) in &face.groups {
            if selected != face.sides.len()
                && let Some(group) = groups.iter().find(|g| g.tag == *tag)
                && let Some(other) = face.sides.get(1)
            {
                return invalid(format!(
                    "set `{}` holds one side of the interior face between elements {} and {}, which an MSH surface cannot say; add face {} of element {} and face {} of element {} to the set",
                    group.name, first.element, other.element, first.face, first.element, other.face, other.element
                ));
            }
        }
    }
    Ok(faces)
}
