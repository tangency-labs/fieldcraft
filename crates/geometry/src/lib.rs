//! The geometry boundary.
//!
//! Meshing in FieldCraft starts from a triangulated boundary surface. This crate produces it:
//! B-rep bodies come from SolidCraft's kernel (`solidcraft-kernel`, a pinned git dependency;
//! plan/adr/0001-libraries.md) and leave it as a [`SurfaceMesh`] from SolidCraft's tessellator,
//! with each triangle tagged by the B-rep face it lies on (for feature edges and for loads and
//! boundary conditions on faces). No SolidCraft type appears in the public API, so the kernel can
//! be replaced without touching the rest of the workspace. Only this crate may depend on
//! `solidcraft-*` (`cargo xtask layers` enforces it).
//!
//! Geometry enters two ways: shapes built in code (such as [`block`]) and SolidCraft designs
//! opened with [`open_design`], which rebuilds the design's parametric timeline and gives its
//! bodies with persistent face names (a boundary condition on a named face follows that face
//! through an edit of the design).
//!
//! Lengths are millimetres.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

pub mod check;
pub mod curves;
pub mod defeature;
mod design;
mod edge_length;
mod edges;
pub mod exact;
pub mod face_split;
pub mod features;
pub mod formats;
pub mod frames;
pub mod import_notes;
pub mod instances;
pub mod midsurface;
pub mod partition;
pub mod places;
pub mod sample;
#[cfg(feature = "scripts")]
mod script;
mod step_export;
use std::collections::BTreeSet;

pub use step_export::{StepBody, export_named_step};
pub mod stitch;
pub mod virtual_faces;

pub use curves::{Piece, SketchCurve, SketchCurves};
pub use design::{DESIGN_FORMAT, Design, FeatureError, MAX_DESIGN_BYTES, design_file_limit, is_exchange_file, open_design, open_geometry};
pub use edges::{EDGE_TOLERANCE, Edge, Vertex};
pub use features::{BodyFeatures, Curve, FeatureNode, ProfileGeometry, SketchGeometry};
pub use fieldcraft_model::{Midsurface, PartInstance};
pub use frames::{FrameMember, FrameMembers, MemberSection};
pub use import_notes::{ImportNotes, Level as ImportLevel, Note as ImportNote};
pub use partition::{Cut, CutReport};
pub use virtual_faces::Merge;
pub mod tagged_mesh;
pub mod triangles;
#[cfg(feature = "scripts")]
pub use script::{MAX_SCRIPT_BYTES, script_design};
use solidcraft_kernel::{Body, KernelError, guard};

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum Error {
    #[error("invalid input: {0}")]
    Invalid(String),
    #[error("the geometry operation failed: {0}")]
    Failed(String),
    /// A face that is not valid although SolidCraft tessellated it (its edges cross): its
    /// tessellation, and the kernel's measures of its body, are not to be trusted (#1514).
    #[error("{0}")]
    InvalidFace(String),
    /// Valid, but beyond what FieldCraft or SolidCraft builds yet; the message says why.
    #[error("not supported yet: {0}")]
    Unsupported(String),
    /// A design saved by a SolidCraft newer than the one FieldCraft is built with
    /// ([`open_design`]): FieldCraft needs updating, not SolidCraft.
    #[error("this design was saved by a newer SolidCraft (format {format}); this FieldCraft reads up to {reads}. Update FieldCraft to open it")]
    NewerDesign { format: u32, reads: u32 },
    /// From the model layer: a cancelled job ([`fieldcraft_model::progress::check`]).
    #[error(transparent)]
    Model(#[from] fieldcraft_model::Error),
}

pub type Result<T> = std::result::Result<T, Error>;

impl From<KernelError> for Error {
    fn from(e: KernelError) -> Self {
        match e {
            KernelError::Invalid(m) => Error::Invalid(m),
            other => Error::Failed(other.to_string()),
        }
    }
}

/// The mesher's error as the kernel's, variant for variant as SolidCraft maps it (its own
/// conversion is private): too many vertices is a size refusal, a caught panic is internal.
fn tess_error(e: solidcore_tess::TessError) -> KernelError {
    match e {
        solidcore_tess::TessError::Invalid(m) => KernelError::Invalid(m),
        solidcore_tess::TessError::Failed(m) => KernelError::Failed(m),
        solidcore_tess::TessError::Internal(m) => KernelError::Internal(m),
        e @ solidcore_tess::TessError::TooManyVertices { .. } => KernelError::TooLarge(e.to_string()),
    }
}

/// SolidCraft's linear modelling tolerance (mm): points closer than this are the same point.
pub(crate) const LINEAR_TOLERANCE: f64 = solidcraft_geom::LINEAR_TOL;

/// The smallest triangle angle the analysis mesh of the B-rep faces is shaped to (degrees; at
/// most `solidcore_tess::MAX_MESH_MIN_ANGLE`, 30). Ruppert refinement is guaranteed to end for
/// angles up to about 20.7° and in practice reaches 30° on most faces, but not near a sphere's
/// poles or on faces crowded with boundary segments: asked for 30°, the corpus spheres stop
/// short (`Crowded`) at 16–23° and their tet meshes break, where 25° is met everywhere but on
/// sharper corners of the boundary itself (J. Ruppert, J. Algorithms 18(3):548–585, 1995;
/// J. R. Shewchuk, CGTA 22:21–74, 2002).
const TESS_MIN_ANGLE: f64 = 25.0;

/// A solid body.
#[derive(Debug, Clone)]
pub struct Shape {
    pub name: String,
    body: Body,
    /// By face index (the [`SurfaceMesh::tri_face`] tags); empty for shapes built in code. With
    /// merged faces ([`virtual_faces`]) these are the virtual faces, not the B-rep's.
    faces: Vec<Face>,
    /// The virtual face (index into `faces`) of each B-rep face; empty: they are the same.
    face_map: Vec<u32>,
    /// Faces split along a plane ([`face_split`]), applied after the merges, in order.
    cuts: Vec<face_split::Cut>,
    /// The body's colour in its design (sRGB; its own appearance, else its component's or
    /// material's), so it draws as the design shows it; `None` for bodies without one.
    pub color: Option<[u8; 3]>,
}

/// A B-rep face's persistent identity.
#[derive(Debug, Clone, PartialEq)]
pub struct Face {
    /// Stable across rebuilds of the design: named after the feature and sketch curve that made
    /// the face (`F2:side:l4`, `F2:top`, …), not after its position in the body.
    pub name: String,
    /// The name follows the history SolidCraft recorded; `false` when it was worked out from the
    /// geometry, which an upstream edit can fool.
    pub exact: bool,
    /// A merged face's B-rep faces, by persistent name ([`virtual_faces`]); empty for a B-rep face.
    pub members: Vec<String>,
    /// An absorbed face keeps the classification of the face it was absorbed into (#546): the
    /// surface of the face a merge kept ([`Merge::into`]), however its other members lie. `None`
    /// for a B-rep face or a merge that kept no face: the surface its members share decides, and
    /// faces on different ones are free-form.
    pub kept_surface: Option<FaceSurface>,
}

/// The analytic surface a B-rep face lies on, when it is one of the elementary kinds. Directions
/// are unit vectors; lengths are millimetres and angles radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FaceSurface {
    /// The outward unit normal and a point on the plane.
    Plane {
        normal: [f64; 3],
        point: [f64; 3],
    },
    Cylinder {
        origin: [f64; 3],
        axis: [f64; 3],
        radius: f64,
    },
    /// The apex, the axis pointing into the cone and the half-angle.
    Cone {
        apex: [f64; 3],
        axis: [f64; 3],
        half_angle: f64,
    },
    Sphere {
        center: [f64; 3],
        radius: f64,
    },
    /// The centre of the ring, its axis, and the ring (major) and tube (minor) radii.
    Torus {
        center: [f64; 3],
        axis: [f64; 3],
        major: f64,
        minor: f64,
    },
}

/// Mass properties and extent of a [`Shape`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measure {
    pub volume: f64,
    pub area: f64,
    pub centroid: [f64; 3],
    pub bbox_min: [f64; 3],
    pub bbox_max: [f64; 3],
    pub faces: usize,
}

/// Most edge polylines kept from one overlap, for marking it.
pub const MAX_OVERLAP_EDGES: usize = 200;

/// What two solids have in common ([`Shape::overlap`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Overlap {
    /// Volume, area, centroid and box of the common solid.
    pub measure: Measure,
    /// The faces of the first shape and of the other (indices into their [`Shape::faces`]) that
    /// bound the common solid.
    pub faces: Vec<u32>,
    pub other_faces: Vec<u32>,
    /// The common solid's edges as polylines (at most [`MAX_OVERLAP_EDGES`]), or why it could not
    /// be tessellated.
    pub edges: std::result::Result<Vec<Vec<[f64; 3]>>, String>,
}

/// A triangulated boundary surface: the input to volume meshing.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SurfaceMesh {
    pub positions: Vec<[f64; 3]>,
    /// Counter-clockwise seen from outside.
    pub triangles: Vec<[u32; 3]>,
    /// The B-rep face each triangle lies on.
    pub tri_face: Vec<u32>,
    /// Copies of one point closer than this are the same point (0: only identical coordinates).
    /// A [`Shape::tessellate`] result of a B-rep body shares its faces' boundary nodes already
    /// (the analysis mesh is welded); a mesh body's or an imported surface's copies may differ
    /// by up to twice the kernel's linear tolerance, and boundary surface preparation welds at
    /// this distance.
    pub weld_distance: f64,
    /// The B-rep edges as polylines, by edge index (empty for a surface without B-rep edges); a
    /// closed edge repeats its first point at the end.
    pub edges: Vec<Vec<[f64; 3]>>,
    /// Per edge: the B-rep faces it bounds (one or two), by face index.
    pub edge_faces: Vec<Vec<u32>>,
}

fn xyz(v: solidcore_record::Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

/// A box between two corners.
pub fn block(a: [f64; 3], b: [f64; 3]) -> Result<Shape> {
    let v = |p: [f64; 3]| solidcore_record::Vec3 { x: p[0], y: p[1], z: p[2] };
    let body = guard("block", || solidcraft_kernel::box_solid(v(a), v(b)))?;
    Ok(Shape { name: "Block".into(), body, faces: Vec::new(), face_map: Vec::new(), cuts: Vec::new(), color: None })
}

impl Shape {
    /// The persistent identities of the faces, by B-rep face index (empty for shapes built in code).
    pub fn faces(&self) -> &[Face] {
        &self.faces
    }

    /// The index of the face with this persistent name: the [`SurfaceMesh::tri_face`] tag its
    /// triangles carry.
    pub fn face_index(&self, name: &str) -> Option<u32> {
        self.faces.iter().position(|f| f.name == name).and_then(|i| u32::try_from(i).ok())
    }

    /// The area centroid of the face with this persistent name, from a tessellation fine enough
    /// to place it (on a curved face the centroid lies off the surface, inside its curvature).
    pub fn face_centre(&self, name: &str) -> Result<[f64; 3]> {
        let face = self.face_index(name).ok_or_else(|| Error::Invalid(format!("body `{}` has no face `{name}`", self.name)))?;
        let centre = self.face_centres(self.faces.len())?.get(face as usize).copied().flatten();
        centre.ok_or_else(|| Error::Failed(format!("face `{name}` of body `{}` has no area", self.name)))
    }

    /// The area centroids of the `count` faces, as [`Shape::face_centre`] finds one (`None` for a
    /// face without area).
    pub(crate) fn face_centres(&self, count: usize) -> Result<Vec<Option<[f64; 3]>>> {
        let mesh = self.tessellate((self.size()? * edges::EDGE_TOLERANCE).max(1e-4))?;
        let mut sums = vec![([0.0; 3], 0.0); count];
        for (t, &face) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let corner = |i: u32| mesh.positions.get(i as usize).copied();
            let (Some(a), Some(b), Some(c)) = (corner(t[0]), corner(t[1]), corner(t[2])) else { continue };
            let Some((sum, area)) = sums.get_mut(face as usize) else { continue };
            let (u, v) = ([0, 1, 2].map(|k| b[k] - a[k]), [0, 1, 2].map(|k| c[k] - a[k]));
            let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
            let w = 0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            for (k, s) in sum.iter_mut().enumerate() {
                *s += w * (a[k] + b[k] + c[k]) / 3.0;
            }
            *area += w;
        }
        Ok(sums.into_iter().map(|(sum, area): ([f64; 3], f64)| (area > 0.0 && area.is_finite()).then(|| sum.map(|s| s / area))).collect())
    }

    /// The analytic surface each face belongs to, by face index (the [`SurfaceMesh::tri_face`]
    /// tags): the classification the planners and the geometry inspection go by. A merged face
    /// has the surface its B-rep faces share, `None` when they lie on different ones — except an
    /// absorbed face, which keeps the surface of the face it was absorbed into (#546), however
    /// its other members lie. What meshers project nodes onto is [`Shape::projection_surfaces`].
    pub fn face_surfaces(&self) -> Result<Vec<Option<FaceSurface>>> {
        let brep = self.brep_face_surfaces()?;
        let mut out = self.virtual_surfaces(brep)?;
        for (v, face) in self.faces.iter().enumerate() {
            if let Some(s) = face.kept_surface
                && let Some(slot) = out.get_mut(v)
            {
                *slot = Some(s);
            }
        }
        Ok(out)
    }

    /// The surfaces meshers project nodes onto, by face index: like [`Shape::face_surfaces`],
    /// but a face keeps its own geometry — an absorbed face reports `None` (its nodes snap to
    /// its triangles or, with [`Shape::tessellate_pieces`], to the surface of the piece each
    /// triangle lies on), not the surface of the face it was absorbed into: nodes on the
    /// absorbed piece do not lie on that one (PR #771).
    pub fn projection_surfaces(&self) -> Result<Vec<Option<FaceSurface>>> {
        let brep = self.brep_face_surfaces()?;
        self.virtual_surfaces(brep)
    }

    /// The exact surfaces of the faces with no closed-form one ([`Shape::projection_surfaces`]
    /// gives `None`), by face index, for meshers to put nodes on ([`exact`]): the kernel's
    /// closest point on each face that lies on one B-rep face's surface (a face split by a cut
    /// lies on its parent's). A face merged from several, and the faces of a mesh body, have
    /// none: they keep to their tessellation (the tet mesher counts them, `exact_faces_missing`).
    pub fn exact_faces(&self) -> Result<exact::ExactFaces> {
        let closed_form = self.projection_surfaces()?;
        let count = self.faces.len().max(closed_form.len());
        let free_form = |v: usize| closed_form.get(v).is_none_or(Option::is_none);
        Ok(exact::ExactFaces::new(&self.body, &(0..count).map(|v| self.brep_face(v).filter(|_| free_form(v))).collect::<Vec<_>>()))
    }

    /// The exact surfaces of every face that lies on one B-rep face's surface (a face split by a
    /// cut lies on its parent's), by face index, closed-form ones included ([`exact`]): for
    /// meshers that put nodes on the geometry itself rather than on a classified surface. A face
    /// merged from several, and the faces of a mesh body, have none.
    pub fn exact_surfaces(&self) -> exact::ExactFaces {
        exact::ExactFaces::new(&self.body, &(0..self.faces.len()).map(|v| self.brep_face(v)).collect::<Vec<_>>())
    }

    /// [`Shape::face_surfaces`] by B-rep face index (the pieces of [`Shape::tessellate_pieces`]).
    pub fn brep_face_surfaces(&self) -> Result<Vec<Option<FaceSurface>>> {
        guard("face surfaces", || {
            Ok((0..self.body.face_count())
                .map(|f| {
                    solidcraft_kernel::face_surface(&self.body, f).map(|s| match s {
                        solidcraft_kernel::FaceSurface::Plane { normal, point } => {
                            FaceSurface::Plane { normal: xyz(normal.vec()), point: xyz(point) }
                        }
                        solidcraft_kernel::FaceSurface::Cylinder { origin, axis, radius } => {
                            FaceSurface::Cylinder { origin: xyz(origin), axis: xyz(axis.vec()), radius }
                        }
                        solidcraft_kernel::FaceSurface::Cone { apex, axis, half_angle } => {
                            FaceSurface::Cone { apex: xyz(apex), axis: xyz(axis.vec()), half_angle }
                        }
                        solidcraft_kernel::FaceSurface::Sphere { center, radius } => FaceSurface::Sphere { center: xyz(center), radius },
                        solidcraft_kernel::FaceSurface::Torus { center, axis, major, minor } => {
                            FaceSurface::Torus { center: xyz(center), axis: xyz(axis.vec()), major, minor }
                        }
                    })
                })
                .collect())
        })
        .map_err(Error::from)
    }

    /// The point nearest `p` (millimetres) of the body's B-rep edge nearest it, exactly on that
    /// edge's own curve, lines, arcs, ellipses and splines alike (`solidcraft_kernel::picks`:
    /// `comb_edge_near`, then `edge_closest_point`). `None` for a mesh body, a point not finite, or
    /// when the kernel finds no edge it can measure (a periodic face's own seam and a pole are left
    /// out). Also `None` where the nearest edge is inside a face merged from several: the shape has
    /// no such edge ([`Shape::tessellate`] lists none), so a point of it is no answer.
    pub fn closest_edge_point(&self, p: [f64; 3]) -> Result<Option<[f64; 3]>> {
        if self.body.is_mesh() || !p.iter().all(|c| c.is_finite()) {
            return Ok(None);
        }
        let at = solidcore_record::Vec3 { x: p[0], y: p[1], z: p[2] };
        guard("closest edge point", || {
            let Some((_, edge)) = solidcraft_kernel::picks::comb_edge_near(&self.body, at)? else { return Ok(None) };
            if !self.face_map.is_empty() {
                let faces = self.body.topology().edge_faces(edge);
                let merged = |f: usize| self.face_map.get(f).copied();
                if faces.windows(2).any(|w| w[0] != w[1]) && faces.windows(2).all(|w| merged(w[0]) == merged(w[1])) {
                    return Ok(None);
                }
            }
            solidcraft_kernel::picks::edge_closest_point(&self.body, edge, at)
        })
        .map(|q| q.map(xyz).filter(|q| q.iter().all(|c| c.is_finite())))
        .map_err(Error::from)
    }

    /// The one B-rep face that face `face` ([`Shape::tessellate`]'s numbering) is, a face split
    /// along a plane followed back to the face it was cut from; `None` for a mesh body, a face
    /// merged from several B-rep faces, or a face the shape does not have. Two faces with the same
    /// B-rep face are pieces of one face, split along a plane: the curve between them lies on that
    /// face, not on a B-rep edge.
    pub fn brep_face(&self, face: usize) -> Option<usize> {
        if self.body.is_mesh() {
            return None;
        }
        let mut v = u32::try_from(face).ok()?;
        for cut in self.cuts.iter().rev() {
            let (a, b) = cut.faces();
            if v == b {
                v = a;
            }
        }
        if self.face_map.is_empty() {
            return ((v as usize) < self.body.face_count()).then_some(v as usize);
        }
        let mut found = None;
        for (b, &m) in self.face_map.iter().enumerate() {
            if m == v {
                if found.is_some() {
                    return None;
                }
                found = Some(b);
            }
        }
        found
    }

    /// A characteristic size: the diagonal of the bounding box of the body's B-rep vertices
    /// (cached by the kernel; curved faces may bulge past it). For default tolerances and sizes.
    pub fn size(&self) -> Result<f64> {
        Ok(guard("size", || Ok(self.body.size()))?)
    }

    /// The boundary shells of the body: one for a solid in one piece without voids.
    pub fn shells(&self) -> Result<usize> {
        Ok(guard("shells", || Ok(self.body.shell_count()))?)
    }

    /// The solid `self` and `other` have in common (a kernel boolean intersection): `None` when
    /// they are apart or only touch (a shared face or edge encloses no volume).
    pub fn overlap(&self, other: &Shape) -> Result<Option<Overlap>> {
        let common = guard("overlap", || solidcraft_kernel::boolean(&self.body, &other.body, solidcraft_kernel::BoolOp::Intersect))?;
        let Some(body) = common else { return Ok(None) };
        let m = guard("measure overlap", || solidcraft_kernel::measure(&body))?;
        let measure = Measure {
            volume: m.volume,
            area: m.area,
            centroid: xyz(m.centroid),
            bbox_min: xyz(m.bbox.min),
            bbox_max: xyz(m.bbox.max),
            faces: m.faces,
        };
        // The faces of each operand the overlap's boundary came from (the boolean's history), as
        // this shape's faces: merged faces as one, a split face as the pieces the overlap reaches.
        let (mut mine, mut theirs) = (BTreeSet::new(), BTreeSet::new());
        if let Some(h) = body.history() {
            for origin in h.faces.iter().flat_map(|f| &f.origins) {
                if let solidcraft_kernel::history::FaceOrigin::Face { operand, face } = *origin {
                    let (shape, into) = match operand {
                        0 => (self, &mut mine),
                        1 => (other, &mut theirs),
                        _ => continue,
                    };
                    into.extend(shape.faces_of_brep(face, &measure));
                }
            }
        }
        let shape = Shape { name: String::new(), body, faces: Vec::new(), face_map: Vec::new(), cuts: Vec::new(), color: None };
        let edges = shape
            .size()
            .and_then(|diagonal| shape.tessellate((diagonal * EDGE_TOLERANCE).max(1e-4)))
            .map(|mesh| shape.edges_of(&mesh).into_iter().map(|e| e.points).filter(|p| p.len() >= 2).take(MAX_OVERLAP_EDGES).collect());
        Ok(Some(Overlap {
            measure,
            faces: mine.into_iter().collect(),
            other_faces: theirs.into_iter().collect(),
            edges: edges.map_err(|e| e.to_string()),
        }))
    }

    /// The faces of this shape (indices into [`Shape::faces`]) that B-rep face `face` became: its
    /// merged face, or the pieces of a split face that `near`'s box reaches.
    fn faces_of_brep(&self, face: usize, near: &Measure) -> Vec<u32> {
        let merged = if self.face_map.is_empty() { u32::try_from(face).ok() } else { self.face_map.get(face).copied() };
        let Some(v) = merged else { return Vec::new() };
        face_split::pieces(&self.cuts, v, near.bbox_min, near.bbox_max)
    }

    pub fn measure(&self) -> Result<Measure> {
        let m = guard("measure", || solidcraft_kernel::measure(&self.body))?;
        Ok(Measure {
            volume: m.volume,
            area: m.area,
            centroid: xyz(m.centroid),
            bbox_min: xyz(m.bbox.min),
            bbox_max: xyz(m.bbox.max),
            faces: if self.face_map.is_empty() && self.cuts.is_empty() { m.faces } else { self.faces.len() },
        })
    }

    /// Triangulate the boundary within `tolerance` (chordal deviation, mm). Triangles are tagged
    /// by face index ([`Shape::faces`]): merged faces are one face, without the edges between
    /// their B-rep faces.
    pub fn tessellate(&self, tolerance: f64) -> Result<SurfaceMesh> {
        Ok(self.virtual_mesh(self.tessellate_brep(tolerance)?))
    }

    /// [`Shape::tessellate`], and per triangle the B-rep face it lies on: its piece of a merged
    /// face, whose surface is in [`Shape::brep_face_surfaces`] (the same as its tag when no face
    /// is merged).
    pub fn tessellate_pieces(&self, tolerance: f64) -> Result<(SurfaceMesh, Vec<u32>)> {
        let brep = self.tessellate_brep(tolerance)?;
        let pieces = brep.tri_face.clone();
        Ok((self.virtual_mesh(brep), pieces))
    }

    /// The B-rep's own tessellation, tagged by B-rep face.
    fn tessellate_brep(&self, tolerance: f64) -> Result<SurfaceMesh> {
        if !(tolerance > 0.0 && tolerance.is_finite()) {
            // Its value is in the geometry's millimetres, which the caller may not show: not named.
            return Err(Error::Invalid("the tessellation tolerance must be a finite, positive length".into()));
        }
        if self.body.is_mesh() {
            return self.tessellate_mesh_body(tolerance);
        }
        self.analysis_mesh(tolerance)
    }

    /// The analysis mesh of the B-rep's faces (`solidcore_tess::mesh`): each face meshed by
    /// constrained Delaunay in its own parameters to the chordal `tolerance`, shaped to
    /// [`TESS_MIN_ANGLE`], every edge sampled once so the faces share their boundary nodes. No
    /// size is asked: the volume mesher grades its own; the surface gives the shape.
    fn analysis_mesh(&self, tolerance: f64) -> Result<SurfaceMesh> {
        let record = self.body.record();
        let spec = solidcore_tess::MeshSpec { chord: tolerance, size: None, min_angle: TESS_MIN_ANGLE };
        let size = self.body.size();
        let (plan, stats) = guard("tessellate", || solidcore_tess::mesh(record, &spec, size, None).map_err(tess_error))?;
        let name = |face: usize| {
            let v = if self.face_map.is_empty() { Some(face) } else { self.face_map.get(face).map(|&v| v as usize) };
            v.and_then(|v| self.faces.get(v)).map_or_else(|| format!("#{face}"), |f| format!("`{}`", f.name))
        };
        // `sag::refine` refines interior triangles to `f.tol` against surface-projected corners,
        // while `solidcore_tess` (#18432) still emits an uncapped `OverTolerance` (`caps` empty)
        // when `sag::worst` measures a triangle touching a held boundary vertex above `f.tol`.
        // Accept such an uncapped residual only when every sample was measured and `f.sag` stays
        // within `uncapped_sag_limit(f.tol)`; reject capped, unmeasured, or larger residuals.
        for f in &stats.over_tolerance {
            if !f.within && f.caps.is_empty() && !exceeds_tolerance(f) {
                log::warn!(
                    "tessellation of body `{}` face {} has uncapped boundary residual (sag {:.6} vs tol {:.6})",
                    self.name,
                    name(f.face),
                    f.sag,
                    f.tol,
                );
            }
        }
        let off: Vec<_> = stats.over_tolerance.iter().filter(|f| exceeds_tolerance(f)).collect();
        if let Some(f) = off.first() {
            return Err(Error::Failed(format!(
                "SolidCraft could not mesh {} of the faces of body `{}` within the tessellation tolerance (face {} first)",
                off.len(),
                self.name,
                name(f.face),
            )));
        }
        let (m, refused) = guard("tessellate", || plan.welded().map_err(tess_error))?;
        if let Some(f) = refused.first() {
            return Err(Error::Failed(format!(
                "SolidCraft could not triangulate {} of the faces of body `{}` (face {} first: {})",
                refused.len(),
                self.name,
                name(f.face),
                f.reason
            )));
        }
        let positions: Vec<[f64; 3]> = m.positions.into_iter().map(xyz).collect();
        if let Some(face) = crossed_face(&positions, &m.triangles, &m.tri_face, &m.edges) {
            // (No point named: its value is in the geometry's millimetres, which the caller may not
            // show.)
            return Err(Error::InvalidFace(format!(
                "SolidCraft tessellated face {} of body `{}`, but two of its edges cross: the face is not valid, and its area, centroid and mesh would be wrong",
                name(face as usize),
                self.name,
            )));
        }
        // A closed edge (its start vertex its end) repeats its first point at the end, as the
        // polylines of `SurfaceMesh::edges` do.
        let mut edges = Vec::with_capacity(m.edges.len());
        for (e, ids) in m.edges.iter().enumerate() {
            let mut line = ids
                .iter()
                .map(|&v| positions.get(v as usize).copied().ok_or_else(|| Error::Failed("an edge node outside the mesh".into())))
                .collect::<Result<Vec<[f64; 3]>>>()?;
            let closed = record.edges.get(e).is_some_and(|x| x.vertices[0] == x.vertices[1]);
            if closed && ids.len() > 1 && ids.first() != ids.last() {
                line.extend(line.first().copied());
            }
            edges.push(line);
        }
        // The faces each edge separates, once each, in the order of the edge's uses.
        let edge_faces = plan.edge_faces.clone();
        Ok(SurfaceMesh { positions, triangles: m.triangles, tri_face: m.tri_face, weld_distance: 2.0 * LINEAR_TOLERANCE, edges, edge_faces })
    }

    /// The body as SolidCraft draws it: each face triangulated in its own (u, v) at the display
    /// tolerance (`solidcore_tess::plan` at `MeshTolerance::display_of` the body's size: a
    /// thousandth of it, with a limit on the turn between facets), with the surface's normal at
    /// every vertex so curved faces shade smoothly. Vertices are shared within a face, not across
    /// faces, so a crease keeps the normals of both sides. Faces are numbered as
    /// [`Shape::tessellate`] numbers them (merged faces as one). For drawing only: the meshers
    /// take [`Shape::tessellate`]. A mesh body, or one with faces split along a plane, gives its
    /// [`Shape::tessellate`] mesh at the same tolerance and no normals (drawn flat).
    pub fn display_mesh(&self) -> Result<(SurfaceMesh, Vec<[f64; 3]>)> {
        let size = self.body.size();
        let tolerance = solidcore_tess::MeshTolerance::display_of(size);
        if self.body.is_mesh() || !self.cuts.is_empty() {
            return Ok((self.tessellate(tolerance.chord)?, Vec::new()));
        }
        let record = self.body.record();
        let (plan, _) = guard("tessellate", || solidcore_tess::plan(record, &tolerance, size).map_err(tess_error))?;
        // A face the planner or the evaluator refuses is left out of the picture: the rest of the
        // body is still drawn, as SolidCraft draws it.
        let (m, _) = plan.evaluate();
        let positions: Vec<[f64; 3]> = m.positions.into_iter().map(xyz).collect();
        let normals: Vec<[f64; 3]> = m.normals.into_iter().map(xyz).collect();
        let edges = m.edges.into_iter().map(|e| e.into_iter().map(xyz).collect()).collect();
        let mesh = SurfaceMesh {
            positions,
            triangles: m.triangles,
            tri_face: m.tri_face,
            weld_distance: 2.0 * LINEAR_TOLERANCE,
            edges,
            edge_faces: m.edge_faces,
        };
        let normals = if normals.len() == mesh.positions.len() { normals } else { Vec::new() };
        Ok((self.virtual_mesh(mesh), normals))
    }

    /// A mesh body's own triangles.
    fn tessellate_mesh_body(&self, tolerance: f64) -> Result<SurfaceMesh> {
        let m = guard("tessellate", || self.body.mesh(&solidcraft_kernel::MeshTolerance::chord(tolerance)))?;
        Ok(SurfaceMesh {
            positions: m.positions.into_iter().map(xyz).collect(),
            triangles: m.triangles,
            tri_face: m.tri_face,
            weld_distance: 2.0 * LINEAR_TOLERANCE,
            edges: m.edges.into_iter().map(|e| e.into_iter().map(xyz).collect()).collect(),
            edge_faces: m.edge_faces,
        })
    }

    /// Whether the body is a triangle mesh rather than a B-rep (an imported surface).
    pub fn is_mesh(&self) -> bool {
        self.body.is_mesh()
    }

    /// Whether some face is made of several B-rep faces ([`virtual_faces`]).
    pub fn has_merged_faces(&self) -> bool {
        !self.face_map.is_empty()
    }
}

/// Maximum ratio between `solidcore_tess`'s `sag::worst` tangent-plane normal projection and
/// `edges::bisect_at`'s quarter-point chord check (`t = 0.25, 0.5, 0.75`) on a locally
/// quadratic curve segment: for a parameter-midpoint shift of up to half a quarter-step
/// (`α = 1/4`), `bisect_at` measures `s_max * (1 - α²)` while `sag::worst` measures
/// `s_max * (1 + α²)`, giving `(1 + 1/16) / (1 - 1/16) = 17/15`.
const BOUNDARY_SAG_RATIO: f64 = 17.0 / 15.0;

/// Upper bound on an uncapped boundary residual (`OverTolerance` with `caps` empty and
/// `unmeasured == 0`): the quarter-point/tangent-plane ratio on `tol` plus the held
/// boundary-vertex tolerance (`2.0 * LINEAR_TOLERANCE`, matching `SurfaceMesh::weld_distance`).
fn uncapped_sag_limit(tol: f64) -> f64 {
    tol * BOUNDARY_SAG_RATIO + 2.0 * LINEAR_TOLERANCE
}

/// The length of `v`.
fn norm3(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Every vertex at which a face's triangles meet through more than two of their boundary edges,
/// as (face, vertex), by face then vertex: the face's region pinches there, so its outline
/// crosses or touches itself. Its boundary edges are the edges only one of its own triangles
/// uses; a face whose outline is a set of simple loops has two at every boundary vertex (#1514).
fn pinched_faces(triangles: &[[u32; 3]], tri_face: &[u32]) -> Vec<(u32, u32)> {
    use std::collections::BTreeMap;
    // (face, low, high) -> uses by the face's triangles.
    let mut uses: BTreeMap<(u32, u32, u32), u32> = BTreeMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        let f = tri_face.get(t).copied().unwrap_or(u32::MAX);
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            *uses.entry((f, a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let mut ends: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    for ((f, a, b), _) in uses.into_iter().filter(|(_, n)| *n == 1) {
        for v in [a, b] {
            *ends.entry((f, v)).or_default() += 1;
        }
    }
    ends.into_iter().filter(|(_, n)| *n > 2).map(|(k, _)| k).collect()
}

/// The first face whose outline crosses itself: its triangles pinch at a vertex
/// ([`pinched_faces`], every pinched vertex judged) where its edges pass through twice, and two
/// of those passes cross there, their four directions around the vertex alternating between them
/// (seen along the normal of the face's triangles at the vertex). A pass is an occurrence of the
/// vertex inside an edge's polyline (`edges`, by vertex index; a closed edge's first and last
/// node are one), so two edges crossing and one edge crossing itself (a figure eight) are judged
/// alike. Where the outline only touches itself (a hole tangent to a cut), each pass's two
/// directions lie side by side and the face is kept; a pinch at a B-rep vertex, where edges end
/// rather than pass, is not judged (#1514).
fn crossed_face(positions: &[[f64; 3]], triangles: &[[u32; 3]], tri_face: &[u32], edges: &[Vec<u32>]) -> Option<u32> {
    let p = |v: u32| positions.get(v as usize).copied().unwrap_or([0.0; 3]);
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    for (face, v) in pinched_faces(triangles, tri_face) {
        // Every pass of an edge through v: the nodes before and after it.
        let mut passes: Vec<[u32; 2]> = Vec::new();
        for ids in edges {
            let closed = ids.len() > 2 && ids.first() == ids.last();
            for (k, _) in ids.iter().enumerate().filter(|(_, x)| **x == v) {
                let pass = match k {
                    0 if closed => ids.len().checked_sub(2).and_then(|l| ids.get(l)).zip(ids.get(1)),
                    0 => None,
                    k if k + 1 < ids.len() => ids.get(k - 1).zip(ids.get(k + 1)),
                    // A closed edge's last node is its first, taken above.
                    _ => None,
                };
                if let Some((&a, &b)) = pass {
                    passes.push([a, b]);
                }
            }
        }
        if passes.len() < 2 {
            continue;
        }
        // The normal at v: the sum of the face's triangle normals there.
        let mut n = [0.0; 3];
        for (t, _) in triangles.iter().zip(tri_face).filter(|(t, f)| **f == face && t.contains(&v)) {
            let c = cross(sub(p(t[1]), p(t[0])), sub(p(t[2]), p(t[0])));
            n = [n[0] + c[0], n[1] + c[1], n[2] + c[2]];
        }
        let Some(x) = passes.iter().flatten().map(|&w| sub(p(w), p(v))).find(|d| dot(*d, *d) > 0.0) else { continue };
        let y = cross(n, x);
        let angle = |w: u32| {
            let d = sub(p(w), p(v));
            dot(d, y).atan2(dot(d, x) * norm3(n))
        };
        // Two passes cross where their directions alternate around v.
        for (i, a) in passes.iter().enumerate() {
            for b in passes.get(i + 1..).unwrap_or_default() {
                let mut around = [(angle(a[0]), 0), (angle(a[1]), 0), (angle(b[0]), 1), (angle(b[1]), 1)];
                around.sort_by(|l, r| l.0.total_cmp(&r.0));
                if around.windows(2).all(|w| w[0].1 != w[1].1) {
                    return Some(face);
                }
            }
        }
    }
    None
}

/// Whether `OverTolerance` failed the chordal tolerance check: any capped face with `!within`,
/// or any uncapped face that is unmeasured, non-finite, or exceeds [`uncapped_sag_limit`].
fn exceeds_tolerance(f: &solidcore_tess::OverTolerance) -> bool {
    if f.within {
        return false;
    }
    if !f.caps.is_empty() {
        return true;
    }
    f.unmeasured > 0 || !f.sag.is_finite() || !f.tol.is_finite() || f.tol <= 0.0 || f.sag > uncapped_sag_limit(f.tol)
}

impl SurfaceMesh {
    /// The seams: the edges with one face, along which a closed face (a whole cylinder or
    /// torus) meets itself, as polylines. A kernel that splits closed faces (SolidCraft before
    /// v0.40) gives none.
    pub fn seams(&self) -> Vec<Vec<[f64; 3]>> {
        self.edges.iter().zip(&self.edge_faces).filter(|(_, faces)| faces.len() == 1).map(|(points, _)| points.clone()).collect()
    }

    /// The volume the triangles enclose (divergence theorem: the sum of the signed tetrahedra each
    /// triangle spans with the origin). Equals the solid's volume for a closed, outward-oriented
    /// surface; a triangle with a vertex index out of range counts as nothing.
    pub fn enclosed_volume(&self) -> f64 {
        let six_v: f64 = self
            .triangles
            .iter()
            .filter_map(|t| {
                let [a, b, c] = [self.positions.get(t[0] as usize)?, self.positions.get(t[1] as usize)?, self.positions.get(t[2] as usize)?];
                Some(a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]))
            })
            .sum();
        six_v / 6.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The plate's side face at x = 0 (40 × 30 × 10, the hole well inside) has its centre in its
    /// middle; an unknown face is an error.
    #[test]
    fn a_face_centre_is_its_area_centroid() {
        let d = open_design(&sample::plate_design(&sample::Plate::default()).unwrap()).unwrap();
        let body = &d.bodies[0];
        let surfaces = body.face_surfaces().unwrap();
        let side = surfaces
            .iter()
            .position(|s| matches!(s, Some(FaceSurface::Plane { normal, point }) if normal[0] < -0.5 && point[0].abs() < 1e-9))
            .unwrap();
        let c = body.face_centre(&body.faces()[side].name).unwrap();
        assert!((c[0]).abs() < 1e-9 && (c[1] - 15.0).abs() < 1e-6 && (c[2] - 5.0).abs() < 1e-6, "{c:?}");
        assert!(body.face_centre("nope").is_err());
    }

    /// The kernel's closest points on the sample plate (40 × 30 × 10 with a 10 mm hole about
    /// (15, 15)): a point beside the hole's rim goes onto the rim's circle (r 5 at z 0), and a
    /// point inside the hole's wall onto the wall (r 5) at its height.
    #[test]
    fn the_plate_s_closest_points_are_on_its_hole() {
        let d = open_design(&sample::plate_design(&sample::Plate::default()).unwrap()).unwrap();
        let body = &d.bodies[0];
        let r = |p: [f64; 3]| (p[0] - 15.0).hypot(p[1] - 15.0);
        let q = body.closest_edge_point([20.1, 15.3, 0.05]).unwrap().unwrap();
        assert!((r(q) - 5.0).abs() < 1e-9 && q[2].abs() < 1e-9, "{q:?}");
        assert_eq!(body.closest_edge_point([f64::NAN, 0.0, 0.0]).unwrap(), None);
        let surfaces = body.exact_surfaces();
        let faces = body.faces().len() as u32;
        let on_wall: Vec<[f64; 3]> =
            (0..faces).filter_map(|f| surfaces.closest(f, [19.9, 15.0, 5.0])).filter(|q| (r(*q) - 5.0).abs() < 1e-9).collect();
        assert!(on_wall.iter().any(|q| (q[2] - 5.0).abs() < 1e-9 && (q[0] - 20.0).abs() < 1e-9), "{on_wall:?}");
        assert!((0..faces).all(|f| surfaces.has(f)) && !surfaces.has(faces));
    }

    #[test]
    fn block_measures() {
        let m = block([0., 0., 0.], [10., 20., 30.]).unwrap().measure().unwrap();
        assert!((m.volume - 6000.0).abs() < 1e-6, "{}", m.volume);
        assert!((m.area - 2200.0).abs() < 1e-6, "{}", m.area);
        assert_eq!(m.faces, 6);
        assert_eq!(m.bbox_max, [10., 20., 30.]);
    }

    #[test]
    fn block_faces_are_planes_through_the_box() {
        let surfaces = block([0., 0., 0.], [10., 20., 30.]).unwrap().face_surfaces().unwrap();
        assert_eq!(surfaces.len(), 6);
        for s in surfaces {
            let Some(FaceSurface::Plane { normal, point }) = s else { panic!("{s:?}") };
            // Each plane holds one of the box's faces: the point's coordinate along the normal is
            // 0 or the box's extent there.
            let along: f64 = normal.iter().zip(point).map(|(n, p)| n * p).sum();
            assert!([0.0, 10.0, 20.0, 30.0].iter().any(|v| (along.abs() - v).abs() < 1e-9), "{normal:?} {point:?}");
        }
    }

    #[test]
    fn tessellation_covers_every_face_and_encloses_the_volume() {
        let mesh = block([0., 0., 0.], [2., 3., 4.]).unwrap().tessellate(0.01).unwrap();
        assert_eq!(mesh.triangles.len(), mesh.tri_face.len());
        let mut faces: Vec<u32> = mesh.tri_face.clone();
        faces.sort_unstable();
        faces.dedup();
        assert_eq!(faces.len(), 6);
        // The outward-oriented triangles enclose the block's volume.
        assert!((mesh.enclosed_volume() - 24.0).abs() < 1e-9, "{}", mesh.enclosed_volume());
    }

    #[test]
    fn hostile_input_is_an_error() {
        assert!(block([0.; 3], [0.; 3]).is_err());
        assert!(block([0.; 3], [f64::NAN, 1., 1.]).is_err());
        let b = block([0.; 3], [1.; 3]).unwrap();
        for t in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(b.tessellate(t).is_err());
        }
    }

    /// Reproducer from #967 / #1141: a box joined with a corner cylinder boss tessellates at chord
    /// 0.078 mm with an uncapped boundary-edge residual (`within: false, caps: []` in SolidCraft
    /// v0.44+) where both the `OverTolerance` sag and the cylinder wall triangles stay within
    /// `uncapped_sag_limit`.
    #[test]
    fn uncapped_boundary_residual_still_tessellates_within_chord() {
        use solidcore_record::Vec3;
        let bx = solidcraft_kernel::box_solid(Vec3::new(0.0, 0.0, 0.0), Vec3::new(56.0, 42.0, 16.0)).unwrap();
        let cyl = solidcraft_kernel::cylinder(Vec3::new(-1.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 6.5, 16.0).unwrap();
        let body = solidcraft_kernel::boolean(&bx, &cyl, solidcraft_kernel::BoolOp::Union).unwrap().unwrap();
        let tol = 0.078;
        let spec = solidcore_tess::MeshSpec { chord: tol, size: None, min_angle: TESS_MIN_ANGLE };
        let (_, stats) = solidcore_tess::mesh(body.record(), &spec, body.size(), None).unwrap();
        let uncapped: Vec<_> = stats.over_tolerance.iter().filter(|f| !f.within && f.caps.is_empty()).collect();
        assert!(!uncapped.is_empty(), "expected CornerBoss to produce an uncapped boundary residual: {:?}", stats.over_tolerance);
        for f in uncapped {
            assert_eq!(f.unmeasured, 0, "unexpected unmeasured residual: {f:?}");
            assert!(f.sag > f.tol, "expected uncapped sag to exceed tol: {f:?}");
            assert!(f.sag <= uncapped_sag_limit(f.tol), "sag {} exceeded uncapped limit {}", f.sag, uncapped_sag_limit(f.tol));
        }

        let shape = Shape { name: "CornerBoss".into(), body, faces: Vec::new(), face_map: Vec::new(), cuts: Vec::new(), color: None };
        let mesh = shape.tessellate(tol).unwrap();
        let surfaces = shape.face_surfaces().unwrap();
        let mut checked = 0usize;
        for (tri, &face) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let Some(Some(FaceSurface::Cylinder { origin, axis, radius })) = surfaces.get(face as usize) else {
                continue;
            };
            checked += 1;
            let [a, b, c] = tri.map(|i| mesh.positions[i as usize]);
            let mid = |u: [f64; 3], v: [f64; 3]| [0, 1, 2].map(|k| 0.5 * (u[k] + v[k]));
            let centroid = [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0);
            for p in [centroid, mid(a, b), mid(b, c), mid(c, a)] {
                let d = [0, 1, 2].map(|k| p[k] - origin[k]);
                let along = d[0] * axis[0] + d[1] * axis[1] + d[2] * axis[2];
                let perp = [0, 1, 2].map(|k| d[k] - along * axis[k]);
                let r = (perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]).sqrt();
                assert!(
                    (r - radius).abs() <= uncapped_sag_limit(tol),
                    "cylindrical sag {} exceeds uncapped_sag_limit({tol}) = {}",
                    (r - radius).abs(),
                    uncapped_sag_limit(tol)
                );
            }
        }
        assert!(checked > 0, "expected cylindrical wall triangles");
    }

    /// Two lobes of face 0 meet at vertex 2: on the left (0, 1, 2), on the right (2, 3, 4).
    fn lobes() -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
        let p = vec![[-1.0, -1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, -1.0, 0.0]];
        (p, vec![[0, 2, 1], [2, 4, 3]])
    }

    /// Edges crossing at the pinch refuse the face (a bow tie of two edges, and a figure eight of
    /// one closed edge passing through twice); edges that only touch there, or that end there,
    /// keep it (#1514).
    #[test]
    fn a_face_is_refused_where_its_edges_cross() {
        let (p, t) = lobes();
        // Two edges, each straight through the pinch: 0 → 2 → 3 and 1 → 2 → 4.
        assert_eq!(crossed_face(&p, &t, &[0, 0], &[vec![0, 2, 3], vec![1, 2, 4]]), Some(0));
        // One closed edge through the pinch twice, as a figure eight: 0 → 2 → 3 → 4 → 2 → 1 → 0.
        assert_eq!(crossed_face(&p, &t, &[0, 0], &[vec![0, 2, 3, 4, 2, 1, 0]]), Some(0));
        // Touching: each edge turns back at the pinch (1 → 2 → 0 and 3 → 2 → 4).
        assert_eq!(crossed_face(&p, &t, &[0, 0], &[vec![1, 2, 0], vec![3, 2, 4]]), None);
        // Edges that end at the pinch (a B-rep vertex) are not judged.
        assert_eq!(crossed_face(&p, &t, &[0, 0], &[vec![1, 0, 2], vec![2, 4, 3], vec![2, 1], vec![3, 2]]), None);
        // A harmless pinch at a lower vertex does not hide a crossing at a higher one: lobes 5–6–7
        // and the bow tie meet at vertex 0, where edges end.
        let mut p2 = p.clone();
        p2.extend([[-2.0, -2.0, 0.0], [-2.0, -1.5, 0.0], [-1.5, -2.0, 0.0]]);
        let t2 = vec![[0, 2, 1], [2, 4, 3], [0, 6, 5], [0, 5, 7]];
        let (t2, f2) = (t2, vec![0, 0, 0, 0]);
        let pinches = pinched_faces(&t2, &f2);
        assert_eq!(pinches, [(0, 0), (0, 2)], "both pinches are judged");
        assert_eq!(crossed_face(&p2, &t2, &f2, &[vec![6, 0, 7], vec![0, 2, 3], vec![1, 2, 4], vec![5, 0]]), Some(0));
    }

    #[test]
    fn a_face_pinched_at_a_vertex_is_found() {
        // Two triangles of face 0 meeting only at vertex 2 (a bow tie), and a square of face 1
        // (two triangles sharing an edge) beside it.
        let bow_tie = [[0, 1, 2], [2, 3, 4]];
        assert_eq!(pinched_faces(&bow_tie, &[0, 0]), [(0, 2)]);
        let square = [[5, 6, 7], [5, 7, 8]];
        assert!(pinched_faces(&square, &[1, 1]).is_empty());
        // The same two triangles on two faces: each face's boundary is a plain loop.
        assert!(pinched_faces(&bow_tie, &[0, 1]).is_empty());
        let both: Vec<[u32; 3]> = square.iter().chain(&bow_tie).copied().collect();
        assert_eq!(pinched_faces(&both, &[1, 1, 0, 0]), [(0, 2)]);
    }

    #[test]
    fn exceeds_tolerance_rejects_capped_and_large_or_unmeasured_uncapped() {
        let mk = |within, tol, sag, unmeasured, caps| solidcore_tess::OverTolerance { face: 0, sag, unmeasured, tol, within, caps };
        assert!(!exceeds_tolerance(&mk(true, 0.1, 0.2, 1, vec![solidcore_tess::Cap::Refine])));
        assert!(exceeds_tolerance(&mk(false, 0.1, 0.1001, 0, vec![solidcore_tess::Cap::Refine])));
        assert!(exceeds_tolerance(&mk(false, 0.1, 0.05, 1, Vec::new())));
        assert!(exceeds_tolerance(&mk(false, 0.1, f64::NAN, 0, Vec::new())));
        assert!(exceeds_tolerance(&mk(false, 0.1, f64::INFINITY, 0, Vec::new())));
        assert!(exceeds_tolerance(&mk(false, 0.01, 0.05, 0, Vec::new())));
        assert!(exceeds_tolerance(&mk(false, 0.1, uncapped_sag_limit(0.1) + 1e-4, 0, Vec::new())));
        assert!(!exceeds_tolerance(&mk(false, 0.07798869, 0.07803468, 0, Vec::new())));
    }
}
