//! Features recognised on a body's B-rep alone: the fillets, chamfers and holes of a part that
//! arrives without a feature tree (an imported STEP or IGES file), for defeaturing it for meshing.
//!
//! Each face is classified from its surface, its size and how it meets its neighbours, the
//! attributed face adjacency of graph-based feature recognition (S. B. Joshi and T. C. Chang,
//! *Graph-based heuristics for recognition of machined features from a 3D solid model*, CAD
//! 20(2):58–66, 1988; S. Venkataraman, M. Sohoni and V. Kulkarni, *A graph-based framework for
//! feature recognition*, ACM Symposium on Solid Modeling and Applications 2001, 194–205), here
//! with one face per feature:
//! - a **fillet** (or round): a cylinder, torus or sphere face, open (no seam: it does not close
//!   round its axis), that meets at least two neighbours on other surfaces tangentially
//!   ([`Shape::edge_turn`] within [`SMOOTH_TURN`]); its size is its radius (a torus's tube
//!   radius). A neighbour on its own surface, such as the other half of a hole cut in two, does
//!   not count;
//! - a **chamfer**: a plane face that meets at least two neighbours at an angle between a smooth
//!   join and a right angle, as a plane cutting a corner does; its size is its mean width
//!   `2 × area / perimeter`;
//! - a **hole**: a cylinder face that closes round its axis (it has a seam) with the material
//!   outside it; its size is its diameter.
//!
//! Fillets that meet each other tangentially (a round and the corner blend where it runs into
//! another round) form one **chain**: they come off together or not at all, since taking a round
//! off and leaving the blend that continues it leaves nothing for the blend to blend.
//!
//! The recognition reads the geometry and changes nothing.

use serde::Serialize;

use crate::{FaceSurface, Result, Shape};

/// Most a surface may turn across an edge for the faces to meet tangentially: 1°, the angle the
/// hex mesher's composite faces take as smooth.
pub const SMOOTH_TURN: f64 = 0.017_453_292_519_943_295;

/// Surfaces this close, relative to the body's size, are one (as merged faces keep a surface by).
const SAME_SURFACE: f64 = 1e-6; // unit-factors: relative to the body's size

/// A feature recognised on a body's B-rep.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Recognised {
    /// `fillet`, `chamfer` or `hole`.
    pub category: &'static str,
    /// Its face, by persistent name.
    pub face: String,
    /// A fillet's radius, a chamfer's mean width, a hole's diameter (mm).
    pub size: f64,
    /// The chain it belongs to: the index in the list of its first member (its own index for a
    /// chamfer, a hole and a fillet that meets no other fillet tangentially).
    pub chain: usize,
}

impl Shape {
    /// The fillets, chamfers and holes of the body, recognised from its faces and how they meet
    /// (see the module docs), in face order.
    pub fn recognise(&self) -> Result<Vec<Recognised>> {
        let surfaces = self.face_surfaces()?;
        let turns = self.edge_turns()?;
        let areas = self.face_areas()?;
        let mesh = self.tessellate((self.size()? * crate::EDGE_TOLERANCE).max(1e-4))?;
        let tol = (self.size()? * SAME_SURFACE).max(fieldcraft_model::units::min_geometry_length());
        let mut out: Vec<Recognised> = Vec::new();
        // The B-rep face of each recognised feature.
        let mut faces: Vec<u32> = Vec::new();
        for (f, surface) in surfaces.iter().enumerate() {
            let Ok(face) = u32::try_from(f) else { continue };
            let Some(surface) = *surface else { continue };
            let own = || turns.iter().filter(move |(e, _)| e.faces.contains(&face));
            // A seam joins the face to itself (listed once or twice).
            let seam = own().any(|(e, _)| !e.faces.is_empty() && e.faces.iter().all(|&g| g == face));
            let turn = |want: &dyn Fn(f64) -> bool| own().filter(|(_, t)| t.as_ref().is_ok_and(|t| want(t.turn))).count();
            // A blend meets the faces it rounds off, which lie on other surfaces: a neighbour on
            // its own surface (the other half of a hole cut in two) is no blended face.
            let blends = || {
                own()
                    .filter(|(e, t)| {
                        let other = e.faces.iter().copied().find(|&g| g != face);
                        let elsewhere =
                            other.is_some_and(|g| !crate::partition::same_surface(Some(surface), surfaces.get(g as usize).copied().flatten(), tol));
                        elsewhere && t.as_ref().is_ok_and(|t| t.turn <= SMOOTH_TURN)
                    })
                    .count()
            };
            let name = self.face_label(face);
            let found = match surface {
                FaceSurface::Cylinder { origin, axis, radius } if seam => concave(&mesh, face, origin, axis).then_some(("hole", 2.0 * radius)),
                FaceSurface::Cylinder { radius, .. } | FaceSurface::Sphere { radius, .. } => (blends() >= 2).then_some(("fillet", radius)),
                FaceSurface::Torus { minor, .. } if !seam => (blends() >= 2).then_some(("fillet", minor)),
                FaceSurface::Plane { .. } => {
                    let corner = turn(&|t| t > SMOOTH_TURN && t < std::f64::consts::FRAC_PI_2 - SMOOTH_TURN);
                    let perimeter: f64 = own().map(|(e, _)| e.length).sum();
                    let area = areas.get(f).copied().unwrap_or(0.0);
                    (corner >= 2 && perimeter > 0.0).then(|| ("chamfer", 2.0 * area / perimeter))
                }
                _ => None,
            };
            if let Some((category, size)) = found.filter(|(_, s)| s.is_finite() && *s > 0.0) {
                out.push(Recognised { category, face: name, size, chain: out.len() });
                faces.push(face);
            }
        }
        // Chains: fillets joined by a tangent edge, each led by its first member.
        let index = |f: u32| faces.iter().position(|&g| g == f);
        let mut lead: Vec<usize> = (0..out.len()).collect();
        let root = |lead: &[usize], mut i: usize| {
            while let Some(&j) = lead.get(i).filter(|&&j| j != i) {
                i = j;
            }
            i
        };
        for (e, t) in &turns {
            let &[f, g] = e.faces.as_slice() else { continue };
            if !t.as_ref().is_ok_and(|t| t.turn <= SMOOTH_TURN) {
                continue;
            }
            let (Some(a), Some(b)) = (index(f), index(g)) else { continue };
            if a == b || out.get(a).zip(out.get(b)).is_none_or(|(x, y)| x.category != "fillet" || y.category != "fillet") {
                continue;
            }
            let (ra, rb) = (root(&lead, a), root(&lead, b));
            if let Some(l) = lead.get_mut(ra.max(rb)) {
                *l = ra.min(rb);
            }
        }
        for i in 0..out.len() {
            let r = root(&lead, i);
            if let Some(x) = out.get_mut(i) {
                x.chain = r;
            }
        }
        Ok(out)
    }
}

/// Whether the material lies outside the cylinder of face `face` (a hole) rather than inside it
/// (a boss or a shaft): its triangles' outward normals point towards the axis.
fn concave(mesh: &crate::SurfaceMesh, face: u32, origin: [f64; 3], axis: [f64; 3]) -> bool {
    let at = |v: u32| mesh.positions.get(v as usize).copied().unwrap_or([0.0; 3]);
    let mut votes = 0i64;
    for (t, _) in mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, f)| **f == face) {
        let [a, b, c] = t.map(at);
        let (u, v) = ([0, 1, 2].map(|k| b[k] - a[k]), [0, 1, 2].map(|k| c[k] - a[k]));
        let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        let centre = [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0 - origin[k]);
        let along = centre[0] * axis[0] + centre[1] * axis[1] + centre[2] * axis[2];
        let radial = [0, 1, 2].map(|k| centre[k] - along * axis[k]);
        let d = n[0] * radial[0] + n[1] * radial[1] + n[2] * radial[2];
        votes += if d < 0.0 {
            1
        } else if d > 0.0 {
            -1
        } else {
            0
        };
    }
    votes > 0
}
