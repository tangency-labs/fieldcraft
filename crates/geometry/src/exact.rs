//! Points on the faces' exact surfaces, for meshers (#1346).
//!
//! A face the kernel classifies (plane, cylinder, cone, sphere, torus) has a closed-form closest
//! point in the meshers ([`crate::FaceSurface`]). Any other face, a spline among them (a STEP
//! `SURFACE_OF_LINEAR_EXTRUSION` of an `ELLIPSE` arrives as one), is answered here by the
//! kernel's closest-point query on the face's exact surface
//! (`solidcraft_kernel::query::FaceSurface::closest_point`, a bounded Newton iteration), so
//! mesh nodes go onto the surface instead of staying on its tessellation, a chord inside it.
//!
//! Point inversion needs a start near the answer: Newton's iteration from a far one may stop at
//! another stationary point of the distance (the far side of a closed face). Each search starts
//! from the nearest of a grid of points of the face's surface, sampled over its parameter box
//! (point inversion with a coarse-grid start: L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed.,
//! Springer 1997, §6.1). The kernel's own batch query, `query::face_surface_points`, starts every
//! search from the middle of the box, which on a closed face lands on its far side for half the
//! points. The query is not held to the face's trims and may not converge: the caller keeps an
//! answer only when it lies near the face's tessellation, and counts the rest. (The kernel's
//! trimmed closest point to a body's members, `solidcraft_kernel::point_closest`, needs no start
//! but converts the body on every call; the mesher asks once per node and mid-edge node.)

use solidcraft_kernel::api::eval::SurfaceEval;
use solidcraft_kernel::query::FaceSurface;
use solidcraft_kernel::{Body, guard};

/// Start points sampled along each parameter of a face (the grid has this many squared): fine
/// enough that the nearest one lies on the same side of a closed face as the point asked about
/// (a full turn sampled every 30°).
const SEEDS_PER_SIDE: usize = 12;

/// One B-rep face's exact surface and the points its searches start from.
struct Seeded {
    surface: FaceSurface,
    /// Sample points of the surface and their (u, v).
    seeds: Vec<([f64; 2], [f64; 3])>,
}

/// The exact surfaces of a body's faces, by face index (the tessellation's tags), for the faces
/// the closest-point query answers: `None` for a face it refuses, and for a virtual face that is
/// not one B-rep face (a merge of several, or a face split by a cut).
pub struct ExactFaces {
    faces: Vec<Option<Seeded>>,
}

impl std::fmt::Debug for ExactFaces {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ExactFaces").field("answered", &self.faces.iter().filter(|s| s.is_some()).count()).field("faces", &self.faces.len()).finish()
    }
}

impl ExactFaces {
    /// The exact surfaces of `body`'s faces, `brep_of[v]` the B-rep face whose surface face `v`
    /// lies on (`None` for one with none to give). A face the kernel refuses, or whose surface
    /// does not evaluate on its grid, is left out (the mesher counts such faces as missing).
    pub(crate) fn new(body: &Body, brep_of: &[Option<usize>]) -> ExactFaces {
        ExactFaces { faces: brep_of.iter().map(|b| b.and_then(|b| seeded(body, b))).collect() }
    }

    /// Whether face `face` has an exact surface here.
    pub fn has(&self, face: u32) -> bool {
        self.faces.get(face as usize).is_some_and(Option::is_some)
    }

    /// The point of face `face`'s exact surface nearest `p` (millimetres), searched from the
    /// nearest of its sample points; `None` for a face with none here, or where the kernel's
    /// search does not converge (or panics: the call is guarded).
    pub fn closest(&self, face: u32, p: [f64; 3]) -> Option<[f64; 3]> {
        let s = self.faces.get(face as usize)?.as_ref()?;
        if !p.iter().all(|x| x.is_finite()) {
            return None;
        }
        let d2 = |q: &[f64; 3]| (0..3).map(|k| (q[k] - p[k]) * (q[k] - p[k])).sum::<f64>();
        let start = s.seeds.iter().min_by(|a, b| d2(&a.1).total_cmp(&d2(&b.1)))?.0;
        let found = guarded("closest point on a face", || s.surface.closest_point(p, start))?;
        found.point.iter().all(|x| x.is_finite()).then_some(found.point)
    }
}

/// `f`, a kernel query, under the kernel's guard (a panic is an error): its answer, or `None`
/// for a refusal.
fn guarded<T, E: std::fmt::Display>(what: &str, f: impl FnOnce() -> Result<T, E>) -> Option<T> {
    guard(what, || f().map_err(|e| solidcraft_kernel::KernelError::Failed(e.to_string()))).ok()
}

/// B-rep face `face` of `body`'s exact surface with its grid of start points, or `None` where
/// the kernel refuses it or its surface does not evaluate (or panics: every kernel call here
/// is under the guard).
fn seeded(body: &Body, face: usize) -> Option<Seeded> {
    guard("face surface", || Ok(seeded_unguarded(body, face))).ok().flatten()
}

/// [`seeded`]'s work, for the guard.
fn seeded_unguarded(body: &Body, face: usize) -> Option<Seeded> {
    let record = body.record();
    let surface = FaceSurface::of(record, face).ok()?;
    let f = record.faces.get(face)?;
    let eval = solidcraft_kernel::record_surface(f.parameters()).ok()?;
    let [[u0, u1], [v0, v1]] = surface.domain();
    if !([u0, u1, v0, v1].iter().all(|x| x.is_finite()) && u0 <= u1 && v0 <= v1) {
        return None;
    }
    let at = |lo: f64, hi: f64, i: usize| lo + (hi - lo) * (i as f64 + 0.5) / SEEDS_PER_SIDE as f64;
    let mut seeds = Vec::with_capacity(SEEDS_PER_SIDE * SEEDS_PER_SIDE);
    for i in 0..SEEDS_PER_SIDE {
        for j in 0..SEEDS_PER_SIDE {
            let uv = [at(u0, u1, i), at(v0, v1, j)];
            if let Some(q) = eval.point(uv) {
                let q = [q.x, q.y, q.z];
                if q.iter().all(|x| x.is_finite()) {
                    seeds.push((uv, q));
                }
            }
        }
    }
    (!seeds.is_empty()).then_some(Seeded { surface, seeds })
}
