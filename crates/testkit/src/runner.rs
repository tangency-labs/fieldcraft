//! The corpus runner behind `cargo xtask corpus`: build every part of the meshing test corpus
//! ([`crate::corpus`]), tessellate it, run each [`Stage`] on it, check every tet mesh it makes
//! against the validity invariants ([`crate::validity`]), compare each part with its fixture
//! ([`crate::fixture`]) and write the results table to docs/meshing/corpus.md.
//!
//! The table is a fixed part columns block (bodies, faces, the boundary surface and the time to
//! build it) followed by one column group per stage. Solid parts and midsurface parts (surface
//! bodies, [`Part::is_surface`]) have a table each: volume meshers run on the solids, shell
//! meshers ([`Stage::surfaces`]) on the surface bodies. A mesher joins the corpus by implementing
//! [`Stage`] over a [`Loaded`] part (its tessellated boundary surfaces are ready in
//! `Loaded::surfaces`), naming the measures it freezes, and adding itself to [`stages`]. A stage
//! that fails on a part shows the error in its first column, and its fixture keeps the error's
//! kind; the run goes on.

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use crate::corpus::{self, CATEGORIES, Part};
use crate::fixture::{self, Fixture, Metric, Results};
use crate::validity;
use fieldcraft_engine::Session;
use fieldcraft_geometry::{Design, FaceSurface, Measure, SurfaceMesh};
use fieldcraft_mesh::cdt::{CdtOptions, tetrahedralize};
use fieldcraft_mesh::hex::{Cell, HexOptions, Surface, hex_mesh, hex_mesh_cells};
use fieldcraft_mesh::octree::{OctreeOptions, octree_hex_mesh};
use fieldcraft_mesh::size::UniformSize;
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_mesh::tet::canonical::CanonicalSoup;
use fieldcraft_mesh::tet::{QualityOptions, quality_mesh};
use serde_json::{Value, json};

pub const FILE: &str = "docs/meshing/corpus.md";
/// Chordal tolerance of the boundary surface, relative to the part's bounding-box diagonal.
const RELATIVE_TOLERANCE: f64 = 1e-3; // unit-factors: relative to the diagonal

/// The wall-clock milliseconds since `start`, as the tables give times.
fn elapsed_ms(start: Instant) -> f64 {
    const MS_PER_SECOND: f64 = 1e3; // unit-factors: wall-clock time of the report, not a model quantity
    start.elapsed().as_secs_f64() * MS_PER_SECOND
}

/// A built part with its boundary surfaces.
pub struct Loaded<'a> {
    pub part: &'a Part,
    pub design: Design,
    /// SolidCraft's measures, one per body in the design's order.
    pub measures: Vec<Measure>,
    /// One per body, in the design's order.
    pub surfaces: Vec<SurfaceMesh>,
    /// The chordal tolerance the surfaces were made with (mm).
    pub tolerance: f64,
    /// The bounding-box diagonal of all bodies (mm).
    pub diagonal: f64,
}

/// What a stage gives for a part.
#[derive(Debug, Clone, Default)]
pub struct Outcome {
    /// One table cell per header.
    pub cells: Vec<String>,
    /// The outcome frozen in the part's fixture: `ok`, `ok: <method>`, or `no: <kind>` when the
    /// mesher refused the part.
    pub status: String,
    /// The deterministic measures frozen in the fixture (never times).
    pub values: Vec<(&'static str, Metric)>,
    /// The validity of the tet meshes the stage made.
    pub validity: Option<validity::Report>,
}

impl Outcome {
    fn ok(cells: Vec<String>, values: Vec<(&'static str, Metric)>) -> Outcome {
        Outcome { cells, status: "ok".into(), values, validity: None }
    }

    /// The mesher refused the part (an expected limit of the method, not a broken stage): the
    /// reason in the first cell, the time in the last.
    fn refused(body: &str, e: &fieldcraft_mesh::Error, width: usize, start: Instant) -> Outcome {
        let reason: String = e.to_string().chars().take(REASON_CHARS).collect();
        let mut cells = vec![format!("no: {body}: {reason}")];
        cells.resize(width.saturating_sub(1), String::new());
        cells.push(format!("{:.0}", elapsed_ms(start)));
        Outcome { cells, status: format!("no: {}", kind_of(e)), values: Vec::new(), validity: None }
    }
}

/// A stage that failed on a part: the error's kind (frozen) and its message (shown).
#[derive(Debug, Clone)]
pub struct Failure {
    pub kind: String,
    pub message: String,
}

impl Failure {
    fn new(kind: &str, message: String) -> Failure {
        Failure { kind: kind.into(), message }
    }

    fn mesh(body: &str, e: &fieldcraft_mesh::Error) -> Failure {
        Failure { kind: kind_of(e), message: format!("{body}: {e}") }
    }

    fn geometry(body: &str, e: &fieldcraft_geometry::Error) -> Failure {
        Failure::new("geometry", format!("{body}: {e}"))
    }
}

/// A mesher error's kind, as its message starts ("limit reached", "not supported yet", …).
fn kind_of(e: &fieldcraft_mesh::Error) -> String {
    e.kind().map_or_else(|| "model error".to_string(), |k| k.to_string())
}

/// A column group of the results table: a mesher, a check.
pub trait Stage {
    /// The stage's key in the fixture.
    fn name(&self) -> &'static str;
    fn headers(&self) -> &'static [&'static str];
    fn run(&self, part: &Loaded) -> Result<Outcome, Failure>;
    /// Whether the stage meshes surface bodies (midsurface parts) rather than solids. A part
    /// runs only the stages of its kind.
    fn surfaces(&self) -> bool {
        false
    }
}

/// The stages, in column order. Meshers add theirs here.
fn stages() -> Vec<Box<dyn Stage>> {
    vec![
        Box::new(SurfaceVolume),
        Box::new(BoundaryCheck),
        Box::new(TetCdt),
        Box::new(TetQualityStage),
        Box::new(StructuredHex),
        Box::new(OctreeHex),
        Box::new(Shell::Tri3),
        Box::new(Shell::Quad4),
    ]
}

/// The stages of one kind: the volume meshers (solids) or the shell meshers (`surfaces`).
fn stages_of(stages: &[Box<dyn Stage>], surfaces: bool) -> Vec<&dyn Stage> {
    stages.iter().filter(|s| s.surfaces() == surfaces).map(|s| s.as_ref()).collect()
}

/// The stages a part runs: the volume meshers on a solid, the shell meshers on surface bodies.
fn stages_for<'a>(stages: &'a [Box<dyn Stage>], part: &Part) -> Vec<&'a dyn Stage> {
    stages_of(stages, part.is_surface())
}

/// The boundary surface's enclosed volume against SolidCraft's measured volume and the closed
/// form: a surface that is open, inverted or misplaced shows here first.
struct SurfaceVolume;

impl Stage for SurfaceVolume {
    fn name(&self) -> &'static str {
        "surface"
    }

    fn headers(&self) -> &'static [&'static str] {
        &["enclosed mm³", "SolidCraft mm³", "rel. diff", "exact mm³"]
    }

    fn run(&self, l: &Loaded) -> Result<Outcome, Failure> {
        let enclosed: f64 = l.surfaces.iter().map(SurfaceMesh::enclosed_volume).sum();
        let measured: f64 = l.measures.iter().map(|m| m.volume).sum();
        let rel = if measured.abs() > 0.0 { (enclosed - measured) / measured } else { f64::NAN };
        let mut values = vec![("enclosed_mm3", Metric::Real(enclosed)), ("solidcraft_mm3", Metric::Real(measured))];
        if let Some(exact) = l.part.volume {
            values.push(("enclosed_vs_exact", Metric::Relative((enclosed - exact) / exact)));
        }
        Ok(Outcome::ok(
            vec![format!("{enclosed:.1}"), format!("{measured:.1}"), format!("{rel:.1e}"), l.part.volume.map_or("–".into(), |v| format!("{v:.1}"))],
            values,
        ))
    }
}

/// Boundary surface preparation (`fieldcraft_mesh::surface`): welded, closed, manifold, outward
/// and free of self-intersections, or the first defects found, which keep the part from being
/// volume meshed.
struct BoundaryCheck;

impl Stage for BoundaryCheck {
    fn name(&self) -> &'static str {
        "boundary"
    }

    fn headers(&self) -> &'static [&'static str] {
        &["boundary", "genus", "feature edges", "check ms"]
    }

    fn run(&self, l: &Loaded) -> Result<Outcome, Failure> {
        let start = Instant::now();
        let (mut vertices, mut genus, mut features, mut total_genus, mut shells) = (0, Vec::new(), 0, 0, 0);
        for (body, mesh) in l.design.bodies.iter().zip(&l.surfaces) {
            let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
            let s = BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options).map_err(|e| Failure::mesh(&body.name, &e))?;
            vertices += s.points().len();
            genus.extend(s.shells().iter().map(|sh| if sh.void { format!("{} (void)", sh.genus) } else { sh.genus.to_string() }));
            total_genus += s.shells().iter().map(|sh| sh.genus as usize).sum::<usize>();
            shells += s.shells().len();
            features += s.feature_edges().len();
        }
        let ms = elapsed_ms(start);
        Ok(Outcome::ok(
            vec![format!("ok, {vertices} vertices"), genus.join(", "), features.to_string(), format!("{ms:.1}")],
            vec![
                ("vertices", Metric::Count(vertices)),
                ("shells", Metric::Count(shells)),
                ("genus", Metric::Count(total_genus)),
                ("feature_edges", Metric::Count(features)),
            ],
        ))
    }
}

/// The constrained Delaunay tetrahedralization (`fieldcraft_mesh::cdt`) of each body's boundary:
/// tetrahedra, Steiner points on boundary edges, cavities refilled by gift-wrapping, and the
/// validity gate on the rounded mesh (every tetrahedron positive, volume equal to the boundary's).
struct TetCdt;

impl Stage for TetCdt {
    fn name(&self) -> &'static str {
        "cdt"
    }

    fn headers(&self) -> &'static [&'static str] {
        &["CDT tets", "Steiner", "cavities", "tet gate", "CDT ms"]
    }

    fn run(&self, l: &Loaded) -> Result<Outcome, Failure> {
        let start = Instant::now();
        let (mut tets, mut steiner, mut cavities, mut inadmissible) = (0, 0, 0, 0);
        for (body, mesh) in l.design.bodies.iter().zip(&l.surfaces) {
            let (s, _) = tet_surface(mesh).map_err(|e| Failure::mesh(&body.name, &e))?;
            let m = tetrahedralize(&s, &CdtOptions::default()).map_err(|e| Failure::mesh(&body.name, &e))?;
            let report = m.gate(s.volume()).map_err(|e| Failure::mesh(&format!("{}: rounded mesh", body.name), &e))?;
            if !report.volume_matches() {
                let message = format!("{}: rounded mesh: volume {} against the boundary's {}", body.name, report.volume, s.volume());
                return Err(Failure::new("meshing failed", message));
            }
            inadmissible += report.invalid.len() + report.undetermined.len();
            tets += m.tets.len();
            steiner += m.steiner.len();
            cavities += m.stats.cavities;
        }
        let ms = elapsed_ms(start);
        let gate = if inadmissible == 0 { "pass".to_string() } else { format!("{inadmissible} flat") };
        Ok(Outcome::ok(
            vec![tets.to_string(), steiner.to_string(), cavities.to_string(), gate, format!("{ms:.0}")],
            vec![
                ("tets", Metric::Count(tets)),
                ("steiner", Metric::Count(steiner)),
                ("cavities", Metric::Count(cavities)),
                ("flat", Metric::Count(inadmissible)),
            ],
        ))
    }
}

/// A body's boundary as the tet mesher takes it ([`CanonicalSoup`], as `mesh.tet.generate` does).
pub fn tet_surface(mesh: &SurfaceMesh) -> fieldcraft_mesh::Result<(BoundarySurface, CanonicalSoup)> {
    let soup = CanonicalSoup::new(&mesh.positions, &mesh.triangles, &mesh.tri_face)?;
    let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
    Ok((BoundarySurface::new(&soup.positions, &soup.triangles, &soup.tri_face, &options)?, soup))
}

/// The quality stage (`fieldcraft_mesh::tet`) on each body's CDT, with the default options: the
/// mesh's tetrahedra, its extreme dihedral angles, the slivers (a dihedral angle below 10° or
/// above 170°) of the CDT and of the result, the validity gate, and the mesh validity invariants
/// checked on the test side ([`validity`]).
struct TetQualityStage;

impl Stage for TetQualityStage {
    fn name(&self) -> &'static str {
        "quality"
    }

    fn headers(&self) -> &'static [&'static str] {
        &["quality tets", "min dihedral °", "max dihedral °", "min radius ratio", "slivers CDT → mesh", "quality gate", "mesh validity", "quality ms"]
    }

    fn run(&self, l: &Loaded) -> Result<Outcome, Failure> {
        let start = Instant::now();
        let (mut tets, mut lo, mut hi, mut rr, mut before, mut after) = (0, 180.0_f64, 0.0_f64, 1.0_f64, 0, 0);
        let mut checked = validity::Report::default();
        for (body, mesh) in l.design.bodies.iter().zip(&l.surfaces) {
            let (s, soup) = tet_surface(mesh).map_err(|e| Failure::mesh(&body.name, &e))?;
            let m = tetrahedralize(&s, &CdtOptions::default()).map_err(|e| Failure::mesh(&body.name, &e))?;
            let q = quality_mesh(&s, &m, soup.analytic(&fieldcraft_engine::analytic_surfaces(body)), &QualityOptions::default())
                .map_err(|e| Failure::mesh(&body.name, &e))?;
            let solids = s.shells().iter().filter(|sh| !sh.void).count();
            checked.absorb(&body.name, validity::check(&q.points, &q.elements, &q.boundary, solids));
            let r = &q.report;
            tets += r.output.tets;
            lo = lo.min(r.output.min_dihedral);
            hi = hi.max(r.output.max_dihedral);
            rr = rr.min(r.output.min_radius_ratio);
            before += r.input.slivers;
            after += r.output.slivers;
        }
        let ms = elapsed_ms(start);
        let valid = match checked.total() {
            0 => "ok".to_string(),
            1 => "**1 violation**".to_string(),
            n => format!("**{n} violations**"),
        };
        let mut outcome = Outcome::ok(
            vec![
                tets.to_string(),
                format!("{lo:.1}"),
                format!("{hi:.1}"),
                format!("{rr:.3}"),
                format!("{before} → {after}"),
                "pass".into(),
                valid,
                format!("{ms:.0}"),
            ],
            vec![
                ("tets", Metric::Count(tets)),
                ("min_dihedral_deg", Metric::Real(lo)),
                ("max_dihedral_deg", Metric::Real(hi)),
                ("min_radius_ratio", Metric::Real(rr)),
                ("slivers_cdt", Metric::Count(before)),
                ("slivers", Metric::Count(after)),
            ],
        );
        outcome.validity = Some(checked);
        Ok(outcome)
    }
}

/// Element size of the hex stages, relative to the part's bounding-box diagonal.
const HEX_RELATIVE_SIZE: f64 = 1.0 / 25.0;
/// Characters of a "not meshed" reason kept in the table.
const REASON_CHARS: usize = 240;

/// Structured all-hex meshing (`fieldcraft_mesh::hex`): the method that meshed each body, the
/// element count and the smallest scaled Jacobian of the hex8 mesh and of the hex20 mesh (mid-edge
/// nodes on the geometry), or why no structured method fits. A `partitioned` part's bodies are
/// the cells of one conforming mesh (`blocks`).
struct StructuredHex;

impl Stage for StructuredHex {
    fn name(&self) -> &'static str {
        "hex"
    }

    fn headers(&self) -> &'static [&'static str] {
        &["hex", "hex elements", "hex8 min SJ", "hex20 min SJ", "hex ms"]
    }

    fn run(&self, l: &Loaded) -> Result<Outcome, Failure> {
        let start = Instant::now();
        let width = self.headers().len();
        let size = UniformSize(HEX_RELATIVE_SIZE * l.diagonal);
        let linear = HexOptions { chordal_tolerance: l.tolerance, ..HexOptions::default() };
        let quadratic = HexOptions { quadratic: true, ..linear.clone() };
        if l.part.categories.iter().any(|c| c == "partitioned") {
            return blocks(l, &size, &linear, &quadratic, width, start);
        }
        let (mut methods, mut elements, mut sj8, mut sj20) = (Vec::new(), 0usize, f64::INFINITY, Ok(f64::INFINITY));
        for (body, mesh) in l.design.bodies.iter().zip(&l.surfaces) {
            let s = hex_surface(mesh).map_err(|e| Failure::mesh(&body.name, &e))?;
            let faces: Vec<Option<Surface>> =
                body.face_surfaces().map_err(|e| Failure::geometry(&body.name, &e))?.into_iter().map(|f| f.map(analytic)).collect();
            eprintln!("DIAG part {} hex8 start", l.part.name);
            let m_method = match hex_mesh(&s, &faces, &size, &linear) {
                Ok(m) => {
                    methods.push(m.report.method.name());
                    elements += m.element_count();
                    sj8 = sj8.min(m.report.min_scaled_jacobian);
                    m.report.method
                }
                Err(e) => return Ok(Outcome::refused(&body.name, &e, width, start)),
            };
            // The hex20 run goes straight to the method that meshed the body.
            eprintln!("DIAG part {} hex20 start {}", l.part.name, m_method.name());
            let quadratic = HexOptions { method: m_method, ..quadratic.clone() };
            sj20 = match (sj20, hex_mesh(&s, &faces, &size, &quadratic)) {
                (Ok(a), Ok(m)) => Ok(a.min(m.report.min_scaled_jacobian)),
                (Err(e), _) => Err(e),
                (_, Err(e)) => Err((kind_of(&e), format!("{}: {}", body.name, e.to_string().chars().take(REASON_CHARS).collect::<String>()))),
            };
        }
        methods.sort_unstable();
        methods.dedup();
        let ms = elapsed_ms(start);
        let mut status = format!("ok: {}", methods.join(", "));
        let mut values = vec![("elements", Metric::Count(elements)), ("hex8_min_sj", Metric::Real(sj8))];
        let sj20 = match sj20 {
            Ok(v) => {
                values.push(("hex20_min_sj", Metric::Real(v)));
                format!("{v:.3}")
            }
            Err((kind, e)) => {
                let _ = write!(status, "; hex20 error: {kind}");
                format!("error: {e}")
            }
        };
        Ok(Outcome {
            cells: vec![methods.join(", "), elements.to_string(), format!("{sj8:.3}"), sj20, format!("{ms:.0}")],
            status,
            values,
            validity: None,
        })
    }
}

/// A body's boundary as the structured hex meshers take it, with the kernel's seams marked (as
/// `mesh.hex.generate` and `mesh.hex.blocks` do).
fn hex_surface(mesh: &SurfaceMesh) -> fieldcraft_mesh::Result<BoundarySurface> {
    let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
    BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options)?.with_seams(&mesh.seams(), mesh.weld_distance)
}

/// The bodies of a partitioned part as the cells of one conforming mesh: method, elements and
/// the hex8 and hex20 smallest scaled Jacobians.
fn blocks(l: &Loaded, size: &UniformSize, linear: &HexOptions, quadratic: &HexOptions, width: usize, start: Instant) -> Result<Outcome, Failure> {
    let mut surfaces = Vec::with_capacity(l.surfaces.len());
    let mut faces: Vec<Vec<Option<Surface>>> = Vec::with_capacity(l.surfaces.len());
    for (body, mesh) in l.design.bodies.iter().zip(&l.surfaces) {
        surfaces.push(hex_surface(mesh).map_err(|e| Failure::mesh(&body.name, &e))?);
        faces.push(body.face_surfaces().map_err(|e| Failure::geometry(&body.name, &e))?.into_iter().map(|f| f.map(analytic)).collect());
    }
    let cells: Vec<Cell> =
        l.design.bodies.iter().zip(&surfaces).zip(&faces).map(|((b, surface), faces)| Cell { name: &b.name, surface, faces }).collect();
    let m = match hex_mesh_cells(&cells, size, linear) {
        Ok(m) => m,
        Err(e) => {
            let mut refused = Outcome::refused("blocks", &e, width, start);
            if let Some(first) = refused.cells.first_mut() {
                *first = format!("no: {}", e.to_string().chars().take(REASON_CHARS).collect::<String>());
            }
            return Ok(refused);
        }
    };
    let mut status = format!("ok: blocks ({} cells)", cells.len());
    let mut values = vec![
        ("elements", Metric::Count(m.mesh.element_count())),
        ("interfaces", Metric::Count(m.interfaces)),
        ("hex8_min_sj", Metric::Real(m.mesh.report.min_scaled_jacobian)),
    ];
    let sj20 = match hex_mesh_cells(&cells, size, quadratic) {
        Ok(q) => {
            values.push(("hex20_min_sj", Metric::Real(q.mesh.report.min_scaled_jacobian)));
            format!("{:.3}", q.mesh.report.min_scaled_jacobian)
        }
        Err(e) => {
            let _ = write!(status, "; hex20 error: {}", kind_of(&e));
            format!("error: {e}")
        }
    };
    let cells = vec![
        format!("blocks ({} cells, {} shared faces)", cells.len(), m.interfaces),
        m.mesh.element_count().to_string(),
        format!("{:.3}", m.mesh.report.min_scaled_jacobian),
        sj20,
        format!("{:.0}", elapsed_ms(start)),
    ];
    Ok(Outcome { cells, status, values, validity: None })
}

/// The geometry's analytic face surface in the mesher's terms.
pub fn analytic(s: FaceSurface) -> Surface {
    match s {
        FaceSurface::Plane { normal, point } => Surface::Plane { point, normal },
        FaceSurface::Cylinder { origin, axis, radius } => Surface::Cylinder { origin, axis, radius },
        FaceSurface::Cone { apex, axis, half_angle } => Surface::Cone { apex, axis, half_angle },
        FaceSurface::Sphere { center, radius } => Surface::Sphere { center, radius },
        FaceSurface::Torus { center, axis, major, minor } => Surface::Torus { center, axis, major, minor },
    }
}

/// Element cap of the octree hex column: well above every part that meshes, and low enough that a
/// part whose grid explodes (a thin spline wall refined everywhere) is refused in seconds instead
/// of optimised for an hour.
const OCTREE_MAX_ELEMENTS: usize = 500_000;

/// The unstructured all-hex mesher (`fieldcraft_mesh::octree`) at a size of 1/25 of the part's
/// diagonal: elements, the smallest and mean scaled Jacobian, and the mesh volume against
/// SolidCraft's. Every element is proven valid before the mesher returns; a part it cannot mesh
/// gets the reason, as in the structured hex column.
struct OctreeHex;

impl Stage for OctreeHex {
    fn name(&self) -> &'static str {
        "octree"
    }

    fn headers(&self) -> &'static [&'static str] {
        &["octree hexes", "min SJ", "mean SJ", "hex vol. diff", "octree ms"]
    }

    fn run(&self, l: &Loaded) -> Result<Outcome, Failure> {
        let start = Instant::now();
        let (mut hexes, mut min_sj, mut sum_sj, mut volume) = (0usize, f64::INFINITY, 0.0, 0.0);
        for (body, mesh) in l.design.bodies.iter().zip(&l.surfaces) {
            let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
            // As `mesh.hex.octree` does: faces with exact surfaces are smooth inside.
            let smooth: Vec<bool> = fieldcraft_engine::analytic_surfaces(body).iter().map(Option::is_some).collect();
            let s = BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options)
                .map_err(|e| Failure::mesh(&body.name, &e))?
                .smooth_inside(&smooth);
            let options = OctreeOptions { max_elements: OCTREE_MAX_ELEMENTS, ..OctreeOptions::default() };
            let m = match octree_hex_mesh(&s, &UniformSize(HEX_RELATIVE_SIZE * l.diagonal), &options) {
                Ok(m) => m,
                Err(e) => return Ok(Outcome::refused(&body.name, &e, self.headers().len(), start)),
            };
            hexes += m.hexes.len();
            min_sj = min_sj.min(m.report.min_scaled_jacobian);
            sum_sj += m.report.mean_scaled_jacobian * m.hexes.len() as f64;
            volume += m.report.volume;
        }
        let measured: f64 = l.measures.iter().map(|m| m.volume).sum();
        let rel = if measured.abs() > 0.0 { (volume - measured) / measured } else { f64::NAN };
        let mean = sum_sj / hexes.max(1) as f64;
        let ms = elapsed_ms(start);
        Ok(Outcome::ok(
            vec![hexes.to_string(), format!("{min_sj:.3}"), format!("{mean:.3}"), format!("{rel:.1e}"), format!("{ms:.0}")],
            vec![
                ("hexes", Metric::Count(hexes)),
                ("min_sj", Metric::Real(min_sj)),
                ("mean_sj", Metric::Real(mean)),
                ("volume_mm3", Metric::Real(volume)),
            ],
        ))
    }
}

/// Element size of the shell stages, relative to the part's bounding-box diagonal.
const SHELL_RELATIVE_SIZE: f64 = 1.0 / 40.0;

/// `mesh.shell` on a midsurface part (#1397), run through the engine: the part's design in a
/// [`Session`] (as the oracle sets it) and every body meshed together at 1/40 of the part's
/// diagonal, with triangles (`tri3`) or all quadrilaterals (`quad4`, #1382). The columns and the
/// fixture give the reply's quality (`fieldcraft_mesh::shell::shell_quality`): element counts,
/// corner angles, and for quadrilaterals the scaled Jacobian, warp, η and d4; τ; and the mesh's
/// area against SolidCraft's. This is the baseline the quadrilateral methods of #1353 are
/// measured against.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Shell {
    Tri3,
    Quad4,
}

/// The measures a shell stage freezes: key, pointer into `mesh.shell`'s reply, and whether it
/// is a count. A real the reply gives as null (no quadrilaterals) is not frozen.
const SHELL_VALUES: &[(&str, &str, bool)] = &[
    ("elements", "/elements", true),
    ("nodes", "/nodes", true),
    ("quads", "/quads", true),
    ("triangles", "/triangles", true),
    ("interior_vertices", "/quality/interior_vertices", true),
    ("regular_vertices", "/quality/regular_vertices", true),
    ("angle_min_deg", "/quality/corner_angle/min", false),
    ("angle_p5_deg", "/quality/corner_angle/p5", false),
    ("angle_p95_deg", "/quality/corner_angle/p95", false),
    ("angle_max_deg", "/quality/corner_angle/max", false),
    ("efficiency", "/quality/efficiency", false),
    ("scaled_jacobian_min", "/quality/scaled_jacobian/min", false),
    ("scaled_jacobian_mean", "/quality/scaled_jacobian/mean", false),
    ("warp_p95_deg", "/quality/warp/p95", false),
    ("warp_max_deg", "/quality/warp/max", false),
    ("eta_min", "/quality/eta/min", false),
    ("eta_mean", "/quality/eta/mean", false),
    ("d4", "/quality/d4", false),
];

impl Shell {
    fn kind(self) -> &'static str {
        match self {
            Shell::Tri3 => "tri3",
            Shell::Quad4 => "quad4",
        }
    }

    /// `mesh.shell`'s reply on the part, and the mesh's area against SolidCraft's.
    fn mesh(self, l: &Loaded) -> Result<(Value, f64), Failure> {
        let mut s = Session::default();
        s.design = Some(std::sync::Arc::new(l.design.clone()));
        let engine = |e: fieldcraft_engine::EngineError| Failure::new("mesh.shell failed", e.to_string());
        let reply = s.execute("mesh.shell", &json!({"size": SHELL_RELATIVE_SIZE * l.diagonal, "kind": self.kind()})).map_err(engine)?;
        // In the session's display units, millimetres as SolidCraft's measures.
        let meshed = s.execute("mesh.quality", &json!({"bins": 1})).map_err(engine)?["area"].as_f64().unwrap_or(f64::NAN);
        let measured: f64 = l.measures.iter().map(|m| m.area).sum();
        Ok((reply, if measured > 0.0 { (meshed - measured) / measured } else { f64::NAN }))
    }
}

impl Stage for Shell {
    fn name(&self) -> &'static str {
        match self {
            Shell::Tri3 => "shell_tri3",
            Shell::Quad4 => "shell_quad4",
        }
    }

    fn headers(&self) -> &'static [&'static str] {
        match self {
            Shell::Tri3 => &["tri3 quads / tris", "tri3 angle min–max °", "tri3 angle p5–p95 °", "tri3 τ", "tri3 area diff", "tri3 ms"],
            Shell::Quad4 => &[
                "quad4 quads / tris",
                "quad4 angle min–max °",
                "quad4 angle p5–p95 °",
                "quad4 SJ min / mean",
                "quad4 warp p95 / max °",
                "quad4 η min / mean",
                "quad4 d4",
                "quad4 τ",
                "quad4 area diff",
                "quad4 ms",
            ],
        }
    }

    fn surfaces(&self) -> bool {
        true
    }

    fn run(&self, l: &Loaded) -> Result<Outcome, Failure> {
        let start = Instant::now();
        let (r, area) = self.mesh(l)?;
        let ms = elapsed_ms(start);
        let mut values: Vec<(&'static str, Metric)> = SHELL_VALUES
            .iter()
            .filter_map(|&(key, pointer, count)| {
                let v = r.pointer(pointer);
                let metric = if count {
                    Metric::Count(v.and_then(Value::as_u64).and_then(|n| usize::try_from(n).ok()).unwrap_or(0))
                } else {
                    Metric::Real(v.and_then(Value::as_f64)?)
                };
                Some((key, metric))
            })
            .collect();
        values.push(("area_vs_solidcraft", Metric::Relative(area)));
        let get = |key: &str| values.iter().find(|(k, _)| *k == key).map(|(_, m)| m.value());
        // Two measures in one cell, or a dash when the mesh has none.
        let two = |a: &str, b: &str, sep: &str, digits: usize| match (get(a), get(b)) {
            (Some(a), Some(b)) => format!("{a:.digits$}{sep}{b:.digits$}"),
            _ => "–".into(),
        };
        let three = |k: &str| get(k).map_or("–".into(), |x| format!("{x:.3}"));
        let mut cells =
            vec![two("quads", "triangles", " / ", 0), two("angle_min_deg", "angle_max_deg", "–", 1), two("angle_p5_deg", "angle_p95_deg", "–", 1)];
        if *self == Shell::Quad4 {
            cells.extend([
                two("scaled_jacobian_min", "scaled_jacobian_mean", " / ", 3),
                two("warp_p95_deg", "warp_max_deg", " / ", 1),
                two("eta_min", "eta_mean", " / ", 3),
                three("d4"),
            ]);
        }
        cells.extend([three("efficiency"), format!("{area:.1e}"), format!("{ms:.0}")]);
        Ok(Outcome::ok(cells, values))
    }
}

fn load(part: &Part) -> Result<(Loaded<'_>, f64), Failure> {
    let start = Instant::now();
    let design = corpus::load(part).map_err(|e| Failure::new("geometry", e.to_string()))?;
    if let Some(e) = design.errors.first() {
        return Err(Failure::new("feature failed", format!("feature {} failed: {}", e.feature, e.message)));
    }
    let measures = design
        .bodies
        .iter()
        .map(|b| b.measure().map_err(|e| Failure::geometry(&format!("measure {}", b.name), &e)))
        .collect::<Result<Vec<_>, _>>()?;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for m in &measures {
        for i in 0..3 {
            lo[i] = lo[i].min(m.bbox_min[i]);
            hi[i] = hi[i].max(m.bbox_max[i]);
        }
    }
    let diagonal = (0..3).map(|i| (hi[i] - lo[i]).powi(2)).sum::<f64>().sqrt();
    let tolerance = RELATIVE_TOLERANCE * if diagonal.is_finite() && diagonal > 0.0 { diagonal } else { 1.0 };
    let surfaces = design
        .bodies
        .iter()
        .map(|b| b.tessellate(tolerance).map_err(|e| Failure::geometry(&format!("tessellate {}", b.name), &e)))
        .collect::<Result<Vec<_>, _>>()?;
    let ms = elapsed_ms(start);
    Ok((Loaded { part, design, measures, surfaces, tolerance, diagonal }, ms))
}

/// A failed part or stage: the error, then blanks to fill `width` cells.
fn error_cells(e: &str, width: usize) -> impl Iterator<Item = String> {
    std::iter::once(format!("error: {e}")).chain(std::iter::repeat_n(String::new(), width.saturating_sub(1)))
}

/// One part's run: its table row, what its fixture freezes, and the validity of its tet meshes.
pub struct PartRun {
    pub row: Vec<String>,
    pub results: Results,
    pub validity: validity::Report,
}

/// The part columns of the table, before the stages'.
const PART_COLUMNS: &[&str] = &["part", "categories", "bodies", "faces", "triangles", "tol. mm", "build ms"];
/// The fixture's key for building and tessellating the part.
const BUILD: &str = "build";

/// Build, tessellate and mesh one part through every stage.
fn run_part(part: &Part, stages: &[Box<dyn Stage>]) -> PartRun {
    let stages = stages_for(stages, part);
    let mut row = vec![part.name.clone(), part.categories.join(", ")];
    let mut results = Results::default();
    let mut checked = validity::Report::default();
    let width: usize = PART_COLUMNS.len() + stages.iter().map(|s| s.headers().len()).sum::<usize>();
    let (l, ms) = match load(part) {
        Ok(loaded) => loaded,
        Err(f) => {
            results.stages.insert(BUILD.into(), format!("error: {}", f.kind));
            results.stages.extend(stages.iter().map(|s| (s.name().to_string(), "not run".to_string())));
            row.extend(error_cells(&f.message, width - row.len()));
            return PartRun { row, results, validity: checked };
        }
    };
    let faces: usize = l.measures.iter().map(|m| m.faces).sum();
    let triangles: usize = l.surfaces.iter().map(|s| s.triangles.len()).sum();
    results.stages.insert(BUILD.into(), "ok".into());
    for (k, n) in [("bodies", l.design.bodies.len()), ("faces", faces), ("triangles", triangles)] {
        results.values.insert(format!("{BUILD}.{k}"), Metric::Count(n));
    }
    row.extend([l.design.bodies.len().to_string(), faces.to_string(), triangles.to_string(), format!("{:.3}", l.tolerance), format!("{ms:.0}")]);
    for s in &stages {
        let width = s.headers().len();
        eprintln!("DIAG part {} stage {} start", part.name, s.name());
        match s.run(&l) {
            Ok(o) if o.cells.len() == width => {
                results.stages.insert(s.name().into(), o.status);
                results.values.extend(o.values.into_iter().map(|(k, m)| (format!("{}.{k}", s.name()), m)));
                if let Some(v) = o.validity {
                    checked.absorb(s.name(), v);
                }
                row.extend(o.cells);
            }
            Ok(o) => {
                let e = format!("stage gave {} cells for {width} columns", o.cells.len());
                results.stages.insert(s.name().into(), format!("error: {e}"));
                row.extend(error_cells(&e, width));
            }
            Err(f) => {
                results.stages.insert(s.name().into(), format!("error: {}", f.kind));
                row.extend(error_cells(&f.message, width));
            }
        }
    }
    PartRun { row, results, validity: checked }
}

/// Options of one corpus run.
#[derive(Debug, Clone, Default)]
pub struct Options {
    /// Run only these parts (all when empty).
    pub parts: Vec<String>,
    /// Rewrite the fixtures of these parts (`all` for every part run).
    pub bless: Vec<String>,
    /// Write [`FILE`] (only after a run of every part).
    pub write: bool,
    /// Parts meshed at once (the meshers are mostly sequential); 0 or 1 runs them one after
    /// another, which keeps the table's times those of a part alone.
    pub jobs: usize,
}

/// Run every part through the stages, `jobs` parts at a time, the results in the parts' order.
/// Each worker thread has its own stages; a part's results do not depend on which thread ran it.
fn run_parts(parts: &[Part], jobs: usize) -> Vec<PartRun> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let done: std::sync::Mutex<Vec<(usize, PartRun)>> = std::sync::Mutex::new(Vec::with_capacity(parts.len()));
    std::thread::scope(|scope| {
        for _ in 0..jobs.clamp(1, parts.len().max(1)) {
            scope.spawn(|| {
                let stages = stages();
                loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(part) = parts.get(i) else { break };
                    let start = Instant::now();
                    let run = run_part(part, &stages);
                    eprintln!("corpus: {} ({:.1} s)", part.name, start.elapsed().as_secs_f64());
                    if let Ok(mut d) = done.lock() {
                        d.push((i, run));
                    }
                }
            });
        }
    });
    let mut done = done.into_inner().unwrap_or_default();
    done.sort_by_key(|(i, _)| *i);
    done.into_iter().map(|(_, run)| run).collect()
}

/// Run the corpus under the workspace `root`: print the table, check every part against its
/// fixture (or rewrite the fixtures named by `bless`) and check every tet mesh's validity; with
/// `write` (and every part) write [`FILE`]. Fails when a part's results moved from its fixture,
/// a part has no fixture, a fixture names no part, or a tet mesh breaks a validity invariant (a
/// blessed fixture never hides that).
pub fn run(root: &Path, options: &Options) -> Result<(), String> {
    let corpus_dir = root.join("tests").join("corpus");
    let mut parts = corpus::read_recipes(&corpus_dir).map_err(|e| e.to_string())?;
    parts.extend(corpus::analytic_parts());
    for want in options.parts.iter().chain(options.bless.iter().filter(|b| *b != "all")) {
        if !parts.iter().any(|p| p.name == *want) {
            return Err(format!("no corpus part named `{want}`"));
        }
    }
    let every = options.parts.is_empty();
    if !every {
        parts.retain(|p| options.parts.contains(&p.name));
    }
    let all = stages();
    let header = |surface: bool| -> Vec<&'static str> {
        let mut h = PART_COLUMNS.to_vec();
        for s in stages_of(&all, surface) {
            h.extend_from_slice(s.headers());
        }
        h
    };
    let runs = run_parts(&parts, options.jobs);
    if runs.len() != parts.len() {
        return Err(format!("corpus: {} of {} parts ran", runs.len(), parts.len()));
    }
    // Solid parts' rows, then the midsurface parts'.
    let (mut rows, mut shell_rows): (Vec<Vec<String>>, Vec<Vec<String>>) = (Vec::new(), Vec::new());
    let mut problems = Vec::new();
    let platform = fixture::platform();
    for (part, run) in parts.iter().zip(runs) {
        let path = fixture::path(&corpus_dir, &part.name);
        let old = fixture::read(&path)?;
        if options.bless.iter().any(|b| *b == part.name || b == "all") {
            match Fixture::bless(old.as_ref(), &run.results, &platform) {
                None => eprintln!("corpus: {}: unchanged on {platform}", part.name),
                Some(new) => {
                    if let Some(dir) = path.parent() {
                        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
                    }
                    std::fs::write(&path, fixture::render(&new)?).map_err(|e| format!("{}: {e}", path.display()))?;
                    let dropped: Vec<&String> = old.iter().flat_map(|o| o.platforms.keys()).filter(|p| !new.platforms.contains_key(*p)).collect();
                    let dropped =
                        if dropped.is_empty() { String::new() } else { format!("; the results of {dropped:?} are stale now: bless it there too") };
                    eprintln!("corpus: {}: blessed on {platform}{dropped}", part.name);
                }
            }
        } else {
            match old {
                None => problems.push(format!("{}: no fixture; bless the part (`cargo xtask corpus --bless {}`)", part.name, part.name)),
                Some(f) => {
                    let moved = fixture::compare(&run.results, &f.expected(&platform));
                    // A fixture without this platform's results may differ by platform alone.
                    let hint = if !moved.is_empty() && !f.platforms.contains_key(&platform) {
                        let on: Vec<&String> = f.platforms.keys().collect();
                        format!(" (blessed on {on:?} only: if {platform} differs by platform alone, bless it here to record that)")
                    } else {
                        String::new()
                    };
                    problems.extend(moved.into_iter().map(|p| format!("{}: {p}{hint}", part.name)));
                }
            }
        }
        if !run.validity.is_valid() {
            problems.push(format!("{}: invalid tet mesh: {}", part.name, run.validity.summary()));
        }
        if part.is_surface() { shell_rows.push(run.row) } else { rows.push(run.row) }
    }
    if every {
        problems.extend(stale_fixtures(&corpus_dir, &parts)?);
    }
    let table = markdown_table(&header(false), &rows);
    let shell_table = markdown_table(&header(true), &shell_rows);
    println!("{table}\n{shell_table}");
    if options.write && every {
        let path = root.join(FILE);
        std::fs::write(&path, document(&table, &shell_table, &parts)).map_err(|e| format!("{}: {e}", path.display()))?;
        println!("corpus: wrote {FILE}");
    }
    if problems.is_empty() { Ok(()) } else { Err(format!("corpus: {} problem(s):\n  {}", problems.len(), problems.join("\n  "))) }
}

/// Fixtures under `dir` whose part is gone.
fn stale_fixtures(dir: &Path, parts: &[Part]) -> Result<Vec<String>, String> {
    let rd = std::fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let mut stale: Vec<String> = rd
        .flatten()
        .filter(|e| e.path().join("fixture.json").is_file())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|name| !parts.iter().any(|p| p.name == *name))
        .map(|name| format!("{name}: a fixture for no corpus part; remove tests/corpus/{name}/fixture.json"))
        .collect();
    stale.sort();
    Ok(stale)
}

fn markdown_table(header: &[&str], rows: &[Vec<String>]) -> String {
    let mut s = format!("| {} |\n|{}\n", header.join(" | "), "---|".repeat(header.len()));
    for r in rows {
        let _ = writeln!(s, "| {} |", r.iter().map(|c| c.replace('|', "\\|")).collect::<Vec<_>>().join(" | "));
    }
    s
}

/// The head of [`FILE`], before the results table.
const HEADER: &str = r#"# Meshing test corpus

Generated by `cargo xtask corpus`; do not edit. The parts are our own: SolidCraft recipes in
`tests/corpus/<name>/recipe.json` and analytic shapes generated in code
(`crates/testkit/src/corpus.rs`). Each run rebuilds every part, tessellates it at a chordal
tolerance of 1e-3 of its bounding-box diagonal and runs every stage of its kind on it: the
volume meshers on solids, `mesh.shell` on midsurface parts (Shell meshes, below). Times are wall
clock on the machine that ran it; every other column is deterministic on one platform.

## Regression gate

Each part's results are frozen in `tests/corpus/<name>/fixture.json` (an analytic shape's
directory holds only its fixture), in the oracle's format (docs/verification.md):

- `stages`: every stage's outcome, compared exactly: `ok` (with the method, for the hex stage),
  `no: <kind>` when the mesher refuses the part (a limit of the method today, such as no
  structured hex method fitting) or `error: <kind>`. A part that starts or stops meshing is a
  change either way.
- `values`: the measures. Counts (tetrahedra, slivers, Steiner points, hexes, boundary vertices,
  genus) have a band of 0; reals (volumes, dihedral angles, radius ratios, scaled Jacobians) a
  band of 10⁻⁹ of their size plus 10⁻¹², and a relative difference (the enclosed volume against
  the exact one) 10⁻⁹. On one platform a run is deterministic bit for bit; the bands absorb only
  last-digit differences of the system maths library. Times are never frozen.
- `platforms`: each platform the fixture was blessed on, with what it measures differently.
  The tessellation of curved faces differs in its last bits between macOS aarch64 and Linux
  x86_64 (SolidCraft's tessellation calls the system maths library), and the tet mesher turns
  that into a different mesh: on curved parts the tetrahedron counts, the smallest dihedral
  angles and the octree's scaled Jacobians differ, by far more than a band could allow and
  still gate anything. That is a determinism bug (#115); until it is fixed each platform is
  checked against its own results, and a part whose `platforms` entries are empty measures the
  same on both. A fix for #115 empties them.

Every tet mesh of the quality stage is also checked on the test side
(`crates/testkit/src/validity.rs`), independently of the mesher's gate: every tetrahedron
positive; every face held by one tetrahedron (boundary) or two on opposite sides (inside); the
boundary faces a closed, consistently oriented 2-manifold without a pinched vertex; no
tetrahedron joined to the rest by a vertex or an edge only, and one face-connected piece per
solid; the mesher's list of boundary faces equal to the faces held once. The column `mesh
validity` shows the result.

`cargo xtask corpus` and the heavy test `corpus_matches_its_fixtures` (CI's heavy job, on Linux
x86_64) fail when a part moves from its fixture, has none, or breaks an invariant.

### Blessing

When a change moves a part on purpose, bless it and say in the pull request what moved and why
that is right (more tetrahedra from a finer size field, a part that now meshes with the hex
sweep). A part that stops meshing or meshes worse is a regression until shown otherwise. A
broken invariant is a bug, never a fixture value: blessing does not hide it, and the run fails
until the mesher is fixed.

Bless on both platforms, Linux x86_64 and macOS aarch64, with the `Corpus bless` workflow
(`.github/workflows/corpus-bless.yml`): Linux on the runner and toolchain of CI's heavy job, macOS
on the runner of the release's macOS oracle job (`macos-15`). It runs
`cargo run --release -p fieldcraft-testkit --bin corpus -- --bless <name> --jobs N --no-write` on
the branch (`--no-write`: this page keeps its times), lists what moved in the run's summary and
uploads the fixtures that changed as the artifact `corpus-fixtures-<platform>`; it pushes nothing.
Copy them into the worktree, fold them into the commit that moved the parts and push, then run the
other platform the same way (each run blesses on top of the fixtures on the branch):

```
gh workflow run corpus-bless.yml -R tangency-labs/fieldcraft --ref <branch> -f parts='<name> <name>' -f platform=linux-x86_64  # or all; or macos-aarch64; -f jobs=4
gh run list -R tangency-labs/fieldcraft --workflow corpus-bless.yml --branch <branch> --limit 1
gh run download <run-id> -R tangency-labs/fieldcraft -n corpus-fixtures-<platform> -D <dir>
cp -R <dir>/tests/corpus/. tests/corpus/
```

On a Mac, `cargo xtask corpus --bless <name>` (or `--bless all`; `--jobs 4` meshes four parts at
once) blesses locally as well; it also rewrites this page's times.

The run fails, after uploading what it blessed, when a part it did not bless moved or a tet mesh
broke an invariant. A run that changed nothing uploads no artifact: the parts measure on that
platform what their fixtures record.

A bless on a platform the fixture already records rewrites the fixture from that platform alone
when its results moved (the other platforms' results are stale then, and the run there fails
until it is blessed there too); a bless on a platform the fixture does not record yet adds what
it measures differently. Blessing a part whose results did not move changes nothing.

## Results

"#;

/// The head of [`FILE`]'s second table: the midsurface parts and the shell stages.
const SHELL_HEADER: &str = r#"
### Shell meshes

The midsurface parts (category `midsurface`: surface bodies, open by design) are meshed by
`mesh.shell` instead of the volume meshers, through the engine as a person's design is (#1397):
every body at once at 1/40 of the part's diagonal, with triangles (`tri3`) and with all
quadrilaterals (`quad4`). The columns are the reply's measures of the finished mesh: element
counts; the corner angles (smallest–largest, and the 5th–95th percentiles); for quadrilaterals
the smallest and mean corner scaled Jacobian, the warp (95th percentile and largest; Robinson
1987), η (1 − the worst corner's distance from 90° over 90°, smallest and mean; Blossom-Quad
2012) and d4 (the share of interior vertices with exactly four quadrilaterals); τ, the size
efficiency of Blossom-Quad's eq. 2 (1 when every edge has the target size); and the mesh's area
against SolidCraft's. They are frozen as the baseline the quadrilateral methods of #1353 are
measured against.

"#;

fn document(table: &str, shell_table: &str, parts: &[Part]) -> String {
    let mut s = String::from(HEADER);
    s.push_str(table);
    s.push_str(SHELL_HEADER);
    s.push_str(shell_table);
    s.push_str("\n## Categories\n\n| category | stresses | parts |\n|---|---|---|\n");
    for (c, what) in CATEGORIES {
        let n = parts.iter().filter(|p| p.categories.iter().any(|x| x == c)).count();
        let _ = writeln!(s, "| {c} | {what} | {n} |");
    }
    s.push_str("\n## Parts\n\n");
    for p in parts {
        let _ = writeln!(s, "- `{}`: {}", p.name, p.description);
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thin_ribs_structured_hex() {
        use fieldcraft_mesh::hex::HexMethod;
        use std::collections::BTreeSet;

        let part = corpus::read_recipe(&corpus::corpus_dir().join("thin-ribs")).unwrap();
        let (loaded, _) = load(&part).unwrap();
        let [body] = loaded.design.bodies.as_slice() else { panic!("expected one body") };
        let surface = hex_surface(&loaded.surfaces[0]).unwrap();
        let faces: Vec<_> = body.face_surfaces().unwrap().into_iter().map(|f| f.map(analytic)).collect();
        let size = UniformSize(HEX_RELATIVE_SIZE * loaded.diagonal);
        let tags: BTreeSet<_> = surface.tri_face().iter().copied().collect();
        let mut method = HexMethod::Auto;
        for quadratic in [false, true] {
            let opts = HexOptions { method, chordal_tolerance: loaded.tolerance, quadratic, ..HexOptions::default() };
            let mesh = hex_mesh(&surface, &faces, &size, &opts).unwrap();
            method = mesh.report.method;
            assert_eq!(method.name(), "extrude");
            assert!(mesh.report.gate.passed());
            assert!(mesh.report.min_scaled_jacobian >= 0.2, "{:?}", mesh.report);
            assert!(mesh.report.mean_scaled_jacobian >= 0.3135, "{:?}", mesh.report);
            assert!((mesh.report.volume - part.volume.unwrap()).abs() <= 1e-9 * mesh.report.surface_volume);
            assert_eq!(mesh.boundary.iter().map(|b| b.brep_face).collect::<BTreeSet<_>>(), tags);
            for face in &mesh.boundary {
                let Some(Surface::Plane { point, normal }) = faces[face.brep_face as usize] else {
                    panic!("expected a planar B-rep face");
                };
                let element = mesh.element(face.element as usize).unwrap();
                for &local in mesh.kind.faces()[face.face as usize - 1] {
                    let node = mesh.nodes[element[local] as usize];
                    let distance: f64 = (0..3).map(|i| (node[i] - point[i]) * normal[i]).sum();
                    assert!(distance.abs() <= 1e-9 * loaded.diagonal, "{face:?}: {node:?} is off its plane");
                }
            }
            let repeat = hex_mesh(&surface, &faces, &size, &opts).unwrap();
            assert_eq!(mesh.connectivity, repeat.connectivity);
            assert_eq!(mesh.boundary, repeat.boundary);
            assert!(mesh.nodes.iter().flatten().map(|x| x.to_bits()).eq(repeat.nodes.iter().flatten().map(|x| x.to_bits())));
        }
    }

    /// The analytic shapes come out of boundary preparation valid, with their genus.
    #[test]
    fn analytic_parts_are_valid_boundaries() {
        let expected =
            [("analytic-sphere", "0"), ("analytic-torus", "1"), ("analytic-cylinder", "0"), ("analytic-pipe", "1"), ("analytic-plate-hole", "1")];
        let parts = corpus::analytic_parts();
        for (name, genus) in expected {
            let part = parts.iter().find(|p| p.name == name).unwrap();
            let (loaded, _) = load(part).unwrap();
            let cells = BoundaryCheck.run(&loaded).unwrap().cells;
            assert_eq!(cells[1], genus, "{name}: {cells:?}");
        }
    }

    /// The Scordelis–Lo roof is a midsurface part: it runs the shell stages only, and a solid part
    /// none of them. Both kinds mesh it through the engine: all triangles, then all
    /// quadrilaterals with most interior vertices regular, the area within the tessellation's
    /// chord of SolidCraft's, and every column filled.
    #[test]
    fn shell_stages_mesh_the_roof() {
        let part = corpus::read_recipe(&corpus::corpus_dir().join("shell-scordelis-lo-roof")).unwrap();
        assert!(part.is_surface());
        let all = stages();
        let names: Vec<&str> = stages_for(&all, &part).iter().map(|s| s.name()).collect();
        assert_eq!(names, ["shell_tri3", "shell_quad4"]);
        let solid = corpus::read_recipe(&corpus::corpus_dir().join("thin-wall-enclosure")).unwrap();
        assert!(stages_for(&all, &solid).iter().all(|s| !s.surfaces()));

        let (loaded, _) = load(&part).unwrap();
        for stage in [Shell::Tri3, Shell::Quad4] {
            let o = stage.run(&loaded).unwrap_or_else(|e| panic!("{}: {}", stage.kind(), e.message));
            assert_eq!(o.cells.len(), stage.headers().len(), "{:?}", o.cells);
            assert!(o.cells.iter().all(|c| !c.is_empty()), "{:?}", o.cells);
            let value = |k: &str| o.values.iter().find(|(key, _)| *key == k).map(|(_, m)| m.value());
            let (quads, triangles) = (value("quads").unwrap(), value("triangles").unwrap());
            match stage {
                Shell::Tri3 => assert!(quads == 0.0 && triangles > 100.0 && value("d4").is_none(), "{:?}", o.values),
                Shell::Quad4 => {
                    assert!(quads > 100.0 && triangles == 0.0, "{:?}", o.values);
                    assert!(value("d4").unwrap() > 0.5 && value("scaled_jacobian_min").unwrap() > 0.0, "{:?}", o.values);
                }
            }
            assert!(value("area_vs_solidcraft").unwrap().abs() < 1e-3, "{:?}", o.values);
            assert!(value("efficiency").unwrap() > 0.7, "{:?}", o.values);
        }
    }

    #[test]
    fn loft_transition_has_good_hex8_and_hex20_jacobians() {
        let part = corpus::read_recipe(&corpus::corpus_dir().join("loft-transition")).unwrap();
        let (loaded, _) = load(&part).unwrap();
        let result = StructuredHex.run(&loaded).unwrap();
        assert_eq!(result.status, "ok: sweep", "{:?}", result.cells);
        for metric in ["hex8_min_sj", "hex20_min_sj"] {
            let (_, value) = result.values.iter().find(|(name, _)| *name == metric).unwrap();
            assert!(value.value() >= 0.2, "{metric}: {}", value.value());
        }
    }

    #[test]
    fn loft_transition_reports_the_plain_sweep_fallback() {
        use fieldcraft_mesh::hex::HexMethod;

        let part = corpus::read_recipe(&corpus::corpus_dir().join("loft-transition")).unwrap();
        let (loaded, _) = load(&part).unwrap();
        let surface = hex_surface(&loaded.surfaces[0]).unwrap();
        let faces: Vec<_> = loaded.design.bodies[0].face_surfaces().unwrap().into_iter().map(|f| f.map(analytic)).collect();
        let opts = HexOptions { method: HexMethod::Sweep, chordal_tolerance: loaded.tolerance, ..HexOptions::default() };
        let size = HEX_RELATIVE_SIZE * loaded.diagonal;
        // Make the collar's inset too large while keeping all edge divisions unchanged.
        let field = |[x, y, _]: [f64; 3]| if x.hypot(y) < size { loaded.diagonal } else { size };
        let mesh = hex_mesh(&surface, &faces, &field, &opts).unwrap();
        assert!(mesh.report.gate.passed());
        let description = mesh.report.description.to_string();
        assert!(description.contains("used plain sweep because the O-grid collar was refused"), "{description}");
        assert!(description.contains("the mapped section could not take an O-grid collar"), "{description}");
    }

    /// The partitioned bracket's 30 cells mesh into one conforming hex mesh.
    #[test]
    fn partitioned_bracket_meshes_as_blocks() {
        let part = corpus::read_recipe(&corpus::corpus_dir().join("filleted-bracket-blocks")).unwrap();
        let (loaded, _) = load(&part).unwrap();
        assert_eq!(loaded.design.bodies.len(), 30);
        let cells = StructuredHex.run(&loaded).unwrap().cells;
        assert!(cells[0].starts_with("blocks (30 cells"), "{cells:?}");
        assert!(cells[2].parse::<f64>().unwrap() > 0.5, "{cells:?}");
    }

    /// The constrained Delaunay tetrahedralization passes the gate on parts that exercise each
    /// of its stages: cavities refilled by gift-wrapping, and a holed plate. The raw CDT is exact
    /// on its input, so its rounded tetrahedra pass the gate only when the input allows it: the
    /// bolted assembly's placed copy of the clamp (SolidCraft v0.40) has a cylinder side whose
    /// ruling ends differ by an ulp after the placement (x 71.97035241248260 against …261), so one
    /// quad of the strip folds inward by an ulp and the exact CDT fills it with a tetrahedron of
    /// zero rounded volume. The assembly, whose rounding also needs the few-ulp repair, is held
    /// to the full pipeline instead: no flat or inverted tetrahedron after improvement.
    #[test]
    fn cdt_meshes_corpus_parts() {
        let mut parts = corpus::parts().unwrap();
        parts.retain(|p| ["thin-wall-enclosure", "analytic-plate-hole"].contains(&p.name.as_str()));
        assert_eq!(parts.len(), 2);
        for part in &parts {
            let (loaded, _) = load(part).unwrap();
            let cells = TetCdt.run(&loaded).unwrap_or_else(|e| panic!("{}: {}", part.name, e.message)).cells;
            assert_eq!(cells[3], "pass", "{}: {cells:?}", part.name);
            assert!(cells[0].parse::<usize>().unwrap() > 0);
        }
        let mut parts = corpus::parts().unwrap();
        parts.retain(|p| p.name == "bolted-assembly");
        let (loaded, _) = load(&parts[0]).unwrap();
        let cdt = TetCdt.run(&loaded).unwrap_or_else(|e| panic!("bolted-assembly: {}", e.message)).cells;
        assert!(cdt[0].parse::<usize>().unwrap() > 0, "{cdt:?}");
        let q = TetQualityStage.run(&loaded).unwrap_or_else(|e| panic!("bolted-assembly: {}", e.message));
        assert_eq!(q.cells[5], "pass", "{:?}", q.cells);
        assert_eq!(q.validity.as_ref().map(validity::Report::total), Some(0), "{:?}", q.cells);
    }

    /// The corpus as a regression gate: every part's stages come out as its fixture froze them,
    /// within the bands, and every tet mesh keeps the validity invariants. A failure names what
    /// moved; docs/meshing/corpus.md says when a change is blessed (`cargo xtask corpus --bless`).
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
    fn corpus_matches_its_fixtures() {
        // A few parts at a time: the meshers are mostly sequential, and CI's heavy job runs the
        // other heavy tests beside this one.
        let jobs = std::thread::available_parallelism().map_or(1, |n| n.get()).min(4);
        if let Err(e) = run(&corpus::workspace_root(), &Options { jobs, ..Options::default() }) {
            panic!("{e}");
        }
    }

    /// The tet mesh of a SolidCraft part, as `mesh.tet.generate` makes it (tet10, default
    /// options): every coordinate's bits, the elements and the boundary faces with their faces' names.
    fn tet_fingerprint(part: &Part) -> Vec<u64> {
        let (l, _) = load(part).unwrap();
        let mut out = Vec::new();
        for (body, mesh) in l.design.bodies.iter().zip(&l.surfaces) {
            let (s, soup) = tet_surface(mesh).unwrap();
            let cdt = tetrahedralize(&s, &CdtOptions::default()).unwrap();
            let o = QualityOptions { order: fieldcraft_mesh::tet::Order::Quadratic, ..QualityOptions::default() };
            let mut m = quality_mesh(&s, &cdt, soup.analytic(&fieldcraft_engine::analytic_surfaces(body)), &o).unwrap();
            soup.restore_tags(&mut m);
            out.extend(m.points.iter().flatten().map(|c| c.to_bits()));
            out.extend(m.elements.iter().flatten().map(|&v| u64::from(v)));
            // A face by its persistent name: SolidCraft may number the faces differently each run.
            let faces = body.faces();
            let name = |f: u32| {
                faces
                    .get(f as usize)
                    .map_or(0, |x| x.name.bytes().fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)))
            };
            out.extend(m.boundary.iter().flat_map(|b| [u64::from(b.tet) << 8 | u64::from(b.opposite), name(b.face)]));
        }
        out
    }

    /// The same part gives the same tet mesh bit for bit on repeated runs and with 1 and 8
    /// threads (#115). SolidCraft lists the rounded box's faces in a different order from run to
    /// run; the mesher's canonical input order ([`CanonicalSoup`]) keeps the mesh the same.
    #[test]
    #[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
    fn tet_meshes_do_not_depend_on_the_run_or_the_thread_count() {
        let mut parts = corpus::parts().unwrap();
        parts.retain(|p| ["rounded-box", "filleted-bracket"].contains(&p.name.as_str()));
        assert_eq!(parts.len(), 2);
        for part in &parts {
            let one = fieldcraft_parallel::with_threads(1, || tet_fingerprint(part));
            let many = fieldcraft_parallel::with_threads(8, || tet_fingerprint(part));
            let again = fieldcraft_parallel::with_threads(1, || tet_fingerprint(part));
            assert!(!one.is_empty());
            let first = |a: &[u64], b: &[u64]| a.iter().zip(b).position(|(x, y)| x != y);
            assert!(
                one == many && one == again,
                "{}: the tet mesh changed between runs ({} / {} / {} words, first difference {:?} / {:?})",
                part.name,
                one.len(),
                many.len(),
                again.len(),
                first(&one, &many),
                first(&one, &again)
            );
        }
    }
}
