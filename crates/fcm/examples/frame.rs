//! The finite cell solver on a machined aerospace frame, with no volume mesh.
//!
//! `cargo run --release -p fieldcraft-fcm --example frame [cell_mm] [picture.png]`
//!
//! The part is `docs/recipes/fcm-frame/design.json`, a SolidCraft recipe of a pocketed aluminium
//! frame, 400 × 464 × 12 mm, whose outline, windows, holes and pockets follow a photograph of a
//! machined part. Every pocket is cut 4.5 mm deep from both faces, so the truss members, the beam
//! and the neck are I-sections: a 3 mm web between full-depth flanges, with a full-depth rim around
//! every bore. It is the kind of part a body-fitted mesher struggles with: 3 mm webs, flanges a few
//! millimetres wide, small holes next to large ones, short edges where the traced outline turns.
//! The grid only asks whether a point is inside.
//!
//! The step: the frame stands on its bottom bar, whose underside is clamped; 4 kN act down (−y) on the bore
//! of the 36 mm hole at the right end of the beam, and 1.5 kN act sideways (−x) on the bore of the
//! 14 mm hole high in the neck. Aluminium 7075-T6: E = 71.7 GPa, ν = 0.33, ρ = 2810 kg/m³ (ASM Aerospace
//! Specification Metals, *Aluminum 7075-T6; 7075-T651*, the handbook's typical values). The units
//! are millimetre, newton and megapascal, the design's.
//!
//! The step is solved at degree 2 and then 3 on the same grid. There is no closed form for this
//! part, so what the example reports is what can be checked: that the reactions balance the
//! loads (equilibrium), and how much the degree-3 solution moved from the degree-2 one in strain
//! energy and in peak von Mises stress (the p-extension's convergence indicator,
//! `Solution::change_from`). The peak is read at the vertices of the surface. With a second
//! argument the example draws the degree-3 result to that PNG: the deformed frame (the largest
//! displacement magnified to 4 % of the part's size) in ten bands of von Mises stress up to the 99th percentile of the surface's stress (at most
//! the alloy's typical yield strength, 503 MPa, from the same ASM sheet), with anything above it
//! in magenta.
//!
//! What it shows on 6 mm cells (Apple M4 Max): 113 k unknowns at degree 2 in about a second and
//! 347 k at degree 3 in about five, the reactions equal to the loads, 0.13 mm of deflection at the
//! end of the beam, and the strain energy moved by 2 % from degree 2 to 3. The stress runs from
//! the loaded bore along the beam, which bends as a cantilever off the truss, to its root at the
//! foot of the neck. The peak, about 240 MPa (half the yield strength), sits on the rim of the
//! loaded bore and moves by under 4 %. A quadratic tetrahedral mesh of the same part (3 mm
//! elements, 771 k unknowns, FieldCraft's static solver, the same faces and loads) gives 244 MPa at
//! the beam's root and 241 MPa at the bore. Finer cells only around tight features is the local
//! refinement planned for the finite cell solver (#1044); finer cells everywhere run into the
//! solver's default limit on the stiffness's entries at degree 3.

use std::time::Instant;

use fieldcraft_fcm::{Load, Material, Options, Solution, Support, solve};
use fieldcraft_geometry::{open_design, script_design};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_render::contour::{Bands, banded, bands_color};
use fieldcraft_render::{Aabb3, Camera, Rgb, Scene, Vec3, render_png};
use fieldcraft_solver::Limits;

/// Aluminium 7075-T6 (N, mm, MPa, t/mm³).
const AL_7075_T6: Material = Material { young: 71_700.0, poisson: 0.33, density: 2.81e-9 };
/// Aluminium 7075-T6's typical tensile yield strength, MPa (the ASM sheet above).
const YIELD: f64 = 503.0;
/// The picture magnifies the displacement until the largest is this fraction of the part's size.
const SHOWN_DEFLECTION: f64 = 0.04;
/// The picture's colour scale, low to high stress, and the colour above yield.
const STOPS: [Rgb; 5] = [Rgb(40, 70, 200), Rgb(40, 190, 230), Rgb(80, 200, 90), Rgb(240, 210, 50), Rgb(220, 50, 40)];
const OVER_YIELD: Rgb = Rgb(200, 40, 200);

/// The chordal tolerance of the boundary's tessellation, mm.
const TOLERANCE: f64 = 0.05;
/// The faces the frame stands on: those facing down (−y) within this height of its underside, mm.
const UNDERSIDE: f64 = 12.0;
/// A point on each loaded face, at mid-thickness: the bore of the beam's end hole (centre
/// (345.0, 289.9), diameter 36.3) and the bore of the neck's hole (centre (44.4, 396.7),
/// diameter 14.1).
const BEAM_HOLE: [f64; 3] = [363.1, 289.9, 6.0];
const NECK_HOLE: [f64; 3] = [51.5, 396.7, 6.0];
/// Where the deflection is read: in the rim on the beam side of the end hole.
const BESIDE_BEAM_HOLE: [f64; 3] = [324.3, 289.9, 6.0];

/// The face of `surface` whose triangle has its centroid nearest `near`.
fn face_near(surface: &BoundarySurface, near: [f64; 3]) -> Option<u32> {
    let distance = |t: &[u32; 3]| {
        let c = [0, 1, 2].map(|k| t.iter().map(|&v| surface.points()[v as usize][k]).sum::<f64>() / 3.0);
        (0..3).map(|k| (c[k] - near[k]).powi(2)).sum::<f64>()
    };
    surface.triangles().iter().zip(surface.tri_face()).min_by(|a, b| distance(a.0).total_cmp(&distance(b.0))).map(|(_, tag)| *tag)
}

/// Draw `solution` on `surface` to a PNG at `path`: the deformed surface in bands of von Mises.
fn picture(surface: &BoundarySurface, solution: &Solution, path: &str) -> Result<(), Box<dyn std::error::Error>> {
    let fields: Vec<Option<([f64; 3], [f64; 3], f64)>> =
        surface.points().iter().map(|&p| Some((p, solution.displacement(p)?, solution.von_mises(p)?))).collect();
    let mut size = Aabb3::EMPTY;
    surface.points().iter().for_each(|p| size.add(Vec3::new(p[0], p[1], p[2])));
    let largest = fields.iter().flatten().map(|f| f.1.iter().map(|u| u * u).sum::<f64>().sqrt()).fold(0.0, f64::max);
    let magnify = if largest > 0.0 { SHOWN_DEFLECTION * size.diagonal() / largest } else { 0.0 };
    let moved: Vec<Option<(Vec3, f64)>> =
        fields.iter().map(|f| f.map(|(p, u, s)| (Vec3::new(p[0] + magnify * u[0], p[1] + magnify * u[1], p[2] + magnify * u[2]), s))).collect();
    let mut stress: Vec<f64> = moved.iter().flatten().map(|m| m.1).collect();
    stress.sort_unstable_by(f64::total_cmp);
    let peak = stress.last().copied().unwrap_or(0.0);
    // The top of the scale: the 99th percentile of the surface's stress, so a singular corner does
    // not wash the rest of the field into the bottom band; above it is drawn in the over colour.
    let top = stress.get(stress.len() * 99 / 100).copied().unwrap_or(peak).min(YIELD);
    let bands = Bands::clamped(0.0, peak, None, Some(top), 10);
    let color = |band: Option<u32>| band.map_or(Rgb(128, 128, 128), |k| bands_color(&STOPS, OVER_YIELD, &bands, k));
    let mut scene = Scene { background: Some((Rgb(250, 251, 253), Rgb(214, 220, 230))), ..Scene::default() };
    let mut bounds = Aabb3::EMPTY;
    for t in surface.triangles() {
        let corner = |k: usize| t.get(k).and_then(|&v| moved.get(v as usize).copied().flatten());
        let (Some(a), Some(b), Some(c)) = (corner(0), corner(1), corner(2)) else { continue };
        let Some(normal) = (b.0 - a.0).cross(c.0 - a.0).normalized() else { continue };
        banded([a.0, b.0, c.0], [a.1, b.1, c.1], normal, &bands, &color, &mut scene.tris);
        [a.0, b.0, c.0].into_iter().for_each(|p| bounds.add(p));
    }
    scene.radius = bounds.diagonal();
    let (w, h) = (1600, 1500);
    let mut camera = Camera { target: bounds.center(), yaw: -0.35, pitch: 1.05, ..Camera::default() };
    camera.fit_about(&bounds, w as f64 / h as f64);
    std::fs::write(path, render_png(&scene, &camera, w, h)?)?;
    println!(
        "picture: {path} (displacement ×{magnify:.0}; ten bands of von Mises from 0 to {top:.0} MPa, the surface's 99th percentile, magenta above)"
    );
    Ok(())
}

/// The faces of `surface` facing down (normal within 25° of −y) that reach within `height` of its
/// lowest point: the underside of the frame's bottom bar, in its straight runs.
fn underside(surface: &BoundarySurface, height: f64) -> Vec<u32> {
    let points = surface.points();
    let low = points.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min);
    let mut faces: Vec<u32> = surface
        .triangles()
        .iter()
        .zip(surface.tri_face())
        .filter_map(|(t, &face)| {
            let [a, b, c] = t.map(|v| points.get(v as usize).copied().unwrap_or([f64::NAN; 3]));
            let e = |p: [f64; 3]| [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
            let (u, v) = (e(b), e(c));
            let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
            let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            let down = len > 0.0 && n[1] / len < -(25f64.to_radians().cos());
            (down && a[1].min(b[1]).min(c[1]) < low + height).then_some(face)
        })
        .collect();
    faces.sort_unstable();
    faces.dedup();
    faces
}

fn run(surface: &BoundarySurface, supports: &[Support], loads: &[Load], cell: f64, degree: usize) -> Result<Solution, fieldcraft_fcm::Error> {
    let started = Instant::now();
    let solution = solve(surface, &AL_7075_T6, supports, loads, &Options { degree, ..Options::new(cell) }, &Limits::default())?;
    let s = &solution.stats;
    println!(
        "degree {degree}: {} unknowns, {} cut and {} inside cells of {} × {} × {}; {:.1} s",
        s.unknowns,
        s.cut_cells,
        s.inside_cells,
        s.cells[0],
        s.cells[1],
        s.cells[2],
        started.elapsed().as_secs_f64()
    );
    Ok(solution)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cell: f64 = std::env::args().nth(1).map(|a| a.parse()).transpose()?.unwrap_or(6.0);

    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../docs/recipes/fcm-frame/design.json");
    let design = open_design(&script_design(&std::fs::read_to_string(path)?)?)?;
    let body = design.body("Frame").ok_or("the design has no body `Frame`")?;
    let mesh = body.tessellate(TOLERANCE)?;
    let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
    let surface = BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options)?;
    let face = |p: [f64; 3]| face_near(&surface, p).ok_or("the surface has no triangles");
    let (beam_hole, neck_hole) = (face(BEAM_HOLE)?, face(NECK_HOLE)?);
    let bottom = underside(&surface, UNDERSIDE);
    println!(
        "frame: {} boundary triangles at {TOLERANCE} mm, {} faces; grid of {cell} mm cells, no volume mesh",
        surface.triangles().len(),
        body.faces().len()
    );

    let supports: Vec<Support> = bottom.iter().map(|&face| Support { face, fixed: [true; 3], value: [0.0; 3] }).collect();
    let loads = [Load::Force { face: beam_hole, force: [0.0, -4000.0, 0.0] }, Load::Force { face: neck_hole, force: [-1500.0, 0.0, 0.0] }];
    let points: Vec<[f64; 3]> = surface.points().to_vec();

    let coarse = run(&surface, &supports, &loads, cell, 2)?;
    let fine = run(&surface, &supports, &loads, cell, 3)?;

    let reaction =
        fine.reactions.iter().filter(|r| bottom.contains(&r.face)).fold([0.0; 3], |s, r| [s[0] + r.force[0], s[1] + r.force[1], s[2] + r.force[2]]);
    println!(
        "reaction on the {} underside faces: [{:.1}, {:.1}, {:.1}] N (the loads sum to [-1500, -4000, 0] N)",
        bottom.len(),
        reaction[0],
        reaction[1],
        reaction[2]
    );
    let tip = fine.displacement(BESIDE_BEAM_HOLE).unwrap_or([f64::NAN; 3]);
    println!("deflection beside the beam's end hole: [{:.3}, {:.3}, {:.3}] mm", tip[0], tip[1], tip[2]);
    let (peak, at) = points.iter().filter_map(|p| fine.von_mises(*p).map(|v| (v, *p))).fold((0.0, [0.0; 3]), |m, v| if v.0 > m.0 { v } else { m });
    println!("peak von Mises on the surface: {peak:.1} MPa at ({:.1}, {:.1}, {:.1}) mm", at[0], at[1], at[2]);
    let change = fine.change_from(&coarse, &points);
    println!(
        "degree 2 → 3: strain energy {:+.2} %, peak von Mises {:+.2} %, largest local change {:.1} % of the peak, over {} points",
        100.0 * change.strain_energy,
        100.0 * change.peak_von_mises,
        100.0 * change.von_mises,
        change.points
    );
    if let Some(path) = std::env::args().nth(2) {
        picture(&surface, &fine, &path)?;
    }
    Ok(())
}
