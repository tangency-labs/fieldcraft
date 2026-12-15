//! The meshing test corpus on the grid: every part SolidCraft builds from `tests/corpus/*/recipe.json`
//! (thin walls, slivers, near-tangent faces, small features, lofts and splines), each body solved
//! under its own weight with its largest face clamped, with no volume mesh.
//!
//! None of these parts has a closed-form stress. What is asserted is what must hold for any
//! part: the solve finishes, the cells hold the volume the surface encloses ([`VOLUME`]), the
//! clamped face carries the weight (the reaction is density × gravity × volume, straight up, to
//! [`REACTION`], or [`REACTION_AT_GAPS`] with cells divided where gaps end), the strain energy
//! is positive and the displacement is finite everywhere on the surface. The change of the
//! strain energy from degree 2 to degree 3 on the same grid is printed as a measure of how far
//! degree 2 is from converged. Degree 3 is solved a second time with the cells divided once
//! where the surface is curved (`Options::refine`), and a third time with the cells divided
//! where gaps end as well (`Options::gaps`), which must hold the same. Where a cell holds
//! separate pieces of material (`Options::separate`: the fins of the heat sink, the ribs) the
//! line says how many cells do. The corpus has bodies of each kind, which is asserted: some
//! whose cells are divided where the surface is curved, some with more cells again where gaps
//! end, and some with cells of several pieces.
//!
//! The numbers are in the consistent set millimetre, newton, megapascal (and tonne).

use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::time::Instant;

use fieldcraft_fcm::{Load, Material, Options, Solution, Support, solve};
use fieldcraft_geometry::{open_design, script_design};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210_000.0, poisson: 0.3, density: 7.85e-9 };
const GRAVITY: f64 = 9810.0;
/// Cells along the longest side of a body.
const CELLS: f64 = 8.0;
/// The relative error of the volume a part may have. A cell integrated from its triangles is
/// exact to rounding (1e-12 over the corpus); one left to the octree of the default depth is not,
/// and with every cut cell left to it the corpus is within 1e-7.
const VOLUME: f64 = 1e-6;
/// The relative error of the reaction. Equilibrium holds for the discrete solution whatever the
/// grid, so this is the rounding of the solve (4e-12 at most over the corpus).
const REACTION: f64 = 1e-9;
/// The same with cells divided where gaps end. Some of them then hold a hundred-millionth of
/// their volume, as little as the fictitious stiffness is of the material's, and the
/// factorization loses digits there: 2e-8 on the bent tube with three levels at its gaps.
const REACTION_AT_GAPS: f64 = 1e-6;

struct Row {
    part: String,
    line: String,
    failed: bool,
}

/// Whether the part's recipe lists the `midsurface` corpus category.
fn is_midsurface(part: &std::path::Path) -> bool {
    let Ok(text) = std::fs::read_to_string(part.join("recipe.json")) else { return false };
    let Ok(recipe) = serde_json::from_str::<serde_json::Value>(&text) else { return false };
    recipe["corpus"]["categories"].as_array().is_some_and(|c| c.iter().any(|v| v == "midsurface"))
}

fn run(surface: &BoundarySurface, clamped: u32, cell: f64, degree: usize, refine: usize, gaps: usize) -> Result<(Solution, f64), String> {
    let supports = [Support { face: clamped, fixed: [true; 3], value: [0.0; 3] }];
    let loads = [Load::Gravity { acceleration: [0.0, 0.0, -GRAVITY] }];
    let options = Options { degree, refine, gaps, offset: [0.37, 0.21, 0.43], ..Options::new(cell) };
    let started = Instant::now();
    match catch_unwind(AssertUnwindSafe(|| solve(surface, &STEEL, &supports, &loads, &options, &Limits::default()))) {
        Ok(Ok(solution)) => Ok((solution, started.elapsed().as_secs_f64())),
        Ok(Err(e)) => Err(format!("{e}")),
        Err(_) => Err("PANIC".into()),
    }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn every_corpus_part_solves_under_its_own_weight() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus");
    // A part is a directory with a recipe. An entry that cannot be read fails the test: left
    // out, its part would pass unseen.
    let mut parts = Vec::new();
    for entry in std::fs::read_dir(&root).unwrap() {
        let entry = entry.unwrap();
        if entry.file_type().unwrap().is_dir() && entry.path().join("recipe.json").try_exists().unwrap() {
            parts.push(entry.path());
        }
    }
    parts.sort();
    // Surface-body parts (the `midsurface` category) have no volume to solve: the testkit's volume stages skip them too.
    let (surface_parts, parts): (Vec<_>, Vec<_>) = parts.into_iter().partition(|part| is_midsurface(part));
    let skipped: Vec<String> = surface_parts.iter().filter_map(|p| p.file_name().map(|n| n.to_string_lossy().into_owned())).collect();
    let mut rows: Vec<Row> = Vec::new();
    // The bodies with cells divided where the surface is curved, with more cells again where
    // gaps end, and with cells that hold separate pieces of material.
    let (mut curved, mut at_gaps, mut apart) = (0usize, 0usize, 0usize);
    for part in &parts {
        let name = part.file_name().unwrap().to_string_lossy().into_owned();
        let script = std::fs::read_to_string(part.join("recipe.json")).unwrap();
        let design = match script_design(&script).and_then(|bytes| open_design(&bytes)) {
            Ok(design) => design,
            Err(e) => {
                rows.push(Row { part: name, line: format!("the design does not build: {e}"), failed: true });
                continue;
            }
        };
        // A feature that does not build leaves bodies out or changes them: not the part.
        if !design.errors.is_empty() {
            rows.push(Row { part: name, line: format!("the design has features that do not build: {:?}", design.errors), failed: true });
            continue;
        }
        for body in &design.bodies {
            let label = if design.bodies.len() > 1 { format!("{name}/{}", body.name) } else { name.clone() };
            let measure = match body.measure() {
                Ok(measure) => measure,
                Err(e) => {
                    rows.push(Row { part: label, line: format!("no measure: {e}"), failed: true });
                    continue;
                }
            };
            let size = [0, 1, 2].map(|i| measure.bbox_max[i] - measure.bbox_min[i]);
            let longest = size[0].max(size[1]).max(size[2]);
            let diagonal = (size[0] * size[0] + size[1] * size[1] + size[2] * size[2]).sqrt();
            let surface = body.tessellate(diagonal / 2000.0).map_err(|e| e.to_string()).and_then(|mesh| {
                let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
                BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options).map_err(|e| e.to_string())
            });
            let surface = match surface {
                Ok(surface) => surface,
                Err(e) => {
                    rows.push(Row { part: label, line: format!("no boundary surface: {e}"), failed: true });
                    continue;
                }
            };
            // The largest face is clamped.
            let mut areas: BTreeMap<u32, f64> = BTreeMap::new();
            for (triangle, tag) in surface.triangles().iter().zip(surface.tri_face()) {
                let [a, b, c] = triangle.map(|v| surface.points()[v as usize]);
                let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
                let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                *areas.entry(*tag).or_insert(0.0) += 0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            }
            let clamped = areas.iter().fold((0u32, 0.0f64), |best, (tag, area)| if *area > best.1 { (*tag, *area) } else { best }).0;
            let cell = longest / CELLS;
            let weight = STEEL.density * GRAVITY * surface.volume();
            let mut line = format!(
                "{:.0}×{:.0}×{:.0} mm, {} faces, {} triangles, cell {cell:.1} mm",
                size[0],
                size[1],
                size[2],
                areas.len(),
                surface.triangles().len()
            );
            let mut failed = false;
            let mut energies = Vec::new();
            // The cells of the solve with the cells divided where the surface is curved, and
            // what the solves of this body show of each kind.
            let mut shows = [false; 3];
            for (degree, refine, gaps) in [(2, 0, 0), (3, 0, 0), (3, 1, 0), (3, 1, 3)] {
                let mut divided = if refine > 0 { format!(" divided {refine}") } else { String::new() };
                if gaps > 0 {
                    divided += &format!(" and {gaps} where gaps end");
                }
                match run(&surface, clamped, cell, degree, refine, gaps) {
                    Err(e) => {
                        line += &format!(" | p{degree}{divided}: {e}");
                        failed = true;
                    }
                    Ok((solution, seconds)) => {
                        let stats = &solution.stats;
                        let volume_error = (stats.volume - stats.surface_volume).abs() / stats.surface_volume;
                        let reaction = solution.reactions.iter().find(|r| r.face == clamped).map_or([f64::NAN; 3], |r| r.force);
                        let reaction_error = ((reaction[2] - weight).abs() + reaction[0].abs() + reaction[1].abs()) / weight;
                        let (mut largest, mut lost) = (0.0f64, 0usize);
                        for x in surface.points() {
                            match solution.displacement(*x) {
                                Some(u) if u.iter().all(|c| c.is_finite()) => largest = largest.max((u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt()),
                                _ => lost += 1,
                            }
                        }
                        if refine == 0 {
                            energies.push(solution.strain_energy);
                        }
                        if refine > 0 && gaps == 0 {
                            shows[0] |= stats.levels[1..].iter().sum::<usize>() > 0;
                        }
                        shows[1] |= stats.gap_cells > 0;
                        shows[2] |= stats.split_cells > 0 && stats.separated > 0 && !stats.joined;
                        // The pieces of material told apart, and whether that could not be solved.
                        let apart = match (stats.split_cells, stats.separated, stats.joined) {
                            (_, _, true) => ", JOINED".to_string(),
                            (0, 0, _) => String::new(),
                            (cells, unknowns, _) => {
                                format!(
                                    ", {cells} cells of several pieces ({unknowns} unknowns more, {} cells still hold a gap's sides together)",
                                    stats.holding
                                )
                            }
                        };
                        // The wider bound only where cells were divided at gaps
                        // ([`fieldcraft_fcm::Stats::gap_cells`]): a solve that gave those levels
                        // up, or found no gap, is held to the other.
                        let balanced = reaction_error < if stats.gap_cells > 0 { REACTION_AT_GAPS } else { REACTION };
                        // No search for the widths of gaps runs into its cap on these parts.
                        let bad = !(volume_error < VOLUME)
                            || !balanced
                            || lost > 0
                            || !(solution.strain_energy > 0.0)
                            || stats.joined
                            || stats.unmeasured_cells > 0;
                        let note = |count: usize, what: &str| if count == 0 { String::new() } else { format!(", {count} {what}") };
                        failed |= bad;
                        line += &format!(
                            " | p{degree}{divided}: {}+{} cells, {} unknowns, {seconds:.1} s, volume error {volume_error:.1e}, reaction error {reaction_error:.1e}, smallest fraction {:.0e}, largest displacement {largest:.2e} mm, energy {:.4e}{apart}{}{}{}{}{}{}{}",
                            stats.inside_cells,
                            stats.cut_cells,
                            stats.unknowns,
                            stats.smallest_fraction,
                            solution.strain_energy,
                            if lost > 0 { format!(", {lost} surface points without a value") } else { String::new() },
                            note(stats.unsettled_parameters, "supported cells with an eigenvalue that had not settled"),
                            note(stats.bounded_parameters, "supported cells with a bound for an eigenvalue"),
                            note(stats.depth_limited_cells, "cells at the octree's depth"),
                            note(stats.unplaced_pieces, "pieces of surface put with the largest piece of material"),
                            note(stats.dropped_gap_levels, "levels at gaps given up"),
                            if bad { " ← CHECK" } else { "" }
                        );
                    }
                }
            }
            if let [coarse, fine] = energies[..] {
                line += &format!(" | energy change p2→p3: {:+.1} %", 100.0 * (fine - coarse) / fine);
            }
            println!("{label}: {line}");
            rows.push(Row { part: label, line, failed });
            for (count, shown) in [&mut curved, &mut at_gaps, &mut apart].into_iter().zip(shows) {
                *count += usize::from(shown);
            }
        }
    }
    println!("\nskipped as surface bodies (category midsurface): {}", skipped.join(", "));
    let failed: Vec<&Row> = rows.iter().filter(|r| r.failed).collect();
    println!("\n{} bodies, {} with a failure or a check:", rows.len(), failed.len());
    for row in &failed {
        println!("  {}: {}", row.part, row.line);
    }
    println!(
        "{curved} bodies with cells divided where the surface is curved, {at_gaps} with more cells where gaps end, {apart} with cells of several pieces"
    );
    assert!(!rows.is_empty(), "no part in {}", root.display());
    // What the solves with `refine`, `gaps` and `separate` are run for happens on some body.
    assert!(
        curved > 0 && at_gaps > 0 && apart > 0,
        "no body of the corpus divides a cell ({curved}), divides one where a gap ends ({at_gaps}) or tells pieces apart ({apart})"
    );
    assert!(failed.is_empty(), "{} of {} bodies fail a check (the lines above)", failed.len(), rows.len());
}
