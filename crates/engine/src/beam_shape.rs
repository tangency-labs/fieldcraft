//! The deformed shape of beams between their nodes: bent as the solution bends them, their
//! sections turning with the nodes, where the drawing of nodal displacements alone gives straight
//! sticks.
//!
//! A two-node beam follows its exact deflection under the motion of its nodes and its uniform load
//! ([`fieldcraft_fem::beam::Beam::deflection`]); the load comes from its end forces, so mode
//! shapes, which have none, take the element's interpolation alone. A three-node beam follows its
//! own quadratic shape functions. The rotations are taken as small, as the solver takes them:
//! explicit steps, whose rotations are large, keep straight beams.

use std::collections::BTreeMap;

use fieldcraft_fem::beam::{Beam, BeamForces, BeamSection};
use fieldcraft_model::{ElementKind, Model, SectionKind};
use fieldcraft_render::{AxisPoint, DisplayMesh, Vec3};

use crate::StepResult;
use crate::results::{Kind, Pick};

/// Pieces a bent beam is drawn in, fewer in a model of many beams: at most [`MAX_PIECES`] in all.
const PIECES: usize = 16;
const MAX_PIECES: usize = 200_000;

/// The nodal rotations of a result as `pick` shows it, in the order of its nodes: of the steps
/// that solve for small ones.
pub fn rotations(r: &StepResult, pick: Pick) -> Option<&[[f64; 3]]> {
    match r.kind() {
        Kind::Static(s) if s.nonlinear.is_none() => Some(s.rotation.as_slice()),
        Kind::Frequency(_) | Kind::Buckling(_) => {
            let modal = r.kind().modal()?;
            modal.modes.get(pick.mode.checked_sub(1)?).map(|m| m.rotation.as_slice())
        }
        Kind::Harmonic(h) => crate::results::harmonic::frame(h, pick).ok().map(|f| f.rotation.as_slice()),
        _ => None,
    }
    .filter(|turns| !turns.is_empty())
}

/// How one beam bends.
enum Bend {
    Two { ends: [Vec3; 2], beam: Box<Beam>, u: [f64; 12], q: [f64; 3] },
    Three { nodes: [AxisPoint; 3] },
}

impl Bend {
    fn at(&self, t: f64) -> AxisPoint {
        match self {
            Bend::Two { ends: [a, b], beam, u, q } => {
                let [shift, turn] = beam.deflection(u, *q, t).map(Vec3::from);
                AxisPoint { at: *a + (*b - *a) * t, shift, turn }
            }
            Bend::Three { nodes } => {
                let n = fieldcraft_fem::beam3::shape(t);
                let sum = |of: fn(&AxisPoint) -> Vec3| nodes.iter().zip(n).fold(Vec3::ZERO, |s, (p, n)| s + of(p) * n);
                AxisPoint { at: sum(|p| p.at), shift: sum(|p| p.shift), turn: sum(|p| p.turn) }
            }
        }
    }
}

/// How each beam bends: `motion` gives a node's displacement and rotation (those of `result`, scaled alike), `scale`
/// the factor of the solved loads in it.
fn bends(model: &Model, result: &StepResult, motion: &dyn Fn(u32) -> Option<[Vec3; 2]>, scale: f64) -> BTreeMap<u32, Bend> {
    let forces: BTreeMap<u32, &BeamForces> = match result.kind() {
        Kind::Static(r) => r.beams.iter().map(|b| (b.label, &b.forces)).collect(),
        _ => BTreeMap::new(),
    };
    let mut bends: BTreeMap<u32, Bend> = BTreeMap::new();
    for section in model.sections().values() {
        let SectionKind::Beam { profile, orientation } = &section.kind else { continue };
        let Some(elastic) = model.material(&section.material).and_then(|m| m.elastic.as_ref()) else { continue };
        let Ok(own) = BeamSection::new(profile, elastic, section.formulation.beam_theory) else { continue };
        let Ok(set) = model.resolve_set(&section.set) else { continue };
        for label in set.elements {
            let Some(element) = model.element(label) else { continue };
            let nodes: Option<Vec<AxisPoint>> = element
                .nodes
                .iter()
                .map(|n| {
                    let [shift, turn] = motion(*n)?;
                    Some(AxisPoint { at: Vec3::from(model.node(*n)?.xyz), shift, turn })
                })
                .collect();
            let bend = match (element.kind, nodes.as_deref()) {
                (ElementKind::Beam2, Some([a, b])) => {
                    let xyz = [a.at, b.at].map(|p| [p.x, p.y, p.z]);
                    let Ok(beam) = Beam::new(&xyz, element.beam_orientation.unwrap_or(*orientation), own) else { continue };
                    let mut u = [0.0; 12];
                    for (slot, v) in u.chunks_mut(3).zip([a.shift, a.turn, b.shift, b.turn]) {
                        slot.copy_from_slice(&[v.x, v.y, v.z]);
                    }
                    let q = forces.get(&label).map_or([0.0; 3], |f| f.line_load(beam.length()).map(|q| q * scale));
                    Bend::Two { ends: [a.at, b.at], beam: Box::new(beam), u, q }
                }
                (ElementKind::Beam3, Some(&[a, b, c])) => Bend::Three { nodes: [a, b, c] },
                _ => continue,
            };
            bends.insert(label, bend);
        }
    }
    bends
}

/// The largest displacement of a beam's axis between its nodes, looked for at quarters of it: a beam held at both ends
/// sags where no node is; of a harmonic step the amplitude, √(X² + Y²) of its real and imaginary part. 0 for a result
/// whose beams are drawn straight.
pub fn largest(model: &Model, result: &StepResult, pick: Pick) -> f64 {
    let Some(turns) = rotations(result, pick) else { return 0.0 };
    let nodes = result.nodes();
    let bent = |u: &[[f64; 3]], turns: &[[f64; 3]]| {
        let motion = |label: u32| {
            let i = nodes.binary_search(&label).ok()?;
            Some([Vec3::from(*u.get(i)?), Vec3::from(*turns.get(i)?)])
        };
        let shifts = |b: &Bend| [0.25, 0.5, 0.75].map(|t| b.at(t).shift.len());
        bends(model, result, &motion, 1.0).iter().map(|(label, b)| (*label, shifts(b))).collect::<BTreeMap<_, _>>()
    };
    let real = bent(crate::results::displacements(result, pick).unwrap_or(&[]), turns);
    let imaginary = match result.kind() {
        Kind::Harmonic(h) => crate::results::harmonic::frame(h, pick).map(|f| bent(&f.displacement_imag, &f.rotation_imag)).unwrap_or_default(),
        _ => BTreeMap::new(),
    };
    let amplitudes = real.iter().flat_map(|(label, x)| {
        let y = imaginary.get(label).copied().unwrap_or_default();
        [0, 1, 2].map(|k| libm::hypot(x[k], y[k]))
    });
    amplitudes.filter(|s| s.is_finite()).fold(0.0, f64::max)
}

/// Bend the beams of `drawn`, `base` displaced by the shown motion: `motion` gives a node's drawn
/// displacement and rotation (those of `result`, scaled alike), `scale` the factor of the solved
/// loads in it.
pub fn bend(drawn: &mut DisplayMesh, base: &DisplayMesh, model: &Model, result: &StepResult, motion: &dyn Fn(u32) -> Option<[Vec3; 2]>, scale: f64) {
    if !base.lines.iter().any(|l| l.kind.is_beam()) {
        return;
    }
    let bends = bends(model, result, motion, scale);
    if bends.is_empty() {
        return;
    }
    let pieces = (MAX_PIECES / bends.len()).clamp(2, PIECES);
    drawn.bend(base, pieces, &|element, t| bends.get(&element).map(|b| b.at(t)));
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use super::*;
    use crate::Session;

    const E: f64 = 210_000.0;
    /// The second moment b h³/12 of the 20 × 40 section about its width.
    const I: f64 = 20.0 * 64_000.0 / 12.0;

    /// Steel beams of a 20 × 40 section, its height along Z on a beam along X, in mm, N and MPa;
    /// `y` is the section's width direction for the beams `posts` names apart.
    fn frame(theory: &str, nodes: &[(u32, [f64; 3])], beams: &[(u32, [u32; 2])], posts: &[u32], rest: Value) -> Session {
        let mut script: Vec<Value> = nodes.iter().map(|(n, xyz)| json!({"command": "mesh.node.add", "params": {"label": n, "xyz": xyz}})).collect();
        script.extend(beams.iter().map(|(e, n)| json!({"command": "mesh.element.add", "params": {"label": e, "kind": "beam2", "nodes": n}})));
        script.extend(nodes.iter().map(|(n, _)| json!({"command": "model.set.create", "params": {"name": format!("n{n}"), "nodes": [n]}})));
        script.push(json!({"command": "model.material.create", "params": {"name": "Steel", "density": 7.85e-9, "elastic": {"type": "isotropic", "young": E, "poisson": 0.3}}}));
        let (up, across): (Vec<u32>, Vec<u32>) = beams.iter().map(|(e, _)| *e).partition(|e| posts.contains(e));
        for (name, labels) in [("across", across), ("up", up)] {
            if !labels.is_empty() {
                script.push(json!({"command": "model.set.create", "params": {"name": name, "elements": labels}}));
                script.push(json!({"command": "model.section.create", "params": {"name": name, "set": name, "material": "Steel", "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 20, "height": 40}, "orientation": [0, 1, 0]}, "formulation": {"beam_theory": theory}}}));
            }
        }
        script.extend(rest.as_array().unwrap().iter().cloned());
        let mut s = Session::default();
        s.run_script(&Value::Array(script)).unwrap();
        s
    }

    fn support(node: u32, values: Value) -> Value {
        json!({"command": "model.boundary_condition.create", "params": {"name": format!("s{node}"), "type": "displacement", "target": {"set": format!("n{node}")}, "values": values}})
    }

    fn step(supports: &[&str], loads: &[&str]) -> Value {
        json!({"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": supports, "loads": loads}})
    }

    /// What the results view draws, with the straight model it was displaced from.
    fn drawn(s: &Session, factor: f64) -> (DisplayMesh, DisplayMesh) {
        let v = s.results_view.as_ref().unwrap();
        let (r, _) = s.latest_result(&v.step).unwrap();
        let (base, _) = crate::view::display(s);
        let (u, turns) = (crate::results::displacements(r, v.pick()).unwrap(), rotations(r, v.pick()).unwrap());
        let motion = |l: u32| {
            let i = r.nodes().binary_search(&l).ok()?;
            Some([Vec3::from(u[i]) * factor, Vec3::from(turns[i]) * factor])
        };
        let mut out = base.displaced(|l| motion(l).map(|[shift, _]| shift));
        bend(&mut out, &base, &s.model, r, &motion, factor);
        (out, base)
    }

    /// The drawn axis at the fraction `t` from the first node of `element`.
    fn axis(d: &DisplayMesh, element: u32, t: f64) -> Vec3 {
        d.bent.as_ref().unwrap().axes[&element].1.iter().min_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs())).unwrap().1
    }

    /// Midspan sag against the handbook, drawn ten times too large, on one element where the nodes
    /// themselves do not move: 5 q L⁴/384 EI simply supported, q L⁴/384 EI clamped, and with shear
    /// q L²/8 G A_s more. A point load at a node, P L³/48 EI.
    #[test]
    fn the_drawn_midspan_deflection_is_the_handbooks() {
        let (long, q, scale) = (2000.0, 3.0, 10.0);
        let load =
            json!({"command": "model.load.create", "params": {"name": "q", "type": "body_force", "set": "across", "vector": [0, 0, -q / 800.0]}});
        let bending = q * f64::powi(long, 4) / (384.0 * E * I);
        let shear_area = 800.0 * 10.0 * 1.3 / (12.0 + 11.0 * 0.3);
        let shear = q * long * long / (8.0 * E / 2.6 * shear_area);
        let (pinned, clamped) =
            ((json!([0, 0, 0, 0, null, 0]), json!([null, 0, 0, null, null, null])), (json!([0.0; 6].to_vec()), json!([0, 0, 0, null, 0, 0])));
        for (theory, (left, right), sag) in [
            ("euler_bernoulli", pinned.clone(), 5.0 * bending),
            ("timoshenko", pinned.clone(), 5.0 * bending + shear),
            ("euler_bernoulli", clamped.clone(), bending),
            ("timoshenko", clamped, bending + shear),
        ] {
            for turned in [false, true] {
                let ends = if turned { [2, 1] } else { [1, 2] };
                let rest = json!([support(1, left.clone()), support(2, right.clone()), load, step(&["s1", "s2"], &["q"])]);
                let mut s = frame(theory, &[(1, [0.0; 3]), (2, [long, 0.0, 0.0])], &[(1, ends)], &[], rest);
                s.execute("solve.static", &json!({})).unwrap();
                let (d, _) = drawn(&s, scale);
                let middle = axis(&d, 1, 0.5) * 1e3;
                assert!((middle - Vec3::new(long / 2.0, 0.0, -scale * sag)).len() < 1e-7 * scale * sag, "{theory}: {middle:?}, not {}", scale * sag);
                // The quarter point of a pinned beam: 57 q L⁴/6144 EI.
                if theory == "euler_bernoulli" && left == pinned.0 {
                    let quarter = -axis(&d, 1, 0.25).z * 1e3 / scale;
                    assert!((quarter / (57.0 * 384.0 / 6144.0 * bending) - 1.0).abs() < 1e-7, "{quarter}");
                }
                // Drawn as a chain of lines through it, and as sections round it.
                assert!(d.lines.len() == PIECES && d.lines.iter().any(|l| (l.a * 1e3 - middle).len() < 1e-9));
                let lowest = d.beam_tris.iter().flat_map(|t| t.p).fold(f64::MAX, |z, p| z.min(p.z));
                assert!((lowest * 1e3 - (middle.z - 20.0)).abs() < 1e-6, "{lowest}");
            }
        }
        let rest = json!([
            support(1, pinned.0),
            support(3, pinned.1),
            {"command": "model.load.create", "params": {"name": "P", "type": "force", "target": {"set": "n2"}, "vector": [0, 0, -500]}},
            step(&["s1", "s3"], &["P"])
        ]);
        let mut s =
            frame("euler_bernoulli", &[(1, [0.0; 3]), (2, [1000.0, 0.0, 0.0]), (3, [long, 0.0, 0.0])], &[(1, [1, 2]), (2, [2, 3])], &[], rest);
        s.execute("solve.static", &json!({})).unwrap();
        let (d, _) = drawn(&s, 1.0);
        let sag = 500.0 * f64::powi(long, 3) / (48.0 * E * I);
        // At a quarter of the span, 11/16 of the sag at the load.
        for (t, share) in [(0.5, 11.0 / 16.0), (1.0, 1.0)] {
            assert!((axis(&d, 1, t).z * 1e3 + share * sag).abs() < 1e-7 * sag);
        }
    }

    /// A portal frame pushed sideways and loaded on its girder, drawn a hundred times too large:
    /// the bent post and the bent girder still meet at a right angle at both corners, their
    /// drawn tangents taken from the curve, and their sections meet turned alike.
    #[test]
    fn rigid_corners_stay_right_angles() {
        let nodes = [(1, [0.0; 3]), (2, [0.0, 0.0, 3000.0]), (3, [4000.0, 0.0, 3000.0]), (4, [4000.0, 0.0, 0.0])];
        let rest = json!([
            support(1, json!([0.0; 6].to_vec())),
            support(4, json!([0.0; 6].to_vec())),
            {"command": "model.load.create", "params": {"name": "q", "type": "body_force", "set": "across", "vector": [0, 0, -0.002]}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "n2"}, "vector": [900, 0, 0]}},
            step(&["s1", "s4"], &["q", "push"])
        ]);
        let mut s = frame("euler_bernoulli", &nodes, &[(1, [1, 2]), (2, [2, 3]), (3, [4, 3])], &[1, 3], rest);
        s.execute("solve.static", &json!({})).unwrap();
        let v = s.results_view.as_ref().unwrap();
        let (r, _) = s.latest_result(&v.step).unwrap();
        let StepResult::Implicit(fieldcraft_solver::StepResult::Static(solved)) = r.as_ref() else { panic!("static") };
        let scale = 100.0;
        let (d, base) = drawn(&s, scale);
        let bent = d.bent.as_ref().unwrap();
        // dx/ds at an end, from the curve's last points: exact for the quartic a line load gives.
        let tangent = |element: u32, end: bool, long: f64| {
            let mut p: Vec<Vec3> = bent.axes[&element].1.iter().map(|(_, p, _)| *p).collect();
            if end {
                p.reverse();
            }
            let slope = p[0] * (-25.0 / 12.0) + p[1] * 4.0 - p[2] * 3.0 + p[3] * (4.0 / 3.0) - p[4] * 0.25;
            slope * (if end { -1.0 } else { 1.0 } * PIECES as f64 / long)
        };
        for (post, corner, girder_end) in [(1, 2, false), (3, 3, true)] {
            let turned = Vec3::from(solved.rotation[solved.nodes.binary_search(&corner).unwrap()]).y * scale;
            assert!(turned.abs() > 0.05, "the corner hardly turns: {turned}");
            let (up, along) = (tangent(post, true, 3.0), tangent(2, girder_end, 4.0));
            // Each member leaves the corner turned by the node's own rotation.
            assert!((up.x - turned).abs() < 1e-9 && (along.z + turned).abs() < 1e-9, "{up:?} {along:?} {turned}");
            // Drawn, the angle is right but for the members' stretch, a hundred times too large too.
            let angle = (up.dot(along) / (up.len() * along.len())).acos().to_degrees();
            assert!((up.dot(along) - turned * (along.x - up.z)).abs() < 1e-9 && (angle - 90.0).abs() < 0.05, "corner {corner}: {angle}");
        }
        // Straight again without a motion, and where there is none the model is as it was.
        let (flat, _) = drawn(&s, 0.0);
        assert!(flat.bounds.min.dist(base.bounds.min) < 1e-12 && flat.bounds.max.dist(base.bounds.max) < 1e-12);
    }

    /// The headless picture bends beams where the deformed shape is asked for, and there only.
    #[test]
    fn the_picture_bends_with_the_deformed_shape() {
        let rest = json!([
            support(1, json!([0, 0, 0, 0, null, 0])),
            support(2, json!([null, 0, 0, null, null, null])),
            {"command": "model.load.create", "params": {"name": "q", "type": "body_force", "set": "across", "vector": [0, 0, -0.004]}},
            step(&["s1", "s2"], &["q"])
        ]);
        let mut s = frame("timoshenko", &[(1, [0.0; 3]), (2, [2000.0, 0.0, 0.0])], &[(1, [2, 1])], &[], rest);
        s.execute("solve.static", &json!({})).unwrap();
        // No node moves, and yet the automatic scale draws the sag a tenth of the beam deep.
        s.execute("results.deformed", &json!({"show": true})).unwrap();
        let (r, _) = s.latest_result("Load").unwrap();
        let sag = largest(&s.model, r, s.results_view.as_ref().unwrap().pick());
        let handbook = 5.0 * 0.004 * 800.0 * 2000f64.powi(4) / (384.0 * E * I) * 1e-3;
        assert!((sag / handbook - 1.0).abs() < 0.01, "{sag}, not {handbook}");
        let view = s.results_view.as_ref().unwrap();
        let drawn = crate::results::shown_scale(view, Some(&s.model), r, view.pick(), 2.0, s.units()) * sag;
        assert!((drawn - 0.2).abs() < 1e-9, "a tenth of the size: {drawn}");
        for show in [false, true] {
            s.execute("results.deformed", &json!({"show": show, "scale": 2})).unwrap();
            let p = crate::view::Palette::LIGHT;
            let scene = crate::view::scene(&s, &p).0;
            // The section's edges, not the symbols of the load and the supports.
            let lowest = scene.lines.iter().filter(|l| l.color == p.mesh_edge).flat_map(|l| [l.a, l.b]).fold(f64::MAX, |z, p| z.min(p.z));
            // The section's half height is 0.02.
            assert_eq!(lowest < -0.03, show, "{lowest}");
        }
        // A softer material without a new solve: the old result does not bend by the new section.
        s.execute(
            "model.material.edit",
            &json!({"name": "Steel", "density": 7.85e-9, "elastic": {"type": "isotropic", "young": E / 10.0, "poisson": 0.3}}),
        )
        .unwrap();
        let p = crate::view::Palette::LIGHT;
        let lines = crate::view::scene(&s, &p).0.lines;
        let lowest = lines.iter().filter(|l| l.color == p.mesh_edge).flat_map(|l| [l.a, l.b]).fold(f64::MAX, |z, p| z.min(p.z));
        assert!((lowest + 0.02).abs() < 1e-9, "straight: {lowest}");
    }

    /// The automatic scale of a harmonic step counts what moves a quarter turn later too: a beam whose end is turned to
    /// and fro has its largest way between the nodes, at any phase of the moment the same.
    #[test]
    fn a_harmonic_steps_scale_does_not_depend_on_its_phase() {
        let mut found = Vec::new();
        for phase in [0.0, std::f64::consts::FRAC_PI_2, 1.0] {
            let rest = json!([
                support(1, json!([0, 0, 0, 0, 0, 0])),
                support(2, json!([0, 0, 0, 0, null, 0])),
                {"command": "model.load.create", "params": {"name": "M", "type": "moment", "target": {"set": "n2"}, "vector": [0, 1e6, 0]}},
                {"command": "model.step.create", "params": {"name": "Sweep", "procedure": {"type": "harmonic", "start_hz": 5, "stop_hz": 5, "points": 1, "phases": [{"load": "M", "phase": phase}]}, "boundary_conditions": ["s1", "s2"], "loads": ["M"]}}
            ]);
            let mut s = frame("euler_bernoulli", &[(1, [0.0; 3]), (2, [2000.0, 0.0, 0.0])], &[(1, [1, 2])], &[], rest);
            s.execute("solve.harmonic", &json!({})).unwrap();
            let (r, _) = s.latest_result("Sweep").unwrap();
            found.push(largest(&s.model, r, Pick::default()));
        }
        assert!(found[0] > 0.0 && found.iter().all(|f| (f / found[0] - 1.0).abs() < 1e-9), "{found:?}");
    }

    /// A mode of a pinned beam on four elements is drawn as the half sine it is, between the
    /// nodes too.
    #[test]
    fn a_mode_shape_is_a_sine() {
        let nodes: Vec<(u32, [f64; 3])> = (0..5).map(|k| (k + 1, [500.0 * f64::from(k), 0.0, 0.0])).collect();
        let beams: Vec<(u32, [u32; 2])> = (1..5).map(|e| (e, [e, e + 1])).collect();
        let rest = json!([
            // Held in the plane: the weak way out of it is not asked for.
            support(1, json!([0, 0, 0, 0, null, 0])),
            support(5, json!([null, 0, 0, null, null, 0])),
            {"command": "model.set.create", "params": {"name": "inner", "nodes": [2, 3, 4]}},
            {"command": "model.boundary_condition.create", "params": {"name": "plane", "type": "displacement", "target": {"set": "inner"}, "values": [null, 0, null, null, null, 0]}},
            {"command": "model.step.create", "params": {"name": "Modes", "procedure": {"type": "frequency", "modes": 1}, "boundary_conditions": ["s1", "s5", "plane"]}}
        ]);
        let mut s = frame("euler_bernoulli", &nodes, &beams, &[], rest);
        s.execute("solve.frequency", &json!({})).unwrap();
        let (d, _) = drawn(&s, 1.0);
        let top = axis(&d, 2, 1.0).z;
        for e in 1..5u32 {
            for t in [0.25, 0.5, 0.75] {
                let x = (f64::from(e - 1) + t) / 4.0;
                let want = top * (std::f64::consts::PI * x).sin();
                assert!((axis(&d, e, t).z - want).abs() < 2e-3 * top.abs(), "{e} {t}");
            }
        }
    }

    /// In the picture: beams bend where the deformed shape is asked for and stay as they are
    /// elsewhere, and their colours go along: each piece in the same band as undeformed.
    #[test]
    fn colours_go_along_with_the_bent_beam() {
        let rest = json!([
            support(1, json!([0, 0, 0, 0, null, 0])),
            support(2, json!([null, 0, 0, null, null, null])),
            {"command": "model.load.create", "params": {"name": "q", "type": "body_force", "set": "across", "vector": [0, 0, -0.004]}},
            step(&["s1", "s2"], &["q"])
        ]);
        let mut s = frame("timoshenko", &[(1, [0.0; 3]), (2, [2000.0, 0.0, 0.0])], &[(1, [2, 1])], &[], rest);
        s.execute("solve.static", &json!({})).unwrap();
        let p = crate::view::Palette::LIGHT;
        for quantity in ["stress", "M_y"] {
            s.execute("results.beam.show", &json!({"quantity": quantity, "diagram": false, "members": true})).unwrap();
            let mut areas = Vec::new();
            for show in [false, true] {
                s.execute("results.deformed", &json!({"show": show, "scale": 2})).unwrap();
                let scene = crate::view::scene(&s, &p).0;
                let sagged = scene.tris.iter().flat_map(|t| t.p).fold(f64::MAX, |z, p| z.min(p.z)) < -0.021;
                assert_eq!(sagged, show);
                let mut area: BTreeMap<[u8; 3], f64> = BTreeMap::new();
                for t in &scene.tris {
                    *area.entry([t.color.0, t.color.1, t.color.2]).or_default() += (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]).len() / 2.0;
                }
                areas.push(area);
            }
            let total: f64 = areas[0].values().sum();
            assert!(areas[0].len() >= 12 && areas[0].keys().eq(areas[1].keys()), "{quantity}");
            for (color, flat) in &areas[0] {
                // The slope stretches the drawn beam a little.
                assert!((areas[1][color] - flat).abs() < 0.03 * total, "{quantity} {color:?}: {flat}, bent {}", areas[1][color]);
            }
        }
        // The diagram stands on the bent axis: its zero ends and its base follow it.
        s.execute("results.beam.show", &json!({"quantity": "V_z", "diagram": true, "members": false})).unwrap();
        let scene = crate::view::scene(&s, &p).0;
        let (d, _) = drawn(&s, 2.0);
        let low = axis(&d, 1, 0.5);
        assert!(scene.tris.iter().flat_map(|t| t.p).any(|q| q.dist(low) < 1e-9), "{low:?}");
    }
}
