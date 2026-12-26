//! Our own analytic parallel-plate and isolated-fluid models; no external decks.
mod common;

use common::*;
use fieldcraft_lbm::{Flow, backend::Backend};
use fieldcraft_model::{
    Axis, BoxFace, Collision, FaceCondition, FluidOpening, FluidThermal, HrrSigma, Procedure, ThermalCondition, ThinWall, Turbulence, WallModel,
    WallTreatment,
};

fn wall(axis: Axis, conductance: f64) -> ThinWall {
    ThinWall {
        name: "Sheet".into(),
        axis,
        position: 0.5,
        conductance,
        slip: false,
        thickness: None,
        in_plane_conductivity: None,
        min: None,
        max: None,
    }
}

fn plates(axis: Axis, conductance: f64) -> fieldcraft_model::Model {
    plates_with(axis, conductance, |_| {})
}

fn plates_with(axis: Axis, conductance: f64, edit: impl Fn(&mut fieldcraft_model::FluidDomain)) -> fieldcraft_model::Model {
    let a = axis.index();
    let mut max = [0.125; 3];
    max[a] = 1.0;
    let mut d = domain([0.0; 3], max, 0.125);
    for f in BoxFace::ALL {
        if f.axis() != a {
            *d.faces.get_mut(f) = FaceCondition::Periodic {};
        }
    }
    d.baffles = vec![wall(axis, conductance)];
    let mut t = FluidThermal::default();
    *t.faces.get_mut(BoxFace::of(a, false)) = ThermalCondition::Temperature { value: kelvin(1.0) };
    *t.faces.get_mut(BoxFace::of(a, true)) = ThermalCondition::Temperature { value: kelvin(0.0) };
    d.thermal = Some(t);
    edit(&mut d);
    hot_model(1.0, 0.1, 0.05, d, step(100.0, 0.125 * 0.125 / (8.0 * 0.05), None))
}

/// The steady temperature at `y` between plates at 1 (y = 0) and 0 (y = 1), k_f = 0.05, with
/// a sheet at y = ½ passing the flux `q`.
fn series(y: f64, q: f64) -> f64 {
    if y < 0.5 { 1.0 - q * y / 0.05 } else { q * (1.0 - y) / 0.05 }
}

/// Fourier resistances in series: q = ΔT / (L/k_f + 1/G), independent of
/// spacing and sheet thickness. Side temperatures differ by q/G.
#[test]
fn thin_wall_matches_series_conduction_on_every_axis() {
    for axis in [Axis::X, Axis::Y, Axis::Z] {
        for conductance in [0.0, 0.05, 1e12] {
            let m = plates(axis, conductance);
            let (setup, mut flow) = prepare(&m, &[]);
            run_all(&setup, &mut flow);
            let q = if conductance == 0.0 { 0.0 } else { 1.0 / (20.0 + 1.0 / conductance) };
            for cell in 0..flow.grid().len() {
                let x = flow.grid().centre(cell)[axis.index()];
                assert!((flow.temperature(cell).unwrap() - series(x, q)).abs() < 1e-9);
            }
            let report = flow.baffles().remove(0);
            let (temperature, heat_flux) = (report.temperature.unwrap(), report.heat_flux.unwrap());
            let expected = [kelvin(1.0 - q * 10.0), kelvin(q * 10.0)];
            for (got, exact) in temperature.into_iter().zip(expected) {
                assert!((got - exact).abs() < 1e-9, "{got} vs {exact}");
            }
            assert!((heat_flux[0] - q).abs() < 1e-10, "{report:?}");
            assert_eq!(heat_flux[0], -heat_flux[1]);
            assert_eq!(flow.fluid_cells(), 8, "sheet consumes no fluid cells");
            println!("{axis:?}, G={conductance}: flux={}, exact={q}, temperatures={:?}", heat_flux[0], temperature);
        }
    }
}

#[test]
fn baffle_conserves_heat_and_each_passages_mass() {
    for conductance in [0.0, 0.05, 1e12] {
        let mut d = domain([0.0; 3], [0.5, 1.0, 0.25], 0.125);
        d.faces.x_min = FaceCondition::Periodic {};
        d.faces.x_max = FaceCondition::Periodic {};
        d.faces.z_min = FaceCondition::Slip {};
        d.faces.z_max = FaceCondition::Slip {};
        d.baffles = vec![wall(Axis::Y, conductance)];
        d.thermal = Some(FluidThermal::default());
        let m = hot_model(1.0, 0.1, 0.05, d, step(1.0, 0.01, None));
        let (_, mut flow) = prepare(&m, &[]);
        let grid = *flow.grid();
        flow.set_temperature(|c| if grid.centre(c)[1] < 0.5 { 1.0 } else { 0.0 });
        flow.set_equilibrium(|c| if grid.centre(c)[1] < 0.5 { (1.01, [0.03, 0.01, 0.0]) } else { (0.99, [-0.03, -0.01, 0.0]) });
        let sums = |f: &Flow| {
            let mut mass = [0.0; 2];
            let mut heat = [0.0; 2];
            for c in 0..grid.len() {
                let side = usize::from(grid.centre(c)[1] >= 0.5);
                mass[side] += f.moments(c).unwrap().0;
                heat[side] += f.temperature(c).unwrap();
            }
            (mass, heat)
        };
        let (mass, energy) = sums(&flow);
        for _ in 0..100 {
            flow.step().unwrap();
            let (now_mass, now_energy) = sums(&flow);
            for i in 0..2 {
                assert!((mass[i] - now_mass[i]).abs() < 1e-11);
            }
            assert!((energy.iter().sum::<f64>() - now_energy.iter().sum::<f64>()).abs() < 1e-11);
            if conductance == 0.0 {
                assert_eq!(flow.baffles()[0].heat_flux, Some([0.0, -0.0]));
                for i in 0..2 {
                    assert!((energy[i] - now_energy[i]).abs() < 1e-11);
                }
            }
        }
    }
}

/// Two counter-flowing streams either side of the sheet: each passage is plane Couette flow
/// between its moving box wall and the no-slip sheet, u = U (1 − 2y) on both sides, and with the flow along the sheet the temperature is still the series conduction of
/// `thin_wall_matches_series_conduction_on_every_axis` (no viscous heating in the model).
#[test]
fn counter_flowing_streams_either_side_of_a_conducting_sheet() {
    let speed = 0.1;
    let conductance = 0.05;
    let m = plates_with(Axis::Y, conductance, |d| {
        d.faces.y_min = FaceCondition::MovingWall { velocity: [speed, 0.0, 0.0] };
        d.faces.y_max = FaceCondition::MovingWall { velocity: [-speed, 0.0, 0.0] };
    });
    let (setup, mut flow) = prepare(&m, &[]);
    run_all(&setup, &mut flow);
    let lattice = setup.to_lattice([speed, 0.0, 0.0])[0];
    let q = 1.0 / (20.0 + 1.0 / conductance);
    for cell in 0..flow.grid().len() {
        let y = flow.grid().centre(cell)[1];
        let u = 1.0 - 2.0 * y;
        let got = flow.moments(cell).unwrap().1;
        assert!((got[0] - u * lattice).abs() < 1e-9 * lattice && got[1].abs() < 1e-12 && got[2].abs() < 1e-12, "{y}: {got:?}");
        assert!((flow.temperature(cell).unwrap() - series(y, q)).abs() < 1e-9, "{y}");
    }
    let report = flow.baffles().remove(0);
    assert!((report.heat_flux.unwrap()[0] - q).abs() < 1e-10, "{report:?}");
    // the sheet's no-slip force: equal and opposite shear on its two sides
    let sides: Vec<usize> = flow.groups().iter().enumerate().filter(|(_, g)| g.name.starts_with("baffle/Sheet/")).map(|(i, _)| i).collect();
    let [low, high] = [sides[0], sides[1]].map(|g| flow.forces()[g][0]);
    assert!(low.abs() > 0.0 && (low + high).abs() < 1e-9 * low.abs(), "{low} {high}");
}

/// A sheet is a no-slip wall to the flow without heat too, and where it meets a moving box
/// wall the links through its edge take the wall's motion. Sheet z = ½ in a closed box, y_min
/// moving along z (toward the sheet's high side), x periodic: below the sheet the flow is the
/// half box z ≤ ½ with a resting wall at z_max and the same lid; above it, mirrored in the
/// sheet, the half box with the lid reversed. Every cell matches at every step, and so do the
/// forces. The links through the edge cross both y and z, so only a lid motion along z gives
/// them a moving-wall term.
#[test]
fn sheet_divides_an_isothermal_flow_driven_by_a_moving_wall_across_its_edge() {
    let speed = 0.05;
    let driven = |top: f64, w: f64, baffles: Vec<ThinWall>| {
        let mut d = domain([0.0; 3], [0.125, 0.5, top], 0.0625);
        d.faces.x_min = FaceCondition::Periodic {};
        d.faces.x_max = FaceCondition::Periodic {};
        d.faces.y_min = FaceCondition::MovingWall { velocity: [0.0, 0.0, w] };
        d.baffles = baffles;
        model(1.0, 0.05, d, step(0.5, 0.01, None))
    };
    let sheet = ThinWall {
        name: "Sheet".into(),
        axis: Axis::Z,
        position: 0.5,
        conductance: 0.0,
        slip: false,
        thickness: None,
        in_plane_conductivity: None,
        min: None,
        max: None,
    };
    let (setup, mut full) = prepare(&driven(1.0, speed, vec![sheet]), &[]);
    let (_, mut below) = prepare(&driven(0.5, speed, vec![]), &[]);
    let (_, mut above) = prepare(&driven(0.5, -speed, vec![]), &[]);
    assert!(setup.thermal.is_none());
    for _ in 0..50 {
        for f in [&mut full, &mut below, &mut above] {
            f.step().unwrap();
        }
    }
    let mirror = |u: [f64; 3]| [u[0], u[1], -u[2]];
    let (fg, hg) = (*full.grid(), *below.grid());
    let mut moving = 0.0_f64;
    for cell in 0..hg.len() {
        let [i, j, k] = hg.coords(cell);
        let (rho, u) = below.moments(cell).unwrap();
        let (rho_m, u_m) = above.moments(cell).unwrap();
        moving = moving.max(u[2].abs());
        let pairs = [(fg.index([i, j, k]), (rho, u)), (fg.index([i, j, fg.cells[2] - 1 - k]), (rho_m, mirror(u_m)))];
        for (at, want) in pairs {
            let got = full.moments(at).unwrap();
            assert!((got.0 - want.0).abs() < 1e-13, "{:?}: {got:?} vs {want:?}", [i, j, k]);
            for a in 0..3 {
                assert!((got.1[a] - want.1[a]).abs() < 1e-13, "{:?}: {got:?} vs {want:?}", [i, j, k]);
            }
        }
    }
    assert!(moving > 0.1 * setup.to_lattice([speed, 0.0, 0.0])[0], "the lid drives the flow");
    // the lid's force on both passages; the sheet's sides, each half box's resting top
    let force = |f: &Flow, name: &str| f.forces()[f.groups().iter().position(|g| g.name == name).unwrap()];
    let close = |got: [f64; 3], want: [f64; 3]| (0..3).all(|a| (got[a] - want[a]).abs() <= 1e-12 * want.iter().fold(0.0_f64, |m, v| m.max(v.abs())));
    let (lid_below, lid_above) = (force(&below, "y_min"), mirror(force(&above, "y_min")));
    let lid = [0, 1, 2].map(|a| lid_below[a] + lid_above[a]);
    assert!(lid[2].abs() > 0.0 && close(force(&full, "y_min"), lid), "{:?} vs {lid:?}", force(&full, "y_min"));
    assert!(close(force(&full, "baffle/Sheet/low"), force(&below, "z_max")));
    assert!(close(force(&full, "baffle/Sheet/high"), mirror(force(&above, "z_max"))));
    let report = full.baffles().remove(0);
    assert_eq!((report.temperature, report.heat_flux), (None, None));
}

/// The same wall resolved: a conducting slab one cell thick (Δx = 1/32), of conductivity
/// G Δx, between the same held plates. The slab takes that cell from the fluid, so its flux is
/// the series conduction with the fluid path shortened by Δx, q = ΔT / ((1 − Δx)/k_f + 1/G),
/// against the thin wall's ΔT / (1/k_f + 1/G); its face temperatures follow from that flux.
#[test]
fn thin_wall_matches_a_resolved_conducting_slab() {
    let (n, alpha, conductance) = (32, 0.05, 0.05);
    let dx = 1.0 / n as f64;
    let d = slab_column(n, [1.0, 0.0], 0.0);
    let m = cht_model([1.0, 0.1, alpha], (1.0, [conductance * dx; 3], 1.0), d, step(8.0 / alpha, 0.125 * dx * dx / alpha, None));
    let obstacles = [slab_obstacle([0.5, 0.5 + dx])];
    let (setup, mut flow) = prepare(&m, &obstacles);
    run_all(&setup, &mut flow);
    let hs = setup.thermal.as_ref().unwrap().heat_scale;
    // the heat the hot plate receives is negative: it gives the flux to the fluid
    let slab_flux = -flow.heat()[BoxFace::YMin.index()] * hs / (dx * dx);
    let solid = flow.thermal().unwrap().solid().unwrap();
    assert_eq!(solid.cells.len(), 1);
    // the slab's face temperatures, from the fluid next to it and the flux through the half
    // cells (k_f = α with ρ = c = 1)
    let below = flow.temperature(n / 2 - 1).unwrap() - slab_flux * 0.5 * dx / alpha;
    let above = flow.temperature(n / 2 + 1).unwrap() + slab_flux * 0.5 * dx / alpha;
    let corrected = 1.0 / ((1.0 - dx) / alpha + 1.0 / conductance);
    let faces = [1.0 - corrected * 0.5 / alpha, corrected * (0.5 - dx) / alpha];

    let (setup, mut thin) = prepare(&plates(Axis::Y, conductance), &[]);
    run_all(&setup, &mut thin);
    let report = thin.baffles().remove(0);
    let (sides, flux) = (report.temperature.unwrap().map(|t| t - kelvin(0.0)), report.heat_flux.unwrap()[0]);
    let series = 1.0 / (1.0 / alpha + 1.0 / conductance);
    println!(
        "slab: flux {slab_flux:.9} (corrected series {corrected:.9}), faces {below:.9} {above:.9} ({faces:?}); thin wall: flux {flux:.9}, sides {sides:?}"
    );
    assert!((slab_flux / corrected - 1.0).abs() < 1e-9, "{slab_flux} vs {corrected}");
    for (got, exact) in [below, above].into_iter().zip(faces) {
        assert!((got - exact).abs() < 1e-9, "{got} vs {exact}");
    }
    assert!((flux / series - 1.0).abs() < 1e-9, "{flux} vs {series}");
}

/// `min` and `max` round the whole box are the whole plane: the same numbers, bit for bit.
#[test]
fn a_sheet_with_the_boxs_corners_is_the_whole_plane() {
    let run = |corners: bool| {
        let m = plates_with(Axis::Y, 0.05, |d| {
            d.faces.y_min = FaceCondition::MovingWall { velocity: [0.1, 0.0, 0.0] };
            if corners {
                (d.baffles[0].min, d.baffles[0].max) = (Some(d.min), Some(d.max));
            }
        });
        let (_, mut flow) = prepare(&m, &[]);
        for _ in 0..50 {
            flow.step().unwrap();
        }
        let cells: Vec<_> = (0..flow.grid().len()).map(|c| (flow.moments(c), flow.temperature(c))).collect();
        (cells, flow.baffles(), flow.forces().to_vec())
    };
    assert_eq!(run(true), run(false));
}

/// Heat through a slit: a channel of half width b = ½ between plates at 1 (y = 0) and 0 (y = 1), an insulating sheet at
/// y = ½ leaving the half opening a = ¼. By symmetry the opening is isothermal, so each side adds the constriction
/// resistance of an isothermal strip on a flux channel, k R = (1/π) ln(1 / sin(π a / 2b)) per unit depth of the whole
/// channel (Yovanovich, Muzychka & Culham 1999, eq. 27), twice that for the half channel here. The sheet ends between two
/// cell centres, so the lattice sees its edge up to half a cell away from where it is: its conductance is the closed form
/// K(a + s), s a share of the spacing. K′ s is an error of first order, which Richardson's extrapolation takes out, and
/// K″ s² / 2 at most is left of it.
#[test]
fn heat_through_a_slit_meets_its_constriction_resistance() {
    use std::f64::consts::PI;
    let (alpha, b, a) = (0.05, 0.5, 0.25);
    let through = |across: usize| {
        let dx = b / across as f64;
        let mut d = domain([0.0; 3], [b, 1.0, dx], dx);
        d.faces.z_min = FaceCondition::Periodic {};
        d.faces.z_max = FaceCondition::Periodic {};
        d.baffles = vec![ThinWall { min: Some([a, 0.5, 0.0]), max: Some([b, 0.5, dx]), ..wall(Axis::Y, 0.0) }];
        let mut t = FluidThermal::default();
        t.faces.y_min = ThermalCondition::Temperature { value: kelvin(1.0) };
        t.faces.y_max = ThermalCondition::Temperature { value: kelvin(0.0) };
        d.thermal = Some(t);
        let m = hot_model(1.0, 0.1, alpha, d, step(30.0, dx * dx / (8.0 * alpha), None));
        let (setup, mut flow) = prepare(&m, &[]);
        run_all(&setup, &mut flow);
        let report = flow.baffles().remove(0);
        assert!((report.area - (b - a) * dx).abs() < 1e-12 && report.heat_flux == Some([0.0, -0.0]), "{report:?}");
        // what the hot plate gives, over k ΔT and the depth (k = α with ρ = c = 1)
        -flow.heat()[BoxFace::YMin.index()] * setup.thermal.as_ref().unwrap().heat_scale / (alpha * dx)
    };
    let angle = PI * a / (2.0 * b);
    let exact = 1.0 / (1.0 / b + 2.0 * 2.0 / PI * (1.0 / angle.sin()).ln());
    // The first two derivatives of the resistance 1 / K by the opening a, and K's from them.
    let (r1, r2) = (-2.0 / (b * angle.tan()), PI / (b * angle.sin()).powi(2));
    let (k1, k2) = (-r1 * exact.powi(2), 2.0 * r1.powi(2) * exact.powi(3) - r2 * exact.powi(2));
    const COARSE: usize = 8;
    let half_a_cell = 0.5 * b / COARSE as f64;
    let (first, second) = (k1.abs() * half_a_cell, 0.5 * k2.abs() * half_a_cell.powi(2));
    let [coarse, fine] = [COARSE, 2 * COARSE].map(|n| through(n) - exact);
    println!("slit: {coarse:.6}, {fine:.6} off {exact:.6} (the whole channel: {b}); bounds {first:.6}, then {second:.6}");
    assert!(coarse.abs() < first && fine.abs() < 0.5 * first, "{coarse} {fine} {first}");
    // Halving the spacing halves the error: what is left of it is of second order, and a small part of what it was.
    assert!((2.0 * fine - coarse).abs() < second, "first order: {coarse} {fine} {second}");
    assert!(coarse.abs() > 4.0 * second, "too small an error to show its order: {coarse} {second}");
}

/// A plate that conducts perfectly, lying along the heat flow in the middle of a channel of half height h: it shortens
/// the channel by ΔL = (4 h / π) ln cosh(π L / 4 h), L its length. By symmetry the plate and the plane through its middle
/// are at the mean temperature, so a quarter of the channel is a half-infinite strip whose end and the first L/2 of whose
/// side are isothermal; cosh(π z / h) maps it to a half-plane with one isothermal segment, whose potential is the real
/// part of an arccosh (our own derivation). The held ends are ¾ from the plate, which changes this by about
/// exp(−2π · 0.75 / h), 1e-4. The field is singular at the plate's edges, so the lattice converges at first order. The same plate
/// without conduction along it leaves the channel's ½, and the heat that enters leaves.
#[test]
fn a_plate_along_the_heat_flow_shortens_its_channel() {
    use std::f64::consts::PI;
    let (alpha, h, length, plate) = (0.05, 0.5, 2.0, 0.5);
    let through = |cells: usize, in_plane: Option<f64>| {
        let dx = 1.0 / cells as f64;
        let mut d = domain([0.0; 3], [length, 2.0 * h, dx], dx);
        d.faces.z_min = FaceCondition::Periodic {};
        d.faces.z_max = FaceCondition::Periodic {};
        let [from, to] = [0.5 * (length - plate), 0.5 * (length + plate)];
        d.baffles = vec![ThinWall {
            min: Some([from, h, 0.0]),
            max: Some([to, h, dx]),
            thickness: in_plane.map(|_| 1.0),
            in_plane_conductivity: in_plane,
            ..wall(Axis::Y, 1e8)
        }];
        let mut t = FluidThermal { initial_temperature: 0.5, temperature_zero: 0.0, ..FluidThermal::default() };
        t.faces.x_min = ThermalCondition::Temperature { value: 1.0 };
        t.faces.x_max = ThermalCondition::Temperature { value: 0.0 };
        d.thermal = Some(t);
        let m = hot_model(1.0, 0.1, alpha, d, step(10.0 / alpha, dx * dx / (8.0 * alpha), None));
        let (setup, mut flow) = prepare(&m, &[]);
        run_all(&setup, &mut flow);
        let sheet = flow.baffles().remove(0);
        assert!(sheet.heat_flux.unwrap().iter().sum::<f64>().abs() < 1e-9, "{sheet:?}");
        let [hot, cold] = [BoxFace::XMin, BoxFace::XMax].map(|f| flow.heat()[f.index()]);
        assert!((hot + cold).abs() < 1e-9 * cold.abs(), "{hot} {cold}");
        // over k ΔT and the depth (k = α with ρ = c = 1)
        cold * setup.thermal.as_ref().unwrap().heat_scale / (alpha * dx)
    };
    let exact = 2.0 * h / (length - 4.0 * h / PI * (PI * plate / (4.0 * h)).cosh().ln());
    let [coarse, fine] = [8, 16].map(|n| through(n, Some(1e5)) / exact - 1.0);
    println!("plate: {coarse:.5}, {fine:.5} of {exact:.6}");
    assert!(coarse.abs() < 0.02 && fine.abs() < 0.01, "{coarse} {fine}");
    assert!((1.8..2.2).contains(&(coarse / fine)), "first order: {coarse} {fine}");
    let without = through(8, None);
    assert!((without - 2.0 * h / length).abs() < 1e-9, "{without}");
}

/// A plate 20 times as conductive as the fluid, along the heat flow in the middle half of a channel, as a thin wall and
/// resolved as a conducting solid 2 and 1 cells thick. The thin wall leaves out the plate's end faces and the fluid it
/// displaces, both proportional to its thickness: the heat through the channel differs by 6.1 % at a thickness of 1/8 of
/// the height and 2.5 % at 1/16 with 16 cells across
/// it, and by 6.8 % at 1/8 with 8. Without conduction along it the thin wall would leave the channel's ½, 20 % or more off.
fn plate_along_the_heat_flow(n: usize, thickness: f64, tolerance: f64) {
    let (alpha, ratio) = (0.05, 20.0);
    let dx = 1.0 / n as f64;
    let through = |resolved: bool| {
        let mut d = domain([0.0; 3], [2.0, 1.0, dx], dx);
        d.faces.z_min = FaceCondition::Periodic {};
        d.faces.z_max = FaceCondition::Periodic {};
        let mut t = FluidThermal { initial_temperature: 0.5, temperature_zero: 0.0, ..FluidThermal::default() };
        t.faces.x_min = ThermalCondition::Temperature { value: 1.0 };
        t.faces.x_max = ThermalCondition::Temperature { value: 0.0 };
        let conductivity = ratio * alpha;
        let mut obstacles = vec![];
        if resolved {
            t.solids = vec![conducting("Slab", 0.0)];
            d.obstacles = vec!["Slab".into()];
            obstacles.push(obstacle("Slab", cuboid([0.5, 0.5, -1.0], [1.5, 0.5 + thickness, 1.0]), &CUBOID_FACES));
        } else {
            d.baffles = vec![ThinWall {
                min: Some([0.5, 0.5, 0.0]),
                max: Some([1.5, 0.5, dx]),
                thickness: Some(thickness),
                in_plane_conductivity: Some(conductivity),
                ..wall(Axis::Y, conductivity / thickness)
            }];
        }
        d.thermal = Some(t);
        let m = cht_model([1.0, 0.1, alpha], (1.0, [conductivity; 3], 1.0), d, step(10.0 / alpha, dx * dx / (8.0 * alpha), None));
        let (setup, mut flow) = prepare(&m, &obstacles);
        run_all(&setup, &mut flow);
        flow.heat()[BoxFace::XMax.index()] * setup.thermal.as_ref().unwrap().heat_scale / (alpha * dx)
    };
    let [solid, thin] = [true, false].map(through);
    println!("plate {thickness} thick: resolved {solid:.5}, thin {thin:.5}");
    assert!((thin / solid - 1.0).abs() < tolerance, "{thickness}: {thin} vs {solid}");
    assert!(0.5 / solid < 0.8, "{thickness}: {solid}");
}

#[test]
fn a_plate_along_the_heat_flow_matches_the_resolved_plate() {
    plate_along_the_heat_flow(8, 0.125, 0.073);
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn plates_of_two_thicknesses_along_the_heat_flow_match_the_resolved_ones() {
    for (thickness, tolerance) in [(0.125, 0.065), (0.0625, 0.027)] {
        plate_along_the_heat_flow(16, thickness, tolerance);
    }
}

/// A sheet over part of a periodic channel lets the flow round both its edges, loses no mass at them, and does not care
/// where the periodic seam is: moved so that one edge lies on the seam, the flow is the same, moved.
#[test]
fn a_partial_sheet_lets_the_flow_round_it_wherever_the_seam_is() {
    let run = |from: f64, steps: usize| {
        let mut d = domain([0.0; 3], [1.0, 1.0, 0.125], 0.125);
        for f in [BoxFace::XMin, BoxFace::XMax, BoxFace::ZMin, BoxFace::ZMax] {
            *d.faces.get_mut(f) = FaceCondition::Periodic {};
        }
        d.faces.y_min = FaceCondition::MovingWall { velocity: [0.1, 0.0, 0.0] };
        d.baffles = vec![ThinWall { min: Some([from, 0.5, 0.0]), max: Some([from + 0.5, 0.5, 0.125]), ..wall(Axis::Y, 0.0) }];
        let (_, mut flow) = prepare(&model(1.0, 0.05, d, step(5.0, 0.01, None)), &[]);
        for _ in 0..steps {
            flow.step().unwrap();
        }
        flow
    };
    let mass = |f: &Flow| (0..f.grid().len()).map(|c| f.moments(c).unwrap().0).sum::<f64>();
    let start = mass(&run(0.25, 0));
    let (middle, seam) = (run(0.25, 200), run(0.5, 200));
    assert!((mass(&middle) - start).abs() < 1e-11 && (mass(&seam) - start).abs() < 1e-11);
    let grid = *middle.grid();
    let mut through = 0.0_f64;
    for cell in 0..grid.len() {
        let [i, j, k] = grid.coords(cell);
        let (got, want) = (seam.moments(grid.index([(i + 2) % 8, j, k])).unwrap(), middle.moments(cell).unwrap());
        assert!((got.0 - want.0).abs() < 1e-13 && (0..3).all(|a| (got.1[a] - want.1[a]).abs() < 1e-13), "{:?}: {got:?} vs {want:?}", [i, j, k]);
        if j == 4 && !(2..6).contains(&i) {
            through = through.max(want.1[1].abs());
        }
    }
    assert!(through > 1e-6, "nothing goes through the opening: {through}");
}

/// A splitter plate along a channel from a uniform inlet to a pressure outlet: half the flow takes each passage, and
/// between its ends each is plane Poiseuille flow, u ∝ y (h − y) with the pressure falling by 12 μ U / h².
/// The mass through every section is the same.
#[test]
fn a_splitter_plate_in_a_duct_gives_two_poiseuille_flows() {
    let (nu, dx, speed) = (0.1, 1.0 / 32.0, 0.02);
    let h = 0.25;
    let mut d = domain([0.0; 3], [2.0, 2.0 * h, dx], dx);
    d.faces.x_min = FaceCondition::Velocity { velocity: [speed, 0.0, 0.0], profile: Default::default() };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Default::default(), sigma: None };
    d.faces.z_min = FaceCondition::Periodic {};
    d.faces.z_max = FaceCondition::Periodic {};
    let plate = ThinWall { min: Some([0.375, h, 0.0]), max: Some([1.625, h, dx]), position: h, ..wall(Axis::Y, 0.0) };
    d.baffles = vec![plate.clone()];
    let dt = dx * dx / (6.0 * nu);
    let (setup, mut flow) = prepare(&model(1.0, nu, d.clone(), step(8000.0 * dt, dt, None)), &[]);
    run_all(&setup, &mut flow);
    let grid = *flow.grid();
    let at = |i: usize, j: usize| {
        let (rho, u) = flow.moments(grid.index([i, j, 0])).unwrap();
        (rho, u[0] * dx / dt)
    };
    let through = |i: usize| (0..16).map(|j| at(i, j)).map(|(rho, u)| rho * u).sum::<f64>();
    let [upstream, middle, downstream] = [8, 32, 56].map(through);
    assert!((upstream / middle - 1.0).abs() < 1e-3 && (downstream / middle - 1.0).abs() < 1e-3, "{upstream} {middle} {downstream}");
    for side in [0, 8] {
        let mean = (0..8).map(|j| at(32, side + j).1).sum::<f64>() / 8.0;
        assert!((mean / speed - 1.0).abs() < 0.01, "half the flow on each side: {mean}");
        let shape = |j: usize| (j as f64 + 0.5) * (7.5 - j as f64);
        let total = (0..8).map(shape).sum::<f64>() / 8.0;
        for j in 0..8 {
            let (got, want) = (at(32, side + j).1 / mean, shape(j) / total);
            assert!((got - want).abs() < 0.01, "{j}: {got} vs {want}");
        }
        let pressure = |i: usize| (0..8).map(|j| setup.gauge_pressure(at(i, side + j).0)).sum::<f64>() / 8.0;
        let fall = (pressure(28) - pressure(36)) / (8.0 * dx);
        // the mean of a parabola over 8 cell centres is above its integral's by 1 / 128
        let exact = 12.0 * nu * mean / (1.0 + 1.0 / 128.0) / (h * h);
        println!("passage {side}: mean {mean:.6}, pressure gradient {fall:.6} against {exact:.6}");
        assert!((fall / exact - 1.0).abs() < 0.015, "{fall} vs {exact}");
    }
    // Too near an open face, or right across the box, it is refused.
    for (min, max) in [([0.0625, h, 0.0], [1.0, h, dx]), ([1.0, h, 0.0], [1.96875, h, dx])] {
        let mut near = d.clone();
        near.baffles = vec![ThinWall { min: Some(min), max: Some(max), ..plate.clone() }];
        assert!(refused(near).contains("from the inlet or outlet face"));
    }
    let mut across = d;
    across.baffles = vec![ThinWall { position: 1.0, ..wall(Axis::X, 0.0) }];
    assert!(refused(across).contains("closes the whole box"));
}

/// Why a model refuses the domain.
fn refused(d: fieldcraft_model::FluidDomain) -> String {
    let mut m = fieldcraft_model::Model::default();
    m.add_material("Fluid", hot_fluid(1.0, 0.1, 0.05)).unwrap();
    m.add_fluid_domain("Flow", d).unwrap_err().to_string()
}

/// A sheet from the inlet to the outlet parts the box into two ducts that know nothing of each other: at every step each is
/// the flow in a box of its own with a wall where the sheet is, down to round-off. The passages are 6 and 10 cells high, so
/// that they differ, and the walls across them make the inlet's filter turn at the sheet in both its passes.
#[test]
fn a_sheet_from_inlet_to_outlet_makes_two_separate_ducts() {
    let (nu, dx) = (0.1, 1.0 / 16.0);
    let duct = |lo: f64, hi: f64| {
        let mut d = domain([0.0, lo, 0.0], [1.5, hi, 6.0 * dx], dx);
        d.faces.x_min = FaceCondition::Velocity { velocity: [0.05, 0.0, 0.0], profile: Default::default() };
        d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Default::default(), sigma: None };
        d
    };
    let dt = dx * dx / (6.0 * nu);
    let run = |d: fieldcraft_model::FluidDomain| {
        let (setup, mut flow) = prepare(&model(1.0, nu, d, step(300.0 * dt, dt, None)), &[]);
        run_all(&setup, &mut flow);
        flow
    };
    let split = 6.0 * dx;
    let mut whole = duct(0.0, 1.0);
    whole.baffles = vec![ThinWall { position: split, ..wall(Axis::Y, 0.0) }];
    let whole = run(whole);
    for (part, from) in [(run(duct(0.0, split)), 0), (run(duct(split, 1.0)), 6)] {
        let cells = part.grid().cells;
        let mut fastest = 0.0f64;
        for cell in 0..part.grid().len() {
            let [i, j, k] = part.grid().coords(cell);
            let (rho, u) = part.moments(cell).unwrap();
            let (rho2, u2) = whole.moments(whole.grid().index([i, j + from, k])).unwrap();
            let off = (0..3).map(|a| (u[a] - u2[a]).abs()).fold((rho - rho2).abs(), f64::max);
            assert!(off < 1e-12, "{cells:?} at {i} {j} {k}: {off}");
            fastest = fastest.max(u[0]);
        }
        assert!(fastest > 0.0);
    }
}

/// A conducting sheet from the inlet to the outlet of two passages with inlets at one temperature, the lower heated by a
/// flux q over its floor: at steady state all that heat is carried out, so the sheet passes less than the floor gives, and
/// what it reports as a flux over its faces between the open ends is the power it reports.
#[test]
fn a_conducting_sheet_from_inlet_to_outlet_reports_the_heat_the_fluid_keeps() {
    let (nu, dx, q) = (0.1, 0.125, 1.0);
    let mut d = domain([0.0; 3], [2.0, 1.0, dx], dx);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.2, 0.0, 0.0], profile: Default::default() };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Default::default(), sigma: None };
    d.faces.z_min = FaceCondition::Periodic {};
    d.faces.z_max = FaceCondition::Periodic {};
    d.baffles = vec![wall(Axis::Y, 1.0)];
    let mut t = FluidThermal::default();
    t.faces.x_min = ThermalCondition::Temperature { value: kelvin(0.0) };
    t.faces.y_min = ThermalCondition::Flux { value: q };
    d.thermal = Some(t);
    let dt = dx * dx / (6.0 * nu);
    let (setup, mut flow) = prepare(&hot_model(1.0, nu, nu, d, step(60.0, dt, None)), &[]);
    run_all(&setup, &mut flow);
    let scale = setup.thermal.as_ref().unwrap().heat_scale;
    let side = |name: &str| flow.groups().iter().position(|g| g.name.ends_with(name)).map(|i| flow.heat()[i] * scale).unwrap();
    let (low, high) = (side("/low"), side("/high"));
    let [flux, back] = flow.baffles()[0].heat_flux.unwrap();
    // Of 16 columns the first is the inlet's and the last the outlet's.
    let area = 14.0 * dx * dx;
    assert!((low + high).abs() < 1e-14 && (flux + back).abs() < 1e-14);
    assert!((flux * area - low).abs() < 1e-12, "{} of {low}", flux * area);
    assert!(low > 0.0 && low < q * area, "{low} of {}", q * area);
}

const INFLOW: fn(f64) -> FaceCondition = |speed| FaceCondition::Velocity { velocity: [speed, 0.0, 0.0], profile: Default::default() };
const OUTFLOW: FaceCondition = FaceCondition::Pressure { pressure: 0.0, outflow: fieldcraft_model::Outflow::Uniform, sigma: None };

/// Two streams either side of an insulating sheet, in counterflow, each with an inlet and an outlet of its own: openings
/// that fill the ends of its passage. Each passage is the flow, and the temperature, of a duct in a box of its own whose
/// whole faces are the inlet and the outlet, down to round-off.
#[test]
fn openings_give_each_passage_its_own_stream() {
    let (nu, alpha, dx) = (0.1, 0.05, 1.0 / 16.0);
    let (split, depth, length) = (6.0 * dx, 4.0 * dx, 1.5);
    let heat = || FluidThermal { initial_temperature: 1.0, temperature_zero: 0.0, ..FluidThermal::default() };
    let dt = dx * dx / (6.0 * nu);
    let run = |d: fieldcraft_model::FluidDomain| {
        let (setup, mut flow) = prepare(&hot_model(1.0, nu, alpha, d, step(300.0 * dt, dt, None)), &[]);
        run_all(&setup, &mut flow);
        flow
    };
    // The lower passage runs along +x with its inlet at 3, the upper one along -x with its inlet at 2.
    let passages = [(0.0, split, 0.05, 3.0), (split, 1.0, -0.03, 2.0)];
    let mut whole = domain([0.0; 3], [length, 1.0, depth], dx);
    whole.thermal = Some(heat());
    whole.baffles = vec![ThinWall { position: split, ..wall(Axis::Y, 0.0) }];
    for (k, (lo, hi, speed, t)) in passages.into_iter().enumerate() {
        for (face, x) in [(BoxFace::XMin, 0.0), (BoxFace::XMax, length)] {
            let inlet = (speed > 0.0) == (face == BoxFace::XMin);
            whole.openings.push(FluidOpening {
                name: format!("{} {k}", face.name()),
                face,
                min: [x, lo, 0.0],
                max: [x, hi, depth],
                condition: if inlet { INFLOW(speed) } else { OUTFLOW },
                temperature: inlet.then_some(t),
            });
        }
    }
    let whole = run(whole);
    for (lo, hi, speed, t) in passages {
        let mut d = domain([0.0, lo, 0.0], [length, hi, depth], dx);
        let mut thermal = heat();
        let held = ThermalCondition::Temperature { value: t };
        if speed > 0.0 {
            (d.faces.x_min, d.faces.x_max, thermal.faces.x_min) = (INFLOW(speed), OUTFLOW, held);
        } else {
            (d.faces.x_max, d.faces.x_min, thermal.faces.x_max) = (INFLOW(speed), OUTFLOW, held);
        }
        d.thermal = Some(thermal);
        let part = run(d);
        let from = (lo / dx).round() as usize;
        let mut hottest = 0.0f64;
        for cell in 0..part.grid().len() {
            let [i, j, k] = part.grid().coords(cell);
            let at = whole.grid().index([i, j + from, k]);
            let ((rho, u), (rho2, u2)) = (part.moments(cell).unwrap(), whole.moments(at).unwrap());
            let (t1, t2) = (part.temperature(cell).unwrap(), whole.temperature(at).unwrap());
            let off = (0..3).map(|a| (u[a] - u2[a]).abs()).fold((rho - rho2).abs().max((t1 - t2).abs()), f64::max);
            assert!(off < 1e-12, "the passage from {lo}, cell {i} {j} {k}: {off}");
            hottest = hottest.max(t1);
        }
        assert!(hottest > 1.5, "the stream carries its temperature in: {hottest}");
    }
}

/// A vent in one wall and an outlet in another: at steady state what enters through the vent, its area times its speed, is
/// what crosses the box: the wall's cells round the vent take nothing from it sideways (the opening's rim).
#[test]
fn what_enters_through_an_opening_crosses_the_box() {
    let (nu, dx, speed) = (0.1, 1.0 / 16.0, 0.05);
    let mut d = domain([0.0; 3], [1.0, 0.5, 0.25], dx);
    let opening = |name: &str, face, min, max, condition| FluidOpening { name: name.into(), face, min, max, condition, temperature: None };
    d.openings = vec![
        opening("Vent", BoxFace::XMin, [0.0, 0.125, 0.0625], [0.0, 0.375, 0.1875], INFLOW(speed)),
        opening("Out", BoxFace::XMax, [1.0, 0.0, 0.0], [1.0, 0.25, 0.25], OUTFLOW),
    ];
    let dt = dx * dx / (6.0 * nu);
    let (setup, mut flow) = prepare(&model(1.0, nu, d.clone(), step(6000.0 * dt, dt, None)), &[]);
    run_all(&setup, &mut flow);
    let grid = *flow.grid();
    let flux = |i: usize, wanted: &dyn Fn(usize, usize) -> bool| -> f64 {
        let cells = (0..grid.cells[1]).flat_map(|j| (0..grid.cells[2]).map(move |k| (j, k)));
        cells.filter(|&(j, k)| wanted(j, k)).map(|(j, k)| flow.moments(grid.index([i, j, k])).unwrap()).map(|(rho, u)| rho * u[0]).sum()
    };
    let vent = |j: usize, k: usize| (2..6).contains(&j) && (1..3).contains(&k);
    let entering = flux(0, &vent);
    let middle = flux(8, &|_, _| true);
    let lattice = speed * dt / dx;
    // The inlet's density is above the outlet's by the pressure that drives the flow.
    assert!((entering / (8.0 * lattice) - 1.0).abs() < 0.03, "8 cells at the vent's speed: {entering}");
    assert!((middle / entering - 1.0).abs() < 1e-6, "{middle} of {entering}");

    // What an opening does not take.
    let bad = |edit: &dyn Fn(&mut fieldcraft_model::FluidDomain)| {
        let mut d = d.clone();
        edit(&mut d);
        refused(d)
    };
    assert!(bad(&|d| d.openings[0].max[1] = 0.4).contains("lattice faces"));
    assert!(bad(&|d| d.openings[0].min[0] = 0.5).contains("on the box face"));
    assert!(bad(&|d| d.openings[0].condition = FaceCondition::Slip {}).contains("a velocity or a pressure"));
    assert!(bad(&|d| d.openings[1].name = "Vent".into()).contains("used twice"));
    assert!(bad(&|d| d.faces.x_min = FaceCondition::Slip {}).contains("wall at rest"));
    assert!(bad(&|d| d.openings[0].temperature = Some(300.0)).contains("no heat"));
    let over = |d: &mut fieldcraft_model::FluidDomain| d.openings.push(FluidOpening { name: "Second".into(), ..d.openings[0].clone() });
    assert!(bad(&over).contains("overlaps"));
    // The outlet reaches the floor, whose first cells a whole outlet there would hold too.
    assert!(bad(&|d| d.faces.y_min = OUTFLOW).contains("on the box face y_min"));
}

/// A slip face is a plane of symmetry: half a box with vents that reach it flows as half of the whole box does, the vents'
/// rims standing on the face too.
#[test]
fn the_rim_of_an_opening_stands_on_a_slip_face() {
    let (nu, dx) = (0.1, 0.125);
    let dt = dx * dx / (6.0 * nu);
    let run = |low: f64| {
        let mut d = domain([0.0, low, 0.0], [1.0, 1.0, 0.75], dx);
        if low == 0.0 {
            d.faces.y_min = FaceCondition::Slip {};
        }
        let opening = |name: &str, face, x: f64, condition| FluidOpening {
            name: name.into(),
            face,
            min: [x, f64::max(low, -0.5), 0.25],
            max: [x, 0.5, 0.5],
            condition,
            temperature: None,
        };
        d.openings = vec![opening("Vent", BoxFace::XMin, 0.0, INFLOW(0.05)), opening("Out", BoxFace::XMax, 1.0, OUTFLOW)];
        let (setup, mut flow) = prepare(&model(1.0, nu, d, step(40.0 * dt, dt, None)), &[]);
        run_all(&setup, &mut flow);
        flow
    };
    let (half, whole) = (run(0.0), run(-1.0));
    let mut fastest = 0.0f64;
    for cell in 0..half.grid().len() {
        let [i, j, k] = half.grid().coords(cell);
        let ((rho, u), (rho2, u2)) = (half.moments(cell).unwrap(), whole.moments(whole.grid().index([i, j + 8, k])).unwrap());
        let off = (0..3).map(|a| (u[a] - u2[a]).abs()).fold((rho - rho2).abs(), f64::max);
        assert!(off < 1e-12, "cell {i} {j} {k}: {off}");
        fastest = fastest.max(u[0].abs());
    }
    assert!(fastest > 1e-4, "{fastest}");
}

/// The rim of an opening is insulated: with heat put in through the wall round a vent, the wall gives the fluid that flux
/// over its own cells and none through the rim, and the rim reports none.
#[test]
fn the_rim_of_an_opening_takes_no_heat() {
    let (nu, dx, q) = (0.1, 0.125, 1.0);
    let mut d = domain([0.0; 3], [1.0, 1.0, 0.5], dx);
    let opening = |name: &str, face, min, max, condition| FluidOpening { name: name.into(), face, min, max, condition, temperature: None };
    d.openings = vec![
        opening("Vent", BoxFace::XMin, [0.0, 0.25, 0.125], [0.0, 0.75, 0.375], INFLOW(0.05)),
        opening("Out", BoxFace::XMax, [1.0, 0.25, 0.125], [1.0, 0.75, 0.375], OUTFLOW),
    ];
    let mut t = FluidThermal::default();
    t.faces.x_min = ThermalCondition::Flux { value: q };
    d.thermal = Some(t);
    let dt = dx * dx / (6.0 * nu);
    let (setup, mut flow) = prepare(&hot_model(1.0, nu, nu, d, step(20.0 * dt, dt, None)), &[]);
    run_all(&setup, &mut flow);
    let heat = |name: &str| flow.groups().iter().position(|g| g.name == name).map(|i| flow.heat()[i]).unwrap();
    let scale = setup.thermal.as_ref().unwrap().heat_scale;
    // 8 × 4 cells, less the vent's 4 × 2.
    let given = f64::from(8 * 4 - 4 * 2) * dx * dx * q;
    assert!((-heat("x_min") * scale / given - 1.0).abs() < 1e-12, "{} of {given}", -heat("x_min") * scale);
    assert_eq!(heat("openings/rims"), 0.0);
}

/// The balanced counterflow exchanger: two equal streams either side of a sheet. With equal capacity flows C the temperature
/// difference across the sheet is the same all along it, so each stream changes by (T_hot − T_cold) N / (1 + N) with
/// N = U A / C (Incropera et al., *Fundamentals of Heat and Mass Transfer*, 7th ed., §11.4, C_r = 1). The flux is then uniform,
/// for which laminar flow between plates heated on one side has Nu = 140/26 on the hydraulic diameter 2 H (Shah & London,
/// *Laminar Flow Forced Convection in Ducts*, 1978, ch. 6), so 1/U = 1/G + 2 · 2 H / (Nu k).
///
/// What that solution leaves out, as shares of the change: conduction along the stream, which the held inlet feeds, k / (ρ c u L);
/// the film's entrance, where the streams come in at one speed and temperature: with the films, 7 % of the resistance, 13 %
/// thinner on average even at a uniform speed all along, at most 0.8 %; and the fluid's thinning with the pressure, 0.4 %.
/// The inlets and outlets set the column of cells at each end, so the sheet acts over the length between them.
fn counterflow_exchanger(cells: usize, long: usize, steps: usize) {
    let dx = 1.0 / cells as f64;
    let (height, length) = (1.0, long as f64 * dx);
    // Lattice values: u = 0.02, α = 0.02, ν = 0.0025 with Δt = 0.02 Δx, so u = 1. The pressure drop thins the fluid by
    // 36 ν u L / H² along a passage, here 0.4 %, and the stream speeds up by as much: a more viscous or faster flow
    // would change the temperatures by more than the sheet does.
    let (dt, speed) = (0.02 * dx, 1.0);
    let (alpha, nu) = (0.02 * dx * dx / dt, 0.0025 * dx * dx / dt);
    let conductance = 0.1 * alpha / height; // ρ c = 1, so k = α
    let (hot, cold) = (2.0, 1.0);
    let mut d = domain([0.0; 3], [length, 2.0 * height, dx], dx);
    d.faces.z_min = FaceCondition::Periodic {};
    d.faces.z_max = FaceCondition::Periodic {};
    d.thermal = Some(FluidThermal { initial_temperature: 1.5, temperature_zero: 1.5, ..FluidThermal::default() });
    d.baffles = vec![ThinWall { position: height, ..wall(Axis::Y, conductance) }];
    let end = |name: &str, right: bool, upper: bool, condition, temperature| {
        let (x, y) = (if right { length } else { 0.0 }, if upper { height } else { 0.0 });
        let face = if right { BoxFace::XMax } else { BoxFace::XMin };
        FluidOpening { name: name.into(), face, min: [x, y, 0.0], max: [x, y + height, dx], condition, temperature }
    };
    d.openings = vec![
        end("Hot in", false, false, INFLOW(speed), Some(hot)),
        end("Hot out", true, false, OUTFLOW, None),
        end("Cold in", true, true, INFLOW(-speed), Some(cold)),
        end("Cold out", false, true, OUTFLOW, None),
    ];
    let (setup, mut flow) = prepare(&hot_model(1.0, nu, alpha, d, step(steps as f64 * dt, dt, None)), &[]);
    let r = fieldcraft_lbm::run(&setup, &mut flow, &fieldcraft_lbm::Limits::default()).unwrap();
    let ports = r.ports(r.frames.len() - 1).unwrap();
    let port = |name: &str| ports.iter().find(|p| p.name() == name).unwrap();
    assert_eq!(ports.len(), 4, "an opening each, no whole faces");
    let (hot_out, cold_out) = (port("Hot out").outflow, port("Cold out").outflow);
    let (cooled, warmed) = (hot - hot_out.temperature.unwrap(), cold_out.temperature.unwrap() - cold);
    let u = 1.0 / (1.0 / conductance + 2.0 * 2.0 * height / (140.0 / 26.0 * alpha));
    let transfer_units = u * (length - 2.0 * dx) / (speed * height);
    let exact = (hot - cold) * transfer_units / (1.0 + transfer_units);
    println!("cooled {cooled:.5}, warmed {warmed:.5}, two-stream solution {exact:.5} (N = {transfer_units:.4})");
    assert!((cooled / warmed - 1.0).abs() < 0.01, "what one stream loses the other gains: {cooled} {warmed}");
    let along = alpha / (speed * length);
    let tolerance = along + 0.008 + 0.004;
    assert!((cooled / exact - 1.0).abs() < tolerance && (warmed / exact - 1.0).abs() < tolerance, "{cooled} {warmed} vs {exact}");
    // Every opening passes its stream, the speed over the passage's section, in or out and not the other way.
    let stream = speed * height * dx;
    for (name, inlet) in [("Hot in", true), ("Hot out", false), ("Cold in", true), ("Cold out", false)] {
        let p = port(name);
        let (through, back) = if inlet { (p.inflow, p.outflow) } else { (p.outflow, p.inflow) };
        assert!((through.volume_flow / stream - 1.0).abs() < 0.02, "{name}: {} vs {stream}", through.volume_flow);
        assert_eq!(back.volume_flow, 0.0, "{name}");
    }
    // What the sheet passes is what the stream loses, and what conduction brings in at its inlet. Its mean flux is over
    // the faces between the inlets' and outlets' cells.
    let sheet = r.baffles[0].heat_flux.unwrap()[0] * (length - 2.0 * dx) * dx;
    let lost = hot_out.volume_flow * cooled;
    assert!((sheet / lost - 1.0).abs() < 0.01 + along, "{sheet} vs {lost}");
}

#[test]
fn a_counterflow_exchanger_matches_the_two_stream_solution() {
    counterflow_exchanger(4, 32, 8_000);
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn a_finer_counterflow_exchanger_matches_the_two_stream_solution() {
    counterflow_exchanger(8, 128, 14_000);
}

/// A box parted by an insulating sheet with bodies that pass through it (`Block`), stand one cell from it (`Shelf`) and
/// lie on it (`Lid`): below and above the sheet the flow and the temperature are those of a box of its own with a wall
/// there, whatever way the bodies' walls bounce. The bodies' surfaces lie 0.3 of a cell off their fluid neighbours'
/// centres, so an interpolated link reads the next cell behind its own, which must not be the one across the sheet.
/// A slip sheet is a slip wall to each side in the same way, without the lid.
#[test]
fn a_sheet_meets_obstacles_as_a_wall_would() {
    let (n, nu, alpha, speed) = (16usize, 0.1, 0.05, 0.1);
    let dx = 1.0 / n as f64;
    let dt = dx * dx / (6.0 * nu);
    let depth = 2.0 * dx;
    let body = |name: &str| {
        let ([x0, x1], [y0, y1]) = match name {
            "Block" => ([0.25, 0.5], [0.2375, 0.7]),
            "Shelf" => ([0.625, 0.875], [0.3, 0.45]),
            _ => ([0.625, 0.75], [0.52, 0.6375]),
        };
        obstacle(name, cuboid([x0, y0, -1.0], [x1, y1, 1.0]), &CUBOID_FACES)
    };
    let treatments = [WallTreatment::Halfway, WallTreatment::Interpolated, WallTreatment::InterpolatedQuadratic];
    // Under the lid a slip sheet's fluid meets the lid, which a slip wall of a box of its own would not have.
    let sheets: [(bool, &[&str]); 2] = [(false, &["Block", "Shelf", "Lid"]), (true, &["Block", "Shelf"])];
    for (walls, (slip, bodies)) in treatments.into_iter().flat_map(|w| sheets.map(|s| (w, s))) {
        let run = |lo: f64, hi: f64, names: &[&str], sheet: bool| {
            let mut d = domain([0.0, lo, 0.0], [1.0, hi, depth], dx);
            for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
                *f = FaceCondition::Periodic {};
            }
            let mut thermal = FluidThermal { initial_temperature: 0.5, temperature_zero: 0.0, ..FluidThermal::default() };
            if lo == 0.0 {
                d.faces.y_min = FaceCondition::MovingWall { velocity: [speed, 0.0, 0.0] };
                thermal.faces.y_min = ThermalCondition::Temperature { value: 1.0 };
            }
            if hi == 1.0 {
                d.faces.y_max = FaceCondition::MovingWall { velocity: [-speed, 0.0, 0.0] };
                thermal.faces.y_max = ThermalCondition::Temperature { value: 0.2 };
            }
            d.thermal = Some(thermal);
            d.obstacles = names.iter().map(|s| s.to_string()).collect();
            if sheet {
                d.baffles = vec![ThinWall { slip, ..wall(Axis::Y, 0.0) }];
            } else if slip {
                *(if lo == 0.0 { &mut d.faces.y_max } else { &mut d.faces.y_min }) = FaceCondition::Slip {};
            }
            let mut p = step(200.0 * dt, dt, None);
            if let Procedure::Fluid { walls: w, .. } = &mut p {
                *w = walls;
            }
            let obstacles: Vec<_> = names.iter().map(|name| body(name)).collect();
            let (setup, mut flow) = prepare(&hot_model(1.0, nu, alpha, d, p), &obstacles);
            run_all(&setup, &mut flow);
            flow
        };
        let whole = run(0.0, 1.0, bodies, true);
        // Of the plane's 16 x 2 faces, the four columns through the block and the two under the lid are not the sheet's.
        let faces = if slip { 24.0 } else { 20.0 };
        assert!((whole.baffles()[0].area - faces * dx * dx).abs() < 1e-15, "{}", whole.baffles()[0].area);
        for (from, part) in [(0, run(0.0, 0.5, &["Block", "Shelf"], false)), (n / 2, run(0.5, 1.0, &[&["Block"][..], &bodies[2..]].concat(), false))]
        {
            let (mut compared, mut fastest) = (0, 0.0f64);
            for cell in 0..part.grid().len() {
                let [i, j, k] = part.grid().coords(cell);
                let at = whole.grid().index([i, j + from, k]);
                assert_eq!(part.is_fluid(cell), whole.is_fluid(at), "cell {i} {j} {k}");
                if !part.is_fluid(cell) {
                    continue;
                }
                let ((rho, u), (rho2, u2)) = (part.moments(cell).unwrap(), whole.moments(at).unwrap());
                let (t1, t2) = (part.temperature(cell).unwrap(), whole.temperature(at).unwrap());
                let off = (0..3).map(|a| (u[a] - u2[a]).abs()).fold((rho - rho2).abs().max((t1 - t2).abs()), f64::max);
                assert!(off < 1e-12, "{walls:?}, slip {slip}, from layer {from}, cell {i} {j} {k}: {off}");
                compared += 1;
                fastest = fastest.max(u[0].abs());
            }
            assert!(compared > 150 && fastest > 1e-4, "{compared} cells, {fastest}");
        }
    }
}

/// How a run collides, and with which turbulence model.
type Mode = (Collision, Option<Turbulence>);

/// A box parted by an insulating sheet, with a body through it and a moving wall on either side, against each side as a
/// box of its own with a wall there (a slip wall for a slip sheet): with a `mode` that reads the velocities of the cells
/// beside a cell or its distance to the wall, neither side may see the other. Any difference is an error.
fn sides_are_boxes_of_their_own(modes: &[Mode], slip: bool) {
    let (n, nu, speed) = (16usize, 0.002, 1.0);
    let dx = 1.0 / n as f64;
    let dt = 0.1 * dx / speed;
    let block = [obstacle("Block", cuboid([0.25, 0.2375, -1.0], [0.5, 0.7, 1.0]), &CUBOID_FACES)];
    for (collision, model) in modes {
        let run = |lo: f64, hi: f64, sheet: bool| {
            let mut d = domain([0.0, lo, 0.0], [1.0, hi, 2.0 * dx], dx);
            for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
                *f = FaceCondition::Periodic {};
            }
            let mut thermal = FluidThermal { initial_temperature: 0.5, temperature_zero: 0.0, ..FluidThermal::default() };
            if lo == 0.0 {
                d.faces.y_min = FaceCondition::MovingWall { velocity: [speed, 0.0, 0.0] };
                thermal.faces.y_min = ThermalCondition::Temperature { value: 1.0 };
            }
            if hi == 1.0 {
                d.faces.y_max = FaceCondition::MovingWall { velocity: [-0.6 * speed, 0.0, 0.0] };
                thermal.faces.y_max = ThermalCondition::Temperature { value: 0.2 };
            }
            d.thermal = Some(thermal);
            d.obstacles = vec!["Block".into()];
            if sheet {
                d.baffles = vec![ThinWall { slip, ..wall(Axis::Y, 0.0) }];
            } else if slip {
                *(if lo == 0.0 { &mut d.faces.y_max } else { &mut d.faces.y_min }) = FaceCondition::Slip {};
            }
            let mut p = collide(400.0 * dt, dt, None, *collision);
            if let Procedure::Fluid { turbulence, sigma, .. } = &mut p {
                *turbulence = *model;
                // A fixed σ: the dynamic one is capped by the box's own size.
                *sigma = (*collision == Collision::Hrr).then_some(HrrSigma::Value(0.98));
            }
            let (setup, mut flow) = prepare(&hot_model(1.0, nu, nu, d, p), &block);
            run_all(&setup, &mut flow);
            flow
        };
        let whole = run(0.0, 1.0, true);
        assert!(model.is_none() || whole.eddy_viscosity_ratio() > 1e-3, "{collision:?}, {model:?}: no eddy viscosity");
        for (from, part) in [(0, run(0.0, 0.5, false)), (n / 2, run(0.5, 1.0, false))] {
            let mut compared = 0;
            for cell in (0..part.grid().len()).filter(|c| part.is_fluid(*c)) {
                let [i, j, k] = part.grid().coords(cell);
                let at = whole.grid().index([i, j + from, k]);
                let ((rho, u), (rho2, u2)) = (part.moments(cell).unwrap(), whole.moments(at).unwrap());
                let (t1, t2) = (part.temperature(cell).unwrap(), whole.temperature(at).unwrap());
                let off = (0..3).map(|a| (u[a] - u2[a]).abs()).fold((rho - rho2).abs().max((t1 - t2).abs()), f64::max);
                assert!(off < 1e-12, "{collision:?}, {model:?}, slip {slip}, from layer {from}, cell {i} {j} {k}: {off}");
                compared += 1;
            }
            assert!(compared > 150, "{compared} cells");
        }
    }
}

/// The hybrid collision's velocity gradient stops at a sheet.
#[test]
fn the_hybrid_collision_does_not_read_across_a_sheet() {
    for slip in [false, true] {
        sides_are_boxes_of_their_own(&[(Collision::Hrr, None)], slip);
    }
}

/// Each turbulence model either side of a sheet: the velocity gradient of Vreman's and the Spalart–Allmaras model, the
/// latter's transport of ν̃, and its distance to the wall and Van Driest's all end at it. The wall functions, and a slip
/// sheet with a distance to the wall, are refused.
#[test]
fn turbulence_either_side_of_a_sheet_is_that_of_two_boxes() {
    let subgrid = |van_driest, wall_model| Turbulence::Smagorinsky { constant: 0.17, prandtl: 0.9, van_driest, wall_model };
    let vreman = Turbulence::Vreman { constant: 0.17, prandtl: 0.9, wall_model: None };
    let spalart = Turbulence::SpalartAllmaras { prandtl: 0.9, wall_model: None, inflow_ratio: 30.0 };
    let modes: Vec<Mode> = [Collision::Trt, Collision::Hrr]
        .into_iter()
        .flat_map(|c| [subgrid(None, None), subgrid(Some(26.0), None), vreman, spalart].map(|t| (c, Some(t))))
        .collect();
    sides_are_boxes_of_their_own(&modes, false);
    sides_are_boxes_of_their_own(&[(Collision::Hrr, Some(subgrid(None, None))), (Collision::Trt, Some(vreman))], true);

    let refused = |slip: bool, model: Turbulence| {
        let mut m = plates_with(Axis::Y, 0.0, |d| d.baffles[0].slip = slip);
        let mut s = m.steps().first().unwrap().clone();
        if let Procedure::Fluid { turbulence, .. } = &mut s.procedure {
            *turbulence = Some(model);
        }
        m.replace_step(s).unwrap();
        fieldcraft_lbm::Setup::new(&m, None, &[], &fieldcraft_lbm::Limits::default()).err().unwrap().to_string()
    };
    let wall_function = refused(false, subgrid(None, Some(WallModel::Musker)));
    assert!(wall_function.contains("wall model"), "{wall_function}");
    for model in [subgrid(Some(26.0), None), spalart] {
        let e = refused(true, model);
        assert!(e.contains("slip baffles"), "{e}");
    }
}

/// An insulating body from plate to plate through a conducting sheet: beside it the heat crosses the fluid and the sheet
/// in series, so the sheet's flux over its own faces, those with fluid on both sides, is the closed form's. Its faces are
/// then at one temperature, so conduction along the sheet changes nothing, and the post takes none of it. A sheet with no
/// such face is refused.
#[test]
fn a_sheet_conducts_only_beside_an_obstacle() {
    let (n, alpha, conductance) = (8usize, 0.05, 0.05);
    let dx = 1.0 / n as f64;
    let mut d = domain([0.0; 3], [0.5, 1.0, dx], dx);
    for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = FaceCondition::Periodic {};
    }
    let mut thermal = FluidThermal { initial_temperature: 0.5, temperature_zero: 0.0, ..FluidThermal::default() };
    thermal.faces.y_min = ThermalCondition::Temperature { value: 1.0 };
    thermal.faces.y_max = ThermalCondition::Temperature { value: 0.0 };
    d.thermal = Some(thermal);
    d.obstacles = vec!["Post".into()];
    d.baffles = vec![wall(Axis::Y, conductance)];
    let mut along = d.clone();
    (along.baffles[0].thickness, along.baffles[0].in_plane_conductivity) = (Some(0.01), Some(100.0));
    let [m, along] = [d, along].map(|d| hot_model(1.0, 0.1, alpha, d, step(10.0 / alpha, 0.125 * dx * dx / alpha, None)));
    let post = |y: [f64; 2], x: f64| [obstacle("Post", cuboid([-1.0, y[0], -1.0], [x, y[1], 1.0]), &CUBOID_FACES)];
    let sheets = [&m, &along].map(|m| {
        let (setup, mut flow) = prepare(m, &post([-1.0, 2.0], dx));
        run_all(&setup, &mut flow);
        flow.baffles().remove(0)
    });
    for sheet in sheets {
        assert!((sheet.area - 3.0 * dx * dx).abs() < 1e-15, "{}", sheet.area);
        let flux = 1.0 / (1.0 / alpha + 1.0 / conductance);
        let sides = [1.0 - flux * 0.5 / alpha, flux * 0.5 / alpha];
        assert!((sheet.heat_flux.unwrap()[0] / flux - 1.0).abs() < 1e-9, "{sheet:?} vs {flux}");
        for (got, exact) in sheet.temperature.unwrap().into_iter().zip(sides) {
            assert!((got - exact).abs() < 1e-9, "{got} vs {exact}");
        }
    }

    // So conductive that rounding hides the heat along it: refused, not solved as if it had none.
    let mut endless = along.clone();
    let mut domain = endless.fluid_domain("Flow").unwrap().clone();
    domain.baffles[0].in_plane_conductivity = Some(1e15);
    endless.replace_fluid_domain("Flow", domain).unwrap();
    let hidden = post([-1.0, 2.0], dx);
    let setup = fieldcraft_lbm::Setup::new(&endless, None, &hidden, &fieldcraft_lbm::Limits::default()).unwrap();
    let refused = Flow::new(&setup, &hidden).err().unwrap().to_string();
    assert!(refused.contains("cannot be resolved"), "{refused}");

    let covering = post([0.4, 0.6], 2.0);
    let setup = fieldcraft_lbm::Setup::new(&m, None, &covering, &fieldcraft_lbm::Limits::default()).unwrap();
    let refused = Flow::new(&setup, &covering).err().unwrap().to_string();
    assert!(refused.contains("no fluid on both sides"), "{refused}");
}

/// Between walls at y = 0 and 1 and a slip sheet at y = ¼, a flow driven by a body force g is on each side half a plane
/// Poiseuille flow of twice the side's height, u = g y (2h − y) / (2ν) with y from the wall: greatest at the sheet, which
/// feels no drag. The force lies askew in the plane, so both tangential components are checked.
#[test]
fn a_slip_sheet_takes_no_shear() {
    let (n, nu, below) = (16usize, 0.1, 0.25);
    let dx = 1.0 / n as f64;
    let dt = dx * dx / (6.0 * nu);
    let g = [0.1, 0.0, -0.05];
    let mut d = domain([0.0; 3], [2.0 * dx, 1.0, 2.0 * dx], dx);
    for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = FaceCondition::Periodic {};
    }
    d.acceleration = g;
    d.baffles = vec![ThinWall { position: below, slip: true, ..wall(Axis::Y, 0.0) }];
    // The slowest transient of the taller side falls as exp(−π² ν t / 4h²).
    let (setup, mut flow) = prepare(&model(1.0, nu, d, step(9000.0 * dt, dt, None)), &[]);
    run_all(&setup, &mut flow);
    for cell in 0..flow.grid().len() {
        let y = flow.grid().centre(cell)[1];
        let (from_wall, h) = if y < below { (y, below) } else { (1.0 - y, 1.0 - below) };
        let u = flow.moments(cell).unwrap().1.map(|v| v * setup.velocity_scale());
        for a in 0..3 {
            let want = g[a] * from_wall * (2.0 * h - from_wall) / (2.0 * nu);
            assert!((u[a] - want).abs() < 1e-8, "y {y}: {} vs {want}", u[a]);
        }
    }
    let force = |name: &str| flow.forces()[flow.groups().iter().position(|g| g.name == name).unwrap()];
    let drag = force("y_min")[0];
    assert!(drag > 0.0, "{drag}");
    for side in ["baffle/Sheet/low", "baffle/Sheet/high"] {
        let [x, _, z] = force(side);
        assert!(x.abs() < 1e-9 * drag && z.abs() < 1e-9 * drag, "{side}: {x} {z} of {drag}");
    }
}
