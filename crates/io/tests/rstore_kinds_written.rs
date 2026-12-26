//! Kinds: a refused result leaves the step it writes over, an fv
//! head with members of a newer version still reads, and the lattice baffles and the cavity modes' quality round trip
//! bit for bit.

use fieldcraft_fv::result::{FvHistory, FvResult, FvStats, Reference, StopReason};
use fieldcraft_io::Error;
use fieldcraft_io::results::{Solved, SolvedRef};
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::{cavity, fv, lattice, read_solved, write_solved};
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_lbm::baffle::BaffleResult;
use fieldcraft_lbm::voxel::Grid;
use fieldcraft_lbm::{FluidResult, FluidStats, Frame};
use fieldcraft_model::Collision;
use fieldcraft_solver::analysis::Stats;
use fieldcraft_solver::cavity::{CavityMode, CavityResult};
use serde_json::json;

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-kinds-written";
/// The cells of the test grid, 2 by 2 by 1.
const CELLS: usize = 4;
/// The largest frame step a float64 column holds exactly, plus one: the lattice kind refuses it.
const INEXACT_STEP: u64 = (1 << 53) + 1;

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

fn grid() -> Grid {
    Grid { origin: [0.0; 3], spacing: 0.5, cells: [2, 2, 1] }
}

fn stats() -> FluidStats {
    FluidStats {
        validity: None,
        cells: CELLS,
        fluid_cells: CELLS,
        steps: 10,
        time_step: 1e-4,
        end_time: 0.01,
        tau_plus: 0.6,
        tau_minus: 0.55,
        magic: 0.25,
        collision: Collision::Trt,
        shear_dependent_tau: None,
        velocity: 10.0,
        lattice_velocity: 0.05,
        mach: 0.03,
        cell_updates: 40,
        backend: "cpu".into(),
        tau_thermal: None,
        eddy_viscosity_ratio: None,
        frozen: None,
        free_surface: None,
        wall_links: None,
    }
}

/// A frame over the test cells with the given step.
fn frame(step: u64) -> Frame {
    Frame {
        time: step as f64,
        step,
        velocity: vec![[1.0, 0.0, 0.0]; CELLS],
        pressure: vec![0.5; CELLS],
        temperature: Vec::new(),
        fill: Vec::new(),
        density: Vec::new(),
        mass: 1.0,
    }
}

/// A lattice result with one frame at `step` and the given baffles.
fn lattice_result(step: u64, baffles: Vec<BaffleResult>) -> FluidResult {
    FluidResult {
        port_properties: None,
        step: "Flow".into(),
        grid: grid(),
        solid: vec![false; CELLS],
        open_faces: [false; 6],
        openings: Vec::new(),
        frames: vec![frame(step)],
        history_times: Vec::new(),
        forces: Vec::new(),
        heat: Vec::new(),
        baffles: Box::new(baffles),
        zones: Vec::new(),
        stats: stats(),
        warnings: Vec::new(),
        steady: None,
        temperature_reference: 300.0,
        solids: Vec::new(),
        surface: None,
    }
}

/// A finite-volume result with a reference, so its head carries every optional member.
fn fv_result() -> FvResult {
    FvResult {
        step: "Flow".into(),
        cells: vec![3, 7],
        nodes: vec![1, 2],
        frames: Vec::new(),
        history: FvHistory { times: Vec::new(), groups: Vec::new(), probes: Vec::new() },
        reference: Some(Reference { density: 1.2, speed: 10.0, length: 1.0, depth: 0.1, drag: [1.0, 0.0, 0.0], lift: [0.0, 1.0, 0.0] }),
        stats: FvStats { cells: 2, steps: 1, dt: 1e-3, sound_speed: 340.0, mach: 0.03, line_bound: 1.0, sweeps: 1, backend: "cpu".into() },
        monitors: Vec::new(),
        warnings: Vec::new(),
        stop: StopReason::Completed {},
        normal: None,
        wall_cells: Vec::new(),
    }
}

/// A cavity result with two modes: one with a quality factor and one without.
fn cavity_result() -> CavityResult {
    CavityResult {
        step: "Cavity".into(),
        nodes: vec![4, 9],
        modes: vec![
            CavityMode { frequency: 1.0e9, field: vec![[0.0, 1.0, 0.0], [0.5, 0.0, -0.25]], quality: Some(123.5) },
            CavityMode { frequency: 2.0e9, field: vec![[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]], quality: None },
        ],
        order: 2,
        null_space: 1,
        stats: Stats::default(),
        warnings: Vec::new(),
    }
}

/// Writes a lattice result over the step `STEP` and reads the step back through the kind's dispatch.
fn lattice_back(store: &MemoryStore) -> Result<FluidResult, Error> {
    match read_solved(store, key(STEP)?, lattice::KIND, lattice::SCHEMA, &ReadBudget::new(BUDGET))? {
        Solved::Fluid(back) => Ok(*back),
        _ => Err(Error::Invalid("not a lattice result".into())),
    }
}

#[test]
fn a_refused_result_leaves_the_step_it_writes_over() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let good = lattice_result(0, Vec::new());
    write_solved(&mut store, key(STEP)?, SolvedRef::Fluid(&good), lattice::KIND, Encoding::LOSSLESS)?;

    let refused = lattice_result(INEXACT_STEP, Vec::new());
    let result = write_solved(&mut store, key(STEP)?, SolvedRef::Fluid(&refused), lattice::KIND, Encoding::LOSSLESS);
    assert!(matches!(result, Err(Error::Invalid(_))));

    let back = lattice_back(&store)?;
    assert_eq!(back.frames.len(), 1);
    assert_eq!(back.frames[0].step, 0);
    Ok(())
}

fn baffle_bits(b: &BaffleResult) -> (String, u64, Option<[u64; 2]>, Option<[u64; 2]>) {
    let pair = |p: Option<[f64; 2]>| p.map(|[a, b]| [a.to_bits(), b.to_bits()]);
    (b.name.clone(), b.area.to_bits(), pair(b.temperature), pair(b.heat_flux))
}

#[test]
fn lattice_baffles_round_trip_bit_for_bit() -> Result<(), Error> {
    let baffles = vec![
        BaffleResult { name: "plate".into(), area: 0.25, temperature: Some([310.125, 290.5]), heat_flux: Some([12.5, -12.5]) },
        BaffleResult { name: "screen".into(), area: 0.1, temperature: None, heat_flux: None },
    ];
    let r = lattice_result(0, baffles.clone());
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (head, sets) = lattice::write(&mut store, &mut w, &r, Encoding::LOSSLESS)?;
    let counts: Vec<(&str, u64)> = sets.iter().map(|(set, n)| (set.as_str(), *n)).collect();
    w.commit(&mut store, &head, &counts)?;

    let back = lattice::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)?;
    let got: Vec<_> = back.baffles.iter().map(baffle_bits).collect();
    let want: Vec<_> = baffles.iter().map(baffle_bits).collect();
    assert_eq!(got, want);
    Ok(())
}

#[test]
fn cavity_mode_quality_round_trips_bit_for_bit() -> Result<(), Error> {
    let r = cavity_result();
    let mut store = MemoryStore::new(BUDGET);
    write_solved(
        &mut store,
        key(STEP)?,
        SolvedRef::Implicit(&fieldcraft_solver::analysis::StepResult::Cavity(r.clone())),
        cavity::KIND,
        Encoding::LOSSLESS,
    )?;
    let back = match read_solved(&store, key(STEP)?, cavity::KIND, cavity::SCHEMA, &ReadBudget::new(BUDGET))? {
        Solved::Implicit(fieldcraft_solver::analysis::StepResult::Cavity(back)) => back,
        _ => return Err(Error::Invalid("not a cavity result".into())),
    };
    assert_eq!(back.modes.len(), 2);
    assert_eq!(back.modes[0].quality.map(f64::to_bits), Some(123.5f64.to_bits()));
    assert_eq!(back.modes[1].quality, None);
    assert_eq!(back.modes[0].frequency.to_bits(), r.modes[0].frequency.to_bits());
    Ok(())
}

#[test]
fn an_fv_head_with_members_of_a_newer_version_reads() -> Result<(), Error> {
    let r = fv_result();
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (mut head, sets) = fv::write(&mut store, &mut w, &r, Encoding::LOSSLESS)?;
    head["future"] = json!(1);
    head["stats"]["future"] = json!(1);
    head["reference"]["future"] = json!(1);
    let counts: Vec<(&str, u64)> = sets.iter().map(|(set, n)| (set.as_str(), *n)).collect();
    w.commit(&mut store, &head, &counts)?;

    let back = fv::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)?;
    assert_eq!(back, r);
    Ok(())
}
