//! The `fluid.lattice` kind on the results store: every member of a finite-volume-free lattice result reads back equal
//! to what was written, the cells lie in `Grid::index` order on disk, and hostile stored values are `Invalid`.

mod common;

use fieldcraft_io::Error;
use fieldcraft_io::rstore::ReadBudget;
use fieldcraft_io::rstore::kinds::lattice;
use fieldcraft_io::rstore::{Encoding, StepReader, StepWriter};
use fieldcraft_io::store::{Key, MemoryStore};
use fieldcraft_io::zarr::array::{Array, write_array};
use fieldcraft_lbm::steady::{Average, MonitorSample, SteadyReport, StopReason};
use fieldcraft_lbm::voxel::Grid;
use fieldcraft_lbm::{FluidResult, FluidStats, ForceHistory, Frame, HeatHistory, PortProperties, SolidResult, SurfaceHistory, ZoneHistory};
use fieldcraft_model::Collision;
use serde_json::{Value, json};

const BUDGET: u64 = 1 << 30;
const STEP: &str = "s-lattice";
/// The cells of the test grid, 4 by 3 by 2.
const CELLS: usize = 24;
/// Samples of every history in the test result.
const SAMPLES: usize = 5;

fn key(s: &str) -> Result<Key, Error> {
    Key::new(s)
}

fn grid(cells: [usize; 3]) -> Grid {
    Grid { origin: [-1.0, 0.5, 0.0], spacing: 0.25, cells }
}

/// A frame over `n` cells: the velocity, the pressure and the temperature in every cell; the density only when asked.
fn frame(time: f64, step: u64, n: usize, density: bool) -> Frame {
    Frame {
        time,
        step,
        velocity: (0..n).map(|i| [i as f32, 0.5, -(i as f32)]).collect(),
        pressure: (0..n).map(|i| 100.0 + i as f32).collect(),
        temperature: (0..n).map(|i| 300.0 + i as f32).collect(),
        fill: Vec::new(),
        density: if density { (0..n).map(|i| 1.2 + 0.01 * i as f32).collect() } else { Vec::new() },
        mass: 1.5 * step as f64,
    }
}

fn stats() -> FluidStats {
    FluidStats {
        validity: None,
        cells: CELLS,
        fluid_cells: CELLS - 2,
        steps: 100,
        time_step: 1e-4,
        end_time: 0.2,
        tau_plus: 0.6,
        tau_minus: 0.55,
        magic: 0.25,
        collision: Collision::Trt,
        shear_dependent_tau: None,
        velocity: 10.0,
        lattice_velocity: 0.05,
        mach: 0.03,
        cell_updates: 2400,
        backend: "cpu".into(),
        tau_thermal: Some(0.7),
        eddy_viscosity_ratio: None,
        frozen: None,
        free_surface: None,
        wall_links: None,
    }
}

/// A result with every optional part present: three frames (density in two of them), five history samples, two
/// force monitors (one over a body), a heat monitor, two zones (one with a fan rise, one without), a surface, two
/// conducting solids (one radiating, with no limit) and a steady report.
fn full() -> FluidResult {
    let history: Vec<f64> = (0..SAMPLES).map(|i| 0.1 * i as f64).collect();
    let series = |scale: f64| -> Vec<f64> { (0..SAMPLES).map(|i| scale * i as f64).collect() };
    FluidResult {
        port_properties: Some(PortProperties { density: 1.2, specific_heat: Some(1005.0) }),
        step: "Fluid flow".into(),
        grid: grid([4, 3, 2]),
        solid: (0..CELLS).map(|i| i == 5 || i == 17).collect(),
        open_faces: [true, false, true, true, false, false],
        openings: vec![fieldcraft_lbm::OpeningCells { name: "Vent".into(), face: fieldcraft_model::BoxFace::XMax, cells: [[0, 4], [0, 1], [0, 1]] }],
        frames: vec![frame(0.0, 0, CELLS, true), frame(0.1, 10, CELLS, true), frame(0.2, 20, CELLS, false)],
        history_times: history,
        forces: vec![
            ForceHistory { name: "lift".into(), body: Some("wing".into()), force: (0..SAMPLES).map(|i| [i as f64, 0.5, -1.0]).collect() },
            ForceHistory { name: "drag".into(), body: None, force: (0..SAMPLES).map(|i| [1.0, 0.0, 2.0 * i as f64]).collect() },
        ],
        heat: vec![HeatHistory { name: "heater".into(), body: Some("board".into()), power: series(10.0) }],
        baffles: Box::new(Vec::new()),
        zones: vec![
            ZoneHistory {
                name: "fan zone".into(),
                fan: true,
                actuator_disk: false,
                flow: series(0.2),
                pressure: series(3.0),
                fan_rise: series(1.5),
                share: 0.5,
            },
            ZoneHistory {
                name: "outlet".into(),
                fan: false,
                actuator_disk: true,
                flow: series(0.4),
                pressure: series(0.0),
                fan_rise: Vec::new(),
                share: 1.0,
            },
        ],
        stats: stats(),
        warnings: vec!["under-resolved near the lip".into(), "second ünïcode".into()],
        steady: Some(SteadyReport {
            reason: StopReason::Steady,
            tolerance: 1e-3,
            window: 0.05,
            quantities: vec!["lift".into(), "drag".into()],
            samples: vec![MonitorSample { step: 10, time: 0.1, values: vec![vec![1.0, 2.0, 3.0], vec![0.5]], changes: vec![None, Some(0.01)] }],
            message: Some("settled".into()),
            averages: vec![Average { from: 0.1, samples: 4, mean: vec![1.0], rms: vec![0.1], min: vec![0.9], max: vec![1.1] }],
        }),
        temperature_reference: 293.15,
        solids: vec![
            SolidResult {
                body: "board".into(),
                cells: vec![5],
                power: 2.5,
                power_share: 0.5,
                capacity_scale: 1.0,
                limit: None,
                radiated: series(0.25),
            },
            SolidResult {
                body: "case".into(),
                cells: vec![17],
                power: 1.0,
                power_share: 0.25,
                capacity_scale: 2.0,
                limit: Some(85.0),
                radiated: Vec::new(),
            },
        ],
        surface: Some(SurfaceHistory {
            min: (0..SAMPLES).map(|i| [0.0, 0.0, -(i as f64)]).collect(),
            max: (0..SAMPLES).map(|i| [1.0, 1.0, i as f64]).collect(),
            volume: series(0.01),
        }),
    }
}

/// A result with no frame, no history and no optional part.
fn minimal() -> FluidResult {
    FluidResult {
        port_properties: None,
        step: "Quiet".into(),
        grid: grid([4, 3, 2]),
        solid: vec![false; CELLS],
        open_faces: [false; 6],
        openings: Vec::new(),
        frames: Vec::new(),
        history_times: Vec::new(),
        forces: Vec::new(),
        heat: Vec::new(),
        baffles: Box::new(Vec::new()),
        zones: Vec::new(),
        stats: stats(),
        warnings: Vec::new(),
        steady: None,
        temperature_reference: 293.15,
        solids: Vec::new(),
        surface: None,
    }
}

/// Writes a result as one committed step, with the head changed by `edit` before its commit.
fn stored_with(r: &FluidResult, enc: Encoding, edit: impl FnOnce(&mut Value)) -> Result<MemoryStore, Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let (mut head, frames) = lattice::write(&mut store, &mut w, r, enc)?;
    edit(&mut head);
    let counts: Vec<(&str, u64)> = frames.iter().map(|(set, n)| (set.as_str(), *n)).collect();
    w.commit(&mut store, &head, &counts)?;
    Ok(store)
}

fn stored(r: &FluidResult) -> Result<MemoryStore, Error> {
    stored_with(r, Encoding::LOSSLESS, |_| {})
}

fn round_trip(r: &FluidResult) -> Result<FluidResult, Error> {
    let store = stored(r)?;
    lattice::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)
}

/// Replaces the array at `path` (relative to the step) with `edit` applied to its bytes; the row count follows from
/// the bytes left, one row being the bytes of the array's first dimension.
fn rewrite(store: &mut MemoryStore, path: &str, edit: impl FnOnce(&mut Vec<u8>, usize)) -> Result<(), Error> {
    let at = key(STEP)?;
    let at = path.split('/').try_fold(at, |k, segment| k.join(segment))?;
    let (mut meta, mut data) = {
        let array = Array::open(&*store, &at)?;
        let meta = array.meta().clone();
        let rows = meta.shape.first().copied().unwrap_or(0);
        let data = array.read_rows(0..rows, BUDGET)?;
        (meta, data)
    };
    let rows = meta.shape.first().copied().unwrap_or(0);
    let row_bytes = data.len().checked_div(rows as usize).unwrap_or(0);
    edit(&mut data, row_bytes);
    if let Some(first) = meta.shape.first_mut() {
        *first = data.len().checked_div(row_bytes).unwrap_or(0) as u64;
    }
    write_array(store, &at, &meta, &data)
}

fn is_invalid<T>(result: Result<T, Error>) -> bool {
    matches!(result, Err(Error::Invalid(_)))
}

/// Every member of a full result reads back equal: the frames, the optional density, the histories, the surface,
/// the sparse solid, the steady report and the head.
#[test]
fn full_result_round_trip() -> Result<(), Error> {
    let r = full();
    assert_eq!(round_trip(&r)?, r);
    Ok(())
}

/// A result with no frame, no history and no optional part reads back equal.
/// As many openings as a domain holds, with names as long as the model takes, are kept: they are more than a step's
/// metadata may be.
#[test]
fn long_opening_names_round_trip() -> Result<(), Error> {
    let mut r = full();
    let Some(vent) = r.openings.first().cloned() else { return Err(Error::Invalid("no opening".into())) };
    r.openings = (0..fieldcraft_model::fluids::MAX_OPENINGS)
        .map(|i| fieldcraft_lbm::OpeningCells { name: format!("{i:02}{}", "x".repeat(65_534)), ..vent.clone() })
        .collect();
    assert_eq!(round_trip(&r)?.openings, r.openings);
    // A name short of the openings is refused.
    let store = stored_with(&r, Encoding::LOSSLESS, |head| {
        if let Some(o) = head["openings"].as_array_mut() {
            o.pop();
        }
    })?;
    assert!(is_invalid(lattice::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)));
    Ok(())
}

#[test]
fn minimal_result_round_trip() -> Result<(), Error> {
    let r = minimal();
    assert_eq!(round_trip(&r)?, r);
    Ok(())
}

/// The cell at `Grid::index([1, 2, 3])` is stored at frame position (z=3, y=2, x=1) of the pressure lattice, and the
/// cells around it hold nothing.
#[test]
fn cell_order_matches_grid_index() -> Result<(), Error> {
    let cells = [4, 3, 5];
    let g = grid(cells);
    let index = g.index([1, 2, 3]);
    let mut r = minimal();
    r.grid = g;
    r.solid = vec![false; cells.iter().product()];
    let mut f = frame(0.0, 0, cells.iter().product(), false);
    f.pressure = (0..f.pressure.len()).map(|i| if i == index { 7.5 } else { 0.0 }).collect();
    r.frames = vec![f];
    let store = stored(&r)?;
    let path = key(STEP)?.join("frames")?.join("pressure")?;
    let array = Array::open(&store, &path)?;
    let bytes = array.read_region(&[0..1, 3..4, 2..3, 1..2], BUDGET)?;
    let value = f32::from_le_bytes(bytes.as_slice().try_into().map_err(|_| Error::Invalid("one value expected".into()))?);
    assert_eq!(value, 7.5);
    let neighbour = array.read_region(&[0..1, 3..4, 2..3, 2..3], BUDGET)?;
    assert_eq!(neighbour, 0.0f32.to_le_bytes());
    Ok(())
}

/// A grid spacing of zero in the stored head is `Invalid` at read.
#[test]
fn zero_grid_spacing_is_invalid_at_read() -> Result<(), Error> {
    let store = stored_with(&full(), Encoding::LOSSLESS, |head| head["grid"]["spacing"] = json!(0.0))?;
    assert!(is_invalid(lattice::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)));
    Ok(())
}

/// A pressure lattice that lost its last frame is `Invalid` at read: the committed frames no longer fit it.
#[test]
fn pressure_missing_its_last_frame_is_invalid() -> Result<(), Error> {
    let mut store = stored(&full())?;
    rewrite(&mut store, "frames/pressure", |data, row_bytes| data.truncate(data.len() - row_bytes))?;
    assert!(is_invalid(lattice::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)));
    Ok(())
}

/// A conducting solid whose cell is past the grid is `Invalid` at read.
#[test]
fn solid_cell_outside_grid_is_invalid() -> Result<(), Error> {
    let mut store = stored(&full())?;
    rewrite(&mut store, "tables/solids/cells_values", |data, _| {
        let len = data.len();
        data[len - 4..].copy_from_slice(&(CELLS as u32).to_le_bytes());
    })?;
    assert!(is_invalid(lattice::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)));
    Ok(())
}

/// A steady sample whose value counts claim more values than it holds is `Invalid` at read.
#[test]
fn steady_value_counts_past_the_values_are_invalid() -> Result<(), Error> {
    let mut store = stored(&full())?;
    rewrite(&mut store, "tables/steady_samples/value_counts_values", |data, _| {
        if let Some(first) = data.first_mut() {
            *first = 99;
        }
    })?;
    assert!(is_invalid(lattice::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)));
    Ok(())
}

/// A history whose time column lost a sample is `Invalid` at read, the monitors no longer matching it.
#[test]
fn history_missing_a_sample_is_invalid() -> Result<(), Error> {
    let mut store = stored(&full())?;
    rewrite(&mut store, "tables/history/time", |data, row_bytes| data.truncate(data.len() - row_bytes))?;
    assert!(is_invalid(lattice::read(&StepReader::open(&store, key(STEP)?, &ReadBudget::new(BUDGET))?)));
    Ok(())
}

/// Non-finite stats, temperature reference and steady report values read back bit for bit.
#[test]
fn non_finite_stats_and_steady_report_read_back_bit_for_bit() {
    let [payload, signalling, up, down] = common::ODD;
    let mut r = full();
    (r.stats.time_step, r.stats.end_time, r.stats.mach, r.stats.magic) = (payload, signalling, up, down);
    r.stats.tau_thermal = Some(payload);
    r.stats.eddy_viscosity_ratio = Some(down);
    r.temperature_reference = signalling;
    if let Some(report) = r.steady.as_mut() {
        (report.tolerance, report.window) = (up, payload);
        for sample in &mut report.samples {
            sample.time = down;
            sample.values = vec![vec![payload, up, signalling], vec![down]];
            sample.changes = vec![Some(payload), None];
        }
        for average in &mut report.averages {
            (average.from, average.mean, average.rms) = (signalling, vec![up], vec![payload]);
        }
    }
    common::assert_bit_exact(fieldcraft_io::results::SolvedRef::Fluid(&r));
}

/// A frame step above 2^53 cannot be stored exactly in a float64 column and is refused at write.
#[test]
fn frame_step_above_exact_limit_is_refused_at_write() -> Result<(), Error> {
    let mut r = full();
    r.frames[0].step = (1u64 << 53) + 1;
    assert!(is_invalid(stored(&r)));
    Ok(())
}

/// A streamed run fixes its optional fields when it declares the frame set: a field the first frame lacks but the
/// settings declare is pushed as NaN there and stored in later frames; an undeclared field is refused.
#[test]
fn streamed_fields_are_fixed_at_declaration() -> Result<(), Error> {
    let mut store = MemoryStore::new(BUDGET);
    let mut w = StepWriter::create(&mut store, key(STEP)?)?;
    let g = grid([4, 3, 2]);
    let frames = [frame(0.5, 10, CELLS, false), frame(1.0, 20, CELLS, true)];
    let mut set = w.frames(&mut store, "frames", "time", 2)?;
    let declared = lattice::Optional { temperature: true, fill: false, density: true };
    let layout = lattice::declare_frames(&mut store, &mut set, &g, declared, Encoding::LOSSLESS)?;
    lattice::push_frames(&mut store, &mut set, &layout, &frames)?;
    assert_eq!(set.flush(&mut store)?, 2);

    let mut other = w.frames(&mut store, "plain", "time", 1)?;
    let none = lattice::Optional { temperature: true, fill: false, density: false };
    let layout = lattice::declare_frames(&mut store, &mut other, &g, none, Encoding::LOSSLESS)?;
    let refused = lattice::push_frames(&mut store, &mut other, &layout, &frames[1..]);
    assert!(is_invalid(refused), "a frame holding undeclared density is refused");
    Ok(())
}

/// Every fixture reads back bit for bit with every array it wrote read, optional members absent or present.
#[test]
fn every_fixture_reads_back_with_every_array_read() {
    use fieldcraft_io::results::SolvedRef;
    for r in [full(), minimal()] {
        common::assert_bit_exact(SolvedRef::Fluid(&r));
    }
}
