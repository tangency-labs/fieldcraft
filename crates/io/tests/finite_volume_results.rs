//! The results part keeps a finite-volume fluid step (kind 8): it round-trips, an older part still
//! reads, and a damaged one is refused as hostile input.

use fieldcraft_fv::result::{ForceGroup, FvFrame, FvHistory, FvResult, FvStats, MonitorSeries, ProbeHistory, Reference, StopReason};
use fieldcraft_io::results::{self, Decoded, Solved, SolvedRef, StoredRef};
use fieldcraft_solver::StepResult;

/// A finite-volume result of three cells, two frames, one force group and one probe.
fn fv_result() -> FvResult {
    FvResult {
        step: "Flow".into(),
        cells: vec![3, 7, 9],
        frames: vec![
            FvFrame { time: 0.0, velocity: vec![[0.0; 3]; 3], pressure: vec![0.0; 3] },
            FvFrame { time: 0.5, velocity: vec![[1.0, -0.0, 2.5], [0.25, 0.5, 0.0], [-1.0, 0.0, 0.0]], pressure: vec![1.5, -2.0, 0.0] },
        ],
        history: FvHistory {
            times: vec![0.0, 0.5],
            groups: vec![ForceGroup {
                name: "Wall".into(),
                about: [0.0, 0.0, 0.0],
                forces: vec![[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]],
                moments: vec![[0.0; 3]; 2],
            }],
            probes: vec![ProbeHistory { at: [1.0, 2.0, 3.0], cell: Some(7), velocity: vec![[0.0; 3]; 2], pressure: vec![0.0, 1.0] }],
        },
        reference: Some(Reference { density: 1.2, speed: 10.0, length: 1.0, depth: 1.0, drag: [1.0, 0.0, 0.0], lift: [0.0, 0.0, 1.0] }),
        stats: FvStats {
            cells: 3,
            steps: 2,
            dt: 1e-3,
            sound_speed: 340.0,
            mach: 0.03,
            line_bound: 1.0,
            sweeps: 4,
            backend: "cpu".into(),
            seconds: 0.1,
            ns_per_cell_step: 5.0,
        },
        monitors: vec![MonitorSeries { id: "drag".into(), times: vec![0.0, 0.5], values: vec![1.0, 2.0] }],
        warnings: vec!["a note".into()],
        stop: StopReason::Completed {},
    }
}

/// A results part of one step whose result of `kind` is `payload`, with the current magic.
fn part(name: &str, kind: u8, payload: &[u8]) -> Vec<u8> {
    let mut out = results::MAGIC.to_vec();
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&(name.len() as u64).to_le_bytes());
    out.extend_from_slice(name.as_bytes());
    out.extend_from_slice(&[0; 32]);
    out.push(kind);
    out.extend_from_slice(&(payload.len() as u64).to_le_bytes());
    out.extend_from_slice(payload);
    out
}

/// A finite-volume result is kind 8 and reads back equal.
#[test]
fn a_finite_volume_result_round_trips() {
    let want = fv_result();
    let bytes = results::encode(&[("Flow", StoredRef { definition: [3; 32], result: SolvedRef::FluidFv(&want) })]).unwrap();
    let kind_at = 12 + 8 + "Flow".len() + 32;
    assert_eq!(bytes[kind_at], 8, "a finite-volume result is kind 8");
    let Decoded::Results(opened) = results::decode(&bytes).unwrap() else { panic!("results") };
    assert_eq!(opened.len(), 1);
    assert_eq!(opened[0].definition, [3; 32]);
    let Solved::FluidFv(back) = &opened[0].result else { panic!("a finite-volume result") };
    assert_eq!(**back, want);
    let again = results::encode(&[("Flow", StoredRef { definition: [3; 32], result: opened[0].result.as_ref() })]).unwrap();
    assert_eq!(again, bytes);
}

/// A part of the previous encoding (MCRSLT11, kind 7 magnetostatic and the kinds before it) still reads.
#[test]
fn an_older_part_is_read() {
    let heat = StepResult::Heat(fieldcraft_solver::HeatResult {
        step: "Heat".into(),
        nodes: vec![1, 2],
        times: vec![0.0],
        frames: vec![vec![293.15; 2]],
        flux: vec![[0.0; 3]; 2],
        elements: Vec::new(),
        reaction: vec![0.0; 2],
        loads: Vec::new(),
        applied_total: 0.0,
        reaction_total: 0.0,
        stats: Default::default(),
        warnings: Vec::new(),
        table_ranges: Vec::new(),
    });
    let mut older = results::encode(&[("Heat", StoredRef { definition: [4; 32], result: SolvedRef::Implicit(&heat) })]).unwrap();
    older[..8].copy_from_slice(b"MCRSLT11");
    let Decoded::Results(opened) = results::decode(&older).unwrap() else { panic!("an older part is read") };
    assert_eq!(opened.len(), 1);
    assert!(matches!(&opened[0].result, Solved::Implicit(StepResult::Heat(_))));
}

/// A damaged finite-volume result is refused, naming its step: a frame with a pressure too few,
/// and a payload cut anywhere is an error, never a panic.
#[test]
fn a_damaged_finite_volume_result_is_refused() {
    let mut short = fv_result();
    short.frames[1].pressure.pop();
    let payload = fieldcraft_io::codec::encode(&short).unwrap();
    let e = results::decode(&part("Flow", 8, &payload)).unwrap_err().to_string();
    assert!(e.contains("`Flow`") && e.contains("2 pressures"), "{e}");

    let whole = part("Flow", 8, &fieldcraft_io::codec::encode(&fv_result()).unwrap());
    for cut in 0..whole.len() {
        assert!(results::decode(&whole[..cut]).is_err(), "cut at {cut}");
    }
    let refused = results::encode(&[("Flow", StoredRef { definition: [3; 32], result: SolvedRef::FluidFv(&short) })]).unwrap_err();
    assert!(refused.to_string().contains("2 pressures"), "{refused}");
}
