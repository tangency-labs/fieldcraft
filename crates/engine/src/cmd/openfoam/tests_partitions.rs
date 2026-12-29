//! A decomposed case read in part, at times its ranks do not share, or on a mesh that changed
//! (issue #1913): each lattice cell would still find an OpenFOAM cell within reach.

use std::path::{Path, PathBuf};

use serde_json::{Value, json};

use super::MARKER;
use super::tests::{refusal, written_case};
use crate::Session;

fn vectors(items: &[String]) -> String {
    format!("internalField nonuniform List<vector> {}\n(\n{}\n)\n;\n", items.len(), items.join("\n"))
}

fn points(centres: &[[f64; 3]]) -> String {
    vectors(&centres.iter().map(|c| format!("({} {} {})", c[0], c[1], c[2])).collect::<Vec<_>>())
}

struct Split {
    _guard: crate::tests::TempDir,
    s: Session,
    case: PathBuf,
    /// The cell centres of each rank: the columns along X, alternating.
    centres: [Vec<[f64; 3]>; 2],
    /// A point in the first column of each rank, away from the plate (mm).
    points: [[f64; 3]; 2],
}

fn write_time(case: &Path, rank: usize, time: &str, pressure: f64) {
    let dir = case.join(format!("processor{rank}/{time}"));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("U"), "internalField uniform (1 0 0);\n").unwrap();
    std::fs::write(dir.join("p"), format!("internalField uniform {pressure};\n")).unwrap();
}

/// The marker with `processes` set, or taken out.
fn record(case: &Path, processes: Option<u32>) {
    let mut marker: Value = serde_json::from_str(&std::fs::read_to_string(case.join(MARKER)).unwrap()).unwrap();
    match processes {
        Some(n) => marker["processes"] = json!(n),
        None => {
            marker.as_object_mut().unwrap().remove("processes");
        }
    }
    std::fs::write(case.join(MARKER), marker.to_string()).unwrap();
}

/// The plate's case run on two ranks up to 0.25 and 0.5 s: 2 m²/s² on rank 0 and 4 on rank 1.
fn split() -> Split {
    let (guard, s, case, min, max) = written_case(&[]);
    let n: Vec<usize> = (0..3).map(|a| ((max[a] - min[a]) / 5.0).round() as usize).collect();
    let mut centres = [Vec::new(), Vec::new()];
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let at = [i, j, k];
                centres[i % 2].push([0, 1, 2].map(|a| (min[a] + (at[a] as f64 + 0.5) * 5.0) / 1000.0));
            }
        }
    }
    for (rank, c) in centres.iter().enumerate() {
        std::fs::create_dir_all(case.join(format!("processor{rank}/0"))).unwrap();
        std::fs::write(case.join(format!("processor{rank}/0/C")), points(c)).unwrap();
        for t in ["0.25", "0.5"] {
            write_time(&case, rank, t, 2.0 * (rank + 1) as f64);
        }
    }
    record(&case, Some(2));
    let points = [2.5, 7.5].map(|x| [min[0] + x, min[1] + 2.5, min[2] + 2.5]);
    Split { _guard: guard, s, case, centres, points }
}

impl Split {
    fn read(&mut self, extra: Value) -> Value {
        let mut params = json!({"path": self.case.to_str().unwrap()});
        for (k, v) in extra.as_object().into_iter().flatten() {
            params[k.as_str()] = v.clone();
        }
        self.s.execute("results.openfoam", &params).unwrap()
    }

    /// The gauge pressures (MPa) in the first column of each rank.
    fn pressures(&mut self) -> [f64; 2] {
        let r = self.s.execute("solve.probe", &json!({"step": "Flow", "points": self.points})).unwrap();
        [0, 1].map(|i| r["points"][i]["pressure"].as_f64().unwrap())
    }
}

fn is(pressures: [f64; 2], want: [f64; 2]) -> bool {
    pressures.iter().zip(want).all(|(p, w)| (p - w).abs() < 1e-6 * w)
}

#[test]
fn a_missing_rank_is_refused_and_the_last_result_kept() {
    let mut c = split();
    let r = c.read(json!({}));
    assert_eq!((r["partitions"].clone(), r["warnings"].clone()), (json!({"read": 2, "expected": 2, "verified": true}), json!([])), "{r}");
    // 1000 kg/m³ times 2 and 4 m²/s².
    assert!(is(c.pressures(), [2e-3, 4e-3]), "{:?}", c.pressures());
    let away = c.case.join("elsewhere");
    std::fs::rename(c.case.join("processor1"), &away).unwrap();
    let e = refusal(&mut c.s, &c.case, json!({}));
    assert!(e.contains("written for 2 processors and has 1"), "{e}");
    assert!(is(c.pressures(), [2e-3, 4e-3]), "a refused read replaced the result: {:?}", c.pressures());
    // A case of before the count was recorded: read, and said to be unverified.
    record(&c.case, None);
    let r = c.read(json!({}));
    assert_eq!(r["partitions"], json!({"read": 1, "expected": null, "verified": false}), "{r}");
    assert!(r["warnings"][0].as_str().is_some_and(|w| w.contains("does not record how many processors")), "{r}");
}

#[test]
fn a_time_only_one_rank_has_is_refused_unless_left_out() {
    let mut c = split();
    write_time(&c.case, 1, "0.4", 4.0);
    let e = refusal(&mut c.s, &c.case, json!({}));
    assert!(e.contains("processor1 has results at 0.4 s and processor0 has none"), "{e}");
    assert_eq!(c.read(json!({"to": 0.3}))["frames"], 1);
    write_time(&c.case, 0, "0.4", 2.0);
    assert_eq!(c.read(json!({}))["frames"], 3);
}

#[test]
fn a_mesh_that_changed_is_refused() {
    let mut c = split();
    let own = c.case.join("processor0/0.5/C");
    // The same centres written again are the same mesh.
    std::fs::write(&own, points(&c.centres[0])).unwrap();
    assert_eq!(c.read(json!({}))["frames"], 2);
    // The same set in another order: the fields of 0.5 s belong to other cells than 0/C says.
    let reversed: Vec<[f64; 3]> = c.centres[0].iter().rev().copied().collect();
    std::fs::write(&own, points(&reversed)).unwrap();
    let e = refusal(&mut c.s, &c.case, json!({}));
    assert!(e.contains("the mesh changed"), "{e}");
    assert_eq!(c.read(json!({"to": 0.3}))["frames"], 1, "the time before the change still reads");
    std::fs::remove_file(&own).unwrap();
    std::fs::create_dir_all(c.case.join("processor1/0.25/polyMesh")).unwrap();
    let e = refusal(&mut c.s, &c.case, json!({}));
    assert!(e.contains("polyMesh") && e.contains("the mesh changed"), "{e}");
}

#[test]
fn a_reconstructed_case_is_read_first_and_says_what_it_lacks() {
    let mut c = split();
    std::fs::create_dir_all(c.case.join("0")).unwrap();
    let all: Vec<[f64; 3]> = c.centres.concat();
    std::fs::write(c.case.join("0/C"), points(&all)).unwrap();
    std::fs::create_dir_all(c.case.join("0.25")).unwrap();
    std::fs::write(c.case.join("0.25/U"), "internalField uniform (1 0 0);\n").unwrap();
    std::fs::write(c.case.join("0.25/p"), "internalField uniform 3;\n").unwrap();
    let r = c.read(json!({}));
    assert!(r["source"] == "reconstructed" && r["frames"] == 1 && r["partitions"].is_null(), "{r}");
    assert!(r["warnings"][0].as_str().is_some_and(|w| w.contains("processor0 has results at 0.5 s")), "{r}");
    assert!(is(c.pressures(), [3e-3, 3e-3]), "{:?}", c.pressures());
    assert_eq!(c.read(json!({"to": 0.3}))["warnings"], json!([]));
}

/// A mesh written before the selected times is refused even in a time that is not read.
#[test]
fn a_mesh_written_before_the_selected_times_is_refused() {
    let mut c = split();
    std::fs::create_dir_all(c.case.join("processor1/0.25/polyMesh")).unwrap();
    let e = refusal(&mut c.s, &c.case, json!({"from": 0.5}));
    assert!(e.contains("polyMesh") && e.contains("the mesh changed"), "{e}");
}

/// A polyMesh that is a link is still a mesh, though the link is not followed.
#[cfg(unix)]
#[test]
fn a_polymesh_link_in_a_time_without_centres_is_refused() {
    let mut c = split();
    let at = c.case.join("processor1/0.25");
    std::fs::create_dir_all(&at).unwrap();
    std::os::unix::fs::symlink(c.case.join("processor0"), at.join("polyMesh")).unwrap();
    let e = refusal(&mut c.s, &c.case, json!({}));
    assert!(e.contains("polyMesh") && e.contains("the mesh changed"), "{e}");
}
