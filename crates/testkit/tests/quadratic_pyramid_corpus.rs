//! A corpus part partitioned into hex20 and tet10 cells joined by pyramid13 elements.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use fieldcraft_engine::Session;
use fieldcraft_testkit::corpus;
use serde_json::json;

/// The relative allowance of the meshed volume against the part's closed-form volume.
const VOLUME_TOLERANCE: f64 = 1e-3;

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn stepped_block_has_a_valid_conforming_quadratic_transition() {
    let parts = corpus::parts().unwrap();
    let part = parts.iter().find(|p| p.name == "stepped-block").unwrap();
    let dir = std::env::temp_dir().join(format!("fieldcraft-pyramid-corpus-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("part.solidcraft");
    std::fs::write(&path, corpus::design_bytes(part).unwrap()).unwrap();

    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path})).unwrap();
    s.execute("geometry.datum", &json!({"name": "CutPlane", "by": {"type": "point_normal", "point": [30, 0, 0], "normal": [1, 0, 0]}})).unwrap();
    s.execute("geometry.partition", &json!({"name": "Cut", "datum": "CutPlane"})).unwrap();
    let mesh = s
        .execute("mesh.cells", &json!({"methods": {"Steps/a": "extrude", "Steps/b": "tet"}, "size": 5, "order": 2, "transition": "pyramid"}))
        .unwrap();
    let interfaces = mesh["interfaces"].as_array().unwrap();
    assert!(interfaces.iter().any(|i| i["joined"] == "pyramids"), "{mesh}");
    assert!(interfaces.iter().all(|i| i["joined"] != "tied"), "{mesh}");
    assert!(s.model.ties().is_empty());

    let kinds: std::collections::BTreeSet<_> = s.model.elements().values().map(|e| e.kind.name()).collect();
    assert_eq!(kinds.into_iter().collect::<Vec<_>>(), ["hex20", "pyramid13", "tet10"]);

    let quality = s.execute("mesh.quality", &json!({})).unwrap();
    assert_eq!(quality["invalid"]["count"], 0, "{quality}");
    assert_eq!(quality["undetermined"]["count"], 0, "{quality}");
    let volume = quality["volume"].as_f64().unwrap();
    let exact = part.volume.unwrap();
    assert!((volume - exact).abs() < VOLUME_TOLERANCE * exact, "{quality}");
    let duplicates = s.execute("mesh.check.duplicates", &json!({})).unwrap();
    assert_eq!(
        duplicates["counts"],
        json!({"coincident": 0, "cracks": 0, "duplicate_elements": 0, "free_edges": 0, "shell_free_edges": 0, "tied": 0}),
        "{duplicates}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
