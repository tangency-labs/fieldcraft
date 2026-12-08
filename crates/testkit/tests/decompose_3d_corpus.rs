//! Integration tests for automatic 3D hex decomposition on crossing and boolean corpus parts
//! (`cross-cylinders` and `sphere-on-plate`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use fieldcraft_engine::Session;
use fieldcraft_testkit::corpus;
use serde_json::{Value, json};

fn open(part: &str) -> (Session, std::path::PathBuf) {
    let parts = corpus::parts().unwrap();
    let p = parts.iter().find(|p| p.name == part).unwrap();
    let dir = std::env::temp_dir().join(format!("fieldcraft-decompose3d-{}-{part}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("part.solidcraft");
    std::fs::write(&path, corpus::design_bytes(p).unwrap()).unwrap();
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path})).unwrap();
    (s, dir)
}

fn body_min_sj(reply: &Value) -> f64 {
    reply["bodies"][0]["quality"]["min_scaled_jacobian"].as_f64().unwrap_or_else(|| panic!("missing min_scaled_jacobian in reply: {reply}"))
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn cross_cylinders_meshes_all_hex_deterministically() {
    let mut replies = Vec::new();
    for _ in 0..2 {
        let (mut s, dir) = open("cross-cylinders");
        let r1 = s.execute("mesh.hex.generate", &json!({"size": 3.5, "order": 1, "method": "decompose"})).unwrap();
        assert_eq!(r1["bodies"][0]["method"], "decompose", "{r1}");
        assert_eq!(r1["bodies"][0]["kind"], "hex8", "{r1}");
        let sj1 = body_min_sj(&r1);
        assert!(sj1 >= 0.2, "cross-cylinders hex8 min SJ {sj1} < 0.2: {r1}");

        let r2 = s.execute("mesh.hex.generate", &json!({"size": 3.5, "order": 2, "method": "decompose"})).unwrap();
        assert_eq!(r2["bodies"][0]["method"], "decompose", "{r2}");
        assert_eq!(r2["bodies"][0]["kind"], "hex20", "{r2}");
        let sj2 = body_min_sj(&r2);
        assert!(sj2 >= 0.2, "cross-cylinders hex20 min SJ {sj2} < 0.2: {r2}");
        std::fs::remove_dir_all(dir).ok();
        replies.push((r1, r2));
    }
    assert_eq!(replies[0].0["elements"], replies[1].0["elements"]);
    assert_eq!(body_min_sj(&replies[0].0).to_bits(), body_min_sj(&replies[1].0).to_bits());
    assert_eq!(replies[0].1["elements"], replies[1].1["elements"]);
    assert_eq!(body_min_sj(&replies[0].1).to_bits(), body_min_sj(&replies[1].1).to_bits());
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn sphere_on_plate_meshes_all_hex_deterministically() {
    let mut replies = Vec::new();
    for _ in 0..2 {
        let (mut s, dir) = open("sphere-on-plate");
        let r1 = s.execute("mesh.hex.generate", &json!({"size": 4.0, "order": 1, "method": "decompose"})).unwrap();
        assert_eq!(r1["bodies"][0]["method"], "decompose", "{r1}");
        assert_eq!(r1["bodies"][0]["kind"], "hex8", "{r1}");
        let sj1 = body_min_sj(&r1);
        assert!(sj1 >= 0.2, "sphere-on-plate hex8 min SJ {sj1} < 0.2: {r1}");

        let r2 = s.execute("mesh.hex.generate", &json!({"size": 4.0, "order": 2, "method": "decompose"})).unwrap();
        assert_eq!(r2["bodies"][0]["method"], "decompose", "{r2}");
        assert_eq!(r2["bodies"][0]["kind"], "hex20", "{r2}");
        let sj2 = body_min_sj(&r2);
        assert!(sj2 >= 0.2, "sphere-on-plate hex20 min SJ {sj2} < 0.2: {r2}");
        std::fs::remove_dir_all(dir).ok();
        replies.push((r1, r2));
    }
    assert_eq!(replies[0].0["elements"], replies[1].0["elements"]);
    assert_eq!(body_min_sj(&replies[0].0).to_bits(), body_min_sj(&replies[1].0).to_bits());
    assert_eq!(replies[0].1["elements"], replies[1].1["elements"]);
    assert_eq!(body_min_sj(&replies[0].1).to_bits(), body_min_sj(&replies[1].1).to_bits());
}
