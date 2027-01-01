//! Heavy corpus integration and determinism tests for automatic 3D fillets-and-rounds
//! decomposition (`filleted-bracket` and `rounded-box`, #1265).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use fieldcraft_engine::Session;
use fieldcraft_testkit::corpus;
use serde_json::json;

fn open_part(part: &str, tag: &str) -> (Session, std::path::PathBuf) {
    let parts = corpus::parts().unwrap();
    let p = parts.iter().find(|p| p.name == part).unwrap();
    let dir = std::env::temp_dir().join(format!("fieldcraft-decompose-fillets-{}-{part}-{tag}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("part.solidcraft");
    std::fs::write(&path, corpus::design_bytes(p).unwrap()).unwrap();
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path})).unwrap();
    (s, dir)
}

fn verify_corpus_part(part: &str, size: f64) {
    for (order, expected_kind) in [(1u64, "hex8"), (2u64, "hex20")] {
        let (mut s1, dir1) = open_part(part, &format!("o{order}-a"));
        let r1 = s1.execute("mesh.hex.generate", &json!({"size": size, "order": order, "method": "decompose"})).unwrap();
        let b1 = &r1["bodies"][0];
        let elems1 = b1["elements"].as_u64().unwrap();
        let sj1 = b1["quality"]["min_scaled_jacobian"].as_f64().unwrap();
        assert_eq!(b1["method"], "decompose", "{part} order {order}: expected method decompose, got {r1}");
        assert_eq!(b1["kind"], expected_kind, "{part} order {order}: expected {expected_kind}, got {r1}");
        assert!(elems1 > 0, "{part} order {order}: expected hex elements, got {r1}");
        assert!(sj1 >= 0.2, "{part} order {order}: min_scaled_jacobian {sj1} < 0.2");

        // Second independent run must be bit-for-bit identical in method, element kind, count, nodes, and quality.
        let (mut s2, dir2) = open_part(part, &format!("o{order}-b"));
        let r2 = s2.execute("mesh.hex.generate", &json!({"size": size, "order": order, "method": "decompose"})).unwrap();
        let b2 = &r2["bodies"][0];
        assert_eq!(b2["method"], "decompose", "{part} order {order}: expected method decompose, got {r2}");
        assert_eq!(b2["kind"], expected_kind, "{part} order {order}: expected {expected_kind}, got {r2}");
        assert_eq!(b1["elements"], b2["elements"], "{part} order {order}: non-deterministic element count");
        assert_eq!(b1["nodes"], b2["nodes"], "{part} order {order}: non-deterministic node count");
        assert_eq!(
            b1["quality"]["min_scaled_jacobian"].as_f64().unwrap().to_bits(),
            b2["quality"]["min_scaled_jacobian"].as_f64().unwrap().to_bits(),
            "{part} order {order}: non-deterministic min scaled Jacobian"
        );

        assert_eq!(s1.model.nodes(), s2.model.nodes(), "{part} order {order}: node coordinates differ across runs");
        assert_eq!(s1.model.elements(), s2.model.elements(), "{part} order {order}: element connectivity differs across runs");

        std::fs::remove_dir_all(dir1).ok();
        std::fs::remove_dir_all(dir2).ok();
    }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn filleted_bracket_meshes_all_hex_deterministically() {
    verify_corpus_part("filleted-bracket", 3.5);
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn rounded_box_meshes_all_hex_deterministically() {
    verify_corpus_part("rounded-box", 2.5);
}
