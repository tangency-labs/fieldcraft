//! Regenerate the STEP comparison with the command in docs/meshing/literature.md.
use super::{Session, blocks, together};
use fieldcraft_model::units::to_geometry_point;
use serde_json::json;
use std::collections::BTreeSet;
use std::fmt::Write;

fn panel(svg: &mut String, s: &Session, name: &str, x: u32, fill: &str, stroke: &str) -> BTreeSet<[u32; 3]> {
    // Look along X at the 3 mm by 4 mm interface. Both views use 53 pixels per mm.
    let project = |node| {
        let [_, y, z] = to_geometry_point(s.model.node(node).unwrap().xyz);
        (f64::from(x) + 53.0 * y, 280.0 - 53.0 * z)
    };
    writeln!(svg, r#"<rect x="{x}" y="68" width="159" height="212" fill="{fill}"/>"#).unwrap();
    let mut triangles = BTreeSet::new();
    let mut edges = BTreeSet::new();
    for face in s.model.resolve_set(name).unwrap().faces {
        let mut tri: [u32; 3] = s.model.face_nodes(face).unwrap().try_into().unwrap();
        tri.sort_unstable();
        assert!(triangles.insert(tri));
        let [a, b, c] = tri;
        for (u, v) in [(a, b), (a, c), (b, c)] {
            if edges.insert((u, v)) {
                let (x1, y1) = project(u);
                let (x2, y2) = project(v);
                writeln!(svg, r#"<path d="M {x1:.2} {y1:.2} L {x2:.2} {y2:.2}" stroke="{stroke}" stroke-width="1" fill="none"/>"#).unwrap();
            }
        }
    }
    writeln!(svg, r#"<text x="{x}" y="306" font-size="14">{} triangles</text>"#, triangles.len()).unwrap();
    triangles
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn joint_tet4_svg() {
    let (_dir, mut s, faces) = blocks(2.0);
    for (name, face) in ["A", "B"].into_iter().zip(&faces) {
        s.execute("model.set.create", &json!({"name":name, "geometry":[face]})).unwrap();
    }
    s.execute("mesh.size.set", &json!({"name":"InsertSize","size":0.7,"bodies":[faces[1].body]})).unwrap();
    let mut svg = String::from(concat!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="800" height="358" viewBox="0 0 800 358" role="img" aria-labelledby="title desc">"#,
        r#"<title id="title">Two-block STEP assembly, viewed normal to the material interface</title>"#,
        r#"<desc id="desc">The two independent meshes have different triangular faces. "#,
        r#"Joint meshing gives both material domains the same triangles and global node labels.</desc>"#,
        r##"<rect width="800" height="358" fill="white"/><g font-family="system-ui, sans-serif" fill="#192633">"##,
        "\n"
    ));
    for (x, mode, params) in [(18, "independently", json!({"size":1.0,"meshing":{"type":"independent"}})), (420, "together", together(&faces))] {
        s.execute("mesh.tet.generate", &params).unwrap();
        let other = x + 190;
        writeln!(svg, r#"<text x="{x}" y="29" font-size="18" font-weight="600">Mesh bodies {mode}</text>"#).unwrap();
        write!(svg, r#"<text x="{x}" y="52" font-size="14">Body A · 1 mm</text>"#).unwrap();
        writeln!(svg, r#"<text x="{other}" y="52" font-size="14">Body B · 0.7 mm</text>"#).unwrap();
        let a = panel(&mut svg, &s, "A", x, "#edf6fa", "#266386");
        let b = panel(&mut svg, &s, "B", other, "#fbf1eb", "#9a492d");
        let shared = a.intersection(&b).count();
        assert!(!a.is_empty() && !b.is_empty());
        if mode == "together" {
            assert_eq!(a, b);
        } else {
            assert_eq!(shared, 0);
        }
        writeln!(svg, r#"<text x="{x}" y="337" font-size="15" font-weight="600">{shared} triangles with identical node labels</text>"#).unwrap();
    }
    svg.push_str("</g></svg>\n");

    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/meshing/joint-tet4.svg");
    if std::env::var("FIELDCRAFT_UPDATE_JOINT_SVG").as_deref() == Ok("1") {
        std::fs::write(&path, &svg).unwrap();
    }
    assert!(std::fs::read_to_string(path).unwrap() == svg, "regenerate joint-tet4.svg as described in docs/meshing/literature.md");
}
