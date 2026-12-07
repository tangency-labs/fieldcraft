use super::{assign_materials, face_at_x, together, verify};
use crate::cmd::datum::tests::scripted;
use crate::cmd::hex;
use crate::cmd::tet_join::strict::{cad_face, prepare};
use fieldcraft_geometry::FaceSurface;
use fieldcraft_mesh::region_surface::{FacePair, RegionInput, assemble};
use fieldcraft_mesh::surface::{BoundarySurface, FeatureKind, SurfaceOptions};
use fieldcraft_mesh::tet::{QualityOptions, geometry::AnalyticSurface};
use fieldcraft_model::GeometryRef;
use serde_json::json;

#[test]
fn replacing_a_planar_interface_keeps_the_distant_fillet_smooth() {
    let (_dir, s) = scripted(json!([
        {"command":"solid.box","params":{"length":20,"width":20,"height":20,"body_name":"A"}},
        {"command":"solid.fillet","params":{"edges":[[20,10,20]],"radius":2}},
        {"command":"solid.box","params":{"corner":[-20,0,0],"length":20,"width":20,"height":20,"operation":"new","body_name":"B"}}
    ]));
    let design = s.design.as_ref().unwrap();
    // Deliberately make the feature angle smaller than the turn between fillet facets.
    let angle = 1.0;
    let params = json!({"feature_angle":angle});
    let bodies = ["A", "B"].map(|name| {
        let shape = design.body(name).unwrap();
        let input = hex::shape_input(shape, Some(0.05)).unwrap();
        prepare(shape, &input, &params, QualityOptions { size: Some(5.0), ..Default::default() }).unwrap()
    });
    let fillet = bodies[0].analytic.iter().position(|f| matches!(f, Some(AnalyticSurface::Cylinder { .. }))).unwrap() as u32;
    let features = |s: &BoundarySurface, kind| {
        s.feature_edges().iter().filter(|e| e.kind == kind && e.triangles.iter().any(|&t| s.tri_face()[t as usize] == fillet)).count()
    };
    let before = &bodies[0].surface;
    let raw =
        BoundarySurface::new(before.points(), before.triangles(), before.tri_face(), &SurfaceOptions { feature_angle: angle, ..Default::default() })
            .unwrap();
    assert!(features(&raw, FeatureKind::Sharp) > 0);
    assert_eq!(features(before, FeatureKind::Sharp), 0);
    let rim = features(before, FeatureKind::FaceBoundary);
    assert!(rim > 0);

    let tags = ["A", "B"].map(|name| cad_face(&bodies, &face_at_x(&s, name, 0.0)).unwrap().1);
    let inputs = bodies.each_ref().map(|b| RegionInput { name: &b.name, surface: &b.surface, size: b.size, analytic: &b.analytic });
    let pair = FacePair { name: "Bond", regions: [1, 2], tags };
    let plc = assemble(&inputs, &[pair], fieldcraft_model::MAX_ELEMENTS).unwrap();
    assert!(plc.pair_facets[0].len() > 2);
    assert_eq!(features(&plc.surfaces[0], FeatureKind::Sharp), 0);
    assert_eq!(features(&plc.surfaces[0], FeatureKind::FaceBoundary), rim);
}

#[test]
fn rigidly_rotated_boxes_share_their_oblique_cad_face() {
    let (_dir, mut s) = scripted(json!([
        {"command":"component.create","params":{"name":"Pair"}},
        {"command":"solid.box","params":{"length":2,"width":3,"height":4,"body_name":"A"}},
        {"command":"solid.box","params":{"corner":[2,0,0],"length":2,"width":3,"height":4,"operation":"new","body_name":"B"}},
        {"command":"component.activate","params":{"component":"root"}},
        {"command":"occurrence.ground","params":{"occurrence":"Pair:1","grounded":false}},
        {"command":"occurrence.move","params":{"occurrence":"Pair:1","axis":[1,2,3],"angle":"37 deg"}}
    ]));
    let design = s.design.as_ref().unwrap();
    let pair = design.instance("Pair:1").unwrap();
    let center = pair.transform_point([2.0, 1.5, 2.0]);
    assert!(pair.axes()[0].iter().all(|&x| x != 0.0));
    // Pick the one analytic plane of each box containing the transformed interface center.
    let [a, b] = design.bodies.as_slice() else { panic!("expected two placed bodies") };
    let faces = [a, b].map(|shape| {
        let planes = shape.projection_surfaces().unwrap();
        let tag = planes
            .iter()
            .position(|f| {
                let Some(FaceSurface::Plane { normal, point }) = f else { return false };
                (0..3).map(|k| normal[k] * (center[k] - point[k])).sum::<f64>().abs() < 1e-10
            })
            .unwrap();
        GeometryRef::face(&shape.name, &shape.faces()[tag].name).unwrap()
    });
    assign_materials(&mut s, &faces);
    let r = s.execute("mesh.tet.generate", &together(&faces)).unwrap();
    assert!((r["volume"].as_f64().unwrap() - 48.0).abs() < 1e-8, "{r}");
    verify(&s, &faces, r["interfaces"][0]["triangles"].as_u64().unwrap() as usize);
}
