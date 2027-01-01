//! Original handwritten fixtures, independently derived from the manual's reference elements.
use super::*;

type Block = (u8, u32, u32, Vec<(u32, Vec<u32>)>);

fn file(nodes: &[(u32, [f64; 3])], blocks: &[Block], prefix: &str) -> String {
    let tags: Vec<_> = nodes.iter().map(|n| n.0).collect();
    let mut text = format!(
        "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n{prefix}$Nodes\n1 {} {} {}\n3 1 0 {}\n",
        nodes.len(),
        tags.iter().min().unwrap(),
        tags.iter().max().unwrap(),
        nodes.len()
    );
    for (tag, _) in nodes {
        text.push_str(&format!("{tag}\n"));
    }
    for (_, [x, y, z]) in nodes {
        text.push_str(&format!("{x} {y} {z}\n"));
    }
    let labels: Vec<_> = blocks.iter().flat_map(|b| b.3.iter().map(|e| e.0)).collect();
    text.push_str(&format!(
        "$EndNodes\n$Elements\n{} {} {} {}\n",
        blocks.len(),
        labels.len(),
        labels.iter().min().unwrap(),
        labels.iter().max().unwrap()
    ));
    for (dim, entity, code, records) in blocks {
        text.push_str(&format!("{dim} {entity} {code} {}\n", records.len()));
        for (tag, nodes) in records {
            text.push_str(&tag.to_string());
            for node in nodes {
                text.push_str(&format!(" {node}"));
            }
            text.push('\n');
        }
    }
    text.push_str("$EndElements\n");
    text
}

fn read(text: &str) -> Imported {
    read_msh(text, Limits { nodes: 1000, elements: 1000, members: 10000 }, Unmatched::Refuse).unwrap()
}
fn tet() -> String {
    file(&[(10, [0., 0., 0.]), (20, [1., 0., 0.]), (30, [0., 1., 0.]), (40, [0., 0., 1.])], &[(3, 1, 4, vec![(77, vec![10, 20, 30, 40])])], "")
}

/// The binary form of an ASCII fixture, written from the manual's record layout: `int` tags of
/// entities and groups, `size_t` counts and tags of nodes and elements, `double` coordinates.
fn binary(text: &str, big: bool, size: usize) -> Vec<u8> {
    let int = |out: &mut Vec<u8>, word: &str| {
        let v: i32 = word.parse().unwrap();
        out.extend(if big { v.to_be_bytes() } else { v.to_le_bytes() });
    };
    let wide = |out: &mut Vec<u8>, word: &str| {
        let v: u64 = word.parse().unwrap();
        let (most_first, least_first) = (v.to_be_bytes(), v.to_le_bytes());
        out.extend(if big { &most_first[8 - size..] } else { &least_first[..size] });
    };
    let real = |out: &mut Vec<u8>, word: &str| {
        let v: f64 = word.parse().unwrap();
        out.extend(if big { v.to_be_bytes() } else { v.to_le_bytes() });
    };
    let mut out = Vec::new();
    for part in text.split('$').filter(|p| !p.is_empty()) {
        let (name, body) = part.split_once('\n').unwrap();
        if name.starts_with("End") {
            // After the text of the names there is a line end already.
            out.extend(format!("{}${name}\n", if name == "EndPhysicalNames" { "" } else { "\n" }).bytes());
            continue;
        }
        out.extend(format!("${name}\n").bytes());
        let mut lines = body.lines().map(|l| l.split_whitespace().collect::<Vec<_>>());
        match name {
            "MeshFormat" => {
                out.extend(format!("4.1 1 {size}\n").bytes());
                int(&mut out, "1");
            }
            "Entities" => {
                let counts = lines.next().unwrap();
                counts.iter().for_each(|w| wide(&mut out, w));
                for line in lines {
                    // A point has its coordinates, the others a box and their bounding entities.
                    let point = line.len() < 8;
                    let reals = if point { 3 } else { 6 };
                    int(&mut out, line[0]);
                    line[1..=reals].iter().for_each(|w| real(&mut out, w));
                    let mut rest = &line[reals + 1..];
                    for _ in 0..if point { 1 } else { 2 } {
                        let n: usize = rest[0].parse().unwrap();
                        wide(&mut out, rest[0]);
                        rest[1..=n].iter().for_each(|w| int(&mut out, w));
                        rest = &rest[n + 1..];
                    }
                }
            }
            "Nodes" | "Elements" => {
                lines.next().unwrap().iter().for_each(|w| wide(&mut out, w));
                while let Some(block) = lines.next() {
                    block[..3].iter().for_each(|w| int(&mut out, w));
                    wide(&mut out, block[3]);
                    let n: usize = block[3].parse().unwrap();
                    lines.by_ref().take(n).flatten().for_each(|w| wide(&mut out, w));
                    if name == "Nodes" {
                        lines.by_ref().take(n).flatten().for_each(|w| real(&mut out, w));
                    }
                }
            }
            _ => out.extend(body.bytes()),
        }
    }
    out
}

fn read_binary_file(text: &str, big: bool, size: usize) -> Imported {
    read_msh(binary(text, big, size), Limits { nodes: 1000, elements: 1000, members: 10000 }, Unmatched::Refuse).unwrap()
}

/// #1976: the same mesh in text and in every binary form gives the same model.
#[test]
fn binary_files_read_as_their_text_does() {
    let prefix = "$PhysicalNames\n2\n3 1 \"pair\"\n2 2 \"interface\"\n$EndPhysicalNames\n$Entities\n0 0 1 1\n1 0 0 0 1 1 0 1 2 1 -7\n1 0 0 -1 1 1 1 1 1 1 1\n$EndEntities\n";
    let nodes = [(11, [0., 0., 0.]), (71, [0.1, 0., 0.]), (97, [0., 0.1, 0.]), (503, [0., 0., 0.1]), (904, [0., 0., -0.1])];
    let blocks = [(3, 1, 4, vec![(310, vec![11, 71, 97, 503]), (620, vec![11, 97, 71, 904])]), (2, 1, 2, vec![(9, vec![11, 71, 97])])];
    let two = file(&nodes, &blocks, prefix);
    let model = read(&two).model;
    assert_eq!(model.set("pair").unwrap().elements, [310, 620]);
    assert_eq!(model.set("interface").unwrap().faces, [ElementFace { element: 310, face: 1 }, ElementFace { element: 620, face: 1 }]);
    assert_eq!(model.node(503).unwrap().xyz, [0., 0., 0.1]);
    for text in [two, physical_tet()] {
        let expected = read(&text).model;
        for (big, size) in [(false, 8), (true, 8), (false, 4), (true, 4)] {
            assert_eq!(read_binary_file(&text, big, size).model, expected, "big-endian {big}, size_t of {size}");
        }
    }
}

#[test]
fn hostile_binary_files_are_refused() {
    let limits = Limits { nodes: 1000, elements: 1000, members: 10000 };
    let good = binary(&physical_tet(), false, 8);
    let complete = good.len() - 1;
    for end in 0..complete {
        assert!(read_msh(&good[..end], limits, Unmatched::Refuse).is_err(), "byte {end}");
    }
    // Damaged anywhere, a file gives a mesh or an error.
    for at in 0..good.len() {
        for byte in [0, 1, 0x7f, 0xff] {
            let mut bad = good.clone();
            bad[at] = byte;
            let _ = read_msh(&bad, limits, Unmatched::Refuse);
        }
    }
    let refused = |bytes: &[u8], message: &str| {
        let e = read_msh(bytes, limits, Unmatched::Refuse).unwrap_err().to_string();
        assert!(e.contains(message), "`{message}` is not in: {e}");
    };
    let find = |bytes: &[u8], what: &[u8]| bytes.windows(what.len()).position(|w| w == what).unwrap() + what.len();
    let with = |after: &[u8], value: &[u8]| {
        let mut bytes = good.clone();
        let at = find(&bytes, after);
        bytes[at..at + value.len()].copy_from_slice(value);
        bytes
    };
    refused(&with(b"4.1 1 8\n", &2i32.to_le_bytes()), "byte-order marker");
    refused(&with(b"$MeshFormat\n", b"2.2"), "version 2.2");
    refused(&with(b"4.1 1 ", b"2"), "data size must be 4 or 8");
    // The first block of nodes: counts and tags beyond any limit.
    refused(&with(b"$Nodes\n", &u64::MAX.to_le_bytes()), "node block count");
    let first_tag = [1u64.to_le_bytes(), 4u64.to_le_bytes(), 1u64.to_le_bytes(), 4u64.to_le_bytes()].concat();
    let block = [3i32.to_le_bytes(), 1i32.to_le_bytes(), 0i32.to_le_bytes()].concat();
    let before = [first_tag, block, 4u64.to_le_bytes().to_vec()].concat();
    refused(&with(&before, &(1u64 << 32).to_le_bytes()), "node tag");
    // The length of an unknown section is not known.
    let mut more = good.clone();
    more.extend(b"$Periodic\n\0\0\0\0\n$EndPeriodic\n");
    refused(&more, "$Periodic is not read");
    let mut partitioned = good.clone();
    partitioned.extend(b"$PartitionedEntities\n");
    refused(&partitioned, "partitioned");
    // A text body under a binary header.
    refused(tet().replace("4.1 0 8", "4.1 1 8").as_bytes(), "byte-order marker");
}

#[test]
fn sparse_labels_and_ignored_sections_survive() {
    let text = tet().replace("$Nodes", "$Comments\noriginal handwritten fixture\n$EndComments\n$Nodes");
    let out = read(&text);
    assert_eq!(out.model.nodes().keys().copied().collect::<Vec<_>>(), [10, 20, 30, 40]);
    assert_eq!(out.model.element(77).unwrap().nodes, [10, 20, 30, 40]);
    assert_eq!(out.skipped_sections, ["Comments"]);
}

#[test]
fn all_supported_kinds_preserve_the_reference_midpoint_edges() {
    let line = vec![[0., 0., 0.], [1., 0., 0.]];
    let tri = vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]];
    let quad = vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
    let tet = vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let wedge = vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [0., 1., 1.]];
    let hex = vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
    // Gmsh diagram edges, independent of the production permutation tables.
    let cases = [
        (1, ElementKind::Rod2, line.clone(), vec![]),
        (8, ElementKind::Rod3, line, vec![[0, 1]]),
        (2, ElementKind::Tri3, tri.clone(), vec![]),
        (9, ElementKind::Tri6, tri, vec![[0, 1], [1, 2], [2, 0]]),
        (3, ElementKind::Quad4, quad.clone(), vec![]),
        (16, ElementKind::Quad8, quad, vec![[0, 1], [1, 2], [2, 3], [3, 0]]),
        (4, ElementKind::Tet4, tet.clone(), vec![]),
        (11, ElementKind::Tet10, tet, vec![[0, 1], [1, 2], [2, 0], [0, 3], [2, 3], [1, 3]]),
        (6, ElementKind::Wedge6, wedge, vec![]),
        (5, ElementKind::Hex8, hex.clone(), vec![]),
        (17, ElementKind::Hex20, hex, vec![[0, 1], [0, 3], [0, 4], [1, 2], [1, 5], [2, 3], [2, 6], [3, 7], [4, 5], [4, 7], [5, 6], [6, 7]]),
    ];
    for (code, kind, mut xyz, mids) in cases {
        let corners = xyz.len();
        for [a, b] in mids {
            xyz.push(std::array::from_fn(|i| (xyz[a][i] + xyz[b][i]) / 2.));
        }
        let nodes: Vec<_> = xyz.iter().enumerate().map(|(i, &p)| (100 + 3 * i as u32, p)).collect();
        let text = file(&nodes, &[(kind.dimension(), 1, code, vec![(900, nodes.iter().map(|n| n.0).collect())])], "");
        let out = read(&text);
        assert_eq!(read_binary_file(&text, true, 8).model, out.model, "{kind:?} in binary");
        let e = out.model.element(900).unwrap();
        assert_eq!(e.kind, kind);
        assert_eq!(&e.nodes[..corners], &nodes[..corners].iter().map(|n| n.0).collect::<Vec<_>>());
        for edge in kind.edges().iter().filter(|e| e.len() == 3) {
            let at = |i: usize| out.model.node(e.nodes[edge[i]]).unwrap().xyz;
            assert_eq!(at(2), std::array::from_fn(|i| (at(0)[i] + at(1)[i]) / 2.), "{kind:?} {edge:?}");
        }
    }
}

fn physical_tet() -> String {
    let prefix = "$PhysicalNames\n4\n3 1 \"solid\"\n2 2 \"wall\"\n1 3 \"rim\"\n0 4 \"vertex\"\n$EndPhysicalNames\n$Entities\n1 1 1 1\n1 0 0 0 1 4\n1 0 0 0 1 0 0 1 3 0\n1 0 0 0 1 1 0 1 2 0\n1 0 0 0 1 1 1 1 1 0\n$EndEntities\n";
    file(
        &[(1, [0., 0., 0.]), (2, [1., 0., 0.]), (3, [0., 1., 0.]), (4, [0., 0., 1.])],
        &[
            (3, 1, 4, vec![(10, vec![1, 2, 3, 4])]),
            (2, 1, 2, vec![(20, vec![1, 3, 2])]),
            (1, 1, 1, vec![(30, vec![1, 2])]),
            (0, 1, 15, vec![(40, vec![1])]),
        ],
        prefix,
    )
}

#[test]
fn physical_boundaries_select_sides_without_adding_stiffness() {
    let m = read(&physical_tet()).model;
    assert_eq!(m.elements().len(), 1);
    assert_eq!(m.set("solid").unwrap().elements, [10]);
    assert_eq!(m.set("wall").unwrap().faces, [ElementFace { element: 10, face: 1 }]);
    assert_eq!(m.set("rim").unwrap().edges, [ElementEdge { element: 10, edge: 1 }]);
    assert_eq!(m.set("vertex").unwrap().nodes, [1]);
    for name in ["solid", "wall", "rim", "vertex"] {
        assert!(m.resolve_set(name).is_ok());
    }
    let unnamed = physical_tet().replace("$PhysicalNames\n4\n3 1 \"solid\"\n2 2 \"wall\"\n1 3 \"rim\"\n0 4 \"vertex\"\n$EndPhysicalNames\n", "");
    assert!(read(&unnamed).model.set("physical_2_2").is_some());
}

#[test]
fn an_internal_physical_surface_selects_both_adjacent_faces() {
    let prefix =
        "$PhysicalNames\n1\n2 2 \"interface\"\n$EndPhysicalNames\n$Entities\n0 0 1 1\n1 0 0 0 1 1 0 1 2 0\n1 0 0 -1 1 1 1 0 0\n$EndEntities\n";
    let text = file(
        &[(1, [0., 0., 0.]), (2, [1., 0., 0.]), (3, [0., 1., 0.]), (4, [0., 0., 1.]), (5, [0., 0., -1.])],
        &[(3, 1, 4, vec![(10, vec![1, 2, 3, 4]), (11, vec![1, 3, 2, 5])]), (2, 1, 2, vec![(20, vec![1, 2, 3])])],
        prefix,
    );
    let m = read(&text).model;
    assert_eq!(m.elements().len(), 2);
    assert_eq!(m.set("interface").unwrap().faces, [ElementFace { element: 10, face: 1 }, ElementFace { element: 11, face: 1 }]);
    assert_eq!(m.resolve_set("interface").unwrap().nodes, [1, 2, 3]);
}

#[test]
fn late_entities_are_resolved_and_missing_entity_references_refuse() {
    let text = physical_tet();
    let start = text.find("$Entities\n").unwrap();
    let end = text.find("$EndEntities\n").unwrap() + "$EndEntities\n".len();
    let entities = &text[start..end];
    let late = text.replace(entities, "") + entities;
    assert_eq!(read(&late).model, read(&text).model);
    let missing = late.replace("3 1 0 4\n", "3 9 0 4\n");
    assert!(read_msh(&missing, Limits::default(), Unmatched::Refuse).unwrap_err().to_string().contains("missing entity (3, 9)"));
    let empty = tet().replace("$Nodes", "$Entities\n0 0 0 0\n$EndEntities\n$Nodes");
    assert!(read_msh(&empty, Limits::default(), Unmatched::Refuse).unwrap_err().to_string().contains("missing entity"));
}

#[test]
fn a_surface_mesh_keeps_its_shell_and_maps_physical_curves_to_edges() {
    let prefix = "$PhysicalNames\n3\n2 1 \"plate\"\n1 1 \"edge\"\n0 1 \"corner\"\n$EndPhysicalNames\n$Entities\n1 1 1 0\n1 0 0 0 1 1\n1 0 0 0 1 0 0 1 1 0\n1 0 0 0 1 1 0 1 1 0\n$EndEntities\n";
    let text = file(
        &[(1, [0., 0., 0.]), (2, [1., 0., 0.]), (3, [1., 1., 0.]), (4, [0., 1., 0.])],
        &[(2, 1, 3, vec![(10, vec![1, 2, 3, 4])]), (1, 1, 1, vec![(20, vec![1, 2])]), (0, 1, 15, vec![(30, vec![1])])],
        prefix,
    )
    .replace("3 1 0 4\n", "2 1 0 4\n");
    let m = read(&text).model;
    assert_eq!(m.elements().len(), 1);
    assert_eq!(m.element(10).unwrap().kind, ElementKind::Quad4);
    assert_eq!(m.set("plate").unwrap().elements, [10]);
    assert_eq!(m.set("edge").unwrap().edges, [ElementEdge { element: 10, edge: 1 }]);
    assert_eq!(m.set("corner").unwrap().nodes, [1]);
    let missing = text.replace("20 1 2\n", "20 1 3\n");
    assert!(read_msh(&missing, Limits::default(), Unmatched::Shell).unwrap_err().to_string().contains("matches no element edge"));
    let duplicate = tet().replace("1 1 77 77\n3 1 4 1\n77 10 20 30 40", "1 2 77 77\n3 1 4 2\n77 10 20 30 40\n77 10 20 30 40");
    assert!(read_msh(&duplicate, Limits::default(), Unmatched::Refuse).unwrap_err().to_string().contains("duplicate element tag 77"));
}

#[test]
fn parametric_coordinates_are_consumed() {
    let text = tet()
        .replace("3 1 0 4\n", "3 1 1 4\n")
        .replace("0 0 0\n1 0 0\n0 1 0\n0 0 1\n", "0 0 0 .1 .2 .3\n1 0 0 .4 .5 .6\n0 1 0 .7 .8 .9\n0 0 1 .1 .2 .3\n");
    assert_eq!(read(&text).model, read(&tet()).model);
}

#[test]
fn hostile_and_truncated_files_never_panic() {
    let good = physical_tet();
    let complete = good.trim_end();
    for end in 0..complete.len() {
        let result = std::panic::catch_unwind(|| read_msh(&complete[..end], Limits::default(), Unmatched::Refuse));
        assert!(result.is_ok_and(|r| r.is_err()), "byte {end}");
    }
    for (from, to, message) in [
        ("4.1 0 8", "2.2 0 8", "version 2.2"),
        ("1 4 10 40", "1 1000000000000000000 10 40", "node count"),
        ("1 4 10 40", "1 -4 10 40", "node count"),
        ("10\n20\n", "0\n20\n", "node tag"),
        ("10\n20\n", "4294967296\n20\n", "node tag"),
        ("0 0 0\n1 0 0", "NaN 0 0\n1 0 0", "coordinate"),
        ("0 0 0\n1 0 0", "1e400 0 0\n1 0 0", "coordinate"),
        ("10\n20\n", "20\n20\n", "duplicate node"),
        ("77 10 20 30 40", "77 10 20 30 99", "missing node 99"),
    ] {
        let e = read_msh(tet().replace(from, to), Limits::default(), Unmatched::Refuse).unwrap_err().to_string();
        assert!(e.contains(message) && e.contains("line"), "{message}: {e}");
    }
    let text = tet().replace("$Nodes", &format!("$Comments\n{}\n$EndComments\n$Nodes", "x".repeat(10 << 20)));
    assert!(read_msh(&text, Limits::default(), Unmatched::Refuse).unwrap_err().to_string().contains("line exceeds"));
    assert!(read_msh(tet(), Limits { nodes: 3, ..Limits::default() }, Unmatched::Refuse).is_err());
    assert!(read_msh(&good, Limits { members: 1, ..Limits::default() }, Unmatched::Refuse).is_err());
}

#[test]
fn unsupported_types_and_unsafe_boundaries_are_named() {
    for (code, name) in [(7, "pyramid"), (10, "quadrangle"), (12, "hexahedron"), (13, "prism"), (18, "prism"), (19, "pyramid"), (999, "unknown")] {
        let text = tet().replace("3 1 4 1\n", &format!("3 1 {code} 1\n"));
        let e = read_msh(&text, Limits::default(), Unmatched::Refuse).unwrap_err().to_string();
        assert!(e.contains(&format!("type {code}")) && e.contains(name), "{e}");
    }
    let text = tet().replace("$Nodes", "$PartitionedEntities\n0\n$EndPartitionedEntities\n$Nodes");
    assert!(read_msh(&text, Limits::default(), Unmatched::Refuse).unwrap_err().to_string().contains("partitioned"));
    for name in ["has space", "2bad", "bad/name"] {
        let text = physical_tet().replace("\"wall\"", &format!("\"{name}\""));
        assert!(read_msh(&text, Limits::default(), Unmatched::Refuse).unwrap_err().to_string().contains(name));
    }
    let text = physical_tet().replace("2 1 2 1\n20 1 3 2", "2 1 3 1\n20 1 2 3 4");
    assert!(read_msh(&text, Limits::default(), Unmatched::Refuse).unwrap_err().to_string().contains("matches no volume face"));
    let out = read_msh(&text, Limits::default(), Unmatched::Shell).unwrap();
    assert_eq!(out.model.element(20).unwrap().kind, ElementKind::Quad4);
    assert_eq!(out.model.set("wall").unwrap().elements, [20]);
    let text = file(&[(1, [0., 0., 0.]), (2, [1., 0., 0.])], &[(1, 1, 1, vec![(1, vec![1, 2])]), (0, 1, 15, vec![(2, vec![1])])], "");
    assert!(read_msh(&text, Limits::default(), Unmatched::Refuse).unwrap_err().to_string().contains("0-dimensional physical group"));
}

/// A file past what the reader takes is refused before it replaces anything; one just within it reads back.
#[test]
fn an_export_stays_within_what_the_reader_takes() {
    use super::write::{Caps, write_within};
    let model = read(&physical_tet()).model;
    /// A folder of this test's own, removed even when it fails.
    struct Scratch(std::path::PathBuf);
    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    let started = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_nanos();
    let dir = std::env::temp_dir().join(format!("fieldcraft-msh-caps-{}-{started}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let dir = Scratch(dir);
    let path = dir.0.join("tet.msh");
    let unit = fieldcraft_model::units::Unit::parse("m").unwrap();
    let export = |groups, members, bytes| write_within(&path, &model, &["solid".into()], &["wall".into()], &unit, &Caps { groups, members, bytes });
    // Two entities with a tag each, one element in the volume and one face in the wall.
    export(2, 4, MAX_BYTES).unwrap();
    let written = std::fs::read(&path).unwrap();
    let size = written.len() as u64;
    export(2, 4, size).unwrap();
    for (groups, members, bytes, why) in [(1, 4, size, "up to 1 physical groups"), (2, 3, size, "the 3 memberships"), (2, 4, size - 1, "larger than")]
    {
        let e = export(groups, members, bytes).unwrap_err().to_string();
        assert!(e.contains(why), "{why}: {e}");
        assert_eq!(std::fs::read(&path).unwrap(), written, "{why}");
    }
    read_msh(String::from_utf8(written).unwrap(), Limits { members: 4, ..Limits::default() }, Unmatched::Refuse).unwrap();

    // Many sets over the same face: refused at the first past the limit, before the later ones are looked up.
    let mut many = model.clone();
    let wall = many.sets().get("wall").unwrap().clone();
    let names: Vec<String> = (0..100).map(|i| format!("wall{i}")).collect();
    for name in &names[..50] {
        many.add_set(name, wall.clone()).unwrap();
    }
    let caps = Caps { groups: 100, members: 20, bytes: MAX_BYTES };
    let e = write_within(&path, &many, &[], &names, &unit, &caps).unwrap_err().to_string();
    assert!(e.contains("the 20 memberships"), "{e}");
}
