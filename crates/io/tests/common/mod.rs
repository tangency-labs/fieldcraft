//! Helpers the io tests share. Each test binary compiles this module and uses part of it.
#![allow(dead_code)]

pub mod legacy;

/// A current `mesh.bin` with no oriented beams in the earlier `MCMESH02` encoding: without the
/// oriented beams' count.
pub fn mesh_02(mesh: &[u8]) -> Vec<u8> {
    let counts_end = fieldcraft_io::mesh::HEADER - 8;
    assert_eq!(&mesh[..8], fieldcraft_io::mesh::MAGIC);
    assert_eq!(mesh[counts_end..fieldcraft_io::mesh::HEADER], [0; 8], "no oriented beams");
    [fieldcraft_io::mesh::MAGIC_02.as_slice(), &mesh[8..counts_end], &mesh[fieldcraft_io::mesh::HEADER..]].concat()
}

/// A current file's parts (name, bytes) as a file of format `n` (3 to 7) holding the same model:
/// the tag, and `mesh.bin` in those formats' `MCMESH02` encoding ([`mesh_02`]) with its manifest
/// entry.
pub fn as_format(entries: &[(String, Vec<u8>)], n: u32) -> Vec<(String, Vec<u8>)> {
    assert!((3..fieldcraft_io::FORMAT_VERSION).contains(&n), "format {n}");
    let mut out = entries.to_vec();
    let (_, mesh) = out.iter_mut().find(|(name, _)| name == "mesh.bin").unwrap();
    *mesh = mesh_02(mesh);
    let part = serde_json::json!({"bytes": mesh.len(), "sha256": fieldcraft_io::sha256_hex(mesh)});
    let (_, manifest) = out.iter_mut().find(|(name, _)| name == "fieldcraft.json").unwrap();
    let mut m: serde_json::Value = serde_json::from_slice(manifest).unwrap();
    m["format"] = serde_json::json!(format!("fieldcraft/{n}"));
    m["parts"]["mesh.bin"] = part;
    *manifest = serde_json::to_vec(&m).unwrap();
    out
}

/// Floats JSON cannot hold: a quiet NaN with a payload, a signalling NaN, and both infinities.
pub const ODD: [f64; 4] = [f64::from_bits(0x7ff8_0000_dead_beef), f64::from_bits(0x7ff0_0000_0000_0001), f64::INFINITY, f64::NEG_INFINITY];

/// `result` written through its kind's mapping and read back, every array it wrote read.
pub fn round_trip(result: fieldcraft_io::results::SolvedRef<'_>) -> fieldcraft_io::Result<fieldcraft_io::results::Solved> {
    use fieldcraft_io::rstore::kinds::{kind_of, read_solved_noting, write_solved};
    use fieldcraft_io::rstore::{Encoding, ReadBudget};
    use fieldcraft_io::store::{Key, MemoryStore};
    const BUDGET: u64 = 1 << 30;
    let mut store = MemoryStore::new(BUDGET);
    let written = write_solved(&mut store, Key::new("s-round-trip")?, result, kind_of(result), Encoding::LOSSLESS)?;
    let (back, unread) = read_solved_noting(&store, Key::new("s-round-trip")?, written.kind, written.schema, &ReadBudget::new(BUDGET))?;
    assert!(unread.is_empty(), "`{}` writes arrays its reader does not read: {unread:?}", result.step());
    Ok(back)
}

/// The bits of `result` in the binary codec (floats as their bits): two results are bit for bit the same when these
/// are.
pub fn bits(result: fieldcraft_io::results::SolvedRef<'_>) -> Vec<u8> {
    use fieldcraft_io::codec::encode;
    use fieldcraft_io::results::SolvedRef;
    match result {
        SolvedRef::Implicit(r) => encode(r),
        SolvedRef::Explicit(r) => encode(r),
        SolvedRef::Fluid(r) => encode(r),
        SolvedRef::FluidFv(r) => encode(r),
    }
    .unwrap()
}

/// `result` reads back from its kind's mapping bit for bit.
pub fn assert_bit_exact(result: fieldcraft_io::results::SolvedRef<'_>) {
    let back = round_trip(result).unwrap();
    assert_eq!(bits(back.as_ref()), bits(result), "`{}` reads back bit for bit", result.step());
}
