//! Chunk codecs of the Zarr results store: the pipeline, CRC-32C, byte shuffle, bitround and the
//! zarr-python spellings of the same codecs.

use std::io::Read;
use std::panic::catch_unwind;

use fieldcraft_io::Error;
use fieldcraft_io::zarr::codec::bitround::bitround;
use fieldcraft_io::zarr::codec::crc32c::crc32c;
use fieldcraft_io::zarr::codec::shuffle::shuffle;
use fieldcraft_io::zarr::codec::{Compressor, DataType, MAX_CHUNK_BYTES, Pipeline, ZSTD_LEVEL};
use serde_json::{Value, json};

const ALL_TYPES: [DataType; 8] =
    [DataType::Bool, DataType::U8, DataType::U32, DataType::U64, DataType::I32, DataType::F32, DataType::F64, DataType::C128];

/// A fixed pseudo-random sequence: no `rand` dependency, the same bytes on every platform.
struct Lcg(u64);

impl Lcg {
    fn next_u32(&mut self) -> u32 {
        self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 32) as u32
    }

    fn byte(&mut self) -> u8 {
        (self.next_u32() >> 24) as u8
    }
}

fn sample(len: usize) -> Vec<u8> {
    let mut rng = Lcg(0x5eed);
    (0..len).map(|_| rng.byte()).collect()
}

fn pipeline(keepbits: Option<u8>, shuffle: bool, compressor: Compressor) -> Pipeline {
    Pipeline { keepbits, shuffle, compressor }
}

fn is_invalid<T: std::fmt::Debug>(result: Result<T, Error>) -> bool {
    matches!(result, Err(Error::Invalid(_)))
}

#[test]
fn round_trip() -> Result<(), Error> {
    let compressors = [Compressor::None, Compressor::Zstd { level: ZSTD_LEVEL }, Compressor::Gzip { level: 6 }];
    for data_type in ALL_TYPES {
        for compressor in compressors {
            for shuffle_on in [false, true] {
                let p = pipeline(None, shuffle_on, compressor);
                for count in [0usize, 1, 70_001] {
                    let decoded = sample(count * data_type.size());
                    let encoded = p.encode(data_type, &decoded)?;
                    assert_eq!(p.decode(data_type, &encoded, decoded.len())?, decoded);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn deterministic() -> Result<(), Error> {
    let decoded = sample(4 * 5_000);
    let p = pipeline(None, true, Compressor::Zstd { level: ZSTD_LEVEL });
    assert_eq!(p.encode(DataType::F32, &decoded)?, p.encode(DataType::F32, &decoded)?);
    Ok(())
}

#[test]
fn independent_decoders() -> Result<(), Error> {
    let decoded = sample(4 * 1024);
    let zstd = pipeline(None, true, Compressor::Zstd { level: ZSTD_LEVEL });
    let encoded = zstd.encode(DataType::U32, &decoded)?;
    let payload = &encoded[..encoded.len() - 4];
    let mut frame =
        ruzstd::decoding::StreamingDecoder::new_with_max_window_size(payload, MAX_CHUNK_BYTES as u64).map_err(|e| Error::Invalid(e.to_string()))?;
    let mut out = Vec::new();
    frame.read_to_end(&mut out).map_err(|e| Error::Invalid(e.to_string()))?;
    assert_eq!(out, shuffle(&decoded, 4));

    let gzip = pipeline(None, false, Compressor::Gzip { level: 6 });
    let encoded = gzip.encode(DataType::U32, &decoded)?;
    let payload = &encoded[..encoded.len() - 4];
    let mut out = Vec::new();
    flate2::read::GzDecoder::new(payload).read_to_end(&mut out).map_err(|e| Error::Invalid(e.to_string()))?;
    assert_eq!(out, decoded);
    Ok(())
}

#[test]
fn bitround_error_bound() -> Result<(), Error> {
    let mut rng = Lcg(7);
    let mut values: Vec<f32> = (0..10_000)
        .map(|_| {
            // Normal numbers only: the relative bound does not hold for subnormals.
            let exponent = 1 + rng.next_u32() % 254;
            f32::from_bits((rng.next_u32() & 0x807f_ffff) | (exponent << 23))
        })
        .collect();
    values.extend([f32::NAN, f32::INFINITY, f32::NEG_INFINITY]);
    let original: Vec<u8> = values.iter().flat_map(|v| v.to_le_bytes()).collect();

    let mut once = original.clone();
    bitround(&mut once, DataType::F32, 16)?;
    for (before, after) in values.iter().zip(once.as_chunks::<4>().0) {
        let after = f32::from_le_bytes([after[0], after[1], after[2], after[3]]);
        if before.is_finite() {
            let relative = ((after - before) / before).abs();
            assert!(relative <= 2f32.powi(-17), "{before} became {after}");
        } else {
            assert_eq!(before.to_bits(), after.to_bits());
        }
    }

    let mut twice = once.clone();
    bitround(&mut twice, DataType::F32, 16)?;
    assert_eq!(twice, once);

    let mut words = vec![0u8; 4];
    assert!(is_invalid(bitround(&mut words, DataType::U32, 16)));
    assert!(is_invalid(pipeline(Some(16), false, Compressor::None).encode(DataType::U32, &[0; 4])));
    Ok(())
}

#[test]
fn crc32c_vectors() {
    // Check value of the Castagnoli polynomial.
    assert_eq!(crc32c(b"123456789"), 0xE306_9283);
    // RFC 3720 appendix B.4 prints each CRC as its four bytes in transmission order, so the
    // u32 is the little-endian reading of those bytes.
    let zeros = [0u8; 32];
    let ones = [0xFFu8; 32];
    let ascending: Vec<u8> = (0u8..32).collect();
    let descending: Vec<u8> = (0u8..32).rev().collect();
    assert_eq!(crc32c(&zeros), u32::from_le_bytes([0xaa, 0x36, 0x91, 0x8a]));
    assert_eq!(crc32c(&ones), u32::from_le_bytes([0x43, 0xab, 0xa8, 0x62]));
    assert_eq!(crc32c(&ascending), u32::from_le_bytes([0x4e, 0x79, 0xdd, 0x46]));
    assert_eq!(crc32c(&descending), u32::from_le_bytes([0x5c, 0xdb, 0x3f, 0x11]));
}

#[test]
fn hostile() -> Result<(), Error> {
    let zstd = pipeline(None, true, Compressor::Zstd { level: ZSTD_LEVEL });
    let encoded = zstd.encode(DataType::U32, &sample(4 * 1000))?;
    let len = encoded.len();
    for i in 0..50 {
        let mut damaged = encoded.clone();
        let pos = i * len / 50;
        damaged[pos] ^= 0xFF;
        assert!(is_invalid(zstd.decode(DataType::U32, &damaged, 4 * 1000)), "byte {pos}");
    }

    // A 4,096-byte frame, cut from a longer input, decoded as a 1,000-byte chunk.
    let frame_payload = ruzstd::encoding::compress_to_vec(&sample(8192)[..], ruzstd::encoding::CompressionLevel::Fastest);
    let mut framed = frame_payload.clone();
    framed.extend_from_slice(&crc32c(&frame_payload).to_le_bytes());
    let long = pipeline(None, false, Compressor::Zstd { level: ZSTD_LEVEL });
    assert!(is_invalid(long.decode(DataType::U8, &framed, 1000)));

    assert!(is_invalid(zstd.decode(DataType::U32, &encoded[..len / 2], 4 * 1000)));
    assert!(matches!(zstd.decode(DataType::U32, &encoded, MAX_CHUNK_BYTES + 1), Err(Error::Limit(_))));
    let level3 = pipeline(None, false, Compressor::Zstd { level: 3 });
    assert!(is_invalid(level3.encode(DataType::U8, &[1, 2, 3])));

    let none = pipeline(None, false, Compressor::None);
    let raw = none.encode(DataType::U8, &[1, 2, 3, 4])?;
    assert!(is_invalid(none.decode(DataType::U8, &raw, 5)));
    Ok(())
}

#[test]
fn hostile_zstd_never_panics() -> Result<(), Error> {
    let p = pipeline(None, false, Compressor::Zstd { level: ZSTD_LEVEL });
    let decoded = sample(4096);
    let encoded = p.encode(DataType::U8, &decoded)?;
    let payload = encoded[..encoded.len() - 4].to_vec();
    let mut rng = Lcg(99);
    let mut panics = 0;
    for _ in 0..2000 {
        let mut mutated = payload.clone();
        for _ in 0..1 + rng.next_u32() % 8 {
            let pos = rng.next_u32() as usize % mutated.len();
            mutated[pos] = rng.byte();
        }
        let mut framed = mutated.clone();
        framed.extend_from_slice(&crc32c(&mutated).to_le_bytes());
        let outcome = catch_unwind(|| p.decode(DataType::U8, &framed, decoded.len()).is_ok());
        if outcome.is_err() {
            panics += 1;
        }
    }
    assert_eq!(panics, 0);
    Ok(())
}

#[test]
fn json_forms() -> Result<(), Error> {
    let compressors = [Compressor::None, Compressor::Zstd { level: ZSTD_LEVEL }, Compressor::Zstd { level: 3 }, Compressor::Gzip { level: 6 }];
    for data_type in ALL_TYPES {
        let keepbits = match data_type {
            DataType::F32 => Some(16),
            DataType::F64 | DataType::C128 => Some(30),
            _ => None,
        };
        for compressor in compressors {
            for shuffle_on in [false, true] {
                let p = pipeline(keepbits, shuffle_on, compressor);
                assert_eq!(Pipeline::from_json(&p.to_json(data_type), data_type)?, p);
            }
        }
    }

    let written = pipeline(Some(16), true, Compressor::Zstd { level: ZSTD_LEVEL });
    assert_eq!(
        written.to_json(DataType::F32),
        json!([
            {"name": "bitround", "configuration": {"keepbits": 16}},
            {"name": "bytes", "configuration": {"endian": "little"}},
            {"name": "numcodecs.shuffle", "configuration": {"elementsize": 4}},
            {"name": "zstd", "configuration": {"level": 1, "checksum": true}},
            {"name": "crc32c"}
        ])
    );

    // zarr-python's spellings of the same chain.
    let accepted: [(DataType, Value); 3] = [
        (
            DataType::U8,
            json!([
                {"name": "bytes", "configuration": {"endian": "little"}},
                {"name": "crc32c", "configuration": {}}
            ]),
        ),
        (
            DataType::U32,
            json!([
                {"name": "bytes", "configuration": {"endian": "little"}},
                {"name": "zstd", "configuration": {"level": -131072, "checksum": false}},
                {"name": "crc32c"}
            ]),
        ),
        (
            DataType::U32,
            json!([
                {"name": "bytes", "configuration": {"endian": "little"}},
                {"name": "gzip", "configuration": {"level": 0}},
                {"name": "crc32c"}
            ]),
        ),
    ];
    for (data_type, codecs) in accepted {
        Pipeline::from_json(&codecs, data_type)?;
    }

    let bytes_le = json!({"name": "bytes", "configuration": {"endian": "little"}});
    let crc = json!({"name": "crc32c"});
    let zstd1 = json!({"name": "zstd", "configuration": {"level": 1, "checksum": false}});
    let refused: [(DataType, Value); 16] = [
        (DataType::F32, json!([bytes_le, {"name": "transpose", "configuration": {"order": "C"}}, crc])),
        (DataType::U8, json!([{"name": "bytes", "configuration": {"endian": "little", "x": 1}}, crc])),
        (DataType::U32, json!([{"name": "bytes", "configuration": {"endian": "big"}}, crc])),
        (DataType::U32, json!([bytes_le, {"name": "zstd", "configuration": {"level": 1, "checksum": "yes"}}, crc])),
        (DataType::U32, json!([bytes_le, {"name": "zstd", "configuration": {"checksum": false}}, crc])),
        (DataType::U32, json!([bytes_le, {"name": "zstd", "configuration": {"level": 23, "checksum": false}}, crc])),
        (DataType::U32, json!([bytes_le, {"name": "gzip", "configuration": {"level": 10}}, crc])),
        (DataType::F32, json!([bytes_le, {"name": "numcodecs.shuffle", "configuration": {"elementsize": 8}}, crc])),
        (
            DataType::U32,
            json!([
                {"name": "bitround", "configuration": {"keepbits": 16}},
                bytes_le,
                crc
            ]),
        ),
        (DataType::F32, json!([{"name": "bitround", "configuration": {"keepbits": 0}}, bytes_le, crc])),
        (DataType::F32, json!([{"name": "bitround", "configuration": {"keepbits": 23}}, bytes_le, crc])),
        (DataType::U32, json!([zstd1, crc])),
        (DataType::U32, json!([bytes_le, zstd1])),
        (DataType::U32, json!([bytes_le, zstd1, {"name": "numcodecs.shuffle", "configuration": {"elementsize": 4}}, crc])),
        (DataType::U32, json!([bytes_le, zstd1, {"name": "gzip", "configuration": {"level": 6}}, crc])),
        (DataType::U32, json!([bytes_le, zstd1, {"name": "crc32c", "configuration": {"x": 1}}])),
    ];
    for (data_type, codecs) in refused {
        assert!(is_invalid(Pipeline::from_json(&codecs, data_type)), "{codecs}");
    }
    // A multi-byte type needs its endianness named.
    assert!(is_invalid(Pipeline::from_json(&json!([{"name": "bytes"}, crc]), DataType::U32)));
    Ok(())
}

/// Every build writes zstd frames with their content checksum, as the metadata says: the frame header
/// descriptor (the byte after the 4-byte magic) has Content_Checksum_flag (bit 2, RFC 8878 §3.1.1.1.1) set.
#[test]
fn zstd_frames_carry_their_checksum() -> Result<(), Error> {
    let p = pipeline(None, false, Compressor::Zstd { level: ZSTD_LEVEL });
    let encoded = p.encode(DataType::U8, &sample(4096))?;
    assert_eq!(encoded.get(..4), Some(&[0x28, 0xb5, 0x2f, 0xfd][..]), "zstd magic");
    let descriptor = encoded.get(4).copied().unwrap_or_default();
    assert_ne!(descriptor & 0b100, 0, "content checksum flag in descriptor {descriptor:#010b}");
    assert_eq!(p.to_json(DataType::U8).get(1).and_then(|c| c.pointer("/configuration/checksum")), Some(&json!(true)));
    Ok(())
}
