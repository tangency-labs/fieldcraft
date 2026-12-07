//! Chunk codecs of the Zarr v3 results store. A chunk is encoded as
//! [`bitround`] → `bytes(little)` → [`shuffle`] → [`zstd` | `gzip`] → `crc32c`, in that order, and
//! decoded in reverse. The names and configurations follow the zarr-extensions codec registry and
//! zarr-python's `numcodecs`; a chain that uses another codec is refused with that codec's name.
//!
//! Each chunk is checked against its CRC-32C before it is decompressed, and decoded output is capped
//! at the size the array metadata declares, so a hostile chunk cannot allocate more than that.

pub mod bitround;
pub mod crc32c;
pub mod shuffle;

use std::borrow::Cow;
use std::io::{Read, Write};

use serde_json::{Map, Value, json};

use self::bitround::{bitround, max_keepbits};
use self::crc32c::crc32c;
use self::shuffle::{shuffle, unshuffle};
use crate::zarr::invalid;
use crate::{Error, Result};

/// Largest decoded chunk, in bytes.
pub const MAX_CHUNK_BYTES: usize = 64 << 20;
/// An encoded chunk is at most its decoded size plus this (zstd and gzip framing, the checksum).
pub const MAX_ENCODED_SLACK: usize = 64 << 10;
/// The zstd level FieldCraft writes: ruzstd's `Fastest`. Any level reads.
pub const ZSTD_LEVEL: i32 = 1;

/// zarr-python accepts zstd levels in this range.
const ZSTD_MIN_LEVEL: i64 = -131_072;
const ZSTD_MAX_LEVEL: i64 = 22;
const GZIP_MAX_LEVEL: u32 = 9;
/// The `numcodecs.shuffle` element of complex values: their two f64 parts.
const COMPLEX_PART_BYTES: usize = 8;

/// The element types of the results store.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataType {
    Bool,
    U8,
    U32,
    U64,
    I32,
    F32,
    F64,
    C128,
}

impl DataType {
    /// The Zarr name of the type.
    pub fn name(self) -> &'static str {
        match self {
            DataType::Bool => "bool",
            DataType::U8 => "uint8",
            DataType::U32 => "uint32",
            DataType::U64 => "uint64",
            DataType::I32 => "int32",
            DataType::F32 => "float32",
            DataType::F64 => "float64",
            DataType::C128 => "complex128",
        }
    }

    /// The type named `name`, if it is one of the store's.
    pub fn parse(name: &str) -> Option<DataType> {
        Some(match name {
            "bool" => DataType::Bool,
            "uint8" => DataType::U8,
            "uint32" => DataType::U32,
            "uint64" => DataType::U64,
            "int32" => DataType::I32,
            "float32" => DataType::F32,
            "float64" => DataType::F64,
            "complex128" => DataType::C128,
            _ => return None,
        })
    }

    /// Bytes per element.
    pub fn size(self) -> usize {
        match self {
            DataType::Bool | DataType::U8 => 1,
            DataType::U32 | DataType::I32 | DataType::F32 => 4,
            DataType::U64 | DataType::F64 => 8,
            DataType::C128 => 16,
        }
    }

    /// The element size the byte shuffle works on.
    fn shuffle_element(self) -> usize {
        match self {
            DataType::C128 => COMPLEX_PART_BYTES,
            other => other.size(),
        }
    }
}

/// The compressor of a chunk pipeline.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compressor {
    None,
    Zstd { level: i32 },
    Gzip { level: u32 },
}

/// The chunk pipeline of an array, in Zarr's order: `[bitround] → bytes(little) → [shuffle] →
/// [compressor] → crc32c`.
#[derive(Debug, Clone, PartialEq)]
pub struct Pipeline {
    pub keepbits: Option<u8>,
    pub shuffle: bool,
    pub compressor: Compressor,
}

/// One entry of a `codecs` list: its name and its configuration object, if it has one.
struct Codec<'a> {
    name: &'a str,
    config: Option<&'a Map<String, Value>>,
}

impl Codec<'_> {
    /// The configuration, which must hold exactly `keys`.
    fn exact(&self, keys: &[&str]) -> Result<&Map<String, Value>> {
        let config = self.config.ok_or_else(|| invalid(format!("codec {} needs a configuration", self.name)))?;
        if config.len() == keys.len() && keys.iter().all(|k| config.contains_key(*k)) {
            Ok(config)
        } else {
            Err(invalid(format!("codec {} takes exactly the keys {keys:?}", self.name)))
        }
    }
}

fn parse_codec(value: &Value) -> Result<Codec<'_>> {
    let object = value.as_object().ok_or_else(|| invalid("a codec is an object"))?;
    let name = object.get("name").and_then(Value::as_str).ok_or_else(|| invalid("a codec has a name"))?;
    let config = match object.get("configuration") {
        None => None,
        Some(v) => Some(v.as_object().ok_or_else(|| invalid(format!("codec {name} configuration is an object")))?),
    };
    if object.keys().any(|k| k != "name" && k != "configuration") {
        return Err(invalid(format!("codec {name} has unknown members")));
    }
    Ok(Codec { name, config })
}

fn int_in(config: &Map<String, Value>, key: &str, range: std::ops::RangeInclusive<i64>) -> Result<i64> {
    let v = config.get(key).and_then(Value::as_i64).ok_or_else(|| invalid(format!("{key} is an integer")))?;
    if range.contains(&v) { Ok(v) } else { Err(invalid(format!("{key} {v} is outside {range:?}"))) }
}

impl Pipeline {
    /// The `codecs` list of the array metadata.
    pub fn to_json(&self, data_type: DataType) -> Value {
        let mut codecs = Vec::with_capacity(5);
        if let Some(keepbits) = self.keepbits {
            codecs.push(json!({"name": "bitround", "configuration": {"keepbits": keepbits}}));
        }
        codecs.push(if data_type.size() == 1 { json!({"name": "bytes"}) } else { json!({"name": "bytes", "configuration": {"endian": "little"}}) });
        if self.shuffle {
            codecs.push(json!({
                "name": "numcodecs.shuffle",
                "configuration": {"elementsize": data_type.shuffle_element()}
            }));
        }
        match self.compressor {
            Compressor::None => {}
            Compressor::Zstd { level } => codecs.push(json!({
                "name": "zstd",
                "configuration": {"level": level, "checksum": true}
            })),
            Compressor::Gzip { level } => codecs.push(json!({
                "name": "gzip",
                "configuration": {"level": level}
            })),
        }
        codecs.push(json!({"name": "crc32c"}));
        Value::Array(codecs)
    }

    /// Reads a `codecs` list written by [`Pipeline::to_json`] or by zarr-python for the same chain.
    /// Any other codec, order or configuration is refused.
    pub fn from_json(codecs: &Value, data_type: DataType) -> Result<Pipeline> {
        let list = codecs.as_array().ok_or_else(|| invalid("codecs is a list"))?;
        let mut items = list.iter().map(parse_codec).collect::<Result<Vec<_>>>()?.into_iter().peekable();

        let keepbits = match items.next_if(|c| c.name == "bitround") {
            None => None,
            Some(codec) => {
                let max = max_keepbits(data_type).ok_or_else(|| invalid(format!("bitround applies to float data, not {}", data_type.name())))?;
                let keep = int_in(codec.exact(&["keepbits"])?, "keepbits", 1..=i64::from(max))?;
                Some(u8::try_from(keep).map_err(|_| invalid("keepbits fits a byte"))?)
            }
        };

        let bytes = items.next().filter(|c| c.name == "bytes").ok_or_else(|| invalid("the chain needs a bytes codec after bitround"))?;
        // A one-byte type has no byte order: its configuration may be left out.
        if bytes.config.is_some() || data_type.size() > 1 {
            let config = bytes.exact(&["endian"])?;
            if config.get("endian").and_then(Value::as_str) != Some("little") {
                return Err(invalid("bytes is little-endian only"));
            }
        }

        let shuffle = match items.next_if(|c| c.name == "numcodecs.shuffle") {
            None => false,
            Some(codec) => {
                let elementsize = codec.exact(&["elementsize"])?;
                let want = i64::try_from(data_type.shuffle_element()).map_err(|_| invalid("shuffle element fits i64"))?;
                if int_in(elementsize, "elementsize", want..=want).is_err() {
                    return Err(invalid(format!("numcodecs.shuffle elementsize is {}", data_type.shuffle_element())));
                }
                true
            }
        };

        let compressor = match items.next_if(|c| c.name == "zstd" || c.name == "gzip") {
            None => Compressor::None,
            Some(codec) if codec.name == "zstd" => {
                let config = codec.exact(&["level", "checksum"])?;
                // The frame's own content checksum does not change decoding: either is read.
                if config.get("checksum").and_then(Value::as_bool).is_none() {
                    return Err(invalid("zstd checksum is true or false"));
                }
                let level = int_in(config, "level", ZSTD_MIN_LEVEL..=ZSTD_MAX_LEVEL)?;
                Compressor::Zstd { level: i32::try_from(level).map_err(|_| invalid("zstd level fits i32"))? }
            }
            Some(codec) => {
                let config = codec.exact(&["level"])?;
                let level = int_in(config, "level", 0..=i64::from(GZIP_MAX_LEVEL))?;
                Compressor::Gzip { level: u32::try_from(level).map_err(|_| invalid("gzip level fits u32"))? }
            }
        };

        match items.next() {
            Some(codec) => expect_crc32c(&codec)?,
            None => return Err(invalid("the chain needs a final crc32c codec")),
        }
        if let Some(codec) = items.next() {
            return Err(invalid(format!("codec {} follows crc32c", codec.name)));
        }
        Ok(Pipeline { keepbits, shuffle, compressor })
    }

    /// Encodes one chunk: `decoded` is its little-endian element bytes, at most [`MAX_CHUNK_BYTES`].
    pub fn encode(&self, data_type: DataType, decoded: &[u8]) -> Result<Vec<u8>> {
        check_chunk(data_type, decoded.len())?;
        let mut bytes = Cow::Borrowed(decoded);
        if let Some(keepbits) = self.keepbits {
            bitround(bytes.to_mut(), data_type, keepbits)?;
        }
        if self.shuffle {
            bytes = Cow::Owned(shuffle(&bytes, data_type.shuffle_element()));
        }
        let mut out = match self.compressor {
            Compressor::None => bytes.into_owned(),
            Compressor::Zstd { level } => {
                if level != ZSTD_LEVEL {
                    return Err(invalid(format!("not supported yet: writing zstd level {level}; FieldCraft writes level {ZSTD_LEVEL}")));
                }
                ruzstd::encoding::compress_to_vec(&bytes[..], ruzstd::encoding::CompressionLevel::Fastest)
            }
            Compressor::Gzip { level } => {
                if level > GZIP_MAX_LEVEL {
                    return Err(invalid(format!("gzip level {level} is outside 0..={GZIP_MAX_LEVEL}")));
                }
                // No header time and no file name: the same chunk always gives the same bytes.
                let mut encoder = flate2::GzBuilder::new().mtime(0).write(Vec::new(), flate2::Compression::new(level));
                encoder.write_all(&bytes).map_err(|e| Error::Io(e.to_string()))?;
                encoder.finish().map_err(|e| Error::Io(e.to_string()))?
            }
        };
        out.extend_from_slice(&crc32c(&out).to_le_bytes());
        Ok(out)
    }

    /// Decodes one chunk of `decoded_len` bytes (from the array metadata) out of `encoded`.
    pub fn decode(&self, data_type: DataType, encoded: &[u8], decoded_len: usize) -> Result<Vec<u8>> {
        check_chunk(data_type, decoded_len)?;
        if encoded.len() > decoded_len + MAX_ENCODED_SLACK {
            return Err(invalid("encoded chunk is larger than its decoded size allows"));
        }
        let Some((payload, stored)) = encoded.split_last_chunk::<4>() else {
            return Err(invalid("encoded chunk has no checksum"));
        };
        if crc32c(payload) != u32::from_le_bytes(*stored) {
            return Err(invalid("chunk checksum differs"));
        }
        let bytes = match self.compressor {
            Compressor::None => Cow::Borrowed(payload),
            Compressor::Zstd { .. } => {
                let decoder = ruzstd::decoding::StreamingDecoder::new_with_max_window_size(payload, MAX_CHUNK_BYTES as u64)
                    .map_err(|e| invalid(format!("zstd: {e}")))?;
                // ruzstd reports 0 both for a frame that declares no size and for one that declares 0, so only a
                // non-zero declaration is checked here; the decoded length check below covers the rest.
                let declared = decoder.decoder.content_size();
                if declared != 0 && declared != decoded_len as u64 {
                    return Err(invalid(format!("zstd frame declares {declared} bytes, the chunk is {decoded_len}")));
                }
                Cow::Owned(read_capped(decoder, decoded_len)?)
            }
            Compressor::Gzip { .. } => Cow::Owned(read_capped(flate2::read::GzDecoder::new(payload), decoded_len)?),
        };
        if bytes.len() != decoded_len {
            return Err(invalid(format!("chunk decodes to {} bytes, the metadata says {decoded_len}", bytes.len())));
        }
        Ok(if self.shuffle { unshuffle(&bytes, data_type.shuffle_element()) } else { bytes.into_owned() })
    }
}

/// The final codec of a chain: `crc32c`, with no configuration (zarr-python writes an empty one).
fn expect_crc32c(codec: &Codec<'_>) -> Result<()> {
    if codec.name != "crc32c" {
        return Err(invalid(format!("codec {} is not in the chain's order", codec.name)));
    }
    if codec.config.is_some_and(|config| !config.is_empty()) {
        return Err(invalid("crc32c takes no configuration"));
    }
    Ok(())
}

/// The chunk size checks shared by both directions.
fn check_chunk(data_type: DataType, len: usize) -> Result<()> {
    if len > MAX_CHUNK_BYTES {
        return Err(Error::Limit(format!("chunk of {len} bytes is over {MAX_CHUNK_BYTES}")));
    }
    if !len.is_multiple_of(data_type.size()) {
        return Err(invalid(format!("chunk of {len} bytes is not whole {} elements", data_type.name())));
    }
    Ok(())
}

/// Reads a decompressor's output of at most `decoded_len` bytes into a buffer reserved up front.
/// One byte past the limit is read so an over-long stream is seen and refused.
fn read_capped(mut source: impl Read, decoded_len: usize) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    out.try_reserve_exact(decoded_len).map_err(|_| Error::Limit(format!("no memory for a {decoded_len}-byte chunk")))?;
    source.by_ref().take(decoded_len as u64 + 1).read_to_end(&mut out).map_err(|e| invalid(format!("chunk does not decompress: {e}")))?;
    Ok(out)
}
