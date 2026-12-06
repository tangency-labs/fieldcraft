//! The metadata documents of the results store's Zarr v3 arrays and groups (`zarr.json`): the regular
//! chunk grid, the default chunk key encoding with `/`, the fill value and the codec chain. Written
//! canonically (fixed member order, sorted nested keys, two-space indent, final newline); read only
//! in the form this store uses, with the zarr-python spelling of the same chain accepted.

use serde::Serialize;
use serde_json::{Map, Value, json};

use super::codec::{DataType, MAX_CHUNK_BYTES, Pipeline};
use super::{checked_product, invalid, limit};
use crate::Result;

/// Largest `zarr.json`, in bytes.
pub const MAX_META_BYTES: u64 = 1 << 20;
/// Most dimensions of an array.
pub const MAX_DIMS: usize = 6;

const ZARR_FORMAT: u64 = 3;
const SEPARATOR: &str = "/";
/// The canonical quiet NaNs: the fill value's bytes, given as bit patterns so their sign is fixed.
const NAN32_BITS: u32 = 0x7FC0_0000;
const NAN64_BITS: u64 = 0x7FF8_0000_0000_0000;
/// The members a Zarr v3 array document may hold.
const ARRAY_MEMBERS: [&str; 11] = [
    "zarr_format",
    "node_type",
    "shape",
    "data_type",
    "chunk_grid",
    "chunk_key_encoding",
    "fill_value",
    "codecs",
    "dimension_names",
    "attributes",
    "storage_transformers",
];

/// The metadata of one array: what `<array>/zarr.json` says.
#[derive(Debug, Clone, PartialEq)]
pub struct ArrayMeta {
    pub shape: Vec<u64>,
    pub chunk_shape: Vec<u64>,
    pub data_type: DataType,
    pub pipeline: Pipeline,
    /// Empty, or one name per dimension.
    pub dimension_names: Vec<String>,
    /// The `attributes` object (P4 puts `{"fieldcraft": {…}}` in it); `Value::Null` writes `{}`.
    pub attributes: Value,
}

/// A chunk grid or key encoding: its `name` and its `configuration`, in that order.
#[derive(Serialize)]
struct Named<C> {
    name: &'static str,
    configuration: C,
}

#[derive(Serialize)]
struct ChunkShape<'a> {
    chunk_shape: &'a [u64],
}

#[derive(Serialize)]
struct Separator {
    separator: &'static str,
}

/// The array document, members in the order they are written.
#[derive(Serialize)]
struct ArrayDocument<'a> {
    zarr_format: u64,
    node_type: &'static str,
    shape: &'a [u64],
    data_type: &'static str,
    chunk_grid: Named<ChunkShape<'a>>,
    chunk_key_encoding: Named<Separator>,
    fill_value: Value,
    codecs: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    dimension_names: Option<&'a [String]>,
    attributes: &'a Value,
}

#[derive(Serialize)]
struct GroupDocument<'a> {
    zarr_format: u64,
    node_type: &'static str,
    attributes: &'a Value,
}

/// The document's text: canonical pretty JSON and a final newline.
fn canonical<T: Serialize>(document: &T) -> Result<Vec<u8>> {
    let mut bytes = serde_json::to_vec_pretty(document).map_err(|e| invalid(e.to_string()))?;
    bytes.push(b'\n');
    Ok(bytes)
}

/// The fill value as the document writes it for `data_type`.
fn fill_value_json(data_type: DataType) -> Value {
    match data_type {
        DataType::F32 | DataType::F64 => json!("NaN"),
        DataType::C128 => json!(["NaN", "NaN"]),
        DataType::Bool => json!(false),
        _ => json!(0),
    }
}

/// The object `attributes` holds: `Value::Null` (absent) is the empty object.
fn attributes_or_empty(attributes: &Value) -> Value {
    if attributes.is_null() { Value::Object(Map::new()) } else { attributes.clone() }
}

/// The JSON of a metadata document of at most [`MAX_META_BYTES`].
fn parse_document(bytes: &[u8], what: &str) -> Result<Value> {
    if bytes.len() as u64 > MAX_META_BYTES {
        return Err(limit(format!("{what} of {} bytes is over {MAX_META_BYTES}", bytes.len())));
    }
    serde_json::from_slice(bytes).map_err(|e| invalid(format!("{what}: {e}")))
}

/// A member's value, or `Error::Invalid` naming it when absent.
fn member<'a>(object: &'a Map<String, Value>, name: &str) -> Result<&'a Value> {
    object.get(name).ok_or_else(|| invalid(format!("the document has no `{name}` member")))
}

/// Refuses a member of `object` outside `allowed`.
fn only(object: &Map<String, Value>, allowed: &[&str], what: &str) -> Result<()> {
    match object.keys().find(|key| !allowed.contains(&key.as_str())) {
        Some(key) => Err(invalid(format!("{what} has an unknown member `{key}`"))),
        None => Ok(()),
    }
}

fn as_object<'a>(value: &'a Value, what: &str) -> Result<&'a Map<String, Value>> {
    value.as_object().ok_or_else(|| invalid(format!("{what} is an object")))
}

/// A list of unsigned integers, each read as it is (the caller checks the list's length).
fn u64_list(value: &Value, what: &str) -> Result<Vec<u64>> {
    let items = value.as_array().ok_or_else(|| invalid(format!("{what} is a list")))?;
    items.iter().map(|v| v.as_u64().ok_or_else(|| invalid(format!("{what} holds unsigned integers")))).collect()
}

fn check_format(object: &Map<String, Value>, node_type: &str) -> Result<()> {
    if member(object, "zarr_format")?.as_u64() != Some(ZARR_FORMAT) {
        return Err(invalid(format!("zarr_format is {ZARR_FORMAT}")));
    }
    if member(object, "node_type")?.as_str() != Some(node_type) {
        return Err(invalid(format!("node_type is `{node_type}`")));
    }
    Ok(())
}

/// The `attributes` member: absent is `Value::Null`, otherwise an object.
fn attributes_member(object: &Map<String, Value>) -> Result<Value> {
    match object.get("attributes") {
        None => Ok(Value::Null),
        Some(value) => Ok(Value::Object(as_object(value, "attributes")?.clone())),
    }
}

impl ArrayMeta {
    /// Refuses the metadata `to_bytes` and `from_bytes` do not write or read: the dimension count, the
    /// lengths of the shapes and names, zero chunk lengths, and a shape whose element count overflows.
    fn check(&self) -> Result<()> {
        let dims = self.shape.len();
        if !(1..=MAX_DIMS).contains(&dims) {
            return Err(invalid(format!("an array has 1 to {MAX_DIMS} dimensions, not {dims}")));
        }
        if self.chunk_shape.len() != dims {
            return Err(invalid(format!("shape has {dims} dimensions and chunk_shape {}", self.chunk_shape.len())));
        }
        if self.chunk_shape.contains(&0) {
            return Err(invalid("every chunk length is at least 1"));
        }
        if !self.dimension_names.is_empty() && self.dimension_names.len() != dims {
            return Err(invalid(format!("{} dimension names for {dims} dimensions", self.dimension_names.len())));
        }
        checked_product(1, &self.shape).ok_or_else(|| invalid("the shape's element count overflows"))?;
        if !self.attributes.is_null() && !self.attributes.is_object() {
            return Err(invalid("attributes is an object"));
        }
        Ok(())
    }

    /// The canonical `zarr.json` bytes of this array.
    pub fn to_bytes(&self) -> Result<Vec<u8>> {
        self.check()?;
        let names = (!self.dimension_names.is_empty()).then_some(self.dimension_names.as_slice());
        let attributes = attributes_or_empty(&self.attributes);
        canonical(&ArrayDocument {
            zarr_format: ZARR_FORMAT,
            node_type: "array",
            shape: &self.shape,
            data_type: self.data_type.name(),
            chunk_grid: Named { name: "regular", configuration: ChunkShape { chunk_shape: &self.chunk_shape } },
            chunk_key_encoding: Named { name: "default", configuration: Separator { separator: SEPARATOR } },
            fill_value: fill_value_json(self.data_type),
            codecs: self.pipeline.to_json(self.data_type),
            dimension_names: names,
            attributes: &attributes,
        })
    }

    /// The array a `zarr.json` of at most [`MAX_META_BYTES`] describes. Only the form this store
    /// writes is accepted (see the module doc); any other member or value is `Error::Invalid`.
    pub fn from_bytes(bytes: &[u8]) -> Result<ArrayMeta> {
        let document = parse_document(bytes, "array metadata")?;
        let object = as_object(&document, "array metadata")?;
        only(object, &ARRAY_MEMBERS, "array metadata")?;
        check_format(object, "array")?;

        let shape = u64_list(member(object, "shape")?, "shape")?;
        let data_type =
            member(object, "data_type")?.as_str().and_then(DataType::parse).ok_or_else(|| invalid("data_type is one of the store's types"))?;

        let grid = as_object(member(object, "chunk_grid")?, "chunk_grid")?;
        only(grid, &["name", "configuration"], "chunk_grid")?;
        if member(grid, "name")?.as_str() != Some("regular") {
            return Err(invalid("chunk_grid is `regular`"));
        }
        let grid_config = as_object(member(grid, "configuration")?, "chunk_grid configuration")?;
        only(grid_config, &["chunk_shape"], "chunk_grid configuration")?;
        let chunk_shape = u64_list(member(grid_config, "chunk_shape")?, "chunk_shape")?;

        let key_encoding = as_object(member(object, "chunk_key_encoding")?, "chunk_key_encoding")?;
        only(key_encoding, &["name", "configuration"], "chunk_key_encoding")?;
        if member(key_encoding, "name")?.as_str() != Some("default") {
            return Err(invalid("chunk_key_encoding is `default`"));
        }
        if let Some(config) = key_encoding.get("configuration") {
            let config = as_object(config, "chunk_key_encoding configuration")?;
            only(config, &["separator"], "chunk_key_encoding configuration")?;
            if member(config, "separator")?.as_str() != Some(SEPARATOR) {
                return Err(invalid("the chunk key separator is `/`"));
            }
        }

        if let Some(transformers) = object.get("storage_transformers")
            && transformers.as_array().is_none_or(|list| !list.is_empty())
        {
            return Err(invalid("storage_transformers is absent or empty"));
        }

        if member(object, "fill_value")? != &fill_value_json(data_type) {
            return Err(invalid(format!("fill_value of {} is {}", data_type.name(), fill_value_json(data_type))));
        }

        let dimension_names = match object.get("dimension_names") {
            None => Vec::new(),
            Some(names) => names
                .as_array()
                .ok_or_else(|| invalid("dimension_names is a list"))?
                .iter()
                .map(|name| match name {
                    Value::String(s) => Ok(s.clone()),
                    Value::Null => Ok(String::new()),
                    _ => Err(invalid("a dimension name is a string or null")),
                })
                .collect::<Result<Vec<String>>>()?,
        };

        let pipeline = Pipeline::from_json(member(object, "codecs")?, data_type)?;
        let meta = ArrayMeta { shape, chunk_shape, data_type, pipeline, dimension_names, attributes: attributes_member(object)? };
        meta.check()?;
        Ok(meta)
    }

    /// The elements of one chunk times the element size, with checked products. Over
    /// [`MAX_CHUNK_BYTES`] (or overflowing) is `Error::Limit`.
    pub fn chunk_bytes(&self) -> Result<usize> {
        let overflow = || limit("a chunk's element count overflows");
        let bytes = checked_product(self.data_type.size() as u64, &self.chunk_shape).ok_or_else(overflow)?;
        if bytes > MAX_CHUNK_BYTES as u64 {
            return Err(limit(format!("a chunk of {bytes} bytes is over {MAX_CHUNK_BYTES}")));
        }
        usize::try_from(bytes).map_err(|_| overflow())
    }

    /// Chunks along each axis: `ceil(shape / chunk_shape)`. A zero chunk length, which [`ArrayMeta::from_bytes`]
    /// and [`ArrayMeta::to_bytes`] refuse, gives no chunks on its axis.
    pub fn grid(&self) -> Vec<u64> {
        self.shape.iter().zip(&self.chunk_shape).map(|(&s, &c)| if c == 0 { 0 } else { s.div_ceil(c) }).collect()
    }

    /// The key of the chunk at `index`: `c/3/0/0` for `[3, 0, 0]`. An index outside [`ArrayMeta::grid`],
    /// or of the wrong length, is `Error::Invalid`.
    pub fn chunk_key(&self, index: &[u64]) -> Result<String> {
        let grid = self.grid();
        if index.len() != grid.len() {
            return Err(invalid(format!("a chunk index of {} axes in an array of {}", index.len(), grid.len())));
        }
        let mut key = String::from("c");
        for (&i, &n) in index.iter().zip(&grid) {
            if i >= n {
                return Err(invalid(format!("chunk index {i} is outside the {n} chunks of its axis")));
            }
            key.push('/');
            key.push_str(&i.to_string());
        }
        Ok(key)
    }

    /// The fill value's element bytes, little-endian. NaN is the canonical quiet NaN; the other types
    /// fill with zeros.
    pub fn fill_element(&self) -> Vec<u8> {
        match self.data_type {
            DataType::F32 => NAN32_BITS.to_le_bytes().to_vec(),
            DataType::F64 => NAN64_BITS.to_le_bytes().to_vec(),
            DataType::C128 => [NAN64_BITS.to_le_bytes(), NAN64_BITS.to_le_bytes()].concat(),
            other => vec![0; other.size()],
        }
    }
}

/// The canonical `zarr.json` of a group holding `attributes` (`Value::Null` writes `{}`).
pub fn group_bytes(attributes: &Value) -> Result<Vec<u8>> {
    canonical(&GroupDocument { zarr_format: ZARR_FORMAT, node_type: "group", attributes: &attributes_or_empty(attributes) })
}

/// The `attributes` of a group document of at most [`MAX_META_BYTES`]. Another `node_type` or
/// `zarr_format`, or a member other than these three, is `Error::Invalid`.
pub fn group_attributes(bytes: &[u8]) -> Result<Value> {
    let document = parse_document(bytes, "group metadata")?;
    let object = as_object(&document, "group metadata")?;
    only(object, &["zarr_format", "node_type", "attributes"], "group metadata")?;
    check_format(object, "group")?;
    attributes_member(object)
}
