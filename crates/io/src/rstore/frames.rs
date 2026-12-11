//! Frame sets of a step (DESIGN §5 frame axis and lattice chunks, §6.4 commit). A set holds an axis array (one f64
//! per frame) and framed fields, each an AppendArray that grows by one frame per push. A frame is visible only once
//! the caller commits its count in the step group (`StepWriter::commit`); readers stop at that count.

use std::collections::BTreeMap;

use serde_json::{Value, json};

use crate::rstore::step::{check_components, check_encoding, pipeline, segment};
use crate::rstore::{
    ArrayCount, ENTITY_CHUNK, Encoding, FRAME_CHUNK_BYTES, GRID_CHUNK, MAX_FRAMES, Role, add_arrays, check_quantity, fieldcraft_attributes, room_for,
};
use crate::store::{Key, WriteStore};
use crate::zarr::append::AppendArray;
use crate::zarr::array::{Array, from_bool, from_f32, from_f64};
use crate::zarr::checked_product;
use crate::zarr::codec::DataType;
use crate::zarr::meta::{ArrayMeta, MAX_META_BYTES, group_bytes};
use crate::{Error, Result, rstore::array_attributes};

/// Bytes of one float64 axis value.
const AXIS_BYTES: u64 = 8;

/// One frame's values of one field, in the field's declared order. A `F64` value of a field declared `single` is
/// stored as float32.
#[derive(Debug, Clone, Copy)]
pub enum FrameData<'a> {
    F32(&'a [f32]),
    F64(&'a [f64]),
    C128 { re: &'a [f64], im: &'a [f64] },
    Bool(&'a [bool]),
}

/// A framed field: its stored array, the type a push supplies, its stored type, and the values of one frame.
struct Declared {
    name: String,
    input: DataType,
    stored: DataType,
    elements: u64,
    array: AppendArray,
}

/// One frame set (`frames`, `frames_wall`, …) of a step: an axis array (`<set>/<axis>`, f64, one value per frame)
/// and its framed fields (`<set>/<field>`, `[frame, rows(on), comps…]` or `[frame, nz, ny, nx(, comps)]`), each an
/// AppendArray. Holds no store borrow.
pub struct FrameSetWriter {
    prefix: Key,
    set: String,
    axis: String,
    planned: u64,
    /// The row counts of the step's entity lists and supports at `StepWriter::frames`, for `declare`.
    rows: BTreeMap<String, u64>,
    fields: Vec<Declared>,
    axis_array: AppendArray,
    /// The step's array count; `None` for a set reopened to resume, which takes no new fields.
    count: Option<ArrayCount>,
}

/// Frames per chunk: the frame chunk budget over one chunk's bytes, at least 1 and at most `planned`.
fn frames_per_chunk(chunk_bytes: u64, planned: u64) -> u64 {
    FRAME_CHUNK_BYTES.checked_div(chunk_bytes).unwrap_or(1).clamp(1, planned)
}

/// The shape of the non-frame axes of a field: its spatial axes, then the components when there is more than one.
pub(crate) fn tail_shape(spatial: &[u64], components: usize) -> Vec<u64> {
    let mut shape = spatial.to_vec();
    if components > 1 {
        shape.push(components as u64);
    }
    shape
}

impl FrameSetWriter {
    /// Writes the set's group document and its axis array, planning `planned` frames.
    pub(crate) fn create<S: WriteStore + ?Sized>(
        store: &mut S,
        prefix: Key,
        set: &str,
        axis: &str,
        planned: u64,
        rows: BTreeMap<String, u64>,
        count: ArrayCount,
    ) -> Result<FrameSetWriter> {
        if planned == 0 {
            return Err(Error::Invalid(format!("frame set `{set}` plans no frames")));
        }
        if planned > MAX_FRAMES {
            return Err(Error::Limit(format!("frame set `{set}` plans {planned} frames (at most {MAX_FRAMES})")));
        }
        segment(axis)?;
        store.set(&prefix.join("zarr.json")?, &group_bytes(&Value::Null)?)?;
        let meta = ArrayMeta {
            shape: vec![planned],
            chunk_shape: vec![frames_per_chunk(AXIS_BYTES, planned)],
            data_type: DataType::F64,
            pipeline: pipeline(Encoding::LOSSLESS),
            dimension_names: vec!["frame".to_string()],
            attributes: fieldcraft_attributes(vec![("role", json!(Role::Axis.as_str())), ("set", json!(set))]),
        };
        room_for(&count, 1)?;
        let axis_array = AppendArray::create(store, &prefix.join(axis)?, meta)?;
        add_arrays(&count, 1);
        Ok(FrameSetWriter { prefix, set: set.to_string(), axis: axis.to_string(), planned, rows, fields: Vec::new(), axis_array, count: Some(count) })
    }

    /// Declares a framed field over an entity list or support `on` of the step: one value per row and component
    /// a frame. `enc.single` stores float32 for a `F64` field and records `"solved": "float64"`.
    pub fn declare<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        data_type: DataType,
        on: &str,
        components: usize,
        quantity: Option<&str>,
        enc: Encoding,
    ) -> Result<()> {
        let rows = *self.rows.get(on).ok_or_else(|| Error::Invalid(format!("no entity list `{on}` in this step")))?;
        if rows == 0 {
            return Err(Error::Invalid(format!("`{on}` has no rows: a frame over it holds no values")));
        }
        let place = ("on", json!(on));
        let spatial = vec![rows];
        let chunk = vec![rows.min(ENTITY_CHUNK)];
        self.add_field(
            store,
            name,
            data_type,
            Layout { spatial, chunk, dims: vec![on.replace('/', ".")], place, lattice: false },
            components,
            quantity,
            enc,
        )
    }

    /// Declares a lattice field `[frame, nz, ny, nx(, comps)]`, chunked one frame per chunk and at most `GRID_CHUNK`
    /// cells per axis. `dims` is `[nz, ny, nx]`, every extent at least 1.
    pub fn declare_grid<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        data_type: DataType,
        dims: [u64; 3],
        components: usize,
        quantity: Option<&str>,
        enc: Encoding,
    ) -> Result<()> {
        if dims.contains(&0) {
            return Err(Error::Invalid(format!("the lattice of `{name}` has an empty axis: {dims:?}")));
        }
        let chunk = dims.iter().map(|&n| n.min(GRID_CHUNK)).collect();
        let place = ("grid", json!(dims));
        let layout = Layout { spatial: dims.to_vec(), chunk, dims: vec!["z".into(), "y".into(), "x".into()], place, lattice: true };
        self.add_field(store, name, data_type, layout, components, quantity, enc)
    }

    /// Writes the frame's axis value and every declared field's values, in declaration order. All values are checked
    /// before any is appended: a refused push appends nothing. A store failure part way leaves the set's arrays
    /// at different counts; `reopen` at the committed count restores them.
    pub fn push<S: WriteStore + ?Sized>(&mut self, store: &mut S, axis_value: f64, fields: &[FrameData<'_>]) -> Result<()> {
        if !axis_value.is_finite() {
            return Err(Error::Invalid(format!("frame set `{}` has the axis value {axis_value}", self.set)));
        }
        if fields.len() != self.fields.len() {
            return Err(Error::Invalid(format!("{} values for the {} fields of frame set `{}`", fields.len(), self.fields.len(), self.set)));
        }
        if self.axis_array.rows() >= self.planned {
            return Err(Error::Limit(format!("frame set `{}` is full at {} frames", self.set, self.planned)));
        }
        let encoded = self.fields.iter().zip(fields).map(|(field, data)| encode(field, data)).collect::<Result<Vec<Vec<u8>>>>()?;
        for (field, bytes) in self.fields.iter_mut().zip(&encoded) {
            field.array.append(store, bytes)?;
        }
        self.axis_array.append(store, &from_f64(&[axis_value]))
    }

    /// Makes the pushed frames durable and returns their count. The caller commits it with
    /// `StepWriter::commit(store, head, &[(set, count)])`.
    pub fn flush<S: WriteStore + ?Sized>(&mut self, store: &mut S) -> Result<u64> {
        for field in &mut self.fields {
            field.array.flush(store)?;
        }
        self.axis_array.flush(store)
    }

    /// Trims every array to its durable frames and returns their count.
    pub fn finish<S: WriteStore + ?Sized>(self, store: &mut S) -> Result<u64> {
        for field in self.fields {
            field.array.finish(store)?;
        }
        let meta = self.axis_array.finish(store)?;
        meta.shape.first().copied().ok_or_else(|| Error::Invalid(format!("the axis of frame set `{}` has no frames axis", self.set)))
    }

    /// Resumes set `set` of step `step` after `committed` frames: the arrays keep those frames and drop the rest.
    /// The result declares nothing new; it pushes the fields that were declared before.
    pub fn reopen<S: WriteStore + ?Sized>(store: &mut S, step: &Key, set: &str, committed: u64, max_bytes: u64) -> Result<FrameSetWriter> {
        segment(set)?;
        let prefix = step.join(set)?;
        let mut axis = None;
        let mut indexed: Vec<(u64, Declared)> = Vec::new();
        for name in store.list_dir(Some(&prefix))? {
            if name == "zarr.json" {
                continue;
            }
            let path = prefix.join(&name)?;
            if store.get(&path.join("zarr.json")?, MAX_META_BYTES)?.is_none() {
                continue;
            }
            let meta = Array::open(&*store, &path)?.meta().clone();
            let attributes = array_attributes(&meta.attributes, &name)?;
            match attributes.get("role").and_then(Value::as_str) {
                Some("axis") => {
                    if axis.is_some() {
                        return Err(Error::Invalid(format!("frame set `{set}` has two axes")));
                    }
                    let planned = meta.shape.first().copied().ok_or_else(|| Error::Invalid(format!("`{name}` has no frames axis")))?;
                    let array = AppendArray::reopen(store, &path, committed, max_bytes)?;
                    axis = Some((name.clone(), array, planned));
                }
                Some("field") => {
                    let index = attributes
                        .get("index")
                        .and_then(Value::as_u64)
                        .ok_or_else(|| Error::Invalid(format!("field `{name}` of frame set `{set}` has no index")))?;
                    let input = match (meta.data_type, attributes.get("solved").and_then(Value::as_str)) {
                        (DataType::F32, Some("float64")) => DataType::F64,
                        (stored, _) => stored,
                    };
                    let elements =
                        checked_product(1, meta.shape.iter().skip(1)).ok_or_else(|| Error::Limit(format!("a frame of `{name}` overflows")))?;
                    let array = AppendArray::reopen(store, &path, committed, max_bytes)?;
                    indexed.push((index, Declared { name: name.clone(), input, stored: meta.data_type, elements, array }));
                }
                _ => return Err(Error::Invalid(format!("`{name}` is not a member of frame set `{set}`"))),
            }
        }
        let (axis_name, axis_array, planned) = axis.ok_or_else(|| Error::Invalid(format!("frame set `{set}` has no axis")))?;
        indexed.sort_by_key(|(index, _)| *index);
        if indexed.iter().enumerate().any(|(position, (index, _))| *index != position as u64) {
            return Err(Error::Invalid(format!("the fields of frame set `{set}` are not numbered 0 to {}", indexed.len())));
        }
        let fields = indexed.into_iter().map(|(_, field)| field).collect();
        Ok(FrameSetWriter { prefix, set: set.to_string(), axis: axis_name, planned, rows: BTreeMap::new(), fields, axis_array, count: None })
    }

    /// Creates one framed field's array and records it. Its chunks hold `frames_per_chunk` frames of the chunk's
    /// bytes, or one frame for a lattice.
    fn add_field<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        data_type: DataType,
        layout: Layout,
        components: usize,
        quantity: Option<&str>,
        enc: Encoding,
    ) -> Result<()> {
        segment(name)?;
        if name == self.axis || self.fields.iter().any(|field| field.name == name) {
            return Err(Error::Invalid(format!("`{name}` is already a member of frame set `{}`", self.set)));
        }
        let count =
            self.count.as_ref().ok_or_else(|| Error::Invalid(format!("frame set `{}` was reopened to resume: it takes no new fields", self.set)))?;
        room_for(count, 1)?;
        check_components(components)?;
        check_encoding(&format!("{}/{name}", self.set), enc)?;
        let stored = match data_type {
            DataType::F64 if enc.single => DataType::F32,
            DataType::F32 | DataType::F64 | DataType::C128 | DataType::Bool if !enc.single => data_type,
            _ => return Err(Error::Invalid(format!("`{name}`: {} does not take single precision", data_type.name()))),
        };
        if data_type == DataType::Bool && components != 1 {
            return Err(Error::Invalid(format!("`{name}` is boolean: one component")));
        }
        let Layout { spatial, chunk, mut dims, place, lattice } = layout;
        let chunk_values = checked_product(components as u64, chunk.iter()).ok_or_else(|| Error::Limit(format!("a chunk of `{name}` overflows")))?;
        let chunk_bytes = chunk_values.checked_mul(stored.size() as u64).ok_or_else(|| Error::Limit(format!("a chunk of `{name}` overflows")))?;
        let frames_chunk = if lattice { 1 } else { frames_per_chunk(chunk_bytes, self.planned) };
        let elements = checked_product(components as u64, spatial.iter()).ok_or_else(|| Error::Limit(format!("a frame of `{name}` overflows")))?;

        let mut attributes = vec![
            ("role", json!(Role::Field.as_str())),
            ("components", json!(components)),
            ("axis", json!(self.axis)),
            ("index", json!(self.fields.len())),
            place,
        ];
        if let Some(quantity) = quantity {
            check_quantity(quantity)?;
            attributes.push(("quantity", json!(quantity)));
        }
        if enc.single {
            attributes.push(("solved", json!("float64")));
        }
        if components > 1 {
            dims.push("component".to_string());
        }
        let mut shape = vec![self.planned];
        shape.extend(tail_shape(&spatial, components));
        let mut chunk_shape = vec![frames_chunk];
        chunk_shape.extend(tail_shape(&chunk, components));
        let mut dimension_names = vec!["frame".to_string()];
        dimension_names.extend(dims);
        let meta = ArrayMeta {
            shape,
            chunk_shape,
            data_type: stored,
            pipeline: pipeline(enc),
            dimension_names,
            attributes: fieldcraft_attributes(attributes),
        };
        let array = AppendArray::create(store, &self.prefix.join(name)?, meta)?;
        add_arrays(count, 1);
        self.fields.push(Declared { name: name.to_string(), input: data_type, stored, elements, array });
        Ok(())
    }
}

/// A field's frame layout: its spatial axes and their chunk, its dimension names and its attribute that names the
/// list or lattice it is over.
struct Layout {
    spatial: Vec<u64>,
    chunk: Vec<u64>,
    dims: Vec<String>,
    place: (&'static str, Value),
    lattice: bool,
}

/// One frame of one field as the array's bytes; a value count that is not the field's, or a type it does not take, is
/// `Error::Invalid`.
fn encode(field: &Declared, data: &FrameData<'_>) -> Result<Vec<u8>> {
    let (count, bytes) = match (field.input, data) {
        (DataType::F64, FrameData::F64(values)) => {
            let bytes =
                if field.stored == DataType::F32 { from_f32(&values.iter().map(|&v| v as f32).collect::<Vec<f32>>()) } else { from_f64(values) };
            (values.len(), bytes)
        }
        (DataType::F32, FrameData::F32(values)) => (values.len(), from_f32(values)),
        (DataType::C128, FrameData::C128 { re, im }) => {
            if re.len() != im.len() {
                return Err(Error::Invalid(format!("`{}`: {} real and {} imaginary values", field.name, re.len(), im.len())));
            }
            let mut interleaved = Vec::with_capacity(re.len().saturating_mul(2));
            for (a, b) in re.iter().zip(im.iter()) {
                interleaved.push(*a);
                interleaved.push(*b);
            }
            (re.len(), from_f64(&interleaved))
        }
        (DataType::Bool, FrameData::Bool(values)) => (values.len(), from_bool(values)),
        _ => return Err(Error::Invalid(format!("`{}` takes {} values", field.name, field.input.name()))),
    };
    let expected = usize::try_from(field.elements).map_err(|_| Error::Limit(format!("a frame of `{}` is too large", field.name)))?;
    if count != expected {
        return Err(Error::Invalid(format!("`{}`: {count} values a frame, expected {expected}", field.name)));
    }
    Ok(bytes)
}
