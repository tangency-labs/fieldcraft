//! One step's group: its entity lists, supports, fields, tables, ragged rows and text, written under a
//! prefix and read back with the caller's memory cap. The head and the frame counts are the group's
//! attributes, committed by one atomic `set`.

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use serde_json::{Map, Value, json};

use crate::rstore::frames::FrameSetWriter;
use crate::rstore::frames::tail_shape;
use crate::rstore::{
    ArrayCount, ENTITY_CHUNK, Encoding, MAX_ARRAYS, MAX_COMPONENTS, MAX_FRAMES, RESERVED, ReadBudget, TABLE_CHUNK, add_arrays, array_attributes,
    check_quantity, fieldcraft_attributes, room_for, under,
};
use crate::store::{Key, ReadStore, WriteStore, is_under};
use crate::zarr::array::{
    Array, from_bool, from_f32, from_f64, from_i32, from_u32, from_u64, to_bool, to_f32, to_f64, to_i32, to_u32, to_u64, write_array,
};
use crate::zarr::codec::{DataType, Pipeline};
use crate::zarr::meta::{ArrayMeta, MAX_META_BYTES, group_attributes, group_bytes};
use crate::{Error, Result};

/// What an array of a step holds; written as the `role` attribute.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Role {
    Labels,
    Support,
    Field,
    Column,
    Ragged,
    Text,
    Axis,
}

impl Role {
    pub fn as_str(self) -> &'static str {
        match self {
            Role::Labels => "labels",
            Role::Support => "support",
            Role::Field => "field",
            Role::Column => "column",
            Role::Ragged => "ragged",
            Role::Text => "text",
            Role::Axis => "axis",
        }
    }
}

/// Writes one step's group under `prefix` (`s-<id>` or `s-<id>.run`). Holds no borrow of the store: every call
/// takes it, so a solve keeps the writer across its steps (P4b, P7).
pub struct StepWriter {
    prefix: Key,
    members: BTreeMap<String, Role>,
    rows: BTreeMap<String, u64>,
    groups: BTreeSet<String>,
    sets: BTreeSet<String>,
    /// Arrays of the step, its frame sets' included.
    count: ArrayCount,
}

impl StepWriter {
    /// Erases `prefix` and writes an empty step group `zarr.json`. The caller writes a step that replaces a
    /// committed one under a prefix of its own (`s-<id>.run`), so the committed step stays readable.
    pub fn create<S: WriteStore + ?Sized>(store: &mut S, prefix: Key) -> Result<StepWriter> {
        store.erase_prefix(&prefix)?;
        store.set(&prefix.join("zarr.json")?, &group_bytes(&Value::Null)?)?;
        Ok(StepWriter {
            prefix,
            members: BTreeMap::new(),
            rows: BTreeMap::new(),
            groups: BTreeSet::new(),
            sets: BTreeSet::new(),
            count: ArrayCount::default(),
        })
    }

    pub fn prefix(&self) -> &Key {
        &self.prefix
    }

    /// An entity list ("nodes", "elements", "cells", "points"): strictly ascending labels.
    pub fn labels<S: WriteStore + ?Sized>(&mut self, store: &mut S, name: &str, labels: &[u32]) -> Result<()> {
        segment(name)?;
        if !ascending(labels) {
            return Err(Error::Invalid(format!("the labels of `{name}` are not strictly ascending")));
        }
        let meta = array_meta(labels.len() as u64, 1, ENTITY_CHUNK, DataType::U32, lossless(), Vec::new(), attributes(Role::Labels, vec![]));
        self.put(store, name, Role::Labels, meta, &from_u32(labels))?;
        self.rows.insert(name.to_string(), labels.len() as u64);
        Ok(())
    }

    /// `supports/<name>`: strictly ascending row indices into the entity list `of`, each below its row count.
    pub fn support<S: WriteStore + ?Sized>(&mut self, store: &mut S, name: &str, of: &str, indices: &[u32]) -> Result<()> {
        segment(name)?;
        if self.members.get(of) != Some(&Role::Labels) {
            return Err(Error::Invalid(format!("`{of}` is not an entity list of this step")));
        }
        let rows = self.entity_rows(of)?;
        if !ascending(indices) || indices.iter().any(|&r| u64::from(r) >= rows) {
            return Err(Error::Invalid(format!("the rows of support `{name}` are not ascending or not below the {rows} rows of `{of}`")));
        }
        let path = format!("supports/{name}");
        let meta = array_meta(
            indices.len() as u64,
            1,
            ENTITY_CHUNK,
            DataType::U32,
            lossless(),
            Vec::new(),
            attributes(Role::Support, vec![("on", json!(of))]),
        );
        self.put(store, &path, Role::Support, meta, &from_u32(indices))?;
        self.rows.insert(path, indices.len() as u64);
        Ok(())
    }

    /// A single-state field over `on` (an entity list, or `supports/<name>`): `values.len() == rows(on) * components`.
    /// `enc.single` stores float32 and records `"solved": "float64"`.
    pub fn field_f64<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        on: &str,
        components: usize,
        quantity: Option<&str>,
        values: &[f64],
        enc: Encoding,
    ) -> Result<()> {
        check_encoding(name, enc)?;
        let rows = self.field_rows(on, components, values.len())?;
        if enc.single {
            let single: Vec<f32> = values.iter().map(|&v| v as f32).collect();
            self.put_field(store, name, on, components, quantity, rows, DataType::F32, pipeline(enc), true, &from_f32(&single))
        } else {
            self.put_field(store, name, on, components, quantity, rows, DataType::F64, pipeline(enc), false, &from_f64(values))
        }
    }

    /// A float32 field. Its values are already single precision, so `enc.single` is refused.
    pub fn field_f32<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        on: &str,
        components: usize,
        quantity: Option<&str>,
        values: &[f32],
        enc: Encoding,
    ) -> Result<()> {
        if enc.single {
            return Err(Error::Invalid(format!("`{name}` holds float32 values already: `single` does not apply")));
        }
        check_encoding(name, enc)?;
        let rows = self.field_rows(on, components, values.len())?;
        self.put_field(store, name, on, components, quantity, rows, DataType::F32, pipeline(enc), false, &from_f32(values))
    }

    /// Complex: `re` and `im` (equal lengths) interleaved into complex128 elements. complex128 has no single
    /// precision, so `enc.single` is refused.
    pub fn field_c128<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        on: &str,
        components: usize,
        quantity: Option<&str>,
        re: &[f64],
        im: &[f64],
        enc: Encoding,
    ) -> Result<()> {
        if enc.single {
            return Err(Error::Invalid(format!("`{name}` is complex128, which has no single precision")));
        }
        if re.len() != im.len() {
            return Err(Error::Invalid(format!("`{name}`: {} real and {} imaginary values", re.len(), im.len())));
        }
        check_encoding(name, enc)?;
        let rows = self.field_rows(on, components, re.len())?;
        let mut interleaved = Vec::with_capacity(re.len().saturating_mul(2));
        for (a, b) in re.iter().zip(im) {
            interleaved.push(*a);
            interleaved.push(*b);
        }
        self.put_field(store, name, on, components, quantity, rows, DataType::C128, pipeline(enc), false, &from_f64(&interleaved))
    }

    /// A boolean field of one component over `on`, stored lossless.
    pub fn field_bool<S: WriteStore + ?Sized>(&mut self, store: &mut S, name: &str, on: &str, values: &[bool]) -> Result<()> {
        let rows = self.field_rows(on, 1, values.len())?;
        self.put_field(store, name, on, 1, None, rows, DataType::Bool, lossless(), false, &from_bool(values))
    }

    /// `tables/<table>/<column>`: `components` values per table row (`values.len()` a multiple of `components`);
    /// the columns of one table have one row count (else `Invalid`). A record member of `[f64; 6]` is one column
    /// of six components.
    pub fn column_f64<S: WriteStore + ?Sized>(&mut self, store: &mut S, table: &str, column: &str, components: usize, values: &[f64]) -> Result<()> {
        check_components(components)?;
        if !values.len().is_multiple_of(components) {
            return Err(Error::Invalid(format!("column `{column}`: {} values are not whole rows of {components}", values.len())));
        }
        let rows = (values.len() / components) as u64;
        self.column_write(store, table, column, components, rows, DataType::F64, &from_f64(values))
    }

    pub fn column_u32<S: WriteStore + ?Sized>(&mut self, store: &mut S, table: &str, column: &str, values: &[u32]) -> Result<()> {
        self.column_write(store, table, column, 1, values.len() as u64, DataType::U32, &from_u32(values))
    }

    pub fn column_i32<S: WriteStore + ?Sized>(&mut self, store: &mut S, table: &str, column: &str, values: &[i32]) -> Result<()> {
        self.column_write(store, table, column, 1, values.len() as u64, DataType::I32, &from_i32(values))
    }

    pub fn column_bool<S: WriteStore + ?Sized>(&mut self, store: &mut S, table: &str, column: &str, values: &[bool]) -> Result<()> {
        self.column_write(store, table, column, 1, values.len() as u64, DataType::Bool, &from_bool(values))
    }

    /// Ragged rows: `<name>_offsets` (uint64, in items: starts at 0, ascends, ends at the item count) and
    /// `<name>_values` (`[items, components]`; an item is `components` values, e.g. one `[f64; 6]`).
    pub fn ragged_f64<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        components: usize,
        offsets: &[u64],
        values: &[f64],
    ) -> Result<()> {
        check_components(components)?;
        if !values.len().is_multiple_of(components) {
            return Err(Error::Invalid(format!("`{name}`: {} values are not whole items of {components}", values.len())));
        }
        let items = (values.len() / components) as u64;
        check_offsets(name, offsets, items)?;
        self.pair(store, name, Role::Ragged, components, offsets, DataType::F64, &from_f64(values), items)
    }

    pub fn ragged_u32<S: WriteStore + ?Sized>(&mut self, store: &mut S, name: &str, offsets: &[u64], values: &[u32]) -> Result<()> {
        let items = values.len() as u64;
        check_offsets(name, offsets, items)?;
        self.pair(store, name, Role::Ragged, 1, offsets, DataType::U32, &from_u32(values), items)
    }

    /// A list of strings (warnings, names, messages): a pair `<name>_offsets` (uint64, in bytes) and `<name>_values`
    /// (uint8, the UTF-8 bytes one after another), role `text`. A `name` of the form `tables/<table>/<column>` is a
    /// text column of that table, and its row count is checked like any column's.
    pub fn strings<S: WriteStore + ?Sized>(&mut self, store: &mut S, name: &str, values: &[String]) -> Result<()> {
        let mut offsets = Vec::with_capacity(values.len() + 1);
        let mut bytes = Vec::new();
        offsets.push(0u64);
        for value in values {
            bytes.extend_from_slice(value.as_bytes());
            offsets.push(bytes.len() as u64);
        }
        let items = bytes.len() as u64;
        self.pair(store, name, Role::Text, 1, &offsets, DataType::U8, &bytes, items)
    }

    /// A frame set `set` of this step: its axis `axis` (one f64 per frame) and up to `planned` frames. The fields are
    /// declared on the returned writer; the set's frames are visible once `commit` lists their count.
    pub fn frames<S: WriteStore + ?Sized>(&mut self, store: &mut S, set: &str, axis: &str, planned: u64) -> Result<FrameSetWriter> {
        segment(set)?;
        self.claim(set)?;
        let writer = FrameSetWriter::create(store, self.prefix.join(set)?, set, axis, planned, self.rows.clone(), self.count.clone())?;
        self.sets.insert(set.to_string());
        Ok(writer)
    }

    /// The commit: the step group's `zarr.json`, attributes {"fieldcraft": {"head": head, "frames": {set: count}}},
    /// one atomic `set`. `frames` lists each frame set's durable count (P4b passes them; `&[]` when none). A
    /// document over MAX_META_BYTES is `Error::Limit` and nothing is written: the previous commit still reads.
    pub fn commit<S: WriteStore + ?Sized>(&mut self, store: &mut S, head: &Value, frames: &[(&str, u64)]) -> Result<()> {
        let mut counts = Map::new();
        for (set, count) in frames {
            segment(set)?;
            if *count > MAX_FRAMES {
                return Err(Error::Limit(format!("frame set `{set}` has {count} frames (at most {MAX_FRAMES})")));
            }
            if counts.insert(set.to_string(), json!(count)).is_some() {
                return Err(Error::Invalid(format!("frame set `{set}` is listed twice")));
            }
        }
        let bytes = group_bytes(&json!({"fieldcraft": {"head": head, "frames": counts}}))?;
        if bytes.len() as u64 > MAX_META_BYTES {
            return Err(Error::Limit(format!("the head of step `{}` is {} bytes (at most {MAX_META_BYTES})", self.prefix.as_str(), bytes.len())));
        }
        store.set(&self.prefix.join("zarr.json")?, &bytes)
    }

    fn entity_rows(&self, on: &str) -> Result<u64> {
        self.rows.get(on).copied().ok_or_else(|| Error::Invalid(format!("no entity list `{on}` in this step")))
    }

    /// The rows of a field over `on`, after its components and element count are checked.
    fn field_rows(&self, on: &str, components: usize, count: usize) -> Result<u64> {
        check_components(components)?;
        let rows = self.entity_rows(on)?;
        let expected = rows.checked_mul(components as u64).ok_or_else(|| Error::Limit("a field's size overflows".into()))?;
        if count as u64 != expected {
            return Err(Error::Invalid(format!("{count} values for {rows} rows of {components} components over `{on}`")));
        }
        Ok(rows)
    }

    fn put_field<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        on: &str,
        components: usize,
        quantity: Option<&str>,
        rows: u64,
        data_type: DataType,
        pipeline: Pipeline,
        solved: bool,
        data: &[u8],
    ) -> Result<()> {
        let mut members = vec![("on", json!(on)), ("components", json!(components))];
        if let Some(quantity) = quantity {
            check_quantity(quantity)?;
            members.push(("quantity", json!(quantity)));
        }
        if solved {
            members.push(("solved", json!("float64")));
        }
        let mut dimensions = vec![on.replace('/', ".")];
        if components > 1 {
            dimensions.push("component".to_string());
        }
        let meta = array_meta(rows, components, ENTITY_CHUNK, data_type, pipeline, dimensions, attributes(Role::Field, members));
        self.put(store, name, Role::Field, meta, data)
    }

    fn column_write<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        table: &str,
        column: &str,
        components: usize,
        rows: u64,
        data_type: DataType,
        data: &[u8],
    ) -> Result<()> {
        segment(table)?;
        segment(column)?;
        let table_key = format!("tables/{table}");
        self.rows_check(&table_key, rows)?;
        let meta = array_meta(rows, components, TABLE_CHUNK, data_type, lossless(), Vec::new(), attributes(Role::Column, vec![]));
        self.put(store, &format!("tables/{table}/{column}"), Role::Column, meta, data)?;
        self.rows.insert(table_key, rows);
        Ok(())
    }

    fn rows_check(&self, key: &str, rows: u64) -> Result<()> {
        match self.rows.get(key) {
            Some(&n) if n != rows => Err(Error::Invalid(format!("`{key}` has {n} rows, and this column has {rows}"))),
            _ => Ok(()),
        }
    }

    /// The offsets and values of a ragged pair (`name` gets `_offsets` and `_values`), both checked before either is
    /// written. A pair named `tables/<table>/<column>` is a member of that table: one offset range per table row.
    fn pair<S: WriteStore + ?Sized>(
        &mut self,
        store: &mut S,
        name: &str,
        role: Role,
        components: usize,
        offsets: &[u64],
        data_type: DataType,
        data: &[u8],
        items: u64,
    ) -> Result<()> {
        let table = table_of(name)?;
        let rows = (offsets.len() as u64).saturating_sub(1);
        if let Some(table_key) = &table {
            self.rows_check(table_key, rows)?;
        }
        let offsets_path = format!("{name}_offsets");
        let values_path = format!("{name}_values");
        self.claim(&offsets_path)?;
        self.claim(&values_path)?;
        // Both arrays or neither: room for the two is checked before the first is written.
        room_for(&self.count, 2)?;
        let offsets_meta = array_meta(offsets.len() as u64, 1, TABLE_CHUNK, DataType::U64, lossless(), Vec::new(), attributes(role, vec![]));
        let values_meta = array_meta(items, components, TABLE_CHUNK, data_type, lossless(), Vec::new(), attributes(role, vec![]));
        self.put(store, &offsets_path, role, offsets_meta, &from_u64(offsets))?;
        self.put(store, &values_path, role, values_meta, data)?;
        if let Some(table_key) = table {
            self.rows.insert(table_key, rows);
        }
        Ok(())
    }

    /// Writes one array at `path` with its role, after its path is claimed and its group documents exist.
    fn put<S: WriteStore + ?Sized>(&mut self, store: &mut S, path: &str, role: Role, meta: ArrayMeta, data: &[u8]) -> Result<()> {
        self.claim(path)?;
        room_for(&self.count, 1)?;
        self.ensure_groups(store, path)?;
        write_array(store, &self.prefix.join(path)?, &meta, data)?;
        add_arrays(&self.count, 1);
        self.members.insert(path.to_string(), role);
        Ok(())
    }

    /// A path a new array may take: a valid key, not reserved, not written, not under or over another array.
    fn claim(&self, path: &str) -> Result<()> {
        self.prefix.join(path)?;
        if RESERVED.contains(&path) {
            return Err(Error::Invalid(format!("`{path}` is a reserved name")));
        }
        if self.members.contains_key(path) {
            return Err(Error::Invalid(format!("`{path}` is already written")));
        }
        if let Some(other) = self.members.keys().find(|m| is_under(m, path) || is_under(path, m)) {
            return Err(Error::Invalid(format!("`{path}` and `{other}` cannot both be arrays")));
        }
        if let Some(other) = self.sets.iter().find(|set| is_under(path, set) || is_under(set, path)) {
            return Err(Error::Invalid(format!("`{path}` and frame set `{other}` cannot share a name")));
        }
        Ok(())
    }

    /// The group documents of the folders above `path` (below the step), written once each.
    fn ensure_groups<S: WriteStore + ?Sized>(&mut self, store: &mut S, path: &str) -> Result<()> {
        let parts: Vec<&str> = path.split('/').collect();
        for depth in 1..parts.len() {
            let group = parts.iter().take(depth).copied().collect::<Vec<&str>>().join("/");
            if self.groups.insert(group.clone()) {
                store.set(&self.prefix.join(&group)?.join("zarr.json")?, &group_bytes(&Value::Null)?)?;
            }
        }
        Ok(())
    }
}

/// Reads one step's group.
pub struct StepReader<'s, S: ?Sized> {
    prefix: Key,
    budget: &'s ReadBudget,
    head: Value,
    frames: BTreeMap<String, u64>,
    members: BTreeMap<String, Array<'s, S>>,
    asked: RefCell<BTreeSet<String>>,
}

impl<'s, S: ReadStore + ?Sized> StepReader<'s, S> {
    /// Reads the step group. Every array read takes its decoded bytes from `budget` before it is read; past the
    /// budget it is `Error::Limit`. A group with more than MAX_ARRAYS arrays is `Error::Limit`.
    pub fn open(store: &'s S, prefix: Key, budget: &'s ReadBudget) -> Result<StepReader<'s, S>> {
        let bytes = store
            .get(&prefix.join("zarr.json")?, MAX_META_BYTES)?
            .ok_or_else(|| Error::Invalid(format!("no step group at `{}`", prefix.as_str())))?;
        let attributes = group_attributes(&bytes)?;
        let fc = attributes
            .get("fieldcraft")
            .and_then(Value::as_object)
            .ok_or_else(|| Error::Invalid(format!("step `{}` has no committed head", prefix.as_str())))?;
        let head = fc.get("head").cloned().ok_or_else(|| Error::Invalid(format!("step `{}` has no committed head", prefix.as_str())))?;
        let frames = match fc.get("frames") {
            None => BTreeMap::new(),
            Some(value) => value
                .as_object()
                .ok_or_else(|| Error::Invalid("the frame counts are an object".into()))?
                .iter()
                .map(|(set, count)| {
                    let n = count.as_u64().ok_or_else(|| Error::Invalid(format!("frame set `{set}` has no count")))?;
                    if n > MAX_FRAMES {
                        return Err(Error::Limit(format!("frame set `{set}` has {n} frames (at most {MAX_FRAMES})")));
                    }
                    Ok((set.clone(), n))
                })
                .collect::<Result<BTreeMap<String, u64>>>()?,
        };
        let members = member_arrays(store, &prefix)?;
        Ok(StepReader { prefix, budget, head, frames, members, asked: RefCell::new(BTreeSet::new()) })
    }

    pub fn prefix(&self) -> &Key {
        &self.prefix
    }

    pub fn head(&self) -> &Value {
        &self.head
    }

    /// Committed frames of a set; 0 when the set is absent.
    pub fn frames(&self, set: &str) -> u64 {
        self.frames.get(set).copied().unwrap_or(0)
    }

    /// Absent → empty, in every reader below.
    pub fn labels(&self, name: &str) -> Result<Vec<u32>> {
        let Some(array) = self.array(name)? else {
            return Ok(Vec::new());
        };
        check_meta(array.meta(), name, Role::Labels, DataType::U32)?;
        let values = to_u32(&self.read(array, name)?)?;
        if !ascending(&values) {
            return Err(Error::Invalid(format!("the labels of `{name}` are not strictly ascending")));
        }
        Ok(values)
    }

    /// Absent → empty; the rows are ascending and below the row count of the list they index.
    pub fn support(&self, name: &str) -> Result<Vec<u32>> {
        let path = format!("supports/{name}");
        let Some(array) = self.array(&path)? else {
            return Ok(Vec::new());
        };
        check_meta(array.meta(), &path, Role::Support, DataType::U32)?;
        let of = on_attribute(array.meta(), &path)?;
        let rows = self.rows_of(of)?;
        let values = to_u32(&self.read(array, &path)?)?;
        if !ascending(&values) || values.iter().any(|&r| u64::from(r) >= rows) {
            return Err(Error::Invalid(format!("the rows of support `{name}` are not ascending or not below the {rows} rows of `{of}`")));
        }
        Ok(values)
    }

    /// A float32 array widens to f64. Lengths are checked against `on`'s rows × components.
    pub fn field_f64(&self, name: &str, on: &str, components: usize) -> Result<Vec<f64>> {
        match self.field_bytes(name, on, components)? {
            None => Ok(Vec::new()),
            Some((DataType::F64, bytes)) => to_f64(&bytes),
            Some((DataType::F32, bytes)) => Ok(to_f32(&bytes)?.into_iter().map(f64::from).collect()),
            Some((other, _)) => Err(type_error(name, other, "float64")),
        }
    }

    pub fn field_f32(&self, name: &str, on: &str, components: usize) -> Result<Vec<f32>> {
        match self.field_bytes(name, on, components)? {
            None => Ok(Vec::new()),
            Some((DataType::F32, bytes)) => to_f32(&bytes),
            Some((other, _)) => Err(type_error(name, other, "float32")),
        }
    }

    pub fn field_c128(&self, name: &str, on: &str, components: usize) -> Result<(Vec<f64>, Vec<f64>)> {
        match self.field_bytes(name, on, components)? {
            None => Ok((Vec::new(), Vec::new())),
            Some((DataType::C128, bytes)) => {
                let values = to_f64(&bytes)?;
                let re = values.iter().step_by(2).copied().collect();
                let im = values.iter().skip(1).step_by(2).copied().collect();
                Ok((re, im))
            }
            Some((other, _)) => Err(type_error(name, other, "complex128")),
        }
    }

    pub fn field_bool(&self, name: &str, on: &str) -> Result<Vec<bool>> {
        match self.field_bytes(name, on, 1)? {
            None => Ok(Vec::new()),
            Some((DataType::Bool, bytes)) => to_bool(&bytes),
            Some((other, _)) => Err(type_error(name, other, "bool")),
        }
    }

    /// Table columns: the row count of the table (all columns agree) is checked.
    pub fn column_f64(&self, table: &str, column: &str, components: usize) -> Result<Vec<f64>> {
        match self.column_bytes(table, column, components, DataType::F64)? {
            None => Ok(Vec::new()),
            Some(bytes) => to_f64(&bytes),
        }
    }

    pub fn column_u32(&self, table: &str, column: &str) -> Result<Vec<u32>> {
        match self.column_bytes(table, column, 1, DataType::U32)? {
            None => Ok(Vec::new()),
            Some(bytes) => to_u32(&bytes),
        }
    }

    pub fn column_i32(&self, table: &str, column: &str) -> Result<Vec<i32>> {
        match self.column_bytes(table, column, 1, DataType::I32)? {
            None => Ok(Vec::new()),
            Some(bytes) => to_i32(&bytes),
        }
    }

    pub fn column_bool(&self, table: &str, column: &str) -> Result<Vec<bool>> {
        match self.column_bytes(table, column, 1, DataType::Bool)? {
            None => Ok(Vec::new()),
            Some(bytes) => to_bool(&bytes),
        }
    }

    /// A ragged pair: the offsets (in items) and the values, `components` per item.
    pub fn ragged_f64(&self, name: &str, components: usize) -> Result<(Vec<u64>, Vec<f64>)> {
        match self.pair(name, Role::Ragged, components, DataType::F64)? {
            None => Ok((Vec::new(), Vec::new())),
            Some((offsets, bytes)) => Ok((offsets, to_f64(&bytes)?)),
        }
    }

    pub fn ragged_u32(&self, name: &str) -> Result<(Vec<u64>, Vec<u32>)> {
        match self.pair(name, Role::Ragged, 1, DataType::U32)? {
            None => Ok((Vec::new(), Vec::new())),
            Some((offsets, bytes)) => Ok((offsets, to_u32(&bytes)?)),
        }
    }

    /// Each string must be valid UTF-8 (else `Invalid` naming the array and the index).
    pub fn strings(&self, name: &str) -> Result<Vec<String>> {
        let Some((offsets, bytes)) = self.pair(name, Role::Text, 1, DataType::U8)? else {
            return Ok(Vec::new());
        };
        let mut out = Vec::with_capacity(offsets.len().saturating_sub(1));
        for (index, window) in offsets.windows(2).enumerate() {
            let &[start, end] = window else {
                return Err(Error::Invalid(format!("the offsets of `{name}` are not pairs")));
            };
            let range = usize::try_from(start).ok().zip(usize::try_from(end).ok());
            let slice =
                range.and_then(|(a, b)| bytes.get(a..b)).ok_or_else(|| Error::Invalid(format!("item {index} of `{name}` is outside its values")))?;
            let text = std::str::from_utf8(slice).map_err(|_| Error::Invalid(format!("item {index} of `{name}` is not UTF-8")))?;
            out.push(text.to_string());
        }
        Ok(out)
    }

    /// Arrays of the group (recursively) that no reader call asked for: the caller turns them into notes.
    pub fn unread(&self) -> Result<Vec<String>> {
        let asked = self.asked.borrow();
        Ok(self.members.keys().filter(|m| !asked.contains(m.as_str())).cloned().collect())
    }

    /// The array at `path` (relative to the step), marked as asked; `None` when the group has none.
    fn array(&self, path: &str) -> Result<Option<&Array<'s, S>>> {
        self.asked.borrow_mut().insert(path.to_string());
        Ok(self.members.get(path))
    }

    fn read(&self, array: &Array<'s, S>, name: &str) -> Result<Vec<u8>> {
        let rows = one_d(array.meta(), name)?;
        self.read_rows(array, 0..rows)
    }

    /// Rows `rows` of `array`: the bytes the read decodes are spent from the budget before any chunk is read.
    fn read_rows(&self, array: &Array<'s, S>, rows: Range<u64>) -> Result<Vec<u8>> {
        let cost = array.read_rows_cost(rows.clone())?;
        self.budget.spend(cost.decoded)?;
        array.read_rows(rows, cost.output)
    }

    /// Whether the step holds an array at `path` (relative to the step); nothing is read.
    pub fn has(&self, path: &str) -> bool {
        self.members.contains_key(path)
    }

    /// The committed axis of frame set `set`: one value per committed frame, empty when the set has no frames.
    pub fn axis(&self, set: &str) -> Result<Vec<f64>> {
        let committed = self.frames(set);
        if committed == 0 {
            return Ok(Vec::new());
        }
        let path = self.axis_path(set)?;
        let array = self.array(&path)?.ok_or_else(|| Error::Invalid(format!("frame set `{set}` has no axis")))?;
        check_meta(array.meta(), &path, Role::Axis, DataType::F64)?;
        let planned = first(array.meta(), &path)?;
        if committed > planned {
            return Err(Error::Invalid(format!("frame set `{set}` commits {committed} frames; its axis holds {planned}")));
        }
        to_f64(&self.read_rows(array, 0..committed)?)
    }

    /// One committed frame of a field, widened to f64 when it is stored as float32.
    pub fn frame_f64(&self, set: &str, name: &str, frame: u64, out: &mut Vec<f64>) -> Result<()> {
        let (data_type, bytes) = self.frame_bytes(set, name, frame)?;
        let values = match data_type {
            DataType::F64 => to_f64(&bytes)?,
            DataType::F32 => to_f32(&bytes)?.into_iter().map(f64::from).collect(),
            other => return Err(type_error(name, other, "float64")),
        };
        out.clear();
        out.extend(values);
        Ok(())
    }

    pub fn frame_f32(&self, set: &str, name: &str, frame: u64, out: &mut Vec<f32>) -> Result<()> {
        let (data_type, bytes) = self.frame_bytes(set, name, frame)?;
        let values = match data_type {
            DataType::F32 => to_f32(&bytes)?,
            other => return Err(type_error(name, other, "float32")),
        };
        out.clear();
        out.extend(values);
        Ok(())
    }

    /// A committed complex frame: its real and imaginary parts.
    pub fn frame_c128(&self, set: &str, name: &str, frame: u64, re: &mut Vec<f64>, im: &mut Vec<f64>) -> Result<()> {
        let (data_type, bytes) = self.frame_bytes(set, name, frame)?;
        match data_type {
            DataType::C128 => {
                let values = to_f64(&bytes)?;
                re.clear();
                im.clear();
                re.extend(values.iter().step_by(2));
                im.extend(values.iter().skip(1).step_by(2));
                Ok(())
            }
            other => Err(type_error(name, other, "complex128")),
        }
    }

    pub fn frame_bool(&self, set: &str, name: &str, frame: u64, out: &mut Vec<bool>) -> Result<()> {
        let (data_type, bytes) = self.frame_bytes(set, name, frame)?;
        let values = match data_type {
            DataType::Bool => to_bool(&bytes)?,
            other => return Err(type_error(name, other, "bool")),
        };
        out.clear();
        out.extend(values);
        Ok(())
    }

    /// Every committed frame of a field, frame-major and widened to f64 when stored as float32: one read of the
    /// field's chunks, where a frame-by-frame read would fetch each chunk once per frame it holds.
    pub fn frames_f64(&self, set: &str, name: &str) -> Result<Vec<f64>> {
        let (data_type, bytes) = self.frames_bytes_of(set, name, 0..self.frames(set))?;
        match data_type {
            DataType::F64 => to_f64(&bytes),
            DataType::F32 => Ok(to_f32(&bytes)?.into_iter().map(f64::from).collect()),
            other => Err(type_error(name, other, "float64")),
        }
    }

    /// Every committed frame of a float32 field, frame-major.
    pub fn frames_f32(&self, set: &str, name: &str) -> Result<Vec<f32>> {
        let (data_type, bytes) = self.frames_bytes_of(set, name, 0..self.frames(set))?;
        match data_type {
            DataType::F32 => to_f32(&bytes),
            other => Err(type_error(name, other, "float32")),
        }
    }

    /// Every committed frame of a complex field, frame-major: its real and imaginary parts.
    pub fn frames_c128(&self, set: &str, name: &str) -> Result<(Vec<f64>, Vec<f64>)> {
        let (data_type, bytes) = self.frames_bytes_of(set, name, 0..self.frames(set))?;
        match data_type {
            DataType::C128 => {
                let values = to_f64(&bytes)?;
                Ok((values.iter().step_by(2).copied().collect(), values.iter().skip(1).step_by(2).copied().collect()))
            }
            other => Err(type_error(name, other, "complex128")),
        }
    }

    /// Every committed frame of a bool field, frame-major.
    pub fn frames_bool(&self, set: &str, name: &str) -> Result<Vec<bool>> {
        let (data_type, bytes) = self.frames_bytes_of(set, name, 0..self.frames(set))?;
        match data_type {
            DataType::Bool => to_bool(&bytes),
            other => Err(type_error(name, other, "bool")),
        }
    }

    /// The path of frame set `set`'s axis array.
    fn axis_path(&self, set: &str) -> Result<String> {
        for path in under(&self.members, set) {
            let Some(array) = self.members.get(path) else {
                continue;
            };
            if array_attributes(&array.meta().attributes, path)?.get("role").and_then(Value::as_str) == Some(Role::Axis.as_str()) {
                return Ok(path.clone());
            }
        }
        Err(Error::Invalid(format!("frame set `{set}` has no axis")))
    }

    /// The stored type and the bytes of one committed frame of a field; a frame past the committed count is `Invalid`.
    fn frame_bytes(&self, set: &str, name: &str, frame: u64) -> Result<(DataType, Vec<u8>)> {
        let committed = self.frames(set);
        if frame >= committed {
            return Err(Error::Invalid(format!("frame {frame} of {committed} committed")));
        }
        self.frames_bytes_of(set, name, frame..frame + 1)
    }

    /// The stored type and the bytes of committed frames `frames` of a field, read in one pass over its chunks.
    fn frames_bytes_of(&self, set: &str, name: &str, frames: Range<u64>) -> Result<(DataType, Vec<u8>)> {
        let committed = self.frames(set);
        if frames.end > committed {
            return Err(Error::Invalid(format!("frame {} of {committed} committed", frames.end.saturating_sub(1))));
        }
        let path = format!("{set}/{name}");
        let array = self.array(&path)?.ok_or_else(|| Error::Invalid(format!("frame set `{set}` has no field `{name}`")))?;
        let meta = array.meta();
        check_meta(meta, &path, Role::Field, meta.data_type)?;
        let attributes = array_attributes(&meta.attributes, &path)?;
        let components = attributes
            .get("components")
            .and_then(Value::as_u64)
            .and_then(|c| usize::try_from(c).ok())
            .ok_or_else(|| Error::Invalid(format!("`{path}` names no components")))?;
        let spatial = match attributes.get("on").and_then(Value::as_str) {
            Some(on) => vec![self.rows_of(on)?],
            None => grid_dims(attributes, &path)?,
        };
        let expected = tail_shape(&spatial, components);
        let tail = meta.shape.get(1..).unwrap_or(&[]);
        if first(meta, &path)? < committed || tail != expected.as_slice() {
            return Err(Error::Invalid(format!("`{path}` has shape {:?}, expected {expected:?} per frame", meta.shape)));
        }
        Ok((meta.data_type, self.read_rows(array, frames)?))
    }

    /// The rows of an entity list or a support.
    fn rows_of(&self, on: &str) -> Result<u64> {
        let array = self.array(on)?.ok_or_else(|| Error::Invalid(format!("no entity list `{on}`")))?;
        let role = array_attributes(&array.meta().attributes, on)?.get("role").and_then(Value::as_str);
        if !matches!(role, Some("labels") | Some("support")) {
            return Err(Error::Invalid(format!("`{on}` is not an entity list")));
        }
        one_d(array.meta(), on)
    }

    /// A field's bytes and stored type, when present: its shape is `on`'s rows × components.
    fn field_bytes(&self, name: &str, on: &str, components: usize) -> Result<Option<(DataType, Vec<u8>)>> {
        check_components(components)?;
        let Some(array) = self.array(name)? else {
            return Ok(None);
        };
        check_meta(array.meta(), name, Role::Field, array.meta().data_type)?;
        if on_attribute(array.meta(), name)? != on {
            return Err(Error::Invalid(format!("`{name}` is not over `{on}`")));
        }
        let rows = self.rows_of(on)?;
        let expected = shape_of(rows, components);
        if array.meta().shape != expected {
            return Err(Error::Invalid(format!("`{name}` has shape {:?}, expected {expected:?}", array.meta().shape)));
        }
        let bytes = self.read_rows(array, 0..rows)?;
        Ok(Some((array.meta().data_type, bytes)))
    }

    /// The rows of a table, from its columns (all must agree).
    fn table_rows(&self, table: &str) -> Result<u64> {
        let mut agreed: Option<u64> = None;
        for path in under(&self.members, &format!("tables/{table}")) {
            let Some(array) = self.members.get(path) else {
                continue;
            };
            let meta = array.meta();
            let role = array_attributes(&meta.attributes, path)?.get("role").and_then(Value::as_str);
            // A ragged or text member of a table holds one offset range per row: its offsets count the rows.
            let rows = match role {
                Some("column") => first(meta, path)?,
                Some("text" | "ragged") if path.ends_with("_offsets") => {
                    first(meta, path)?.checked_sub(1).ok_or_else(|| Error::Invalid(format!("the offsets of `{path}` are empty")))?
                }
                Some("text" | "ragged") => continue,
                _ => return Err(Error::Invalid(format!("`{path}` is not a column of table `{table}`"))),
            };
            match agreed {
                None => agreed = Some(rows),
                Some(n) if n != rows => return Err(Error::Invalid(format!("the columns of table `{table}` disagree on rows"))),
                Some(_) => {}
            }
        }
        agreed.ok_or_else(|| Error::Invalid(format!("table `{table}` has no columns")))
    }

    fn column_bytes(&self, table: &str, column: &str, components: usize, data_type: DataType) -> Result<Option<Vec<u8>>> {
        check_components(components)?;
        let name = format!("tables/{table}/{column}");
        let Some(array) = self.array(&name)? else {
            return Ok(None);
        };
        check_meta(array.meta(), &name, Role::Column, data_type)?;
        let rows = self.table_rows(table)?;
        let expected = shape_of(rows, components);
        if array.meta().shape != expected {
            return Err(Error::Invalid(format!("`{name}` has shape {:?}, expected {expected:?}", array.meta().shape)));
        }
        Ok(Some(self.read_rows(array, 0..rows)?))
    }

    /// The offsets and the values bytes of a ragged pair or text pair, checked; `None` when the pair is absent.
    fn pair(&self, name: &str, role: Role, components: usize, data_type: DataType) -> Result<Option<(Vec<u64>, Vec<u8>)>> {
        check_components(components)?;
        let offsets_path = format!("{name}_offsets");
        let values_path = format!("{name}_values");
        let (offsets, values) = match (self.array(&offsets_path)?, self.array(&values_path)?) {
            (None, None) => return Ok(None),
            (Some(offsets), Some(values)) => (offsets, values),
            _ => return Err(Error::Invalid(format!("`{name}` has offsets or values, but not both"))),
        };
        check_meta(offsets.meta(), &offsets_path, role, DataType::U64)?;
        check_meta(values.meta(), &values_path, role, data_type)?;
        let items = first(values.meta(), &values_path)?;
        let expected = shape_of(items, components);
        if values.meta().shape != expected {
            return Err(Error::Invalid(format!("`{values_path}` has shape {:?}, expected {expected:?}", values.meta().shape)));
        }
        let offsets_bytes = self.read(offsets, &offsets_path)?;
        let offsets = to_u64(&offsets_bytes)?;
        check_offsets(name, &offsets, items)?;
        Ok(Some((offsets, self.read_rows(values, 0..items)?)))
    }
}

/// The arrays under a step (relative paths), by walking its groups, each opened from the metadata read once while
/// walking. More than MAX_ARRAYS is `Error::Limit`.
fn member_arrays<'s, S: ReadStore + ?Sized>(store: &'s S, prefix: &Key) -> Result<BTreeMap<String, Array<'s, S>>> {
    let mut arrays = BTreeMap::new();
    let mut folders = vec![(prefix.clone(), String::new())];
    while let Some((folder, relative)) = folders.pop() {
        for name in store.list_dir(Some(&folder))? {
            if name == "zarr.json" {
                continue;
            }
            let child = folder.join(&name)?;
            let path = if relative.is_empty() { name } else { format!("{relative}/{name}") };
            let Some(document) = store.get(&child.join("zarr.json")?, MAX_META_BYTES)? else {
                continue;
            };
            let node: Value = serde_json::from_slice(&document).map_err(|e| Error::Invalid(format!("`{path}` metadata: {e}")))?;
            match node.get("node_type").and_then(Value::as_str) {
                Some("array") => {
                    arrays.insert(path, Array::from_meta(store, child, ArrayMeta::from_bytes(&document)?));
                    if arrays.len() > MAX_ARRAYS {
                        return Err(Error::Limit(format!("a step holds more than {MAX_ARRAYS} arrays")));
                    }
                }
                Some("group") => folders.push((child, path)),
                _ => return Err(Error::Invalid(format!("`{path}` is neither an array nor a group"))),
            }
        }
    }
    Ok(arrays)
}

/// The `grid` attribute of a lattice field: `[nz, ny, nx]`, each at least 1.
fn grid_dims(attributes: &Map<String, Value>, name: &str) -> Result<Vec<u64>> {
    let values = attributes
        .get("grid")
        .and_then(Value::as_array)
        .filter(|dims| dims.len() == 3)
        .ok_or_else(|| Error::Invalid(format!("`{name}` names no lattice")))?;
    values
        .iter()
        .map(|v| v.as_u64().filter(|&n| n >= 1).ok_or_else(|| Error::Invalid(format!("the lattice of `{name}` has an empty axis"))))
        .collect()
}

/// The attributes document of an array: its role, then the given members.
fn attributes(role: Role, members: Vec<(&str, Value)>) -> Value {
    let mut all = vec![("role", json!(role.as_str()))];
    all.extend(members);
    fieldcraft_attributes(all)
}

fn array_meta(
    rows: u64,
    components: usize,
    cap: u64,
    data_type: DataType,
    pipeline: Pipeline,
    dimension_names: Vec<String>,
    attributes: Value,
) -> ArrayMeta {
    let first = rows.min(cap).max(1);
    let chunk_shape = if components == 1 { vec![first] } else { vec![first, components as u64] };
    ArrayMeta { shape: shape_of(rows, components), chunk_shape, data_type, pipeline, dimension_names, attributes }
}

fn shape_of(rows: u64, components: usize) -> Vec<u64> {
    if components == 1 { vec![rows] } else { vec![rows, components as u64] }
}

fn lossless() -> Pipeline {
    pipeline(Encoding::LOSSLESS)
}

pub(crate) fn pipeline(enc: Encoding) -> Pipeline {
    Pipeline { keepbits: enc.keepbits, shuffle: enc.shuffle, compressor: enc.compressor }
}

pub(crate) fn check_encoding(name: &str, enc: Encoding) -> Result<()> {
    let first = name.split('/').next().unwrap_or(name);
    if matches!(first, "state" | "checkpoints") && enc.is_lossy() {
        return Err(Error::Invalid(format!("`{name}` is restart state: it is stored lossless")));
    }
    Ok(())
}

pub(crate) fn check_components(components: usize) -> Result<()> {
    if (1..=MAX_COMPONENTS).contains(&components) {
        Ok(())
    } else {
        Err(Error::Invalid(format!("{components} components: a field has 1 to {MAX_COMPONENTS}")))
    }
}

/// `tables/<table>` (the key of its row count) when `name` is `tables/<table>/<column>`; `None` for a name outside
/// `tables/`; `Invalid` for another path under it.
fn table_of(name: &str) -> Result<Option<String>> {
    let Some(rest) = name.strip_prefix("tables/") else { return Ok(None) };
    match rest.split('/').collect::<Vec<&str>>().as_slice() {
        [table, column] => {
            segment(table)?;
            segment(column)?;
            Ok(Some(format!("tables/{table}")))
        }
        _ => Err(Error::Invalid(format!("a table member is `tables/<table>/<column>`, not `{name}`"))),
    }
}

/// A name of one key segment: no `/`, a valid key.
pub(crate) fn segment(name: &str) -> Result<()> {
    if name.contains('/') {
        return Err(Error::Invalid(format!("`{name}` is one name, not a path")));
    }
    Key::new(name)?;
    Ok(())
}

fn ascending<T: PartialOrd>(values: &[T]) -> bool {
    values.windows(2).all(|w| matches!(w, [a, b] if a < b))
}

/// Offsets start at 0, ascend, and end at `items`.
fn check_offsets(name: &str, offsets: &[u64], items: u64) -> Result<()> {
    if offsets.first() != Some(&0) {
        return Err(Error::Invalid(format!("the offsets of `{name}` do not start at 0")));
    }
    if !offsets.windows(2).all(|w| matches!(w, [a, b] if a <= b)) {
        return Err(Error::Invalid(format!("the offsets of `{name}` do not ascend")));
    }
    if offsets.last() != Some(&items) {
        return Err(Error::Invalid(format!("the offsets of `{name}` do not end at its {items} items")));
    }
    Ok(())
}

pub(crate) fn check_meta(meta: &ArrayMeta, name: &str, role: Role, data_type: DataType) -> Result<()> {
    let attrs = array_attributes(&meta.attributes, name)?;
    if attrs.get("role").and_then(Value::as_str) != Some(role.as_str()) {
        return Err(Error::Invalid(format!("`{name}` is not a {} array", role.as_str())));
    }
    if meta.data_type != data_type {
        return Err(Error::Invalid(format!("`{name}` is {}, not {}", meta.data_type.name(), data_type.name())));
    }
    Ok(())
}

fn on_attribute<'a>(meta: &'a ArrayMeta, name: &str) -> Result<&'a str> {
    array_attributes(&meta.attributes, name)?
        .get("on")
        .and_then(Value::as_str)
        .ok_or_else(|| Error::Invalid(format!("`{name}` names no entity list")))
}

fn one_d(meta: &ArrayMeta, name: &str) -> Result<u64> {
    match meta.shape.as_slice() {
        [n] => Ok(*n),
        _ => Err(Error::Invalid(format!("`{name}` is not one-dimensional"))),
    }
}

pub(crate) fn first(meta: &ArrayMeta, name: &str) -> Result<u64> {
    meta.shape.first().copied().ok_or_else(|| Error::Invalid(format!("`{name}` has no axes")))
}

fn type_error(name: &str, found: DataType, wanted: &str) -> Error {
    Error::Invalid(format!("`{name}` is {}, not {wanted}", found.name()))
}
