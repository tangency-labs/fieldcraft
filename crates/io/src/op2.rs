//! Nodal displacements from a Nastran OUTPUT2 (`.op2`) file, on the model's own mesh.
//!
//! **What is read.** Real translations in SORT1 order from the displacement tables `OUGV1`,
//! `BOUGV1` and `OUG1`, of static, transient and nonlinear static analyses, in 32-bit and 64-bit
//! words of either byte order. Everything else in the file is stepped over and listed: another
//! table by name, another kind of record in a displacement table with the reason.
//!
//! **What the file does not say.** It states neither a unit nor, for `OUGV1` and `OUG1`, the axes
//! its components are along (each grid point's displacement coordinate system, or the basic system
//! when the run asked for that). The caller says both; [`Basis`] has no default. `BOUGV1` holds
//! components in the basic system by definition.
//!
//! **Matching.** A record belongs to the node whose label is its grid point identifier, read as an
//! integer throughout. The order of the records is irrelevant. A frame that leaves a node of the
//! mesh without a displacement, or gives one twice, is refused.
//!
//! **Layout.** The file is a sequence of Fortran unformatted blocks: a byte count (always four
//! bytes), the data, the same count again. A one-word block is a *key*. A positive key announces a
//! block of that many words; a negative key `-n` ends the table's record `n`, and the keys 1 and
//! the next record's type follow it; a zero key where a record would start ends the table, and one
//! where a table would start ends the file. A displacement table holds, after its name, trailer
//! and header, pairs of an identification record of 146 words and a data record of eight words per
//! point: ten times the identifier plus a device code, the point's type, three translations and
//! three rotations.
//!
//! References: *NX Nastran DMAP Programmer's Guide* (Siemens), the data block OUG and the module
//! OUTPUT2; *NX Nastran Quick Reference Guide*, parameters POST and OUGCORD. The word positions
//! were checked against pyNastran's documentation of the format (BSD-3-Clause); no code of it is
//! used.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::Model;
use fieldcraft_model::units::Unit;

use crate::external::{Cell, Field, Frame, Grid, MAX_BYTES, MAX_FRAMES, Series};
use crate::{Error, Result, invalid};

#[cfg(test)]
mod tests;

/// The point field a frame's translations are stored in.
pub const DISPLACEMENT: &str = "displacement";
/// The point field holding each point's node label.
pub const NODE_LABEL: &str = "node_label";

/// Displacement tables that are read.
const TABLES: [&str; 3] = ["BOUGV1", "OUG1", "OUGV1"];
/// The displacement table whose components are in the basic system by definition.
const BASIC_TABLE: &str = "BOUGV1";
const IDENT_WORDS: usize = 146;
const ENTRY_WORDS: usize = 8;
/// The point type of a grid point (a scalar, extra or modal point has no place on the mesh).
const GRID_POINT: i64 = 1;
/// Tables and distinct skipped records kept for the report.
const MAX_LISTED: usize = 1000;

/// What the frames of a subcase are counted by.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Approach {
    Static,
    Transient,
    NonlinearStatic,
}

impl Approach {
    pub fn id(self) -> &'static str {
        match self {
            Approach::Static => "static",
            Approach::Transient => "transient",
            Approach::NonlinearStatic => "nonlinear_static",
        }
    }
}

/// The displacements of one identification and data record pair.
#[derive(Clone, Debug, PartialEq)]
pub struct Block {
    pub table: String,
    pub subcase: i64,
    pub approach: Approach,
    /// The time of a transient frame, the load step of a nonlinear static one, 0 for a static one.
    pub at: f64,
    /// Identifier and translations of each grid point, in file order and the file's axes and unit.
    pub points: Vec<(u32, [f64; 3])>,
}

/// Records of a displacement table that are not read, and why.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Skipped {
    pub table: String,
    pub subcase: i64,
    pub reason: String,
}

/// What a file holds.
#[derive(Clone, Debug, PartialEq)]
pub struct File {
    pub little_endian: bool,
    /// Bytes per word: 4 (single precision) or 8 (double precision).
    pub word: usize,
    pub blocks: Vec<Block>,
    /// How often each kind of record was stepped over.
    pub skipped: BTreeMap<Skipped, usize>,
    /// Names of the other tables, sorted.
    pub other_tables: BTreeSet<String>,
    /// Entries beyond the listed ones (of `skipped` and `other_tables`), which are counted, not kept.
    pub omitted: usize,
}

/// The axes the file's components are along.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Basis {
    /// The basic (global Cartesian) system.
    Basic,
    /// One rectangular system for every point: its unit axes in basic components.
    Axes([[f64; 3]; 3]),
}

/// A walk through the file's blocks.
struct Walk<'a> {
    bytes: &'a [u8],
    at: usize,
    little: bool,
    word: usize,
}

fn truncated<T>() -> Result<T> {
    invalid("the OP2 file is truncated")
}

impl<'a> Walk<'a> {
    /// The first block is a key, so its byte count gives the byte order and the word size.
    fn new(bytes: &'a [u8]) -> Result<Self> {
        let first: [u8; 4] = match bytes.get(..4).and_then(|b| b.try_into().ok()) {
            Some(b) => b,
            None => return invalid("not an OP2 file: it is empty or shorter than one block"),
        };
        for (little, count) in [(true, u32::from_le_bytes(first)), (false, u32::from_be_bytes(first))] {
            if matches!(count, 4 | 8) {
                return Ok(Walk { bytes, at: 0, little, word: count as usize });
            }
        }
        invalid("not an OP2 file: it does not start with a one-word block")
    }

    fn count(&mut self) -> Result<usize> {
        let end = self.at.saturating_add(4);
        let Some(raw) = self.bytes.get(self.at..end).and_then(|b| <[u8; 4]>::try_from(b).ok()) else { return truncated() };
        self.at = end;
        Ok(if self.little { u32::from_le_bytes(raw) } else { u32::from_be_bytes(raw) } as usize)
    }

    fn block(&mut self) -> Result<&'a [u8]> {
        let start = self.at;
        let len = self.count()?;
        let end = self.at.saturating_add(len);
        let Some(data) = self.bytes.get(self.at..end) else {
            return invalid(format!("the OP2 block at byte {start} declares {len} bytes, more than the file has left"));
        };
        self.at = end;
        if self.count()? != len {
            return invalid(format!("the OP2 block at byte {start} does not end with its own length"));
        }
        Ok(data)
    }

    fn key(&mut self) -> Result<i64> {
        let start = self.at;
        let data = self.block()?;
        if data.len() != self.word {
            return invalid(format!("the OP2 file has {} bytes at byte {start} where a key belongs", data.len()));
        }
        Ok(self.int(data, 0))
    }

    /// Word `i` of a block as an integer; 0 past its end (callers check the length first).
    fn int(&self, data: &[u8], i: usize) -> i64 {
        let at = i.saturating_mul(self.word);
        let raw = data.get(at..at.saturating_add(self.word)).unwrap_or(&[]);
        if let Ok(b) = <[u8; 4]>::try_from(raw) {
            i64::from(if self.little { i32::from_le_bytes(b) } else { i32::from_be_bytes(b) })
        } else if let Ok(b) = <[u8; 8]>::try_from(raw) {
            if self.little { i64::from_le_bytes(b) } else { i64::from_be_bytes(b) }
        } else {
            0
        }
    }

    /// Word `i` of a block as a real number; NaN past its end.
    fn real(&self, data: &[u8], i: usize) -> f64 {
        let at = i.saturating_mul(self.word);
        let raw = data.get(at..at.saturating_add(self.word)).unwrap_or(&[]);
        if let Ok(b) = <[u8; 4]>::try_from(raw) {
            f64::from(if self.little { f32::from_le_bytes(b) } else { f32::from_be_bytes(b) })
        } else if let Ok(b) = <[u8; 8]>::try_from(raw) {
            if self.little { f64::from_le_bytes(b) } else { f64::from_be_bytes(b) }
        } else {
            f64::NAN
        }
    }

    /// A table's name: two words of four characters (a 64-bit word pads its four with blanks).
    fn name(&self, data: &[u8]) -> Result<String> {
        if data.len() != self.word.saturating_mul(2) {
            return invalid("an OP2 table name is not two words long");
        }
        let text: Vec<u8> = data.chunks(self.word).flat_map(|w| w.iter().take(4)).copied().collect();
        let name = String::from_utf8_lossy(&text).trim_end_matches([' ', '\0']).to_string();
        if name.is_empty() || !name.chars().all(|c| c.is_ascii_graphic()) {
            return invalid("an OP2 table has no readable name");
        }
        Ok(name)
    }

    /// Step to the negative key that ends the record.
    fn skip_record(&mut self) -> Result<()> {
        loop {
            match self.key()? {
                0 => return invalid("an OP2 record has no end key"),
                1.. => self.block()?,
                _ => return Ok(()),
            };
        }
    }

    /// The words of record `n`, whose first key is `first`, up to its end key `-n`.
    fn record(&mut self, first: i64, n: i64) -> Result<Vec<u8>> {
        let (mut key, mut out) = (first, Vec::new());
        while key > 0 {
            let data = self.block()?;
            if usize::try_from(key).ok().and_then(|k| k.checked_mul(self.word)) != Some(data.len()) {
                return invalid(format!("an OP2 record announces {key} words and holds {} bytes", data.len()));
            }
            out.extend_from_slice(data);
            key = self.key()?;
        }
        if n.checked_neg() != Some(key) {
            return invalid(format!("an OP2 record ends with the key {key} instead of -{n}"));
        }
        Ok(out)
    }

    /// The first key of the next record of a table, and whether it is a table record; `None` at
    /// the end of the table.
    fn next_record(&mut self) -> Result<Option<(i64, bool)>> {
        if self.key()? != 1 {
            return invalid("an OP2 table's record does not start with the key 1");
        }
        let plain = self.key()? == 0;
        let first = self.key()?;
        Ok((first != 0).then_some((first, plain)))
    }

    /// The file's label: the date, the tape code, the program's label.
    fn label(&mut self) -> Result<()> {
        self.block()?;
        self.skip_record()?;
        if self.key()? != 0 {
            return invalid("the OP2 file's label is not closed");
        }
        Ok(())
    }
}

/// What an identification record says.
struct Ident {
    subcase: i64,
    /// The approach and the frame's value, or why the data record is not read.
    kind: std::result::Result<(Approach, f64), String>,
}

fn ident(w: &Walk<'_>, data: &[u8]) -> Result<Ident> {
    if data.len() != IDENT_WORDS.saturating_mul(w.word) {
        return invalid(format!("an OP2 displacement table's identification record is not {IDENT_WORDS} words long"));
    }
    // Words are numbered from one in the guide.
    let word = |n: usize| w.int(data, n - 1);
    let (approach, table, sort) = (word(1) / 10, word(2) % 1000, word(2) / 1000);
    let kind = if word(23) != 0 {
        Err("temperatures or scaled response spectra".to_string())
    } else if table != 1 {
        Err(match table {
            7 => "eigenvectors".to_string(),
            10 => "velocities".to_string(),
            11 => "accelerations".to_string(),
            _ => format!("table code {table}"),
        })
    } else if sort != 0 || word(8) != 0 || word(9) != 1 || word(10) != ENTRY_WORDS as i64 {
        Err("complex, random or SORT2 displacements".to_string())
    } else {
        match approach {
            1 => Ok((Approach::Static, 0.0)),
            6 => Ok((Approach::Transient, w.real(data, 4))),
            10 => Ok((Approach::NonlinearStatic, w.real(data, 4))),
            other => Err(format!("displacements of approach code {other}")),
        }
    };
    if let Ok((_, at)) = &kind
        && !at.is_finite()
    {
        return invalid("an OP2 displacement frame has a time or load step that is not finite");
    }
    Ok(Ident { subcase: word(4), kind })
}

/// The grid points of a data record, and how many points of other types it holds.
fn points(w: &Walk<'_>, data: &[u8]) -> Result<(Vec<(u32, [f64; 3])>, usize)> {
    let entry = ENTRY_WORDS.saturating_mul(w.word);
    if data.is_empty() || !data.len().is_multiple_of(entry) {
        return invalid(format!("an OP2 displacement record does not hold whole entries of {ENTRY_WORDS} words"));
    }
    let (mut out, mut others) = (Vec::with_capacity(data.len() / entry), 0usize);
    for e in data.chunks_exact(entry) {
        if w.int(e, 1) != GRID_POINT {
            others += 1;
            continue;
        }
        let key = w.int(e, 0);
        let Some(id) = u32::try_from(key.div_euclid(10)).ok().filter(|id| *id > 0) else {
            return invalid(format!("the OP2 grid point key {key} gives no node label (1 to {})", u32::MAX));
        };
        let u = [w.real(e, 2), w.real(e, 3), w.real(e, 4)];
        if !u.iter().all(|v| v.is_finite()) {
            return invalid(format!("the OP2 displacement of grid point {id} is not finite"));
        }
        out.push((id, u));
    }
    Ok((out, others))
}

/// Read a file's displacement tables.
pub fn read(bytes: &[u8]) -> Result<File> {
    let mut w = Walk::new(bytes)?;
    let mut file =
        File { little_endian: w.little, word: w.word, blocks: Vec::new(), skipped: BTreeMap::new(), other_tables: BTreeSet::new(), omitted: 0 };
    let mut ended = false;
    // Every turn consumes at least one block, so the file's length bounds the loop.
    while w.at < bytes.len() {
        match w.key()? {
            0 => ended = true,
            3 => {
                ended = false;
                w.label()?;
            }
            2 => {
                ended = false;
                table(&mut w, &mut file)?;
            }
            key => return invalid(format!("the OP2 file has the key {key} where a table or its end belongs")),
        }
    }
    if ended { Ok(file) } else { invalid("the OP2 file is truncated: it does not end with an end-of-file key") }
}

fn table(w: &mut Walk<'_>, file: &mut File) -> Result<()> {
    let data = w.block()?;
    let name = w.name(data)?;
    // The name's record, then the trailer's: neither starts with the keys of the later records.
    w.skip_record()?;
    w.skip_record()?;
    if !TABLES.contains(&name.as_str()) {
        while let Some((first, _)) = w.next_record()? {
            if first > 0 {
                w.block()?;
                w.skip_record()?;
            }
        }
        if file.other_tables.len() < MAX_LISTED || file.other_tables.contains(&name) {
            file.other_tables.insert(name);
        } else {
            file.omitted += 1;
        }
        return Ok(());
    }
    let mut n = 3i64;
    let mut next = |w: &mut Walk<'_>| -> Result<Option<Vec<u8>>> {
        let Some((first, plain)) = w.next_record()? else { return Ok(None) };
        if !plain {
            return invalid(format!("the OP2 table {name} holds a matrix record"));
        }
        let data = w.record(first, n)?;
        n += 1;
        Ok(Some(data))
    };
    if next(w)?.is_none() {
        return Ok(());
    }
    let mut skip = |subcase: i64, reason: String| {
        let key = Skipped { table: name.clone(), subcase, reason };
        if file.skipped.len() < MAX_LISTED || file.skipped.contains_key(&key) {
            *file.skipped.entry(key).or_default() += 1;
        } else {
            file.omitted += 1;
        }
    };
    while let Some(head) = next(w)? {
        let head = ident(w, &head)?;
        let Some(data) = next(w)? else {
            return invalid(format!("the OP2 table {name} ends after an identification record, without its data"));
        };
        match head.kind {
            Err(reason) => skip(head.subcase, reason),
            Ok((approach, at)) => {
                let (points, others) = points(w, &data)?;
                if others > 0 {
                    skip(head.subcase, "scalar, extra or modal points".to_string());
                }
                file.blocks.push(Block { table: name.clone(), subcase: head.subcase, approach, at, points });
            }
        }
    }
    Ok(())
}

/// A subcase of a displacement table, chosen for import.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Choice {
    pub table: String,
    pub subcase: i64,
    pub approach: Approach,
}

/// Why a file's content does not settle which displacements are meant.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Ambiguous {
    /// No block is left (the message says what the file has).
    None(String),
    /// Several tables hold displacements.
    Table(String),
    /// Several subcases do.
    Subcase(String),
}

fn listed<T: ToString>(values: impl IntoIterator<Item = T>) -> String {
    let mut all: Vec<String> = values.into_iter().map(|v| v.to_string()).collect();
    let more = all.len().saturating_sub(20);
    all.truncate(20);
    let text = all.join(", ");
    if more > 0 { format!("{text} and {more} more") } else { text }
}

impl File {
    /// The table and subcase meant by the parameters given, when only one fits.
    pub fn choose(&self, table: Option<&str>, subcase: Option<i64>) -> std::result::Result<Choice, Ambiguous> {
        let fits: Vec<&Block> = self.blocks.iter().filter(|b| table.is_none_or(|t| t == b.table) && subcase.is_none_or(|s| s == b.subcase)).collect();
        let Some(first) = fits.first() else {
            let have: BTreeSet<String> = self.blocks.iter().map(|b| format!("{} subcase {}", b.table, b.subcase)).collect();
            return Err(Ambiguous::None(if have.is_empty() {
                "the file has no real nodal displacements in a table that is read (OUGV1, BOUGV1, OUG1)".into()
            } else {
                format!("the file has no such displacements; it has {}", listed(have))
            }));
        };
        let subcases: BTreeSet<i64> = fits.iter().map(|b| b.subcase).collect();
        if subcases.len() > 1 {
            return Err(Ambiguous::Subcase(format!("the file has several subcases, choose one of {}", listed(subcases))));
        }
        let tables: BTreeSet<&str> = fits.iter().map(|b| b.table.as_str()).collect();
        if tables.len() > 1 {
            return Err(Ambiguous::Table(format!("several tables hold this subcase's displacements, choose one of {}", listed(tables))));
        }
        Ok(Choice { table: first.table.clone(), subcase: first.subcase, approach: first.approach })
    }
}

impl Choice {
    /// Whether the table itself says that its components are in the basic system.
    pub fn is_basic(&self) -> bool {
        self.table == BASIC_TABLE
    }
}

/// The chosen displacements as frames on the model's mesh, with the grid points of the file that
/// the mesh has no node for. The components are turned into the basic system and stay in the
/// file's `unit`.
pub fn series(file: &File, choice: &Choice, model: &Model, basis: Basis, unit: &Unit) -> Result<(Series, Vec<u32>)> {
    let blocks: Vec<&Block> = file.blocks.iter().filter(|b| b.table == choice.table && b.subcase == choice.subcase).collect();
    if blocks.iter().any(|b| b.approach != choice.approach) {
        return invalid(format!("subcase {} of {} mixes analysis types", choice.subcase, choice.table));
    }
    if blocks.len() > MAX_FRAMES {
        return Err(Error::Limit(format!("the subcase has {} frames, more than {MAX_FRAMES}", blocks.len())));
    }
    if blocks.iter().zip(blocks.iter().skip(1)).any(|(a, b)| a.at >= b.at) {
        return invalid(format!(
            "subcase {} of {} has several results for one time or load step, or they do not increase",
            choice.subcase, choice.table
        ));
    }
    let labels: Vec<u32> = model.nodes().keys().copied().collect();
    let mut cells = Vec::with_capacity(model.elements().len());
    for e in model.elements().values() {
        let points: Option<Vec<u32>> = e.nodes.iter().map(|l| labels.binary_search(l).ok().and_then(|i| u32::try_from(i).ok())).collect();
        let Some(points) = points else { return invalid("an element of the mesh uses a missing node") };
        cells.push(Cell { vtk_type: crate::vtk::cell_type(e.kind), points });
    }
    let grid = Grid { points: model.nodes().values().map(|n| n.xyz).collect(), cells };
    let label_values: Vec<f64> = labels.iter().map(|l| f64::from(*l)).collect();

    let (mut frames, mut unmatched, mut used) = (Vec::new(), BTreeSet::new(), 0usize);
    for b in blocks {
        let mut values: Vec<Option<[f64; 3]>> = vec![None; labels.len()];
        for (id, u) in &b.points {
            let Ok(i) = labels.binary_search(id) else {
                unmatched.insert(*id);
                continue;
            };
            if let Some(slot) = values.get_mut(i)
                && slot.replace(global(*u, basis)).is_some()
            {
                return invalid(format!("grid point {id} has two displacements in the frame at {}", b.at));
            }
        }
        let missing: Vec<u32> = labels.iter().zip(&values).filter(|(_, v)| v.is_none()).map(|(l, _)| *l).collect();
        if !missing.is_empty() {
            return invalid(format!(
                "the frame at {} has no displacement for {} of the mesh's {} nodes: {}",
                b.at,
                missing.len(),
                labels.len(),
                listed(missing)
            ));
        }
        let frame = Frame {
            time: b.at,
            displacement_unit: Some(unit.clone()),
            grid: grid.clone(),
            point_data: BTreeMap::from([
                (DISPLACEMENT.to_string(), Field { components: 3, values: values.into_iter().flatten().flatten().collect() }),
                (NODE_LABEL.to_string(), Field { components: 1, values: label_values.clone() }),
            ]),
            cell_data: BTreeMap::new(),
        };
        // Refused before the next frame is built, so a long history cannot fill the memory.
        used = used.saturating_add(frame.storage_bytes());
        if used > MAX_BYTES {
            return Err(Error::Limit(format!("the imported frames exceed {} MiB", MAX_BYTES >> 20)));
        }
        frames.push(frame);
    }
    let series = Series { frames };
    series.check()?;
    Ok((series, unmatched.into_iter().collect()))
}

/// Components along `basis` as components in the basic system.
fn global(u: [f64; 3], basis: Basis) -> [f64; 3] {
    match basis {
        Basis::Basic => u,
        Basis::Axes([a, b, c]) => std::array::from_fn(|k| match (a.get(k), b.get(k), c.get(k)) {
            (Some(a), Some(b), Some(c)) => u[0] * a + u[1] * b + u[2] * c,
            _ => 0.0,
        }),
    }
}
