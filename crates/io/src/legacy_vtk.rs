//! Result grids in the serial ASCII "simple legacy" VTK format (`.vtk`), from Kitware's
//! [VTK legacy file format](https://docs.vtk.org/en/latest/vtk_file_formats/vtk_legacy_file_format.html).
//!
//! **What is read.** One `UNSTRUCTURED_GRID` of a version 1 to 3 file: `POINTS`, `CELLS` with the
//! list of point counts and indices, `CELL_TYPES`, and the attributes `SCALARS`, `VECTORS`,
//! `NORMALS`, `TENSORS` and `FIELD` arrays under `POINT_DATA` and `CELL_DATA`, each kept where the
//! file has it. Colours, texture coordinates, lookup tables and the data set's own field data are
//! stepped over and listed. Binary files, other data sets and the split offsets and connectivity
//! of later versions are refused by name.
//!
//! A point's index is its identity, as in the XML formats ([`crate::vtu`]). The file has no unit,
//! and its field data has no agreed meaning, so neither a unit nor a time is taken from it.

use std::collections::BTreeMap;

use fieldcraft_model::units::{Quantity, Unit};

use crate::external::{
    CELL_BYTES, Cell, FIELD_BYTES, FRAME_BYTES, Field, Frame, Grid, MAX_CELLS, MAX_COMPONENTS, MAX_FIELDS, MAX_FRAME_BYTES, MAX_POINTS, cell_arity,
    charge_storage, valid_name,
};
use crate::{Error, Result};

/// The largest whole number up to which every one has its own `f64`.
const EXACT: i128 = 1 << 53;
/// Arrays stepped over that are listed by name.
const MAX_OMITTED: usize = 256;

fn bad(message: impl std::fmt::Display) -> Error {
    Error::Invalid(format!("legacy VTK: {message}"))
}

/// The file's text, taken word by word.
struct Words<'a> {
    rest: &'a str,
}

impl<'a> Words<'a> {
    fn line(&mut self) -> &'a str {
        let (line, rest) = self.rest.split_once('\n').unwrap_or((self.rest, ""));
        self.rest = rest;
        line.trim()
    }

    fn maybe(&mut self) -> Option<&'a str> {
        let text = self.rest.trim_start();
        let (word, rest) = text.split_at(text.find(char::is_whitespace).unwrap_or(text.len()));
        self.rest = rest;
        (!word.is_empty()).then_some(word)
    }

    fn word(&mut self, what: &str) -> Result<&'a str> {
        self.maybe().ok_or_else(|| bad(format!("the file ends where {what} belongs")))
    }

    /// The next word when it is on the current line.
    fn on_line(&mut self) -> Option<&'a str> {
        let line = self.rest.split('\n').next().unwrap_or("");
        if line.trim().is_empty() { None } else { self.maybe() }
    }

    /// The next word when it is `keyword`.
    fn take(&mut self, keyword: &str) -> bool {
        let before = self.rest;
        let found = self.maybe().is_some_and(|w| w.eq_ignore_ascii_case(keyword));
        if !found {
            self.rest = before;
        }
        found
    }

    fn count(&mut self, what: &str) -> Result<usize> {
        let word = self.word(what)?;
        word.parse().map_err(|_| bad(format!("`{word}` is not {what}")))
    }

    /// A value of a data type: a whole number within the type's `range` (and `EXACT`), or a finite float.
    fn number(&mut self, range: Option<(i128, i128)>) -> Result<f64> {
        let word = self.word("a value")?;
        let value = if let Some((lo, hi)) = range {
            let (lo, hi) = (lo.max(-EXACT), hi.min(EXACT));
            word.parse::<i128>().ok().filter(|v| (lo..=hi).contains(v)).map(|v| v as f64)
        } else {
            word.parse::<f64>().ok().filter(|v| v.is_finite())
        };
        value.ok_or_else(|| bad(format!("`{word}` is not a value of its array's type that can be kept exactly")))
    }

    /// Step over `n` words.
    fn skip(&mut self, n: usize) -> Result<()> {
        // Each word takes two bytes with its space, so a count beyond the file ends at once.
        if n.saturating_mul(2) > self.rest.len().saturating_add(1) {
            return Err(bad(format!("the file ends before an array of {n} values")));
        }
        (0..n).try_for_each(|_| self.word("a value").map(|_| ()))
    }
}

/// The range of a data type's whole numbers, `None` for a float type. The sizes are those of the
/// usual 64-bit platform (`long` and `vtkidtype` are 64 bits).
fn whole(data_type: &str) -> Result<Option<(i128, i128)>> {
    let (lo, hi): (i128, i128) = match data_type.to_ascii_lowercase().as_str() {
        "float" | "double" => return Ok(None),
        "bit" => (0, 1),
        "unsigned_char" => (0, i128::from(u8::MAX)),
        "char" => (i128::from(i8::MIN), i128::from(i8::MAX)),
        "unsigned_short" => (0, i128::from(u16::MAX)),
        "short" => (i128::from(i16::MIN), i128::from(i16::MAX)),
        "unsigned_int" => (0, i128::from(u32::MAX)),
        "int" => (i128::from(i32::MIN), i128::from(i32::MAX)),
        "unsigned_long" => (0, i128::from(u64::MAX)),
        "long" | "vtkidtype" => (i128::from(i64::MIN), i128::from(i64::MAX)),
        _ => return Err(bad(format!("unknown data type `{data_type}`"))),
    };
    Ok(Some((lo, hi)))
}

/// A frame and the names of what the file has beside it.
#[derive(Clone, Debug, PartialEq)]
pub struct Read {
    pub frame: Frame,
    pub omitted: Vec<String>,
}

/// Read one file as the frame at `time`, its coordinates in `unit` (metres when `None`).
pub fn read(bytes: &[u8], time: f64, unit: Option<&Unit>) -> Result<Read> {
    if bytes.len() > MAX_FRAME_BYTES {
        return Err(Error::Limit("legacy VTK file too large".into()));
    }
    let mut w = Words { rest: text(bytes)? };
    if w.line() != "ASCII" {
        return Err(bad("the third line must be ASCII"));
    }
    if !w.take("DATASET") {
        return Err(bad("expected DATASET after the header"));
    }
    let kind = w.word("a data set type")?;
    if !kind.eq_ignore_ascii_case("UNSTRUCTURED_GRID") {
        return Err(bad(format!("the data set {kind} is not supported; write an UNSTRUCTURED_GRID")));
    }
    let mut budget = MAX_FRAME_BYTES;
    charge_storage(&mut budget, FRAME_BYTES)?;
    if let Some(unit) = unit {
        charge_storage(&mut budget, unit.symbol().len())?;
    }
    let mut omitted = Vec::new();
    if w.take("FIELD") {
        data_set_fields(&mut w, &mut omitted)?;
    }
    let grid = geometry(&mut w, unit, &mut budget)?;

    let (mut point_data, mut cell_data) = (BTreeMap::new(), BTreeMap::new());
    // The attributes that follow are the points' (true) or the cells'.
    let mut of_points = None;
    // Every turn takes a word, so the file's length bounds the loop.
    while let Some(keyword) = w.maybe() {
        let keyword = keyword.to_ascii_uppercase();
        let starts = matches!(keyword.as_str(), "POINT_DATA" | "CELL_DATA");
        if starts {
            of_points = Some(keyword == "POINT_DATA");
        }
        let (fields, place, tuples) = match of_points {
            Some(true) => (&mut point_data, "point", grid.points.len()),
            Some(false) => (&mut cell_data, "cell", grid.cells.len()),
            None => {
                let keyword = keyword.chars().take(40).collect::<String>();
                return Err(bad(format!("unexpected `{keyword}` before POINT_DATA or CELL_DATA")));
            }
        };
        if starts {
            let n = w.count("a number of tuples")?;
            if n != tuples {
                return Err(bad(format!("{keyword} has {n} tuples for {tuples} {place}s")));
            }
        } else {
            attribute(&mut w, &keyword, fields, place, tuples, &mut budget, &mut omitted)?;
        }
    }
    let frame = Frame { time, displacement_unit: unit.cloned(), grid, point_data, cell_data };
    frame.check()?;
    Ok(Read { frame, omitted })
}

/// The text after the version and title lines. The title may be in any encoding.
fn text(bytes: &[u8]) -> Result<&str> {
    let mut lines = bytes.splitn(3, |b| *b == b'\n');
    let first = lines.next().and_then(|l| std::str::from_utf8(l).ok()).unwrap_or("").trim();
    let Some(version) = first.strip_prefix("# vtk DataFile Version ") else {
        return Err(bad("the file does not start with `# vtk DataFile Version`"));
    };
    let major = version.trim().split('.').next().and_then(|v| v.parse::<u32>().ok());
    if major.is_none_or(|v| !(1..=3).contains(&v)) {
        return Err(bad(format!("version {} is not supported; write version 3.0", version.trim())));
    }
    let (_, Some(body)) = (lines.next(), lines.next()) else { return Err(bad("the file ends in its header")) };
    // Said before the binary data fails to read as text.
    if body.trim_ascii_start().get(..6).is_some_and(|w| w.eq_ignore_ascii_case(b"BINARY")) {
        return Err(bad("binary files are not supported; write the file as ASCII"));
    }
    std::str::from_utf8(body).map_err(|_| bad("the file is not text"))
}

fn limited(n: usize, most: usize, what: &str) -> Result<usize> {
    if n > most { Err(Error::Limit(format!("legacy VTK: more than {most} {what}"))) } else { Ok(n) }
}

fn geometry(w: &mut Words<'_>, unit: Option<&Unit>, budget: &mut usize) -> Result<Grid> {
    if !w.take("POINTS") {
        return Err(bad("expected POINTS after the data set type"));
    }
    let np = limited(w.count("a number of points")?, MAX_POINTS, "points")?;
    let coordinates = whole(w.word("the points' data type")?)?;
    charge_storage(budget, np.saturating_mul(24))?;
    let mut points = Vec::with_capacity(np);
    for _ in 0..np {
        let mut p = [0.0; 3];
        for x in &mut p {
            let value = w.number(coordinates)?;
            *x = unit.map_or(Ok(value), |u| Quantity::Length.to_si(value, u)).map_err(bad)?;
        }
        points.push(p);
    }

    if !w.take("CELLS") {
        return Err(bad("expected CELLS after the points"));
    }
    let nc = limited(w.count("a number of cells")?, MAX_CELLS, "cells")?;
    let size = w.count("the length of the cell list")?;
    if w.take("OFFSETS") {
        return Err(bad("cells as OFFSETS and CONNECTIVITY (version 5) are not supported; write version 3.0"));
    }
    charge_storage(budget, nc.saturating_mul(CELL_BYTES))?;
    let mut lists: Vec<Vec<u32>> = Vec::with_capacity(nc);
    let mut left = size;
    for k in 0..nc {
        let short = || bad(format!("the cell list holds more than the {size} numbers CELLS announces"));
        let n = w.count("a cell's number of points")?;
        left = left.checked_sub(n.saturating_add(1)).ok_or_else(short)?;
        charge_storage(budget, n.saturating_mul(4))?;
        let mut list = Vec::new();
        for _ in 0..n {
            let index = w.count("a point index")?;
            let index = u32::try_from(index).ok().filter(|_| index < np);
            list.push(index.ok_or_else(|| bad(format!("cell {k} refers to a missing point")))?);
        }
        lists.push(list);
    }
    if left != 0 {
        return Err(bad(format!("the cell list is {left} numbers shorter than the {size} CELLS announces")));
    }

    if !w.take("CELL_TYPES") {
        return Err(bad("expected CELL_TYPES after the cells"));
    }
    if w.count("a number of cell types")? != nc {
        return Err(bad("CELL_TYPES and CELLS have different numbers of cells"));
    }
    let mut cells = Vec::with_capacity(nc);
    for (k, points) in lists.into_iter().enumerate() {
        let kind = w.count("a cell type")?;
        let vtk_type = u8::try_from(kind).ok().filter(|t| cell_arity(*t).is_some());
        let vtk_type = vtk_type.ok_or_else(|| bad(format!("cell {k} has the unsupported type {kind}")))?;
        if cell_arity(vtk_type) != Some(points.len()) {
            return Err(bad(format!("cell {k} of type {kind} has {} points", points.len())));
        }
        cells.push(Cell { vtk_type, points });
    }
    Ok(Grid { points, cells })
}

/// Records an array the reader leaves out. More than [`MAX_OMITTED`] is refused rather than
/// reported as a short list: a truncated report looks complete.
fn omit(omitted: &mut Vec<String>, what: String) -> Result<()> {
    limited(omitted.len() + 1, MAX_OMITTED, "omitted arrays")?;
    omitted.push(what);
    Ok(())
}

/// The data set's own field data: times, cycles and the like, without an agreed meaning.
fn data_set_fields(w: &mut Words<'_>, omitted: &mut Vec<String>) -> Result<()> {
    w.word("a field name")?;
    for _ in 0..w.count("a number of arrays")? {
        let name = w.word("an array name")?;
        let (components, tuples) = (w.count("a number of components")?, w.count("a number of tuples")?);
        w.word("a data type")?;
        w.skip(components.saturating_mul(tuples))?;
        omit(omitted, format!("data set field {name}"))?;
    }
    Ok(())
}

/// One attribute of the points or cells.
fn attribute(
    w: &mut Words<'_>,
    keyword: &str,
    fields: &mut BTreeMap<String, Field>,
    place: &str,
    tuples: usize,
    budget: &mut usize,
    omitted: &mut Vec<String>,
) -> Result<()> {
    let mut store = |w: &mut Words<'_>, name: &str, components: usize, data_type: &str| -> Result<()> {
        if !valid_name(name) || fields.contains_key(name) {
            return Err(bad(format!("the {place} array `{}` is named twice or has no usable name", name.escape_debug())));
        }
        if !(1..=MAX_COMPONENTS).contains(&components) {
            return Err(bad(format!("the {place} array `{name}` has {components} components, not 1 to {MAX_COMPONENTS}")));
        }
        limited(fields.len() + 1, MAX_FIELDS, "arrays")?;
        let range = whole(data_type)?;
        let entries = tuples.saturating_mul(components);
        charge_storage(budget, FIELD_BYTES.saturating_add(name.len()).saturating_add(entries.saturating_mul(8)))?;
        let mut values = Vec::with_capacity(entries);
        for _ in 0..entries {
            values.push(w.number(range)?);
        }
        fields.insert(name.to_owned(), Field { components: components as u8, values });
        Ok(())
    };
    match keyword {
        "SCALARS" => {
            let (name, data_type) = (w.word("an array name")?, w.word("a data type")?);
            // The number of components is only told from the first value by its line.
            let components = match w.on_line() {
                Some(n) => n.parse().map_err(|_| bad(format!("`{n}` is not a number of components")))?,
                None => 1,
            };
            if w.take("LOOKUP_TABLE") {
                w.word("a lookup table name")?;
            }
            store(w, name, components, data_type)
        }
        "VECTORS" | "NORMALS" | "TENSORS" => {
            let (name, data_type) = (w.word("an array name")?, w.word("a data type")?);
            store(w, name, if keyword == "TENSORS" { 9 } else { 3 }, data_type)
        }
        "FIELD" => {
            w.word("a field name")?;
            for _ in 0..w.count("a number of arrays")? {
                let name = w.word("an array name")?;
                let (components, n) = (w.count("a number of components")?, w.count("a number of tuples")?);
                let data_type = w.word("a data type")?;
                if n != tuples {
                    return Err(bad(format!("the {place} array `{name}` has {n} tuples for {tuples} {place}s")));
                }
                store(w, name, components, data_type)?;
            }
            Ok(())
        }
        "COLOR_SCALARS" => {
            let (name, n) = (w.word("an array name")?, w.count("a number of values")?);
            omit(omitted, format!("{place} colours {name}"))?;
            w.skip(tuples.saturating_mul(n))
        }
        "TEXTURE_COORDINATES" => {
            let (name, n) = (w.word("an array name")?, w.count("a dimension")?);
            w.word("a data type")?;
            omit(omitted, format!("{place} texture coordinates {name}"))?;
            w.skip(tuples.saturating_mul(n))
        }
        "LOOKUP_TABLE" => {
            let (name, n) = (w.word("a lookup table name")?, w.count("a table size")?);
            omit(omitted, format!("lookup table {name}"))?;
            w.skip(n.saturating_mul(4))
        }
        other => Err(bad(format!("unknown keyword or surplus value `{}`", other.chars().take(40).collect::<String>()))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two tetrahedra on a shared face, in metres, with temperatures and a pressure per cell.
    const TETS: &str = "# vtk DataFile Version 3.0
two tetrahedra
ASCII
DATASET UNSTRUCTURED_GRID
POINTS 5 double
0 0 0  0.01 0 0  0 0.01 0  0 0 0.01  0 0 -0.01
CELLS 2 10
4 0 1 2 3
4 0 2 1 4
CELL_TYPES 2
10
10
POINT_DATA 5
SCALARS T double 1
LOOKUP_TABLE default
291 292 293 294 295
CELL_DATA 2
SCALARS p double
LOOKUP_TABLE default
2
8
";

    fn refused(text: &str, part: &str) {
        let e = read(text.as_bytes(), 0.0, None).unwrap_err().to_string();
        assert!(e.contains(part), "`{part}` is not in: {e}");
    }

    /// The same grid and arrays as a VTU file of them written by hand.
    #[test]
    fn a_legacy_grid_equals_its_vtu() {
        let vtu = r#"<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian"><UnstructuredGrid>
<Piece NumberOfPoints="5" NumberOfCells="2">
<PointData><DataArray type="Float64" Name="T" format="ascii">291 292 293 294 295</DataArray></PointData>
<CellData><DataArray type="Float64" Name="p" format="ascii">2 8</DataArray></CellData>
<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 0.01 0 0 0 0.01 0 0 0 0.01 0 0 -0.01</DataArray></Points>
<Cells><DataArray type="Int32" Name="connectivity" format="ascii">0 1 2 3 0 2 1 4</DataArray>
<DataArray type="Int32" Name="offsets" format="ascii">4 8</DataArray><DataArray type="UInt8" Name="types" format="ascii">10 10</DataArray></Cells>
</Piece></UnstructuredGrid></VTKFile>"#;
        let expected = crate::vtu::read(vtu.as_bytes(), 0.0).unwrap();
        let got = read(TETS.as_bytes(), 0.0, None).unwrap();
        assert_eq!(got, Read { frame: expected.clone(), omitted: Vec::new() });
        let (a, b) = (&got.frame.grid.cells[0].points, &got.frame.grid.cells[1].points);
        assert_eq!(a.iter().filter(|p| b.contains(p)).count(), 3);
        // Windows line ends, and lower-case keywords.
        assert_eq!(read(TETS.replace('\n', "\r\n").as_bytes(), 0.0, None).unwrap().frame, expected);
        assert_eq!(read(TETS.replace("POINT_DATA", "point_data").replace("SCALARS", "scalars").as_bytes(), 0.0, None).unwrap().frame, expected);
        // Millimetres.
        let mm = Unit::parse("mm").unwrap();
        let text = TETS.replace("0.01", "10");
        let got = read(text.as_bytes(), 0.0, Some(&mm)).unwrap().frame;
        assert_eq!((&got.grid, got.displacement_unit), (&expected.grid, Some(mm)));
    }

    #[test]
    fn vectors_tensors_and_field_arrays_are_kept_and_the_rest_is_listed() {
        let text = TETS.replace("POINTS 5", "FIELD FieldData 1\nTIME 1 1 double\n0.5\nPOINTS 5")
            + "VECTORS v float
1 2 3 4 5 6
TENSORS s float
1 0 0 0 1 0 0 0 1
2 0 0 0 2 0 0 0 2
FIELD FieldData 2
id 1 2 int
7 9
ab 2 2 float
1 2 3 4
COLOR_SCALARS c 3
0 0 0 1 1 1
TEXTURE_COORDINATES t 2 float
0 0 1 1
LOOKUP_TABLE mine 1
0 0 0 1
POINT_DATA 5
SCALARS single float
1 2 3 4 5
";
        let got = read(text.as_bytes(), 0.0, None).unwrap();
        let components = |f: &BTreeMap<String, Field>| f.iter().map(|(n, f)| (n.clone(), f.components)).collect::<Vec<_>>();
        let named = |v: &[(&str, u8)]| v.iter().map(|(n, c)| (n.to_string(), *c)).collect::<Vec<_>>();
        assert_eq!(components(&got.frame.cell_data), named(&[("ab", 2), ("id", 1), ("p", 1), ("s", 9), ("v", 3)]));
        assert_eq!(components(&got.frame.point_data), named(&[("T", 1), ("single", 1)]));
        assert_eq!(got.frame.cell_data["ab"].values, [1.0, 2.0, 3.0, 4.0]);
        assert_eq!(got.omitted, ["data set field TIME", "cell colours c", "cell texture coordinates t", "lookup table mine"]);
        assert_eq!(got.frame.time, 0.0, "no time is taken from the file");
    }

    #[test]
    fn what_is_not_supported_is_refused_by_name() {
        refused(&TETS.replace("ASCII", "BINARY"), "binary files are not supported");
        refused(&TETS.replace("Version 3.0", "Version 5.1"), "version 5.1 is not supported");
        refused(&TETS.replace("UNSTRUCTURED_GRID", "POLYDATA"), "POLYDATA is not supported");
        refused(&TETS.replace("4 0 1 2 3", "OFFSETS vtktypeint64"), "OFFSETS and CONNECTIVITY");
        refused(&TETS.replace("CELL_TYPES 2\n10", "CELL_TYPES 2\n42"), "unsupported type 42");
        refused("solid part\n", "does not start with");
        // The binary marker is seen before bytes that are no text.
        let mut bytes = TETS.split("DATASET").next().unwrap().replace("ASCII", "BINARY").into_bytes();
        bytes.extend([0xff, 0xfe, 0x00]);
        assert!(read(&bytes, 0.0, None).unwrap_err().to_string().contains("binary files"));
    }

    /// A whole number is kept only within its declared type's range.
    #[test]
    fn whole_numbers_stay_in_their_declared_type() {
        let text = TETS.replace("SCALARS p double", "SCALARS p unsigned_char");
        refused(&text.replace("2\n8\n", "256\n8\n"), "can be kept exactly");
        refused(&text.replace("2\n8\n", "-1\n8\n"), "can be kept exactly");
        assert!(read(text.replace("2\n8\n", "255\n0\n").as_bytes(), 0.0, None).is_ok());
    }

    #[test]
    fn counts_that_do_not_fit_are_refused() {
        refused(&TETS.replace("CELLS 2 10", "CELLS 2 11"), "1 numbers shorter");
        refused(&TETS.replace("CELLS 2 10", "CELLS 2 9"), "more than the 9 numbers");
        refused(&TETS.replace("294 295", "294"), "`CELL_DATA` is not a value");
        refused(&TETS.replace("294 295", "294 295 296"), "`296`");
        refused(&TETS.replace("2\n8\n", "2\n"), "the file ends");
        refused(&TETS.replace("292", "nan"), "`nan` is not a value");
        refused(&TETS.replace("4 0 2 1 4", "4 0 2 1 5"), "missing point");
        refused(&TETS.replace("4 0 2 1 4", "4 0 2 1 -4"), "`-4` is not a point index");
        refused(&TETS.replace("CELLS 2 10\n4 0 1 2 3", "CELLS 2 9\n3 0 1 2"), "cell 0 of type 10 has 3 points");
        refused(&TETS.replace("POINT_DATA 5", "POINT_DATA 4"), "4 tuples for 5 points");
        refused(&(TETS.to_string() + "SCALARS p int\n1 2\n"), "named twice");
        refused(&(TETS.to_string() + "SCALARS id long\n1 9007199254740993\n"), "kept exactly");
        refused(&(TETS.to_string() + "COLOR_SCALARS c 18446744073709551615\n"), "the file ends");
        for (huge, n) in [("POINTS 5", "POINTS 99999999999"), ("CELLS 2 10", "CELLS 99999999999 10")] {
            assert!(matches!(read(TETS.replace(huge, n).as_bytes(), 0.0, None), Err(Error::Limit(_))), "{n}");
        }
    }

    /// Cut or damaged anywhere, a file gives a frame or an error.
    #[test]
    fn damaged_files_never_panic() {
        for at in 0..TETS.len() {
            let _ = read(&TETS.as_bytes()[..at], 0.0, None);
            for byte in [0u8, b' ', b'9', b'-', 0xff] {
                let mut bytes = TETS.as_bytes().to_vec();
                bytes[at] = byte;
                let _ = read(&bytes, 0.0, None);
            }
        }
    }
}
