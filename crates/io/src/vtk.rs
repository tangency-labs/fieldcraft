//! VTK XML unstructured grids (`.vtu`), uniform grids of cells (`.vti`, [`write_vti`]) and their
//! time collections (`.pvd`), for ParaView, VisIt and other tools that read the VTK formats.
//!
//! The layout follows Kitware's public "VTK File Formats" document (the XML formats and the cell
//! types): `VTKFile type="UnstructuredGrid"` holding one `Piece` with `PointData`, `CellData`,
//! `Points` and `Cells` (`connectivity`, `offsets`, `types`), and an optional `FieldData` of
//! whole-dataset values such as a mode's frequency. A `.pvd` file is a `Collection` of
//! `DataSet` entries, each a file and its time.
//!
//! Points are the model's nodes in label order and cells its elements in label order; the point
//! array `node_label` and the cell array `element_label` keep the labels. Element node order is
//! the model's ([`ElementKind`]), which is VTK's for every kind. That holds for the wedge too:
//! VTK's wedge has the parametric coordinates (0,0,0), (1,0,0), (0,1,0) for points 0-2 and the
//! same at ζ = 1 for 3-5, so the base 0-1-2's right-hand normal points to 3-4-5, as a FieldCraft
//! wedge's 1-2-3 points to 4-5-6 (VTK 9 computes a positive volume for it and lists its outward
//! base face as 0-2-1).
//!
//! Data arrays are written as text (`ascii`, numbers in the shortest form that reads back to the
//! same `f64`) or inline base64 (`binary`, each array prefixed with its byte count as a `UInt64`,
//! little endian). The same input always gives the same bytes. Reading and writing work on bytes
//! (nothing here touches the file system), so this builds for the browser.

use std::fmt::Write;

use fieldcraft_model::units::{Quantity, Unit};
use fieldcraft_model::{ElementKind, Model};

use crate::external::Frame;
use crate::{Error, Result};

/// The VTK cell type id of an element kind ("VTK File Formats", cell types).
pub fn cell_type(kind: ElementKind) -> u8 {
    match kind {
        ElementKind::Rod2 | ElementKind::Beam2 => 3,  // VTK_LINE
        ElementKind::Rod3 | ElementKind::Beam3 => 21, // VTK_QUADRATIC_EDGE
        ElementKind::Tri3 => 5,                       // VTK_TRIANGLE
        ElementKind::Tri6 => 22,                      // VTK_QUADRATIC_TRIANGLE
        ElementKind::Quad4 => 9,                      // VTK_QUAD
        ElementKind::Quad8 => 23,                     // VTK_QUADRATIC_QUAD
        ElementKind::Tet4 => 10,                      // VTK_TETRA
        ElementKind::Tet10 => 24,                     // VTK_QUADRATIC_TETRA
        ElementKind::Wedge6 => 13,                    // VTK_WEDGE
        // VTK_QUADRATIC_PYRAMID: corners 0–3, apex 4, base-edge mids 5–8, apex-edge mids 9–12,
        // the model's order (https://vtk.org/doc/nightly/html/classvtkQuadraticPyramid.html).
        ElementKind::Pyramid13 => 27,
        ElementKind::Pyramid5 => 14, // VTK_PYRAMID
        ElementKind::Hex8 => 12,     // VTK_HEXAHEDRON
        ElementKind::Hex20 => 25,    // VTK_QUADRATIC_HEXAHEDRON
    }
}

/// Where a field's values are: one tuple per point (node) or per cell (element).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Location {
    Point,
    Cell,
}

/// A data array: `components` values per point or cell, in point (node label) or cell (element
/// label) order. Integer fields are written as `Int32`; non-finite values are written as 0.
#[derive(Clone, Debug, PartialEq)]
pub struct Field {
    pub name: String,
    pub location: Location,
    pub components: usize,
    pub values: Vec<f64>,
    pub integer: bool,
}

/// How data arrays are written.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Encoding {
    #[default]
    Ascii,
    /// Inline base64 (`format="binary"`).
    Base64,
}

/// Most components a field may have (a 3×3 tensor).
pub const MAX_COMPONENTS: usize = 9;

/// The model's node labels in point order and element labels in cell order.
pub fn points_and_cells(model: &Model) -> (Vec<u32>, Vec<u32>) {
    (model.nodes().keys().copied().collect(), model.elements().keys().copied().collect())
}

/// The model and `fields` as a `.vtu` document; `field_data` are whole-dataset values (a mode's
/// frequency, a frame's time).
pub fn write_vtu(model: &Model, fields: &[Field], field_data: &[(&str, f64)], encoding: Encoding) -> Result<String> {
    write_vtu_in(model, fields, field_data, encoding, &[])
}

/// [`write_vtu`] stating the unit of each array (`Points`, the fields, the field data) in a
/// comment after the XML declaration: `<!-- units: Points mm; displacement mm; … -->`. The
/// numbers are written as given: the caller expresses them in those units.
pub fn write_vtu_in(model: &Model, fields: &[Field], field_data: &[(&str, f64)], encoding: Encoding, units: &[(String, String)]) -> Result<String> {
    let (nodes, elements) = points_and_cells(model);
    for f in fields {
        let count = match f.location {
            Location::Point => nodes.len(),
            Location::Cell => elements.len(),
        };
        if f.components == 0 || f.components > MAX_COMPONENTS {
            return Err(Error::Invalid(format!("field `{}` has {} components (1 to {MAX_COMPONENTS})", f.name, f.components)));
        }
        if Some(f.values.len()) != count.checked_mul(f.components) {
            return Err(Error::Invalid(format!("field `{}` has {} values for {count} tuples of {}", f.name, f.values.len(), f.components)));
        }
    }
    let index = |label: u32| nodes.binary_search(&label).map_err(|_| Error::Invalid(format!("an element uses missing node {label}")));
    let mut cells = Cells::with_capacity(elements.len());
    for e in model.elements().values() {
        for &label in &e.nodes {
            cells.connectivity.push(index(label)? as i64);
        }
        cells.close(cell_type(e.kind));
    }

    let node_labels: Vec<f64> = nodes.iter().map(|&l| f64::from(l)).collect();
    let element_labels: Vec<f64> = elements.iter().map(|&l| f64::from(l)).collect();
    let xyz: Vec<f64> = model.nodes().values().flat_map(|n| n.xyz).collect();
    let point_data = labelled("node_label", &node_labels, fields, Location::Point);
    let cell_data = labelled("element_label", &element_labels, fields, Location::Cell);
    Ok(unstructured(&xyz, &cells, &point_data, &cell_data, field_data, encoding, units))
}

/// The labels of the points or cells, then the fields at them.
fn labelled<'a>(name: &'a str, labels: &'a [f64], fields: &'a [Field], location: Location) -> Vec<Array<'a>> {
    let mut out = vec![Array { name, kind: Kind::Int32, components: 1, tuples: None, values: Values::F64(labels) }];
    out.extend(fields.iter().filter(|f| f.location == location).map(|f| Array {
        name: &f.name,
        kind: if f.integer { Kind::Int32 } else { Kind::Float64 },
        components: f.components,
        tuples: None,
        values: Values::F64(&f.values),
    }));
    out
}

/// The cells of an unstructured grid as its three arrays.
struct Cells {
    connectivity: Vec<i64>,
    offsets: Vec<i64>,
    types: Vec<u8>,
}

impl Cells {
    fn with_capacity(cells: usize) -> Self {
        Cells { connectivity: Vec::new(), offsets: Vec::with_capacity(cells), types: Vec::with_capacity(cells) }
    }

    /// End a cell of VTK type `kind` at the connectivity's end.
    fn close(&mut self, kind: u8) {
        self.offsets.push(self.connectivity.len() as i64);
        self.types.push(kind);
    }
}

/// An unstructured grid of points `xyz` as a `.vtu` document. The arrays fit their counts.
fn unstructured(
    xyz: &[f64],
    cells: &Cells,
    point_data: &[Array<'_>],
    cell_data: &[Array<'_>],
    field_data: &[(&str, f64)],
    encoding: Encoding,
    units: &[(String, String)],
) -> String {
    let mut out = String::new();
    out.push_str("<?xml version=\"1.0\"?>\n");
    units_comment(&mut out, units);
    out.push_str("<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n");
    out.push_str("  <UnstructuredGrid>\n");
    write_field_data(&mut out, field_data, encoding);
    let _ = writeln!(out, "    <Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">", xyz.len() / 3, cells.types.len());
    for (tag, arrays) in [("PointData", point_data), ("CellData", cell_data)] {
        let _ = writeln!(out, "      <{tag}>");
        arrays.iter().for_each(|a| a.write(&mut out, encoding, 8));
        let _ = writeln!(out, "      </{tag}>");
    }
    out.push_str("      <Points>\n");
    Array { name: "Points", kind: Kind::Float64, components: 3, tuples: None, values: Values::F64(xyz) }.write(&mut out, encoding, 8);
    out.push_str("      </Points>\n");
    out.push_str("      <Cells>\n");
    for (name, kind, values) in [
        ("connectivity", Kind::Int64, Values::I64(&cells.connectivity)),
        ("offsets", Kind::Int64, Values::I64(&cells.offsets)),
        ("types", Kind::UInt8, Values::U8(&cells.types)),
    ] {
        Array { name, kind, components: 1, tuples: None, values }.write(&mut out, encoding, 8);
    }
    out.push_str("      </Cells>\n");
    out.push_str("    </Piece>\n");
    out.push_str("  </UnstructuredGrid>\n");
    out.push_str("</VTKFile>\n");
    out
}

/// An imported result frame as a `.vtu` document: its own points (coincident ones stay separate),
/// cells and arrays, each array where it was, in the frame's order and with its own values.
/// Coordinates are written in the unit the frame was imported in (metres when it names none), so
/// that importing the document in that unit gives the frame back; every array is written as
/// `Float64` but the ghost marks ([`GHOSTS`]). The frame's time is the field data `TimeValue`. Refused when the arrays would take
/// more than `most` bytes, before the document is built.
pub fn write_frame(frame: &Frame, encoding: Encoding, most: u64) -> Result<String> {
    frame.check()?;
    let xyz: Vec<f64> = match &frame.displacement_unit {
        None => frame.grid.points.iter().flatten().copied().collect(),
        Some(unit) => {
            let express = |x: &f64| Quantity::Length.express(*x, unit).map_err(|e| Error::Invalid(e.to_string()));
            frame.grid.points.iter().flatten().map(express).collect::<Result<_>>()?
        }
    };
    let mut cells = Cells::with_capacity(frame.grid.cells.len());
    for c in &frame.grid.cells {
        cells.connectivity.extend(c.points.iter().map(|p| i64::from(*p)));
        cells.close(c.vtk_type);
    }
    let (point_marks, cell_marks) = (ghost_marks(&frame.point_data)?, ghost_marks(&frame.cell_data)?);
    let point_data: Vec<Array<'_>> = frame.point_data.iter().map(|(n, f)| array_of(n, f, &point_marks)).collect();
    let cell_data: Vec<Array<'_>> = frame.cell_data.iter().map(|(n, f)| array_of(n, f, &cell_marks)).collect();
    // Arrays that each stay under an equal share of `most` stay under it together.
    let share = most / (point_data.len() + cell_data.len() + 4) as u64;
    let bytes = [Values::F64(&xyz), Values::I64(&cells.connectivity), Values::I64(&cells.offsets), Values::U8(&cells.types)]
        .into_iter()
        .map(|values| Array { name: "", kind: Kind::Float64, components: 1, tuples: None, values }.text_len(encoding, share))
        .chain(point_data.iter().chain(&cell_data).map(|a| a.text_len(encoding, share)))
        .fold(0u64, u64::saturating_add);
    if bytes > most {
        return Err(Error::Limit(format!("the frame's file would take more than {most} bytes")));
    }
    let unit = frame.displacement_unit.as_ref().map_or("m", Unit::symbol).to_string();
    let units = [("Points".to_string(), unit)];
    // The estimate leaves out the markup, the names and the units: the whole document is checked too.
    let document = unstructured(&xyz, &cells, &point_data, &cell_data, &[("TimeValue", frame.time)], encoding, &units);
    if document.len() as u64 > most {
        return Err(Error::Limit(format!("the frame's file would take more than {most} bytes")));
    }
    Ok(document)
}

/// The array that marks a point or cell as a copy of another piece's, or hidden. VTK reads the marks
/// only from an unsigned char array of this name
/// (<https://vtk.org/doc/nightly/html/classvtkDataSetAttributes.html>).
pub const GHOSTS: &str = "vtkGhostType";

/// The number type [`write_frame`] gives the array `name`.
pub fn frame_array_type(name: &str) -> &'static str {
    if name == GHOSTS { Kind::UInt8 } else { Kind::Float64 }.name()
}

/// The ghost marks among `fields` as the bytes they are; empty when there are none.
fn ghost_marks(fields: &std::collections::BTreeMap<String, crate::external::Field>) -> Result<Vec<u8>> {
    let Some(field) = fields.get(GHOSTS) else { return Ok(Vec::new()) };
    if field.components != 1 {
        return Err(Error::Invalid(format!("`{GHOSTS}` has {} components; ghost marks are one number each", field.components)));
    }
    let mark = |v: &f64| {
        let byte = *v as u8;
        if f64::from(byte) == *v {
            Ok(byte)
        } else {
            Err(Error::Invalid(format!("`{GHOSTS}` holds {v}; ghost marks are whole numbers from 0 to 255")))
        }
    };
    field.values.iter().map(mark).collect()
}

fn array_of<'a>(name: &'a str, field: &'a crate::external::Field, marks: &'a [u8]) -> Array<'a> {
    if name == GHOSTS {
        return Array { name, kind: Kind::UInt8, components: 1, tuples: None, values: Values::U8(marks) };
    }
    Array { name, kind: Kind::Float64, components: usize::from(field.components), tuples: None, values: Values::F64(&field.values) }
}

/// The units of a file's arrays, as a comment.
fn units_comment(out: &mut String, units: &[(String, String)]) {
    if units.is_empty() {
        return;
    }
    // A comment holds no `--`; unit symbols never do, names are kept to letters and `_`.
    let list: Vec<String> = units
        .iter()
        .map(|(name, unit)| {
            let clean = |t: &str| t.chars().filter(|c| c.is_alphanumeric() || "_·²³⁴⁻¹/()°%".contains(*c)).collect::<String>();
            format!("{} {}", clean(name), clean(unit))
        })
        .collect();
    let _ = writeln!(out, "<!-- units: {} -->", list.join("; "));
}

/// The `FieldData` of a dataset: its whole-dataset values.
fn write_field_data(out: &mut String, field_data: &[(&str, f64)], encoding: Encoding) {
    if field_data.is_empty() {
        return;
    }
    out.push_str("    <FieldData>\n");
    for (name, v) in field_data {
        let array = Array { name, kind: Kind::Float64, components: 1, tuples: Some(1), values: Values::F64(std::slice::from_ref(v)) };
        array.write(out, encoding, 6);
    }
    out.push_str("    </FieldData>\n");
}

/// A uniform grid of cubic cells: its low corner, the cells' side and their count along x, y, z.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellGrid {
    pub origin: [f64; 3],
    pub spacing: f64,
    pub cells: [usize; 3],
}

/// The values of a [`CellGrid`]'s cells, x fastest, then y, then z.
#[derive(Clone, Debug, PartialEq)]
pub enum CellValues {
    /// `components` numbers a cell (`Float32`); non-finite ones are written as 0.
    Numbers { components: usize, values: Vec<f32> },
    /// 0 or 1 a cell (`UInt8`).
    Flags(Vec<u8>),
}

impl CellValues {
    fn array<'a>(&'a self, name: &'a str) -> Array<'a> {
        match self {
            CellValues::Numbers { components, values } => {
                Array { name, kind: Kind::Float32, components: *components, tuples: None, values: Values::F32(values) }
            }
            CellValues::Flags(values) => Array { name, kind: Kind::UInt8, components: 1, tuples: None, values: Values::U8(values) },
        }
    }
}

/// `grid` and the arrays of its cells as a `.vti` document (`VTKFile type="ImageData"`): the grid
/// is its extent, origin and spacing, so nothing is written per point. `field_data` and `units`
/// as for [`write_vtu_in`]. Arrays that would take more than `most` bytes are refused before the
/// document is built.
pub fn write_vti(
    grid: &CellGrid,
    arrays: &[(&str, CellValues)],
    field_data: &[(&str, f64)],
    encoding: Encoding,
    units: &[(String, String)],
    most: u64,
) -> Result<String> {
    let [nx, ny, nz] = grid.cells;
    let count = nx.checked_mul(ny).and_then(|n| n.checked_mul(nz)).filter(|n| *n > 0);
    let Some(count) = count else { return Err(Error::Invalid(format!("a grid of {nx} × {ny} × {nz} cells"))) };
    if !(grid.spacing > 0.0 && grid.spacing.is_finite() && grid.origin.iter().all(|x| x.is_finite())) {
        return Err(Error::Invalid("a grid needs a finite origin and a positive spacing".into()));
    }
    // Arrays that each stay under an equal share of `most` stay under it together.
    let share = most / (arrays.len().max(1) as u64);
    let bytes = arrays.iter().fold(0u64, |sum, (name, values)| sum.saturating_add(values.array(name).text_len(encoding, share)));
    if bytes > most {
        return Err(Error::Limit(format!("the grid's file would take more than {most} bytes")));
    }
    let mut out = String::new();
    out.push_str("<?xml version=\"1.0\"?>\n");
    units_comment(&mut out, units);
    out.push_str("<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n");
    let [x, y, z] = grid.origin.map(number);
    let h = number(grid.spacing);
    let _ = writeln!(out, "  <ImageData WholeExtent=\"0 {nx} 0 {ny} 0 {nz}\" Origin=\"{x} {y} {z}\" Spacing=\"{h} {h} {h}\">");
    write_field_data(&mut out, field_data, encoding);
    let _ = writeln!(out, "    <Piece Extent=\"0 {nx} 0 {ny} 0 {nz}\">");
    out.push_str("      <CellData>\n");
    for (name, values) in arrays {
        let (components, len) = match values {
            CellValues::Numbers { components, values } => (*components, values.len()),
            CellValues::Flags(values) => (1, values.len()),
        };
        if components == 0 || components > MAX_COMPONENTS || Some(len) != count.checked_mul(components) {
            return Err(Error::Invalid(format!("array `{name}` has {len} values for {count} cells of {components}")));
        }
        values.array(name).write(&mut out, encoding, 8);
    }
    out.push_str("      </CellData>\n");
    out.push_str("    </Piece>\n");
    out.push_str("  </ImageData>\n");
    out.push_str("</VTKFile>\n");
    Ok(out)
}

/// A `.pvd` collection of `(time, file name)` entries, the names relative to the collection.
pub fn pvd(entries: &[(f64, &str)]) -> String {
    let mut out = String::new();
    out.push_str("<?xml version=\"1.0\"?>\n");
    out.push_str("<VTKFile type=\"Collection\" version=\"1.0\" byte_order=\"LittleEndian\">\n");
    out.push_str("  <Collection>\n");
    for (time, file) in entries {
        let _ = writeln!(out, "    <DataSet timestep=\"{}\" part=\"0\" file=\"{}\"/>", number(*time), escape(file));
    }
    out.push_str("  </Collection>\n");
    out.push_str("</VTKFile>\n");
    out
}

#[derive(Clone, Copy)]
enum Kind {
    Float64,
    Float32,
    Int32,
    Int64,
    UInt8,
}

impl Kind {
    fn name(self) -> &'static str {
        match self {
            Kind::Float64 => "Float64",
            Kind::Float32 => "Float32",
            Kind::Int32 => "Int32",
            Kind::Int64 => "Int64",
            Kind::UInt8 => "UInt8",
        }
    }
}

#[derive(Clone, Copy)]
enum Values<'a> {
    F64(&'a [f64]),
    F32(&'a [f32]),
    I64(&'a [i64]),
    U8(&'a [u8]),
}

struct Array<'a> {
    name: &'a str,
    kind: Kind,
    components: usize,
    /// `NumberOfTuples` (field data needs it).
    tuples: Option<usize>,
    values: Values<'a>,
}

/// Counts the text written to it.
struct Counted(u64);

impl std::fmt::Write for Counted {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        self.0 = self.0.saturating_add(s.len() as u64);
        Ok(())
    }
}

/// No number is longer as text, with its space (`-2.2250738585072014e-308 `).
const MAX_NUMBER: u64 = 25;

impl Array<'_> {
    /// The bytes its values take in a file. ASCII is counted number by number only where it could pass `share`;
    /// under that, the bound is given.
    fn text_len(&self, encoding: Encoding, share: u64) -> u64 {
        let (len, size) = match self.values {
            Values::F64(v) => (v.len(), 8),
            Values::F32(v) => (v.len(), 4),
            Values::I64(v) => (v.len(), 8),
            Values::U8(v) => (v.len(), 1),
        };
        let len = len as u64;
        match encoding {
            Encoding::Base64 => len.saturating_mul(size).saturating_add(8).div_ceil(3).saturating_mul(4),
            Encoding::Ascii if len.saturating_mul(MAX_NUMBER) <= share => len.saturating_mul(MAX_NUMBER),
            Encoding::Ascii => {
                let mut counted = Counted(0);
                self.ascii(&mut counted);
                counted.0
            }
        }
    }

    fn write(&self, out: &mut String, encoding: Encoding, indent: usize) {
        let pad = " ".repeat(indent);
        let format = match encoding {
            Encoding::Ascii => "ascii",
            Encoding::Base64 => "binary",
        };
        let _ = write!(out, "{pad}<DataArray type=\"{}\" Name=\"{}\"", self.kind.name(), escape(self.name));
        if self.components != 1 {
            let _ = write!(out, " NumberOfComponents=\"{}\"", self.components);
        }
        if let Some(n) = self.tuples {
            let _ = write!(out, " NumberOfTuples=\"{n}\"");
        }
        let _ = writeln!(out, " format=\"{format}\">");
        out.push_str(&pad);
        out.push_str("  ");
        match encoding {
            Encoding::Ascii => self.ascii(out),
            Encoding::Base64 => base64(&self.bytes(), out),
        }
        out.push('\n');
        let _ = writeln!(out, "{pad}</DataArray>");
    }

    /// The values as text: a line per tuple would be long for big models, so one line, space
    /// separated.
    fn ascii<W: std::fmt::Write>(&self, out: &mut W) {
        let mut first = true;
        let mut sep = |out: &mut W| {
            if !first {
                let _ = out.write_char(' ');
            }
            first = false;
        };
        match (self.values, self.kind) {
            (Values::F64(v), Kind::Float64) => v.iter().for_each(|x| {
                sep(out);
                let _ = out.write_str(&number(*x));
            }),
            (Values::F64(v), _) => v.iter().for_each(|x| {
                sep(out);
                let _ = write!(out, "{}", int32(*x));
            }),
            (Values::F32(v), _) => v.iter().for_each(|x| {
                sep(out);
                let _ = write!(out, "{:?}", if x.is_finite() { *x } else { 0.0 });
            }),
            (Values::I64(v), _) => v.iter().for_each(|x| {
                sep(out);
                let _ = write!(out, "{x}");
            }),
            (Values::U8(v), _) => v.iter().for_each(|x| {
                sep(out);
                let _ = write!(out, "{x}");
            }),
        }
    }

    /// The raw little-endian bytes, behind their byte count (`UInt64`).
    fn bytes(&self) -> Vec<u8> {
        let mut data = Vec::new();
        match (self.values, self.kind) {
            (Values::F64(v), Kind::Float64) => v.iter().for_each(|x| data.extend_from_slice(&finite(*x).to_le_bytes())),
            (Values::F64(v), _) => v.iter().for_each(|x| data.extend_from_slice(&int32(*x).to_le_bytes())),
            (Values::F32(v), _) => v.iter().for_each(|x| data.extend_from_slice(&(if x.is_finite() { *x } else { 0.0 }).to_le_bytes())),
            (Values::I64(v), _) => v.iter().for_each(|x| data.extend_from_slice(&x.to_le_bytes())),
            (Values::U8(v), _) => data.extend_from_slice(v),
        }
        let mut out = Vec::with_capacity(8 + data.len());
        out.extend_from_slice(&(data.len() as u64).to_le_bytes());
        out.extend_from_slice(&data);
        out
    }
}

fn finite(x: f64) -> f64 {
    if x.is_finite() { x } else { 0.0 }
}

fn int32(x: f64) -> i32 {
    let x = finite(x).round();
    if x >= f64::from(i32::MAX) {
        i32::MAX
    } else if x <= f64::from(i32::MIN) {
        i32::MIN
    } else {
        x as i32
    }
}

/// The shortest text that reads back to the same `f64` (Rust's `Debug` form: `1.0`, `0.1`,
/// `1e-7`), which C and C++ number parsers read; non-finite values as 0.
pub(crate) fn number(x: f64) -> String {
    format!("{:?}", finite(x))
}

fn escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if c.is_control() => out.push('_'),
            c => out.push(c),
        }
    }
    out
}

/// Standard base64 (RFC 4648, with padding).
fn base64(bytes: &[u8], out: &mut String) {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let sym = |i: u32| char::from(ALPHABET.get((i & 63) as usize).copied().unwrap_or(b'A'));
    for chunk in bytes.chunks(3) {
        let b = |k: usize| u32::from(chunk.get(k).copied().unwrap_or(0));
        let n = (b(0) << 16) | (b(1) << 8) | b(2);
        out.push(sym(n >> 18));
        out.push(sym(n >> 12));
        out.push(if chunk.len() > 1 { sym(n >> 6) } else { '=' });
        out.push(if chunk.len() > 2 { sym(n) } else { '=' });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    #[test]
    fn a_uniform_grid_writes_its_cells_as_image_data() {
        let grid = CellGrid { origin: [-1.0, 0.0, 0.5], spacing: 0.25, cells: [2, 1, 1] };
        let numbers = |components, values: &[f32]| CellValues::Numbers { components, values: values.to_vec() };
        let arrays = [("velocity", numbers(3, &[1.0, 0.0, f32::NAN, 0.1, -2.0, 1e-7])), ("solid", CellValues::Flags(vec![0, 1]))];
        let units = [("velocity".to_string(), "mm/s".to_string())];
        let text = write_vti(&grid, &arrays, &[("time", 1.5)], Encoding::Ascii, &units, u64::MAX).unwrap();
        let doc = roxmltree::Document::parse(&text).unwrap();
        let find = |tag: &str| doc.descendants().find(|n| n.has_tag_name(tag)).unwrap();
        assert_eq!(doc.root_element().attribute("type"), Some("ImageData"));
        let image = find("ImageData");
        assert_eq!(image.attribute("WholeExtent"), Some("0 2 0 1 0 1"));
        assert_eq!(image.attribute("Origin"), Some("-1.0 0.0 0.5"));
        assert_eq!(image.attribute("Spacing"), Some("0.25 0.25 0.25"));
        assert_eq!(find("Piece").attribute("Extent"), Some("0 2 0 1 0 1"));
        let array = |name: &str| doc.descendants().find(|n| n.attribute("Name") == Some(name)).unwrap();
        assert_eq!((array("velocity").attribute("type"), array("velocity").attribute("NumberOfComponents")), (Some("Float32"), Some("3")));
        assert_eq!(array("velocity").text().unwrap().trim(), "1.0 0.0 0.0 0.1 -2.0 1e-7");
        assert_eq!((array("solid").attribute("type"), array("solid").text().unwrap().trim()), (Some("UInt8"), "0 1"));
        assert_eq!(array("time").text().unwrap().trim(), "1.5");
        assert!(text.contains("<!-- units: velocity mm/s -->"), "{text}");
        // The same bytes in base64: 8 of length, then two flags.
        let binary = write_vti(&grid, &arrays[1..], &[], Encoding::Base64, &[], u64::MAX).unwrap();
        assert!(binary.contains("AgAAAAAAAAAAAQ=="), "{binary}");
        // Exactly the arrays' text fits; a byte less is refused.
        let long: usize = text.lines().filter(|l| l.starts_with("          ")).map(|l| l.trim().len()).sum();
        let within = |most: usize| write_vti(&grid, &arrays, &[], Encoding::Ascii, &[], most as u64);
        assert!(within(long).is_ok() && matches!(within(long - 1), Err(Error::Limit(_))), "{long}");
        assert!(matches!(write_vti(&grid, &arrays, &[], Encoding::Base64, &[], 50), Err(Error::Limit(_))));
        // Wrong counts, no cells and a bad spacing are refused.
        assert!(write_vti(&grid, &[("p", numbers(1, &[1.0]))], &[], Encoding::Ascii, &[], u64::MAX).is_err());
        assert!(write_vti(&CellGrid { cells: [0, 1, 1], ..grid }, &[], &[], Encoding::Ascii, &[], u64::MAX).is_err());
        assert!(write_vti(&CellGrid { cells: [usize::MAX, 2, 1], ..grid }, &[], &[], Encoding::Ascii, &[], u64::MAX).is_err());
        assert!(write_vti(&CellGrid { spacing: f64::NAN, ..grid }, &[], &[], Encoding::Ascii, &[], u64::MAX).is_err());
    }

    /// Two triangles on their own copies of the shared edge, whose values differ there: written and
    /// read back, the frame is the same, bit for bit in metres.
    #[test]
    fn an_imported_frame_writes_its_own_grid_and_arrays() {
        use crate::external::{Cell, Field as Array, Grid};
        let array = |components, values: &[f64]| Array { components, values: values.to_vec() };
        let points = vec![[0.0; 3], [0.1, 0.0, 0.0], [0.0, 0.3, 0.0], [0.1, 0.0, 0.0], [0.1, 0.3, 0.0], [0.0, 0.3, 0.0]];
        let cells = vec![Cell { vtk_type: 5, points: vec![0, 1, 2] }, Cell { vtk_type: 5, points: vec![3, 4, 5] }];
        let frame = Frame {
            time: 0.25,
            displacement_unit: None,
            grid: Grid { points, cells },
            point_data: BTreeMap::from([
                ("T <K>".to_string(), array(1, &[1.0, 2.0, 3.0, -2.0, 0.1, -3.0])),
                ("node_label".to_string(), array(1, &[4294967295.0, 2.0, 3.0, 20.0, 40.0, 30.0])),
            ]),
            cell_data: BTreeMap::from([("p".to_string(), array(2, &[100.0, -0.0, 300.0, 1e-300]))]),
        };
        for encoding in [Encoding::Ascii, Encoding::Base64] {
            let text = write_frame(&frame, encoding, u64::MAX).unwrap();
            assert!(text.contains("Name=\"TimeValue\"") && text.contains("<!-- units: Points m -->"), "{text}");
            assert_eq!(crate::vtu::read_with_unit(text.as_bytes(), 0.25, usize::MAX, None).unwrap(), frame);
            assert!(matches!(write_frame(&frame, encoding, 100), Err(Error::Limit(_))));
        }
        // In millimetres the coordinates are written, and read back, in millimetres.
        let mm = Unit::parse("mm").unwrap();
        let frame = Frame { displacement_unit: Some(mm.clone()), ..frame };
        let text = write_frame(&frame, Encoding::Ascii, u64::MAX).unwrap();
        assert!(text.contains("<!-- units: Points mm -->"), "{text}");
        let back = crate::vtu::read_with_unit(text.as_bytes(), 0.25, usize::MAX, Some(&mm)).unwrap();
        assert_eq!((&back.point_data, &back.cell_data, &back.grid.cells), (&frame.point_data, &frame.cell_data, &frame.grid.cells));
        for (a, b) in back.grid.points.iter().flatten().zip(frame.grid.points.iter().flatten()) {
            assert!((a - b).abs() < 1e-15, "{a} {b}");
        }
        let wrong = Frame { cell_data: BTreeMap::from([("p".to_string(), array(1, &[1.0]))]), ..frame };
        assert!(write_frame(&wrong, Encoding::Ascii, u64::MAX).is_err());
    }

    /// Ghost marks keep the type VTK knows them by, on points and on cells; what is no mark is refused.
    #[test]
    fn ghost_marks_are_written_as_bytes() {
        use crate::external::{Cell, Field as Array, Grid};
        let marked = |points: [f64; 3], cell: f64, components: u8| Frame {
            time: 0.0,
            displacement_unit: None,
            grid: Grid { points: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], cells: vec![Cell { vtk_type: 5, points: vec![0, 1, 2] }] },
            point_data: BTreeMap::from([(GHOSTS.to_string(), Array { components: 1, values: points.to_vec() })]),
            cell_data: BTreeMap::from([(GHOSTS.to_string(), Array { components, values: vec![cell; usize::from(components)] })]),
        };
        let frame = marked([0.0, 1.0, 255.0], 32.0, 1);
        for encoding in [Encoding::Ascii, Encoding::Base64] {
            let text = write_frame(&frame, encoding, u64::MAX).unwrap();
            assert_eq!(text.matches("type=\"UInt8\" Name=\"vtkGhostType\"").count(), 2, "{text}");
            assert_eq!(crate::vtu::read_with_unit(text.as_bytes(), 0.0, usize::MAX, None).unwrap(), frame);
        }
        for bad in [marked([0.0, 0.5, 0.0], 0.0, 1), marked([0.0, -1.0, 0.0], 0.0, 1), marked([0.0; 3], 256.0, 1), marked([0.0; 3], 1.0, 2)] {
            let e = write_frame(&bad, Encoding::Ascii, u64::MAX).unwrap_err().to_string();
            assert!(e.contains(GHOSTS), "{e}");
        }
        assert_eq!((frame_array_type(GHOSTS), frame_array_type("p")), ("UInt8", "Float64"));
    }

    /// A model of one element of `kind` with nodes at its reference positions (labels from 1).
    fn one(kind: ElementKind) -> Model {
        let p: &[[f64; 3]] = match kind {
            ElementKind::Rod2 | ElementKind::Beam2 => &[[0., 0., 0.], [1., 0., 0.]],
            ElementKind::Rod3 | ElementKind::Beam3 => &[[0., 0., 0.], [1., 0., 0.], [0.5, 0., 0.]],
            ElementKind::Tri3 => &[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]],
            ElementKind::Tri6 => &[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0.5, 0., 0.], [0.5, 0.5, 0.], [0., 0.5, 0.]],
            ElementKind::Quad4 => &[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]],
            ElementKind::Quad8 => {
                &[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0.5, 0., 0.], [1., 0.5, 0.], [0.5, 1., 0.], [0., 0.5, 0.]]
            }
            ElementKind::Tet4 => &[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            ElementKind::Tet10 => &[
                [0., 0., 0.],
                [1., 0., 0.],
                [0., 1., 0.],
                [0., 0., 1.],
                [0.5, 0., 0.],
                [0.5, 0.5, 0.],
                [0., 0.5, 0.],
                [0., 0., 0.5],
                [0.5, 0., 0.5],
                [0., 0.5, 0.5],
            ],
            ElementKind::Wedge6 => &[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [0., 1., 1.]],
            ElementKind::Pyramid13 => &[
                [0., 0., 0.],
                [1., 0., 0.],
                [1., 1., 0.],
                [0., 1., 0.],
                [0.5, 0.5, 1.],
                [0.5, 0., 0.],
                [1., 0.5, 0.],
                [0.5, 1., 0.],
                [0., 0.5, 0.],
                [0.25, 0.25, 0.5],
                [0.75, 0.25, 0.5],
                [0.75, 0.75, 0.5],
                [0.25, 0.75, 0.5],
            ],
            ElementKind::Pyramid5 => &[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0.5, 0.5, 1.]],
            ElementKind::Hex8 => &[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]],
            ElementKind::Hex20 => &[
                [0., 0., 0.],
                [1., 0., 0.],
                [1., 1., 0.],
                [0., 1., 0.],
                [0., 0., 1.],
                [1., 0., 1.],
                [1., 1., 1.],
                [0., 1., 1.],
                [0.5, 0., 0.],
                [1., 0.5, 0.],
                [0.5, 1., 0.],
                [0., 0.5, 0.],
                [0.5, 0., 1.],
                [1., 0.5, 1.],
                [0.5, 1., 1.],
                [0., 0.5, 1.],
                [0., 0., 0.5],
                [1., 0., 0.5],
                [1., 1., 0.5],
                [0., 1., 0.5],
            ],
        };
        let mut m = Model::default();
        // Labels in reverse, so point indices differ from label - 1.
        let n = p.len() as u32;
        for (i, xyz) in p.iter().enumerate() {
            m.set_node(10 * (n - i as u32), *xyz).unwrap();
        }
        m.set_element(7, kind, (0..n).map(|i| 10 * (n - i)).collect()).unwrap();
        m
    }

    /// A tiny XML reader for the tests: the text of the first `DataArray` called `name`, and
    /// the attributes of its tag.
    fn array<'a>(xml: &'a str, name: &str) -> (&'a str, &'a str) {
        let at = xml.find(&format!("Name=\"{name}\"")).unwrap_or_else(|| panic!("no array {name}"));
        let open = xml[..at].rfind("<DataArray").unwrap();
        let tag_end = at + xml[at..].find('>').unwrap();
        let close = tag_end + xml[tag_end..].find("</DataArray>").unwrap();
        (&xml[open..=tag_end], xml[tag_end + 1..close].trim())
    }

    fn numbers(text: &str) -> Vec<f64> {
        text.split_whitespace().map(|t| t.parse().unwrap()).collect()
    }

    /// Every tag closes in order (a well-formedness check of the element structure).
    fn balanced(xml: &str) {
        let mut stack: Vec<String> = Vec::new();
        let mut rest = xml;
        while let Some(i) = rest.find('<') {
            let end = i + rest[i..].find('>').unwrap();
            let tag = &rest[i + 1..end];
            rest = &rest[end + 1..];
            if tag.starts_with('?') || tag.ends_with('/') {
                continue;
            }
            let name = tag.split_whitespace().next().unwrap();
            if let Some(n) = name.strip_prefix('/') {
                assert_eq!(stack.pop().as_deref(), Some(n), "{xml}");
            } else {
                stack.push(name.to_string());
            }
        }
        assert!(stack.is_empty(), "{stack:?}");
    }

    #[test]
    fn every_kind_has_its_vtk_type_and_point_order() {
        for kind in ElementKind::ALL {
            let m = one(kind);
            let xml = write_vtu(&m, &[], &[], Encoding::Ascii).unwrap();
            balanced(&xml);
            assert!(xml.contains(&format!("NumberOfPoints=\"{}\" NumberOfCells=\"1\"", kind.node_count())));
            assert_eq!(numbers(array(&xml, "types").1), [f64::from(cell_type(kind))], "{kind:?}");
            assert_eq!(numbers(array(&xml, "offsets").1), [kind.node_count() as f64]);
            assert_eq!(numbers(array(&xml, "element_label").1), [7.0]);
            // The connectivity reaches the element's nodes through the point labels.
            let labels = numbers(array(&xml, "node_label").1);
            let written: Vec<u32> = numbers(array(&xml, "connectivity").1).iter().map(|&i| labels[i as usize] as u32).collect();
            let e = m.element(7).unwrap();
            assert_eq!(written, e.nodes, "{kind:?}");
        }
        let ids: Vec<u8> = ElementKind::ALL.iter().map(|&k| cell_type(k)).collect();
        // rod2, rod3, beam2, beam3, tri3, tri6, quad4, quad8, tet4, tet10, wedge6, pyramid5, hex8, hex20, pyramid13
        assert_eq!(ids, [3, 21, 3, 21, 5, 22, 9, 23, 10, 24, 13, 14, 12, 25, 27]);
    }

    /// The points of the one cell as written, in VTK's order.
    fn cell_points(xml: &str) -> Vec<[f64; 3]> {
        let p = numbers(array(xml, "Points").1);
        numbers(array(xml, "connectivity").1).iter().map(|&i| [p[3 * i as usize], p[3 * i as usize + 1], p[3 * i as usize + 2]]).collect()
    }

    fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }
    fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    }
    fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }
    fn centre(p: &[[f64; 3]]) -> [f64; 3] {
        let n = p.len() as f64;
        [0, 1, 2].map(|k| p.iter().map(|q| q[k]).sum::<f64>() / n)
    }

    /// VTK's convention for each 3D cell, from its parametric coordinates: the base face's
    /// right-hand normal points to the rest of the cell (tetrahedron 0-1-2 to 3, hexahedron
    /// 0-1-2-3 to 4-7, wedge 0-1-2 to 3-5, pyramid 0-1-2-3 to 4). The signed measure is positive when the written cell
    /// follows it; VTK 9.7's vtkCellSizeFilter and vtkMeshQuality agree (a unit wedge written
    /// this way measures +0.5, reordered 0-2-1-3-5-4 it measures -0.5).
    #[test]
    fn solid_cells_have_positive_volume_in_vtk_convention() {
        for (kind, base, rest) in [
            (ElementKind::Tet4, 3, 3..4),
            (ElementKind::Tet10, 3, 3..4),
            (ElementKind::Hex8, 4, 4..8),
            (ElementKind::Hex20, 4, 4..8),
            (ElementKind::Wedge6, 3, 3..6),
            (ElementKind::Pyramid5, 4, 4..5),
        ] {
            let p = cell_points(&write_vtu(&one(kind), &[], &[], Encoding::Ascii).unwrap());
            let b = &p[..base];
            let n = cross(sub(b[1], b[0]), sub(b[2], b[0]));
            assert!(dot(n, sub(centre(&p[rest]), centre(b))) > 0.0, "{kind:?}");
        }
    }

    #[test]
    fn quadratic_mid_nodes_sit_on_the_vtk_edges() {
        // VTK's quadratic cells list the mid-edge points after the corners, edge by edge.
        let edges: [(ElementKind, &[(usize, usize)]); 4] = [
            (ElementKind::Tri6, &[(0, 1), (1, 2), (2, 0)]),
            (ElementKind::Quad8, &[(0, 1), (1, 2), (2, 3), (3, 0)]),
            (ElementKind::Tet10, &[(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]),
            (ElementKind::Hex20, &[(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]),
        ];
        for (kind, list) in edges {
            let p = cell_points(&write_vtu(&one(kind), &[], &[], Encoding::Ascii).unwrap());
            let corners = kind.corner_count();
            for (k, (a, b)) in list.iter().enumerate() {
                assert_eq!(p[corners + k], centre(&[p[*a], p[*b]]), "{kind:?} edge {k}");
            }
        }
        let p = cell_points(&write_vtu(&one(ElementKind::Rod3), &[], &[], Encoding::Ascii).unwrap());
        assert_eq!(p[2], centre(&[p[0], p[1]]));
    }

    #[test]
    fn fields_are_written_by_location_and_checked() {
        let m = one(ElementKind::Tet4);
        let f = |name: &str, location, components, values: Vec<f64>| Field { name: name.into(), location, components, values, integer: false };
        let fields = [
            f("displacement", Location::Point, 3, (0..12).map(f64::from).collect()),
            f("von_mises", Location::Point, 1, vec![0.1, f64::NAN, 3e-12, 1e300]),
            f("damage", Location::Cell, 1, vec![0.5]),
            Field { integer: true, ..f("has_result", Location::Point, 1, vec![1.0, 0.0, 1.0, 1.0]) },
        ];
        let xml = write_vtu(&m, &fields, &[("frequency", 12.5)], Encoding::Ascii).unwrap();
        balanced(&xml);
        let (tag, text) = array(&xml, "displacement");
        assert!(tag.contains("type=\"Float64\"") && tag.contains("NumberOfComponents=\"3\""), "{tag}");
        assert_eq!(numbers(text).len(), 12);
        assert_eq!(array(&xml, "von_mises").1, "0.1 0.0 3e-12 1e300", "shortest round trip; NaN as 0");
        assert!(array(&xml, "has_result").0.contains("Int32"));
        let cell = &xml[xml.find("<CellData>").unwrap()..xml.find("</CellData>").unwrap()];
        assert!(cell.contains("Name=\"damage\"") && !cell.contains("displacement"));
        let fd = &xml[xml.find("<FieldData>").unwrap()..xml.find("</FieldData>").unwrap()];
        assert!(fd.contains("Name=\"frequency\" NumberOfTuples=\"1\"") && fd.contains("12.5"), "{fd}");
        assert_eq!(xml, write_vtu(&m, &fields, &[("frequency", 12.5)], Encoding::Ascii).unwrap(), "deterministic");

        assert!(write_vtu(&m, &[f("short", Location::Point, 3, vec![1.0])], &[], Encoding::Ascii).is_err());
        assert!(write_vtu(&m, &[f("none", Location::Cell, 0, vec![])], &[], Encoding::Ascii).is_err());
        assert!(write_vtu(&m, &[f("a\"<b", Location::Cell, 1, vec![1.0])], &[], Encoding::Ascii).unwrap().contains("Name=\"a&quot;&lt;b\""));
    }

    #[test]
    fn base64_arrays_hold_the_byte_count_and_little_endian_values() {
        let mut out = String::new();
        base64(b"Man", &mut out);
        base64(b"Ma", &mut out);
        base64(b"M", &mut out);
        assert_eq!(out, "TWFuTWE=TQ==", "RFC 4648 examples");

        let m = one(ElementKind::Tet4);
        let xml = write_vtu(&m, &[], &[], Encoding::Base64).unwrap();
        balanced(&xml);
        let (tag, text) = array(&xml, "types");
        assert!(tag.contains("format=\"binary\""));
        // 8-byte count (1) and one byte (10): 9 bytes, 12 base64 characters.
        let mut expected = String::new();
        base64(&[1, 0, 0, 0, 0, 0, 0, 0, 10], &mut expected);
        assert_eq!(text, expected);
        assert_eq!(array(&xml, "Points").1.len(), (8 + 4 * 3 * 8usize).div_ceil(3) * 4);
    }

    #[test]
    fn a_collection_lists_each_file_and_time() {
        let text = pvd(&[(0.0, "out_0000.vtu"), (0.25, "out_0001.vtu")]);
        balanced(&text);
        assert!(text.contains("<DataSet timestep=\"0.0\" part=\"0\" file=\"out_0000.vtu\"/>"), "{text}");
        assert!(text.contains("timestep=\"0.25\""));
    }
}
