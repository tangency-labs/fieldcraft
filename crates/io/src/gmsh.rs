//! Clean-room MSH 4.1 import, from the Gmsh Reference Manual, sections 10.1 and 10.2:
//! <https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format>. No Gmsh implementation is used.
//!
//! **ASCII and binary.** Both hold the same records in the same order, so one cursor ([`Tokens`])
//! reads either and every check after it is shared. In a binary file an `int` has 4 bytes, a
//! `double` 8 and a `size_t` the 4 or 8 of the header's data size, in the byte order told by an
//! `int` of value 1 after the header; the physical names stay text. A binary section has no
//! length, so one that is not read cannot be stepped over: it is refused by name, where an ASCII
//! one is reported and ignored.
//!
//! Coordinates are unitless here. The caller supplies their length unit at its model boundary.
//! Boundary records select existing element sides; they never add an accidental shell layer.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::{ElementEdge, ElementFace, ElementKind, MAX_COORD, MAX_DEFINITIONS, MAX_ELEMENTS, MAX_LABEL, MAX_NODES, Model, Set};

use crate::{Error, Result};

pub mod write;

/// Largest file accepted, and longest individual line of text (including ignored sections).
pub const MAX_BYTES: u64 = 256 << 20;
const MAX_LINE: usize = 64 << 10;

/// Work and storage bounds, also usable by callers with a smaller resource budget.
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    pub nodes: usize,
    pub elements: usize,
    /// Global cap for physical memberships and for side matches, not a per-set allowance.
    pub members: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self { nodes: MAX_NODES, elements: MAX_ELEMENTS, members: MAX_ELEMENTS }
    }
}

/// How to treat surface records that do not belong to a volume element face.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Unmatched {
    #[default]
    Refuse,
    Shell,
}

/// A checked mesh and physical sets. Coordinates retain the file's unitless values.
#[derive(Debug)]
pub struct Imported {
    pub model: Model,
    /// The physical group each of the model's sets came from, by set name.
    pub groups: BTreeMap<String, PhysicalGroup>,
    pub skipped_sections: Vec<String>,
}

/// A physical group as the file identifies it: its tag is only unique within its dimension.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PhysicalGroup {
    pub dimension: u8,
    pub tag: u32,
    /// The file's own name for it, which an alias may have replaced.
    pub name: Option<String>,
}

/// Set names to use instead of the file's, by the group's dimension and tag.
pub type Aliases = BTreeMap<(u8, u32), String>;

/// Where in the file something is: a line of text (from 1), or a byte of a binary file (from 0).
#[derive(Clone, Copy, Debug)]
enum At {
    File,
    Line(usize),
    Byte(usize),
}

impl std::fmt::Display for At {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            At::File => Ok(()),
            At::Line(n) => write!(f, " line {n}"),
            At::Byte(n) => write!(f, " byte {n}"),
        }
    }
}

fn error(at: At, message: impl std::fmt::Display) -> Error {
    Error::Invalid(format!("MSH{at}: {message}"))
}

struct Lines<'a> {
    rest: &'a str,
    line: usize,
}

impl<'a> Lines<'a> {
    fn next(&mut self) -> Result<Option<(usize, &'a str)>> {
        if self.rest.is_empty() {
            return Ok(None);
        }
        let (line, rest) = self.rest.split_once('\n').unwrap_or((self.rest, ""));
        if line.len() > MAX_LINE {
            return Err(error(At::Line(self.line), format!("line exceeds {MAX_LINE} bytes")));
        }
        let number = self.line;
        self.line += 1;
        self.rest = rest;
        Ok(Some((number, line.trim())))
    }

    fn section(&mut self) -> Result<Option<(&'a str, Tokens<'a>)>> {
        while let Some((line, header)) = self.next()? {
            if header.is_empty() {
                continue;
            }
            let name = header.strip_prefix('$').filter(|n| !n.is_empty() && n.len() <= 128 && !n.starts_with("End"));
            let Some(name) = name else { return Err(error(At::Line(line), "expected a section header")) };
            let body = self.rest;
            let first = self.line;
            let end = format!("$End{name}");
            loop {
                let before = self.rest;
                let Some((_, text)) = self.next()? else { return Err(error(At::Line(line), format!("missing {end}"))) };
                if text == end {
                    let bytes = body.len() - before.len();
                    let text = body.get(..bytes).ok_or_else(|| error(At::Line(line), "invalid section boundary"))?;
                    return Ok(Some((name, Tokens::text(text, first))));
                }
            }
        }
        Ok(None)
    }
}

/// How wide an integer is in a binary file.
#[derive(Clone, Copy, Debug)]
enum Width {
    Int,
    Size,
}

/// What a cursor reads from.
enum Data<'a> {
    Text(&'a str),
    Binary { rest: &'a [u8], size: usize, big: bool },
}

/// A bounded, streaming cursor over a section's numbers. Counting once per section avoids rescanning
/// the suffix for each hostile count. No allocation is proportional to an unchecked count.
struct Tokens<'a> {
    data: Data<'a>,
    at: At,
    /// At most this many numbers are left: the words of a text, and of a binary file the 4-byte
    /// words (no number is shorter).
    remaining: usize,
}

impl<'a> Tokens<'a> {
    fn text(rest: &'a str, line: usize) -> Self {
        Self { data: Data::Text(rest), at: At::Line(line), remaining: rest.split_whitespace().count() }
    }

    /// The numbers from byte `start` of a file whose bytes from there are `rest`.
    fn binary(rest: &'a [u8], start: usize, size: usize, big: bool) -> Self {
        Self { data: Data::Binary { rest, size, big }, at: At::Byte(start), remaining: rest.len() / 4 }
    }

    /// The text past the white space before the next word.
    fn trimmed(&mut self) -> Result<&'a str> {
        let Data::Text(rest) = self.data else { return Err(error(self.at, "expected text")) };
        let trimmed = rest.trim_start();
        if let At::Line(line) = &mut self.at {
            *line += rest.get(..rest.len() - trimmed.len()).unwrap_or_default().bytes().filter(|&b| b == b'\n').count();
        }
        Ok(trimmed)
    }

    fn next(&mut self) -> Result<&'a str> {
        let trimmed = self.trimmed()?;
        if trimmed.is_empty() {
            return Err(error(self.at, "truncated section"));
        }
        let end = trimmed.find(char::is_whitespace).unwrap_or(trimmed.len());
        let token = trimmed.get(..end).ok_or_else(|| error(self.at, "invalid token"))?;
        if token.len() > 256 {
            return Err(error(self.at, "token exceeds 256 bytes"));
        }
        self.data = Data::Text(trimmed.get(end..).unwrap_or_default());
        self.remaining = self.remaining.saturating_sub(1);
        Ok(token)
    }

    /// The next `n` (at most 8) bytes of a binary file, the least significant first.
    fn bytes(&mut self, n: usize) -> Result<[u8; 8]> {
        let here = self.at;
        let truncated = || error(here, "truncated section");
        let Data::Binary { rest, big, .. } = &mut self.data else { return Err(truncated()) };
        let all = *rest;
        let (head, tail) = all.split_at_checked(n).ok_or_else(truncated)?;
        let mut out = [0; 8];
        for (i, byte) in head.iter().enumerate() {
            let place = if *big { n - 1 - i } else { i };
            if let Some(slot) = out.get_mut(place) {
                *slot = *byte;
            }
        }
        *rest = tail;
        self.remaining = tail.len() / 4;
        if let At::Byte(at) = &mut self.at {
            *at += n;
        }
        Ok(out)
    }

    fn integer<T: TryFrom<i128>>(&mut self, width: Width, what: &str) -> Result<T> {
        let size = match self.data {
            Data::Text(_) => None,
            Data::Binary { size, .. } => Some(size),
        };
        let value = match (size, width) {
            (None, _) => {
                let token = self.next()?;
                token.parse::<i128>().map_err(|_| error(self.at, format!("invalid {what} `{token}`")))?
            }
            (Some(_), Width::Int) => {
                let [a, b, c, d, ..] = self.bytes(4)?;
                i128::from(i32::from_le_bytes([a, b, c, d]))
            }
            (Some(size), Width::Size) => i128::from(u64::from_le_bytes(self.bytes(size)?)),
        };
        T::try_from(value).map_err(|_| error(self.at, format!("invalid {what} `{value}`")))
    }

    fn real(&mut self, what: &str) -> Result<f64> {
        if let Data::Binary { .. } = self.data {
            return Ok(f64::from_le_bytes(self.bytes(8)?));
        }
        let token = self.next()?;
        token.parse().map_err(|_| error(self.at, format!("invalid {what} `{token}`")))
    }

    /// A number of records of at least `tokens` numbers each.
    fn count(&mut self, what: &str, cap: usize, tokens: usize) -> Result<usize> {
        let n: usize = self.integer(Width::Size, what)?;
        if n > cap || n > self.remaining / tokens {
            return Err(error(self.at, format!("{what} {n} exceeds the limit or remaining input")));
        }
        Ok(n)
    }

    /// An entity's or a physical group's tag is an `int`, a node's or an element's a `size_t`.
    fn tag(&mut self, width: Width, what: &str) -> Result<u32> {
        let tag: u32 = self.integer(width, what)?;
        if !(1..=MAX_LABEL).contains(&tag) {
            return Err(error(self.at, format!("{what} {tag} is outside 1..={MAX_LABEL}")));
        }
        Ok(tag)
    }

    fn dimension(&mut self) -> Result<u8> {
        let d: u8 = self.integer(Width::Int, "entity dimension")?;
        if d > 3 {
            return Err(error(self.at, "entity dimension must be 0..=3"));
        }
        Ok(d)
    }

    fn coordinate(&mut self) -> Result<f64> {
        let n = self.real("coordinate")?;
        if !(n.abs() <= MAX_COORD) {
            return Err(error(self.at, format!("coordinate must be finite and within ±{MAX_COORD}")));
        }
        Ok(n)
    }

    fn name(&mut self) -> Result<&'a str> {
        let rest = self.trimmed()?;
        let quoted = rest.strip_prefix('"').ok_or_else(|| error(self.at, "expected a quoted physical name"))?;
        let end = quoted.find('"').filter(|&n| n <= 127).ok_or_else(|| error(self.at, "invalid physical name (at most 127 bytes)"))?;
        let name = quoted.get(..end).ok_or_else(|| error(self.at, "invalid physical name"))?;
        fieldcraft_model::check_name("physical group", name).map_err(|e| error(self.at, format!("physical name `{name}`: {e}")))?;
        self.data = Data::Text(quoted.get(end + 1..).unwrap_or_default());
        // A valid model name contains no whitespace: its quotes form one token.
        self.remaining = self.remaining.saturating_sub(1);
        Ok(name)
    }

    /// The end of the section's records. A binary section's `$End` line is checked by its reader,
    /// which only knows from here where it must be.
    fn done(&self) -> Result<()> {
        match self.data {
            Data::Text(rest) if !rest.trim().is_empty() => Err(error(self.at, "unexpected trailing section data")),
            _ => Ok(()),
        }
    }
}

#[derive(Debug)]
struct Record {
    entity: (u8, u32),
    kind: Option<ElementKind>,
    nodes: Vec<u32>,
    at: At,
}

struct Reader {
    model: Model,
    records: BTreeMap<u32, Record>,
    entities: BTreeMap<(u8, u32), Vec<u32>>,
    /// Validate after all sections: an Entities table may follow or extend earlier data.
    entity_refs: BTreeMap<(u8, u32), At>,
    has_entities: bool,
    names: BTreeMap<(u8, u32), String>,
    aliases: Aliases,
    limits: Limits,
    memberships: usize,
}

impl Reader {
    fn entities(&mut self, t: &mut Tokens<'_>) -> Result<()> {
        let mut counts = [0; 4];
        for count in &mut counts {
            *count = t.integer::<usize>(Width::Size, "entity count")?;
        }
        let total = counts.iter().try_fold(0usize, |sum, &n| sum.checked_add(n)).ok_or_else(|| error(t.at, "entity count overflow"))?;
        if total > self.limits.nodes.saturating_add(self.limits.elements).saturating_sub(self.entities.len()) || total > t.remaining / 5 {
            return Err(error(t.at, "entity counts exceed the limit or remaining input"));
        }
        for (d, &n) in counts.iter().enumerate() {
            for _ in 0..n {
                let tag = t.tag(Width::Int, "entity tag")?;
                for _ in 0..if d == 0 { 3 } else { 6 } {
                    t.coordinate()?;
                }
                let n = t.count("physical tag count", MAX_DEFINITIONS, 1)?;
                self.memberships = budget(self.memberships, n, self.limits.members, t.at)?;
                let mut physical = Vec::new();
                for _ in 0..n {
                    physical.push(t.tag(Width::Int, "physical tag")?);
                }
                physical.sort_unstable();
                physical.dedup();
                if d > 0 {
                    let n = t.count("bounding entity count", self.limits.elements, 1)?;
                    for _ in 0..n {
                        let signed: i64 = t.integer(Width::Int, "bounding entity tag")?;
                        if !(1..=u64::from(MAX_LABEL)).contains(&signed.unsigned_abs()) {
                            return Err(error(t.at, "invalid bounding entity tag"));
                        }
                    }
                }
                if self.entities.insert((d as u8, tag), physical).is_some() {
                    return Err(error(t.at, format!("duplicate entity tag {tag} in dimension {d}")));
                }
            }
        }
        t.done()
    }

    fn names(&mut self, t: &mut Tokens<'_>) -> Result<()> {
        let count = t.count("physical name count", MAX_DEFINITIONS.saturating_sub(self.names.len()), 3)?;
        for _ in 0..count {
            let d = t.dimension()?;
            let tag = t.tag(Width::Int, "physical tag")?;
            let name = t.name()?.to_string();
            if self.names.insert((d, tag), name).is_some() {
                return Err(error(t.at, format!("duplicate physical name for ({d}, {tag})")));
            }
        }
        t.done()
    }

    fn nodes(&mut self, t: &mut Tokens<'_>) -> Result<()> {
        let blocks = t.count("node block count", self.limits.nodes, 4)?;
        let count = t.count("node count", self.limits.nodes.saturating_sub(self.model.nodes().len()), 4)?;
        let min: u32 = t.integer(Width::Size, "minimum node tag")?;
        let max: u32 = t.integer(Width::Size, "maximum node tag")?;
        let (mut found, mut low, mut high) = (0, u32::MAX, 0);
        for _ in 0..blocks {
            let dim = t.dimension()?;
            let entity = t.tag(Width::Int, "node entity tag")?;
            self.note_entity(dim, entity, t.at)?;
            let parametric: u8 = t.integer(Width::Int, "parametric flag")?;
            if parametric > 1 {
                return Err(error(t.at, "parametric flag must be 0 or 1"));
            }
            let n = t.count("nodes in block", count.saturating_sub(found), 4 + usize::from(parametric * dim))?;
            let mut tags = Vec::new();
            for _ in 0..n {
                let tag = t.tag(Width::Size, "node tag")?;
                low = low.min(tag);
                high = high.max(tag);
                tags.push(tag);
            }
            for tag in tags {
                let xyz = [t.coordinate()?, t.coordinate()?, t.coordinate()?];
                for _ in 0..parametric * dim {
                    t.coordinate()?;
                }
                if self.model.node(tag).is_some() {
                    return Err(error(t.at, format!("duplicate node tag {tag}")));
                }
                self.model.set_node(tag, xyz).map_err(|e| error(t.at, e))?;
            }
            found += n;
        }
        totals(t, "nodes", count, found, min, max, low, high)
    }

    fn note_entity(&mut self, d: u8, tag: u32, at: At) -> Result<()> {
        if !self.entity_refs.contains_key(&(d, tag)) && self.entity_refs.len() >= self.limits.nodes.saturating_add(self.limits.elements) {
            return Err(error(at, "entity reference count exceeds limit"));
        }
        self.entity_refs.entry((d, tag)).or_insert(at);
        Ok(())
    }

    fn elements(&mut self, t: &mut Tokens<'_>) -> Result<()> {
        let blocks = t.count("element block count", self.limits.elements, 4)?;
        let count = t.count("element count", self.limits.elements.saturating_sub(self.records.len()), 2)?;
        let min: u32 = t.integer(Width::Size, "minimum element tag")?;
        let max: u32 = t.integer(Width::Size, "maximum element tag")?;
        let (mut found, mut low, mut high) = (0, u32::MAX, 0);
        for _ in 0..blocks {
            let dim = t.dimension()?;
            let entity = t.tag(Width::Int, "element entity tag")?;
            self.note_entity(dim, entity, t.at)?;
            let code: u32 = t.integer(Width::Int, "element type")?;
            let kind = kind(code).map_err(|name| error(t.at, format!("unsupported element type {code} ({name})")))?;
            if kind.map_or(0, ElementKind::dimension) != dim {
                return Err(error(t.at, format!("element type {code} does not have entity dimension {dim}")));
            }
            let nodes = kind.map_or(1, ElementKind::node_count);
            let n = t.count("elements in block", count.saturating_sub(found), 1 + nodes)?;
            for _ in 0..n {
                let tag = t.tag(Width::Size, "element tag")?;
                low = low.min(tag);
                high = high.max(tag);
                let mut connectivity = Vec::new();
                for _ in 0..nodes {
                    let node = t.tag(Width::Size, "element node tag")?;
                    if self.model.node(node).is_none() {
                        return Err(error(t.at, format!("element {tag}: missing node {node}")));
                    }
                    if connectivity.contains(&node) {
                        return Err(error(t.at, format!("element {tag}: duplicate node {node}")));
                    }
                    connectivity.push(node);
                }
                // Derived from the manual's reference-edge figures: FC edge order, then Gmsh
                // midpoint index. Corners retain the same positive reference orientation.
                let permutation: &[usize] = match code {
                    11 => &[0, 1, 2, 3, 4, 5, 6, 7, 9, 8],
                    17 => &[0, 1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 9, 16, 18, 19, 17, 10, 12, 14, 15],
                    _ => &[],
                };
                if !permutation.is_empty() {
                    connectivity = permutation
                        .iter()
                        .map(|&i| connectivity.get(i).copied().ok_or_else(|| error(t.at, "short connectivity")))
                        .collect::<Result<_>>()?;
                }
                let record = Record { entity: (dim, entity), kind, nodes: connectivity, at: t.at };
                if self.records.insert(tag, record).is_some() {
                    return Err(error(t.at, format!("duplicate element tag {tag}")));
                }
            }
            found += n;
        }
        totals(t, "elements", count, found, min, max, low, high)
    }

    fn finish(mut self, unmatched: Unmatched, skipped_sections: Vec<String>) -> Result<Imported> {
        if self.has_entities {
            for (&(dim, tag), &at) in &self.entity_refs {
                if !self.entities.contains_key(&(dim, tag)) {
                    return Err(error(at, format!("missing entity ({dim}, {tag})")));
                }
            }
        }
        let dimension = self.records.values().map(|r| r.entity.0).max().unwrap_or(0);
        if dimension == 0 {
            return Err(error(At::File, "mesh needs line, surface or volume elements"));
        }
        // Index only the requested corner tuples, rather than materializing every volume side.
        let mut faces: BTreeMap<Vec<u32>, Vec<ElementFace>> =
            self.records.values().filter(|r| r.entity.0 == 2 && dimension == 3).map(|r| (corners(r), Vec::new())).collect();
        let mut edges: BTreeMap<Vec<u32>, Vec<ElementEdge>> =
            self.records.values().filter(|r| r.entity.0 == 1 && dimension > 1).map(|r| (corners(r), Vec::new())).collect();
        let mut side_matches = 0;
        for (&label, r) in &self.records {
            if r.entity.0 != dimension || dimension != 3 {
                continue;
            }
            if let Some(kind) = r.kind {
                for (i, face) in kind.faces().iter().enumerate() {
                    // Quadratic faces list their corners first, then the same number of mids.
                    let n = if kind.is_quadratic() { face.len() / 2 } else { face.len() };
                    let key = side_key(&r.nodes, face.get(..n).unwrap_or_default(), r.at)?;
                    if let Some(matches) = faces.get_mut(&key) {
                        side_matches = budget(side_matches, 1, self.limits.members, r.at)?;
                        matches.push(ElementFace { element: label, face: (i + 1) as u8 });
                    }
                }
            }
        }
        let mut kept = BTreeSet::new();
        for (&label, r) in &self.records {
            if r.entity.0 == dimension {
                kept.insert(label);
            } else if r.entity.0 == 2 && faces.get(&corners(r)).is_none_or(Vec::is_empty) {
                if unmatched != Unmatched::Shell {
                    return Err(error(
                        r.at,
                        format!("surface element {label} matches no volume face; use unmatched: shell only to keep an intentional shell"),
                    ));
                }
                kept.insert(label);
            }
        }
        for &label in &kept {
            let r = self.records.get(&label).ok_or_else(|| error(At::File, "missing retained element"))?;
            if let Some(kind) = r.kind {
                if kind.dimension() >= 2 {
                    for (i, edge) in kind.edges().iter().enumerate() {
                        let key = side_key(&r.nodes, edge.get(..2).unwrap_or_default(), r.at)?;
                        if let Some(matches) = edges.get_mut(&key) {
                            side_matches = budget(side_matches, 1, self.limits.members, r.at)?;
                            matches.push(ElementEdge { element: label, edge: (i + 1) as u8 });
                        }
                    }
                }
                self.model.set_element(label, kind, r.nodes.clone()).map_err(|e| error(r.at, e))?;
            }
        }
        let mut groups: BTreeMap<(u8, u32), Set> = BTreeMap::new();
        for (&label, r) in &self.records {
            let physical = self.entities.get(&r.entity).map(Vec::as_slice).unwrap_or_default();
            if r.kind.is_none() && physical.is_empty() {
                return Err(error(r.at, format!("point element {label} needs a 0-dimensional physical group")));
            }
            if r.entity.0 == 1 && dimension > 1 && edges.get(&corners(r)).is_none_or(Vec::is_empty) {
                return Err(error(r.at, format!("curve element {label} matches no element edge")));
            }
            for &tag in physical {
                if !groups.contains_key(&(r.entity.0, tag)) && groups.len() >= MAX_DEFINITIONS {
                    return Err(error(r.at, "too many physical groups"));
                }
                let set = groups.entry((r.entity.0, tag)).or_default();
                if kept.contains(&label) {
                    self.memberships = budget(self.memberships, 1, self.limits.members, r.at)?;
                    set.elements.push(label);
                } else if r.entity.0 == 2 {
                    let matches = faces.get(&corners(r)).map(Vec::as_slice).unwrap_or_default();
                    self.memberships = budget(self.memberships, matches.len(), self.limits.members, r.at)?;
                    set.faces.extend_from_slice(matches);
                } else if r.entity.0 == 1 {
                    let matches = edges.get(&corners(r)).map(Vec::as_slice).unwrap_or_default();
                    self.memberships = budget(self.memberships, matches.len(), self.limits.members, r.at)?;
                    set.edges.extend_from_slice(matches);
                } else {
                    self.memberships = budget(self.memberships, r.nodes.len(), self.limits.members, r.at)?;
                    set.nodes.extend_from_slice(&r.nodes);
                }
            }
        }
        if let Some((dim, tag)) = self.aliases.keys().find(|key| !groups.contains_key(key)) {
            return Err(error(At::File, format!("an alias names physical group ({dim}, {tag}), which has no elements in the file")));
        }
        let mut sources = BTreeMap::<String, PhysicalGroup>::new();
        for ((dim, tag), set) in groups {
            let file_name = self.names.remove(&(dim, tag));
            let name = self.aliases.remove(&(dim, tag)).or_else(|| file_name.clone()).unwrap_or_else(|| format!("physical_{dim}_{tag}"));
            if let Some(other) = sources.get(&name) {
                return Err(error(
                    At::File,
                    format!(
                        "physical groups ({}, {}) and ({dim}, {tag}) would both be set `{name}`; give one of them an alias",
                        other.dimension, other.tag
                    ),
                ));
            }
            self.model.add_set(&name, set).map_err(|e| error(At::File, format!("physical group ({dim}, {tag}) `{name}`: {e}")))?;
            sources.insert(name, PhysicalGroup { dimension: dim, tag, name: file_name });
        }
        Ok(Imported { model: self.model, groups: sources, skipped_sections })
    }
}

fn corners(r: &Record) -> Vec<u32> {
    let n = r.kind.map_or(1, ElementKind::corner_count);
    let mut key = r.nodes.get(..n).unwrap_or_default().to_vec();
    key.sort_unstable();
    key
}

fn side_key(nodes: &[u32], side: &[usize], at: At) -> Result<Vec<u32>> {
    let mut key = side.iter().map(|&i| nodes.get(i).copied().ok_or_else(|| error(at, "short element side"))).collect::<Result<Vec<_>>>()?;
    key.sort_unstable();
    Ok(key)
}

fn budget(used: usize, n: usize, cap: usize, at: At) -> Result<usize> {
    used.checked_add(n).filter(|&sum| sum <= cap).ok_or_else(|| error(at, "physical membership/side count exceeds limit"))
}

#[allow(clippy::too_many_arguments)]
fn totals(t: &Tokens<'_>, what: &str, count: usize, found: usize, min: u32, max: u32, low: u32, high: u32) -> Result<()> {
    if found != count || (count > 0 && (min != low || max != high)) || (count == 0 && (min != 0 || max != 0)) {
        return Err(error(t.at, format!("{what} count or min/max tags do not match the records")));
    }
    t.done()
}

fn kind(code: u32) -> std::result::Result<Option<ElementKind>, &'static str> {
    Ok(Some(match code {
        1 => ElementKind::Rod2,
        8 => ElementKind::Rod3,
        2 => ElementKind::Tri3,
        9 => ElementKind::Tri6,
        3 => ElementKind::Quad4,
        16 => ElementKind::Quad8,
        4 => ElementKind::Tet4,
        11 => ElementKind::Tet10,
        6 => ElementKind::Wedge6,
        5 => ElementKind::Hex8,
        17 => ElementKind::Hex20,
        15 => return Ok(None),
        7 => return Err("5-node pyramid"),
        10 => return Err("9-node quadrangle"),
        12 => return Err("27-node hexahedron"),
        13 => return Err("18-node prism"),
        14 => return Err("14-node pyramid"),
        18 => return Err("15-node prism"),
        19 => return Err("13-node pyramid"),
        20 => return Err("9-node third-order incomplete triangle"),
        21 => return Err("10-node third-order triangle"),
        22 => return Err("12-node fourth-order incomplete triangle"),
        23 => return Err("15-node fourth-order triangle"),
        24 => return Err("15-node fifth-order incomplete triangle"),
        25 => return Err("21-node fifth-order triangle"),
        26 => return Err("4-node third-order line"),
        27 => return Err("5-node fourth-order line"),
        28 => return Err("6-node fifth-order line"),
        29 => return Err("20-node third-order tetrahedron"),
        30 => return Err("35-node fourth-order tetrahedron"),
        31 => return Err("56-node fifth-order tetrahedron"),
        92 => return Err("64-node third-order hexahedron"),
        93 => return Err("125-node fourth-order hexahedron"),
        _ => return Err("unknown or higher-order element"),
    }))
}

/// The sections of a binary file, one after another.
struct Sections<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Sections<'a> {
    fn rest(&self) -> &'a [u8] {
        self.bytes.get(self.at..).unwrap_or_default()
    }

    /// The next line of text, which may end the file.
    fn line(&mut self) -> Result<&'a str> {
        let here = At::Byte(self.at);
        let line = self.rest().split(|b| *b == b'\n').next().unwrap_or_default();
        if line.len() > 256 {
            return Err(error(here, "expected a line of text"));
        }
        self.at = self.bytes.len().min(self.at + line.len() + 1);
        std::str::from_utf8(line).map(str::trim).map_err(|_| error(here, "expected a line of text"))
    }

    fn skip_space(&mut self) {
        self.at += self.rest().iter().take_while(|b| b.is_ascii_whitespace()).count();
    }

    /// The name of the next section; `None` at the end of the file.
    fn header(&mut self) -> Result<Option<&'a str>> {
        self.skip_space();
        if self.rest().is_empty() {
            return Ok(None);
        }
        let here = At::Byte(self.at);
        let name = self.line()?.strip_prefix('$').filter(|n| !n.is_empty() && !n.starts_with("End"));
        name.map(Some).ok_or_else(|| error(here, "expected a section header"))
    }

    /// Step over the line that ends section `name`, which must be next.
    fn end(&mut self, name: &str) -> Result<()> {
        self.skip_space();
        let here = At::Byte(self.at);
        let ends = self.line().is_ok_and(|l| l.strip_prefix("$End") == Some(name));
        if ends { Ok(()) } else { Err(error(here, format!("expected $End{name} after the section's records"))) }
    }

    /// The text of section `name` up to its end line.
    fn text(&mut self, name: &str) -> Result<Tokens<'a>> {
        let here = self.at;
        let end = format!("$End{name}");
        let rest = self.rest();
        let length = rest.windows(end.len()).position(|w| w == end.as_bytes()).ok_or_else(|| error(At::Byte(here), format!("missing {end}")))?;
        let text = rest.get(..length).and_then(|t| std::str::from_utf8(t).ok()).ok_or_else(|| error(At::Byte(here), "expected text"))?;
        // The text's lines keep the same limit as an ASCII file's.
        if text.split('\n').any(|l| l.len() > MAX_LINE) {
            return Err(error(At::Byte(here), format!("line exceeds {MAX_LINE} bytes")));
        }
        self.at += length;
        // Its place is the section's: the lines of a binary file cannot be counted.
        Ok(Tokens { at: At::Byte(here), ..Tokens::text(text, 0) })
    }
}

/// The version and data size of a `$MeshFormat` whose file type must be `mode`.
fn format(t: &mut Tokens<'_>, mode: u8) -> Result<usize> {
    let version = t.next()?;
    if version != "4.1" {
        return Err(error(t.at, format!("MSH version {version} not supported; expected 4.1")));
    }
    if t.integer::<u8>(Width::Int, "file type")? != mode {
        return Err(error(t.at, "MSH file type must be 0 (ASCII) or 1 (binary)"));
    }
    let size: usize = t.integer(Width::Int, "data size")?;
    if ![4, 8].contains(&size) {
        return Err(error(t.at, "MSH data size must be 4 or 8"));
    }
    t.done()?;
    Ok(size)
}

/// Read an MSH 4.1 file, ASCII or binary. Every bound is intersected with the model's own caps. All
/// validation happens on a new model: refusal cannot mutate the caller's model. Unsupported metadata
/// is reported by section name; no periodic or partition semantics are guessed.
pub fn read_msh(file: impl AsRef<[u8]>, limits: Limits, unmatched: Unmatched) -> Result<Imported> {
    read_msh_as(file, limits, unmatched, Aliases::new())
}

/// [`read_msh`], naming the groups in `aliases` as it says. The format lets a surface and a volume
/// group share a name, which two sets of a model cannot. An alias for a group the file does not
/// have is refused.
pub fn read_msh_as(file: impl AsRef<[u8]>, limits: Limits, unmatched: Unmatched, aliases: Aliases) -> Result<Imported> {
    let bytes = file.as_ref();
    if bytes.len() as u64 > MAX_BYTES {
        return Err(Error::Limit("MSH file exceeds 256 MiB".into()));
    }
    let limits =
        Limits { nodes: limits.nodes.min(MAX_NODES), elements: limits.elements.min(MAX_ELEMENTS), members: limits.members.min(MAX_ELEMENTS) };
    let reader = Reader {
        model: Model::default(),
        records: BTreeMap::new(),
        entities: BTreeMap::new(),
        entity_refs: BTreeMap::new(),
        has_entities: false,
        names: BTreeMap::new(),
        aliases,
        limits,
        memberships: 0,
    };
    // The header is text in both. A binary body need not be, so its type is looked at first.
    let mut header = bytes.split(u8::is_ascii_whitespace).filter(|w| !w.is_empty());
    // The file type is an ASCII integer, so `01` and `+1` are binary too, as `format` reads them.
    let is_header = header.next() == Some(b"$MeshFormat".as_slice());
    let file_type = header.nth(1).and_then(|t| std::str::from_utf8(t).ok()).and_then(|t| t.parse::<u8>().ok());
    if is_header && file_type == Some(1) {
        return read_binary(bytes, reader, unmatched);
    }
    let text = std::str::from_utf8(bytes).map_err(|_| error(At::File, "an ASCII MSH file must be valid UTF-8 text"))?;
    read_ascii(text, reader, unmatched)
}

fn read_binary(bytes: &[u8], mut reader: Reader, unmatched: Unmatched) -> Result<Imported> {
    let mut sections = Sections { bytes, at: 0 };
    if sections.header()? != Some("MeshFormat") {
        return Err(error(At::File, "missing $MeshFormat"));
    }
    let here = At::Byte(sections.at);
    let size = format(&mut Tokens { at: here, ..Tokens::text(sections.line()?, 0) }, 1)?;
    let marker = sections.rest().get(..4).ok_or_else(|| error(At::Byte(sections.at), "truncated section"))?;
    let big = if marker == 1i32.to_le_bytes() {
        false
    } else if marker == 1i32.to_be_bytes() {
        true
    } else {
        return Err(error(At::Byte(sections.at), "the byte-order marker after the header must be the integer 1"));
    };
    sections.at += 4;
    sections.end("MeshFormat")?;
    let mut seen = BTreeSet::new();
    while let Some(name) = sections.header()? {
        let here = At::Byte(sections.at);
        seen.insert(name);
        if name == "PhysicalNames" {
            reader.names(&mut sections.text(name)?)?;
        } else {
            let mut t = Tokens::binary(sections.rest(), sections.at, size, big);
            match name {
                "Entities" => {
                    reader.has_entities = true;
                    reader.entities(&mut t)?;
                }
                "Nodes" => reader.nodes(&mut t)?,
                "Elements" => reader.elements(&mut t)?,
                "MeshFormat" => return Err(error(here, "repeated $MeshFormat")),
                "PartitionedEntities" => return Err(error(here, "partitioned MSH not supported yet")),
                _ => {
                    return Err(error(
                        here,
                        format!("section ${name} is not read, and a binary file does not say where it ends; save the mesh without it, or as ASCII"),
                    ));
                }
            }
            if let Data::Binary { rest, .. } = t.data {
                sections.at = bytes.len() - rest.len();
            }
        }
        sections.end(name)?;
    }
    if !seen.contains("Nodes") || !seen.contains("Elements") {
        return Err(error(At::File, "missing $Nodes or $Elements"));
    }
    reader.finish(unmatched, Vec::new())
}

fn read_ascii(text: &str, mut reader: Reader, unmatched: Unmatched) -> Result<Imported> {
    let mut lines = Lines { rest: text, line: 1 };
    let Some(("MeshFormat", mut header)) = lines.section()? else { return Err(error(At::Line(1), "missing $MeshFormat")) };
    format(&mut header, 0)?;
    let mut seen = BTreeSet::new();
    let mut skipped = BTreeSet::new();
    while let Some((name, mut tokens)) = lines.section()? {
        seen.insert(name);
        match name {
            "MeshFormat" => return Err(error(tokens.at, "repeated $MeshFormat")),
            "Entities" => {
                reader.has_entities = true;
                reader.entities(&mut tokens)?;
            }
            "PhysicalNames" => reader.names(&mut tokens)?,
            "Nodes" => reader.nodes(&mut tokens)?,
            "Elements" => reader.elements(&mut tokens)?,
            "PartitionedEntities" => return Err(error(tokens.at, "partitioned MSH not supported yet")),
            _ => {
                if skipped.len() >= MAX_DEFINITIONS {
                    return Err(error(tokens.at, "too many ignored section names"));
                }
                skipped.insert(name.to_string());
            }
        }
    }
    if !seen.contains("Nodes") || !seen.contains("Elements") {
        return Err(error(At::Line(1), "missing $Nodes or $Elements"));
    }
    reader.finish(unmatched, skipped.into_iter().collect())
}

#[cfg(test)]
mod tests;
