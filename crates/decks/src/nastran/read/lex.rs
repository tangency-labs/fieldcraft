//! Bulk data entries out of text: the three field formats, continuations, comments and numbers.
//!
//! A line holds a name field and eight data fields of eight columns (small), four of sixteen when
//! the name carries a `*` (large), or the same fields separated by commas (free); its tenth field
//! may hold a marker that the continuation repeats. A continuation's name field is blank or starts
//! with `+` or `*`. The data fields of an entry are one stream, the same in every format: a line
//! always fills its eight (or four) places, so the formats may be mixed inside an entry.

use std::borrow::Cow;

use fieldcraft_model::progress;

use super::error;
use crate::Result;

/// Data fields of a small or free line, and of a large one.
const SMALL_FIELDS: usize = 8;
const LARGE_FIELDS: usize = 4;
/// Columns of a small field (the name's too) and of a large one, and where the tenth field starts.
const SMALL: usize = 8;
const LARGE: usize = 16;
const MARKER: usize = 72;

/// A bulk data entry: its name in capitals, without the `*`, and its data fields, trimmed.
#[derive(Debug, Clone)]
pub(super) struct Entry<'a> {
    pub name: Cow<'a, str>,
    /// Its first line, counted from 1.
    pub line: usize,
    pub fields: Vec<&'a str>,
    /// Its other lines, each with the field it starts at.
    more: Vec<(usize, usize)>,
}

/// `s` in capitals.
pub(super) fn upper(s: &str) -> Cow<'_, str> {
    if s.bytes().any(|b| b.is_ascii_lowercase()) { Cow::Owned(s.to_ascii_uppercase()) } else { Cow::Borrowed(s) }
}

/// A real number: `7.85-9`, `7.85E-9` and `7.85D-9` are the same.
pub(super) fn real(s: &str) -> Option<f64> {
    if !s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'.' | b'+' | b'-' | b'E' | b'e' | b'D' | b'd')) {
        return None;
    }
    let plain = s.replace(['d', 'D', 'e'], "E");
    let split = plain.char_indices().skip(1).find(|&(i, c)| matches!(c, '+' | '-') && !plain.get(..i).is_some_and(|b| b.ends_with('E')));
    let value: f64 = match split {
        Some((i, _)) if !plain.contains('E') => format!("{}E{}", plain.get(..i)?, plain.get(i..)?).parse().ok()?,
        _ => plain.parse().ok()?,
    };
    value.is_finite().then_some(value)
}

impl<'a> Entry<'a> {
    /// Data field `i` of the stream, counted from 0; blank past its end.
    pub fn text(&self, i: usize) -> &'a str {
        self.fields.get(i).copied().unwrap_or("")
    }

    pub fn is_blank(&self, i: usize) -> bool {
        self.text(i).is_empty()
    }

    /// Whether every field from `i` on is blank.
    pub fn ends_at(&self, i: usize) -> bool {
        self.fields.iter().skip(i).all(|f| f.is_empty())
    }

    pub fn is(&self, i: usize, word: &str) -> bool {
        self.text(i).eq_ignore_ascii_case(word)
    }

    /// The number of fields up to the last one that is not blank.
    pub fn len(&self) -> usize {
        self.fields.iter().rposition(|f| !f.is_empty()).map_or(0, |i| i + 1)
    }

    /// The line field `i` is on.
    fn line_of(&self, i: usize) -> usize {
        self.more.iter().rev().find(|(first, _)| *first <= i).map_or(self.line, |m| m.1)
    }

    fn wrong(&self, i: usize, what: &str) -> crate::Error {
        let shown: String = self.text(i).chars().take(LARGE).collect();
        error(self.line_of(i), format!("{}: field {} is `{shown}`, not {what}", self.name, i + 2))
    }

    pub fn int(&self, i: usize) -> Result<Option<i64>> {
        if self.is_blank(i) {
            return Ok(None);
        }
        self.text(i).parse().map(Some).map_err(|_| self.wrong(i, "a whole number"))
    }

    /// A label or set number from 1 up; `None` when blank or 0.
    pub fn id(&self, i: usize) -> Result<Option<u32>> {
        match self.int(i)? {
            None | Some(0) => Ok(None),
            Some(v) => u32::try_from(v)
                .ok()
                .filter(|v| *v <= fieldcraft_model::MAX_LABEL)
                .map(Some)
                .ok_or_else(|| self.wrong(i, &format!("a number from 1 to {}", fieldcraft_model::MAX_LABEL))),
        }
    }

    pub fn need_id(&self, i: usize) -> Result<u32> {
        self.id(i)?.ok_or_else(|| self.wrong(i, "a number from 1 up"))
    }

    pub fn real(&self, i: usize) -> Result<Option<f64>> {
        if self.is_blank(i) {
            return Ok(None);
        }
        real(self.text(i)).map(Some).ok_or_else(|| self.wrong(i, "a number"))
    }

    pub fn real_or(&self, i: usize, default: f64) -> Result<f64> {
        Ok(self.real(i)?.unwrap_or(default))
    }

    pub fn need_real(&self, i: usize) -> Result<f64> {
        self.real(i)?.ok_or_else(|| self.wrong(i, "a number"))
    }

    pub fn vector(&self, i: usize) -> Result<[f64; 3]> {
        Ok([self.real_or(i, 0.0)?, self.real_or(i + 1, 0.0)?, self.real_or(i + 2, 0.0)?])
    }

    /// Components (`123456`) as bits, 1 the first.
    pub fn components(&self, i: usize) -> Result<u8> {
        let mut bits = 0u8;
        for b in self.text(i).bytes() {
            match b {
                b'1'..=b'6' => bits |= 1 << (b - b'1'),
                _ => return Err(self.wrong(i, "a list of the components 1 to 6")),
            }
        }
        if bits == 0 { Err(self.wrong(i, "a list of the components 1 to 6")) } else { Ok(bits) }
    }

    /// The labels from field `i` on, `a THRU b` standing for all of a to b, at most `limit`.
    pub fn labels(&self, i: usize, limit: usize) -> Result<Vec<u32>> {
        let mut out: Vec<u32> = Vec::new();
        let mut at = i;
        let end = self.len();
        while at < end {
            if self.is_blank(at) {
                at += 1;
                continue;
            }
            let a = self.need_id(at)?;
            let line = self.line_of(at);
            let (last, used) = if self.is(at + 1, "THRU") { (self.need_id(at + 2)?, 3) } else { (a, 1) };
            at += used;
            if last < a {
                return Err(error(line, format!("{}: {a} THRU {last} runs backwards", self.name)));
            }
            if out.len().saturating_add((last - a) as usize) >= limit {
                return Err(error(line, format!("{}: more than {limit} labels", self.name)));
            }
            out.extend(a..=last);
        }
        Ok(out)
    }
}

/// One line's fields.
struct Line<'a> {
    head: &'a str,
    data: Vec<&'a str>,
    marker: &'a str,
    large: bool,
}

fn split(text: &str, number: usize) -> Result<Line<'_>> {
    let column = |a: usize, b: usize| text.get(a.min(text.len())..b.min(text.len())).unwrap_or("").trim();
    if text.contains(',') {
        let mut parts = text.split(',').map(str::trim);
        let head = parts.next().unwrap_or("");
        let large = head.contains('*');
        let count = if large { LARGE_FIELDS } else { SMALL_FIELDS };
        let mut data: Vec<&str> = parts.by_ref().take(count).collect();
        data.resize(count, "");
        let marker = parts.next().unwrap_or("");
        if parts.any(|p| !p.is_empty()) {
            return Err(error(number, format!("more than {count} data fields on a line; continue the entry on the next line")));
        }
        return Ok(Line { head, data, marker, large });
    }
    let head = column(0, SMALL);
    let large = head.contains('*');
    let (count, width) = if large { (LARGE_FIELDS, LARGE) } else { (SMALL_FIELDS, SMALL) };
    let data = (0..count).map(|k| column(SMALL + k * width, SMALL + (k + 1) * width)).collect();
    Ok(Line { head, data, marker: column(MARKER, MARKER + SMALL), large })
}

/// Most data fields a deck's entries keep: continuation lines add eight each, blank or not, and the
/// model's limits only apply once the entries are read.
const MAX_FIELDS: usize = 1 << 26;

/// The entries of the bulk data `lines` (numbered from 1), up to `ENDDATA`.
pub(super) fn entries<'a>(lines: impl Iterator<Item = (usize, &'a str)>) -> Result<Vec<Entry<'a>>> {
    let mut out: Vec<Entry<'a>> = Vec::new();
    let mut asked = "";
    let mut fields = 0usize;
    for (count, (number, whole)) in lines.enumerate() {
        if count.is_multiple_of(1024) {
            progress::check()?;
        }
        let text = whole.split('$').next().unwrap_or("").trim_end();
        if text.trim().is_empty() {
            continue;
        }
        if !text.is_ascii() {
            return Err(error(number, "a data line has characters outside ASCII"));
        }
        // The file name of an INCLUDE is no list of fields, and may be longer than one.
        if text.trim_start().get(..7).is_some_and(|w| w.eq_ignore_ascii_case("INCLUDE")) {
            out.push(Entry { name: Cow::Borrowed("INCLUDE"), line: number, fields: Vec::new(), more: Vec::new() });
            asked = "";
            continue;
        }
        let line = split(text, number)?;
        // A short line is padded to its full count, so this bounds what is kept.
        fields = fields.saturating_add(SMALL_FIELDS);
        if fields > MAX_FIELDS {
            return Err(error(number, format!("the deck holds more than {MAX_FIELDS} data fields")));
        }
        let word = line.head.trim_matches('*').trim();
        if line.head.is_empty() || line.head.starts_with(['+', '*']) {
            let Some(entry) = out.last_mut().filter(|e| e.name != "INCLUDE") else {
                return Err(error(number, "a continuation line with no entry before it"));
            };
            let given = word.trim_start_matches('+').trim();
            let asked_for = asked.trim_start_matches(['+', '*']).trim();
            if !given.is_empty() && !asked_for.is_empty() && !given.eq_ignore_ascii_case(asked_for) {
                return Err(error(
                    number,
                    format!("the line before asks for the continuation `{asked_for}`, not `{given}`; put an entry's lines in order"),
                ));
            }
            // Every line starts at a full small line (or half of one, for a large line).
            let step = if line.large { LARGE_FIELDS } else { SMALL_FIELDS };
            entry.fields.resize(entry.fields.len().next_multiple_of(step), "");
            entry.more.push((entry.fields.len(), number));
            entry.fields.extend(line.data);
        } else {
            if word.eq_ignore_ascii_case("ENDDATA") {
                break;
            }
            out.push(Entry { name: upper(word), line: number, fields: line.data, more: Vec::new() });
        }
        asked = line.marker;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &str) -> Vec<Entry<'_>> {
        entries((1usize..).zip(text.lines())).unwrap()
    }

    #[test]
    fn numbers_come_without_their_letter() {
        for (text, value) in
            [("7.85-9", 7.85e-9), ("7.85E-9", 7.85e-9), ("-1.5d+3", -1500.0), (".5", 0.5), ("-2.+2", -200.0), ("70000.", 7e4), ("1", 1.0)]
        {
            assert_eq!(real(text), Some(value), "{text}");
        }
        for text in ["", "NAN", "inf", "1.0.0", "1.-", "--1.", "1.E", "1.+400", "ten"] {
            assert_eq!(real(text), None, "{text}");
        }
    }

    #[test]
    fn the_three_formats_give_the_same_stream() {
        let small = "CHEXA          7       3       1       2       3       4       5       6+H\n+H             7       8\n";
        let free = "chexa,7,3,1,2,3,4,5,6,+H\n+H,7,8 $ the last two\n";
        let large = "CHEXA*                 7               3               1               2\n*                      3               4               5               6\n*                      7               8\n";
        let want = ["7", "3", "1", "2", "3", "4", "5", "6", "7", "8"];
        for text in [small, free, large] {
            let e = read(text);
            assert_eq!((e.len(), e[0].name.as_ref(), e[0].line, e[0].len()), (1, "CHEXA", 1, 10), "{text}");
            assert_eq!(&e[0].fields[..10], &want, "{text}");
        }
        // One large line, then a small one: the small line starts at the ninth field.
        let e = read("GRID*                  1                              1.              2.\n,3.\n");
        assert_eq!((e[0].text(3), e[0].text(4), e[0].text(8)), ("2.", "", "3."));
    }

    #[test]
    fn labels_run_through_a_range() {
        let e = read("SPC1,1,123,4,THRU,7\nSPC1,1,123,9,THRU,2\nSPC1,1,123,1,THRU,99999999\nSPC1,1,123,5,3\n");
        assert_eq!(e[0].labels(2, 100).unwrap(), [4, 5, 6, 7]);
        assert!(e[1].labels(2, 100).is_err());
        assert!(e[2].labels(2, 100).is_err());
        assert_eq!(e[3].labels(2, 100).unwrap(), [5, 3]);
        assert_eq!(e[0].components(1).unwrap(), 0b111);
    }

    #[test]
    fn broken_lines_name_themselves() {
        for (text, line) in [("+,1,2\n", 1), ("GRID,1,,0.,0.,0.,,,,+A\n+B,1\n", 2), ("GRID,1,2,3,4,5,6,7,8,9,10\n", 1), ("$\nGRID,é\n", 2)] {
            let e = entries((1usize..).zip(text.lines())).unwrap_err();
            assert!(matches!(e, crate::Error::Line { line: l, .. } if l == line), "{text}: {e}");
        }
    }
}
