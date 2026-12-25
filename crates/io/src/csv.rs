//! Hostile-safe CSV reader for named tabular amplitude curves.
//!
//! Reads a delimited text table with one header row (line 1) and one or more data rows (from
//! line 2): one time column with finite, strictly increasing times, and one or more named channel
//! columns with finite values. Supports `,`, `;`, and tab delimiters and `.` or `,` decimal marks
//! (explicitly or auto-detected), optional UTF-8 BOM, LF or CRLF line endings, and RFC 4180
//! quoted fields. Every format, parse, missing-column, non-finite, or non-increasing-time error
//! names the 1-based line number where it occurred.

use std::borrow::Cow;
use std::collections::BTreeSet;

use fieldcraft_model::{AmplitudePoint, MAX_AMPLITUDE_POINTS};

use crate::{Error, MAX_TEXT_PART_BYTES, Result};

/// Largest CSV file read for amplitude import (256 MiB).
pub const MAX_BYTES: u64 = MAX_TEXT_PART_BYTES;

/// Most columns a single CSV header may hold.
pub const MAX_COLUMNS: usize = 4096;

/// Minimum bytes a single [`AmplitudePoint`] adds to pretty-printed `model.json`
/// (`",\n        {\n          \"time\": 0.0,\n          \"value\": 0.0\n        }"` = 67 bytes).
const MIN_MODEL_JSON_POINT_BYTES: u64 = 67;

/// Most tabular points across all selected channels that can fit in [`MAX_TEXT_PART_BYTES`] of
/// pretty-printed `model.json`.
pub const MAX_TOTAL_POINTS: usize = (MAX_TEXT_PART_BYTES / MIN_MODEL_JSON_POINT_BYTES) as usize;

/// Column separator in the CSV file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Separator {
    Auto,
    Comma,
    Semicolon,
    Tab,
}

impl Separator {
    pub fn symbol(self) -> &'static str {
        match self {
            Separator::Auto => "auto",
            Separator::Comma => ",",
            Separator::Semicolon => ";",
            Separator::Tab => "\t",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Separator::Auto => "auto",
            Separator::Comma => ",",
            Separator::Semicolon => ";",
            Separator::Tab => "tab",
        }
    }

    fn as_char(self) -> Option<char> {
        match self {
            Separator::Auto => None,
            Separator::Comma => Some(','),
            Separator::Semicolon => Some(';'),
            Separator::Tab => Some('\t'),
        }
    }
}

/// Decimal mark used in numeric cells.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DecimalMark {
    Auto,
    Dot,
    Comma,
}

impl DecimalMark {
    pub fn symbol(self) -> &'static str {
        match self {
            DecimalMark::Auto => "auto",
            DecimalMark::Dot => ".",
            DecimalMark::Comma => ",",
        }
    }
}

/// Channel selection and format options for [`read_amplitude_csv`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CsvOptions<'a> {
    /// Time column header name; `None` selects the first column (column 0).
    pub time_column: Option<&'a str>,
    /// Channel column header names to extract; `None` selects every column other than time.
    pub channels: Option<&'a [&'a str]>,
    pub separator: Separator,
    pub decimal: DecimalMark,
    /// Maximum data rows per channel (clamped to [`MAX_AMPLITUDE_POINTS`]).
    pub max_points: usize,
    /// Maximum total points across all selected channels (`rows * selected.len()`, clamped to
    /// [`MAX_TOTAL_POINTS`]).
    pub max_total_points: usize,
}

impl Default for CsvOptions<'_> {
    fn default() -> Self {
        Self {
            time_column: None,
            channels: None,
            separator: Separator::Auto,
            decimal: DecimalMark::Auto,
            max_points: MAX_AMPLITUDE_POINTS,
            max_total_points: MAX_TOTAL_POINTS,
        }
    }
}

/// One parsed channel from the CSV.
#[derive(Debug, Clone, PartialEq)]
pub struct ParsedChannel {
    pub column: String,
    pub points: Vec<AmplitudePoint>,
}

/// Parsed CSV amplitude curves and resolved format metadata.
#[derive(Debug, Clone, PartialEq)]
pub struct ParsedAmplitudeCsv {
    pub time_column: String,
    pub channels: Vec<ParsedChannel>,
    pub separator: Separator,
    pub decimal: DecimalMark,
}

#[derive(Debug, Clone, Copy)]
enum DecimalState {
    Fixed(DecimalMark),
    Auto { locked: Option<DecimalMark> },
}

impl DecimalState {
    fn new(decimal: DecimalMark, sep: Separator) -> Self {
        match decimal {
            DecimalMark::Auto if sep == Separator::Comma => DecimalState::Fixed(DecimalMark::Dot),
            DecimalMark::Auto => DecimalState::Auto { locked: None },
            fixed => DecimalState::Fixed(fixed),
        }
    }

    fn resolved(self) -> DecimalMark {
        match self {
            DecimalState::Fixed(m) => m,
            DecimalState::Auto { locked: Some(m) } => m,
            DecimalState::Auto { locked: None } => DecimalMark::Dot,
        }
    }
}

/// Read UTF-8 CSV bytes into named tabular amplitude curves.
pub fn read_amplitude_csv_bytes(bytes: &[u8], options: &CsvOptions<'_>) -> Result<ParsedAmplitudeCsv> {
    if bytes.len() as u64 > MAX_BYTES {
        return Err(Error::Limit(format!("CSV file is {} MB (at most {} MB)", bytes.len() >> 20, MAX_BYTES >> 20)));
    }
    let text = std::str::from_utf8(bytes).map_err(|_| Error::Invalid("CSV file is not valid UTF-8 text".into()))?;
    read_amplitude_csv(text, options)
}

/// Read CSV text into named tabular amplitude curves.
pub fn read_amplitude_csv(text: &str, options: &CsvOptions<'_>) -> Result<ParsedAmplitudeCsv> {
    let text = text.strip_prefix('\u{FEFF}').unwrap_or(text);
    let mut lines = text.split('\n').enumerate().map(|(i, l)| (i + 1, l.strip_suffix('\r').unwrap_or(l)));
    let Some((header_line_no, header_line)) = lines.next() else {
        return Err(Error::Invalid("line 1: CSV file is empty (expected a header row)".into()));
    };
    if header_line.trim().is_empty() {
        return Err(Error::Invalid("line 1: CSV header row is empty".into()));
    }

    let separator = resolve_separator(header_line, options.separator, header_line_no)?;
    let sep_char = separator.as_char().unwrap_or(',');

    let mut row_cells: Vec<Cow<'_, str>> = Vec::new();
    parse_csv_row(header_line, sep_char, header_line_no, &mut row_cells)?;
    let headers: Vec<String> = row_cells.iter().map(|h| h.trim().to_string()).collect();
    let expected_cols = headers.len();
    if expected_cols < 2 {
        return Err(Error::Invalid(format!("line {header_line_no}: expected a time column and at least one channel column, found {expected_cols}")));
    }
    if headers.iter().all(|h| is_finite_number_cell(h, options.decimal, separator)) {
        return Err(Error::Invalid(format!(
            "line {header_line_no}: expected column names in header row, found numeric values (add a header row such as `time,value`)"
        )));
    }

    let (time_idx, time_name, selected) = resolve_columns(&headers, options, header_line_no)?;

    let cap = options.max_points.min(MAX_AMPLITUDE_POINTS);
    if cap == 0 {
        return Err(Error::Limit("maximum amplitude points cap is 0".into()));
    }
    let total_cap = options.max_total_points.min(MAX_TOTAL_POINTS);
    if total_cap == 0 {
        return Err(Error::Limit("maximum total amplitude points cap is 0".into()));
    }
    let mut series: Vec<Vec<AmplitudePoint>> = (0..selected.len()).map(|_| Vec::new()).collect();
    let mut decimal_state = DecimalState::new(options.decimal, separator);
    let mut prev_time = f64::NEG_INFINITY;
    let mut row_idx = 0usize;
    let mut pending_empty_line: Option<usize> = None;

    for (line_no, raw_line) in lines {
        if raw_line.trim().is_empty() {
            pending_empty_line.get_or_insert(line_no);
            continue;
        }
        if let Some(empty_no) = pending_empty_line.take() {
            return Err(Error::Invalid(format!("line {empty_no}: empty row (expected {expected_cols} columns)")));
        }
        if row_idx >= cap {
            return Err(Error::Limit(format!("line {line_no}: CSV has more than {cap} points")));
        }
        let next_total = (row_idx + 1).saturating_mul(selected.len());
        if next_total > total_cap {
            return Err(Error::Limit(format!(
                "line {line_no}: CSV exceeds the total tabular amplitude point budget ({total_cap} points across all channels, {} selected)",
                selected.len()
            )));
        }
        parse_csv_row(raw_line, sep_char, line_no, &mut row_cells)?;
        if row_cells.len() != expected_cols {
            return Err(Error::Invalid(format!("line {line_no}: expected {expected_cols} columns, found {}", row_cells.len())));
        }
        let time_raw = row_cells.get(time_idx).map(Cow::as_ref).unwrap_or("");
        let time = parse_csv_number(time_raw, line_no, &time_name, &mut decimal_state)?;
        if !(time > prev_time) {
            return Err(Error::Invalid(format!("line {line_no}: time {time} is not strictly greater than previous time {prev_time}")));
        }
        prev_time = time;
        for ((col_idx, col_name), out) in selected.iter().zip(series.iter_mut()) {
            let cell_raw = row_cells.get(*col_idx).map(Cow::as_ref).unwrap_or("");
            let value = parse_csv_number(cell_raw, line_no, col_name, &mut decimal_state)?;
            out.push(AmplitudePoint { time, value });
        }
        row_idx += 1;
    }

    if row_idx == 0 {
        return Err(Error::Invalid(format!("line {header_line_no}: CSV has a header row but no data rows")));
    }

    let channels = selected.into_iter().zip(series).map(|((_, column), points)| ParsedChannel { column, points }).collect();
    Ok(ParsedAmplitudeCsv { time_column: time_name, channels, separator, decimal: decimal_state.resolved() })
}

fn resolve_separator(header: &str, requested: Separator, line_no: usize) -> Result<Separator> {
    if requested != Separator::Auto {
        return Ok(requested);
    }
    let (mut commas, mut semicolons, mut tabs) = (0usize, 0usize, 0usize);
    let mut in_quotes = false;
    let mut chars = header.chars().peekable();
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    chars.next();
                } else {
                    in_quotes = false;
                }
            }
            continue;
        }
        match c {
            '"' => in_quotes = true,
            ',' => commas += 1,
            ';' => semicolons += 1,
            '\t' => tabs += 1,
            _ => {}
        }
    }
    if in_quotes {
        return Err(Error::Invalid(format!("line {line_no}: unclosed quote `\"`")));
    }
    match (commas > 0, semicolons > 0, tabs > 0) {
        (true, false, false) => Ok(Separator::Comma),
        (false, true, false) => Ok(Separator::Semicolon),
        (false, false, true) => Ok(Separator::Tab),
        (false, false, false) => {
            Err(Error::Invalid(format!("line {line_no}: expected a time column and at least one channel column (no `,`, `;`, or tab found)")))
        }
        _ => Err(Error::Invalid(format!("line {line_no}: header mixes candidate separators (`,`, `;`, tab); specify `separator` explicitly"))),
    }
}

fn format_headers(headers: &[String]) -> String {
    const SHOWN: usize = 8;
    let shown: Vec<String> = headers.iter().take(SHOWN).map(|h| format!("`{h}`")).collect();
    if headers.len() > SHOWN { format!("{}, … ({} total)", shown.join(", "), headers.len()) } else { shown.join(", ") }
}

fn resolve_columns(headers: &[String], options: &CsvOptions<'_>, line_no: usize) -> Result<(usize, String, Vec<(usize, String)>)> {
    let time_idx = match options.time_column {
        Some(name) => {
            let mut matches = headers.iter().enumerate().filter(|(_, h)| h.as_str() == name).map(|(i, _)| i);
            let Some(first) = matches.next() else {
                return Err(Error::Invalid(format!(
                    "line {line_no}: time column `{name}` not found in CSV header (columns: {})",
                    format_headers(headers)
                )));
            };
            if matches.next().is_some() {
                return Err(Error::Invalid(format!("line {line_no}: time column `{name}` appears more than once in CSV header")));
            }
            first
        }
        None => 0,
    };
    let time_name = headers.get(time_idx).cloned().unwrap_or_default();
    if time_name.is_empty() {
        return Err(Error::Invalid(format!("line {line_no}: time column header (column {}) is empty", time_idx + 1)));
    }

    let mut selected = Vec::new();
    match options.channels {
        Some(wanted) => {
            if wanted.is_empty() {
                return Err(Error::Invalid("select at least one channel column".into()));
            }
            for &col_name in wanted {
                if col_name.trim().is_empty() {
                    return Err(Error::Invalid(format!("line {line_no}: channel column name cannot be empty")));
                }
                if col_name == time_name {
                    return Err(Error::Invalid(format!("line {line_no}: channel `{col_name}` cannot be the time column")));
                }
                let mut matches = headers.iter().enumerate().filter(|(_, h)| h.as_str() == col_name).map(|(i, _)| i);
                let Some(idx) = matches.next() else {
                    return Err(Error::Invalid(format!(
                        "line {line_no}: channel column `{col_name}` not found in CSV header (columns: {})",
                        format_headers(headers)
                    )));
                };
                if matches.next().is_some() {
                    return Err(Error::Invalid(format!("line {line_no}: channel column `{col_name}` appears more than once in CSV header")));
                }
                if selected.iter().any(|(i, _)| *i == idx) {
                    return Err(Error::Invalid(format!("line {line_no}: channel `{col_name}` is selected more than once")));
                }
                selected.push((idx, col_name.to_string()));
            }
        }
        None => {
            let mut seen = BTreeSet::new();
            for (idx, name) in headers.iter().enumerate() {
                if idx == time_idx {
                    continue;
                }
                if name.is_empty() {
                    return Err(Error::Invalid(format!("line {line_no}: channel column {} header is empty", idx + 1)));
                }
                if !seen.insert(name.as_str()) {
                    return Err(Error::Invalid(format!("line {line_no}: duplicate channel column `{name}` in CSV header")));
                }
                selected.push((idx, name.clone()));
            }
        }
    }
    Ok((time_idx, time_name, selected))
}

fn parse_csv_row<'a>(line: &'a str, sep: char, line_no: usize, out: &mut Vec<Cow<'a, str>>) -> Result<()> {
    out.clear();
    if !line.contains('"') {
        for cell in line.split(sep) {
            if out.len() >= MAX_COLUMNS {
                return Err(Error::Limit(format!("line {line_no}: CSV row has more than {MAX_COLUMNS} columns")));
            }
            out.push(Cow::Borrowed(cell));
        }
        return Ok(());
    }

    let mut current = String::new();
    let mut in_quotes = false;
    let mut just_closed_quote = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    chars.next();
                    current.push('"');
                } else {
                    in_quotes = false;
                    just_closed_quote = true;
                }
            } else {
                current.push(c);
            }
            continue;
        }
        if just_closed_quote {
            if c == sep {
                if out.len() >= MAX_COLUMNS {
                    return Err(Error::Limit(format!("line {line_no}: CSV row has more than {MAX_COLUMNS} columns")));
                }
                out.push(Cow::Owned(std::mem::take(&mut current)));
                just_closed_quote = false;
            } else if c.is_ascii_whitespace() {
                continue;
            } else {
                return Err(Error::Invalid(format!("line {line_no}: unexpected character `{c}` after closing quote")));
            }
            continue;
        }
        if c == sep {
            if out.len() >= MAX_COLUMNS {
                return Err(Error::Limit(format!("line {line_no}: CSV row has more than {MAX_COLUMNS} columns")));
            }
            out.push(Cow::Owned(std::mem::take(&mut current)));
        } else if c == '"' {
            if current.chars().all(|ch| ch.is_ascii_whitespace()) {
                current.clear();
                in_quotes = true;
            } else {
                return Err(Error::Invalid(format!("line {line_no}: unexpected quote `\"` inside unquoted field")));
            }
        } else {
            current.push(c);
        }
    }
    if in_quotes {
        return Err(Error::Invalid(format!("line {line_no}: unclosed quote `\"`")));
    }
    if out.len() >= MAX_COLUMNS {
        return Err(Error::Limit(format!("line {line_no}: CSV row has more than {MAX_COLUMNS} columns")));
    }
    out.push(Cow::Owned(current));
    Ok(())
}

fn parse_comma_f64(s: &str) -> std::result::Result<f64, ()> {
    let mut buf = [0u8; 64];
    if let Some(slice) = buf.get_mut(..s.len()) {
        for (dst, &src) in slice.iter_mut().zip(s.as_bytes()) {
            *dst = if src == b',' { b'.' } else { src };
        }
        std::str::from_utf8(slice).ok().and_then(|norm| norm.parse::<f64>().ok()).ok_or(())
    } else {
        s.replace(',', ".").parse::<f64>().map_err(|_| ())
    }
}

fn is_finite_number_cell(raw: &str, decimal: DecimalMark, sep: Separator) -> bool {
    let s = raw.trim();
    if s.is_empty() {
        return false;
    }
    let allow_comma = match decimal {
        DecimalMark::Dot => false,
        DecimalMark::Comma => true,
        DecimalMark::Auto => sep != Separator::Comma,
    };
    let allow_dot = decimal != DecimalMark::Comma;
    if allow_dot && !s.contains(',') && s.parse::<f64>().is_ok_and(f64::is_finite) {
        return true;
    }
    allow_comma && !s.contains('.') && s.bytes().filter(|&b| b == b',').count() == 1 && parse_comma_f64(s).is_ok_and(f64::is_finite)
}

fn parse_csv_number(raw: &str, line_no: usize, col_name: &str, state: &mut DecimalState) -> Result<f64> {
    let s = raw.trim();
    if s.is_empty() {
        return Err(Error::Invalid(format!("line {line_no}: column `{col_name}` is empty")));
    }
    let mark = match state {
        DecimalState::Fixed(m) => *m,
        DecimalState::Auto { locked: Some(m) } => *m,
        DecimalState::Auto { locked } => match (s.contains('.'), s.contains(',')) {
            (true, true) => return Err(Error::Invalid(format!("line {line_no}: column `{col_name}`: `{s}` mixes `.` and `,`"))),
            (true, false) => {
                *locked = Some(DecimalMark::Dot);
                DecimalMark::Dot
            }
            (false, true) => {
                *locked = Some(DecimalMark::Comma);
                DecimalMark::Comma
            }
            (false, false) => DecimalMark::Dot,
        },
    };
    let parsed: std::result::Result<f64, ()> = match mark {
        DecimalMark::Dot | DecimalMark::Auto => {
            if s.contains(',') {
                return Err(Error::Invalid(format!("line {line_no}: column `{col_name}`: `{s}` uses `,` while decimal mark is `.`")));
            }
            s.parse().map_err(|_| ())
        }
        DecimalMark::Comma => {
            if s.contains('.') {
                return Err(Error::Invalid(format!("line {line_no}: column `{col_name}`: `{s}` uses `.` while decimal mark is `,`")));
            }
            let comma_count = s.bytes().filter(|&b| b == b',').count();
            if comma_count > 1 {
                return Err(Error::Invalid(format!("line {line_no}: column `{col_name}`: `{s}` has multiple commas")));
            }
            if comma_count == 1 { parse_comma_f64(s) } else { s.parse().map_err(|_| ()) }
        }
    };
    match parsed {
        Ok(v) if v.is_finite() => Ok(v),
        Ok(_) => Err(Error::Invalid(format!("line {line_no}: column `{col_name}`: `{s}` is not a finite number"))),
        Err(()) => Err(Error::Invalid(format!("line {line_no}: column `{col_name}`: `{s}` is not a number"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_standard_comma_dot_and_channel_subset() {
        let csv = "time,Fx,Fy,Fz\n0.0,0.0,10.0,-5.0\n0.001,1.5,20.0,-2.5\n0.002,3.0,30.0,0.0\n";
        let wanted = ["Fz", "Fx"];
        let parsed = read_amplitude_csv(csv, &CsvOptions { channels: Some(&wanted), ..Default::default() }).unwrap();
        assert_eq!(parsed.separator, Separator::Comma);
        assert_eq!(parsed.decimal, DecimalMark::Dot);
        assert_eq!(parsed.time_column, "time");
        assert_eq!(parsed.channels.len(), 2);
        assert_eq!(parsed.channels[0].column, "Fz");
        assert_eq!(
            parsed.channels[0].points,
            [AmplitudePoint { time: 0.0, value: -5.0 }, AmplitudePoint { time: 0.001, value: -2.5 }, AmplitudePoint { time: 0.002, value: 0.0 },]
        );
        assert_eq!(parsed.channels[1].column, "Fx");
        assert_eq!(parsed.channels[1].points[1], AmplitudePoint { time: 0.001, value: 1.5 });
    }

    #[test]
    fn parses_semicolon_decimal_comma_bom_crlf_and_quoted_headers() {
        let csv = "\u{FEFF}\"t, s\";\"Force X\";Force_Y\r\n0,000;0,0;1,25\r\n0,001;-2,5e-1;3,5\r\n\r\n";
        let parsed = read_amplitude_csv(csv, &CsvOptions::default()).unwrap();
        assert_eq!(parsed.separator, Separator::Semicolon);
        assert_eq!(parsed.decimal, DecimalMark::Comma);
        assert_eq!(parsed.time_column, "t, s");
        assert_eq!(parsed.channels.len(), 2);
        assert_eq!(parsed.channels[0].column, "Force X");
        assert_eq!(parsed.channels[0].points, [AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 0.001, value: -0.25 }]);
        assert_eq!(parsed.channels[1].column, "Force_Y");
        assert_eq!(parsed.channels[1].points[1].value, 3.5);
    }

    #[test]
    fn parses_quoted_decimal_comma_when_explicit() {
        let csv = "t,ch\n\"0,0\",\"1,5\"\n\"0,5\",\"2,5\"\n";
        let parsed = read_amplitude_csv(csv, &CsvOptions { separator: Separator::Comma, decimal: DecimalMark::Comma, ..Default::default() }).unwrap();
        assert_eq!(parsed.channels[0].points, [AmplitudePoint { time: 0.0, value: 1.5 }, AmplitudePoint { time: 0.5, value: 2.5 }]);
    }

    #[test]
    fn parses_tab_delimited_and_rfc4180_escaped_quotes() {
        let csv = "time\t\"F\"\"x\"\"\"\tFy\n0.0\t1.0\t2.0\n0.5\t\"3.5\"\t\"-4.0\"\n";
        let parsed = read_amplitude_csv(csv, &CsvOptions::default()).unwrap();
        assert_eq!(parsed.separator, Separator::Tab);
        assert_eq!(parsed.decimal, DecimalMark::Dot);
        assert_eq!(parsed.channels[0].column, "F\"x\"");
        assert_eq!(parsed.channels[0].points, [AmplitudePoint { time: 0.0, value: 1.0 }, AmplitudePoint { time: 0.5, value: 3.5 }]);
        assert_eq!(parsed.channels[1].points[1].value, -4.0);

        let explicit = read_amplitude_csv("t\tFx\n0,0\t1,25\n0,5\t2,5\n", &CsvOptions { separator: Separator::Tab, ..Default::default() }).unwrap();
        assert_eq!(explicit.separator, Separator::Tab);
        assert_eq!(explicit.decimal, DecimalMark::Comma);
        assert_eq!(explicit.channels[0].points, [AmplitudePoint { time: 0.0, value: 1.25 }, AmplitudePoint { time: 0.5, value: 2.5 }]);
    }

    #[test]
    fn hostile_files_report_exact_line_numbers() {
        let cases: &[(&str, &str)] = &[
            ("", "line 1:"),
            ("   \r\n\r\n", "line 1:"),
            ("\u{FEFF}\n", "line 1:"),
            ("0.0,1.0\n0.1,2.0\n", "line 1:"),
            ("0,1\n1,2\n", "line 1:"),
            ("0,0;1,0\n0,1;2,0\n", "line 1:"),
            ("0.0\t1.0\n0.1\t2.0\n", "line 1:"),
            ("time\n0\n", "line 1:"),
            ("time,Fx\n", "line 1:"),
            ("time,Fx\n\n\n", "line 1:"),
            ("time,Fx,Fx\n0,1,2\n", "line 1:"),
            ("time,Fx\n0,1\n0,2\n", "line 3:"),
            ("time,Fx\n0.2,1\n0.1,2\n", "line 3:"),
            ("time,Fx\n0,1\n0.1,\n", "line 3:"),
            ("time,Fx\n0,1\n0.1,NaN\n", "line 3:"),
            ("time,Fx\n0,1\n0.1,inf\n", "line 3:"),
            ("time,Fx\n0,1\n0.1,abc\n", "line 3:"),
            ("time,Fx\n0,1\n0.1\n", "line 3:"),
            ("time,Fx\n0,1\n0,5,1,2\n", "line 3:"),
            ("time,Fx\n0,1\n\n0.2,2\n", "line 3:"),
            ("time,Fx\n0,1\n0.1,\"unclosed\n", "line 3:"),
            ("time;Fx\n0,0;1,0\n0,1;2.0\n", "line 3:"),
            ("time;Fx\n0,0;1.2,3\n", "line 2:"),
        ];
        for (input, expected_line) in cases {
            let err = read_amplitude_csv(input, &CsvOptions::default()).unwrap_err().to_string();
            assert!(err.contains(expected_line), "expected `{expected_line}` in `{err}` for input {input:?}");
        }

        // Missing requested column reports line 1 and column name.
        let missing = read_amplitude_csv("time,Fx\n0,1\n", &CsvOptions { channels: Some(&["Fz"]), ..Default::default() }).unwrap_err().to_string();
        assert!(missing.contains("line 1:") && missing.contains("Fz"), "{missing}");

        let missing_time =
            read_amplitude_csv("t,Fx\n0,1\n", &CsvOptions { time_column: Some("time"), ..Default::default() }).unwrap_err().to_string();
        assert!(missing_time.contains("line 1:") && missing_time.contains("time"), "{missing_time}");

        // Missing header with explicit semicolon + decimal comma is rejected on line 1.
        let missing_eu = read_amplitude_csv(
            "0,0;1,0\n0,1;2,0\n",
            &CsvOptions { separator: Separator::Semicolon, decimal: DecimalMark::Comma, ..Default::default() },
        )
        .unwrap_err()
        .to_string();
        assert!(missing_eu.contains("line 1:"), "{missing_eu}");

        // Non-first time column works cleanly.
        let reordered = read_amplitude_csv("Fx,time,Fz\n1,0,2\n3,0.5,4\n", &CsvOptions { time_column: Some("time"), ..Default::default() }).unwrap();
        assert_eq!(reordered.time_column, "time");
        assert_eq!(reordered.channels[0].points, [AmplitudePoint { time: 0.0, value: 1.0 }, AmplitudePoint { time: 0.5, value: 3.0 }]);
        assert_eq!(reordered.channels[1].points, [AmplitudePoint { time: 0.0, value: 2.0 }, AmplitudePoint { time: 0.5, value: 4.0 }]);

        // Invalid UTF-8 bytes are rejected without panicking.
        assert!(read_amplitude_csv_bytes(&[0xff, 0xfe, b'\n'], &CsvOptions::default()).is_err());

        // Point cap refusal reports the offending line number.
        let cap_err = read_amplitude_csv("t,Fx\n0,1\n1,2\n2,3\n", &CsvOptions { max_points: 2, ..Default::default() }).unwrap_err().to_string();
        assert!(cap_err.contains("line 4:") && cap_err.contains("2 points"), "{cap_err}");

        // Total-point budget stops multi-column CSVs during parse before allocating full vectors.
        let total_err =
            read_amplitude_csv("t,A,B,C,D\n0,1,2,3,4\n1,1,2,3,4\n2,1,2,3,4\n", &CsvOptions { max_total_points: 10, ..Default::default() })
                .unwrap_err()
                .to_string();
        assert!(total_err.contains("line 4:") && total_err.contains("10 points"), "{total_err}");
    }

    #[test]
    fn wide_4096_column_csv_is_stopped_by_total_point_budget_during_parse() {
        use std::fmt::Write as _;

        let channels = MAX_COLUMNS - 1;
        let max_rows_under_budget = MAX_TOTAL_POINTS / channels;
        let total_rows = max_rows_under_budget + 5;
        let mut csv = String::with_capacity(total_rows * (MAX_COLUMNS * 2 + 8));
        csv.push('t');
        for c in 0..channels {
            let _ = write!(csv, ",c{c}");
        }
        csv.push('\n');
        let row_tail = ",1".repeat(channels);
        for r in 0..total_rows {
            let _ = writeln!(csv, "{r}{row_tail}");
        }
        let err = read_amplitude_csv(&csv, &CsvOptions::default()).unwrap_err();
        let expected_line = max_rows_under_budget + 2;
        assert!(
            matches!(err, Error::Limit(ref msg) if msg.contains(&format!("line {expected_line}:"))),
            "expected Limit at line {expected_line}, got {err}"
        );
    }
}
