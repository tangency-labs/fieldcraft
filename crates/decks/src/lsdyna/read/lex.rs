//! Keyword blocks and the 20-column cards of the long format ([`super::super::card`]).

use fieldcraft_model::{MAX_LABEL, progress};

use super::super::card::WIDTH;
use crate::abaqus::read::{MAX_INPUT_BYTES, MAX_RECORDS};
use crate::{Error, Result};

pub(super) fn error(line: usize, message: impl std::fmt::Display) -> Error {
    Error::Line { format: super::super::FORMAT, line, message: message.to_string() }
}

/// A keyword and the lines under it, without comments.
pub(super) struct Block<'a> {
    /// In upper case, with its star.
    pub keyword: String,
    pub line: usize,
    rows: Vec<(usize, &'a str)>,
}

/// Characters of an unknown keyword repeated in an error.
const SHOWN: usize = 60;

impl<'a> Block<'a> {
    pub fn cards(&self) -> Cards<'a> {
        // Blank lines before the next keyword are not cards.
        let used = self.rows.iter().rposition(|(_, row)| !row.trim().is_empty()).map_or(0, |i| i + 1);
        Cards { rows: self.rows.iter().take(used).copied().collect::<Vec<_>>().into_iter().peekable(), keyword: self.shown(), line: self.line }
    }

    pub fn shown(&self) -> String {
        self.keyword.chars().take(SHOWN).collect()
    }
}

/// The blocks between `*KEYWORD long=y` and `*END`. Both must be there: without its last line a
/// deck cut short in a list would read as a smaller one.
pub(super) fn blocks(text: &str) -> Result<Vec<Block<'_>>> {
    if text.len() > MAX_INPUT_BYTES {
        return Err(error(1, format!("the deck exceeds {} MiB", MAX_INPUT_BYTES >> 20)));
    }
    let mut blocks = Vec::<Block<'_>>::new();
    let mut started = false;
    let mut last = 1;
    for (index, row) in text.lines().enumerate() {
        let line = index + 1;
        last = line;
        if index.is_multiple_of(256) {
            progress::check()?;
        }
        if index >= MAX_RECORDS {
            return Err(error(line, format!("the deck has more than {MAX_RECORDS} lines")));
        }
        if row.starts_with('$') {
            continue;
        }
        if row.starts_with('*') {
            let keyword = row.trim_end().to_ascii_uppercase();
            if !started {
                header(&keyword, line)?;
                started = true;
            } else if keyword == "*END" {
                return Ok(blocks);
            } else {
                blocks.push(Block { keyword, line, rows: Vec::new() });
            }
            continue;
        }
        match blocks.last_mut() {
            Some(block) => block.rows.push((line, row)),
            None if row.trim().is_empty() => {}
            None => return Err(error(line, "data before the first keyword")),
        }
    }
    Err(error(last, if started { "the deck ends without *END, so it may be cut short" } else { "the deck does not start with *KEYWORD" }))
}

fn header(keyword: &str, line: usize) -> Result<()> {
    let Some(options) = keyword.strip_prefix("*KEYWORD") else { return Err(error(line, "the deck does not start with *KEYWORD")) };
    // The options are separated from the keyword by whitespace: `*KEYWORDLONG=Y` is not a long-format header.
    if !options.is_empty() && !options.starts_with(char::is_whitespace) {
        return Err(error(line, "*KEYWORD takes long=y and no other option here"));
    }
    let options: Vec<&str> = options.split_ascii_whitespace().collect();
    match options.as_slice() {
        ["LONG=Y"] => Ok(()),
        [] => Err(error(line, "only the long format (*KEYWORD long=y) is read")),
        _ => Err(error(line, "*KEYWORD takes long=y and no other option here")),
    }
}

/// The cards of a block, taken in order.
pub(super) struct Cards<'a> {
    rows: std::iter::Peekable<std::vec::IntoIter<(usize, &'a str)>>,
    keyword: String,
    /// Of the last card taken, or the keyword's.
    line: usize,
}

impl<'a> Cards<'a> {
    fn row(&mut self, what: &str) -> Result<(usize, &'a str)> {
        let (line, row) = self.rows.next().ok_or_else(|| error(self.line, format!("{} ends before {what}", self.keyword)))?;
        self.line = line;
        Ok((line, row))
    }

    /// A line of text, such as a title.
    pub fn text(&mut self, what: &str) -> Result<&'a str> {
        Ok(self.row(what)?.1.trim())
    }

    /// The card that must come next.
    pub fn card(&mut self, what: &str) -> Result<Card<'a>> {
        let (line, text) = self.row(what)?;
        Card::new(line, text)
    }

    /// An `_ID` card: an id field, then a heading.
    pub fn heading(&mut self, what: &str) -> Result<&'a str> {
        let (line, row) = self.row(what)?;
        Card::new(line, row.get(..WIDTH).unwrap_or(row))?.int(0)?;
        Ok(row.get(WIDTH..).unwrap_or_default().trim())
    }

    pub fn is_done(&mut self) -> bool {
        self.rows.peek().is_none()
    }

    /// The next card of a list, `None` at its end.
    pub fn next(&mut self) -> Result<Option<Card<'a>>> {
        if self.is_done() { Ok(None) } else { self.card("its next card").map(Some) }
    }

    pub fn finish(mut self) -> Result<()> {
        if self.is_done() {
            return Ok(());
        }
        let (line, _) = self.row("its end")?;
        Err(error(line, format!("{} has a card that is not read", self.keyword)))
    }
}

/// One line of 20-column fields.
#[derive(Clone, Copy)]
pub(super) struct Card<'a> {
    pub line: usize,
    text: &'a str,
}

impl<'a> Card<'a> {
    fn new(line: usize, text: &'a str) -> Result<Self> {
        if !text.is_ascii() {
            return Err(error(line, "a card must be plain ASCII"));
        }
        if text.contains(',') {
            return Err(error(line, "comma-separated (free format) cards are not read; use 20-column fields"));
        }
        Ok(Card { line, text: text.trim_end() })
    }

    /// Field `i`, from 0; empty past the end of the line.
    pub fn field(&self, i: usize) -> &'a str {
        let start = i.saturating_mul(WIDTH);
        let end = start.saturating_add(WIDTH).min(self.text.len());
        self.text.get(start..end).unwrap_or_default().trim()
    }

    fn bad(&self, i: usize, what: &str) -> Error {
        error(self.line, format!("field {} (columns {} to {}) is {what}", i + 1, i * WIDTH + 1, (i + 1) * WIDTH))
    }

    pub fn int(&self, i: usize) -> Result<i64> {
        match self.field(i) {
            "" => Ok(0),
            s => s.parse().map_err(|_| self.bad(i, &format!("`{s}`, not a whole number"))),
        }
    }

    pub fn real(&self, i: usize) -> Result<f64> {
        let s = self.field(i);
        if s.is_empty() {
            return Ok(0.0);
        }
        let value: Option<f64> = s.replace(['d', 'D'], "e").parse().ok();
        value.filter(|v| v.is_finite()).ok_or_else(|| self.bad(i, &format!("`{s}`, not a finite number")))
    }

    /// The number of a `what`.
    pub fn id(&self, i: usize, what: &str) -> Result<u32> {
        let v = self.int(i)?;
        u32::try_from(v)
            .ok()
            .filter(|v| (1..=MAX_LABEL).contains(v))
            .ok_or_else(|| self.bad(i, &format!("{v}, and a {what} number is from 1 to {MAX_LABEL}")))
    }

    /// Fields `from` up to but not `to` are left at their defaults.
    pub fn zero(&self, from: usize, to: usize) -> Result<()> {
        for i in from..to {
            if self.real(i)? != 0.0 {
                return Err(self.bad(i, &format!("`{}`, which is not read", self.field(i))));
            }
        }
        Ok(())
    }

    /// Only the first `n` fields are given.
    pub fn only(&self, n: usize) -> Result<()> {
        self.zero(n, self.text.len().div_ceil(WIDTH))
    }
}
