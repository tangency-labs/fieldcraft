//! When a fluid run ends early on request: a wall-clock budget, a time of day, or a file that
//! appears. A batch job's time limit is the use: the run stops where it can be resumed.

use std::path::{Path, PathBuf};

use serde_json::Value;
use web_time::{Instant, SystemTime, UNIX_EPOCH};

use super::{opt, typed_path};
use crate::{EngineError, Result, Session};

/// The parameters that ask for an early stop.
pub(super) const KEYS: [&str; 3] = ["max_seconds", "stop_at", "stop_file"];

/// What ended a run that was interrupted, in place of a parameter's name.
pub(super) const INTERRUPT: &str = "interrupt";

/// What ends the run, asked between chunks of steps ([`fieldcraft_lbm::solve::Halt`]).
pub(super) struct StopRule {
    started: Instant,
    max_seconds: Option<f64>,
    /// Seconds since 1970, UTC.
    stop_at: Option<f64>,
    stop_file: Option<PathBuf>,
    /// The whole second of the run the file was last looked for in: once a second is enough,
    /// and a small grid takes thousands of chunks in one.
    looked: Option<u64>,
}

impl StopRule {
    /// The rule `p` asks for, its budget counted from now; `None` without one.
    pub(super) fn read(s: &Session, p: &Value) -> Result<Option<StopRule>> {
        // Before the parameters are read: resolving a path on a slow disk counts too.
        let started = Instant::now();
        let max_seconds = opt::<f64>(p, "max_seconds")?;
        if max_seconds.is_some_and(|m| !(m.is_finite() && m > 0.0)) {
            return Err(EngineError::Params("max_seconds must be a positive, finite number of seconds".into()));
        }
        let stop_at = match opt::<String>(p, "stop_at")? {
            None => None,
            Some(text) => {
                let at = unix_seconds(&text).ok_or_else(|| {
                    EngineError::Params(
                        "stop_at must be an RFC 3339 time with its zone, such as 2027-01-31T18:30:00Z or 2027-01-31T18:30:00+02:00".into(),
                    )
                })?;
                if at <= now() {
                    return Err(EngineError::Params("stop_at is in the past: give a time still to come, or leave it out".into()));
                }
                Some(at)
            }
        };
        let stop_file = match opt::<String>(p, "stop_file")? {
            None => None,
            Some(path) if path.trim().is_empty() => return Err(EngineError::Params("stop_file must name a file to look for".into())),
            Some(path) => {
                let path = typed_path::resolve(&path);
                // A run would watch a folder called `~` and never see the file.
                if typed_path::needs_home(&path) {
                    return Err(EngineError::Params("stop_file: the home folder `~` stands for is unknown; give the full path".into()));
                }
                Some(PathBuf::from(s.checked_path(&path, fieldcraft_io::roots::Access::Read)?))
            }
        };
        let any = max_seconds.is_some() || stop_at.is_some() || stop_file.is_some();
        Ok(any.then_some(StopRule { started, max_seconds, stop_at, stop_file, looked: None }))
    }

    /// The parameter that ends the run now, if one does.
    pub(super) fn ask(&mut self) -> Option<&'static str> {
        let elapsed = self.started.elapsed();
        if self.max_seconds.is_some_and(|m| elapsed.as_secs_f64() >= m) {
            return Some("max_seconds");
        }
        if self.stop_at.is_some_and(|at| now() >= at) {
            return Some("stop_at");
        }
        let file = self.stop_file.as_deref()?;
        if self.looked == Some(elapsed.as_secs()) {
            return None;
        }
        self.looked = Some(elapsed.as_secs());
        exists(file).then_some("stop_file")
    }
}

fn exists(file: &Path) -> bool {
    fieldcraft_io::fs::is_file(file)
}

fn now() -> f64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64())
}

/// The days from 0000-03-01 to 1970-01-01 in the proleptic Gregorian calendar (H. Hinnant,
/// "chrono-Compatible Low-Level Date Algorithms", `days_from_civil`).
const UNIX_EPOCH_DAYS_FROM_MARCH_0000: i64 = 719_468;

/// An RFC 3339 date-time (`2027-01-31T18:30:00.5+02:00`) in seconds since 1970, UTC; `None` when
/// it is not one. Second 60 is taken only where a leap second may be put in, at the end of June or
/// December UTC, and reads as the second after it.
fn unix_seconds(text: &str) -> Option<f64> {
    let t = text.trim();
    if !t.is_ascii() {
        return None;
    }
    let number = |from: usize, to: usize| {
        let digits = t.get(from..to)?;
        digits.bytes().all(|c| c.is_ascii_digit()).then(|| digits.parse::<i64>().ok())?
    };
    let is = |at: usize, any: &str| t.get(at..at + 1).is_some_and(|c| any.contains(c));
    if !(is(4, "-") && is(7, "-") && is(10, "Tt ") && is(13, ":") && is(16, ":")) {
        return None;
    }
    let (year, month, day) = (number(0, 4)?, number(5, 7)?, number(8, 10)?);
    let (hour, minute, second) = (number(11, 13)?, number(14, 16)?, number(17, 19)?);
    let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
    let month_days = match month {
        4 | 6 | 9 | 11 => 30,
        2 if leap => 29,
        2 => 28,
        1..=12 => 31,
        _ => return None,
    };
    if !(1..=month_days).contains(&day) || hour > 23 || minute > 59 || second > 60 {
        return None;
    }
    let mut rest = t.get(19..)?;
    let mut fraction = 0.0;
    if let Some(after) = rest.strip_prefix('.') {
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        if digits == 0 {
            return None;
        }
        fraction = format!("0.{}", after.get(..digits)?).parse().ok()?;
        rest = after.get(digits..)?;
    }
    let offset = match rest {
        "Z" | "z" => 0,
        _ => {
            let sign = match rest.get(..1)? {
                "+" => 1,
                "-" => -1,
                _ => return None,
            };
            let from = t.len() - rest.len();
            if rest.len() != 6 || !is(from + 3, ":") {
                return None;
            }
            let (h, m) = (number(from + 1, from + 3)?, number(from + 4, from + 6)?);
            if h > 23 || m > 59 {
                return None;
            }
            sign * (h * 60 + m)
        }
    };
    // Days since 1970-01-01 in the Gregorian calendar, with years counted from March so that the
    // leap day is the last of its year.
    let days_of = |year: i64, month: i64, day: i64| {
        let y = if month <= 2 { year - 1 } else { year };
        let day_of_year = (153 * ((month + 9) % 12) + 2) / 5 + day - 1;
        365 * y + y.div_euclid(4) - y.div_euclid(100) + y.div_euclid(400) + day_of_year - UNIX_EPOCH_DAYS_FROM_MARCH_0000
    };
    let minutes = (days_of(year, month, day) * 24 + hour) * 60 + minute - offset;
    // The offset can carry the UTC date into the year before or after the one written.
    let leap_candidate = || {
        let utc_day = minutes.div_euclid(24 * 60);
        minutes.rem_euclid(24 * 60) == 24 * 60 - 1 && (year - 1..=year + 1).any(|y| utc_day == days_of(y, 6, 30) || utc_day == days_of(y, 12, 31))
    };
    if second == 60 && !leap_candidate() {
        return None;
    }
    Some((minutes * 60 + second) as f64 + fraction)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A stop file is named as any other path is typed: quoted, with spaces around it, or from `~`.
    #[test]
    fn a_stop_file_is_read_as_typed() {
        let s = Session::default();
        let file = |text: &str| StopRule::read(&s, &serde_json::json!({"stop_file": text})).unwrap().unwrap().stop_file.unwrap();
        assert_eq!(file(" \"/tmp/STOP\" "), PathBuf::from("/tmp/STOP"));
        if std::env::var_os("HOME").is_some_and(|h| !h.is_empty()) {
            assert!(!file("~/STOP").starts_with("~"));
        }
        assert!(typed_path::needs_home("~") && typed_path::needs_home("~/STOP") && typed_path::needs_home("~\\STOP"));
        assert!(!typed_path::needs_home("~name/STOP") && !typed_path::needs_home("/home/a/STOP"));
    }

    #[test]
    fn a_time_reads_as_seconds_since_1970() {
        for (text, seconds) in [
            ("1970-01-01T00:00:00Z", 0.0),
            ("1970-01-02T00:00:01z", 86_401.0),
            ("2000-02-29T12:00:00Z", 951_825_600.0),
            ("2000-03-01T00:00:00Z", 951_868_800.0),
            ("2027-01-31T18:30:00Z", 1_801_420_200.0),
            ("2027-01-31T20:30:00.25+02:00", 1_801_420_200.25),
            ("2027-01-31 13:00:00-05:30", 1_801_420_200.0),
            ("1998-12-31T23:59:60Z", 915_148_800.0),
            ("1999-01-01T00:59:60+01:00", 915_148_800.0),
        ] {
            assert_eq!(unix_seconds(text), Some(seconds), "{text}");
        }
        for bad in [
            "",
            "soon",
            "2027-01-31",
            "2027-01-31T18:30:00",
            "2027-02-29T00:00:00Z",
            "2027-13-01T00:00:00Z",
            "2027-00-10T00:00:00Z",
            "2027-01-00T00:00:00Z",
            "2027-01-31T24:00:00Z",
            "2027-01-31T18:30:00.Z",
            "2027-01-31T18:30:00+0200",
            "2027-01-31T18:30:00+99:00",
            "2027-01-31T18:30:00Zulu",
            "2027-01-31T18:30:60Z",
            "2027-12-31T23:59:60+01:00",
            "-027-01-31T18:30:00Z",
            "2027-01-31T18:30:0éZ",
        ] {
            assert_eq!(unix_seconds(bad), None, "{bad}");
        }
    }
}
