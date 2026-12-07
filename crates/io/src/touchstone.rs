//! Touchstone version 1.1 files (`.sNp`): a network's S-parameters over frequency, as the IBIS
//! Open Forum's *Touchstone File Format Specification*, version 1.1 (2002), describes them.
//!
//! The file is a comment block (lines starting `!`), one option line
//! `# HZ S <format> R <ohms>` and a data block: per frequency (in hertz, ascending) the matrix in
//! the order the specification fixes for its port count:
//!
//! - 1 port: `f S11`;
//! - 2 ports: `f S11 S21 S12 S22` on one line (the one case whose order is by column);
//! - 3 or more ports: by row, `f S11 S12 … S1N`, then `S21 …` on the next line, and so on, at
//!   most four entries to a line (a longer row goes on over the following lines).
//!
//! Each entry is two numbers: real and imaginary part (`RI`), magnitude and angle in degrees
//! (`MA`), or 20 log₁₀ of the magnitude and angle in degrees (`DB`). Numbers are written in the
//! shortest form that reads back to the same `f64`, as the VTK writer writes them. Every line
//! ends in CR LF, the line end the specification names.

use std::fmt::Write;

use fieldcraft_model::units::radians_to_degrees;

use crate::vtk::number;

/// The most ports a file is written for (the specification itself sets no limit; a matrix of
/// this many ports is already 10⁶ entries a frequency).
pub const MAX_PORTS: usize = 1000;

/// How each S-parameter is written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// Real and imaginary part.
    RealImaginary,
    /// Magnitude and angle (degrees).
    MagnitudeAngle,
    /// 20 log₁₀ |S| (dB) and angle (degrees).
    DecibelAngle,
}

impl Format {
    /// The format's name on the option line.
    pub fn keyword(self) -> &'static str {
        match self {
            Format::RealImaginary => "RI",
            Format::MagnitudeAngle => "MA",
            Format::DecibelAngle => "DB",
        }
    }

    /// The pair written for `s` = (real, imaginary).
    pub fn pair(self, [re, im]: [f64; 2]) -> [f64; 2] {
        match self {
            Format::RealImaginary => [re, im],
            Format::MagnitudeAngle => {
                let (magnitude, phase) = fieldcraft_solver::magnitude_and_phase([re, im]);
                [magnitude, radians_to_degrees(phase)]
            }
            Format::DecibelAngle => {
                let [level, phase] = fieldcraft_solver::decibels_and_phase([re, im]);
                [level, radians_to_degrees(phase)]
            }
        }
    }
}

/// One frequency of the sweep: the frequency (Hz) and S\[q\]\[p\] (the wave leaving port q when
/// port p is driven) as (real, imaginary).
pub struct Point<'a> {
    pub frequency: f64,
    pub s: &'a [Vec<[f64; 2]>],
}

/// The file's text for `ports` ports: `comments` (one `!` line each; a line break in them, LF,
/// CR LF or a bare CR, starts a `!` line of its own), the option line with `format` and the reference
/// resistance `ohms`, and the points. Refused: no port or more than [`MAX_PORTS`], a matrix that
/// is not ports × ports, a frequency that is not positive and above the one before it, a value
/// or a resistance that is not a finite number, and a comment with a character outside printable
/// ASCII (the specification allows ASCII only, comments included).
pub fn write(ports: usize, points: &[Point<'_>], format: Format, ohms: f64, comments: &[String]) -> Result<String, String> {
    if ports == 0 || ports > MAX_PORTS {
        return Err(format!("a Touchstone file is written for 1 to {MAX_PORTS} ports, not {ports}"));
    }
    if !(ohms.is_finite() && ohms > 0.0) {
        return Err(format!("the reference resistance {ohms} Ω is not a positive number"));
    }
    if let Some(c) = comments.iter().flat_map(|c| c.chars()).find(|c| !(c.is_ascii_graphic() || matches!(*c, ' ' | '\t' | '\r' | '\n'))) {
        return Err(format!("a Touchstone comment holds {c:?}: the format allows printable ASCII only"));
    }
    let mut last = 0.0;
    for p in points {
        if !(p.frequency.is_finite() && p.frequency > last) {
            return Err(format!("the frequency {} Hz is not positive and above the one before it", p.frequency));
        }
        last = p.frequency;
        if p.s.len() != ports || p.s.iter().any(|row| row.len() != ports) {
            return Err(format!("the S-matrix at {} Hz is not {ports} × {ports}", p.frequency));
        }
        if p.s.iter().flatten().flatten().any(|v| !v.is_finite()) {
            return Err(format!("the S-matrix at {} Hz holds a value that is not a finite number", p.frequency));
        }
        // A finite value whose magnitude passes the largest number cannot be written as MA.
        if p.s.iter().flatten().any(|&v| format.pair(v).iter().any(|x| !x.is_finite())) {
            return Err(format!("the S-matrix at {} Hz holds a value too large to write as {}", p.frequency, format.keyword()));
        }
    }
    // About 50 characters a value pair, reserved fallibly: on a 32-bit target a large sweep
    // overflows what a `String` may hold.
    let mut out = String::new();
    out.try_reserve(points.len().saturating_mul(ports * ports).saturating_mul(50).saturating_add(256))
        .map_err(|e| format!("the Touchstone text is too large to build: {e}"))?;
    for line in comments.iter().flat_map(|c| c.split("\r\n").flat_map(|l| l.split(['\r', '\n']))) {
        let _ = write!(out, "! {line}\r\n");
    }
    let _ = write!(out, "# HZ S {} R {}\r\n", format.keyword(), number(ohms));
    for p in points {
        out.push_str(&number(p.frequency));
        let mut line = |entries: &mut dyn Iterator<Item = &[f64; 2]>| {
            for &v in entries {
                let [a, b] = format.pair(v);
                let _ = write!(out, " {} {}", number(a), number(b));
            }
            out.push_str("\r\n");
        };
        if ports == 2 {
            // By column: S11 S21 S12 S22.
            line(&mut (0..2).flat_map(|k| p.s.iter().filter_map(move |row| row.get(k))));
        } else {
            for chunk in p.s.iter().flat_map(|row| row.chunks(4)) {
                line(&mut chunk.iter());
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read_numbers(line: &str) -> Vec<f64> {
        line.split_whitespace().map(|t| t.parse().unwrap()).collect()
    }

    /// Every line break in a comment, LF, CR LF or a bare CR (a line end to a reader of the
    /// format), starts a `!` line, and a character outside printable ASCII is refused.
    #[test]
    fn comments_break_at_every_line_end_and_stay_ascii() {
        let s = vec![vec![[0.5, 0.0]]];
        let point = [Point { frequency: 1.0, s: &s }];
        let text = write(1, &point, Format::RealImaginary, 50.0, &["a\rb\r\nc\nd".into()]).unwrap();
        assert_eq!(text.lines().take(4).collect::<Vec<_>>(), ["! a", "! b", "! c", "! d"]);
        // Every line ends in CR LF, as the specification asks, and no other CR or LF is left.
        assert!(text.ends_with("\r\n") && !text.replace("\r\n", "").contains(['\r', '\n']), "{text:?}");
        for bad in ["reference: 50 Ω", "bell\u{7}", "nul\u{0}"] {
            let e = write(1, &point, Format::RealImaginary, 50.0, &[bad.into()]).unwrap_err();
            assert!(e.contains("printable ASCII"), "{e}");
        }
    }

    /// A two-port's data line is by column (S11 S21 S12 S22), every number reads back exactly,
    /// and the option line names the format and resistance.
    #[test]
    fn a_two_port_line_is_by_column() {
        let s = vec![vec![[0.1, -0.2], [0.3, 0.4]], vec![[0.5, 0.6], [-0.7, 0.8]]];
        let text = write(2, &[Point { frequency: 1.5e9, s: &s }], Format::RealImaginary, 50.0, &["a comment\nover two lines".into()]).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[..3], ["! a comment", "! over two lines", "# HZ S RI R 50.0"]);
        assert_eq!(read_numbers(lines[3]), [1.5e9, 0.1, -0.2, 0.5, 0.6, 0.3, 0.4, -0.7, 0.8]);
        assert_eq!(lines.len(), 4);
    }

    /// Three and more ports go by row, at most four entries to a line: five ports take two lines
    /// a row, the frequency on the first line only.
    #[test]
    fn more_ports_go_by_row_four_entries_to_a_line() {
        let three: Vec<Vec<[f64; 2]>> = (0..3).map(|q| (0..3).map(|p| [(10 * q + p) as f64, 0.0]).collect()).collect();
        let text = write(3, &[Point { frequency: 1.0, s: &three }], Format::RealImaginary, 50.0, &[]).unwrap();
        let data: Vec<Vec<f64>> = text.lines().skip(1).map(read_numbers).collect();
        assert_eq!(data, [vec![1.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.0], vec![10.0, 0.0, 11.0, 0.0, 12.0, 0.0], vec![20.0, 0.0, 21.0, 0.0, 22.0, 0.0]]);

        let five: Vec<Vec<[f64; 2]>> = (0..5).map(|q| (0..5).map(|p| [(10 * q + p) as f64, 0.0]).collect()).collect();
        let text = write(5, &[Point { frequency: 2.0, s: &five }, Point { frequency: 3.0, s: &five }], Format::RealImaginary, 50.0, &[]).unwrap();
        let data: Vec<Vec<f64>> = text.lines().skip(1).map(read_numbers).collect();
        assert_eq!(data.len(), 2 * 5 * 2, "two lines a row, five rows, two frequencies");
        assert_eq!(data[0], [2.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.0, 3.0, 0.0]);
        assert_eq!(data[1], [4.0, 0.0]);
        assert_eq!(data[2], [10.0, 0.0, 11.0, 0.0, 12.0, 0.0, 13.0, 0.0]);
        assert_eq!(data[10][0], 3.0, "the second frequency leads its first line");
    }

    /// Magnitude and angle, and decibels: |S| = 0.5 at 90°, and zero written as a finite level.
    #[test]
    fn magnitude_angle_and_decibels() {
        let s = vec![vec![[0.0, 0.5]]];
        let ma = write(1, &[Point { frequency: 1.0, s: &s }], Format::MagnitudeAngle, 50.0, &[]).unwrap();
        assert_eq!(read_numbers(ma.lines().nth(1).unwrap()), [1.0, 0.5, 90.0]);
        let db = write(1, &[Point { frequency: 1.0, s: &s }], Format::DecibelAngle, 50.0, &[]).unwrap();
        let v = read_numbers(db.lines().nth(1).unwrap());
        assert!((v[1] - 20.0 * 0.5f64.log10()).abs() < 1e-12 && v[2] == 90.0, "{v:?}");
        let zero = vec![vec![[0.0, 0.0]]];
        let db = write(1, &[Point { frequency: 1.0, s: &zero }], Format::DecibelAngle, 50.0, &[]).unwrap();
        assert!(read_numbers(db.lines().nth(1).unwrap())[1].is_finite());
    }

    /// What would make a file no reader takes is refused.
    #[test]
    fn misfits_are_refused() {
        let s = vec![vec![[0.0; 2]; 2]; 2];
        let p = |frequency| Point { frequency, s: &s };
        assert!(write(0, &[], Format::RealImaginary, 50.0, &[]).is_err());
        assert!(write(MAX_PORTS + 1, &[], Format::RealImaginary, 50.0, &[]).is_err());
        assert!(write(2, &[], Format::RealImaginary, 0.0, &[]).is_err());
        assert!(write(2, &[], Format::RealImaginary, f64::NAN, &[]).is_err());
        assert!(write(3, &[p(1.0)], Format::RealImaginary, 50.0, &[]).is_err(), "a 2 × 2 matrix for 3 ports");
        assert!(write(2, &[p(2.0), p(1.0)], Format::RealImaginary, 50.0, &[]).is_err(), "descending");
        assert!(write(2, &[p(1.0), p(1.0)], Format::RealImaginary, 50.0, &[]).is_err(), "repeated");
        assert!(write(2, &[p(-1.0)], Format::RealImaginary, 50.0, &[]).is_err());
        let nan = vec![vec![[f64::NAN, 0.0]; 2]; 2];
        assert!(write(2, &[Point { frequency: 1.0, s: &nan }], Format::RealImaginary, 50.0, &[]).is_err());
        assert!(write(2, &[], Format::RealImaginary, 50.0, &[]).is_ok(), "an empty sweep is a header alone");
        // Misfits are refused before the text is reserved: many points of empty matrices for
        // the most ports would ask for gigabytes (more than a 32-bit `String` may hold).
        let empty: Vec<Vec<[f64; 2]>> = Vec::new();
        let many: Vec<Point<'_>> = (1..=43).map(|k| Point { frequency: f64::from(k), s: &empty }).collect();
        assert!(write(MAX_PORTS, &many, Format::RealImaginary, 50.0, &[]).unwrap_err().contains("is not 1000 × 1000"));
    }

    /// Magnitudes neither overflow nor underflow: |S| of 1e200 is written as itself, not as an
    /// infinity turned to 0, and of 1e-200 as −4000 dB.
    #[test]
    fn extreme_magnitudes_are_written_as_they_are() {
        let s = vec![vec![[1e200, 0.0]]];
        let ma = write(1, &[Point { frequency: 1.0, s: &s }], Format::MagnitudeAngle, 50.0, &[]).unwrap();
        assert_eq!(read_numbers(ma.lines().nth(1).unwrap())[1], 1e200);
        let s = vec![vec![[1e-200, 0.0]]];
        let db = write(1, &[Point { frequency: 1.0, s: &s }], Format::DecibelAngle, 50.0, &[]).unwrap();
        assert!((read_numbers(db.lines().nth(1).unwrap())[1] + 4000.0).abs() < 1e-9, "{db}");
        // A subnormal magnitude keeps its own level; only zero takes the floor.
        let level = |v: f64| {
            let s = vec![vec![[v, 0.0]]];
            read_numbers(write(1, &[Point { frequency: 1.0, s: &s }], Format::DecibelAngle, 50.0, &[]).unwrap().lines().nth(1).unwrap())[1]
        };
        assert!((level(1e-310) + 6200.0).abs() < 1e-9, "{}", level(1e-310));
        assert_eq!(level(0.0), 20.0 * f64::MIN_POSITIVE.log10());
        // Finite parts whose magnitude passes f64::MAX: RI and DB are written, MA is refused
        // rather than writing the overflowed magnitude.
        let s = vec![vec![[f64::MAX, f64::MAX]]];
        let point = [Point { frequency: 1.0, s: &s }];
        assert_eq!(read_numbers(write(1, &point, Format::RealImaginary, 50.0, &[]).unwrap().lines().nth(1).unwrap())[1], f64::MAX);
        let db = read_numbers(write(1, &point, Format::DecibelAngle, 50.0, &[]).unwrap().lines().nth(1).unwrap());
        assert!((db[1] - 20.0 * f64::MAX.log10() - 10.0 * 2f64.log10()).abs() < 1e-9 && db[2] == 45.0, "{db:?}");
        let e = write(1, &point, Format::MagnitudeAngle, 50.0, &[]).unwrap_err();
        assert!(e.contains("too large to write as MA"), "{e}");
    }
}
