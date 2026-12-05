//! Guided recorder for SpaceMouse reference traces (the fixtures for the replay tests).
//!
//! `cargo run -p fieldcraft-spacemouse-hid --example record` walks the person through a fixed
//! list of named takes (rest, each axis alone slow and fast, combined tilt and pan, a twitchy
//! hand, a long orbit, button taps). Each take has a countdown, starts on Enter and is written as
//! one JSON file, `<out>/<take>.json`; `<out>/README.md` documents the schema.
//!
//! Options: `--out DIR` (default `tests/fixtures/spacemouse-traces` at the repository root),
//! `--take NAME` (record only that take again), `--list` (print the takes and which exist, no
//! device needed), `--help`.
//!
//! Read only: it uses [`SpaceMouse::start`] and [`SpaceMouse::poll`], so it never writes to the
//! device and the vendor driver keeps working. `poll` keeps only the newest motion sample, so the
//! recorder polls every half millisecond and stores each report's sequence number; a gap in `seq`
//! means a report was missed (the count is printed after every take).

#[cfg(target_arch = "wasm32")]
fn main() {}

#[cfg(not(target_arch = "wasm32"))]
fn main() {
    native::run();
}

#[cfg(not(target_arch = "wasm32"))]
mod native {
    use std::io::{BufRead, Write};
    use std::path::{Path, PathBuf};
    use std::time::{Duration, Instant};

    use fieldcraft_spacemouse_hid::{AXES, DeviceEvent, DeviceSummary, SpaceMouse};

    /// The counts a firm push reaches on the device the reference traces were recorded on (350 on
    /// every axis). Same value as
    /// `fieldcraft_spacemouse_hid::report::DEFAULT_FULL_SCALE`.
    const FULL_SCALE_HINT: u32 = 350;
    const COUNTDOWN_SECS: u64 = 3;
    const POLL_PAUSE: Duration = Duration::from_micros(500);
    const AXIS_NAMES: [&str; AXES] = ["tx", "ty", "tz", "rx", "ry", "rz"];

    /// What a take asks the person to do.
    struct Take {
        name: &'static str,
        secs: u64,
        /// The axis that should dominate, when the take moves one axis alone.
        expect: Option<usize>,
        instruction: &'static str,
    }

    const REST: &str = "Take your hand OFF the cap and keep the desk still. Do not touch the desk or the cable.";

    const TAKES: &[Take] = &[
        Take { name: "rest", secs: 5, expect: None, instruction: REST },
        Take {
            name: "tx-slow",
            secs: 12,
            expect: Some(0),
            instruction: "Push the cap SIDEWAYS (right, back to centre, left, back to centre) slowly, about 2 s per push. Do it 2 times. Keep every other motion out.",
        },
        Take {
            name: "tx-fast",
            secs: 8,
            expect: Some(0),
            instruction: "Push the cap SIDEWAYS (right, centre, left, centre) fast and firm, about half a second per push. Do it 2 times.",
        },
        Take {
            name: "ty-slow",
            secs: 12,
            expect: Some(1),
            instruction: "Push the cap FORWARD, back to centre, then pull it BACK toward you, back to centre, slowly (about 2 s per push). Do it 2 times.",
        },
        Take {
            name: "ty-fast",
            secs: 8,
            expect: Some(1),
            instruction: "Push the cap FORWARD, centre, BACK toward you, centre, fast and firm. Do it 2 times.",
        },
        Take {
            name: "tz-slow",
            secs: 12,
            expect: Some(2),
            instruction: "Press the cap DOWN, back to centre, then lift it UP, back to centre, slowly (about 2 s each). Do it 2 times.",
        },
        Take {
            name: "tz-fast",
            secs: 8,
            expect: Some(2),
            instruction: "Press the cap DOWN, centre, lift it UP, centre, fast and firm. Do it 2 times.",
        },
        Take {
            name: "rx-slow",
            secs: 12,
            expect: Some(3),
            instruction: "TILT the cap forward, back to centre, then tilt it back toward you, back to centre, slowly. Do it 2 times. No sideways tilt, no twist.",
        },
        Take {
            name: "rx-fast",
            secs: 8,
            expect: Some(3),
            instruction: "TILT the cap forward, centre, back toward you, centre, fast and firm. Do it 2 times.",
        },
        Take {
            name: "ry-slow",
            secs: 12,
            expect: Some(4),
            instruction: "TILT the cap to the RIGHT, back to centre, then to the LEFT, back to centre, slowly. Do it 2 times. No forward tilt, no twist.",
        },
        Take { name: "ry-fast", secs: 8, expect: Some(4), instruction: "TILT the cap right, centre, left, centre, fast and firm. Do it 2 times." },
        Take {
            name: "rz-slow",
            secs: 12,
            expect: Some(5),
            instruction: "TWIST the cap clockwise, back to centre, then counter-clockwise, back to centre, slowly. Do it 2 times. Flat twist only, like turning a knob.",
        },
        Take {
            name: "rz-fast",
            secs: 8,
            expect: Some(5),
            instruction: "TWIST the cap clockwise, centre, counter-clockwise, centre, fast and firm. Do it 2 times.",
        },
        Take {
            name: "tilt-pan",
            secs: 12,
            expect: None,
            instruction: "Combined move: TILT the cap forward and push it SIDEWAYS at the same time, ease off, then the opposite way. A natural 'look around' movement, 3 or 4 times.",
        },
        Take {
            name: "twitchy",
            secs: 10,
            expect: None,
            instruction: "Be deliberately NOISY: rest your hand on the cap and let it tremble, make small nervous nudges in all directions, a few accidental bumps. Imagine too much coffee.",
        },
        Take {
            name: "orbit",
            secs: 20,
            expect: None,
            instruction: "One long SMOOTH orbit: tilt and twist the cap in a slow continuous circle, like circling a model, for the whole 20 s. Stay smooth, no stops.",
        },
        Take {
            name: "buttons",
            secs: 10,
            expect: None,
            instruction: "BUTTONS: with the other hand tap each button on the device once, quickly, one after the other, then press and hold one for about a second. If the device has no buttons, just wait.",
        },
    ];

    /// One recorded report.
    #[derive(Debug, Clone, PartialEq)]
    pub(super) struct Sample {
        pub t_ms: f64,
        pub axes: [i16; AXES],
        pub buttons: u32,
        /// The device layer's report counter; `None` for a button-edge sample.
        pub seq: Option<u64>,
    }

    fn json_escape(s: &str) -> String {
        let mut out = String::with_capacity(s.len());
        for c in s.chars() {
            match c {
                '"' => out.push_str("\\\""),
                '\\' => out.push_str("\\\\"),
                '\n' => out.push_str("\\n"),
                '\r' => out.push_str("\\r"),
                '\t' => out.push_str("\\t"),
                c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
                c => out.push(c),
            }
        }
        out
    }

    /// The trace file text: one sample per line so diffs and `grep` stay readable.
    pub(super) fn trace_json(take: &str, device: &DeviceSummary, samples: &[Sample]) -> String {
        let mut out = String::new();
        out.push_str("{\n");
        out.push_str("  \"format_version\": 1,\n");
        out.push_str(&format!("  \"take\": \"{}\",\n", json_escape(take)));
        out.push_str(&format!(
            "  \"device\": {{\"name\": \"{}\", \"vid\": {}, \"pid\": {}}},\n",
            json_escape(&device.name),
            device.vendor_id,
            device.product_id
        ));
        out.push_str(&format!("  \"full_scale_hint\": {FULL_SCALE_HINT},\n"));
        out.push_str("  \"samples\": [");
        for (i, s) in samples.iter().enumerate() {
            out.push_str(if i == 0 { "\n    " } else { ",\n    " });
            let a = s.axes;
            out.push_str(&format!(
                "{{\"t_ms\": {:.3}, \"axes\": [{}, {}, {}, {}, {}, {}], \"buttons\": {}",
                s.t_ms, a[0], a[1], a[2], a[3], a[4], a[5], s.buttons
            ));
            if let Some(seq) = s.seq {
                out.push_str(&format!(", \"seq\": {seq}"));
            }
            out.push('}');
        }
        out.push_str(if samples.is_empty() { "]\n}\n" } else { "\n  ]\n}\n" });
        out
    }

    const README: &str = "\
# SpaceMouse reference traces

Raw recordings from a real 3Dconnexion device, made with
`cargo run -p fieldcraft-spacemouse-hid --example record`. They are fixtures for the replay
tests: nothing here is processed, scaled or filtered.

One file per take (`rest`, `tx-slow`, `tx-fast`, ... `orbit`, `buttons`); `record --list` shows
the full list and what each take asks for. Re-record one take with `record --take NAME`.

## Schema

```json
{
  \"format_version\": 1,
  \"take\": \"tx-slow\",
  \"device\": {\"name\": \"Universal Receiver\", \"vid\": 9583, \"pid\": 50770},
  \"full_scale_hint\": 350,
  \"samples\": [
    {\"t_ms\": 12.345, \"axes\": [0, 0, 0, 0, 0, 0], \"buttons\": 0, \"seq\": 1}
  ]
}
```

- `device`: product name from the id table, USB vendor id and product id (decimal).
- `full_scale_hint`: raw counts a firm push peaks around on this device (350 on the SpaceMouse Wireless the reference traces were recorded on). It is
  a hint for normalising, not a hard limit; peaks can exceed it.
- `samples`: every report the recorder saw, in time order.
  - `t_ms`: milliseconds since the take started (the countdown is not recorded), 3 decimals.
  - `axes`: raw signed counts `[tx, ty, tz, rx, ry, rz]` in the device frame (translation
    x, y, z then rotation x, y, z), exactly as the device layer reports them.
  - `buttons`: bit mask of pressed buttons, bit n = button n.
  - `seq`: the device layer's report counter (counts from 1 since the device connected). A gap
    between two neighbours means the recorder missed reports in between. Absent on samples that
    were added for a button press or release (see below).
- A button press or release is stored as its own sample at the time of the edge, carrying the
  newest axes if they are fresh (under 120 ms old) and zeros otherwise, with the new `buttons`
  state and no `seq`.
- The device sends nothing while the cap rests: a gap with no samples means rest. A replay
  should treat a value older than 120 ms as zero, as the live code does.
";

    /// Where traces go by default: `tests/fixtures/spacemouse-traces` at the repository root.
    fn default_out() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/spacemouse-traces")
    }

    struct Options {
        out: PathBuf,
        take: Option<String>,
        list: bool,
    }

    fn usage() {
        println!(
            "record: guided SpaceMouse trace recorder\n\n  --out DIR     output folder (default tests/fixtures/spacemouse-traces)\n  --take NAME   record only this take (see --list)\n  --list        list the takes and whether each is already recorded\n  --help        this text"
        );
    }

    fn parse_args(args: impl IntoIterator<Item = String>) -> Result<Options, String> {
        let mut opts = Options { out: default_out(), take: None, list: false };
        let mut args = args.into_iter();
        while let Some(a) = args.next() {
            match a.as_str() {
                "--list" => opts.list = true,
                "--out" => opts.out = PathBuf::from(args.next().ok_or("--out needs a folder")?),
                "--take" => opts.take = Some(args.next().ok_or("--take needs a name (see --list)")?),
                "--help" | "-h" => {
                    usage();
                    std::process::exit(0);
                }
                other => return Err(format!("unknown option {other} (try --help)")),
            }
        }
        Ok(opts)
    }

    pub fn run() {
        let opts = match parse_args(std::env::args().skip(1)) {
            Ok(o) => o,
            Err(e) => {
                eprintln!("{e}");
                std::process::exit(2);
            }
        };
        if opts.list {
            list(&opts.out);
            return;
        }
        let selected: Vec<&Take> = match &opts.take {
            Some(name) => match TAKES.iter().find(|t| t.name == name) {
                Some(t) => vec![t],
                None => {
                    eprintln!("no take called {name}; the takes are: {}", TAKES.iter().map(|t| t.name).collect::<Vec<_>>().join(", "));
                    std::process::exit(2);
                }
            },
            None => TAKES.iter().collect(),
        };
        if let Err(e) = record_session(&opts.out, &selected) {
            eprintln!("error: {e}");
            std::process::exit(1);
        }
    }

    fn list(out: &Path) {
        println!("Takes (output folder {}):", out.display());
        let total: u64 = TAKES.iter().map(|t| t.secs + COUNTDOWN_SECS).sum();
        for t in TAKES {
            let done = out.join(format!("{}.json", t.name)).exists();
            println!("  {:<9} {:>2} s  {}  {}", t.name, t.secs, if done { "[recorded]" } else { "[missing] " }, t.instruction);
        }
        println!("About {} s of recording plus the time you take between takes.", total);
    }

    fn read_line() -> Option<String> {
        let mut line = String::new();
        match std::io::stdin().lock().read_line(&mut line) {
            Ok(0) | Err(_) => None,
            Ok(_) => Some(line.trim().to_ascii_lowercase()),
        }
    }

    fn record_session(out: &Path, takes: &[&Take]) -> Result<(), String> {
        std::fs::create_dir_all(out).map_err(|e| format!("cannot create {}: {e}", out.display()))?;
        // The format description, unless the folder already has one (kept as it is: it may be
        // the committed one, edited since).
        let readme = out.join("README.md");
        if !readme.exists() {
            std::fs::write(&readme, README.replace('\n', "\r\n")).map_err(|e| format!("cannot write README.md: {e}"))?;
        }

        let sm = SpaceMouse::start().map_err(|e| format!("could not start the reader thread: {e}"))?;
        println!("Looking for the SpaceMouse (leave 3DxWare running)...");
        let mut device: Option<DeviceSummary> = None;
        let wait_until = Instant::now() + Duration::from_secs(6);
        while device.is_none() && Instant::now() < wait_until {
            note_events(&sm, &mut device);
            std::thread::sleep(Duration::from_millis(20));
        }
        let Some(found) = device.clone() else {
            return Err("no SpaceMouse found. Plug in the receiver, wiggle the cap once, and run again.".into());
        };
        println!("Found: {} ({:04x}:{:04x})\n", found.name, found.vendor_id, found.product_id);
        println!("{} take(s). At each prompt: Enter = start, s = skip this take, q = quit.\n", takes.len());

        for (i, take) in takes.iter().enumerate() {
            println!("=== Take {} of {}: {} ({} s) ===\n{}\n", i + 1, takes.len(), take.name, take.secs, take.instruction);
            loop {
                print!("Press Enter when ready (s = skip, q = quit): ");
                let _ = std::io::stdout().flush();
                match read_line().as_deref() {
                    None | Some("q") => {
                        println!("Stopped. Takes already written are kept.");
                        return Ok(());
                    }
                    Some("s") => break,
                    Some(_) => {}
                }
                for n in (1..=COUNTDOWN_SECS).rev() {
                    println!("  {n}...");
                    std::thread::sleep(Duration::from_secs(1));
                }
                println!("  GO!");
                let result = capture(&sm, take, &mut device);
                println!("  Done.");
                let dev = device.clone().unwrap_or_else(|| found.clone());
                let path = out.join(format!("{}.json", take.name));
                report(take, &result);
                if result.disconnected {
                    // An interrupted take is not a trace of the movement: never saved.
                    println!("  The device disconnected during the take, so it is not saved. Let's do it again.\n");
                    continue;
                }
                print!("Keep it? Enter = keep, r = redo: ");
                let _ = std::io::stdout().flush();
                match read_line().as_deref() {
                    // The input ended (Ctrl+Z, Ctrl+D or a closed pipe): stop without writing,
                    // so an unattended prompt never overwrites a take.
                    None => {
                        println!("\nStopped. This take was not saved; takes already written are kept.");
                        return Ok(());
                    }
                    Some("r") => {
                        println!();
                        continue;
                    }
                    Some(_) => {}
                }
                std::fs::write(&path, trace_json(take.name, &dev, &result.samples).replace('\n', "\r\n"))
                    .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
                println!("Saved {}\n", path.display());
                break;
            }
        }
        println!("All done. Thank you! The traces are in {}", out.display());
        Ok(())
    }

    fn note_events(sm: &SpaceMouse, device: &mut Option<DeviceSummary>) {
        for e in sm.poll().events {
            match e {
                DeviceEvent::Connected(d) => *device = Some(d),
                DeviceEvent::Disconnected => *device = None,
                DeviceEvent::Buttons { .. } => {}
            }
        }
    }

    struct Capture {
        samples: Vec<Sample>,
        missed: u64,
        disconnected: bool,
    }

    fn since_ms(at: Instant, start: Instant) -> f64 {
        at.saturating_duration_since(start).as_secs_f64() * 1000.0 // unit-factors: milliseconds for the printed log, not a model quantity
    }

    fn capture(sm: &SpaceMouse, take: &Take, device: &mut Option<DeviceSummary>) -> Capture {
        // Throw away what piled up while the person was reading, remember where the counter is.
        let stale = sm.poll();
        let mut last_seq = stale.motion.map_or(0, |m| m.sequence);
        let mut latest: Option<(Instant, [i16; AXES])> = None;
        for e in stale.events {
            match e {
                DeviceEvent::Connected(d) => *device = Some(d),
                DeviceEvent::Disconnected => *device = None,
                DeviceEvent::Buttons { .. } => {}
            }
        }
        let start = Instant::now();
        let end = start + Duration::from_secs(take.secs);
        let mut samples = Vec::new();
        let (mut missed, mut disconnected, mut last_print) = (0u64, false, u64::MAX);
        while Instant::now() < end {
            let polled = sm.poll();
            for e in polled.events {
                match e {
                    DeviceEvent::Connected(d) => *device = Some(d),
                    DeviceEvent::Disconnected => disconnected = true,
                    // Only what happened inside the take's window becomes a row.
                    DeviceEvent::Buttons { state, at, .. } if at >= start && at <= end => {
                        // Motion is stale once it is REST_TIMEOUT old or older (as the device
                        // layer reads it), so a button edge copies only fresher axes.
                        let axes = latest
                            .filter(|(t, _)| at.saturating_duration_since(*t) < fieldcraft_spacemouse_hid::REST_TIMEOUT)
                            .map_or([0; AXES], |(_, a)| a);
                        samples.push(Sample { t_ms: since_ms(at, start), axes, buttons: state, seq: None });
                    }
                    DeviceEvent::Buttons { .. } => {}
                }
            }
            if let Some(m) = polled.motion.filter(|m| m.sequence > last_seq && m.at >= start && m.at <= end) {
                if last_seq != 0 {
                    missed += m.sequence - last_seq - 1;
                }
                last_seq = m.sequence;
                latest = Some((m.at, m.axes));
                samples.push(Sample { t_ms: since_ms(m.at, start), axes: m.axes, buttons: m.buttons, seq: Some(m.sequence) });
            }
            let left = end.saturating_duration_since(Instant::now()).as_secs() + 1;
            if left != last_print {
                last_print = left;
                println!("  recording... {left} s left");
            }
            std::thread::sleep(POLL_PAUSE);
        }
        samples.sort_by(|a, b| a.t_ms.total_cmp(&b.t_ms));
        Capture { samples, missed, disconnected }
    }

    /// Peak absolute count per axis.
    pub(super) fn peaks(samples: &[Sample]) -> [u32; AXES] {
        let mut p = [0u32; AXES];
        for s in samples {
            for (peak, v) in p.iter_mut().zip(s.axes) {
                *peak = (*peak).max(i32::from(v).unsigned_abs());
            }
        }
        p
    }

    fn report(take: &Take, c: &Capture) {
        let p = peaks(&c.samples);
        println!(
            "  {} samples, peaks {} , {} missed report(s){}",
            c.samples.len(),
            AXIS_NAMES.iter().zip(p).map(|(n, v)| format!("{n}={v}")).collect::<Vec<_>>().join(" "),
            c.missed,
            if c.disconnected { ", DEVICE DISCONNECTED during the take" } else { "" }
        );
        if take.name == "rest" {
            if p.iter().any(|&v| v > 0) {
                println!("  Note: the device moved during the rest take. Redo it if the cap or desk was touched.");
            }
        } else if take.name == "buttons" {
            if !c.samples.iter().any(|s| s.seq.is_none()) {
                println!("  Note: no button events seen. Redo it if you pressed buttons.");
            }
        } else if c.samples.is_empty() {
            println!("  Note: nothing was recorded. Is the device awake? Redo this take.");
        } else if let Some(want) = take.expect {
            let top = p.iter().enumerate().max_by_key(|(_, v)| **v).map_or(0, |(i, _)| i);
            if top != want {
                println!(
                    "  Note: expected {} to dominate but {} did. Fine if you moved as asked, but say so when you hand the traces over.",
                    AXIS_NAMES[want], AXIS_NAMES[top]
                );
            }
        }
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        fn dev() -> DeviceSummary {
            DeviceSummary { name: "Test \"cap\"\\1".into(), vendor_id: 0x256F, product_id: 0xC652, layout: Default::default() }
        }

        #[test]
        fn json_round_trips_through_a_parser() {
            let samples = vec![
                Sample { t_ms: 0.5, axes: [1, -2, 3, -4, 5, -6], buttons: 0, seq: Some(1) },
                Sample { t_ms: 12.3456, axes: [i16::MIN, i16::MAX, 0, 0, 0, 0], buttons: 3, seq: None },
            ];
            let text = trace_json("tx-slow", &dev(), &samples);
            let v: serde_json::Value = serde_json::from_str(&text).expect("valid JSON");
            assert_eq!(v["take"], "tx-slow");
            assert_eq!(v["device"]["name"], "Test \"cap\"\\1");
            assert_eq!(v["device"]["vid"], 0x256F);
            assert_eq!(v["device"]["pid"], 0xC652);
            assert_eq!(v["full_scale_hint"], 350);
            let s = v["samples"].as_array().expect("samples");
            assert_eq!(s.len(), 2);
            assert_eq!(s[0]["axes"], serde_json::json!([1, -2, 3, -4, 5, -6]));
            assert_eq!(s[0]["seq"], 1);
            assert_eq!(s[1]["axes"][0], i64::from(i16::MIN));
            assert_eq!(s[1]["buttons"], 3);
            assert!(s[1].get("seq").is_none());
            assert!((s[1]["t_ms"].as_f64().expect("t_ms") - 12.346).abs() < 1e-9);
        }

        #[test]
        fn empty_trace_is_valid_json() {
            let text = trace_json("rest", &dev(), &[]);
            let v: serde_json::Value = serde_json::from_str(&text).expect("valid JSON");
            assert_eq!(v["samples"].as_array().map(Vec::len), Some(0));
        }

        #[test]
        fn escapes_control_characters() {
            let d = DeviceSummary { name: "a\nb\u{1}".into(), vendor_id: 1, product_id: 2, layout: Default::default() };
            let v: serde_json::Value = serde_json::from_str(&trace_json("x", &d, &[])).expect("valid JSON");
            assert_eq!(v["device"]["name"], "a\nb\u{1}");
        }

        #[test]
        fn take_names_are_unique_file_safe_and_complete() {
            let mut names: Vec<&str> = TAKES.iter().map(|t| t.name).collect();
            assert!(names.iter().all(|n| n.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-')));
            names.sort_unstable();
            names.dedup();
            assert_eq!(names.len(), TAKES.len());
            for need in ["rest", "tilt-pan", "twitchy", "orbit", "buttons", "tx-slow", "rz-fast"] {
                assert!(names.contains(&need), "{need}");
            }
            assert!(TAKES.iter().all(|t| t.secs > 0 && !t.instruction.is_empty()));
        }

        #[test]
        fn peaks_use_absolute_values() {
            let s = [
                Sample { t_ms: 0.0, axes: [-200, 5, 0, 0, 0, i16::MIN], buttons: 0, seq: Some(1) },
                Sample { t_ms: 1.0, axes: [100, -7, 0, 0, 0, 0], buttons: 0, seq: Some(2) },
            ];
            assert_eq!(peaks(&s), [200, 7, 0, 0, 0, 32768]);
        }

        #[test]
        fn args_parse() {
            let o = parse_args(["--take".to_string(), "orbit".into(), "--out".into(), "x".into(), "--list".into()]).expect("ok");
            assert_eq!(o.take.as_deref(), Some("orbit"));
            assert_eq!(o.out, PathBuf::from("x"));
            assert!(o.list);
            assert!(parse_args(["--bogus".to_string()]).is_err());
            assert!(parse_args(["--take".to_string()]).is_err());
        }
    }
}
