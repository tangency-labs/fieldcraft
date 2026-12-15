//! Loopback JSON-lines control server: one request per line, one reply per line. Agents and
//! tests drive the app through it; the UI thread answers each request between frames
//! (`fieldcraft_ui_egui::control`).
//!
//! On macOS the server holds a process activity while it runs ([`awake`]): a locked screen or a
//! covered window otherwise gets the app App Napped (priority 4, the background band), and under
//! load its threads get no CPU, so connections are not even accepted. To check it by hand: start
//! `fieldcraft --control PORT`, lock the screen (or cover the window) while something loads the
//! CPU (a cargo build), then `ps -o pid,pri -p <pid>` stays well above 4 and a request such as
//! `{"id":1,"method":"ui.inspect"}` is answered at once.
//!
//! Adapted from SolidCraft's `apps/solidcraft/src/control_server.rs` (MIT OR Apache-2.0), see
//! ATTRIBUTION.md.

use std::io::{BufRead, BufReader, Write};
use std::net::{TcpListener, TcpStream};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{Sender, channel};
use std::time::Duration;

use fieldcraft_ui_egui::ControlRequest;
use serde_json::{Value, json};

/// Longest request line (bytes).
const MAX_LINE: usize = 16 * 1024 * 1024;
/// Connections served at once. The channel has no authentication beyond being bound to
/// loopback, so a flood must not be able to spawn threads without end.
const MAX_CONNECTIONS: usize = 16;
/// Lines that are not JSON before the connection is closed, so garbage cannot loop forever.
const MAX_BAD_LINES: usize = 8;
/// How long a request waits for the UI thread.
pub const REPLY_TIMEOUT: Duration = Duration::from_secs(60);

static OPEN: AtomicUsize = AtomicUsize::new(0);

/// Wakes the window to take a request: its context's repaint, or a docked guest's waker.
pub type Wake = Arc<dyn Fn() + Send + Sync>;

/// Listen on `port`, handing each request to the window's inbox through `tx` and waking it with
/// `wake`.
pub fn start(port: u16, tx: Sender<ControlRequest>, wake: Wake) {
    let listener = match TcpListener::bind(("127.0.0.1", port)) {
        Ok(l) => l,
        Err(e) => {
            eprintln!("fieldcraft: control server failed to bind 127.0.0.1:{port}: {e}");
            return;
        }
    };
    eprintln!("fieldcraft: control server listening on 127.0.0.1:{port}");
    awake::hold();
    listen(listener, tx, wake, REPLY_TIMEOUT);
}

/// Accept connections on `listener` on a thread of their own, each served on its own thread;
/// a request no one answers within `timeout` gets a timeout reply.
fn listen(listener: TcpListener, tx: Sender<ControlRequest>, wake: Wake, timeout: Duration) {
    std::thread::spawn(move || {
        for stream in listener.incoming().flatten() {
            if OPEN.fetch_add(1, Ordering::Relaxed) >= MAX_CONNECTIONS {
                OPEN.fetch_sub(1, Ordering::Relaxed);
                let mut refused = stream;
                let _ = writeln!(refused, "{}", json!({"ok": false, "error": "too many connections"}));
                continue;
            }
            let tx = tx.clone();
            let wake = Arc::clone(&wake);
            std::thread::spawn(move || {
                serve(stream, tx, wake, timeout);
                OPEN.fetch_sub(1, Ordering::Relaxed);
            });
        }
    });
}

/// Keeps the process out of App Nap while the control server runs.
#[cfg(target_os = "macos")]
mod awake {
    use std::cell::OnceCell;

    use objc2::rc::Retained;
    use objc2::runtime::ProtocolObject;
    use objc2_foundation::{NSActivityOptions, NSObjectProtocol, NSProcessInfo, NSString};

    thread_local! {
        /// The activity's token. The server runs until the process ends and the token is not
        /// `Send`, so it stays with the thread that started the server (the main thread); the
        /// activity ends when the token is released or the process exits.
        static ACTIVITY: OnceCell<Retained<ProtocolObject<dyn NSObjectProtocol>>> = const { OnceCell::new() };
    }

    /// Begin the activity (once per thread): user-initiated work, so macOS does not nap the
    /// app; idle system sleep stays allowed.
    pub fn hold() {
        ACTIVITY.with(|token| {
            token.get_or_init(|| {
                NSProcessInfo::processInfo().beginActivityWithOptions_reason(
                    NSActivityOptions::UserInitiatedAllowingIdleSystemSleep,
                    &NSString::from_str("FieldCraft control channel"),
                )
            });
        });
    }

    /// Whether this thread holds the activity.
    #[cfg(test)]
    pub fn held() -> bool {
        ACTIVITY.with(|token| token.get().is_some())
    }
}

/// App Nap is macOS only.
#[cfg(not(target_os = "macos"))]
mod awake {
    pub fn hold() {}
}

/// One line without its newline, or `None` at the end of the stream. A client that sends
/// gigabytes with no newline would otherwise make this thread allocate until the process is
/// killed, so the line is refused as soon as it passes `max`.
fn read_line(r: &mut impl BufRead, max: usize) -> std::io::Result<Option<Vec<u8>>> {
    let mut line = Vec::new();
    loop {
        let (done, used) = {
            let available = r.fill_buf()?;
            if available.is_empty() {
                return Ok((!line.is_empty()).then_some(line));
            }
            match available.iter().position(|b| *b == b'\n') {
                Some(i) => {
                    line.extend_from_slice(available.get(..i).unwrap_or(&[]));
                    (true, i + 1)
                }
                None => {
                    line.extend_from_slice(available);
                    (false, available.len())
                }
            }
        };
        r.consume(used);
        if line.len() > max {
            return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "request too large"));
        }
        if done {
            return Ok(Some(line));
        }
    }
}

/// Hand one request to the window and wait for its reply: at most `timeout` for the window to
/// take it, then however long the job it started runs (the job always answers, even when
/// cancelled). `None` when the window is gone. Never call it on the window's thread.
pub fn request(tx: &Sender<ControlRequest>, wake: &dyn Fn(), method: String, params: Value, timeout: Duration) -> Option<Value> {
    // The reply's channel is this thread's: it waits on it, the window only sends.
    let (rtx, rrx) = channel();
    tx.send(ControlRequest::new(method, params, rtx)).ok()?;
    wake();
    let r = rrx.recv_timeout(timeout).unwrap_or_else(|_| json!({"ok": false, "error": "timeout"}));
    if r.get(fieldcraft_ui_egui::control::PENDING).is_none() {
        return Some(r);
    }
    Some(rrx.recv().unwrap_or_else(|_| json!({"ok": false, "error": "the job ended without a reply"})))
}

fn serve(stream: TcpStream, tx: Sender<ControlRequest>, wake: Wake, timeout: Duration) {
    let Ok(read) = stream.try_clone() else { return };
    let mut out = stream;
    let mut reader = BufReader::new(read);
    let mut bad = 0usize;
    loop {
        let line = match read_line(&mut reader, MAX_LINE) {
            Ok(Some(l)) => String::from_utf8_lossy(&l).into_owned(),
            Ok(None) => break,
            Err(e) => {
                let _ = writeln!(out, "{}", json!({"ok": false, "error": e.to_string()}));
                break;
            }
        };
        if line.trim().is_empty() {
            continue;
        }
        let reply = match serde_json::from_str::<Value>(&line) {
            Ok(msg) => {
                let id = msg.get("id").cloned().unwrap_or(Value::Null);
                let method = msg.get("method").and_then(Value::as_str).unwrap_or("").to_string();
                let params = msg.get("params").cloned().unwrap_or(json!({}));
                let Some(mut r) = request(&tx, wake.as_ref(), method, params, timeout) else { break };
                if let Some(o) = r.as_object_mut() {
                    o.insert("id".into(), id);
                }
                r
            }
            Err(e) => {
                bad += 1;
                json!({"ok": false, "error": format!("bad JSON: {e}")})
            }
        };
        if writeln!(out, "{reply}").is_err() || bad >= MAX_BAD_LINES {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use std::sync::mpsc::Receiver;

    use super::*;

    /// A request longer than the cap is refused instead of allocated.
    #[test]
    fn lines_past_the_cap_are_refused() {
        let flood = vec![b'A'; MAX_LINE + 2];
        let mut r = BufReader::new(flood.as_slice());
        let e = read_line(&mut r, MAX_LINE).unwrap_err();
        assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
    }

    /// Lines split on newlines, blank lines kept, no trailing newline needed; a line spanning
    /// several reads arrives whole.
    #[test]
    fn lines_split_on_newlines() {
        let text = b"{\"a\":1}\n\n{\"b\":2}\nlast".to_vec();
        let mut r = BufReader::with_capacity(3, text.as_slice());
        let mut got = Vec::new();
        while let Some(line) = read_line(&mut r, MAX_LINE).unwrap() {
            got.push(String::from_utf8(line).unwrap());
        }
        assert_eq!(got, vec!["{\"a\":1}", "", "{\"b\":2}", "last"]);
        let mut r = BufReader::with_capacity(4, b"0123456789\n".as_slice());
        assert!(read_line(&mut r, 5).is_err());
    }

    /// A server on an ephemeral port whose replies wait at most `timeout`.
    fn server(timeout: Duration) -> (u16, Receiver<ControlRequest>) {
        let listener = TcpListener::bind(("127.0.0.1", 0)).unwrap();
        let port = listener.local_addr().unwrap().port();
        let (tx, rx) = channel();
        listen(listener, tx, Arc::new(|| {}), timeout);
        (port, rx)
    }

    fn ask(port: u16, line: &str) -> Value {
        let stream = TcpStream::connect(("127.0.0.1", port)).unwrap();
        stream.set_read_timeout(Some(Duration::from_secs(10))).unwrap();
        let mut out = stream.try_clone().unwrap();
        writeln!(out, "{line}").unwrap();
        let mut reply = String::new();
        BufReader::new(stream).read_line(&mut reply).unwrap();
        serde_json::from_str(&reply).unwrap()
    }

    /// Requests are answered with no frame ever run (the context below never paints, as with a
    /// locked screen): the window's thread only has to take them off the channel. A connection
    /// opened after others have been served is accepted and answered too.
    #[test]
    fn requests_are_answered_without_a_frame() {
        let (port, rx) = server(REPLY_TIMEOUT);
        std::thread::spawn(move || {
            for req in rx {
                let _ = req.reply.send(json!({"ok": true, "method": req.method}));
            }
        });
        for id in 1..=3 {
            let r = ask(port, &format!(r#"{{"id":{id},"method":"ui.inspect"}}"#));
            assert_eq!(r, json!({"id": id, "ok": true, "method": "ui.inspect"}));
        }
    }

    /// Starting the server holds the activity that keeps macOS from napping the app.
    #[cfg(target_os = "macos")]
    #[test]
    fn the_server_keeps_the_app_awake() {
        assert!(!awake::held());
        let _rx = start(0, egui::Context::default());
        assert!(awake::held());
    }

    /// A request nobody takes is answered with a timeout by the server's own thread.
    #[test]
    fn an_unanswered_request_times_out() {
        let (port, _rx) = server(Duration::from_millis(50));
        let r = ask(port, r#"{"id":7,"method":"ui.inspect"}"#);
        assert_eq!(r, json!({"id": 7, "ok": false, "error": "timeout"}));
    }
}
