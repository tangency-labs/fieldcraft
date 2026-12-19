//! The jobs worker: the app's own wasm, run in a dedicated Web Worker, which runs a job the page
//! sends ([`fieldcraft_engine::job`]) off the page's only thread.
//!
//! `job-worker.js` loads the page's wasm-bindgen script and instantiates the page's compiled wasm
//! in the worker ([`crate::jobs`] starts it), so the browser downloads and compiles the app once.
//! Its `main` comes here first: in a worker this runs jobs and never builds the window.
//!
//! The wire is one `Uint8Array` per message, its first byte saying what it is: the page sends a
//! job's request ([`REQUEST`]); the worker says it is [`READY`], sends the job's progress
//! ([`PROGRESS`], a [`fieldcraft_model::progress::State`] as JSON) at most once a frame, then its
//! reply ([`DONE`]) or why it has none ([`FAILED`], UTF-8).

use std::cell::Cell;

use fieldcraft_model::progress::{Progress, State};
use wasm_bindgen::{JsCast, closure::Closure};
use web_sys::{DedicatedWorkerGlobalScope, MessageEvent};

pub(crate) const READY: u8 = 0;
pub(crate) const REQUEST: u8 = 1;
pub(crate) const PROGRESS: u8 = 2;
pub(crate) const DONE: u8 = 3;
pub(crate) const FAILED: u8 = 4;

/// The shortest time between two progress messages (ms): a frame at 60 Hz, the most the page
/// shows.
const REPORT_INTERVAL_MS: f64 = 1000.0 / 60.0;

thread_local! {
    /// When the last progress message went (the worker's clock, ms).
    static REPORTED_AT: Cell<f64> = const { Cell::new(f64::NEG_INFINITY) };
}

/// `payload` behind its kind, as one message.
pub(crate) fn message(kind: u8, payload: &[u8]) -> js_sys::Uint8Array {
    let mut bytes = Vec::with_capacity(payload.len() + 1);
    bytes.push(kind);
    bytes.extend_from_slice(payload);
    js_sys::Uint8Array::from(bytes.as_slice())
}

fn scope() -> Option<DedicatedWorkerGlobalScope> {
    js_sys::global().dyn_into::<DedicatedWorkerGlobalScope>().ok()
}

fn post(kind: u8, payload: &[u8]) {
    if let Some(scope) = scope()
        && scope.post_message(&message(kind, payload)).is_err()
    {
        scope.close();
    }
}

/// The job's progress, sent on to the page at most once per [`REPORT_INTERVAL_MS`].
fn report(state: &State) {
    let now = js_sys::Date::now();
    if now - REPORTED_AT.with(Cell::get) < REPORT_INTERVAL_MS {
        return;
    }
    REPORTED_AT.with(|at| at.set(now));
    if let Ok(json) = serde_json::to_vec(state) {
        post(PROGRESS, &json);
    }
}

/// Run as the jobs worker when this wasm was started in a dedicated worker; false in a page.
pub(crate) fn serve() -> bool {
    let Some(scope) = scope() else { return false };
    let receive = Closure::<dyn FnMut(MessageEvent)>::new(move |event: MessageEvent| {
        let bytes = event.data().dyn_into::<js_sys::Uint8Array>().map(|b| b.to_vec()).unwrap_or_default();
        let Some((&REQUEST, request)) = bytes.split_first() else {
            post(FAILED, b"the jobs worker was sent no job");
            return;
        };
        let progress = Progress::new();
        progress.on_report(report);
        match fieldcraft_model::progress::scoped(Some(progress), || fieldcraft_engine::job::run(request)) {
            Ok(reply) => post(DONE, &reply),
            Err(e) => post(FAILED, e.to_string().as_bytes()),
        }
    })
    .into_js_value();
    scope.set_onmessage(Some(receive.unchecked_ref()));
    post(READY, &[]);
    true
}
