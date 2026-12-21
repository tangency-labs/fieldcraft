//! The page's end of the jobs worker ([`crate::job_worker`]): each job the window runs elsewhere
//! ([`fieldcraft_ui_egui::files::RunElsewhere`]) starts a dedicated worker from the page's own
//! wasm-bindgen script and compiled module, sends it the job's request, shows its progress in the
//! job's [`Progress`] and hands its reply to the window. Dropping the job terminates the worker:
//! the window's model was never touched, so a cancelled job leaves it as it was.
//!
//! Structure follows SolidCraft's `apps/solidcraft-web/src/form_check_worker.rs` (MIT OR
//! Apache-2.0), see ATTRIBUTION.md.

use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

use fieldcraft_model::progress::{Progress, State};
use fieldcraft_ui_egui::files::{JobDone, RunElsewhere};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use web_sys::{Event, MessageEvent, Worker, WorkerOptions, WorkerType};

use crate::job_worker::{DONE, FAILED, PROGRESS, READY, REQUEST, message};

/// The host service that runs the window's jobs in workers of their own.
pub(crate) fn run_elsewhere(ctx: egui::Context) -> RunElsewhere {
    Box::new(move |request: Vec<u8>, progress: Arc<Progress>, done: JobDone| {
        Job::start(&ctx, request, progress, done).map(|job| Box::new(job) as Box<dyn std::any::Any>)
    })
}

/// `href` names one of the app's own files next to the page: `fieldcraft-web[-<hash>]<suffix>`.
/// (`job-worker.js` checks again that it is on the page's origin and folder.)
fn app_file(href: &str, suffix: &str) -> bool {
    let name = href.rsplit('/').next().unwrap_or(href);
    let hash = name.strip_prefix("fieldcraft-web").and_then(|rest| rest.strip_suffix(suffix));
    hash.is_some_and(|h| h.is_empty() || h.strip_prefix('-').is_some_and(|h| !h.is_empty() && h.bytes().all(|b| b.is_ascii_hexdigit())))
}

/// One job in its worker.
struct Job {
    worker: Worker,
    _receive: Closure<dyn FnMut(MessageEvent)>,
    _failure: Closure<dyn FnMut(Event)>,
}

impl Job {
    fn start(ctx: &egui::Context, request: Vec<u8>, progress: Arc<Progress>, done: JobDone) -> Result<Job, String> {
        let document = web_sys::window().and_then(|w| w.document()).ok_or("the jobs worker: no page")?;
        // Trunk's preload links name the files this page runs.
        let link = |selector: &str| document.query_selector(selector).ok().flatten().and_then(|element| element.get_attribute("href"));
        let glue = link("link[rel='modulepreload'][href*='fieldcraft-web']").filter(|href| app_file(href, ".js"));
        let wasm = link("link[rel='preload'][href$='_bg.wasm']").filter(|href| app_file(href, "_bg.wasm"));
        let (Some(glue), Some(wasm)) = (glue, wasm) else { return Err("the jobs worker: the app's files aren't named on this page".into()) };
        let options = WorkerOptions::new();
        options.set_type(WorkerType::Module);
        let worker = Worker::new_with_options("job-worker.js", &options).map_err(|e| format!("could not start the jobs worker: {e:?}"))?;
        let start = js_sys::Object::new();
        let set = |key: &str, value: &JsValue| js_sys::Reflect::set(&start, &key.into(), value).is_ok();
        if !(set("glue", &glue.as_str().into()) && set("wasm", &wasm.as_str().into())) {
            worker.terminate();
            return Err("the jobs worker: could not name the app's files".into());
        }
        // The compiled module where the browser can send one (no second compile); else the
        // worker instantiates the wasm from its URL.
        let sent = set("module", &wasm_bindgen::module()) && worker.post_message(&start).is_ok();
        if !sent && !(js_sys::Reflect::delete_property(&start, &"module".into()).is_ok() && worker.post_message(&start).is_ok()) {
            worker.terminate();
            return Err("the jobs worker: could not send it the app".into());
        }
        // The reply goes to the window once; whatever the worker says after it is ignored.
        let done = Rc::new(RefCell::new(Some(done)));
        let finish = {
            let (done, ctx) = (done.clone(), ctx.clone());
            move |reply: Result<Vec<u8>, String>| {
                if let Some(done) = done.borrow_mut().take() {
                    done(reply);
                }
                ctx.request_repaint();
            }
        };
        let finish = Rc::new(finish);
        let mut request = Some(message(REQUEST, &request));
        let (to, finished) = (worker.clone(), finish.clone());
        let receive = Closure::<dyn FnMut(MessageEvent)>::new(move |event: MessageEvent| {
            let bytes = event.data().dyn_into::<js_sys::Uint8Array>().map(|b| b.to_vec()).unwrap_or_default();
            match bytes.split_first() {
                Some((&READY, _)) => {
                    if let Some(request) = request.take()
                        && to.post_message(&request).is_err()
                    {
                        finished(Err("could not send the job to its worker".into()));
                    }
                }
                // The window's progress toast shows it at its own pace, as for a job on a thread.
                Some((&PROGRESS, state)) => {
                    if let Ok(state) = serde_json::from_slice::<State>(state) {
                        progress.show(state);
                    }
                }
                Some((&DONE, reply)) => finished(Ok(reply.to_vec())),
                Some((&FAILED, why)) => finished(Err(String::from_utf8_lossy(why).into_owned())),
                _ => finished(Err("the jobs worker sent an unknown message".into())),
            }
        });
        let failure = Closure::<dyn FnMut(Event)>::new(move |event: Event| {
            event.prevent_default();
            finish(Err("the jobs worker could not start or stopped".into()));
        });
        worker.set_onmessage(Some(receive.as_ref().unchecked_ref()));
        worker.set_onmessageerror(Some(failure.as_ref().unchecked_ref()));
        worker.set_onerror(Some(failure.as_ref().unchecked_ref()));
        Ok(Job { worker, _receive: receive, _failure: failure })
    }
}

impl Drop for Job {
    fn drop(&mut self) {
        self.worker.set_onmessage(None);
        self.worker.set_onmessageerror(None);
        self.worker.set_onerror(None);
        self.worker.terminate();
    }
}
