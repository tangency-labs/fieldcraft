//! The page's control channel, as promises on `window.fieldcraft`: `request(method, params)` takes
//! any control method (`ui.inspect`, `engine.execute`, ...), as the desktop app's control channel
//! does, for scripts and tests that drive the page. Structure follows SolidCraft's
//! `apps/solidcraft-web/src/api.rs` (MIT OR Apache-2.0), see ATTRIBUTION.md.

use std::cell::RefCell;
use std::rc::Rc;
use std::sync::mpsc::{Receiver, Sender, TryRecvError};

use fieldcraft_ui_egui::ControlRequest;
use serde_json::{Value, json};
use wasm_bindgen::JsValue;
use wasm_bindgen::closure::Closure;

/// Requests waiting for their answer at once: more is a runaway script.
const MAX_PENDING: usize = 256;
/// The largest params a request takes.
const MAX_JSON_BYTES: usize = 16 * 1024 * 1024;

struct Pending {
    reply: Receiver<Value>,
    resolve: js_sys::Function,
    reject: js_sys::Function,
}

/// The page's end of its control channel.
#[derive(Clone)]
pub struct Api {
    sender: Sender<ControlRequest>,
    pending: Rc<RefCell<Vec<Pending>>>,
    ctx: egui::Context,
}

fn params(value: &JsValue) -> Result<Value, String> {
    if value.is_undefined() || value.is_null() {
        return Ok(json!({}));
    }
    let text = js_sys::JSON::stringify(value).ok().and_then(|v| v.as_string()).ok_or("params must be JSON serializable")?;
    if text.len() > MAX_JSON_BYTES {
        return Err("params exceed 16 MiB".into());
    }
    serde_json::from_str(&text).map_err(|e| format!("invalid params: {e}"))
}

fn error(message: &str) -> JsValue {
    js_sys::Error::new(message).into()
}

impl Api {
    /// Put `window.fieldcraft` in the page, its requests going to `sender`; `ctx` is woken for each.
    pub fn install(sender: Sender<ControlRequest>, ctx: egui::Context) -> Result<Self, JsValue> {
        let api = Self { sender, pending: Rc::default(), ctx };
        let object = js_sys::Object::new();
        let request = api.clone();
        let function = Closure::<dyn Fn(String, JsValue) -> js_sys::Promise>::new(move |method: String, value: JsValue| {
            request.request(&method, params(&value))
        })
        .into_js_value();
        js_sys::Reflect::set(&object, &"request".into(), &function)?;
        let window = web_sys::window().ok_or_else(|| error("no window"))?;
        js_sys::Reflect::set(&window, &"fieldcraft".into(), &object)?;
        Ok(api)
    }

    fn request(&self, method: &str, params: Result<Value, String>) -> js_sys::Promise {
        let params = match params {
            Ok(params) => params,
            Err(message) => return js_sys::Promise::reject(&error(&message)),
        };
        if self.pending.borrow().len() >= MAX_PENDING {
            return js_sys::Promise::reject(&error("too many pending FieldCraft requests (maximum 256)"));
        }
        js_sys::Promise::new(&mut |resolve, reject| {
            let (reply_to, reply) = std::sync::mpsc::channel();
            if self.sender.send(ControlRequest::new(method, params.clone(), reply_to)).is_err() {
                let _ = reject.call1(&JsValue::UNDEFINED, &error("FieldCraft is not running"));
                return;
            }
            self.pending.borrow_mut().push(Pending { reply, resolve, reject });
            self.ctx.request_repaint();
        })
    }

    /// After the app's pass: settle each request the app answered. A request that waits for a job
    /// answers twice: first that it waits ([`fieldcraft_ui_egui::control::PENDING`]), then its outcome.
    pub fn poll(&self) {
        let mut completed = Vec::new();
        self.pending.borrow_mut().retain_mut(|pending| {
            let result = loop {
                match pending.reply.try_recv() {
                    Ok(reply) if reply.get(fieldcraft_ui_egui::control::PENDING).is_some() => continue,
                    Ok(reply) if reply.get("ok").and_then(Value::as_bool) == Some(true) => {
                        break js_sys::JSON::parse(&reply.get("result").unwrap_or(&Value::Null).to_string());
                    }
                    Ok(reply) => break Err(error(reply.get("error").and_then(Value::as_str).unwrap_or("FieldCraft request failed"))),
                    Err(TryRecvError::Empty) => return true,
                    Err(TryRecvError::Disconnected) => break Err(error("FieldCraft request dropped")),
                }
            };
            completed.push((pending.resolve.clone(), pending.reject.clone(), result));
            false
        });
        // The queue is released before JavaScript runs, which may send another request.
        for (resolve, reject, result) in completed {
            let _ = match result {
                Ok(value) => resolve.call1(&JsValue::UNDEFINED, &value),
                Err(e) => reject.call1(&JsValue::UNDEFINED, &e),
            };
        }
    }
}
