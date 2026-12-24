//! JSON-RPC 2.0 framing and the MCP lifecycle, tools, resources and prompts methods.
//!
//! [`Server::serve`] reads on a thread of its own and answers in order on the caller's, so
//! `notifications/cancelled` is seen while a tool call runs. The reader keeps a
//! [`Progress`] for every tool call it has read and that is not answered yet ([`Calls`]); the
//! cancel sets it, the running command stops at its next check and leaves the model as it was, and
//! a call still waiting never starts. As the protocol asks, a cancelled call gets no response.

use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use std::sync::mpsc::{SyncSender, sync_channel};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use fieldcraft_model::progress::{self, Progress};

use serde_json::{Value, json};

use crate::backend::Backend;
use crate::tools::{call_tool, check_arguments, tool_definitions};

/// The newest protocol revision spoken; offered when the client asks for one not known.
pub const PROTOCOL_VERSION: &str = "2025-06-18";
pub const SUPPORTED_VERSIONS: &[&str] = &[PROTOCOL_VERSION, "2025-03-26", "2024-11-05"];

/// Longest message line accepted (the control channel's limit too).
pub const MAX_LINE: usize = 16 << 20;
/// Most messages in one JSON-RPC batch (protocol revisions before 2025-06-18).
pub const MAX_BATCH_MESSAGES: usize = 100;
/// Most lines read ahead of the one being answered; past them the client waits, and a cancel
/// behind them is read when the queue moves.
const READ_AHEAD: usize = 16;

const PARSE_ERROR: i64 = -32700;
const INVALID_REQUEST: i64 = -32600;
const METHOD_NOT_FOUND: i64 = -32601;
const INVALID_PARAMS: i64 = -32602;
const INTERNAL_ERROR: i64 = -32603;
const RESOURCE_NOT_FOUND: i64 = -32002;

const INSTRUCTIONS: &str = "FieldCraft turns geometry into finite element models and solves them. The model \
stores SI and shows and takes numbers in its display units (default mm-t-s-N-MPa with °C: E in MPa, density in t/mm³, \
forces in N; `model.units` changes them, and a value may carry its unit: \"210 GPa\"); Z is up. A typical analysis: `open` SolidCraft (.sc/.solidcraft), STEP or IGES geometry (or a .fc model, a .msh orphan mesh, or a face-tagged \
.3mf); `inspect_model` for its bodies and their persistent face names; `mesh` (method tet: {body, tolerance}); \
then `execute` the model definition commands (model.set.create {name, geometry: [{body, face}]}, \
model.material.create, model.section.create, model.boundary_condition.create, model.load.create, model.step.create \
— list_commands shows each one's parameters); `check_model`; `solve` (static, nonlinear, frequency, buckle, explicit, implicit_dynamic, fluid, heat); \
`show_results` (field: displacement, von_mises…; its reply has the field's range) and `probe` / `reactions` for \
numbers; `screenshot` to look; `save` or `write_deck` (abaqus, nastran, lsdyna). Partitions: geometry.datum makes a \
datum plane, geometry.partition cuts the design's bodies into cells by it (cut faces partition:<name>:a|b; kept in \
the model and applied again when the design opens); `mesh` method cells meshes the cells each with its own method, \
method mirror reflects a meshed half across a datum plane into one conforming mesh; \
model.boundary_condition.symmetry holds a half model on its symmetry plane (file.sample crank-mirror shows the \
partition, half-mesh and mirror sequence). Edge seeds: mesh.seed.edge {edges: [{body, edge}], count | size, bias?, \
constraint?} fixes the element count along design edges (inspect_model lists the edge names): seed a thin section's \
thickness, a fillet or hole edge (biased toward the stress raiser), and partition cells' shared edges so their \
counts match; mesh.seed.face {faces: [{body, face}], count | size, bias?, constraint?} seeds every edge \
around a face (an edge's own seed wins). Failures leave the model unchanged and name what to fix.";

pub struct Server {
    backend: Box<dyn Backend>,
    initialized: bool,
    calls: Calls,
}

/// The tool calls read and not answered yet, by request id, each with what stops it.
#[derive(Clone, Default)]
struct Calls(Arc<Mutex<BTreeMap<String, Arc<Progress>>>>);

impl Calls {
    fn lock(&self) -> MutexGuard<'_, BTreeMap<String, Arc<Progress>>> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Note a message as it is read: a tool call can be cancelled from now on, and a cancel
    /// reaches the call it names (an unknown or answered one is ignored).
    fn read(&self, msg: &Value) {
        let messages = match msg {
            Value::Array(batch) if batch.len() <= MAX_BATCH_MESSAGES => batch.as_slice(),
            Value::Array(_) => &[],
            one => std::slice::from_ref(one),
        };
        for m in messages {
            match m.get("method").and_then(Value::as_str) {
                Some("tools/call") => {
                    if let Some(id) = m.get("id").filter(|id| is_id(id)) {
                        self.lock().entry(id.to_string()).or_default();
                    }
                }
                // With an id it is a request, which the server refuses: it cancels nothing.
                Some("notifications/cancelled") if m.get("id").is_none() => {
                    if let Some(id) = m.get("params").and_then(|p| p.get("requestId"))
                        && let Some(call) = self.lock().get(&id.to_string())
                    {
                        call.cancel();
                    }
                }
                _ => {}
            }
        }
    }

    /// What stops the call `id` (a new one for a call that was not read through [`Calls::read`]).
    fn progress(&self, id: &Value) -> Arc<Progress> {
        self.lock().get(&id.to_string()).cloned().unwrap_or_default()
    }

    fn answered(&self, id: &Value) {
        self.lock().remove(&id.to_string());
    }
}

fn is_id(id: &Value) -> bool {
    id.is_string() || id.is_i64() || id.is_u64()
}

/// A line as the reader thread hands it over.
enum Incoming {
    Message(Value),
    /// The error reply to a line that is no message.
    Refused(Value),
    Failed(std::io::Error),
}

/// Read `input` to its end, or until the server is gone.
fn read_messages(mut input: impl BufRead, calls: &Calls, to: &SyncSender<Incoming>) {
    loop {
        let incoming = match read_line(&mut input, MAX_LINE) {
            Ok(None) => return,
            Ok(Some(bytes)) => match String::from_utf8(bytes) {
                Ok(line) => match parse(&line) {
                    None => continue,
                    Some(Ok(msg)) => {
                        calls.read(&msg);
                        Incoming::Message(msg)
                    }
                    Some(Err(reply)) => Incoming::Refused(reply),
                },
                Err(_) => Incoming::Refused(error(Value::Null, PARSE_ERROR, "parse error: input is not UTF-8")),
            },
            Err(e) if e.kind() == std::io::ErrorKind::InvalidData => {
                Incoming::Refused(error(Value::Null, INVALID_REQUEST, format!("request too large (at most {MAX_LINE} bytes a line)")))
            }
            Err(e) => Incoming::Failed(e),
        };
        let last = matches!(incoming, Incoming::Failed(_));
        if to.send(incoming).is_err() || last {
            return;
        }
    }
}

/// A line's message, the error reply to a line that is none, or nothing for a blank line.
fn parse(line: &str) -> Option<Result<Value, Value>> {
    let line = line.trim();
    if line.is_empty() {
        return None;
    }
    if line.len() > MAX_LINE {
        return Some(Err(error(Value::Null, INVALID_REQUEST, "request too large")));
    }
    Some(serde_json::from_str::<Value>(line).map_err(|e| error(Value::Null, PARSE_ERROR, format!("parse error: {e}"))))
}

fn response(id: Value, result: Value) -> Value {
    json!({"jsonrpc": "2.0", "id": id, "result": result})
}

fn error(id: Value, code: i64, message: impl Into<String>) -> Value {
    json!({"jsonrpc": "2.0", "id": id, "error": {"code": code, "message": message.into()}})
}

/// One line of at most `max` bytes (without the newline). A longer line is read to its end and
/// dropped, so the stream stays in step: `Err(InvalidData)` reports it.
fn read_line(r: &mut impl BufRead, max: usize) -> std::io::Result<Option<Vec<u8>>> {
    let mut line = Vec::new();
    let mut too_long = false;
    loop {
        let (done, used) = {
            let available = r.fill_buf()?;
            if available.is_empty() {
                if too_long {
                    return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "request too large"));
                }
                return Ok((!line.is_empty()).then_some(line));
            }
            let (part, done, used) = match available.iter().position(|b| *b == b'\n') {
                Some(i) => (available.get(..i).unwrap_or(&[]), true, i + 1),
                None => (available, false, available.len()),
            };
            if !too_long {
                line.extend_from_slice(part);
                if line.len() > max {
                    too_long = true;
                    line = Vec::new();
                }
            }
            (done, used)
        };
        r.consume(used);
        if done {
            if too_long {
                return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "request too large"));
            }
            return Ok(Some(line));
        }
    }
}

impl Server {
    pub fn new(backend: Box<dyn Backend>) -> Self {
        Self { backend, initialized: false, calls: Calls::default() }
    }

    pub fn backend(&mut self) -> &mut dyn Backend {
        self.backend.as_mut()
    }

    /// Whether the client sent `notifications/initialized`.
    pub fn is_initialized(&self) -> bool {
        self.initialized
    }

    /// Serve newline-delimited JSON-RPC until `input` closes. Only protocol messages go to
    /// `output`; diagnostics belong on stderr. `input` is read on its own thread, which outlives
    /// a failed write until `input` yields or closes.
    pub fn serve(&mut self, input: impl BufRead + Send + 'static, output: impl Write) -> std::io::Result<()> {
        // Its own calls: one left unanswered by a failed read or write is not a later call's.
        self.calls = Calls::default();
        let served = self.serve_messages(input, output);
        self.calls = Calls::default();
        served
    }

    fn serve_messages(&mut self, input: impl BufRead + Send + 'static, mut output: impl Write) -> std::io::Result<()> {
        let (to, incoming) = sync_channel(READ_AHEAD);
        let calls = self.calls.clone();
        std::thread::Builder::new().name("mcp-reader".into()).spawn(move || read_messages(input, &calls, &to))?;
        for message in incoming {
            let reply = match message {
                Incoming::Message(msg) => self.answer(msg),
                Incoming::Refused(reply) => Some(reply),
                Incoming::Failed(e) => return Err(e),
            };
            if let Some(reply) = reply {
                output.write_all(reply.to_string().as_bytes())?;
                output.write_all(b"\n")?;
                output.flush()?;
            }
        }
        Ok(())
    }

    /// One line in, at most one line out (notifications get no reply).
    pub fn handle_line(&mut self, line: &str) -> Option<String> {
        let reply = match parse(line)? {
            Ok(msg) => self.answer(msg),
            Err(reply) => Some(reply),
        };
        reply.map(|r| r.to_string())
    }

    /// A line's message or batch of messages in, the reply out.
    fn answer(&mut self, msg: Value) -> Option<Value> {
        match msg {
            Value::Array(batch) if batch.is_empty() => Some(error(Value::Null, INVALID_REQUEST, "empty batch")),
            Value::Array(batch) if batch.len() > MAX_BATCH_MESSAGES => {
                Some(error(Value::Null, INVALID_REQUEST, format!("batch too large (at most {MAX_BATCH_MESSAGES} messages)")))
            }
            Value::Array(batch) => {
                let replies: Vec<Value> = batch.into_iter().filter_map(|m| self.handle(m)).collect();
                (!replies.is_empty()).then_some(Value::Array(replies))
            }
            msg => self.handle(msg),
        }
    }

    /// One message in, its reply out (none for notifications, responses and cancelled calls).
    pub fn handle(&mut self, msg: Value) -> Option<Value> {
        let Value::Object(o) = &msg else { return Some(error(Value::Null, INVALID_REQUEST, "a message must be an object")) };
        let id = o.get("id").cloned();
        if let Some(id) = &id
            && !is_id(id)
        {
            return Some(error(Value::Null, INVALID_REQUEST, "`id` must be a string or an integer"));
        }
        let Some(method) = o.get("method").and_then(Value::as_str) else {
            // A response to a request of ours (none are sent) or junk.
            if o.contains_key("result") || o.contains_key("error") {
                return None;
            }
            return Some(error(id.unwrap_or(Value::Null), INVALID_REQUEST, "missing `method`"));
        };
        let params = o.get("params").cloned().unwrap_or(Value::Null);
        let Some(id) = id else {
            if method == "notifications/initialized" {
                self.initialized = true;
            }
            return None;
        };
        let result = if method == "tools/call" {
            let call = self.calls.progress(&id);
            // One cancelled while it waited never starts.
            let result = (!call.is_cancelled()).then(|| progress::scoped(Some(call.clone()), || self.request(method, &params)));
            self.calls.answered(&id);
            result.filter(|_| !call.is_cancelled())?
        } else {
            self.request(method, &params)
        };
        Some(match result {
            Ok(r) => response(id, r),
            Err((code, m)) => error(id, code, m),
        })
    }

    fn request(&mut self, method: &str, params: &Value) -> Result<Value, (i64, String)> {
        match method {
            "initialize" => {
                let asked = params.get("protocolVersion").and_then(Value::as_str).unwrap_or(PROTOCOL_VERSION);
                let version = if SUPPORTED_VERSIONS.contains(&asked) { asked } else { PROTOCOL_VERSION };
                Ok(json!({
                    "protocolVersion": version,
                    "capabilities": {"tools": {"listChanged": false}, "resources": {"listChanged": false}, "prompts": {"listChanged": false}},
                    "serverInfo": {"name": "fieldcraft", "title": "FieldCraft", "version": env!("CARGO_PKG_VERSION")},
                    "instructions": format!("{INSTRUCTIONS} Backend: {}.", self.backend.describe()),
                }))
            }
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({"tools": tool_definitions()})),
            "tools/call" => {
                let name = params.get("name").and_then(Value::as_str).ok_or((INVALID_PARAMS, "missing tool `name`".to_string()))?;
                let args = match params.get("arguments") {
                    None | Some(Value::Null) => json!({}),
                    Some(a) => a.clone(),
                };
                check_arguments(name, &args).map_err(|e| (INVALID_PARAMS, e))?;
                Ok(call_tool(self.backend.as_mut(), name, &args))
            }
            "resources/list" => {
                let mut resources = vec![
                    json!({"uri": "fieldcraft://model", "name": "Model", "description": "model.info: node and element counts, units, definitions", "mimeType": "application/json"}),
                    json!({"uri": "fieldcraft://commands", "name": "Command catalog", "description": "every command with its parameter docs", "mimeType": "application/json"}),
                ];
                resources.extend(crate::prompts::resources());
                Ok(json!({"resources": resources}))
            }
            "resources/templates/list" => Ok(json!({"resourceTemplates": []})),
            "prompts/list" => crate::prompts::list(params).map_err(|e| (INVALID_PARAMS, e)),
            "prompts/get" => crate::prompts::get(params).map_err(|e| (INVALID_PARAMS, e)),
            "resources/read" => {
                let uri = params.get("uri").and_then(Value::as_str).unwrap_or("");
                if let Some(resource) = crate::prompts::read(uri) {
                    return Ok(resource);
                }
                let v = match uri {
                    "fieldcraft://model" => self.backend.execute("model.info", json!({})),
                    "fieldcraft://commands" => self.backend.commands(),
                    _ => return Err((RESOURCE_NOT_FOUND, format!("unknown resource `{}`", uri.chars().take(200).collect::<String>()))),
                }
                .map_err(|e| (INTERNAL_ERROR, e))?;
                Ok(json!({"contents": [{"uri": uri, "mimeType": "application/json", "text": v.to_string()}]}))
            }
            _ => Err((METHOD_NOT_FOUND, format!("method `{}` not found", method.chars().take(200).collect::<String>()))),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lines_are_capped_and_the_stream_stays_in_step() {
        let mut input = Vec::new();
        input.extend(vec![b'x'; 100]);
        input.extend(b"\nshort\n");
        input.extend(vec![b'y'; 30]);
        let mut r = std::io::BufReader::with_capacity(8, input.as_slice());
        assert_eq!(read_line(&mut r, 10).unwrap_err().kind(), std::io::ErrorKind::InvalidData);
        assert_eq!(read_line(&mut r, 10).unwrap().unwrap(), b"short");
        assert!(read_line(&mut r, 10).is_err(), "a last line without newline that is too long");
        assert!(read_line(&mut r, 10).unwrap().is_none());
    }
}
