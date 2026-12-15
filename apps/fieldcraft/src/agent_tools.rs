//! FieldCraft's MCP tools served by the running app itself: the MCP server's own table and
//! checks (`fieldcraft_mcp::tools`), each tool run against the window's control dispatcher as the
//! control channel runs it, for a host that offers them to its own agents.
use std::path::PathBuf;
use std::sync::mpsc::Sender;

use fieldcraft_ui_egui::ControlRequest;
use serde_json::{Value, json};

use crate::control_server::{self, Wake};

/// The window's control dispatcher, reached through the inbox it serves.
#[derive(Clone)]
struct Window {
    tx: Sender<ControlRequest>,
    wake: Wake,
}

impl fieldcraft_mcp::Control for Window {
    fn request(&mut self, method: &str, params: Value) -> Result<Value, String> {
        control_server::request(&self.tx, self.wake.as_ref(), method.to_owned(), params, control_server::REPLY_TIMEOUT)
            .ok_or_else(|| "the FieldCraft window is closed".to_owned())
    }

    fn describe(&self) -> String {
        "the FieldCraft app itself (the user watches its window)".into()
    }
}

/// Why a call did not run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// The tool's schema refuses the arguments.
    InvalidParams(String),
    /// The roots are not folders that can be read.
    Roots(String),
}

/// FieldCraft's MCP tools on this app. A call waits for the window's answer, so it is made off
/// the window's thread; calls may run at once.
pub struct AgentTools(Window);

impl AgentTools {
    /// Tools whose requests go to the window through `tx`, the sender of the inbox it serves
    /// (`ModelApp::with_control`); `wake` wakes it.
    pub fn new(tx: Sender<ControlRequest>, wake: Wake) -> Self {
        AgentTools(Window { tx, wake })
    }

    /// Stops the window's running job, which a call may be waiting for (`job.cancel`): returns at
    /// once, so it may run on any thread.
    pub fn job_stopper(&self) -> impl Fn() + Send + Sync + 'static {
        let Window { tx, wake } = self.0.clone();
        move || {
            // Nobody waits for the reply: the call that waited for the job gets its end.
            let (reply, _) = std::sync::mpsc::channel();
            if tx.send(ControlRequest::new("job.cancel", json!({}), reply)).is_ok() {
                wake();
            }
        }
    }

    /// Every tool (MCP `Tool`s), as FieldCraft's MCP server lists them.
    pub fn tools(&self) -> Vec<Value> {
        fieldcraft_mcp::tools::tool_definitions()
    }

    /// Run tool `name` as FieldCraft's MCP server runs it: the MCP `CallToolResult`. With
    /// `roots`, every file it reads or writes is kept inside those folders, and a path outside is
    /// refused (the result's error).
    pub fn call(&self, name: &str, arguments: &Value, roots: Option<Vec<PathBuf>>) -> Result<Value, Refusal> {
        let mut backend = match roots {
            Some(folders) => fieldcraft_mcp::Connected::within(self.0.clone(), folders).map_err(Refusal::Roots)?,
            None => fieldcraft_mcp::Connected::new(self.0.clone()),
        };
        fieldcraft_mcp::tools::call(&mut backend, name, arguments).map_err(|e| Refusal::InvalidParams(e.0))
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_ui_egui::control::{Outcome, handle};
    use serde_json::json;

    use super::*;

    /// The window answers the tools: the listing is the MCP server's, a call changes the model,
    /// a picture comes back as an image, and arguments the schema refuses never reach the window.
    /// Within roots, a file outside them is refused and one inside is written; a root that is not
    /// a folder refuses the call.
    #[test]
    fn tools_run_on_the_window() {
        let (tx, rx) = std::sync::mpsc::channel::<ControlRequest>();
        let window = std::thread::spawn(move || {
            let ctx = egui::Context::default();
            let mut app = fieldcraft_ui_egui::ModelApp::new(fieldcraft_engine::Session::default());
            let mut served = 0;
            for req in rx {
                served += 1;
                if let Outcome::Done(reply) = handle(&mut app, &ctx, &req) {
                    let _ = req.reply.send(reply);
                }
            }
            served
        });
        let tools = AgentTools::new(tx, std::sync::Arc::new(|| {}));
        assert_eq!(tools.tools(), fieldcraft_mcp::tools::tool_definitions());
        let r = tools.call("batch", &json!({"commands": fieldcraft_engine::sample::script()}), None).unwrap();
        assert_ne!(r["isError"], true, "{r}");
        let r = tools.call("screenshot", &json!({"source": "model", "width": 120, "height": 80}), None).unwrap();
        assert_eq!(r["content"][0]["type"], "image", "{r}");
        assert_eq!(r["content"][0]["mimeType"], "image/png", "{r}");
        assert!(r["content"][0]["data"].as_str().is_some_and(|png| !png.is_empty()), "{r}");
        assert!(matches!(tools.call("screenshot", &json!({"source": "nowhere"}), None), Err(Refusal::InvalidParams(_))));
        assert!(matches!(tools.call("no_such_tool", &Value::Null, None), Err(Refusal::InvalidParams(_))));

        let dir = std::env::temp_dir().join(format!("fieldcraft-agent-roots-{}", std::process::id()));
        let (inside, outside) = (dir.join("inside"), dir.join("outside"));
        std::fs::create_dir_all(&inside).unwrap();
        std::fs::create_dir_all(&outside).unwrap();
        let save = |folder: &std::path::Path| {
            let path = folder.join("model.fieldcraft");
            tools.call("save", &json!({"path": path.to_string_lossy()}), Some(vec![inside.clone()])).unwrap()
        };
        let refused = save(&outside);
        assert_eq!(refused["isError"], true, "{refused}");
        assert!(refused.to_string().contains("outside the write root"), "{refused}");
        assert!(!outside.join("model.fieldcraft").exists());
        let saved = save(&inside);
        assert_ne!(saved["isError"], true, "{saved}");
        assert!(inside.join("model.fieldcraft").exists());
        assert!(matches!(tools.call("inspect_model", &json!({}), Some(vec![dir.join("missing")])), Err(Refusal::Roots(_))));
        let _ = std::fs::remove_dir_all(&dir);

        drop(tools);
        let served = window.join().unwrap();
        assert!(served > 0);
    }
}
