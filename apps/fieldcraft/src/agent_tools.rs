//! FieldCraft's MCP tools served by the running app itself: the MCP server's own table and
//! checks (`fieldcraft_mcp::tools`), each tool run against the window's control dispatcher as the
//! control channel runs it, for a host that offers them to its own agents.
#![cfg_attr(not(test), expect(dead_code, reason = "served by the docking layer's `mcp` feature (docs/docking-protocol.md, Agents)"))]

use std::sync::mpsc::Sender;

use fieldcraft_mcp::tools::InvalidParams;
use fieldcraft_ui_egui::ControlRequest;
use serde_json::Value;

use crate::control_server;

/// The window's control dispatcher, reached through the inbox it serves.
struct Window {
    tx: Sender<ControlRequest>,
    ctx: egui::Context,
}

impl fieldcraft_mcp::Control for Window {
    fn request(&mut self, method: &str, params: Value) -> Result<Value, String> {
        control_server::request(&self.tx, &self.ctx, method.to_owned(), params, control_server::REPLY_TIMEOUT)
            .ok_or_else(|| "the FieldCraft window is closed".to_owned())
    }

    fn describe(&self) -> String {
        "the FieldCraft app itself (the user watches its window)".into()
    }
}

/// FieldCraft's MCP tools on this app. A call waits for the window's answer, so it is made off
/// the window's thread.
pub struct AgentTools(fieldcraft_mcp::Connected<Window>);

impl AgentTools {
    /// Tools whose requests go to the window through `tx`, the sender of the inbox it serves
    /// (`ModelApp::with_control`); `ctx` wakes it.
    pub fn new(tx: Sender<ControlRequest>, ctx: egui::Context) -> Self {
        AgentTools(fieldcraft_mcp::Connected::new(Window { tx, ctx }))
    }

    /// Every tool (MCP `Tool`s), as FieldCraft's MCP server lists them.
    pub fn tools(&self) -> Vec<Value> {
        fieldcraft_mcp::tools::tool_definitions()
    }

    /// Run tool `name` as FieldCraft's MCP server runs it: the MCP `CallToolResult`, or the
    /// arguments refused by the tool's schema.
    pub fn call(&mut self, name: &str, arguments: &Value) -> Result<Value, InvalidParams> {
        fieldcraft_mcp::tools::call(&mut self.0, name, arguments)
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_ui_egui::control::{Outcome, handle};
    use serde_json::json;

    use super::*;

    /// The window answers the tools: the listing is the MCP server's, a call changes the model,
    /// a picture comes back as an image, and arguments the schema refuses never reach the window.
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
        let mut tools = AgentTools::new(tx, egui::Context::default());
        assert_eq!(tools.tools(), fieldcraft_mcp::tools::tool_definitions());
        let r = tools.call("batch", &json!({"commands": fieldcraft_engine::sample::script()})).unwrap();
        assert_ne!(r["isError"], true, "{r}");
        let r = tools.call("screenshot", &json!({"source": "model", "width": 120, "height": 80})).unwrap();
        assert_eq!(r["content"][0]["type"], "image", "{r}");
        assert_eq!(r["content"][0]["mimeType"], "image/png", "{r}");
        assert!(r["content"][0]["data"].as_str().is_some_and(|png| !png.is_empty()), "{r}");
        assert!(tools.call("screenshot", &json!({"source": "nowhere"})).is_err());
        assert!(tools.call("no_such_tool", &Value::Null).is_err());
        drop(tools);
        let served = window.join().unwrap();
        assert!(served > 0);
    }
}
