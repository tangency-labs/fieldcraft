//! FieldCraft's MCP tools for a docking host's agents (craft-dock feature `mcp`): [`AgentTools`]
//! on this window, each call on a thread of its own, kept to the call's roots, a cancel stopping
//! the job it waits for.

use std::path::PathBuf;
use std::sync::Arc;
use std::sync::mpsc::Sender;

use craft_dock::envelope::Failure;
use craft_dock::mcp::{Call, Running, Tools};
use craft_dock::protocol::codes::MCP_ROOTS;
use fieldcraft_ui_egui::ControlRequest;
use serde_json::Value;

use crate::agent_tools::{AgentTools, Refusal};
use crate::control_server::Wake;

/// Serve FieldCraft's tools to the host, their requests going to the window through `tx`.
pub fn serve(ctx: &egui::Context, tx: Sender<ControlRequest>, wake: Wake) {
    craft_dock::mcp::serve(ctx, Arc::new(Docked(AgentTools::new(tx, wake))));
}

struct Docked(AgentTools);

impl Tools for Docked {
    fn tools(&self) -> Vec<Value> {
        self.0.tools()
    }

    fn call(&self, call: Call, running: &Running) -> Result<Value, Failure> {
        running.on_cancel(self.0.job_stopper());
        let roots = call.roots.map(|roots| roots.into_iter().map(PathBuf::from).collect());
        match self.0.call(&call.name, &call.arguments, roots) {
            // A job stopped by the cancel ends as the tool's error.
            Ok(result) if running.is_cancelled() && result["isError"] == true => Err(Failure::cancelled()),
            Ok(result) => Ok(result),
            Err(Refusal::InvalidParams(message)) => Err(Failure::bad_params(&call.name, message)),
            Err(Refusal::Roots(message)) => Err(Failure::refused(MCP_ROOTS, message)),
        }
    }
}
