//! Feature `commands` for a host FieldCraft runs inside (craft-dock): FieldCraft's catalogue for
//! the host, and the host's runs of it, as FieldCraft's own buttons and scripts run them. Docked on
//! the desktop and in a host's page alike ([`crate::ModelApp::host_commands`]).

use serde_json::json;

use crate::ModelApp;

/// A host's run of one of FieldCraft's long commands: the job it started, waiting for its end.
pub(crate) struct HostRun {
    /// The host's request.
    req: u64,
    /// The job's number ([`ModelApp::start_job`]).
    job: u64,
    replies: crate::inbox::Inbox<serde_json::Value>,
}

/// FieldCraft's catalogue for a host, but for whether each command can run now: its engine
/// commands, a solve or a mesher long (a job), each made once.
fn catalogue() -> &'static [(&'static fieldcraft_engine::CommandSpec, craft_dock::commands::CommandSpec)] {
    static CATALOGUE: std::sync::OnceLock<Vec<(&'static fieldcraft_engine::CommandSpec, craft_dock::commands::CommandSpec)>> =
        std::sync::OnceLock::new();
    CATALOGUE.get_or_init(|| {
        fieldcraft_engine::commands()
            .iter()
            .map(|spec| {
                let offered = craft_dock::commands::CommandSpec {
                    name: spec.id.to_owned(),
                    title: spec.label.to_owned(),
                    description: spec.params.to_owned(),
                    params: spec.form.map_or_else(|| json!({"type": "object"}), fieldcraft_engine::schema::json_schema),
                    result: json!({}),
                    effect: match spec.effect {
                        fieldcraft_engine::Effect::Reads => craft_dock::commands::Effect::Read,
                        fieldcraft_engine::Effect::Works => craft_dock::commands::Effect::Work,
                        fieldcraft_engine::Effect::WritesFile => craft_dock::commands::Effect::Export,
                    },
                    long: crate::files::is_long(spec.id),
                    enabled: craft_dock::commands::Enabled::YES,
                };
                (spec, offered)
            })
            .collect()
    })
}

impl ModelApp {
    /// FieldCraft's catalogue for the host (feature `commands`): every engine command, each enabled
    /// as the session now allows. The runner tells the host only when it changes.
    pub(crate) fn publish_catalogue(&self, ctx: &egui::Context) {
        let catalogue = catalogue()
            .iter()
            .map(|(spec, offered)| craft_dock::commands::CommandSpec { enabled: self.enabled_now(spec), ..offered.clone() })
            .collect();
        craft_dock::commands::publish(ctx, catalogue);
    }

    /// Whether `spec` can run in the session as it is now.
    fn enabled_now(&self, spec: &fieldcraft_engine::CommandSpec) -> craft_dock::commands::Enabled {
        match self.session.availability(spec) {
            Ok(()) => craft_dock::commands::Enabled::YES,
            Err(unavailable) => craft_dock::commands::Enabled::no(unavailable.lines()),
        }
    }

    /// Run the host's runs of FieldCraft's commands, as its own buttons and scripts run them, each
    /// admitted as the session is when it runs (an earlier run may have enabled it) and kept to
    /// its caller's roots. A short one answers at once; a long one starts its job, says how far the
    /// job is each pass, stops it when the host cancels, and answers when it ends.
    pub(crate) fn run_host_commands(&mut self, ctx: &egui::Context) {
        use craft_dock::commands;
        use craft_dock::envelope::Failure;
        for run in commands::take_runs(ctx) {
            // The runner gave only commands of the catalogue, which lists every engine command.
            let Some(spec) = fieldcraft_engine::find_command(&run.command) else {
                commands::answer(ctx, run.req, Err(commands::unknown(&run.command)));
                continue;
            };
            if !commands::admit_run(ctx, &run, &self.enabled_now(spec)) {
                continue;
            }
            let roots = match run.roots.as_deref().map(|folders| {
                let folders: Vec<std::path::PathBuf> = folders.iter().map(std::path::PathBuf::from).collect();
                fieldcraft_io::roots::Roots::within(&folders)
            }) {
                None => None,
                Some(Ok(roots)) => Some(roots),
                Some(Err(e)) => {
                    commands::answer(ctx, run.req, Err(Failure::bad_params("commands.run", e)));
                    continue;
                }
            };
            // Its files kept to its caller's roots; the window keeps its own access (a job's too).
            let own = roots.map(|roots| std::mem::replace(&mut self.session.file_access, roots));
            self.run_host_command(ctx, run);
            if let Some(own) = own {
                self.session.file_access = own;
            }
        }
        for req in commands::take_cancels(ctx) {
            let Some(run) = self.host_runs.iter().find(|run| run.req == req) else { continue };
            // Stopped, its job answers its waiters as cancelled.
            if self.loading.as_ref().is_some_and(|loading| loading.job == Some(run.job)) {
                self.cancel_loading();
            }
        }
        let mut waiting = Vec::new();
        for run in std::mem::take(&mut self.host_runs) {
            let Ok(reply) = run.replies.try_recv() else {
                match self.loading.as_ref().filter(|loading| loading.job == Some(run.job)) {
                    Some(loading) => {
                        let state = loading.progress.snapshot();
                        if let Some(fraction) = state.fraction() {
                            commands::progress(ctx, run.req, fraction, Some(1.0), Some(state.line()));
                        }
                        waiting.push(run);
                    }
                    // Its job is gone without a reply (another replaced it): it ended unanswered.
                    None => commands::answer(ctx, run.req, Err(commands::failed("its job ended without an answer"))),
                }
                continue;
            };
            let field = |key: &str| reply.get(key).and_then(serde_json::Value::as_bool) == Some(true);
            let result = if field("ok") {
                Ok(reply.get("result").cloned().unwrap_or(serde_json::Value::Null))
            } else if field("cancelled") {
                Err(Failure::cancelled())
            } else {
                Err(commands::failed(reply.get("error").and_then(serde_json::Value::as_str).unwrap_or("the job failed")))
            };
            commands::answer(ctx, run.req, result);
        }
        self.host_runs = waiting;
        if !self.host_runs.is_empty() {
            ctx.request_repaint();
        }
    }

    /// Run the host's run `run`, admitted already: a short one answers at once, a long one starts
    /// its job, which answers when it ends ([`Self::run_host_commands`]).
    fn run_host_command(&mut self, ctx: &egui::Context, run: craft_dock::commands::RunRequest) {
        use craft_dock::commands;
        // Recorded as the host's caller is: a person, a script, or an agent.
        let origin = match run.origin {
            Some(commands::Origin::Ui) => fieldcraft_engine::usage::Origin::Ui,
            Some(commands::Origin::Agent) => fieldcraft_engine::usage::Origin::Mcp,
            Some(commands::Origin::Script) | None => fieldcraft_engine::usage::Origin::Script,
        };
        if !crate::files::is_long(&run.command) {
            let result = self.with_origin(origin, |app| app.run(&run.command, run.params)).map_err(commands::failed);
            commands::answer(ctx, run.req, result);
            return;
        }
        match self.with_origin(origin, |app| app.start_job(&run.command, run.params)) {
            Ok(job) => {
                let (reply, replies) = crate::inbox::channel();
                if let Some(loading) = self.loading.as_mut().filter(|loading| loading.job == Some(job)) {
                    loading.waiters.push(reply);
                }
                self.host_runs.push(HostRun { req: run.req, job, replies });
            }
            Err(reason) => commands::answer(ctx, run.req, Err(commands::failed(reason))),
        }
    }
}
