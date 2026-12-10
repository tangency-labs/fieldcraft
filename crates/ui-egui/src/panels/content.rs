//! Panel content dispatch, availability/presentation controllers, and deferred commands.

use std::cell::RefCell;
use std::collections::VecDeque;
use std::rc::Rc;

use serde_json::Value;
use solidcraft_panel_layout::{
    Availability, ContentMeasureRequest, ControlId, InstanceId, MAX_LOGICAL, PanelResult, PanelSpec, Point, Rule, SideContentMeasure,
    SideHeightPolicy, error, valid_id,
};
use solidcraft_ui_kit::panel_runtime::{
    ContentCommandSink, ContentOwner, ContentServices, ContentSlot, FramePanelContent, HostContentMetrics, LifecycleEvent, LocalRequest, LocalScope,
    PanelContext, PanelController, PanelLocalServices, PanelModels, PanelPresentation,
};
use solidcraft_ui_text::tr;

use super::{PANEL_BROWSER, PANEL_HISTORY, PANEL_INSPECTOR, PANEL_STUDY};
use crate::ModelApp;
use crate::theme::Tokens;

const MAX_DEFERRED_COMMANDS: usize = 64;

/// Deferred UI/model commands emitted while panel controllers or bodies render.
/// Executed in Step 7 of `ModelApp::shell()` after `WorkspacePanelHost::finish`.
#[derive(Clone)]
pub(crate) enum PanelCommand {
    SetShowTree(bool),
    SetShowTimeline(bool),
    ClearInspectorTop,
}

impl std::fmt::Debug for PanelCommand {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::SetShowTree(v) => f.debug_tuple("SetShowTree").field(v).finish(),
            Self::SetShowTimeline(v) => f.debug_tuple("SetShowTimeline").field(v).finish(),
            Self::ClearInspectorTop => f.write_str("ClearInspectorTop"),
        }
    }
}

/// The height a card's body drew its content in, at the card's width then.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Extent {
    pub(crate) width: f32,
    pub(crate) height: f32,
    /// The model revision the content was drawn at: the browser's rows follow the model, and a
    /// card drawn as its header alone (no rows yet) is not drawn again to see them come.
    pub(crate) revision: u64,
}

/// What the content-sized cards drew last frame (`None` until drawn in the window).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Extents {
    pub(crate) browser: Option<Extent>,
    pub(crate) study: Option<Extent>,
    pub(crate) inspector: Option<Extent>,
}

/// Frame-synchronized snapshot read by `FieldCraftPanelController`s.
#[derive(Debug, Default)]
pub(crate) struct PanelSharedState {
    pub(crate) history_available: bool,
    pub(crate) inspector_available: bool,
    /// A form stands in the left column: the docked browser gives it its place.
    pub(crate) browser_gives_way: bool,
    pub(crate) inspector_heading: Option<(String, String)>,
    pub(crate) extents: Extents,
    pub(crate) commands: VecDeque<PanelCommand>,
}

impl PanelSharedState {
    pub(crate) fn push_command(&mut self, command: PanelCommand) {
        if self.commands.len() < MAX_DEFERRED_COMMANDS {
            self.commands.push_back(command);
        } else {
            log::warn!("dropping panel command because queue reached limit ({MAX_DEFERRED_COMMANDS})");
        }
    }

    pub(crate) fn drain_commands(&mut self) -> Vec<PanelCommand> {
        self.commands.drain(..).collect()
    }
}

pub(crate) struct FieldCraftPanelController {
    id: &'static str,
    shared: Rc<RefCell<PanelSharedState>>,
}

impl FieldCraftPanelController {
    pub(crate) fn new(id: &'static str, shared: Rc<RefCell<PanelSharedState>>) -> Self {
        Self { id, shared }
    }
}

/// A panel's heading: no status, no attention mark, no actions.
fn presentation(title: String, icon: String) -> PanelPresentation {
    PanelPresentation { title, icon, status: None, attention: false, actions: Vec::new(), menu_heading: None }
}

impl PanelController for FieldCraftPanelController {
    fn availability(&self, _owner: &ContentOwner, _models: &dyn PanelModels) -> Availability {
        let shared = self.shared.borrow();
        let available = match self.id {
            PANEL_BROWSER => !shared.browser_gives_way,
            PANEL_STUDY => true,
            PANEL_HISTORY => shared.history_available,
            PANEL_INSPECTOR => shared.inspector_available,
            _ => false,
        };
        if available { Availability::Available } else { Availability::Unavailable { reason: tr("ui.panel_host.rule.availability").into() } }
    }

    fn update(&mut self, _owner: &ContentOwner, _services: &mut ContentServices<'_>) -> PanelResult<()> {
        Ok(())
    }

    fn presentation(&self) -> PanelPresentation {
        match self.id {
            PANEL_BROWSER => presentation(tr("panel.browser").into(), "list".into()),
            PANEL_HISTORY => presentation(tr("panel.history").into(), "ui.views".into()),
            PANEL_STUDY => presentation(tr("panel.study").into(), "model.activity".into()),
            PANEL_INSPECTOR => {
                let shared = self.shared.borrow();
                let (icon, title) = shared.inspector_heading.clone().unwrap_or_else(|| ("list".into(), tr("panel.inspector").into()));
                presentation(title, icon)
            }
            _ => presentation(self.id.into(), "list".into()),
        }
    }

    /// The browser, Study and a one-item Inspector measure what they drew: the browser's rows are
    /// one line each, so their height holds at any width; Study's and the Inspector's text wraps,
    /// so their height holds at the width it was drawn at. Before a card has been drawn it takes its registered height, so its body is
    /// drawn (and measured) from the first frame. The other panels report their registered height,
    /// as the kit's default does.
    fn measure(&self, _owner: &ContentOwner, _models: &dyn PanelModels, spec: &PanelSpec) -> PanelResult<std::sync::Arc<dyn HostContentMetrics>> {
        let extents = self.shared.borrow().extents;
        let (drawn, any_width) = match self.id {
            PANEL_BROWSER => (extents.browser, true),
            PANEL_STUDY => (extents.study, false),
            PANEL_INSPECTOR => (extents.inspector, false),
            _ => (None, false),
        };
        Ok(std::sync::Arc::new(Measured { drawn, any_width, otherwise: spec.default_size.height, policy: spec.side_height_policy }))
    }

    fn prepare_lifecycle(&self, _event: &LifecycleEvent) -> PanelResult<()> {
        Ok(())
    }

    fn lifecycle(&mut self, event: &LifecycleEvent) {
        let cmd = match (event, self.id) {
            (LifecycleEvent::Close, PANEL_BROWSER) => Some(PanelCommand::SetShowTree(false)),
            (LifecycleEvent::Close, PANEL_HISTORY) => Some(PanelCommand::SetShowTimeline(false)),
            (LifecycleEvent::Close, PANEL_INSPECTOR) => Some(PanelCommand::ClearInspectorTop),
            (LifecycleEvent::Reopen, PANEL_BROWSER) => Some(PanelCommand::SetShowTree(true)),
            (LifecycleEvent::Reopen, PANEL_HISTORY) => Some(PanelCommand::SetShowTimeline(true)),
            _ => None,
        };
        if let Some(cmd) = cmd {
            self.shared.borrow_mut().push_command(cmd);
        }
    }

    fn render(&mut self, _slot: ContentSlot, _ui: &mut egui::Ui, _context: &PanelContext, _services: &mut ContentServices<'_>) -> PanelResult<()> {
        Err(error(Rule::Lifecycle, "FieldCraft panel bodies render through FieldCraftFrameContent"))
    }

    fn action(&mut self, _owner: &ContentOwner, _action: &ControlId, _services: &mut ContentServices<'_>) -> PanelResult<()> {
        Err(error(Rule::Capability, "FieldCraft panels declare no header actions"))
    }
}

/// Two widths this close are the same column's: the drawn card's width comes through rect
/// arithmetic in `f32`, the request's straight from the layout.
const SAME_WIDTH: f32 = 0.5;

/// A panel's height for the kit's allocation: what it drew at this width, else `otherwise`.
#[derive(Debug)]
struct Measured {
    drawn: Option<Extent>,
    /// The drawn height holds at any width (one-line rows).
    any_width: bool,
    otherwise: f32,
    policy: SideHeightPolicy,
}

impl HostContentMetrics for Measured {
    fn measure(&self, request: &ContentMeasureRequest) -> PanelResult<SideContentMeasure> {
        // The card's chrome, the kit's body inset (top and bottom, as SolidCraft's panels
        // measure) and the content.
        let inset = solidcraft_theme::Tokens::get().space_2 * 2.0;
        let height = self
            .drawn
            .filter(|e| self.any_width || (e.width - request.width).abs() < SAME_WIDTH)
            .map_or(self.otherwise, |e| request.chrome_height + inset + e.height);
        Ok(SideContentMeasure { request: request.clone(), needed_height: height.clamp(request.chrome_height, MAX_LOGICAL), policy: self.policy })
    }

    fn revision(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.drawn.map(|e| (e.width.to_bits(), e.height.to_bits())).hash(&mut h);
        (self.any_width, self.otherwise.to_bits()).hash(&mut h);
        (self.policy == SideHeightPolicy::Fill).hash(&mut h);
        h.finish()
    }
}

/// Frame-scoped renderer borrowing `ModelApp` cleanly during `WorkspacePanelHost::show_deferred_with_content`.
pub(crate) struct FieldCraftFrameContent<'a> {
    pub(crate) app: &'a mut ModelApp,
}

impl FramePanelContent for FieldCraftFrameContent<'_> {
    fn render(
        &mut self,
        slot: ContentSlot,
        ui: &mut egui::Ui,
        context: &PanelContext,
        _content: &mut dyn PanelController,
        _services: &mut ContentServices<'_>,
    ) -> PanelResult<()> {
        if slot == ContentSlot::Title {
            match context.instance.0.as_str() {
                PANEL_BROWSER => ui.push_id("fc_panel_browser_title", |ui| crate::browser::header_title(ui)).inner,
                PANEL_STUDY => ui.push_id("fc_panel_study_title", |ui| crate::study::header_title(self.app, ui)).inner,
                _ => {}
            }
            return Ok(());
        }
        if !matches!(slot, ContentSlot::Body | ContentSlot::Inline) {
            return Ok(());
        }
        // The panel host draws its chrome with labels already translated; a body's kit widgets
        // pass message ids (`ui.close`), which must be looked up again.
        let _catalog_labels = solidcraft_ui_text::catalog_labels();
        let outer = egui::Rect::from_min_size(
            egui::pos2(context.outer.origin.x, context.outer.origin.y),
            egui::vec2(context.outer.size.width, context.outer.size.height),
        );
        let t = Tokens::get(self.app.ui.dark);
        match context.instance.0.as_str() {
            PANEL_BROWSER => {
                if !context.preview_geometry && context.native_host.is_none() {
                    self.app.place("browser", outer);
                }
                let rows = ui.push_id("fc_panel_browser", |ui| crate::browser::body(self.app, ui)).inner;
                if !context.preview_geometry && context.native_host.is_none() {
                    let drawn = Some(Extent { width: outer.width(), height: rows, revision: self.app.session.revision() });
                    remember(&mut self.app.panel_extents.browser, drawn, ui.ctx());
                }
            }
            PANEL_HISTORY => {
                if !context.preview_geometry && context.native_host.is_none() {
                    self.app.place("timeline", outer);
                    self.app.place("dock", outer);
                }
                let floating = slot != ContentSlot::Inline;
                ui.push_id("fc_panel_history", |ui| {
                    let lanes = ui.max_rect();
                    crate::dock::contents(self.app, ui, outer, lanes, floating);
                });
            }
            PANEL_STUDY => {
                if !context.preview_geometry && context.native_host.is_none() {
                    self.app.place("study", outer);
                    if crate::study::shown_tab(self.app) == crate::study::Tab::Results {
                        self.app.place("context:results", outer);
                    }
                }
                let content = ui.push_id("fc_panel_study", |ui| crate::study::body(self.app, ui)).inner;
                if !context.preview_geometry && context.native_host.is_none() {
                    let drawn = Some(Extent { width: outer.width(), height: content, revision: self.app.session.revision() });
                    remember(&mut self.app.panel_extents.study, drawn, ui.ctx());
                }
            }
            PANEL_INSPECTOR => {
                let preview = context.preview_geometry || context.native_host.is_some();
                let content = ui.push_id("fc_panel_inspector", |ui| crate::context::inspector_body(self.app, ui, &t, outer, preview)).inner;
                if !preview {
                    let drawn = content.map(|height| Extent { width: outer.width(), height, revision: self.app.session.revision() });
                    remember(&mut self.app.panel_extents.inspector, drawn, ui.ctx());
                }
            }
            _ => {}
        }
        Ok(())
    }
}

/// Keep a card's drawn extent; a change lays the cards out again next frame.
fn remember(kept: &mut Option<Extent>, drawn: Option<Extent>, ctx: &egui::Context) {
    if *kept != drawn {
        *kept = drawn;
        ctx.request_repaint();
    }
}

/// Format an OS window title for the popped-out Inspector panel.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn inspector_window_title(app: &ModelApp) -> String {
    match crate::context::inspector_heading(app) {
        Some((_, title)) => format!("{} — {title}", tr("panel.inspector")),
        None => tr("panel.inspector").into(),
    }
}

/// Execute deferred commands drained from `PanelSharedState` after the frame's panel pass.
pub(crate) fn execute_commands(app: &mut ModelApp, commands: Vec<PanelCommand>) {
    for cmd in commands {
        match cmd {
            PanelCommand::SetShowTree(open) => {
                app.ui.show_tree = open;
            }
            PanelCommand::SetShowTimeline(open) => {
                app.ui.show_timeline = open;
            }
            PanelCommand::ClearInspectorTop => {
                crate::context::clear_inspector_top(app);
            }
        }
    }
}

pub(crate) struct FieldCraftModels;
impl PanelModels for FieldCraftModels {
    fn read(&self, _owner: &ContentOwner, _key: &str) -> PanelResult<Value> {
        Err(error(Rule::MissingTarget, "FieldCraft panel bodies read ModelApp directly"))
    }
}

pub(crate) struct FieldCraftCommands;
impl ContentCommandSink for FieldCraftCommands {
    fn execute(&mut self, _owner: &ContentOwner, _command: &str, _input: Value) -> PanelResult<Value> {
        Err(error(Rule::Capability, "FieldCraft panel commands use PanelCommand queue"))
    }
}

#[derive(Default)]
pub(crate) struct FieldCraftLocal {
    keyboard: Option<(LocalScope, InstanceId)>,
}

impl PanelLocalServices for FieldCraftLocal {
    fn request(&mut self, scope: &LocalScope, request: LocalRequest) -> PanelResult<()> {
        scope.validate()?;
        request.validate()?;
        valid_id(&request.instance().0)?;
        match request {
            LocalRequest::KeyboardOwner { instance, .. } => {
                self.keyboard = Some((scope.clone(), instance));
            }
            LocalRequest::ReleaseKeyboard { instance } => {
                if self.keyboard.as_ref().is_some_and(|(_, owner)| *owner == instance) {
                    self.keyboard = None;
                }
            }
            LocalRequest::Overlay { region, .. } => {
                let _ = Point { x: region.bounds.origin.x, y: region.bounds.origin.y };
            }
            _ => {}
        }
        Ok(())
    }

    fn release(&mut self, scope: &LocalScope, instance: &InstanceId) {
        if self.keyboard.as_ref().is_some_and(|(s, id)| s == scope && id == instance) {
            self.keyboard = None;
        }
    }
}
