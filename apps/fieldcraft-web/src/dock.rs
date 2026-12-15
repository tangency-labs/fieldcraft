//! FieldCraft docked in another Craft app's page (SolidCraft's docs/docking-protocol.md,
//! "Transport › Web"): in a host's `iframe`, the page asks its parent for the docking's port and
//! token, takes them only from a host origin it accepts, and says hello over the port.
//!
//! The host may move the session into a window of its own and back ("Session › Undocking"): the
//! page the session leaves sends the model to the page it moves to over the move's port the host
//! offers, and answers the host's `undock.out` or `undock.in` once the new page holds it. The new
//! page, opened (or framed) by the host, says hello resuming the session and opens the model.

use std::cell::{Cell, RefCell};
use std::rc::Rc;

use craft_dock::commands::context::Runner;
use craft_dock::envelope::Failure;
use craft_dock::protocol::{AnyHostNote, AnyHostRequest, COMMANDS, DOCUMENT, IFRAME, KEYS, LOOK, codes};
use craft_dock::session::web::Origin;
use craft_dock::session::web::bootstrap::{Docked, GuestBootstrap};
use craft_dock::session::web::moving::{self, Reply, State};
use craft_dock::session::web::page::{Event, PageSession};
use craft_dock::session::{AppInfo, CORE, Hello, Inbound, PROTOCOL, Peer, Reason};
use craft_dock::transport::web::Sender;
use craft_dock::undock::{self, UNDOCK};
use serde_json::{Value, json};
use wasm_bindgen::JsCast as _;
use wasm_bindgen::closure::Closure;
use web_sys::MessagePort;

/// The host pages that may dock FieldCraft, space-separated: SolidCraft's web app. A build for a
/// local pair of servers names others with `FIELDCRAFT_DOCK_HOSTS`; the page's own address
/// never adds one.
const HOSTS: &str = match option_env!("FIELDCRAFT_DOCK_HOSTS") {
    Some(hosts) => hosts,
    None => "https://app.solidcraft.io",
};

/// What FieldCraft speaks docked in a page: the session, the `iframe` presentation, its commands
/// for the host, the host's look and keys, its saves with the host's, and moving into a window of
/// its own and back.
const FEATURES: &[(&str, u32)] = &[CORE, IFRAME, COMMANDS, LOOK, KEYS, DOCUMENT, UNDOCK];

type Session = PageSession<AnyHostRequest, AnyHostNote, ()>;
type Shared<T> = Rc<RefCell<T>>;

/// The page's docking, while a host docks it.
pub struct Dock {
    _bootstrap: GuestBootstrap,
    /// The session over the port the host handed over.
    session: Shared<Option<Session>>,
    /// Whether the host's welcome came: the session runs.
    welcomed: Rc<Cell<bool>>,
    /// The host's `session.close`, waiting for the app to keep its work.
    close: Rc<Cell<Option<u64>>>,
    /// The host's runs of FieldCraft's commands, carried to and from the app's context.
    runner: Shared<Runner>,
    /// The session's moves to and from other pages.
    moves: Shared<Moves>,
    /// The app's context, through which the host's look and keys reach it (`craft_dock::handoff`).
    ctx: egui::Context,
    /// The session runs with `document` and `keys` agreed: the host saves FieldCraft's work with its
    /// own.
    saves: Rc<Cell<bool>>,
    /// Ends the session when the page goes.
    _pagehide: Option<Listener>,
}

/// The session's moves (feature `undock`): out of this page, and into it.
#[derive(Default)]
struct Moves {
    /// The host's `undock.out` or `undock.in`, waiting for the move's port.
    asked: Option<u64>,
    /// The move's port the host offered, waiting for the request.
    port: Option<MessagePort>,
    /// The request of the move under way, answered when the new page holds the model.
    sending: Option<u64>,
    /// The state of the session this page resumes, waiting for the session to run, and its reply.
    arrived: Option<(State, Reply)>,
}

/// What moves with the session: the model and the page's files.
pub struct Moved {
    /// The model's bytes ([`fieldcraft_engine::Session::moving_bytes`]), its file, and whether it
    /// was saved.
    pub model: Vec<u8>,
    pub path: Option<String>,
    pub saved: bool,
    /// The page's files (the design and meshes the model refers to), by path.
    pub files: Vec<(String, Vec<u8>)>,
}

impl Moved {
    /// The state as it travels: the paths and the flag in `state`; the model, then each file, in
    /// `blobs`.
    fn into_state(self) -> State {
        let paths: Vec<&str> = self.files.iter().map(|(path, _)| path.as_str()).collect();
        let state = json!({"path": self.path, "saved": self.saved, "files": paths});
        let blobs = std::iter::once(self.model).chain(self.files.into_iter().map(|(_, bytes)| bytes)).collect();
        State { state, blobs }
    }

    /// A state that arrived, read back.
    fn from_state(state: State) -> Result<Moved, String> {
        let mut blobs = state.blobs.into_iter();
        let model = blobs.next().ok_or("a moved state with no model")?;
        let path = state.state.get("path").and_then(Value::as_str).map(str::to_owned);
        let saved = state.state.get("saved").and_then(Value::as_bool).ok_or("a moved state that does not say whether it was saved")?;
        let paths = state.state.get("files").and_then(Value::as_array).ok_or("a moved state with no list of files")?;
        if paths.len() != blobs.len() {
            return Err(format!("a moved state of {} files with {} contents", paths.len(), blobs.len()));
        }
        let files = paths
            .iter()
            .zip(blobs)
            .map(|(path, bytes)| path.as_str().map(|p| (p.to_owned(), bytes)).ok_or("a file path that is not text"))
            .collect::<Result<_, _>>()?;
        Ok(Moved { model, path, saved, files })
    }
}

impl Dock {
    /// Whether the host saves FieldCraft's work with its own ([`Dock::saves`]).
    pub fn host_saves(&self) -> bool {
        self.saves.get()
    }

    /// The host asked FieldCraft to end (`session.close`): keep the work, then call
    /// [`Dock::closed`] with this request.
    pub fn close_asked(&self) -> Option<u64> {
        self.close.take()
    }

    /// After the app's pass: its catalogue, its answers to the host's runs and their progress, its
    /// answers to the host's look and keys, the keys of the host's actions pressed in it, and the
    /// user's ask to move go to the host.
    pub fn pump(&self, ctx: &egui::Context) {
        let session = self.session.borrow();
        let pumped = session.as_ref().and_then(|session| session.with_peer(|peer| self.runner.borrow_mut().pump(peer)));
        if let Some(Err(e)) = pumped {
            log::warn!("dock: the host's commands: {e}");
        }
        let handed = session.as_ref().and_then(|session| session.with_peer(|peer| craft_dock::handoff::pump(&self.ctx, peer)));
        if let Some(Err(e)) = handed {
            log::warn!("dock: the host's look and keys: {e}");
        }
        if let Some(docked) = undock::take_ask(ctx) {
            let wanted = undock::GuestNote::Wanted(undock::Wanted { docked });
            let asked = session.as_ref().and_then(|session| session.with_peer(|peer| peer.speaks(UNDOCK).then(|| peer.note(&wanted, Vec::new()))));
            if let Some(Some(Err(e))) = asked {
                log::warn!("dock: the ask to move was not sent: {e}");
            }
        }
    }

    /// The work is kept: answer the host's `session.close` `req`, after which it removes the page.
    pub fn closed(&self, req: u64) {
        answer(&self.session, req, Ok(json!({})));
    }

    /// The host asks the session to move to another page and offered the move's port: its request.
    /// Answer it with [`Dock::leave`] or [`Dock::refuse_move`].
    pub fn move_asked(&self) -> Option<u64> {
        let moves = self.moves.borrow();
        moves.asked.filter(|_| moves.port.is_some())
    }

    /// Whether the session is moving out of this page: nothing done here now would move with it.
    pub fn leaving(&self) -> bool {
        self.moves.borrow().sending.is_some()
    }

    /// The model cannot move now: refuse the move `req` with `why`.
    pub fn refuse_move(&self, req: u64, why: String) {
        {
            let mut moves = self.moves.borrow_mut();
            moves.asked = None;
            moves.port = None;
        }
        answer(&self.session, req, Err(Failure::refused(codes::UNDOCK_REFUSED, why)));
    }

    /// Send `moved` to the page the session moves to, answering the move `req` once that page holds
    /// it; `gone` runs then, before the answer, at which the host removes this page.
    pub fn leave(&self, req: u64, moved: Moved, gone: impl FnOnce() + 'static) {
        let port = {
            let mut moves = self.moves.borrow_mut();
            moves.asked = None;
            moves.port.take()
        };
        let Some(port) = port else { return };
        let (session, moves) = (Rc::clone(&self.session), Rc::clone(&self.moves));
        let taken = move |result: Result<(), String>| {
            if moves.borrow_mut().sending.take() != Some(req) {
                // The host gave the move up meanwhile, and its cancel was answered.
                return;
            }
            let answered = match result {
                Ok(()) => {
                    gone();
                    Ok(json!({}))
                }
                Err(why) => Err(Failure::refused(codes::UNDOCK_REFUSED, format!("the new page did not take the model: {why}"))),
            };
            answer(&session, req, answered);
        };
        self.moves.borrow_mut().sending = Some(req);
        if let Err(e) = moving::send(port, moved.into_state(), taken) {
            self.moves.borrow_mut().sending = None;
            answer(&self.session, req, Err(Failure::refused(codes::UNDOCK_REFUSED, format!("the model was not sent: {e}"))));
        }
    }

    /// The model of the session this page resumes, once the session runs: open it, then answer the
    /// page it came from with [`Reply::taken`].
    pub fn arrived(&self) -> Option<(Result<Moved, String>, Reply)> {
        if !self.welcomed.get() {
            return None;
        }
        let (state, reply) = self.moves.borrow_mut().arrived.take()?;
        Some((Moved::from_state(state), reply))
    }
}

/// Answer the host's request `req` over the session, if it runs.
fn answer(session: &Shared<Option<Session>>, req: u64, outcome: Result<Value, Failure>) {
    let answered = session.borrow().as_ref().and_then(|session| session.with_peer(|peer| peer.answer(req, outcome)));
    if let Some(Err(e)) = answered {
        log::warn!("dock: the host's request {req} was not answered: {e}");
    }
}

/// The host's cancel of a move `req`, given up before the model was sent or while it is: whether
/// it was one.
fn cancel_move(moves: &RefCell<Moves>, peer: &mut Peer<Sender, ()>, req: u64) -> bool {
    {
        let mut moves = moves.borrow_mut();
        if moves.asked == Some(req) {
            moves.asked = None;
            moves.port = None;
        } else if moves.sending == Some(req) {
            moves.sending = None;
        } else {
            return false;
        }
    }
    if let Err(e) = peer.answer(req, Err(Failure::cancelled())) {
        log::warn!("dock: the host's cancel of {req} was not answered: {e}");
    }
    true
}

/// A listener on the page's window, removed when dropped.
struct Listener {
    event: &'static str,
    callback: Closure<dyn FnMut(web_sys::Event)>,
}

impl Drop for Listener {
    fn drop(&mut self) {
        if let Some(window) = web_sys::window() {
            // Nothing to undo when the page goes with its window.
            let _ = window.remove_event_listener_with_callback(self.event, self.callback.as_ref().unchecked_ref());
        }
    }
}

/// Say goodbye when the page goes (`session.goodbye`, as far as the browser lets a page that is
/// unloading send), so the host need not wait for its pings to go unanswered.
fn on_pagehide(session: &Shared<Option<Session>>) -> Option<Listener> {
    let window = web_sys::window()?;
    let session = Rc::clone(session);
    let callback = Closure::<dyn FnMut(web_sys::Event)>::new(move |_: web_sys::Event| {
        if let Some(session) = session.borrow().as_ref() {
            session.with_peer(|peer| peer.goodbye(Reason::Closed));
        }
    });
    match window.add_event_listener_with_callback("pagehide", callback.as_ref().unchecked_ref()) {
        Ok(()) => Some(Listener { event: "pagehide", callback }),
        Err(e) => {
            log::warn!("dock: the page's end will not be said: {}", crate::web::js_err(e));
            None
        }
    }
}

/// Ask the window that may dock this page (its parent while framed, the opener of a window of its
/// own) for the docking's port; `None` when none may (FieldCraft on its own) or the page cannot
/// ask. `ctx` is woken when the host asks the app something.
pub fn start(ctx: egui::Context) -> Option<Dock> {
    GuestBootstrap::host_window()?;
    let hosts = match HOSTS.split_whitespace().map(Origin::parse).collect::<Result<Vec<_>, _>>() {
        Ok(hosts) => hosts,
        Err(e) => {
            log::error!("dock: FIELDCRAFT_DOCK_HOSTS: {e}");
            return None;
        }
    };
    let session = Rc::new(RefCell::new(None));
    let welcomed = Rc::new(Cell::new(false));
    let close = Rc::new(Cell::new(None));
    let runner = Rc::new(RefCell::new(Runner::new(ctx.clone())));
    let moves = Rc::new(RefCell::new(Moves::default()));
    let (held, running, asked, runs, moving) = (Rc::clone(&session), Rc::clone(&welcomed), Rc::clone(&close), Rc::clone(&runner), Rc::clone(&moves));
    let (offered, woken) = (Rc::clone(&moves), ctx.clone());
    let app_ctx = ctx.clone();
    let saves = Rc::new(Cell::new(false));
    let agreed = Rc::clone(&saves);
    let docked = move |Docked { halves: (tx, rx), token, resume }: Docked| {
        let features = FEATURES.iter().map(|(name, version)| ((*name).to_owned(), *version)).collect();
        let app = AppInfo::new("FieldCraft", env!("CARGO_PKG_VERSION"));
        let (resume, port) = resume.unzip();
        // The session puts the token in the hello.
        let hello = Hello { protocol: PROTOCOL, app, features, token: None, resume, fields: Default::default() };
        if let Some(port) = port {
            let (arrived, ctx) = (Rc::clone(&moving), ctx.clone());
            let received = moving::receive(port, move |state, reply| {
                log::info!("dock: the moving session's model arrived");
                arrived.borrow_mut().arrived = Some((state, reply));
                ctx.request_repaint();
            });
            if let Err(e) = received {
                log::warn!("dock: the moving session's model cannot arrive: {e}");
            }
        }
        let on = move |peer: &mut Peer<Sender, ()>, event: Event<AnyHostRequest, AnyHostNote, ()>| match event {
            Event::Welcome(welcome) => {
                log::info!("dock: docked in {}", welcome.app);
                // In a window of its own, FieldCraft shows the way back into its host.
                undock::set_undocked(&ctx, (!GuestBootstrap::framed()).then(|| welcome.app.name.clone()));
                running.set(true);
                // Save is the host's only when a save pressed here can reach it too (`keys.pressed`).
                agreed.set([DOCUMENT, KEYS].iter().all(|feature| craft_dock::session::speaks(&welcome.features, *feature)));
                // The next pass hands the host FieldCraft's catalogue: the app may be idle.
                ctx.request_repaint();
            }
            Event::Inbound(Inbound::Close { req }) => {
                asked.set(Some(req));
                ctx.request_repaint();
            }
            Event::Inbound(Inbound::Request { req, request: AnyHostRequest::Commands(request) }) => {
                if let Err(e) = runs.borrow_mut().take(peer, req, request) {
                    log::warn!("dock: the host's request {req}: {e}");
                }
            }
            // The host's look and keys go to the app through its context, as on the desktop.
            Event::Inbound(Inbound::Request { req, request: AnyHostRequest::Base(request) }) => {
                if let Err(e) = craft_dock::handoff::hand(&ctx, peer, req, request) {
                    log::warn!("dock: the host's request {req}: {e}");
                }
            }
            Event::Inbound(Inbound::Request { req, request: AnyHostRequest::Undock(_) }) => {
                moving.borrow_mut().asked = Some(req);
                ctx.request_repaint();
            }
            // A cancel is the look and keys' handoff's, a run's, or a move's.
            Event::Inbound(Inbound::Cancel(req)) => {
                let cancelled = craft_dock::handoff::cancel(&ctx, peer, req).and_then(|taken| match taken {
                    true => Ok(true),
                    false => runs.borrow_mut().cancel(peer, req),
                });
                match cancelled {
                    Ok(true) => {}
                    Ok(false) => {
                        if cancel_move(&moving, peer, req) {
                            ctx.request_repaint();
                        }
                    }
                    Err(e) => log::warn!("dock: the host's cancel of {req}: {e}"),
                }
            }
            Event::Inbound(Inbound::Ended { reason, .. }) => {
                log::info!("dock: the session ended: {reason}");
                agreed.set(false);
                ctx.request_repaint();
            }
            // The web presentation's own messages come with its feature; this side asks nothing
            // with a timeout.
            Event::Inbound(_) | Event::Expired(_) => {}
        };
        let started = Session::guest(tx, rx, (), hello, token, on, |e| log::warn!("dock: not docked: {e}"));
        match started {
            Ok(started) => *held.borrow_mut() = Some(started),
            Err(e) => log::warn!("dock: could not say hello: {e}"),
        }
    };
    // The host offers a move's port beside its request to move; the two arrive in either order.
    let offer = move |port: MessagePort| {
        offered.borrow_mut().port = Some(port);
        woken.request_repaint();
    };
    match GuestBootstrap::ask(hosts, docked, offer) {
        Ok(bootstrap) => {
            let pagehide = on_pagehide(&session);
            Some(Dock { _bootstrap: bootstrap, session, welcomed, close, runner, moves, ctx: app_ctx, saves, _pagehide: pagehide })
        }
        Err(e) => {
            log::warn!("dock: could not ask the window that may dock this page: {e}");
            None
        }
    }
}
