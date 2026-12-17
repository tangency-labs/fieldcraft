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

use craft_dock::envelope::Failure;
use craft_dock::handoff::{ForRunner, GuestSide};
use craft_dock::protocol::{
    AnyHostNote, AnyHostRequest, COMMANDS, DESIGN, DOCUMENT, HelloFields, IFRAME, KEYS, LOOK, POPUPS, Role, SURFACES, TOOL_SETS, VIEW, codes,
    fields_of,
};
use craft_dock::session::web::Origin;
use craft_dock::session::web::bootstrap::{Docked, GuestBootstrap};
use craft_dock::session::web::moving::{self, Reply, State};
use craft_dock::session::web::page::{Event, PageSession};
use craft_dock::session::{CORE, Hello, Inbound, PROTOCOL, Peer, Reason};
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

/// What FieldCraft speaks docked in a page: what it speaks docked on the desktop, with the `iframe`
/// presentation for `frames` and no `layer3d` (docs/docking-protocol.md, "On the web").
const FEATURES: &[(&str, u32)] = &[CORE, IFRAME, SURFACES, POPUPS, TOOL_SETS, COMMANDS, LOOK, KEYS, DOCUMENT, DESIGN, VIEW, UNDOCK];

type Session = PageSession<AnyHostRequest, AnyHostNote, ()>;
type Shared<T> = Rc<RefCell<T>>;

/// The page's docking, while a host docks it.
pub struct Dock {
    _bootstrap: GuestBootstrap,
    /// The session over the port the host handed over.
    session: Shared<Option<Session>>,
    /// Whether the host's welcome came: the session runs.
    welcomed: Rc<Cell<bool>>,
    /// The host refused the page's hello, or did not answer it: the page runs on its own.
    refused: Rc<Cell<bool>>,
    /// The host's `session.close`, waiting for the app to keep its work.
    close: Rc<Cell<Option<u64>>>,
    /// Every feature's requests, carried to and from the app's context, as on the desktop.
    side: Shared<GuestSide>,
    /// The session's moves to and from other pages.
    moves: Shared<Moves>,
    /// The app's context, through which the features reach it (`craft_dock::handoff`).
    ctx: egui::Context,
    /// What a window of its own keeps when its user closes it ([`Dock::keep`]).
    kept: Shared<Option<Moved>>,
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
    /// The session moved out of this page: what is closed here is no longer the guest.
    left: bool,
}

/// What moves with the session: the model and the page's files.
pub struct Moved {
    /// The model's bytes ([`fieldcraft_engine::Session::moving_bytes`]), its file, and whether it
    /// was saved.
    pub model: Vec<u8>,
    pub path: Option<String>,
    pub saved: bool,
    /// The page's files (meshes the model refers to), by path.
    pub files: Vec<(String, Vec<u8>)>,
    /// The designs the host gave by their bytes, by the path the model refers to each at.
    pub designs: Vec<(String, Vec<u8>)>,
}

impl Moved {
    /// The state as it travels: the paths and the flag in `state`; the model, then each file, then
    /// each design, in `blobs`.
    fn into_state(self) -> State {
        let paths: Vec<&str> = self.files.iter().map(|(path, _)| path.as_str()).collect();
        let designs: Vec<&str> = self.designs.iter().map(|(path, _)| path.as_str()).collect();
        let state = json!({"path": self.path, "saved": self.saved, "files": paths, "designs": designs});
        let blobs = std::iter::once(self.model)
            .chain(self.files.into_iter().map(|(_, bytes)| bytes))
            .chain(self.designs.into_iter().map(|(_, bytes)| bytes))
            .collect();
        State { state, blobs }
    }

    /// A state that arrived, read back.
    fn from_state(state: State) -> Result<Moved, String> {
        let mut blobs = state.blobs.into_iter();
        let model = blobs.next().ok_or("a moved state with no model")?;
        let path = state.state.get("path").and_then(Value::as_str).map(str::to_owned);
        let saved = state.state.get("saved").and_then(Value::as_bool).ok_or("a moved state that does not say whether it was saved")?;
        let paths = state.state.get("files").and_then(Value::as_array).ok_or("a moved state with no list of files")?;
        let designs = state.state.get("designs").and_then(Value::as_array).ok_or("a moved state with no list of designs")?;
        if paths.len() + designs.len() != blobs.len() {
            return Err(format!("a moved state of {} files and {} designs with {} contents", paths.len(), designs.len(), blobs.len()));
        }
        let mut named =
            paths.iter().chain(designs).zip(blobs).map(|(path, bytes)| path.as_str().map(|p| (p.to_owned(), bytes)).ok_or("a path that is not text"));
        let files = named.by_ref().take(paths.len()).collect::<Result<_, _>>()?;
        let designs = named.collect::<Result<_, _>>()?;
        Ok(Moved { model, path, saved, files, designs })
    }
}

impl Dock {
    /// Whether the host refused this page, or never answered its hello.
    pub fn refused(&self) -> bool {
        self.refused.get()
    }

    /// After the app's pass, which drew the page: the first time the session runs, the host hears
    /// it (`surface.drawn`) and may show FieldCraft; and where the placed part's popups are now
    /// (`popups.shown`), for the host to let them through.
    pub fn drawn(&self) {
        if !self.welcomed.get() {
            return;
        }
        let mut notes: Vec<_> = self.side.borrow_mut().drawn().into_iter().collect();
        if craft_dock::handoff::speaks(&self.ctx, POPUPS) {
            notes.extend(craft_dock::surfaces::page::popups(&self.ctx));
        }
        let session = self.session.borrow();
        let sent =
            session.as_ref().and_then(|session| session.with_peer(|peer| notes.iter().try_for_each(|note| peer.note(note, Vec::new()).map(|_| ()))));
        if let Some(Err(e)) = sent {
            log::warn!("dock: the page's surfaces were not said: {e}");
        }
    }

    /// The host asked FieldCraft to end (`session.close`): keep the work, then call
    /// [`Dock::closed`] with this request.
    pub fn close_asked(&self) -> Option<u64> {
        self.close.take()
    }

    /// After the app's pass: what it handed out for the host goes to it
    /// ([`GuestSide::pump`]), as on the desktop.
    pub fn pump(&self) {
        let session = self.session.borrow();
        let pumped = session.as_ref().and_then(|session| session.with_peer(|peer| self.side.borrow_mut().pump(&self.ctx, peer)));
        if let Some(Err(e)) = pumped {
            log::warn!("dock: the app's answers were not sent: {e}");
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
                    moves.borrow_mut().left = true;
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

    /// In a window of its own: what the host keeps when the user closes the window (`undock.closed`),
    /// the model as it is now; `None` once docked. A closing page cannot ask the app for it.
    pub fn keep(&self, moved: Option<Moved>) {
        *self.kept.borrow_mut() = moved;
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
/// unloading send), so the host need not wait for its pings to go unanswered. A window of its own
/// says first that its user closed it, with the model it kept (`undock.closed`), unless the
/// session has moved out of it.
fn on_pagehide(session: &Shared<Option<Session>>, kept: &Shared<Option<Moved>>, moves: &Shared<Moves>) -> Option<Listener> {
    let window = web_sys::window()?;
    let (session, kept, moves) = (Rc::clone(session), Rc::clone(kept), Rc::clone(moves));
    let callback = Closure::<dyn FnMut(web_sys::Event)>::new(move |_: web_sys::Event| {
        let session = session.borrow();
        let Some(session) = session.as_ref() else { return };
        let moved_out = moves.borrow().left;
        session.with_peer(|peer| {
            if let Some(kept) = kept.borrow_mut().take().filter(|_| !moved_out && !GuestBootstrap::framed())
                && let Err(e) = say_closed(peer, kept)
            {
                log::warn!("dock: the closed window's model was not kept: {e}");
            }
            peer.goodbye(Reason::Closed);
        });
    });
    match window.add_event_listener_with_callback("pagehide", callback.as_ref().unchecked_ref()) {
        Ok(()) => Some(Listener { event: "pagehide", callback }),
        Err(e) => {
            log::warn!("dock: the page's end will not be said: {}", crate::web::js_err(e));
            None
        }
    }
}

/// Say `undock.closed` with `kept`, the model a closing window of its own keeps: its state, and its
/// files beside the note.
fn say_closed(peer: &mut Peer<Sender, ()>, kept: Moved) -> Result<(), String> {
    let State { state, blobs } = kept.into_state();
    let lengths = blobs.iter().map(|blob| blob.len() as u64).collect();
    let handles = blobs
        .iter()
        .map(|blob| <js_sys::ArrayBuffer as craft_dock::transport::Blob>::of(blob))
        .collect::<std::io::Result<Vec<_>>>()
        .map_err(|e| e.to_string())?;
    let note = undock::GuestNote::Closed(undock::Closed { kept: Some(undock::KeptState { state, blobs: lengths }) });
    peer.note(&note, handles).map(|_| ()).map_err(|e| e.to_string())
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
    let side = Rc::new(RefCell::new(GuestSide::default()));
    let moves = Rc::new(RefCell::new(Moves::default()));
    let (held, running, asked, sides, moving) = (Rc::clone(&session), Rc::clone(&welcomed), Rc::clone(&close), Rc::clone(&side), Rc::clone(&moves));
    let (offered, woken) = (Rc::clone(&moves), ctx.clone());
    let app_ctx = ctx.clone();
    let refused = Rc::new(Cell::new(false));
    let (said_no, waking) = (Rc::clone(&refused), ctx.clone());
    let docked = move |Docked { halves: (tx, rx), token, resume }: Docked| {
        let features = FEATURES.iter().map(|(name, version)| ((*name).to_owned(), *version)).collect();
        let app = fieldcraft_ui_egui::docked::app_info();
        let (resume, port) = resume.unzip();
        // Its workspaces, and the ribbon the host may show in its own (the web has no 3D layer).
        let parts = fieldcraft_ui_egui::docked::parts().into_iter().filter(|part| part.role != Role::Layer3d).collect();
        let fields = match fields_of(&HelloFields { tool_sets: Some(fieldcraft_ui_egui::docked::tool_sets()), parts: Some(parts) }) {
            Ok(fields) => fields,
            Err(e) => return log::warn!("dock: could not say hello: {e}"),
        };
        // The session puts the token in the hello.
        let hello = Hello { protocol: PROTOCOL, app, features, token: None, resume, fields };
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
                // The app reads what the session agreed; its next pass hands the host its catalogue.
                craft_dock::handoff::welcomed(&ctx, &welcome.features);
            }
            Event::Inbound(Inbound::Close { req }) => {
                asked.set(Some(req));
                ctx.request_repaint();
            }
            // Every feature's request goes to the app through its context, as on the desktop; a move
            // is this page's.
            Event::Inbound(Inbound::Request { req, request, handles }) => match sides.borrow_mut().request(&ctx, peer, req, request, handles) {
                Ok(None) => {}
                Ok(Some(ForRunner::Request(req, AnyHostRequest::Undock(_)))) => {
                    moving.borrow_mut().asked = Some(req);
                    ctx.request_repaint();
                }
                Ok(Some(ForRunner::Request(req, other))) => {
                    let failure = Failure::unknown_method(craft_dock::session::Message::name(&other));
                    if let Err(e) = peer.answer(req, Err(failure)) {
                        log::warn!("dock: the host's request {req}: {e}");
                    }
                }
                // The presentation's: where the host shows the page's surfaces.
                Ok(Some(ForRunner::Note(note))) => craft_dock::surfaces::page::note(&ctx, &note),
                Err(e) => log::warn!("dock: the host's request {req}: {e}"),
            },
            Event::Inbound(Inbound::Note(note, _)) => {
                // The `iframe`'s size and visibility are the browser's; where the host shows the
                // panel and the parts in the page is the page runner's.
                let presented = sides.borrow_mut().note(&ctx, note);
                if let Some(ForRunner::Note(note)) = presented {
                    craft_dock::surfaces::page::note(&ctx, &note);
                }
            }
            // A cancel is a feature's, or a move's.
            Event::Inbound(Inbound::Cancel(req)) => {
                let cancelled = sides.borrow_mut().cancel(&ctx, peer, req);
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
                craft_dock::handoff::ended(&ctx);
            }
            // The web presentation's own messages come with its feature; this side asks nothing
            // with a timeout.
            Event::Inbound(_) | Event::Expired(_) => {}
        };
        let (said_no, waking) = (Rc::clone(&said_no), waking.clone());
        let failed = move |e| {
            log::warn!("dock: not docked: {e}");
            said_no.set(true);
            waking.request_repaint();
        };
        let started = Session::guest(tx, rx, (), hello, token, on, failed);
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
            let kept = Rc::new(RefCell::new(None));
            let pagehide = on_pagehide(&session, &kept, &moves);
            Some(Dock { _bootstrap: bootstrap, session, welcomed, refused, close, side, moves, ctx: app_ctx, kept, _pagehide: pagehide })
        }
        Err(e) => {
            log::warn!("dock: could not ask the window that may dock this page: {e}");
            None
        }
    }
}
