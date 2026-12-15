//! FieldCraft docked in another Craft app's page (SolidCraft's docs/docking-protocol.md,
//! "Transport › Web"): in a host's `iframe`, the page asks its parent for the docking's port and
//! token, takes them only from a host origin it accepts, and says hello over the port.

use std::cell::{Cell, RefCell};
use std::rc::Rc;

use craft_dock::commands::context::Runner;
use craft_dock::protocol::{AnyHostNote, AnyHostRequest, COMMANDS, DOCUMENT, IFRAME, KEYS, LOOK};
use craft_dock::session::web::Origin;
use craft_dock::session::web::bootstrap::GuestBootstrap;
use craft_dock::session::web::page::{Event, PageSession};
use craft_dock::session::{AppInfo, CORE, Hello, Inbound, PROTOCOL, Peer};
use craft_dock::transport::web::Sender;

/// The host pages that may dock FieldCraft, space-separated: SolidCraft's web app. A build for a
/// local pair of servers names others with `FIELDCRAFT_DOCK_HOSTS`; the page's own address
/// never adds one.
const HOSTS: &str = match option_env!("FIELDCRAFT_DOCK_HOSTS") {
    Some(hosts) => hosts,
    None => "https://app.solidcraft.io",
};

/// What FieldCraft speaks docked in a page: the session, the `iframe` presentation, its commands
/// for the host, the host's look and keys, and its saves with the host's.
const FEATURES: &[(&str, u32)] = &[CORE, IFRAME, COMMANDS, LOOK, KEYS, DOCUMENT];

type Session = PageSession<AnyHostRequest, AnyHostNote, ()>;

/// The page's docking, while it is framed.
pub struct Dock {
    _bootstrap: GuestBootstrap,
    /// The session over the port the host handed over.
    session: Rc<RefCell<Option<Session>>>,
    /// The host's `session.close`, waiting for the app to keep its work.
    close: Rc<Cell<Option<u64>>>,
    /// The host's runs of FieldCraft's commands, carried to and from the app's context.
    runner: Rc<RefCell<Runner>>,
    /// The app's context, through which the host's look and keys reach it (`craft_dock::handoff`).
    ctx: egui::Context,
    /// The session runs with `document` and `keys` agreed: the host saves FieldCraft's work with its
    /// own.
    saves: Rc<Cell<bool>>,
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
    /// answers to the host's look and keys, and the keys of the host's actions pressed in it go to
    /// the host.
    pub fn pump(&self) {
        let session = self.session.borrow();
        let pumped = session.as_ref().and_then(|session| session.with_peer(|peer| self.runner.borrow_mut().pump(peer)));
        if let Some(Err(e)) = pumped {
            log::warn!("dock: the host's commands: {e}");
        }
        let handed = session.as_ref().and_then(|session| session.with_peer(|peer| craft_dock::handoff::pump(&self.ctx, peer)));
        if let Some(Err(e)) = handed {
            log::warn!("dock: the host's look and keys: {e}");
        }
    }

    /// The work is kept: answer the host's `session.close` `req`, after which it removes the page.
    pub fn closed(&self, req: u64) {
        let answered = self.session.borrow().as_ref().and_then(|session| session.with_peer(|peer| peer.answer(req, Ok(serde_json::json!({})))));
        if let Some(Err(e)) = answered {
            log::warn!("dock: session.close was not answered: {e}");
        }
    }
}

/// Ask the framing page for the docking's port; `None` when the page is not framed (FieldCraft
/// on its own) or cannot ask. `ctx` is woken when the host asks the app something.
pub fn start(ctx: egui::Context) -> Option<Dock> {
    if !GuestBootstrap::framed() {
        return None;
    }
    let hosts = match HOSTS.split_whitespace().map(Origin::parse).collect::<Result<Vec<_>, _>>() {
        Ok(hosts) => hosts,
        Err(e) => {
            log::error!("dock: FIELDCRAFT_DOCK_HOSTS: {e}");
            return None;
        }
    };
    let session = Rc::new(RefCell::new(None));
    let held = Rc::clone(&session);
    let close = Rc::new(Cell::new(None));
    let asked = Rc::clone(&close);
    let runner = Rc::new(RefCell::new(Runner::new(ctx.clone())));
    let runs = Rc::clone(&runner);
    let app_ctx = ctx.clone();
    let saves = Rc::new(Cell::new(false));
    let agreed = Rc::clone(&saves);
    let bootstrap = GuestBootstrap::ask(hosts, move |(tx, rx), token| {
        let features = FEATURES.iter().map(|(name, version)| ((*name).to_owned(), *version)).collect();
        let app = AppInfo::new("FieldCraft", env!("CARGO_PKG_VERSION"));
        // The session puts the token in the hello.
        let hello = Hello { protocol: PROTOCOL, app, features, token: None, fields: Default::default() };
        let on = move |peer: &mut Peer<Sender, ()>, event: Event<AnyHostRequest, AnyHostNote, ()>| match event {
            Event::Welcome(welcome) => {
                log::info!("dock: docked in {}", welcome.app);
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
            Event::Inbound(Inbound::Cancel(req)) => {
                let cancelled = match craft_dock::handoff::cancel(&ctx, peer, req) {
                    Ok(true) => Ok(()),
                    Ok(false) => runs.borrow_mut().cancel(peer, req).map(|_| ()),
                    Err(e) => Err(e),
                };
                if let Err(e) = cancelled {
                    log::warn!("dock: the host's cancel of {req}: {e}");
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
    });
    match bootstrap {
        Ok(bootstrap) => Some(Dock { _bootstrap: bootstrap, session, close, runner, ctx: app_ctx, saves }),
        Err(e) => {
            log::warn!("dock: could not ask the framing page: {e}");
            None
        }
    }
}
