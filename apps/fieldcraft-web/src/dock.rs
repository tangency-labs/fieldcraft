//! FieldCraft docked in another Craft app's page (SolidCraft's docs/docking-protocol.md,
//! "Transport › Web"): in a host's `iframe`, the page asks its parent for the docking's port and
//! token, takes them only from a host origin it accepts, and says hello over the port.

use std::cell::RefCell;
use std::rc::Rc;

use craft_dock::protocol::{AnyHostNote, AnyHostRequest, IFRAME};
use craft_dock::session::web::Origin;
use craft_dock::session::web::bootstrap::GuestBootstrap;
use craft_dock::session::web::page::{Event, PageSession};
use craft_dock::session::{AppInfo, CORE, Hello, Inbound, PROTOCOL};

/// The host pages that may dock FieldCraft, space-separated: SolidCraft's web app. A build for a
/// local pair of servers names others with `FIELDCRAFT_DOCK_HOSTS`; the page's own address
/// never adds one.
const HOSTS: &str = match option_env!("FIELDCRAFT_DOCK_HOSTS") {
    Some(hosts) => hosts,
    None => "https://app.solidcraft.io",
};

/// What FieldCraft speaks docked in a page: the session and the `iframe` presentation.
const FEATURES: &[(&str, u32)] = &[CORE, IFRAME];

type Session = PageSession<AnyHostRequest, AnyHostNote, ()>;

/// The page's docking, while it is framed.
pub struct Dock {
    _bootstrap: GuestBootstrap,
    /// The session over the port the host handed over.
    _session: Rc<RefCell<Option<Session>>>,
}

/// Ask the framing page for the docking's port; `None` when the page is not framed (FieldCraft
/// on its own) or cannot ask.
pub fn start() -> Option<Dock> {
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
    let bootstrap = GuestBootstrap::ask(hosts, move |(tx, rx), token| {
        let features = FEATURES.iter().map(|(name, version)| ((*name).to_owned(), *version)).collect();
        let app = AppInfo::new("FieldCraft", env!("CARGO_PKG_VERSION"));
        // The session puts the token in the hello.
        let hello = Hello { protocol: PROTOCOL, app, features, token: None, fields: Default::default() };
        let on = |_: &mut _, event| match event {
            Event::Welcome(welcome) => log::info!("dock: docked in {}", welcome.app),
            Event::Inbound(Inbound::Ended { reason, .. }) => log::info!("dock: the session ended: {reason}"),
            // The web presentation's own messages come with its feature.
            Event::Inbound(_) => {}
        };
        let started = Session::guest(tx, rx, (), hello, token, on, |e| log::warn!("dock: not docked: {e}"));
        match started {
            Ok(started) => *held.borrow_mut() = Some(started),
            Err(e) => log::warn!("dock: could not say hello: {e}"),
        }
    });
    match bootstrap {
        Ok(bootstrap) => Some(Dock { _bootstrap: bootstrap, _session: session }),
        Err(e) => {
            log::warn!("dock: could not ask the framing page: {e}");
            None
        }
    }
}
