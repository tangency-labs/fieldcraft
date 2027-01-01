//! `fieldcraft-cli` on PATH for the macOS app (#2384): a disk image has no installer step, so the app
//! links the CLI inside its bundle into `/opt/homebrew/bin` or `/usr/local/bin`. At launch it does so
//! quietly when one of them is writable; Help › Install fieldcraft-cli command asks for an
//! administrator's password when it must. Only a link to a FieldCraft app is ever replaced, and at launch
//! only when that app is gone: opening a second copy once does not change what the terminal runs.
//! Adapted from SolidCraft's `cli_link.rs`.

use std::path::{Path, PathBuf};
use std::sync::mpsc::TryRecvError;

use crate::ModelApp;
use crate::inbox::{Inbox, channel};
use fieldcraft_engine::usage::Origin;

const NAME: &str = "fieldcraft-cli";
/// The folders a link goes in, best first.
const DIRS: &[&str] = &["/opt/homebrew/bin", "/usr/local/bin"];

/// What a link's place holds now.
#[derive(Debug, PartialEq)]
enum Slot {
    Empty,
    /// A symbolic link, to this path (a relative one from the link's folder).
    Link(PathBuf),
    /// A file, a folder, or anything else: the user's.
    Other,
}

/// What came of looking for a place for the link.
#[derive(Debug, PartialEq)]
enum Linked {
    /// The link is there, made or kept.
    Here(PathBuf),
    /// A `fieldcraft-cli` that is not an app's: the user's, left alone.
    Foreign(PathBuf),
    /// A link to another copy of the app that is still there.
    OtherApp(PathBuf),
    /// The link must go here, and the user may not write it.
    Denied(PathBuf),
}

/// What came of Help › Install fieldcraft-cli command, for the status line.
#[derive(Debug, PartialEq)]
pub(crate) struct Outcome {
    text: String,
    error: bool,
}

fn done(text: impl Into<String>) -> Outcome {
    Outcome { text: text.into(), error: false }
}

fn failed(text: impl Into<String>) -> Outcome {
    Outcome { text: text.into(), error: true }
}

/// Whether `target` is the CLI inside some app bundle (the link of an older or moved one is ours to
/// renew).
fn ours(target: &Path) -> bool {
    target.ends_with(Path::new("Contents/MacOS").join(NAME)) && target.ancestors().nth(3).and_then(Path::extension).is_some_and(|e| e == "app")
}

/// Whether the app will still be there later: not on its disk image, nor in the folder macOS runs a
/// downloaded app from until it is moved.
fn settled(cli: &Path) -> bool {
    !cli.starts_with("/Volumes") && !cli.iter().any(|part| part == "AppTranslocation")
}

fn slot(link: &Path) -> Slot {
    match std::fs::symlink_metadata(link) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Slot::Empty,
        Ok(m) if m.file_type().is_symlink() => std::fs::read_link(link).map_or(Slot::Other, |to| Slot::Link(link.with_file_name("").join(to))),
        Err(_) | Ok(_) => Slot::Other,
    }
}

/// The CLI beside the running app, when the app runs from a bundle.
fn bundled_cli() -> Option<PathBuf> {
    let cli = std::env::current_exe().ok()?.parent()?.join(NAME);
    (cli.is_file() && ours(&cli)).then_some(cli)
}

/// Whether one of `folders`, other than the link's own `dirs`, has a `fieldcraft-cli`.
fn elsewhere(mut folders: impl Iterator<Item = PathBuf>, dirs: &[&str]) -> bool {
    folders.any(|d| !dirs.iter().any(|x| Path::new(x) == d) && d.join(NAME).exists())
}

/// Link `cli` as `link`, in one step: a failure leaves the link there was.
#[cfg(unix)]
fn write_link(cli: &Path, link: &Path) -> std::io::Result<()> {
    let new = link.with_file_name(format!(".{NAME}-{}", std::process::id()));
    std::os::unix::fs::symlink(cli, &new)?;
    std::fs::rename(&new, link).inspect_err(|_| {
        let _ = std::fs::remove_file(&new);
    })
}

#[cfg(not(unix))]
fn write_link(_cli: &Path, _link: &Path) -> std::io::Result<()> {
    Err(std::io::ErrorKind::Unsupported.into())
}

/// Link `cli` into `dirs`, which the terminal searches in this order. The first link there is the one it
/// finds, so that one is kept or renewed; without any, the first folder that takes it gets it. A link to
/// another app that is still there is replaced only to `switch` to this one.
fn link_in(dirs: &[&str], cli: &Path, switch: bool) -> Linked {
    let links: Vec<(PathBuf, Slot)> = dirs
        .iter()
        .filter(|d| Path::new(d).is_dir())
        .map(|d| {
            let link = Path::new(d).join(NAME);
            let slot = slot(&link);
            (link, slot)
        })
        .collect();
    let foreign = links.iter().find(|(_, slot)| match slot {
        Slot::Empty => false,
        Slot::Link(t) => !ours(t),
        Slot::Other => true,
    });
    if let Some((link, _)) = foreign {
        return Linked::Foreign(link.clone());
    }
    let first = links.iter().find_map(|(link, slot)| if let Slot::Link(t) = slot { Some((link, t)) } else { None });
    if let Some((link, target)) = first {
        return if target == cli {
            Linked::Here(link.clone())
        } else if !switch && target.exists() {
            Linked::OtherApp(link.clone())
        } else if write_link(cli, link).is_ok() {
            Linked::Here(link.clone())
        } else {
            Linked::Denied(link.clone())
        };
    }
    match links.into_iter().find(|(link, _)| write_link(cli, link).is_ok()) {
        Some((link, _)) => Linked::Here(link),
        // On every Mac's PATH, and made when it is missing.
        None => Linked::Denied(Path::new("/usr/local/bin").join(NAME)),
    }
}

/// The folders where users keep their own programs. An app opened from the Finder gets the system's
/// PATH, not the terminal's.
fn user_dirs(home: &Path) -> Vec<PathBuf> {
    [".cargo/bin", ".local/bin", "bin"].iter().map(|d| home.join(d)).chain(["/opt/local/bin".into()]).collect()
}

/// At launch, off the window's thread: best effort, and silent. Nothing off macOS, outside a bundle,
/// or when the user has a `fieldcraft-cli` somewhere else.
pub fn install_on_launch() {
    if !cfg!(target_os = "macos") {
        return;
    }
    let Some(cli) = bundled_cli().filter(|cli| settled(cli)) else { return };
    let path = std::env::var_os("PATH").unwrap_or_default();
    let home = std::env::var_os("HOME").map(|h| user_dirs(Path::new(&h))).unwrap_or_default();
    if elsewhere(std::env::split_paths(&path).chain(home), DIRS) {
        return;
    }
    log::info!("{NAME}: {:?}", link_in(DIRS, &cli, false));
}

/// Help › Install fieldcraft-cli command: the same for this copy of the app, as an administrator where
/// the user may not write.
fn install() -> Outcome {
    let Some(cli) = bundled_cli() else { return failed(format!("{NAME} was not found inside this app")) };
    if !settled(&cli) {
        return failed("Move FieldCraft to the Applications folder first, and open it there");
    }
    let link = match link_in(DIRS, &cli, true) {
        Linked::Here(link) => return done(format!("{NAME} is available as {}", link.display())),
        Linked::Foreign(link) | Linked::OtherApp(link) => {
            return failed(format!("Not installed: another {} is in the way", link.display()));
        }
        Linked::Denied(link) => link,
    };
    let Some(script) = admin_script(&cli, &link) else {
        return failed("The app's path has a character that cannot be used here; move FieldCraft to the Applications folder");
    };
    match std::process::Command::new("/usr/bin/osascript").args(["-e", &script]).output() {
        Ok(o) if o.status.success() => done(format!("{NAME} is available as {}", link.display())),
        // The user closed the password question.
        Ok(o) if String::from_utf8_lossy(&o.stderr).contains("(-128)") => done(format!("{NAME} was not installed")),
        Ok(o) => failed(format!("Not installed: {}", String::from_utf8_lossy(&o.stderr).trim())),
        Err(e) => failed(format!("Not installed: {e}")),
    }
}

/// The AppleScript that makes `link`, in one of [`DIRS`], to `cli` as an administrator. `None` when the
/// app's path holds a character that would need escaping.
fn admin_script(cli: &Path, link: &Path) -> Option<String> {
    let cli = cli.to_str()?;
    if cli.contains(['\'', '"', '\\']) || cli.chars().any(char::is_control) {
        return None;
    }
    let (dir, link) = (link.parent()?.to_str()?, link.to_str()?);
    // Looked at again as the administrator: only a link to an app's CLI is replaced.
    Some(format!(
        "do shell script \"mkdir -p {dir} && if [ -e {link} -o -L {link} ] && ! readlink {link} | grep -q '[.]app/Contents/MacOS/{NAME}$'; then echo 'another {link} is in the way' >&2; exit 1; fi && ln -sfn '{cli}' {link}\" with administrator privileges"
    ))
}

impl ModelApp {
    /// Help › Install fieldcraft-cli command. Off the window's thread: the password question waits
    /// for the user. Not for a click the control channel sent, or a script or agent's request.
    pub(crate) fn install_cli(&mut self, ctx: &egui::Context) {
        self.ui.menu = None;
        if self.driven || self.session.origin.is_some_and(Origin::automated) {
            self.set_status(format!("{NAME} is installed only from a click in the window"), false);
            return;
        }
        if self.cli_link.is_some() {
            return;
        }
        let (send, receive) = channel();
        let ctx = ctx.clone();
        let started = std::thread::Builder::new().name("cli-link".into()).spawn(move || {
            let _ = send.send(install());
            ctx.request_repaint();
        });
        match started {
            Ok(_) => self.cli_link = Some(receive),
            Err(e) => self.set_status(format!("Not installed: {e}"), true),
        }
    }

    /// Say what came of it, once it is known.
    pub(crate) fn poll_cli_link(&mut self) {
        let Some(receive) = &self.cli_link else { return };
        let outcome = match receive.try_recv() {
            Ok(outcome) => outcome,
            Err(TryRecvError::Empty) => return,
            Err(TryRecvError::Disconnected) => failed(format!("{NAME} was not installed")),
        };
        self.cli_link = None;
        self.set_status(outcome.text, outcome.error);
    }
}

/// An install under way.
pub(crate) type Pending = Inbox<Outcome>;

#[cfg(test)]
mod tests {
    use super::*;

    const CLI: &str = "/Applications/FieldCraft.app/Contents/MacOS/fieldcraft-cli";

    #[test]
    fn an_apps_cli_is_known_by_its_path() {
        assert!(ours(Path::new(CLI)) && ours(Path::new("/Users/me/Old.app/Contents/MacOS/fieldcraft-cli")));
        for other in
            ["/opt/other/fieldcraft-cli", "/src/fieldcraft/target/release/fieldcraft-cli", "/x/Contents/MacOS/fieldcraft-cli", "fieldcraft-cli"]
        {
            assert!(!ours(Path::new(other)), "{other}");
        }
    }

    #[test]
    fn an_app_that_will_not_stay_is_not_linked() {
        assert!(settled(Path::new(CLI)));
        assert!(settled(Path::new("/Users/me/Applications/FieldCraft.app/Contents/MacOS/fieldcraft-cli")));
        assert!(!settled(Path::new("/Volumes/FieldCraft/FieldCraft.app/Contents/MacOS/fieldcraft-cli")));
        assert!(!settled(Path::new("/private/var/folders/x/T/AppTranslocation/1-2/d/FieldCraft.app/Contents/MacOS/fieldcraft-cli")));
    }

    /// Folders `a` and `b`, searched in that order, in a folder of this test's own.
    #[cfg(unix)]
    fn folders(name: &str) -> (PathBuf, PathBuf, PathBuf) {
        let d = std::env::temp_dir().join(format!("fieldcraft-cli-{name}-{}", std::process::id()));
        let (a, b) = (d.join("a"), d.join("b"));
        std::fs::create_dir_all(&a).unwrap();
        std::fs::create_dir_all(&b).unwrap();
        (d, a, b)
    }

    #[cfg(unix)]
    #[test]
    fn the_first_link_the_terminal_finds_is_the_one_renewed() {
        let (d, a, b) = folders("renew");
        let (in_a, in_b) = (a.join(NAME), b.join(NAME));
        let cli = Path::new(CLI);
        let missing = d.join("missing");
        let dirs = [missing.to_str().unwrap(), a.to_str().unwrap(), b.to_str().unwrap()];
        assert_eq!(link_in(&dirs, cli, false), Linked::Here(in_a.clone()), "none yet: the first folder there is");
        assert_eq!(std::fs::read_link(&in_a).unwrap(), cli);
        // Right in the second folder only: kept, and no second one made.
        std::fs::rename(&in_a, &in_b).unwrap();
        assert_eq!(link_in(&dirs, cli, false), Linked::Here(in_b.clone()));
        assert_eq!(slot(&in_a), Slot::Empty);
        // A link to an app that is gone hides it, and is renewed. Nothing else is left behind.
        std::os::unix::fs::symlink("/x/Old.app/Contents/MacOS/fieldcraft-cli", &in_a).unwrap();
        assert_eq!(link_in(&dirs, cli, false), Linked::Here(in_a.clone()));
        assert_eq!(std::fs::read_link(&in_a).unwrap(), cli);
        assert_eq!(std::fs::read_dir(&a).unwrap().count(), 1);
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn another_app_or_the_users_own_cli_is_left_alone() {
        let (d, a, b) = folders("keep");
        let (in_a, in_b) = (a.join(NAME), b.join(NAME));
        let cli = Path::new(CLI);
        let dirs = [a.to_str().unwrap(), b.to_str().unwrap()];
        // Another copy of the app that is still there: only the menu switches to this one.
        let other = d.join("Other.app/Contents/MacOS").join(NAME);
        std::fs::create_dir_all(other.parent().unwrap()).unwrap();
        std::fs::write(&other, "").unwrap();
        std::os::unix::fs::symlink(&other, &in_a).unwrap();
        assert_eq!(link_in(&dirs, cli, false), Linked::OtherApp(in_a.clone()));
        assert_eq!(std::fs::read_link(&in_a).unwrap(), other);
        // The same through a relative link, which starts from the link's folder.
        std::fs::remove_file(&in_a).unwrap();
        std::os::unix::fs::symlink("../Other.app/Contents/MacOS/fieldcraft-cli", &in_a).unwrap();
        assert_eq!(link_in(&dirs, cli, false), Linked::OtherApp(in_a.clone()));
        assert_eq!(link_in(&dirs, cli, true), Linked::Here(in_a.clone()));
        assert_eq!(std::fs::read_link(&in_a).unwrap(), cli);
        // The user's own file or link, in either folder: no link that hides it or that it hides.
        std::fs::remove_file(&in_a).unwrap();
        std::fs::write(&in_b, "mine").unwrap();
        assert_eq!(link_in(&dirs, cli, true), Linked::Foreign(in_b.clone()));
        assert_eq!((slot(&in_a), std::fs::read_to_string(&in_b).unwrap()), (Slot::Empty, "mine".into()));
        std::os::unix::fs::symlink("/opt/other/fieldcraft-cli", &in_a).unwrap();
        assert_eq!(link_in(&dirs, cli, true), Linked::Foreign(in_a));
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn a_cli_elsewhere_counts() {
        let home = std::env::temp_dir().join(format!("fieldcraft-cli-home-{}", std::process::id()));
        let own = home.join(".local/bin");
        std::fs::create_dir_all(&own).unwrap();
        assert!(!elsewhere(user_dirs(&home).into_iter().filter(|d| d.starts_with(&home)), DIRS));
        std::fs::write(own.join(NAME), "").unwrap();
        assert!(elsewhere(user_dirs(&home).into_iter(), DIRS));
        assert!(!elsewhere([own.clone()].into_iter(), &[own.to_str().unwrap()]), "the link's own folders do not");
        std::fs::remove_dir_all(&home).unwrap();
    }

    #[test]
    fn the_administrator_script_refuses_a_path_it_cannot_quote() {
        let link = Path::new("/opt/homebrew/bin/fieldcraft-cli");
        let script = admin_script(Path::new(CLI), link).unwrap();
        assert!(script.contains("mkdir -p /opt/homebrew/bin ") && script.ends_with("with administrator privileges"));
        assert!(script.contains(&format!("ln -sfn '{CLI}' /opt/homebrew/bin/fieldcraft-cli")));
        for path in ["/Apps/It's.app", "/Apps/a\"b.app", "/Apps/a\\b.app", "/Apps/a\nb.app"] {
            assert_eq!(admin_script(&Path::new(path).join("Contents/MacOS/fieldcraft-cli"), link), None, "{path:?}");
        }
    }

    #[test]
    fn automation_does_not_install() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        app.driven = true;
        app.install_cli(&egui::Context::default());
        assert!(app.cli_link.is_none(), "no install was started");
        assert_eq!(app.status.as_ref().map(|s| s.text.as_str()), Some("fieldcraft-cli is installed only from a click in the window"));
    }

    #[test]
    fn the_status_line_says_what_came_of_it() {
        let mut app = ModelApp::new(fieldcraft_engine::Session::default());
        let (send, receive) = channel();
        app.cli_link = Some(receive);
        app.poll_cli_link();
        assert!(app.cli_link.is_some(), "still waiting for the password");
        send.send(done("fieldcraft-cli is available")).unwrap();
        app.poll_cli_link();
        assert!(app.cli_link.is_none());
        assert_eq!(app.status.as_ref().map(|s| s.text.as_str()), Some("fieldcraft-cli is available"));
    }
}
