//! The 3Dconnexion driver (3DxWare) next to FieldCraft: `view.spacemouse.driver.status` reads
//! whether the driver would also act on the buttons FieldCraft reads over HID.
//!
//! Why: 3DxWare has no profile for `fieldcraft.exe` until the user makes one, so its default
//! profile runs its own Menu and Fit commands on the same presses FieldCraft reads from the
//! device, and both happen. The user fixes that in the driver's own window: with FieldCraft in
//! front, 3Dconnexion Settings › Buttons, set them to Disabled (docs/manual/3d-mouse.md,
//! "3Dconnexion driver"). FieldCraft writes nothing into another vendor's configuration folder
//! (the maintainer's decision on tangency-labs/fieldcraft#1201); it only reads the profile to say
//! in Settings › 3D Mouse whether the buttons are left to it.
//!
//! The profile the driver saves is a small XML file, `fieldcraft.xml`, in its per-user `Cfg` folder
//! (`%APPDATA%\3Dconnexion\3DxWare\Cfg`; `FIELDCRAFT_3DXWARE_CFG_DIR` moves it, for tests; only
//! the desktop app opts in to the installed one). Its format is undocumented: what is read was
//! learned from the profile files the driver itself writes, and the 3Dconnexion SDK, whose licence
//! FieldCraft cannot accept, was not used, read or referenced (docs/adr/0002-spacemouse-hid.md).
//!
//! Safety: nothing is created or written; any file read is capped at [`MAX_PROFILE_BYTES`], and a
//! file that cannot be read is reported as a profile FieldCraft does not understand. Off Windows
//! (and in the browser) there is no such driver: the status is `not_installed`.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use serde_json::{Value, json};

use crate::schema;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const STATUS: CommandSpec = CommandSpec {
    id: "view.spacemouse.driver.status",
    label: "3Dconnexion Driver Status",
    params: r#"{} — whether the 3Dconnexion driver (3DxWare, Windows) is installed and whether its profile for FieldCraft leaves the 3D mouse buttons to FieldCraft. Replies `status`: "not_installed" (no 3DxWare Cfg folder, or not Windows), "no_profile" (the driver runs its default Menu and Fit on the buttons FieldCraft also reads), "profile_leaves_buttons_to_fieldcraft" (fieldcraft.xml disables them) or "profile_other" (a fieldcraft.xml exists that is not ours or does not disable them), with `installed`, `supported` and, when the driver is there, the profile's `path`. Reads only; a query, not journalled"#,
    form: Some(&[]),
    kind: CommandKind::Session,
    effect: crate::Effect::Works,
    requires: &[],
    run: status,
};

/// The most of any file this module reads.
pub const MAX_PROFILE_BYTES: u64 = 1 << 20;

/// The profile's file name in the driver's `Cfg` folder: the executable's name, as the driver names
/// per-application profiles.
const PROFILE_FILE: &str = "fieldcraft.xml";
const EXECUTABLE: &str = "fieldcraft.exe";
const DISABLED: &str = "Driver_Disabled";
/// The buttons FieldCraft reads over HID and the driver would also act on: the Menu and Fit keys
/// and the two buttons of a SpaceMouse Wireless/Compact.
const BUTTONS: [&str; 4] = ["V3DK_MENU", "V3DK_FIT", "HIDButton_1", "HIDButton_2"];

/// Where the profile sits relative to FieldCraft.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DriverStatus {
    NotInstalled,
    NoProfile,
    LeavesButtonsToFieldCraft,
    ProfileOther,
}

impl DriverStatus {
    pub const fn id(self) -> &'static str {
        match self {
            Self::NotInstalled => "not_installed",
            Self::NoProfile => "no_profile",
            Self::LeavesButtonsToFieldCraft => "profile_leaves_buttons_to_fieldcraft",
            Self::ProfileOther => "profile_other",
        }
    }
}

static INSTALLED_FOLDER: AtomicBool = AtomicBool::new(false);

/// Let the commands reach the driver installed on this machine (`%APPDATA%\3Dconnexion\…`):
/// only the desktop app calls this. Everywhere else (tests, scratch sessions, scripts) the driver's
/// folder is the one `FIELDCRAFT_3DXWARE_CFG_DIR` names or none, so tests and scripts never read the
/// user's real driver settings.
pub fn use_installed_driver_folder() {
    INSTALLED_FOLDER.store(true, Ordering::SeqCst);
}

/// The driver's per-user `Cfg` folder: `FIELDCRAFT_3DXWARE_CFG_DIR`, else, once the host has
/// opted in ([`use_installed_driver_folder`]), on Windows `%APPDATA%\3Dconnexion\3DxWare\Cfg`.
/// `None` where there is no such driver; the folder need not exist ([`status_in`] checks that).
pub fn cfg_dir() -> Option<PathBuf> {
    if cfg!(target_arch = "wasm32") {
        return None;
    }
    if let Some(d) = std::env::var_os("FIELDCRAFT_3DXWARE_CFG_DIR").filter(|d| !d.is_empty()) {
        return Some(PathBuf::from(d));
    }
    if cfg!(windows) && INSTALLED_FOLDER.load(Ordering::SeqCst) {
        let appdata = std::env::var_os("APPDATA").filter(|d| !d.is_empty())?;
        return Some(PathBuf::from(appdata).join("3Dconnexion").join("3DxWare").join("Cfg"));
    }
    None
}

/// The text between the first `open` and the next `close` after it.
fn between<'a>(s: &'a str, open: &str, close: &str) -> Option<&'a str> {
    let from = s.find(open)? + open.len();
    let rest = s.get(from..)?;
    rest.get(..rest.find(close)?)
}

/// `text` with its XML comments (`<!-- … -->`) left out, so an element inside one is not read as
/// active; an unterminated comment runs to the end.
fn without_comments(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(start) = rest.find("<!--") {
        out.push_str(rest.get(..start).unwrap_or(""));
        let after = rest.get(start + 4..).unwrap_or("");
        match after.find("-->") {
            Some(end) => rest = after.get(end + 3..).unwrap_or(""),
            None => return out,
        }
    }
    out.push_str(rest);
    out
}

/// Whether `text` is a profile for `fieldcraft.exe` that sets every one of [`BUTTONS`] to Disabled
/// in each default button bank (`<ButtonBank Default="true">`, the one the driver uses unless the
/// user switches banks), or, in a profile without banks, anywhere. A scan for the elements, not
/// an XML parse: a file cut short (no closing `</AppCfg>`) or anything else it does not recognise
/// is "other".
fn leaves_buttons(text: &str) -> bool {
    let text = &without_comments(text);
    // A whole document: one root, closed at the end (a file the driver was still writing is not).
    let body = text.trim();
    let complete = body.find("<AppCfg").is_some_and(|open| body.rfind("<AppCfg") == Some(open)) && body.ends_with("</AppCfg>");
    if !complete {
        return false;
    }
    let exe = between(text, "<ExecutableName>", "</ExecutableName>").map(str::trim);
    if !exe.is_some_and(|e| e.eq_ignore_ascii_case(EXECUTABLE)) {
        return false;
    }
    if !text.contains("<ButtonBank") {
        return disables_buttons(text);
    }
    let mut defaults = 0;
    for bank in text.split("<ButtonBank").skip(1) {
        let (tag, rest) = bank.split_once('>').unwrap_or(("", ""));
        if !tag.contains(r#"Default="true""#) {
            continue;
        }
        defaults += 1;
        let Some((inside, _)) = rest.split_once("</ButtonBank>") else { return false };
        if !disables_buttons(inside) {
            return false;
        }
    }
    defaults > 0
}

/// Whether the `<Button>` entries in `text` set every one of [`BUTTONS`] to Disabled.
fn disables_buttons(text: &str) -> bool {
    let mut disabled: Vec<&str> = Vec::new();
    for block in text.split("<Button>").skip(1) {
        let block = block.split("</Button>").next().unwrap_or("");
        let input = between(block, "<Input>", "</Input>").and_then(|i| between(i, "<ActionID>", "</ActionID>"));
        let output = between(block, "<Output>", "</Output>").and_then(|o| between(o, "<ActionID>", "</ActionID>"));
        if let (Some(i), Some(o)) = (input, output)
            && o.trim() == DISABLED
        {
            disabled.push(i.trim());
        }
    }
    BUTTONS.iter().all(|b| disabled.contains(b))
}

/// The file's bytes if it is at most [`MAX_PROFILE_BYTES`]: `Ok(None)` for a file that is not there,
/// an error for one that is larger or cannot be read.
fn read_capped(path: &Path) -> Result<Option<Vec<u8>>> {
    let file = match std::fs::File::open(path) {
        Ok(f) => f,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(io_error("cannot read", path, &e)),
    };
    let mut bytes = Vec::new();
    file.take(MAX_PROFILE_BYTES + 1).read_to_end(&mut bytes).map_err(|e| io_error("cannot read", path, &e))?;
    if bytes.len() as u64 > MAX_PROFILE_BYTES {
        return Err(EngineError::Params(format!("{} is larger than {} bytes: left alone", path.display(), MAX_PROFILE_BYTES)));
    }
    Ok(Some(bytes))
}

fn io_error(what: &str, path: &Path, e: &std::io::Error) -> EngineError {
    EngineError::Params(format!("{what} {}: {e}", path.display()))
}

fn is_dir(path: &Path) -> bool {
    std::fs::metadata(path).is_ok_and(|m| m.is_dir())
}

/// The status of the profile in the `Cfg` folder `dir`.
pub fn status_in(dir: &Path) -> DriverStatus {
    if !is_dir(dir) {
        return DriverStatus::NotInstalled;
    }
    match read_capped(&dir.join(PROFILE_FILE)) {
        Ok(None) => DriverStatus::NoProfile,
        Ok(Some(bytes)) if leaves_buttons(&String::from_utf8_lossy(&bytes)) => DriverStatus::LeavesButtonsToFieldCraft,
        // Not ours, not disabling, too large or unreadable: there is a profile we do not understand.
        Ok(Some(_)) | Err(_) => DriverStatus::ProfileOther,
    }
}

/// The status of the driver on this machine.
pub fn status_now() -> DriverStatus {
    cfg_dir().map_or(DriverStatus::NotInstalled, |d| status_in(&d))
}

fn no_params(p: &Value) -> Result<()> {
    match schema::problems(&[], p).into_iter().next() {
        Some(problem) => Err(EngineError::Param(problem)),
        None => Ok(()),
    }
}

fn status(_: &mut Session, p: &Value) -> Result<Value> {
    no_params(p)?;
    let dir = cfg_dir();
    let status = status_now();
    Ok(json!({
        "status": status.id(),
        "installed": status != DriverStatus::NotInstalled,
        "supported": dir.is_some(),
        "path": dir.filter(|_| status != DriverStatus::NotInstalled).map(|d| d.join(PROFILE_FILE).display().to_string()),
    }))
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use serde_json::json;

    use super::*;

    fn temp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fieldcraft-3dxware-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn names(d: &Path) -> Vec<String> {
        let mut n: Vec<String> = std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
        n.sort();
        n
    }

    /// A profile as the driver's own files read, with the four buttons set to Disabled.
    const HAND_WRITTEN: &str = r#"<?xml version="1.0" encoding="utf-8" standalone="no"?>
<AppCfg xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" Default="false" CfgFormatVersion="1.3" ThisFileVersion="1.0">
  <AppInfo><Signature><Name>FieldCraft</Name><ExecutableName>FieldCraft.exe</ExecutableName></Signature><Options /></AppInfo>
  <Devices><Device><ID>ID_Standard_3D_Mouse</ID><ButtonBank Default="true"><ID>Default</ID>
    <Button><Input><ActionID>V3DK_MENU</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button>
    <Button><Input><ActionID>V3DK_FIT</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button>
    <Button><Input><ActionID>HIDButton_1</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button>
    <Button><Input><ActionID>HIDButton_2</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button>
  </ButtonBank></Device></Devices>
</AppCfg>"#;

    #[test]
    fn a_profile_that_disables_the_four_buttons_leaves_them_to_fieldcraft() {
        assert!(leaves_buttons(HAND_WRITTEN));
        // One button short, another application, an output that is not Disabled, nonsense.
        assert!(!leaves_buttons(&HAND_WRITTEN.replace("HIDButton_2", "HIDButton_3")));
        assert!(!leaves_buttons(&HAND_WRITTEN.replace("FieldCraft.exe", "solidcraft.exe")));
        assert!(!leaves_buttons(&HAND_WRITTEN.replacen("Driver_Disabled", "V3DK_FIT", 1)));
        for junk in ["", "<", "<Button>", "<ExecutableName>fieldcraft.exe", "<Button><Input><ActionID>", "\u{0}\u{ffff}", "</Button><Button>"] {
            assert!(!leaves_buttons(junk), "{junk:?}");
        }
    }

    #[test]
    fn a_profile_cut_short_is_other() {
        let cut = HAND_WRITTEN.trim_end().strip_suffix("</AppCfg>").unwrap();
        assert!(!leaves_buttons(cut));
        assert!(!leaves_buttons(&format!("{cut}</AppCfg><AppCfg>")));
        assert!(leaves_buttons(&format!("{HAND_WRITTEN}\n<!-- saved -->\n")));
    }

    /// Only the default bank counts: buttons disabled in another bank still reach the driver
    /// while the default bank is in use.
    #[test]
    fn buttons_disabled_only_in_another_bank_do_not_count() {
        let other = HAND_WRITTEN.replacen(r#"<ButtonBank Default="true">"#, r#"<ButtonBank Default="false">"#, 1);
        assert!(!leaves_buttons(&other));
        let menu_on = r#"<ButtonBank Default="true"><ID>Default</ID>
    <Button><Input><ActionID>V3DK_MENU</ActionID></Input><Output><ActionID>V3DK_MENU</ActionID></Output></Button>
  </ButtonBank><ButtonBank Default="false"><ID>Second</ID>"#;
        let split = HAND_WRITTEN.replacen(r#"<ButtonBank Default="true"><ID>Default</ID>"#, menu_on, 1);
        assert!(!leaves_buttons(&split), "the default bank still sends Menu to the driver");
        // An unclosed default bank is not read as complete.
        assert!(!leaves_buttons(&HAND_WRITTEN.replacen("</ButtonBank>", "", 1)));
    }

    #[test]
    fn buttons_inside_an_xml_comment_do_not_count() {
        let menu = "<Button><Input><ActionID>V3DK_MENU</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button>";
        let commented = HAND_WRITTEN.replacen(menu, &format!("<!-- {menu} -->"), 1);
        assert!(!leaves_buttons(&commented));
        // An unterminated comment hides the rest of the file.
        assert!(!leaves_buttons(&HAND_WRITTEN.replacen("<Devices>", "<!-- <Devices>", 1)));
    }

    #[test]
    fn no_folder_is_not_installed_and_nothing_is_created() {
        let d = temp("missing");
        let gone = d.join("Cfg");
        assert_eq!(status_in(&gone), DriverStatus::NotInstalled);
        assert!(!gone.exists(), "a missing driver folder is never created");
        // A file where the folder should be.
        std::fs::write(&gone, "x").unwrap();
        assert_eq!(status_in(&gone), DriverStatus::NotInstalled);
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn the_status_reads_the_profile_and_writes_nothing() {
        let d = temp("status");
        assert_eq!(status_in(&d), DriverStatus::NoProfile);
        assert!(names(&d).is_empty(), "no profile is created");
        std::fs::write(d.join("fieldcraft.xml"), "<AppCfg>mine</AppCfg>").unwrap();
        assert_eq!(status_in(&d), DriverStatus::ProfileOther);
        std::fs::write(d.join("fieldcraft.xml"), HAND_WRITTEN).unwrap();
        assert_eq!(status_in(&d), DriverStatus::LeavesButtonsToFieldCraft);
        assert_eq!(std::fs::read_to_string(d.join("fieldcraft.xml")).unwrap(), HAND_WRITTEN, "left as it was");
        assert_eq!(names(&d), ["fieldcraft.xml"]);
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn a_huge_or_unreadable_profile_is_other_and_never_read_whole() {
        let d = temp("huge");
        let big = vec![b'x'; usize::try_from(MAX_PROFILE_BYTES).unwrap() + 1];
        std::fs::write(d.join("fieldcraft.xml"), &big).unwrap();
        assert_eq!(status_in(&d), DriverStatus::ProfileOther);
        assert_eq!(std::fs::read(d.join("fieldcraft.xml")).unwrap(), big, "left alone");
        // A folder named like the profile cannot be read as one.
        std::fs::remove_file(d.join("fieldcraft.xml")).unwrap();
        std::fs::create_dir(d.join("fieldcraft.xml")).unwrap();
        assert_eq!(status_in(&d), DriverStatus::ProfileOther);
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn hostile_parameters_are_refused_before_anything_is_read() {
        let hostile = [
            json!({"dir": "C:/x"}),
            json!({"path": "x"}),
            json!({"force": true}),
            json!({"": 1}),
            json!({"__proto__": {}}),
            json!({"status": 1e308}),
            json!([1, 2]),
            json!([]),
            json!("disable"),
            json!(null),
            json!(7),
            json!(true),
        ];
        let mut s = Session::default();
        for p in &hostile {
            let e = s.execute("view.spacemouse.driver.status", p).expect_err(&format!("{p}"));
            assert!(!e.to_string().is_empty());
        }
        // Nothing is journalled or changes the model.
        assert!(s.journal.is_empty());
    }
}
