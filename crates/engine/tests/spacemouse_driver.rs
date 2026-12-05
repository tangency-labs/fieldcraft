//! `view.spacemouse.driver.status` on a 3DxWare folder of its own: `FIELDCRAFT_3DXWARE_CFG_DIR`
//! points a child run at a temporary folder, so the real `%APPDATA%\3Dconnexion` is never read.
//! The command only reads: FieldCraft writes nothing into the driver's folder.
use fieldcraft_engine::Session;
use serde_json::json;

/// A profile with the four buttons FieldCraft reads set to Disabled, as the driver saves it when the
/// user does that in 3Dconnexion Settings › Buttons.
const LEAVES: &str = "<AppCfg><AppInfo><Signature><ExecutableName>fieldcraft.exe</ExecutableName></Signature></AppInfo>\
<Button><Input><ActionID>V3DK_MENU</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button>\
<Button><Input><ActionID>V3DK_FIT</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button>\
<Button><Input><ActionID>HIDButton_1</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button>\
<Button><Input><ActionID>HIDButton_2</ActionID></Input><Output><ActionID>Driver_Disabled</ActionID></Output></Button></AppCfg>";

fn names(dir: &std::path::Path) -> Vec<String> {
    let mut n: Vec<String> = std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    n.sort();
    n
}

#[test]
fn child_status() {
    let Some(dir) = std::env::var_os("FIELDCRAFT_DRIVER_TEST_CHILD") else { return };
    let dir = std::path::PathBuf::from(dir);
    let mut s = Session::default();
    let status = |s: &mut Session| s.execute("view.spacemouse.driver.status", &json!({})).unwrap();

    let r = status(&mut s);
    assert_eq!(r["status"], "no_profile", "{r}");
    assert_eq!(r["installed"], true);
    assert_eq!(r["supported"], true);
    let path = r["path"].as_str().unwrap().to_owned();
    assert!(std::path::Path::new(&path).starts_with(&dir) && path.ends_with("fieldcraft.xml"), "{path}");
    assert!(names(&dir).is_empty(), "the status creates nothing");

    std::fs::write(&path, "<AppCfg>theirs</AppCfg>").unwrap();
    assert_eq!(status(&mut s)["status"], "profile_other");
    std::fs::write(&path, LEAVES).unwrap();
    assert_eq!(status(&mut s)["status"], "profile_leaves_buttons_to_fieldcraft");
    assert_eq!(std::fs::read_to_string(&path).unwrap(), LEAVES, "read, never written");
    assert_eq!(names(&dir), ["fieldcraft.xml"]);
    // There is no command that writes the driver's profile.
    assert!(
        matches!(s.execute("view.spacemouse.driver.disable_buttons", &json!({})), Err(fieldcraft_engine::EngineError::UnknownCommand(_))),
        "not registered"
    );
}

#[test]
fn child_missing_folder() {
    let Some(dir) = std::env::var_os("FIELDCRAFT_DRIVER_TEST_MISSING") else { return };
    let mut s = Session::default();
    let r = s.execute("view.spacemouse.driver.status", &json!({})).unwrap();
    assert_eq!(r["status"], "not_installed", "{r}");
    assert_eq!(r["installed"], false);
    assert_eq!(r["path"], serde_json::Value::Null);
    assert!(!std::path::Path::new(&dir).exists(), "nothing was created");
}

fn run_child(test: &str, variable: &str, dir: &std::path::Path) {
    let output = std::process::Command::new(std::env::current_exe().unwrap())
        .args(["--exact", test, "--nocapture"])
        .env(variable, dir)
        .env("FIELDCRAFT_3DXWARE_CFG_DIR", dir)
        .output()
        .unwrap();
    assert!(output.status.success(), "{}\n{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
}

#[test]
fn the_status_reads_a_folder_the_environment_names() {
    let root = std::env::temp_dir().join(format!("fieldcraft-driver-commands-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let cfg = root.join("Cfg");
    std::fs::create_dir_all(&cfg).unwrap();
    run_child("child_status", "FIELDCRAFT_DRIVER_TEST_CHILD", &cfg);
    run_child("child_missing_folder", "FIELDCRAFT_DRIVER_TEST_MISSING", &root.join("nothing-here"));
    let _ = std::fs::remove_dir_all(root);
}

/// The profile of the driver installed on the machine is read only when the desktop app opts in: a
/// test or a script never looks at the real `%APPDATA%\3Dconnexion` folder. Here `APPDATA` points at
/// a temporary folder that has a driver `Cfg` folder with a profile in it.
#[test]
fn child_without_opt_in() {
    let Some(root) = std::env::var_os("FIELDCRAFT_DRIVER_TEST_APPDATA") else { return };
    let cfg = std::path::Path::new(&root).join("3Dconnexion").join("3DxWare").join("Cfg");
    assert!(cfg.is_dir());
    let mut s = Session::default();
    let r = s.execute("view.spacemouse.driver.status", &json!({})).unwrap();
    assert_eq!(r["status"], "not_installed", "{r}");
    assert_eq!(r["supported"], false);
}

/// With the opt-in (what the desktop app does) the installed folder is the one `APPDATA` names.
#[cfg(windows)]
#[test]
fn child_with_opt_in() {
    let Some(_) = std::env::var_os("FIELDCRAFT_DRIVER_TEST_OPT_IN") else { return };
    fieldcraft_engine::use_installed_driver_folder();
    let mut s = Session::default();
    assert_eq!(s.execute("view.spacemouse.driver.status", &json!({})).unwrap()["status"], "profile_leaves_buttons_to_fieldcraft");
}

#[test]
fn the_installed_folder_is_never_reached_without_the_apps_opt_in() {
    let root = std::env::temp_dir().join(format!("fieldcraft-driver-appdata-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let cfg = root.join("3Dconnexion").join("3DxWare").join("Cfg");
    std::fs::create_dir_all(&cfg).unwrap();
    std::fs::write(cfg.join("fieldcraft.xml"), LEAVES).unwrap();
    let run = |test: &str, variable: &str| {
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", test, "--nocapture"])
            .env(variable, &root)
            .env("APPDATA", &root)
            .env_remove("FIELDCRAFT_3DXWARE_CFG_DIR")
            .output()
            .unwrap();
        assert!(output.status.success(), "{}\n{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
    };
    run("child_without_opt_in", "FIELDCRAFT_DRIVER_TEST_APPDATA");
    #[cfg(windows)]
    run("child_with_opt_in", "FIELDCRAFT_DRIVER_TEST_OPT_IN");
    assert_eq!(std::fs::read_to_string(cfg.join("fieldcraft.xml")).unwrap(), LEAVES, "never written");
    let _ = std::fs::remove_dir_all(root);
}
