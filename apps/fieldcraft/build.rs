//! Windows builds embed the application icon (assets/app-icon/icon.ico) and the version in
//! `fieldcraft.exe`, so Explorer, the taskbar and shortcuts show them. Other targets need nothing here.
#![forbid(unsafe_code)]

use std::path::PathBuf;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let icon = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR")?).join("../../assets/app-icon/icon.ico");
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed={}", icon.display());
    println!("cargo:rerun-if-env-changed=FIELDCRAFT_VERSION");
    if std::env::var("CARGO_CFG_TARGET_OS")? != "windows" {
        return Ok(());
    }
    let out = PathBuf::from(std::env::var("OUT_DIR")?);
    let rc = out.join("fieldcraft.rc");
    // The version the build is packaged as (a nightly's suffix included), else the crate's.
    let version = std::env::var("FIELDCRAFT_VERSION").or_else(|_| std::env::var("CARGO_PKG_VERSION"))?;
    std::fs::write(&rc, resource_script(&icon.display().to_string().replace('\\', "/"), &version)?)?;
    // Missing resource tools are a build error, rather than silently shipping a generic icon.
    embed_resource::compile_for(&rc, ["fieldcraft"], embed_resource::NONE).manifest_required()?;
    Ok(())
}

/// The resource script: the icon, and the version and names Windows shows for the program
/// (Properties > Details, Task Manager, "Open with"). Installers read the version from it too.
fn resource_script(icon: &str, version: &str) -> Result<String, Box<dyn std::error::Error>> {
    // The numeric fields have no pre-release part; the text keeps it.
    let core = version.split(['-', '+']).next().unwrap_or(version);
    let numbers = core.split('.').map(str::parse::<u16>).collect::<Result<Vec<_>, _>>()?;
    let [major, minor, patch] = numbers[..] else { return Err(format!("unexpected version {version}").into()) };
    Ok(format!(
        r#"1 ICON "{icon}"
1 VERSIONINFO
FILEVERSION {major},{minor},{patch},0
PRODUCTVERSION {major},{minor},{patch},0
FILEOS 0x40004L
FILETYPE 0x1L
BEGIN
  BLOCK "StringFileInfo"
  BEGIN
    BLOCK "040904B0"
    BEGIN
      VALUE "CompanyName", "FieldCraft contributors"
      VALUE "FileDescription", "FieldCraft"
      VALUE "FileVersion", "{version}"
      VALUE "OriginalFilename", "fieldcraft.exe"
      VALUE "ProductName", "FieldCraft"
      VALUE "ProductVersion", "{version}"
    END
  END
  BLOCK "VarFileInfo"
  BEGIN
    VALUE "Translation", 0x409, 1200
  END
END
"#
    ))
}
