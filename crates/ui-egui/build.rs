//! Embeds FieldCraft's icons (`assets/icons/*.svg`) as masters of the UI kit's icon set,
//! `MASTERS`, sorted by id, each in FieldCraft's icon accent (`MASTER_ACCENTS`, `src/icons.rs`). The masters are already in SolidCraft's colour roles
//! and on the kit's 64-unit square (`cargo xtask icons --from`).

use std::fmt::Write;
use std::path::PathBuf;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // The target this crate is built for, so its tests can ask `cargo metadata` for that
    // platform's packages only (theme.rs `kit_message_ids`).
    println!("cargo:rustc-env=FIELDCRAFT_BUILD_TARGET={}", std::env::var("TARGET")?);
    let manifest = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR")?);
    let dir = manifest.join("../../assets/icons");
    println!("cargo:rerun-if-changed={}", dir.display());
    let mut ids: Vec<String> =
        std::fs::read_dir(&dir)?.flatten().filter_map(|e| e.file_name().to_str().and_then(|n| n.strip_suffix(".svg")).map(str::to_string)).collect();
    ids.sort();
    let mut out = String::from(
        "/// FieldCraft's icons as the kit's masters: (id, family, SVG), sorted by id.\npub static MASTERS: &[(&str, &str, &str)] = &[\n",
    );
    for id in &ids {
        let path = dir.join(format!("{id}.svg"));
        println!("cargo:rerun-if-changed={}", path.display());
        let master = std::fs::read_to_string(&path)?;
        let _ = writeln!(out, "    ({id:?}, \"\", {master:?}),");
    }
    out.push_str("];\n");
    // Every master takes FieldCraft's icon accent (`src/icons.rs` `ACCENT`), so the set reads as one.
    out.push_str("/// Every master in FieldCraft's icon accent ([`ACCENT`]).\npub static MASTER_ACCENTS: &[(&str, &str)] = &[\n");
    for id in &ids {
        let _ = writeln!(out, "    ({id:?}, ACCENT),");
    }
    out.push_str("];\n");
    std::fs::write(PathBuf::from(std::env::var("OUT_DIR")?).join("icons.rs"), out)?;
    Ok(())
}
