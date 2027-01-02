//! Icons: SolidCraft's icon set (`solidcraft_look::icons`), extended with FieldCraft's own masters,
//! drawn by the UI kit's renderer (`solidcraft_ui_kit::icons`).
//!
//! SolidCraft's artwork draws what both apps have (open, save, undo, the view and navigation
//! controls, help, the kit's own close and chevrons, the CAD operations FieldCraft shares:
//! materials, sections, datums, mirror, bodies, components, and what the two apps both do with
//! files, contacts, fasteners, joints, probes and playback): FieldCraft's ids for them are aliases of SolidCraft's
//! masters ([`ALIASES`]). FieldCraft's own artwork (`assets/icons`, original: the VectorCraft icon
//! library's artboards converted by `cargo xtask icons --from`) draws the CAE concepts SolidCraft has
//! no icon for: meshing, elements, loads and boundary conditions, steps, solving and results, in
//! the set's colour roles and on its 64-unit square. `build.rs` embeds them ([`MASTERS`]); a
//! master of ours wins a name both sets have.
//!
//! Icons are drawn in their artwork's own colours; a theme file may give its own palette
//! ([`crate::theme`]). Icons named `ui.*` belong to the window itself (navigation bar, title bar),
//! the others to catalogue entries.

use egui::Rect;
use solidcraft_ui_kit::icons::{self as kit_icons, IconExtension, IconSet};

include!(concat!(env!("OUT_DIR"), "/icons.rs"));

/// The icon accent every FieldCraft icon draws in, its own masters and SolidCraft's aliased
/// artwork alike: the palette's purple ramp (SolidCraft's `form` accent), so the set reads as one
/// (the owner, 2026-12-11). An icon's coloured parts are its `active-*` roles; the accent recolours
/// them in the light and dark theme alike.
pub const ACCENT: &str = "form";

/// FieldCraft's ids drawn with SolidCraft's artwork: (FieldCraft id, SolidCraft master, accent).
pub const ALIASES: &[(&str, &str, &str)] = &[
    ("model.material.strength", "shield", ""),
    ("model.material.fatigue", "equation_curve", ""),
    ("results.fatigue", "break", ""),
    ("model.material.library.add", "library", ""),
    ("solve.history", "timeline_1d", ""),
    ("mesh.seed.face", "surface", ""),
    ("mesh.size.growth", "measure", ""),
    ("mesh.check.duplicates", "interference", ""),
    ("model.boundary_condition.symmetry", "c_symmetry", ""),
    ("model.boundary_condition.remote", "reach", ""),
    ("results.slice", "section", ""),
    ("results.surface", "iso_analysis", ""),
    ("results.export.csv", "list", ""),
    ("view.image.save", "capture", ""),
    ("results.export.animation", "ws_animate", ""),
    ("view.section", "fit_section", ""),
    ("geometry.datum", "plane", ""),
    ("geometry.datum.axis", "axis", ""),
    ("geometry.datum.point", "point", ""),
    ("geometry.partition", "split_body", ""),
    ("geometry.stitch", "stitch", ""),
    ("mesh.mirror", "mirror", ""),
    ("mesh.member.create", "frame_member", ""),
    ("mesh.member.array", "frame_member", ""),
    ("mesh.member.subdivide", "frame_member", ""),
    ("mesh.member.extrude", "frame_member", ""),
    ("mesh.line.generate", "spline", ""),
    ("mesh.node.move", "move", ""),
    ("ui.search", "zoom", ""),
    ("view.show_all", "eye", ""),
    ("file.recover", "restore", ""),
    ("geometry.open", "import", ""),
    ("geometry.import.mesh", "mesh_body", ""),
    ("geometry.export.step", "export", ""),
    ("geometry.bodies", "body", ""),
    ("geometry.face.split", "split_face", ""),
    ("assembly.instance", "component", ""),
    ("assembly.instance.set", "select_components", ""),
    ("assembly.instance.move", "move", ""),
    ("assembly.instance.pattern", "pattern", ""),
    ("interaction.contact.general", "contact_all", ""),
    ("interaction.contact.pair", "contact_new", ""),
    ("interaction.bolt", "fastener", ""),
    ("interaction.bond", "rigid_group", ""),
    ("interaction.bond.find", "contact_sets", ""),
    ("model.connector.create", "joint", ""),
    ("ui.home", "home", ACCENT),
    ("ui.eye", "eye", ACCENT),
    ("ui.fit", "fit", ACCENT),
    ("ui.zoom", "zoom", ACCENT),
    ("ui.pan", "pan", ACCENT),
    ("ui.orbit", "orbit", ACCENT),
    ("ui.select", "select", ACCENT),
    ("ui.perspective", "perspective", ACCENT),
    ("ui.style", "style", ACCENT),
    ("ui.moon", "moon", ACCENT),
    ("ui.help", "help", ACCENT),
    ("file.open", "open", ACCENT),
    ("file.save", "save", ACCENT),
    ("edit.undo", "undo", ACCENT),
    ("edit.redo", "redo", ACCENT),
    ("diagnostics.bug_report", "bug_report", ACCENT),
    ("model.material.create", "material", ACCENT),
    ("results.cut", "section", ACCENT),
    // Stand-ins for working commands whose own icon is not drawn yet.
    ("model.cyclic_symmetry.create", "pattern_circ", ""),
    ("model.material.library.add", "library", ACCENT),
    ("solve.history", "timeline_1d", ACCENT),
    ("mesh.seed.face", "surface", ACCENT),
    ("mesh.size.growth", "measure", ACCENT),
    ("mesh.check.duplicates", "interference", ACCENT),
    ("model.boundary_condition.symmetry", "c_symmetry", ACCENT),
    ("model.boundary_condition.remote", "reach", ACCENT),
    ("results.slice", "section", ACCENT),
    ("results.surface", "iso_analysis", ACCENT),
    ("results.export.csv", "list", ACCENT),
    ("view.image.save", "capture", ACCENT),
    ("results.export.animation", "ws_animate", ACCENT),
    ("view.section", "fit_section", ACCENT),
    ("geometry.datum", "plane", ACCENT),
    ("geometry.datum.axis", "axis", ACCENT),
    ("geometry.datum.point", "point", ACCENT),
    ("geometry.partition", "split_body", ACCENT),
    ("geometry.stitch", "stitch", ACCENT),
    ("mesh.mirror", "mirror", ACCENT),
    ("mesh.node.move", "move", ACCENT),
    ("ui.search", "zoom", ACCENT),
    ("view.show_all", "eye", ACCENT),
    ("file.recover", "restore", ACCENT),
    ("geometry.open", "import", ACCENT),
    ("geometry.import.mesh", "mesh_body", ACCENT),
    ("geometry.export.step", "export", ACCENT),
    ("geometry.bodies", "body", ACCENT),
    ("geometry.face.split", "split_face", ACCENT),
    ("assembly.instance", "component", ACCENT),
    ("assembly.instance.set", "select_components", ACCENT),
    ("assembly.instance.move", "move", ACCENT),
    ("assembly.instance.pattern", "pattern", ACCENT),
    ("interaction.contact.general", "contact_all", ACCENT),
    ("interaction.contact.pair", "contact_new", ACCENT),
    ("interaction.bolt", "fastener", ACCENT),
    ("interaction.bond", "rigid_group", ACCENT),
    ("interaction.bond.find", "contact_sets", ACCENT),
    ("model.connector.create", "joint", ACCENT),
    ("deck.read", "document_browser", ACCENT),
    ("deck.write.abaqus", "send", ACCENT),
    ("deck.write.nastran", "drawing_print", ACCENT),
    ("deck.write.lsdyna", "dxf", ACCENT),
    ("deck.openfoam", "web", ACCENT),
    ("mesh.export.stl", "print_face", ACCENT),
    ("mesh.export.vol", "folder", ACCENT),
    ("results.read", "import", ACCENT),
    ("results.openfoam", "import_tray", ACCENT),
    ("results.import.vtu", "insert_mesh", ACCENT),
    ("results.export.vtu", "export_tray", ACCENT),
    ("results.animate", "play", ACCENT),
    ("results.fluid.energy", "compare", ACCENT),
    ("results.fluid.exchanger", "swap", ACCENT),
    ("results.fluid.forces", "airfoil", ACCENT),
    ("solve.probe", "inspect", ACCENT),
    ("results.difference", "cut", ACCENT),
    ("model.section.compute", "compute", ACCENT),
    ("results.beam.show", "curvature_comb", ACCENT),
    ("results.beam.diagram", "configuration_table", ACCENT),
    ("results.beam.section", "drawing_section_view", ACCENT),
    ("results.beam.stress", "draft_analysis", ACCENT),
    ("model.section.outline.create", "sketch", ACCENT),
    // Time stepping, until an implicit dynamic icon of FieldCraft's own is drawn in the icon library.
    ("model.step.implicit_dynamic", "timeline_play", ACCENT),
    ("solve.implicit_dynamic", "timeline_play", ACCENT),
    ("solve.psd", "measure", ACCENT),
    // A closed box, until icons of FieldCraft's own for the electromagnetic steps are drawn
    // in the icon library.
    ("solve.cavity", "box", ACCENT),
    ("solve.driven", "box", ACCENT),
    ("solve.magnetostatic", "box", ACCENT),
    ("model.step.cavity", "environment_map", ACCENT),
    ("model.step.magnetostatic", "coil", ACCENT),
    ("model.material.electromagnetic", "box", ACCENT),
    // A curve, until a harmonic step icon of FieldCraft's own is drawn in the icon library.
    ("model.step.harmonic", "graph", ACCENT),
];

/// SolidCraft's icons with FieldCraft's masters and aliases over them.
pub static SET: IconSet =
    IconSet::extended(solidcraft_look::icons::DATA, IconExtension { masters: MASTERS, aliases: ALIASES, icon_accents: MASTER_ACCENTS });

/// Make [`SET`] the icons the kit draws (once per process; again does nothing).
pub fn install() {
    kit_icons::install(&SET);
}

/// How an icon is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Look {
    /// In the theme's colours.
    Normal,
    /// Greyed: coming soon or unavailable.
    Greyed,
    /// On the title bar, which is dark in both themes.
    AppBar,
}

impl Look {
    pub fn of(enabled: bool) -> Look {
        if enabled { Look::Normal } else { Look::Greyed }
    }
}

/// How faint a greyed icon is.
const GREYED: f32 = 0.35;

/// Paint icon `id` into `rect` (a square).
pub fn paint(ui: &egui::Ui, id: &str, rect: Rect, look: Look) {
    paint_faded(ui, id, rect, look, 1.0);
}

/// [`paint`] at `opacity` (0 to 1).
pub fn paint_faded(ui: &egui::Ui, id: &str, rect: Rect, look: Look, opacity: f32) {
    let p = ui.painter();
    match look {
        Look::Normal => kit_icons::paint_icon(p, rect, id, opacity),
        Look::Greyed => kit_icons::paint_icon(p, rect, id, opacity * GREYED),
        Look::AppBar => kit_icons::paint_app_bar(p, rect, id, opacity),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_engine::catalogue::CATALOGUE;

    /// Every ready catalogue entry and window icon has artwork (ours or SolidCraft's), none falls
    /// back to the placeholder (a coming-soon entry may: the ribbon draws `ui.blank` for it), and every master of ours belongs to an entry, a command an entry lists or
    /// the window.
    #[test]
    fn every_entry_draws_and_every_master_has_an_entry() {
        let window = [
            "ui.home",
            "ui.eye",
            "ui.fit",
            "ui.zoom",
            "ui.pan",
            "ui.orbit",
            "ui.select",
            "ui.perspective",
            "ui.style",
            "ui.views",
            "ui.search",
            "ui.sun",
            "ui.moon",
            "ui.help",
        ];
        for id in CATALOGUE.iter().filter(|c| c.milestone().is_none()).map(|c| c.id).chain(window) {
            let r = SET.resolve(id);
            assert!(!r.placeholder, "{id} has no icon");
        }
        for (id, _, _) in MASTERS {
            let listed = CATALOGUE.iter().any(|c| c.id == *id || c.more.contains(id) || c.covers.contains(id));
            assert!(id.starts_with("ui.") || listed, "assets/icons/{id}.svg belongs to no catalogue entry or command an entry lists");
            assert!(!ALIASES.iter().any(|(a, ..)| a == id), "{id} is both an alias and a master");
        }
    }

    /// No two ready entries draw the same icon.
    #[test]
    fn no_two_entries_share_an_icon() {
        let mut seen: Vec<(&str, &str)> = Vec::new();
        for c in CATALOGUE.iter().filter(|c| c.milestone().is_none()) {
            let master = SET.resolve(c.id).master;
            if let Some((other, _)) = seen.iter().find(|(_, m)| *m == master) {
                panic!("{} draws the icon of {other} ({master})", c.id);
            }
            seen.push((c.id, master));
        }
    }

    /// The kit reads every master of ours in SolidCraft's colour roles.
    #[test]
    fn the_kit_reads_every_master_of_ours() {
        for (id, family, svg) in MASTERS {
            assert_eq!(*family, "", "{id}");
            if let Err(e) = SET.parse(svg) {
                panic!("{id}: the kit cannot read it: {e}");
            }
        }
    }

    /// Every colour in our masters is one of SolidCraft's role colours (palette.toml's sources, or
    /// `currentColor` for line art on the background): a colour outside them would draw the same
    /// in every theme.
    #[test]
    fn our_masters_paint_only_in_solidcrafts_roles() {
        const ROLES: [&str; 17] = [
            "none",
            "currentColor",
            "#34465b",
            "#e2e8ef",
            "#b8c3cf",
            "#8e9faf",
            "#ffffff",
            "#6f879c",
            "#b9ddf8",
            "#328bd3",
            "#236ead",
            "#f1d2af",
            "#c06f00",
            "#a45000",
            "#e5d99b",
            "#a28200",
            "#826700",
        ];
        for (id, _, svg) in MASTERS {
            for attr in ["fill=\"", "stroke=\""] {
                for value in svg.split(attr).skip(1).filter_map(|rest| rest.split('"').next()) {
                    assert!(ROLES.contains(&value), "{id}: {attr}{value}\" is no SolidCraft colour role");
                }
            }
        }
    }

    /// Every alias names a master of SolidCraft's.
    #[test]
    fn aliases_name_solidcraft_masters() {
        for (alias, master, _) in ALIASES {
            assert!(solidcraft_look::icons::SET.has_master(master), "{alias} -> {master}");
            assert_eq!(SET.resolve(alias).master, *master, "{alias}");
        }
    }

    /// Our masters are drawn on the kit's 64-unit square, so they fill it as SolidCraft's do.
    #[test]
    fn our_masters_draw_at_full_size() {
        let look = kit_icons::Look::themed(true, None, solidcraft_theme::ColorVision::Off);
        let doc = SET.doc_for("mesh.tet.generate", 64).expect("the tet icon");
        let pixmap = kit_icons::render(doc, look, 64).expect("rendered");
        let inked: Vec<usize> = pixmap.data().chunks(4).enumerate().filter(|(_, p)| p[3] > 0).map(|(i, _)| i % 64).collect();
        let (lo, hi) = (inked.iter().min().copied().unwrap_or(64), inked.iter().max().copied().unwrap_or(0));
        assert!(lo < 16 && hi > 48, "the artwork spans columns {lo}..{hi} of 64");
    }
}
