//! What a command may change beyond the model it works on: whether it only reads, works on the
//! model, or writes a file outside it. A host that runs FieldCraft's commands (docking) shows each
//! command's effect; the lists are by command id, as [`crate::units::frame`]'s are.

/// What a command may change.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Effect {
    /// Nothing: it reads the model or a list.
    Reads,
    /// The model: its geometry, mesh, definitions or results.
    Works,
    /// A file outside the model's own (an export, a save, an image).
    WritesFile,
}

/// The commands that write a file outside the model.
const WRITES_FILE: &[&str] = &[
    "deck.write",
    "file.save",
    "file.save_as",
    "geometry.export.step",
    "mesh.export.stl",
    "mesh.export.vol",
    "results.export.animation",
    "results.export.csv",
    "results.export.vtu",
    "view.image.save",
];

/// The commands that only read.
const READS: &[&str] = &[
    "diagnostics.crash_reports",
    "file.recovery.list",
    "mesh.seed.list",
    "mesh.size.list",
    "model.info",
    "model.material.library.list",
    "view.list",
];

/// The effect of command `id`.
pub fn of(id: &str) -> Effect {
    if WRITES_FILE.contains(&id) {
        Effect::WritesFile
    } else if READS.contains(&id) {
        Effect::Reads
    } else {
        Effect::Works
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every command the lists name is a command: a renamed one does not drop out unseen.
    #[test]
    fn the_lists_name_commands() {
        for id in WRITES_FILE.iter().chain(READS) {
            assert!(crate::find_command(id).is_some(), "{id} is a command");
        }
        assert_eq!((of("file.save_as"), of("mesh.export.vol"), of("model.info"), of("mesh.tet.generate")), (Effect::WritesFile, Effect::WritesFile, Effect::Reads, Effect::Works));
    }
}
