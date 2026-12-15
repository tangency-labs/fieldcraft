//! What a command may change beyond the model it works on ([`crate::CommandSpec::effect`]): a host
//! that runs FieldCraft's commands (docking) shows it.

/// What a command may change.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Effect {
    /// Nothing: it reads the model or a list.
    Reads,
    /// The model: its geometry, mesh, definitions or results.
    Works,
    /// A file outside the model's own (an export, a save, a case, an image).
    WritesFile,
}

#[cfg(test)]
mod tests {
    use super::Effect;

    /// The commands that write outside the model say so.
    #[test]
    fn exports_say_they_write_a_file() {
        for id in ["file.save_as", "mesh.export.vol", "deck.openfoam", "deck.write"] {
            assert_eq!(crate::find_command(id).map(|spec| spec.effect), Some(Effect::WritesFile), "{id}");
        }
        assert_eq!(crate::find_command("model.info").map(|spec| spec.effect), Some(Effect::Reads));
    }
}
