//! SIGTERM (a batch system's warning, `kill`) and SIGINT (Ctrl-C) end a script the soft way.
//!
//! The first one asks the running command to finish early: a fluid solve stops between two chunks
//! of steps, saves its restart file when it has one and replies with the result so far
//! (`solve.fluid`'s `stop`); any other command is cancelled, and the script goes no further. A
//! second one ends the process at once with the signal's default action. Windows has no such
//! signals: `solve.fluid`'s `stop_file` does the same there.

use std::io;
use std::sync::Arc;

use fieldcraft_model::progress::Progress;

/// Interrupt `progress` on the first signal (watched on a thread of its own).
#[cfg(unix)]
pub fn watch(progress: Arc<Progress>) -> io::Result<()> {
    use std::io::Write;
    use std::sync::atomic::{AtomicBool, Ordering};

    use signal_hook::consts::{SIGINT, SIGTERM};
    // Registered first: a signal that finds only the watcher's handler still interrupts.
    let mut signals = signal_hook::iterator::Signals::new([SIGTERM, SIGINT])?;
    // In the handler itself, so two signals that reach the watcher as one still end the process: the
    // first sets the flag, and one that finds it set takes the default action.
    let asked = Arc::new(AtomicBool::new(false));
    let seen = asked.clone();
    for signal in [SIGTERM, SIGINT] {
        signal_hook::flag::register_conditional_default(signal, asked.clone())?;
        signal_hook::flag::register(signal, asked.clone())?;
    }
    std::thread::Builder::new().name("interrupt".into()).spawn(move || {
        for _ in signals.forever() {
            // One that came before the flags were registered is the first one too.
            seen.store(true, Ordering::SeqCst);
            progress.interrupt();
            // On a thread of its own, so a full stderr pipe cannot hold up the second signal; not
            // `eprintln!`, which panics when stderr is closed. Without a thread, no notice.
            let _ = std::thread::Builder::new().spawn(|| {
                let _ = writeln!(io::stderr(), "fieldcraft-cli: stopping; send the signal again to end at once");
            });
        }
    })?;
    Ok(())
}

/// Nothing to watch without Unix signals.
#[cfg(not(unix))]
pub fn watch(_progress: Arc<Progress>) -> io::Result<()> {
    Ok(())
}
