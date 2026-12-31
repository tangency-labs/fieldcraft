//! A path as a person types or pastes it into a file field, turned into the path to read.
//!
//! Pasted paths arrive with a trailing newline or space, in quotes (a Finder or Explorer "copy as
//! path"), as a `file://` link with percent-escapes (a browser, a chat), or starting with `~`.
//!
//! The order is fixed: the text is cleaned first ([`resolve`], pure: no disk access, so what a
//! path means never depends on what exists), then the folder roots judge the cleaned path
//! (`Session::checked_path`; a refusal says nothing about whether the file exists), and only then
//! is the disk read. [`explain_missing`] runs on the error of that read, so it only ever looks at a
//! path the roots accepted. A relative path is read from the working folder, which for an app
//! started from the Dock is `/`; it is never searched for elsewhere.
//!
//! Everything here walks `char`s and whole `&str` pieces, never byte offsets, so a non-ASCII name
//! (CJK, accents, either Unicode normalisation form) is passed through untouched.

use std::path::{Path, PathBuf};

/// The longest path text looked at: longer text is returned as given (the caller refuses it).
const MAX_TEXT: usize = 4096;

/// `text` as the path to use ([`clean`], with the home folder of [`home`]). For reads and writes
/// alike. The result depends on the text and the environment only, never on what exists on the
/// disk, and nothing here touches the disk: callers run it first, then the folder roots
/// ([`crate::Session::checked_path`]) judge the result, and only then is the file looked at. So a
/// name that really starts or ends with a space, or is wrapped in quotes, cannot be named: the
/// space and the quotes are removed.
pub(crate) fn resolve(text: &str) -> String {
    clean(text, home().as_deref())
}

/// Whether `resolved` (from [`resolve`]) still names the home folder: no home folder is known, so
/// it would be read as a folder called `~`. `~name/…` is a path like any other.
pub(crate) fn needs_home(resolved: &str) -> bool {
    resolved.strip_prefix('~').is_some_and(|rest| rest.is_empty() || rest.starts_with(['/', '\\']))
}

/// `error` of a read of `path`, with a hint when `path` is relative and was not found: the
/// folder it was read from, and to give the full path. Other errors and absolute paths are
/// returned as they are.
pub(crate) fn explain_missing(path: &str, error: fieldcraft_io::Error) -> fieldcraft_io::Error {
    let given = Path::new(path);
    if given.is_absolute() || given.has_root() || !not_found(given) {
        return error;
    }
    match error {
        fieldcraft_io::Error::Io(message) => {
            let folder = std::env::current_dir().ok();
            fieldcraft_io::Error::Io(with_hint(&message, folder.as_deref(), path.starts_with('~') && home().is_none()))
        }
        other => other,
    }
}

/// `message` with the relative-path hint; `no_home` when the path starts with `~` that could not
/// be expanded because no home folder is known (see [`home`]), which is then said too.
fn with_hint(message: &str, folder: Option<&Path>, no_home: bool) -> String {
    let from = folder.map_or_else(|| "the current folder".to_string(), |f| f.display().to_string());
    let example = if cfg!(target_arch = "wasm32") { "" } else { " (e.g. ~/...)" };
    let tilde = if no_home { "; `~` was not expanded: the home folder is unknown (HOME and USERPROFILE are not set)" } else { "" };
    format!("{message} \u{2014} a relative path is read from {from}; give the full path{example}{tilde}")
}

#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn is_not_found(path: &Path) -> bool {
    std::fs::metadata(path).is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
}

#[cfg(target_arch = "wasm32")]
pub(crate) fn is_not_found(path: &Path) -> bool {
    !fieldcraft_io::fs::is_file(path) && fieldcraft_io::fs::is_empty_dir(path).unwrap_or(false)
}

#[cfg(not(target_arch = "wasm32"))]
fn not_found(path: &Path) -> bool {
    std::fs::symlink_metadata(path).is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
}

#[cfg(target_arch = "wasm32")]
fn not_found(path: &Path) -> bool {
    !fieldcraft_io::fs::is_file(path)
}

/// The home folder `~` stands for: `USERPROFILE` then `HOME` on Windows, `HOME` then `USERPROFILE`
/// elsewhere; empty values do not count. `None` when neither is set (and always in the browser):
/// `~` then stays in the text as typed, and a failed read says so ([`explain_missing`]).
fn home() -> Option<PathBuf> {
    let var = |name: &str| std::env::var_os(name).filter(|v| !v.is_empty()).map(PathBuf::from);
    if cfg!(windows) { var("USERPROFILE").or_else(|| var("HOME")) } else { var("HOME").or_else(|| var("USERPROFILE")) }
}

/// `text` without the decoration a paste adds: surrounding whitespace and quotes, a `file://`
/// prefix (percent-escapes decoded as UTF-8), a leading `~` (replaced by `home`). Text it cannot
/// make sense of is returned as given, as is text that would come out empty or hold a NUL.
pub(crate) fn clean(text: &str, home: Option<&Path>) -> String {
    if text.len() > MAX_TEXT {
        return text.to_string();
    }
    let mut s = text.trim();
    // One pair of quotes ("copy as path"), with whitespace around it dropped first.
    if let Some(inner) = unquote(s) {
        s = inner.trim();
    }
    let cleaned = file_url(s).unwrap_or_else(|| expand_home(s, home));
    if cleaned.is_empty() || cleaned.contains('\0') { text.to_string() } else { cleaned }
}

/// `s` without one pair of matching quotes around it.
fn unquote(s: &str) -> Option<&str> {
    let mut chars = s.chars();
    let (first, last) = (chars.next()?, chars.next_back()?);
    let pair = matches!((first, last), ('"', '"') | ('\'', '\'') | ('\u{201c}', '\u{201d}') | ('\u{2018}', '\u{2019}'));
    pair.then_some(chars.as_str())
}

/// The path a `file://` link names: `file:///a/b`, `file://localhost/a/b`, `file:///C:/a/b`.
fn file_url(s: &str) -> Option<String> {
    let scheme = s.get(..7).filter(|p| p.eq_ignore_ascii_case("file://"))?;
    let rest = s.get(scheme.len()..)?;
    // The host is empty or `localhost`; a link to another machine is not a local path.
    let rest = if rest.starts_with('/') {
        rest
    } else {
        let (host, path) = rest.split_once('/').map_or((rest, ""), |(h, _)| (h, rest.get(h.len()..).unwrap_or("")));
        if !host.eq_ignore_ascii_case("localhost") {
            return None;
        }
        path
    };
    let decoded = percent_decode(rest)?;
    // `/C:/dir/file` is a Windows drive path.
    let drive = matches!(decoded.as_bytes(), [b'/', d, b':', b'/' | b'\\', ..] if d.is_ascii_alphabetic());
    Some(if drive { decoded.get(1..).unwrap_or(&decoded).to_string() } else { decoded })
}

/// `s` with `%XX` escapes decoded; `None` when an escape is malformed or the bytes are not UTF-8.
fn percent_decode(s: &str) -> Option<String> {
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while let Some(&b) = bytes.get(i) {
        if b == b'%' {
            let hex = bytes.get(i + 1..i + 3)?;
            let digit = |h: u8| char::from(h).to_digit(16).and_then(|d| u8::try_from(d).ok());
            out.push((digit(*hex.first()?)? << 4) | digit(*hex.get(1)?)?);
            i += 3;
        } else {
            out.push(b);
            i += 1;
        }
    }
    String::from_utf8(out).ok()
}

/// `~` and `~/rest` (or `~\rest`) with `home`; anything else, as is (`~user` is not expanded).
fn expand_home(s: &str, home: Option<&Path>) -> String {
    let Some(rest) = s.strip_prefix('~') else { return s.to_string() };
    let Some(home) = home else { return s.to_string() };
    if rest.is_empty() {
        return home.to_string_lossy().into_owned();
    }
    match rest.strip_prefix(['/', '\\']) {
        Some(below) => home.join(below).to_string_lossy().into_owned(),
        None => s.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CJK: &str = "OneDrive-个人/mcc_mesh.inp";

    #[test]
    fn cleans_what_a_paste_adds_and_keeps_every_character_of_the_name() {
        let home = Path::new("/Users/lee");
        assert_eq!(clean(&format!("  {CJK}\n"), Some(home)), CJK);
        assert_eq!(clean(&format!("\"{CJK}\""), Some(home)), CJK);
        assert_eq!(clean(&format!("'{CJK}'\r\n"), Some(home)), CJK);
        assert_eq!(clean(&format!("\u{201c}{CJK}\u{201d}"), Some(home)), CJK);
        // A name that is nothing but multibyte characters, and one with a lone quote.
        assert_eq!(clean("\"个\"", None), "个");
        assert_eq!(clean("个人", None), "个人");
        assert_eq!(clean("\"个", None), "\"个");
        assert_eq!(clean("", None), "");
        assert_eq!(clean("\"", None), "\"");
    }

    #[test]
    fn expands_the_home_folder_before_a_cjk_name() {
        let home = Path::new("/Users/lee");
        let want = Path::new("/Users/lee").join("Library/CloudStorage/OneDrive-个人/mcc_mesh.inp").to_string_lossy().into_owned();
        assert_eq!(clean("~/Library/CloudStorage/OneDrive-个人/mcc_mesh.inp", Some(home)), want);
        assert_eq!(clean("~", Some(home)), "/Users/lee");
        assert_eq!(clean("~个人/a.inp", Some(home)), "~个人/a.inp", "`~name` is not a home folder");
        assert_eq!(clean("~/a.inp", None), "~/a.inp", "without a home folder the text stays");
    }

    #[test]
    fn decodes_file_links_as_utf8_and_round_trips_the_cjk_name() {
        let link = "file:///Users/lee/Library/CloudStorage/OneDrive-%E4%B8%AA%E4%BA%BA/mcc%20mesh.inp";
        assert_eq!(clean(link, None), "/Users/lee/Library/CloudStorage/OneDrive-个人/mcc mesh.inp");
        assert_eq!(clean("FILE://localhost/tmp/%E4%B8%AD.inp", None), "/tmp/中.inp");
        assert_eq!(clean("file:///C:/models/%E4%B8%AD.inp", None), "C:/models/中.inp");
        // Malformed escapes and bytes that are not UTF-8 leave the text as it was.
        assert_eq!(clean("file:///tmp/%E4%B8.inp", None), "file:///tmp/%E4%B8.inp");
        assert_eq!(clean("file:///tmp/%zz.inp", None), "file:///tmp/%zz.inp");
        assert_eq!(clean("file:///tmp/100%", None), "file:///tmp/100%");
        // A path that merely holds a percent sign is not a link.
        assert_eq!(clean("/tmp/100%.inp", None), "/tmp/100%.inp");
        // Text shorter than the scheme, or cut inside a multibyte character, never panics.
        assert_eq!(clean("fil个", None), "fil个");
        assert_eq!(clean("file:/个", None), "file:/个");
        assert_eq!(clean("file://个人", None), "file://个人", "a host that is not localhost");
        assert_eq!(clean("file://localhostX/a", None), "file://localhostX/a");
        for empty in ["", "   ", "''", "file://", "file://localhost", "file:///a%00b"] {
            assert_eq!(clean(empty, None), empty, "{empty:?} stays as given");
        }
        assert_eq!(clean("\"'a'\"", None), "'a'", "one pair of quotes only");
    }

    #[test]
    fn a_missing_relative_read_names_its_folder_and_an_absolute_one_is_unchanged() {
        let relative = "no-such-folder-个人/mcc_mesh.inp";
        let e = super::super::file::read_file(relative, 1024).unwrap_err().to_string();
        let folder = std::env::current_dir().unwrap().display().to_string();
        assert!(e.starts_with("no-such-folder-个人/mcc_mesh.inp: "), "{e}");
        assert!(e.contains(&format!("a relative path is read from {folder}")) && e.contains("give the full path"), "{e}");
        assert!(with_hint("m", None, false).contains("read from the current folder;"));
        assert!(with_hint("m", None, true).contains("`~` was not expanded") && !with_hint("m", None, false).contains("`~` was not"));

        let absolute = std::env::temp_dir().join("fieldcraft-typed-path-missing-个人.inp");
        let shown = absolute.to_string_lossy().into_owned();
        let e = super::super::file::read_file(&shown, 1024).unwrap_err().to_string();
        assert!(e.starts_with(&shown) && !e.contains("relative path"), "{e}");
        // Other errors keep their text.
        let other = fieldcraft_io::Error::Limit("big".into());
        assert_eq!(explain_missing(relative, other).to_string(), "limit reached: big");
    }

    #[test]
    fn reads_a_file_whose_name_holds_cjk_through_a_pasted_path() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-typed-path-{}", std::process::id()));
        let folder = dir.join("OneDrive-个人");
        std::fs::create_dir_all(&folder).unwrap();
        let file = folder.join("mcc_mesh.inp");
        std::fs::write(&file, "*NODE\n").unwrap();
        let shown = file.to_string_lossy().into_owned();
        for pasted in [shown.clone(), format!("  {shown}\n"), format!("\"{shown}\""), format!("'{shown}'")] {
            let path = resolve(&pasted);
            assert_eq!(path, shown);
            assert_eq!(super::super::file::read_file(&path, 1024).unwrap(), b"*NODE\n");
        }
        // The same file as a link.
        let link = format!("file://{}", shown.replace('个', "%E4%B8%AA").replace('人', "%E4%BA%BA"));
        if !cfg!(windows) {
            let path = resolve(&link);
            assert_eq!(path, shown);
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_pasted_path_outside_the_roots_is_refused_the_same_whether_or_not_it_exists() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-typed-path-roots-{}", std::process::id()));
        let (inside, outside) = (dir.join("inside"), dir.join("outside"));
        std::fs::create_dir_all(&inside).unwrap();
        std::fs::create_dir_all(&outside).unwrap();
        let present = outside.join("secret.inp");
        let absent = outside.join("absent.inp");
        std::fs::write(&present, "*NODE\n").unwrap();
        let roots = fieldcraft_io::roots::Roots::new(Some(&inside), Some(&inside)).unwrap();
        let mut session = crate::Session { file_access: roots, ..crate::Session::default() };
        let mut refusal = |file: &Path, pasted: String| {
            let shown = file.to_string_lossy().into_owned();
            let e = session.execute("geometry.open", &serde_json::json!({"path": pasted})).unwrap_err().to_string();
            assert!(e.contains("outside the read root"), "{e}");
            // The cleaned path is what the message names, so the quotes are gone.
            assert!(e.contains(&shown) && !e.contains('"'), "{e}");
            e.replace(&shown, "<path>")
        };
        let quoted = |file: &Path| format!("  \"{}\"\n", file.display());
        // Once the path is named, the two messages are the same.
        assert_eq!(refusal(&present, quoted(&present)), refusal(&absent, quoted(&absent)));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
