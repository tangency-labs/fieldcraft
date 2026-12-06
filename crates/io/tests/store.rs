//! The results store: key grammar, the memory, folder and ZIP stores, and the pack digest.

use std::io::{Cursor, Write};

use fieldcraft_io::Error;
use fieldcraft_io::store::pack::{PackDigest, pack_digest};
use fieldcraft_io::store::{Key, MemoryStore, ReadStore, WriteStore, ZipStore};
use sha2::{Digest, Sha256};

fn key(s: &str) -> Key {
    Key::new(s).expect("a valid key")
}

fn is_invalid<T: std::fmt::Debug>(r: fieldcraft_io::Result<T>) -> bool {
    matches!(r, Err(Error::Invalid(_)))
}

fn is_limit<T: std::fmt::Debug>(r: fieldcraft_io::Result<T>) -> bool {
    matches!(r, Err(Error::Limit(_)))
}

/// The store contract every implementation must meet.
fn suite<S: WriteStore>(s: &mut S) {
    s.set(&key("a/b/c"), b"hello").unwrap();
    s.set(&key("a/b/d"), b"x").unwrap();
    s.set(&key("a/e"), b"e").unwrap();
    s.set(&key("f"), b"ff").unwrap();

    assert_eq!(s.get(&key("a/b/c"), 100).unwrap(), Some(b"hello".to_vec()));
    assert_eq!(s.len(&key("a/b/c")).unwrap(), Some(5));
    assert_eq!(s.get_range(&key("a/b/c"), 1, 2).unwrap(), Some(b"el".to_vec()));
    assert_eq!(s.get(&key("nope"), 100).unwrap(), None);
    assert_eq!(s.len(&key("nope")).unwrap(), None);
    assert_eq!(s.get_range(&key("nope"), 0, 1).unwrap(), None);
    assert!(is_limit(s.get(&key("a/b/c"), 4)));
    assert!(is_invalid(s.get_range(&key("a/b/c"), 3, 3)));

    assert_eq!(s.list_dir(None).unwrap(), vec!["a".to_string(), "f".to_string()]);
    assert_eq!(s.list_dir(Some(&key("a"))).unwrap(), vec!["b".to_string(), "e".to_string()]);
    assert_eq!(s.list_dir(Some(&key("zz"))).unwrap(), Vec::<String>::new());

    s.erase_prefix(&key("a/b")).unwrap();
    assert_eq!(s.get(&key("a/b/c"), 100).unwrap(), None);
    assert_eq!(s.get(&key("a/b/d"), 100).unwrap(), None);
    assert_eq!(s.get(&key("a/e"), 100).unwrap(), Some(b"e".to_vec()));

    assert!(is_invalid(s.rename_prefix(&key("f"), &key("a"))), "a present destination is refused");
    s.rename_prefix(&key("a"), &key("g")).unwrap();
    assert_eq!(s.get(&key("a/e"), 100).unwrap(), None);
    assert_eq!(s.get(&key("g/e"), 100).unwrap(), Some(b"e".to_vec()));
    assert_eq!(s.list_dir(None).unwrap(), vec!["f".to_string(), "g".to_string()]);

    s.set(&key("f"), b"new").unwrap();
    assert_eq!(s.get(&key("f"), 100).unwrap(), Some(b"new".to_vec()));
}

#[test]
fn memory_suite() {
    let mut s = MemoryStore::new(1 << 20);
    suite(&mut s);
}

#[test]
fn key_grammar() {
    for bad in [
        "", "/a", "a/", "a//b", "a/../b", "a/./b", ".a", "a/.b", "A", "a\\b", "a b", "a\u{7}b", "é", "a.", "a/b.", "con", "nul.json", "s/com1",
        "lpt9.x",
    ] {
        assert!(Key::new(bad).is_err(), "`{bad}` must be refused");
        assert!(matches!(Key::new(bad), Err(Error::Invalid(_))), "`{bad}` is Invalid");
    }
    assert!(Key::new(&"a".repeat(256)).is_err(), "a 256-byte key is refused");
    assert!(Key::new(&"a".repeat(255)).is_ok(), "a 255-byte key is accepted");
    for good in ["zarr.json", "s-0a1b/frames/velocity/c/0/12/0", "a-b_c.d", "console", "aux1", "com10"] {
        assert!(Key::new(good).is_ok(), "`{good}` is valid");
    }
    let base = key("s-1");
    assert_eq!(base.join("zarr.json").map(|k| k.as_str().to_string()).ok(), Some("s-1/zarr.json".to_string()));
    assert!(is_invalid(base.join("..")));
    assert!(is_invalid(base.join("a/")));
}

/// Moving a folder under a key that holds a value is refused, as a folder store must.
#[test]
fn memory_rename_under_a_value() {
    let mut s = MemoryStore::new(1 << 10);
    s.set(&key("v"), b"x").unwrap();
    s.set(&key("f/a"), b"y").unwrap();
    assert!(is_invalid(s.rename_prefix(&key("f"), &key("v/f"))));
    assert_eq!(s.get(&key("f/a"), 10).unwrap(), Some(b"y".to_vec()), "a refused move moves nothing");
}

#[test]
fn memory_budget() {
    let mut s = MemoryStore::new(10);
    s.set(&key("a"), &[0; 6]).unwrap();
    assert!(is_limit(s.set(&key("b"), &[0; 5])), "6 + 5 is past the budget of 10");
    assert_eq!(s.get(&key("b"), 100).unwrap(), None, "a refused write stores nothing");
    assert_eq!(s.get(&key("a"), 100).unwrap(), Some(vec![0; 6]), "the previous value still reads");
    s.set(&key("a"), &[1; 4]).unwrap();
    s.set(&key("b"), &[2; 5]).unwrap();
    assert_eq!(s.len(&key("b")).unwrap(), Some(5), "replacing a value frees its bytes");
}

#[cfg(not(target_arch = "wasm32"))]
mod native {
    use super::*;
    use std::path::{Path, PathBuf};

    use fieldcraft_io::store::DirStore;

    /// A folder under the test target dir, removed when the guard drops.
    struct Scratch(PathBuf);

    impl Scratch {
        fn new(name: &str) -> Scratch {
            let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("store-{name}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&path);
            std::fs::create_dir_all(&path).expect("a scratch folder");
            Scratch(path)
        }
    }

    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn files_under(dir: &Path, out: &mut Vec<PathBuf>) {
        for entry in std::fs::read_dir(dir).expect("a folder") {
            let path = entry.expect("an entry").path();
            if path.is_dir() {
                files_under(&path, out);
            } else {
                out.push(path);
            }
        }
    }

    #[test]
    fn dir_suite() {
        let scratch = Scratch::new("suite");
        let mut s = DirStore::open(&scratch.0).expect("a folder store");
        suite(&mut s);
    }

    #[test]
    fn dir_no_temp_left() {
        let scratch = Scratch::new("temp");
        let mut s = DirStore::open(&scratch.0).expect("a folder store");
        s.set(&key("c/0"), b"one").unwrap();
        s.set(&key("c/0"), b"two").unwrap();
        let mut found = Vec::new();
        files_under(&scratch.0.join("c"), &mut found);
        assert_eq!(found, vec![scratch.0.join("c").join("0")]);
    }

    #[cfg(unix)]
    #[test]
    fn dir_refuses_symlink() {
        let scratch = Scratch::new("symlink");
        let mut s = DirStore::open(&scratch.0).expect("a folder store");
        s.set(&key("real"), b"data").unwrap();
        std::fs::create_dir(scratch.0.join("folder")).unwrap();
        s.set(&key("folder/x"), b"x").unwrap();
        std::os::unix::fs::symlink(scratch.0.join("real"), scratch.0.join("link")).unwrap();
        std::os::unix::fs::symlink(scratch.0.join("folder"), scratch.0.join("folder-link")).unwrap();
        assert!(is_invalid(s.get(&key("link"), 100)), "a symlinked value is refused");
        assert!(is_invalid(s.get(&key("folder-link/x"), 100)), "a value under a symlinked folder is refused");
        assert!(is_invalid(s.set(&key("folder-link/y"), b"y")), "a write through a symlinked folder is refused");
    }

    #[test]
    fn dir_paths_stay_inside() {
        let scratch = Scratch::new("paths");
        let mut s = DirStore::open(&scratch.0).expect("a folder store");
        const ALPHABET: &[u8] = b"abcdefghijklmnopqrstuvwxyz0123456789_.-";
        let mut state: u64 = 0x1420;
        let mut next = |bound: usize| {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            ((state >> 33) as usize) % bound
        };
        let mut roots = Vec::new();
        // Each `set` is flushed to disk (`sync_all`), so the count keeps the test under a second.
        const KEYS: usize = 100;
        for i in 0..KEYS {
            // A unique first segment per key: no key is a file where another needs a folder.
            let mut k = format!("k{i:04}");
            for _ in 0..next(3) {
                // A leading `z` keeps clear of `.` and of the Windows device names; no trailing `.`.
                k.push_str("/z");
                for _ in 0..next(8) {
                    k.push(ALPHABET[next(ALPHABET.len())] as char);
                }
                if k.ends_with('.') {
                    k.push('z');
                }
            }
            s.set(&key(&k), k.as_bytes()).unwrap();
            roots.push(format!("k{i:04}"));
        }
        let mut found = Vec::new();
        files_under(&scratch.0, &mut found);
        assert_eq!(found.len(), KEYS);
        assert!(found.iter().all(|p| p.starts_with(&scratch.0)));
        for first in &roots {
            s.erase_prefix(&key(first)).unwrap();
        }
        let mut left = Vec::new();
        files_under(&scratch.0, &mut left);
        assert!(left.is_empty());
        assert!(std::fs::read_dir(&scratch.0).unwrap().next().is_none());
    }

    #[test]
    fn dir_refuses_a_foreign_root() {
        let scratch = Scratch::new("root");
        let file = scratch.0.join("file");
        std::fs::write(&file, b"x").unwrap();
        assert!(matches!(DirStore::open(&file), Err(Error::Invalid(_))));
        assert!(matches!(DirStore::open(&scratch.0.join("absent")), Err(Error::Io(_))));
    }
}

fn build_zip(entries: &[(&str, &[u8], zip::CompressionMethod)]) -> Vec<u8> {
    let mut zip = zip::ZipWriter::new(Cursor::new(Vec::new()));
    for (name, bytes, method) in entries {
        let options = zip::write::SimpleFileOptions::default().compression_method(*method);
        zip.start_file(*name, options).unwrap();
        zip.write_all(bytes).unwrap();
    }
    zip.finish().unwrap().into_inner()
}

#[test]
fn zip_store() {
    let stored = zip::CompressionMethod::Stored;
    let deflated = zip::CompressionMethod::Deflated;
    let with_deflated = build_zip(&[
        ("results/zarr.json", b"{}", stored),
        ("results/c/0", b"chunk-zero-data", stored),
        ("results/d", b"dddddddddddddddddddddddddddddddddddd", deflated),
        ("model.json", b"{}", stored),
    ]);
    assert!(matches!(ZipStore::new(&with_deflated, "results/"), Err(Error::Invalid(_))), "a compressed result is refused");

    let mut bytes = build_zip(&[
        ("results/zarr.json", b"{\"zarr_format\":3}", stored),
        ("results/c/0", b"chunk-zero-data", stored),
        ("model.json", b"{}", stored),
    ]);
    let store = ZipStore::new(&bytes, "results/").expect("a stored results folder");
    assert_eq!(store.get(&key("zarr.json"), 100).unwrap(), Some(b"{\"zarr_format\":3}".to_vec()));
    assert_eq!(store.get_range(&key("c/0"), 6, 4).unwrap(), Some(b"zero".to_vec()));
    assert_eq!(store.list_dir(None).unwrap(), vec!["c".to_string(), "zarr.json".to_string()]);
    assert_eq!(store.get(&key("model.json"), 100).unwrap(), None, "entries outside the prefix are not visible");

    let payload = b"chunk-zero-data";
    let at = bytes.windows(payload.len()).position(|w| w == payload).expect("the payload is stored verbatim");
    bytes[at + 3] ^= 0x01;
    let store = ZipStore::new(&bytes, "results/").expect("the index is intact");
    assert!(is_invalid(store.get(&key("c/0"), 100)), "a flipped byte fails the checksum");

    let mut bytes = build_zip(&[("results/c/0", b"chunk-zero-data", stored)]);
    let name = b"results/c/0";
    let central = bytes
        .windows(name.len())
        .enumerate()
        .filter(|(p, w)| *w == name && *p >= 46 && bytes_at(&bytes, p - 46, &[0x50, 0x4b, 0x01, 0x02]))
        .map(|(p, _)| p)
        .next()
        .expect("a central directory entry");
    let offset_field = central - 46 + 42;
    bytes[offset_field..offset_field + 4].copy_from_slice(&0xFFFF_FFF0u32.to_le_bytes());
    assert!(ZipStore::new(&bytes, "results/").is_err_and(|e| matches!(e, Error::Invalid(_))));
}

fn bytes_at(bytes: &[u8], at: usize, want: &[u8]) -> bool {
    bytes.get(at..at + want.len()) == Some(want)
}

#[test]
fn key_order_and_pack_digest() {
    let mut values = Vec::new();
    let mut state: u64 = 7;
    for i in 0..50 {
        state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        values.push((format!("k{i:02}"), state.to_le_bytes().to_vec()));
    }
    let mut forward = MemoryStore::new(1 << 20);
    for (k, v) in &values {
        forward.set(&key(k), v).unwrap();
    }
    let mut backward = MemoryStore::new(1 << 20);
    for (k, v) in values.iter().rev() {
        backward.set(&key(k), v).unwrap();
    }
    let a = forward.into_sorted();
    let b = backward.into_sorted();
    assert_eq!(a, b);
    assert_eq!(pack_digest(&a).unwrap(), pack_digest(&b).unwrap());

    let mut swapped = a.clone();
    swapped.swap(0, 1);
    assert!(is_invalid(pack_digest(&swapped)));

    let one = vec![("a".to_string(), b"x".to_vec())];
    let mut h = Sha256::new();
    h.update(1u64.to_le_bytes());
    h.update(b"a");
    h.update(1u64.to_le_bytes());
    h.update(Sha256::digest(b"x"));
    let want: String = h.finalize().iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(pack_digest(&one).unwrap(), PackDigest { entries: 1, bytes: 1, sha256: want });
}
