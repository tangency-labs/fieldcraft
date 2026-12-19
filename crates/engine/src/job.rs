//! A command run on a copy of the session where it shares no memory with it (the browser's Web
//! Worker): what crosses is bytes, the session's `.fieldcraft` package in and its model back.
//!
//! The request ([`Session::job_request`]) is the session's file with every geometry file it is built
//! on embedded, the designs a docking host gave by their bytes (opened there with the same trust),
//! the display units and work caps, the command and its parameters. [`run`] opens it through the
//! loader `file.open` uses, which restores the design from its source and the model's partitions,
//! and runs the command as [`Session::execute`] does anywhere. Its reply is the command's reply and
//! the model it left. [`Session::take_job`] commits that as the command, through the bookkeeping
//! every command has here (undo step, journal entry, revision, results, crash journal, usage): the
//! session keeps its own design, surfaces and geometry sources, so [`run`] refuses a command that
//! changes them.

use std::collections::BTreeMap;
use std::sync::Arc;

use fieldcraft_model::{DisplaySystem, Model};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::{EngineError, Limits, Result, Session};

/// The first bytes of a request and of a reply: the wire's name and version.
const MAGIC: &[u8; 4] = b"FCJ1";
/// The length of the header's length field.
const LENGTH: usize = 4;
/// Largest header (the command's parameters and the lengths of what follows).
const MAX_HEADER: usize = 16 << 20;

#[derive(Serialize, Deserialize)]
struct RequestHeader {
    command: String,
    params: Value,
    units: DisplaySystem,
    limits: Limits,
    /// The designs a docking host gave, by path, with the length of each.
    given: Vec<(String, usize)>,
    /// The length of the `.fieldcraft` package, after the given designs.
    package: usize,
    /// What each body's mesh was made from ([`fieldcraft_model::Classification::made_from`]),
    /// which files do not carry.
    made_from: BTreeMap<String, [u8; 32]>,
}

#[derive(Serialize, Deserialize)]
struct ReplyHeader {
    reply: Value,
    /// The lengths of the model without its mesh (JSON) and of its mesh, after the header: the
    /// two parts a `.fieldcraft` file stores it in.
    model: usize,
    mesh: usize,
    /// What each body's mesh was made from, as in the request.
    made_from: BTreeMap<String, [u8; 32]>,
}

/// `header` and `parts`, in order, as one message.
fn frame(header: &impl Serialize, parts: &[&[u8]]) -> Result<Vec<u8>> {
    let head = serde_json::to_vec(header).map_err(|e| EngineError::Params(format!("job: {e}")))?;
    let length =
        u32::try_from(head.len()).ok().filter(|&n| n as usize <= MAX_HEADER).ok_or_else(|| EngineError::Params("job: header too large".into()))?;
    let mut bytes = Vec::with_capacity(MAGIC.len() + LENGTH + head.len() + parts.iter().map(|p| p.len()).sum::<usize>());
    bytes.extend_from_slice(MAGIC);
    bytes.extend_from_slice(&length.to_le_bytes());
    bytes.extend_from_slice(&head);
    for part in parts {
        bytes.extend_from_slice(part);
    }
    Ok(bytes)
}

/// A message's header and the bytes after it.
fn unframe<'a, H: Deserialize<'a>>(bytes: &'a [u8]) -> Result<(H, &'a [u8])> {
    let bad = |why: &str| EngineError::Params(format!("job: {why}"));
    let rest = bytes.strip_prefix(MAGIC.as_slice()).ok_or_else(|| bad("not a job message"))?;
    let (length, rest) = rest.split_first_chunk::<LENGTH>().ok_or_else(|| bad("incomplete message"))?;
    let length = u32::from_le_bytes(*length) as usize;
    if length > MAX_HEADER {
        return Err(bad("header too large"));
    }
    let (head, rest) = rest.split_at_checked(length).ok_or_else(|| bad("incomplete message"))?;
    let header = serde_json::from_slice(head).map_err(|e| bad(&e.to_string()))?;
    Ok((header, rest))
}

/// `bytes` cut into parts of `lengths`, which must use them all.
fn parts<'a>(mut bytes: &'a [u8], lengths: &[usize]) -> Result<Vec<&'a [u8]>> {
    let mut out = Vec::with_capacity(lengths.len());
    for &n in lengths {
        let (part, rest) = bytes.split_at_checked(n).ok_or_else(|| EngineError::Params("job: incomplete message".into()))?;
        out.push(part);
        bytes = rest;
    }
    if !bytes.is_empty() {
        return Err(EngineError::Params("job: bytes past the message's end".into()));
    }
    Ok(out)
}

impl Session {
    /// What a job elsewhere runs `command` with `params` from: this session's package (see the
    /// module notes). The geometry files are read here, as a packed save reads them.
    pub fn job_request(&self, command: &str, params: &Value) -> Result<Vec<u8>> {
        let package = self.job_package()?;
        let given: Vec<(&String, &Arc<Vec<u8>>)> = self.given_designs.iter().collect();
        let header = RequestHeader {
            command: command.to_string(),
            params: params.clone(),
            units: self.default_units.clone(),
            limits: self.limits,
            given: given.iter().map(|(path, bytes)| ((*path).clone(), bytes.len())).collect(),
            package: package.len(),
            made_from: self.model.classification().made_from().clone(),
        };
        let mut blobs: Vec<&[u8]> = given.iter().map(|(_, bytes)| bytes.as_slice()).collect();
        blobs.push(&package);
        frame(&header, &blobs)
    }

    /// Commit what a job elsewhere made of this session as `command` with `params`: `reply` from
    /// [`run`] of [`Session::job_request`]`(command, params)`, made while nothing changed here.
    /// The command's reply, or why it failed; on an error nothing changed.
    pub fn take_job(&mut self, command: &str, params: &Value, reply: &[u8]) -> Result<Value> {
        let (header, rest) = unframe::<ReplyHeader>(reply)?;
        let [definition, mesh] = parts(rest, &[header.model, header.mesh])?[..] else { return Err(EngineError::Params("job: no model".into())) };
        let mut model: Model = serde_json::from_slice(definition).map_err(|e| EngineError::Params(format!("job: the model: {e}")))?;
        fieldcraft_io::mesh::decode_into(&mut model, mesh)?;
        for (body, digest) in header.made_from {
            model.set_made_from(&body, digest);
        }
        let answer = header.reply;
        self.execute_done(command, params, move |s| {
            s.model = model;
            Ok(answer)
        })
    }
}

/// Run a job's request ([`Session::job_request`]) where it was sent: the reply
/// [`Session::take_job`] commits, or why the command failed (its error, as here).
pub fn run(request: &[u8]) -> Result<Vec<u8>> {
    let (mut s, header) = open(request)?;
    let geometry = (s.design.clone(), s.surfaces.clone(), s.sources.clone());
    let reply = s.execute(&header.command, &header.params)?;
    let same_design = s.design.as_ref().map(Arc::as_ptr) == geometry.0.as_ref().map(Arc::as_ptr);
    let same_surfaces = s.surfaces.len() == geometry.1.len() && s.surfaces.iter().zip(&geometry.1).all(|(a, b)| Arc::ptr_eq(a, b));
    if !(same_design && same_surfaces && s.sources == geometry.2) {
        return Err(EngineError::Params(format!("{} changed the geometry, which a job elsewhere cannot hand back", header.command)));
    }
    let definition = serde_json::to_vec(&s.model.without_mesh()).map_err(|e| EngineError::Params(format!("job: the model: {e}")))?;
    let mesh = fieldcraft_io::mesh::encode(&s.model)?;
    let made_from = s.model.classification().made_from().clone();
    frame(&ReplyHeader { reply, model: definition.len(), mesh: mesh.len(), made_from }, &[&definition, &mesh])
}

/// The session a request holds, opened, and what to run on it.
fn open(request: &[u8]) -> Result<(Session, RequestHeader)> {
    let (header, rest) = unframe::<RequestHeader>(request)?;
    let mut lengths: Vec<usize> = header.given.iter().map(|(_, n)| *n).collect();
    lengths.push(header.package);
    let blobs = parts(rest, &lengths)?;
    let (package, given) = blobs.split_last().ok_or_else(|| EngineError::Params("job: no package".into()))?;
    let mut s = Session {
        limits: header.limits,
        default_units: header.units.clone(),
        given_designs: header.given.iter().zip(given).map(|((path, _), bytes)| (path.clone(), Arc::new(bytes.to_vec()))).collect::<BTreeMap<_, _>>(),
        ..Session::default()
    };
    s.open_bytes(package, None, true)?;
    for (body, digest) in &header.made_from {
        s.model.set_made_from(body, *digest);
    }
    Ok((s, header))
}

#[cfg(test)]
pub(crate) mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use serde_json::json;

    use super::*;

    const HOST_DESIGN: &str = "/host/bracket.solidcraft";

    /// What differs between two models, part by part (a model's own debug text is too long to read).
    pub(crate) fn differences(a: &Model, b: &Model) -> Vec<String> {
        let mut out = Vec::new();
        if let Some((label, node)) = a.nodes().iter().find(|(label, node)| b.nodes().get(label) != Some(node)) {
            out.push(format!("nodes ({} and {}): {label} is {node:?}, then {:?}", a.nodes().len(), b.nodes().len(), b.nodes().get(label)));
        }
        if let Some((label, e)) = a.elements().iter().find(|(label, e)| b.elements().get(label) != Some(e)) {
            out.push(format!("elements ({} and {}): {label} is {e:?}, then {:?}", a.elements().len(), b.elements().len(), b.elements().get(label)));
        }
        let (c, d) = (a.classification(), b.classification());
        if c.entities() != d.entities() {
            out.push(format!("classification entities ({} and {})", c.entities().len(), d.entities().len()));
        }
        if c.elements() != d.elements() || c.nodes() != d.nodes() {
            out.push("classification tags".into());
        }
        if c.made_from() != d.made_from() {
            out.push(format!("made_from: {:?} then {:?}", c.made_from().keys().collect::<Vec<_>>(), d.made_from().keys().collect::<Vec<_>>()));
        }
        if out.is_empty() && c != d {
            out.push("classification (its index)".into());
        }
        let (Ok(Value::Object(x)), Ok(Value::Object(y))) = (serde_json::to_value(a.without_mesh()), serde_json::to_value(b.without_mesh())) else {
            return out;
        };
        for key in x.keys().chain(y.keys().filter(|k| !x.contains_key(*k))) {
            if x.get(key) != y.get(key) {
                let shown = |v: Option<&Value>| v.map(|v| v.to_string().chars().take(400).collect::<String>());
                out.push(format!("{key}: {:?} then {:?}", shown(x.get(key)), shown(y.get(key))));
            }
        }
        out
    }

    /// A session docked in a host: the bracket design it gave by its bytes, opened.
    fn docked() -> Session {
        let mut s = Session::default();
        let bytes = fieldcraft_geometry::script_design(crate::sample::UPRIGHT_BRACKET).unwrap();
        s.given_designs.insert(HOST_DESIGN.into(), Arc::new(bytes));
        s.execute("geometry.open", &json!({"path": HOST_DESIGN})).unwrap();
        s
    }

    /// `command` run here and as a job elsewhere: the same reply, model and journal, and one undo
    /// step back to the model before.
    fn same_as_here(mut s: Session, command: &str, params: Value) {
        let before = s.model.clone();
        let mut here = s.clone();
        let reply_here = here.execute(command, &params).unwrap();
        let request = s.job_request(command, &params).unwrap();
        let reply = s.take_job(command, &params, &run(&request).unwrap()).unwrap();
        assert_eq!(reply, reply_here);
        assert!(!s.model.elements().is_empty());
        assert!(s.model == here.model, "{:#?}", differences(&s.model, &here.model));
        assert_eq!(s.journal, here.journal);
        assert!(Arc::ptr_eq(s.design.as_ref().unwrap(), here.design.as_ref().unwrap()), "the session keeps its design");
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model, before);
    }

    /// A tet mesh of a design a docking host gave, made by a job elsewhere, is the mesh made here.
    #[test]
    fn a_job_elsewhere_meshes_a_host_design_as_here() {
        same_as_here(docked(), "mesh.tet.generate", json!({"body": "Bracket", "size": 5}));
    }

    /// A hex mesh made by a job elsewhere is the one made here.
    #[test]
    fn a_job_elsewhere_hex_meshes_as_here() {
        same_as_here(docked(), "mesh.hex.generate", json!({"body": "Bracket", "size": 5}));
    }

    /// A sample's design goes with the job, from the recipe's file the model embeds.
    #[test]
    fn a_job_elsewhere_meshes_a_sample_as_here() {
        let mut s = Session::default();
        s.execute("file.sample", &json!({"name": "drop-test"})).unwrap();
        same_as_here(s, "mesh.tet.generate", json!({"body": "Bracket", "size": 6}));
    }

    /// The session a job's request opens holds the model and the design's bodies it was made of.
    #[test]
    fn a_job_request_opens_as_the_same_model() {
        let mut sample = Session::default();
        sample.execute("file.sample", &json!({"name": "drop-test"})).unwrap();
        for mut s in [docked(), sample] {
            let (mut t, _) = open(&s.job_request("model.info", &json!({})).unwrap()).unwrap();
            assert!(t.model == s.model, "{:#?}", differences(&t.model, &s.model));
            assert_eq!(t.execute("geometry.bodies", &json!({})).unwrap(), s.execute("geometry.bodies", &json!({})).unwrap());
        }
    }

    static REPORTS: AtomicUsize = AtomicUsize::new(0);

    fn count_report(_: &fieldcraft_model::progress::State) {
        REPORTS.fetch_add(1, Ordering::Relaxed);
    }

    /// The command's progress reports reach the host's report hook while the job runs.
    #[test]
    fn a_job_reports_its_progress() {
        let request = docked().job_request("mesh.tet.generate", &json!({"body": "Bracket", "size": 5})).unwrap();
        let progress = fieldcraft_model::progress::Progress::new();
        progress.on_report(count_report);
        fieldcraft_model::progress::scoped(Some(progress), || run(&request)).unwrap();
        assert!(REPORTS.load(Ordering::Relaxed) > 0);
    }

    /// A command that changes the design is refused where it runs: the session elsewhere keeps its own.
    #[test]
    fn a_job_that_changes_the_design_is_refused() {
        let mut s = docked();
        let other = "/host/beam.solidcraft";
        s.given_designs.insert(other.into(), Arc::new(fieldcraft_geometry::script_design(crate::sample::CANTILEVER_BAR).unwrap()));
        let request = s.job_request("geometry.open", &json!({"path": other})).unwrap();
        let e = run(&request).unwrap_err().to_string();
        assert!(e.contains("changed the geometry"), "{e}");
    }

    /// Damaged messages are errors, never panics.
    #[test]
    fn damaged_messages_are_refused() {
        let request = docked().job_request("mesh.tet.generate", &json!({"body": "Bracket"})).unwrap();
        for cut in [0, 3, 8, request.len() / 2, request.len() - 1] {
            assert!(run(&request[..cut]).is_err(), "{cut}");
        }
        let mut longer = request.clone();
        longer.push(0);
        assert!(run(&longer).is_err());
        let mut s = docked();
        assert!(s.take_job("mesh.tet.generate", &json!({}), b"FCJ1\xff\xff\xff\xff").is_err());
        assert!(s.model.elements().is_empty());
    }
}
