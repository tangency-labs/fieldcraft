//! One-to-one sweeping from a source face to a target face through rings of linking faces:
//! planar to planar, or, when no planar source fits, from a curved face with an exact surface to
//! a target of any shape.
//!
//! **Recognition** (Blacker, *The Cooper tool*, Proc. 5th International Meshing Roundtable,
//! 1996). Starting from the source's loops, each loop edge leads to the linking face across it.
//! A linking face has one loop made of a *bottom* chain (the edges it shares with the previous
//! ring), one *side* edge, a *top* chain and another side edge; its top chains form the next ring.
//! Rings are followed until every top edge of a loop borders one planar face, the target. Every
//! face but the source and the target must be used exactly once. The walk runs on the body's
//! composite faces ([`super::brep::Brep::composite`]: the virtual topology of Sheffer,
//! Bercovier, Blacker and Clements, IJCGA 10(3), 2000), so a side made of faces that meet
//! smoothly along the sweep (a plane, the cylinder of a bend and a plane again) is one linking
//! face, as the side it is.
//!
//! **Intervals** ([`super::interval`]): on each linking face the bottom and top chains have equal
//! sums and the two sides are equal; a four-cornered single source loop has opposite sides equal,
//! and every source edge is even for an all-quadrilateral source. Every ring has the same number
//! of layers per stage.
//!
//! **Source.** The shell mesher meshes the source on its rings' nodes, held
//! ([`super::section::shell_region`]): all quadrilaterals for a hex-only sweep (or hex20),
//! quad-dominant otherwise, its triangles sweeping into wedges.
//!
//! **Placement.** Edge nodes lie on both faces of their edge. Each linking face's rows follow the
//! stage's path (the mean of its side nodes at every layer) with its rotation-minimising frames
//! (Wang, Jüttler, Zheng and Liu 2008, [`StagePath`]): its bottom row carried rigidly to the
//! layer, the misfit at the row's two side nodes spread along it, projected onto the face, so a
//! section that does not change along a bend keeps its shape in every layer; the transfinite
//! grid of its four sides (Gordon and Hall 1973), projected, where the path stops. The
//! interior nodes of each layer follow from the source mesh by the least-squares affine map that
//! carries the source boundary ring onto the layer's ring (Roca and Sarrate, *An automatic and
//! general least-squares projection procedure for sweep meshing*, Engineering with Computers
//! 26(4):391–406, 2010), plus the map's residuals at the ring interpolated by inverse-distance
//! weights (the boundary-residual correction of Knupp, *Next-generation sweep tool: a method for
//! generating all-hex meshes on two-and-one-half dimensional geometries*, Proc. 7th International
//! Meshing Roundtable, 1998). The last layer is projected onto the target face.
//!
//! **Curved sources.** The source is meshed in its least squares conformal flattening
//! ([`crate::quad::curved`]) the same way, and its nodes are lifted onto it. No affine map
//! of the plane carries the source ring onto a layer, so each interior node runs on a straight
//! path to its image on the target (moved by the ring's weighted displacement and projected), at
//! the ring's weighted arc-length fraction, plus the ring's weighted departure from its own
//! straight paths ([`Paths`]).

use std::collections::{BTreeMap, BTreeSet};

use super::brep::Brep;
use super::geom::{add, scale};
use super::interval::Intervals;
use super::layered::Frame;
use super::region;
use super::{Ctx, Raw, project_to_face, project_to_faces};
use crate::message;
use crate::message::{Message, face};
use crate::quad::curved::{Chart, CurvedFace};
use crate::quad::transfinite_grid;
use crate::vec3::{P, dist, dot, lerp, sub, unit};
use crate::{Error, Result};
use fieldcraft_model::ElementKind;

/// Unit normals this close to parallel are one direction.
const SAME_DIRECTION: f64 = 1e-9; // unit-factors: a component of a unit vector
/// A face's metric is degenerate below this, relative to its diagonal's product.
const MIN_DET: f64 = 1e-12; // unit-factors: relative to the diagonal's product

/// The most passes of a stage's path ([`stage_path`]), each cutting across the previous one's,
/// before it stops unsettled and says so in the mesh's description.
pub(super) const MAX_PATH_PASSES: usize = 32;
/// The most triangle × plane tests a stage's path may spend on its section cuts, over all its
/// passes ([`stage_path`]).
const MAX_SECTION_WORK: u64 = 2_000_000_000;
/// The most source faces tried.
const MAX_SOURCES: usize = 8;
/// The most interior-node × ring-node × layer products the residual correction may spend.
const MAX_CORRECTION_WORK: u64 = 2_000_000_000;

/// A linking face of one stage: its bottom chain, sides and top chain (oriented edges as the face
/// traverses them).
#[derive(Debug, Clone)]
struct Link {
    face: usize,
    bottom: Vec<(usize, bool)>,
    right: (usize, bool),
    top: Vec<(usize, bool)>,
    left: (usize, bool),
}

/// The sweep's topology: its source and target faces and, per source loop, its stages, each a
/// ring of linking faces in loop order.
pub(crate) struct Topology {
    source: usize,
    target: usize,
    rings: Vec<Vec<Vec<Link>>>,
}

/// Sweep the body, with the source's curves `2^refine` times finer than the size asks.
pub(crate) fn mesh(ctx: &Ctx, refine: u32) -> Result<Raw> {
    build(ctx, &find(ctx)?, refine)
}

impl Topology {
    /// What the sweep uses: its source and target faces and the count of linking faces.
    pub(crate) fn found(&self, brep: &Brep) -> super::Found {
        super::Found {
            sources: vec![brep.face_tag(self.source)],
            targets: vec![brep.face_tag(self.target)],
            linking: self.rings.iter().flatten().map(Vec::len).sum(),
            ..super::Found::default()
        }
    }
}

/// The sweep's source, target and linking faces: from the source the hints name (ending on the
/// target they name, when they name one), else from the first source that fits.
pub(crate) fn find(ctx: &Ctx) -> Result<Topology> {
    let brep = ctx.brep;
    let hints = &ctx.opts.hints;
    let unsupported = |m: Message| Error::Measured(crate::Kind::Unsupported, m);
    let ends_right = |topo: Topology| -> std::result::Result<Topology, Message> {
        match hints.target {
            Some(t) if brep.face_tag(topo.target) != t => Err(message!["the sweep ends on ", face(brep.face_tag(topo.target)), ", not ", face(t)]),
            _ => Ok(topo),
        }
    };
    if let Some(tag) = hints.source {
        let s = (0..brep.faces.len()).find(|&f| brep.face_tag(f) == tag).ok_or_else(|| unsupported(message!["the body has no ", face(tag)]))?;
        return topology(brep, s).and_then(ends_right).map_err(|e| unsupported(message!["from ", face(tag), ": "].then(e)));
    }
    // Planar sources first, largest first; then curved faces with an exact surface,
    // which sweep along their normals to a target of any shape.
    let area = |f: usize| brep.faces.get(f).map_or(0.0, |x| x.area);
    let by_area = |mut v: Vec<usize>| {
        v.sort_by(|&a, &b| area(b).total_cmp(&area(a)).then(a.cmp(&b)));
        v.truncate(MAX_SOURCES);
        v
    };
    let planar = by_area((0..brep.faces.len()).filter(|&f| brep.faces.get(f).is_some_and(|x| x.plane.is_some())).collect());
    let curved = by_area((0..brep.faces.len()).filter(|&f| brep.faces.get(f).is_some_and(|x| x.plane.is_none() && x.surface.is_some())).collect());
    if planar.is_empty() && curved.is_empty() {
        return Err(Error::Unsupported("no planar face or face with an exact surface to sweep from".into()));
    }
    let mut reasons = Vec::new();
    for &s in planar.iter().chain(&curved) {
        match topology(brep, s).and_then(ends_right) {
            Ok(topo) => return Ok(topo),
            Err(e) => reasons.push(message!["from ", face(brep.face_tag(s)), ": "].then(e)),
        }
    }
    Err(unsupported(Message::join(reasons.into_iter().take(2), "; ")))
}

/// Follow the rings of linking faces from source face `s`.
fn topology(brep: &Brep, s: usize) -> std::result::Result<Topology, Message> {
    let source = brep.faces.get(s).ok_or("no such face")?;
    let mut used: BTreeSet<usize> = BTreeSet::from([s]);
    let mut rings = Vec::new();
    let mut target: Option<usize> = None;
    for front0 in &source.loops {
        // Front edges as the face below them traverses them, with that face.
        let mut front: Vec<(usize, bool, usize)> = front0.iter().map(|&(e, f)| (e, f, s)).collect();
        let mut stages: Vec<Vec<Link>> = Vec::new();
        loop {
            if stages.len() > brep.faces.len() {
                return Err("the rings do not end".into());
            }
            let across: Vec<usize> = front.iter().map(|&(e, _, below)| brep.edges.get(e).map_or(usize::MAX, |x| x.other(below))).collect();
            let first = across.first().copied().ok_or("an empty loop")?;
            // The target: one face closing the front, planar for a planar source, any for a
            // curved one.
            let closes = brep.faces.get(first).is_some_and(|x| x.plane.is_some() || source.plane.is_none());
            if across.iter().all(|&f| f == first) && closes && is_loop_of(brep, first, &front) {
                match target {
                    None => target = Some(first),
                    Some(t) if t == first => {}
                    // Loops ending on different caps parallel to the source: the body ends at
                    // more than one level, which is the reason to give (#444).
                    Some(_) => return Err(cap(brep, s, first).unwrap_or_else(|| "the loops end on different faces (not one-to-one)".into())),
                }
                break;
            }
            // Rotate the front to start where the face across changes, then take runs.
            let n = front.len();
            let start = (0..n).find(|&k| across.get((k + n - 1) % n) != across.get(k)).unwrap_or(0);
            let mut ring: Vec<Link> = Vec::new();
            let mut k = 0;
            while k < n {
                let f = across.get((start + k) % n).copied().ok_or("front index")?;
                if used.contains(&f) || ring.iter().any(|l| l.face == f) {
                    return Err(message![face(brep.face_tag(f)), " is reached twice (not a one-to-one sweep)"]);
                }
                let mut run = Vec::new();
                while k < n && across.get((start + k) % n) == Some(&f) {
                    let &(e, fwd, _) = front.get((start + k) % n).ok_or("front index")?;
                    run.push((e, fwd));
                    k += 1;
                }
                ring.push(link(brep, f, &run).map_err(|e| cap(brep, s, f).or_else(|| levels(brep, s)).unwrap_or(e))?);
            }
            used.extend(ring.iter().map(|l| l.face));
            front = ring.iter().flat_map(|l| l.top.iter().map(move |&(e, fwd)| (e, fwd, l.face))).collect();
            stages.push(ring);
        }
        if stages.is_empty() {
            return Err("the source touches the target".into());
        }
        rings.push(stages);
    }
    let target = target.ok_or("no target face")?;
    used.insert(target);
    if used.len() != brep.faces.len() {
        return Err(format!("{} faces are not on the sweep path", brep.faces.len() - used.len()).into());
    }
    if brep.faces.get(target).map(|f| f.loops.len()) != Some(source.loops.len()) {
        return Err("the source and target have different numbers of loops".into());
    }
    Ok(Topology { source: s, target, rings })
}

/// Why face `f`, reached from a front swept from source `s`, cannot be a linking face when it is
/// a plane parallel to the source: a cap that only part of the ring reaches. The body then ends
/// at several levels (a step, a boss, a pocket floor), which no one-to-one sweep takes; saying so
/// names the reason where the linking-face split would only report the symptom (#444).
fn cap(brep: &Brep, s: usize, f: usize) -> Option<Message> {
    let (_, ns) = brep.faces.get(s)?.plane?;
    let (_, nf) = brep.faces.get(f)?.plane?;
    (dot(ns, nf).abs() > 1.0 - SAME_DIRECTION).then(|| {
        message![
            face(brep.face_tag(f)),
            " is parallel to the source and only part of the ring reaches it: the body ends at more than one level (a step, a boss or a pocket), and a one-to-one sweep has one target face; method `extrude` meshes such bodies level by level"
        ]
    })
}

/// Why no linking face fits when the body ends at more than one level: its planar faces
/// parallel to source `s` (the source's own excepted) lie at two or more heights along the
/// source's normal, and a one-to-one sweep has one target face. The reason [`cap`] gives, for
/// the first such face, whichever face the rings happened to reach first: with the outer loop
/// swept first, the crank arm's rings met its round end (a cylinder its seam crosses) before any
/// cap, and the refusal named that face's broken chain instead of the levels.
pub(super) fn levels(brep: &Brep, s: usize) -> Option<Message> {
    let (_, ns) = brep.faces.get(s)?.plane?;
    let tol = super::RELATIVE_TOLERANCE * brep.diagonal;
    let mut heights = brep.faces.iter().enumerate().filter(|&(f, _)| f != s).filter_map(|(f, face)| {
        let (p, n) = face.plane?;
        (dot(ns, n).abs() > 1.0 - SAME_DIRECTION).then(|| (dot(p, ns), f))
    });
    let (first, f) = heights.next()?;
    heights.any(|(h, _)| (h - first).abs() > tol).then(|| cap(brep, s, f)).flatten()
}

/// Whether the front's edges are exactly one loop of face `t`.
fn is_loop_of(brep: &Brep, t: usize, front: &[(usize, bool, usize)]) -> bool {
    let edges: BTreeSet<usize> = front.iter().map(|x| x.0).collect();
    brep.faces.get(t).is_some_and(|f| f.loops.iter().any(|l| l.iter().map(|x| x.0).collect::<BTreeSet<_>>() == edges))
}

/// Split linking face `f`'s loop into bottom (the front `run`), sides and top.
fn link(brep: &Brep, f: usize, run: &[(usize, bool)]) -> std::result::Result<Link, Message> {
    let linking = brep.faces.get(f).ok_or("face index")?;
    let tag = linking.id;
    let [lp] = linking.loops.as_slice() else {
        return Err(message![
            "linking ",
            face(tag),
            format!(" has {} boundary loops (periodic or holed linking faces are not swept)", linking.loops.len())
        ]);
    };
    let n = lp.len();
    let bottom_edges: BTreeSet<usize> = run.iter().map(|x| x.0).collect();
    let in_bottom = |k: usize| lp.get(k % n).is_some_and(|x| bottom_edges.contains(&x.0));
    let start = (0..n)
        .find(|&k| in_bottom(k) && !in_bottom(k + n - 1))
        .ok_or_else(|| message!["linking ", face(tag), ": the shared edges do not form one chain"])?;
    let len = (0..n).take_while(|&k| in_bottom(start + k)).count();
    if len != run.len() || (0..n).filter(|&k| in_bottom(k)).count() != len {
        return Err(message!["linking ", face(tag), ": the shared edges do not form one chain"]);
    }
    if n < len + 3 {
        return Err(message!["linking ", face(tag), " has no top side"]);
    }
    let at = |k: usize| lp.get(k % n).copied().ok_or_else(|| Message::from("loop index"));
    let bottom: Vec<(usize, bool)> = (0..len).map(|k| at(start + k)).collect::<std::result::Result<_, _>>()?;
    let right = at(start + len)?;
    let left = at(start + n - 1)?;
    let top: Vec<(usize, bool)> = (len + 1..n - 1).map(|k| at(start + k)).collect::<std::result::Result<_, _>>()?;
    Ok(Link { face: f, bottom, right, top, left })
}

/// Node positions while building.
struct Nodes {
    xyz: Vec<P>,
}

impl Nodes {
    fn add(&mut self, p: P) -> u32 {
        self.xyz.push(p);
        self.xyz.len() as u32 - 1
    }
    fn get(&self, i: u32) -> P {
        self.xyz.get(i as usize).copied().unwrap_or([0.0; 3])
    }
}

/// Node ids along oriented edge uses, end to end (each use's last node is the next one's first).
fn chain(edge_nodes: &[Vec<u32>], uses: &[(usize, bool)]) -> Vec<u32> {
    let mut out: Vec<u32> = Vec::new();
    for &(e, fwd) in uses {
        let mut ids = edge_nodes.get(e).cloned().unwrap_or_default();
        if !fwd {
            ids.reverse();
        }
        if !out.is_empty() && !ids.is_empty() {
            ids.remove(0);
        }
        out.extend(ids);
    }
    out
}

fn build(ctx: &Ctx, topo: &Topology, refine: u32) -> Result<Raw> {
    build_passes(ctx, topo, refine, MAX_PATH_PASSES)
}

/// [`build`] with the stage paths held to at most `passes` passes ([`stage_path`]).
pub(super) fn build_passes(ctx: &Ctx, topo: &Topology, refine: u32, passes: usize) -> Result<Raw> {
    with_chart(ctx, topo, |chart| build_on(ctx, topo, refine, chart, passes))
}

/// `f` of the source's plane: its own for a planar source (u × v along the sweep, into the
/// solid), its conformal flattening for a curved one.
fn with_chart<T>(ctx: &Ctx, topo: &Topology, f: impl FnOnce(&Source) -> Result<T>) -> Result<T> {
    let brep = ctx.brep;
    let source = brep.faces.get(topo.source).ok_or_else(|| Error::Failed("source face".into()))?;
    let (patch_points, patch_triangles) = face_patch(brep, topo.source)?;
    let patch = CurvedFace { points: &patch_points, triangles: &patch_triangles, surface: None };
    let chart = match source.plane {
        Some((s_point, s_normal)) => {
            Source::Plane(Frame::translate(s_point, scale(s_normal, -1.0)).ok_or_else(|| Error::Failed("source normal".into()))?)
        }
        None => Source::Curved(Box::new(Chart::new(&patch)?)),
    };
    f(&chart)
}

/// The sweep's nodes so far and, per source loop, the ring of nodes of every layer, layer 0 on
/// the source.
struct Layers {
    nodes: Nodes,
    /// Each B-rep edge's nodes, first to last.
    edge_nodes: Vec<Vec<u32>>,
    rings_by_layer: Vec<Vec<Vec<u32>>>,
    n_layers: usize,
    /// Per stage whose path reports something ([`PathReport`]): the stage and its report.
    reports: Vec<(usize, PathReport)>,
}

/// The centres of the sweep's layers, source to target: the centroid of each layer's ring of
/// outer-loop nodes, as [`build`] places them (`mesh.hex.detect`'s path).
pub(crate) fn path(ctx: &Ctx, topo: &Topology) -> Result<Vec<P>> {
    with_chart(ctx, topo, |chart| {
        let layers = layers(ctx, topo, 0, chart, MAX_PATH_PASSES)?;
        let outer = layers.rings_by_layer.first().map(Vec::as_slice).unwrap_or(&[]);
        Ok(outer
            .iter()
            .filter(|ring| !ring.is_empty())
            .map(|ring| scale(ring.iter().fold([0.0; 3], |c, &i| add(c, layers.nodes.get(i))), 1.0 / ring.len() as f64))
            .collect())
    })
}

/// What the sweep would make, before it is made: the source's quadrilaterals on it, the layers
/// and the hexahedra, and the centre of each layer's ring ([`path`]).
pub(crate) fn grid(ctx: &Ctx, topo: &Topology) -> Result<super::SweepGrid> {
    with_chart(ctx, topo, |chart| {
        let l = layers(ctx, topo, 0, chart, MAX_PATH_PASSES)?;
        let Section { mesh, ring0, .. } = section(ctx, topo, chart, &l)?;
        let boundary: Vec<u32> = ring0.concat();
        let mut nodes: Vec<P> = boundary.iter().map(|&i| l.nodes.get(i)).collect();
        for p in mesh.nodes.iter().skip(boundary.len()) {
            nodes.push(chart.face(*p)?);
        }
        let outer = l.rings_by_layer.first().map(Vec::as_slice).unwrap_or(&[]);
        let path = outer
            .iter()
            .filter(|ring| !ring.is_empty())
            .map(|ring| scale(ring.iter().fold([0.0; 3], |c, &i| add(c, l.nodes.get(i))), 1.0 / ring.len() as f64))
            .collect();
        let elements = mesh.quads.len() + mesh.tris.len();
        Ok(super::SweepGrid { nodes, quads: mesh.quads, triangles: mesh.tris, layers: l.n_layers, hexes: elements.saturating_mul(l.n_layers), path })
    })
}

/// The edge counts, the edge nodes, the linking faces' grids and the rings of every layer.
fn layers(ctx: &Ctx, topo: &Topology, refine: u32, chart: &Source, passes: usize) -> Result<Layers> {
    let brep = ctx.brep;
    let source = brep.faces.get(topo.source).ok_or_else(|| Error::Failed("source face".into()))?;
    // Interval assignment over the B-rep edges.
    let mut ia = Intervals::default();
    let sides: BTreeSet<usize> = topo.rings.iter().flatten().flatten().flat_map(|l| [l.right.0, l.left.0]).collect();
    let fine = f64::from(1u32 << refine.min(8));
    for e in 0..brep.edges.len() {
        let (goal, min) = super::curve_goal(ctx.field, &brep.edge_points(e, true), ctx.opts.chordal_tolerance)?;
        // A refined retry refines the cross-section only; the curvature floor holds either way.
        ctx.edge_var(&mut ia, e, if sides.contains(&e) { goal } else { goal * fine }, min);
    }
    let vars = |uses: &[(usize, bool)]| uses.iter().map(|x| x.0).collect::<Vec<_>>();
    for stages in &topo.rings {
        for ring in stages {
            for l in ring {
                ia.equal.push((vars(&l.bottom), vars(&l.top)));
                ia.equal.push((vec![l.right.0], vec![l.left.0]));
            }
        }
    }
    // The same layers on every ring: stage by stage when the rings have as many stages.
    let side_of = |stages: &Vec<Vec<Link>>, k: usize| stages.get(k).and_then(|r| r.first()).map(|l| l.right.0);
    if let Some(first) = topo.rings.first() {
        for other in topo.rings.iter().skip(1) {
            if other.len() == first.len() {
                for k in 0..first.len() {
                    if let (Some(a), Some(b)) = (side_of(first, k), side_of(other, k)) {
                        ia.equal.push((vec![a], vec![b]));
                    }
                }
            } else {
                let all = |st: &Vec<Vec<Link>>| (0..st.len()).filter_map(|k| side_of(st, k)).collect::<Vec<_>>();
                ia.equal.push((all(first), all(other)));
            }
        }
    }
    // Held to a count of layers (over the whole sweep, split over its stages): the first ring's
    // sides together take it, as an exact seed would hold them, so a seed that disagrees is
    // refused naming both.
    if let (Some(n), Some(first)) = (ctx.opts.hints.layers, topo.rings.first()) {
        if !(1..=super::MAX_LAYERS).contains(&n) {
            return Err(Error::Invalid(format!("{n} layers; a sweep has 1 to {}", super::MAX_LAYERS)));
        }
        let sides: Vec<usize> = (0..first.len()).filter_map(|k| side_of(first, k)).collect();
        if n < sides.len() {
            return Err(Error::Invalid(format!("{n} layers cannot span the sweep's {} stages: give at least {}", sides.len(), sides.len())));
        }
        let held = ia.var(n as f64, n);
        if ia.fixed.len() <= held {
            ia.fixed.resize(held + 1, None);
        }
        if let Some(slot) = ia.fixed.get_mut(held) {
            *slot = Some(format!("the sweep's {n} layers"));
        }
        ia.equal.push((sides, vec![held]));
        ia.hold_tied();
    }
    let polylines: Vec<Vec<Vec<[f64; 2]>>> = source
        .loops
        .iter()
        .map(|lp| lp.iter().map(|&(e, f)| chart.plane(&brep.edge_points(e, f))).collect::<Result<Vec<_>>>())
        .collect::<Result<_>>()?;
    let scheme = region::classify(&polylines);
    let loop_vars: Vec<Vec<usize>> = source.loops.iter().map(|lp| vars(lp)).collect();
    region::constrain(&mut ia, &loop_vars, scheme);
    // An all-quadrilateral source holds a ring node at every split midpoint: each edge even.
    if all_quad(ctx) {
        let edges: BTreeSet<usize> = loop_vars.iter().flatten().copied().collect();
        ia.multiple.extend(edges.into_iter().map(|e| (vec![e], 2)));
    }
    let counts = ia.solve()?;
    // A biased seed along the sweep carries its layers to every side edge of its stage: a
    // linking face's right side runs up as its left side runs down, and the first side of each
    // stage runs up on every ring.
    let mut ties: Vec<[(usize, bool); 2]> = Vec::new();
    for stages in &topo.rings {
        for ring in stages {
            for l in ring {
                ties.push([l.right, (l.left.0, !l.left.1)]);
            }
        }
    }
    if let Some(first) = topo.rings.first() {
        for other in topo.rings.iter().skip(1).filter(|o| o.len() == first.len()) {
            for (a, b) in first.iter().zip(other) {
                if let (Some(a), Some(b)) = (a.first(), b.first()) {
                    ties.push([a.right, b.right]);
                }
            }
        }
    }
    let carried = ctx.carried(&ties);
    // Edge nodes: B-rep vertices once, interiors on both faces of the edge.
    let mut nodes = Nodes { xyz: Vec::new() };
    let mut vertex_node: BTreeMap<u32, u32> = BTreeMap::new();
    let mut edge_nodes: Vec<Vec<u32>> = Vec::with_capacity(brep.edges.len());
    for (e, edge) in brep.edges.iter().enumerate() {
        let n = counts.get(e).copied().unwrap_or(1);
        let pts = ctx.divide_edge(e, true, n, &carried)?;
        let last = pts.len().saturating_sub(1);
        let mut ids = Vec::with_capacity(pts.len());
        for (k, p) in pts.iter().enumerate() {
            let end = if k == 0 {
                Some(edge.first())
            } else if k == last {
                Some(edge.last())
            } else {
                None
            };
            ids.push(match end {
                Some(v) => *vertex_node.entry(v).or_insert_with(|| nodes.add(brep.point(v))),
                None => nodes.add(project_to_faces(ctx, &edge.faces, *p)),
            });
        }
        edge_nodes.push(ids);
    }
    // Each stage's path: the centroid of the outer loop's section at every layer, with its
    // rotation-minimising frames.
    // Layers between a planar source and a planar target are planes, which rows may be placed in;
    // between curved ends they curve with them ([`StagePath::on_section`]).
    let planar = [topo.source, topo.target].iter().all(|&f| brep.faces.get(f).is_some_and(|f| f.plane.is_some()));
    let paths: Vec<Option<StagePath>> = topo
        .rings
        .first()
        .map(|stages| stages.iter().map(|ring| stage_path(ctx, &edge_nodes, ring, &nodes, passes, planar)).collect::<Result<Vec<_>>>())
        .transpose()?
        .unwrap_or_default();
    // Linking-face grids and the ring of every layer: rings_by_layer[loop][layer].
    let mut rings_by_layer: Vec<Vec<Vec<u32>>> = Vec::with_capacity(topo.rings.len());
    for stages in &topo.rings {
        let mut layers: Vec<Vec<u32>> = Vec::new();
        for (k, ring) in stages.iter().enumerate() {
            let n_side = ring.first().map_or(0, |l| chain(&edge_nodes, &[l.right]).len().saturating_sub(1));
            let mut rows: Vec<Vec<u32>> = vec![Vec::new(); n_side + 1];
            for l in ring {
                let grid = face_grid(ctx, &mut nodes, &edge_nodes, l, paths.get(k).and_then(Option::as_ref))?;
                if grid.len() != n_side + 1 {
                    return Err(Error::Failed(format!("linking face {} has sides of different lengths", brep.face_tag(l.face))));
                }
                // Rows run along the face's bottom traversal, which is the front's direction.
                for (row, slot) in grid.iter().zip(rows.iter_mut()) {
                    let mut r = row.clone();
                    r.pop();
                    slot.extend(r);
                }
            }
            // A later stage's rings may start elsewhere around the loop: turn them to continue the
            // previous stage's columns.
            if let (Some(prev), Some(first)) = (layers.last(), rows.first()) {
                let n = first.len();
                let turn = (0..n)
                    .find(|&o| (0..n).all(|i| first.get((i + o) % n) == prev.get(i)))
                    .ok_or_else(|| Error::Failed(format!("stage {k} of the sweep does not continue the previous stage's ring")))?;
                for r in rows.iter_mut() {
                    r.rotate_left(turn);
                }
            }
            layers.extend(rows.into_iter().enumerate().filter(|(j, _)| k == 0 || *j > 0).map(|(_, r)| r));
        }
        rings_by_layer.push(layers);
    }
    let n_layers = rings_by_layer.first().map_or(0, Vec::len).saturating_sub(1);
    if n_layers == 0 || rings_by_layer.iter().any(|l| l.len() != n_layers + 1) {
        return Err(Error::Failed("the rings have different numbers of layers".into()));
    }
    let reports = paths.iter().enumerate().filter_map(|(k, p)| p.as_ref().filter(|p| !p.report.is_clean()).map(|p| (k, p.report.clone()))).collect();
    Ok(Layers { nodes, edge_nodes, rings_by_layer, n_layers, reports })
}

/// The source's mesh ([`section`]).
struct Section {
    /// The mesh in the source's plane, its rings' nodes first.
    mesh: super::section::RegionMesh,
    /// Per source loop, its layer-0 ring of nodes and that ring in the plane.
    ring0: Vec<Vec<u32>>,
    loops2: Vec<Vec<[f64; 2]>>,
}

/// The source's mesh on the layer-0 rings, which run as the source's loops do: the shell mesher's
/// ([`super::section::shell_region`]) on the source's edges as held curves (each edge's nodes and
/// its own polyline, so a corner's turn is measured on the edge), all quadrilaterals for a
/// hex-only sweep (or hex20), quad-dominant otherwise.
fn section(ctx: &Ctx, topo: &Topology, chart: &Source, layers: &Layers) -> Result<Section> {
    let Layers { nodes, edge_nodes, rings_by_layer, .. } = layers;
    let ring0: Vec<Vec<u32>> = rings_by_layer.iter().map(|l| l.first().cloned().unwrap_or_default()).collect();
    let loops2: Vec<Vec<[f64; 2]>> =
        ring0.iter().map(|r| chart.plane(&r.iter().map(|&i| nodes.get(i)).collect::<Vec<_>>())).collect::<Result<_>>()?;
    // Each loop's sides: the first stage's linking faces' bottom edges, the way the ring runs
    // (against each face's bottom).
    let mut sides: Vec<Vec<super::section::Side>> = Vec::with_capacity(ring0.len());
    for (stages, ring) in topo.rings.iter().zip(&ring0) {
        let uses: Vec<(usize, bool)> = stages.first().into_iter().flatten().flat_map(|l| l.bottom.iter().rev().map(|&(e, fwd)| (e, !fwd))).collect();
        let mut loop_sides = Vec::with_capacity(uses.len());
        let mut ids: Vec<u32> = Vec::new();
        for &u in &uses {
            let chain_ids = chain(edge_nodes, &[u]);
            ids.extend(chain_ids.iter().take(chain_ids.len().saturating_sub(1)));
            let points: Vec<P> = chain_ids.iter().map(|&i| nodes.get(i)).collect();
            loop_sides.push(super::section::Side { nodes: chart.plane(&points)?, geometry: chart.plane(&ctx.brep.edge_points(u.0, u.1))? });
        }
        if &ids != ring {
            return Err(Error::Failed("the source's ring does not run along its edges".into()));
        }
        sides.push(loop_sides);
    }
    let mesh = super::section::shell_region(&sides, all_quad(ctx), &ctx.opts.quad)?;
    Ok(Section { mesh, ring0, loops2 })
}

/// Whether the sweep's source is all quadrilaterals: hex-only, or hex20 (there is no 15-node
/// wedge).
fn all_quad(ctx: &Ctx) -> bool {
    ctx.opts.elements == super::SweepElements::HexOnly || ctx.opts.quadratic
}

fn build_on(ctx: &Ctx, topo: &Topology, refine: u32, chart: &Source, passes: usize) -> Result<Raw> {
    let brep = ctx.brep;
    let built = layers(ctx, topo, refine, chart, passes)?;
    let Section { mesh, ring0, loops2 } = section(ctx, topo, chart, &built)?;
    let Layers { mut nodes, rings_by_layer, n_layers, reports, .. } = built;
    let n_boundary = ring0.iter().map(Vec::len).sum::<usize>();
    let interior2: Vec<[f64; 2]> = mesh.nodes.iter().skip(n_boundary).copied().collect();
    let count = (mesh.quads.len() + mesh.tris.len()).saturating_mul(n_layers);
    if count > ctx.opts.max_elements {
        return Err(Error::Limit(format!("the mesh would have {count} elements; the limit is {}", ctx.opts.max_elements)));
    }
    let work = (interior2.len() as u64).saturating_mul(n_boundary as u64).saturating_mul(n_layers as u64);
    if work > MAX_CORRECTION_WORK {
        return Err(Error::Limit(format!("placing the sweep's interior nodes would take {work} steps; the limit is {MAX_CORRECTION_WORK}")));
    }
    let s_ring: Vec<[f64; 2]> = loops2.concat();
    // Interior nodes, layer by layer. The residual weights depend only on the source plane.
    let weights: Vec<Vec<(usize, f64)>> = interior2.iter().map(|p| shepard_weights(*p, &s_ring)).collect();
    // A curved source: each interior node follows the ring's layers (see [`Paths`]).
    let curved_paths = match chart {
        Source::Curved(_) => Some(Paths::new(ctx, topo, chart, &interior2, &weights, &rings_by_layer, &nodes, n_layers)?),
        Source::Plane(_) => None,
    };
    let mut layer_nodes: Vec<Vec<u32>> = Vec::with_capacity(n_layers + 1);
    for j in 0..=n_layers {
        let ring: Vec<u32> = rings_by_layer.iter().flat_map(|l| l.get(j).cloned().unwrap_or_default()).collect();
        if ring.len() != n_boundary {
            return Err(Error::Failed(format!("layer {j}'s ring has {} nodes, the source's {n_boundary}", ring.len())));
        }
        let mut ids = ring.clone();
        if j == 0 {
            for p in &interior2 {
                let y = chart.face(*p)?;
                let y = if matches!(chart, Source::Curved(_)) { project_to_face(ctx, topo.source, y).unwrap_or(y) } else { y };
                ids.push(nodes.add(y));
            }
        } else if let Some(curved) = curved_paths.as_ref() {
            for (k, w) in weights.iter().enumerate() {
                let y = curved.at(k, j, w, n_layers);
                let y = if j == n_layers { project_to_face(ctx, topo.target, y).unwrap_or(y) } else { y };
                ids.push(nodes.add(y));
            }
        } else {
            let x: Vec<P> = ring.iter().map(|&i| nodes.get(i)).collect();
            let map = Affine::fit(&s_ring, &x)?;
            let residual: Vec<P> = s_ring.iter().zip(&x).map(|(s, xi)| sub(*xi, map.at(*s))).collect();
            for (p, w) in interior2.iter().zip(&weights) {
                let correction = w.iter().fold([0.0; 3], |acc, &(k, wk)| add(acc, scale(residual.get(k).copied().unwrap_or([0.0; 3]), wk)));
                let mut y = add(map.at(*p), correction);
                if j == n_layers {
                    y = project_to_face(ctx, topo.target, y).unwrap_or(y);
                }
                ids.push(nodes.add(y));
            }
        }
        layer_nodes.push(ids);
    }
    let mut hexes = Vec::with_capacity(mesh.quads.len() * n_layers);
    let mut others = Vec::with_capacity(mesh.tris.len() * n_layers);
    for w in layer_nodes.windows(2) {
        let (lo, hi) = (&w[0], &w[1]);
        for quad in &mesh.quads {
            let b = quad.map(|v| lo.get(v as usize).copied().unwrap_or(0));
            let t = quad.map(|v| hi.get(v as usize).copied().unwrap_or(0));
            hexes.push([b[0], b[1], b[2], b[3], t[0], t[1], t[2], t[3]]);
        }
        // A triangle sweeps into wedges, as a quadrilateral into hexahedra.
        for tri in &mesh.tris {
            let b = tri.map(|v| lo.get(v as usize).copied().unwrap_or(0));
            let t = tri.map(|v| hi.get(v as usize).copied().unwrap_or(0));
            others.push((ElementKind::Wedge6, vec![b[0], b[1], b[2], t[0], t[1], t[2]]));
        }
    }
    let stages: usize = topo.rings.first().map_or(0, Vec::len);
    let description = crate::message![format!(
        "swept from face {} to face {} through {stages} stage{} of linking faces: {n_layers} layers of {} source quadrilaterals and {} triangles",
        brep.face_tag(topo.source),
        brep.face_tag(topo.target),
        if stages == 1 { "" } else { "s" },
        mesh.quads.len(),
        mesh.tris.len(),
    )];
    // A path that stopped before it settled says so: the mesh is valid, its layers may lean.
    let description = reports.iter().fold(description, |mut d, (k, report)| {
        if let Some((passes, moved)) = report.unsettled {
            d = d.then(message![
                format!("; stage {k}'s path stopped unsettled after {passes} passes, its centres still moving by "),
                crate::message::length(moved)
            ]);
        }
        if !report.sectionless.is_empty() {
            d = d.then(message![format!(
                "; stage {k}'s {} {} {} no closed section, so {} not its centroid",
                if report.sectionless.len() == 1 { "layer" } else { "layers" },
                layer_ranges(&report.sectionless),
                if report.sectionless.len() == 1 { "has" } else { "have" },
                if report.sectionless.len() == 1 { "its centre is" } else { "their centres are" }
            )]);
        }
        d
    });
    // General sweeps keep the least-squares placement. The loft corpus case gains
    // less than 0.001 in minimum scaled Jacobian for about three times the hex time.
    Ok(Raw { nodes: nodes.xyz, hexes, others, description, optimize_volume: false, edge_mids: std::collections::HashMap::new() })
}

/// Ascending layer numbers as ranges: `1–3, 7`.
fn layer_ranges(layers: &[usize]) -> String {
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for &j in layers {
        match runs.last_mut() {
            Some((_, end)) if *end + 1 == j => *end = j,
            _ => runs.push((j, j)),
        }
    }
    let each: Vec<String> = runs.iter().map(|&(a, b)| if a == b { a.to_string() } else { format!("{a}–{b}") }).collect();
    each.join(", ")
}

/// The arc length along `points` at each point, from 0 at the first.
fn arc_lengths(points: &[P]) -> Vec<f64> {
    let mut acc = Vec::with_capacity(points.len().max(1));
    acc.push(0.0);
    for w in points.windows(2) {
        acc.push(acc.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
    }
    acc
}

/// The length-weighted centroid of the polylines of oriented edge uses `uses` (a closed loop of
/// B-rep edges, on their geometry): independent of how the edges are divided, so a graded seed on
/// a cap edge does not move it.
fn loop_centroid(brep: &Brep, uses: &[(usize, bool)]) -> Option<P> {
    let (mut sum, mut length) = ([0.0; 3], 0.0);
    for &(e, forward) in uses {
        for w in brep.edge_points(e, forward).windows(2) {
            let l = dist(w[0], w[1]);
            sum = add(sum, scale(add(w[0], w[1]), 0.5 * l));
            length += l;
        }
    }
    (length > 0.0 && length.is_finite()).then(|| scale(sum, 1.0 / length))
}

/// A stage's path: through the centroid of its section at every layer, whatever its linking
/// faces and wherever their sides lie round the section.
///
/// The ends are the centroids of the ring's bottom and top loops ([`loop_centroid`]). Inside,
/// layer `j`'s centre is the centroid of the ring's linking faces cut ([`section_cut`]) by the
/// plane through the mean of the layer's side nodes, across the path; the cut is followed from the
/// first side's node, on the wall. The path starts as the chord between the end centroids at the
/// sides' arc-length fractions and is cut again across each pass's path until no centre moves by
/// more than the chordal tolerance (a bend's chord settles onto its centre line), at most
/// `passes` times ([`MAX_PATH_PASSES`]); a path that has not settled by then is kept and reported. A layer
/// whose plane gives no closed section keeps its previous centre.
///
/// A linking face's row is placed on the layer's cut ([`StagePath::on_section`]) where both its
/// ends (the side nodes) lie in the cut's plane, so the layer stays in it: on a band, whose one
/// side's node the plane passes through, and on faces between sides at one height. Elsewhere the
/// row is projected onto the face, as its ends need not be in the plane; so are all rows of a
/// sweep with a curved source or target (`planar` false), whose layers curve with it.
fn stage_path(ctx: &Ctx, edge_nodes: &[Vec<u32>], ring: &[Link], nodes: &Nodes, passes: usize, planar: bool) -> Result<Option<StagePath>> {
    let brep = ctx.brep;
    let sides: Vec<Vec<P>> = ring.iter().map(|l| chain(edge_nodes, &[l.right]).iter().map(|&v| nodes.get(v)).collect()).collect();
    let Some(n) = sides.first().map(Vec::len) else { return Ok(None) };
    if n < 3 || sides.iter().any(|s| s.len() != n) {
        return Ok(None);
    }
    // The plane's point at each layer, and the arc-length fractions along them.
    let mid: Vec<P> = (0..n)
        .map(|j| scale(sides.iter().fold([0.0; 3], |acc, s| add(acc, s.get(j).copied().unwrap_or([0.0; 3]))), 1.0 / sides.len() as f64))
        .collect();
    let acc = arc_lengths(&mid);
    let total = acc.last().copied().unwrap_or(0.0);
    if !(total > 0.0 && total.is_finite()) {
        return Ok(None);
    }
    let bottom: Vec<(usize, bool)> = ring.iter().flat_map(|l| l.bottom.iter().copied()).collect();
    let top: Vec<(usize, bool)> = ring.iter().flat_map(|l| l.top.iter().copied()).collect();
    let (Some(c0), Some(c1)) = (loop_centroid(brep, &bottom), loop_centroid(brep, &top)) else { return Ok(None) };
    let mut a: Vec<P> = acc.iter().map(|&s| add(scale(c0, 1.0 - s / total), scale(c1, s / total))).collect();
    let triangles: Vec<u32> = ring.iter().filter_map(|l| brep.faces.get(l.face)).flat_map(|f| f.triangles.iter().copied()).collect();
    let tolerance = ctx.opts.chordal_tolerance.max(super::brep::RELATIVE_EPS * brep.diagonal);
    // Each pass tests every linking triangle against every inner layer's plane.
    let per_pass = (triangles.len() as u64).saturating_mul(n.saturating_sub(2) as u64);
    if per_pass > MAX_SECTION_WORK {
        return Err(Error::Limit(format!("cutting the sweep's sections would take {per_pass} steps a pass; the limit is {MAX_SECTION_WORK}")));
    }
    // Within the work budget; a path the budget stops is reported as unsettled.
    let passes = passes.min(usize::try_from(MAX_SECTION_WORK / per_pass.max(1)).unwrap_or(usize::MAX));
    let mut cuts: Vec<Option<Cut>> = vec![None; n];
    let mut report = PathReport::default();
    for pass in 1..=passes {
        fieldcraft_model::progress::check()?;
        let previous = a.clone();
        let mut moved: f64 = 0.0;
        let mut sectionless = Vec::new();
        for j in 1..n - 1 {
            let (Some(&before), Some(&after), Some(&on), Some(start)) =
                (previous.get(j - 1), previous.get(j + 1), mid.get(j), sides.first().and_then(|s| s.get(j)).copied())
            else {
                continue;
            };
            let (Some(slot), Some(at)) = (a.get_mut(j), cuts.get_mut(j)) else { continue };
            match unit(sub(after, before)).and_then(|normal| Some((normal, section_cut(brep, &triangles, on, normal, start)?))) {
                Some((normal, (c, cut))) => {
                    moved = moved.max(dist(c, *slot));
                    *slot = c;
                    *at = Some(Cut { point: on, normal, segments: cut });
                }
                // No section: the layer keeps its previous centre (on the first pass, the chord's
                // point), which is no centroid, and it is reported.
                None => {
                    sectionless.push(j);
                    *at = None;
                }
            }
        }
        report.sectionless = sectionless;
        // A pass that moves no centre cuts the same planes as the next would.
        if moved <= tolerance {
            report.unsettled = None;
            break;
        }
        report.unsettled = Some((pass, moved));
    }
    let faces = ring.iter().map(|l| l.face).collect();
    let sections = planar.then_some(Sections { faces, cuts, tolerance });
    Ok(StagePath::through(a).map(|path| StagePath { sections, report, ..path }))
}

/// The cut of `triangles` (of the body's tessellation) by the plane through `on` with unit normal
/// `normal`, as segments, and its length-weighted centroid: the cut's piece through the segment
/// nearest `start`, followed from triangle to triangle across the edges the cut crosses, so another
/// piece of the faces across the same plane (the far leg of a U bend, a contour past a ridge) does
/// not pull it. `None` when the plane misses the triangles or the piece is not closed: where it
/// runs off the faces (the layers of a sweep between curved faces are no planes, and a plane
/// through one meets the sides in separate pieces), it is no section of the ring.
fn section_cut(brep: &Brep, triangles: &[u32], on: P, normal: P, start: P) -> Option<(P, Vec<(P, P)>)> {
    let points = brep.surface.points();
    let (all, neighbors) = (brep.surface.triangles(), brep.surface.neighbors());
    // Each cut triangle's segment and the edges (0 ab, 1 bc, 2 ca) it crosses, by triangle.
    let mut segments: BTreeMap<u32, ((P, P), [usize; 2])> = BTreeMap::new();
    for &t in triangles {
        let corners = all.get(t as usize)?.map(|v| points.get(v as usize).copied());
        let [Some(a), Some(b), Some(c)] = corners else { return None };
        let p = [a, b, c];
        let h = p.map(|x| dot(sub(x, on), normal));
        if h.iter().all(|&x| x >= 0.0) || h.iter().all(|&x| x < 0.0) {
            continue;
        }
        let crossed: Vec<usize> = (0..3).filter(|&e| (h[e] >= 0.0) != (h[(e + 1) % 3] >= 0.0)).collect();
        let end = |e: usize| add(p[e], scale(sub(p[(e + 1) % 3], p[e]), h[e] / (h[e] - h[(e + 1) % 3])));
        if let [e0, e1] = crossed[..] {
            segments.insert(t, ((end(e0), end(e1)), [e0, e1]));
        }
    }
    // The piece through the cut segment nearest `start`, walked across the edges the cut crosses
    // (a neighbour cut elsewhere, past a ridge, is another piece).
    let near = |&(p, q): &(P, P)| dist(crate::tet::geometry::closest_on_segment(start, p, q), start);
    let first = segments.iter().map(|(&t, (s, _))| (near(s), t)).min_by(|x, y| x.0.total_cmp(&y.0)).map(|x| x.1)?;
    let mut seen = BTreeSet::from([first]);
    let mut stack = vec![first];
    let (mut sum, mut length, mut cut) = ([0.0; 3], 0.0, Vec::new());
    while let Some(t) = stack.pop() {
        let Some(&((p, q), crossed)) = segments.get(&t) else { continue };
        cut.push((p, q));
        let w = dist(p, q);
        sum = add(sum, scale(add(p, q), 0.5 * w));
        length += w;
        for e in crossed {
            // The cut leaves the faces here: it is no section round the ring.
            let o = *neighbors.get(t as usize)?.get(e)?;
            if !segments.contains_key(&o) {
                return None;
            }
            if seen.insert(o) {
                stack.push(o);
            }
        }
    }
    (length > 0.0 && length.is_finite()).then(|| (scale(sum, 1.0 / length), cut))
}

/// The transfinite grid of a linking face projected onto it: `grid[j][i]`, `i` along the bottom
/// as the front runs, `j` from bottom to top.
fn face_grid(ctx: &Ctx, nodes: &mut Nodes, edge_nodes: &[Vec<u32>], l: &Link, path: Option<&StagePath>) -> Result<Vec<Vec<u32>>> {
    // The face traverses bottom → right → top → left; the front runs against its bottom.
    let mut bottom = chain(edge_nodes, &l.bottom);
    bottom.reverse();
    let mut right = chain(edge_nodes, &[l.left]);
    right.reverse();
    let top = chain(edge_nodes, &l.top);
    let left = chain(edge_nodes, &[l.right]);
    let pts = |ids: &[u32]| ids.iter().map(|&i| nodes.get(i)).collect::<Vec<P>>();
    let grid = transfinite_grid(&pts(&bottom), &pts(&right), &pts(&top), &pts(&left))
        .map_err(|e| Error::Failed(format!("linking face {}: {e}", ctx.brep.face_tag(l.face))))?;
    let (nu, nv) = (bottom.len().saturating_sub(1), right.len().saturating_sub(1));
    // The bottom row's arc-length fractions.
    let fractions: Vec<f64> = {
        let acc = arc_lengths(&pts(&bottom));
        let total = acc.last().copied().unwrap_or(0.0);
        acc.iter().map(|&a| if total > 0.0 { a / total } else { 0.0 }).collect()
    };
    let mut out = Vec::with_capacity(nv + 1);
    for j in 0..=nv {
        let mut row = Vec::with_capacity(nu + 1);
        for i in 0..=nu {
            let id = if j == 0 {
                bottom.get(i).copied()
            } else if j == nv {
                top.get(i).copied()
            } else if i == 0 {
                left.get(j).copied()
            } else if i == nu {
                right.get(j).copied()
            } else {
                let tfi = grid.get(j * (nu + 1) + i).copied().unwrap_or([0.0; 3]);
                // Along a path: the bottom row's node carried to layer j, the misfit at the
                // row's two sides spread along it; else the transfinite grid's.
                let p = match path {
                    Some(path) => {
                        let at = |ids: &[u32], k: usize| ids.get(k).map(|&v| nodes.get(v)).unwrap_or([0.0; 3]);
                        let (b0, bn) = (at(&bottom, 0), at(&bottom, nu));
                        let miss_l = sub(at(&left, j), path.carry(0, j, b0));
                        let miss_r = sub(at(&right, j), path.carry(0, j, bn));
                        let u = fractions.get(i).copied().unwrap_or(0.0);
                        add(path.carry(0, j, at(&bottom, i)), add(scale(miss_l, 1.0 - u), scale(miss_r, u)))
                    }
                    None => tfi,
                };
                // Onto the layer's cut first where the row's ends are in its plane, so the row stays
                // in it.
                let end = |ids: &[u32]| ids.get(j).map(|&v| nodes.get(v)).unwrap_or([0.0; 3]);
                let ends = [end(&left), end(&right)];
                let p = path.and_then(|path| path.on_section(l.face, j, ends, p)).unwrap_or(p);
                Some(nodes.add(project_to_face(ctx, l.face, p).unwrap_or(p)))
            };
            row.push(id.ok_or_else(|| Error::Failed("grid side".into()))?);
        }
        out.push(row);
    }
    Ok(out)
}

/// A layer's section ([`section_cut`]): its plane and its segments.
#[derive(Clone)]
struct Cut {
    point: P,
    normal: P,
    segments: Vec<(P, P)>,
}

/// A stage path's sections: the outer ring's faces, each layer's section (none where the plane gave
/// no closed one) and the tolerance within which a point is in a section's plane.
struct Sections {
    faces: Vec<usize>,
    cuts: Vec<Option<Cut>>,
    tolerance: f64,
}

/// A stage's path through its layers and the rigid motions along it: the centre `a[j]` of the
/// outer loop's section at layer `j` ([`stage_path`]), its tangents (central differences inside; at the ends, the
/// next tangent reflected in the end chord, exact on a circular arc), and its
/// rotation-minimising frames by the double reflection method (Wang, Jüttler, Zheng and Liu,
/// *Computation of rotation minimizing frames*, ACM Transactions on Graphics 27(1):2, 2008).
/// A point of the stage's bottom section is carried to layer `j` by the frame's rotation about
/// the path: a section that does not change along the path keeps its shape in every layer, where
/// a blend of the stage's bottom and top (the transfinite grid) shears it round a bend.
struct StagePath {
    a: Vec<P>,
    /// Per layer, the rotation from the bottom's frame to the layer's, as its rows.
    rot: Vec<[P; 3]>,
    /// The sections the centres are the centroids of ([`stage_path`]): where the outer ring's rows
    /// are placed ([`StagePath::on_section`]). The other loops' faces (a tube's inner wall) are
    /// carried along the path and projected as any other.
    sections: Option<Sections>,
    /// What is wrong with the path, if anything ([`stage_path`]).
    report: PathReport,
}

/// What a stage's path ([`stage_path`]) reports: where its centres are not what it claims.
#[derive(Debug, Clone, Default, PartialEq)]
struct PathReport {
    /// When the path stopped at its pass cap ([`MAX_PATH_PASSES`]) before settling: the passes and
    /// how far a centre still moved in the last one.
    unsettled: Option<(usize, f64)>,
    /// The layers whose plane gave no closed section in the last pass: their centres are the
    /// previous pass's, on the first pass the chord's point between the stage's ends.
    sectionless: Vec<usize>,
}

impl PathReport {
    fn is_clean(&self) -> bool {
        self.unsettled.is_none() && self.sectionless.is_empty()
    }
}

impl StagePath {
    /// The path through the centres `a` (one per layer) and its frames; `None` with fewer than three
    /// layers' points or where the path stops (two equal points, a zero tangent).
    fn through(a: Vec<P>) -> Option<StagePath> {
        let n = a.len();
        if n < 3 {
            return None;
        }
        let reflect = |v: P, d: P| sub(scale(d, 2.0 * dot(v, d)), v);
        let mut t: Vec<P> = Vec::with_capacity(n);
        for j in 0..n {
            let prev = if j == 0 { 0 } else { j - 1 };
            let next = (j + 1).min(n - 1);
            t.push(unit(sub(*a.get(next)?, *a.get(prev)?))?);
        }
        // The ends: the next tangent reflected in the end chord.
        let first = reflect(*t.get(1)?, unit(sub(*a.get(1)?, *a.first()?))?);
        let last = reflect(*t.get(n - 2)?, unit(sub(*a.get(n - 1)?, *a.get(n - 2)?))?);
        t[0] = unit(first)?;
        t[n - 1] = unit(last)?;
        // The first frame: any direction across the first tangent.
        let t0 = t[0];
        let axis = if t0[0].abs() <= t0[1].abs() && t0[0].abs() <= t0[2].abs() {
            [1.0, 0.0, 0.0]
        } else if t0[1].abs() <= t0[2].abs() {
            [0.0, 1.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let mut r: Vec<P> = vec![unit(sub(axis, scale(t0, dot(axis, t0))))?];
        for j in 0..n - 1 {
            let (ri, ti, tn) = (r[j], t[j], t[j + 1]);
            let v1 = sub(a[j + 1], a[j]);
            let c1 = dot(v1, v1);
            if !(c1 > 0.0) {
                return None;
            }
            let rl = sub(ri, scale(v1, 2.0 * dot(v1, ri) / c1));
            let tl = sub(ti, scale(v1, 2.0 * dot(v1, ti) / c1));
            let v2 = sub(tn, tl);
            let c2 = dot(v2, v2);
            let rn = if c2 > 0.0 { sub(rl, scale(v2, 2.0 * dot(v2, rl) / c2)) } else { rl };
            r.push(unit(rn)?);
        }
        let frame = |j: usize| -> [P; 3] {
            let (tj, rj) = (t[j], r[j]);
            [tj, rj, crate::vec3::cross(tj, rj)]
        };
        let f0 = frame(0);
        // R = F_j F_0^T, the frames as columns: R v = Σ_k F_j[k] (F_0[k] · v).
        let rot = (0..n)
            .map(|j| {
                let fj = frame(j);
                std::array::from_fn(|row| std::array::from_fn(|col| (0..3).map(|k| fj[k][row] * f0[k][col]).sum::<f64>()))
            })
            .collect();
        Some(StagePath { a, rot, sections: None, report: PathReport::default() })
    }

    /// The point of layer `j`'s cut nearest `p`, for a row of the ring's face `f` whose ends
    /// `ends` lie in the cut's plane (within the chordal tolerance); `None` otherwise.
    fn on_section(&self, f: usize, j: usize, ends: [P; 2], p: P) -> Option<P> {
        let Sections { faces, cuts, tolerance } = self.sections.as_ref()?;
        let section = cuts.get(j)?.as_ref()?;
        let in_plane = |x: P| dot(sub(x, section.point), section.normal).abs() <= *tolerance;
        if !faces.contains(&f) || !ends.into_iter().all(in_plane) {
            return None;
        }
        section
            .segments
            .iter()
            .map(|&(a, b)| {
                let q = crate::tet::geometry::closest_on_segment(p, a, b);
                (dist(q, p), q)
            })
            .min_by(|x, y| x.0.total_cmp(&y.0))
            .map(|x| x.1)
    }

    /// Point `p` of layer `from`'s section carried rigidly to layer `to`.
    fn carry(&self, from: usize, to: usize, p: P) -> P {
        let (Some(&af), Some(&at), Some(rf), Some(rt)) = (self.a.get(from), self.a.get(to), self.rot.get(from), self.rot.get(to)) else { return p };
        // Back to the bottom's frame (the transpose), then on to layer `to`.
        let d = sub(p, af);
        let back: P = std::array::from_fn(|col| (0..3).map(|row| rf[row][col] * d[row]).sum::<f64>());
        let on: P = std::array::from_fn(|row| dot(rt[row], back));
        add(at, on)
    }
}

/// `x ≈ c + M s`: the least-squares affine map from the source plane into space.
struct Affine {
    c: P,
    m: [P; 2],
}

impl Affine {
    fn fit(s: &[[f64; 2]], x: &[P]) -> Result<Affine> {
        if s.len() != x.len() || s.len() < 3 {
            return Err(Error::Failed("a sweep layer needs at least three ring nodes".into()));
        }
        // Normal equations of [1, s_u, s_v], centred for conditioning.
        let n = s.len() as f64;
        let (mu, mv) = (s.iter().map(|p| p[0]).sum::<f64>() / n, s.iter().map(|p| p[1]).sum::<f64>() / n);
        let (mut suu, mut suv, mut svv) = (0.0, 0.0, 0.0);
        let (mut xu, mut xv, mut xm) = ([0.0; 3], [0.0; 3], [0.0; 3]);
        for (p, xi) in s.iter().zip(x) {
            let (u, v) = (p[0] - mu, p[1] - mv);
            suu += u * u;
            suv += u * v;
            svv += v * v;
            xu = add(xu, scale(*xi, u));
            xv = add(xv, scale(*xi, v));
            xm = add(xm, scale(*xi, 1.0 / n));
        }
        let det = suu * svv - suv * suv;
        if !(det > MIN_DET * suu * svv) {
            return Err(Error::Failed("the source ring is collinear; the sweep's layers cannot be mapped".into()));
        }
        let mu_vec = scale(sub(scale(xu, svv), scale(xv, suv)), 1.0 / det);
        let mv_vec = scale(sub(scale(xv, suu), scale(xu, suv)), 1.0 / det);
        let c = sub(xm, add(scale(mu_vec, mu), scale(mv_vec, mv)));
        Ok(Affine { c, m: [mu_vec, mv_vec] })
    }

    fn at(&self, s: [f64; 2]) -> P {
        add(self.c, add(scale(self.m[0], s[0]), scale(self.m[1], s[1])))
    }
}

/// Inverse-distance (Shepard, power 4) weights of the ring nodes at `p`, normalized: the
/// residual correction at `p` is their weighted sum of the ring's residuals.
pub(super) fn shepard_weights(p: [f64; 2], ring: &[[f64; 2]]) -> Vec<(usize, f64)> {
    let mut w: Vec<(usize, f64)> = Vec::with_capacity(ring.len());
    for (k, s) in ring.iter().enumerate() {
        let d2 = (p[0] - s[0]).powi(2) + (p[1] - s[1]).powi(2);
        if d2 == 0.0 {
            return vec![(k, 1.0)];
        }
        w.push((k, 1.0 / (d2 * d2)));
    }
    let sum: f64 = w.iter().map(|x| x.1).sum();
    if sum > 0.0 {
        for x in &mut w {
            x.1 /= sum;
        }
    }
    w
}

/// The plane a sweep's source is meshed in.
enum Source<'a> {
    /// A planar source's own frame.
    Plane(Frame),
    /// A curved source's conformal flattening, mirrored so that counterclockwise in the plane
    /// turns about the inward normal, as a planar source's frame does.
    Curved(Box<Chart<'a>>),
}

impl Source<'_> {
    fn plane(&self, points: &[P]) -> Result<Vec<[f64; 2]>> {
        match self {
            Source::Plane(f) => Ok(points.iter().map(|p| f.coords(*p).0).collect()),
            Source::Curved(c) => Ok(c.to_plane(points)?.into_iter().map(|q| [q[0], -q[1]]).collect()),
        }
    }

    /// The point of the source at `q` (on its tessellation for a curved source).
    fn face(&self, q: [f64; 2]) -> Result<P> {
        match self {
            Source::Plane(f) => Ok(f.point(q, 0.0)),
            Source::Curved(c) => Ok(c.to_face([q[0], -q[1]])?.0),
        }
    }
}

/// The source face's own tessellation: its points renumbered from 0 in first use, and its
/// triangles.
fn face_patch(brep: &Brep, f: usize) -> Result<(Vec<P>, Vec<[u32; 3]>)> {
    let face = brep.faces.get(f).ok_or_else(|| Error::Failed("source face".into()))?;
    let (points, triangles) = (brep.surface.points(), brep.surface.triangles());
    let mut local: BTreeMap<u32, u32> = BTreeMap::new();
    let mut out_points = Vec::new();
    let mut out = Vec::with_capacity(face.triangles.len());
    for &t in &face.triangles {
        let tri = triangles.get(t as usize).ok_or_else(|| Error::Failed("source triangle".into()))?;
        let mut ids = [0u32; 3];
        for (k, &v) in tri.iter().enumerate() {
            ids[k] = match local.get(&v) {
                Some(&l) => l,
                None => {
                    out_points.push(*points.get(v as usize).ok_or_else(|| Error::Failed("source point".into()))?);
                    let l = out_points.len() as u32 - 1;
                    local.insert(v, l);
                    l
                }
            };
        }
        out.push(ids);
    }
    Ok((out_points, out))
}

/// Interior node paths of a sweep from a curved source, where no affine map of the plane
/// carries the source ring onto the layers. Each interior node `p` of the source goes to its
/// image on the target, `q`: `p` moved by the inverse-distance weighted (Shepard) mean of the
/// ring's source-to-target displacements and projected onto the target. Layer `j` puts it at
/// the weighted mean of the ring nodes' arc-length fractions along their side edges, on the
/// straight path from `p` to `q`, plus the weighted mean of the ring's departures from their own
/// straight paths (the boundary-residual correction of Knupp 1998 on straight paths in place of
/// an affine map).
struct Paths {
    /// Per interior node: its source point and its target point.
    ends: Vec<(P, P)>,
    /// Per ring node: its arc-length fraction at each layer, and its departure from its straight
    /// path there.
    fraction: Vec<Vec<f64>>,
    residual: Vec<Vec<P>>,
}

impl Paths {
    #[allow(clippy::too_many_arguments)]
    fn new(
        ctx: &Ctx,
        topo: &Topology,
        chart: &Source,
        interior: &[[f64; 2]],
        weights: &[Vec<(usize, f64)>],
        rings_by_layer: &[Vec<Vec<u32>>],
        nodes: &Nodes,
        n_layers: usize,
    ) -> Result<Paths> {
        // Ring columns: per boundary node of the source, its node at every layer.
        let n_ring: usize = rings_by_layer.iter().map(|l| l.first().map_or(0, Vec::len)).sum();
        let mut columns: Vec<Vec<P>> = vec![Vec::with_capacity(n_layers + 1); n_ring];
        for j in 0..=n_layers {
            let ring: Vec<u32> = rings_by_layer.iter().flat_map(|l| l.get(j).cloned().unwrap_or_default()).collect();
            if ring.len() != n_ring {
                return Err(Error::Failed(format!("layer {j}'s ring has {} nodes, the source's {n_ring}", ring.len())));
            }
            for (c, &i) in columns.iter_mut().zip(&ring) {
                c.push(nodes.get(i));
            }
        }
        let mut fraction = Vec::with_capacity(n_ring);
        let mut residual = Vec::with_capacity(n_ring);
        for c in &columns {
            let mut run = vec![0.0; c.len()];
            for j in 1..c.len() {
                run[j] = run[j - 1] + dist(c[j - 1], c[j]);
            }
            let total = run.last().copied().unwrap_or(0.0);
            let t: Vec<f64> = run.iter().map(|r| if total > 0.0 { r / total } else { 0.0 }).collect();
            let (a, b) = (c.first().copied().unwrap_or([0.0; 3]), c.last().copied().unwrap_or([0.0; 3]));
            residual.push(c.iter().zip(&t).map(|(x, &tj)| sub(*x, lerp(a, b, tj))).collect());
            fraction.push(t);
        }
        let mut ends = Vec::with_capacity(interior.len());
        for (p2, w) in interior.iter().zip(weights) {
            let p = chart.face(*p2)?;
            let p = project_to_face(ctx, topo.source, p).unwrap_or(p);
            let shift = w.iter().fold([0.0; 3], |acc, &(k, wk)| {
                let c = columns.get(k);
                let d = match (c.and_then(|c| c.first()), c.and_then(|c| c.last())) {
                    (Some(a), Some(b)) => sub(*b, *a),
                    _ => [0.0; 3],
                };
                add(acc, scale(d, wk))
            });
            let guess = add(p, shift);
            ends.push((p, project_to_face(ctx, topo.target, guess).unwrap_or(guess)));
        }
        Ok(Paths { ends, fraction, residual })
    }

    /// Interior node `k` at layer `j` of `n`, with its ring weights `w`.
    fn at(&self, k: usize, j: usize, w: &[(usize, f64)], n: usize) -> P {
        let Some(&(p, q)) = self.ends.get(k) else { return [0.0; 3] };
        if j >= n {
            return q;
        }
        let t: f64 = w.iter().map(|&(r, wr)| wr * self.fraction.get(r).and_then(|f| f.get(j)).copied().unwrap_or(0.0)).sum();
        let correction =
            w.iter().fold([0.0; 3], |acc, &(r, wr)| add(acc, scale(self.residual.get(r).and_then(|x| x.get(j)).copied().unwrap_or([0.0; 3]), wr)));
        add(lerp(p, q, t), correction)
    }
}

#[cfg(test)]
mod tests {
    use super::super::geom::Surface;
    use super::super::geom::TriangleTree;
    use super::*;
    use crate::hex::HexOptions;
    use crate::size::UniformSize;
    use crate::surface::{BoundarySurface, SurfaceOptions};
    use crate::tet::geometry::sin_cos;
    use crate::vec3::{cross, det, norm};

    /// A sector of a spherical shell (radii 20 and 24, longitude 0 to 60°, latitude ±30°): two
    /// sphere patches (tags 0 inner, 1 outer), two cones (2, 3) and two planes through the axis
    /// (4, 5), every face a structured grid of `n × n` cells.
    fn shell_sector(n: usize) -> (BoundarySurface, Vec<Option<Surface>>) {
        let (ri, ro) = (20.0, 24.0);
        let at = |r: f64, lon: f64, lat: f64| {
            let (so, co) = sin_cos(lon.to_radians());
            let (sa, ca) = sin_cos(lat.to_radians());
            [r * ca * co, r * ca * so, r * sa]
        };
        let mut pts: Vec<P> = Vec::new();
        let mut tris = Vec::new();
        let mut tags = Vec::new();
        // A face f(s, t), s and t in [0, 1], turned so its normal points `outward(p)`.
        let mut face = |f: &dyn Fn(f64, f64) -> P, outward: &dyn Fn(P) -> P, tag: u32| {
            let base = pts.len() as u32;
            for j in 0..=n {
                for i in 0..=n {
                    pts.push(f(i as f64 / n as f64, j as f64 / n as f64));
                }
            }
            let id = |i: usize, j: usize| base + (j * (n + 1) + i) as u32;
            for j in 0..n {
                for i in 0..n {
                    let q = [id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)];
                    let p = |k: u32| pts[k as usize];
                    let c = scale(add(add(p(q[0]), p(q[1])), add(p(q[2]), p(q[3]))), 0.25);
                    let n0 = cross(sub(p(q[1]), p(q[0])), sub(p(q[2]), p(q[0])));
                    let q = if dot(n0, outward(c)) < 0.0 { [q[0], q[3], q[2], q[1]] } else { q };
                    tris.push([q[0], q[1], q[2]]);
                    tris.push([q[0], q[2], q[3]]);
                    tags.extend([tag, tag]);
                }
            }
        };
        let (lon, lat) = (|s: f64| 60.0 * s, |t: f64| -30.0 + 60.0 * t);
        let radius = |s: f64| ri + (ro - ri) * s;
        face(&|s, t| at(ri, lon(s), lat(t)), &|p| scale(p, -1.0), 0);
        face(&|s, t| at(ro, lon(s), lat(t)), &|p| p, 1);
        face(&|s, t| at(radius(t), lon(s), -30.0), &|_| [0.0, 0.0, -1.0], 2);
        face(&|s, t| at(radius(t), lon(s), 30.0), &|_| [0.0, 0.0, 1.0], 3);
        face(&|s, t| at(radius(s), 0.0, lat(t)), &|_| [0.0, -1.0, 0.0], 4);
        let (s60, c60) = sin_cos(60f64.to_radians());
        face(&|s, t| at(radius(s), 60.0, lat(t)), &|_| [-s60, c60, 0.0], 5);
        let surface = BoundarySurface::new(&pts, &tris, &tags, &SurfaceOptions::default()).unwrap();
        let sphere = |r: f64| Some(Surface::Sphere { center: [0.0; 3], radius: r });
        let cone = |up: f64| Some(Surface::Cone { apex: [0.0; 3], axis: [0.0, 0.0, up], half_angle: 60f64.to_radians() });
        let plane = |n: P| Some(Surface::Plane { point: [0.0; 3], normal: n });
        (surface, vec![sphere(ri), sphere(ro), cone(-1.0), cone(1.0), plane([0.0, -1.0, 0.0]), plane([-s60, c60, 0.0])])
    }

    /// The corner determinants of a hex8 (bottom 0–3, top 4–7), all positive for a valid one.
    fn corners_positive(x: &[P], h: &[u32; 8]) -> bool {
        let p = |k: usize| x[h[k] as usize];
        (0..4).all(|k| {
            let (b, t) = (k, k + 4);
            let (bn, bp) = ((k + 1) % 4, (k + 3) % 4);
            det(sub(p(bn), p(b)), sub(p(bp), p(b)), sub(p(t), p(b))) > 0.0 && det(sub(p(bp + 4), p(t)), sub(p(bn + 4), p(t)), sub(p(b), p(t))) > 0.0
        })
    }

    #[test]
    fn a_curved_source_sweeps_along_its_normals_to_a_curved_target() {
        let (surface, faces) = shell_sector(8);
        let brep = Brep::new(&surface, &faces).unwrap();
        let tree = TriangleTree::new(&surface).unwrap();
        let opts = HexOptions::default();
        let field = UniformSize(2.0);
        let ctx = Ctx::new(&brep, &tree, &field, &opts).unwrap();
        let inner = (0..brep.faces.len()).find(|&f| brep.faces[f].id == 0).unwrap();
        let outer = (0..brep.faces.len()).find(|&f| brep.faces[f].id == 1).unwrap();
        let topo = topology(&brep, inner).unwrap();
        assert_eq!(topo.target, outer);
        let raw = build(&ctx, &topo, 0).unwrap();
        assert!(raw.hexes.len() > 100, "{}", raw.hexes.len());
        assert!(raw.hexes.iter().all(|h| corners_positive(&raw.nodes, h)), "an inverted hex");
        // Its layers are spheres: no plane meets the sides in a closed section, and it says so.
        let d = raw.description.to_string();
        assert!(d.contains("stage 0's layer 1 has no closed section"), "{d}");
        // Every node between the spheres; the volume of the shell sector.
        assert!(raw.nodes.iter().all(|p| (20.0 - 1e-9..=24.0 + 1e-9).contains(&norm(*p))));
        let volume: f64 = raw
            .hexes
            .iter()
            .map(|h| {
                let p = |k: usize| raw.nodes[h[k] as usize];
                // Six tetrahedra about the diagonal 0–6.
                [[0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6], [0, 5, 1, 6]]
                    .iter()
                    .map(|t| det(sub(p(t[1]), p(t[0])), sub(p(t[2]), p(t[0])), sub(p(t[3]), p(t[0]))) / 6.0)
                    .sum::<f64>()
            })
            .sum::<f64>()
            .abs();
        let exact = (24f64.powi(3) - 20f64.powi(3)) / 3.0 * 60f64.to_radians() * 1.0;
        assert!((volume - exact).abs() < 0.02 * exact, "{volume} vs {exact}");
    }
}
