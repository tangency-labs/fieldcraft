//! Arrows of a solved step's nodal vectors (`results.vectors`): displacement, velocity, reaction force and
//! heat flux, at the nodes on the drawn surface.
//!
//! An arrow's tail is at its node, but a reaction's tip is, as a load's is drawn. Its length is proportional
//! to the vector, the largest a chosen share of the model's size. Where the nodes are closer than the
//! arrows asked for, the largest vector of each cube of a grid stands for its neighbours, so a peak is
//! never thinned away. They are drawn over the part, as an arrow into it would otherwise be hidden.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::Model;
use fieldcraft_render::section::Plane;
use fieldcraft_render::{Aabb3, DisplayMesh, Rgb, Scene, SceneLine, Vec3};
use serde::{Deserialize, Serialize};

use crate::results::{Kind, Pick, Quantity, ResultsView, displacements, frame, harmonic, magnitude};
use crate::{EngineError, Result, StepResult};

/// Arrows drawn at most when no count is given, and at the very most.
pub const DEFAULT_COUNT: u32 = 500;
pub const MAX_COUNT: u32 = 5000;
/// The longest arrow's share of the model's size when none is given.
pub const DEFAULT_SIZE: f64 = 0.1;
/// Vectors shorter than this share of the largest are left out: their arrows would be dots.
const LEAST: f64 = 0.02;
/// An arrow head's length and half width as shares of the arrow's length.
const HEAD: (f64, f64) = (0.25, 0.09);
const WIDTH: f64 = 1.6;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum VectorField {
    Displacement,
    Velocity,
    Reaction,
    HeatFlux,
}

impl VectorField {
    pub const ALL: [VectorField; 4] = [VectorField::Displacement, VectorField::Velocity, VectorField::Reaction, VectorField::HeatFlux];

    pub fn id(self) -> &'static str {
        match self {
            VectorField::Displacement => "displacement",
            VectorField::Velocity => "velocity",
            VectorField::Reaction => "reaction",
            VectorField::HeatFlux => "heat_flux",
        }
    }

    pub fn parse(id: &str) -> Option<VectorField> {
        VectorField::ALL.into_iter().find(|f| f.id() == id)
    }

    pub fn quantity(self) -> Quantity {
        match self {
            VectorField::Displacement => Quantity::Length,
            VectorField::Velocity => Quantity::Velocity,
            VectorField::Reaction => Quantity::Force,
            VectorField::HeatFlux => Quantity::HeatFlux,
        }
    }
}

/// The arrows the results display shows.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct VectorView {
    pub field: VectorField,
    /// The longest arrow's share of the model's size.
    pub size: f64,
    /// Arrows drawn at most.
    pub count: u32,
}

/// The vectors `field` of `r` at `pick`, in the order of its nodes, in SI.
pub fn values(r: &StepResult, field: VectorField, pick: Pick) -> Result<Cow<'_, [[f64; 3]]>> {
    let lacks = || EngineError::Params(format!("step `{}` has no {} vectors", r.step(), field.id().replace('_', " ")));
    match (field, r.kind()) {
        (_, kind) if kind.is_flow() => Err(lacks()),
        (VectorField::Displacement, _) => displacements(r, pick).map(Cow::Borrowed),
        (VectorField::Velocity, Kind::Explicit(e)) => match frame(e, pick)?.velocity.as_slice() {
            [] => Err(lacks()),
            v => Ok(Cow::Borrowed(v)),
        },
        (VectorField::Reaction, Kind::Static(s)) => match (pick.frame, &s.nonlinear) {
            (Some(k), Some(h)) => {
                let f = h.frames.get(k).ok_or_else(|| EngineError::Params(format!("step `{}` has no frame {k}", s.step)))?;
                Ok(Cow::Owned((0..s.nodes.len()).map(|i| f.reaction_at(i)).collect()))
            }
            _ => Ok(Cow::Borrowed(&s.reaction)),
        },
        (VectorField::HeatFlux, Kind::Heat(h)) => {
            if pick.frame.is_some_and(|k| k + 1 != h.frames.len()) {
                return Err(EngineError::Params(format!("step `{}` keeps its heat flux at the last frame only", h.step)));
            }
            Ok(Cow::Borrowed(&h.flux))
        }
        _ => Err(lacks()),
    }
}

/// The arrows of `values` (at `nodes`, sorted: each a vector and its largest magnitude in an animation) on
/// `drawn`: tail and tip. `keep` leaves out nodes, by label and position; `diagonal` is the size the longest arrow is a share of.
fn arrows(
    view: &VectorView,
    values: &[([f64; 3], f64)],
    nodes: &[u32],
    drawn: &DisplayMesh,
    diagonal: f64,
    keep: &dyn Fn(u32, Vec3) -> bool,
) -> Vec<(Vec3, Vec3)> {
    let mut surface: BTreeSet<u32> = drawn.tris.iter().flat_map(|t| t.nodes).collect();
    surface.extend(drawn.lines.iter().flat_map(|l| l.nodes));
    let found: Vec<(Vec3, Vec3, f64)> = surface
        .into_iter()
        .filter_map(|l| {
            let (v, most) = values.get(nodes.binary_search(&l).ok()?)?;
            let p = drawn.node_position(l).filter(|p| p.is_finite() && keep(l, *p))?;
            Some((p, Vec3::from(*v), *most)).filter(|(_, v, most)| v.is_finite() && most.is_finite())
        })
        .collect();
    let largest = found.iter().map(|f| f.2).fold(0.0, f64::max);
    if !(largest > 0.0 && diagonal > 0.0 && diagonal.is_finite()) {
        return Vec::new();
    }
    let found: Vec<_> = found.into_iter().filter(|f| f.2 >= LEAST * largest).collect();
    let length = view.size * diagonal / largest;
    thinned(found, view.count.clamp(1, MAX_COUNT) as usize)
        .into_iter()
        .map(|(p, v, _)| if view.field == VectorField::Reaction { (p - v * length, p) } else { (p, p + v * length) })
        .collect()
}

/// At most `count` of `found` (position, vector, magnitude): the largest in each cube of a grid as fine as
/// the count allows.
fn thinned(found: Vec<(Vec3, Vec3, f64)>, count: usize) -> Vec<(Vec3, Vec3, f64)> {
    if found.len() <= count {
        return found;
    }
    let mut bounds = Aabb3::EMPTY;
    for (p, ..) in &found {
        bounds.add(*p);
    }
    let (origin, size) = (bounds.min, bounds.diagonal());
    // A surface of their size holds about a cube a share of it wide; a slender part takes fewer.
    let mut width = size / (count as f64 * 4.0).sqrt();
    // About twenty steps from the finest grid to one cube, which is no more than any count.
    loop {
        let mut cubes: BTreeMap<[i64; 3], (Vec3, Vec3, f64)> = BTreeMap::new();
        for f in &found {
            let q = f.0 - origin;
            let cube = [q.x, q.y, q.z].map(|x| (x / width).floor() as i64);
            let most = cubes.entry(cube).or_insert(*f);
            if f.2 > most.2 {
                *most = *f;
            }
        }
        if cubes.len() <= count {
            return cubes.into_values().collect();
        }
        width = if width > size { f64::INFINITY } else { width * 1.25 };
    }
}

/// Draw `arrows` over `scene`.
pub fn draw(scene: &mut Scene, arrows: &[(Vec3, Vec3)], color: Rgb) {
    for &(tail, tip) in arrows {
        let along = tip - tail;
        let Some(direction) = along.normalized() else { continue };
        let helper = if direction.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
        let Some(u) = direction.cross(helper).normalized() else { continue };
        let v = direction.cross(u);
        let length = along.len();
        let base = tip - along * HEAD.0;
        let line = |a: Vec3, b: Vec3| SceneLine { a, b, color, width: WIDTH };
        scene.on_top.push(line(tail, tip));
        for side in [u, -u, v, -v] {
            scene.on_top.push(line(tip, base + side * (length * HEAD.1)));
        }
    }
}

/// What [`add`] draws the arrows on.
pub struct Plotted<'a> {
    /// The mode or frame drawn.
    pub pick: Pick,
    pub drawn: &'a DisplayMesh,
    /// The section's plane: arrows stay on its kept side.
    pub plane: Option<&'a Plane>,
    /// Whether the iso-surface keeps a node (by label), by the values the plot is coloured with.
    pub keeps: &'a dyn Fn(u32) -> bool,
    /// What an animation multiplies the solved fields by.
    pub swing: f64,
    /// The cosine and sine of a playing harmonic step's angle ωt: its displacement is X cos ωt − Y sin ωt.
    pub turn: Option<(f64, f64)>,
}

/// The largest |X cos ωt − Y sin ωt| of a cycle. Its square is
/// (|X|² + |Y|²)/2 + (|X|² − |Y|²)/2 cos 2ωt − X·Y sin 2ωt.
fn cycle_peak(x: [f64; 3], y: [f64; 3]) -> f64 {
    let (xx, yy) = (magnitude(x).powi(2), magnitude(y).powi(2));
    let xy: f64 = x.iter().zip(&y).map(|(a, b)| a * b).sum();
    (0.5 * (xx + yy) + libm::hypot(0.5 * (xx - yy), xy)).sqrt()
}

/// Draw the arrows `view` asks for over `scene`, whose plot of `r` is `on`. Through an animation each is
/// as long as its vector is then, against the largest of the whole cycle.
pub fn add(scene: &mut Scene, model: Option<&Model>, r: &StepResult, view: &ResultsView, on: &Plotted<'_>, color: Rgb) {
    let Some(vectors) = &view.vectors else { return };
    // A frame without this vector shows no arrows.
    let Ok(values) = values(r, vectors.field, on.pick) else { return };
    let nodes = r.nodes();
    let moves = vectors.field == VectorField::Displacement;
    let imaginary: &[[f64; 3]] = match (r.kind(), on.turn) {
        (Kind::Harmonic(h), Some(_)) if moves => harmonic::frame(h, on.pick).map(|f| f.displacement_imag.as_slice()).unwrap_or(&[]),
        _ => &[],
    };
    let (cos, sin) = on.turn.unwrap_or((1.0, 0.0));
    let found: Vec<([f64; 3], f64)> = values
        .iter()
        .enumerate()
        .map(|(i, x)| match imaginary.get(i) {
            Some(y) => ([0, 1, 2].map(|k| x[k] * cos - y[k] * sin), cycle_peak(*x, *y)),
            None => (x.map(|c| c * on.swing), magnitude(*x)),
        })
        .collect();
    let keep = |label: u32, p: Vec3| (on.keeps)(label) && on.plane.is_none_or(|plane| plane.distance(p) <= 0.0);
    // The undeformed size: the arrows keep their length while the shape moves.
    let mut bounds = Aabb3::EMPTY;
    for p in nodes.iter().filter_map(|l| model?.node(*l)) {
        bounds.add(Vec3::from(p.xyz));
    }
    if bounds.is_empty() {
        bounds = on.drawn.visible_bounds(true, false, false);
    }
    draw(scene, &arrows(vectors, &found, nodes, on.drawn, bounds.diagonal(), &keep), color);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Thinned arrows keep the largest vector, are no more than asked for and do not depend on chance.
    #[test]
    fn thinning_keeps_the_peak() {
        let found: Vec<(Vec3, Vec3, f64)> = (0..100)
            .flat_map(|i| (0..100).map(move |j| (f64::from(i), f64::from(j))))
            .map(|(x, y)| (Vec3::new(x, y, 0.0), Vec3::Z, if x == 37.0 && y == 59.0 { 9.0 } else { 1.0 }))
            .collect();
        for count in [1, 10, 500, 9999] {
            let kept = thinned(found.clone(), count);
            assert!(!kept.is_empty() && kept.len() <= count, "{} of {count}", kept.len());
            assert!(kept.iter().any(|f| f.2 == 9.0), "the peak at {count}");
            assert_eq!(kept, thinned(found.clone(), count));
        }
        assert!(thinned(found.clone(), 500).len() > 50, "not thinned far beyond the count");
        assert_eq!(thinned(found.clone(), 10_000).len(), 10_000);
        // However far a deformation scale throws them, and all in one place.
        for scale in [1e12, 0.0] {
            let far = found.iter().map(|f| (f.0 * scale, f.1, f.2)).collect();
            let kept = thinned(far, 1);
            assert!(kept.len() == 1 && kept[0].2 == 9.0, "{scale}: {kept:?}");
        }
    }

    #[test]
    fn an_arrow_has_a_shaft_and_a_head_at_its_tip() {
        let mut scene = Scene::default();
        draw(&mut scene, &[(Vec3::ZERO, Vec3::new(0.0, 0.0, 2.0)), (Vec3::X, Vec3::X)], Rgb(1, 2, 3));
        assert_eq!(scene.on_top.len(), 5, "an arrow without a length is not drawn");
        assert_eq!((scene.on_top[0].a, scene.on_top[0].b), (Vec3::ZERO, Vec3::new(0.0, 0.0, 2.0)));
        for barb in &scene.on_top[1..] {
            assert!(barb.a == Vec3::new(0.0, 0.0, 2.0) && (barb.b.z - 1.5).abs() < 1e-12, "{barb:?}");
        }
    }
}
