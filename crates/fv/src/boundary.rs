//! Boundary conditions and the cells of a receiver port.
//!
//! Each boundary patch of a [`Mesh`] carries one [`Condition`]; a receiver port imposes its two
//! cell layers from outside each step, so the first computed cell's gradient stencil reads only
//! imposed values (Suss, Mary, Le Garrec & Marié 2023, AIAA 2023-3433, §III.A and §IV.A).

use crate::mesh::{Mesh, Side};
use crate::vec3::{add, cross, scale, sub};
use crate::{Error, Result};
use std::f64::consts::PI;

/// An inflow's start-up over `ramp` seconds: its velocity times ½(1 − cos πt/ramp), plus `gust`·sin(πt/ramp)
/// (a kick across the stream that breaks a symmetric flow's symmetry; zero for none); steady from `ramp` on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Start {
    pub ramp: f64,
    pub gust: [f64; 3],
}

/// (rise, gust) of a start-up of `ramp` seconds at time `t`: (½(1 − cos πt/ramp), sin πt/ramp) before `ramp`, (1, 0) from it on.
pub fn start_factors(ramp: f64, t: f64) -> (f64, f64) {
    if t >= ramp {
        return (1.0, 0.0);
    }
    let x = PI * t / ramp;
    (0.5 * (1.0 - libm::cos(x)), libm::sin(x))
}

/// What a boundary patch imposes.
pub enum Condition {
    /// No slip on a wall in rigid motion: at a point x it moves at velocity + spin × (x − about)
    /// (all zero for a fixed wall; a velocity for a sliding lid; a spin for a rotating cylinder).
    Wall { velocity: [f64; 3], spin: [f64; 3], about: [f64; 3] },
    /// A frictionless wall at rest, or a plane of symmetry: nothing flows through it and it exerts no tangential
    /// traction. Its faces carry their cell's velocity without its part normal to the face.
    Slip,
    /// The velocity `velocity(x)` at a face centre, through its start-up when it has one ([`Start`]; none: steady
    /// from t = 0); the density is extrapolated from the cell.
    Inflow { velocity: Box<dyn Fn([f64; 3]) -> [f64; 3] + Send + Sync>, start: Option<Start> },
    /// The pressure; the velocity has no normal gradient and the face carries no viscous traction.
    Outflow { pressure: f64 },
    /// The outer faces of a receiver port: its two cell layers are imposed, so nothing computed reads these faces.
    Port,
}

impl Condition {
    /// A wall sliding at `velocity` (zero: fixed).
    pub fn wall(velocity: [f64; 3]) -> Condition {
        Condition::Wall { velocity, spin: [0.0; 3], about: [0.0; 3] }
    }

    /// A wall turning at `spin` (rad/s, along the axis) about the point `about`.
    pub fn rotating_wall(spin: [f64; 3], about: [f64; 3]) -> Condition {
        Condition::Wall { velocity: [0.0; 3], spin, about }
    }

    /// The velocity a face of this condition imposes at time `t`: a wall's, or the inflow's at the face centre.
    /// None where the velocity is not given (a slip wall, an outflow, a port).
    pub fn velocity(&self, centre: [f64; 3], t: f64) -> Option<[f64; 3]> {
        match self {
            Condition::Wall { velocity, spin, about } => Some(add(*velocity, cross(*spin, sub(centre, *about)))),
            Condition::Inflow { velocity, start } => {
                let u = velocity(centre);
                Some(match start {
                    None => u,
                    Some(s) => {
                        let (rise, gust) = start_factors(s.ramp, t);
                        add(scale(u, rise), scale(s.gust, gust))
                    }
                })
            }
            Condition::Slip | Condition::Outflow { .. } | Condition::Port => None,
        }
    }

    /// The velocity whose normal part gives a face's prescribed mass flux at time `t`: the imposed one, and zero on a slip
    /// wall. None where the flux is not prescribed.
    pub fn flux_velocity(&self, centre: [f64; 3], t: f64) -> Option<[f64; 3]> {
        match self {
            Condition::Slip => Some([0.0; 3]),
            c => c.velocity(centre, t),
        }
    }

    /// Whether the fluid has a viscous stress at a face of this condition (a wall, slip or not, and an inflow).
    pub fn carries_stress(&self) -> bool {
        self.prescribes_flux()
    }

    /// An inflow's profile value at a face centre and its start-up; None for the other conditions.
    pub fn inflow(&self, centre: [f64; 3]) -> Option<([f64; 3], Option<Start>)> {
        match self {
            Condition::Inflow { velocity, start } => Some((velocity(centre), *start)),
            _ => None,
        }
    }

    /// The gauge pressure a face of this condition holds: an outflow's. None elsewhere.
    pub fn pressure(&self) -> Option<f64> {
        match self {
            Condition::Outflow { pressure } => Some(*pressure),
            _ => None,
        }
    }

    /// Whether the face's mass flux is prescribed by its velocity (a wall, slip or not, an inflow) rather than computed.
    pub fn prescribes_flux(&self) -> bool {
        matches!(self, Condition::Wall { .. } | Condition::Slip | Condition::Inflow { .. })
    }
}

/// The condition of every boundary patch of a mesh.
pub struct Boundaries {
    conditions: Vec<Option<Condition>>,
}

impl Boundaries {
    /// `conditions[k] = (patch, condition)`. Every patch that holds a boundary face needs exactly one; a
    /// patch with no boundary face (a merged periodic patch) must have none.
    pub fn new(mesh: &Mesh, conditions: Vec<(u16, Condition)>) -> Result<Boundaries> {
        let mut faces_on = vec![0usize; mesh.patches()];
        for f in mesh.faces() {
            if let Side::Patch(p) = f.side {
                let count =
                    faces_on.get_mut(usize::from(p)).ok_or_else(|| Error::Internal(format!("boundary face on patch {p} of {}", mesh.patches())))?;
                *count += 1;
            }
        }
        let mut slots: Vec<Option<Condition>> = (0..mesh.patches()).map(|_| None).collect();
        for (patch, condition) in conditions {
            let k = usize::from(patch);
            if k >= mesh.patches() {
                return Err(Error::Invalid(format!("a condition on patch {patch}, but the mesh has {} patches", mesh.patches())));
            }
            let given = slots.get_mut(k).ok_or_else(|| Error::Internal(format!("patch {patch} has no slot")))?;
            if given.is_some() {
                return Err(Error::Invalid(format!("patch {patch} is given two conditions")));
            }
            if faces_on.get(k).copied().unwrap_or(0) == 0 {
                return Err(Error::Invalid(format!("patch {patch} has no boundary face: a periodic patch takes no condition")));
            }
            match &condition {
                Condition::Wall { velocity, spin, about } if !velocity.iter().chain(spin).chain(about).all(|v| v.is_finite()) => {
                    return Err(Error::Invalid(format!("patch {patch}: the wall's velocity, spin or centre is not finite")));
                }
                Condition::Outflow { pressure } if !pressure.is_finite() => {
                    return Err(Error::Invalid(format!("patch {patch}: the outflow pressure is not finite")));
                }
                Condition::Inflow { start: Some(s), .. } if !(s.ramp.is_finite() && s.ramp > 0.0 && s.gust.iter().all(|v| v.is_finite())) => {
                    return Err(Error::Invalid(format!(
                        "patch {patch}: the inflow's ramp time is not positive and finite, or its gust is not finite"
                    )));
                }
                Condition::Inflow { velocity, .. } => {
                    let finite =
                        mesh.faces().iter().filter(|f| f.side == Side::Patch(patch)).all(|f| velocity(f.centre).iter().all(|v| v.is_finite()));
                    if !finite {
                        return Err(Error::Invalid(format!("patch {patch}: the inflow velocity is not finite at a face")));
                    }
                }
                _ => {}
            }
            *given = Some(condition);
        }
        for (k, (count, given)) in faces_on.iter().zip(&slots).enumerate() {
            if *count > 0 && given.is_none() {
                return Err(Error::Invalid(format!("patch {k} has boundary faces and no condition")));
            }
        }
        Ok(Boundaries { conditions: slots })
    }

    /// The condition of `patch`, None for a patch with no condition.
    pub fn condition(&self, patch: u16) -> Option<&Condition> {
        self.conditions.get(usize::from(patch)).and_then(Option::as_ref)
    }

    /// The condition of boundary face `face`, None for a face between cells.
    pub fn at_face(&self, mesh: &Mesh, face: usize) -> Option<&Condition> {
        match mesh.faces().get(face).map(|f| f.side) {
            Some(Side::Patch(p)) => self.condition(p),
            _ => None,
        }
    }

    /// Per patch: whether a face of it carries a density value for the gradients (Outflow, Port).
    pub fn density_given(&self) -> Vec<bool> {
        self.conditions.iter().map(|c| matches!(c, Some(Condition::Outflow { .. } | Condition::Port))).collect()
    }

    /// Per patch: whether a face of it holds a given pressure (Outflow).
    pub fn pressure_given(&self) -> Vec<bool> {
        self.conditions.iter().map(|c| c.as_ref().and_then(Condition::pressure).is_some()).collect()
    }

    /// Per patch: whether a face of it carries a velocity value for the gradients (Wall, Slip, Inflow, Port).
    pub fn velocity_given(&self) -> Vec<bool> {
        self.conditions
            .iter()
            .map(|c| matches!(c, Some(Condition::Wall { .. } | Condition::Slip | Condition::Inflow { .. } | Condition::Port)))
            .collect()
    }

    /// Per patch: whether it is a wall, slip or not (`Condition::Wall`, `Condition::Slip`).
    pub fn walls(&self) -> Vec<bool> {
        self.conditions.iter().map(|c| matches!(c, Some(Condition::Wall { .. } | Condition::Slip))).collect()
    }

    /// Per patch: whether it is a slip wall (`Condition::Slip`).
    pub fn slips(&self) -> Vec<bool> {
        self.conditions.iter().map(|c| matches!(c, Some(Condition::Slip))).collect()
    }

    /// The patches with a Port condition, ascending.
    pub fn ports(&self) -> Vec<u16> {
        // A patch index is below `mesh.patches()`, which is at most u16::MAX + 1: every index fits.
        self.conditions.iter().enumerate().filter(|(_, c)| matches!(c, Some(Condition::Port))).filter_map(|(k, _)| u16::try_from(k).ok()).collect()
    }
}

/// The cells a receiver port imposes: the owners of the port patches' faces (the outer layer), and every cell
/// that shares a face with one of those and is not one itself (the inner layer). `true` per cell.
pub fn receivers(mesh: &Mesh, ports: &[u16]) -> Result<Vec<bool>> {
    let mut is_port = vec![false; mesh.patches()];
    for &p in ports {
        let slot = is_port
            .get_mut(usize::from(p))
            .ok_or_else(|| Error::Invalid(format!("a receiver port on patch {p}, but the mesh has {} patches", mesh.patches())))?;
        *slot = true;
    }
    let mut outer = vec![false; mesh.cells()];
    for f in mesh.faces() {
        let Side::Patch(p) = f.side else { continue };
        if is_port.get(usize::from(p)) != Some(&true) {
            continue;
        }
        let cell = outer.get_mut(f.owner as usize).ok_or_else(|| Error::Internal(format!("face owner {} out of range", f.owner)))?;
        *cell = true;
    }
    let mut layers = outer.clone();
    for (cell, _) in outer.iter().enumerate().filter(|(_, o)| **o) {
        for &face in mesh.faces_of(cell) {
            let f = mesh.faces().get(face as usize).ok_or_else(|| Error::Internal(format!("face {face} out of range")))?;
            let Some(other) = f.other(cell) else { continue };
            if outer.get(other) == Some(&false) {
                let slot = layers.get_mut(other).ok_or_else(|| Error::Internal(format!("cell {other} out of range")))?;
                *slot = true;
            }
        }
    }
    if !layers.is_empty() && layers.iter().all(|&r| r) {
        return Err(Error::Invalid("the receiver port's two layers take every cell: the zone needs computed cells inside them".into()));
    }
    Ok(layers)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::{Mesh, Periodic};
    use crate::testing;
    use fieldcraft_model::ElementKind;

    fn box_mesh(size: [f64; 3], divisions: [usize; 3], periodic: &[Periodic]) -> Mesh {
        testing::box_mesh(ElementKind::Hex8, size, divisions, periodic)
    }

    fn wall() -> Condition {
        Condition::wall([0.0; 3])
    }

    fn inflow() -> Condition {
        Condition::Inflow { velocity: Box::new(|_: [f64; 3]| [1.0, 0.0, 0.0]), start: None }
    }

    fn message(r: Result<Boundaries>) -> String {
        match r {
            Err(Error::Invalid(m)) => m,
            Err(e) => panic!("unexpected error {e}"),
            Ok(_) => panic!("expected an error"),
        }
    }

    #[test]
    fn every_boundary_patch_needs_one_condition() {
        let m = box_mesh([1.0; 3], [4, 4, 4], &[]);
        let all = || (0..6u16).map(|p| (p, wall())).collect::<Vec<_>>();
        assert!(Boundaries::new(&m, all()).is_ok());

        let mut five = all();
        five.retain(|(p, _)| *p != 3);
        assert!(message(Boundaries::new(&m, five)).contains('3'));

        let mut twice = all();
        twice.push((2, wall()));
        assert!(Boundaries::new(&m, twice).is_err());

        let mut nan = all();
        nan[0] = (0, Condition::wall([f64::NAN, 0.0, 0.0]));
        assert!(Boundaries::new(&m, nan).is_err());

        let mut beyond = all();
        beyond.push((9, wall()));
        assert!(Boundaries::new(&m, beyond).is_err());
    }

    #[test]
    fn periodic_patches_take_no_condition() {
        let m = box_mesh([1.0; 3], [4, 4, 4], &[Periodic { a: 0, b: 1, shift: [0.0, 0.0, 1.0] }]);
        let rest = || (2..6u16).map(|p| (p, wall())).collect::<Vec<_>>();
        assert!(Boundaries::new(&m, rest()).is_ok());

        let mut on_periodic = rest();
        on_periodic.push((0, wall()));
        assert!(Boundaries::new(&m, on_periodic).is_err());
    }

    #[test]
    fn given_masks() {
        let m = box_mesh([1.0; 3], [4, 4, 4], &[]);
        let b = Boundaries::new(
            &m,
            vec![(0, wall()), (1, wall()), (2, Condition::Port), (3, Condition::Outflow { pressure: 0.0 }), (4, wall()), (5, inflow())],
        )
        .expect("boundaries");
        assert_eq!(b.density_given(), vec![false, false, true, true, false, false]);
        assert_eq!(b.velocity_given(), vec![true, true, true, false, true, true]);
        assert_eq!(b.ports(), vec![2]);
    }

    #[test]
    fn receiver_port_is_two_layers() {
        let m = box_mesh([8.0, 6.0, 1.0], [8, 6, 1], &[Periodic { a: 0, b: 1, shift: [0.0, 0.0, 1.0] }]);
        let r = receivers(&m, &[3]).expect("receivers");
        let mut count = 0;
        for (c, centre) in m.centres().iter().enumerate() {
            let want = centre[0] > 6.0;
            assert_eq!(r[c], want, "cell {c} centre {centre:?}");
            count += usize::from(want);
        }
        assert_eq!(count, 12);
    }

    #[test]
    fn a_port_taking_everything_is_refused() {
        let m = box_mesh([2.0, 2.0, 1.0], [2, 2, 1], &[]);
        assert!(receivers(&m, &[3, 5]).is_err());
    }

    /// An inflow is its profile times the rise plus the gust during its ramp, and the profile alone after it.
    #[test]
    fn an_inflow_follows_its_start_up() {
        let profile = || Box::new(|x: [f64; 3]| [x[1], 0.0, 0.0]);
        let started = Condition::Inflow { velocity: profile(), start: Some(Start { ramp: 2.0, gust: [0.0, 0.5, 0.0] }) };
        let at = |c: &Condition, t: f64| c.velocity([0.0, 3.0, 0.0], t).expect("an inflow gives a velocity");
        assert_eq!(at(&started, 0.0), [0.0; 3]);
        let half = at(&started, 1.0);
        assert!((half[0] - 1.5).abs() < 1e-15 && (half[1] - 0.5).abs() < 1e-15 && half[2] == 0.0, "{half:?}");
        assert_eq!(at(&started, 2.0), [3.0, 0.0, 0.0]);
        assert_eq!(at(&started, 5.0), [3.0, 0.0, 0.0]);
        let steady = Condition::Inflow { velocity: profile(), start: None };
        assert_eq!(at(&steady, 0.0), [3.0, 0.0, 0.0]);
        assert_eq!(started.inflow([0.0, 3.0, 0.0]), Some(([3.0, 0.0, 0.0], Some(Start { ramp: 2.0, gust: [0.0, 0.5, 0.0] }))));
    }

    /// A ramp time that is not positive, a gust or a profile value that is not finite are refused.
    #[test]
    fn a_hostile_inflow_is_refused() {
        let m = box_mesh([1.0; 3], [2, 2, 2], &[]);
        let with = |inflow: Condition| {
            let mut all: Vec<(u16, Condition)> = (0..5u16).map(|p| (p, wall())).collect();
            all.push((5, inflow));
            Boundaries::new(&m, all)
        };
        let uniform = || Box::new(|_: [f64; 3]| [1.0, 0.0, 0.0]);
        for start in
            [Start { ramp: 0.0, gust: [0.0; 3] }, Start { ramp: f64::NAN, gust: [0.0; 3] }, Start { ramp: 1.0, gust: [f64::INFINITY, 0.0, 0.0] }]
        {
            assert!(with(Condition::Inflow { velocity: uniform(), start: Some(start) }).is_err(), "{start:?}");
        }
        assert!(with(Condition::Inflow { velocity: Box::new(|_: [f64; 3]| [f64::NAN, 0.0, 0.0]), start: None }).is_err());
        assert!(with(Condition::Inflow { velocity: uniform(), start: Some(Start { ramp: 1.0, gust: [0.0; 3] }) }).is_ok());
    }
}
