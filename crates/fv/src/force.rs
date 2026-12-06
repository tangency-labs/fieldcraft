//! The force and moment of the fluid on wall patches: the surface integral of the traction −p n + τ n over the
//! walls, summed face by face from given face pressures and viscous stresses (Ferziger, Perić & Street,
//! *Computational Methods for Fluid Dynamics*, 4th ed., 2020, doi 10.1007/978-3-319-99693-6, §9.6).

use crate::mesh::{Mesh, Side};
use crate::vec3::{add, cross, scale};
use crate::{Error, Result};

/// The force and moment of the fluid on a set of boundary patches.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct WallForce {
    pub pressure: [f64; 3],
    pub friction: [f64; 3],
    pub pressure_moment: [f64; 3],
    pub friction_moment: [f64; 3],
}

impl WallForce {
    /// Pressure plus friction force (N).
    pub fn total(&self) -> [f64; 3] {
        add(self.pressure, self.friction)
    }

    /// Pressure plus friction moment about the point the force was summed about (N·m).
    pub fn total_moment(&self) -> [f64; 3] {
        add(self.pressure_moment, self.friction_moment)
    }
}

/// Sums over the boundary faces whose patch is in `patches`, in face order. `face_pressure` and `stresses` hold one
/// entry per face of the mesh; `about` is the moment's point.
pub fn wall_force(mesh: &Mesh, patches: &[u16], face_pressure: &[f64], stresses: &[[[f64; 3]; 3]], about: [f64; 3]) -> Result<WallForce> {
    let faces = mesh.faces().len();
    if face_pressure.len() != faces || stresses.len() != faces {
        return Err(Error::Invalid(format!(
            "the wall force takes one pressure and one stress per face: {faces} faces, {} pressures, {} stresses",
            face_pressure.len(),
            stresses.len()
        )));
    }
    wall_force_by(mesh, patches, about, |f| match (face_pressure.get(f), stresses.get(f)) {
        (Some(&p), Some(&tau)) => Ok((p, tau)),
        _ => Err(Error::Internal(format!("face {f} has no pressure or stress"))),
    })
}

/// [`wall_force`] with the pressure and stress of a wall face `f` from `at(f)`, called for the faces of `patches`
/// only, in face order.
pub fn wall_force_by(mesh: &Mesh, patches: &[u16], about: [f64; 3], mut at: impl FnMut(usize) -> Result<(f64, [[f64; 3]; 3])>) -> Result<WallForce> {
    if !about.iter().all(|c| c.is_finite()) {
        return Err(Error::Invalid("the moment point is not finite".into()));
    }
    if let Some(&p) = patches.iter().find(|&&p| usize::from(p) >= mesh.patches()) {
        return Err(Error::Invalid(format!("patch {p} is not in the mesh ({} patches)", mesh.patches())));
    }
    let mut force = WallForce::default();
    for (index, face) in mesh.faces().iter().enumerate() {
        let patch = match face.side {
            Side::Patch(patch) => patch,
            Side::Cell { .. } => continue,
        };
        if !patches.contains(&patch) {
            continue;
        }
        let (pressure, tau) = at(index)?;
        // S points out of the fluid, into the wall: the pressure pushes the wall along S, the viscous
        // traction on the wall is −τ S.
        let s = face.area;
        let arm = [face.centre[0] - about[0], face.centre[1] - about[1], face.centre[2] - about[2]];
        let pressure_f = scale(s, pressure);
        let shear = [0, 1, 2].map(|i| -(tau[i][0] * s[0] + tau[i][1] * s[1] + tau[i][2] * s[2]));
        force.pressure = add(force.pressure, pressure_f);
        force.friction = add(force.friction, shear);
        force.pressure_moment = add(force.pressure_moment, cross(arm, pressure_f));
        force.friction_moment = add(force.friction_moment, cross(arm, shear));
    }
    let finite = [force.pressure, force.friction, force.pressure_moment, force.friction_moment].iter().all(|v| v.iter().all(|c| c.is_finite()));
    if !finite {
        return Err(Error::Invalid("the wall force is not finite: a pressure or stress is not finite".into()));
    }
    Ok(force)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing;
    use fieldcraft_model::ElementKind;

    fn box_mesh(size: [f64; 3], divisions: [usize; 3]) -> Mesh {
        testing::box_mesh(ElementKind::Hex8, size, divisions, &[])
    }

    fn assert_close(a: [f64; 3], b: [f64; 3], tol: f64) {
        for k in 0..3 {
            assert!((a[k] - b[k]).abs() <= tol, "component {k}: {a:?} vs {b:?}");
        }
    }

    /// A pressure of 1.5 + 0.25 x on the wall is p S on each face: on the y = 0 wall the force is −∫p dA ŷ.
    #[test]
    fn pressure_on_a_wall_is_p_times_area() {
        let m = box_mesh([2.0, 1.0, 0.5], [4, 3, 2]);
        let pressure: Vec<f64> = m.faces().iter().map(|f| 1.5 + 0.25 * f.centre[0]).collect();
        let stresses = vec![[[0.0; 3]; 3]; m.faces().len()];
        let w = wall_force(&m, &[2], &pressure, &stresses, [0.0; 3]).expect("force");
        assert_close(w.pressure, [0.0, -1.75, 0.0], 1e-12);
        assert_close(w.friction, [0.0; 3], 1e-12);
    }

    /// A uniform pressure on a closed box has no net force and no net moment.
    #[test]
    fn uniform_pressure_on_a_closed_box_is_zero() {
        let m = box_mesh([2.0, 1.0, 0.5], [4, 3, 2]);
        let pressure = vec![3.0; m.faces().len()];
        let stresses = vec![[[0.0; 3]; 3]; m.faces().len()];
        let all: Vec<u16> = (0..6).collect();
        let w = wall_force(&m, &all, &pressure, &stresses, [0.3, 0.2, 0.1]).expect("force");
        assert_close(w.total(), [0.0; 3], 1e-12);
        assert_close(w.total_moment(), [0.0; 3], 1e-12);
    }

    /// A shear τ_xz = τ_zx = 0.2 on the floor (z = 0, S = −A ẑ) drags it along +x with force 0.2 A_total, and its
    /// moment about the origin is ∫ x × (0.2 x̂) dA = −0.2 ∫ y dA ẑ.
    #[test]
    fn shear_on_the_floor_drags_it_along() {
        let m = box_mesh([2.0, 1.0, 0.5], [4, 3, 2]);
        let pressure = vec![0.0; m.faces().len()];
        let tau = [[0.0, 0.0, 0.2], [0.0, 0.0, 0.0], [0.2, 0.0, 0.0]];
        let stresses = vec![tau; m.faces().len()];
        let w = wall_force(&m, &[0], &pressure, &stresses, [0.0; 3]).expect("force");
        assert_close(w.friction, [0.4, 0.0, 0.0], 1e-12);
        assert_close(w.pressure, [0.0; 3], 1e-12);
        let expected_moment = [0.0, 0.0, -0.2 * 1.0];
        assert_close(w.friction_moment, expected_moment, 1e-12);
    }

    /// Wrong lengths, a patch past the mesh and a non-finite moment point are refused.
    #[test]
    fn bad_input_is_refused() {
        let m = box_mesh([2.0, 1.0, 0.5], [4, 3, 2]);
        let pressure = vec![0.0; m.faces().len()];
        let stresses = vec![[[0.0; 3]; 3]; m.faces().len()];
        assert!(wall_force(&m, &[0], &pressure[1..], &stresses, [0.0; 3]).is_err());
        assert!(wall_force(&m, &[0], &pressure, &stresses[1..], [0.0; 3]).is_err());
        assert!(wall_force(&m, &[7], &pressure, &stresses, [0.0; 3]).is_err());
        assert!(wall_force(&m, &[0], &pressure, &stresses, [f64::NAN, 0.0, 0.0]).is_err());
    }
}
