//! The zone's pressure matrix in f64, applied by the device tests (x3 §5 T2).

use fieldcraft_fv::boundary::Boundaries;
use fieldcraft_fv::mesh::Mesh;

/// M_c = 4 V_c / (c² Δt²) per cell.
pub fn mass(mesh: &Mesh, sound_speed: f64, dt: f64) -> Vec<f64> {
    let per_volume = 4.0 / (sound_speed * sound_speed * dt * dt);
    mesh.volumes().iter().map(|v| per_volume * v).collect()
}

/// The face coefficients a_f of cell `c`: those to other cells (o, a_f) and the sum over its pressure-outflow faces.
fn couplings(mesh: &Mesh, boundaries: &Boundaries, c: usize) -> (Vec<(usize, f64)>, f64) {
    let mut cells = Vec::new();
    let mut outflow = 0.0;
    for &g in mesh.faces_of(c) {
        let face = &mesh.faces()[g as usize];
        match face.other(c) {
            Some(o) if o != c => cells.push((o, face.coeff)),
            Some(_) => {}
            None => {
                if boundaries.at_face(mesh, g as usize).and_then(|k| k.pressure()).is_some() {
                    outflow += face.coeff;
                }
            }
        }
    }
    (cells, outflow)
}

/// y = A x with A_cc = M_c + Σ a_f (over the couplings and outflow faces), A_co = −a_f.
pub fn apply(mesh: &Mesh, boundaries: &Boundaries, mass: &[f64], x: &[f64]) -> Vec<f64> {
    (0..mesh.cells())
        .map(|c| {
            let (cells, outflow) = couplings(mesh, boundaries, c);
            let own = mass[c] * x[c] + outflow * x[c];
            cells.iter().fold(own, |y, &(o, a)| y + a * (x[c] - x[o]))
        })
        .collect()
}

/// D_c = M_c + 2 Σ a_f over the couplings and the outflow faces: the Gershgorin diagonal of A.
pub fn diagonal(mesh: &Mesh, boundaries: &Boundaries, mass: &[f64]) -> Vec<f64> {
    (0..mesh.cells())
        .map(|c| {
            let (cells, outflow) = couplings(mesh, boundaries, c);
            mass[c] + 2.0 * (outflow + cells.iter().map(|&(_, a)| a).sum::<f64>())
        })
        .collect()
}
