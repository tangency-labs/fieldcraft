//! The two-node beam of a section whose principal axes are turned from its local ones, or whose shear centre is off its
//! centroid: channels, angles, tees.
//!
//! **Unknowns.** A section moves as a rigid figure in its plane. N acts at the centroid C, and the shear forces and the torque at
//! the shear centre S, where a shear force does not twist (Pilkey 2002, ch. 6), so the element is uncoupled in the axial
//! displacement of C and the transverse displacements of S. With s = (s_y, s_z) from C to S and the rotations θ,
//!
//! v_S = v − θ_x s_z, w_S = w + θ_x s_y,
//!
//! which is one matrix S: K = Sᵀ K_S S, M = Sᵀ M_S S, for the displacements of the centroid, where the nodes are
//! (J. S. Przemieniecki, *Theory of Matrix Structural Analysis*, McGraw-Hill 1968, ch. 5, for the congruence).
//!
//! **Bending.** Both planes at once: the deflections d = (v, w) and the slopes φ = (θ_z, −θ_y) have the moments E I φ′ and the
//! shear strains γ = d′ − φ = F V, with
//!
//! I = [I_z, I_yz; I_yz, I_y], F = [1/A_sy, c_yz/A; c_yz/A, 1/A_sz]/G
//!
//! (Pilkey 2002, ch. 1 and 6). γ is constant and φ quadratic in an element without loads, which gives the interdependent shape
//! functions of [`super`] with the number Φ = 12 E I/(G A_s L²) replaced by the matrix Φ = 12 F E I/L², and 1/(1 + Φ) by
//! (1 + Φ)⁻¹ in front. So one element is exact for end loads here too, and no turning to the principal axes is needed, which the
//! shear flexibility need not share. Euler–Bernoulli: Φ = 0, without shear strain and rotary inertia.
//!
//! **Mass.** The inertia of the translations is that of the centroid, v = v_S + θ_x s_z and w = w_S − θ_x s_y, so bending and torsion
//! vibrate together (J. M. Gere, Y. K. Lin, *Coupled vibrations of thin-walled beams of open cross section*, J. Appl. Mech.
//! 25:373–378, 1958, without their warping stiffness); the rotary inertia is ρ I and ρ (I_y + I_z).

use fieldcraft_model::{Asymmetry, BeamTheory};

use super::BeamSection;
use crate::dense::Matrix;
use crate::quadrature::gauss_legendre;

/// A 2 × 2 matrix over (v, w).
type Pair = [[f64; 2]; 2];
/// A row over the element's twelve unknowns.
type Row = [f64; 12];

fn times(a: Pair, b: Pair) -> Pair {
    [0, 1].map(|i| [0, 1].map(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j]))
}

fn inverse(a: Pair) -> Pair {
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    [[a[1][1] / det, -a[0][1] / det], [-a[1][0] / det, a[0][0] / det]]
}

/// The shear flexibility F of the section.
fn flexibility(section: &BeamSection, a: &Asymmetry) -> Pair {
    let (p, g) = (section.properties, section.shear_modulus);
    let across = a.shear_yz / (g * p.area);
    [[1.0 / (g * p.shear_y), across], [across, 1.0 / (g * p.shear_z)]]
}

/// Whether the section's bending and shear stiffnesses are positive in every direction.
pub(super) fn is_stiff(section: &BeamSection, a: &Asymmetry) -> bool {
    let (p, f) = (section.properties, flexibility(section, a));
    p.iy * p.iz > a.iyz * a.iyz && f[0][0] * f[1][1] > f[0][1] * f[1][0]
}

/// The torque about the shear centre of the section forces N, V_y, V_z, T, M_y, M_z about the centroid, in place of theirs.
pub(super) fn about_shear_centre([n, vy, vz, t, my, mz]: [f64; 6], a: &Asymmetry) -> [f64; 6] {
    let [y, z] = a.shear_centre;
    [n, vy, vz, t - y * vz + z * vy, my, mz]
}

/// (v, w) or its slopes from `blocks` at the deflections and the slopes of node 1, then of node 2.
fn rows([d1, s1, d2, s2]: [Pair; 4]) -> [Row; 2] {
    [0, 1].map(|i| {
        let (d1, s1, d2, s2) = (d1[i], s1[i], d2[i], s2[i]);
        // The slopes are θ_z and −θ_y.
        [0.0, d1[0], d1[1], 0.0, -s1[1], s1[0], 0.0, d2[0], d2[1], 0.0, -s2[1], s2[0]]
    })
}

/// k += w rowsᵀ c rows.
fn add(k: &mut Matrix, rows: &[Row; 2], c: Pair, w: f64) {
    for i in 0..12 {
        for j in 0..12 {
            let mut sum = 0.0;
            for a in 0..2 {
                for b in 0..2 {
                    sum += rows[a][i] * c[a][b] * rows[b][j];
                }
            }
            k.add(i, j, w * sum);
        }
    }
}

/// The interdependent shape functions of an element of length `l`: (v_S, w_S) and the slopes φ at the fraction x of it, as rows over
/// the unknowns at the shear centre.
struct Shapes {
    /// E I.
    bending: Pair,
    /// F; `None` without shear strain.
    sheared: Option<Pair>,
    phi: Pair,
    /// (1 + Φ)⁻¹.
    mu: Pair,
    l: f64,
}

impl Shapes {
    fn new(section: &BeamSection, a: &Asymmetry, l: f64) -> Shapes {
        let (p, e) = (section.properties, section.young);
        let bending = [[p.iz, a.iyz], [a.iyz, p.iy]].map(|r| r.map(|v| e * v));
        let sheared = match section.theory {
            BeamTheory::Timoshenko => Some(flexibility(section, a)),
            BeamTheory::EulerBernoulli => None,
        };
        let phi = sheared.map_or([[0.0; 2]; 2], |f| times(f, bending).map(|r| r.map(|v| 12.0 * v / (l * l))));
        let mu = inverse([[1.0 + phi[0][0], phi[0][1]], [phi[1][0], 1.0 + phi[1][1]]]);
        Shapes { bending, sheared, phi, mu, l }
    }

    /// c (1 + Φ)⁻¹ (a + b Φ)
    fn block(&self, c: f64, a: f64, b: f64) -> Pair {
        let phi = &self.phi;
        times(self.mu, [[a + b * phi[0][0], b * phi[0][1]], [b * phi[1][0], a + b * phi[1][1]]]).map(|r| r.map(|v| c * v))
    }

    fn deflection(&self, x: f64) -> [Row; 2] {
        let (x2, x3) = (x * x, x * x * x);
        rows([
            self.block(1.0, 2.0 * x3 - 3.0 * x2 + 1.0, 1.0 - x),
            self.block(self.l, x3 - 2.0 * x2 + x, 0.5 * (x - x2)),
            self.block(1.0, 3.0 * x2 - 2.0 * x3, x),
            self.block(self.l, x3 - x2, 0.5 * (x2 - x)),
        ])
    }

    fn slope(&self, x: f64) -> [Row; 2] {
        let x2 = x * x;
        rows([
            self.block(6.0 / self.l, x2 - x, 0.0),
            self.block(1.0, 3.0 * x2 - 4.0 * x + 1.0, 1.0 - x),
            self.block(6.0 / self.l, x - x2, 0.0),
            self.block(1.0, 3.0 * x2 - 2.0 * x, x),
        ])
    }
}

/// (v, w) of the centroid and the rotations θ at the fraction `t` of the length, for the local displacements `u` and a uniform force
/// `q` per length along (v, w) at the centroid: [`super::Beam::deflection`] with everything coupled. With x = tL and x′ = L − x
/// the clamped element adds d_S = (E I)⁻¹ q x² x′²/24 + F q x x′/2 and φ = (E I)⁻¹ q x x′ (x′ − x)/12, and the torque
/// m = s_z q_y − s_y q_z of q about the shear centre the twist m x x′/(2 G J): both solve E I φ″ + F⁻¹ (d_S′ − φ) = 0,
/// (F⁻¹ (d_S′ − φ))′ = −q and G J θ_x″ = −m, and are zero at the nodes.
pub(super) fn deflection(section: &BeamSection, a: &Asymmetry, l: f64, u: &Row, q: [f64; 2], t: f64) -> ([f64; 2], [f64; 3]) {
    let shapes = Shapes::new(section, a, l);
    let [sy, sz] = a.shear_centre;
    let (x, rest) = (t * l, (1.0 - t) * l);
    let about: Row = std::array::from_fn(|i| match i % 6 {
        1 => u[i] - sz * u[i + 2],
        2 => u[i] + sy * u[i + 1],
        _ => u[i],
    });
    let at = |rows: [Row; 2]| rows.map(|r| r.iter().zip(&about).map(|(n, u)| n * u).sum::<f64>());
    let on = |m: Pair| m.map(|r| r[0] * q[0] + r[1] * q[1]);
    let (bent, strain) = (on(inverse(shapes.bending)), shapes.sheared.map_or([0.0; 2], on));
    let (d, slope) = (at(shapes.deflection(t)), at(shapes.slope(t)));
    let d: [f64; 2] = std::array::from_fn(|i| d[i] + bent[i] * x * x * rest * rest / 24.0 + strain[i] * x * rest / 2.0);
    let slope: [f64; 2] = std::array::from_fn(|i| slope[i] + bent[i] * x * rest * (rest - x) / 12.0);
    let torque = sz * q[0] - sy * q[1];
    let twist = (1.0 - t) * u[3] + t * u[9] + torque * x * rest / (2.0 * section.shear_modulus * section.properties.torsion);
    ([d[0] + twist * sz, d[1] - twist * sy], [twist, -slope[1], slope[0]])
}

/// Local stiffness and consistent mass, 12 × 12, for the displacements of the centroid and the rotations at the ends.
pub(super) fn matrices(section: &BeamSection, a: &Asymmetry, l: f64, density: f64) -> (Matrix, Matrix) {
    let (p, e, g) = (section.properties, section.young, section.shear_modulus);
    let inertia = [[p.iz, a.iyz], [a.iyz, p.iy]];
    let shapes = Shapes::new(section, a, l);
    let shape = |c: f64, a: f64, b: f64| shapes.block(c, a, b);
    let (mut k, mut m) = (Matrix::zeros(12), Matrix::zeros(12));
    let [sy, sz] = a.shear_centre;
    for &(x, w) in gauss_legendre(4) {
        let (x, w) = (0.5 * (x + 1.0), 0.5 * w * l);
        let (x2, deflection, slope) = (x * x, shapes.deflection(x), shapes.slope(x));
        let curvature = rows([
            shape(6.0 / (l * l), 2.0 * x - 1.0, 0.0),
            shape(1.0 / l, 6.0 * x - 4.0, -1.0),
            shape(6.0 / (l * l), 1.0 - 2.0 * x, 0.0),
            shape(1.0 / l, 6.0 * x - 2.0, 1.0),
        ]);
        add(&mut k, &curvature, shapes.bending, w);
        if let Some(f) = shapes.sheared {
            let gradient = rows([
                shape(1.0 / l, 6.0 * (x2 - x), -1.0),
                shape(1.0, 3.0 * x2 - 4.0 * x + 1.0, 0.5 - x),
                shape(1.0 / l, 6.0 * (x - x2), 1.0),
                shape(1.0, 3.0 * x2 - 2.0 * x, x - 0.5),
            ]);
            let strain = [0, 1].map(|i| std::array::from_fn(|j| gradient[i][j] - slope[i][j]));
            add(&mut k, &strain, inverse(f), w);
            add(&mut m, &slope, inertia.map(|r| r.map(|v| density * v)), w);
        }
        // The centroid's, whose twist about the shear centre moves it.
        let mut centroid = deflection;
        for (node, share) in [(0, 1.0 - x), (6, x)] {
            centroid[0][node + 3] += sz * share;
            centroid[1][node + 3] -= sy * share;
        }
        let mass = density * p.area;
        add(&mut m, &centroid, [[mass, 0.0], [0.0, mass]], w);
    }
    for (dof, stiff, mass) in [(0, e * p.area / l, density * p.area * l), (3, g * p.torsion / l, density * (p.iy + p.iz) * l)] {
        for (i, j, sign, share) in [(dof, dof, 1.0, 2.0), (dof, dof + 6, -1.0, 1.0), (dof + 6, dof, -1.0, 1.0), (dof + 6, dof + 6, 1.0, 2.0)] {
            k.add(i, j, sign * stiff);
            m.add(i, j, share * mass / 6.0);
        }
    }
    (to_centroid(&k, a), to_centroid(&m, a))
}

/// Sᵀ A S.
fn to_centroid(a: &Matrix, asymmetry: &Asymmetry) -> Matrix {
    let [sy, sz] = asymmetry.shear_centre;
    // S differs from 1 in the twist's columns only.
    let arms = |i: usize| -> [(usize, f64); 3] {
        let node = i - i % 6;
        if i % 6 == 3 { [(i, 1.0), (node + 1, -sz), (node + 2, sy)] } else { [(i, 1.0), (i, 0.0), (i, 0.0)] }
    };
    let mut out = Matrix::zeros(12);
    for i in 0..12 {
        for j in 0..12 {
            let mut sum = 0.0;
            for (p, u) in arms(i) {
                for (q, v) in arms(j) {
                    sum += u * v * a.get(p, q);
                }
            }
            out.add(i, j, sum);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::BeamProperties;

    use super::super::Beam;
    use super::*;
    use crate::frame::{add as plus, cross};

    const YOUNG: f64 = 2.1e5;
    const SHEAR: f64 = YOUNG / 2.6;

    fn section(properties: BeamProperties, theory: BeamTheory) -> BeamSection {
        BeamSection { properties, young: YOUNG, shear_modulus: SHEAR, theory, poisson: 0.3, wall: None }
    }

    /// No symmetry at all: turned axes, coupled shear and a shear centre off the centroid both ways.
    fn skew() -> BeamProperties {
        let asymmetry = Some(Asymmetry { iyz: 4e5, shear_yz: 0.3, shear_centre: [-34.0, 12.0] });
        BeamProperties { area: 1480.0, iy: 2.0e6, iz: 3.6e5, torsion: 3.5e4, shear_y: 1480.0 / 2.4, shear_z: 1480.0 / 2.9, asymmetry }
    }

    /// A channel of thin walls, web 100 and flanges 50 between the walls' middle lines, 2 thick, by the formulas of thin walls;
    /// (from the web to the centroid, from the shear centre to the web).
    fn channel() -> (BeamProperties, f64, f64) {
        let (b, h, t) = (50.0f64, 100.0f64, 2.0f64);
        let area = (h + 2.0 * b) * t;
        let (inside, outside) = (b * b * t / area, 3.0 * b * b / (h + 6.0 * b));
        let iy = t * h.powi(3) / 12.0 + b * t * h * h / 2.0;
        let iz = 2.0 * (t * b.powi(3) / 12.0 + b * t * (0.5 * b - inside).powi(2)) + h * t * inside * inside;
        let asymmetry = Some(Asymmetry { iyz: 0.0, shear_yz: 0.0, shear_centre: [-inside - outside, 0.0] });
        let torsion = (h + 2.0 * b) * t.powi(3) / 3.0;
        (BeamProperties { area, iy, iz, torsion, shear_y: area / 3.0, shear_z: area / 2.0, asymmetry }, inside, outside)
    }

    /// The displacements (v, w, θ …) of the free end of a cantilever along x, clamped at the origin, under `load` at its centroid.
    fn tip(properties: BeamProperties, theory: BeamTheory, l: f64, load: [f64; 6]) -> Vec<f64> {
        let beam = Beam::new(&[[0.0; 3], [l, 0.0, 0.0]], [0.0, 1.0, 0.0], section(properties, theory)).unwrap();
        let (k, mut free) = (beam.stiffness(), Matrix::zeros(6));
        for i in 0..6 {
            for j in 0..6 {
                free.add(i, j, k.get(6 + i, 6 + j));
            }
        }
        let mut u = load.to_vec();
        crate::dense::Cholesky::new(&free).unwrap().solve(&mut u);
        u
    }

    fn close(got: f64, want: f64, tol: f64) -> bool {
        (got - want).abs() <= tol * want.abs()
    }

    /// Without asymmetry the coupled element is the uncoupled one.
    #[test]
    fn a_symmetric_section_has_the_same_matrices() {
        let none = Asymmetry { iyz: 0.0, shear_yz: 0.0, shear_centre: [0.0; 2] };
        let symmetric = BeamProperties { asymmetry: None, ..skew() };
        for theory in [BeamTheory::Timoshenko, BeamTheory::EulerBernoulli] {
            let s = section(symmetric, theory);
            let beam = Beam::new(&[[0.0; 3], [400.0, 0.0, 0.0]], [0.0, 1.0, 0.0], s).unwrap();
            let (want, got) = (beam.local(7.85), matrices(&s, &none, 400.0, 7.85));
            for (want, got) in [(want.0, got.0), (want.1, got.1)] {
                for i in 0..12 {
                    for j in 0..12 {
                        let scale = (want.get(i, i) * want.get(j, j)).sqrt();
                        assert!((want.get(i, j) - got.get(i, j)).abs() < 1e-12 * scale, "{i} {j}: {} {}", want.get(i, j), got.get(i, j));
                    }
                }
            }
        }
    }

    #[test]
    fn a_rigid_motion_gives_no_force_and_the_mass_is_the_centroids() {
        let xyz = [[100.0, -200.0, 300.0], [400.0, 100.0, 500.0]];
        let beam = Beam::new(&xyz, [0.0, 0.0, 1.0], section(skew(), BeamTheory::Timoshenko)).unwrap();
        let (k, m) = (beam.stiffness(), beam.mass(2.0));
        let weight = 2.0 * 1480.0 * beam.length();
        for c in 0..6 {
            let unit: [f64; 6] = std::array::from_fn(|i| f64::from(u8::from(i == c)));
            let (shift, turn) = ([unit[0], unit[1], unit[2]], [unit[3], unit[4], unit[5]]);
            let u: Vec<f64> = xyz.iter().flat_map(|x| [plus(shift, cross(turn, *x)), turn].concat()).collect();
            let size = u.iter().enumerate().map(|(i, v)| k.get(i, i) * v.abs()).fold(0.0, f64::max);
            assert!(k.mul_vec(&u).iter().all(|f| f.abs() < 1e-10 * size), "motion {c}");
            if c < 3 {
                // Accelerated evenly, the forces of inertia are the weight at the centroid: no moment about the axis.
                let f = m.mul_vec(&u);
                let along = [0, 1, 2].map(|d| f[d] + f[6 + d]);
                assert!((0..3).all(|d| (along[d] - weight * shift[d]).abs() < 1e-9 * weight));
                let x = beam.axes()[0];
                let twist: f64 = (0..3).map(|d| x[d] * (f[3 + d] + f[9 + d])).sum();
                assert!(twist.abs() < 1e-9 * weight, "{twist}");
            }
        }
    }

    /// Every displacement of a cantilever's end under every end load is virtual work's, from statics alone: ∫ f · F f′ dx.
    #[test]
    fn end_loads_are_exact_with_everything_coupled() {
        let (p, l) = (skew(), 500.0);
        let a = p.asymmetry.unwrap();
        // The section forces at x of a load at the end's centroid, the torque about the shear centre.
        let at = |f: [f64; 6], x: f64| {
            let arm = l - x;
            about_shear_centre([f[0], f[1], f[2], f[3], f[4] - arm * f[2], f[5] + arm * f[1]], &a)
        };
        let d = p.iy * p.iz - a.iyz * a.iyz;
        let work = |f: [f64; 6], g: [f64; 6]| -> f64 {
            gauss_legendre(4)
                .iter()
                .map(|&(x, w)| {
                    let x = 0.5 * l * (x + 1.0);
                    let (f, g) = (at(f, x), at(g, x));
                    // v″ and w″ times the moments E I has for them, M_z and −M_y.
                    let bending = (f[5] * p.iy * g[5] + a.iyz * (f[5] * g[4] + f[4] * g[5]) + f[4] * p.iz * g[4]) / (YOUNG * d);
                    let shear = (f[1] * g[1] / p.shear_y + f[2] * g[2] / p.shear_z + a.shear_yz / p.area * (f[1] * g[2] + f[2] * g[1])) / SHEAR;
                    0.5 * w * l * (f[0] * g[0] / (YOUNG * p.area) + shear + f[3] * g[3] / (SHEAR * p.torsion) + bending)
                })
                .sum()
        };
        let unit = |c: usize| -> [f64; 6] { std::array::from_fn(|i| f64::from(u8::from(i == c))) };
        for i in 0..6 {
            let u = tip(p, BeamTheory::Timoshenko, l, unit(i));
            for (j, got) in u.iter().enumerate() {
                let scale = (work(unit(i), unit(i)) * work(unit(j), unit(j))).sqrt();
                assert!((got - work(unit(i), unit(j))).abs() < 1e-10 * scale, "{i} {j}: {got} {}", work(unit(i), unit(j)));
            }
        }
    }

    /// A channel under a load in its web twists by P e L/(G J) with e = 3 b²/(h + 6 b) from the shear centre to the web
    /// (Timoshenko, *Strength of Materials, Part I*, 1955, ch. VII), and not at all under one through the shear centre.
    #[test]
    fn a_channel_loaded_in_its_web_twists() {
        let (p, inside, outside) = channel();
        let (l, load) = (1000.0, 10.0);
        // At the centroid: the load with its torque from where it acts.
        let twist = |y: f64| tip(p, BeamTheory::Timoshenko, l, [0.0, 0.0, load, load * y, 0.0, 0.0])[3];
        assert!((outside - 18.75).abs() < 1e-12);
        assert!(close(twist(-inside), load * outside * l / (SHEAR * p.torsion), 1e-10), "{}", twist(-inside));
        assert!(twist(-inside - outside).abs() < 1e-12 * twist(0.0).abs());
    }

    /// An equal angle loaded along one leg bends out of the load's plane: −I_yz/I_z of the deflection along it (Pilkey 2002, ch. 1), which for its
    /// principal axes at 45° is P L³/(6 E) (1/I₁ + 1/I₂) along the load.
    #[test]
    fn an_angle_bends_out_of_the_loads_plane() {
        // 50 × 50 × 5, its legs along +y and +z.
        let g =
            fieldcraft_model::outline::polygon_moments(&[vec![[0.0, 0.0], [50.0, 0.0], [50.0, 5.0], [5.0, 5.0], [5.0, 50.0], [0.0, 50.0]]]).unwrap();
        let s = 2.5 - g.centroid[0];
        let asymmetry = Some(Asymmetry { iyz: g.iyz, shear_yz: 0.0, shear_centre: [s, s] });
        let p = BeamProperties { area: g.area, iy: g.iy, iz: g.iz, torsion: 95.0 * 125.0 / 3.0, shear_y: g.area, shear_z: g.area, asymmetry };
        let (l, load) = (1000.0, 10.0);
        let u = tip(p, BeamTheory::EulerBernoulli, l, [0.0, 0.0, load, load * s, 0.0, 0.0]);
        let along = load * l.powi(3) / (6.0 * YOUNG) * (1.0 / (g.iy + g.iyz) + 1.0 / (g.iy - g.iyz));
        assert!(g.iyz < 0.0 && close(u[2], along, 1e-10), "{} {along}", u[2]);
        assert!(close(u[1] / u[2], -g.iyz / g.iz, 1e-10) && u[3].abs() < 1e-12, "{u:?}");
    }

    /// Under a uniform load and any motion of its ends, the drawn axis goes through the node that splitting the element puts at its
    /// middle, whose place follows from equilibrium alone.
    #[test]
    fn the_drawn_axis_is_the_split_elements() {
        let l = 500.0;
        let ends = [0.3, -0.2, 0.5, 0.004, -0.003, 0.002, -0.1, 0.4, 0.1, -0.002, 0.005, 0.001];
        let q = [3.0, -2.0, 5.0];
        for theory in [BeamTheory::Timoshenko, BeamTheory::EulerBernoulli] {
            let of = |from: f64, to: f64| Beam::new(&[[from, 0.0, 0.0], [to, 0.0, 0.0]], [0.0, 1.0, 0.0], section(skew(), theory)).unwrap();
            let halves = [of(0.0, 0.5 * l).stiffness(), of(0.5 * l, l).stiffness()];
            let mut k = Matrix::zeros(6);
            // Half the load is the middle node's, and the two halves' end moments cancel there.
            let mut middle: Vec<f64> = (0..6).map(|i| q.get(i).map_or(0.0, |q| 0.5 * l * q)).collect();
            for (i, load) in middle.iter_mut().enumerate() {
                for j in 0..6 {
                    k.add(i, j, halves[0].get(6 + i, 6 + j) + halves[1].get(i, j));
                    *load -= halves[0].get(6 + i, j) * ends[j] + halves[1].get(i, 6 + j) * ends[6 + j];
                }
            }
            crate::dense::Cholesky::new(&k).unwrap().solve(&mut middle);
            let drawn = of(0.0, l).deflection(&ends, q, 0.5).concat();
            for (i, (got, want)) in drawn.iter().zip(&middle).enumerate() {
                assert!((got - want).abs() < if i < 3 { 1e-9 } else { 1e-11 }, "{theory:?} {i}: {got} {want}");
            }
            for (t, node) in [(0.0, &ends[..6]), (1.0, &ends[6..])] {
                let drawn = of(0.0, l).deflection(&ends, q, t).concat();
                assert!(drawn.iter().zip(node).all(|(got, want)| (got - want).abs() < 1e-12), "{drawn:?}");
            }
        }
    }

    /// The section forces of a channel: the torque is about its shear centre, all along the beam.
    #[test]
    fn the_torque_is_about_the_shear_centre() {
        let (p, ..) = channel();
        let load = [3.0, 5.0, 7.0, 11.0, 13.0, 17.0];
        let end = tip(p, BeamTheory::Timoshenko, 200.0, load);
        let beam = Beam::new(&[[0.0; 3], [200.0, 0.0, 0.0]], [0.0, 1.0, 0.0], section(p, BeamTheory::Timoshenko)).unwrap();
        let u: Vec<f64> = [0.0; 6].into_iter().chain(end).collect();
        let forces = beam.forces(&u, [0.0; 3], None).unwrap();
        let [y, _] = p.asymmetry.unwrap().shear_centre;
        for end in forces.ends {
            assert!(close(end[3], 11.0 - y * 7.0, 1e-9) && close(end[0], 3.0, 1e-9) && close(end[2], 7.0, 1e-9), "{forces:?}");
        }
        assert!(close(forces.ends[1][4], 13.0, 1e-8) && close(forces.ends[0][4], 13.0 - 200.0 * 7.0, 1e-8), "{forces:?}");
    }
}
