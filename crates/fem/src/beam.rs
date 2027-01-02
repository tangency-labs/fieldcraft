//! The two-node Timoshenko beam (six degrees of freedom per node), with the section properties of
//! the model's beam profiles. (Axial-only members are the trusses of [`crate::truss`].)
//!
//! **Local axes.** x runs from node 1 to node 2; y is the section's orientation vector (the
//! profile's local 1 direction, its `width`) made normal to x; z = x × y (the profile's local 2
//! direction, its `height`). Degrees of freedom per node: translations along x, y, z, then
//! rotations about them; element matrices are built in local axes and rotated to the global ones
//! ([`crate::frame`]).
//!
//! **Beam.** Axial and torsional stiffness are the exact two-node ones (EA/L, GJ/L). Each section
//! names its bending theory ([`BeamTheory`]). Timoshenko (the default): each bending plane uses
//! the interdependent interpolation of the Timoshenko beam: cubic deflection and quadratic
//! rotation, coupled through Φ = 12 EI / (G A_s L²) so the shear strain is constant and the
//! element is exact for end loads (any number of elements gives the nodal displacements of
//! Timoshenko beam theory; J. S. Przemieniecki, *Theory of Matrix Structural Analysis*,
//! McGraw-Hill 1968, §5.6; Z. Friedman, J. B. Kosmatka, *An improved two-node Timoshenko beam
//! finite element*, Computers & Structures 47(3):473–481, 1993, whose shape functions are used
//! here). Euler–Bernoulli: Φ = 0, the cubic Hermite element of the classical theory, with no
//! shear strain energy and no rotary inertia of the cross-section in bending (Przemieniecki
//! 1968, §5.6; R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt, *Concepts and Applications of
//! Finite Element Analysis*, 4th ed., Wiley 2002, §2.3). With these functions w(ξ) and θ(ξ),
//! ξ = x/L, K = ∫ (EI θ'ᵀ θ' + G A_s (w' − θ)ᵀ (w' − θ)) dx and the consistent mass
//! M = ∫ (ρA N_wᵀ N_w + ρI N_θᵀ N_θ) dx (translational and rotary inertia) are integrated with
//! four Gauss points, exactly; Φ → 0 recovers the Euler–Bernoulli (Hermite) element. The
//! rotation about y is −dw/dx in the x–z plane, so that plane's rotations enter with a minus
//! sign. Lumped mass: half the mass on each node's translations, half the polar inertia on the
//! twist, and the consistent bending rotary diagonal scaled like the translations (Hinton, Rock &
//! Zienkiewicz 1976). End forces are K u minus the consistent loads of the element's body force,
//! reported as the section forces at each end (axial force N, shears V_y, V_z, torque T, moments
//! M_y, M_z on the cut whose outward normal is +x).
//!
//! **Pipes under pressure.** A beam whose profile is a pipe with a bore takes a pressure inside
//! and around it ([`crate::pipe`]): the axial pair (1 − 2ν) A A_w of the closed-end force and
//! the wall's Poisson strain as loads, the wall force N (the closed-end force is an external
//! load, the Poisson strain an initial one) and Lamé's radial and hoop stresses as results.
//!
//! **Section properties** are the profile's ([`fieldcraft_model::BeamProperties`], computed in
//! the model so the deck writers give other solvers the same numbers): area, second moments, the
//! torsion constant and the shear areas; the polar moment I_y + I_z is the rotary inertia of
//! torsion.
//!
//! **Asymmetric sections** (channels, angles, tees: [`fieldcraft_model::Asymmetry`]) couple the two bending planes, and bending with torsion:
//! [`asymmetric`]. Their nodes are at the centroid like every section's; N, M_y and M_z are about the centroid, and T is
//! the torque about the shear centre, the one that twists the beam and causes its shear stress.
//!
//! **2D models.** A beam in the XY plane of a 2D model keeps the in-plane block of these
//! matrices, Ux, Uy and Rz at each node: the plane frame element (Przemieniecki 1968, §5.6, with
//! the shear of the interdependent interpolation). The section's orientation is then along Z, so
//! Z is a principal axis of the profile and the block is uncoupled from Uz, Rx and Ry. The
//! solver takes the block (`fieldcraft_solver::system::structural_kinds`).

mod asymmetric;

use fieldcraft_model::{BeamProfile, BeamProperties, BeamTheory, Elastic};

use crate::dense::Matrix;
use crate::dof::{DofSet, ElementDofs};
use crate::frame::{
    Axes, Vec3, cross, dot, norm, rotate_matrix, rotate_to_global, rotate_to_local, scale, sub, to_global, to_local, translation, unit,
};
use crate::pipe::{PipePressure, PipeStress, PipeWall};
use crate::quadrature::gauss_legendre;
use crate::rotation::{self, Mat3};
use crate::{Error, Result};

/// The Young's and shear moduli and Poisson's ratio of an isotropic material.
/// (`what` names the section kind in errors.)
fn moduli(elastic: &Elastic, what: &str) -> Result<(f64, f64, f64)> {
    let (young, poisson) = crate::material::isotropic_constants(elastic, what)?;
    Ok((young, young / (2.0 * (1.0 + poisson)), poisson))
}

/// A beam section: profile properties and an isotropic material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeamSection {
    pub properties: BeamProperties,
    pub young: f64,
    pub shear_modulus: f64,
    pub theory: BeamTheory,
    pub poisson: f64,
    /// The wall of a pipe profile with a bore: what a pipe pressure acts on.
    pub wall: Option<PipeWall>,
}

impl BeamSection {
    pub fn new(profile: &BeamProfile, elastic: &Elastic, theory: BeamTheory) -> Result<BeamSection> {
        profile.validate().map_err(|e| Error::Invalid(e.to_string()))?;
        let (young, shear_modulus, poisson) = moduli(elastic, "beam")?;
        let section = BeamSection { properties: profile.properties(poisson), young, shear_modulus, theory, poisson, wall: PipeWall::of(profile) };
        if section.properties.asymmetry.is_some_and(|a| !asymmetric::is_stiff(&section, &a)) {
            return Err(Error::Invalid("the beam section's bending or shear stiffness is not positive in every direction".into()));
        }
        Ok(section)
    }
}

/// An axial force pair in local axes: `force` along +x at node 2, against it at node 1.
fn axial_pair(force: f64) -> [f64; 12] {
    let mut f = [0.0; 12];
    f[0] = -force;
    f[6] = force;
    f
}

/// The section forces at the two ends of a beam: N, V_y, V_z, T, M_y, M_z in the local axes at
/// each end (the same axes at both ends of a straight beam).
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct BeamForces {
    pub axes: [Axes; 2],
    pub ends: [[f64; 6]; 2],
}

impl BeamForces {
    /// The section forces at the fraction `t` (0 at node 1, 1 at node 2) of a straight element
    /// of length `length` that carries nothing between its nodes but a uniform load. The load per
    /// length is the difference of the end forces, so it need not be known: with
    /// F′ + q = 0 and M′ + e₁ × F = 0 along the axis (S. P. Timoshenko, *Strength of Materials,
    /// Part I*, 3rd ed., Van Nostrand 1955, ch. III), M_y′ = V_z and M_z′ = −V_y, the forces are
    /// linear and the bending moments are the line between their end values plus
    /// ±½ q L² t (1 − t).
    pub fn along(&self, length: f64, t: f64) -> [f64; 6] {
        let [a, b] = &self.ends;
        let mut out = [0.0; 6];
        for ((v, a), b) in out.iter_mut().zip(a).zip(b) {
            *v = a * (1.0 - t) + b * t;
        }
        let bulge = 0.5 * length * t * (1.0 - t);
        out[4] += (a[2] - b[2]) * bulge;
        out[5] -= (a[1] - b[1]) * bulge;
        out
    }

    /// Where a bending moment peaks between the nodes of that element: the fractions at which
    /// V_z (for M_y) and V_y (for M_z) pass through zero. A shear that is round-off beside its own
    /// plane's shear and moment, or in the last digits of the axial force, passes through none.
    pub fn moment_peaks(&self, length: f64) -> [Option<f64>; 2] {
        let largest = |c: usize| self.ends.iter().filter_map(|e| e.get(c)).fold(0.0f64, |m, v| m.max(v.abs()));
        // Each shear with the moment it bends.
        [(2, 4), (1, 5)].map(|(c, moment)| {
            // Half the digits: what is left of a shear that cancels in its own plane; and what a large axial
            // force leaves of itself on turned axes.
            let noise = f64::EPSILON.sqrt() * largest(c).max(largest(moment) / length) + 1e3 * f64::EPSILON * largest(0); // unit-factors: a multiple of round-off
            let [a, b] = self.ends.map(|e| e.get(c).copied().unwrap_or(0.0));
            (a * b < 0.0 && a.abs() > noise && b.abs() > noise).then(|| a / (a - b))
        })
    }

    /// The uniform force per length, in the local axes, on a straight element of length `length`
    /// whose end forces these are: F′ + q = 0.
    pub fn line_load(&self, length: f64) -> [f64; 3] {
        let [a, b] = &self.ends;
        [0, 1, 2].map(|c| (a[c] - b[c]) / length)
    }

    /// The same forces read from node 2 to node 1: the axes with x and z turned about, and with
    /// them the signs of V_y and M_y.
    pub fn reversed(&self) -> BeamForces {
        let [a, b] = self.ends;
        let turn = |[n, vy, vz, t, my, mz]: [f64; 6]| [n, -vy, vz, t, -my, mz];
        let axes = |[x, y, z]: Axes| [x.map(|v| -v), y, z.map(|v| -v)];
        BeamForces { axes: [axes(self.axes[1]), axes(self.axes[0])], ends: [turn(b), turn(a)] }
    }
}

/// The section stiffnesses: E A, G A_sy, G A_sz (axial strain, shear strains along y and z),
/// then G J, E I_y, E I_z (twist, curvatures about y and z).
pub(crate) fn section_stiffness(section: &BeamSection) -> ([f64; 3], [f64; 3]) {
    let (p, e, g) = (section.properties, section.young, section.shear_modulus);
    ([e * p.area, g * p.shear_y, g * p.shear_z], [g * p.torsion, e * p.iy, e * p.iz])
}

/// The interdependent shape functions of one bending plane at ξ = x/L: the deflection w and the
/// rotation θ per unit (w₁, θ₁, w₂, θ₂), with φ = 12 EI/(G A_s L²).
fn plane_shapes(phi: f64, l: f64, xi: f64) -> ([f64; 4], [f64; 4]) {
    let mu = 1.0 / (1.0 + phi);
    let x2 = xi * xi;
    let x3 = x2 * xi;
    let nw = [
        mu * (2.0 * x3 - 3.0 * x2 - phi * xi + 1.0 + phi),
        mu * l * (x3 - (2.0 + phi / 2.0) * x2 + (1.0 + phi / 2.0) * xi),
        -mu * (2.0 * x3 - 3.0 * x2 - phi * xi),
        mu * l * (x3 - (1.0 - phi / 2.0) * x2 - phi / 2.0 * xi),
    ];
    let nt =
        [mu * 6.0 / l * (x2 - xi), mu * (3.0 * x2 - (4.0 + phi) * xi + 1.0 + phi), -mu * 6.0 / l * (x2 - xi), mu * (3.0 * x2 - (2.0 - phi) * xi)];
    (nw, nt)
}

/// One bending plane's stiffness and mass (deflection, rotation at node 1, then node 2), with
/// θ = dw/dx in the plane's own convention.
fn bending_plane(ei: f64, shear: Option<f64>, rho_a: f64, rho_i: f64, l: f64) -> ([[f64; 4]; 4], [[f64; 4]; 4]) {
    let (phi, gas) = match shear {
        Some(gas) => (12.0 * ei / (gas * l * l), gas),
        None => (0.0, 0.0),
    };
    let mu = 1.0 / (1.0 + phi);
    let (mut k, mut m) = ([[0.0; 4]; 4], [[0.0; 4]; 4]);
    for &(x, w) in gauss_legendre(4) {
        let xi = 0.5 * (x + 1.0);
        let w = 0.5 * w * l;
        let x2 = xi * xi;
        let (nw, nt) = plane_shapes(phi, l, xi);
        // θ' and γ = w' − θ.
        let dt = [
            mu * 6.0 / (l * l) * (2.0 * xi - 1.0),
            mu / l * (6.0 * xi - 4.0 - phi),
            -mu * 6.0 / (l * l) * (2.0 * xi - 1.0),
            mu / l * (6.0 * xi - 2.0 + phi),
        ];
        let dw = [
            mu / l * (6.0 * x2 - 6.0 * xi - phi),
            mu * (3.0 * x2 - (4.0 + phi) * xi + 1.0 + phi / 2.0),
            -mu / l * (6.0 * x2 - 6.0 * xi - phi),
            mu * (3.0 * x2 - (2.0 - phi) * xi - phi / 2.0),
        ];
        let g: [f64; 4] = std::array::from_fn(|a| dw[a] - nt[a]);
        for a in 0..4 {
            for b in 0..4 {
                k[a][b] += w * (ei * dt[a] * dt[b] + gas * g[a] * g[b]);
                m[a][b] += w * (rho_a * nw[a] * nw[b] + rho_i * nt[a] * nt[b]);
            }
        }
    }
    (k, m)
}

/// A two-node beam element.
#[derive(Debug, Clone, Copy)]
pub struct Beam {
    axes: Axes,
    length: f64,
    section: BeamSection,
}

/// A line element's unit axis (node 1 to node 2) and length.
fn line_axis(xyz: &[[f64; 3]]) -> Result<(Vec3, f64)> {
    let [a, b] = xyz else {
        return Err(Error::Invalid(format!("a two-node line element has 2 nodes, got {}", xyz.len())));
    };
    fieldcraft_model::check_coordinates(xyz.as_flattened()).map_err(|e| Error::Invalid(e.to_string()))?;
    let d = sub(*b, *a);
    let length = norm(d);
    let ex = unit(d).ok_or_else(|| Error::Degenerate("a line element has zero length".into()))?;
    Ok((ex, length))
}

/// An orientation vector within this sine of the beam's axis is parallel to it.
const PARALLEL: f64 = fieldcraft_model::ORIENTATION_PARALLEL;

/// The largest rotation of a beam end relative to the corotational frame the element takes, 81°
/// (0.45 π). The corotational formulation assumes small rotations of the ends relative to the
/// element frame (Crisfield 1990; Battini & Pacoste 2002): the element's force is linear in them,
/// and its accuracy falls with their size well before a quarter turn. The frame follows the mean
/// of the two end section directors projected normal to the chord and the end rotations are
/// principal logarithms: near a quarter turn of deformation (bending or twist) the projection of
/// that mean vanishes or changes side, and near a half turn the logarithm's branch cut is
/// reached, so the frame and the force would jump. The element is refused past the limit (the
/// mesh is refined) instead of returning a force that reverses. The refusal sees the jump
/// because a node turns by at most 0.2 rad in an increment (the spin limit of the increment), so
/// no increment crosses the band from 81° to 99° around the quarter turn unseen.
const MAX_LOCAL_ROTATION: f64 = 0.45 * std::f64::consts::PI;

/// The section's local axes at a point of a beam whose unit tangent is `ex`: y is the
/// orientation vector made normal to x, z = x × y.
pub(crate) fn section_axes(ex: Vec3, orientation: Vec3) -> Result<Axes> {
    let o = unit(orientation).ok_or_else(|| Error::Invalid("a beam's orientation vector must be nonzero and finite".into()))?;
    let proj = sub(o, ex.map(|c| c * dot(o, ex)));
    let ey = unit(proj)
        .filter(|_| norm(proj) > PARALLEL)
        .ok_or_else(|| Error::Invalid("the beam section's orientation vector is parallel to the beam".into()))?;
    Ok([ex, ey, cross(ex, ey)])
}

/// The beam's local axes from its end points and orientation vector.
pub fn beam_axes(xyz: &[[f64; 3]], orientation: Vec3) -> Result<(Axes, f64)> {
    let (ex, length) = line_axis(xyz)?;
    Ok((section_axes(ex, orientation)?, length))
}

/// Result of evaluating a two-node beam element's internal forces in either the corotational
/// finite-rotation frame or the small-displacement frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CorotationalResponse {
    /// Nodal forces and moments in global axes: `[f_A, m_A, f_B, m_B]`.
    pub global_forces: [f64; 12],
    /// Section end forces `[N, V_y, V_z, T, M_y, M_z]` in the current local axes.
    pub forces: BeamForces,
    /// Mean centroidal Cauchy stress `[xx, yy, zz, xy, xz, yz]` in global axes.
    pub stress: [f64; 6],
    /// Mean centroidal strain `[xx, yy, zz, xy, xz, yz]` (engineering shears) in global axes.
    pub strain: [f64; 6],
    /// Current chord length between the two end nodes (the reference length for
    /// [`Beam::small_forces`] and the deformed chord length for [`Beam::corotational_forces`]).
    pub current_length: f64,
}

/// Antisymmetric and symmetric bending-rotational stiffnesses `(k_anti, k_sym)` for one plane
/// (interdependent Timoshenko or Euler–Bernoulli when `shear` is `None`) in a corotational frame.
fn bending_rotational_stiffness(ei: f64, shear: Option<f64>, length: f64) -> (f64, f64) {
    let phi = match shear {
        Some(gas) => 12.0 * ei / (gas * length * length),
        None => 0.0,
    };
    (ei / length, 6.0 * ei / (length * (1.0 + phi)))
}

impl Beam {
    pub fn new(xyz: &[[f64; 3]], orientation: Vec3, section: BeamSection) -> Result<Beam> {
        let (axes, length) = beam_axes(xyz, orientation)?;
        Ok(Beam { axes, length, section })
    }

    pub fn axes(&self) -> Axes {
        self.axes
    }

    pub fn length(&self) -> f64 {
        self.length
    }

    pub fn section(&self) -> &BeamSection {
        &self.section
    }

    /// The element's unknowns: three translations and three rotations per node.
    pub fn dofs(&self) -> ElementDofs {
        ElementDofs::new(DofSet::STRUCTURAL)
    }

    /// Local stiffness and consistent mass, 12 × 12.
    fn local(&self, density: f64) -> (Matrix, Matrix) {
        let (p, e, g, l) = (self.section.properties, self.section.young, self.section.shear_modulus, self.length);
        if let Some(a) = &p.asymmetry {
            return asymmetric::matrices(&self.section, a, l, density);
        }
        let (mut k, mut m) = (Matrix::zeros(12), Matrix::zeros(12));
        let pair = |k: &mut Matrix, m: &mut Matrix, dofs: [usize; 2], stiff: f64, mass: f64| {
            for (a, &i) in dofs.iter().enumerate() {
                for (b, &j) in dofs.iter().enumerate() {
                    k.add(i, j, if a == b { stiff } else { -stiff });
                    m.add(i, j, mass / 6.0 * if a == b { 2.0 } else { 1.0 });
                }
            }
        };
        pair(&mut k, &mut m, [0, 6], e * p.area / l, density * p.area * l);
        pair(&mut k, &mut m, [3, 9], g * p.torsion / l, density * (p.iy + p.iz) * l);
        // x–y plane: v and θ_z = dv/dx; x–z plane: w and θ_y = −dw/dx.
        let planes = [([1, 5, 7, 11], [1.0; 4], p.iz, p.shear_y), ([2, 4, 8, 10], [1.0, -1.0, 1.0, -1.0], p.iy, p.shear_z)];
        for (dofs, sign, i, shear) in planes {
            let (shear, rotary) = match self.section.theory {
                BeamTheory::Timoshenko => (Some(g * shear), density * i),
                BeamTheory::EulerBernoulli => (None, 0.0),
            };
            let (kp, mp) = bending_plane(e * i, shear, density * p.area, rotary, l);
            for a in 0..4 {
                for b in 0..4 {
                    k.add(dofs[a], dofs[b], sign[a] * sign[b] * kp[a][b]);
                    m.add(dofs[a], dofs[b], sign[a] * sign[b] * mp[a][b]);
                }
            }
        }
        (k, m)
    }

    pub fn stiffness(&self) -> Matrix {
        rotate_matrix(&self.local(0.0).0, &self.axes)
    }

    pub fn mass(&self, density: f64) -> Matrix {
        rotate_matrix(&self.local(density).1, &self.axes)
    }

    /// The lumped mass, block diagonal (3 × 3 rotation blocks) in global axes.
    pub fn lumped_mass(&self, density: f64) -> Matrix {
        let (_, m) = self.local(density);
        let (p, l) = (self.section.properties, self.length);
        let half = density * p.area * l / 2.0;
        let mut d = Matrix::zeros(12);
        // Bending rotations scaled like their plane's translations (equal in both planes).
        let scales = [(5, 1), (4, 2)].map(|(rotation, deflection)| {
            let scale = 2.0 * half / (m.get(deflection, deflection) + m.get(deflection + 6, deflection + 6));
            d.add(rotation, rotation, scale * m.get(rotation, rotation));
            d.add(rotation + 6, rotation + 6, scale * m.get(rotation + 6, rotation + 6));
            scale
        });
        if p.asymmetry.is_some() {
            // The product of inertia between them: scaled by both, the block stays positive.
            let scale = (scales[0] * scales[1]).sqrt();
            for (i, j) in [(4, 5), (5, 4), (10, 11), (11, 10)] {
                d.add(i, j, scale * m.get(i, j));
            }
        }
        for node in [0, 6] {
            for c in 0..3 {
                d.add(node + c, node + c, half);
            }
            d.add(node + 3, node + 3, density * (p.iy + p.iz) * l / 2.0);
        }
        rotate_matrix(&d, &self.axes)
    }

    /// Consistent nodal loads of a uniform force per volume b, in local axes: the consistent
    /// mass of unit density times the uniform nodal translation.
    fn local_body_force(&self, b: [f64; 3]) -> Vec<f64> {
        self.local(1.0).1.mul_vec(&translation(to_local(&self.axes, b), 2))
    }

    /// Consistent nodal forces and moments (global) of a uniform force per volume b.
    pub fn body_force(&self, b: [f64; 3]) -> Vec<f64> {
        rotate_to_global(&self.local_body_force(b), &self.axes)
    }

    /// The axial force pairs of a pipe pressure ([`crate::pipe`]): the closed-end force
    /// F = A A_w, and the force E A_w ε₀ = −2νA A_w of the wall's Poisson strain.
    fn pressure_pairs(&self, pressure: PipePressure) -> Result<[f64; 2]> {
        let end = self.wall()?.mean_transverse(pressure)? * self.section.properties.area;
        let pairs = [end, -2.0 * self.section.poisson * end];
        if pairs.iter().all(|f| f.is_finite()) { Ok(pairs) } else { Err(Error::Invalid("the loads of a pipe pressure are not finite".into())) }
    }

    fn wall(&self) -> Result<PipeWall> {
        self.section.wall.ok_or_else(|| Error::Invalid("a pipe pressure acts on a beam with a pipe profile that has a bore".into()))
    }

    /// Nodal forces (global, 12) of a pressure inside and around a pipe: the axial pair
    /// (1 − 2ν) A A_w of the closed-end force and the wall's Poisson strain.
    pub fn pressure_load(&self, pressure: PipePressure) -> Result<Vec<f64>> {
        let [end, poisson] = self.pressure_pairs(pressure)?;
        Ok(rotate_to_global(&axial_pair(end + poisson), &self.axes))
    }

    /// The wall stresses of a pipe under `pressure` whose end forces are `forces`.
    pub fn pipe_stress(&self, forces: &BeamForces, pressure: PipePressure) -> Result<PipeStress> {
        let wall = self.wall()?;
        let [inner, outer] = wall.radii();
        let (bore, outside) = (wall.stresses(pressure, inner)?, wall.stresses(pressure, outer)?);
        let area = self.section.properties.area;
        Ok(PipeStress { radial: [bore[0], outside[0]], hoop: [bore[1], outside[1]], axial: forces.ends.map(|end| end[0] / area) })
    }

    /// Section forces at the ends for the nodal displacements and rotations `u` (global, 12)
    /// under a uniform force per volume `body` acting on the element and, in a pipe, the
    /// pressure inside and around it: N is then the force in the wall.
    pub fn forces(&self, u: &[f64], body: [f64; 3], pressure: Option<PipePressure>) -> Result<BeamForces> {
        if u.len() != 12 {
            return Err(Error::Invalid(format!("{} values for a beam element with 12 degrees of freedom", u.len())));
        }
        // The wall's Poisson strain is an initial strain of the element; the closed-end force
        // is an external load, like a force at the nodes.
        let initial = match pressure {
            Some(p) => axial_pair(self.pressure_pairs(p)?[1]),
            None => [0.0; 12],
        };
        let ku = self.local(0.0).0.mul_vec(&rotate_to_local(u, &self.axes));
        let end: Vec<f64> = ku.iter().zip(self.local_body_force(body)).zip(initial).map(|((a, b), c)| a - b - c).collect();
        let at = |i: usize| end.get(i).copied().unwrap_or(0.0);
        let mut ends = [std::array::from_fn(|c| -at(c)), std::array::from_fn(|c| at(6 + c))];
        if let Some(a) = &self.section.properties.asymmetry {
            ends = ends.map(|f| asymmetric::about_shear_centre(f, a));
        }
        Ok(BeamForces { axes: [self.axes; 2], ends })
    }

    /// The displacement and the rotation of the axis at the fraction `t` of the length (global
    /// vectors), for the nodal displacements and rotations `u` (global, 12) and a uniform force
    /// `q` per length in the local axes ([`BeamForces::line_load`]).
    ///
    /// The element's own interpolation, which is the exact deflection between loaded nodes, plus
    /// that of the clamped element under q, which has no motion at its nodes: with x = tL and
    /// x' = L − x, w = q x² x'²/(24 EI) + q x x'/(2 G A_s) and θ = q x x' (x' − x)/(12 EI)
    /// across the axis, u = q x x'/(2 EA) along it (S. P. Timoshenko, *Strength of Materials,
    /// Part I*, 3rd ed., Van Nostrand 1955, ch. V and VI; the shear term is the area of the shear
    /// diagram over G A_s). The sum is Timoshenko's (or Euler–Bernoulli's) solution itself, on any
    /// number of elements. In an asymmetric section both planes and the twist are coupled
    /// (`asymmetric::deflection`).
    pub fn deflection(&self, u: &[f64; 12], q: [f64; 3], t: f64) -> [Vec3; 2] {
        let (p, e, g, l) = (self.section.properties, self.section.young, self.section.shear_modulus, self.length);
        let u = rotate_to_local(u, &self.axes);
        let at = |i: usize| u.get(i).copied().unwrap_or(0.0);
        let (x, rest) = (t * l, (1.0 - t) * l);
        let along = |i: usize| (1.0 - t) * at(i) + t * at(6 + i);
        let (mut shift, mut turn) = ([along(0) + q[0] * x * rest / (2.0 * e * p.area), 0.0, 0.0], [along(3), 0.0, 0.0]);
        if let Some(a) = &p.asymmetry {
            let (across, turn) = asymmetric::deflection(&self.section, a, l, &std::array::from_fn(at), [q[1], q[2]], t);
            return [to_global(&self.axes, [shift[0], across[0], across[1]]), to_global(&self.axes, turn)];
        }
        // As in [`Beam::local`]: v with θ_z = dv/dx, w with θ_y = −dw/dx.
        for (dofs, sign, c, i, area) in [([1, 5, 7, 11], 1.0, 1, p.iz, p.shear_y), ([2, 4, 8, 10], -1.0, 2, p.iy, p.shear_z)] {
            let ei = e * i;
            let shear = (self.section.theory == BeamTheory::Timoshenko).then_some(g * area);
            let (nw, nt) = plane_shapes(shear.map_or(0.0, |gas| 12.0 * ei / (gas * l * l)), l, t);
            let nodal = [at(dofs[0]), sign * at(dofs[1]), at(dofs[2]), sign * at(dofs[3])];
            let sum = |n: [f64; 4]| n.iter().zip(nodal).map(|(n, u)| n * u).sum::<f64>();
            let load = q[c];
            shift[c] = sum(nw) + load * x * x * rest * rest / (24.0 * ei) + shear.map_or(0.0, |gas| load * x * rest / (2.0 * gas));
            turn[3 - c] = sign * (sum(nt) + load * x * rest * (rest - x) / (12.0 * ei));
        }
        [to_global(&self.axes, shift), to_global(&self.axes, turn)]
    }

    /// Lumped translational mass `m_t = ½ ρ A L` and local-axis rotary inertias `[i_x, i_y, i_z]`
    /// per node for explicit time integration:
    /// - `i_x = ½ ρ (I_y + I_z) L`: half the polar rotary inertia about the beam's local axis `x`
    ///   (equals `½ ρ J L` for circular/pipe sections);
    /// - `i_y`, `i_z`: HRZ-scaled consistent bending rotary diagonal (Hinton, Rock & Zienkiewicz
    ///   1976) on the two transverse bending axes (`y` for `x–z` bending, `z` for `x–y` bending).
    pub fn lumped_mass_components(&self, density: f64) -> (f64, [f64; 3]) {
        let (p, e, g, l) = (self.section.properties, self.section.young, self.section.shear_modulus, self.length);
        let m_t = 0.5 * density * p.area * l;
        let i_x = 0.5 * density * (p.iy + p.iz) * l;
        let hrz = |i: f64, shear: f64| -> f64 {
            let (shear_opt, rotary) = match self.section.theory {
                BeamTheory::Timoshenko => (Some(g * shear), density * i),
                BeamTheory::EulerBernoulli => (None, 0.0),
            };
            let (_, mp) = bending_plane(e * i, shear_opt, density * p.area, rotary, l);
            let diag_sum = mp[0][0] + mp[2][2];
            if diag_sum > 0.0 { (2.0 * m_t / diag_sum) * mp[1][1] } else { 0.5 * density * i * l }
        };
        // x–z plane bends about local y (p.iy, p.shear_z); x–y plane bends about local z (p.iz, p.shear_y).
        let i_y = hrz(p.iy, p.shear_z);
        let i_z = hrz(p.iz, p.shear_y);
        (m_t, [i_x, i_y, i_z])
    }

    /// Global 3 × 3 symmetric rotary inertia tensor `Q_e diag(local_rotary) Q_eᵀ` per node from
    /// local-axis rotary inertias `[i_x, i_y, i_z]`.
    pub fn global_rotary_inertia(&self, local_rotary: [f64; 3]) -> Mat3 {
        let mut j = [[0.0; 3]; 3];
        for (a, &ia) in local_rotary.iter().enumerate() {
            let e = self.axes[a];
            for r in 0..3 {
                for c in 0..3 {
                    j[r][c] += ia * e[r] * e[c];
                }
            }
        }
        j
    }

    /// Exact maximum squared natural frequency ω²_max of the decoupled two-node element on lumped
    /// translational mass `m_t` and local-axis rotary inertias `m_r = [i_x, i_y, i_z]` at chord
    /// length `length`, covering axial, torsional, antisymmetric bending, and symmetric
    /// bending–shear modes.
    ///
    /// The corotational force takes its stiffnesses over the reference length `L₀` and only the
    /// lever arm of the transverse shear follows the chord. A deformed beam is therefore bounded
    /// with `length = min(chord, L₀)`: a stretched beam keeps its stiffness `E A / L₀` (a bound
    /// at the chord would be too low), a shortened one has the shorter lever arm.
    pub fn critical_frequency_bound(&self, m_t: f64, m_r: [f64; 3], length: f64) -> f64 {
        self.frequency_bound(m_t, m_r, length, false)
    }

    /// [`Beam::critical_frequency_bound`] for a beam of a 2D plane model, where only Ux, Uy and
    /// Rz move. The section's orientation is along Z, so the axial mode and the bending in the
    /// section's x–z plane (about local y) are active; the torsional mode and the bending about
    /// local z move Uz, Rx and Ry, which a 2D model holds at zero.
    pub fn critical_frequency_bound_planar(&self, m_t: f64, m_r: [f64; 3], length: f64) -> f64 {
        self.frequency_bound(m_t, m_r, length, true)
    }

    fn frequency_bound(&self, m_t: f64, m_r: [f64; 3], length: f64, planar: bool) -> f64 {
        let (p, e, g) = (self.section.properties, self.section.young, self.section.shear_modulus);
        let omega_axial2 = 2.0 * (e * p.area / length) / m_t;
        let omega_torsion2 = 2.0 * (g * p.torsion / length) / m_r[0];
        let mut worst = if planar { omega_axial2 } else { omega_axial2.max(omega_torsion2) };
        // x–y plane bends about local z (m_r[2]); x–z plane bends about local y (m_r[1]).
        let planes = [(p.iz, p.shear_y, m_r[2]), (p.iy, p.shear_z, m_r[1])];
        for (i, shear, mr) in planes.into_iter().skip(usize::from(planar)) {
            let shear_opt = match self.section.theory {
                BeamTheory::Timoshenko => Some(g * shear),
                BeamTheory::EulerBernoulli => None,
            };
            let (k_anti, k_sym) = bending_rotational_stiffness(e * i, shear_opt, length);
            let omega_anti2 = 2.0 * k_anti / mr;
            let omega_sym2 = k_sym * (4.0 / (length * length * m_t) + 1.0 / mr);
            worst = worst.max(omega_anti2).max(omega_sym2);
        }
        worst
    }

    /// Small-displacement internal forces, section forces, and centroidal stress/strain for global
    /// nodal displacements and rotations `u` (`[u_A, θ_A, u_B, θ_B]`).
    ///
    /// Evaluates `K_local u_local` directly from the closed-form axial, torsional, and
    /// interdependent Timoshenko / Euler–Bernoulli bending stiffnesses without allocating: those of a symmetric
    /// section, so the explicit solver, which calls this, refuses an asymmetric one by name before it starts.
    pub fn small_forces(&self, u: &[f64; 12]) -> CorotationalResponse {
        let mut u_local = [0.0; 12];
        for blk in 0..4 {
            let v = [u[3 * blk], u[3 * blk + 1], u[3 * blk + 2]];
            let loc = to_local(&self.axes, v);
            u_local[3 * blk] = loc[0];
            u_local[3 * blk + 1] = loc[1];
            u_local[3 * blk + 2] = loc[2];
        }
        let (p, e, g, l) = (self.section.properties, self.section.young, self.section.shear_modulus, self.length);
        let mut f_local = [0.0; 12];
        let n_force = (e * p.area / l) * (u_local[6] - u_local[0]);
        f_local[0] = -n_force;
        f_local[6] = n_force;
        let torque = (g * p.torsion / l) * (u_local[9] - u_local[3]);
        f_local[3] = -torque;
        f_local[9] = torque;

        // x–y plane: v = u_1, u_7 and θ_z = u_5, u_11 (sign = +1);
        // x–z plane: w = u_2, u_8 and θ_y = -dw/dx = u_4, u_10 (sign = -1 on rotations).
        let planes = [([1, 5, 7, 11], 1.0, p.iz, p.shear_y), ([2, 4, 8, 10], -1.0, p.iy, p.shear_z)];
        for ([w0, t0, w1, t1], s, inertia, shear_area) in planes {
            let shear = match self.section.theory {
                BeamTheory::Timoshenko => Some(g * shear_area),
                BeamTheory::EulerBernoulli => None,
            };
            let (k_anti, k_sym) = bending_rotational_stiffness(e * inertia, shear, l);
            let wa = u_local[w0];
            let ta = s * u_local[t0];
            let wb = u_local[w1];
            let tb = s * u_local[t1];
            let m_sym = 0.5 * k_sym * (ta + tb - 2.0 * (wb - wa) / l);
            let m_anti = k_anti * (tb - ta);
            let shear_v = 2.0 * m_sym / l;
            f_local[w0] = shear_v;
            f_local[w1] = -shear_v;
            f_local[t0] = s * (m_sym - m_anti);
            f_local[t1] = s * (m_sym + m_anti);
        }

        let mut global_forces = [0.0; 12];
        for blk in 0..4 {
            let loc = [f_local[3 * blk], f_local[3 * blk + 1], f_local[3 * blk + 2]];
            let glob = [
                self.axes[0][0] * loc[0] + self.axes[1][0] * loc[1] + self.axes[2][0] * loc[2],
                self.axes[0][1] * loc[0] + self.axes[1][1] * loc[1] + self.axes[2][1] * loc[2],
                self.axes[0][2] * loc[0] + self.axes[1][2] * loc[1] + self.axes[2][2] * loc[2],
            ];
            global_forces[3 * blk] = glob[0];
            global_forces[3 * blk + 1] = glob[1];
            global_forces[3 * blk + 2] = glob[2];
        }
        let forces = BeamForces { axes: [self.axes; 2], ends: [std::array::from_fn(|c| -f_local[c]), std::array::from_fn(|c| f_local[6 + c])] };
        let (n, vy, vz) = (f_local[6], f_local[7], f_local[8]);
        let eps_a = (u_local[6] - u_local[0]) / l;
        let (stress, strain) = self.centroidal_stress_strain(&self.axes, n, vy, vz, eps_a);
        CorotationalResponse { global_forces, forces, stress, strain, current_length: l }
    }

    /// Corotational finite-rotation internal forces (Belytschko & Schwer 1977; Crisfield 1990)
    /// at deformed nodal positions `x` and nodal orientation matrices `triads` in SO(3).
    ///
    /// Deformational nodal rotations are extracted in the corotational element frame via
    /// `log_so3(Q_eᵀ R_I Q_e⁰)`, giving zero strain and zero internal force identically under any
    /// rigid-body translation and finite 3D rotation. Transverse shear forces use the current chord
    /// length `L`, preserving exact moment equilibrium in the deformed configuration.
    ///
    /// The element is a small-strain beam in a large-motion frame: its end rotations relative to
    /// the corotational frame must stay below [`MAX_LOCAL_ROTATION`] (81°), else the call fails
    /// with [`Error::Degenerate`]. The spatial moments are the local ones rotated to the global
    /// axes: they are the work-conjugates of the local rotations to first order in them, so the
    /// energy of a closed cycle of finite local rotations is exact to second order in the local
    /// rotation only.
    pub fn corotational_forces(&self, x: [[f64; 3]; 2], triads: [Mat3; 2]) -> Result<CorotationalResponse> {
        if self.section.properties.asymmetry.is_some() {
            return Err(Error::NotSupported(format!("{} in large rotations", fieldcraft_model::ASYMMETRIC)));
        }
        let d = sub(x[1], x[0]);
        let l = norm(d);
        let e1 = unit(d).ok_or_else(|| Error::Degenerate("corotational beam element has collapsed to zero length".into()))?;
        if triads.iter().flatten().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Degenerate("a corotational beam end rotation is not finite".into()));
        }
        let p2a = rotation::apply(&triads[0], &self.axes[1]);
        let p2b = rotation::apply(&triads[1], &self.axes[1]);
        let p2_avg = [0, 1, 2].map(|k| 0.5 * (p2a[k] + p2b[k]));
        let proj2 = sub(p2_avg, scale(e1, dot(p2_avg, e1)));
        let e2 = if norm(proj2) > PARALLEL {
            unit(proj2).ok_or_else(|| Error::Degenerate("corotational beam cross-section frame is degenerate".into()))?
        } else {
            let p3a = rotation::apply(&triads[0], &self.axes[2]);
            let p3b = rotation::apply(&triads[1], &self.axes[2]);
            let p3_avg = [0, 1, 2].map(|k| 0.5 * (p3a[k] + p3b[k]));
            let proj3 = sub(p3_avg, scale(e1, dot(p3_avg, e1)));
            let e3_fb = unit(proj3).ok_or_else(|| Error::Degenerate("corotational beam cross-section frame is degenerate".into()))?;
            cross(e3_fb, e1)
        };
        let axes: Axes = [e1, e2, cross(e1, e2)];
        // Q_eᵀ R_I Q_e⁰: `axes` has rows e_a (so `axes` = Q_eᵀ), `axes0`ᵀ = Q_e⁰.
        let q0 = rotation::transpose(&self.axes);
        let ta = rotation::log_so3(&rotation::mul(&axes, &rotation::mul(&triads[0], &q0)));
        let tb = rotation::log_so3(&rotation::mul(&axes, &rotation::mul(&triads[1], &q0)));
        if [norm(ta), norm(tb)].into_iter().any(|r| !r.is_finite() || r > MAX_LOCAL_ROTATION) {
            return Err(Error::Degenerate(format!(
                "a corotational beam element's end rotation relative to its chord frame exceeds {:.0} degrees (or is not finite): refine the mesh so each element deforms less",
                MAX_LOCAL_ROTATION.to_degrees()
            )));
        }

        let (p, e, g, l0) = (self.section.properties, self.section.young, self.section.shear_modulus, self.length);
        let eps_a = (l - l0) / l0;
        let n = e * p.area * eps_a;
        let t = g * p.torsion / l0 * (tb[0] - ta[0]);
        let (shear_y, shear_z) = match self.section.theory {
            BeamTheory::Timoshenko => (Some(g * p.shear_y), Some(g * p.shear_z)),
            BeamTheory::EulerBernoulli => (None, None),
        };
        let bend_moments = |ei: f64, shear: Option<f64>, a: f64, b: f64| -> (f64, f64) {
            let (k_anti, k_sym) = bending_rotational_stiffness(ei, shear, l0);
            let m_s = k_sym * 0.5 * (a + b);
            let m_a = k_anti * (b - a);
            (m_s - m_a, m_s + m_a)
        };
        let (m3a, m3b) = bend_moments(e * p.iz, shear_y, ta[2], tb[2]);
        let (m2a, m2b) = bend_moments(e * p.iy, shear_z, ta[1], tb[1]);
        let vy = -(m3a + m3b) / l;
        let vz = (m2a + m2b) / l;
        let f_local = [-n, -vy, -vz, -t, m2a, m3a, n, vy, vz, t, m2b, m3b];
        let mut global_forces = [0.0; 12];
        for blk in 0..4 {
            let g_vec = to_global(&axes, [f_local[3 * blk], f_local[3 * blk + 1], f_local[3 * blk + 2]]);
            for c in 0..3 {
                global_forces[3 * blk + c] = g_vec[c];
            }
        }
        let forces = BeamForces { axes: [axes; 2], ends: [std::array::from_fn(|c| -f_local[c]), std::array::from_fn(|c| f_local[6 + c])] };
        let (stress, strain) = self.centroidal_stress_strain(&axes, n, vy, vz, eps_a);
        Ok(CorotationalResponse { global_forces, forces, stress, strain, current_length: l })
    }

    /// Global centroidal stress and engineering strain 6-vectors from local section resultants.
    fn centroidal_stress_strain(&self, axes: &Axes, n: f64, vy: f64, vz: f64, eps_a: f64) -> ([f64; 6], [f64; 6]) {
        let (p, g) = (self.section.properties, self.section.shear_modulus);
        let s_local = [n / p.area, 0.0, 0.0, vy / p.shear_y, vz / p.shear_z, 0.0];
        let (gam_y, gam_z) = match self.section.theory {
            BeamTheory::Timoshenko => (vy / (g * p.shear_y), vz / (g * p.shear_z)),
            BeamTheory::EulerBernoulli => (0.0, 0.0),
        };
        let e_local = [eps_a, 0.0, 0.0, gam_y, gam_z, 0.0];
        let r_t = rotation::transpose(axes);
        (rotation::rotate(&r_t, &s_local), rotation::rotate_strain(&r_t, &e_local))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::add;

    const STEEL: Elastic = Elastic::Isotropic { young: 210e3, poisson: 0.3 };

    /// Rigid translations and rotations about a point give no force.
    fn rigid_motions(xyz: &[[f64; 3]]) -> Vec<Vec<f64>> {
        (0..6)
            .map(|m| {
                xyz.iter()
                    .flat_map(|x| {
                        let mut d = [0.0; 6];
                        if m < 3 {
                            d[m] = 1.0;
                        } else {
                            let mut w = [0.0; 3];
                            w[m - 3] = 1.0;
                            let t = cross(w, *x);
                            d[..3].copy_from_slice(&t);
                            d[3..].copy_from_slice(&w);
                        }
                        d
                    })
                    .collect()
            })
            .collect()
    }

    /// A small moment peaks between the nodes also beside a large axial force; a shear that is only what is left of
    /// one gives no peak.
    #[test]
    fn a_large_axial_force_hides_no_moment_peak() {
        let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        for n in [0.0, 1e9] {
            let forces = BeamForces { axes: [axes; 2], ends: [[n, 0.0, -1.0, 0.0, 0.0, 0.0], [n, 0.0, 1.0, 0.0, 0.0, 0.0]] };
            assert_eq!(forces.moment_peaks(10.0), [Some(0.5), None], "{n}");
            assert_eq!(forces.along(10.0, 0.5)[4], -2.5);
        }
        let left = BeamForces { axes: [axes; 2], ends: [[1e9, 1e-9, -1e-9, 0.0, 50.0, 0.0], [1e9, -1e-9, 1e-9, 0.0, 50.0, 0.0]] };
        assert_eq!(left.moment_peaks(10.0), [None, None]);
    }

    /// The drawn deflection is the beam equations' solution: for any motion of the nodes under a
    /// uniform load, its curvatures times E I and its twist are the moments of
    /// [`BeamForces::along`], its slope less its rotation the shears over G A_s, its stretch the
    /// axial force; and at the nodes it is their motion.
    #[test]
    fn the_deflection_solves_the_beam_equations() {
        let profile = BeamProfile::Rectangle { width: 30.0, height: 50.0 };
        let xyz = [[10.0, 20.0, 30.0], [310.0, 420.0, 30.0]];
        for theory in [BeamTheory::Timoshenko, BeamTheory::EulerBernoulli] {
            let section = BeamSection::new(&profile, &STEEL, theory).unwrap();
            let beam = Beam::new(&xyz, [0.2, 0.1, 1.0], section).unwrap();
            let (l, axes, p) = (beam.length(), beam.axes(), section.properties);
            let u = [0.3, -0.2, 0.5, 1e-3, -2e-3, 3e-3, -0.1, 0.4, 0.2, -1.5e-3, 2.5e-3, 0.7e-3];
            let body = [0.01, -0.02, 0.03];
            let forces = beam.forces(&u, body, None).unwrap();
            let q = forces.line_load(l);
            for (a, b) in q.iter().zip(to_local(&axes, body.map(|b| b * p.area))) {
                assert!((a - b).abs() < 1e-6 * b.abs(), "{q:?}");
            }
            let at = |t: f64| beam.deflection(&u, q, t).map(|v| to_local(&axes, v));
            for (t, node) in [(0.0, 0), (1.0, 6)] {
                let [shift, turn] = beam.deflection(&u, q, t);
                assert!((0..3).all(|c| (shift[c] - u[node + c]).abs() < 1e-12 && (turn[c] - u[node + 3 + c]).abs() < 1e-12));
            }
            let h = 1e-4;
            for k in 1..10 {
                let t = f64::from(k) / 10.0;
                let [_, turn] = at(t);
                let ([s0, r0], [s1, r1]) = (at(t - h), at(t + h));
                let rate = |a: Vec3, b: Vec3, c: usize| (b[c] - a[c]) / (2.0 * h * l);
                let [n, vy, vz, torque, my, mz] = forces.along(l, t);
                let (e, g) = (section.young, section.shear_modulus);
                let shear = |v: f64, area: f64| if theory == BeamTheory::Timoshenko { v / (g * area) } else { 0.0 };
                for (what, got, want, size) in [
                    ("N", e * p.area * rate(s0, s1, 0), n, n.abs()),
                    ("T", g * p.torsion * rate(r0, r1, 0), torque, torque.abs()),
                    ("M_y", e * p.iy * rate(r0, r1, 1), my, forces.ends[0][4].abs()),
                    ("M_z", e * p.iz * rate(r0, r1, 2), mz, forces.ends[0][5].abs()),
                    ("V_y", rate(s0, s1, 1) - turn[2], shear(vy, p.shear_y), 1e-2),
                    ("V_z", rate(s0, s1, 2) + turn[1], shear(vz, p.shear_z), 1e-2),
                ] {
                    assert!((got - want).abs() < 1e-5 * size.max(1e-9), "{theory:?} {what} at {t}: {got}, not {want}");
                }
            }
        }
    }

    #[test]
    fn one_beam_element_is_exact_for_a_tip_load() {
        // Cantilever along a skew axis; tip force along the local z axis: δ = PL³/3EI + PL/(G A_s).
        let profile = BeamProfile::Rectangle { width: 3.0, height: 5.0 };
        let section = BeamSection::new(&profile, &STEEL, BeamTheory::Timoshenko).unwrap();
        let xyz = [[1.0, 2.0, 3.0], [41.0, 32.0, 3.0]];
        let beam = Beam::new(&xyz, [0.0, 0.0, 1.0], section).unwrap();
        let l = beam.length();
        assert!((l - 50.0).abs() < 1e-12);
        let k = beam.stiffness();
        for r in rigid_motions(&xyz) {
            let f = k.mul_vec(&r);
            assert!(f.iter().all(|v| v.abs() < 1e-6), "{f:?}");
        }
        // Clamp node 1: solve the 6 × 6 block of node 2 for a unit force along local z.
        let axes = beam.axes();
        let mut k22 = Matrix::zeros(6);
        for i in 0..6 {
            for j in 0..6 {
                k22.add(i, j, k.get(6 + i, 6 + j));
            }
        }
        let mut f = vec![0.0; 6];
        f[..3].copy_from_slice(&axes[2]);
        crate::dense::Cholesky::new(&k22).unwrap().solve(&mut f);
        let p = section.properties;
        let want = l.powi(3) / (3.0 * section.young * p.iy) + l / (section.shear_modulus * p.shear_z);
        let got = dot([f[0], f[1], f[2]], axes[2]);
        assert!((got - want).abs() < 1e-12 * want, "{got} vs {want}");
        // Section forces at the clamp: V_z = 1, M_y = −L (the moment about y of a +z load at +x).
        let mut u = vec![0.0; 12];
        u[6..].copy_from_slice(&f);
        let forces = beam.forces(&u, [0.0; 3], None).unwrap();
        assert!((forces.ends[0][2] - 1.0).abs() < 1e-9 && (forces.ends[0][4] + l).abs() < 1e-8, "{forces:?}");
        assert!((forces.ends[1][2] - 1.0).abs() < 1e-9 && forces.ends[1][4].abs() < 1e-8, "{forces:?}");
        // Mass: the translational entries sum to the mass along each direction.
        let m = beam.mass(7.8e-9);
        let total = 7.8e-9 * p.area * l;
        for d in 0..3 {
            let s: f64 = [d, 6 + d].iter().flat_map(|&i| [d, 6 + d].map(|j| m.get(i, j))).sum();
            assert!((s - total).abs() < 1e-12 * total, "{s} {total}");
        }
        let lumped = beam.lumped_mass(7.8e-9);
        assert!((lumped.get(0, 0) - total / 2.0).abs() < 1e-12 * total);
        assert!(Beam::new(&xyz, [40.0, 30.0, 0.0], section).is_err(), "orientation along the axis");
        assert!(Beam::new(&[xyz[0], xyz[0]], [0.0, 0.0, 1.0], section).is_err(), "zero length");
    }

    #[test]
    fn shear_rigid_bending_plane_is_the_hermite_element() {
        let (ei, rho_a, l): (f64, f64, f64) = (3.0e5, 2.5e-3, 7.0);
        let (k, m) = bending_plane(ei, None, rho_a, 0.0, l);
        let kc = ei / l.powi(3);
        let want_k = [
            [12.0, 6.0 * l, -12.0, 6.0 * l],
            [6.0 * l, 4.0 * l * l, -6.0 * l, 2.0 * l * l],
            [-12.0, -6.0 * l, 12.0, -6.0 * l],
            [6.0 * l, 2.0 * l * l, -6.0 * l, 4.0 * l * l],
        ];
        let mc = rho_a * l / 420.0;
        let want_m = [
            [156.0, 22.0 * l, 54.0, -13.0 * l],
            [22.0 * l, 4.0 * l * l, 13.0 * l, -3.0 * l * l],
            [54.0, 13.0 * l, 156.0, -22.0 * l],
            [-13.0 * l, -3.0 * l * l, -22.0 * l, 4.0 * l * l],
        ];
        let (mut ek, mut em) = (0.0f64, 0.0f64);
        for a in 0..4 {
            for b in 0..4 {
                ek = ek.max((k[a][b] - kc * want_k[a][b]).abs() / (kc * want_k[a][b]).abs());
                em = em.max((m[a][b] - mc * want_m[a][b]).abs() / (mc * want_m[a][b]).abs());
            }
        }
        assert!(ek < 1e-12 && em < 1e-12, "{ek} {em}");
        // One element, clamped: the tip deflection under a tip force is L³/(3 E I), no shear term.
        let profile = BeamProfile::Rectangle { width: 3.0, height: 5.0 };
        let section = BeamSection::new(&profile, &STEEL, BeamTheory::EulerBernoulli).unwrap();
        let xyz = [[1.0, 2.0, 3.0], [41.0, 32.0, 3.0]];
        let beam = Beam::new(&xyz, [0.0, 0.0, 1.0], section).unwrap();
        let (kg, axes, len) = (beam.stiffness(), beam.axes(), beam.length());
        let mut k22 = Matrix::zeros(6);
        for i in 0..6 {
            for j in 0..6 {
                k22.add(i, j, kg.get(6 + i, 6 + j));
            }
        }
        let mut f = vec![0.0; 6];
        f[..3].copy_from_slice(&axes[2]);
        crate::dense::Cholesky::new(&k22).unwrap().solve(&mut f);
        let want = len.powi(3) / (3.0 * section.young * section.properties.iy);
        let got = dot([f[0], f[1], f[2]], axes[2]);
        assert!((got - want).abs() < 1e-12 * want, "{got} vs {want}");
        // Lumped rotary inertia of bending: ρ A L³ / 78 per node (the consistent diagonal scaled like the translations).
        let rho = 7.8e-9;
        let lumped = Beam::new(&[[0.0; 3], [len, 0.0, 0.0]], [0.0, 1.0, 0.0], section).unwrap().lumped_mass(rho);
        let want = rho * section.properties.area * len.powi(3) / 78.0;
        assert!((lumped.get(4, 4) - want).abs() < 1e-12 * want && (lumped.get(5, 5) - want).abs() < 1e-12 * want);
    }

    #[test]
    fn a_closed_pipe_under_pressure_stretches_and_carries_the_end_force() {
        // a = 10, b = 20, p_i = 100, p_o = 40: Lamé's A = −20 (Timoshenko & Goodier 1970, §28).
        let profile = BeamProfile::Pipe { radius: 20.0, thickness: 10.0 };
        let section = BeamSection::new(&profile, &STEEL, BeamTheory::Timoshenko).unwrap();
        let xyz = [[1.0, 2.0, 3.0], [41.0, 32.0, 3.0]];
        let beam = Beam::new(&xyz, [0.0, 0.0, 1.0], section).unwrap();
        let pressure = PipePressure { internal: 100.0, external: 40.0 };
        let (mean, area, nu, l) = (-20.0, section.properties.area, 0.3, beam.length());
        let scale = (mean * area).abs();
        // The load: the pair (1 − 2ν) A A_w along the axis, no moments.
        let f = beam.pressure_load(pressure).unwrap();
        let axis = beam.axes()[0];
        let pair = (1.0 - 2.0 * nu) * mean * area;
        for c in 0..3 {
            assert!((f[c] + pair * axis[c]).abs() < 1e-12 * scale && (f[6 + c] - pair * axis[c]).abs() < 1e-12 * scale, "{f:?}");
            assert!(f[3 + c] == 0.0 && f[9 + c] == 0.0, "{f:?}");
        }
        // Clamped at node 1 and free to stretch: ε_x = (1 − 2ν) A/E, N = A A_w, σ_x = A.
        let k = beam.stiffness();
        let mut k22 = Matrix::zeros(6);
        for i in 0..6 {
            for j in 0..6 {
                k22.add(i, j, k.get(6 + i, 6 + j));
            }
        }
        let mut u2 = f[6..].to_vec();
        crate::dense::Cholesky::new(&k22).unwrap().solve(&mut u2);
        let stretch = dot([u2[0], u2[1], u2[2]], axis);
        let want = l * (1.0 - 2.0 * nu) * mean / section.young;
        assert!((stretch - want).abs() < 1e-12 * want.abs(), "{stretch} vs {want}");
        let mut u = vec![0.0; 12];
        u[6..].copy_from_slice(&u2);
        let forces = beam.forces(&u, [0.0; 3], Some(pressure)).unwrap();
        for end in forces.ends {
            assert!((end[0] - mean * area).abs() < 1e-9 * scale, "{forces:?}");
            assert!(end[1..3].iter().all(|v| v.abs() < 1e-9 * scale), "{forces:?}");
        }
        let stress = beam.pipe_stress(&forces, pressure).unwrap();
        for (got, want) in stress.radial.iter().chain(&stress.hoop).chain(&stress.axial).zip([-100.0, -40.0, 60.0, 0.0, mean, mean]) {
            assert!((got - want).abs() < 1e-9 * 100.0, "{stress:?}");
        }
        // Held at both ends: the wall keeps the Poisson force N = 2νA A_w.
        let held = beam.forces(&[0.0; 12], [0.0; 3], Some(pressure)).unwrap();
        assert!(held.ends.iter().all(|end| (end[0] - 2.0 * nu * mean * area).abs() < 1e-12 * scale), "{held:?}");
        // Without a pressure nothing changes; a profile without a bore takes none.
        assert!(beam.forces(&[0.0; 12], [0.0; 3], None).unwrap().ends.iter().flatten().all(|v| *v == 0.0));
        let rod = Beam::new(&xyz, [0.0, 0.0, 1.0], BeamSection::new(&BeamProfile::Circle { radius: 20.0 }, &STEEL, BeamTheory::Timoshenko).unwrap())
            .unwrap();
        assert!(rod.pressure_load(pressure).is_err() && rod.forces(&u, [0.0; 3], Some(pressure)).is_err());
        assert!(beam.pressure_load(PipePressure { internal: 1e308, external: -1e308 }).is_err());
    }

    /// A general profile given a shape's section properties is the same element as the shape:
    /// the same stiffness, consistent and lumped mass and section forces, bit for bit.
    #[test]
    fn a_general_profile_with_a_shapes_properties_is_that_shapes_element() {
        let xyz = [[1.0, 2.0, 3.0], [41.0, 32.0, 3.0]];
        for shape in [BeamProfile::Rectangle { width: 3.0, height: 5.0 }, BeamProfile::I { height: 10.0, width: 6.0, web: 1.0, flange: 1.5 }] {
            let p = shape.properties(0.3);
            let general = BeamProfile::General { area: p.area, iy: p.iy, iz: p.iz, torsion: p.torsion, shear_y: p.shear_y, shear_z: p.shear_z };
            let [a, b] = [shape, general]
                .map(|profile| Beam::new(&xyz, [0.0, 0.0, 1.0], BeamSection::new(&profile, &STEEL, BeamTheory::Timoshenko).unwrap()).unwrap());
            assert_eq!(a.stiffness(), b.stiffness(), "{shape:?}");
            assert_eq!(a.mass(7.8e-9), b.mass(7.8e-9));
            assert_eq!(a.lumped_mass(7.8e-9), b.lumped_mass(7.8e-9));
            let u: Vec<f64> = (0..12).map(|i| 1e-3 * f64::from(i) - 4e-3).collect();
            assert_eq!(a.forces(&u, [0.0, 0.0, -9.81], None).unwrap(), b.forces(&u, [0.0, 0.0, -9.81], None).unwrap());
        }
    }

    #[test]
    fn corotational_beam_is_objective_and_matches_small_strain_limit() {
        let profile = BeamProfile::Rectangle { width: 4.0, height: 8.0 };
        let xyz = [[1.0, 2.0, -1.0], [21.0, 17.0, 11.0]];
        for theory in [BeamTheory::Timoshenko, BeamTheory::EulerBernoulli] {
            let section = BeamSection::new(&profile, &STEEL, theory).unwrap();
            let beam = Beam::new(&xyz, [0.0, 0.0, 1.0], section).unwrap();
            let q_rig = rotation::exp_so3([0.7, -1.1, 0.9]);
            let shift = [12.0, -5.0, 3.0];
            let x_rig = xyz.map(|p| add(shift, rotation::apply(&q_rig, &p)));
            let r_rig = beam.corotational_forces(x_rig, [q_rig, q_rig]).unwrap();
            assert!(r_rig.global_forces.iter().all(|v| v.abs() < 1e-8), "{theory:?}: {:?}", r_rig.global_forces);
            assert!(r_rig.stress.iter().all(|v| v.abs() < 1e-10));
            assert!(r_rig.strain.iter().all(|v| v.abs() < 1e-14));

            // Deformed beam followed by finite rigid rotation: forces/moments rotate by Q_rig,
            // local section forces are invariant.
            let x_def = [add(xyz[0], [0.05, -0.02, 0.03]), add(xyz[1], [-0.04, 0.08, -0.05])];
            let triads_def = [rotation::exp_so3([0.02, -0.03, 0.01]), rotation::exp_so3([-0.01, 0.04, -0.02])];
            let r0 = beam.corotational_forces(x_def, triads_def).unwrap();
            let x_rot = x_def.map(|p| add(shift, rotation::apply(&q_rig, &p)));
            let triads_rot = triads_def.map(|t| rotation::mul(&q_rig, &t));
            let r1 = beam.corotational_forces(x_rot, triads_rot).unwrap();
            for blk in 0..4 {
                let want = rotation::apply(&q_rig, &[r0.global_forces[3 * blk], r0.global_forces[3 * blk + 1], r0.global_forces[3 * blk + 2]]);
                for c in 0..3 {
                    let diff = (r1.global_forces[3 * blk + c] - want[c]).abs();
                    assert!(diff < 1e-8 * (1.0 + want[c].abs()), "blk {blk} c {c}: {diff}");
                }
            }
            for (a, b) in r0.forces.ends.iter().flatten().zip(r1.forces.ends.iter().flatten()) {
                assert!((a - b).abs() < 1e-9 * (1.0 + a.abs()), "{a} vs {b}");
            }

            // Small-displacement limit matches K u.
            let u_small: [f64; 12] = [1e-6, -2e-6, 1.5e-6, 3e-6, -1e-6, 2e-6, -2e-6, 3e-6, -1e-6, -1e-6, 4e-6, -3e-6];
            let x_sm = [add(xyz[0], [u_small[0], u_small[1], u_small[2]]), add(xyz[1], [u_small[6], u_small[7], u_small[8]])];
            let t_sm = [rotation::exp_so3([u_small[3], u_small[4], u_small[5]]), rotation::exp_so3([u_small[9], u_small[10], u_small[11]])];
            let r_nl = beam.corotational_forces(x_sm, t_sm).unwrap();
            let r_lin = beam.small_forces(&u_small);
            let scale = r_lin.global_forces.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            // Small-displacement `small_forces` matches `K u` directly without allocating.
            let k_u = beam.stiffness().mul_vec(&u_small);
            for (a, b) in r_lin.global_forces.iter().zip(&k_u) {
                assert!((a - b).abs() < 1e-12 * (1.0 + scale), "{a} vs {b}");
            }
            for (a, b) in r_nl.global_forces.iter().zip(&r_lin.global_forces) {
                assert!((a - b).abs() < 1e-4 * scale, "{a} vs {b}");
            }
        }
    }

    #[test]
    fn critical_frequency_bound_matches_largest_lumped_eigenvalue() {
        let rho = 7.85e-9;
        let xyz = [[1.0, 2.0, 3.0], [31.0, 22.0, -7.0]];
        for (profile, theory) in [
            (BeamProfile::Circle { radius: 2.0 }, BeamTheory::EulerBernoulli),
            (BeamProfile::Rectangle { width: 4.0, height: 10.0 }, BeamTheory::Timoshenko),
            (BeamProfile::Pipe { radius: 20.0, thickness: 2.0 }, BeamTheory::Timoshenko),
            (BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 }, BeamTheory::EulerBernoulli),
        ] {
            let section = BeamSection::new(&profile, &STEEL, theory).unwrap();
            let beam = Beam::new(&xyz, [0.0, 1.0, 0.0], section).unwrap();
            let (m_t, m_r) = beam.lumped_mass_components(rho);
            // Torsional rotary inertia is half the polar moment, not inflated by HRZ bending lumping.
            let p = section.properties;
            let want_torsion = 0.5 * rho * (p.iy + p.iz) * beam.length();
            assert!((m_r[0] - want_torsion).abs() < 1e-12 * want_torsion, "{profile:?}: {} vs {want_torsion}", m_r[0]);
            // Global 3x3 rotational inertia block matches `Beam::lumped_mass`.
            let lumped = beam.lumped_mass(rho);
            let j_glob = beam.global_rotary_inertia(m_r);
            for r in 0..3 {
                for c in 0..3 {
                    let got = lumped.get(3 + r, 3 + c);
                    assert!((got - j_glob[r][c]).abs() < 1e-12 * (1.0 + got.abs()), "block ({r},{c}): {got} vs {}", j_glob[r][c]);
                }
            }
            let omega2 = beam.critical_frequency_bound(m_t, m_r, beam.length());
            // Power iteration on M_lumped^{-1} K: must converge to omega2 for any 3D skew angle.
            let k = beam.stiffness();
            let chol = crate::dense::Cholesky::new(&lumped).unwrap();
            let mut v: Vec<f64> = (0..12).map(|i| ((i * 7 + 3) % 11) as f64 - 5.0).collect();
            let mut rayleigh = 0.0;
            for _ in 0..2000 {
                let kv = k.mul_vec(&v);
                let mv = lumped.mul_vec(&v);
                let num: f64 = v.iter().zip(&kv).map(|(a, b)| a * b).sum();
                let den: f64 = v.iter().zip(&mv).map(|(a, b)| a * b).sum();
                rayleigh = num / den;
                let mut next = kv;
                chol.solve(&mut next);
                let norm_v = next.iter().map(|x| x * x).sum::<f64>().sqrt();
                v = next.into_iter().map(|x| x / norm_v).collect();
            }
            assert!((omega2 - rayleigh).abs() < 1e-10 * omega2, "{profile:?} {theory:?}: {omega2} vs {rayleigh}");
        }
    }

    /// An end rotated about the chord's normal by more than a quarter turn of the element's own
    /// deformation is refused, not returned as a force that could reverse; a moderate one is not.
    #[test]
    fn corotational_beam_refuses_end_rotations_beyond_its_continuous_range() {
        let profile = BeamProfile::Rectangle { width: 4.0, height: 8.0 };
        let xyz = [[0.0, 0.0, 0.0], [20.0, 0.0, 0.0]];
        let section = BeamSection::new(&profile, &STEEL, BeamTheory::EulerBernoulli).unwrap();
        let beam = Beam::new(&xyz, [0.0, 1.0, 0.0], section).unwrap();
        // The frame follows the mean section direction, which stays near +y while end B turns about z:
        // end B's rotation relative to the frame is the whole turn.
        let turned = |phi: f64| beam.corotational_forces(xyz, [rotation::IDENTITY, rotation::exp_so3([0.0, 0.0, phi])]);
        let ok = turned(1.0).unwrap();
        assert!(ok.global_forces.iter().all(|v| v.is_finite()));
        assert!(ok.global_forces[5].abs() > 0.0, "a turned end carries a moment: {:?}", ok.global_forces);
        assert!(matches!(turned(2.0), Err(Error::Degenerate(_))));
        assert!(matches!(turned(-2.0), Err(Error::Degenerate(_))));
    }

    /// A 2D model holds Uz, Rx and Ry: its beam bound leaves out the torsional mode and the bending
    /// about local z, so it never exceeds the 3D bound and never falls below the axial mode.
    #[test]
    fn planar_frequency_bound_keeps_the_axial_and_in_plane_bending_modes() {
        let rho = 7.85e-9;
        let xyz = [[0.0, 0.0, 0.0], [30.0, 40.0, 0.0]];
        for theory in [BeamTheory::EulerBernoulli, BeamTheory::Timoshenko] {
            // Wide in the plane's normal direction (width along Z), shallow in the plane: iz is far above iy.
            let profile = BeamProfile::Rectangle { width: 30.0, height: 4.0 };
            let section = BeamSection::new(&profile, &STEEL, theory).unwrap();
            let beam = Beam::new(&xyz, [0.0, 0.0, 1.0], section).unwrap();
            let (m_t, m_r) = beam.lumped_mass_components(rho);
            let length = beam.length();
            let full = beam.critical_frequency_bound(m_t, m_r, length);
            let planar = beam.critical_frequency_bound_planar(m_t, m_r, length);
            let axial = 2.0 * (section.young * section.properties.area / length) / m_t;
            assert!(planar <= full, "{theory:?}: {planar} vs {full}");
            assert!(planar >= axial * (1.0 - 1e-12), "{theory:?}: {planar} vs {axial}");
            // Only the x–z plane's own modes are left in the planar bound.
            let (k_anti, k_sym) = bending_rotational_stiffness(
                section.young * section.properties.iy,
                match theory {
                    BeamTheory::Timoshenko => Some(section.shear_modulus * section.properties.shear_z),
                    BeamTheory::EulerBernoulli => None,
                },
                length,
            );
            let want = axial.max(2.0 * k_anti / m_r[1]).max(k_sym * (4.0 / (length * length * m_t) + 1.0 / m_r[1]));
            assert!((planar - want).abs() < 1e-12 * want, "{theory:?}: {planar} vs {want}");
        }
    }
}
