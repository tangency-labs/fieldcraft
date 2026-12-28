//! The normal stress in a beam's cross-section from its axial force and both bending moments.
//!
//! Plane sections stay plane, so with principal axes y, z through the centroid (Timoshenko,
//! *Strength of Materials, Part I*, 3rd ed., Van Nostrand 1955, ch. IV)
//!
//! σ(y, z) = N/A + M_y z/I_y − M_z y/I_z,
//!
//! with the signs of [`crate::beam`]: tension positive. It is linear over the section, so its
//! largest and smallest values lie on the outline: at a corner of the box around a rectangle, a
//! box or an I (their outermost points are its corners), and on a circle or a tube of radius R at
//! N/A ± R √(M_y² + M_z²)/I. A `general` profile has no outline, hence no such values.
//!
//! **What it leaves out:** the shear stresses of V_y, V_z and T, the hoop and radial stress of a
//! pipe under pressure, restrained warping, and what a joint, a hole or a load does near itself.

use fieldcraft_model::BeamProfile;

use crate::beam::BeamForces;

/// Where the outermost points of a section are.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Outline {
    /// Four corners (±y, ±z).
    Corners {
        y: f64,
        z: f64,
    },
    Round {
        radius: f64,
    },
}

/// A normal stress and the point of the section it acts at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fibre {
    pub stress: f64,
    pub y: f64,
    pub z: f64,
}

/// What the normal stress in a section needs of it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fibres {
    area: f64,
    iy: f64,
    iz: f64,
    torsion: f64,
    /// The length r of [`Fibres::shear_measure`]'s T r / J.
    arm: f64,
    outline: Outline,
}

/// Pieces an element is searched in for the peaks of a round section's stress.
const PIECES: usize = 32;
/// Halvings of a piece: past the digits of a number.
const HALVINGS: usize = 60;

impl Fibres {
    /// `None` for a `general` profile: its outline is not known.
    pub fn new(profile: &BeamProfile) -> Option<Fibres> {
        let outline = match *profile {
            BeamProfile::Rectangle { width, height } | BeamProfile::I { width, height, .. } | BeamProfile::Box { width, height, .. } => {
                Outline::Corners { y: 0.5 * width, z: 0.5 * height }
            }
            BeamProfile::Circle { radius } | BeamProfile::Pipe { radius, .. } => Outline::Round { radius },
            BeamProfile::General { .. } => return None,
        };
        // The largest shear stress of torsion is T r / J with r the radius of a round section, the thickness of the
        // thickest strip of an open one, and for a thin box 2 A_m / s of its wall's middle line, half the side of a
        // square. A solid rectangle's r is 0.68 of its short side for a square and grows to the whole of it
        // (Timoshenko, *Strength of Materials, Part II*, 3rd ed., Van Nostrand 1956, ch. VI).
        let arm = match *profile {
            BeamProfile::Rectangle { width, height } => width.min(height),
            BeamProfile::I { web, flange, .. } => web.max(flange),
            BeamProfile::Box { width, height, .. } => 0.5 * width.min(height),
            BeamProfile::Circle { radius } | BeamProfile::Pipe { radius, .. } => radius,
            BeamProfile::General { .. } => return None,
        };
        // Poisson's ratio enters the shear areas only.
        let p = profile.properties(0.0);
        Some(Fibres { area: p.area, iy: p.iy, iz: p.iz, torsion: p.torsion, arm, outline })
    }

    /// How large the shear stresses are that [`Fibres::at`] leaves out, as the normal stress they count as in von
    /// Mises' (√3 times): the mean one of the shear forces, V/A, and the largest of the torque, T r / J. To
    /// tell whether they may matter, not to assess them.
    pub fn shear_measure(&self, [_, vy, vz, t, _, _]: [f64; 6]) -> f64 {
        3f64.sqrt() * (libm::hypot(vy, vz) / self.area + t.abs() * self.arm / self.torsion)
    }

    /// The stress at (y, z) under the section forces N, V_y, V_z, T, M_y, M_z.
    pub fn at(&self, [n, _, _, _, my, mz]: [f64; 6], y: f64, z: f64) -> f64 {
        n / self.area + my * z / self.iy - mz * y / self.iz
    }

    /// The largest (most tensile) and the smallest (most compressive) stress in the section.
    pub fn extremes(&self, forces: [f64; 6]) -> [Fibre; 2] {
        let [_, _, _, _, my, mz] = forces;
        let (y, z) = match self.outline {
            // Towards the corner both moments pull on: M_y > 0 pulls on +z, M_z > 0 on −y.
            Outline::Corners { y, z } => (if mz > 0.0 { -y } else { y }, if my < 0.0 { -z } else { z }),
            Outline::Round { radius } => {
                let m = libm::hypot(my, mz);
                if m > 0.0 { (-radius * mz / m, radius * my / m) } else { (0.0, radius) }
            }
        };
        [(y, z), (-y, -z)].map(|(y, z)| Fibre { stress: self.at(forces, y, z), y, z })
    }

    /// The fractions strictly between the ends of a straight element of length `length` where the
    /// largest or the smallest stress may peak, its forces varying as [`BeamForces::along`] says.
    pub fn peaks(&self, forces: &BeamForces, length: f64) -> Vec<f64> {
        // Each of N, M_y, M_z is c₀ + c₁ t + c₂ t².
        let [a, b] = forces.ends;
        let bulge = |shear: usize| 0.5 * length * (a[shear] - b[shear]);
        let quadratic = |c: usize, k: f64| [a[c], b[c] - a[c] + k, -k];
        let (n, my, mz) = (quadratic(0, 0.0), quadratic(4, bulge(2)), quadratic(5, -bulge(1)));
        let inside = |t: &f64| *t > 0.0 && *t < 1.0;
        match self.outline {
            // The stress at each corner is a parabola: the peaks are its vertices.
            Outline::Corners { y, z } => [(y, z), (y, -z), (-y, z), (-y, -z)]
                .into_iter()
                .filter_map(|(y, z)| {
                    let c = |k: usize| n[k] / self.area + my[k] * z / self.iy - mz[k] * y / self.iz;
                    (c(2) != 0.0).then(|| -c(1) / (2.0 * c(2)))
                })
                .filter(inside)
                .collect(),
            Outline::Round { radius } => {
                let value = |c: [f64; 3], t: f64| c[0] + t * (c[1] + t * c[2]);
                let rate = |c: [f64; 3], t: f64| c[1] + 2.0 * c[2] * t;
                // d/dt of N/A ± (R/I) |M|, times |M|: its sign, without dividing by |M|.
                let slope = |sign: f64, t: f64| {
                    let (y, z) = (value(my, t), value(mz, t));
                    rate(n, t) / self.area * libm::hypot(y, z) + sign * radius / self.iy * (y * rate(my, t) + z * rate(mz, t))
                };
                let mut out = Vec::new();
                for sign in [1.0, -1.0] {
                    for k in 0..PIECES {
                        let (mut lo, mut hi) = (k as f64 / PIECES as f64, (k + 1) as f64 / PIECES as f64);
                        let from = slope(sign, lo);
                        if from * slope(sign, hi) > 0.0 {
                            continue;
                        }
                        for _ in 0..HALVINGS {
                            let t = 0.5 * (lo + hi);
                            if from * slope(sign, t) > 0.0 { lo = t } else { hi = t }
                        }
                        out.push(0.5 * (lo + hi));
                    }
                }
                out.retain(inside);
                out
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;

    const FORCES: [f64; 6] = [12_000.0, 0.0, 0.0, 0.0, 3.0e6, -1.1e6];

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * b.abs().max(1.0)
    }

    /// Hand formulas, section by section: N/A + |M_y|/W_y + |M_z|/W_z at a corner, with the
    /// section moduli W written out, and N/A + √(M_y² + M_z²)/W on a round one.
    #[test]
    fn every_sections_extremes_match_its_moduli() {
        let [n, .., my, mz] = FORCES;
        let (my, mz) = (my.abs(), mz.abs());
        let corner = |a: f64, wy: f64, wz: f64| [n / a + my / wy + mz / wz, n / a - my / wy - mz / wz];
        let round = |a: f64, w: f64| [n / a + libm::hypot(my, mz) / w, n / a - libm::hypot(my, mz) / w];
        // I 200 × 100, web 6, flanges 10: I_y = (100·200³ − 94·180³)/12, I_z = (2·10·100³ + 180·6³)/12.
        let (iy, iz) = ((100.0 * 8.0e6 - 94.0 * 5_832_000.0) / 12.0, (2.0e7 + 180.0 * 216.0) / 12.0);
        // Box 80 × 120, wall 5: 70 × 110 taken out.
        let (by, bz) = ((80.0 * 1_728_000.0 - 70.0 * 1_331_000.0) / 12.0, (120.0 * 512_000.0 - 110.0 * 343_000.0) / 12.0);
        for (profile, want) in [
            // b h²/6 and h b²/6.
            (BeamProfile::Rectangle { width: 60.0, height: 90.0 }, corner(5400.0, 81_000.0, 54_000.0)),
            (BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 }, corner(3080.0, iy / 100.0, iz / 50.0)),
            (BeamProfile::Box { width: 80.0, height: 120.0, thickness: 5.0 }, corner(1900.0, by / 60.0, bz / 40.0)),
            // π R³/4 and π (R⁴ − r⁴)/(4 R).
            (BeamProfile::Circle { radius: 40.0 }, round(1600.0 * PI, 16_000.0 * PI)),
            (BeamProfile::Pipe { radius: 50.0, thickness: 5.0 }, round(475.0 * PI, (6_250_000.0 - 4_100_625.0) * PI / 200.0)),
        ] {
            let fibres = Fibres::new(&profile).unwrap();
            let got = fibres.extremes(FORCES);
            for (g, w) in got.iter().zip(want) {
                assert!(close(g.stress, w), "{profile:?}: {g:?}, not {w}");
                assert!(close(fibres.at(FORCES, g.y, g.z), g.stress));
            }
            // M_y > 0 pulls on +z and M_z < 0 on +y; no point of the section has more.
            assert!(got[0].y > 0.0 && got[0].z > 0.0);
            for k in 0..720 {
                let a = f64::from(k) * PI / 360.0;
                let (y, z) = match fibres.outline {
                    Outline::Corners { y, z } => (y * a.cos().signum() * a.cos().abs().sqrt(), z * a.sin()),
                    Outline::Round { radius } => (radius * a.cos(), radius * a.sin()),
                };
                let s = fibres.at(FORCES, y, z);
                assert!(s <= got[0].stress * (1.0 + 1e-12) && s >= got[1].stress - 1e-12 * got[1].stress.abs(), "{profile:?} at {a}");
            }
        }
        let general = BeamProfile::General { area: 1.0, iy: 1.0, iz: 1.0, torsion: 1.0, shear_y: 0.5, shear_z: 0.5 };
        assert!(Fibres::new(&general).is_none());
    }

    /// A round bar twisted by T has 2 T/(π R³) at its surface; a square one of side a, T/(0.208 a³), of which the
    /// measure takes the arm as the whole side.
    #[test]
    fn the_shear_measure_is_the_torsion_stress() {
        let twist = [0.0, 0.0, 0.0, 1.0e6, 0.0, 0.0];
        let round = Fibres::new(&BeamProfile::Circle { radius: 20.0 }).unwrap();
        assert!(close(round.shear_measure(twist), 3f64.sqrt() * 2.0e6 / (PI * 8000.0)));
        let square = Fibres::new(&BeamProfile::Rectangle { width: 40.0, height: 40.0 }).unwrap();
        let ratio = square.shear_measure(twist) / (3f64.sqrt() * 1.0e6 / (0.208 * 64_000.0));
        assert!((1.0..1.5).contains(&ratio), "{ratio}");
        assert!(close(round.shear_measure([9.0, 300.0, -400.0, 0.0, 7.0, 7.0]), 3f64.sqrt() * 500.0 / (400.0 * PI)));
    }

    /// The extremes along an element, at its ends and the found peaks, against a fine sweep: two
    /// line loads whose moments peak at different places, with an axial force that grows.
    #[test]
    fn the_peaks_along_an_element_miss_nothing() {
        let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let length = 2000.0;
        for (vy, vz) in [([-900.0, 300.0], [-2500.0, 2100.0]), ([400.0, -1500.0], [-300.0, 2600.0]), ([0.0, 0.0], [-2000.0, 2000.0])] {
            // End moments in equilibrium with the shears: M_y grows by the area under V_z, M_z
            // falls by that under V_y.
            let (my, mz) = ([1.0e5, 1.0e5 + length * (vz[0] + vz[1]) / 2.0], [-2.0e5, -2.0e5 - length * (vy[0] + vy[1]) / 2.0]);
            let end = |k: usize| [[5000.0, 30_000.0][k], vy[k], vz[k], 0.0, my[k], mz[k]];
            let forces = BeamForces { axes: [axes; 2], ends: [end(0), end(1)] };
            for profile in [
                BeamProfile::Rectangle { width: 60.0, height: 90.0 },
                BeamProfile::I { height: 200.0, width: 100.0, web: 6.0, flange: 10.0 },
                BeamProfile::Circle { radius: 40.0 },
                BeamProfile::Pipe { radius: 50.0, thickness: 5.0 },
            ] {
                let fibres = Fibres::new(&profile).unwrap();
                let over = |ts: &mut dyn Iterator<Item = f64>| {
                    ts.map(|t| fibres.extremes(forces.along(length, t)))
                        .fold([f64::MIN, f64::MAX], |[hi, lo], [a, b]| [hi.max(a.stress), lo.min(b.stress)])
                };
                let found = over(&mut fibres.peaks(&forces, length).into_iter().chain([0.0, 1.0]));
                let swept = over(&mut (0..=20_000).map(|k| f64::from(k) / 20_000.0));
                for (f, s) in found.iter().zip(swept) {
                    // The sweep can only miss: by its step squared.
                    assert!((f - s).abs() < 1e-6 * s.abs().max(1.0), "{profile:?}: {found:?}, swept {swept:?}");
                }
                assert!(found[0] >= swept[0] - 1e-9 && found[1] <= swept[1] + 1e-9, "{profile:?}: {found:?}, swept {swept:?}");
            }
        }
    }
}
