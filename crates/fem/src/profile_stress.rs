//! The stress in a beam section, whichever way it is found: by the formulas of a built-in profile
//! ([`crate::beam_stress`]) or on the solved mesh of an outline of any shape ([`crate::section_field`]).
//!
//! Section forces may be read from the element's far end ([`BeamForces::reversed`]), whose axes are −x, y and −z. A
//! built-in profile is the same in those; an outline is not, a channel becoming its mirror image, so a solved section
//! keeps which way it is read: forces and points are brought to its own axes and back.

use std::sync::Arc;

use fieldcraft_model::BeamProfile;

use crate::beam::BeamForces;
use crate::beam_stress::{Fibre, Fibres, SectionMesh};
use crate::section_field::{Found, SectionStress};

/// The stress in a beam section under section forces N, V_y, V_z, T, M_y, M_z.
#[derive(Debug, Clone, PartialEq)]
pub enum ProfileStress {
    /// A built-in profile's, symmetric about both axes.
    Formulas(Arc<Fibres>),
    /// An outline's, `reversed` when forces and points are given in the axes of its far end.
    Solved { section: SectionStress, reversed: bool },
}

/// Section forces in the axes of the other end, both ways.
fn turned([n, vy, vz, t, my, mz]: [f64; 6]) -> [f64; 6] {
    [n, -vy, vz, t, -my, mz]
}

impl ProfileStress {
    /// By the formulas of `profile`; `None` without any: a `general` one, or an outline.
    pub fn formulas(profile: &BeamProfile, poisson: f64) -> Option<ProfileStress> {
        Fibres::new(profile, poisson).map(|f| ProfileStress::Formulas(Arc::new(f)))
    }

    pub fn solved(section: SectionStress) -> ProfileStress {
        ProfileStress::Solved { section, reversed: false }
    }

    /// The same section, its forces and points given in the element's own axes or, `reversed`, in those of its far end.
    pub fn read(&self, reversed: bool) -> ProfileStress {
        match self {
            ProfileStress::Formulas(f) => ProfileStress::Formulas(f.clone()),
            ProfileStress::Solved { section, .. } => ProfileStress::Solved { section: section.clone(), reversed },
        }
    }

    /// The solved section, of an outline.
    pub fn section(&self) -> Option<&SectionStress> {
        match self {
            ProfileStress::Formulas(_) => None,
            ProfileStress::Solved { section, .. } => Some(section),
        }
    }

    /// The normal stress at (y, z).
    pub fn at(&self, forces: [f64; 6], y: f64, z: f64) -> f64 {
        match self {
            ProfileStress::Formulas(f) => f.at(forces, y, z),
            ProfileStress::Solved { section, reversed: false } => section.normal(forces, [y, z]),
            ProfileStress::Solved { section, reversed: true } => section.normal(turned(forces), [y, -z]),
        }
    }

    /// The shear stresses τ_xy and τ_xz at (y, z).
    pub fn shear(&self, forces: [f64; 6], y: f64, z: f64) -> [f64; 2] {
        match self {
            ProfileStress::Formulas(f) => f.shear(forces, y, z),
            ProfileStress::Solved { section, reversed: false } => section.shear(forces, [y, z]),
            // τ_xz is a stress along −z on a face whose normal is −x: the same number. Of τ_xy only the face turns.
            ProfileStress::Solved { section, reversed: true } => {
                let [ty, tz] = section.shear(turned(forces), [y, -z]);
                [-ty, tz]
            }
        }
    }

    /// Von Mises' equivalent stress at (y, z).
    pub fn von_mises(&self, forces: [f64; 6], y: f64, z: f64) -> f64 {
        match self {
            ProfileStress::Formulas(f) => f.von_mises(forces, y, z),
            ProfileStress::Solved { section, reversed: false } => section.von_mises(forces, [y, z]),
            ProfileStress::Solved { section, reversed: true } => section.von_mises(turned(forces), [y, -z]),
        }
    }

    /// The largest equivalent stress in the section and the smallest.
    pub fn equivalents(&self, forces: [f64; 6]) -> [Fibre; 2] {
        match self {
            ProfileStress::Formulas(f) => f.equivalents(forces),
            ProfileStress::Solved { section, reversed } => fibres(section.equivalents(own(forces, *reversed)), *reversed),
        }
    }

    /// The largest equivalent stress in the section.
    pub fn worst(&self, forces: [f64; 6]) -> Fibre {
        let [most, _] = self.equivalents(forces);
        most
    }

    /// The section cut into triangles, to draw a stress over it: an outline's are those it is solved on.
    pub fn mesh(&self) -> SectionMesh {
        match self {
            ProfileStress::Formulas(f) => f.mesh(),
            ProfileStress::Solved { section, reversed } => {
                let (places, triangles) = section.mesh();
                let points: Vec<[f64; 2]> = places.map(|[y, z]| [y, if *reversed { -z } else { z }]).collect();
                // Mirrored, they would run clockwise.
                let triangles = triangles.iter().map(|&[a, b, c]| if *reversed { [a, c, b] } else { [a, b, c] }).collect();
                SectionMesh { inside: points.clone(), points, triangles }
            }
        }
    }

    /// The largest (most tensile) and the smallest (most compressive) normal stress in the section.
    pub fn extremes(&self, forces: [f64; 6]) -> [Fibre; 2] {
        match self {
            ProfileStress::Formulas(f) => f.extremes(forces),
            ProfileStress::Solved { section, reversed } => fibres(section.extremes(own(forces, *reversed)), *reversed),
        }
    }

    /// Whether the shear stresses, and the equivalent ones with them, are good enough to show: an outline's are solved for its own
    /// shape, a built-in profile's are [`Fibres::has_shear`]'s to say. The normal stresses are, for every section.
    pub fn has_shear(&self) -> bool {
        match self {
            ProfileStress::Formulas(f) => f.has_shear(),
            ProfileStress::Solved { .. } => true,
        }
    }

    /// How large the shear stresses are, as the normal stress they count as in von Mises': to tell whether they may
    /// matter, not to assess them.
    pub fn shear_measure(&self, forces: [f64; 6]) -> f64 {
        match self {
            ProfileStress::Formulas(f) => f.shear_measure(forces),
            ProfileStress::Solved { section, reversed } => section.shear_measure(own(forces, *reversed)),
        }
    }

    /// The fractions strictly between the ends of a straight element of length `length` where the largest or the
    /// smallest normal stress may peak.
    pub fn peaks(&self, forces: &BeamForces, length: f64) -> Vec<f64> {
        match self {
            ProfileStress::Formulas(f) => f.peaks(forces, length),
            ProfileStress::Solved { section, reversed: false } => section.peaks(forces, length),
            // Read from the element's own end, and the fractions back.
            ProfileStress::Solved { section, reversed: true } => section.peaks(&forces.reversed(), length).into_iter().map(|t| 1.0 - t).collect(),
        }
    }
}

fn own(forces: [f64; 6], reversed: bool) -> [f64; 6] {
    if reversed { turned(forces) } else { forces }
}

fn fibres(found: [Found; 2], reversed: bool) -> [Fibre; 2] {
    found.map(|Found { stress, at: [y, z] }| Fibre { stress, y, z: if reversed { -z } else { z } })
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::outline::polygon_moments;

    use super::*;
    use crate::section_field::{NodeStress, SectionField};

    /// A right triangle with a made-up shear field, different at every corner, about its centroid.
    fn triangle() -> ProfileStress {
        let drawn = [[0.0, 0.0], [60.0, 0.0], [0.0, 90.0]];
        let g = polygon_moments(&[drawn.to_vec()]).unwrap();
        let outline: Vec<[f64; 2]> = drawn.iter().map(|p| [p[0] - g.centroid[0], p[1] - g.centroid[1]]).collect();
        let node = |(k, at): (usize, &[f64; 2])| {
            let k = k as f64 + 1.0;
            NodeStress { at: *at, base: [[k * 1e-4, k * 2e-4, -k * 3e-6], [k * 5e-4, -k * 4e-4, k * k * 1e-6]], anticlastic: [[0.0; 2]; 2] }
        };
        let nodes = outline.iter().enumerate().map(node).collect();
        let field = SectionField::new(fieldcraft_model::outline::Geometric { centroid: [0.0; 2], ..g }, &[outline], nodes, vec![[0, 1, 2]]).unwrap();
        ProfileStress::solved(Arc::new(field).with_poisson(0.3))
    }

    /// One cut read from either end has one stress at each of its points, here in a section with no symmetry.
    #[test]
    fn a_section_read_from_its_far_end_has_the_same_stress() {
        let (ahead, axes) = (triangle(), [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        let back = ahead.read(true);
        let forces = BeamForces { axes: [axes; 2], ends: [[4e3, 300.0, -500.0, 2e4, 6e4, 3e4], [4e3, -700.0, 900.0, 2e4, 2e4, -5e4]] };
        let far = forces.reversed();
        for (t, own, other) in [(0.0, forces.ends[0], far.ends[1]), (1.0, forces.ends[1], far.ends[0])] {
            for (y, z) in [(0.0, 0.0), (-15.0, 40.0), (30.0, -28.0)] {
                assert!((ahead.at(own, y, z) - back.at(other, y, -z)).abs() < 1e-9, "end {t}");
                assert!((ahead.von_mises(own, y, z) - back.von_mises(other, y, -z)).abs() < 1e-9, "end {t}");
                let (a, b) = (ahead.shear(own, y, z), back.shear(other, y, -z));
                assert!((a[0] + b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9, "end {t}: {a:?} {b:?}");
            }
            for (a, b) in [(ahead.extremes(own), back.extremes(other)), (ahead.equivalents(own), back.equivalents(other))] {
                for (a, b) in a.into_iter().zip(b) {
                    assert!((a.stress - b.stress).abs() < 1e-9 && a.y == b.y && a.z == -b.z, "{a:?} {b:?}");
                }
            }
            assert_eq!(ahead.shear_measure(own), back.shear_measure(other));
            // Read the wrong way round it would be another section's.
            assert!((ahead.extremes(own)[1].stress - ahead.extremes(other)[1].stress).abs() > 0.5);
        }
        // Its mesh, drawn in the axes it is read in, with the same area.
        let area = |s: &ProfileStress| {
            let m = s.mesh();
            let [a, b, c] = m.triangles[0].map(|k| m.points[k as usize]);
            0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
        };
        assert!((area(&ahead) - 2700.0).abs() < 1e-9 && (area(&back) - 2700.0).abs() < 1e-9);
        assert!(ahead.mesh().points.iter().zip(back.mesh().points).all(|(a, b)| a[0] == b[0] && a[1] == -b[1]));
        let (mut a, mut b) = (ahead.peaks(&forces, 200.0), back.peaks(&far, 200.0));
        b.iter_mut().for_each(|t| *t = 1.0 - *t);
        a.sort_by(f64::total_cmp);
        b.sort_by(f64::total_cmp);
        assert!(!a.is_empty() && a.len() == b.len() && a.iter().zip(&b).all(|(a, b)| (a - b).abs() < 1e-12), "{a:?} {b:?}");
    }

    #[test]
    fn a_built_in_profile_has_its_formulas_and_an_outline_none() {
        let bar = BeamProfile::Rectangle { width: 60.0, height: 90.0 };
        let (stress, own) = (ProfileStress::formulas(&bar, 0.3).unwrap(), Fibres::new(&bar, 0.3).unwrap());
        let forces = [1e3, 200.0, -300.0, 4e4, 5e5, -6e5];
        assert_eq!(stress.read(true).equivalents(forces), own.equivalents(forces));
        assert_eq!(stress.extremes(forces), own.extremes(forces));
        let p = bar.properties(0.3);
        let general = BeamProfile::General { area: p.area, iy: p.iy, iz: p.iz, torsion: p.torsion, shear_y: p.shear_y, shear_z: p.shear_z };
        assert!(ProfileStress::formulas(&general, 0.3).is_none());
        // An I whose web is too thick for its formulas has no shear; a solved outline has it whatever its shape.
        let thick = |web: f64| ProfileStress::formulas(&BeamProfile::I { height: 200.0, width: 100.0, web, flange: 10.0 }, 0.3).unwrap();
        assert!(thick(50.0).has_shear() && !thick(60.0).has_shear() && !thick(60.0).read(true).has_shear());
        assert!(triangle().has_shear() && triangle().read(true).has_shear());
    }
}
