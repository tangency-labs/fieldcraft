//! Beam sections given by their outline: the polygon loops kept beside the section
//! ([`Model::section_outline`]), and their exact moments.
//!
//! The section's [`BeamProfile::Outline`] carries what a beam needs of the shape (its area, second
//! moments, torsion constant and shear flexibility), solved once when the section is made
//! (`fieldcraft_solver::section`), so a saved model keeps its stiffness whatever a later version
//! of the solver gives. The outline is kept to draw the beams and to solve the stresses over the
//! section. Both are checked against each other whenever a section is added or a file is read.
//!
//! **Asymmetry.** A product of inertia I_yz deflects a beam sideways, by I_yz / I_z or I_yz / I_y of the deflection along
//! the load (W. D. Pilkey, *Analysis and Design of Elastic Beams: Computational Methods*, Wiley 2002, ch. 1), and a shear
//! force V through the centroid twists it by the torque V e, e the distance to the shear centre (Pilkey 2002, ch. 6).
//! The profile carries both ([`OutlineAsymmetry`]). A symmetric shape has neither, but its drawn coordinates are rounded
//! and its shear centre is a numerical solution: below [`MAX_COUPLING`] and [`MAX_ECCENTRICITY`] they are taken as zero,
//! so that it stays a symmetric section to whatever takes no other.

use serde::{Deserialize, Serialize};

use crate::{BeamProfile, Error, Model, OutlineAsymmetry, Result, Section, SectionKind, positive};

/// The most points an outline (all its loops together) may have.
pub const MAX_POINTS: usize = 100_000;

/// The largest sideways deflection, as a fraction of the deflection along the load, that an
/// outline's product of inertia may cause and be taken as zero: room for the rounding of drawn coordinates only.
pub const MAX_COUPLING: f64 = 1e-6; // unit-factors: a ratio of deflections

/// The distance from the centroid along each local axis, as a fraction of [`wall`], below which the solved shear centre is taken
/// to be there: room for its error, which is some 10⁻⁵ of it on the default mesh of a symmetric section. What is left out is the
/// torque V e. In an open section of walls t its stress V e t/J is at most 3 e/t of the web's V/(h t), so 0.3 %, however thin the
/// walls are.
pub const MAX_ECCENTRICITY: f64 = 1e-3; // unit-factors: a share of the wall

/// The thickness of an open section's walls by its torsion constant, √(3 J/A): J = Σ b t³/3 and A = Σ b t. Of a closed or a
/// solid section a length its torsion stress goes by alike.
fn wall(area: f64, torsion: f64) -> f64 {
    libm::sqrt(3.0 * torsion / area)
}

/// The same for the coupling of the shear along y and along z, as a fraction of the geometric mean of the two shear
/// flexibilities: room for the solution's error, some 10⁻⁶ of it on the default mesh of a symmetric section.
const MAX_SHEAR_COUPLING: f64 = 1e-4;

/// n² at Poisson's ratio ½, n = ν/(2(1 + ν)): the most Poisson's part of a shear flexibility counts for. That part alone is small
/// and poorly solved for a stocky section, so its coupling is judged by its share of the whole.
const POISSON_SHARE: f64 = 1.0 / 36.0;

/// Whether a shear force along one local axis also shears the section along the other, by the coefficients of its shear
/// flexibilities along y, along z and across: a skew shape's does, though its axes are principal and its shear centre its centroid.
/// `coarser` is the one across on a mesh of twice the element size: a symmetric section solved on a coarse mesh has a coupling
/// above the limit, which changes by more than itself from that mesh, so it is an error and not the section's.
fn shear_is_coupled([y, z, yz]: [[f64; 3]; 3], coarser: [f64; 3]) -> bool {
    let whole = |c: [f64; 3]| c[0] + POISSON_SHARE * c[2];
    let across = |c: [f64; 3]| c[0].abs() + POISSON_SHARE * c[2].abs();
    let change = across([yz[0] - coarser[0], 0.0, yz[2] - coarser[2]]);
    across(yz) > change.max(MAX_SHEAR_COUPLING * libm::sqrt(whole(y) * whole(z)))
}

impl OutlineAsymmetry {
    /// That of a section with the properties `geometric`, its torsion constant, its solved shear centre (from the centroid) and the
    /// coefficients of its shear flexibilities along y, along z and across. `None` when it is symmetric but for rounding and the
    /// error of the solution; `coarser` is as in [`shear_is_coupled`].
    pub fn of(geometric: &Geometric, torsion: f64, shear_centre: [f64; 2], shear: [[f64; 3]; 3], coarser: [f64; 3]) -> Option<OutlineAsymmetry> {
        let g = geometric;
        let reach = MAX_ECCENTRICITY * wall(g.area, torsion);
        let kept = |v: f64, least: f64| if v.abs() > least { v } else { 0.0 };
        let out = OutlineAsymmetry {
            iyz: kept(g.iyz, MAX_COUPLING * g.iy.min(g.iz)),
            shear_yz: if shear_is_coupled(shear, coarser) { shear[2] } else { [0.0; 3] },
            shear_centre: shear_centre.map(|v| kept(v, reach)),
        };
        (out != OutlineAsymmetry { iyz: 0.0, shear_yz: [0.0; 3], shear_centre: [0.0; 2] }).then_some(out)
    }
}

/// How closely a profile's area and second moments repeat its outline's: rounding, through a
/// change of units and back.
const AGREES: f64 = 1e-9; // unit-factors: a relative tolerance

/// The exact geometric properties of a polygonal region.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geometric {
    pub area: f64,
    /// (y, z) of the centroid.
    pub centroid: [f64; 2],
    /// ∫ z² dA about the centroid.
    pub iy: f64,
    /// ∫ y² dA about the centroid.
    pub iz: f64,
    /// ∫ y z dA about the centroid.
    pub iyz: f64,
}

impl Geometric {
    /// The angle θ (radians, in (−π/2, π/2]) from local 1 to principal axis 1, and the principal
    /// second moments I_11 ≥ I_22: I_11 = ∫ z′² dA about axis 1, the major axis.
    pub fn principal(&self) -> (f64, f64, f64) {
        let radius = 0.5 * libm::hypot(self.iy - self.iz, 2.0 * self.iyz);
        let i11 = 0.5 * (self.iy + self.iz) + radius;
        // I_22 = det / I_11, not mean − radius: the difference loses I_22 to rounding once it is
        // below I_11 times machine epsilon (a thin strip), the product rule keeps it. The moments
        // are scaled by the largest first, so the products neither underflow nor overflow.
        let scale = self.iy.abs().max(self.iz.abs()).max(self.iyz.abs());
        let i22 = if i11 > 0.0 && scale > 0.0 && scale.is_finite() {
            let (y, z, yz) = (self.iy / scale, self.iz / scale, self.iyz / scale);
            (y * z - yz * yz).max(0.0) / (i11 / scale) * scale
        } else {
            0.0
        };
        (0.5 * libm::atan2(-2.0 * self.iyz, self.iy - self.iz), i11, i22)
    }

    /// How far the principal axes are turned from the nearest local axes: radians in [−π/4, π/4],
    /// from local 1 towards local 2.
    pub fn turn(&self) -> f64 {
        let (angle, ..) = self.principal();
        let quarter = std::f64::consts::FRAC_PI_2;
        angle - quarter * libm::round(angle / quarter)
    }
}

/// The exact area, centroid and second moments of polygon loops: the outer loop first and
/// counterclockwise, the holes clockwise. `None` when they enclose no area.
pub fn polygon_moments(loops: &[Vec<[f64; 2]>]) -> Option<Geometric> {
    // A reference point inside the outline's bounding box, so the first moments keep their digits.
    let (lo, hi) = loops
        .iter()
        .flatten()
        .fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |(lo, hi), p| ([lo[0].min(p[0]), lo[1].min(p[1])], [hi[0].max(p[0]), hi[1].max(p[1])]));
    let reference = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
    let (mut area, mut qy, mut qz) = (0.0, 0.0, 0.0);
    for_each_edge(loops, reference, [0.0; 2], |a, b, c| {
        area += c;
        qy += (a[0] + b[0]) * c;
        qz += (a[1] + b[1]) * c;
    });
    let area = area / 2.0;
    if !(area > 0.0 && area.is_finite()) {
        return None;
    }
    // The centroid relative to the reference: the second moments are taken about it before the
    // reference is added back, which would round it away from a far-off section.
    let shift = [qy / (6.0 * area), qz / (6.0 * area)];
    let (mut iyy, mut izz, mut iyz) = (0.0, 0.0, 0.0);
    for_each_edge(loops, reference, shift, |a, b, c| {
        izz += (a[0] * a[0] + a[0] * b[0] + b[0] * b[0]) * c;
        iyy += (a[1] * a[1] + a[1] * b[1] + b[1] * b[1]) * c;
        iyz += (a[0] * b[1] + 2.0 * a[0] * a[1] + 2.0 * b[0] * b[1] + b[0] * a[1]) * c;
    });
    let centroid = [reference[0] + shift[0], reference[1] + shift[1]];
    Some(Geometric { area, centroid, iy: iyy / 12.0, iz: izz / 12.0, iyz: iyz / 24.0 })
}

/// The area one loop encloses, counterclockwise positive: 0 for one whose points are all on a line.
pub fn signed_area(l: &[[f64; 2]]) -> f64 {
    // About its first point, so that a loop far from the origin keeps its digits.
    let Some(o) = l.first() else { return 0.0 };
    let twice = |a: &[f64; 2], b: &[f64; 2]| (a[0] - o[0]) * (b[1] - o[1]) - (b[0] - o[0]) * (a[1] - o[1]);
    0.5 * l.iter().zip(l.iter().cycle().skip(1)).map(|(a, b)| twice(a, b)).sum::<f64>()
}

/// `f(a, b, c)` for every edge a → b of the loops, the points relative to `origin + shift`
/// (subtracted in that order, so a small `shift` keeps its digits), with c = a_y b_z − b_y a_z.
fn for_each_edge(loops: &[Vec<[f64; 2]>], origin: [f64; 2], shift: [f64; 2], mut f: impl FnMut([f64; 2], [f64; 2], f64)) {
    let at = |p: &[f64; 2]| [(p[0] - origin[0]) - shift[0], (p[1] - origin[1]) - shift[1]];
    for l in loops {
        for (i, p) in l.iter().enumerate() {
            let q = l.get((i + 1) % l.len()).unwrap_or(p);
            let (a, b) = (at(p), at(q));
            f(a, b, a[0] * b[1] - b[0] * a[1]);
        }
    }
}

/// The shape behind a [`BeamProfile::Outline`], with what its solution was made from.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SectionOutline {
    /// The outer loop, counterclockwise, then the holes, clockwise: (y, z) points from the
    /// centroid in the section's local axes, each loop listing its points once.
    pub loops: Vec<Vec<[f64; 2]>>,
    /// The element size the section was solved on.
    pub size: f64,
    /// The solved shear centre, from the centroid.
    pub shear_centre: [f64; 2],
}

impl SectionOutline {
    /// Whether the outline is sound and is the shape of `profile`.
    pub fn validate(&self, profile: &BeamProfile) -> Result<()> {
        let BeamProfile::Outline { area, iy, iz, torsion, asymmetry, .. } = *profile else {
            return Err(Error::Invalid(format!("a {} profile has no outline of its own", profile.name())));
        };
        let points: usize = self.loops.iter().map(Vec::len).sum();
        if points > MAX_POINTS {
            return Err(Error::Limit(format!("the outline has {points} points; the limit is {MAX_POINTS}")));
        }
        positive("the outline's element size", self.size)?;
        if !self.loops.iter().flatten().flatten().chain(&self.shear_centre).all(|v| v.is_finite()) {
            return Err(Error::Invalid("the outline's coordinates must be finite numbers".into()));
        }
        for (k, l) in self.loops.iter().enumerate() {
            let area = if k == 0 { signed_area(l) } else { -signed_area(l) };
            if l.len() < 3 || area.is_nan() || area <= 0.0 {
                return Err(Error::Invalid(format!(
                    "loop {k} of the outline must have three or more points, {}",
                    if k == 0 { "counterclockwise round the section" } else { "clockwise round its hole" }
                )));
            }
        }
        let g = polygon_moments(&self.loops).ok_or_else(|| Error::Invalid("the outline encloses no area".into()))?;
        let gyration = libm::sqrt((g.iy + g.iz) / g.area);
        let agrees = |a: f64, b: f64| (a - b).abs() <= AGREES * b.abs();
        if !(agrees(area, g.area) && agrees(iy, g.iy) && agrees(iz, g.iz)) || g.centroid.iter().any(|c| c.abs() > AGREES * gyration) {
            return Err(Error::Invalid("the outline is not the shape its section's properties were computed from".into()));
        }
        // What [`OutlineAsymmetry::of`] takes as zero may differ by that much, and by rounding.
        let (iyz, shear_centre) = asymmetry.map_or((0.0, [0.0; 2]), |a| (a.iyz, a.shear_centre));
        let near = |a: f64, b: f64, least: f64| (a - b).abs() <= least * (1.0 + AGREES) + AGREES * b.abs();
        if !near(iyz, g.iyz, MAX_COUPLING * g.iy.min(g.iz)) {
            return Err(Error::Invalid("the outline is not the shape its section's product of inertia was computed from".into()));
        }
        if !shear_centre.iter().zip(&self.shear_centre).all(|(a, b)| near(*a, *b, MAX_ECCENTRICITY * wall(area, torsion))) {
            return Err(Error::Invalid("the section's shear centre is not the one its outline was solved for".into()));
        }
        Ok(())
    }
}

/// Whether two outline profiles have the same numbers, but for rounding through a change of units and back.
pub(crate) fn same_numbers(a: &BeamProfile, b: &BeamProfile) -> bool {
    let numbers = |p: &BeamProfile| match *p {
        BeamProfile::Outline { area, iy, iz, torsion, shear_y: [a, b, c], shear_z: [d, e, f], asymmetry } => {
            let OutlineAsymmetry { iyz, shear_yz: [g, h, i], shear_centre: [y, z] } =
                asymmetry.unwrap_or(OutlineAsymmetry { iyz: 0.0, shear_yz: [0.0; 3], shear_centre: [0.0; 2] });
            Some([area, iy, iz, torsion, a, b, c, d, e, f, f64::from(asymmetry.is_some()), iyz, g, h, i, y, z])
        }
        _ => None,
    };
    numbers(a).zip(numbers(b)).is_some_and(|(a, b)| a.iter().zip(b).all(|(a, b)| (a - b).abs() <= AGREES * b.abs()))
}

/// Whether the section's profile is an outline, whose shape the model keeps beside it.
pub(crate) fn needs_outline(section: &Section) -> bool {
    matches!(section.kind, SectionKind::Beam { profile: BeamProfile::Outline { .. }, .. })
}

impl Model {
    /// The shape of section `name`, when its profile is an outline.
    pub fn section_outline(&self, name: &str) -> Option<&SectionOutline> {
        self.section_outlines.get(name)
    }

    /// Add a section whose profile is an outline, with its shape.
    pub fn add_outline_section(&mut self, name: &str, section: Section, outline: SectionOutline) -> Result<()> {
        self.check_section(name, &section, Some(&outline))?;
        crate::insert_new(&mut self.sections, "section", name, section)?;
        self.section_outlines.insert(name.to_string(), outline);
        Ok(())
    }

    /// Replace a section by one whose profile is an outline, with its shape.
    pub fn replace_outline_section(&mut self, name: &str, section: Section, outline: SectionOutline) -> Result<()> {
        self.check_section(name, &section, Some(&outline))?;
        crate::replace_existing(&mut self.sections, "section", name, section)?;
        self.section_outlines.insert(name.to_string(), outline);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Elastic, Formulation, Material, Set};

    /// A `w` × `h` rectangle about the centroid, with a properties record made of its closed forms.
    fn rectangle(w: f64, h: f64) -> (BeamProfile, SectionOutline) {
        let (y, z) = (0.5 * w, 0.5 * h);
        let p = BeamProfile::Rectangle { width: w, height: h }.properties(0.0);
        let flex = [1.2, 0.0, 0.1];
        (
            BeamProfile::Outline { area: p.area, iy: p.iy, iz: p.iz, torsion: p.torsion, shear_y: flex, shear_z: flex, asymmetry: None },
            SectionOutline { loops: vec![vec![[-y, -z], [y, -z], [y, z], [-y, z]]], size: 0.1 * w, shear_centre: [0.0; 2] },
        )
    }

    fn model() -> Model {
        let mut m = Model::default();
        m.add_set("all", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Default::default() }).unwrap();
        m
    }

    fn section(profile: BeamProfile) -> Section {
        Section {
            set: "all".into(),
            material: "steel".into(),
            kind: SectionKind::Beam { profile, orientation: [0.0, 0.0, 1.0] },
            formulation: Formulation::default(),
            reference_point: None,
        }
    }

    #[test]
    fn an_outline_section_keeps_its_shape_through_every_edit() {
        let (profile, outline) = rectangle(0.02, 0.05);
        let mut m = model();
        assert!(m.add_section("s", section(profile)).is_err(), "its shape is missing");
        m.add_outline_section("s", section(profile), outline.clone()).unwrap();
        assert_eq!(m.section_outline("s"), Some(&outline));

        // A file holds both, and refuses one without the other.
        let text = serde_json::to_string(&m).unwrap();
        assert_eq!(serde_json::from_str::<Model>(&text).unwrap(), m);
        let mut json: serde_json::Value = serde_json::from_str(&text).unwrap();
        json.as_object_mut().unwrap().remove("section_outlines");
        assert!(serde_json::from_value::<Model>(json.clone()).is_err(), "a profile without its shape");
        json["section_outlines"] = serde_json::json!({"s": outline, "gone": outline});
        assert!(serde_json::from_value::<Model>(json).is_err(), "a shape without its section");

        // Replacing what is not the shape keeps it; another profile drops it.
        let mut shear_rigid = section(profile);
        shear_rigid.formulation.beam_theory = crate::BeamTheory::EulerBernoulli;
        m.replace_section("s", shear_rigid).unwrap();
        assert!(m.section_outline("s").is_some());
        // Its solved numbers are the shape's: none is changed by hand, but for rounding.
        let BeamProfile::Outline { area, iy, iz, torsion, shear_y, shear_z, asymmetry } = profile else { panic!("an outline") };
        let rounded = BeamProfile::Outline { area, iy, iz, torsion: torsion * (1.0 + 1e-14), shear_y, shear_z, asymmetry };
        m.replace_section("s", section(rounded)).unwrap();
        for other in [
            BeamProfile::Outline { area, iy, iz, torsion: 2.0 * torsion, shear_y, shear_z, asymmetry },
            BeamProfile::Outline { area, iy, iz, torsion, shear_y: [1.5, 0.0, 0.1], shear_z, asymmetry },
            BeamProfile::Outline {
                area,
                iy,
                iz,
                torsion,
                shear_y,
                shear_z,
                asymmetry: Some(OutlineAsymmetry { iyz: 0.0, shear_yz: [0.0; 3], shear_centre: [0.0; 2] }),
            },
        ] {
            assert!(m.replace_section("s", section(other)).unwrap_err().to_string().contains("model.section.outline.edit"));
        }
        m.rename(crate::rename::Kind::Section, "s", "t").unwrap();
        assert!(m.section_outline("s").is_none() && m.section_outline("t").is_some());
        m.replace_section("t", section(BeamProfile::Circle { radius: 0.01 })).unwrap();
        assert!(m.section_outline("t").is_none());
        m.replace_outline_section("t", section(profile), outline).unwrap();
        m.remove_section("t").unwrap();
        assert!(m.section_outline("t").is_none());
    }

    #[test]
    fn a_small_coupling_of_the_shear_is_the_solutions_error() {
        let flex = [1.2, 0.0, 0.1];
        // Poisson's part of a bar solved on an unsymmetric mesh may be 10⁻³ of that part alone, and 10⁻⁶ of the whole.
        assert!(!shear_is_coupled([flex, flex, [0.0, 0.0, 1e-4]], [0.0, 0.0, 1e-4]));
        // One that settles is the section's; one that does not is the mesh's.
        assert!(shear_is_coupled([flex, flex, [-1e-3, 0.0, 0.0]], [-1.1e-3, 0.0, 0.0]));
        assert!(!shear_is_coupled([flex, flex, [-1e-3, 0.0, 0.0]], [5e-3, 0.0, 0.0]));
    }

    #[test]
    fn a_model_without_outlines_is_written_as_before() {
        let text = serde_json::to_string(&model()).unwrap();
        assert!(!text.contains("section_outlines"), "{text}");
    }

    #[test]
    fn an_outline_that_is_not_its_sections_shape_is_refused_by_name() {
        let (profile, good) = rectangle(0.02, 0.05);
        good.validate(&profile).unwrap();
        let why = |o: &SectionOutline, p: &BeamProfile| o.validate(p).unwrap_err().to_string();

        let eccentric = SectionOutline { shear_centre: [0.001, 0.0], ..good.clone() };
        assert!(why(&eccentric, &profile).contains("shear centre"), "the section says it is at the centroid");

        // Turned by 10°: the same area, other second moments and a product of inertia.
        let (s, c) = (libm::sin(10f64.to_radians()), libm::cos(10f64.to_radians()));
        let loops = vec![good.loops[0].iter().map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1]]).collect::<Vec<_>>()];
        let g = polygon_moments(&loops).unwrap();
        let BeamProfile::Outline { torsion, shear_y, shear_z, .. } = profile else { panic!("an outline") };
        let turned = |asymmetry| BeamProfile::Outline { area: g.area, iy: g.iy, iz: g.iz, torsion, shear_y, shear_z, asymmetry };
        let outline = SectionOutline { loops, ..good.clone() };
        assert!(why(&outline, &turned(None)).contains("product of inertia"));
        // With it, and the shear centre the outline was solved for, it is a section.
        let own = OutlineAsymmetry::of(&g, torsion, [0.0; 2], [shear_y, shear_z, [0.0; 3]], [0.0; 3]);
        assert!(own.is_some_and(|a| a.iyz == g.iyz && a.shear_centre == [0.0; 2]));
        outline.validate(&turned(own)).unwrap();
        turned(own).validate().unwrap();
        assert!(turned(own).is_asymmetric() && !profile.is_asymmetric());
        let too_much = own.map(|a| OutlineAsymmetry { iyz: g.iy.max(g.iz), ..a });
        assert!(turned(too_much).validate().is_err());
        // What is taken as zero follows the walls' thickness: what leaves a solid bar symmetric does not leave a thin-walled one so.
        let g = polygon_moments(&good.loops).unwrap();
        let of = |torsion: f64, e: f64| OutlineAsymmetry::of(&g, torsion, [e, 0.0], [shear_y, shear_z, [1e-9; 3]], [1e-9; 3]);
        assert_eq!(of(torsion, 1e-5), None);
        let thin = g.area * 0.001 * 0.001 / 3.0;
        assert_eq!((of(thin, 0.9e-6), of(thin, 1.1e-6).map(|a| a.shear_centre)), (None, Some([1.1e-6, 0.0])));

        let mut other = good.clone();
        other.loops[0][0][0] *= 1.01;
        assert!(why(&other, &profile).contains("not the shape"));
        for broken in [
            SectionOutline { loops: vec![], ..good.clone() },
            SectionOutline { loops: vec![good.loops[0].iter().rev().copied().collect()], ..good.clone() },
            SectionOutline { loops: vec![vec![[0.0, 0.0], [1.0, 0.0]]], ..good.clone() },
            SectionOutline { loops: vec![vec![[f64::NAN, 0.0], [1.0, 0.0], [1.0, 1.0]]], ..good.clone() },
            SectionOutline { size: 0.0, ..good.clone() },
            // A hole without area changes none of the section's numbers.
            SectionOutline { loops: vec![good.loops[0].clone(), vec![[0.0, 0.0], [0.001, 0.0], [0.002, 0.0]]], ..good.clone() },
        ] {
            assert!(broken.validate(&profile).is_err(), "{broken:?}");
        }
        assert!(good.validate(&BeamProfile::Circle { radius: 1.0 }).is_err());
    }
}
