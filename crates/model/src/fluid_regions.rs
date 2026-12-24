//! Fluid regions: the fluid that fills the cells of the model's own hex8 and wedge6 mesh, solved by the
//! finite-volume method (`fieldcraft-fv`). Boundaries are named by geometry face; a mesh one cell deep
//! between two parallel planes is two-dimensional, its two plane faces paired periodic. Values are SI.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::{Element, ElementKind, Error, Fluid, GeometryRef, Material, Model, Result, context, finite, insert_new, require};

/// Most boundary rows a region holds (work cap on input).
pub const MAX_REGION_BOUNDARIES: usize = 1000;
/// Most faces a region names in all, in its rows and periodic sides (work cap on input).
pub const MAX_REGION_FACES: usize = 10_000;
/// Most periodic pairs a region holds: one per direction of space.
pub const MAX_PERIODIC_PAIRS: usize = 3;
/// Most probe points a finite-volume step samples (work cap on input).
pub const MAX_FV_PROBES: usize = 1000;
/// Largest Mach number of the artificial sound speed: the weakly compressible model's usual bound.
pub const MAX_MACH: f64 = 0.3;
/// Largest start-up gust, as a fraction of the inflow speed.
pub const MAX_GUST: f64 = 0.5;

/// What a boundary row does to the fluid at its faces.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum RegionCondition {
    /// No slip at rest.
    Wall {},
    /// No slip, sliding at `velocity` (m/s).
    MovingWall { velocity: [f64; 3] },
    /// No slip, turning at `spin` (rad/s, along the axis) about the point `about` (m).
    RotatingWall { spin: [f64; 3], about: [f64; 3] },
    /// A uniform inflow velocity (m/s), raised over the step's start-up ramp; `gust`, a fraction of the speed
    /// (0 < gust ≤ 0.5), adds a transverse half sine over the ramp that breaks the flow's mirror symmetry.
    Inflow {
        velocity: [f64; 3],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gust: Option<f64>,
    },
    /// The gauge pressure (Pa); the flow leaves with no normal velocity gradient.
    Outflow { pressure: f64 },
}

/// The faces one condition applies to.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RegionBoundary {
    pub faces: Vec<GeometryRef>,
    pub condition: RegionCondition,
}

/// An absorbing layer of a region: within `width` of the plane of one open face (an inflow or an outflow) the flow is
/// pulled toward the face's far field, so sound leaves instead of coming back. The cells inside it are not physical flow.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RegionLayer {
    /// A flat face that a boundary row names.
    pub face: GeometryRef,
    /// How far the layer reaches from the face's plane into the region (m).
    pub width: f64,
    /// The fraction of the amplitude of sound square to the face the layer may send back, above 0 and below 1.
    pub reflection: f64,
    /// The far-field velocity the layer pulls toward (m/s): required at an outflow, refused at an inflow, whose layer
    /// pulls toward the inflow's own velocity.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference_velocity: Option<[f64; 3]>,
}

/// Two face groups whose cells are matched across a translation (the two sides of a periodic direction).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PeriodicPair {
    pub a: Vec<GeometryRef>,
    pub b: Vec<GeometryRef>,
}

/// Whether the region's mesh is paired periodic across its one-cell depth.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Depth {
    /// A mesh one cell deep between two parallel planes is two-dimensional: the two plane faces are paired periodic.
    #[default]
    Auto,
    /// Never paired automatically.
    ThreeDimensional,
}

impl Depth {
    pub fn is_auto(&self) -> bool {
        *self == Depth::Auto
    }
}

/// A finite-volume fluid region: the fluid of `material` in the cells of `bodies`, with its boundaries.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FluidRegion {
    pub material: String,
    /// Bodies whose elements are the cells; empty: every hex8 and wedge6 element of the model.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<String>,
    /// Boundary faces not listed are walls at rest.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub boundaries: Vec<RegionBoundary>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub periodic: Vec<PeriodicPair>,
    /// Absorbing layers next to open faces, at most one per face.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub layers: Vec<RegionLayer>,
    #[serde(default, skip_serializing_if = "Depth::is_auto")]
    pub depth: Depth,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub initial_velocity: [f64; 3],
    #[serde(default, skip_serializing_if = "is_zero")]
    pub acceleration: [f64; 3],
    /// The Mach number of the artificial sound speed (0 < mach ≤ 0.3); None: the solver's default.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mach: Option<f64>,
}

fn is_zero(v: &[f64; 3]) -> bool {
    v.iter().all(|x| *x == 0.0)
}

fn finite_vector(what: &str, v: &[f64; 3]) -> Result<()> {
    for c in v {
        finite(what, *c)?;
    }
    Ok(())
}

impl FluidRegion {
    /// What stops a flow set up this way, or makes it one that was hardly meant: no speed on any
    /// boundary, which the solver takes its time step and sound speed from, a first inflow (the flow's
    /// direction) with no velocity, and an inflow with no way out.
    pub fn setup_warnings(&self) -> Vec<String> {
        let moves = |v: &[f64; 3]| v.iter().any(|c| *c != 0.0);
        let (mut enters, mut leaves, mut wall) = (false, false, false);
        for row in &self.boundaries {
            match &row.condition {
                RegionCondition::Wall {} => {}
                RegionCondition::MovingWall { velocity } => wall |= moves(velocity),
                RegionCondition::RotatingWall { spin, .. } => wall |= moves(spin),
                RegionCondition::Inflow { velocity, .. } => enters |= moves(velocity),
                RegionCondition::Outflow { .. } => leaves = true,
            }
        }
        let mut out = Vec::new();
        let first = self.boundaries.iter().enumerate().find_map(|(i, row)| match &row.condition {
            RegionCondition::Inflow { velocity, .. } => Some((i + 1, moves(velocity))),
            _ => None,
        });
        if let Some((row, false)) = first {
            out.push(format!(
                "boundary row {row} is an inflow with no velocity, and the solver refuses it as the flow's direction: give it a velocity, or make it a wall"
            ));
        } else if !enters && !wall {
            out.push("no inflow or moving wall: the solver has no flow speed to set its time step and sound speed, and refuses the step".into());
        }
        if enters && !leaves {
            out.push("fluid enters through an inflow and no boundary is an outflow: it can't leave unless an inflow's velocity points out".into());
        }
        out
    }

    /// The condition of the boundary row that names `face`.
    pub fn condition_of(&self, face: &GeometryRef) -> Option<&RegionCondition> {
        self.boundaries.iter().find(|r| r.faces.contains(face)).map(|r| &r.condition)
    }

    /// Whether `layer` goes with its face's condition: an open face, with a reference velocity at an outflow only.
    fn layer_fits(&self, layer: &RegionLayer) -> Result<()> {
        match (self.condition_of(&layer.face), &layer.reference_velocity) {
            (Some(RegionCondition::Inflow { .. }), None) | (Some(RegionCondition::Outflow { .. }), Some(_)) => Ok(()),
            (Some(RegionCondition::Inflow { .. }), Some(_)) => {
                Err(Error::Invalid("an inflow's layer pulls toward the inflow's own velocity; leave out reference_velocity".into()))
            }
            (Some(RegionCondition::Outflow { .. }), None) => {
                Err(Error::Invalid("an outflow's layer needs a reference_velocity: the far-field velocity it pulls toward".into()))
            }
            _ => Err(Error::Invalid("an absorbing layer goes on a face that a boundary row makes an inflow or an outflow".into())),
        }
    }

    fn validate_layers(&self) -> Result<()> {
        let mut faces: BTreeSet<&GeometryRef> = BTreeSet::new();
        for l in &self.layers {
            let mut check = || {
                if !faces.insert(&l.face) {
                    return Err(Error::Invalid("a face takes one absorbing layer".into()));
                }
                if finite("the layer's width", l.width)? <= 0.0 {
                    return Err(Error::Invalid(format!("the layer's width must be positive, got {}", l.width)));
                }
                if !(finite("the layer's reflection", l.reflection)? > 0.0 && l.reflection < 1.0) {
                    return Err(Error::Invalid(format!("the layer's reflection must be above 0 and below 1, got {}", l.reflection)));
                }
                if let Some(v) = &l.reference_velocity {
                    finite_vector("the layer's reference velocity", v)?;
                }
                self.layer_fits(l)
            };
            check().map_err(|e: Error| context("absorbing layer", &l.face.to_string(), e))?;
        }
        Ok(())
    }

    /// Check the region's own numbers and counts; its material and names are checked by the model.
    pub fn validate(&self) -> Result<()> {
        if self.boundaries.len() > MAX_REGION_BOUNDARIES {
            return Err(Error::Limit(format!("a fluid region holds at most {MAX_REGION_BOUNDARIES} boundary rows, got {}", self.boundaries.len())));
        }
        if self.periodic.len() > MAX_PERIODIC_PAIRS {
            return Err(Error::Limit(format!("a fluid region holds at most {MAX_PERIODIC_PAIRS} periodic pairs, got {}", self.periodic.len())));
        }
        finite_vector("initial velocity", &self.initial_velocity)?;
        finite_vector("acceleration", &self.acceleration)?;
        if let Some(m) = self.mach
            && !(finite("Mach number", m)? > 0.0 && m <= MAX_MACH)
        {
            return Err(Error::Invalid(format!("the Mach number must be above 0 and at most {MAX_MACH}, got {m}")));
        }

        // Every face is named once: in one row, or on one side of one pair.
        let mut named: BTreeSet<&GeometryRef> = BTreeSet::new();
        let mut total = 0usize;
        let sides = self.boundaries.iter().map(|r| r.faces.as_slice()).chain(self.periodic.iter().flat_map(|p| [p.a.as_slice(), p.b.as_slice()]));
        for faces in sides {
            if faces.is_empty() {
                return Err(Error::Invalid("a boundary row or a periodic side names no faces".into()));
            }
            total += faces.len();
            if total > MAX_REGION_FACES {
                return Err(Error::Limit(format!("a fluid region names at most {MAX_REGION_FACES} faces, got more")));
            }
            for f in faces {
                if !named.insert(f) {
                    return Err(Error::Invalid(format!("face {f} is named twice: in one row, or in a periodic pair as well")));
                }
            }
        }

        for r in &self.boundaries {
            match r.condition {
                RegionCondition::Wall {} => {}
                RegionCondition::MovingWall { velocity } => finite_vector("the wall velocity", &velocity)?,
                RegionCondition::RotatingWall { spin, about } => {
                    finite_vector("the wall spin", &spin)?;
                    finite_vector("the rotation point", &about)?;
                }
                RegionCondition::Inflow { velocity, gust } => {
                    finite_vector("the inflow velocity", &velocity)?;
                    if let Some(g) = gust
                        && !(finite("the gust", g)? > 0.0 && g <= MAX_GUST)
                    {
                        return Err(Error::Invalid(format!("the gust must be above 0 and at most {MAX_GUST} of the speed, got {g}")));
                    }
                }
                RegionCondition::Outflow { pressure } => {
                    finite("the outflow pressure", pressure)?;
                }
            }
        }
        self.validate_layers()
    }
}

/// The fluid a finite-volume region solves: a Newtonian fluid with a density.
fn material_fits_fluid_region(m: &Material, name: &str) -> Result<()> {
    let Some(fluid) = m.fluid else {
        return Err(Error::Invalid(format!("material `{name}` has no fluid behaviour (a viscosity)")));
    };
    if !matches!(fluid, Fluid::Newtonian { .. }) {
        return Err(Error::Invalid(format!(
            "material `{name}`: the finite-volume solver takes a Newtonian fluid (a constant viscosity); this one is {}",
            fluid.name()
        )));
    }
    if m.density.is_none() {
        return Err(Error::Invalid(format!("material `{name}` has no density")));
    }
    Ok(())
}

impl Model {
    pub fn fluid_regions(&self) -> &BTreeMap<String, FluidRegion> {
        &self.fluid_regions
    }

    /// The cells of every finite-volume region: a grid, not structure, so they need no section.
    pub fn fluid_cells(&self) -> BTreeSet<u32> {
        let cell = |e: &Element| matches!(e.kind, ElementKind::Hex8 | ElementKind::Wedge6);
        self.fluid_regions
            .values()
            .flat_map(|r| match r.bodies.as_slice() {
                [] => self.elements().iter().filter(|(_, e)| cell(e)).map(|(l, _)| *l).collect(),
                bodies => bodies.iter().flat_map(|b| self.body_elements(b)).collect::<Vec<u32>>(),
            })
            .collect()
    }

    pub fn fluid_region(&self, name: &str) -> Option<&FluidRegion> {
        self.fluid_regions.get(name)
    }

    fn check_fluid_region(&self, region: &FluidRegion) -> Result<()> {
        region.validate()?;
        require(&self.materials, "material", &region.material)?;
        if let Some(m) = self.materials.get(&region.material) {
            material_fits_fluid_region(m, &region.material)?;
        }
        Ok(())
    }

    /// The fluid regions `material` must keep fitting when it is replaced.
    pub(crate) fn check_material_fits_fluid_regions(&self, name: &str, material: &Material) -> Result<()> {
        for (region, r) in &self.fluid_regions {
            if r.material == name {
                material_fits_fluid_region(material, name).map_err(|e| context("fluid region", region, e))?;
            }
        }
        Ok(())
    }

    /// The fluid regions of `material`, for the material's users.
    pub(crate) fn fluid_regions_of_material(&self, material: &str) -> impl Iterator<Item = &str> {
        self.fluid_regions.iter().filter(move |(_, r)| r.material == material).map(|(n, _)| n.as_str())
    }

    /// Refuse `name` when a lattice fluid domain already has it.
    pub(crate) fn check_name_not_a_domain(&self, name: &str) -> Result<()> {
        if self.fluid_domains.contains_key(name) { Err(Error::Invalid(format!("`{name}` is already a fluid domain"))) } else { Ok(()) }
    }

    /// Refuse `name` when a fluid region already has it.
    pub(crate) fn check_name_not_a_region(&self, name: &str) -> Result<()> {
        if self.fluid_regions.contains_key(name) { Err(Error::Invalid(format!("`{name}` is already a fluid region"))) } else { Ok(()) }
    }

    pub fn add_fluid_region(&mut self, name: &str, region: FluidRegion) -> Result<()> {
        self.check_name_not_a_domain(name)?;
        self.check_fluid_region(&region).map_err(|e| context("fluid region", name, e))?;
        insert_new(&mut self.fluid_regions, "fluid region", name, region)
    }

    pub fn replace_fluid_region(&mut self, name: &str, region: FluidRegion) -> Result<()> {
        self.check_fluid_region(&region).map_err(|e| context("fluid region", name, e))?;
        match self.fluid_regions.get_mut(name) {
            Some(slot) => {
                *slot = region;
                Ok(())
            }
            None => Err(Error::NotFound(format!("fluid region `{name}`"))),
        }
    }

    /// Set (with `Some`) or remove (with `None`) the absorbing layer on `face` of region `name`.
    pub fn set_fluid_region_layer(&mut self, name: &str, face: &GeometryRef, layer: Option<RegionLayer>) -> Result<()> {
        let mut region = self.fluid_region(name).cloned().ok_or_else(|| Error::NotFound(format!("fluid region `{name}`")))?;
        let held = region.layers.iter().position(|l| l.face == *face);
        match (layer, held) {
            (Some(l), Some(i)) => {
                if let Some(slot) = region.layers.get_mut(i) {
                    *slot = l;
                }
            }
            (Some(l), None) => region.layers.push(l),
            (None, Some(_)) => region.layers.retain(|l| l.face != *face),
            (None, None) => return Err(Error::NotFound(format!("absorbing layer on {face} of fluid region `{name}`"))),
        }
        self.replace_fluid_region(name, region)
    }

    /// Give `faces` the condition `condition`: they leave the rows that named them (rows left empty are dropped),
    /// and the new row is appended. An absorbing layer the new condition does not take is dropped. Errors with `NotFound` when the region is not there.
    pub fn set_fluid_region_boundary(&mut self, name: &str, faces: Vec<GeometryRef>, condition: RegionCondition) -> Result<()> {
        if faces.len() > MAX_REGION_FACES {
            return Err(Error::Limit(format!("a fluid region names at most {MAX_REGION_FACES} faces, got {}", faces.len())));
        }
        let mut region = self.fluid_region(name).cloned().ok_or_else(|| Error::NotFound(format!("fluid region `{name}`")))?;
        let given: BTreeSet<&GeometryRef> = faces.iter().collect();
        for row in &mut region.boundaries {
            row.faces.retain(|f| !given.contains(f));
        }
        region.boundaries.retain(|row| !row.faces.is_empty());
        region.boundaries.push(RegionBoundary { faces, condition });
        let layers = std::mem::take(&mut region.layers);
        region.layers = layers.into_iter().filter(|l| region.layer_fits(l).is_ok()).collect();
        self.replace_fluid_region(name, region)
    }

    /// The steps that solve a fluid region, as `step \`name\`` strings.
    pub fn fluid_region_users(&self, name: &str) -> Vec<String> {
        self.steps.iter().filter(|s| s.procedure.fluid_region() == Some(name)).map(|s| format!("step `{}`", s.name)).collect()
    }

    pub fn remove_fluid_region(&mut self, name: &str) -> Result<()> {
        let users = self.fluid_region_users(name);
        if !users.is_empty() {
            return Err(Error::InUse(format!("fluid region `{name}` is used by {}", users.join(", "))));
        }
        self.fluid_regions.remove(name).map(|_| ()).ok_or_else(|| Error::NotFound(format!("fluid region `{name}`")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_setup_names_a_missing_inflow_and_a_missing_outflow() {
        let said = |conditions: Vec<RegionCondition>| {
            let boundaries = conditions.into_iter().map(|condition| RegionBoundary { faces: Vec::new(), condition }).collect();
            let region = FluidRegion {
                material: "Air".into(),
                bodies: Vec::new(),
                boundaries,
                periodic: Vec::new(),
                layers: Vec::new(),
                depth: Depth::Auto,
                initial_velocity: [0.0; 3],
                acceleration: [0.0; 3],
                mach: None,
            };
            region.setup_warnings()
        };
        let inflow = |x: f64| RegionCondition::Inflow { velocity: [x, 0.0, 0.0], gust: None };
        let outflow = || RegionCondition::Outflow { pressure: 0.0 };
        for idle in [vec![], vec![RegionCondition::Wall {}, outflow()]] {
            let w = said(idle);
            assert!(w.len() == 1 && w[0].contains("no inflow or moving wall"), "{w:?}");
        }
        // The solver takes the first inflow's direction, whatever else moves the fluid.
        let moving = || RegionCondition::MovingWall { velocity: [1.0, 0.0, 0.0] };
        for first_still in [vec![inflow(0.0), outflow()], vec![inflow(0.0), moving()], vec![inflow(0.0), inflow(1.0), outflow()]] {
            let w = said(first_still);
            assert!(w.len() == 1 && w[0].contains("boundary row 1 is an inflow with no velocity"), "{w:?}");
        }
        assert!(said(vec![inflow(1.0), inflow(0.0), outflow()]).is_empty());
        let w = said(vec![inflow(1.0)]);
        assert!(w.len() == 1 && w[0].contains("can't leave"), "{w:?}");
        assert!(said(vec![inflow(1.0), outflow()]).is_empty());
        assert!(said(vec![RegionCondition::RotatingWall { spin: [0.0, 0.0, 2.0], about: [0.0; 3] }]).is_empty());
        assert!(said(vec![RegionCondition::MovingWall { velocity: [1.0, 0.0, 0.0] }]).is_empty());
    }
    use crate::steps::{FluidFv, ForceReference};
    use crate::{ElementKind, Fluid, FluidDomain, GeometryRef, Material, Model, Procedure, Step};

    fn air() -> Material {
        Material { density: Some(1.2), fluid: Some(Fluid::Newtonian { viscosity: 1.8e-5 }), ..Material::default() }
    }

    fn model_with_air() -> Model {
        let mut m = Model::default();
        m.add_material("Air", air()).unwrap();
        m
    }

    fn face(name: &str) -> GeometryRef {
        GeometryRef::face("Box", name).unwrap()
    }

    fn row(name: &str, condition: RegionCondition) -> RegionBoundary {
        RegionBoundary { faces: vec![face(name)], condition }
    }

    fn region(boundaries: Vec<RegionBoundary>) -> FluidRegion {
        FluidRegion {
            material: "Air".into(),
            bodies: vec![],
            boundaries,
            periodic: vec![],
            layers: vec![],
            depth: Depth::Auto,
            initial_velocity: [0.0; 3],
            acceleration: [0.0; 3],
            mach: None,
        }
    }

    fn flow() -> FluidFv {
        FluidFv {
            domain: "Wake".into(),
            end_time: 1.0,
            time_step: None,
            frames: 10,
            frames_from: None,
            ramp: None,
            reference: None,
            probes: vec![],
            vorticity_range: None,
        }
    }

    fn lattice_domain(name: &str) -> FluidDomain {
        serde_json::from_value(serde_json::json!({ "material": "Air", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0], "spacing": 0.5 }))
            .unwrap_or_else(|e| panic!("{name}: {e}"))
    }

    #[test]
    fn a_region_round_trips_through_the_model_file() {
        let mut m = model_with_air();
        let mut r = region(vec![
            row("x_min", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: Some(0.05) }),
            row("x_max", RegionCondition::Outflow { pressure: 0.0 }),
            row("y_max", RegionCondition::MovingWall { velocity: [0.5, 0.0, 0.0] }),
        ]);
        r.periodic = vec![PeriodicPair { a: vec![face("z_min")], b: vec![face("z_max")] }];
        r.mach = Some(0.01);
        m.add_fluid_region("Wake", r).unwrap();
        m.add_step(Step::new("Flow", Procedure::FluidFv(FluidFv { frames_from: Some(0.5), ..flow() })), None).unwrap();

        let json = serde_json::to_string(&m).unwrap();
        assert_eq!(serde_json::from_str::<Model>(&json).unwrap(), m);
    }

    #[test]
    fn absorbing_layers_go_on_open_faces() {
        let mut m = model_with_air();
        let open = vec![
            row("x_min", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None }),
            row("x_max", RegionCondition::Outflow { pressure: 0.0 }),
            row("y_max", RegionCondition::Wall {}),
        ];
        m.add_fluid_region("Wake", region(open)).unwrap();
        let layer = |name: &str, reference_velocity| RegionLayer { face: face(name), width: 0.5, reflection: 0.01, reference_velocity };
        let far = Some([1.0, 0.0, 0.0]);
        let mut set = |l: RegionLayer| m.set_fluid_region_layer("Wake", &l.face.clone(), Some(l));
        set(layer("x_min", None)).unwrap();
        set(layer("x_max", far)).unwrap();
        for bad in [
            layer("x_min", far),
            layer("x_max", None),
            layer("y_max", None),
            layer("z_min", None),
            RegionLayer { width: 0.0, ..layer("x_min", None) },
            RegionLayer { width: f64::NAN, ..layer("x_min", None) },
            RegionLayer { reflection: 1.0, ..layer("x_min", None) },
            RegionLayer { reflection: f64::NAN, ..layer("x_min", None) },
            layer("x_max", Some([f64::INFINITY, 0.0, 0.0])),
        ] {
            assert!(set(bad.clone()).is_err(), "{bad:?}");
        }
        assert_eq!(m.fluid_region("Wake").unwrap().layers.len(), 2);
        let json = serde_json::to_string(&m).unwrap();
        assert_eq!(serde_json::from_str::<Model>(&json).unwrap(), m);

        // A face that becomes a wall drops its layer; removing one that is not there is an error.
        m.set_fluid_region_boundary("Wake", vec![face("x_max")], RegionCondition::Wall {}).unwrap();
        assert_eq!(m.fluid_region("Wake").unwrap().layers, vec![layer("x_min", None)]);
        m.set_fluid_region_layer("Wake", &face("x_min"), None).unwrap();
        assert!(m.set_fluid_region_layer("Wake", &face("x_min"), None).is_err());
        assert!(m.fluid_region("Wake").unwrap().layers.is_empty());
    }

    #[test]
    fn a_model_without_regions_serializes_as_before() {
        let json = serde_json::to_string(&model_with_air()).unwrap();
        assert!(!json.contains("fluid_regions"), "{json}");
    }

    #[test]
    fn hostile_regions_are_refused() {
        let mut m = model_with_air();
        m.add_material(
            "Gel",
            Material {
                density: Some(1000.0),
                fluid: Some(Fluid::PowerLaw { consistency: 1.0, index: 0.5, reference_shear_rate: None }),
                ..Material::default()
            },
        )
        .unwrap();
        let inflow = |gust| RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust };
        let many: Vec<RegionBoundary> = (0..=MAX_REGION_BOUNDARIES).map(|i| row(&format!("f{i}"), RegionCondition::Wall {})).collect();
        let refused = [
            ("a NaN velocity", region(vec![row("x_min", RegionCondition::MovingWall { velocity: [f64::NAN, 0.0, 0.0] })])),
            ("a gust above a half", region(vec![row("x_min", inflow(Some(0.6)))])),
            ("a zero gust", region(vec![row("x_min", inflow(Some(0.0)))])),
            ("a zero Mach number", FluidRegion { mach: Some(0.0), ..region(vec![]) }),
            ("a Mach number above 0.3", FluidRegion { mach: Some(0.5), ..region(vec![]) }),
            ("a row without faces", region(vec![RegionBoundary { faces: vec![], condition: RegionCondition::Wall {} }])),
            ("a face in two rows", region(vec![row("x_min", RegionCondition::Wall {}), row("x_min", RegionCondition::Outflow { pressure: 0.0 })])),
            (
                "a face in a row and a periodic side",
                FluidRegion {
                    periodic: vec![PeriodicPair { a: vec![face("x_min")], b: vec![face("z_max")] }],
                    ..region(vec![row("x_min", RegionCondition::Wall {})])
                },
            ),
            (
                "a periodic pair sharing a face",
                FluidRegion { periodic: vec![PeriodicPair { a: vec![face("z_min")], b: vec![face("z_min")] }], ..region(vec![]) },
            ),
            ("too many rows", region(many)),
            ("an unknown material", FluidRegion { material: "Nope".into(), ..region(vec![]) }),
            ("a power-law material", FluidRegion { material: "Gel".into(), ..region(vec![]) }),
            ("a NaN initial velocity", FluidRegion { initial_velocity: [0.0, f64::NAN, 0.0], ..region(vec![]) }),
        ];
        for (why, r) in refused {
            assert!(m.add_fluid_region("Wake", r).is_err(), "{why} is refused");
        }
        assert!(m.add_fluid_region("Wake", region(vec![row("x_min", inflow(Some(0.05)))])).is_ok());
    }

    #[test]
    fn a_name_is_either_a_fluid_domain_or_a_fluid_region() {
        let mut m = model_with_air();
        m.add_fluid_domain("Flow", lattice_domain("Flow")).unwrap();
        assert!(m.add_fluid_region("Flow", region(vec![])).is_err(), "a lattice domain's name is taken");
        m.add_fluid_region("Wake", region(vec![])).unwrap();
        assert!(m.add_fluid_domain("Wake", lattice_domain("Wake")).is_err(), "a region's name is taken");
    }

    #[test]
    fn a_region_in_use_is_not_removed() {
        let mut m = model_with_air();
        m.add_fluid_region("Wake", region(vec![])).unwrap();
        m.add_step(Step::new("Flow", Procedure::FluidFv(flow())), None).unwrap();
        assert!(matches!(m.remove_fluid_region("Wake"), Err(Error::InUse(_))));
        m.remove_step("Flow").unwrap();
        m.remove_fluid_region("Wake").unwrap();
    }

    #[test]
    fn a_boundary_takes_its_faces_from_their_old_rows() {
        let mut m = model_with_air();
        let r = region(vec![
            row("x_min", RegionCondition::Inflow { velocity: [1.0, 0.0, 0.0], gust: None }),
            row("x_max", RegionCondition::Outflow { pressure: 0.0 }),
        ]);
        m.add_fluid_region("Wake", r).unwrap();
        m.set_fluid_region_boundary("Wake", vec![face("x_min")], RegionCondition::Wall {}).unwrap();
        let rows = &m.fluid_region("Wake").unwrap().boundaries;
        assert_eq!(rows.len(), 2, "the inflow row is dropped, its face moved to a wall row");
        assert_eq!(rows[0].condition, RegionCondition::Outflow { pressure: 0.0 });
        assert_eq!(rows[1], RegionBoundary { faces: vec![face("x_min")], condition: RegionCondition::Wall {} });
        assert!(matches!(m.set_fluid_region_boundary("Nope", vec![face("y_min")], RegionCondition::Wall {}), Err(Error::NotFound(_))));
    }

    #[test]
    fn region_elements_need_no_section() {
        let build = |with_region: bool| {
            let mut m = model_with_air();
            let corners = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
            for (i, x) in corners.into_iter().enumerate() {
                m.set_node(i as u32 + 1, x).unwrap();
            }
            m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
            let tag = m.geometry_tag(&GeometryRef::body("Box").unwrap()).unwrap();
            m.tag_element(1, tag).unwrap();
            if with_region {
                m.add_fluid_region("Wake", FluidRegion { bodies: vec!["Box".into()], ..region(vec![]) }).unwrap();
                m.add_step(Step::new("Flow", Procedure::FluidFv(flow())), None).unwrap();
            }
            m
        };
        let unsectioned = |m: &Model| m.check().iter().any(|d| d.message.contains("have no section"));
        assert!(unsectioned(&build(false)), "the element has no section without a region");
        let mut m = build(true);
        assert!(!unsectioned(&m), "a region's cell needs no section");

        // Its cells are its bodies' own: another body's hexahedron is not one.
        let no_cells = |m: &Model| m.check().iter().any(|d| d.message.contains("no hex8 or wedge6 elements"));
        assert!(!no_cells(&m));
        m.set_element(2, ElementKind::Tet4, vec![1, 2, 3, 5]).unwrap();
        let tag = m.geometry_tag(&GeometryRef::body("Tet").unwrap()).unwrap();
        m.tag_element(2, tag).unwrap();
        let wake = m.fluid_region("Wake").unwrap().clone();
        m.replace_fluid_region("Wake", FluidRegion { bodies: vec!["Tet".into()], ..wake }).unwrap();
        assert!(no_cells(&m));
    }

    #[test]
    fn fluid_fv_steps_validate() {
        let ok = |f: FluidFv| Procedure::FluidFv(f).validate();
        assert!(ok(flow()).is_ok());
        assert!(ok(FluidFv { end_time: 0.0, ..flow() }).is_err(), "no end time");
        assert!(ok(FluidFv { frames: 0, ..flow() }).is_err(), "no frames");
        assert!(ok(FluidFv { frames_from: Some(1.0), ..flow() }).is_err(), "frames from the end time");
        assert!(ok(FluidFv { reference: Some(ForceReference { speed: -1.0, length: 1.0, depth: 1.0 }), ..flow() }).is_err());
        assert!(ok(FluidFv { probes: vec![[f64::INFINITY, 0.0, 0.0]], ..flow() }).is_err(), "a probe off the mesh is not finite");
        assert!(ok(FluidFv { vorticity_range: Some(2.0), ..flow() }).is_ok());
        assert!(ok(FluidFv { vorticity_range: Some(0.0), ..flow() }).is_err(), "a saved vorticity range is positive");
    }

    /// A saved vorticity range round-trips as its multiple of U/D; without one the key is absent, and a file without the key reads None.
    #[test]
    fn a_saved_vorticity_range_round_trips() {
        let saved = Procedure::FluidFv(FluidFv { vorticity_range: Some(2.5), ..flow() });
        let json = serde_json::to_value(&saved).unwrap();
        assert_eq!(json["vorticity_range"], 2.5);
        assert_eq!(serde_json::from_value::<Procedure>(json).unwrap(), saved);
        let auto = Procedure::FluidFv(flow());
        let json = serde_json::to_value(&auto).unwrap();
        assert!(json.get("vorticity_range").is_none(), "{json}");
        assert_eq!(serde_json::from_value::<Procedure>(json).unwrap(), auto);
    }

    #[test]
    fn a_material_a_region_uses_stays_fitting_and_in_use() {
        let mut m = model_with_air();
        m.add_fluid_region("Wake", region(vec![])).unwrap();
        let gel = Material {
            density: Some(1.2),
            fluid: Some(Fluid::PowerLaw { consistency: 1.0, index: 0.5, reference_shear_rate: None }),
            ..Material::default()
        };
        assert!(m.replace_material("Air", gel).is_err(), "a region's fluid stays Newtonian");
        assert!(matches!(m.remove_material("Air"), Err(Error::InUse(_))), "a material a region uses is kept");
        m.replace_material("Air", air()).unwrap();
    }
}
