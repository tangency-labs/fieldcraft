//! Electromagnetic regions: the vacuum a set of metal bodies encloses, as a body of its own.
//!
//! RF parts arrive as metal only. A region names the metal bodies and, for each waveguide port,
//! the planar face of the metal its aperture opens in; the geometry layer closes those apertures
//! and makes the space inside the body `<name>`, beside the metal, which stays in the design.
//! Whatever is not a body is vacuum, and the metal is a conductor (J.-M. Jin, *The Finite Element
//! Method in Electromagnetics*, 3rd ed., Wiley 2014; J. L. Volakis, A. Chatterjee, L. C. Kempel,
//! *Finite Element Method for Electromagnetics*, IEEE Press 1998). The model keeps the recipe, by
//! persistent face names, and the body is made again whenever the design is opened.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::geometry::MAX_GEOMETRY_NAME_LEN;
use crate::{Error, MAX_NAME_LEN, MAX_PORTS, Model, Result, check_name, context, short};

/// Most regions a model holds.
pub const MAX_EM_REGIONS: usize = 64;
/// Most metal bodies one region names.
pub const MAX_EM_METALS: usize = 256;
/// Longest name of a region: what is made for it is named after it (`<name>_port64`,
/// `<name>_vacuum`), within [`MAX_NAME_LEN`].
pub const MAX_EM_REGION_NAME_LEN: usize = MAX_NAME_LEN - "_vacuum".len();

/// A port of a region: an opening in a planar face of the metal.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EmPort {
    /// Its number in the S-matrix.
    pub port: u32,
    /// The metal body its face is on.
    pub body: String,
    /// The face its aperture opens in, by persistent name.
    pub face: String,
    /// A point at the opening, when the face has several (a length).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub opening: Option<[f64; 3]>,
}

/// The vacuum enclosed by metal bodies and closed at its ports (`geometry.em_region.create`): the
/// solid body `<name>`, beside the metal.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EmRegion {
    pub name: String,
    /// The metal bodies, by the names the design gives them; one that partitions cut stands for
    /// its cells.
    pub metal: Vec<String>,
    /// Its ports, by number from 1 (none: a closed cavity).
    #[serde(default)]
    pub ports: Vec<EmPort>,
}

/// What tells the shape of a region's body from another's. A saved model keeps it beside the mesh
/// of the body, which is made again from the design when the model is opened: a mesh of another
/// shape is not the body's. Lengths are the body's own, in the design's millimetres.
///
/// Volume, area and centroid of the whole do not see what moves symmetrically (two posts moving
/// apart), nor does any fixed number of sums see everything, so each face is kept by itself.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EmShape {
    /// The lowest and the highest corner of its bounding box.
    pub bounds: [[f64; 3]; 2],
    pub volume: f64,
    pub area: f64,
    pub centroid: [f64; 3],
    /// In the body's order.
    pub faces: Vec<EmFace>,
    /// The centre of each port's opening, by port.
    pub ports: Vec<[f64; 3]>,
}

/// What tells a face of a region's body from another.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EmFace {
    pub centre: [f64; 3],
    pub area: f64,
    /// Its centre with its parts weighted unevenly, which moves when the face turns about `centre`.
    pub mark: [f64; 3],
}

impl EmShape {
    /// Lengths this close, relative to the body's size, are one: far above the round-off of a body
    /// made again, and far below what a mesh of it resolves.
    const SAME: f64 = 1e-6; // unit-factors: relative to a size

    /// Whether `other` is the same shape. Values that are not finite are nobody's.
    pub fn same(&self, other: &EmShape) -> bool {
        let [lo, hi] = self.bounds;
        let size = [0, 1, 2].map(|k| hi[k] - lo[k]).into_iter().fold(0.0, f64::max);
        let near = |a: f64, b: f64, scale: f64| (a - b).abs() <= Self::SAME * scale;
        let at = |a: &[f64; 3], b: &[f64; 3]| a.iter().zip(b).all(|(a, b)| near(*a, *b, size));
        size > 0.0
            && size.is_finite()
            && (self.faces.len(), self.ports.len()) == (other.faces.len(), other.ports.len())
            && self.bounds.iter().zip(&other.bounds).all(|(a, b)| at(a, b))
            && at(&self.centroid, &other.centroid)
            && near(self.area, other.area, size * size)
            && near(self.volume, other.volume, size * self.area)
            && self.faces.iter().zip(&other.faces).all(|(a, b)| at(&a.centre, &b.centre) && at(&a.mark, &b.mark) && near(a.area, b.area, size * size))
            && self.ports.iter().zip(&other.ports).all(|(a, b)| at(a, b))
    }
}

impl EmRegion {
    pub fn validate(&self) -> Result<()> {
        check_name("em region", &self.name)?;
        self.check().map_err(|e| context("em region", &self.name, e))
    }

    fn check(&self) -> Result<()> {
        let invalid = |m: String| Err(Error::Invalid(m));
        if self.name.len() > MAX_EM_REGION_NAME_LEN {
            return invalid(format!("its name is at most {MAX_EM_REGION_NAME_LEN} characters (its sets and conditions are named after it)"));
        }
        let named = |s: &str| !s.trim().is_empty() && s.len() <= MAX_GEOMETRY_NAME_LEN && !s.chars().any(char::is_control);
        if self.metal.is_empty() || self.metal.len() > MAX_EM_METALS {
            return invalid(format!("1 to {MAX_EM_METALS} metal bodies"));
        }
        let mut metal = BTreeSet::new();
        for body in &self.metal {
            if !named(body) {
                return invalid(format!("body names are 1 to {MAX_GEOMETRY_NAME_LEN} bytes with no control characters"));
            }
            if *body == self.name {
                return invalid(format!("`{body}` is a metal body: give the region a name of its own"));
            }
            if !metal.insert(body.as_str()) {
                return invalid(format!("metal body `{}` is listed twice", short(body)));
            }
        }
        if self.ports.len() > MAX_PORTS as usize {
            return invalid(format!("at most {MAX_PORTS} ports"));
        }
        let mut numbers = BTreeSet::new();
        for p in &self.ports {
            if !numbers.insert(p.port) {
                return invalid(format!("port {} is given twice", p.port));
            }
            if !named(&p.body) || !named(&p.face) {
                return invalid(format!("port {}: body and face names are 1 to {MAX_GEOMETRY_NAME_LEN} bytes with no control characters", p.port));
            }
            if !metal.contains(p.body.as_str()) {
                return invalid(format!("port {} is on body `{}`, which is not one of its metal bodies", p.port, short(&p.body)));
            }
            if let Some(at) = &p.opening {
                crate::check_coordinates(at).map_err(|e| Error::Invalid(format!("port {}: its opening's point: {e}", p.port)))?;
            }
        }
        // Unique, so they run from 1 without a gap when each is within 1..=N.
        if let Some(p) = numbers.iter().find(|p| !(1..=self.ports.len()).contains(&(**p as usize))) {
            return invalid(format!("its {} ports are numbered from 1 without a gap, got port {p}", self.ports.len()));
        }
        Ok(())
    }
}

impl Model {
    /// The electromagnetic regions, in the order they were made.
    pub fn em_regions(&self) -> &[EmRegion] {
        &self.em_regions
    }

    pub fn em_region(&self, name: &str) -> Option<&EmRegion> {
        self.em_regions.iter().find(|r| r.name == name)
    }

    /// Add a region, or replace the one of that name (in its place).
    pub fn set_em_region(&mut self, mut region: EmRegion) -> Result<()> {
        region.validate()?;
        region.ports.sort_by_key(|p| p.port);
        let others = || self.em_regions.iter().filter(|r| r.name != region.name);
        // The vacuum of one region is no metal of another.
        let clash = others()
            .find(|r| region.metal.contains(&r.name))
            .map(|r| r.name.as_str())
            .or_else(|| others().any(|r| r.metal.contains(&region.name)).then_some(region.name.as_str()));
        if let Some(body) = clash {
            return Err(context("em region", &region.name, Error::Invalid(format!("`{body}` is a region's vacuum, not a metal body"))));
        }
        let count = self.em_regions.len();
        match self.em_regions.iter_mut().find(|r| r.name == region.name) {
            Some(r) => *r = region,
            None if count >= MAX_EM_REGIONS => {
                return Err(Error::Limit(format!("a model holds at most {MAX_EM_REGIONS} em regions")));
            }
            None => self.em_regions.push(region),
        }
        Ok(())
    }

    pub fn remove_em_region(&mut self, name: &str) -> Result<EmRegion> {
        let i = self.em_regions.iter().position(|r| r.name == name).ok_or_else(|| Error::NotFound(format!("em region `{}`", short(name))))?;
        Ok(self.em_regions.remove(i))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::GeometryRef;

    fn port(port: u32, face: &str) -> EmPort {
        EmPort { port, body: "Guide".into(), face: face.into(), opening: None }
    }

    fn region(name: &str) -> EmRegion {
        EmRegion {
            name: name.into(),
            metal: vec!["Guide".into(), "Lid".into()],
            ports: vec![EmPort { opening: Some([0.0, 0.01, 0.02]), ..port(2, "F1:+x") }, port(1, "F1:-x")],
        }
    }

    /// Regions keep their place, are saved and read back, convert their lengths, and bad ones
    /// are refused.
    #[test]
    fn regions_are_kept_in_place_converted_and_checked() {
        let mut m = Model::default();
        m.set_em_region(region("WG")).unwrap();
        m.set_em_region(region("Other")).unwrap();
        m.set_em_region(EmRegion { metal: vec!["Guide".into()], ..region("WG") }).unwrap();
        assert_eq!(m.em_regions().iter().map(|r| (r.name.as_str(), r.metal.len())).collect::<Vec<_>>(), [("WG", 1), ("Other", 2)]);
        assert_eq!(m.em_region("WG").unwrap().ports.iter().map(|p| p.port).collect::<Vec<_>>(), [1, 2], "by number");
        let longest = "R".repeat(MAX_EM_REGION_NAME_LEN);
        for made in ["_vacuum", "_walls", "_port64"] {
            check_name("set", &format!("{longest}{made}")).unwrap();
        }
        let before = m.clone();
        let with = |ports: Vec<EmPort>| EmRegion { ports, ..region("A1") };
        for bad in [
            region("9bad"),
            region(""),
            region(&format!("{longest}R")),
            region("Guide"),
            EmRegion { metal: Vec::new(), ..region("A1") },
            EmRegion { metal: vec!["Guide".into(), "Guide".into()], ..region("A1") },
            EmRegion { metal: vec!["Guide".into(), " ".into()], ..region("A1") },
            EmRegion { metal: vec!["Guide".into(), "WG".into()], ..region("A1") },
            EmRegion { metal: (0..=MAX_EM_METALS).map(|i| format!("B{i}")).collect(), ports: Vec::new(), ..region("A1") },
            with(vec![port(0, "f")]),
            with(vec![port(1, "f"), port(1, "g")]),
            with(vec![port(1, "f"), port(3, "g")]),
            with(vec![port(u32::MAX, "f")]),
            with(vec![port(1, "")]),
            with(vec![port(1, "a\nb")]),
            with(vec![EmPort { body: "Bolt".into(), ..port(1, "f") }]),
            with(vec![EmPort { opening: Some([f64::NAN, 0.0, 0.0]), ..port(1, "f") }]),
            with(vec![EmPort { opening: Some([1e300, 0.0, 0.0]), ..port(1, "f") }]),
            with((1..=MAX_PORTS + 1).map(|p| port(p, "f")).collect()),
        ] {
            assert!(m.set_em_region(bad.clone()).is_err(), "{bad:?}");
        }
        assert_eq!(m, before);
        assert_eq!(m.definition_counts().iter().find(|(k, _)| *k == "em_regions"), Some(&("em_regions", 2)));
        let back: Model = serde_json::from_str(&serde_json::to_string(&m).unwrap()).unwrap();
        assert_eq!(back, m);
        let doubled = m.converted(&|q, v| Some(if q == crate::units::Quantity::Length { 2.0 * v } else { v })).unwrap();
        assert_eq!(doubled.em_region("WG").unwrap().ports[1].opening, Some([0.0, 0.02, 0.04]));
        let restored = doubled.from_converted(&doubled, &m, &|_, v| Some(v)).unwrap();
        assert_eq!(restored, m);
        assert_eq!(m.remove_em_region("WG").unwrap().name, "WG");
        assert!(m.remove_em_region("WG").is_err());
        for _ in m.em_regions().len()..MAX_EM_REGIONS {
            let n = m.em_regions().len();
            m.set_em_region(region(&format!("R{n}"))).unwrap();
        }
        assert!(matches!(m.set_em_region(region("Last")), Err(Error::Limit(_))));
    }

    /// A shape is itself, also after round-off, and no other: each value tells.
    #[test]
    fn a_shape_is_told_from_others() {
        let a = EmShape {
            bounds: [[-5.0, 0.0, 0.0], [5.0, 4.0, 20.0]],
            volume: 800.0,
            area: 640.0,
            centroid: [0.0, 2.0, 10.0],
            faces: [([-5.0, 2.0, 10.0], 80.0), ([5.0, 2.0, 10.0], 80.0), ([0.0, 0.0, 10.0], 200.0)]
                .map(|(centre, area)| EmFace { centre, area, mark: centre.map(|x| x + 0.5) })
                .to_vec(),
            ports: vec![[0.0, 2.0, 0.0], [0.0, 2.0, 20.0]],
        };
        let changed = |f: &dyn Fn(&mut EmShape)| {
            let mut b = a.clone();
            f(&mut b);
            a.same(&b)
        };
        assert!(changed(&|_| {}) && changed(&|b| b.volume += 1e-9) && changed(&|b| b.faces[1].centre[0] -= 1e-9));
        let others: [&dyn Fn(&mut EmShape); 12] = [
            &|b| b.bounds[1][2] += 0.01,
            &|b| b.volume += 0.1,
            &|b| b.area += 0.1,
            &|b| b.centroid[0] += 0.01,
            &|b| b.faces.truncate(2),
            &|b| b.faces[1].centre[0] += 0.01,
            &|b| b.faces[2].area += 0.1,
            &|b| b.faces[2].mark[1] += 0.01,
            &|b| b.faces.swap(0, 1),
            &|b| b.ports.reverse(),
            &|b| b.ports.truncate(1),
            &|b| b.volume = f64::NAN,
        ];
        for (i, f) in others.iter().enumerate() {
            assert!(!changed(*f), "{i}");
        }
        for bad in [0.0, f64::INFINITY, f64::NAN] {
            let b = EmShape { bounds: [[0.0; 3], [bad; 3]], ..a.clone() };
            assert!(!b.same(&b), "{bad}");
        }
    }

    /// A port's face, renamed in the design, is renamed in the region; one of another body is not.
    #[test]
    fn a_renamed_face_moves_in_its_region() {
        let mut m = Model::default();
        m.set_em_region(region("WG")).unwrap();
        let face = |body: &str, f: &str| GeometryRef::face(body, f).unwrap();
        assert!(m.name_uses().iter().any(|u| u.owner == "em region `WG`" && u.reference == face("Guide", "F1:-x")));
        assert_eq!(m.rename_entity(&face("Lid", "F1:-x"), &face("Lid", "F9")).unwrap(), 0);
        assert_eq!(m.rename_entity(&face("Guide", "F1:-x"), &face("Guide", "F9:section")).unwrap(), 1);
        assert_eq!(m.em_region("WG").unwrap().ports[0].face, "F9:section");
    }
}
