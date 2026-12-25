//! Interiors: the space a hollow body encloses, as a body of its own (`geometry.interior`).
//!
//! The definition names the body and its openings, by the persistent names of its edges or of the
//! face around an opening; the geometry layer (`fieldcraft_geometry::interior`) builds the space
//! again whenever the design is opened or changed.

use serde::{Deserialize, Serialize};

use crate::geometry::MAX_GEOMETRY_NAME_LEN;
use crate::{Error, Model, Result, check_name, context};

/// Most interiors a model holds.
pub const MAX_INTERIORS: usize = 256;
/// Most openings one interior closes.
pub const MAX_OPENINGS: usize = 1024;
/// Most edges round one opening.
pub const MAX_OPENING_EDGES: usize = 4096;

/// An opening of a hollow body, closed by a flat face: the closed loop of edges round it, or the
/// face with one hole whose rim it is.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Opening {
    /// The edges of the loop, by persistent name.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub edges: Vec<String>,
    /// The face the opening is the hole of, by persistent name.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub face: Option<String>,
}

/// The space inside a hollow body, as the body `<body>/<name>` beside it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Interior {
    pub name: String,
    /// The hollow body, by the name the design gives it (before any partition).
    pub body: String,
    /// The openings to close; none for a void with no way out.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub openings: Vec<Opening>,
    /// A face of the body inside the space, by persistent name: which one, where the openings
    /// leave several.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall: Option<String>,
}

impl Model {
    /// The interiors, in the order they were made.
    pub fn interiors(&self) -> &[Interior] {
        &self.interiors
    }

    /// Add an interior, or replace the one of that name (in its place).
    pub fn set_interior(&mut self, interior: Interior) -> Result<()> {
        let name = interior.name.clone();
        check_name("interior", &name)?;
        let invalid = |m: String| context("interior", &name, Error::Invalid(m));
        if crate::virtual_faces::cell_like(&name) {
            return Err(invalid("`a`, `b` and a number after them name partition cells: pick another name".into()));
        }
        let named = |s: &String| !s.trim().is_empty() && s.len() <= MAX_GEOMETRY_NAME_LEN;
        if !named(&interior.body) || interior.wall.as_ref().is_some_and(|w| !named(w)) {
            return Err(invalid(format!("body and face names are 1 to {MAX_GEOMETRY_NAME_LEN} bytes")));
        }
        if interior.openings.len() > MAX_OPENINGS {
            return Err(invalid(format!("at most {MAX_OPENINGS} openings")));
        }
        for (i, o) in interior.openings.iter().enumerate() {
            let k = i + 1;
            if o.edges.is_empty() == o.face.is_none() {
                return Err(invalid(format!("opening {k} takes either `edges`, the loop round it, or `face`, the face it is the hole of")));
            }
            if o.edges.len() > MAX_OPENING_EDGES {
                return Err(invalid(format!("opening {k} has at most {MAX_OPENING_EDGES} edges")));
            }
            if !o.edges.iter().chain(&o.face).all(named) {
                return Err(invalid(format!("opening {k}: edge and face names are 1 to {MAX_GEOMETRY_NAME_LEN} bytes")));
            }
        }
        if let Some(m) = self.interiors.iter_mut().find(|m| m.name == name) {
            *m = interior;
        } else if self.interiors.len() >= MAX_INTERIORS {
            return Err(Error::Limit(format!("a model holds at most {MAX_INTERIORS} interiors")));
        } else {
            self.interiors.push(interior);
        }
        Ok(())
    }

    pub fn remove_interior(&mut self, name: &str) -> Result<Interior> {
        let i = self.interiors.iter().position(|m| m.name == name).ok_or_else(|| Error::NotFound(format!("interior `{name}`")))?;
        Ok(self.interiors.remove(i))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interiors_keep_their_place_are_saved_and_checked() {
        let mut m = Model::default();
        let rim = |f: &str| Opening { face: Some(f.into()), ..Opening::default() };
        let air = |n: &str| Interior { name: n.into(), body: "Guide".into(), openings: vec![rim("F1:top")], wall: None };
        m.set_interior(air("Air")).unwrap();
        m.set_interior(air("Oil")).unwrap();
        m.set_interior(Interior { openings: vec![rim("F1:top"), rim("F1:bottom")], ..air("Air") }).unwrap();
        assert_eq!(m.interiors().iter().map(|x| (x.name.as_str(), x.openings.len())).collect::<Vec<_>>(), [("Air", 2), ("Oil", 1)]);
        let back: Model = serde_json::from_str(&serde_json::to_string(&m).unwrap()).unwrap();
        assert_eq!(back.interiors(), m.interiors());
        for bad in [
            air(""),
            air("a1"),
            Interior { body: " ".into(), ..air("X") },
            Interior { wall: Some(String::new()), ..air("X") },
            Interior { openings: vec![Opening::default()], ..air("X") },
            Interior { openings: vec![Opening { edges: vec!["e".into()], face: Some("f".into()) }], ..air("X") },
            Interior { openings: vec![Opening { edges: vec![String::new()], face: None }], ..air("X") },
            Interior { openings: vec![rim("f"); MAX_OPENINGS + 1], ..air("X") },
        ] {
            assert!(m.set_interior(bad.clone()).is_err(), "{:?}", bad.name);
        }
        assert_eq!(m.definition_counts().iter().find(|(k, _)| *k == "interiors"), Some(&("interiors", 2)));
        assert_eq!(m.remove_interior("Air").unwrap().name, "Air");
        assert!(m.remove_interior("Air").is_err());
    }
}
