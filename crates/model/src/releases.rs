//! What the ends of a beam element pass on to their nodes (#2352). An end is joined to its node in all six section
//! forces, unless it is released in some: then those are zero there, and the beam's end moves apart from the node in
//! the matching direction (a pinned end turns by itself). The directions are the beam's own axes, x along it, y the
//! profile's width and z its height, in the order of the section forces N, V_y, V_z, T, M_y, M_z.

use serde::{Deserialize, Serialize};

use crate::{ElementKind, Error, Model, Result};

/// The section forces an end can release, in order.
pub const SECTION_FORCES: [&str; 6] = ["N", "V_y", "V_z", "T", "M_y", "M_z"];

/// Which section forces each end of a two-node beam releases: node 1's end, then node 2's.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct BeamReleases(pub [[bool; 6]; 2]);

impl BeamReleases {
    /// A pinned end carries no bending moment about either axis of the section; it still carries torsion.
    pub const PINNED: [bool; 6] = [false, false, false, false, true, true];

    pub fn is_none(&self) -> bool {
        self.0.as_flattened().iter().all(|r| !r)
    }

    /// The names of what end `end` (0 or 1) releases.
    pub fn names(&self, end: usize) -> Vec<&'static str> {
        let released = self.0.get(end).copied().unwrap_or_default();
        SECTION_FORCES.into_iter().zip(released).filter_map(|(name, r)| r.then_some(name)).collect()
    }

    /// Refuses releases that let the element move without straining: along it (N at both ends), about it (T at both)
    /// or across it in either plane, where a bar is held by two of its four end supports, one of them a shear.
    pub fn check(&self) -> Result<()> {
        let [a, b] = self.0;
        let both = |i: usize| a.get(i) == Some(&true) && b.get(i) == Some(&true);
        let loose = |shear: usize, moment: usize| {
            let held = |i: usize| [a, b].iter().filter(|e| e.get(i) == Some(&false)).count();
            held(shear) == 0 || held(shear) + held(moment) < 2
        };
        let what = if both(0) {
            "slide along itself (N is released at both ends)"
        } else if both(3) {
            "turn about itself (T is released at both ends)"
        } else if loose(1, 5) {
            "swing in the plane of its width (too much of V_y and M_z is released)"
        } else if loose(2, 4) {
            "swing in the plane of its height (too much of V_z and M_y is released)"
        } else {
            return Ok(());
        };
        Err(Error::Invalid(format!("the beam could {what}: keep one of them at one end")))
    }
}

impl Model {
    /// What the ends of a beam element release; nothing for one that is joined in full, or no beam.
    pub fn beam_releases(&self, element: u32) -> BeamReleases {
        self.element(element).and_then(|e| e.beam_releases).unwrap_or_default()
    }

    /// The beam elements with a released end, by label.
    pub fn released_beams(&self) -> impl Iterator<Item = (u32, BeamReleases)> + '_ {
        self.elements().iter().filter_map(|(&label, e)| e.beam_releases.map(|r| (label, r)))
    }

    /// Set what the ends of the two-node beam `element` release. Refused for another element and for releases that let
    /// it move freely ([`BeamReleases::check`]).
    pub fn set_beam_releases(&mut self, element: u32, releases: BeamReleases) -> Result<()> {
        let el = self.elements.get_mut(&element).ok_or_else(|| Error::NotFound(format!("element {element}")))?;
        if el.kind != ElementKind::Beam2 {
            let more = if el.kind == ElementKind::Beam3 { " (three-node beams are not supported yet)" } else { "" };
            return Err(Error::Invalid(format!("element {element} is a {}, not a beam2, whose ends can be released{more}", el.kind.name())));
        }
        releases.check().map_err(|e| Error::Invalid(format!("element {element}: {e}")))?;
        el.beam_releases = Some(releases).filter(|r| !r.is_none());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    const NONE: [bool; 6] = [false; 6];
    const PIN: [bool; 6] = BeamReleases::PINNED;

    fn only(names: &[&str]) -> [bool; 6] {
        SECTION_FORCES.map(|n| names.contains(&n))
    }

    #[test]
    fn a_beam_that_could_move_freely_is_refused() {
        for (a, b) in
            [(NONE, NONE), (PIN, NONE), (PIN, PIN), (only(&["N", "T"]), PIN), (only(&["V_y", "V_z"]), NONE), (only(&["V_y"]), only(&["M_z"]))]
        {
            BeamReleases([a, b]).check().unwrap();
            BeamReleases([b, a]).check().unwrap();
        }
        for (a, b, word) in [
            (only(&["N"]), only(&["N"]), "slide"),
            (only(&["T"]), only(&["T", "M_y"]), "turn"),
            (only(&["V_y"]), only(&["V_y"]), "width"),
            (only(&["V_y", "M_z"]), only(&["M_z"]), "width"),
            (only(&["V_z", "M_y"]), only(&["M_y"]), "height"),
        ] {
            for r in [[a, b], [b, a]] {
                assert!(BeamReleases(r).check().unwrap_err().to_string().contains(word), "{r:?}");
            }
        }
    }

    /// Releases stay with the end they are at: through relabelling, a beam replaced by one the other way round, and a
    /// split. Only a two-node beam takes them, on load too.
    #[test]
    fn releases_follow_their_end() {
        let mut m = Model::default();
        for (l, x) in [(1, 0.0), (2, 1.0), (3, 2.0), (4, 0.5)] {
            m.set_node(l, [x, 0.0, 0.0]).unwrap();
        }
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.set_element(2, ElementKind::Rod2, vec![2, 3]).unwrap();
        assert!(m.set_beam_releases(2, BeamReleases([PIN, NONE])).is_err() && m.set_beam_releases(9, BeamReleases::default()).is_err());
        m.set_beam_releases(1, BeamReleases([PIN, NONE])).unwrap();
        assert_eq!((m.beam_releases(1).names(0), m.beam_releases(1).names(1)), (vec!["M_y", "M_z"], vec![]));
        m.renumber(&BTreeMap::new(), &[(1, 11)].into()).unwrap();
        m.set_element(11, ElementKind::Beam2, vec![2, 1]).unwrap();
        assert_eq!(m.beam_releases(11), BeamReleases([NONE, PIN]), "node 1's end is still pinned");
        let text = serde_json::to_string(&m).unwrap();
        assert_eq!(serde_json::from_str::<Model>(&text).unwrap(), m);
        let pieces = m.split_element(11, &[2, 4, 1]).unwrap();
        assert_eq!(pieces.iter().map(|p| m.beam_releases(*p)).collect::<Vec<_>>(), [BeamReleases::default(), BeamReleases([NONE, PIN])]);
        let last = *pieces.last().unwrap();
        m.set_beam_releases(last, BeamReleases::default()).unwrap();
        assert_eq!(m.released_beams().count(), 0);
        let mut v = serde_json::to_value(&m).unwrap();
        v["elements"]["2"]["beam_releases"] = serde_json::json!([PIN, NONE]);
        assert!(serde_json::from_value::<Model>(v).is_err(), "not on a rod");
    }
}
