//! Copies of part instances ([`fieldcraft_model::patterns`]).
//!
//! [`Design::patterned`] comes last, after the partitions, midsurfaces, merges and splits: a copy
//! is its source as those left it, moved by a rigid motion of the kernel, so it has the source's
//! cells, face names and virtual faces. A copy is not a body of the design as opened: the
//! commands that cut or merge name the source, and its copies follow.

use std::collections::BTreeSet;

use solidcraft_kernel::guard;

use fieldcraft_model::patterns::copied_body;
use fieldcraft_model::{InstancePattern, MAX_DEFINITIONS, Motion};

use crate::partition::MAX_CELLS;
use crate::{Design, Error, Face, FaceSurface, FeatureError, PartInstance, Result, Shape};

/// What a pattern copied.
#[derive(Debug, Clone, PartialEq)]
pub struct PatternReport {
    pub name: String,
    /// The source's bodies without their cell paths (`Base` for `Base/a`).
    pub roots: Vec<String>,
    /// The source's bodies (cells, midsurfaces) in the design's order.
    pub bodies: Vec<String>,
    pub copies: Vec<PatternCopy>,
}

/// One copy of a pattern.
#[derive(Debug, Clone, PartialEq)]
pub struct PatternCopy {
    /// `<pattern>:<number>`, the original being 1.
    pub tag: String,
    /// From the original to this copy (translation in millimetres).
    pub motion: Motion,
    /// The id of the copied instance.
    pub instance: String,
    /// Its bodies without their cell paths, as [`PatternReport::roots`].
    pub roots: Vec<String>,
    /// Its bodies, as [`PatternReport::bodies`].
    pub bodies: Vec<String>,
}

fn copied_surface(s: FaceSurface, m: &Motion) -> FaceSurface {
    match s {
        FaceSurface::Plane { normal, point } => FaceSurface::Plane { normal: m.vector(normal), point: m.point(point) },
        FaceSurface::Cylinder { origin, axis, radius } => FaceSurface::Cylinder { origin: m.point(origin), axis: m.vector(axis), radius },
        FaceSurface::Cone { apex, axis, half_angle } => FaceSurface::Cone { apex: m.point(apex), axis: m.vector(axis), half_angle },
        FaceSurface::Sphere { center, radius } => FaceSurface::Sphere { center: m.point(center), radius },
        FaceSurface::Torus { center, axis, major, minor } => FaceSurface::Torus { center: m.point(center), axis: m.vector(axis), major, minor },
    }
}

impl Shape {
    /// A copy of this shape named `name`, moved by `m` (millimetres): the same faces by name.
    fn copied(&self, name: String, m: &Motion) -> Result<Shape> {
        let t = &m.0;
        // SolidCraft's matrices are `m[column][row]`.
        let columns = [0, 1, 2, 3].map(|c: usize| [t[c], t[4 + c], t[8 + c], t[12 + c]]);
        let body = guard("copy instance", || solidcraft_kernel::transform_matrix(&self.body, columns))?;
        let faces = self.faces.iter().map(|f| Face { kept_surface: f.kept_surface.map(|s| copied_surface(s, m)), ..f.clone() }).collect();
        let cuts = self.cuts.iter().map(|c| c.copied(m)).collect();
        Ok(Shape { name, body, faces, face_map: self.face_map.clone(), cuts, color: self.color })
    }
}

impl Design {
    /// What the instance patterns copied, in order.
    pub fn patterns(&self) -> &[PatternReport] {
        &self.patterns
    }

    /// The copies the patterns made of `bodies`, those of copies included, in order.
    pub fn copies_of(&self, bodies: &[String]) -> Vec<String> {
        let mut of: BTreeSet<&str> = bodies.iter().map(String::as_str).collect();
        let mut out = Vec::new();
        // A pattern copies only what the patterns before it made.
        for p in &self.patterns {
            for (source, copy) in p.copies.iter().flat_map(|c| p.bodies.iter().zip(&c.bodies)) {
                if of.contains(source.as_str()) && of.insert(copy) {
                    out.push(copy.clone());
                }
            }
        }
        out
    }

    /// The design with the copies of `patterns` (lengths in millimetres) added after its bodies
    /// and instances, in order. Call it last on a design just [`Design::partitioned`]. A pattern
    /// that cannot be made (its instance is gone or has no bodies, too many bodies, the kernel
    /// refuses) is listed in [`Design::errors`] (feature `pattern <name>`) and the rest still apply.
    pub fn patterned(mut self, patterns: &[InstancePattern]) -> Result<Design> {
        self.patterns = Vec::new();
        if patterns.is_empty() {
            return Ok(self);
        }
        fieldcraft_model::progress::stage("Instance patterns", Some(patterns.len() as f64), "patterns");
        for (k, p) in patterns.iter().enumerate() {
            fieldcraft_model::progress::count(k as f64);
            match self.copies(p) {
                Ok((report, bodies, instances)) => {
                    self.bodies.extend(bodies);
                    self.instances.extend(instances);
                    self.patterns.push(report);
                }
                Err(Error::Model(fieldcraft_model::Error::Cancelled)) => return Err(Error::Model(fieldcraft_model::Error::Cancelled)),
                Err(e) => self.errors.push(FeatureError { feature: format!("pattern {}", p.name), message: e.to_string(), bodies: Vec::new() }),
            }
        }
        Ok(self)
    }

    /// The bodies and instances pattern `p` adds.
    fn copies(&self, p: &InstancePattern) -> Result<(PatternReport, Vec<Shape>, Vec<PartInstance>)> {
        // The model checked its lengths against its range, in metres; here they are in millimetres.
        p.check_definition()?;
        let invalid = |m: String| Err(Error::Invalid(m));
        let Some(root) = self.instances.iter().find(|i| i.id == p.instance) else {
            return invalid(format!("the design has no part instance `{}`", fieldcraft_model::short(&p.instance)));
        };
        let tree = self.instance_subtree(&root.id);
        let sources: Vec<&Shape> = self.bodies.iter().filter(|b| tree.iter().any(|i| i.bodies.contains(&b.name))).collect();
        if sources.is_empty() {
            return invalid(format!("part instance `{}` has no bodies to copy (is it suppressed?)", root.name));
        }
        let copies = p.count.saturating_sub(1) as usize;
        if self.bodies.len().saturating_add(copies.saturating_mul(sources.len())) > MAX_CELLS {
            return invalid(format!("the pattern would make more than {MAX_CELLS} bodies"));
        }
        if self.instances.len().saturating_add(copies.saturating_mul(tree.len())) > MAX_DEFINITIONS {
            return invalid(format!("the pattern would make more than {MAX_DEFINITIONS} part instances"));
        }
        let mut roots: Vec<String> = sources.iter().map(|b| self.source_of(&b.name).unwrap_or(&b.name).to_string()).collect();
        roots.sort();
        roots.dedup();
        let mut report = PatternReport {
            name: p.name.clone(),
            roots: roots.clone(),
            bodies: sources.iter().map(|b| b.name.clone()).collect(),
            copies: Vec::with_capacity(copies),
        };
        let (mut shapes, mut instances) = (Vec::new(), Vec::new());
        for k in 1..p.count {
            let (tag, motion) = (p.tag(k), p.motion(k)?);
            let named = |body: &str| copied_body(body, &roots, &tag).unwrap_or_else(|| format!("{body} ({tag})"));
            let mut bodies = Vec::with_capacity(sources.len());
            for source in &sources {
                fieldcraft_model::progress::check()?;
                let name = named(&source.name);
                if self.body(&name).is_some() {
                    return invalid(format!("the design has a body `{name}` already"));
                }
                shapes.push(source.copied(name.clone(), &motion)?);
                bodies.push(name);
            }
            let id = |of: &str| format!("{of}@{tag}");
            for source in &tree {
                let is_root = source.id == root.id;
                // The copied root's name carries the tag, and so do the paths below it.
                let path = source.path.strip_prefix(root.path.as_str()).filter(|_| !root.path.is_empty());
                instances.push(PartInstance {
                    id: id(&source.id),
                    // It is no occurrence of the design.
                    occurrence_path: Vec::new(),
                    name: if is_root { format!("{} ({tag})", source.name) } else { source.name.clone() },
                    path: path.map_or_else(String::new, |rest| format!("{} ({tag}){rest}", root.path)),
                    component: source.component.clone(),
                    parent: if is_root { source.parent.clone() } else { source.parent.as_deref().map(id) },
                    transform: motion.placed(&source.transform),
                    bodies: source.bodies.iter().filter(|b| report.bodies.contains(b)).map(|b| named(b)).collect(),
                    visible: source.visible,
                    suppressed: source.suppressed,
                });
            }
            let instance = id(&root.id);
            let roots = roots.iter().map(|r| named(r)).collect();
            report.copies.push(PatternCopy { tag, motion, instance, roots, bodies });
        }
        Ok((report, shapes, instances))
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::PatternLayout;

    use super::*;
    use crate::{Cut, open_geometry, sample};

    fn pair() -> Design {
        open_geometry("pair.step", &sample::step_assembly(10.0).unwrap()).unwrap().0
    }

    fn ring(instance: &str, count: u32) -> InstancePattern {
        let step = std::f64::consts::TAU / f64::from(count);
        let layout = PatternLayout::Circular { point: [-20.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], step };
        InstancePattern { name: "Ring".into(), instance: instance.into(), count, layout }
    }

    /// A ring of a cut part: every copy has the source's cells, volume and face names, its planes
    /// turned with it, and the ring's centre of mass is on the axis; making it again from the
    /// patterned design gives the same, and none gives the design back.
    #[test]
    fn a_ring_copies_the_cells_and_balances_about_its_axis() {
        let design = pair();
        let left = design.instance("Left").unwrap().clone();
        let cut = Cut { name: "Half".into(), point: [0.0, 0.0, 2.0], normal: [0.0, 0.0, 1.0], bodies: vec![left.bodies[0].clone()] };
        let made = design.partitioned(std::slice::from_ref(&cut)).unwrap().patterned(&[ring(&left.id, 5)]).unwrap();
        assert!(made.errors.is_empty(), "{:?}", made.errors);
        assert_eq!((made.bodies.len(), made.instances().len()), (3 + 4 * 2, 2 + 4));
        let body = &left.bodies[0];
        let first = &made.patterns()[0].copies[0];
        assert_eq!(first.bodies, [format!("{body} (Ring:2)/a"), format!("{body} (Ring:2)/b")]);
        assert_eq!(made.cell_source(&first.bodies[0]), Some(format!("{body} (Ring:2)").as_str()));
        let inst = made.instance_of_body(&first.bodies[1]).unwrap();
        assert_eq!((inst.id.clone(), inst.name.as_str(), inst.component.as_str()), (format!("{}@Ring:2", left.id), "Left (Ring:2)", "Pad"));

        // Its copies, and none of the other cell's; the feature graph of a copy is refused, not empty.
        let copies: Vec<String> = made.patterns()[0].copies.iter().map(|c| c.bodies[0].clone()).collect();
        assert_eq!(made.copies_of(&[format!("{body}/a")]), copies);
        assert!(made.features(Some(&first.bodies[0])).is_err());

        let source = made.body(&format!("{body}/a")).unwrap();
        let of = source.measure().unwrap();
        let (mut volume, mut moment) = (of.volume, of.centroid.map(|c| c * of.volume));
        for copy in &made.patterns()[0].copies {
            let shape = made.body(&copy.bodies[0]).unwrap();
            let m = shape.measure().unwrap();
            assert!((m.volume - of.volume).abs() < 1e-9 * of.volume);
            let want = copy.motion.point(of.centroid);
            assert!((0..3).all(|k| (m.centroid[k] - want[k]).abs() < 1e-8), "{:?} {want:?}", m.centroid);
            assert_eq!(shape.faces().iter().map(|f| &f.name).collect::<Vec<_>>(), source.faces().iter().map(|f| &f.name).collect::<Vec<_>>());
            for (a, b) in source.face_surfaces().unwrap().into_iter().zip(shape.face_surfaces().unwrap()) {
                let (Some(FaceSurface::Plane { normal: a, .. }), Some(FaceSurface::Plane { normal: b, .. })) = (a, b) else { panic!("planes") };
                let a = copy.motion.vector(a);
                assert!((0..3).all(|k| (a[k] - b[k]).abs() < 1e-9), "{a:?} {b:?}");
            }
            volume += m.volume;
            (0..3).for_each(|k| moment[k] += m.volume * m.centroid[k]);
        }
        assert!((moment[0] / volume + 20.0).abs() < 1e-8 && (moment[1] / volume).abs() < 1e-8, "{moment:?} {volume}");

        let names = |d: &Design| d.bodies.iter().map(|b| b.name.clone()).collect::<Vec<_>>();
        let again = made.partitioned(&[cut]).unwrap().patterned(&[ring(&left.id, 5)]).unwrap();
        assert_eq!((names(&again), again.instances()), (names(&made), made.instances()));
        let none = made.partitioned(&[]).unwrap().patterned(&[]).unwrap();
        assert_eq!((names(&none), none.instances()), (names(&design), design.instances()));
    }

    /// A pattern that cannot be made is an error of the design; the others still apply.
    #[test]
    fn a_pattern_that_cannot_be_made_is_reported() {
        let design = pair();
        let left = design.instance("Left").unwrap().id.clone();
        let gone = InstancePattern { name: "Gone".into(), ..ring("99", 3) };
        let many = InstancePattern { name: "Many".into(), ..ring(&format!("{left}@Ring:2"), 1000) };
        let made = design.partitioned(&[]).unwrap().patterned(&[gone, ring(&left, 3), many]).unwrap();
        assert_eq!((made.patterns().len(), made.bodies.len()), (2, 2 + 2 + 999), "a copy is patterned in turn");
        assert_eq!(made.errors.iter().map(|e| e.feature.as_str()).collect::<Vec<_>>(), ["pattern Gone"]);
        let wide: Vec<InstancePattern> = (0..5).map(|k| InstancePattern { name: format!("P{k}"), ..ring(&left, 1000) }).collect();
        let made = design.partitioned(&[]).unwrap().patterned(&wide).unwrap();
        assert_eq!(made.errors.iter().map(|e| e.feature.as_str()).collect::<Vec<_>>(), ["pattern P4"]);
        assert!(made.errors[0].message.contains("bodies"));
    }
}
