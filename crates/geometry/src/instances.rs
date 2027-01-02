//! Part instances placed from SolidCraft occurrences or STEP assemblies.
//!
//! Each [`PartInstance`] (the model's type, with its transform in millimetres here) describes one
//! placement in the assembly tree: its unique id/path, display name, component, parent, 4×4
//! row-major rigid transform, mapped body names in [`Design::bodies`], and visibility/suppression.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use solidcraft_doc::{Document, IDENTITY, MAX_PLACEMENT_DEPTH, MAX_PLACEMENTS, Mat, ModelState, Occurrence, mat_mul};
use solidcraft_kernel::{StepNode, guard};

use fieldcraft_model::check_rigid_transform;

use crate::{Design, PartInstance, Shape};

/// Occurrences and STEP products placed by a non-rigid transform (mirrored, scaled, sheared) are
/// not instances: they are left out, each named in the returned warnings.
pub(crate) struct Extracted {
    pub instances: Vec<PartInstance>,
    pub warnings: Vec<String>,
}

impl Design {
    /// All part and sub-assembly instances placed from the design's occurrences.
    pub fn instances(&self) -> &[PartInstance] {
        &self.instances
    }

    /// Look up an instance by unique [`PartInstance::id`], else unique [`PartInstance::path`],
    /// else unique [`PartInstance::name`].
    pub fn instance(&self, key: &str) -> Option<&PartInstance> {
        if let Some(inst) = self.instances.iter().find(|i| i.id == key) {
            return Some(inst);
        }
        let mut by_path = self.instances.iter().filter(|i| i.path == key);
        if let (Some(first), None) = (by_path.next(), by_path.next()) {
            return Some(first);
        }
        let mut by_name = self.instances.iter().filter(|i| i.name == key);
        match (by_name.next(), by_name.next()) {
            (Some(first), None) => Some(first),
            _ => None,
        }
    }

    /// The instance owning `body` (by body name, or by [`Design::source_of`] when partitioned).
    pub fn instance_of_body(&self, body: &str) -> Option<&PartInstance> {
        self.body(body)?;
        self.instances.iter().find(|i| i.bodies.iter().any(|b| b == body)).or_else(|| {
            let src = self.source_of(body)?;
            self.instances.iter().find(|i| i.bodies.iter().any(|b| b == src))
        })
    }

    /// `id` and all descendant instances in its sub-assembly subtree, in assembly order.
    pub fn instance_subtree(&self, id: &str) -> Vec<&PartInstance> {
        let Some(root) = self.instances.iter().find(|i| i.id == id) else {
            return Vec::new();
        };
        let mut ids: BTreeSet<&str> = BTreeSet::from([root.id.as_str()]);
        loop {
            let before = ids.len();
            for inst in &self.instances {
                if inst.parent.as_deref().is_some_and(|p| ids.contains(p)) {
                    ids.insert(inst.id.as_str());
                }
            }
            if ids.len() == before {
                break;
            }
        }
        self.instances.iter().filter(|i| ids.contains(i.id.as_str())).collect()
    }

    /// Return a copy of this design with its instances' placements and owned bodies updated to
    /// `target_instances` (translations in millimetres). Each moved body is transformed from the
    /// unmoved base bodies so repeated moves accumulate no drift and returning to the base
    /// placement restores the base bodies bit-for-bit.
    pub fn with_instance_transforms(&self, target_instances: &[PartInstance]) -> crate::Result<Design> {
        let targets: HashMap<&str, &PartInstance> = target_instances.iter().map(|i| (i.id.as_str(), i)).collect();
        let ref_bodies: &[Shape] = self.base_bodies.as_deref().unwrap_or(&self.bodies);
        let ref_instances: &[PartInstance] = self.base_instances.as_deref().unwrap_or(&self.instances);
        let ref_by_id: HashMap<&str, &PartInstance> = ref_instances.iter().map(|i| (i.id.as_str(), i)).collect();

        let owner_of = |body_name: &str| -> Option<&PartInstance> {
            ref_instances.iter().find(|i| i.bodies.iter().any(|b| b == body_name)).or_else(|| {
                let src = self.source_of(body_name)?;
                ref_instances.iter().find(|i| i.bodies.iter().any(|b| b == src))
            })
        };

        let mut bodies = Vec::with_capacity(ref_bodies.len());
        for body in ref_bodies {
            let moved = if let Some(ref_inst) = owner_of(&body.name)
                && let Some(target_inst) = targets.get(ref_inst.id.as_str()).copied().or_else(|| self.instances.iter().find(|i| i.id == ref_inst.id))
                && target_inst.transform != ref_inst.transform
            {
                let delta =
                    fieldcraft_model::compose_transform(&target_inst.transform, &fieldcraft_model::invert_rigid_transform(&ref_inst.transform));
                body.transformed(&delta)?
            } else {
                body.clone()
            };
            bodies.push(moved);
        }

        let mut out = self.clone();
        out.bodies = bodies;
        let mut all_at_ref = true;
        for inst in &mut out.instances {
            if let Some(target) = targets.get(inst.id.as_str()) {
                inst.transform = target.transform;
                inst.initial_transform = target.initial_transform;
            }
            if ref_by_id.get(inst.id.as_str()).is_some_and(|r| r.transform != inst.transform) {
                all_at_ref = false;
            }
        }
        if all_at_ref {
            out.base_bodies = None;
            out.base_instances = None;
        } else if out.base_bodies.is_none() {
            out.base_bodies = Some(std::sync::Arc::new(self.bodies.clone()));
            out.base_instances = Some(std::sync::Arc::new(self.instances.clone()));
        }
        Ok(out)
    }
}

/// Convert SolidCraft's column-major `m[col][row]` into row-major `[f64; 16]`.
fn row_major(m: Mat) -> [f64; 16] {
    [m[0][0], m[1][0], m[2][0], m[3][0], m[0][1], m[1][1], m[2][1], m[3][1], m[0][2], m[1][2], m[2][2], m[3][2], m[0][3], m[1][3], m[2][3], m[3][3]]
}

fn format_id(path: &[u64]) -> String {
    path.iter().map(u64::to_string).collect::<Vec<_>>().join("/")
}

/// Remap instance body names after [`Design::partitioned`] splits bodies into `<body/a>`, `<body/b>`, …
pub(crate) fn remap_for_bodies(instances: &[PartInstance], bodies: &[Shape]) -> Vec<PartInstance> {
    instances
        .iter()
        .cloned()
        .map(|mut inst| {
            let mut mapped = Vec::new();
            for b in &inst.bodies {
                let prefix = format!("{b}/");
                for s in bodies {
                    if s.name == *b || s.name.starts_with(&prefix) {
                        mapped.push(s.name.clone());
                    }
                }
            }
            inst.bodies = mapped;
            inst
        })
        .collect()
}

/// Extract placed instances from an evaluated SolidCraft `.solidcraft` document.
pub(crate) fn from_solidcraft(doc: &Document, state: &ModelState, renamed: &[(String, String)]) -> crate::Result<Extracted> {
    if doc.occurrences.is_empty() {
        return Ok(Extracted { instances: Vec::new(), warnings: Vec::new() });
    }
    let rename_map: HashMap<&str, &str> = renamed.iter().map(|(old, new)| (old.as_str(), new.as_str())).collect();
    let comp_names: HashMap<u64, &str> = doc.components.iter().map(|c| (c.id, c.name.as_str())).collect();
    let mut children: HashMap<u64, Vec<&Occurrence>> = HashMap::new();
    for o in &doc.occurrences {
        children.entry(o.parent).or_default().push(o);
    }

    let (inactive, owners, frames) =
        guard("read occurrences", || Ok((doc.inactive_pattern_occurrences(), doc.model_body_components(state), doc.body_frames_with_source(state))))?;
    let own_body_comps: BTreeSet<u64> = owners.into_iter().collect();
    let marker = doc.marker.unwrap_or(doc.features.len());
    let suppressed_comps: BTreeSet<u64> = doc
        .components
        .iter()
        .map(|c| c.id)
        .filter(|id| {
            children.get(id).is_none_or(Vec::is_empty)
                && !own_body_comps.contains(id)
                && doc.features.iter().take(marker).any(|f| f.component == *id && f.suppressed)
        })
        .collect();

    let mut bodies_by_path: HashMap<Vec<u64>, Vec<(String, String)>> = HashMap::new();
    for (world_name, _, _, path, _) in frames {
        if path.is_empty() {
            continue;
        }
        let final_name = rename_map.get(world_name.as_str()).copied().unwrap_or(world_name.as_str()).to_string();
        bodies_by_path.entry(path).or_default().push((world_name, final_name));
    }

    let hidden_occs: BTreeSet<&[u64]> = doc.visibility.hidden_occurrences.iter().map(Vec::as_slice).collect();
    let hidden_bodies: BTreeSet<&str> = doc.visibility.hidden_bodies.iter().map(String::as_str).collect();

    struct FrameCtx<'a> {
        children: &'a HashMap<u64, Vec<&'a Occurrence>>,
        comp_names: &'a HashMap<u64, &'a str>,
        inactive: &'a BTreeSet<u64>,
        suppressed_comps: &'a BTreeSet<u64>,
        bodies_by_path: &'a HashMap<Vec<u64>, Vec<(String, String)>>,
        hidden_occs: &'a BTreeSet<&'a [u64]>,
        hidden_bodies: &'a BTreeSet<&'a str>,
        out: Vec<PartInstance>,
        warnings: Vec<String>,
    }

    #[allow(clippy::too_many_arguments)]
    fn walk(
        ctx: &mut FrameCtx<'_>,
        comp: u64,
        occ_path: &[u64],
        parent_id: Option<&str>,
        display_names: &[&str],
        world: Mat,
        parent_suppressed: bool,
        parent_hidden: bool,
    ) {
        if ctx.out.len() >= MAX_PLACEMENTS || occ_path.len() > MAX_PLACEMENT_DEPTH {
            return;
        }
        let Some(kids) = ctx.children.get(&comp) else {
            return;
        };
        for o in kids {
            if ctx.out.len() >= MAX_PLACEMENTS {
                break;
            }
            let mut next_path = occ_path.to_vec();
            next_path.push(o.id);
            let id = format_id(&next_path);
            let mut next_names = display_names.to_vec();
            next_names.push(o.name.as_str());
            let path_str = next_names.join("/");
            let next_world = mat_mul(&world, &o.transform);
            if let Err(why) = check_rigid_transform(&row_major(next_world)) {
                ctx.warnings.push(left_out(&path_str, why));
                continue;
            }
            let suppressed = parent_suppressed || ctx.inactive.contains(&o.id) || ctx.suppressed_comps.contains(&o.component);
            let entries: &[(String, String)] = if suppressed { &[] } else { ctx.bodies_by_path.get(&next_path).map_or(&[], Vec::as_slice) };
            let bodies: Vec<String> = entries.iter().map(|(_, final_name)| final_name.clone()).collect();
            let hidden_occ = parent_hidden || ctx.hidden_occs.contains(&next_path.as_slice());
            let all_bodies_hidden = !entries.is_empty()
                && entries
                    .iter()
                    .all(|(orig, final_name)| ctx.hidden_bodies.contains(orig.as_str()) || ctx.hidden_bodies.contains(final_name.as_str()));
            let visible = !hidden_occ && !all_bodies_hidden;
            let component = ctx.comp_names.get(&o.component).copied().unwrap_or(o.name.as_str()).to_string();
            ctx.out.push(PartInstance {
                id: id.clone(),
                occurrence_path: next_path.clone(),
                name: o.name.clone(),
                path: path_str,
                component,
                parent: parent_id.map(str::to_string),
                transform: row_major(next_world),
                initial_transform: None,
                bodies,
                visible,
                suppressed,
            });
            walk(ctx, o.component, &next_path, Some(&id), &next_names, next_world, suppressed, hidden_occ);
        }
    }

    let mut ctx = FrameCtx {
        children: &children,
        comp_names: &comp_names,
        inactive: &inactive,
        suppressed_comps: &suppressed_comps,
        bodies_by_path: &bodies_by_path,
        hidden_occs: &hidden_occs,
        hidden_bodies: &hidden_bodies,
        out: Vec::new(),
        warnings: Vec::new(),
    };
    walk(&mut ctx, 0, &[], None, &[], IDENTITY, false, false);
    Ok(Extracted { instances: ctx.out, warnings: ctx.warnings })
}

fn left_out(path: &str, why: &str) -> String {
    format!("Occurrence `{path}` and its sub-occurrences are not instances ({why}); their bodies stay in the geometry.")
}

/// Extract placed instances from a STEP / CAD exchange import tree.
pub(crate) fn from_step(imp: &solidcraft_kernel::StepImport, skip: &[u64], design_bodies: &[Shape]) -> Extracted {
    let none = || Extracted { instances: Vec::new(), warnings: Vec::new() };
    let tree = &imp.tree;
    if tree.is_empty() {
        return none();
    }
    let skip: BTreeSet<u64> = skip.iter().copied().collect();
    let mut body_name_by_idx: BTreeMap<usize, String> = BTreeMap::new();
    let mut body_cursor = 0usize;
    for k in 0..imp.bodies.len() {
        if skip.contains(&(k as u64)) {
            continue;
        }
        if let Some(shape) = design_bodies.get(body_cursor) {
            body_name_by_idx.insert(k, shape.name.clone());
            body_cursor += 1;
        }
    }

    // A single root product with no child occurrences and at most an identity placement is a
    // plain single-part import, not an assembly of occurrences.
    if let [only] = tree.as_slice()
        && only.children.is_empty()
        && only.transform == IDENTITY
        && only.bodies.iter().all(|&i| imp.bodies.get(i).and_then(|b| b.instance.as_ref()).is_none())
    {
        return none();
    }

    let (roots, root_world): (&[StepNode], Mat) = if let [only] = tree.as_slice()
        && only.bodies.is_empty()
        && !only.children.is_empty()
    {
        (&only.children, only.transform)
    } else {
        (tree.as_slice(), IDENTITY)
    };

    struct StepCtx<'a> {
        imp: &'a solidcraft_kernel::StepImport,
        body_name_by_idx: &'a BTreeMap<usize, String>,
        out: Vec<PartInstance>,
        warnings: Vec<String>,
    }

    fn walk_step(ctx: &mut StepCtx<'_>, nodes: &[StepNode], occ_path: &[u64], parent_id: Option<&str>, display_names: &[String], parent_world: Mat) {
        if ctx.out.len() >= MAX_PLACEMENTS || occ_path.len() > MAX_PLACEMENT_DEPTH {
            return;
        }
        for (idx, node) in nodes.iter().enumerate() {
            if ctx.out.len() >= MAX_PLACEMENTS {
                break;
            }
            let mut next_path = occ_path.to_vec();
            next_path.push((idx as u64) + 1);
            let id = format_id(&next_path);
            let world = mat_mul(&parent_world, &node.transform);

            // Bodies the design kept; a skipped one neither belongs to the instance nor counts for its visibility.
            let kept: Vec<usize> = node.bodies.iter().copied().filter(|i| ctx.body_name_by_idx.contains_key(i)).collect();
            let bodies: Vec<String> = kept.iter().filter_map(|i| ctx.body_name_by_idx.get(i).cloned()).collect();
            let instance_name = node
                .bodies
                .iter()
                .filter_map(|&i| ctx.imp.bodies.get(i).and_then(|b| b.instance.as_deref()))
                .next()
                .map(str::to_string)
                .unwrap_or_else(|| node.name.clone());
            let mut next_names = display_names.to_vec();
            next_names.push(instance_name.clone());
            let path_str = next_names.join("/");
            if let Err(why) = check_rigid_transform(&row_major(world)) {
                ctx.warnings.push(left_out(&path_str, why));
                continue;
            }

            let own_hidden = !kept.is_empty() && kept.iter().all(|&i| ctx.imp.bodies.get(i).is_some_and(|b| b.hidden));
            let slot = ctx.out.len();
            ctx.out.push(PartInstance {
                id: id.clone(),
                occurrence_path: next_path.clone(),
                name: instance_name,
                path: path_str,
                component: node.name.clone(),
                parent: parent_id.map(str::to_string),
                transform: row_major(world),
                initial_transform: None,
                bodies,
                visible: !own_hidden,
                suppressed: false,
            });
            walk_step(ctx, &node.children, &next_path, Some(&id), &next_names, world);
            // A sub-assembly node with no own bodies is hidden when all its placed children are hidden.
            if kept.is_empty()
                && !node.children.is_empty()
                && let Some(children_start) = ctx.out.get((slot + 1)..)
                && !children_start.is_empty()
                && children_start.iter().all(|c| !c.visible)
                && let Some(this) = ctx.out.get_mut(slot)
            {
                this.visible = false;
            }
        }
    }

    let mut ctx = StepCtx { imp, body_name_by_idx: &body_name_by_idx, out: Vec::new(), warnings: Vec::new() };
    walk_step(&mut ctx, roots, &[], None, &[], root_world);
    Extracted { instances: ctx.out, warnings: ctx.warnings }
}

#[cfg(test)]
mod tests {
    use super::from_step;
    use crate::{open_design, open_geometry, sample};

    #[test]
    fn single_part_design_has_no_instances() {
        let design = open_design(&sample::plate_design(&sample::Plate::default()).unwrap()).unwrap();
        assert!(design.instances().is_empty(), "{:?}", design.instances());
        assert!(design.instance_of_body(&design.bodies[0].name).is_none());
    }

    #[test]
    fn step_assembly_extracts_instances_and_visibility() {
        let bytes = sample::step_assembly(10.0).unwrap();
        let (design, warnings) = open_geometry("pair.step", &bytes).unwrap();
        assert!(warnings.is_empty(), "{warnings:?}");
        assert_eq!(design.instances().len(), 2);

        let left = design.instance("Left").unwrap();
        let right = design.instance("Right").unwrap();
        assert_eq!(left.component, "Pad");
        assert_eq!(right.component, "Pad");
        assert_eq!(left.parent, None);
        assert_eq!(right.parent, None);
        assert!(left.visible && !left.suppressed);
        assert!(right.visible && !right.suppressed);
        assert_eq!(left.origin(), [0.0, 0.0, 0.0]);
        assert!((right.origin()[0] - 10.0).abs() < 1e-9, "{:?}", right.origin());
        assert_eq!(left.bodies.len(), 1);
        assert_eq!(right.bodies.len(), 1);
        assert_ne!(left.bodies[0], right.bodies[0]);
        assert_eq!(design.instance_of_body(&left.bodies[0]).unwrap().id, left.id);
        assert_eq!(design.instance_of_body(&right.bodies[0]).unwrap().id, right.id);
        assert!(design.instance_of_body(&format!("{}/not-a-cell", left.bodies[0])).is_none());

        // Partitioning then uncutting (`partitioned(&[])`) restores opened body ownership.
        let cut = design
            .partitioned(&[crate::Cut { name: "Half".into(), point: [0.0, 0.0, 2.0], normal: [0.0, 0.0, 1.0], bodies: Vec::new(), optional: false }])
            .unwrap();
        let left_cut = cut.instance("Left").unwrap();
        assert_eq!(left_cut.bodies, vec![format!("{}/a", left.bodies[0]), format!("{}/b", left.bodies[0])]);
        assert!(cut.instance_of_body(&format!("{}/not-a-cell", left.bodies[0])).is_none());
        let uncut = cut.partitioned(&[]).unwrap();
        assert_eq!(uncut.instance("Left").unwrap().bodies, left.bodies);
        assert_eq!(uncut.instance("Right").unwrap().bodies, right.bodies);
        assert_eq!(uncut.instance_of_body(&left.bodies[0]).unwrap().id, left.id);

        // Mark the STEP assembly's shared solid invisible and verify instance visibility follows.
        let asm_text = String::from_utf8(bytes).unwrap();
        let next = asm_text.lines().filter_map(|l| l.split_once('=')?.0.trim().strip_prefix('#')?.parse::<u64>().ok()).max().unwrap() + 1;
        let solid = asm_text.lines().find(|line| line.contains("MANIFOLD_SOLID_BREP(")).unwrap();
        let id = solid.split_once('=').unwrap().0.trim();
        let mut hidden = asm_text.clone();
        hidden.insert_str(asm_text.rfind("ENDSEC;").unwrap(), &format!("#{next}=INVISIBILITY(({id}));\n"));
        let (hidden_design, hidden_warnings) = open_geometry("pair_vis.step", hidden.as_bytes()).unwrap();
        assert_eq!(hidden_warnings.hidden.len(), 2, "{hidden_warnings:?}");
        assert_eq!(hidden_design.instances().len(), 2);
        assert!(hidden_design.instances().iter().all(|i| !i.visible));
    }

    /// A sub-assembly whose own hidden body the design left out stays visible while its child is.
    #[test]
    fn step_visibility_ignores_bodies_the_design_skipped() {
        use solidcraft_kernel::{ExportBody, ExportProduct, StepHeader, guard, step_export_products};
        let shape = crate::block([0.0; 3], [2.0, 3.0, 4.0]).unwrap();
        let place = |x| [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [x, 0.0, 0.0, 1.0]];
        let root = ExportProduct {
            part_number: String::new(),
            revision: String::new(),
            name: "Root".into(),
            bodies: vec![],
            children: vec![(1, place(0.0), "Asm".into())],
        };
        let asm = ExportProduct {
            part_number: String::new(),
            revision: String::new(),
            name: "Asm".into(),
            bodies: vec![ExportBody { name: "Cap".into(), body: &shape.body, color: None }],
            children: vec![(2, place(5.0), "Leaf".into())],
        };
        let leaf = ExportProduct {
            part_number: String::new(),
            revision: String::new(),
            name: "Leaf".into(),
            bodies: vec![ExportBody { name: "Insert".into(), body: &shape.body, color: None }],
            children: vec![],
        };
        let text = guard("write", || step_export_products(&[root, asm, leaf], 0, &StepHeader::default())).unwrap();
        let next = text.lines().filter_map(|l| l.split_once('=')?.0.trim().strip_prefix('#')?.parse::<u64>().ok()).max().unwrap() + 1;
        let cap = text.lines().find(|l| l.contains("MANIFOLD_SOLID_BREP('Cap'")).unwrap();
        let id = cap.split_once('=').unwrap().0.trim();
        let mut hidden = text.clone();
        hidden.insert_str(text.rfind("ENDSEC;").unwrap(), &format!("#{next}=INVISIBILITY(({id}));\n"));
        let (design, _) = open_geometry("asm.step", hidden.as_bytes()).unwrap();
        let imported = solidcraft_io::step_import_feature(hidden.as_bytes(), "asm.step").unwrap();
        let skipped = imported.import.bodies.iter().position(|b| b.hidden).unwrap();
        // As for a source whose hidden bodies the design leaves out: the skipped body has no design body.
        let kept: Vec<_> = design.bodies.iter().enumerate().filter(|(i, _)| *i != skipped).map(|(_, b)| b.clone()).collect();
        let out = from_step(&imported.import, &[skipped as u64], &kept);
        let find = |name: &str| out.instances.iter().find(|i| i.name == name).unwrap();
        assert!(find("Asm").bodies.is_empty());
        assert!(find("Asm").visible, "{:?}", find("Asm"));
        assert!(find("Leaf").visible);
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn multi_occurrence_design_extracts_instances_transforms_and_bodies() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Block"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Block", "translate": [100, 0, 0]}},
            {"command": "occurrence.ground", "params": {"occurrence": "Block:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Block:1", "axis": [0, 0, 1], "angle": "90 deg", "translate": [0, 50, 0]}}
        ]}"#;
        let design = open_design(&crate::script_design(script).unwrap()).unwrap();
        assert!(design.errors.is_empty(), "{:?}", design.errors);
        assert_eq!(design.instances().len(), 2);

        let first = design.instance("Block:1").unwrap();
        let second = design.instance("Block:2").unwrap();
        assert_ne!(first.id, second.id);
        assert_eq!(first.component, "Block");
        assert_eq!(second.component, "Block");
        assert_eq!(first.parent, None);
        assert_eq!(second.parent, None);
        assert_eq!(first.bodies, vec!["B"]);
        assert_eq!(second.bodies, vec!["B (Block:2)"]);
        assert!(first.visible && !first.suppressed);
        assert!(second.visible && !second.suppressed);

        // Local box centre [5, 2, 1] maps to each placed body's centroid.
        let close = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6);
        let c1 = design.body(&first.bodies[0]).unwrap().measure().unwrap().centroid;
        let c2 = design.body(&second.bodies[0]).unwrap().measure().unwrap().centroid;
        assert!(close(first.transform_point([5.0, 2.0, 1.0]), c1), "{:?} vs {c1:?}", first.transform_point([5.0, 2.0, 1.0]));
        assert!(close(second.transform_point([5.0, 2.0, 1.0]), c2), "{:?} vs {c2:?}", second.transform_point([5.0, 2.0, 1.0]));
        assert!(close(second.origin(), [100.0, 0.0, 0.0]));

        // Existing tessellation & body naming remain untouched.
        for body in &design.bodies {
            let mesh = body.tessellate(0.05).unwrap();
            assert!((mesh.enclosed_volume() - 80.0).abs() < 1e-6);
        }
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn nested_subassembly_instances_track_parents_and_composed_transforms() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "SubAsm"}},
            {"command": "component.create", "params": {"name": "Pin", "parent": "SubAsm"}},
            {"command": "solid.box", "params": {"length": 4, "width": 4, "height": 10, "body_name": "P"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Pin:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Pin:1", "translate": [0, 5, 0]}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "SubAsm", "translate": [200, 10, 0]}}
        ]}"#;
        let design = open_design(&crate::script_design(script).unwrap()).unwrap();
        assert!(design.errors.is_empty(), "{:?}", design.errors);
        assert_eq!(design.instances().len(), 4);

        let sub1 = design.instance("SubAsm:1").unwrap();
        let sub2 = design.instance("SubAsm:2").unwrap();
        let pin1 = design.instance("SubAsm:1/Pin:1").unwrap();
        let pin2 = design.instance("SubAsm:2/Pin:1").unwrap();

        assert_eq!(sub1.parent, None);
        assert_eq!(sub2.parent, None);
        assert_eq!(pin1.parent.as_deref(), Some(sub1.id.as_str()));
        assert_eq!(pin2.parent.as_deref(), Some(sub2.id.as_str()));
        assert_eq!(pin1.component, "Pin");
        assert_eq!(pin2.component, "Pin");

        let close = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6);
        assert!(close(pin1.origin(), [0.0, 5.0, 0.0]), "{:?}", pin1.origin());
        assert!(close(pin2.origin(), [200.0, 15.0, 0.0]), "{:?}", pin2.origin());

        let c2 = design.body(&pin2.bodies[0]).unwrap().measure().unwrap().centroid;
        assert!(close(pin2.transform_point([2.0, 2.0, 5.0]), c2), "{:?} vs {c2:?}", pin2.transform_point([2.0, 2.0, 5.0]));
        assert_eq!(design.instance_subtree(&sub2.id).len(), 2);
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn hidden_and_suppressed_instances_record_state() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Block"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Block", "translate": [30, 0, 0]}},
            {"command": "component.create", "params": {"name": "Spare"}},
            {"command": "solid.box", "params": {"length": 5, "width": 5, "height": 5, "body_name": "S"}},
            {"command": "timeline.suppress", "params": {"feature": "Box2", "suppressed": true}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "browser.visibility", "params": {"paths": [[4]], "visible": false}}
        ]}"#;
        let design = open_design(&crate::script_design(script).unwrap()).unwrap();
        let b1 = design.instance("Block:1").unwrap();
        let b2 = design.instance("Block:2").unwrap();
        let spare = design.instance("Spare:1").unwrap();
        assert!(b1.visible && !b1.suppressed);
        assert!(!b2.visible && !b2.suppressed);
        assert!(spare.suppressed);
        assert!(spare.bodies.is_empty());
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn partitioned_assembly_remaps_instance_bodies() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Block"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Block", "translate": [20, 0, 0]}}
        ]}"#;
        let design = open_design(&crate::script_design(script).unwrap()).unwrap();
        let cut = design
            .partitioned(&[crate::Cut { name: "Mid".into(), point: [0.0, 0.0, 1.0], normal: [0.0, 0.0, 1.0], bodies: Vec::new(), optional: false }])
            .unwrap();
        let b1 = cut.instance("Block:1").unwrap();
        let b2 = cut.instance("Block:2").unwrap();
        assert_eq!(b1.bodies, vec!["B/a", "B/b"]);
        assert_eq!(b2.bodies, vec!["B (Block:2)/a", "B (Block:2)/b"]);
        assert_eq!(cut.instance_of_body("B/a").unwrap().id, b1.id);
        assert!(cut.instance_of_body("B/not-a-cell").is_none());
        assert!(cut.instance_of_body("B").is_none());

        let uncut = cut.partitioned(&[]).unwrap();
        assert_eq!(uncut.instance("Block:1").unwrap().bodies, vec!["B"]);
        assert_eq!(uncut.instance("Block:2").unwrap().bodies, vec!["B (Block:2)"]);
        assert_eq!(uncut.instance_of_body("B").unwrap().id, b1.id);
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn hidden_split_bodies_keep_occurrence_invisible() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Holder"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "Pin"}},
            {"command": "solid.split_body", "params": {"body": "Pin", "plane": {"origin": [5, 0, 0], "normal": [1, 0, 0]}}},
            {"command": "browser.visibility", "params": {"items": ["Pin", "Pin (1)"], "visible": false}}
        ]}"#;
        let design = open_design(&crate::script_design(script).unwrap()).unwrap();
        assert!(design.errors.is_empty(), "{:?}", design.errors);
        let holder = design.instance("Holder:1").unwrap();
        let mut bodies = holder.bodies.clone();
        bodies.sort();
        assert_eq!(bodies, vec!["Pin.1", "Pin.2"]);
        assert!(!holder.visible, "hidden split bodies must hide owning occurrence");
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn instance_transforms_move_bodies_and_restore_bit_for_bit() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 20, "width": 4, "height": 2, "body_name": "Bar"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Arm", "translate": [0, 30, 0]}}
        ]}"#;
        let design = open_design(&crate::script_design(script).unwrap()).unwrap();
        let initial_mesh = design.body("Bar").unwrap().tessellate(0.05).unwrap();
        let initial_faces: Vec<String> = design.body("Bar").unwrap().faces().iter().map(|f| f.name.clone()).collect();
        let initial_instances = design.instances().to_vec();

        // Sweep Arm:1 through several angles and return to initial.
        let mut current = design.clone();
        for step in 1..=9 {
            let mut moved_insts = initial_instances.clone();
            let rot =
                fieldcraft_model::rigid_transform([5.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], (f64::from(step) * 10.0).to_radians()).unwrap();
            moved_insts[0].initial_transform = Some(moved_insts[0].transform);
            moved_insts[0].transform = fieldcraft_model::compose_transform(&rot, &moved_insts[0].transform);
            current = current.with_instance_transforms(&moved_insts).unwrap();
            let bar = current.body("Bar").unwrap();
            let m = bar.measure().unwrap();
            assert!((m.volume - 160.0).abs() < 1e-6);
            assert_eq!(bar.faces().iter().map(|f| f.name.clone()).collect::<Vec<_>>(), initial_faces);
            // Second arm stayed untouched.
            assert!((current.body("Bar (Arm:2)").unwrap().measure().unwrap().centroid[1] - 32.0).abs() < 1e-6);
        }

        let restored = current.with_instance_transforms(&initial_instances).unwrap();
        let restored_mesh = restored.body("Bar").unwrap().tessellate(0.05).unwrap();
        assert_eq!(restored_mesh, initial_mesh);
        assert!(restored.base_bodies.is_none());
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn with_instance_transforms_preserves_omitted_moved_instances() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 20, "width": 4, "height": 2, "body_name": "Bar"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Arm", "translate": [0, 30, 0]}}
        ]}"#;
        let design = open_design(&crate::script_design(script).unwrap()).unwrap();
        let mut moved = design.instances().to_vec();
        let rot = fieldcraft_model::rigid_transform([15.0, 0.0, 0.0], [0.0; 3], [0.0, 0.0, 1.0], 0.0).unwrap();
        moved[0].initial_transform = Some(moved[0].transform);
        moved[0].transform = fieldcraft_model::compose_transform(&rot, &moved[0].transform);
        let d_moved = design.with_instance_transforms(&moved).unwrap();
        let x_before = d_moved.body("Bar").unwrap().measure().unwrap().centroid[0];
        let kept = d_moved.with_instance_transforms(&[]).unwrap();
        assert_eq!(kept.instances(), d_moved.instances());
        assert!((kept.body("Bar").unwrap().measure().unwrap().centroid[0] - x_before).abs() < 1e-12);
    }
}
