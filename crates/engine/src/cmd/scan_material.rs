//! Stiffness from a scan (`model.material.scan`): each element of a set gets the Young's modulus
//! that a CT scan's density gives where the element lies, as bone needs (its stiffness follows its
//! density, and that varies all through it).
//!
//! The scan's value becomes a density by the calibration of the scanner (ρ = value ×
//! `density_per_unit` + `density_at_zero`), and the density a modulus by a power law,
//! E = `modulus` · (ρ / `reference_density`)^`exponent`: the form Morgan, Bayraktar & Keaveny fit to
//! human trabecular bone, with constants that differ from one anatomic site to the next (*J.
//! Biomech.* 36, 2003, 897–904). So the constants are the user's, and none is assumed here.
//!
//! An element's modulus is the mean over its volume of the modulus at its integration points, not
//! the modulus at its mean density: the law is not linear, and averaging the modulus came closer to
//! strains measured on a femur (Taddei et al., *Med. Eng. Phys.* 29, 2007, 973–979).
//!
//! A deck and a solver take a material per section, not per element, so elements are grouped by
//! modulus in equal ratios: no element's modulus is further from its group's than the `tolerance`
//! asked for. Each group is an element set, a material and a section, `<name>-1` (the softest) on.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::dense::det3;
use fieldcraft_fem::element_type;
use fieldcraft_io::nifti;
use fieldcraft_io::roots::Access;
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{Elastic, Formulation, Material, Model, Section, SectionKind, Set};
use serde_json::{Value, json};

use super::{opt, optional_number, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const MATERIAL_SCAN: CommandSpec = CommandSpec {
    id: "model.material.scan",
    label: "Material from Scan",
    params: r#"{"path": "femur.nii.gz", "set": "Bone", "density_per_unit": density per unit of scan value, "density_at_zero"?: density at scan value 0 (default 0), "modulus": Young's modulus at the reference density, "exponent": number, "poisson": number, "reference_density"?: density (default 1 g/cm³), "min_modulus"?: floor of the modulus, "tolerance"?: 0.02, "axes"?: "ras|lps", "name"?: "Bone"} — gives each solid element of the set the modulus E = modulus × (density / reference_density)^exponent from a CT scan (NIfTI-1, .nii or .nii.gz), averaged over the element, as materials, sets and solid sections `<name>-1`…; replaces the solid sections the set had"#,
    form: Some(super::forms::MATERIAL_SCAN),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh, Requirement::Set],
    run: from_scan,
};

/// The largest scan file read (bytes).
const MAX_FILE_BYTES: u64 = nifti::MAX_BYTES as u64;

/// The most groups of elements one scan makes: each is a set, a material and a section.
const MAX_GROUPS: usize = 1000;

/// The stiffest an element may be: diamond's modulus is near 1.1 × 10¹² Pa, so more is a wrong
/// calibration or a wrong unit.
const MAX_MODULUS: f64 = 1e13;

/// How far an element's modulus may be from its group's, as a fraction, when none is given.
const TOLERANCE: f64 = 0.02;
pub(super) const MIN_TOLERANCE: f64 = 0.001; // unit-factors: a fraction of a modulus
pub(super) const MAX_TOLERANCE: f64 = 0.5;

/// From a scan's value to a modulus.
struct Law {
    density_per_unit: f64,
    density_at_zero: f64,
    modulus: f64,
    exponent: f64,
    reference: f64,
    floor: f64,
}

impl Law {
    /// The density (none below zero: air and fat calibrate to less than nothing), the modulus, and whether the
    /// floor set it (the power law gave no more than the floor).
    fn at(&self, value: f64) -> (f64, f64, bool) {
        let density = (value * self.density_per_unit + self.density_at_zero).max(0.0);
        let raw = self.modulus * libm::pow(density / self.reference, self.exponent);
        (density, raw.max(self.floor), raw <= self.floor)
    }
}

/// What the scan says of one element.
struct Reading {
    label: u32,
    volume: f64,
    density: f64,
    modulus: f64,
    /// Every integration point received the floor.
    at_floor: bool,
}

fn finite(p: &Value, key: &str) -> Result<f64> {
    let v: f64 = req(p, key)?;
    if v.is_finite() { Ok(v) } else { Err(EngineError::invalid(key, "must be a finite number")) }
}

fn above_zero(key: &str, v: f64) -> Result<f64> {
    if v > 0.0 && v.is_finite() { Ok(v) } else { Err(EngineError::invalid(key, "must be above zero")) }
}

fn from_scan(s: &mut Session, p: &Value) -> Result<Value> {
    let set: String = req(p, "set")?;
    let name = opt::<String>(p, "name")?.filter(|n| !n.is_empty()).unwrap_or_else(|| "Bone".into());
    let law = Law {
        density_per_unit: finite(p, "density_per_unit")?,
        density_at_zero: optional_number(p, "density_at_zero", 0.0)?,
        modulus: above_zero("modulus", finite(p, "modulus")?)?,
        exponent: above_zero("exponent", finite(p, "exponent")?)?,
        reference: above_zero("reference_density", optional_number(p, "reference_density", 1000.0)?)?, // unit-factors: 1 g/cm³ in SI, a default
        floor: optional_number(p, "min_modulus", 0.0)?.max(0.0),
    };
    let poisson = finite(p, "poisson")?;
    let tolerance = optional_number(p, "tolerance", TOLERANCE)?;
    if !(MIN_TOLERANCE..=MAX_TOLERANCE).contains(&tolerance) {
        return Err(EngineError::invalid("tolerance", format!("must be from {MIN_TOLERANCE} to {MAX_TOLERANCE}")));
    }
    let flipped = match opt::<String>(p, "axes")?.as_deref() {
        None | Some("ras") => false,
        Some("lps") => true,
        Some(_) => return Err(EngineError::invalid("axes", "choose ras or lps")),
    };

    // A remesh marks its sets stale: their labels may name other elements now, so the selection is taken again.
    if s.model.set(&set).is_some_and(|d| d.stale.is_some()) {
        return Err(EngineError::invalid("set", format!("`{set}` was marked stale by a remesh: define the selection again")));
    }
    let elements = s.model.resolve_set(&set)?.elements;
    if elements.is_empty() {
        return Err(EngineError::invalid("set", format!("`{set}` holds no elements: choose a set of solid elements")));
    }
    let path = super::file_param(s, p, "path", Access::Read)?;
    let image = nifti::read(super::file::read_file(&path, MAX_FILE_BYTES)?)?;

    let readings = read_elements(s, &elements, &image, &law, flipped)?;
    let groups = group(&readings, tolerance)?;
    let (formulation, replaced) = clear_sections(&mut s.model, &elements, &name)?;

    let mut sections = Vec::with_capacity(groups.len());
    for (k, g) in groups.iter().enumerate() {
        let part = format!("{name}-{}", k + 1);
        let volume: f64 = g.members.iter().map(|r| r.volume).sum();
        let density = g.members.iter().map(|r| r.volume * r.density).sum::<f64>() / volume;
        s.model.add_set(&part, Set { elements: g.members.iter().map(|r| r.label).collect(), ..Set::default() })?;
        s.model.add_material(
            &part,
            Material {
                elastic: Some(Elastic::Isotropic { young: g.modulus, poisson }),
                density: (density > 0.0).then_some(density),
                ..Material::default()
            },
        )?;
        let section = Section { set: part.clone(), material: part.clone(), kind: SectionKind::Solid {}, formulation, reference_point: None };
        s.model.add_section(&part, section)?;
        s.model.record_made_section(&part)?;
        sections.push(json!({"name": part, "modulus": g.modulus, "density": density, "elements": g.members.len(), "volume": volume}));
    }

    let volume: f64 = readings.iter().map(|r| r.volume).sum();
    let mean = |of: fn(&Reading) -> f64| readings.iter().map(|r| r.volume * of(r)).sum::<f64>() / volume;
    let ends = |of: fn(&Reading) -> f64| readings.iter().map(of).fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], v| [low.min(v), high.max(v)]);
    let (density, modulus) = (ends(|r| r.density), ends(|r| r.modulus));
    Ok(json!({
        "elements": readings.len(),
        "voxels": image.size(),
        "volume": volume,
        "density": {"min": density[0], "max": density[1], "mean": mean(|r| r.density)},
        "modulus": {"min": modulus[0], "max": modulus[1], "mean": mean(|r| r.modulus)},
        "at_min_modulus": readings.iter().filter(|r| law.floor > 0.0 && r.at_floor).count(),
        "sections": sections,
        "replaced": replaced,
    }))
}

/// The volume, mean density and mean modulus of each element, by the integration rule that is exact
/// for its mass (more points than its stiffness has: they see more of the scan).
fn read_elements(s: &Session, elements: &[u32], image: &nifti::Image, law: &Law, flipped: bool) -> Result<Vec<Reading>> {
    // From the model's axes to the image's (x right, y front): DICOM's x and y run the other way.
    let turn = |x: [f64; 3]| if flipped { [-x[0], -x[1], x[2]] } else { x };
    fieldcraft_model::progress::stage("Reading the scan at the elements", Some(elements.len() as f64), "elements");
    let mut rules = BTreeMap::new();
    let mut readings = Vec::with_capacity(elements.len());
    let mut outside = 0usize;
    for (done, &label) in elements.iter().enumerate() {
        if done % 4096 == 0 {
            fieldcraft_model::progress::count(done as f64);
            fieldcraft_model::progress::check()?;
        }
        let element = s.model.element(label).ok_or_else(|| EngineError::Params(format!("element {label} is not in the mesh")))?;
        let kind = element.kind;
        if let std::collections::btree_map::Entry::Vacant(e) = rules.entry(kind.name()) {
            let ty = element_type(kind).map_err(|_| {
                EngineError::invalid("set", format!("element {label} is a {}: a scan gives stiffness to solid elements only", kind.name()))
            })?;
            e.insert(ty.mass.points().into_iter().map(|q| ((ty.shape)(q.xi), q.weight)).collect::<Vec<_>>());
        }
        let nodes: Option<Vec<[f64; 3]>> = element.nodes.iter().map(|&n| s.model.node(n).map(|n| n.xyz)).collect();
        let nodes = nodes.ok_or_else(|| EngineError::Params(format!("element {label} has a node that is not in the mesh")))?;
        let mut sum = Reading { label, volume: 0.0, density: 0.0, modulus: 0.0, at_floor: true };
        let mut missed = false;
        for (shape, weight) in rules.get(kind.name()).into_iter().flatten() {
            let mut at = [0.0; 3];
            let mut jacobian = [[0.0; 3]; 3];
            for ((n, dn), x) in shape.values().iter().zip(shape.derivatives()).zip(&nodes) {
                for (b, xb) in x.iter().enumerate() {
                    at[b] += n * xb;
                    for (row, d) in jacobian.iter_mut().zip(dn) {
                        row[b] += d * xb;
                    }
                }
            }
            let volume = det3(&jacobian) * weight;
            if !(volume > 0.0) {
                return Err(EngineError::Params(format!("element {label} is inverted or has no volume: repair the mesh first (Check Mesh)")));
            }
            let Some(value) = image.sample(turn(at)) else {
                missed = true;
                break;
            };
            let (density, modulus, floored) = law.at(value);
            sum.at_floor &= floored;
            sum.volume += volume;
            sum.density += volume * density;
            sum.modulus += volume * modulus;
        }
        if missed {
            outside += 1;
            continue;
        }
        sum.density /= sum.volume;
        sum.modulus /= sum.volume;
        if !(sum.modulus <= MAX_MODULUS) {
            return Err(EngineError::invalid(
                "modulus",
                format!("gives element {label} a stiffness beyond any material's: check the calibration, the reference density and the units"),
            ));
        }
        if !(sum.modulus > 0.0) {
            return Err(EngineError::invalid(
                "min_modulus",
                format!("is needed: element {label} has no density in the scan, so the law gives it no stiffness"),
            ));
        }
        readings.push(sum);
    }
    if outside > 0 {
        let show = |v: f64| Quantity::Length.format(v, s.units()).unwrap_or_else(|_| v.to_string());
        let [a, b] = image.bounds().map(turn);
        let spans: Vec<String> =
            ["x", "y", "z"].iter().enumerate().map(|(k, axis)| format!("{axis} {} to {}", show(a[k].min(b[k])), show(a[k].max(b[k])))).collect();
        return Err(EngineError::invalid(
            "path",
            format!(
                "covers only part of the set: {outside} of {} elements lie outside the scan, which spans {}. The model must be in the scan's coordinates; try the other `axes`",
                elements.len(),
                spans.join(", ")
            ),
        ));
    }
    Ok(readings)
}

struct Group<'a> {
    modulus: f64,
    members: Vec<&'a Reading>,
}

/// The elements in groups of equal ratios of modulus, softest first, each within `tolerance` of its
/// group's modulus (the middle ratio); ratios no element has are left out.
fn group(readings: &[Reading], tolerance: f64) -> Result<Vec<Group<'_>>> {
    let low = readings.iter().map(|r| r.modulus).fold(f64::INFINITY, f64::min);
    let high = readings.iter().map(|r| r.modulus).fold(0.0, f64::max);
    let span = libm::log(high / low);
    let count = (span / (2.0 * libm::log1p(tolerance))).ceil().max(1.0);
    if !count.is_finite() {
        return Err(EngineError::invalid("tolerance", "is too fine for these moduli: raise it"));
    }
    let width = span / count;
    let bin = |r: &Reading| if width > 0.0 { (libm::log(r.modulus / low) / width).floor().clamp(0.0, count - 1.0) } else { 0.0 };
    // Only the groups that hold elements count against the limit: a fine tolerance has many bins, most of them empty.
    let occupied: BTreeSet<usize> = readings.iter().map(|r| bin(r) as usize).collect();
    if occupied.len() > MAX_GROUPS {
        return Err(EngineError::invalid(
            "tolerance",
            format!("needs {} materials for moduli this far apart, over {MAX_GROUPS}: raise it, or raise `min_modulus`", occupied.len()),
        ));
    }
    let mut groups: BTreeMap<usize, Vec<&Reading>> = BTreeMap::new();
    for r in readings {
        groups.entry(bin(r) as usize).or_default().push(r);
    }
    Ok(groups.into_iter().map(|(k, members)| Group { modulus: low * libm::exp((k as f64 + 0.5) * width), members }).collect())
}

/// Take the elements out of the sections they are in, so the scan's can take their place: the
/// sections, sets and materials an earlier run called `name` made, and every solid section that lies wholly
/// in the set. Gives the formulation those sections share, and their names.
fn clear_sections(model: &mut Model, elements: &[u32], name: &str) -> Result<(Formulation, Vec<String>)> {
    let ours =
        |n: &str| n.strip_prefix(name).and_then(|r| r.strip_prefix('-')).is_some_and(|k| !k.is_empty() && k.bytes().all(|b| b.is_ascii_digit()));
    let wanted: BTreeSet<u32> = elements.iter().copied().collect();
    let mut formulation: Option<Formulation> = None;
    let mut replaced = Vec::new();
    let mut made = Vec::new();
    for (n, section) in model.sections() {
        let mine = ours(n) && model.made_sections().contains(n) && section.set == *n && section.material == *n;
        if mine {
            // Only a run that selects all of its elements may replace it: the rest would lose their section.
            let members = model.resolve_set_partial(&section.set).map(|r| r.elements).unwrap_or_default();
            if members.iter().any(|e| !wanted.contains(e)) {
                return Err(EngineError::invalid("name", format!("section `{n}` covers elements outside this set: choose another name")));
            }
            made.push(n.clone());
        } else {
            let members = model.resolve_set_partial(&section.set).map(|r| r.elements).unwrap_or_default();
            let inside = members.iter().filter(|e| wanted.contains(e)).count();
            if inside == 0 {
                continue;
            }
            if !matches!(section.kind, SectionKind::Solid {}) {
                return Err(EngineError::invalid("set", format!("has elements of section `{n}`, which is not a solid section")));
            }
            if inside < members.len() {
                return Err(EngineError::invalid(
                    "set",
                    format!("holds {inside} of the {} elements of section `{n}`: give the rest a section of their own first", members.len()),
                ));
            }
        }
        if formulation.is_some_and(|f| f != section.formulation) {
            return Err(EngineError::invalid(
                "set",
                format!("has sections of different element formulations (`{n}` is one): give them the same first"),
            ));
        }
        formulation = Some(section.formulation);
        replaced.push(n.clone());
    }
    for n in &replaced {
        model.remove_section(n)?;
    }
    for n in &made {
        model.remove_set(n)?;
        model.remove_material(n)?;
    }
    Ok((formulation.unwrap_or_default(), replaced))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 16-bit scan of 9 × 5 × 5 voxels, 0.5 mm apart from the origin, whose value is 100 per
    /// voxel along x.
    fn scan() -> Vec<u8> {
        let mut f = vec![0u8; 352];
        let mut put = |at: usize, b: &[u8]| f[at..at + b.len()].copy_from_slice(b);
        put(0, &348i32.to_le_bytes());
        for (k, n) in [3i16, 9, 5, 5].iter().enumerate() {
            put(40 + 2 * k, &n.to_le_bytes());
        }
        put(70, &4i16.to_le_bytes());
        for (k, v) in [1.0f32, 0.5, 0.5, 0.5].iter().enumerate() {
            put(76 + 4 * k, &v.to_le_bytes());
        }
        put(108, &352f32.to_le_bytes());
        put(344, b"n+1\0");
        for _ in 0..25 {
            f.extend((0..9i16).flat_map(|i| (100 * i).to_le_bytes()));
        }
        f
    }

    struct Folder(std::path::PathBuf);

    impl Folder {
        fn new(what: &str) -> Folder {
            let dir = std::env::temp_dir().join(format!("fieldcraft-scan-{what}-{}", std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            Folder(dir)
        }

        fn scan(&self) -> String {
            let path = self.0.join("bone.nii");
            std::fs::write(&path, scan()).unwrap();
            path.to_string_lossy().into_owned()
        }
    }

    impl Drop for Folder {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn bar() -> Session {
        let mut s = Session::default();
        crate::cmd::define::tests::defined_bar(&mut s);
        s
    }

    /// 1 mg/cm³ per unit of value, and 10 GPa at 1 g/cm³.
    fn params(path: &str, exponent: f64) -> Value {
        json!({"path": path, "set": "all", "density_per_unit": "1 kg/m^3", "modulus": "10 GPa", "exponent": exponent, "poisson": 0.3})
    }

    /// The stiffness of each element, by the sections (Pa).
    fn stiffness(s: &Session) -> BTreeMap<u32, f64> {
        let mut out = BTreeMap::new();
        for section in s.model.sections().values() {
            let Some(Elastic::Isotropic { young, .. }) = s.model.material(&section.material).and_then(|m| m.elastic) else { panic!("elastic") };
            for e in s.model.resolve_set(&section.set).unwrap().elements {
                assert!(out.insert(e, young).is_none(), "element {e} is in two sections");
            }
        }
        out
    }

    fn middle(s: &Session, label: u32) -> f64 {
        let e = s.model.element(label).unwrap();
        e.nodes.iter().map(|&n| s.model.node(n).unwrap().xyz[0]).sum::<f64>() / e.nodes.len() as f64
    }

    #[test]
    fn a_linear_law_gives_each_element_the_modulus_at_its_middle() {
        let folder = Folder::new("linear");
        let mut s = bar();
        let r = s.execute(MATERIAL_SCAN.id, &params(&folder.scan(), 1.0)).unwrap();
        let got = stiffness(&s);
        assert_eq!(got.len(), s.model.elements().len(), "every element has a section");
        for (&e, &young) in &got {
            // 200 kg/m³ per mm: 2 GPa per mm.
            let expect = 2e12 * middle(&s, e);
            assert!((young / expect - 1.0).abs() < TOLERANCE + 1e-9, "element {e}: {young} against {expect}");
        }
        assert_eq!(r["replaced"], json!(["bar"]));
        assert_eq!(r["elements"], got.len());
        assert_eq!(r["at_min_modulus"], 0);
        // The replies are in the display units: MPa, and t/mm³ for the density of the softest.
        let softest = got.values().copied().fold(f64::INFINITY, f64::min);
        assert!((r["sections"][0]["modulus"].as_f64().unwrap() / (softest / 1e6) - 1.0).abs() < 1e-9, "{r}");
        let mean = r["density"]["mean"].as_f64().unwrap();
        let modulus = r["modulus"]["mean"].as_f64().unwrap();
        assert!((modulus / (mean * 1e13) - 1.0).abs() < 1e-9, "{r}");
        // The elements keep the formulation they had, and the model is as complete as it was.
        assert!(s.model.section("Bone-1").unwrap().formulation.incompatible_modes);
        assert_eq!(s.execute("model.check", &json!({})).unwrap()["errors"], 0);
    }

    /// E = c ρ² is averaged over the element, which is more than its value at the mean density:
    /// over a unit cube from x₀, ∫(x₀ + t)² dt = (x₀ + ½)² + 1/12.
    #[test]
    fn the_modulus_is_averaged_not_the_density() {
        let folder = Folder::new("square");
        let mut s = bar();
        let mut p = params(&folder.scan(), 2.0);
        p["tolerance"] = json!(0.001);
        s.execute(MATERIAL_SCAN.id, &p).unwrap();
        for (&e, &young) in &stiffness(&s) {
            let nodes: Vec<f64> = s.model.element(e).unwrap().nodes.iter().map(|&n| s.model.node(n).unwrap().xyz[0] * 1e3).collect();
            let long = nodes.iter().copied().fold(0.0, f64::max) - nodes.iter().copied().fold(f64::INFINITY, f64::min);
            // 0.2 g/cm³ per mm, squared, of 10 GPa.
            let expect = 1e10 * 0.04 * ((middle(&s, e) * 1e3).powi(2) + long * long / 12.0);
            assert!((young / expect - 1.0).abs() < 0.0011, "element {e}: {young} against {expect}");
        }
    }

    #[test]
    fn a_second_run_replaces_the_first() {
        let folder = Folder::new("again");
        let mut s = bar();
        let path = folder.scan();
        let first = s.execute(MATERIAL_SCAN.id, &params(&path, 1.0)).unwrap()["sections"].as_array().unwrap().len();
        let mut p = params(&path, 1.0);
        p["min_modulus"] = json!("20 GPa"); // Over every element's: one group.
        let r = s.execute(MATERIAL_SCAN.id, &p).unwrap();
        assert_eq!(r["replaced"].as_array().unwrap().len(), first);
        let sections = r["sections"].as_array().unwrap().len();
        assert!(sections < first, "{sections} against {first}");
        assert_eq!(s.model.sections().len(), sections);
        assert_eq!(s.model.materials().len(), sections + 1, "Steel stays");
        assert_eq!(stiffness(&s).len(), s.model.elements().len());
    }

    #[test]
    fn what_cannot_be_mapped_is_refused_and_changes_nothing() {
        let folder = Folder::new("refused");
        let mut s = bar();
        let path = folder.scan();
        let before = s.model.clone();
        let mut fails = |key: &str, value: Value| {
            let mut p = params(&path, 1.0);
            p[key] = value;
            let e = s.execute(MATERIAL_SCAN.id, &p).unwrap_err().to_string();
            assert_eq!(s.model, before, "{key}");
            e
        };
        // The scan lies on the other side of the origin in DICOM's axes.
        let e = fails("axes", json!("lps"));
        assert!(e.contains("outside the scan") && e.contains("x -4.25 mm to 0.25 mm"), "{e}");
        assert!(fails("density_per_unit", json!(0)).contains("min_modulus"));
        assert!(fails("modulus", json!("1e9 GPa")).contains("beyond any material"));
        assert!(fails("set", json!("nothing")).contains("nothing"));
        assert!(fails("path", json!(folder.0.join("none.nii").to_string_lossy())).contains("none.nii"));
        for (key, value) in [
            ("modulus", json!(-1)),
            ("exponent", json!(0)),
            ("poisson", json!(0.7)),
            ("tolerance", json!(0)),
            ("reference_density", json!(0)),
            ("axes", json!("xyz")),
            ("name", json!("a b*")),
        ] {
            fails(key, value);
        }
        // Part of a section's elements would leave the rest without one.
        let one = *s.model.elements().keys().next().unwrap();
        s.execute("model.set.create", &json!({"name": "one", "elements": [one]})).unwrap();
        let mut p = params(&path, 1.0);
        p["set"] = json!("one");
        assert!(s.execute(MATERIAL_SCAN.id, &p).unwrap_err().to_string().contains("section `bar`"));
    }

    #[test]
    fn elements_with_no_density_get_the_floor() {
        let folder = Folder::new("floor");
        let mut s = bar();
        let mut p = params(&folder.scan(), 1.0);
        p["density_at_zero"] = json!("-10 g/cm^3");
        p["min_modulus"] = json!("5 MPa");
        let r = s.execute(MATERIAL_SCAN.id, &p).unwrap();
        assert_eq!(r["at_min_modulus"], r["elements"]);
        assert_eq!(r["sections"].as_array().unwrap().len(), 1);
        assert!(stiffness(&s).values().all(|e| (e - 5e6).abs() < 1.0));
        assert_eq!(s.model.material("Bone-1").unwrap().density, None, "no density, not a zero one");
    }
}
