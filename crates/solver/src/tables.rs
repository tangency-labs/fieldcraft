//! Elastic constants and expansion that follow the temperature, in linear static steps.
//!
//! A linear step's temperatures are known before its displacements, so E(T), ν(T) and α(T) are
//! plain functions of position: each stiffness integration point takes them at its own
//! temperature, interpolated from the nodes, and the system stays linear (B. A. Boley and
//! J. H. Weiner, *Theory of Thermal Stresses*, Wiley 1960, ch. 1; S. P. Timoshenko and
//! J. N. Goodier, *Theory of Elasticity*, 3rd ed., 1970, ch. 13). The expansion is a mean
//! coefficient with its own reference temperature ([`fieldcraft_model::MeanExpansion`]).

use std::collections::BTreeMap;
use std::sync::Arc;

use fieldcraft_fem::{AtPoints, MeanStrain};
use fieldcraft_model::{Elastic, Material, MeanExpansion, TableRange, TemperatureDependent};

use crate::system::{Bar, Elem, Mesh};
use crate::{Error, Result};

/// The temperatures of a static step per mesh node: its field, and the initial temperatures it
/// starts from (each empty when there is none).
#[derive(Debug, Clone, Copy)]
pub struct Temperatures<'a> {
    pub field: &'a [Option<f64>],
    pub initial: &'a [Option<f64>],
}

impl<'a> Temperatures<'a> {
    /// `None` when the step has neither a field nor initial temperatures.
    pub fn new(field: Option<&'a [Option<f64>]>, initial: &'a [Option<f64>]) -> Option<Temperatures<'a>> {
        (field.is_some() || !initial.is_empty()).then(|| Temperatures { field: field.unwrap_or_default(), initial })
    }
}

/// The elastic and expansion tables of a material, shared by the elements of a section.
#[derive(Debug)]
pub struct Tables {
    material: String,
    /// The elastic tables alone.
    elastic: TemperatureDependent,
    /// The constants, for the one of the two without a table.
    young: f64,
    poisson: f64,
    expansion: Option<Arc<MeanExpansion>>,
    /// The stress-free temperature, where a node has no initial one.
    reference: Option<f64>,
}

impl Tables {
    /// The tables of `material`, named `name`; `None` when it has none of the kind.
    pub fn of(name: &str, material: &Material) -> Option<Arc<Tables>> {
        let d = material.structural_tables()?;
        // The model keeps the elastic tables to isotropic materials.
        let (young, poisson) = match material.elastic {
            Some(Elastic::Isotropic { young, poisson }) => (young, poisson),
            _ => (f64::NAN, f64::NAN),
        };
        Some(Arc::new(Tables {
            material: name.to_string(),
            elastic: d.elastic(),
            young,
            poisson,
            expansion: d.expansion.clone().map(Arc::new),
            reference: material.thermal.map(|t| t.reference_temperature),
        }))
    }

    /// The temperature at each of an element's nodes: the field's, or where it has none the
    /// initial one, or the material's stress-free temperature.
    fn nodal(&self, label: u32, nodes: &[usize], t: Temperatures) -> Result<Vec<f64>> {
        let at = |values: &[Option<f64>], n: usize| values.get(n).copied().flatten();
        nodes
            .iter()
            .map(|n| {
                at(t.field, *n).or_else(|| at(t.initial, *n)).or(self.reference).ok_or_else(|| {
                    Error::Invalid(format!(
                        "element {label}: material `{}` follows the temperature, but the step gives some of the element's nodes none; extend the temperature load, or give the material a stress-free temperature (`thermal`)",
                        self.material
                    ))
                })
            })
            .collect()
    }

    /// (E, ν) at `kelvin`.
    fn constants(&self, kelvin: f64) -> (f64, f64) {
        let read = |table: &Option<fieldcraft_model::TemperatureTable>, constant| table.as_ref().map_or(constant, |t| t.value(kelvin));
        (read(&self.elastic.young, self.young), read(&self.elastic.poisson, self.poisson))
    }

    /// The expansion table of an element's thermal strain, from the nodal temperatures `start`.
    pub fn mean_strain(&self, start: impl FnOnce() -> Vec<f64>) -> Option<MeanStrain> {
        self.expansion.clone().map(|expansion| MeanStrain { expansion, start: start() })
    }
}

/// The material values of an element at its integration points, or `constant` without elastic
/// tables or temperatures: `value` of each point's (E, ν), at the temperatures `at_points`
/// interpolates from the nodes.
pub fn at_points<T: Clone>(
    tables: Option<&Arc<Tables>>,
    label: u32,
    nodes: &[usize],
    temperatures: Option<Temperatures>,
    constant: T,
    at_points: impl FnOnce(&[f64]) -> Result<Vec<f64>>,
    value: impl Fn(f64, f64) -> fieldcraft_fem::Result<T>,
) -> Result<AtPoints<'static, T>> {
    let (Some(tables), Some(t)) = (tables.filter(|t| !t.elastic.is_empty()), temperatures) else { return Ok(AtPoints::Uniform(constant)) };
    let points = at_points(&tables.nodal(label, nodes, t)?)?;
    let values = points
        .into_iter()
        .map(|kelvin| {
            let (young, poisson) = tables.constants(kelvin);
            value(young, poisson).map_err(|e| Error::element(label, e))
        })
        .collect::<Result<Vec<T>>>()?;
    Ok(values.into())
}

/// Closeness, relative to the absolute temperature, within which an interpolated temperature is at
/// a table's end: a part at exactly that temperature interpolates to it only to rounding.
const AT_END: f64 = 1e-12; // unit-factors: relative rounding of an interpolated temperature

/// `kelvin`, or the table end it equals to rounding.
fn at_end(tables: &TemperatureDependent, kelvin: f64) -> f64 {
    tables.tables().flat_map(|(_, table)| table.range()).find(|end| (kelvin - end).abs() <= AT_END * end.abs()).unwrap_or(kelvin)
}

/// The temperatures a material's integration points were read at.
#[derive(Default)]
struct Span {
    low: Option<f64>,
    high: Option<f64>,
    outside: usize,
    points: usize,
}

impl Span {
    fn add(&mut self, tables: &TemperatureDependent, read: &[f64]) {
        self.points += 1;
        let read = read.iter().map(|t| at_end(tables, *t));
        self.outside += usize::from(read.clone().any(|t| tables.tables().any(|(_, table)| !table.covers(t))));
        for t in read {
            self.low = Some(self.low.map_or(t, |l| l.min(t)));
            self.high = Some(self.high.map_or(t, |h| h.max(t)));
        }
    }

    fn range(&self, material: &str, tables: &TemperatureDependent) -> Option<TableRange> {
        let range = tables.range(material, self.low?, self.high?)?;
        Some(TableRange { points: Some([self.outside, self.points]), ..range })
    }
}

/// The materials whose integration points left the range of an elastic or expansion table the
/// step read, and a warning for each whose tables it could not read, having no temperatures.
pub fn ranges(mesh: &Mesh, temperatures: Option<Temperatures>, warnings: &mut Vec<String>) -> Result<Vec<TableRange>> {
    /// A material's elastic tables with their span, and its expansion table with its own.
    type Read = [(TemperatureDependent, Span); 2];
    let mut read: BTreeMap<&str, Read> = BTreeMap::new();
    let solids = mesh.elements.iter().filter_map(|e| Some((e.tables.as_ref()?, Member::Solid(e))));
    let trusses = mesh.trusses.iter().filter_map(|t| Some((t.tables.as_ref()?, Member::Truss(t))));
    for (tables, member) in solids.chain(trusses) {
        let [elastic, expansion] = read.entry(tables.material.as_str()).or_insert_with(|| {
            let expansion = TemperatureDependent { expansion: tables.expansion.as_deref().cloned(), ..TemperatureDependent::default() };
            [(tables.elastic.clone(), Span::default()), (expansion, Span::default())]
        });
        let Some(t) = temperatures else { continue };
        let now = member.temperatures(tables, t)?;
        if !elastic.0.is_empty() {
            now.iter().for_each(|now| elastic.1.add(&elastic.0, &[*now]));
        }
        // The expansion acts through the change of temperature: none without a field.
        if !expansion.0.is_empty() && !t.field.is_empty() {
            let start = member.temperatures(tables, Temperatures { field: &[], ..t })?;
            now.iter().zip(start).for_each(|(now, start)| expansion.1.add(&expansion.0, &[*now, start]));
        }
    }
    if temperatures.is_none() {
        warnings.extend(read.iter().filter(|(_, [(elastic, _), _])| !elastic.is_empty()).map(|(name, _)| {
            format!("the step has no temperatures, so material `{name}` keeps the elastic constants given beside its temperature tables")
        }));
    }
    Ok(read.iter().flat_map(|(name, spans)| spans.iter().filter_map(|(tables, span)| span.range(name, tables))).collect())
}

/// An element that follows tables.
enum Member<'a> {
    Solid(&'a Elem),
    Truss(&'a Bar),
}

impl Member<'_> {
    /// The temperatures at its integration points.
    fn temperatures(&self, tables: &Tables, t: Temperatures) -> Result<Vec<f64>> {
        Ok(match self {
            Member::Solid(e) => e.kernel()?.at_points(&tables.nodal(e.label, &e.nodes, t)?),
            Member::Truss(b) => b.truss()?.at_points(&tables.nodal(b.label, &b.nodes, t)?),
        })
    }
}
