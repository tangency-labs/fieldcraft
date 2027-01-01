//! Published quantities are described by their provider. A read binds a physical
//! quantity to a state and a domain. A view projects the data for a particular reader.

use std::borrow::Cow;

use fieldcraft_model::{ElementKind, Model, OutputOption, OutputSpec, units::Quantity};

use crate::{Availability, Error, Result};

/// Select a state by index, keeping the physical coordinate in the result.
/// Modes start at one. Saved frames, increments, frequencies and history samples start at zero.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum State {
    Final,
    Frame(usize),
    Increment(usize),
    Mode(usize),
    Frequency(usize),
    History(usize),
}

impl From<Option<usize>> for State {
    fn from(frame: Option<usize>) -> Self {
        frame.map_or(Self::Final, Self::Frame)
    }
}

/// A location in the result's own domain. Point and section indices are local to an element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Location<'a> {
    Node(u32),
    ReferencePoint(u32),
    Element(u32),
    IntegrationPoint { element: u32, point: usize },
    Section { element: u32, section: usize },
    Cell(u32),
    Surface { body: usize, point: u32 },
    Body(&'a str),
    Load(&'a str),
    Port { input: usize, output: usize },
    Global,
    History(usize),
}

/// Sample order is part of the payload. Nodal labels and history times can be borrowed
/// directly. Indexed locations support sparse, mixed and ragged domains.
#[derive(Debug, Clone)]
pub enum Domain<'a> {
    Nodes(&'a [u32]),
    Indexed(Cow<'a, [Location<'a>]>),
    History(&'a [f64]),
    Global,
}

impl Domain<'_> {
    pub fn index(&self, location: Location<'_>) -> Option<usize> {
        match (self, location) {
            (Self::Nodes(labels), Location::Node(label)) => labels.binary_search(&label).ok(),
            (Self::Indexed(locations), key) => locations.iter().position(|l| *l == key),
            (Self::History(times), Location::History(index)) if index < times.len() => Some(index),
            (Self::Global, Location::Global) => Some(0),
            _ => None,
        }
    }
}

/// A physical quantity has one probe key and may have several scalar views.
#[derive(Debug, Clone, Copy)]
pub struct Field {
    pub id: &'static str,
    pub label: &'static str,
    pub probe_key: &'static str,
    pub nodal: bool,
    pub unit: Quantity,
    pub views: &'static [View],
}

impl Field {
    pub const fn fixed(output: fieldcraft_model::output::FixedOutput, probe_key: &'static str, unit: Quantity) -> Self {
        Self { id: output.id, label: output.label, probe_key, nodal: false, unit, views: &[] }
    }
}

/// All descriptors for a procedure, available before a solve and from the result.
#[derive(Debug, Clone, Copy)]
pub struct Provider {
    pub spec: OutputSpec,
    pub fields: &'static [Field],
}

/// A scalar representation of the physical quantity, in preference order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct View {
    pub id: &'static str,
    pub label: &'static str,
    pub source: &'static str,
    pub unit: Quantity,
    pub projection: Projection,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Projection {
    Scalar,
    Magnitude,
    Component(usize),
    VonMises,
    Phase,
    AmplitudeComponent(usize),
    PhaseComponent(usize),
    ImaginaryComponent(usize),
}

/// Borrow stored data. Recovery can return its own vector without retaining
/// an extra history in the result.
#[derive(Debug)]
pub enum Values<'a> {
    Scalar(Cow<'a, [f64]>),
    Vector(Cow<'a, [[f64; 3]]>),
    /// Symmetric tensor in xx, yy, zz, xy, xz, yz order.
    Tensor(&'a [[f64; 6]]),
    /// Real and imaginary parts in the same domain order.
    Complex(&'a [[f64; 2]]),
    ComplexVector {
        real: &'a [[f64; 3]],
        imaginary: &'a [[f64; 3]],
    },
}

/// A field at one state. An absent sample is independent of the field's availability.
#[derive(Debug)]
pub struct Samples<'a> {
    pub domain: Domain<'a>,
    pub values: Values<'a>,
    pub valid: Option<&'a [bool]>,
}

impl<'a> Samples<'a> {
    pub fn new(domain: Domain<'a>, values: Values<'a>) -> Self {
        Self { domain, values, valid: None }
    }

    /// A missing sample has no scalar value. Keep its position in projections.
    pub fn project(&self, projection: Projection) -> Result<Vec<f64>> {
        let mut data = self.values.project(projection)?;
        let count = match &self.domain {
            Domain::Nodes(labels) => labels.len(),
            Domain::Indexed(locations) => locations.len(),
            Domain::History(times) => times.len(),
            Domain::Global => 1,
        };
        if data.len() != count || self.valid.is_some_and(|mask| mask.len() != count) {
            return Err(Error::Invalid("field samples do not match their domain".into()));
        }
        if let Some(mask) = self.valid {
            for (value, valid) in data.iter_mut().zip(mask) {
                if !valid {
                    *value = f64::NAN;
                }
            }
        }
        Ok(data)
    }

    pub fn index(&self, location: Location<'_>) -> Result<usize> {
        let index = self.domain.index(location).ok_or_else(|| Error::Invalid(format!("{location:?} is outside the field domain")))?;
        if self.valid.is_some_and(|mask| mask.get(index) != Some(&true)) {
            return Err(Error::Invalid(format!("no sample at {location:?}")));
        }
        Ok(index)
    }
}

impl Values<'_> {
    pub fn project(&self, projection: Projection) -> Result<Vec<f64>> {
        match (self, projection) {
            (Self::Scalar(values), Projection::Scalar) => Ok(values.to_vec()),
            (Self::Vector(values), Projection::Magnitude) => Ok(values.iter().map(|v| v.iter().map(|x| x * x).sum::<f64>().sqrt()).collect()),
            (Self::Vector(values), Projection::Component(i)) if i < 3 => Ok(values.iter().filter_map(|v| v.get(i).copied()).collect()),
            (Self::Tensor(values), Projection::Component(i)) if i < 6 => Ok(values.iter().filter_map(|v| v.get(i).copied()).collect()),
            (Self::Tensor(values), Projection::VonMises) => Ok(values.iter().map(fieldcraft_fem::von_mises).collect()),
            (Self::Complex(values), Projection::Magnitude) => {
                Ok(values.iter().map(|[re, im]| crate::harmonic::amplitude_and_phase(*re, *im).0).collect())
            }
            (Self::Complex(values), Projection::Phase) => {
                Ok(values.iter().map(|[re, im]| crate::harmonic::amplitude_and_phase(*re, *im).1).collect())
            }
            (Self::ComplexVector { real, imaginary }, projection) if real.len() == imaginary.len() => {
                if projection == Projection::Magnitude {
                    return Ok(real
                        .iter()
                        .zip(*imaginary)
                        .map(|(re, im)| re.iter().zip(im).map(|(x, y)| x * x + y * y).sum::<f64>().sqrt())
                        .collect());
                }
                let component = match projection {
                    Projection::Component(i)
                    | Projection::AmplitudeComponent(i)
                    | Projection::PhaseComponent(i)
                    | Projection::ImaginaryComponent(i)
                        if i < 3 =>
                    {
                        i
                    }
                    _ => return Err(Error::Invalid("the complex vector does not support this representation".into())),
                };
                let pairs = real.iter().zip(*imaginary).filter_map(|(re, im)| Some((*re.get(component)?, *im.get(component)?)));
                Ok(pairs
                    .map(|(re, im)| match projection {
                        Projection::AmplitudeComponent(_) => crate::harmonic::amplitude_and_phase(re, im).0,
                        Projection::PhaseComponent(_) => crate::harmonic::amplitude_and_phase(re, im).1,
                        Projection::ImaginaryComponent(_) => im,
                        _ => re,
                    })
                    .collect())
            }
            _ => Err(Error::Invalid("the field does not support this representation".into())),
        }
    }
}

/// Listing fields never executes a recovery. The same decision and explanation
/// apply to discovery and reading.
pub enum Access<'a> {
    Stored(Samples<'a>),
    /// Stored quadrature rows in element order, streamed for sparse probes.
    StoredPoints(Box<dyn Iterator<Item = (u32, ElementKind, usize, [f64; 3])> + 'a>),
    Recoverable(Box<dyn FnOnce(&Model) -> Result<Samples<'a>> + 'a>),
    Unavailable(&'static str),
}

impl Access<'_> {
    pub fn availability(&self) -> Availability {
        match self {
            Self::Stored(_) | Self::StoredPoints(_) => Availability::Stored,
            Self::Recoverable(_) => Availability::Recoverable,
            Self::Unavailable(_) => Availability::Unavailable,
        }
    }
}

/// Preserve element order and the local quadrature order of each ragged row.
pub(crate) fn integration_points<'a, P: 'a>(
    elements: impl Iterator<Item = (u32, ElementKind, &'a [P])> + 'a,
    vector: impl Fn(&P) -> [f64; 3] + Copy + 'a,
) -> Access<'a> {
    Access::StoredPoints(Box::new(
        elements.flat_map(move |(label, kind, points)| points.iter().enumerate().map(move |(point, p)| (label, kind, point, vector(p)))),
    ))
}

/// The interface between a solved step and its consumers.
pub trait PublishedResult {
    fn provider(&self) -> Provider;
    fn access(&self, id: &str, state: State) -> Access<'_>;

    fn fields(&self) -> &'static [Field] {
        self.provider().fields
    }

    fn availability_at(&self, id: &str, state: State) -> Availability {
        self.access(id, state).availability()
    }

    fn read_at(&self, id: &str, state: State, model: Option<&Model>) -> Result<Samples<'_>> {
        match self.access(id, state) {
            Access::Stored(samples) => Ok(samples),
            Access::StoredPoints(points) => {
                let (locations, vectors) = points.map(|(element, _, point, value)| (Location::IntegrationPoint { element, point }, value)).unzip();
                Ok(Samples::new(Domain::Indexed(Cow::Owned(locations)), Values::Vector(Cow::Owned(vectors))))
            }
            Access::Recoverable(recover) => {
                let model = model.ok_or_else(|| Error::Invalid(format!("recovering {id} requires the original model")))?;
                recover(model)
            }
            Access::Unavailable(reason) => Err(Error::Invalid(format!("{id} is unavailable at {state:?}: {reason}"))),
        }
    }

    /// Frame-based nodal readers select the latest state when the frame is omitted.
    fn availability(&self, id: &str, frame: Option<usize>) -> Availability {
        self.availability_at(id, frame.into())
    }

    fn read(&self, id: &str, frame: Option<usize>, model: Option<&Model>) -> Result<Values<'_>> {
        Ok(self.read_at(id, frame.into(), model)?.values)
    }
}

/// The views a consumer can offer at one state without reading their data.
pub fn available_views(source: &dyn PublishedResult, state: impl Into<State>) -> impl Iterator<Item = View> + '_ {
    let state = state.into();
    source
        .fields()
        .iter()
        .filter(move |field| source.availability_at(field.id, state) != Availability::Unavailable)
        .flat_map(|field| field.views.iter().copied())
}

/// Register providers once for command schemas and saved view IDs.
pub const PROVIDERS: &[Provider] = &[crate::heat::PROVIDER, crate::magnetostatic::PROVIDER];

pub fn views() -> impl Iterator<Item = View> {
    PROVIDERS.iter().flat_map(|provider| provider.fields).flat_map(|field| field.views.iter().copied())
}

impl View {
    pub const fn new(option: OutputOption, unit: Quantity, id: &'static str, label: &'static str, projection: Projection) -> Self {
        Self { id, label, source: option.id, unit, projection }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn registered_providers_have_unique_keys_and_consistent_views() {
        let mut view_ids = std::collections::BTreeSet::new();
        for provider in PROVIDERS {
            let mut ids = std::collections::BTreeSet::new();
            let mut keys = std::collections::BTreeSet::new();
            for field in provider.fields {
                assert!(ids.insert(field.id), "duplicate field {}", field.id);
                assert!(keys.insert(field.probe_key), "duplicate probe key {}", field.probe_key);
                assert!(provider.spec.option(field.id).is_some() || provider.spec.fixed.iter().any(|f| f.id == field.id));
                for view in field.views {
                    assert_eq!(view.source, field.id);
                    assert!(view_ids.insert(view.id), "duplicate view {}", view.id);
                }
            }
            for fixed in provider.spec.fixed {
                assert!(ids.contains(fixed.id), "missing reader for {}", fixed.id);
            }
            for option in provider.spec.options {
                assert!(ids.contains(option.id), "missing reader for {}", option.id);
                for member in option.includes {
                    assert!(ids.contains(member), "missing reader for {member}");
                }
            }
        }
    }

    #[test]
    fn locations_and_views_preserve_missing_samples_and_zero_values() {
        let locations = [Location::IntegrationPoint { element: 7, point: 0 }, Location::IntegrationPoint { element: 7, point: 1 }];
        let stress = [[0.0; 6], [1.0; 6]];
        let samples = Samples { domain: Domain::Indexed(Cow::Borrowed(&locations)), values: Values::Tensor(&stress), valid: Some(&[true, false]) };
        assert_eq!(samples.index(locations[0]).unwrap(), 0);
        assert!(samples.index(locations[1]).is_err());
        assert!(samples.index(Location::Node(7)).is_err());
        let mises = samples.project(Projection::VonMises).unwrap();
        assert_eq!(mises[0], 0.0);
        assert!(mises[1].is_nan());
        let history = Samples::new(Domain::History(&[0.0, 0.1]), Values::Scalar(Cow::Borrowed(&[1.0, 2.0])));
        assert_eq!(history.index(Location::History(1)).unwrap(), 1);
        assert!(history.index(Location::History(2)).is_err());
        let force = Samples::new(Domain::Global, Values::Vector(Cow::Borrowed(&[[3.0, 4.0, 0.0]])));
        assert_eq!(force.project(Projection::Magnitude).unwrap(), [5.0]);
        let response = Values::ComplexVector { real: &[[3.0, 0.0, 0.0]], imaginary: &[[4.0, 0.0, 0.0]] };
        assert_eq!(response.project(Projection::AmplitudeComponent(0)).unwrap(), [5.0]);
        assert_eq!(response.project(Projection::PhaseComponent(0)).unwrap(), [crate::harmonic::amplitude_and_phase(3.0, 4.0).1]);
        assert!(response.project(Projection::PhaseComponent(3)).is_err());
    }

    /// Exercise a third quantity unknown to the shared protocol. Its declaration
    /// and reader are the only parts specific to the experiment.
    #[test]
    fn a_new_quantity_uses_the_same_selection_and_result_protocol() {
        const ENERGY: OutputOption = OutputOption::new("test.energy", "Energy", true);
        const SPEC: OutputSpec = OutputSpec::new(&[ENERGY], &[]);
        const VIEW: View = View::new(ENERGY, Quantity::Energy, ENERGY.id, ENERGY.label, Projection::Scalar);
        const FIELDS: &[Field] = &[Field { id: ENERGY.id, label: ENERGY.label, probe_key: ENERGY.id, nodal: true, unit: VIEW.unit, views: &[VIEW] }];
        struct Example(Option<[f64; 2]>);
        impl PublishedResult for Example {
            fn provider(&self) -> Provider {
                Provider { spec: SPEC, fields: FIELDS }
            }

            fn access(&self, id: &str, state: State) -> Access<'_> {
                match &self.0 {
                    Some(values) if id == ENERGY.id && state == State::Final => {
                        Access::Stored(Samples::new(Domain::Nodes(&[1, 2]), Values::Scalar(Cow::Borrowed(values))))
                    }
                    _ => Access::Unavailable("no energy at this state"),
                }
            }
        }
        let request = SPEC.defaults();
        let result = Example(request.contains(&ENERGY.variable()).then_some([0.0, 2.0]));
        let source: &dyn PublishedResult = &result;
        let view = available_views(source, State::Final).next().unwrap();
        assert_eq!(view.id, ENERGY.id);
        assert_eq!(source.read(view.source, None, None).unwrap().project(view.projection).unwrap(), [0.0, 2.0]);
        let empty = Example(None);
        assert_eq!(available_views(&empty, State::Final).count(), 0);
        assert!(empty.read(view.source, None, None).is_err());
    }
}
