//! The common access protocol for published nodal quantities. A solver
//! describes a quantity once and provides its values in the result's node
//! order. Readers choose a representation without knowing the solver.

use std::borrow::Cow;

use fieldcraft_model::{Model, OutputOption, units::Quantity};

use crate::{Availability, Error, Result};

/// A physical quantity has one probe key and may have several contours.
#[derive(Debug, Clone, Copy)]
pub struct NodalField {
    pub id: &'static str,
    pub probe_key: &'static str,
    pub unit: Quantity,
    pub views: &'static [View],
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
}

/// Borrow stored data. Recovery can return its own vector without retaining
/// an extra history in the result.
pub enum Values<'a> {
    Scalar(&'a [f64]),
    Vector(Cow<'a, [[f64; 3]]>),
}

impl Values<'_> {
    pub fn project(&self, projection: Projection) -> Result<Vec<f64>> {
        match (self, projection) {
            (Self::Scalar(values), Projection::Scalar) => Ok(values.to_vec()),
            (Self::Vector(values), Projection::Magnitude) => Ok(values.iter().map(|v| v.iter().map(|x| x * x).sum::<f64>().sqrt()).collect()),
            (Self::Vector(values), Projection::Component(i)) if i < 3 => Ok(values.iter().filter_map(|v| v.get(i).copied()).collect()),
            _ => Err(Error::Invalid("the field does not support this representation".into())),
        }
    }
}

/// The field itself determines availability. Listing fields never executes
/// a recovery, and reading an absent quantity cannot recover it by accident.
pub enum Access<'a> {
    Stored(Values<'a>),
    Recoverable(Box<dyn FnOnce(&Model) -> Result<Values<'a>> + 'a>),
    Unavailable,
}

impl Access<'_> {
    pub fn availability(&self) -> Availability {
        match self {
            Self::Stored(_) => Availability::Stored,
            Self::Recoverable(_) => Availability::Recoverable,
            Self::Unavailable => Availability::Unavailable,
        }
    }
}

/// The interface between a solved step and its consumers. An omitted frame
/// means the latest state. A model is needed only for on-demand recovery.
pub trait PublishedResult {
    fn fields(&self) -> &'static [NodalField];
    fn access(&self, id: &str, frame: Option<usize>) -> Access<'_>;

    fn availability(&self, id: &str, frame: Option<usize>) -> Availability {
        self.access(id, frame).availability()
    }

    fn read(&self, id: &str, frame: Option<usize>, model: Option<&Model>) -> Result<Values<'_>> {
        match self.access(id, frame) {
            Access::Stored(values) => Ok(values),
            Access::Recoverable(recover) => {
                let model = model.ok_or_else(|| Error::Invalid(format!("recovering {id} requires the original model")))?;
                recover(model)
            }
            Access::Unavailable => Err(Error::Invalid(format!("{id} is unavailable at this state"))),
        }
    }
}

/// The views a consumer can offer at one state without reading their data.
pub fn available_views(source: &dyn PublishedResult, frame: Option<usize>) -> impl Iterator<Item = View> + '_ {
    source
        .fields()
        .iter()
        .filter(move |field| source.availability(field.id, frame) != Availability::Unavailable)
        .flat_map(|field| field.views.iter().copied())
}

/// The same declarations are available before any solve, for command schemas
/// and saved view IDs. This list registers providers, never individual fields.
pub fn views() -> impl Iterator<Item = View> {
    [crate::heat::FIELDS, crate::magnetostatic::FIELDS].into_iter().flatten().flat_map(|field| field.views.iter().copied())
}

impl View {
    pub const fn new(option: OutputOption, unit: Quantity, id: &'static str, label: &'static str, projection: Projection) -> Self {
        Self { id, label, source: option.id, unit, projection }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::OutputSpec;

    /// Exercise a third quantity unknown to the shared protocol. Its declaration
    /// and reader are the only parts specific to the experiment.
    #[test]
    fn a_new_quantity_uses_the_same_selection_and_result_protocol() {
        const ENERGY: OutputOption = OutputOption::new("test.energy", "Energy", true);
        const SPEC: OutputSpec = OutputSpec::new(&[ENERGY], None);
        const VIEW: View = View::new(ENERGY, Quantity::Energy, ENERGY.id, ENERGY.label, Projection::Scalar);
        const FIELDS: &[NodalField] = &[NodalField { id: ENERGY.id, probe_key: ENERGY.id, unit: VIEW.unit, views: &[VIEW] }];
        struct Example(Option<[f64; 2]>);
        impl PublishedResult for Example {
            fn fields(&self) -> &'static [NodalField] {
                FIELDS
            }

            fn access(&self, id: &str, frame: Option<usize>) -> Access<'_> {
                match &self.0 {
                    Some(values) if id == ENERGY.id && frame.is_none() => Access::Stored(Values::Scalar(values)),
                    _ => Access::Unavailable,
                }
            }
        }
        let request = SPEC.defaults();
        let result = Example(request.contains(&ENERGY.variable()).then_some([0.0, 2.0]));
        let source: &dyn PublishedResult = &result;
        let view = available_views(source, None).next().unwrap();
        assert_eq!(view.id, ENERGY.id);
        assert_eq!(source.read(view.source, None, None).unwrap().project(view.projection).unwrap(), [0.0, 2.0]);
        let empty = Example(None);
        assert_eq!(available_views(&empty, None).count(), 0);
        assert!(empty.read(view.source, None, None).is_err());
    }
}
