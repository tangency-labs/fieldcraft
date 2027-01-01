//! The schema of each analysis kind: how its result maps onto a step group, and back. [`write_solved`] and
//! [`read_solved`] are the one place that picks a kind's mapping by its name.

pub mod cavity;
mod common;
pub mod contacts;
pub mod driven;
pub mod explicit;
pub mod fv;
pub mod harmonic;
pub mod heat;
pub mod lattice;
pub mod magnetostatic;
pub mod modal;
pub mod static_;

use fieldcraft_solver::StepResult;
use serde_json::Value;

use crate::results::{Solved, SolvedRef};
use crate::rstore::{Encoding, ReadBudget, StepReader, StepWriter};
use crate::store::{Key, ReadStore, WriteStore};
use crate::{Error, Result};

/// The kind name and schema a step was written with, for its root index entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Written {
    pub kind: &'static str,
    pub schema: u32,
}

/// The kind name a result is written as by default. An explicit-dynamics result solved by the implicit dynamic
/// procedure is the same type: its caller names it [`explicit::IMPLICIT_DYNAMIC`].
pub fn kind_of(solved: SolvedRef<'_>) -> &'static str {
    match solved {
        SolvedRef::Implicit(StepResult::Static(_)) => static_::KIND,
        SolvedRef::Implicit(StepResult::Frequency(_)) => modal::FREQUENCY,
        SolvedRef::Implicit(StepResult::Buckling(_)) => modal::BUCKLING,
        SolvedRef::Implicit(StepResult::Heat(_)) => heat::KIND,
        SolvedRef::Implicit(StepResult::Cavity(_)) => cavity::KIND,
        SolvedRef::Implicit(StepResult::Harmonic(_)) => harmonic::KIND,
        SolvedRef::Implicit(StepResult::Magnetostatic(_)) => magnetostatic::KIND,
        SolvedRef::Implicit(StepResult::Driven(_)) => driven::KIND,
        SolvedRef::Explicit(_) => explicit::EXPLICIT,
        SolvedRef::Fluid(_) => lattice::KIND,
        SolvedRef::FluidFv(_) => fv::KIND,
    }
}

/// The check of a result that reading it relies on, by its kind: what the kind's mapping writes and reads back
/// must have the shape its arrays follow. `write_solved` runs it before it writes anything, and `read_solved` on
/// every result it reads back.
pub fn check_solved(solved: SolvedRef<'_>) -> Result<()> {
    match solved {
        SolvedRef::Implicit(StepResult::Static(r)) => static_::check(r),
        SolvedRef::Implicit(StepResult::Frequency(r)) => modal::check_frequency(r),
        SolvedRef::Implicit(StepResult::Buckling(r)) => modal::check_buckling(r),
        SolvedRef::Implicit(StepResult::Heat(r)) => heat::check(r),
        SolvedRef::Implicit(StepResult::Cavity(r)) => cavity::check(r),
        SolvedRef::Implicit(StepResult::Harmonic(r)) => harmonic::check(r),
        SolvedRef::Implicit(StepResult::Magnetostatic(r)) => magnetostatic::check(r),
        SolvedRef::Implicit(StepResult::Driven(r)) => driven::check(r),
        SolvedRef::Explicit(r) => explicit::check(r),
        SolvedRef::Fluid(r) => lattice::check(r),
        SolvedRef::FluidFv(r) => fv::check(r),
    }
}

/// Writes `solved` as the step group at `prefix` (erased first) through the mapping of `kind`, and commits it with
/// its frame counts. `kind` must name the result's type (`Invalid` otherwise); that and [`check_solved`] are checked
/// before anything is written.
pub fn write_solved<S: WriteStore + ?Sized>(store: &mut S, prefix: Key, solved: SolvedRef<'_>, kind: &str, enc: Encoding) -> Result<Written> {
    let written = written_as(solved, kind)?;
    check_solved(solved)?;
    let mut w = StepWriter::create(store, prefix)?;
    let w = &mut w;
    let (head, frames) = match solved {
        SolvedRef::Implicit(StepResult::Static(r)) => static_::write_unchecked(store, w, r, enc)?,
        SolvedRef::Implicit(StepResult::Frequency(r)) => modal::write_frequency_unchecked(store, w, r, enc)?,
        SolvedRef::Implicit(StepResult::Buckling(r)) => modal::write_buckling_unchecked(store, w, r, enc)?,
        SolvedRef::Implicit(StepResult::Heat(r)) => heat::write_unchecked(store, w, r, enc)?,
        SolvedRef::Implicit(StepResult::Cavity(r)) => cavity::write_unchecked(store, w, r, enc)?,
        SolvedRef::Implicit(StepResult::Harmonic(r)) => harmonic::write_unchecked(store, w, r, enc)?,
        SolvedRef::Implicit(StepResult::Magnetostatic(r)) => magnetostatic::write_unchecked(store, w, r, enc)?,
        SolvedRef::Implicit(StepResult::Driven(r)) => driven::write_unchecked(store, w, r, enc)?,
        SolvedRef::Explicit(r) => explicit::write_unchecked(store, w, r, enc)?,
        SolvedRef::Fluid(r) => lattice::write_unchecked(store, w, r, enc)?,
        SolvedRef::FluidFv(r) => fv::write_unchecked(store, w, r, enc)?,
    };
    commit(store, w, &head, &frames)?;
    Ok(written)
}

/// The kind and schema `solved` is written as under `kind`; `Invalid` when `kind` does not name its type.
fn written_as(solved: SolvedRef<'_>, kind: &str) -> Result<Written> {
    let (kind, schema) = match (solved, kind) {
        (SolvedRef::Implicit(StepResult::Static(_)), static_::KIND) => (static_::KIND, static_::SCHEMA),
        (SolvedRef::Implicit(StepResult::Frequency(_)), modal::FREQUENCY) => (modal::FREQUENCY, modal::SCHEMA),
        (SolvedRef::Implicit(StepResult::Buckling(_)), modal::BUCKLING) => (modal::BUCKLING, modal::SCHEMA),
        (SolvedRef::Implicit(StepResult::Heat(r)), heat::KIND) => (heat::KIND, heat::schema(r)),
        (SolvedRef::Implicit(StepResult::Cavity(_)), cavity::KIND) => (cavity::KIND, cavity::SCHEMA),
        (SolvedRef::Implicit(StepResult::Harmonic(_)), harmonic::KIND) => (harmonic::KIND, harmonic::SCHEMA),
        (SolvedRef::Implicit(StepResult::Magnetostatic(r)), magnetostatic::KIND) => (magnetostatic::KIND, magnetostatic::schema(r)),
        (SolvedRef::Implicit(StepResult::Driven(r)), driven::KIND) => (driven::KIND, driven::schema(r)),
        (SolvedRef::Explicit(_), explicit::EXPLICIT) => (explicit::EXPLICIT, explicit::SCHEMA),
        (SolvedRef::Explicit(_), explicit::IMPLICIT_DYNAMIC) => (explicit::IMPLICIT_DYNAMIC, explicit::SCHEMA),
        (SolvedRef::Fluid(_), lattice::KIND) => (lattice::KIND, lattice::SCHEMA),
        (SolvedRef::FluidFv(_), fv::KIND) => (fv::KIND, fv::SCHEMA),
        (solved, kind) => return Err(Error::Invalid(format!("a `{}` result cannot be written as `{kind}`", kind_of(solved)))),
    };
    Ok(Written { kind, schema })
}

fn commit<S: WriteStore + ?Sized>(store: &mut S, w: &mut StepWriter, head: &Value, frames: &[(String, u64)]) -> Result<()> {
    let counts: Vec<(&str, u64)> = frames.iter().map(|(set, n)| (set.as_str(), *n)).collect();
    w.commit(store, head, &counts)
}

/// Reads the step group at `prefix` as a result of `kind` written with `schema`. A kind this FieldCraft does not
/// know, or a schema newer than the one it writes, is `Error::Version`; the caller opens the model without that
/// step. Every array read is paid for from `budget`, and the result is checked by its kind's check.
pub fn read_solved<S: ReadStore + ?Sized>(store: &S, prefix: Key, kind: &str, schema: u32, budget: &ReadBudget) -> Result<Solved> {
    read_solved_noting(store, prefix, kind, schema, budget).map(|(solved, _)| solved)
}

/// [`read_solved`], also returning the arrays of the step that no reader of its kind asked for, by path.
pub fn read_solved_noting<S: ReadStore + ?Sized>(
    store: &S,
    prefix: Key,
    kind: &str,
    schema: u32,
    budget: &ReadBudget,
) -> Result<(Solved, Vec<String>)> {
    let supported = match kind {
        static_::KIND => static_::SCHEMA,
        modal::FREQUENCY | modal::BUCKLING => modal::SCHEMA,
        heat::KIND => heat::SCHEMA,
        cavity::KIND => cavity::SCHEMA,
        harmonic::KIND => harmonic::SCHEMA,
        magnetostatic::KIND => magnetostatic::SCHEMA,
        driven::KIND => driven::SCHEMA,
        explicit::EXPLICIT | explicit::IMPLICIT_DYNAMIC => explicit::SCHEMA,
        lattice::KIND => lattice::SCHEMA,
        fv::KIND => fv::SCHEMA,
        other => return Err(Error::Version(format!("results of kind `{other}` are not read by this FieldCraft"))),
    };
    if schema > supported {
        return Err(Error::Version(format!("`{kind}` results of schema {schema} are newer than this FieldCraft reads ({supported})")));
    }
    let r = StepReader::open(store, prefix, budget)?;
    let solved = match kind {
        static_::KIND => Solved::Implicit(StepResult::Static(static_::read(&r)?)),
        modal::FREQUENCY => Solved::Implicit(StepResult::Frequency(modal::read_frequency(&r)?)),
        modal::BUCKLING => Solved::Implicit(StepResult::Buckling(modal::read_buckling(&r)?)),
        heat::KIND => Solved::Implicit(StepResult::Heat(heat::read_schema(&r, schema)?)),
        cavity::KIND => Solved::Implicit(StepResult::Cavity(cavity::read(&r)?)),
        harmonic::KIND => Solved::Implicit(StepResult::Harmonic(harmonic::read(&r)?)),
        magnetostatic::KIND => Solved::Implicit(StepResult::Magnetostatic(magnetostatic::read_schema(&r, schema)?)),
        driven::KIND => Solved::Implicit(StepResult::Driven(driven::read(&r)?)),
        explicit::EXPLICIT | explicit::IMPLICIT_DYNAMIC => Solved::Explicit(explicit::read(&r)?),
        lattice::KIND => Solved::Fluid(Box::new(lattice::read(&r)?)),
        fv::KIND => Solved::FluidFv(Box::new(fv::read(&r)?)),
        other => return Err(Error::Version(format!("results of kind `{other}` are not read by this FieldCraft"))),
    };
    check_solved(solved.as_ref())?;
    Ok((solved, r.unread()?))
}
