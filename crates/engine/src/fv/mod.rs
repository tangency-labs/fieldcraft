//! The finite-volume fluid analysis of a model: the case a solver runs, built from a fluid region and its
//! `FluidFv` step (`fieldcraft-fv` does the numerics).

pub mod case;
pub mod fields;
pub mod flow;
pub mod run;
pub mod walls;
