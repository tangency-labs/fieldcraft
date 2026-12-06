//! The results store's arrays: Zarr v3 (https://zarr-specs.readthedocs.io/en/latest/v3/core/v3.0.html)
//! as FieldCraft reads and writes it. The codecs of a chunk live in [`codec`].

pub mod append;
pub mod array;
pub mod codec;
pub mod meta;

use crate::Error;

/// An `Error::Invalid` with `message`.
pub(crate) fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

/// An `Error::Limit` with `message`.
pub(crate) fn limit(message: impl Into<String>) -> Error {
    Error::Limit(message.into())
}

/// The product of `factors` times `start`, `None` when it overflows `u64`.
pub(crate) fn checked_product<'a>(start: u64, factors: impl IntoIterator<Item = &'a u64>) -> Option<u64> {
    factors.into_iter().try_fold(start, |acc, &n| acc.checked_mul(n))
}
