//! Bitround (Klöwer, Hatfield, Croci, Peter, Thiemann, Stevens, Palmer 2021, "Compression of
//! atmospheric data", Nature Computational Science 1, 713–724): mantissa bits beyond `keepbits`
//! are rounded to nearest, ties to even. The relative error is at most 2^-(keepbits+1).

use crate::Result;
use crate::zarr::codec::DataType;
use crate::zarr::invalid;

const F32_MANTISSA: u32 = 23;
const F64_MANTISSA: u32 = 52;
const F32_EXPONENT: u32 = 8;
const F64_EXPONENT: u32 = 11;

/// The largest `keepbits` of a type (one below its mantissa width); `None` for a type bitround does
/// not apply to.
pub fn max_keepbits(data_type: DataType) -> Option<u8> {
    match data_type {
        DataType::F32 => Some((F32_MANTISSA - 1) as u8),
        DataType::F64 | DataType::C128 => Some((F64_MANTISSA - 1) as u8),
        _ => None,
    }
}

/// Rounds the mantissa of every value in `bytes` (little-endian elements of `data_type`) to
/// `keepbits` bits. NaN and infinities are unchanged.
pub fn bitround(bytes: &mut [u8], data_type: DataType, keepbits: u8) -> Result<()> {
    let max = max_keepbits(data_type).ok_or_else(|| invalid(format!("bitround applies to float data, not {}", data_type.name())))?;
    if !(1..=max).contains(&keepbits) {
        return Err(invalid(format!("bitround keepbits {keepbits} is outside 1..={max}")));
    }
    let keep = u32::from(keepbits);
    if data_type == DataType::F32 {
        for w in bytes.as_chunks_mut::<4>().0 {
            let bits = u64::from(u32::from_le_bytes(*w));
            // The rounded value of a finite f32 stays below 2^32: an all-ones exponent is left alone.
            *w = (round_bits(bits, F32_MANTISSA, F32_EXPONENT, keep) as u32).to_le_bytes();
        }
    } else {
        // A complex value is two f64 parts.
        for w in bytes.as_chunks_mut::<8>().0 {
            *w = round_bits(u64::from_le_bytes(*w), F64_MANTISSA, F64_EXPONENT, keep).to_le_bytes();
        }
    }
    Ok(())
}

/// The IEEE bits with the mantissa rounded to `keep` bits. An all-ones exponent (NaN, infinity)
/// is returned as it is. The carry of a rounded-up mantissa correctly bumps the exponent.
fn round_bits(bits: u64, mantissa: u32, exponent_width: u32, keep: u32) -> u64 {
    let all_ones = (1u64 << exponent_width) - 1;
    if (bits >> mantissa) & all_ones == all_ones {
        return bits;
    }
    let drop = mantissa - keep;
    let half = 1u64 << (drop - 1);
    let mask = !((1u64 << drop) - 1);
    (bits + (half - 1) + ((bits >> drop) & 1)) & mask
}
