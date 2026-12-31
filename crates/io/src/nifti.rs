//! NIfTI-1 images: a scan (CT, micro-CT) as numbers on a regular grid of voxels, with where the
//! grid lies in space. Read only.
//!
//! The layout is the one the NIfTI Data Format Working Group's `nifti1.h` publishes (Cox et al.,
//! *A (sort of) new image data format standard: NIfTI-1*, NeuroImage 22, 2004): a header of
//! [`HEADER`] bytes, and the voxels from `vox_offset` on, the first index fastest. A single file
//! (`.nii`, magic `n+1`), plain or gzipped, in either byte order.
//!
//! The header places voxel (i, j, k)'s **centre** in space: by an affine map (`sform`) when it has
//! one, else by a rotation, spacing and offset (`qform`), else by the spacing alone. The axes are
//! x to the patient's right, y to the front (anterior) and z to the head (superior). A voxel's value
//! is `scl_slope` × stored + `scl_inter` (as stored when the slope is 0).
//!
//! The file is hostile input: sizes are capped and multiplied with checks before anything is
//! allocated, and an image with a value that is not finite is refused.

// Loops over the three axes index several arrays at once.
#![allow(clippy::needless_range_loop)]

use std::io::Read;

use fieldcraft_fem::dense::inverse3;
use fieldcraft_model::units::{Quantity, Typed};

use crate::{Error, Result, invalid};

/// The size of a NIfTI-1 header, which its first field repeats.
const HEADER: usize = 348;

/// The most voxels an image may have: a 512 × 512 CT of 1024 slices.
pub const MAX_VOXELS: usize = 1 << 28;

/// The largest image, unpacked.
pub const MAX_BYTES: usize = 1 << 30;

/// How a voxel is stored (`datatype`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Stored {
    U8,
    I8,
    I16,
    U16,
    I32,
    U32,
    F32,
    F64,
}

impl Stored {
    fn of(code: i16) -> Result<Stored> {
        Ok(match code {
            2 => Stored::U8,
            4 => Stored::I16,
            8 => Stored::I32,
            16 => Stored::F32,
            64 => Stored::F64,
            256 => Stored::I8,
            512 => Stored::U16,
            768 => Stored::U32,
            other => return invalid(format!("NIfTI voxels of data type {other} are not supported yet: store one real number per voxel")),
        })
    }

    fn bytes(self) -> usize {
        match self {
            Stored::U8 | Stored::I8 => 1,
            Stored::I16 | Stored::U16 => 2,
            Stored::I32 | Stored::U32 | Stored::F32 => 4,
            Stored::F64 => 8,
        }
    }
}

/// Bytes in the file's byte order.
#[derive(Debug, Clone)]
struct Bytes {
    data: Vec<u8>,
    big_endian: bool,
}

impl Bytes {
    /// `N` bytes at `at`, turned to little-endian order.
    fn at<const N: usize>(&self, at: usize) -> Option<[u8; N]> {
        let mut b: [u8; N] = self.data.get(at..at.checked_add(N)?)?.try_into().ok()?;
        if self.big_endian {
            b.reverse();
        }
        Some(b)
    }

    /// A field of the header, which is known to be whole.
    fn header<const N: usize>(&self, at: usize) -> Result<[u8; N]> {
        self.at(at).ok_or_else(|| Error::Invalid("the NIfTI header is cut short".into()))
    }

    fn short(&self, at: usize) -> Result<i16> {
        self.header(at).map(i16::from_le_bytes)
    }

    fn real(&self, at: usize) -> Result<f64> {
        let v = f64::from(f32::from_le_bytes(self.header(at)?));
        if v.is_finite() { Ok(v) } else { invalid(format!("the NIfTI header holds a number that is not finite (at byte {at})")) }
    }

    fn reals<const N: usize>(&self, at: usize) -> Result<[f64; N]> {
        let mut out = [0.0; N];
        for (k, v) in out.iter_mut().enumerate() {
            *v = self.real(at + 4 * k)?;
        }
        Ok(out)
    }
}

/// A scan: a value at each voxel's centre, linear between them.
#[derive(Debug, Clone)]
pub struct Image {
    bytes: Bytes,
    /// Where the voxels start in `bytes`.
    start: usize,
    stored: Stored,
    size: [usize; 3],
    slope: f64,
    intercept: f64,
    /// Voxel indices to metres, and back.
    axes: [[f64; 3]; 3],
    origin: [f64; 3],
    inverse: [[f64; 3]; 3],
}

fn times(m: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    m.map(|r| r[0] * v[0] + r[1] * v[1] + r[2] * v[2])
}

/// Read a `.nii` or `.nii.gz` file.
pub fn read(file: Vec<u8>) -> Result<Image> {
    let data = if file.starts_with(&[0x1f, 0x8b]) { unpack(&file)? } else { file };
    if data.len() > MAX_BYTES {
        return Err(Error::Limit(format!("the NIfTI image is over {MAX_BYTES} bytes")));
    }
    let size = |big_endian: bool, b: [u8; 4]| if big_endian { i32::from_be_bytes(b) } else { i32::from_le_bytes(b) };
    let first: [u8; 4] = match data.get(..4).and_then(|b| b.try_into().ok()) {
        Some(b) => b,
        None => return invalid("not a NIfTI-1 image: the file is too short"),
    };
    let big_endian = match (size(false, first), size(true, first)) {
        (348, _) => false,
        (_, 348) => true,
        _ => {
            return invalid(
                "not a NIfTI-1 image: its header does not start with its size, 348 (NIfTI-2 and DICOM files are not read: convert them to .nii)",
            );
        }
    };
    let bytes = Bytes { data, big_endian };
    match bytes.data.get(344..HEADER) {
        Some(b"n+1\0") => {}
        Some(b"ni1\0") => return invalid("this NIfTI header keeps its voxels in a separate .img file: save the image as a single .nii file"),
        _ => return invalid("not a NIfTI-1 image: its header does not end with `n+1`"),
    }

    let rank = bytes.short(40)?;
    if !(3..=7).contains(&rank) {
        return invalid(format!("the NIfTI image has {rank} dimensions: a scan has 3"));
    }
    let mut size = [0usize; 3];
    for (k, n) in size.iter_mut().enumerate() {
        *n = match usize::try_from(bytes.short(42 + 2 * k)?) {
            Ok(n) if n > 0 => n,
            _ => return invalid("a dimension of the NIfTI image is not positive"),
        };
    }
    for k in 3..rank as usize {
        let n = bytes.short(42 + 2 * k)?;
        if n > 1 {
            return invalid(format!("the NIfTI image holds a series of {n} volumes: save the one to use"));
        }
    }
    let stored = Stored::of(bytes.short(70)?)?;
    let voxels = size.iter().try_fold(1usize, |a, &n| a.checked_mul(n)).filter(|&n| n <= MAX_VOXELS);
    let Some(voxels) = voxels else {
        return Err(Error::Limit(format!(
            "the NIfTI image has {} × {} × {} voxels, over {MAX_VOXELS}: crop or coarsen it",
            size[0], size[1], size[2]
        )));
    };
    let offset = bytes.real(108)?;
    if !(offset >= HEADER as f64 && offset <= MAX_BYTES as f64) {
        return invalid(format!("the NIfTI image's voxels start at byte {offset}, which is not after its header"));
    }
    let start = offset as usize;
    let end = voxels.checked_mul(stored.bytes()).and_then(|n| n.checked_add(start));
    if end.is_none_or(|e| e > bytes.data.len()) {
        return invalid("the NIfTI image is cut short: it has fewer voxels than its header says");
    }
    let (slope, intercept) = match bytes.real(112)? {
        0.0 => (1.0, 0.0),
        slope => (slope, bytes.real(116)?),
    };

    let (axes, origin) = placement(&bytes)?;
    let metres = unit(&bytes)?;
    let axes = axes.map(|r| r.map(|v| v * metres));
    let origin = origin.map(|v| v * metres);
    let Some((inverse, _)) = inverse3(&axes).filter(|(m, _)| m.as_flattened().iter().all(|v| v.is_finite())) else {
        return invalid("the NIfTI header places every voxel in one plane");
    };
    let image = Image { bytes, start, stored, size, slope, intercept, axes, origin, inverse };
    // Whole numbers scaled by an `f32` are finite; stored reals may not be.
    if matches!(stored, Stored::F32 | Stored::F64) && !(0..voxels).all(|v| image.voxel(v).is_finite()) {
        return invalid("the NIfTI image has voxels that are not finite numbers");
    }
    Ok(image)
}

fn unpack(file: &[u8]) -> Result<Vec<u8>> {
    let mut data = Vec::new();
    flate2::read::GzDecoder::new(file)
        .take(MAX_BYTES as u64 + 1)
        .read_to_end(&mut data)
        .map_err(|e| Error::Invalid(format!("the gzipped image does not unpack: {e}")))?;
    Ok(data)
}

/// The metres in the header's unit of length (`xyzt_units`): millimetres when it names none.
fn unit(bytes: &Bytes) -> Result<f64> {
    let [code] = bytes.header::<1>(123)?;
    let name = match code & 7 {
        0 | 2 => "mm",
        1 => "m",
        3 => "um",
        other => return invalid(format!("the NIfTI header's unit of length has the unknown code {other}")),
    };
    Typed::new(1.0, name).si(Quantity::Length).map_err(|e| Error::Invalid(e.to_string()))
}

/// The map from voxel indices to the header's coordinates: its columns, by rows, and its offset.
fn placement(bytes: &Bytes) -> Result<([[f64; 3]; 3], [f64; 3])> {
    if bytes.short(254)? > 0 {
        let rows: [[f64; 4]; 3] = [bytes.reals(280)?, bytes.reals(296)?, bytes.reals(312)?];
        return Ok((rows.map(|r| [r[0], r[1], r[2]]), rows.map(|r| r[3])));
    }
    let [handed, dx, dy, dz] = bytes.reals::<4>(76)?;
    let step = [dx.abs(), dy.abs(), dz.abs()];
    if bytes.short(252)? <= 0 {
        return Ok(([[step[0], 0.0, 0.0], [0.0, step[1], 0.0], [0.0, 0.0, step[2]]], [0.0; 3]));
    }
    // A unit quaternion (a, b, c, d) with a ≥ 0, of which the header keeps b, c and d; `pixdim[0]`
    // of −1 turns the third axis round.
    let [b, c, d] = bytes.reals::<3>(256)?;
    let short = b * b + c * c + d * d;
    let (a, b, c, d) = if short < 1.0 {
        ((1.0 - short).sqrt(), b, c, d)
    } else {
        let n = short.sqrt();
        (0.0, b / n, c / n, d / n)
    };
    let step = [step[0], step[1], if handed < 0.0 { -step[2] } else { step[2] }];
    let turn = [
        [a * a + b * b - c * c - d * d, 2.0 * (b * c - a * d), 2.0 * (b * d + a * c)],
        [2.0 * (b * c + a * d), a * a + c * c - b * b - d * d, 2.0 * (c * d - a * b)],
        [2.0 * (b * d - a * c), 2.0 * (c * d + a * b), a * a + d * d - b * b - c * c],
    ];
    Ok((turn.map(|r| [r[0] * step[0], r[1] * step[1], r[2] * step[2]]), bytes.reals(268)?))
}

impl Image {
    /// How many voxels there are along each index.
    pub fn size(&self) -> [usize; 3] {
        self.size
    }

    /// The scaled value of voxel number `v` (NaN past the end, which `read` rules out).
    fn voxel(&self, v: usize) -> f64 {
        let at = self.start + v * self.stored.bytes();
        let raw = match self.stored {
            Stored::U8 => self.bytes.at(at).map(|b| f64::from(u8::from_le_bytes(b))),
            Stored::I8 => self.bytes.at(at).map(|b| f64::from(i8::from_le_bytes(b))),
            Stored::I16 => self.bytes.at(at).map(|b| f64::from(i16::from_le_bytes(b))),
            Stored::U16 => self.bytes.at(at).map(|b| f64::from(u16::from_le_bytes(b))),
            Stored::I32 => self.bytes.at(at).map(|b| f64::from(i32::from_le_bytes(b))),
            Stored::U32 => self.bytes.at(at).map(|b| f64::from(u32::from_le_bytes(b))),
            Stored::F32 => self.bytes.at(at).map(|b| f64::from(f32::from_le_bytes(b))),
            Stored::F64 => self.bytes.at(at).map(f64::from_le_bytes),
        };
        raw.map_or(f64::NAN, |r| self.slope * r + self.intercept)
    }

    /// The value at a point (metres, in the image's axes): trilinear between voxel centres, level
    /// over the outer half of the outermost voxels, and `None` outside them.
    pub fn sample(&self, p: [f64; 3]) -> Option<f64> {
        // Round-off allowed on the image's faces, in voxels.
        const EDGE: f64 = 1e-6; // unit-factors: a fraction of a voxel, not a unit
        let index = times(&self.inverse, [p[0] - self.origin[0], p[1] - self.origin[1], p[2] - self.origin[2]]);
        let mut low = [0usize; 3];
        let mut part = [0.0; 3];
        for k in 0..3 {
            let last = (self.size[k] - 1) as f64;
            if !(index[k] >= -0.5 - EDGE && index[k] <= last + 0.5 + EDGE) {
                return None;
            }
            let x = index[k].clamp(0.0, last);
            low[k] = x.floor() as usize;
            part[k] = x - x.floor();
        }
        let mut value = 0.0;
        for corner in 0..8usize {
            let mut weight = 1.0;
            let mut at = [0usize; 3];
            for k in 0..3 {
                let up = (corner >> k) & 1;
                weight *= if up == 1 { part[k] } else { 1.0 - part[k] };
                at[k] = low[k] + up;
            }
            // A corner of no weight may lie past the last voxel.
            if weight > 0.0 {
                value += weight * self.voxel(at[0] + self.size[0] * (at[1] + self.size[1] * at[2]));
            }
        }
        Some(value)
    }

    /// The box round the image's voxels (metres, in the image's axes).
    pub fn bounds(&self) -> [[f64; 3]; 2] {
        let mut out = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for corner in 0..8usize {
            let index = [0, 1, 2].map(|k| if (corner >> k) & 1 == 1 { self.size[k] as f64 - 0.5 } else { -0.5 });
            let p = times(&self.axes, index);
            for k in 0..3 {
                let x = p[k] + self.origin[k];
                out[0][k] = out[0][k].min(x);
                out[1][k] = out[1][k].max(x);
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use std::io::Write;

    use super::*;

    /// A 16-bit image of 4 × 3 × 2 voxels whose value is i + 10 j + 100 k, 2 × 3 × 4 mm apart.
    fn header() -> Vec<u8> {
        let mut h = vec![0u8; 352];
        let mut put = |at: usize, b: &[u8]| h[at..at + b.len()].copy_from_slice(b);
        put(0, &348i32.to_le_bytes());
        for (k, n) in [3i16, 4, 3, 2, 1, 1, 1, 1].iter().enumerate() {
            put(40 + 2 * k, &n.to_le_bytes());
        }
        put(70, &4i16.to_le_bytes());
        put(72, &16i16.to_le_bytes());
        for (k, v) in [1.0f32, 2.0, 3.0, 4.0].iter().enumerate() {
            put(76 + 4 * k, &v.to_le_bytes());
        }
        put(108, &352f32.to_le_bytes());
        put(123, &[2]);
        put(344, b"n+1\0");
        h
    }

    fn value(i: usize, j: usize, k: usize) -> f64 {
        (i + 10 * j + 100 * k) as f64
    }

    fn values() -> impl Iterator<Item = f64> {
        (0..2).flat_map(|k| (0..3).flat_map(move |j| (0..4).map(move |i| value(i, j, k))))
    }

    fn file() -> Vec<u8> {
        let mut f = header();
        f.extend(values().flat_map(|v| (v as i16).to_le_bytes()));
        f
    }

    fn set(f: &mut [u8], at: usize, reals: &[f32]) {
        for (k, v) in reals.iter().enumerate() {
            f[at + 4 * k..at + 4 * k + 4].copy_from_slice(&v.to_le_bytes());
        }
    }

    fn near(image: &Image, mm: [f64; 3], expect: f64) {
        let v = image.sample(mm.map(|x| x / 1000.0)).unwrap();
        assert!((v - expect).abs() < 1e-3, "{mm:?}: {v} against {expect}");
    }

    #[test]
    fn a_linear_field_is_sampled_exactly_and_stops_at_the_outer_voxels() {
        let image = read(file()).unwrap();
        assert_eq!(image.size(), [4, 3, 2]);
        near(&image, [0.0, 0.0, 0.0], 0.0);
        near(&image, [6.0, 6.0, 4.0], value(3, 2, 1));
        // Half a voxel along each axis from (1, 0, 0).
        near(&image, [3.0, 1.5, 2.0], 1.5 + 5.0 + 50.0);
        // Level over the outer half voxel, nothing past it.
        near(&image, [-0.9, 0.0, 0.0], 0.0);
        near(&image, [6.9, 0.0, 0.0], 3.0);
        assert_eq!(image.sample([-0.0011, 0.0, 0.0]), None);
        assert_eq!(image.sample([0.0, 0.0, 0.0061]), None);
        assert_eq!(image.sample([f64::NAN, 0.0, 0.0]), None);
        let [low, high] = image.bounds();
        for (got, mm) in low.iter().chain(&high).zip([-1.0, -1.5, -2.0, 7.0, 7.5, 6.0]) {
            assert!((got * 1000.0 - mm).abs() < 1e-9, "{low:?} {high:?}");
        }
    }

    #[test]
    fn the_same_image_reads_gzipped_big_endian_and_in_every_type() {
        let mut zip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        zip.write_all(&file()).unwrap();
        near(&read(zip.finish().unwrap()).unwrap(), [2.0, 3.0, 4.0], 111.0);

        // Swap the fields the reader uses, and the voxels.
        let mut big = file();
        let mut swap = |at: usize, n: usize| big[at..at + n].reverse();
        swap(0, 4);
        (0..8).for_each(|k| swap(40 + 2 * k, 2));
        [70, 72, 252, 254].into_iter().for_each(|at| swap(at, 2));
        (0..4).for_each(|k| swap(76 + 4 * k, 4));
        [108, 112, 116].into_iter().for_each(|at| swap(at, 4));
        (0..24).for_each(|k| swap(352 + 2 * k, 2));
        near(&read(big).unwrap(), [2.0, 3.0, 4.0], 111.0);

        let types: [(i16, fn(f64) -> Vec<u8>); 8] = [
            (2, |v| vec![v as u8]),
            (256, |v| vec![v as i8 as u8]),
            (4, |v| (v as i16).to_le_bytes().to_vec()),
            (512, |v| (v as u16).to_le_bytes().to_vec()),
            (8, |v| (v as i32).to_le_bytes().to_vec()),
            (768, |v| (v as u32).to_le_bytes().to_vec()),
            (16, |v| (v as f32).to_le_bytes().to_vec()),
            (64, |v| v.to_le_bytes().to_vec()),
        ];
        for (code, encode) in types {
            let mut f = header();
            f[70..72].copy_from_slice(&code.to_le_bytes());
            f.extend(values().flat_map(encode));
            near(&read(f).unwrap(), [2.0, 3.0, 4.0], 111.0);
        }
    }

    #[test]
    fn values_are_scaled_and_lengths_follow_the_unit() {
        let mut f = file();
        set(&mut f, 112, &[2.0, -1000.0]);
        near(&read(f).unwrap(), [2.0, 3.0, 4.0], 2.0 * 111.0 - 1000.0);
        let mut f = file();
        f[123] = 3; // Micrometres.
        near(&read(f).unwrap(), [0.002, 0.003, 0.004], 111.0);
        let mut f = file();
        f[123] = 1; // Metres.
        near(&read(f).unwrap(), [2000.0, 3000.0, 4000.0], 111.0);
    }

    #[test]
    fn the_affine_map_and_the_quaternion_place_the_voxels() {
        // i runs along −y, j along x and k along z, from (10, 20, 30) mm.
        let mut s = file();
        s[254..256].copy_from_slice(&1i16.to_le_bytes());
        set(&mut s, 280, &[0.0, 3.0, 0.0, 10.0]);
        set(&mut s, 296, &[-2.0, 0.0, 0.0, 20.0]);
        set(&mut s, 312, &[0.0, 0.0, 4.0, 30.0]);
        // The same as a turn of −90° about z: (b, c, d) = (0, 0, −√½).
        let mut q = file();
        q[252..254].copy_from_slice(&1i16.to_le_bytes());
        set(&mut q, 256, &[0.0, 0.0, -std::f32::consts::FRAC_1_SQRT_2, 10.0, 20.0, 30.0]);
        for f in [s, q.clone()] {
            let image = read(f).unwrap();
            near(&image, [10.0, 20.0, 30.0], 0.0);
            near(&image, [13.0, 18.0, 34.0], 111.0);
        }
        // `pixdim[0]` of −1 turns the third axis round.
        set(&mut q, 76, &[-1.0]);
        near(&read(q).unwrap(), [13.0, 18.0, 26.0], 111.0);
    }

    #[test]
    fn hostile_images_are_refused() {
        let broken = |change: &dyn Fn(&mut Vec<u8>)| {
            let mut f = file();
            change(&mut f);
            read(f).unwrap_err().to_string()
        };
        let short = |f: &mut Vec<u8>, at: usize, v: i16| f[at..at + 2].copy_from_slice(&v.to_le_bytes());
        assert!(read(Vec::new()).is_err());
        assert!(read(vec![0x1f, 0x8b, 0, 0]).is_err());
        assert!(broken(&|f| f.truncate(200)).contains("NIfTI"));
        assert!(broken(&|f| f.truncate(360)).contains("cut short"));
        assert!(broken(&|f| f[344..348].copy_from_slice(b"ni1\0")).contains(".img"));
        assert!(broken(&|f| f[0] = 0).contains("348"));
        assert!(broken(&|f| short(f, 40, 2)).contains("dimensions"));
        assert!(broken(&|f| short(f, 42, -4)).contains("not positive"));
        assert!(
            broken(&|f| {
                short(f, 40, 4);
                short(f, 48, 9);
            })
            .contains("series of 9")
        );
        assert!(broken(&|f| [42, 44, 46].into_iter().for_each(|at| short(f, at, i16::MAX))).contains("limit"));
        assert!(broken(&|f| short(f, 70, 128)).contains("128"));
        assert!(broken(&|f| set(f, 108, &[0.0])).contains("header"));
        assert!(broken(&|f| set(f, 108, &[f32::NAN])).contains("not finite"));
        assert!(broken(&|f| set(f, 80, &[0.0])).contains("one plane"));
        assert!(broken(&|f| f[123] = 5).contains("unit of length"));
        assert!(
            broken(&|f| {
                short(f, 70, 16);
                f.truncate(352);
                f.extend(values().flat_map(|_| f32::INFINITY.to_le_bytes()));
            })
            .contains("not finite")
        );
    }
}
