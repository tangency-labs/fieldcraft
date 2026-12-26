//! Zero-thickness planar sheets on lattice faces, across the whole box or part of it.
//!
//! A diagonal link crosses the sheet's plane on the line between two columns of cells. At a free edge that line is the
//! edge itself, which belongs to the sheet: the link bounces back, and so does the one the other way, so no mass is
//! gained or lost there.
//!
//! A slip sheet reflects a diagonal link specularly, as a slip face of the box does: the population comes from the cell
//! beside, on the same side, with its component along the normal turned round. That needs the sheet in both columns; at
//! its edges the link bounces back.
//!
//! A sheet may run up to an obstacle, along its surface or through it. A face of the sheet with a solid cell on either
//! side passes no heat of its own: the fluid there meets the obstacle, with the obstacle's conditions (`Baffle::meet`).
//!
//! Halfway no-slip bounce-back uses Ladd (1994); the scalar boundary uses the
//! anti-bounce-back relation of the double-distribution scheme (Krüger et al.,
//! 2017, ch. 8) with Fourier's law through the sheet (Incropera et al. 2011,
//! §3.1); see docs/solvers/literature.md, C3.1 and C9. For the two outgoing
//! populations a and b, the incoming populations are a-H and b+H. With D3Q7
//! weight 1/8 the two surface temperatures are 8a-4H and 8b+4H. Fourier's law
//! H = G (T_low-T_high) therefore gives H = (a-b) G/(G+1/8).
//! This bounded mixing conserves heat pairwise, including at zero conductance,
//! without an explicit thermal time-step restriction or a fictitious solid cell.

use crate::flow::Group;
use crate::setup::Setup;
use crate::voxel::Grid;
use crate::{Error, Result};

/// Final area averages on a baffle's low/high coordinate sides, in SI.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct BaffleResult {
    pub name: String,
    pub area: f64,
    /// Surface temperatures, low side then high side, in kelvin (with heat only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<[f64; 2]>,
    /// Heat flux into the sheet from each fluid side, W/m²; equal and opposite (with heat only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat_flux: Option<[f64; 2]>,
}

/// The conductive exchange of a sheet in a flow with heat.
#[derive(Debug, Clone, Copy)]
struct Exchange {
    mix: f64,
    zero: f64,
    scale: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct Baffle {
    pub axis: usize,
    pub layer: usize,
    /// The cells it lies along, half-open, on the two axes after its normal.
    span: [[usize; 2]; 2],
    /// The box's cells on those axes where it is periodic.
    wrap: [Option<usize>; 2],
    pub group: u32,
    /// Whether it reflects the flow specularly instead of bouncing it back.
    slip: bool,
    /// Whether each face, in [`Baffle::each_face`]'s order, has fluid on both sides; empty where all have.
    live: Vec<bool>,
    exchange: Option<Exchange>,
    pub result: BaffleResult,
}

impl Baffle {
    /// Saves or restores what the sheet carries between steps: the temperatures and heat flux of the last one, which a
    /// result reports. The rest is fixed by the setup.
    pub fn checkpoint(&mut self, a: &mut dyn crate::checkpoint::Archive) -> Result<()> {
        for pair in [&mut self.result.temperature, &mut self.result.heat_flux] {
            let mut known = pair.is_some();
            crate::checkpoint::boolean(a, &mut known)?;
            let mut values = pair.unwrap_or_default();
            if known {
                for v in &mut values {
                    crate::checkpoint::f64(a, v)?;
                }
            }
            *pair = known.then_some(values);
        }
        Ok(())
    }

    pub fn prepare(setup: &Setup, groups: &mut Vec<Group>) -> Result<Vec<Self>> {
        let mut out = Vec::new();
        for b in &setup.domain.baffles {
            let axis = b.axis.index();
            let sheet = setup.domain.sheet_cells(b).map_err(|e| Error::Invalid(format!("baffle `{}`: {e}", b.name)))?;
            let cells = |a: usize| sheet.get(a).copied().unwrap_or_default().map(|l| usize::try_from(l).unwrap_or(0));
            let [layer, _] = cells(axis);
            let tangents = [(axis + 1) % 3, (axis + 2) % 3];
            let span = tangents.map(cells);
            if layer == 0 || layer >= setup.grid.cells.get(axis).copied().unwrap_or(0) {
                return Err(Error::Invalid(format!("baffle `{}` must lie on an interior lattice face", b.name)));
            }
            let exchange = match &setup.thermal {
                Some(t) => {
                    // G = conductance * dt/(rho cp dx), using the setup's power scale.
                    let g = b.conductance * setup.grid.spacing * setup.grid.spacing / t.heat_scale;
                    if !g.is_finite() || (b.conductance > 0.0 && g <= 0.0) {
                        return Err(Error::Invalid(format!("baffle `{}` conductance does not fit this lattice", b.name)));
                    }
                    Some(Exchange { mix: g / (g + 0.125), zero: t.zero, scale: t.heat_scale })
                }
                None => None,
            };
            let group = groups.len() as u32;
            for side in ["low", "high"] {
                groups.push(Group { name: format!("baffle/{}/{side}", b.name), body: None });
            }
            let faces: usize = span.iter().map(|[lo, hi]| hi.saturating_sub(*lo)).product();
            out.push(Self {
                axis,
                layer,
                span,
                wrap: tangents.map(|a| setup.grid.cells.get(a).copied().filter(|_| setup.domain.faces.periodic(a))),
                group,
                slip: b.slip,
                live: Vec::new(),
                exchange,
                result: BaffleResult {
                    name: b.name.clone(),
                    area: faces as f64 * setup.grid.spacing * setup.grid.spacing,
                    temperature: setup.thermal.as_ref().map(|t| [t.initial_temperature + t.zero; 2]),
                    heat_flux: exchange.map(|_| [0.0; 2]),
                },
            });
        }
        Ok(out)
    }

    /// Whether the sheet lies between the cells `a` and `b`, side by side along one axis.
    pub fn separates(&self, a: [usize; 3], b: [usize; 3]) -> bool {
        let (lo, hi) = (a[self.axis].min(b[self.axis]), a[self.axis].max(b[self.axis]));
        lo + 1 == self.layer
            && hi == self.layer
            && self.span.iter().enumerate().all(|(k, &[from, to])| (from..to).contains(&a[(self.axis + 1 + k) % 3]))
    }

    /// The source coordinate is unwrapped: crossing a tangential periodic seam
    /// does not change which side of this sheet owns a diagonal population. Beyond
    /// the sheet's edges, `None`: a link passes when neither of its columns has the sheet.
    pub fn group_for(&self, p: [usize; 3], c: [i32; 3]) -> Option<u32> {
        let dest = p[self.axis] as i64;
        let source = dest - i64::from(c[self.axis]);
        let plane = self.layer as i64;
        let crosses = (dest < plane) != (source < plane) && (self.covers(p, c, 0) || self.covers(p, c, 1));
        crosses.then_some(self.group + u32::from(dest >= plane))
    }

    /// Whether the sheet lies over the column of the cell `back` links before `p` along `c`.
    fn covers(&self, p: [usize; 3], c: [i32; 3], back: i64) -> bool {
        self.span.iter().zip(self.wrap).enumerate().all(|(k, (&[lo, hi], wrap))| {
            let t = (self.axis + 1 + k) % 3;
            let at = p[t] as i64 - back * i64::from(c[t]);
            let at = wrap.map_or(at, |n| at.rem_euclid(n as i64));
            lo as i64 <= at && at < hi as i64
        })
    }

    /// The normal of a slip sheet that lies over both ends of the link into `p` along `c`, which crosses it.
    pub fn slips(&self, p: [usize; 3], c: [i32; 3]) -> Option<usize> {
        (self.slip && self.covers(p, c, 0) && self.covers(p, c, 1)).then_some(self.axis)
    }

    /// Takes the obstacles' solid cells into account: only the faces with fluid on both sides are the sheet's. Refuses a
    /// sheet that has none.
    pub fn meet(&mut self, grid: &Grid, fluid: &[bool]) -> Result<()> {
        let mut live = Vec::new();
        self.each_face(grid, self.span, |low, high| live.push([low, high].iter().all(|&c| fluid.get(c).copied().unwrap_or(false))));
        let faces = live.iter().filter(|l| **l).count();
        if faces == 0 {
            return Err(Error::Invalid(format!("baffle `{}` lies wholly in or on obstacles: no fluid on both sides of it", self.result.name)));
        }
        if faces < live.len() {
            self.result.area = faces as f64 * grid.spacing * grid.spacing;
            self.live = live;
        }
        Ok(())
    }

    /// Calls `f` with the cells either side of each face of the sheet's plane over `span`, low side first.
    fn each_face(&self, grid: &Grid, span: [[usize; 2]; 2], mut f: impl FnMut(usize, usize)) {
        let [across, along] = span;
        for j in along[0]..along[1] {
            for i in across[0]..across[1] {
                let (low, high) = self.face(grid, i, j);
                f(low, high);
            }
        }
    }

    /// The cells either side of the sheet's plane in column (`i`, `j`) of its two tangential
    /// axes, low side first.
    fn face(&self, grid: &Grid, i: usize, j: usize) -> (usize, usize) {
        let mut p = [0; 3];
        p[self.axis] = self.layer - 1;
        p[(self.axis + 1) % 3] = i;
        p[(self.axis + 2) % 3] = j;
        let low = grid.index(p);
        p[self.axis] = self.layer;
        (low, grid.index(p))
    }

    /// The conductive exchange across the sheet, after the thermal streaming.
    pub fn stream(&mut self, grid: &Grid, stride: usize, g: &[f64], next: &mut [f64], heat: &mut [f64]) {
        let Some(Exchange { mix, zero, scale }) = self.exchange else { return };
        let q = 1 + 2 * self.axis;
        let mut sum = [0.0; 2];
        let mut total = 0.0;
        let mut faces = 0usize;
        let mut live = self.live.iter();
        self.each_face(grid, self.span, |cell, other| {
            if live.next() == Some(&false) {
                return;
            }
            faces += 1;
            let a = g.get(q * stride + cell).copied().unwrap_or(0.0);
            let b = g.get((q + 1) * stride + other).copied().unwrap_or(0.0);
            let h = (a - b) * mix;
            if let Some(v) = next.get_mut((q + 1) * stride + cell) {
                *v = a - h;
            }
            if let Some(v) = next.get_mut(q * stride + other) {
                *v = b + h;
            }
            sum[0] += 8.0 * a - 4.0 * h;
            sum[1] += 8.0 * b + 4.0 * h;
            total += h;
        });
        self.result.temperature = Some(sum.map(|s| s / faces as f64 + zero));
        let flux = total * scale / self.result.area;
        self.result.heat_flux = Some([flux, -flux]);
        for (side, value) in [total, -total].into_iter().enumerate() {
            if let Some(v) = heat.get_mut(self.group as usize + side) {
                *v = value;
            }
        }
    }
}
