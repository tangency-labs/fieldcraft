//! The steady vibration of a structure with poled ceramic: what its electrodes show at each
//! frequency of a harmonic step.
//!
//! With every quantity the real part of its complex amplitude times e^{iωt}, the equations of the
//! parent module take the structure's inertia and damping, as [`crate::harmonic`] has them, and
//! the ceramic's dielectric loss tan δ:
//!
//! ```text
//! | K(1 + iη) + iω(αM + βK + C_d) − ω²M    C              | |u|   | F|
//! | Cᵀ                                     −P(1 − i tan δ) | |φ| = |−q|
//! ```
//!
//! (H. Allik, T. J. R. Hughes, "Finite element method for piezoelectric vibration", *Int. J.
//! Numer. Meth. Engng* 2:151–157, 1970). An electrode of voltage V and charge q draws the current
//! I = iωq from its source, so its impedance is V/I (ANSI/IEEE Std 176-1987, §6). The matrix is
//! complex symmetric, factored once per frequency on one symbolic factorization and refined.

use fieldcraft_model::{Load, Model, Procedure};
use num_complex::Complex64;

use super::{ElectrodeCondition, Field, PiezoInput, System, reduced};
use crate::analysis::{Assembled, MassKind, Setup, assemble, budget, pattern, reduction, split};
use crate::cholesky::{FactorError, Symbolic, UpperColumns};
use crate::harmonic::{MAX_BACKWARD_ERROR, REFINEMENT_STEPS, UNDAMPED, phased_loads, refined_warning};
use crate::ldlt::LdltFactor;
use crate::system::{Mesh, inelastic_warnings};
use crate::{Error, Limits, Result, Stats};

/// Most responses reported: the nodes asked for times the frequencies.
const MAX_REPORTED: usize = 100_000;

/// Inputs of a piezoelectric response (SI).
#[derive(Debug, Clone, PartialEq)]
pub struct PiezoResponseInput {
    /// The ceramic and the electrodes, whose voltages and charges are amplitudes at phase 0.
    pub piezo: PiezoInput,
    /// The ceramic's dielectric loss factor tan δ.
    pub dielectric_loss: f64,
    /// The nodes whose response to report.
    pub nodes: Vec<u32>,
}

/// An electrode's complex amplitudes `[re, im]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElectrodeResponse {
    /// V.
    pub voltage: [f64; 2],
    /// C.
    pub charge: [f64; 2],
    /// The current its source sends into it, A.
    pub current: [f64; 2],
    /// The voltage over the current, Ω, for an electrode with a given voltage other than 0.
    pub impedance: Option<[f64; 2]>,
}

/// The response at one frequency.
#[derive(Debug, Clone, PartialEq)]
pub struct PiezoFrame {
    /// Hz.
    pub frequency: f64,
    /// In the order of the input.
    pub electrodes: Vec<ElectrodeResponse>,
    /// The mean power the electrodes and the loads put in, which the losses take, W.
    pub power: f64,
    /// The node of the largest displacement amplitude √(Σ|U_c|²), and the amplitude, m.
    pub displacement: (u32, f64),
    /// Per node asked for, its displacement's complex amplitudes, m, and its potential's, V,
    /// `None` outside the ceramic.
    pub nodes: Vec<([[f64; 2]; 3], Option<[f64; 2]>)>,
}

impl PiezoFrame {
    /// The first of its quantities that is no finite number.
    fn overflown(&self) -> Option<&'static str> {
        let bad = |x: &[f64]| x.iter().any(|v| !v.is_finite());
        let electrode = |of: fn(&ElectrodeResponse) -> [f64; 2]| self.electrodes.iter().any(|e| bad(&of(e)));
        [
            (electrode(|e| e.voltage), "voltage of an electrode"),
            (electrode(|e| e.charge), "charge of an electrode"),
            (electrode(|e| e.current), "current of an electrode"),
            (electrode(|e| e.impedance.unwrap_or_default()), "impedance of an electrode"),
            (!self.power.is_finite(), "power"),
            (!self.displacement.1.is_finite() || self.nodes.iter().any(|(u, _)| bad(u.as_flattened())), "displacement"),
            (self.nodes.iter().any(|(_, p)| bad(&p.unwrap_or_default())), "potential"),
        ]
        .into_iter()
        .find_map(|(is, what)| is.then_some(what))
    }
}

/// The response over the step's sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct PiezoResponse {
    pub step: String,
    pub frames: Vec<PiezoFrame>,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

/// The steady response of a structure with piezoelectric parts to its electrodes' voltages and
/// charges and a harmonic step's loads, at each frequency of the step (the module docs).
pub fn solve_piezoelectric_response(model: &Model, step: Option<&str>, input: &PiezoResponseInput, limits: &Limits) -> Result<PiezoResponse> {
    fieldcraft_model::progress::check()?;
    let loss = input.dielectric_loss;
    if !(loss >= 0.0 && loss.is_finite()) {
        return Err(Error::Invalid(format!("the dielectric loss is a factor of at least 0, got {loss}")));
    }
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::Harmonic(_)), "harmonic")?;
    let Procedure::Harmonic(harmonic) = &step.procedure else {
        return Err(Error::Internal("harmonic step".into()));
    };
    let frequencies = harmonic.frequencies();
    if input.nodes.len().saturating_mul(frequencies.len()) > MAX_REPORTED {
        return Err(Error::Limit(format!(
            "{} nodes at {} frequencies are more than the {MAX_REPORTED} responses one reply gives: ask for fewer",
            input.nodes.len(),
            frequencies.len()
        )));
    }
    // Each frame keeps the frequency, the power, the displacement's peak (3 values), and per electrode
    // its voltage, charge, current and impedance (2 each), and per asked node its displacement and potential.
    let per_frame = 4usize.saturating_add(input.piezo.electrodes.len().saturating_mul(8)).saturating_add(input.nodes.len().saturating_mul(8));
    let values = frequencies.len().saturating_mul(per_frame);
    if values > limits.max_result_values {
        return Err(Error::Limit(format!("the response keeps {values} values; the limit is {}", limits.max_result_values)));
    }
    crate::system::refuse_contact(model, "piezoelectric")?;
    if let Some(name) = step.loads.iter().find(|name| model.load(name).is_some_and(Load::is_temperature)) {
        return Err(Error::NotSupported(format!("temperature load `{name}` in a piezoelectric analysis")));
    }
    let mesh = Mesh::new(model, &resolved, limits.max_dofs)?;
    let asked: Vec<usize> = input
        .nodes
        .iter()
        .map(|n| mesh.node(*n).ok_or_else(|| Error::Invalid(format!("node {n} belongs to no element of the analysis"))))
        .collect::<Result<_>>()?;
    let electrodes = &input.piezo.electrodes;
    // With no load the electrodes drive this step's response, or it is refused below; another step's warning stays.
    let subject = format!("step `{}`", step.name);
    let told = resolved.warnings.iter().filter(|w| !(w.subject == subject && w.message == fieldcraft_model::check::NOTHING_RESPONDS));
    let mut warnings: Vec<String> = told.map(ToString::to_string).chain(mesh.warnings.iter().cloned()).collect();
    warnings.extend(inelastic_warnings(model));
    warnings.extend(fieldcraft_model::initial::left_out(model, step));

    let graph = pattern(&mesh);
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, true, &graph, budget(limits, &mesh, &graph, 3), &mut warnings)?;
    if red.largest_prescribed() != 0.0 {
        return Err(Error::NotSupported(
            "a prescribed motion in a harmonic step: base excitation is not supported yet; the boundary conditions of a harmonic step hold at zero"
                .into(),
        ));
    }
    let field = Field::new(model, &mesh, &red, &input.piezo, limits.max_factor_entries)?;
    let (f_re, f_im) = phased_loads(model, &resolved, &mesh, step, harmonic, &red.active)?;
    let quiet = electrodes.iter().all(|e| match e.condition {
        ElectrodeCondition::Voltage(v) | ElectrodeCondition::Charge(v) => v == 0.0,
    });
    if quiet && f_re.iter().chain(&f_im).all(|f| *f == 0.0) {
        return Err(Error::Invalid("nothing drives the vibration: give an electrode a voltage or a charge, or the step a load".into()));
    }
    let Assembled { k, m } = assemble(&mesh, &graph, Some(MassKind::default()))?;
    let m = m.ok_or_else(|| Error::Internal("mass matrix".into()))?;
    let mut c = graph.zero_matrix(&mesh.layout);
    mesh.discrete.add_damping(&mut c)?;
    let force: Vec<Complex64> = red.rhs(&f_re, &k).into_iter().zip(red.rhs(&f_im, &k)).map(|(re, im)| Complex64::new(re, im)).collect();
    let [k, m, c] = reduced(&red, [&k, &m, &c])?;
    if [&m, &c].iter().any(|x| x.ptr != k.ptr || x.idx != k.idx) {
        return Err(Error::Internal("the stiffness, mass and damping patterns differ".into()));
    }
    let d = harmonic.damping;
    if red.neq() > 0 && loss == 0.0 && d.is_undamped() && c.val.iter().all(|v| *v == 0.0) {
        warnings.push(UNDAMPED.to_string());
    }

    let system = System::new(&k, &field, &mesh, &red)?;
    // The dielectric's (1 − i tan δ).
    let lossy = |v: f64| Complex64::new(v, -loss * v);
    let matrix = |omega: f64| {
        let structure = |i: usize| {
            let at = |list: &[f64]| list.get(i).copied().unwrap_or(0.0);
            let (k, m, c) = (at(&k.val), at(&m.val), at(&c.val));
            Complex64::new(k - omega * omega * m, d.structural * k + omega * (d.alpha * m + d.beta * k + c))
        };
        let a = system.matrix_of(&k, &field, structure, |v| Complex64::new(v, 0.0), lossy);
        let upper = UpperColumns::from_symmetric(&a);
        (a, upper)
    };
    // One symbolic factorization for the sweep; a complex entry is two values, so it counts twice. A ceramic held everywhere
    // with a voltage at every node has nothing to solve for, only its charges.
    let symbolic = (!system.order.is_empty())
        .then(|| {
            Symbolic::new(&matrix(0.0).1, limits.max_factor_entries / 2).map_err(|e| match e {
                FactorError::TooLarge { entries, .. } => Error::factor_limit(entries.saturating_mul(2), limits.max_factor_entries),
                e => system.error(e, &field, &mesh, &red, limits),
            })
        })
        .transpose()?;
    let at = |list: &[f64], i: usize| list.get(i).copied().unwrap_or(0.0);
    let right_side: Vec<Complex64> = system
        .order
        .iter()
        .map(|(potential, i)| {
            if *potential {
                (lossy(at(&field.displaced, *i)) + at(&field.right_side, *i)) * system.scale
            } else {
                force.get(*i).copied().unwrap_or(Complex64::ZERO) - at(&field.force, *i)
            }
        })
        .collect();
    let zeros = vec![0.0; mesh.dofs()];
    let none = vec![None; mesh.labels.len()];

    fieldcraft_model::progress::stage("Frequency", Some(frequencies.len() as f64), "");
    let mut worst = 0.0f64;
    let mut frames = Vec::with_capacity(frequencies.len());
    for (done, &frequency) in frequencies.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let omega = std::f64::consts::TAU * frequency;
        let resonance = || {
            Error::Singular(format!(
                "the response is unbounded at {frequency} Hz, a resonance of the undamped device, or the model can move there without straining: hold it, add damping or a dielectric loss, or move the sweep off it"
            ))
        };
        let mut x = right_side.clone();
        if let Some(symbolic) = &symbolic {
            let (a, upper) = matrix(omega);
            let factor = LdltFactor::<Complex64>::from_symbolic(symbolic, &upper).map_err(|e| match e {
                // A pivot that vanishes is no proof of a resonance: the charges may still hold the motion it stands for.
                FactorError::Singular { .. } => Error::Singular(format!(
                    "the equations could not be factored at {frequency} Hz: a resonance of the undamped device, a motion that strains nothing, or a balance of stiffness and inertia at one place that the solver cannot step over; hold the model, add damping or a dielectric loss, or move the sweep off it"
                )),
                e => system.error(e, &field, &mesh, &red, limits),
            })?;
            drop(upper);
            let refined = factor.solve_refined(&a, &mut x, REFINEMENT_STEPS)?;
            // NaN is refused as well.
            if !(refined.backward_error <= MAX_BACKWARD_ERROR) {
                return Err(resonance());
            }
            worst = worst.max(refined.backward_error);
        }

        let (x_re, x_im): (Vec<f64>, Vec<f64>) = x.iter().map(|v| (v.re, v.im)).unzip();
        let ((q_re, phi_re), (q_im, phi_im)) = (system.part(&x_re), system.part(&x_im));
        let (u_re, u_im) = (red.expand(&q_re, false), red.expand(&q_im, false));
        // The voltages given are at phase 0: nothing of them in the imaginary part.
        let (p_re, p_im) = (field.potentials(&phi_re), field.potentials(&phi_im));
        let p_im: Vec<Option<f64>> =
            p_im.into_iter().zip(&field.potential).map(|(p, from)| if matches!(from, super::Potential::Known(_)) { Some(0.0) } else { p }).collect();
        // q = P(1 − i tan δ) φ − Cᵀ u, by its parts.
        let part = |u: &[f64], p: &[Option<f64>]| field.charges(&mesh, u, p, electrodes.len());
        let (e_re, e_im) = (part(&zeros, &p_re)?, part(&zeros, &p_im)?);
        let (s_re, s_im) = (part(&u_re, &none)?, part(&u_im, &none)?);

        let mut power = -0.5 * omega * force.iter().zip(q_re.iter().zip(&q_im)).map(|(f, (re, im))| f.re * im - f.im * re).sum::<f64>();
        let mut shown = Vec::with_capacity(electrodes.len());
        for (i, e) in electrodes.iter().enumerate() {
            let (voltage, charge) = match e.condition {
                ElectrodeCondition::Voltage(v) => {
                    let stored = Complex64::new(at(&e_re, i), at(&e_im, i)) * Complex64::new(1.0, -loss);
                    (Complex64::new(v, 0.0), stored + Complex64::new(at(&s_re, i), at(&s_im, i)))
                }
                ElectrodeCondition::Charge(q) => {
                    let node = field.electrode.iter().position(|e| *e == Some(i));
                    let of = |p: &[Option<f64>]| node.and_then(|n| p.get(n)).copied().flatten().unwrap_or(0.0);
                    (Complex64::new(of(&p_re), of(&p_im)), Complex64::new(q, 0.0))
                }
            };
            let current = Complex64::new(0.0, omega) * charge;
            power += 0.5 * (voltage * current.conj()).re;
            let driven = matches!(e.condition, ElectrodeCondition::Voltage(v) if v != 0.0) && current.norm_sqr() > 0.0;
            let pair = |x: Complex64| [x.re, x.im];
            // Both over the voltage's size: the library's quotient squares them.
            let size = voltage.re.abs().max(voltage.im.abs());
            shown.push(ElectrodeResponse {
                voltage: pair(voltage),
                charge: pair(charge),
                current: pair(current),
                impedance: driven.then(|| pair((voltage / size) / (current / size))),
            });
        }
        let (re, im) = (split(&u_re, &mesh).0, split(&u_im, &mesh).0);
        let first = (mesh.labels.first().copied().unwrap_or(0), 0.0_f64);
        let largest = mesh.labels.iter().zip(re.iter().zip(&im)).fold(first, |best, (n, (x, y))| {
            let size = x.iter().chain(y).map(|v| v * v).sum::<f64>().sqrt();
            if size > best.1 { (*n, size) } else { best }
        });
        let nodes = asked
            .iter()
            .map(|n| {
                let (x, y) = (re.get(*n).copied().unwrap_or([0.0; 3]), im.get(*n).copied().unwrap_or([0.0; 3]));
                let of = |p: &[Option<f64>]| p.get(*n).copied().flatten();
                ([0, 1, 2].map(|c| [x[c], y[c]]), of(&p_re).zip(of(&p_im)).map(|(re, im)| [re, im]))
            })
            .collect();
        let frame = PiezoFrame { frequency, electrodes: shown, power, displacement: largest, nodes };
        if let Some(what) = frame.overflown() {
            return Err(Error::Invalid(format!(
                "the {what} at {frequency} Hz is too large for a number: the response is linear, so drive the device by less and scale it"
            )));
        }
        frames.push(frame);
        fieldcraft_model::progress::count((done + 1) as f64);
    }
    warnings.extend(refined_warning(worst));
    let factor_entries = symbolic.map_or(0, |s| s.entries);
    let stats = Stats { dofs: mesh.dofs() + field.nodes.len(), equations: system.order.len(), factor_entries, lanczos_vectors: 0 };
    Ok(PiezoResponse { step: step.name.clone(), frames, stats, warnings })
}
