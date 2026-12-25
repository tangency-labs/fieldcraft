use super::super::position::fields_on;
use super::super::tests::{cylinder, sphere, square};
use super::super::{FieldBackend, FieldInput, FieldOptions, cross_field, cross_field_on};
use super::*;

/// A device that runs [`reference_update`] on the CPU, one vertex after another, summing the
/// moves in phase order as the CPU sweeps do: the device path with nothing but the seam between
/// it and the CPU field.
#[derive(Default)]
struct Reference {
    state: Vec<P>,
    moved: f64,
}

impl FieldDevice for Reference {
    fn name(&self) -> String {
        "reference".into()
    }

    fn load(&mut self, _level: &DeviceLevel, state: &[P]) -> Result<()> {
        self.state = state.to_vec();
        self.moved = 0.0;
        Ok(())
    }

    fn phase(&mut self, level: &DeviceLevel, phase: usize) -> Result<()> {
        let list = level.phases().get(phase).ok_or_else(|| Error::Failed(format!("no phase {phase}")))?;
        let out: Vec<(P, f64)> = list.iter().map(|&v| reference_update(level, &self.state, v)).collect();
        for (&v, (x, m)) in list.iter().zip(out) {
            self.moved += m;
            self.state[v as usize] = x;
        }
        Ok(())
    }

    fn moved(&mut self) -> Result<f64> {
        Ok(std::mem::take(&mut self.moved))
    }

    fn state(&mut self, _: &DeviceLevel) -> Result<Vec<P>> {
        Ok(self.state.clone())
    }
}

fn input<'a>(points: &'a [P], triangles: &'a [[u32; 3]], curve_edges: &'a [(u32, u32, u32)]) -> FieldInput<'a> {
    FieldInput { points, triangles, curve_edges, corners: &[], nodes: &[] }
}

/// Every level on the device.
fn all_levels() -> FieldOptions {
    FieldOptions { device_min_vertices: 0, ..FieldOptions::default() }
}

#[test]
fn the_device_path_with_the_reference_update_is_the_cpu_field() {
    let (sp, st) = sphere(3);
    let cases = [square(), cylinder(), (sp, st, Vec::new())];
    for (points, tris, curves) in &cases {
        let input = input(points, tris, curves);
        let cpu = cross_field(&input, &FieldOptions::default()).unwrap();
        let on = cross_field_on(&input, &all_levels(), || Ok(Some(Box::new(Reference::default())))).unwrap();
        assert_eq!(on.directions, cpu.directions);
        assert_eq!((on.report.sweeps, on.report.stopped), (cpu.report.sweeps, cpu.report.stopped));
        assert_eq!(on.report.device.as_deref(), Some("reference"));
        // Every level with a free vertex (a coarsest vertex the curves pin has none).
        assert!(on.report.device_levels > 0 && on.report.device_levels <= on.report.levels, "{:?}", on.report);

        let h = 0.3;
        let cpu = super::super::position::fields(&input, &FieldOptions::default(), h).unwrap();
        let on = fields_on(&input, &all_levels(), h, || Ok(Some(Box::new(Reference::default())))).unwrap();
        assert_eq!(on.cross.directions, cpu.cross.directions);
        assert_eq!(on.position.report.sweeps, cpu.position.report.sweeps);
        assert!(on.position.report.device_levels > 0, "{:?}", on.position.report);
        // A pinned point goes back on its line once more in double precision: the same point
        // within rounding.
        for (a, b) in on.position.positions.iter().zip(&cpu.position.positions) {
            assert!(crate::vec3::dist(*a, *b) <= 1e-12 * h, "{a:?} {b:?}");
        }
    }
}

#[test]
fn levels_smaller_than_the_threshold_stay_on_the_cpu() {
    let (points, tris, curves) = square();
    let input = input(&points, &tris, &curves);
    // Above the mesh's size: no level on the device, and the CPU's field.
    let options = FieldOptions { device_min_vertices: points.len() + 1, ..FieldOptions::default() };
    let f = cross_field_on(&input, &options, || Ok(Some(Box::new(Reference::default())))).unwrap();
    assert_eq!(f.report.device_levels, 0);
    assert_eq!(f.directions, cross_field(&input, &FieldOptions::default()).unwrap().directions);
    // At the mesh's size: its own level only.
    let options = FieldOptions { device_min_vertices: points.len(), ..FieldOptions::default() };
    let f = cross_field_on(&input, &options, || Ok(Some(Box::new(Reference::default())))).unwrap();
    assert_eq!(f.report.device_levels, 1);
}

#[test]
fn the_device_backend_without_a_registered_device_is_refused() {
    // The mesh crate's tests register no device.
    let (points, tris, curves) = square();
    let options = FieldOptions { backend: FieldBackend::Device, ..FieldOptions::default() };
    let out = cross_field(&input(&points, &tris, &curves), &options);
    assert!(matches!(&out, Err(Error::Unsupported(m)) if m.contains("backend: \"cpu\"")), "{out:?}");
    let out = super::super::position::fields(&input(&points, &tris, &curves), &options, 0.3);
    assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");
}

/// A device whose sweeps return what a broken driver might: not a number, or too few values.
struct Broken {
    moved: f64,
    short: bool,
    len: usize,
}

impl FieldDevice for Broken {
    fn name(&self) -> String {
        "broken".into()
    }
    fn load(&mut self, _: &DeviceLevel, state: &[P]) -> Result<()> {
        self.len = state.len();
        Ok(())
    }
    fn phase(&mut self, _: &DeviceLevel, _: usize) -> Result<()> {
        Ok(())
    }
    fn moved(&mut self) -> Result<f64> {
        Ok(self.moved)
    }
    fn state(&mut self, _: &DeviceLevel) -> Result<Vec<P>> {
        Ok(vec![[f64::NAN; 3]; if self.short { self.len - 1 } else { self.len }])
    }
}

#[test]
fn a_device_that_returns_nonsense_is_an_error_not_a_field() {
    let (points, tris, curves) = square();
    let input = input(&points, &tris, &curves);
    let cases = [
        (f64::NAN, false, "moves add up"),
        (f64::INFINITY, false, "moves add up"),
        (-1.0, false, "moves add up"),
        (0.0, true, "returned"),
        (0.0, false, "not a number"),
    ];
    for (moved, short, says) in cases {
        let out = cross_field_on(&input, &all_levels(), || Ok(Some(Box::new(Broken { moved, short, len: 0 }))));
        assert!(matches!(&out, Err(Error::Failed(m)) if m.starts_with("broken") && m.contains(says)), "{says}: {out:?}");
    }
}

#[test]
fn a_device_that_cannot_open_is_the_error() {
    let (points, tris, curves) = square();
    let out = cross_field_on(&input(&points, &tris, &curves), &all_levels(), || Err(Error::Invalid("no GPU device".into())));
    assert!(matches!(out, Err(Error::Invalid(_))), "{out:?}");
    // Hostile input is refused before a device opens.
    let bad = [[f64::NAN; 3]; 3];
    let out = cross_field_on(&input(&bad, &[[0, 1, 2]], &[]), &all_levels(), || panic!("opened a device for hostile input"));
    assert!(matches!(out, Err(Error::Invalid(_))), "{out:?}");
}

#[test]
fn a_cancelled_command_stops_the_device_sweeps() {
    let (points, tris) = sphere(2);
    let progress = fieldcraft_model::progress::Progress::new();
    progress.cancel();
    let out = fieldcraft_model::progress::scoped(Some(progress), || {
        cross_field_on(&input(&points, &tris, &[]), &all_levels(), || Ok(Some(Box::new(Reference::default()))))
    });
    assert!(matches!(out, Err(Error::Model(fieldcraft_model::Error::Cancelled))), "{out:?}");
}

/// [`Reference`], cancelling its command on the finest level: while it sums the last sweep's
/// moves, or while it reads the state back.
struct Cancelling {
    inner: Reference,
    progress: std::sync::Arc<fieldcraft_model::progress::Progress>,
    in_state: bool,
    /// The finest level's vertices, and those of the level it holds.
    finest: usize,
    len: usize,
    /// Whether the finest level was read back.
    read: std::rc::Rc<std::cell::Cell<bool>>,
}

impl FieldDevice for Cancelling {
    fn name(&self) -> String {
        "cancelling".into()
    }
    fn load(&mut self, level: &DeviceLevel, state: &[P]) -> Result<()> {
        self.len = state.len();
        self.inner.load(level, state)
    }
    fn phase(&mut self, level: &DeviceLevel, phase: usize) -> Result<()> {
        self.inner.phase(level, phase)
    }
    fn moved(&mut self) -> Result<f64> {
        if self.len == self.finest && !self.in_state {
            self.progress.cancel();
        }
        self.inner.moved()
    }
    fn state(&mut self, level: &DeviceLevel) -> Result<Vec<P>> {
        if self.len == self.finest {
            self.read.set(true);
            if self.in_state {
                self.progress.cancel();
            }
        }
        self.inner.state(level)
    }
}

#[test]
fn a_cancel_around_the_read_back_is_not_a_field() {
    let (points, tris) = sphere(2);
    for in_state in [false, true] {
        let progress = fieldcraft_model::progress::Progress::new();
        let read = std::rc::Rc::new(std::cell::Cell::new(false));
        let device =
            Cancelling { inner: Reference::default(), progress: progress.clone(), in_state, finest: points.len(), len: 0, read: read.clone() };
        // One sweep per level: the cancel comes in the last one, after its check.
        let options = FieldOptions { max_sweeps: 1, ..all_levels() };
        let out = fieldcraft_model::progress::scoped(Some(progress), || {
            cross_field_on(&input(&points, &tris, &[]), &options, || Ok(Some(Box::new(device))))
        });
        assert!(matches!(out, Err(Error::Model(fieldcraft_model::Error::Cancelled))), "{out:?}");
        assert_eq!(read.get(), in_state, "a cancelled sweep's state is not read back");
    }
}

/// A device no level may be loaded on.
struct Unloaded;

impl FieldDevice for Unloaded {
    fn name(&self) -> String {
        "unloaded".into()
    }
    fn load(&mut self, _: &DeviceLevel, _: &[P]) -> Result<()> {
        panic!("loaded a level for a cancelled command")
    }
    fn phase(&mut self, _: &DeviceLevel, _: usize) -> Result<()> {
        Ok(())
    }
    fn moved(&mut self) -> Result<f64> {
        Ok(0.0)
    }
    fn state(&mut self, _: &DeviceLevel) -> Result<Vec<P>> {
        Ok(Vec::new())
    }
}

#[test]
fn a_cancel_while_the_device_opens_loads_no_level() {
    let (points, tris) = sphere(2);
    let progress = fieldcraft_model::progress::Progress::new();
    let out = fieldcraft_model::progress::scoped(Some(progress.clone()), || {
        cross_field_on(&input(&points, &tris, &[]), &all_levels(), || {
            progress.cancel();
            Ok(Some(Box::new(Unloaded)))
        })
    });
    assert!(matches!(out, Err(Error::Model(fieldcraft_model::Error::Cancelled))), "{out:?}");
}
