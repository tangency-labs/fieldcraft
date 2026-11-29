// The frozen rectangular cavity: its sides, its six lowest k² on `[4, 2, 3]` cells at orders 1
// and 2, and their error against the closed form. Included by `crates/solver/tests/cavity.rs`,
// which freezes them, and by the engine's test of the cavity commands, so both follow a refreeze.

/// The cavity's sides along x, y and z (metres).
pub const SIDES: [f64; 3] = [1.0, 0.5, 0.75];

/// The closed form's k² of an empty box, ascending, each as often as its multiplicity.
pub fn resonances(sides: [f64; 3], count: usize) -> Vec<f64> {
    let mut out = Vec::new();
    for m in 0..6usize {
        for n in 0..6usize {
            for l in 0..6usize {
                let zeros = [m, n, l].iter().filter(|i| **i == 0).count();
                if zeros > 1 {
                    continue;
                }
                let k2: f64 = [m, n, l].iter().zip(sides).map(|(i, s)| {
                    let k = *i as f64 * std::f64::consts::PI / s;
                    k * k
                }).sum();
                out.extend(std::iter::repeat_n(k2, if zeros == 0 { 2 } else { 1 }));
            }
        }
    }
    out.sort_by(f64::total_cmp);
    out.truncate(count);
    out
}

/// The largest relative error against the closed form of the frozen k² of [`SIDES`] on its
/// `[4, 2, 3]` mesh at `order` (5.5 % at order 1, 0.81 % at order 2). The error of a mode falls
/// with (k h)^2k, so on that mesh a mode no higher than the sixth, of a cavity whose cells are no
/// larger, is that close to its closed form: the bound of the cavity tests on that mesh.
pub fn mesh_error(order: u8) -> f64 {
    let exact = resonances(SIDES, 6);
    let frozen = FROZEN[usize::from(order - 1)];
    frozen.iter().zip(&exact).map(|(k, e)| ((k - e) / e).abs()).fold(0.0, f64::max)
}

/// The six lowest k² of [`SIDES`] on its mesh of `[4, 2, 3]` cells, at orders 1 and 2: our
/// result, frozen once it matched the closed form (largest errors 5.5 % and 0.81 %, falling at
/// the rates of `the_eigenvalue_error_falls_as_h_to_twice_the_degree`). A change that moves one is
/// a change to the elements or the eigen solver, and must refreeze it on purpose.
pub const FROZEN: [[f64; 6]; 2] = [
    [27.028759694956854, 46.74075182797379, 53.8648364667258, 55.203004064064295, 65.66686752107692, 67.22310359797497],
    [27.451712295502478, 49.48044527307019, 57.28320538214481, 57.292894461233175, 67.36601280397865, 67.43677661134991],
];
