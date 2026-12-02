//! The integrals of one cell: stiffness and body load over its material, and loads and
//! supports over the pieces of the surface it owns.
//!
//! # Stiffness
//! For an isotropic material with Lamé constants λ and μ, the stiffness block of two modes a, b
//! (components i, j) is
//! K = λ G[i][j] + μ G[j][i] + μ δᵢⱼ tr G, with G[i][j] = ∫ ∂ᵢNₐ ∂ⱼN_b dV,
//! so only the nine numbers G of a mode pair are needed. They are not summed point by point:
//! the quadrature points are summed into the Legendre moments of the cell's material, and G
//! follows from the moments one axis at a time ([`crate::moments`]). Points outside the part
//! are summed apart: the cell matrix is the stiffness of the part plus the fictitious stiffness
//! of the rest of the cell.
//!
//! # Supports: Nitsche's method
//! Shape functions do not vanish on the surface of the part, so a prescribed displacement cannot
//! be set on unknowns. It is imposed weakly instead (J. Nitsche, *Über ein Variationsprinzip zur
//! Lösung von Dirichlet-Problemen bei Verwendung von Teilräumen, die keinen Randbedingungen
//! unterworfen sind*, Abh. Math. Sem. Univ. Hamburg 36(1):9–15, 1971; for finite cells, M. Ruess,
//! D. Schillinger, Y. Bazilevs, V. Varduhn, E. Rank, *Weakly enforced essential boundary
//! conditions for NURBS-embedded and trimmed NURBS geometries on the basis of the finite cell
//! method*, Int. J. Numer. Meth. Engng 95(10):811–846, 2013). With t(u) = σ(u) n the traction of
//! a displacement field on the surface Γ and g the prescribed value, for the fixed components i
//! only:
//!
//! a(u, v) = ∫ ε(v) : C : ε(u) dV − ∫ tᵢ(u) vᵢ dΓ − ∫ tᵢ(v) uᵢ dΓ + β ∫ uᵢ vᵢ dΓ,
//! l(v) = (loads) − ∫ tᵢ(v) gᵢ dΓ + β ∫ vᵢ gᵢ dΓ.
//!
//! The first surface term is what integration by parts leaves on Γ, the second makes the form
//! symmetric and the third makes it positive. All three vanish for the exact solution, so the
//! method is consistent for any β.
//!
//! **The parameter β is computed, not chosen.** Young's inequality gives, for any v on a cell,
//! 2 ∫ tᵢ(v) vᵢ ≤ (1/β) ∫ tᵢ(v) tᵢ(v) + β ∫ vᵢ vᵢ, so a(v, v) ≥ (1 − Λ/β) ∫ ε : C : ε with Λ the
//! largest eigenvalue of H x = Λ V x, H the matrix of ∫ tᵢ(u) tᵢ(v) dΓ over the cell's supported
//! pieces and V the cell's stiffness. Every β > Λ keeps the form positive; β = 2Λ, the value of
//! A. Embar, J. Dolbow, I. Harari, *Imposing Dirichlet boundary conditions with Nitsche's method
//! and spline-based finite elements*, Int. J. Numer. Meth. Engng 83(7):877–898, 2010, leaves half
//! of the stiffness. V is singular on the six rigid motions of the cell, where H vanishes too;
//! they are shifted away before V is factored, which does not change Λ.
//!
//! **Held across a face only.** Where another body holds a piece and the two slide on each
//! other ([`Grip::Sliding`]), one component is held, the one along the normal: tₙ(u) = n · σ(u) n
//! and uₙ = u · n take the places of tᵢ and uᵢ in the form ([`across_coefficients`]), and β
//! follows from them as above.
//!
//! **The stress on a supported face** is evaluated like anywhere else, from the cell's
//! polynomial. The traction the support exerts, tᵢ(u) − β (uᵢ − gᵢ) on the fixed components, is
//! what [`reaction`] integrates, and it balances the loads exactly. Correcting the stress at a
//! point of a supported face with it (adding d ⊗ n + n ⊗ d − (d · n) n ⊗ n for
//! dᵢ = −β (uᵢ − gᵢ)) was measured on Lamé's cylinder, Kirsch's plate and NAFEMS LE1 and is not
//! done: on coarse grids it turns errors of 3–18 % into 0.2–3.5 %, but where a supported face
//! ends it leaves 1–2.5 % that do not fall as the grid or the degree is refined, while the
//! stress of the polynomial converges (to 0.15 % on LE1). β is computed cell by cell and grows
//! without bound in a cell that holds a sliver of the face (F. de Prenter, C. Lehrenfeld,
//! A. Massing, *A note on the stability parameter in Nitsche's method for unfitted boundary
//! value problems*, Comput. Math. Appl. 75(12):4322–4336, 2018), and β (u − g) with it.
//!
//! # Surface quadrature
//! A piece is a flat triangle, integrated with a Gauss rule on the square collapsed onto it
//! (M. G. Duffy, *Quadrature over a pyramid or cube of integrands with a singularity at a
//! vertex*, SIAM J. Numer. Anal. 19(6):1260–1262, 1982): the point at (s, t) ∈ [0, 1]² is
//! (1 − s) A + s ((1 − t) B + t C) with weight 2 · area · s. The points of the pieces of one
//! face that share a normal are summed into Legendre moments like the volume's, and the support
//! matrices follow from the integrals of Nₐ N_b, ∂_c Nₐ N_b and ∂_c Nₐ ∂_d N_b of each mode pair
//! over them. A piece that slides on a curved surface has a normal of its own at every point
//! and is the exception: its terms are summed point by point ([`across_surface`]).

use std::collections::BTreeMap;

use crate::dense::{self, Estimate};
use crate::gauss::gauss_legendre;
use crate::grid::{Piece, QuadPoint, cross, dot, sub, unit};
use crate::legendre::shape;
use crate::moments::{self, Moments, SLOPE_SLOPE, SLOPE_VALUE, Scratch, Tables, VALUE_SLOPE, VALUE_VALUE};

/// Lamé's constants.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Lame {
    pub lambda: f64,
    pub mu: f64,
}

/// What a face of the part carries.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct Face {
    /// The displacement components that are prescribed.
    pub fixed: [bool; 3],
    /// Their values.
    pub value: [f64; 3],
    /// A traction (force per area), in the global axes.
    pub traction: [f64; 3],
    /// A pressure, pushing against the outward normal.
    pub pressure: f64,
}

impl Face {
    pub fn supported(&self) -> bool {
        self.fixed.iter().any(|f| *f)
    }

    pub fn loaded(&self) -> bool {
        self.pressure != 0.0 || self.traction.iter().any(|t| *t != 0.0)
    }
}

/// How two bodies hold each other where faces of theirs touch ([`crate::Bond`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub enum Grip {
    /// The two move together.
    Bonded,
    /// The two keep touching and slide along each other without friction: only the component
    /// of the displacement across the face is the same on both, and they pull and push on each
    /// other only across it.
    Sliding,
}

/// The curved surface a face lies on, where the triangles of the face only approximate it. A
/// face that slides on another body holds across itself, along its normal, and the triangles
/// of a round face have normals that a round face has not: a pin held across every facet of
/// its hole cannot turn in it. With the surface named, the normal at a point of a triangle is
/// the surface's there. Points and lengths are in the unit of the body's surface. Nothing
/// checks that the face lies on the surface it is named with.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Curved {
    /// The cylinder about the line through `origin` along `axis`.
    Cylinder {
        origin: [f64; 3],
        axis: [f64; 3],
    },
    Sphere {
        centre: [f64; 3],
    },
    /// The cone with this apex about `axis` (which points into the cone), opening by
    /// `half_angle` (radians) to each side of it.
    Cone {
        apex: [f64; 3],
        axis: [f64; 3],
        half_angle: f64,
    },
    /// The torus whose ring, of the radius `major`, lies about `axis` around `centre`.
    Torus {
        centre: [f64; 3],
        axis: [f64; 3],
        major: f64,
    },
}

impl Curved {
    /// The surface with its axis a unit vector, or what is wrong with its numbers: one that is
    /// none, an axis without a direction, a cone that opens by no angle between nothing and a
    /// right angle, a ring without a radius.
    pub(crate) fn checked(self) -> std::result::Result<Self, &'static str> {
        let place = |point: [f64; 3]| if point.iter().all(|c| c.is_finite()) { Ok(point) } else { Err("a point of it is no number") };
        let direction = |axis: [f64; 3]| unit(axis).ok_or("its axis has no direction");
        Ok(match self {
            Curved::Cylinder { origin, axis } => Curved::Cylinder { origin: place(origin)?, axis: direction(axis)? },
            Curved::Sphere { centre } => Curved::Sphere { centre: place(centre)? },
            Curved::Cone { apex, axis, half_angle } => {
                if !(half_angle > 0.0 && half_angle < std::f64::consts::FRAC_PI_2) {
                    return Err("its half angle is not between nothing and a right angle");
                }
                Curved::Cone { apex: place(apex)?, axis: direction(axis)?, half_angle }
            }
            Curved::Torus { centre, axis, major } => {
                if !(major > 0.0 && major.is_finite()) {
                    return Err("the radius of its ring is no positive length");
                }
                Curved::Torus { centre: place(centre)?, axis: direction(axis)?, major }
            }
        })
    }

    /// The unit normal of the surface at the point of it nearest to `x`, on the side `facet`
    /// points to (the normal of the triangle `x` is on); `facet` itself where the surface has
    /// no normal (on its axis, at a sphere's centre, on a torus's ring) or is given by numbers
    /// that are none, or so large that their squares are.
    pub(crate) fn normal(&self, x: [f64; 3], facet: [f64; 3]) -> [f64; 3] {
        // The unit vector from the line through `from` along `axis` out to `x`, and the axis.
        let radial = |from: [f64; 3], axis: [f64; 3]| {
            let axis = unit(axis)?;
            let to = sub(x, from);
            let along = dot(to, axis);
            Some((unit([0, 1, 2].map(|i| to[i] - along * axis[i]))?, axis))
        };
        let normal = match *self {
            Curved::Cylinder { origin, axis } => radial(origin, axis).map(|(out, _)| out),
            Curved::Sphere { centre } => unit(sub(x, centre)),
            // Out of the cone: the radial direction turned towards the apex by the half angle.
            Curved::Cone { apex, axis, half_angle } => {
                let (cos, sin) = (libm::cos(half_angle), libm::sin(half_angle));
                radial(apex, axis).and_then(|(out, axis)| unit([0, 1, 2].map(|i| cos * out[i] - sin * axis[i])))
            }
            // From the nearest point of the ring.
            Curved::Torus { centre, axis, major } => {
                radial(centre, axis).and_then(|(out, _)| unit([0, 1, 2].map(|i| x[i] - centre[i] - major * out[i])))
            }
        };
        normal.map_or(facet, |normal| if dot(normal, facet) < 0.0 { normal.map(|c| -c) } else { normal })
    }
}

/// How another body holds a part of a piece.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Way {
    /// In every component: the two are bonded.
    Whole,
    /// Across the piece's own plane: the two slide on each other.
    Across,
    /// Across the curved surface that the piece's face, or the face it slides on, is named
    /// with ([`crate::Part::curved`]): the two slide, and the piece has a normal of its own at
    /// every point. `points` is the number of points along each direction of the rule that
    /// all of the piece's terms are integrated by, in this body's cell and between the two
    /// bodies: 3p + 1 for the higher of the two bodies' degrees, which is exact for every
    /// product of two functions of either ([`piece_rule`]). One rule, so that the penalty of
    /// the two bodies' displacements apart is one square.
    AcrossSurface { surface: Curved, points: usize },
}

impl Way {
    /// How the two hold each other where the piece is held one way all over; nothing where it
    /// has a normal of its own at every point.
    fn flat(&self) -> Option<Grip> {
        match self {
            Way::Whole => Some(Grip::Bonded),
            Way::Across => Some(Grip::Sliding),
            Way::AcrossSurface { .. } => None,
        }
    }
}

/// A part of a cell's piece of surface where another body holds it, and how.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Hold {
    pub piece: Piece,
    pub way: Way,
}

/// The surface of the part as the cells see it.
pub(crate) struct Surface<'a> {
    /// The outward unit normal of each surface triangle.
    pub normals: &'a [[f64; 3]],
    /// The face of each surface triangle.
    pub tags: &'a [u32],
    pub faces: &'a BTreeMap<u32, Face>,
}

impl Surface<'_> {
    /// The face a piece belongs to, when it carries anything, with the piece's normal.
    fn face(&self, piece: &Piece) -> Option<(u32, &Face, [f64; 3])> {
        let tag = self.tags.get(piece.triangle as usize).copied()?;
        let normal = self.normals.get(piece.triangle as usize).copied()?;
        self.faces.get(&tag).map(|face| (tag, face, normal))
    }

    /// The face of a piece that is supported or loaded.
    pub fn carrying(&self, piece: &Piece) -> Option<u32> {
        self.face(piece).filter(|(_, face, _)| face.supported() || face.loaded()).map(|(tag, _, _)| tag)
    }

    /// Whether any of the pieces is supported.
    pub fn supports(&self, pieces: &[Piece]) -> bool {
        pieces.iter().any(|piece| self.face(piece).is_some_and(|(_, face, _)| face.supported()))
    }
}

/// The shape functions of a cell: the modes it carries of the tensor product of degree `p`
/// ([`crate::space::local_modes`]) and the tables of their products.
#[derive(Debug, Clone)]
pub(crate) struct Shapes {
    pub p: usize,
    /// The index along each axis of every mode.
    pub modes: Vec<[u8; 3]>,
    pub tables: Tables,
    /// The modes of the cell's eight vertices, the vertex at the upper end of axis d having bit
    /// d set.
    vertices: [usize; 8],
}

impl Shapes {
    /// `None` when `modes` lacks a vertex mode or names a function of a higher degree.
    pub fn new(p: usize, modes: Vec<[u8; 3]>) -> Option<Shapes> {
        if modes.iter().flatten().any(|index| usize::from(*index) > p) {
            return None;
        }
        let mut vertices = [0; 8];
        for (corner, vertex) in vertices.iter_mut().enumerate() {
            let bits = [(corner & 1) as u8, ((corner >> 1) & 1) as u8, ((corner >> 2) & 1) as u8];
            *vertex = modes.iter().position(|mode| *mode == bits)?;
        }
        Some(Shapes { p, modes, tables: Tables::new(p), vertices })
    }

    /// Modes of a cell.
    pub fn len(&self) -> usize {
        self.modes.len()
    }

    /// The mode of a vertex of the cell (bit d of `corner`: the upper end of axis d).
    pub fn vertex(&self, corner: usize) -> usize {
        self.vertices[corner % 8]
    }
}

/// The values and physical gradients of a cell's modes at natural coordinates `xi`; `scale` is
/// 2 / (cell size), the derivative of the natural coordinate.
pub(crate) fn eval(shapes: &Shapes, xi: [f64; 3], scale: f64, values: &mut [f64], gradients: &mut [[f64; 3]]) {
    let p = shapes.p;
    let (sx, sy, sz) = (shape(p, xi[0]), shape(p, xi[1]), shape(p, xi[2]));
    for ((mode, value), gradient) in shapes.modes.iter().zip(values.iter_mut()).zip(gradients.iter_mut()) {
        let [a, b, c] = mode.map(usize::from);
        *value = sx.n[a] * sy.n[b] * sz.n[c];
        *gradient = [scale * sx.d[a] * sy.n[b] * sz.n[c], scale * sx.n[a] * sy.d[b] * sz.n[c], scale * sx.n[a] * sy.n[b] * sz.d[c]];
    }
}

/// The Legendre moments of a cell's quadrature points ([`crate::moments`]), in natural
/// coordinates: those of the points inside the part and those of the points outside it.
pub(crate) struct Volume {
    pub inside: Moments,
    pub outside: Moments,
}

impl Volume {
    pub fn new(shapes: &Shapes) -> Volume {
        Volume { inside: Moments::new(&shapes.tables), outside: Moments::new(&shapes.tables) }
    }

    /// Add a quadrature point.
    pub fn add(&mut self, point: &QuadPoint) {
        if point.inside { self.inside.add(point.xi, point.weight) } else { self.outside.add(point.xi, point.weight) }
    }
}

/// Sum the quadrature points of a cell.
pub(crate) fn integrate(shapes: &Shapes, points: &[QuadPoint]) -> Volume {
    let mut volume = Volume::new(shapes);
    for point in points {
        volume.add(point);
    }
    volume
}

/// Which derivative the two factors carry along each axis, for ∂ᵢNₐ ∂ⱼN_b.
fn gradient_kinds(i: usize, j: usize) -> [usize; 3] {
    [0, 1, 2].map(|axis| match (i == axis, j == axis) {
        (false, false) => VALUE_VALUE,
        (false, true) => VALUE_SLOPE,
        (true, false) => SLOPE_VALUE,
        (true, true) => SLOPE_SLOPE,
    })
}

/// G[i][j] = ∫ ∂ᵢNₐ ∂ⱼN_b of every mode pair a ≤ b over the points of `moments`, in natural
/// coordinates, at `(a m + b) 9 + 3 i + j`.
fn gradient_products(shapes: &Shapes, moments: &Moments, scratch: &mut Scratch) -> Vec<f64> {
    let m = shapes.len();
    let mut g = vec![0.0; m * m * 9];
    for i in 0..3 {
        for j in 0..3 {
            moments::pairs(&shapes.tables, moments, &shapes.modes, gradient_kinds(i, j), true, &mut g, 9, 3 * i + j, scratch);
        }
    }
    g
}

/// The stiffness matrix (3m × 3m, row-major, mode by mode with its three components) of a cell
/// of size `h` whose material has the `moments`.
pub(crate) fn stiffness(shapes: &Shapes, h: f64, moments: &Moments, lame: &Lame, scratch: &mut Scratch) -> Vec<f64> {
    let m = shapes.len();
    let n = 3 * m;
    let g = gradient_products(shapes, moments, scratch);
    // The Jacobian h³/8 and two derivatives of the natural coordinates, 2/h each.
    let (lambda, mu) = (0.5 * h * lame.lambda, 0.5 * h * lame.mu);
    let mut k = vec![0.0; n * n];
    for a in 0..m {
        for b in a..m {
            let at = (a * m + b) * 9;
            // A mode with itself: G is symmetric but for rounding.
            let entry = |i: usize, j: usize| if a == b { 0.5 * (g[at + 3 * i + j] + g[at + 3 * j + i]) } else { g[at + 3 * i + j] };
            let trace = entry(0, 0) + entry(1, 1) + entry(2, 2);
            for i in 0..3 {
                for j in 0..3 {
                    let mut value = lambda * entry(i, j) + mu * entry(j, i);
                    if i == j {
                        value += mu * trace;
                    }
                    k[(3 * a + i) * n + 3 * b + j] = value;
                    k[(3 * b + j) * n + 3 * a + i] = value;
                }
            }
        }
    }
    k
}

/// ∫ Nₐ dV of every mode over the material of a cell of size `h`.
pub(crate) fn body(shapes: &Shapes, h: f64, moments: &Moments, scratch: &mut Scratch) -> Vec<f64> {
    let jacobian = 0.125 * h * h * h;
    let mut integrals = moments::singles(&shapes.tables, moments, &shapes.modes, None, scratch);
    integrals.iter_mut().for_each(|x| *x *= jacobian);
    integrals
}

/// The Gauss rule of a piece of surface at degree `p`, taken along each of its two directions
/// ([`piece_points`]): 3p + 1 points. The moments of a piece are integrals of a product of
/// three Legendre polynomials, one along each axis, of a degree up to 2p each. On a piece
/// inclined to all three axes each of them is a polynomial of that degree in the piece's own
/// coordinates, so the product has the degree 6p, and the area element of the collapsed
/// direction adds one: a rule of n points is exact to the degree 2n − 1, and 3p + 1 is the
/// fewest that reach 6p + 1. (A piece in a grid plane would need 2p + 1 only.)
pub(crate) fn piece_rule(p: usize) -> Vec<(f64, f64)> {
    gauss_legendre(3 * p + 1)
}

/// Visit the quadrature points of a flat triangle, `rule` along each of its two directions (the
/// square collapsed onto the triangle at its first corner): the point and its weight (an area).
pub(crate) fn triangle_points(corners: &[[f64; 3]; 3], rule: &[(f64, f64)], mut visit: impl FnMut([f64; 3], f64)) {
    let [a, b, c] = *corners;
    let doubled = cross(sub(b, a), sub(c, a));
    let doubled = dot(doubled, doubled).sqrt();
    for (gs, ws) in rule {
        let s = 0.5 * (gs + 1.0);
        for (gt, wt) in rule {
            let t = 0.5 * (gt + 1.0);
            let x = [0, 1, 2].map(|i| (1.0 - s) * a[i] + s * ((1.0 - t) * b[i] + t * c[i]));
            visit(x, 0.25 * ws * wt * doubled * s);
        }
    }
}

/// Visit the quadrature points of a flat piece: the point's natural coordinates in the cell at
/// `lo` of size `h`, and its weight (an area).
fn piece_points(piece: &Piece, lo: [f64; 3], h: f64, rule: &[(f64, f64)], mut visit: impl FnMut([f64; 3], f64)) {
    triangle_points(&piece.corners, rule, |x, weight| visit(natural(x, lo, h), weight));
}

/// The natural coordinates of the point `x` in the cell at `lo` of size `h`.
pub(crate) fn natural(x: [f64; 3], lo: [f64; 3], h: f64) -> [f64; 3] {
    [0, 1, 2].map(|i| 2.0 * (x[i] - lo[i]) / h - 1.0)
}

/// The traction coefficients of a surface with normal `n`: component i of the traction of a
/// displacement with the gradient ∂u_k/∂x_c is Σ C[i][k][c] ∂u_k/∂x_c, with
/// C[i][k][c] = λ nᵢ δ_kc + μ n_k δᵢc + μ δᵢ_k n_c, zero where component i is not fixed.
pub(crate) fn traction_coefficients(n: [f64; 3], fixed: [bool; 3], lame: &Lame) -> [[[f64; 3]; 3]; 3] {
    let mut c = [[[0.0; 3]; 3]; 3];
    for i in 0..3 {
        if !fixed[i] {
            continue;
        }
        for k in 0..3 {
            c[i][k][k] += lame.lambda * n[i];
            c[i][k][i] += lame.mu * n[k];
        }
        for along in 0..3 {
            c[i][i][along] += lame.mu * n[along];
        }
    }
    c
}

/// The traction along the unit normal `n` of a displacement that has the gradient `d` in its
/// component k, for each k: n · σ n = λ d_k + 2μ n_k (n · d). [`across_coefficients`] has its
/// coefficients, times the normal.
pub(crate) fn across_traction(d: [f64; 3], n: [f64; 3], lame: &Lame) -> [f64; 3] {
    let slope = dot(d, n);
    [0, 1, 2].map(|k| lame.lambda * d[k] + 2.0 * lame.mu * n[k] * slope)
}

/// The traction coefficients of a surface with the unit normal `n` that is held across itself
/// only ([`Grip::Sliding`]): what is held of the traction is its part along the normal,
/// n (n · σ n), and component i of that is Σ C[i][k][c] ∂u_k/∂x_c with
/// C[i][k][c] = nᵢ (λ δ_kc + 2μ n_k n_c), the normal's components of
/// [`traction_coefficients`] summed with the normal.
pub(crate) fn across_coefficients(n: [f64; 3], lame: &Lame) -> [[[f64; 3]; 3]; 3] {
    let mut c = [[[0.0; 3]; 3]; 3];
    for i in 0..3 {
        for k in 0..3 {
            for along in 0..3 {
                let same = if k == along { lame.lambda } else { 0.0 };
                c[i][k][along] = n[i] * (same + 2.0 * lame.mu * n[k] * n[along]);
            }
        }
    }
    c
}

/// The traction components i of each displacement component k of a mode with gradient `d` on a
/// surface with normal `n`: tᵢ = λ nᵢ d_k + μ n_k dᵢ + μ δᵢ_k (d · n), zero where component i is
/// not fixed.
fn tractions(d: [f64; 3], n: [f64; 3], fixed: [bool; 3], lame: &Lame) -> [[f64; 3]; 3] {
    let along = dot(d, n);
    let mut t = [[0.0; 3]; 3];
    for i in 0..3 {
        if !fixed[i] {
            continue;
        }
        for k in 0..3 {
            t[i][k] = lame.lambda * n[i] * d[k] + lame.mu * n[k] * d[i];
        }
        t[i][i] += lame.mu * along;
    }
    t
}

/// The surface integrals of a cell.
pub(crate) struct Boundary {
    /// The load vector of the pressures and tractions.
    pub load: Vec<f64>,
    /// The Nitsche terms without β: −∫ tᵢ(u) vᵢ − ∫ tᵢ(v) uᵢ (3m × 3m) and −∫ tᵢ(v) gᵢ.
    pub consistency: Vec<f64>,
    pub consistency_load: Vec<f64>,
    /// The terms β multiplies: ∫ uᵢ vᵢ and ∫ vᵢ gᵢ.
    pub penalty: Vec<f64>,
    pub penalty_load: Vec<f64>,
    /// H: ∫ tᵢ(u) tᵢ(v).
    pub traction: Vec<f64>,
}

/// The pieces of one face that share a normal, or the pieces another body holds one way that
/// share one, of whatever face: every surface integral over them has the same coefficients, so
/// their quadrature points are summed into one set of moments.
struct Flat {
    normal: [f64; 3],
    face: Face,
    /// The group's pieces, as indices into the cell's, in the cell's order; or into the pieces
    /// that are held by another body, when the group is of those.
    pieces: Vec<usize>,
    /// How another body holds the group's pieces, when it is of those.
    held: Option<Grip>,
}

impl Flat {
    /// The moments of the group's pieces, summed in their order: `pieces` are the cell's, and
    /// `held` those another body holds. They are built when the group is integrated, so one
    /// group's moments are held at a time.
    fn moments(&self, shapes: &Shapes, lo: [f64; 3], h: f64, pieces: &[Piece], held: &[Hold], rule: &[(f64, f64)]) -> Moments {
        let mut moments = Moments::new(&shapes.tables);
        for at in &self.pieces {
            let piece = if self.held.is_some() { held.get(*at).map(|held| &held.piece) } else { pieces.get(*at) };
            if let Some(piece) = piece {
                piece_points(piece, lo, h, rule, |xi, w| moments.add(xi, w));
            }
        }
        moments
    }
}

/// The flat groups of the pieces that carry something, in the order the pieces name them, and
/// then those of the pieces `held` by another body, with nothing prescribed: every component
/// of the displacement where the two are bonded, and the one across the face where they slide.
/// The pieces that slide on a curved surface have a normal at every point and are in no group
/// ([`across_surface`]).
fn flats(pieces: &[Piece], held: &[Hold], surface: &Surface) -> Vec<Flat> {
    let mut groups: Vec<Flat> = Vec::new();
    // A group by its face and the bits of its normal.
    let mut found: BTreeMap<(u32, [u64; 3]), usize> = BTreeMap::new();
    for (at, piece) in pieces.iter().enumerate() {
        let Some((tag, face, normal)) = surface.face(piece) else { continue };
        let group = *found.entry((tag, normal.map(f64::to_bits))).or_insert_with(|| {
            groups.push(Flat { normal, face: *face, pieces: Vec::new(), held: None });
            groups.len() - 1
        });
        if let Some(group) = groups.get_mut(group) {
            group.pieces.push(at);
        }
    }
    let mut found: BTreeMap<(Grip, [u64; 3]), usize> = BTreeMap::new();
    for (at, part) in held.iter().enumerate() {
        let (Some(grip), Some(normal)) = (part.way.flat(), surface.normals.get(part.piece.triangle as usize).copied()) else { continue };
        let group = *found.entry((grip, normal.map(f64::to_bits))).or_insert_with(|| {
            groups.push(Flat { normal, face: Face { fixed: [true; 3], ..Face::default() }, pieces: Vec::new(), held: Some(grip) });
            groups.len() - 1
        });
        if let Some(group) = groups.get_mut(group) {
            group.pieces.push(at);
        }
    }
    groups
}

/// Integrate the loads and supports of the pieces a cell owns, with `rule` along each direction
/// of a piece ([`piece_rule`]), and what holds the pieces `held`: parts of the cell's pieces
/// where another body holds the displacement to its own ([`crate::bonds`]). Where the two are
/// bonded that is a support of every component with nothing prescribed, as far as this cell's
/// own functions go; where they slide it is such a support of the one component across the
/// face, its traction the part of the traction along the normal ([`across_coefficients`]).
/// The support matrices are empty when none of the pieces is supported and none is held.
#[allow(clippy::too_many_arguments)]
pub(crate) fn boundary(
    shapes: &Shapes,
    lo: [f64; 3],
    h: f64,
    pieces: &[Piece],
    held: &[Hold],
    surface: &Surface,
    lame: &Lame,
    rule: &[(f64, f64)],
    scratch: &mut Scratch,
) -> Boundary {
    let m = shapes.len();
    let n = 3 * m;
    let size = if surface.supports(pieces) || !held.is_empty() { n * n } else { 0 };
    let mut out = Boundary {
        load: vec![0.0; n],
        consistency: vec![0.0; size],
        consistency_load: vec![0.0; n],
        penalty: vec![0.0; size],
        penalty_load: vec![0.0; n],
        traction: vec![0.0; size],
    };
    let scale = 2.0 / h;
    let tables = &shapes.tables;
    // Of each mode pair: ∫ Nₐ N_b, ∫ ∂_c Nₐ N_b and ∫ ∂_c Nₐ ∂_d N_b over a group.
    let (mut values, mut slopes, mut gradients) = (vec![0.0; size / 9], vec![0.0; size / 3], vec![0.0; size]);
    for group in flats(pieces, held, surface) {
        let (face, normal) = (&group.face, group.normal);
        let group_moments = group.moments(shapes, lo, h, pieces, held, rule);
        if group_moments.is_zero() {
            continue;
        }
        let integrals = moments::singles(tables, &group_moments, &shapes.modes, None, scratch);
        if face.loaded() {
            for a in 0..m {
                for k in 0..3 {
                    out.load[3 * a + k] += integrals[a] * (face.traction[k] - face.pressure * normal[k]);
                }
            }
        }
        if !face.supported() || size == 0 {
            continue;
        }
        let across = group.held == Some(Grip::Sliding);
        let c = if across { across_coefficients(normal, lame) } else { traction_coefficients(normal, face.fixed, lame) };
        let g = face.value;
        // The loads of the prescribed values: −∫ tᵢ(v) gᵢ and ∫ vᵢ gᵢ.
        for along in 0..3 {
            let slope = moments::singles(tables, &group_moments, &shapes.modes, Some(along), scratch);
            for a in 0..m {
                for k in 0..3 {
                    out.consistency_load[3 * a + k] -= scale * slope[a] * (c[0][k][along] * g[0] + c[1][k][along] * g[1] + c[2][k][along] * g[2]);
                }
            }
        }
        for a in 0..m {
            for k in 0..3 {
                if face.fixed[k] {
                    out.penalty_load[3 * a + k] += integrals[a] * g[k];
                }
            }
        }
        // The matrices.
        moments::pairs(tables, &group_moments, &shapes.modes, [VALUE_VALUE; 3], true, &mut values, 1, 0, scratch);
        for along in 0..3 {
            let mut kinds = [VALUE_VALUE; 3];
            kinds[along] = SLOPE_VALUE;
            moments::pairs(tables, &group_moments, &shapes.modes, kinds, false, &mut slopes, 3, along, scratch);
            for other in 0..3 {
                moments::pairs(
                    tables,
                    &group_moments,
                    &shapes.modes,
                    gradient_kinds(along, other),
                    true,
                    &mut gradients,
                    9,
                    3 * along + other,
                    scratch,
                );
            }
        }
        // H of two displacement components k, l from the gradient products c, d:
        // Σᵢ C[i][k][c] C[i][l][d].
        let mut weights = [[[[0.0; 3]; 3]; 3]; 3];
        for k in 0..3 {
            for l in 0..3 {
                for along in 0..3 {
                    for other in 0..3 {
                        weights[k][l][along][other] =
                            scale * scale * (c[0][k][along] * c[0][l][other] + c[1][k][along] * c[1][l][other] + c[2][k][along] * c[2][l][other]);
                    }
                }
            }
        }
        for a in 0..m {
            for b in a..m {
                let (ab, ba) = (a * m + b, b * m + a);
                let mut products = [[0.0; 3]; 3];
                for along in 0..3 {
                    for other in 0..3 {
                        // A mode with itself: symmetric but for rounding.
                        products[along][other] = if a == b {
                            0.5 * (gradients[ab * 9 + 3 * along + other] + gradients[ab * 9 + 3 * other + along])
                        } else {
                            gradients[ab * 9 + 3 * along + other]
                        };
                    }
                }
                for k in 0..3 {
                    for l in 0..3 {
                        let (upper, lower) = ((3 * a + k) * n + 3 * b + l, (3 * b + l) * n + 3 * a + k);
                        let mut traction = 0.0;
                        let mut consistency = 0.0;
                        for along in 0..3 {
                            for other in 0..3 {
                                traction += weights[k][l][along][other] * products[along][other];
                            }
                            // t_l of mode a's component k against N_b, and t_k of mode b's
                            // component l against Nₐ.
                            consistency += c[l][k][along] * slopes[ab * 3 + along] + c[k][l][along] * slopes[ba * 3 + along];
                        }
                        let consistency = scale * consistency;
                        // What is held of the displacement: its fixed components, or the one
                        // across the face.
                        let penalty = if across {
                            normal[k] * normal[l] * values[ab]
                        } else if k == l && face.fixed[k] {
                            values[ab]
                        } else {
                            0.0
                        };
                        out.traction[upper] += traction;
                        out.consistency[upper] -= consistency;
                        out.penalty[upper] += penalty;
                        if a != b {
                            out.traction[lower] += traction;
                            out.consistency[lower] -= consistency;
                            out.penalty[lower] += penalty;
                        }
                    }
                }
            }
        }
    }
    across_surface(shapes, lo, h, held, surface, lame, &mut out);
    out
}

/// Add what holds the pieces of `held` that slide on a curved surface
/// ([`Way::AcrossSurface`]) to the support matrices of a cell: the terms of a face held across
/// itself ([`across_coefficients`]) with the normal of the surface at each quadrature point.
/// For a function a in the component k, τ is its traction along the normal
/// ([`across_traction`]) and ν = Nₐ n_k its displacement along it; the traction matrix has
/// ∫ τ τ′, the penalty ∫ ν ν′ and the consistency −∫ (τ ν′ + ν τ′). The normal is no
/// polynomial, so no rule is exact for them; the one taken is exact for the functions.
///
/// Every point adds to every entry of three matrices, which is most of the work of such a
/// cell. The matrices are symmetric, those of the flat groups to rounding, so the points add
/// to the upper triangles alone and the lower ones are copied from them at the end, which
/// makes the matrices of such a cell symmetric to the bit.
fn across_surface(shapes: &Shapes, lo: [f64; 3], h: f64, held: &[Hold], surface: &Surface, lame: &Lame, out: &mut Boundary) {
    let m = shapes.len();
    let n = 3 * m;
    if out.traction.len() != n * n {
        return;
    }
    let (mut values, mut gradients) = (vec![0.0; m], vec![[0.0; 3]; m]);
    let (mut traction, mut along) = (vec![0.0; n], vec![0.0; n]);
    let mut rule: Vec<(f64, f64)> = Vec::new();
    let mut any = false;
    for part in held {
        let Way::AcrossSurface { surface: curved, points } = part.way else { continue };
        let Some(facet) = surface.normals.get(part.piece.triangle as usize) else { continue };
        if rule.len() != points {
            rule = gauss_legendre(points);
        }
        any = true;
        triangle_points(&part.piece.corners, &rule, |x, weight| {
            eval(shapes, natural(x, lo, h), 2.0 / h, &mut values, &mut gradients);
            let normal = curved.normal(x, *facet);
            for (a, (value, gradient)) in values.iter().zip(&gradients).enumerate() {
                let tau = across_traction(*gradient, normal, lame);
                for k in 0..3 {
                    traction[3 * a + k] = tau[k];
                    along[3 * a + k] = value * normal[k];
                }
            }
            for i in 0..n {
                let (tau, nu) = (weight * traction[i], weight * along[i]);
                let (Some(traction), Some(along)) = (traction.get(i..), along.get(i..)) else { continue };
                let row = i * n + i..(i + 1) * n;
                if let Some(sums) = out.traction.get_mut(row.clone()) {
                    sums.iter_mut().zip(traction).for_each(|(sum, t)| *sum += tau * t);
                }
                if let Some(sums) = out.consistency.get_mut(row.clone()) {
                    sums.iter_mut().zip(traction).zip(along).for_each(|((sum, t), a)| *sum -= tau * a + nu * t);
                }
                if let Some(sums) = out.penalty.get_mut(row) {
                    sums.iter_mut().zip(along).for_each(|(sum, a)| *sum += nu * a);
                }
            }
        });
    }
    if any {
        for matrix in [&mut out.traction, &mut out.consistency, &mut out.penalty] {
            for i in 0..n {
                for j in 0..i {
                    matrix[i * n + j] = matrix[j * n + i];
                }
            }
        }
    }
}

/// The Nitsche parameter β = 2Λ of a cell with stiffness `k` and traction matrix `h` (both
/// 3m × 3m), and what the value taken for the eigenvalue Λ is ([`Estimate`]): β is shown to
/// exceed the eigenvalue either way. `None` when the stiffness is not positive definite on the
/// cell's deformations (a fictitious stiffness too small for the cut) or the eigenvalue is no
/// finite number.
pub(crate) fn nitsche_parameter(shapes: &Shapes, k: &[f64], h: &[f64]) -> Option<(f64, Estimate)> {
    let n = 3 * shapes.len();
    if k.len() != n * n || h.len() != n * n {
        return None;
    }
    let scale = (0..n).map(|i| k[i * n + i]).fold(0.0, f64::max);
    if !(scale > 0.0) || !scale.is_finite() {
        return None;
    }
    // The six rigid motions, in the modes of the cell's eight vertices: three translations and
    // three rotations about the cell's centre. They are orthogonal, with the norms √8 and 4.
    let mut rigid = vec![[0.0; 6]; n];
    for corner in 0..8usize {
        let bits = [corner & 1, (corner >> 1) & 1, (corner >> 2) & 1];
        let mode = shapes.vertex(corner);
        let x = [2.0 * bits[0] as f64 - 1.0, 2.0 * bits[1] as f64 - 1.0, 2.0 * bits[2] as f64 - 1.0];
        for axis in 0..3 {
            rigid[3 * mode + axis][axis] = 1.0 / 8f64.sqrt();
            // The rotation about `axis`: e × x.
            let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
            rigid[3 * mode + b][3 + axis] = -x[c] / 4.0;
            rigid[3 * mode + c][3 + axis] = x[b] / 4.0;
        }
    }
    // Only the vertex modes take part in a rigid motion.
    let mut shifted = k.to_vec();
    for first in 0..8 {
        for second in 0..8 {
            for i in 3 * shapes.vertex(first)..3 * shapes.vertex(first) + 3 {
                for j in 3 * shapes.vertex(second)..3 * shapes.vertex(second) + 3 {
                    let overlap: f64 = (0..6).map(|r| rigid[i][r] * rigid[j][r]).sum();
                    shifted[i * n + j] += scale * overlap;
                }
            }
        }
    }
    if !dense::cholesky(&mut shifted, n) {
        return None;
    }
    let (eigenvalue, estimate) = dense::largest_eigenvalue(h, &shifted, n)?;
    let beta = 2.0 * eigenvalue;
    beta.is_finite().then_some((beta, estimate))
}

/// Add the force the supports of a cell exert on the part to `reactions`, by face:
/// ∫ (tᵢ(u) − β (uᵢ − gᵢ)) dΓ over the fixed components, for the cell's unknowns `u` (three per
/// mode). The integrand is one shape function or its derivative, of the degree 3p on an inclined
/// piece and one more with the area element, so a `rule` of 2p + 1 points is exact for it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn reaction(
    shapes: &Shapes,
    lo: [f64; 3],
    h: f64,
    pieces: &[Piece],
    surface: &Surface,
    lame: &Lame,
    rule: &[(f64, f64)],
    beta: f64,
    u: &[f64],
    reactions: &mut BTreeMap<u32, [f64; 3]>,
) {
    let m = shapes.len();
    if u.len() != 3 * m {
        return;
    }
    let (mut values, mut gradients) = (vec![0.0; m], vec![[0.0; 3]; m]);
    for piece in pieces {
        let Some((tag, face, normal)) = surface.face(piece) else { continue };
        if !face.supported() {
            continue;
        }
        let mut sum = [0.0; 3];
        piece_points(piece, lo, h, rule, |xi, w| {
            eval(shapes, xi, 2.0 / h, &mut values, &mut gradients);
            let (mut displacement, mut traction) = ([0.0; 3], [0.0; 3]);
            for a in 0..m {
                let t = tractions(gradients[a], normal, face.fixed, lame);
                for k in 0..3 {
                    displacement[k] += values[a] * u[3 * a + k];
                    for i in 0..3 {
                        traction[i] += t[i][k] * u[3 * a + k];
                    }
                }
            }
            for i in 0..3 {
                if face.fixed[i] {
                    sum[i] += w * (traction[i] - beta * (displacement[i] - face.value[i]));
                }
            }
        });
        let total = reactions.entry(tag).or_insert([0.0; 3]);
        for i in 0..3 {
            total[i] += sum[i];
        }
    }
}

/// The displacement gradient ∂uᵢ/∂xⱼ and the displacement of a cell's unknowns `u` at `xi`.
pub(crate) fn field(shapes: &Shapes, xi: [f64; 3], h: f64, u: &[f64]) -> ([f64; 3], [[f64; 3]; 3]) {
    let m = shapes.len();
    let (mut values, mut gradients) = (vec![0.0; m], vec![[0.0; 3]; m]);
    eval(shapes, xi, 2.0 / h, &mut values, &mut gradients);
    let (mut displacement, mut gradient) = ([0.0; 3], [[0.0; 3]; 3]);
    for a in 0..m {
        for i in 0..3 {
            let ui = u.get(3 * a + i).copied().unwrap_or(0.0);
            displacement[i] += values[a] * ui;
            for j in 0..3 {
                gradient[i][j] += gradients[a][j] * ui;
            }
        }
    }
    (displacement, gradient)
}

/// The Gauss points of a whole cell of degree `p`, all inside.
#[cfg(test)]
pub(crate) fn whole(p: usize) -> Vec<QuadPoint> {
    let rule = gauss_legendre(p + 1);
    let mut points = Vec::new();
    for (z, wz) in &rule {
        for (y, wy) in &rule {
            for (x, wx) in &rule {
                points.push(QuadPoint { xi: [*x, *y, *z], weight: wx * wy * wz, inside: true });
            }
        }
    }
    points
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::space::local_modes;

    fn shapes(p: usize, trunk: bool) -> Shapes {
        Shapes::new(p, local_modes(p, trunk)).unwrap()
    }

    #[test]
    fn a_cell_matrix_is_symmetric_and_rigid_motions_cost_no_energy() {
        let lame = Lame { lambda: 1.2, mu: 0.8 };
        let mut scratch = Scratch::default();
        for (p, trunk) in [(1, false), (2, false), (3, false), (3, true), (5, true)] {
            let shapes = shapes(p, trunk);
            let (m, h) = (shapes.len(), 0.5);
            let volume = integrate(&shapes, &whole(p));
            assert!((0.125 * h * h * h * volume.inside.total() - h * h * h).abs() < 1e-14);
            assert!(volume.outside.is_zero());
            let integrals = body(&shapes, h, &volume.inside, &mut scratch);
            let vertices: f64 = (0..8).map(|corner| integrals[shapes.vertex(corner)]).sum();
            assert!((vertices - h * h * h).abs() < 1e-14, "the vertex modes sum to one");
            let k = stiffness(&shapes, h, &volume.inside, &lame, &mut scratch);
            let n = 3 * m;
            for i in 0..n {
                for j in 0..n {
                    assert_eq!(k[i * n + j], k[j * n + i]);
                }
            }
            // A translation and a rotation about z, in the vertex modes.
            let (mut translation, mut rotation) = (vec![0.0; n], vec![0.0; n]);
            for corner in 0..8usize {
                let bits = [corner & 1, (corner >> 1) & 1, (corner >> 2) & 1];
                let mode = shapes.vertex(corner);
                translation[3 * mode + 1] = 1.0;
                rotation[3 * mode] = -(2.0 * bits[1] as f64 - 1.0);
                rotation[3 * mode + 1] = 2.0 * bits[0] as f64 - 1.0;
            }
            for motion in [&translation, &rotation] {
                for i in 0..n {
                    let force: f64 = (0..n).map(|j| k[i * n + j] * motion[j]).sum();
                    assert!(force.abs() < 1e-12, "degree {p}, row {i}: {force}");
                }
            }
            // Uniform strain ε_xx = 1 (u_x = x): the energy is ½ (λ + 2μ) V.
            let mut stretch = vec![0.0; n];
            for corner in 0..8usize {
                stretch[3 * shapes.vertex(corner)] = h * (corner & 1) as f64;
            }
            let energy: f64 = (0..n).map(|i| 0.5 * stretch[i] * (0..n).map(|j| k[i * n + j] * stretch[j]).sum::<f64>()).sum();
            assert!((energy - 0.5 * (lame.lambda + 2.0 * lame.mu) * h * h * h).abs() < 1e-13, "degree {p}: {energy}");
            let (u, gradient) = field(&shapes, [0.3, -0.2, 0.9], h, &stretch);
            assert!((u[0] - 0.5 * 1.3 * h).abs() < 1e-14 && (gradient[0][0] - 1.0).abs() < 1e-13 && gradient[1][1].abs() < 1e-13);
        }
    }

    /// The stiffness from the moments is the sum over the quadrature points, mode pair by mode
    /// pair, for points inside and outside the part.
    #[test]
    fn the_stiffness_from_moments_is_the_sum_over_the_points() {
        let lame = Lame { lambda: 1.7, mu: 0.6 };
        let (p, h) = (3, 0.8);
        let shapes = shapes(p, false);
        let (m, n) = (shapes.len(), 3 * shapes.len());
        // The points of a cell cut by the plane x = 0.2 h.
        let mut points = whole(p);
        for point in &mut points {
            point.inside = point.xi[0] < -0.6;
        }
        let volume = integrate(&shapes, &points);
        let mut scratch = Scratch::default();
        let fraction = 1e-3;
        let softer = Lame { lambda: fraction * lame.lambda, mu: fraction * lame.mu };
        let mut k = stiffness(&shapes, h, &volume.inside, &lame, &mut scratch);
        for (total, outside) in k.iter_mut().zip(stiffness(&shapes, h, &volume.outside, &softer, &mut scratch)) {
            *total += outside;
        }
        let (mut values, mut gradients) = (vec![0.0; m], vec![[0.0; 3]; m]);
        let mut direct = vec![0.0; n * n];
        for point in &points {
            eval(&shapes, point.xi, 2.0 / h, &mut values, &mut gradients);
            let w = point.weight * 0.125 * h * h * h * if point.inside { 1.0 } else { fraction };
            for a in 0..m {
                for b in 0..m {
                    let (ga, gb) = (gradients[a], gradients[b]);
                    for i in 0..3 {
                        for j in 0..3 {
                            let mut value = lame.lambda * ga[i] * gb[j] + lame.mu * ga[j] * gb[i];
                            if i == j {
                                value += lame.mu * dot(ga, gb);
                            }
                            direct[(3 * a + i) * n + 3 * b + j] += w * value;
                        }
                    }
                }
            }
        }
        let scale = direct.iter().fold(0.0f64, |largest, x| largest.max(x.abs()));
        for (value, exact) in k.iter().zip(&direct) {
            assert!((value - exact).abs() < 1e-12 * scale, "{value} vs {exact}");
        }
    }

    /// The support matrices from the moments of a face are the sums over its quadrature points.
    #[test]
    fn the_support_matrices_are_the_sums_over_the_surface_points() {
        let lame = Lame { lambda: 1.3, mu: 0.7 };
        let (p, h, lo) = (2, 0.5, [0.1, -0.2, 0.3]);
        let shapes = shapes(p, false);
        let (m, n) = (shapes.len(), 3 * shapes.len());
        // Two inclined triangles of two faces: one supported in x and z with a prescribed value
        // and under pressure, one loaded only.
        let faces = BTreeMap::from([
            (3u32, Face { fixed: [true, false, true], value: [0.02, 0.0, -0.01], traction: [0.0; 3], pressure: 4.0 }),
            (5u32, Face { traction: [1.0, -2.0, 0.5], ..Face::default() }),
        ]);
        let at = |x: f64, y: f64, z: f64| [lo[0] + x * h, lo[1] + y * h, lo[2] + z * h];
        let pieces = [
            Piece { corners: [at(0.1, 0.1, 0.2), at(0.9, 0.2, 0.3), at(0.3, 0.8, 0.9)], triangle: 0 },
            Piece { corners: [at(0.9, 0.2, 0.3), at(0.8, 0.9, 0.7), at(0.3, 0.8, 0.9)], triangle: 1 },
            Piece { corners: [at(0.0, 0.0, 0.5), at(1.0, 0.0, 0.5), at(0.0, 1.0, 0.6)], triangle: 2 },
        ];
        let unit = |piece: &Piece| {
            let normal = cross(sub(piece.corners[1], piece.corners[0]), sub(piece.corners[2], piece.corners[0]));
            let length = dot(normal, normal).sqrt();
            normal.map(|x| x / length)
        };
        let normals = [unit(&pieces[0]), unit(&pieces[1]), unit(&pieces[2])];
        let surface = Surface { normals: &normals, tags: &[3, 3, 5], faces: &faces };
        let rule = piece_rule(p);
        let mut scratch = Scratch::default();
        let b = boundary(&shapes, lo, h, &pieces, &[], &surface, &lame, &rule, &mut scratch);

        let (mut values, mut gradients) = (vec![0.0; m], vec![[0.0; 3]; m]);
        let (mut load, mut consistency_load, mut penalty_load) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let (mut consistency, mut penalty, mut traction) = (vec![0.0; n * n], vec![0.0; n * n], vec![0.0; n * n]);
        for piece in &pieces {
            let (_, face, normal) = surface.face(piece).unwrap();
            piece_points(piece, lo, h, &rule, |xi, w| {
                eval(&shapes, xi, 2.0 / h, &mut values, &mut gradients);
                let t: Vec<[[f64; 3]; 3]> = gradients.iter().map(|d| tractions(*d, normal, face.fixed, &lame)).collect();
                let g = face.value;
                for a in 0..m {
                    for k in 0..3 {
                        let row = 3 * a + k;
                        load[row] += w * values[a] * (face.traction[k] - face.pressure * normal[k]);
                        if !face.supported() {
                            continue;
                        }
                        consistency_load[row] -= w * (t[a][0][k] * g[0] + t[a][1][k] * g[1] + t[a][2][k] * g[2]);
                        if face.fixed[k] {
                            penalty_load[row] += w * values[a] * g[k];
                        }
                        for b in 0..m {
                            for l in 0..3 {
                                let at = row * n + 3 * b + l;
                                traction[at] += w * (t[a][0][k] * t[b][0][l] + t[a][1][k] * t[b][1][l] + t[a][2][k] * t[b][2][l]);
                                consistency[at] -= w * (t[a][l][k] * values[b] + t[b][k][l] * values[a]);
                                if k == l && face.fixed[k] {
                                    penalty[at] += w * values[a] * values[b];
                                }
                            }
                        }
                    }
                }
            });
        }
        let close = |name: &str, got: &[f64], exact: &[f64]| {
            assert_eq!(got.len(), exact.len(), "{name}");
            let scale = exact.iter().fold(0.0f64, |largest, x| largest.max(x.abs()));
            assert!(scale > 0.0, "{name} is not exercised");
            for (value, exact) in got.iter().zip(exact) {
                assert!((value - exact).abs() < 1e-12 * scale, "{name}: {value} vs {exact}");
            }
        };
        close("load", &b.load, &load);
        close("consistency load", &b.consistency_load, &consistency_load);
        close("penalty load", &b.penalty_load, &penalty_load);
        close("consistency", &b.consistency, &consistency);
        close("penalty", &b.penalty, &penalty);
        close("traction", &b.traction, &traction);

        // Pieces held by another body are a support of every component with nothing
        // prescribed: the same matrices to the bit, no load, and what the cell's own pieces
        // carry besides.
        let all = BTreeMap::from([(3u32, Face { fixed: [true; 3], ..Face::default() })]);
        let supported = boundary(&shapes, lo, h, &pieces[..2], &[], &Surface { faces: &all, ..surface }, &lame, &rule, &mut scratch);
        let none = BTreeMap::new();
        let bonded = [Hold { piece: pieces[0], way: Way::Whole }, Hold { piece: pieces[1], way: Way::Whole }];
        let held = boundary(&shapes, lo, h, &[], &bonded, &Surface { faces: &none, ..surface }, &lame, &rule, &mut scratch);
        assert_eq!((&held.consistency, &held.penalty, &held.traction), (&supported.consistency, &supported.penalty, &supported.traction));
        assert!(held.load.iter().chain(&held.consistency_load).chain(&held.penalty_load).all(|x| *x == 0.0));
        let both = boundary(&shapes, lo, h, &pieces[2..], &bonded, &surface, &lame, &rule, &mut scratch);
        let loaded = boundary(&shapes, lo, h, &pieces[2..], &[], &surface, &lame, &rule, &mut scratch);
        assert!(loaded.traction.is_empty() && loaded.load.iter().any(|x| *x != 0.0));
        assert_eq!((&both.load, &both.traction), (&loaded.load, &supported.traction));

        // Pieces that slide on another body are held across themselves: in a plane of the
        // grid that is a support of the one component along its normal.
        let flat = [Piece { corners: [at(0.1, 0.2, 0.4), at(0.9, 0.1, 0.4), at(0.3, 0.8, 0.4)], triangle: 0 }];
        let up = [[0.0, 0.0, 1.0]];
        let along_z = BTreeMap::from([(3u32, Face { fixed: [false, false, true], ..Face::default() })]);
        let supported = boundary(&shapes, lo, h, &flat, &[], &Surface { normals: &up, tags: &[3], faces: &along_z }, &lame, &rule, &mut scratch);
        let sliding = [Hold { piece: flat[0], way: Way::Across }];
        let held = boundary(&shapes, lo, h, &[], &sliding, &Surface { normals: &up, tags: &[3], faces: &none }, &lame, &rule, &mut scratch);
        close("sliding consistency", &held.consistency, &supported.consistency);
        close("sliding penalty", &held.penalty, &supported.penalty);
        close("sliding traction", &held.traction, &supported.traction);
        assert!(held.traction.iter().any(|x| *x != 0.0) && held.load.iter().all(|x| *x == 0.0));
        // Held across an inclined face, a mode's own terms are those of the bonded face with
        // the traction and the displacement taken along the normal: no more of either than
        // the bonded face holds.
        let inclined = [Hold { piece: pieces[0], way: Way::Across }];
        let across = boundary(&shapes, lo, h, &[], &inclined, &Surface { faces: &none, ..surface }, &lame, &rule, &mut scratch);
        let whole = boundary(&shapes, lo, h, &[], &bonded[..1], &Surface { faces: &none, ..surface }, &lame, &rule, &mut scratch);
        let trace = |matrix: &[f64]| (0..n).map(|i| matrix[i * n + i]).sum::<f64>();
        assert!(trace(&across.penalty) > 0.0 && trace(&across.penalty) < trace(&whole.penalty));
        assert!(trace(&across.traction) > 0.0 && trace(&across.traction) < trace(&whole.traction));
        // The penalty of the three components together is the function's own: Σ nₖ² = 1.
        for a in 0..m {
            let (held, of_one) = ((0..3).map(|k| across.penalty[(3 * a + k) * n + 3 * a + k]).sum::<f64>(), whole.penalty[3 * a * n + 3 * a]);
            assert!((held - of_one).abs() <= 1e-12 * of_one.abs().max(1e-300), "mode {a}: {held} against {of_one}");
        }
    }

    /// The normal of a face on a cylinder, a sphere, a cone and a torus is the surface's at the
    /// point, on the side its triangle looks to; where the surface has none, the triangle's.
    #[test]
    fn a_curved_face_has_its_surfaces_normal() {
        let close = |found: [f64; 3], expected: [f64; 3]| (0..3).all(|i| (found[i] - expected[i]).abs() < 1e-13);
        let (out, inward) = ([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        // A cylinder about z through (1, 2, ·): at (4, 6, 7) the normal is (3, 4, 0) / 5, out of
        // it for a triangle that looks out and into it for one that looks in (a hole).
        let cylinder = Curved::Cylinder { origin: [1.0, 2.0, -5.0], axis: [0.0, 0.0, 3.0] };
        assert!(close(cylinder.normal([4.0, 6.0, 7.0], out), [0.6, 0.8, 0.0]));
        assert!(close(cylinder.normal([4.0, 6.0, 7.0], inward), [-0.6, -0.8, 0.0]));
        // A sphere about (1, 1, 1).
        let sphere = Curved::Sphere { centre: [1.0; 3] };
        assert!(close(sphere.normal([1.0, 4.0, 5.0], [0.0, 1.0, 0.0]), [0.0, 0.6, 0.8]));
        assert!(close(sphere.normal([1.0, 4.0, 5.0], [0.0, -1.0, 0.0]), [0.0, -0.6, -0.8]));
        // An axis inclined to all three axes, and two directions across it and each other.
        let (axis, across, other) = ([1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0], [2.0 / 3.0, -2.0 / 3.0, 1.0 / 3.0], [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0]);
        let sum = |start: [f64; 3], first: (f64, [f64; 3]), second: (f64, [f64; 3])| {
            [0, 1, 2].map(|i| start[i] + first.0 * first.1[i] + second.0 * second.1[i])
        };
        // A cone from (0.5, −1, 2) about that axis that opens by 30°: 1.7 along its side, the
        // normal is away from the axis and back towards the apex. The axis has any length.
        let (apex, half_angle) = ([0.5, -1.0, 2.0], std::f64::consts::FRAC_PI_6);
        let (sin, cos) = (libm::sin(half_angle), libm::cos(half_angle));
        let cone = Curved::Cone { apex, axis: axis.map(|c| 4.0 * c), half_angle };
        let on_cone = sum(apex, (1.7 * cos, axis), (1.7 * sin, across));
        assert!(close(cone.normal(on_cone, across), sum([0.0; 3], (cos, across), (-sin, axis))));
        assert!(close(cone.normal(on_cone, across.map(|c| -c)), sum([0.0; 3], (-cos, across), (sin, axis))));
        // A torus about that axis around (−1, 0.5, 3) with a ring of radius 3: 0.4 from the
        // ring, 0.9 radians out of its plane, the normal is from the ring to the point.
        let (centre, major) = ([-1.0, 0.5, 3.0], 3.0);
        let slanted = Curved::Torus { centre, axis, major };
        let (up, level) = (libm::sin(0.9), libm::cos(0.9));
        let on_torus = sum(centre, (major + 0.4 * level, other), (0.4 * up, axis));
        assert!(close(slanted.normal(on_torus, axis), sum([0.0; 3], (level, other), (up, axis))));
        assert!(close(slanted.normal(on_torus, axis.map(|c| -c)), sum([0.0; 3], (-level, other), (-up, axis))));
        // No normal: on the axis, at the centre, on the ring, and from numbers that are none.
        let torus = Curved::Torus { centre: [0.0; 3], axis: [0.0, 0.0, 1.0], major: 3.0 };
        let facet = [0.0, 0.6, 0.8];
        assert_eq!(cylinder.normal([1.0, 2.0, 9.0], facet), facet);
        assert_eq!(sphere.normal([1.0; 3], facet), facet);
        assert_eq!(torus.normal([3.0, 0.0, 0.0], facet), facet);
        assert_eq!(Curved::Cylinder { origin: [0.0; 3], axis: [0.0; 3] }.normal([1.0, 0.0, 0.0], facet), facet);
        assert_eq!(Curved::Cone { apex: [0.0; 3], axis: [0.0, 0.0, 1.0], half_angle: f64::NAN }.normal([1.0, 0.0, 1.0], facet), facet);
        assert_eq!(Curved::Sphere { centre: [f64::INFINITY; 3] }.normal([1.0, 0.0, 1.0], facet), facet);
        assert_eq!(Curved::Sphere { centre: [1e200, 0.0, 0.0] }.normal([1.0, 0.0, 1.0], facet), facet);
    }

    /// A surface whose numbers can be is taken with its axis a unit vector; one whose numbers
    /// cannot be is refused, with what is wrong.
    #[test]
    fn a_curved_surface_is_checked() {
        let z = [0.0, 0.0, 1.0];
        assert_eq!(
            Curved::Cylinder { origin: [1.0, 2.0, -5.0], axis: [0.0, 0.0, 3.0] }.checked(),
            Ok(Curved::Cylinder { origin: [1.0, 2.0, -5.0], axis: z })
        );
        assert!(Curved::Sphere { centre: [1.0; 3] }.checked().is_ok());
        assert!(Curved::Cone { apex: [0.0; 3], axis: z, half_angle: 0.5 }.checked().is_ok());
        assert!(Curved::Torus { centre: [0.0; 3], axis: z, major: 3.0 }.checked().is_ok());
        for (surface, what) in [
            (Curved::Cylinder { origin: [0.0; 3], axis: [0.0; 3] }, "axis"),
            (Curved::Cylinder { origin: [0.0; 3], axis: [f64::NAN, 0.0, 1.0] }, "axis"),
            (Curved::Cylinder { origin: [0.0; 3], axis: [1e200, 0.0, 0.0] }, "axis"),
            (Curved::Cylinder { origin: [0.0, f64::INFINITY, 0.0], axis: z }, "point"),
            (Curved::Sphere { centre: [f64::NAN; 3] }, "point"),
            (Curved::Cone { apex: [0.0; 3], axis: z, half_angle: 0.0 }, "half angle"),
            (Curved::Cone { apex: [0.0; 3], axis: z, half_angle: std::f64::consts::FRAC_PI_2 }, "half angle"),
            (Curved::Cone { apex: [0.0; 3], axis: z, half_angle: f64::NAN }, "half angle"),
            (Curved::Cone { apex: [0.0; 3], axis: [0.0; 3], half_angle: 0.5 }, "axis"),
            (Curved::Torus { centre: [0.0; 3], axis: z, major: 0.0 }, "radius"),
            (Curved::Torus { centre: [0.0; 3], axis: z, major: f64::INFINITY }, "radius"),
            (Curved::Torus { centre: [f64::NAN; 3], axis: z, major: 1.0 }, "point"),
        ] {
            let refusal = surface.checked().unwrap_err();
            assert!(refusal.contains(what), "{surface:?}: {refusal}");
        }
    }

    /// A piece that slides on a curved surface is held across the surface's normal at every
    /// point. On a sphere so large that its normal is the piece's own to a billionth, that is
    /// the piece held across itself, entry by entry of the three matrices: in a grid plane, and
    /// inclined to all three axes, where every entry of n nᵀ counts. On a cylinder about an
    /// axis near the piece it is not, and the terms are still those of a displacement and a
    /// traction along one direction at each point: the penalty of a function's three
    /// components together is the function's own.
    #[test]
    fn a_piece_that_slides_on_a_curved_surface_is_held_across_its_normal() {
        let lame = Lame { lambda: 1.3, mu: 0.7 };
        let (p, h, lo) = (2, 0.5, [0.1, -0.2, 0.3]);
        let shapes = shapes(p, false);
        let n = 3 * shapes.len();
        let at = |x: f64, y: f64, z: f64| [lo[0] + x * h, lo[1] + y * h, lo[2] + z * h];
        let none = BTreeMap::new();
        let rule = piece_rule(p);
        let mut scratch = Scratch::default();
        let mut held = |piece: Piece, way: Way| {
            let [a, b, c] = piece.corners;
            let normal = unit(cross(sub(b, a), sub(c, a))).unwrap();
            let surface = Surface { normals: &[normal], tags: &[3], faces: &none };
            (boundary(&shapes, lo, h, &[], &[Hold { piece, way }], &surface, &lame, &rule, &mut scratch), normal)
        };
        let across = |surface: Curved| Way::AcrossSurface { surface, points: 3 * p + 1 };
        let scale = |matrix: &[f64]| matrix.iter().fold(0.0f64, |most, x| most.max(x.abs()));
        let apart = |found: &[f64], expected: &[f64]| found.iter().zip(expected).fold(0.0f64, |most, (a, b)| most.max((a - b).abs()));
        let level = Piece { corners: [at(0.1, 0.2, 0.4), at(0.9, 0.1, 0.4), at(0.3, 0.8, 0.4)], triangle: 0 };
        let tilted = Piece { corners: [at(0.1, 0.2, 0.9), at(0.9, 0.1, 0.3), at(0.3, 0.8, 0.1)], triangle: 0 };
        for piece in [level, tilted] {
            let (flat, normal) = held(piece, Way::Across);
            let (far, _) = held(piece, across(Curved::Sphere { centre: [0, 1, 2].map(|i| piece.corners[0][i] - 1e9 * normal[i]) }));
            for (name, found, expected) in [
                ("consistency", &far.consistency, &flat.consistency),
                ("penalty", &far.penalty, &flat.penalty),
                ("traction", &far.traction, &flat.traction),
            ] {
                let apart = apart(found, expected);
                assert!(scale(expected) > 0.0 && apart < 1e-7 * scale(expected), "{name}: {apart:.2e} of {:.2e}", scale(expected));
            }
        }
        // About an axis along y a little under the piece, the normal turns across the piece.
        let (flat, _) = held(level, Way::Across);
        let (round, _) = held(level, across(Curved::Cylinder { origin: at(0.4, 0.0, 0.4 - 0.6), axis: [0.0, 1.0, 0.0] }));
        assert!(apart(&round.penalty, &flat.penalty) > 1e-3 * scale(&flat.penalty));
        let (whole, _) = held(level, Way::Whole);
        for a in 0..shapes.len() {
            let (held, of_one) = ((0..3).map(|k| round.penalty[(3 * a + k) * n + 3 * a + k]).sum::<f64>(), whole.penalty[3 * a * n + 3 * a]);
            assert!((held - of_one).abs() <= 1e-12 * of_one.abs().max(1e-300), "mode {a}: {held} against {of_one}");
        }
        // The matrices are symmetric to the bit.
        for matrix in [&round.consistency, &round.penalty, &round.traction] {
            assert!((0..n).all(|i| (0..i).all(|j| matrix[i * n + j] == matrix[j * n + i])));
        }
    }

    /// The rule of a piece is exact for the moments of a piece inclined to all three axes: more
    /// points change nothing, and the 2p + 1 points that suffice in a grid plane do.
    #[test]
    fn the_rule_of_a_piece_is_exact_on_an_inclined_one() {
        let p = 2;
        let shapes = shapes(p, false);
        let piece = Piece { corners: [[0.1, 0.2, 0.9], [0.9, 0.1, 0.3], [0.3, 0.8, 0.1]], triangle: 0 };
        let moments = |rule: &[(f64, f64)]| {
            let mut moments = Moments::new(&shapes.tables);
            piece_points(&piece, [0.0; 3], 1.0, rule, |xi, w| moments.add(xi, w));
            moments
        };
        // A moment that is no number fails the comparison it is in: `f64::max` alone would pass
        // it over.
        let apart = |a: &Moments, b: &Moments| {
            assert!(a.m.iter().chain(&b.m).all(|x| x.is_finite()), "a moment is not finite");
            a.m.iter().zip(&b.m).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
        };
        assert_eq!(piece_rule(p).len(), 3 * p + 1);
        let (own, more, fewer) = (moments(&piece_rule(p)), moments(&gauss_legendre(3 * p + 4)), moments(&gauss_legendre(2 * p + 1)));
        assert!(apart(&own, &more) < 1e-14, "with more points: {:e}", apart(&own, &more));
        assert!(apart(&own, &fewer) > 1e-12, "with the points of a piece in a grid plane: {:e}", apart(&own, &fewer));
    }

    #[test]
    fn the_nitsche_parameter_scales_with_the_stiffness_over_the_cell_size() {
        // A cell fixed on its whole lower x face: Λ is a property of the cell, proportional to
        // the modulus and inversely to the size.
        let parameter = |p: usize, h: f64, lame: Lame| -> f64 {
            let shapes = shapes(p, false);
            let faces = BTreeMap::from([(7u32, Face { fixed: [true; 3], ..Face::default() })]);
            let surface = Surface { normals: &[[-1.0, 0.0, 0.0]], tags: &[7], faces: &faces };
            let corner = |y: f64, z: f64| [0.0, y * h, z * h];
            let pieces = [
                Piece { corners: [corner(0.0, 0.0), corner(0.0, 1.0), corner(1.0, 1.0)], triangle: 0 },
                Piece { corners: [corner(0.0, 0.0), corner(1.0, 1.0), corner(1.0, 0.0)], triangle: 0 },
            ];
            let mut scratch = Scratch::default();
            let k = stiffness(&shapes, h, &integrate(&shapes, &whole(p)).inside, &lame, &mut scratch);
            let b = boundary(&shapes, [0.0; 3], h, &pieces, &[], &surface, &lame, &piece_rule(p), &mut scratch);
            // The vertex modes sum to one, so the x rows and columns of their penalty matrix
            // sum to the area of the face.
            let n = 3 * shapes.len();
            let vertex = |corner: usize| 3 * shapes.vertex(corner);
            let area: f64 = (0..8).map(|c| (0..8).map(|d| b.penalty[vertex(c) * n + vertex(d)]).sum::<f64>()).sum();
            assert!((area - h * h).abs() < 1e-13 * h * h, "degree {p}: {area}");
            let (parameter, estimate) = nitsche_parameter(&shapes, &k, &b.traction).unwrap();
            assert_eq!(estimate, Estimate::Settled, "degree {p}: the eigenvalue of a whole cell settles");
            parameter
        };
        let lame = Lame { lambda: 1.2, mu: 0.8 };
        for p in 1..=2 {
            let base = parameter(p, 1.0, lame);
            assert!(base > 0.0 && base.is_finite());
            assert!((parameter(p, 0.5, lame) / base - 2.0).abs() < 1e-6, "half the size, twice the parameter");
            let stiffer = Lame { lambda: 12.0, mu: 8.0 };
            assert!((parameter(p, 1.0, stiffer) / base - 10.0).abs() < 1e-6, "ten times the modulus");
        }
        assert!(parameter(2, 1.0, lame) > parameter(1, 1.0, lame), "a higher degree needs a larger parameter");
    }
}
