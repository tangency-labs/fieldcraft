# RFC 0004: Low-frequency magnetostatics (machines)

- **Status:** proposed, open for comment
- **Discussion:** [#1230](https://github.com/tangency-labs/fieldcraft/issues/1230)
- **Scope:** linear 2D magnetostatics of electric machines and actuators: nodal \(A_z\) on planar
  triangles and quads, coil current density, piecewise-constant magnetization, \(\mathbf{B}=\nabla\times\mathbf{A}\),
  force and torque by the Maxwell stress tensor
- **Out of scope here:** 3D magnetostatics (gauged Nédélec \(\mathbf{A}\)), nonlinear \(B\)–\(H\),
  eddy currents, rotor motion, stranded windings, end-winding 3D, coupled EM–thermal–structural
  analysis, and high-frequency Maxwell (RFC 0001)

This RFC proposes how low-frequency magnetostatics fits FieldCraft's existing layers, what it
reuses, what it adds, and how it is verified. It is the first slice of ROADMAP M19 "low-frequency
electromagnetics later". RFC 0001 remains the high-frequency (cavity / driven) track; the two
share materials' \(\varepsilon_r\) and \(\mu_r\) and nothing else of the discrete system.

## 1. What we solve

Steady magnetostatics in SI, Coulomb gauge, linear isotropic media (J.-M. Jin, *The Finite Element
Method in Electromagnetics*, 3rd ed., Wiley 2014, ch. 8; D. J. Griffiths, *Introduction to
Electrodynamics*, 4th ed., Pearson 2013, §5.4, §6.2):

\[
\nabla\times\bigl(\nu\nabla\times\mathbf{A}\bigr)=\mathbf{J}_f+\nabla\times\frac{\mathbf{M}}{\mu_r},\qquad
\nu=\frac{1}{\mu_0\mu_r},\qquad\mathbf{B}=\nabla\times\mathbf{A}.
\]

The constitutive law of a linear magnet is \(\mathbf{B}=\mu_0\mu_r\mathbf{H}+\mu_0\mathbf{M}\), so its
remanence is \(\mathbf{B}_r=\mu_0\mathbf{M}\) and \(\nabla\times\mathbf{H}=\mathbf{J}_f\) gives the source
\(\nabla\times(\mathbf{M}/\mu_r)\) (not \(\nabla\times\mathbf{M}\): for \(\mu_r=1.05\) that is 5 % apart).

The vacuum permeability is the conventional value the closed forms use,
\(\mu_0=4\pi\times10^{-7}\,\mathrm{N/A^2}\) (Griffiths §5.3; Jackson, *Classical Electrodynamics*,
3rd ed., Wiley 1999, §5.4). CODATA 2018 differs at the tenth significant digit, far below the
tolerances of the oracle cases.

In 2D, \(\mathbf{A}=A_z\,\hat{\mathbf{z}}\) on the XY plane (a machine's cross-section, unit depth):

\[
\mathbf{B}=(\partial A_z/\partial y,\;-\partial A_z/\partial x,\;0).
\]

The Galerkin form with nodal \(A_z\) (Jin 2014, §8.2) is, element by element,

\[
K_{ij}=\int\nu\,\nabla N_i\cdot\nabla N_j\,dA,\qquad
f_i=\int J_z N_i\,dA+\int\bigl(m_x\partial N_i/\partial y-m_y\partial N_i/\partial x\bigr)\,dA,\qquad\mathbf{m}=\mathbf{M}/\mu_r.
\]

Force and torque on a body are the vacuum Maxwell stress (Griffiths §8.2.2)
integrated over the layer of air elements around it (Coulomb 1983; Henrotte, Deliége and Hameyer,
COMPEL 23(4), 2004, the eggshell form and its equivalence with Coulomb's virtual work; McFee,
Webb and Lowther, IEEE Trans. Magn. 24(1), 1988; Bossavit, J. Appl. Phys. 67(9), 1990):

\[
T_{ij}=\frac{1}{\mu_0}\Bigl(B_i B_j-\tfrac12\delta_{ij}|\mathbf{B}|^2\Bigr),\qquad
\mathbf{F}=-\int_{\text{layer}}\mathbf{T}\nabla g\,dA,\qquad g=\sum_{n\in\text{body}}N_n,
\]

the torque is the moment of the same traction about the origin. The layer is every element outside
the body with a node of the body; \(\nabla g=0\) elsewhere. Its integral is the surface integral
\(\oint\mathbf{T}\mathbf{n}\,d\Gamma\), exact because \(\nabla\cdot\mathbf{T}=0\) in vacuum, and it
converges with the element order. Div \(\mathbf{T}=0\) needs every layer element to be vacuum (relative
permeability 1, no magnetization) and free of current: a set whose layer holds any other element gets no
force and a warning, since the stress there is not the stress on the body (the vacuum stress is not the
stress in magnetized matter). In 2D the result is a force per unit depth (N/m) and a torque per unit depth (N) about the origin.

A far-field Dirichlet condition \(A_z=0\) (or a known \(A_z\)) on the outer boundary makes \(K\)
positive definite.

## 2. What exists today, and what it means for magnetostatics

| Piece | Today | For magnetostatics |
|---|---|---|
| Unknowns (`fem::dof`) | Nodal \(T\), and edge \(E\) for RFC 0001 | One more **nodal** kind, \(A_z\), **appended** to `DofKind::ALL` so the Nédélec \(E_1/E_2\) indices stay bit-for-bit |
| Kernel | `fem::heat` Poisson \(\int\nabla N^T k\nabla N\) | The same integral with \(\nu\) in place of \(k\), plus a magnetization load; 2D \(B=\mathrm{curl}\,A_z\) |
| Matrix / Cholesky | Real SPD, supernodal | Reused unchanged |
| Ordering | Nested dissection on node coordinates | Reused |
| Materials | `Electromagnetic { permittivity, permeability }` | Same \(\mu_r\); optional in-plane magnetization \(\mathbf{M}=(M_x,M_y)\) in A/m |
| Loads | `HeatSource` per volume | `CurrentDensity` \(J_z\) in A/m² on a set of elements |
| Boundary conditions | `Temperature` on nodes; PEC on faces | `MagneticPotential` \(A_z\) on nodes (far field) |
| Sections | Heat is solids only | 2D `plane_stress` / `plane_strain` tri3/quad4 (and quadratic), `mesh.planar` / `mesh.block` |
| Results | Heat temperatures and flux | \(A_z\), \(\mathbf{B}\) at nodes and integration points, Maxwell-stress force/torque on named sets |
| High-frequency EM | Cavity / driven, Nédélec \(E\) | Unchanged; a magnetostatic step is a different procedure |

No iterative solver is added. Direct Cholesky covers the 2D machine models this slice targets.

## 3. Proposal

### 3.1 Procedure, load, boundary condition

- `Procedure::Magnetostatic {}`: one unknown per node (\(A_z\)), linear, steady.
- `Load::CurrentDensity { set, density }`: uniform \(J_z\) (A/m²) in the set's elements. The
  current carried by the set is \(I=\int J_z\,dA\).
- `BoundaryCondition::MagneticPotential { target, value }`: prescribed \(A_z\) (T·m) on the
  target's nodes. A far-field box holds \(A_z=0\).
- `Electromagnetic.magnetization: [f64; 2]`: remnant magnetization in the XY plane (A/m), default
  zero. Piecewise constant per material; \(\nabla\times\mathbf{M}\) is then only on interfaces and
  is already in the weak form as the \(M\cdot(\nabla\times v)\) term.

`model.check` requires every material in use to have electromagnetic properties, every section to
be plane stress or plane strain, and at least one `MagneticPotential` so \(K\) is definite. A
current-density load in a non-magnetostatic step, and a magnetostatic step with no current and no
magnetization, are warnings.

\(J_z\) (`electric_current_density`, A/m²), \(\mathbf{M}\) (`magnetization`, A/m), \(A_z\)
(`magnetic_vector_potential`, T·m) and \(\mathbf{B}\) (`magnetic_flux_density`, T) are quantities of the
units system (docs/units.md): stored in SI, SI in every preset like the conductivity, typed with
any unit of their dimension. Force per unit depth is `Quantity::ForcePerLength`; torque per unit
depth is `Quantity::Force`.

### 3.2 Degree of freedom

`DofKind::Az` is appended to `DofKind::ALL`. Its model number is 12 (`MAGNETIC_POTENTIAL_DOF`).
Temperature stays 11, pressure 8, and the edge unknowns \(E_1/E_2\) keep their indices. A node's
kinds are still numbered in `DofKind` order, so existing layouts that do not carry \(A_z\) are
unchanged.

### 3.3 Kernel and solver

`fem::magnetostatic` is the Poisson kernel of `fem::heat` with reluctivity \(\nu=1/(\mu_0\mu_r)\)
and the magnetization load. \(B_x=\partial A_z/\partial y\), \(B_y=-\partial A_z/\partial x\) at the
full rule's points; nodal \(\mathbf{B}\) is the same extrapolation heat uses for flux.

`solver::magnetostatic` assembles on the node graph in element-label order, eliminates prescribed
\(A_z\) (`constraints::Reduction`, no ties in this slice), orders by nested dissection, and
factors with sparse Cholesky. Force and torque on each named element set of the step are the
Maxwell-stress integrals over the layer of elements around that set (§1,
`fem::magnetostatic::Magnetostatic::shell_force`); a layer element that is not vacuum or carries
current leaves the set out with a warning. A proper subset keeps its entry when its force is zero.

`solve.magnetostatic` is the command. `solve.run` dispatches a magnetostatic step to it.
Abaqus, Nastran and LS-DYNA decks refuse the procedure by name (no public keyword mapping in this
slice).

### 3.4 What this is enough for

A 2D linear machine or actuator: air, coils (\(J_z\)), linear steel (\(\mu_r\)), linear magnets
(\(\mathbf{M}\)), a far-field box, force and torque on the rotor or armature. That is the
landable motor-simulation slice.

It is **not** yet a rotating-machine workflow (motion, nonlinear iron, stranded windings, 3D
end effects). Those are later phases of this RFC's track, each with their own issue.

## 4. Verification (theory, never another solver)

Every case is our own model in `tests/oracle/` or `crates/solver/tests/magnetostatic.rs`, cited
to a closed form (docs/verification.md).

1. **Infinite wire (Biot–Savart / Ampère).** A compact region of uniform \(J_z\) carrying total
   current \(I\), \(A_z=0\) on a far square. At a point in air, well outside the current and well
   inside the box, \(B_\theta=\mu_0 I/(2\pi r)\) (Griffiths §5.3.3). Linear triangles on a modest
   mesh recover this to a few percent; the oracle's tolerance sits above the discretization error
   measured in the solver tests.
2. **Two parallel wires.** Two square wires of side \(s=0.1\) m, centres \(d=0.5\) m apart, uniform
   \(J_z\) carrying \(I=1\) A each (\(\pm I\) for opposite currents), in free space: each box node is
   held at the free-space \(A_z\) of the two filaments, so the box does not change the answer. The
   force per unit length on one wire is \(\mu_0 I^2/(2\pi d)\,[1-(s/d)^4/30+(s/d)^8/45-\dots]\),
   repulsive for opposite currents and attractive for equal ones (Griffiths §5.2.2, the Ampère force;
   the bracket is the square's multipole correction, \(\langle z^4
angle=-s^4/60\)). The shell
   integral is compared to it.
3. **Uniform patch of \(A_z\).** A linear \(A_z=c y\) on a rectangle of constant \(\nu\) gives
   uniform \(B_x=c\) to machine precision (the magnetostatic patch test).

4. **A magnetized slab.** In a strip held at \(A_z=0\) on both sides, a magnet of permeability
   \(\mu_r\) over a fraction \(t\) has \(B=\mu_0 M(1-t)/(1-t+\mu_r t)\) (this checks \(\mathbf{M}/\mu_r\)),
   on triangles and quads, linear and quadratic.
5. **Oracle cases** (`tests/oracle/mag-*`, each with a mesh-convergence run in
   `crates/engine/tests/magnetostatic_oracle.rs`, so a tolerance comes from the measured error and
   rate): a straight wire (\(B=\mu_0 I/2\pi r\)) and a coaxial conductor (the field in each region),
   both in a circular box, where \(A_z=0\) at the radius is exact; an infinite cylinder magnetized
   across its axis (\(B=\mu_0 M/(1+\mu_r)\) inside, \(\mu_0 M/2\) for \(\mu_r=1\)); an iron C-core with an air gap
   (the gap field from the magnetic circuit, and the pull from the Maxwell stress).

The \(A_z=0\) box: for a wire at the centre of a circle of radius \(R\) the field is exactly the
free-space one (Ampère). A square box adds a harmonic term of order \((r/L)^4\) at the wire, which the
box-size study of the two-wire test measures. For two wires in an \(A_z=0\) box of half-width \(R\)
the circular-box estimate of the image sum (\(a=d/2\)) multiplies the filament force by \(1+4(a/R)^4\) for
equal currents and by \(1-4(a/R)^2\) for opposite ones; the box is therefore held at the free-space \(A_z\).

No result is compared to another CAE product, and no constant is fitted to one.

## 5. Later phases (not this slice)

- Nonlinear \(B\)–\(H\) (Picard on \(\nu(|B|)\), then Newton).
- Rotor motion: a sequence of magnetostatic steps at prescribed angles (frozen permeability),
  then a moving-band or mortar interface.
- Stranded windings: total current as a constraint, rather than a given \(J_z\).
- 3D magnetostatics: Nédélec \(\mathbf{A}\) with a gauge (Coulomb via tree-cotree or a
  regularisation), Maxwell stress on faces. The 2D \(A_z\) numbering is kept.
- Eddy currents (harmonic \(A_z\) with conductivity) and coupled Joule heating through the heat
  solver.

## 6. Open

- Whether a magnetostatic step should refuse `plane_stress` thickness other than 1 (this slice
  always reports per unit depth) or scale force by the thickness.
- Whether magnetization is stored as \(\mathbf{M}\) (A/m) or as remanence \(\mathbf{B}_r=\mu_0\mathbf{M}\)
  (T). The proposal is \(\mathbf{M}\), matching the weak form.

## 7. What lands with the first pull request

RFC, `Procedure::Magnetostatic`, `Load::CurrentDensity`, `BoundaryCondition::MagneticPotential`,
`Electromagnetic.magnetization`, `DofKind::Az`, `fem::magnetostatic`, `solve.magnetostatic`,
the infinite-wire and two-wire verifications, and the catalogue entry. Nonlinear iron, rotation
and 3D wait.

## 8. Axisymmetric continuum sections

For a surface of revolution the model coordinates are $(x,y)=(r,z)$. Use one
nodal $A_\phi$ in T·m, winding density $J_\phi$ in A/m² and remanent
$(M_r,M_z)$ in A/m. Positive current follows the right hand rule about $+z$.
The section selects this reduction of §1 before the scalar DOF layout is built.
A future 3D vector potential (§5) would need a separate edge layout and gauge.

Taking the cylindrical curl (Griffiths, 4th ed., §1.4.1) and applying the
Galerkin argument of §1 gives $C(u)=(-u_{,z},u_{,r}+u/r)$ and $B=C(A_\phi)$,

$$
K_{ij}=2\pi\int \nu C(N_i)\cdot C(N_j)\,r\,dr\,dz,\qquad
f_i=2\pi\int [J_\phi N_i+(M/\mu_r)\cdot C(N_i)]\,r\,dr\,dz.
$$

Only basis functions vanishing on the axis are admissible. Hold every axis
node at zero, including midside nodes. Regularity gives $B_r=0$ and
$B_z=2\partial_r A_\phi$ there. Evaluate the rational terms at interior
quadrature points with the mass rule. The axial component of §1's vacuum
stress on a body gives the total force in N,

$$
F_z=-2\pi\int (T_{zr}g_{,r}+T_{zz}g_{,z})\,r\,dr\,dz.
$$

The axis has zero surface area. All other sides of the body need a surrounding
layer of source-free air. Radial tractions cancel around a ring.
