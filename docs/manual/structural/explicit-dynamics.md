# Explicit dynamics

An explicit dynamic step computes the transient response of a solid, 2D continuum (`plane_stress`, `plane_strain`, `axisymmetric` without twist), 3D structural shell (`tri3`, `quad4`), truss, or 2-node beam model to impact, wave
propagation, short-duration loads and large, fast deformation. It integrates the equations of
motion with the central-difference scheme on a lumped mass matrix (including the 3 × 3 rotary inertia
and `SO(3)` nodal triad updates of shells and beams), so each time increment is one
pass over the elements, and the increment is bounded by the elements' highest frequencies. The
elements are updated Lagrangian with an objective stress rate; solid and 2D materials are
hypoelastic, J2 plastic with Johnson–Cook damage and element erosion, or hyperelastic; shells are
isotropic elastic or J2 plastic, with the same damage and erosion.

| | |
|---|---|
| **Commands** | `solve.explicit` (solve), `model.step.create` / `model.step.edit` (define), `interaction.rigid_wall`, `solve.history` (histories), `solve.probe` (frames) |
| **Step procedure** | `"explicit_dynamic"` |
| **Solver** | `crates/explicit` (CPU, f64) |
| **Method** | Central differences with variable increments (Belytschko, Liu, Moran & Elkhodary 2014, Box 6.1); Flanagan–Belytschko one-point hexahedron and 2D quadrilateral; constant-strain 2D triangle; Belytschko–Lin–Tsay one-point `quad4` shell and MITC3 `tri3` shell with `SO(3)` nodal triads; Bonet–Burton average nodal pressure tetrahedron; Belytschko–Schwer / Crisfield corotational 2-node Timoshenko & Euler–Bernoulli beams (`SO(3)` nodal triads) |
| **Verified by** | `crates/explicit/tests/*.rs`; oracle cases `bar-pressure-wave`, `bar-rigid-wall-impact`, `j2-uniaxial-explicit`, `explicit-neo-hookean-implicit`, `explicit-*` (contact) |

## Synopsis

```json
[
  {"command": "model.step.create", "params": {
    "name": "Impact",
    "procedure": {"type": "explicit_dynamic", "end_time": 0.001, "dt_scale": 0.9,
                  "history_nodes": "front",
                  "initial_velocities": [{"set": "bar", "velocity": [-190, 0, 0]}],
                  "rigid_walls": [{"set": "front", "point": [0, 0, 0], "normal": [1, 0, 0]}]},
    "output": ["displacement", "stress"]}},
  {"command": "solve.explicit", "params": {"step": "Impact"}}
]
```

## Parameters

Step procedure (`model.step.create`, `"type": "explicit_dynamic"`):

| Field | Value | Default | Meaning |
|---|---|---|---|
| `end_time` | > 0 | required | Duration of the step. |
| `dt_scale` | (0, 1] | 0.9 | Fraction of the stable time increment taken. |
| `max_increments` | 1 to 10⁹ | 10⁷ | Cap on the time increments; the run stops early and says so. |
| `output_interval` | > 0 | `end_time`/20 | Time between field frames; at most 10 000 frames over the step. |
| `history_interval` | > 0 | `end_time`/1000 | Time between history samples; at most 10⁶ samples. |
| `history_nodes` | set | none | Nodes whose displacement, velocity (and rotation/angular velocity on shell nodes) are recorded as histories (at most 1000 nodes). |
| `initial_velocities` | `[{"set", "velocity": [vx, vy, vz]}]` | none | Velocities at the start; a node in several sets takes the last one listed. |
| `rigid_walls` | `[{"set", "point", "normal", "friction"}]` | none | Fixed rigid planes the set's nodes cannot pass; the normal points to the side the nodes stay on ([contact](contact.md)). |
| `hourglass` | `{"type": "viscous" \| "stiffness", "coefficient"}` | viscous, 0.1 | Hourglass control of one-point hexahedra, 2D quadrilaterals, and 3D `quad4` shells; coefficient 0 to 0.25. |
| `bulk_viscosity` | `{"linear", "quadratic"}` | 0.06, 1.5 | Artificial bulk viscosity coefficients, each 0 to 10. |
| `nonlinear_geometry` | bool | `true` | Updated Lagrangian kinematics; `false` keeps the gradients of the undeformed mesh. |
| `stress_rate` | `"jaumann"` \| `"green_naghdi"` | `"jaumann"` | The objective stress rate of large deformation; with `nonlinear_geometry`, plastic shells refuse `"green_naghdi"`; their stress does not use the setting. |
| `mass_scaling` | `{"target_increment", "set"}` | none | Opt-in mass scaling to a target increment (> 0, at most `end_time`), over a set or every element. |

The lists of initial velocities and of rigid walls hold at most 10 000 entries each. `output` defaults
to `["displacement", "stress"]`; `"strain"` adds the strain to the frames.

Command `solve.explicit`:

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | name | the only explicit dynamic step | The step to solve. |
| `max_dofs` | integer | 6 000 000 | Cap on degrees of freedom; may only be lowered. |
| `max_increments` | integer | 10⁹ | Cap on increments; the step's own cap applies too. May only be lowered. |
| `max_output_values` | integer | 50 000 000 | Numbers kept in frames and histories together (8 bytes each); may only be lowered. |
| `max_contact_faces` | integer | 10 000 000 | Element faces of every contact surface together; may only be lowered. |
| `threads` | 1 to 256 | the session's | Changes the time, never the result. |

Material options (`model.material.create`): a `density` is required; `plastic` (bilinear
isotropic or kinematic, `table`, `johnson_cook` with `a`, `b`, `n`, `c`, `m`,
`reference_strain_rate`, `room_temperature`, `melt_temperature`, `specific_heat`,
`taylor_quinney` (default 0.9)); `damage: {"type": "johnson_cook", "d1", "d2", "d3", "d4", "d5"}`;
`erosion: {"plastic_strain"}`; `hyperelastic` as in [nonlinear static](nonlinear-static.md).

## Theory

### Central differences

With a diagonal (lumped, row-sum) mass M, Δtⁿ = ½(Δt^{n−½} + Δt^{n+½}):

```text
aⁿ       = M⁻¹ (f_ext + cⁿ − f_int(uⁿ, v^{n−½}))
v^{n+½}  = v^{n−½} + Δtⁿ aⁿ
u^{n+1}  = uⁿ + Δt^{n+½} v^{n+½}
```

cⁿ are the contact forces. The run starts from u = 0 and the initial velocities with the half
increment v^{½} = v⁰ + ½Δt^{½} a⁰. Loads act in full from the start of the step (forces,
tractions, pressure on the undeformed faces with consistent nodal forces, gravity and body forces
with the lumped weights, centrifugal loads); a displacement boundary condition with a value is
reached at constant velocity over the step (value / `end_time`), a zero value holds the node.

### Kinematics and stress update

With nonlinear geometry the elements are updated Lagrangian (Belytschko et al. 2014, ch. 4 and 6).
The strain and spin increments come from the displacement increment and the gradients of the
midpoint configuration x_{n−½} = X + uₙ − ½Δu,

```text
ΔG = (1/V) Σ_I Δu_I ⊗ b_I(x_{n−½})
```

which makes the update incrementally objective (Hughes & Winget 1980); the nodal forces use the
current configuration's gradients, f_iI = σ_ij b_jI(xₙ). The material state (stress, back stress,
accumulated strain, stiffness-form hourglass forces) is rotated with the increment's rotation (the
Cayley transform of the spin increment for the Jaumann rate, the increment of the polar rotation
for the Green–Naghdi rate, Flanagan & Taylor 1987), then the constitutive increment is added:
hypoelastic, or J2 radial return with Johnson–Cook damage. Orthotropic elasticity is updated in
the polar frame whichever rate the step names. Without nonlinear geometry both gradients are those
of the undeformed mesh: small-strain elasticity and plasticity.

### Elements

| Element | Formulation |
|---|---|
| hex8, reduced integration | One-point uniform-strain hexahedron with Flanagan–Belytschko hourglass control (1981) |
| tet4, full integration | Average nodal pressure tetrahedron (Bonet & Burton 1998), in rate form |
| quad4, reduced integration (`plane_stress`, `plane_strain`, `axisymmetric`) | One-point uniform-strain 2D quadrilateral with Flanagan–Belytschko hourglass control (`h = [1, −1, 1, −1]`), row-sum lumped mass, and updated thickness (`t` evolves with out-of-plane strain in nonlinear plane stress; `2πr` revolved volume and `b_θ = 2π ∫ N dA` in axisymmetric) |
| tri3, full integration (`plane_stress`, `plane_strain`, `axisymmetric`) | Constant-strain 2D triangle (`V/3` lumped mass in plane, exact `∫ N_I 2πr dA` in axisymmetric) with plane stress thickness evolution, plane strain (`ε_zz = 0`), or axisymmetric hoop strain |
| quad4, reduced integration (`shell`) | Belytschko–Lin–Tsay one-point structural shell (`6 DOFs/node`) with Flanagan–Belytschko orthogonal hourglass control on membrane (`u`, `v`), out-of-plane warping (`w`), and bending (`θ_x`, `θ_y`) modes, warped rigid links (Belytschko, Wong & Chiang 1992), and Hughes–Brezzi drilling |
| tri3, full integration (`shell`) | Flat `MITC3` triangular structural shell (`6 DOFs/node`) with assumed transverse shear strains and Hughes–Brezzi drilling |
| rod2 | Truss, lumped (HRZ) mass; corotational under nonlinear geometry, force along the current axis: strain (l − L)/L while elastic, ln(l/L) with a thinning section when the material is plastic |
| rod3 | Truss with small displacements, elastic (`K u`) or plastic |
| beam2 (`timoshenko`, `euler_bernoulli`) | Two-node structural beam (6 DOFs/node in 3D, `Ux, Uy, Rz` active in 2D planar models) with 3 × 3 lumped rotary inertia (half polar inertia about the beam axis, HRZ-scaled bending rotary inertia about the transverse axes) and Belytschko–Schwer / Crisfield corotational `SO(3)` nodal triads under nonlinear geometry |

**Rotational time integration.** For beam and other rotational nodes under nonlinear geometry, the body-frame Euler equations `J₀ Ω̇ = Rᵀ M − Ω × (J₀ Ω)` are advanced with a two-stage explicit midpoint (RK2) step on the staggered angular velocity and nodal triads are updated on `SO(3)` via `R ← exp(Δθ) R` (Belytschko, Liu, Moran & Elkhodary 2014, §6.2 and §9.4; Simo & Wong, *Int. J. Numer. Meth. Eng.* 31(1):19–52, 1991; Hairer, Lubich & Wanner, *Geometric Numerical Integration*, 2nd ed., Springer 2006, §IV.8). For small displacements, constant `J₀ ω̇ = M` is integrated directly.

**Hourglass control.** With the hourglass shape vectors γ_α of the current configuration and the
rates q̇_iα = Σ_I v_iI γ_αI, the generalized forces are Q_iα = C q̇_iα (viscous) or accumulate as
Q_iα += k Σ_I Δu_iI γ_αI (stiffness, rotated with the element), giving f_iI = Σ_α Q_iα γ_αI. The γ_α
are orthogonal to linear fields, so the forces do no work in a constant strain state. For a
hexahedron, with dimensionless coefficient κ, element size h = V / √(2 λ_max(Σ b bᵀ)), density ρ
and wave speed c:

```text
C = κ ρ c h² / 16     (damps a cube's hourglass modes at κ of critical at 2c/h)
k = κ ρ c² h / 16     (puts their frequency at √κ · 2c/h)
```

For a 2D quadrilateral of thickness t and element size h = V / √λ_max(Σ b bᵀ) (equal to the edge
length on a square), the single hourglass mode γ ([1, −1, 1, −1]ᵀ normalized orthogonally to linear
fields) uses:

```text
C = κ ρ c t h / 4     (viscous)
k = κ ρ c² t / 4      (stiffness)
```

These normalisations are FieldCraft's; the paper leaves the scale to the user.

**2D plane stress, plane strain and axisymmetric.** A 2D model carries two active degrees of freedom (`Ux`, `Uy`)
per node with `Uz = 0` constrained throughout. Under `plane_stress`, rate-form updates enforce
`σ_zz = 0` (exact condensation for elasticity, and bracketed secant/bisection `d_zz` for J2/Johnson–Cook flow),
while nonlinear geometry evolves thickness via `t_{n+1} = t_n exp(Δε_{zz})` (or solves `τ_zz(F_2D, λ_z) = 0`
for hyperelasticity). Under `plane_strain`, `t` stays constant with `ε_zz = 0`. Under `axisymmetric`
(without twist, revolved `2π` about Y with `x = r ≥ 0` and `y = z`), integrated gradients use
`2πr ∂N_I/∂r`, `2πr ∂N_I/∂z`, and `b_θI = ∫ (N_I/r) 2πr dA = 2π ∫ N_I dA` so the `r` factor cancels
`1/r` and elements touching the axis `r = 0` remain regular with strictly positive lumped masses
`V_I = ∫ N_I 2πr dA`; nodes on `r = 0` are automatically constrained to `u_r = 0`. Hourglass scaling
on axisymmetric `quad4` uses effective circumference `t_eff = V / A = 2π r̄`, and critical increments
use the mass-weighted 3D bound `ω² ≤ k λ_max(Σ b_I b_Iᵀ / m_I) / V` with wave speed `√(M/ρ)`.
Plane stress, plane strain, `rod2`, `beam2`, and discrete elements may share nodes in the same
plane model; axisymmetric models refuse mixing with plane, truss, or beam sections.

**3D structural shells (`quad4` reduced integration, `tri3` full integration).** Shell nodes carry
six active degrees of freedom (`Ux, Uy, Uz, Rx, Ry, Rz`) via `DofLayout`, so solids, trusses, and
shells can share nodes in the same 3D model (rotational BCs, `Symmetry` planes, `Load::Moment`,
`Load::Pressure` on shell faces, torsional springs/dashpots, and diagonal point-mass rotary inertia
all act on shell nodes). Sections use `points` (2–15) Gauss–Legendre integration across the offset
thickness `[e − t/2, e + t/2]`: one point samples only the mid-surface and integrates no bending
stiffness (`t³/12`), so `points < 2` is refused (the implicit shell integrates the section in closed
form, which the explicit shell does not). With `nonlinear_geometry: true`, nodal finite-rotation triads
`R ∈ SO(3)` are updated once per increment via `exp_so3(Δθ)` (`update_rotational_triads`) and
elements compute strains in a corotational frame constructed from the current node coordinates and
nodal triads (remaining objective under arbitrarily large 3D rigid rotations). Lumped translational
mass is `ρ t a_i` and isotropic rotary inertia is `ρ t max(t²/12 + e², A/12) a_i`
(Belytschko, Lin & Tsay 1984, §3; Hughes, Cohen & Haroun 1978), keeping flexural/drilling
frequencies comparable to membrane CFL bounds even on thin shells (`t ≪ √A`). For `quad4` shells,
Flanagan–Belytschko orthogonal hourglass control acts on the membrane (`u, v`), out-of-plane
warping (`w`, scaled by `κ_s G I_t / A` per Belytschko & Tsay 1983 and Belytschko, Lin
& Tsay 1984), and bending (`θ_x, θ_y`) modes in either viscous or stiffness form, and the closed-form
element spectral bound (`critical_frequency_bound`) accounts for membrane, bending, transverse
shear, drilling, and both stiffness and viscous hourglass stabilization (via the lagged-damping
criterion `(2/ω)(√(1 + ξ²) − ξ)` of Belytschko et al. 2014, §6.3).

**Average nodal pressure.** Each node's volumetric strain increment is the volume-weighted mean of
its tetrahedra's; each tetrahedron takes the mean of its nodes' as its own, so its pressure
increment is K times that mean while the deviator is its own. It does not lock when the material
is nearly incompressible or flows plastically.

**Bulk viscosity** (von Neumann & Richtmyer 1950; Wilkins 1980). In compression (ε̇ᵥ < 0) the
pressure

```text
q = ρ L (C_q L ε̇ᵥ² − C_l c ε̇ᵥ)
```

spreads shocks over a few elements and damps ringing behind wave fronts.

### Stable time increment

Each element's stable length L = 2c/ω_max comes from the bound on its highest frequency in its
current shape (`fieldcraft_fem::uniform`, with the element's lumped masses, plus the hourglass
stiffness when it is used), so without bulk viscosity its critical increment is 2/ω_max
(Belytschko et al. 2014, §6.3). With bulk viscosity

```text
Δt = L / (Q + √(Q² + c²)),   Q = C_l c + C_q L |ε̇ᵥ|
```

The elastic moduli bound the tangent moduli of plastic flow, so the bound holds for the inelastic
materials. The increment taken is `dt_scale` times the smallest over the elements.

Springs and dashpots have their own bound per degree of freedom: with ω² ≤ Σⱼ |Kᵢⱼ| / √(mᵢ mⱼ)
(Gershgorin, exact for one spring on one mass) and the same row sum D of the damping, central
differences with lagged damping are stable for Δt ≤ (2/ω)(√(1 + ξ²) − ξ), ξ = D/(2ω), which is
2/D for a dashpot alone (Belytschko et al. 2014, §6.3). Penalty contact never shortens the
increment ([contact](contact.md)).

A beam's bound covers its axial, torsional and bending modes (a 2D model keeps the axial mode and
the bending in the plane: it holds the others). The stiffnesses of the corotational force are those
of the reference length, so a deformed beam is bounded at the smaller of its chord and its
reference length. A rotational link acts on the node's rotary inertia, which turns with the node's
triad under nonlinear geometry and has products of inertia on a skew beam: it is bounded on the
smallest eigenvalue of that inertia (`1 / max row sum |J⁻¹|`), which holds for every orientation
(a diagonal inertia under small displacements keeps the axis-by-axis bound). Springs and a beam act
on the same degrees of freedom, so the largest squared frequency of the pair is at most the sum of
theirs: a beam adds the squared bound of the springs on its two nodes to its own, and the dashpots
on them damp the pair's increment as they damp a link's, (2/ω)(√(1 + ξ²) − ξ). Under nonlinear
geometry the increment also stays below `0.2 / ν` for the fastest rotating node, so the midpoint
step of the gyroscopic term (which multiplies a transverse perturbation of the angular velocity by
`√(1 + z⁴/4)` per increment, `z = Δt ν / 2`) stays within `1 + 2·10⁻⁵` per increment: `ν` is the
nutation frequency, at most `|Ω|` times the ratio of the largest to the smallest principal inertia
of the node (`|Ω|` for a symmetric inertia).

A shell's bound (membrane, bending, transverse shear, drilling and hourglass modes) adds, like a
beam's, the squared bound of the springs on its nodes (the springs and the shell act on the same
degrees of freedom, such as the drilling rotation), and the dashpots on them damp its increment as
they do a beam's; the spin limit above applies to shell nodes too.
The shell's force is the strain of the reference shape on the current frame (a
small-strain element in a large-motion frame, like the beam): it is not the gradient of an energy,
and its tangent stiffness grows by about `2λ − 1` under an in-plane stretch `λ`, which the bound
does not follow. Stretches of tens of percent are outside what an elastic shell is made for; a
plastic one follows them (next).

**Plastic trusses.** A truss whose material has plasticity keeps a material point (one for a rod2,
one per integration point for a rod3) in uniaxial stress: the radial return with Young's modulus in
place of 3G (Simo & Hughes 1998, §1.2), with the hardening, rate, heating and damage of the solids
and the triaxiality ±1/3.

- With `nonlinear_geometry` the strain that stresses it is ε = ln(l/L) − ε_th, with the thermal
  strain ε_th, and the section thins with the stretch. Plastic flow keeps the volume, so
  a l = A L exp(σ/3K + 3 ε_th) with the elastic volume strain σ/3K, and the axial force is σ a. The stress reported is the Cauchy stress. (An elastic truss keeps its area and
  reports (l − L)/L.)
- The force σ a falls, at a fixed temperature, from (1 + σ/3K) dσ/dε = σ on; without the small
  elastic volume strain σ/3K that is Considère's dσ/dε = σ: from there a chain of trusses strains
  in one element only, and its energy depends on that element's length.
- An integration point that fails (damage 1, or the erosion strain) carries no stress; the element
  erodes once they all have. A plastic truss does not buckle: compressed, it shortens along its axis.
- The stable increment follows the current length, area and stress.

**Plastic beams.** A beam whose material has plasticity keeps its section at mid-length as fibres,
each a material point in uniaxial stress like a truss's (Taylor, Filippou, Saritas & Auricchio 2003). A fibre at (y, z) strains by ε + z θ_y′ − y θ_z′, and the axial force and the bending moments
are the sums of the fibres' stresses, so axial force and bending about both axes interact.

- Rectangles, circles, pipes, I sections and boxes have fibres (64, or 32 for a pipe). Their area and second
  moments are the profile's exactly, so in small displacement the beam is the elastic one until it
  yields (with `nonlinear_geometry` its strain is logarithmic and its section thins, below). In pure
  bending about one principal axis the plastic moment is exact for the shapes with straight sides and
  within 0.7 % for the round ones; axial force or bending about both axes moves the neutral axis off
  the fibres' boundaries, where neither figure holds. A
  `general` profile gives no shape and is refused.
- Transverse shear and torsion stay elastic and do not enter the yield condition: a short beam that
  yields in shear, or a shaft that yields in torsion, is too strong.
- The section yields at mid-length. The moment at an element's ends can exceed the plastic moment by
  half the shear force times the element's length, so a cantilever of n elements loaded at its
  tip carries its collapse load times 1/(1 − 1/2n): 5 % too much with ten elements (under a pure end
  moment there is no shear force and no excess). Give a member several elements;
  one element bent into an S has no moment at its middle and never yields.
- With `nonlinear_geometry` the axial strain is ln(l/L) and the axial force falls with the section
  that plastic flow thins (a l = A L); bending keeps the undeformed section.
- A fibre that fails (damage 1, or the erosion strain) carries no stress and takes its share of the
  shear and torsional stiffness with it; the element erodes once every fibre has failed, and the
  internal energy reported then counts the work of its shear and twist too. It reports
  the largest plastic strain, damage and temperature of its fibres and the mean axial stress.

**Plastic shells.** A shell whose material has plasticity keeps one material point per station
through the thickness (Belytschko, Lin & Tsay 1984). Its stress stays in the element's frame, so the
stress rate setting does not change it: with `nonlinear_geometry` a step that asks for
`"green_naghdi"` is refused, and in small displacement either setting is taken. Each increment, station z takes the strain
increment Δε + z Δκ in the element's frame through the plane-stress J2 update (σ_z = 0, solved for
the strain through the thickness), and the section forces are N = Σ w σ and M = Σ w z σ.

- With `nonlinear_geometry`, Δε and Δκ are the change of the nodal coordinates and rotations in the
  element's frame on the geometry halfway through the increment: a rigid motion strains nothing and
  the strain is logarithmic. The thickness follows the mean strain through it (Hughes & Carnoy
  1983), so a stretched panel thins and carries less.
- Rate dependence, adiabatic heating and damage of Johnson–Cook act at each station. A station that
  fails (damage 1, or the erosion strain) carries no stress from then on and takes its share of the
  transverse shear and drilling stiffness with it; the element erodes once every station has failed.
  The internal energy reported then counts the work of the transverse shear and drilling too.
- The element reports the largest plastic strain, damage and temperature of its stations, the
  stress and strain of the last one (+e₃ side), and the first, middle and last stations as its
  bottom, middle and top stresses: Gauss points lie inside the surfaces (at 0.906 of the half
  thickness with five). With an even number of stations none lies in the middle: the middle stress
  is the mean of the two beside it.
- A table of the yield stress that falls faster than E/4(1 − ν) with plastic strain is refused: past
  that the plane-stress tangent in equal biaxial stress is larger than the elastic stiffness the
  stable increment is taken from.
- Transverse shear, drilling and hourglass control stay elastic, on the undeformed thickness, and do
  not enter the yield condition.
- Choose `points` for the bending: against the exact moment of an elastic–perfectly plastic section
  the rule is within 14 % with 3 stations, 5.2 % with 5, 2.7 % with 7, 1.7 % with 9 and 0.7 % with
  15, at any curvature up to ten times first yield. Membrane stretching is exact with any number.

### Materials

| Material | Explicit update |
|---|---|
| Isotropic elastic | Hypoelastic |
| Orthotropic elastic (engineering constants) | Hypoelastic in the polar frame; hex8 only (nodal-pressure tet4 refused) |
| J2 plastic, bilinear isotropic or kinematic, table | Radial return (Simo & Hughes 1998, §3.3): linear hardening in closed form, a table segment by segment |
| Johnson–Cook | σ_y = (A + B ε_pⁿ)(1 + C ln ε̇*)(1 − T*ᵐ), ε̇* = ε̇_p/ε̇₀ taken as at least 1, T* = (T − T_room)/(T_melt − T_room) clamped to [0, 1]; scalar Newton with bisection, at most 100 iterations |
| Hyperelastic (neo-Hookean, Mooney–Rivlin, Yeoh) | Total form on the shared finite-strain material point |

**Adiabatic heating.** With a `specific_heat`, plastic work heats a Johnson–Cook material,
ΔT = χ q Δε_p / (ρ c_p), χ the Taylor–Quinney fraction; the temperature used is that at the start
of the increment. Mass scaling keeps the physical density for this.

**Johnson–Cook damage** (Johnson & Cook 1985). D ← D + Δε_p / ε_f with

```text
ε_f = (D1 + D2 e^{D3 σ*})(1 + D4 ln ε̇*)(1 + D5 T*)
```

σ* the mean stress over the von Mises stress after the increment. A fracture strain below 10⁻⁶
counts as 10⁻⁶. The point has failed at D ≥ 1.

**Erosion** (Johnson & Stryk 1987; Belytschko & Lin 1987). An element whose material point fails
(damage 1) or reaches its material's `erosion.plastic_strain` is removed: it carries no stress
from then on, its nodes keep their mass and momentum, its internal energy at that moment is
reported, and its faces leave contact.

**Hyperelastic materials** use the shared finite-strain material point (`fieldcraft_fem::constitutive`)
in total form, objective by construction (no stress rate). The one-point hexahedron takes
F = I + ∂u/∂X, its mean over the undeformed element, and the Cauchy stress τ/J. The tetrahedron
takes the isochoric stress of its own F and the average nodal pressure of a decoupled material
(each node's U′(J_a) from its tetrahedra's volume ratio, the element's the mean of its nodes':
Bonet & Burton 1998 at finite strain), which does not lock when the material is nearly
incompressible. (Averaging J into an F-bar was unstable on the Kuhn mesh of the tests.) The stable
increment follows the tangent: each element's frequency bound is scaled by the ratio of its
tangent's largest normal stiffness, plus the stress, to the small-strain one. Logarithmic strain is
the strain output.

**Thermal strain.** A step's temperature loads strain every element: each element's mean nodal
temperature change from its material's reference is reached linearly over the step, so the thermal
strain α ΔT grows at the rate α ΔT / `end_time` (no thermal shock at the start). A truss or
a beam takes it along its axis and a shell in its plane, the same through the section: a
temperature difference through a shell or a beam does not bend it. The strain output is the
mechanical one. Springs, dashpots and point masses take none.

### Mass scaling

Opt-in per step: every continuum, 2-node beam, or 3D shell element (of the set, or of the model)
whose stable increment times the step's scale is below `target_increment` has its density raised by
(target / increment)², which brings its increment to the target. For solids, its lumped masses,
frequency bound and hourglass and bulk-viscosity scales follow; adiabatic heating keeps the
physical density. For beams and shells, both translational lumped mass and rotary inertia scale by
the same factor, so scaling a selected structural element can change its flexural and torsional
dynamic response in a mixed model. The kinetic energy of the added mass is reported
(`energy.added_kinetic`, part of the kinetic energy, so the balance holds). Mass scaling adds
inertia only: gravity and centrifugal loads keep the physical weight (density × volume), for
solids, beams and shells alike, so a scaled model accelerates less; use it for quasi-static runs.

### Energy account

The works of the internal, contact and external forces are integrated by the trapezoidal rule,
W += ½ Δu · (f^{n−1} + fⁿ) (exactly the strain energy for a linear elastic material); the
constraints' work as Δtⁿ rⁿ · ½(v^{n−½} + v^{n+½}) (exactly the kinetic energy their impulses add
or remove); the kinetic energy from vⁿ = v^{n−½} + ½Δt^{n−½} aⁿ. The balance

```text
kinetic + internal + hourglass + viscous + contact − external − constraint − initial kinetic
```

is zero when energy is conserved; it is reported relative to the largest energy in the account.

![One explicit increment: displacement update, internal and contact forces, velocity update, constraints and energies, with the half-step velocities](../../media/manual/explicit-dynamics-1.svg)

## Algorithm

1. **Build the system.** Resolve the model; refuse what the solver cannot take (see
   Limitations). Contact interfaces first: nodes that start inside a surface are moved onto it
   before the elements are built (or the run is refused), as each contact's
   `initial_penetration` says. Lump the masses (row sum) with point masses, apply mass scaling,
   set prescribed velocities, rigid walls, initial velocities and the constant load vector.
2. **Check the size.** Find every element's critical increment and the springs' bound. Refuse the
   run when the estimated increments `end_time / (scale · smallest)` exceed the cap (naming the
   controlling element), or when the frames and histories would exceed `max_output_values`.
3. **Increment** (Belytschko et al. 2014, Box 6.1):
   1. uⁿ = u^{n−1} + Δt^{n−½} v^{n−½}; tⁿ = t^{n−1} + Δt^{n−½};
   2. internal forces fⁿ from uⁿ (stresses, hourglass stiffness) and v^{n−½} (hourglass and bulk
      viscosity), and the next increment Δt^{n+½} = `dt_scale` · min_e Δt_e;
   3. contact forces cⁿ at uⁿ with the stable increment Δt^{n+½};
      v^{n+½} = v^{n−½} + Δtⁿ M⁻¹(f_ext + cⁿ − fⁿ); then the constraints: rigid walls set the
      normal velocity of a node that would cross its wall so it lands on it (Hughes et al. 1976),
      with Coulomb friction as a tangential impulse at most μ times the normal one; prescribed
      degrees of freedom take their velocity; an inclined symmetry plane removes its nodes'
      velocity along its normal (the mass-weighted projection onto the constraint). The change a
      constraint makes is the impulse of its reaction, rⁿ = M Δv / Δtⁿ;
   4. energies; erosion of failed elements; history samples and field frames when due.
4. **Stop** at `end_time`, or at the increment cap with `completed: false` and a warning. A
   solution that stops being finite, or an element that turns inside out, is an error naming the
   time and increment or the element.
5. **Report.** Warn when the energy balance is off by more than 1 % of the largest energy, when
   hourglass energy exceeds 10 % of the largest internal energy of the run, when elements eroded,
   when mass scaling added mass, and when a spring or dashpot limits the increment.

Elements are updated on threads, each owning its state, and their nodal forces are added in label
order; contact forces are added face by face in a fixed order. The same model gives the same
numbers bit for bit on any number of threads.

## Output

The reply of `solve.explicit`:

| Field | Content |
|---|---|
| `step`, `dofs`, `elements` | The step and the system's size |
| `increments`, `time`, `completed` | Increments taken, time reached, whether the step ended at `end_time` |
| `initial_increment` | The first increment (the scale times the smallest critical increment) |
| `controlling_elements` | Up to ten elements with the smallest critical increments, at rest and before the scale |
| `total_mass` | Model mass (point masses with their mean over the three directions) |
| `energy` | `kinetic`, `internal`, `hourglass`, `viscous`, `external`, `constraint`, `contact`, `added_kinetic`, `friction`, `plastic`, `eroded`, `balance` |
| `energy_balance` | The balance relative to the largest energy |
| `frames`, `history_samples` | Counts of field frames and history samples |
| `eroded` | Per eroded element: `label`, `time`, `failure` (damage or plastic strain), `internal_energy` |
| `contacts` | Per contact: nodes adjusted at the start, `peak_force` and `peak_time`, `first_contact`, `last_contact`, `max_penetration`, `friction` |
| `mass_scaling` | `target_increment`, `elements`, `added_mass`, `fraction` of the model's mass, added mass per section |
| `warnings` | As listed under Algorithm |

Field frames (`solve.probe` with `frame`, `results.frame`): per node displacement and velocity
(plus rotation vector and angular velocity when beams or shells are present; all of them need
`"displacement"` in the step's output); per element (one value each) the stress and, with `"strain"`
output, the accumulated strain (small strain: the strain; large deformation: the integral of the
rate of deformation, rotated with the material; hyperelastic: logarithmic), plus local beam end
section forces and moments (`N, V_y, V_z, T, M_y, M_z`; kept whatever the step's output, so a beam
probes without `"stress"`) and shell section forces and surface stresses (`ShellFrame`, with
`"stress"` output) in `solve.probe` (each value of a vector is shown in its own unit, and the
`units` entry of a beam's `ends` or a shell's `forces` names both: the shell's `N_x, N_y, N_xy,
Q_x, Q_y` are forces per length and its `M_x, M_y, M_xy` moments per length, in force units); with
plasticity the equivalent plastic strain, damage, temperature (NaN where the material has none) and
whether the element has eroded.

Histories (`solve.history`): time, increment, the energy account, total momentum, the sum of the
forces (and `constraint_moment` when rotational DOFs are active) of the boundary conditions and
rigid walls, the normal force across each contact, and the history nodes' displacement and velocity
(plus `rotation` and `angular_velocity` on beam and shell models).

## Worked example

The `drop-test` sample: an aluminium L-bracket dropped 2 m onto a rigid floor tilted 15°, so the
end of its foot strikes first. One-point hex8 elements with stiffness hourglass control, bilinear
plasticity, a rigid wall, gravity, and the energy account that checks the integration.

| | |
|---|---|
| **Geometry** | L-bracket: 60 × 40 mm foot, 50 mm upright, 8 mm thick, R6 fillet (SolidCraft, volume 32 949.2 mm³) |
| **Mesh** | 2 405 hex8 swept at 3 mm (`mesh.hex.generate`, `"method": "extrude"`), reduced integration, 3 192 nodes |
| **Material** | aluminium: E = 70 GPa, ν = 0.33, ρ = 2 700 kg/m³; bilinear plasticity, yield 240 MPa, hardening modulus 700 MPa, isotropic |
| **Initial conditions** | every node at √(2 g h) = 6 264.2 mm/s along −z (h = 2 000 mm, g = 9.81 m/s²) |
| **Loads, contact** | gravity; rigid wall through (60, 0, −0.1) mm with normal (−sin 15°, 0, cos 15°) |
| **Step** | `Drop`: explicit dynamic, `end_time` 1 ms, `output_interval` 50 µs, `history_interval` 5 µs, `hourglass` stiffness 0.05; `dt_scale` and bulk viscosity at their defaults (0.9; 0.06, 1.5) |
| **Units** | mm, t, s, N, MPa |

```json
[
  {"command": "file.sample", "params": {"name": "drop-test"}},
  {"command": "solve.explicit", "params": {"step": "Drop"}},
  {"command": "results.frame", "params": {"step": "Drop", "frame": 2}},
  {"command": "results.contour", "params": {"step": "Drop", "field": "von_mises"}},
  {"command": "results.deformed", "params": {"step": "Drop", "show": true, "scale": 1}}
]
```

Results from the `solve.explicit` reply (7.7 s, Apple M4 Max, CPU) and `results.frame`:

| Quantity | FieldCraft | Reference | Difference |
|---|---|---|---|
| `increments` to 1 ms | 10 119 (mean 9.88 × 10⁻⁸ s) | — | — |
| Smallest critical increment at rest (`controlling_elements`, elements 1158, 1159, …) | 1.1646 × 10⁻⁷ s | — | — |
| `initial_increment` | 9.8717 × 10⁻⁸ s | 0.9 × 1.1646 × 10⁻⁷ / (0.06 + √(1 + 0.06²)) = 9.871 × 10⁻⁸ s | < 0.01 % |
| `total_mass` | 8.8975 × 10⁻⁵ t | ρ V = 8.8963 × 10⁻⁵ t | +0.013 % |
| Kinetic energy at impact | — | ½ m v² = 1 745.7 mJ | — |
| `energy` at 1 ms: kinetic, internal, hourglass, viscous | 1 572.9, 152.0, 2.71, 15.2 mJ | — | — |
| `energy`: external (gravity), constraint (wall), plastic | 3.07, −5.89, 0 mJ | — | — |
| `energy_balance` | 1.4 × 10⁻⁵ | conserved | — |
| Largest von Mises stress over the frames | 129.2 MPa at 0.1 ms (frame 2, node 1107) | below the 240 MPa yield | — |

![The bracket 0.1 ms after striking the tilted floor, von Mises stress peaking at 129 MPa in the fillet](../../media/manual/examples/structural-explicit-dynamics.svg)

![The largest von Mises stress in each 50 µs frame of the drop](../../media/manual/explicit-dynamics-2.svg)

**What to look at.** At 0.1 ms the compression wave has left the struck end of the foot and the
upright's inertia bends the fillet, where the von Mises stress peaks.
It stays below yield in every frame, so the plastic energy is zero and the drop leaves no
permanent set. The time increment is set by the elements with the highest frequency (`controlling_elements`):
the initial increment is 0.9 of their critical increment, reduced by the
linear bulk viscosity term, and the mean increment over the run stays within 0.1 % of it. The
energy account closes to 1.4 × 10⁻⁵ of the largest energy: most of the impact energy is still
kinetic at 1 ms (the bracket pivots onto its foot), 152 mJ is elastic vibration, and the bulk
viscosity and hourglass control take 15.2 and 2.7 mJ.

## Verification

Oracle cases ([results](../../oracle.md)):

| Case | Reference | Quantity | Error | Tolerance |
|---|---|---|---|---|
| `bar-pressure-wave` | theory: 1D wave, σ = ρ c v | loaded-end displacement; particle velocity behind the front; energy balance | 0.034 %; 1.45 %; 1.5·10⁻³ | 1 %; 2 %; ± 0.01 |
| `bar-rigid-wall-impact` | theory: contact for 2L/c, rebound at v₀ | struck-end and far-end displacement; kinetic energy after the rebound | −0.46 %, −0.51 %; −0.54 % | 3 %; 2 % |
| `j2-uniaxial-explicit` | theory: logarithmic strain 0.2 | axial Cauchy stress; plastic strain | 0.00017 %; < 10⁻⁶ | 1 % |
| `explicit-neo-hookean-implicit` | the implicit nonlinear solver, quasi-static pull | lateral corner displacement; σ_xx | −0.092 %; 0.026 % | 0.5 % |

Contact cases (`explicit-bars-collision`, `explicit-contact-patch`, `explicit-sliding-block-*`)
are on the [contact](contact.md) page.

Tests in `crates/explicit/tests/`:

| Test | Check | Tolerance |
|---|---|---|
| `verification.rs::pressure_wave_in_a_hex_bar` | front at L − c t, σ = −p, σ = ρ c v; work of the load | front within 2 elements; 1 %; 0.5 % |
| `verification.rs::velocity_wave_in_a_tet_bar` | nodal-pressure tet4: front at c t, σ = −ρ c v | 3 elements; 2 % |
| `verification.rs::bar_rebounds_from_a_rigid_wall` | hex8 and tet4: contact for 2L/c, rebound at v₀, kinetic energy kept, wall force | 1 %; 1 %; > 0.99; 3 % |
| `one_d.rs::spring_mass_oscillation` | period 2π/ω, second-order phase error, energy | 10⁻⁴; 2·10⁻³ of amplitude; 10⁻³ |
| `one_d.rs::damped_decay_rate` | dashpot decay rate ξω and period | 1 %; 10⁻³ |
| `one_d.rs::velocity_wave_in_a_truss_bar` | rod2 at its own increment L/c: σ = −ρ c v | 1 % |
| `one_d.rs::whirling_mass_on_a_corotational_rod` | corotational rod keeps its length, carries m v²/L | — |
| `one_d.rs::mass_scaling_slows_the_waves_as_the_added_density_says` | scaled to twice a bar's increment: added mass 3×, increment 2×, added kinetic share ¾ | 10⁻⁹ |
| `large_deformation.rs::dienes_simple_shear_with_both_rates` | Dienes' closed forms to γ = 6, Jaumann and Green–Naghdi | 2·10⁻³ |
| `large_deformation.rs::rigid_rotation_turns_the_stress_with_the_body` | stress turns exactly through 90° | 10⁻¹² |
| `large_deformation.rs::j2_uniaxial_stress_strain_curve_and_unloading_at_large_strain` | σ = σ_y + H ε_p to ln λ = 0.3, elastic unloading | 10⁻⁶ |
| `large_deformation.rs::taylor_bar_recovers_its_yield_stress` | Taylor's estimate from the computed shape; energy balance | 25 %; 1 % |
| `large_deformation.rs::johnson_cook_impact_erodes_elements` | erosion reported, heating, balance, bit-identical runs | balance 2 % |
| `large_deformation.rs::damage_fails_an_element_at_its_fracture_strain` | failure at ε_p = D1, no stress after | 10⁻¹² |
| `hyperelastic.rs::hyperelastic_uniaxial_strain_matches_the_material_point` | three laws, hex8 and tet4, λ = 1.5 | 1 % |
| `thermal.rs` | free bar expands without stress; clamped bar carries −EαΔT up to yield | 2 % |
| `inclined_symmetry.rs` | turned symmetry planes move as the axis-aligned ones and the whole | 10⁻¹² |
| `plane_continuum.rs` | `quad4` & `tri3` (`plane_stress`, `plane_strain`): rigid motion, patch test, 90° objectivity, Dienes simple shear, J2 plasticity, Neo-Hookean, 1D plane wave & convergence, thickness, loads/BCs, mixed elements, energy/momentum balance, determinism & refusals | 2–4 % (wave); exact determinism |
| `axisymmetric.rs` | `quad4` & `tri3` (`axisymmetric` without twist): rigid axial motion, patch & pressure equilibrium, Lamé thick cylinder + convergence, solid cylinder on `r = 0` (automatic `u_r = 0`, centrifugal, thermal, J2, Neo-Hookean, energy balance), axial wave & `O(Δt²)` convergence, mass scaling, determinism & refusals | 1.5–4 % (Lamé, wave, centrifugal); exact determinism |
| `beams.rs` | `beam2` (`timoshenko`, `euler_bernoulli`): rigid translation & finite 3D `SO(3)` rotation objectivity, cantilever bending under tip force & moment, bending & torsional natural frequencies, full-circle large-rotation roll-up (`M = 2πEI/L`), planar mixed beam+`quad4` & 2D `I33` rotary inertia, rotational spring/dashpot & diagonal 3D rotary inertia, mass scaling, determinism & refusals | 2–3 % (deflection, frequency & roll-up); exact determinism |
| `shells.rs` | `quad4` & `tri3` 3D shells: 135° SO(3) objectivity (flat & warped), membrane/bending patch tests (offset & thickness points), Navier simply-supported plate static deflection & frequency, Scordelis–Lo roof benchmark, moments/rotary inertia/rotational springs/mass scaling, mixed solid+shell & beam+shell triad-once determinism & refusals (`points < 2`) | < 3.5 % (Navier & Scordelis–Lo); exact determinism |
| `thermal.rs::free_trusses_beams_and_shells_expand_without_stress` | tip moves by α ΔT L without stress, an offset shell without bending; small and large displacements | 2 % |
| `thermal.rs::clamped_trusses_beams_and_shells_carry_minus_e_alpha_dt_up_to_yield` | σ = −E α ΔT; past yield the bilinear curve at the strain α ΔT | 2 %; ε_p 10 % |
| `one_d.rs::a_yielding_truss_stops_a_mass` | rod2 and rod3: stopping stretch ½mv² = area under the bilinear curve, then the permanent stretch | 0.5 % |
| `one_d.rs::a_plastic_truss_stretches_and_turns` | 25 % stretch during a 37° turn: σ = (σ_y + H ε)/(1 + H/E), ε = ln(l/L); plastic work | 10⁻⁵; work 1 % |
| `beams.rs::a_plastic_beam_bends_to_its_moment_curvature_curve` | M/M_e = 3/2 − ½ (κ_e/κ)² of an ideally plastic rectangle, elastic unloading | 3 %; 1 % at 5 κ_e |
| `beams.rs::a_plastic_cantilever_carries_its_collapse_load` | M_p over the arm to the middle of the first of ten elements | 3 % |
| `beams.rs::a_torn_beams_energy_counts_its_twist_and_shear` | a beam twisted, or both its ends turned alike, while it is stretched to its erosion strain: the energy reported is larger by ½ (G J/L) θ², or 6 E I/(L (1 + Φ)) φ² | 1 % |
| `beams.rs::a_plastic_beam_stretches_thins_and_tears` | σ of the bilinear curve at ln(l/L) and N = σ A L/l at 25 % stretch; erosion time | 1e-5; 0.1 ms of 6.5 |
| `one_d.rs::a_plastic_truss_tears` | erosion time and energy, energy balance | balance 2 % |
| `shells.rs::a_plastic_shell_stretches_thins_and_turns` | 25 % equibiaxial stretch during a 90° turn, `quad4` and `tri3`: stress, thickness and plastic work of the bilinear curve | 10⁻⁵; work 1 % |
| `shells.rs::a_plastic_shell_bends_to_its_moment_curvature_curve` | elastic–perfectly plastic section with 15 stations: M/M_e = 3/2 − ½ (κ_e/κ)² to 5 κ_e; elastic unloading | 0.8 %; 10⁻⁶ |
| `shells.rs::a_torn_shells_energy_counts_its_shear_and_drilling` | a shell sheared, or turned in its plane, while it is stretched to its erosion strain: the energy reported is larger by ∫ k G t A γ dγ, or its drilling counterpart, `quad4` and `tri3` | 1 % |
| `shells.rs::a_plastic_strip_tears` | erosion of plastic shells, energy balance, thread independence | balance 2 % |
| `verification.rs::runs_are_bit_identical`, `caps_and_unsupported_models_are_errors` | determinism; caps and refusals | exact |

Pending: `taylor-bar` (copper, Wilkins & Guinan 1973) waits for the measured shapes to be
transcribed.

## Limitations

- Elements: one-point hex8 (reduced integration), full-integration tet4, one-point 2D quad4
  (reduced integration) and full-integration 2D tri3 (`plane_stress`, `plane_strain`,
  `axisymmetric` without twist), 3D Belytschko–Lin–Tsay `quad4` shell (reduced integration) and
  `MITC3` `tri3` shell (full integration), rod2, rod3, and two-node beams (`beam2`, Timoshenko and
  Euler–Bernoulli, linear or corotational `SO(3)`). Fully integrated or incompatible-mode
  hex8/quad4, reduced tet4/tri3/beam2, incompatible-mode beam2, `beam3`, hybrid sections,
  quadratic solids/2D elements (`tri6`, `quad8`), `generalized_plane_strain`, and `axisymmetric` with
  twist are refused. `rod3` is small-displacement only.
- Beams, shells and trusses require isotropic elastic or J2 plastic materials
  (orthotropic and hyperelastic beam or shell materials, plastic beams with a `general` profile, `pipe_pressure`, and single-point `points < 2` shell thickness integration are
  refused); in 2D planar models, beam orientations must lie along Z
  (`Ux, Uy, Rz` active) and applied moments must act about Z. 2D plane/axisymmetric sections cannot
  be mixed with 3D shells, and beam and axisymmetric sections cannot be mixed in one model. A 2D
  model takes Timoshenko beams only (an Euler–Bernoulli section is refused there by the model
  check), and a spring or dashpot about X or Y on a 2D beam node is refused (only rotation about Z
  is active).
- The corotational beam takes small rotations of its ends relative to the element's frame (bending
  or twist of the element itself, not the motion of the beam; Crisfield 1990, Battini & Pacoste
  2002), and its accuracy falls with them well before a quarter turn. The rotation of each end
  relative to that frame must stay below 81° (0.45 π). Near a quarter turn the frame (the mean
  section direction projected normal to the chord) changes side, and near a half turn the
  principal logarithm of the end rotation jumps, so the element is refused with "refine the
  mesh" instead of returning a force that could reverse. No increment crosses the 81°–99° band
  unseen: a node turns by at most 0.2 rad per increment (the spin limit of the increment). Its spatial moments are the local ones rotated to global axes, which are the
  work-conjugates of the local rotations to first order: a closed cycle of finite local rotations
  returns the elastic energy to second order in them, which is the small-strain assumption.
- With nonlinear geometry in 3D a rotational spring reads the rotation vector of its node's triad
  (the `rotation` result), not the sum of the increments; the run stops with an error when that
  node turns past 162° (0.9 π), where the vector is no longer continuous. A 2D model keeps the sum
  of the increments about Z, which is exact.
- Mass scaling does not scale gravity and centrifugal loads (see Mass scaling).
- Contact on 2D continuum models and 3D shells is refused (contact acts on `hex8` and `tet4`
  faces): a named surface that holds shell faces is refused, and a general contact without a surface
  takes the exterior faces of the solid elements only, so the shells of a mixed model are left out of
  it. 2D rigid walls, edge pressures (`Load::Pressure` on planar edges), `Symmetry`, and
  `Frictionless` BCs require in-plane (`z = 0`) normals and zero out-of-plane (`Uz`, `Rx`, `Ry`)
  motion.
- Orthotropic materials are refused on nodal-pressure tet4, beams, and shells, and with plasticity,
  damage or erosion; orthotropic thermal expansion is refused.
- Hyperelastic materials need nonlinear geometry and take no thermal strain (both refused by
  name).
- Couplings, ties, boundary conditions and loads on reference points, temperature boundary
  conditions, and heat loads are refused. Applied moments, rotary inertia (diagonal `I11`, `I22`,
  `I33` in 3D, or `I33` about Z on 2D planar beam nodes; off-diagonal inertia is refused), and
  rotational springs/dashpots require nodes with rotational degrees of freedom (`beam2` or `shell`).
- Pressure loads act on the undeformed faces with constant magnitude.
- The faces exposed by eroded elements do not join contact.
- Every material needs a density.

## Implementation

- `crates/explicit/src/integrate.rs`: `solve_explicit`, the time loop, constraints, energy
  account, output schedule, warnings.
- `crates/explicit/src/elements.rs`: hexahedron, tetrahedron, 2D quadrilateral, 2D triangle, and
  3D shell (`tri3`, `quad4`) forces, `SO(3)` nodal triad updates, stress update, plane-stress
  condensation and thickness evolution, hourglass, bulk viscosity, critical increments, erosion (`Failure`).
- `crates/explicit/src/system.rs`: the explicit system from the model (`DofLayout`), materials, refusals, mass
  scaling, loads, temperatures, prescribed velocities.
- `crates/explicit/src/discrete.rs`: trusses, point masses, isotropic rotary inertia, springs and dashpots.
- `crates/explicit/src/contact.rs`: penalty contact ([contact](contact.md)).
- `crates/explicit/src/result.rs`: `ExplicitResult`, `Energies`, `Frame`, `History`, `ShellFrame`.
- `crates/fem/src/shell.rs`: `ExplicitShell` kernels, thickness quadrature, corotational kinematics, frequency bounds.
- `crates/fem/src/plasticity.rs`: `J2::radial_return`, Johnson–Cook flow and damage.
- `crates/fem/src/rotation.rs`, `crates/fem/src/uniform.rs`: objective rotations, frequency
  bounds.
- `crates/model/src/steps.rs`: `ExplicitDynamic`, `Hourglass`, `BulkViscosity`, `MassScaling`,
  `StressRate`.

## References

- T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary. *Nonlinear Finite Elements for Continua and Structures*, 2nd ed., Wiley 2014.
- D. P. Flanagan, T. Belytschko. IJNME 17(5):679–706, 1981 (uniform strain hexahedron and hourglass control).
- R. L. Taylor, F. C. Filippou, A. Saritas, F. Auricchio. *A mixed finite element method for beam and frame problems.* Comput. Mech. 31:192–203, 2003.
- M. A. Crisfield. *A consistent co-rotational formulation for non-linear, three-dimensional, beam-elements.* CMAME 81(2):131–150, 1990.
- A. Battini, C. Pacoste. *Co-rotational beam elements with warping effects in instability problems.* CMAME 191(17–18):1755–1789, 2002.
- J. Bonet, A. J. Burton. *A simple average nodal pressure tetrahedral element for incompressible and nearly incompressible dynamic explicit applications.* Commun. Numer. Methods Eng. 14(5):437–449, 1998. doi:[10.1002/(SICI)1099-0887(199805)14:5<437::AID-CNM162>3.0.CO;2-W](https://doi.org/10.1002/(SICI)1099-0887(199805)14:5%3C437::AID-CNM162%3E3.0.CO;2-W)
- T. J. R. Hughes, J. Winget. IJNME 15(12):1862–1867, 1980 (incrementally objective integration).
- D. P. Flanagan, L. M. Taylor. CMAME 62(3):305–320, 1987 (Green–Naghdi rate).
- J. von Neumann, R. D. Richtmyer. J. Appl. Phys. 21(3):232–237, 1950.
- M. L. Wilkins. J. Comput. Phys. 36(3):281–303, 1980.
- T. J. R. Hughes, R. L. Taylor, J. L. Sackman, A. Curnier, W. Kanoknukulchai. *A finite element method for a class of contact-impact problems.* CMAME 8(3):249–276, 1976.
- J. C. Simo, T. J. R. Hughes. *Computational Inelasticity*, Springer 1998.
- G. R. Johnson, W. H. Cook. *A constitutive model and data for metals subjected to large strains, high strain rates and high temperatures.* Proc. 7th Int. Symp. on Ballistics, The Hague, 541–547, 1983.
- G. R. Johnson, W. H. Cook. *Fracture characteristics of three metals subjected to various strains, strain rates, temperatures and pressures.* Eng. Fract. Mech. 21(1):31–48, 1985. doi:[10.1016/0013-7944(85)90052-9](https://doi.org/10.1016/0013-7944(85)90052-9)
- G. R. Johnson, R. A. Stryk. *Eroding interface and improved tetrahedral element algorithms for high-velocity impact computations in three dimensions.* Int. J. Impact Eng. 5:411–421, 1987. doi:[10.1016/0734-743X(87)90057-1](https://doi.org/10.1016/0734-743X(87)90057-1)
- T. Belytschko, J. I. Lin. *A three-dimensional impact-penetration algorithm with erosion.* Int. J. Impact Eng. 5:111–127, 1987. doi:[10.1016/0734-743X(87)90033-9](https://doi.org/10.1016/0734-743X(87)90033-9)
- T. Belytschko, C.-S. Tsay. *A stabilization procedure for the quadrilateral plate element with one-point quadrature.* IJNME 19(3):405–419, 1983.
- T. Belytschko, J. I. Lin, C.-S. Tsay. *Explicit algorithms for the nonlinear dynamics of shells.* CMAME 42(2):225–251, 1984.
- T. Belytschko, B. L. Wong, H.-Y. Chiang. *Advances in one-point quadrature shell elements.* CMAME 96(1):93–107, 1992.
- T. J. R. Hughes, M. Cohen, M. Haroun. *Reduced and selective integration techniques in the finite element analysis of plates.* Nucl. Eng. Des. 46(1):203–222, 1978.
- T. J. R. Hughes, F. Brezzi. *On drilling degrees of freedom.* CMAME 72(1):105–121, 1989.
- T. J. R. Hughes, E. Carnoy. *Nonlinear finite element shell formulation accounting for large membrane strains.* CMAME 39(1):69–82, 1983.
- P.-S. Lee, K.-J. Bathe. *Development of MITC isotropic triangular shell finite elements.* Comput. Struct. 82(11–13):945–962, 2004.
