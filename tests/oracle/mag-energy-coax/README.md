# Planar coaxial circuit with a solid inner conductor

Use a solid wire of radius $R=0.01$ m carrying $I=100$ A along $+z$ with a thin
return at $b$. The domains have $b/R=2$ and $3/2$ at the same current. In the
wire prescribe $J_z=I/(\pi R^2)$. Set $A_z(b)=0$ and use natural symmetry
conditions on both coordinate axes.

Zahn, [*Electromagnetic Field Theory*, §§6-5-4 and 6-5-5(b)](https://ocw.mit.edu/courses/res-6-002-electromagnetic-field-theory-a-problem-solving-approach-spring-2008/097c0d0ffd19513067e485f2b4d50ef7_MITRES_6_002S08_chapter6.pdf#page=64),
Eqs. (22)–(23) and (29)–(31), gives the field energy and the internal
contribution. Ampère's law gives $H_\phi=I\rho/(2\pi R^2)$ inside and
$I/(2\pi\rho)$ outside. Integrating $\pi\mu_0\rho H_\phi^2$ over each
radial interval gives

$$
W'_{\rm conductor}=\frac{\mu_0 I^2}{16\pi},\qquad
W'_{\rm air}=\frac{\mu_0 I^2}{4\pi}\ln(b/R).
$$

## Mesh choice

The potential depends only on $\rho$, so both coordinate axes have zero
normal derivative. Solve one quadrant and multiply its energies by four.
The current density jumps at $R$. Placing an element edge there keeps
each region's source and energy integral separate.

Use $n$ equal sectors and $n$ uniform radial layers in each of $[0,R]$
and $[R,b]$. Each sector starts with a Tri6 to avoid a collapsed edge
at the origin. Quad8 elements fill the remaining layers. Place the
circumferential midside nodes on the arcs. The quadratic basis represents
the quadratic interior potential on affine cells. Curved geometry and
the logarithmic potential in air still require refinement.

At $n=16$ the quadrant contains 512 elements in sectors of $5.625^\circ$.
The inner layers are 0.625 mm thick. The air layers are 0.625 mm thick
at $b/R=2$ and 0.3125 mm thick at $b/R=3/2$. Every mesh puts the signed field probe
at $(R/2,0)$. The displayed $B_y$ comes from extrapolated gradients.

Use $\mu_0=4\pi\times10^{-7}$ H/m and sum the regional expressions for
the total over the modeled domain. The signed field is unscaled.

## Reproduce the meshes

Run the [quadrant generator](../../../xtask/examples/magnetic_energy.rs)
from the repository root. Each recipe includes both outer radii and
the energy and field probes. The last command checks the production mesh.

```sh
mkdir -p target
for n in 2 4 8 16; do
    cargo run -q -p xtask --example magnetic_energy -- coax "$n" > "target/coax-$n.json"
done
cmp target/coax-16.json tests/oracle/mag-energy-coax/recipe.json
```

## Four-grid study and acceptance

Keep the physical parameters and probes fixed on $n=2,4,8,16$. Compare
the observed orders $p_8$ and $p_{16}$ on the two overlapping triplets
to assess sensitivity to the coarsest mesh. For each quantity $q$, fit
the signed relative error $e_n=q_n/q_{\rm analytic}-1=e_\infty+Cn^{-p}$.

$$
p_m=\log_2\left(\frac{e_{m/4}-e_{m/2}}{e_{m/2}-e_m}\right),\qquad
e_\infty=e_{16}+\frac{e_{16}-e_8}{2^{p_{16}}-1}.
$$

The oracle runs at $n=16$, so use the $4,8,16$ fit to estimate its
fine-grid error. Apply the three-grid safety
factor from P. J. Roache, “Perspective: A Method for Uniform Reporting
of Grid Refinement Studies,” *Journal of Fluids Engineering* **116**,
405–413 (1994), to the estimated discretization error and include the
magnitude of the extrapolated residual.

$$
A=|e_\infty|+1.25\,|e_{16}-e_\infty|.
$$

Round each $A$ upward to two significant digits for the analytic
tolerance. Errors, allowances and tolerances below are percentages.
The orders use unrounded data.

| Quantity and parameters | $e_2$ | $e_4$ | $e_8$ | $e_{16}$ | $p_8$ | $p_{16}$ | $e_\infty$ | $A$ | Tolerance |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Conductor (J/m), b/R = 2 | -0.18707 | -1.034328e-2 | -6.260296e-4 | -3.881159e-5 | 4.1848 | 4.0486 | -1.043394e-6 | 4.825364e-5 | 4.9e-5 |
| Air (J/m), b/R = 2 | -0.16688 | -1.058514e-2 | -6.642500e-4 | -4.155875e-5 | 3.9776 | 3.9939 | 1.422872e-7 | 5.226858e-5 | 5.3e-5 |
| Total (J/m), b/R = 2 | -0.17223 | -1.052103e-2 | -6.541189e-4 | -4.083056e-5 | 4.0346 | 4.0080 | -1.845695e-7 | 5.099206e-5 | 5.1e-5 |
| By (T), b/R = 2 | 3.8687 | 1.110716e0 | 2.874892e-1 | 7.219137e-2 | 1.7442 | 1.9350 | -4.056293e-3 | 9.936587e-2 | 1.0e-1 |
| Conductor (J/m), b/R = 1.5 | -0.18708 | -1.034332e-2 | -6.260297e-4 | -3.881159e-5 | 4.1849 | 4.0486 | -1.043526e-6 | 4.825361e-5 | 4.9e-5 |
| Air (J/m), b/R = 1.5 | -0.15779 | -9.946663e-3 | -6.230421e-4 | -3.896178e-5 | 3.9870 | 3.9967 | 7.343617e-8 | 4.886746e-5 | 4.9e-5 |
| Total (J/m), b/R = 1.5 | -0.16896 | -1.009795e-2 | -6.241816e-4 | -3.890450e-5 | 4.0677 | 4.0167 | -3.659797e-7 | 4.853913e-5 | 4.9e-5 |
| By (T), b/R = 1.5 | 3.8711 | 1.110713e0 | 2.874892e-1 | 7.219137e-2 | 1.7455 | 1.9350 | -4.056702e-3 | 9.936680e-2 | 1.0e-1 |

The recovered field converges at approximately second order. The regional
and total energies converge at approximately fourth order.
