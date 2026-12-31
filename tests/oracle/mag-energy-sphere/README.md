# Axially magnetized sphere in a finite air domain

The sphere has radius $R=0.01$ m, $\mu_r=1$, and uniform $M_z=B_0/\mu_0$
with $B_0=0.9$ T. There is no free current. Hold the magnet fixed and
compare $b/R=2$ and $3/2$. Set $A_\phi=(B_0 r/3)(R/b)^3$ at the outer arc,
where $r$ is cylindrical radius. The axis is regular and the equator uses
natural symmetry.

Jackson, *Classical Electrodynamics*, 3rd ed., §5.10, and
[Zahn, §5-7-2(iii), Eq. (19)](https://ocw.mit.edu/courses/res-6-002-electromagnetic-field-theory-a-problem-solving-approach-spring-2008/MITRES_6_002S08_chapter5.pdf#page=55)
give the interior field and exterior dipole. At the center check
$B_z=2B_0/3$. In spherical coordinates the exterior squared field is
$(B_0/3)^2(R/\rho)^6(1+3\cos^2\theta)$. Its angular factor integrates
to $8\pi$. Integrating $B^2/(2\mu_0)$ to $b$ gives

$$
V=\frac{4\pi R^3}{3},\qquad
W_{\rm magnet}=\frac{2B_0^2 V}{9\mu_0},\qquad
W_{\rm air}=\frac{W_{\rm magnet}}2\left[1-(R/b)^3\right].
$$

## Mesh choice

$A_\phi$ vanishes on the axis and is even in $z$. Revolving the
meridional quadrant gives the upper hemisphere, so double its energies.
The signed field at the center also checks the regular axis limit.
In the exterior, both the dipole's $\rho^{-3}$ radial decay and its
angular variation enter the energy. Refine both directions together.

Use $n$ equal angular sectors and $n$ uniform radial layers in each of
$[0,R]$ and $[R,b]$. The ring at $R$ separates the magnet from the air.
Each sector starts with a Tri6 at the origin, avoiding a collapsed edge.
Quad8 elements fill the remaining layers, with circumferential midside
nodes on the arcs to approximate the spherical surfaces.

At $n=16$ the quadrant contains 512 elements in sectors of $5.625^\circ$.
The inner layers are 0.625 mm thick. The air layers are 0.625 mm thick
at $b/R=2$ and 0.3125 mm thick at $b/R=3/2$. Both cases share the same interior mesh.

Use $\mu_0=4\pi\times10^{-7}$ H/m and sum the regional expressions for
the total over the modeled domain. The signed field is unscaled.

## Reproduce the meshes

Run the [quadrant generator](../../../xtask/examples/magnetic_energy.rs)
from the repository root. Each recipe includes both outer radii and
the energy and field probes. The last command checks the production mesh.

```sh
mkdir -p target
for n in 2 4 8 16; do
    cargo run -q -p xtask --example magnetic_energy -- sphere "$n" > "target/sphere-$n.json"
done
cmp target/sphere-16.json tests/oracle/mag-energy-sphere/recipe.json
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
| Magnet (J), b/R = 2 | -0.45982 | -3.419062e-2 | -2.262223e-3 | -1.436103e-4 | 3.7367 | 3.9136 | 6.961762e-6 | 1.951768e-4 | 2.0e-4 |
| Air (J), b/R = 2 | 0.079617 | 7.922984e-3 | 5.638678e-4 | 3.646162e-5 | 3.2842 | 3.8025 | -4.253992e-6 | 5.514851e-5 | 5.6e-5 |
| Total (J), b/R = 2 | -0.29564 | -2.137344e-2 | -1.402108e-3 | -8.880578e-5 | 3.7796 | 3.9267 | 3.635071e-6 | 1.191861e-4 | 1.2e-4 |
| Bz (T), b/R = 2 | -0.15010 | -1.319048e-2 | -8.990955e-4 | -5.729541e-5 | 3.4775 | 3.8680 | 4.595671e-6 | 8.195952e-5 | 8.2e-5 |
| Magnet (J), b/R = 1.5 | -0.14447 | -9.134983e-3 | -5.731465e-4 | -3.585850e-5 | 3.9824 | 3.9942 | 1.159089e-7 | 4.508391e-5 | 4.6e-5 |
| Air (J), b/R = 1.5 | -0.095588 | -6.140124e-3 | -3.859994e-4 | -2.415853e-5 | 3.9584 | 3.9912 | 1.222460e-7 | 3.047322e-5 | 3.1e-5 |
| Total (J), b/R = 1.5 | -0.13174 | -8.355499e-3 | -5.244370e-4 | -3.281330e-5 | 3.9779 | 3.9936 | 1.175335e-7 | 4.128108e-5 | 4.2e-5 |
| Bz (T), b/R = 1.5 | -0.012994 | -8.610009e-4 | -5.469276e-5 | -3.419939e-6 | 3.9115 | 3.9751 | 6.188783e-8 | 4.414172e-6 | 4.5e-6 |

At $b/R=2$ the $2,4,8$ fit predicts an air energy error of
$-0.00019152\%$ at $n=16$. The measured error is $+0.00003646\%$.
The observed order rises from 3.28 to 3.80 as the coarsest mesh drops
out of the fit.

At $b/R=2$ the air energy error stays positive while the magnet energy
error stays negative. The separate region checks expose this cancellation
in the total.
