# Transversely magnetized infinite cylinder in a finite air domain

The infinite cylinder has radius $R=0.01$ m, $\mu_r=1$, and uniform
$M_x=B_0/\mu_0$ with $B_0=0.9$ T. There is no free current. Hold the
magnet fixed and compare $b/R=2$ and $3/2$. Set $A_z=0$ along $y=0$
and use natural symmetry at $x=0$. At the outer arc prescribe
$A_z=(B_0 y/2)(R/b)^2$.

See Zahn, [ch. 5, problem 32(c)](https://ocw.mit.edu/courses/res-6-002-electromagnetic-field-theory-a-problem-solving-approach-spring-2008/MITRES_6_002S08_chapter5.pdf),
and McDonald, [*Long Rod with Uniform Magnetization Transverse to its Axis*](https://kirkmcd.princeton.edu/examples/magrod.pdf),
§2.1, Eqs. (10), (12) and (20). Inside, $B_x=B_0/2$ at the center.
Outside, $|\mathbf B|=(B_0/2)(R/\rho)^2$. Integrating $B^2/(2\mu_0)$
over the disk and the annulus gives

$$
W'_{\rm magnet}=\frac{\pi R^2 B_0^2}{8\mu_0},\qquad
W'_{\rm air}=W'_{\rm magnet}\left[1-(R/b)^2\right].
$$

## Mesh choice

$A_z$ is odd in $y$ and even in $x$. The two symmetry conditions therefore
recover a quarter of the cross section. Multiply its energies by four.
The interior potential is linear, while the exterior field falls as
$\rho^{-2}$. Place a ring of edges at $R$ so the jump in magnetization
and the boundary between the two energy sums coincide.

Use $n$ equal sectors in the quadrant and $n$ uniform radial layers in
each of $[0,R]$ and $[R,b]$. A Tri6 closes each sector at the origin
without collapsing a quadrilateral. Quad8 elements fill the other layers.
Circumferential midside nodes lie on the arcs to approximate both the
magnet surface and the prescribed outer trace with quadratic edges.

At $n=16$ the quadrant contains 512 elements in sectors of $5.625^\circ$.
The inner layers are 0.625 mm thick. The air layers are 0.625 mm thick
at $b/R=2$ and 0.3125 mm thick at $b/R=3/2$. Both cases share the magnet mesh
and the field probe at the center.

Use $\mu_0=4\pi\times10^{-7}$ H/m and sum the regional expressions for
the total over the modeled domain. The signed field is unscaled.

## Reproduce the meshes

Run the [quadrant generator](../../../xtask/examples/magnetic_energy.rs)
from the repository root. Each recipe includes both outer radii and
the energy and field probes. The last command checks the production mesh.

```sh
mkdir -p target
for n in 2 4 8 16; do
    cargo run -q -p xtask --example magnetic_energy -- cylinder "$n" > "target/cylinder-$n.json"
done
cmp target/cylinder-16.json tests/oracle/mag-energy-cylinder/recipe.json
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
| Magnet (J/m), b/R = 2 | -0.11839 | -7.914970e-3 | -5.057924e-4 | -3.180432e-5 | 3.8983 | 3.9664 | 5.905592e-7 | 4.108416e-5 | 4.2e-5 |
| Air (J/m), b/R = 2 | -0.077858 | -4.932402e-3 | -3.093079e-4 | -1.934797e-5 | 3.9795 | 3.9949 | 5.525392e-8 | 2.430929e-5 | 2.5e-5 |
| Total (J/m), b/R = 2 | -0.10102 | -6.636727e-3 | -4.215848e-4 | -2.646589e-5 | 3.9247 | 3.9754 | 3.585624e-7 | 3.388913e-5 | 3.4e-5 |
| Bx (T), b/R = 2 | -0.017625 | -1.468860e-3 | -9.823290e-5 | -6.228168e-6 | 3.5592 | 3.8970 | 3.921387e-7 | 8.667521e-6 | 8.7e-6 |
| Magnet (J/m), b/R = 1.5 | -0.080883 | -5.117622e-3 | -3.208972e-4 | -2.007279e-5 | 3.9814 | 3.9951 | 5.561887e-8 | 2.521613e-5 | 2.6e-5 |
| Air (J/m), b/R = 1.5 | -0.077851 | -4.931915e-3 | -3.093007e-4 | -1.934790e-5 | 3.9795 | 3.9948 | 5.648907e-8 | 2.431198e-5 | 2.5e-5 |
| Total (J/m), b/R = 1.5 | -0.079800 | -5.051298e-3 | -3.167556e-4 | -1.981390e-5 | 3.9808 | 3.9950 | 5.592950e-8 | 2.489322e-5 | 2.5e-5 |
| Bx (T), b/R = 1.5 | -0.0037700 | -1.019900e-4 | -5.802972e-6 | -3.624593e-7 | 5.2530 | 4.1440 | -3.628483e-8 | 4.440029e-7 | 4.5e-7 |

The center field and energies converge at approximately fourth order.
The center field at $b/R=1.5$ had an apparent order of 5.25 on the
coarser $2,4,8$ grids. The finer grids give a more consistent estimate.
