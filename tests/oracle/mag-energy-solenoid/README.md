# Thick solenoid with a permeable core and an air gap

Model length $\ell=0.02$ m of an infinite solenoid with a core of radius
$a=0.01$ m, a gap out to $c=2a$ and a nonmagnetic winding of thickness $t$.
The three $(\mu_r,t/a)$ pairs are $(4,1)$, $(2,1)$ and $(4,1/2)$.
Keep $J_\phi t=10^4$ A/m fixed. Relative to the first case, the second
changes only the core energy and the third changes only the winding energy.

Apply Ampère's law and the linear material law in Griffiths,
[*Introduction to Electrodynamics*, 4th ed.](https://doi.org/10.1017/9781108333511),
§§5.3.3, 6.3.1, 6.4.1 and 7.2.4. Natural conditions impose $H_r=0$
at the ends and $H_z=0$ at the outer winding surface. With $J=J_\phi$,
$H_z=Jt$ for $r<c$ and $H_z=J(c+t-r)$ through the winding.
Integrating $\pi\ell r\mu H_z^2$ in each interval gives

$$
F=\frac{\pi\mu_0\ell(Jt)^2}{2},\quad
W_{\rm core}=F\mu_r a^2,\quad
W_{\rm gap}=F(c^2-a^2),\quad
W_{\rm winding}=F\left(\frac{2ct}{3}+\frac{t^2}{6}\right).
$$

The signed axis check is $B_z=\mu_0\mu_r Jt$.

## Mesh choice

The geometry, excitation and natural end conditions admit an axially
invariant solution. One row of Quad8 elements spans $\ell$ and represents
that dependence exactly. To see why radial refinement matters, integrate
$B_z=r^{-1}\partial_r(r A_\phi)$ in each region. A constant or linear
$B_z$ gives terms proportional to $r$ or $r^2$, plus an integration
constant divided by $r$. Regularity removes the latter in the core.
Flux matching generally retains it in the gap and winding. Quadratic
interpolation captures the polynomial terms and approximates the $1/r$ term.

Use radial width $a/n$ throughout. Edges at $a$ and $c$ keep the
permeability and current jumps on region boundaries. At $n=4$ the
half-width winding spans two elements.

At $n=16$ the radial width is 0.625 mm. The core and gap each have
16 elements. The winding has 16 elements for $t=a$ and eight for
$t=a/2$, giving 48 and 40 elements in total, respectively.

Use $\mu_0=4\pi\times10^{-7}$ H/m and sum the regional expressions for
the total over the modeled domain. The signed field is unscaled.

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
| Core (J), μr = 4, t/a = 1 | -0.11741 | -8.898228e-3 | -5.894341e-4 | -3.741419e-5 | 3.7070 | 3.9118 | 1.870955e-6 | 5.097739e-5 | 5.1e-5 |
| Gap (J), μr = 4, t/a = 1 | 0.097407 | 7.387354e-3 | 4.894323e-4 | 3.106791e-5 | 3.7060 | 3.9116 | -1.558228e-6 | 4.234090e-5 | 4.3e-5 |
| Winding (J), μr = 4, t/a = 1 | 0.0010328 | 6.892134e-5 | 4.379265e-6 | 2.747872e-7 | 3.9006 | 3.9750 | -3.958848e-9 | 3.523914e-7 | 3.6e-7 |
| Total (J), μr = 4, t/a = 1 | -0.020690 | -1.567937e-3 | -1.038672e-4 | -6.593043e-6 | 3.7072 | 3.9118 | 3.299011e-7 | 8.983581e-6 | 9.0e-6 |
| Bz (T), μr = 4, t/a = 1 | -0.058721 | -4.449213e-3 | -2.947175e-4 | -1.870710e-5 | 3.7075 | 3.9119 | 9.350364e-7 | 2.548771e-5 | 2.6e-5 |
| Core (J), μr = 2, t/a = 1 | -0.037944 | -2.885490e-3 | -1.913515e-4 | -1.214963e-5 | 3.7019 | 3.9102 | 6.194049e-7 | 1.658070e-5 | 1.7e-5 |
| Gap (J), μr = 2, t/a = 1 | 0.020681 | 1.556257e-3 | 1.028857e-4 | 6.527303e-6 | 3.7180 | 3.9148 | -3.148936e-7 | 8.867640e-6 | 8.9e-6 |
| Winding (J), μr = 2, t/a = 1 | -0.0044328 | -2.942994e-4 | -1.869256e-5 | -1.173102e-6 | 3.9084 | 3.9756 | 1.615177e-8 | 1.502719e-6 | 1.6e-6 |
| Total (J), μr = 2, t/a = 1 | -0.0031529 | -2.374859e-4 | -1.570534e-5 | -9.964632e-7 | 3.7165 | 3.9144 | 4.834886e-8 | 1.354364e-6 | 1.4e-6 |
| Bz (T), μr = 2, t/a = 1 | -0.018974 | -1.442755e-3 | -9.567581e-5 | -6.074820e-6 | 3.7020 | 3.9102 | 3.096527e-7 | 8.290244e-6 | 8.3e-6 |
| Core (J), μr = 4, t/a = 0.5 | -0.11590 | -8.797535e-3 | -5.830318e-4 | -3.701230e-5 | 3.7047 | 3.9111 | 1.865956e-6 | 5.046378e-5 | 5.1e-5 |
| Gap (J), μr = 4, t/a = 0.5 | 0.098920 | 7.488064e-3 | 4.958347e-4 | 3.146979e-5 | 3.7089 | 3.9124 | -1.563183e-6 | 4.285440e-5 | 4.3e-5 |
| Winding (J), μr = 4, t/a = 0.5 | -0.014807 | -9.865939e-4 | -6.273206e-5 | -3.938022e-6 | 3.9030 | 3.9739 | 5.789539e-8 | 5.052792e-6 | 5.1e-6 |
| Total (J), μr = 4, t/a = 0.5 | -0.023004 | -1.741594e-3 | -1.153373e-4 | -7.320556e-6 | 3.7087 | 3.9122 | 3.644090e-7 | 9.970615e-6 | 1.0e-5 |
| Bz (T), μr = 4, t/a = 0.5 | -0.057966 | -4.398864e-3 | -2.915163e-4 | -1.850615e-5 | 3.7051 | 3.9112 | 9.325493e-7 | 2.523093e-5 | 2.6e-5 |

The energy and axis field errors decrease by roughly a factor of 16
when the radial spacing halves from $n=8$ to $n=16$.
