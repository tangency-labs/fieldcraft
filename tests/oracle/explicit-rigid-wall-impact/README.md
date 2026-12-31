# Elastic bar impacting a meshed fixed rigid wall (explicit contact)

A deformable elastic `hex8` bar of length $L = 10\text{ m}$ and square cross-section $A = 0.1 \times 0.1\text{ m}^2$
($400 \times 1 \times 1$ reduced-integration elements, $E = 10^4\text{ Pa}$, $\nu = 0$, $\rho = 1\text{ kg/m}^3$,
wave speed $c = \sqrt{E/\rho} = 100\text{ m/s}$, mass $m = \rho A L = 0.1\text{ kg}$) approaches a meshed fixed
rigid wall block at $v_0 = -0.1\text{ m/s}$ along $x$ (initial kinetic energy $\frac{1}{2} m v_0^2 = 5 \times 10^{-4}\text{ J}$).

The wall is a single non-matching `hex8` block ($x \in [-1, 0]\text{ m}$, $y, z \in [-0.1, 0.2]\text{ m}$,
face area $0.3 \times 0.3\text{ m}^2$, dummy stiffness $E_{\text{wall}} = 10^{11}\text{ Pa}$, $\rho = 1\text{ kg/m}^3$)
kinematically coupled (`dofs: [1..6]`) to a fixed reference point `WallRP` at $(-0.5, 0.05, 0.05)\text{ m}$,
interacting with the bar's front face through a frictionless penalty contact pair (`impact`: `main: wall_face`,
`secondary: bar_front`).

By 1D elastic wave theory (Graff, *Wave Motion in Elastic Solids*, Dover 1991; Hughes, Taylor, Sackman,
Curnier & Kanoknukulchai, *A finite element method for a class of contact-impact problems*, 1976):
- Contact persists for the round-trip transit time $t_c = 2 L / c = 0.2\text{ s}$ with constant interface force
  $F = \rho c A |v_0| = 0.1\text{ N}$.
- After separation at $t_c = 0.2\text{ s}$, the bar rebounds elastically at $+0.1\text{ m/s}$, reaching
  $u_x(0, 0.4) = u_x(L, 0.4) = |v_0| (0.4 - 0.2) = 0.02\text{ m}$ with full kinetic-energy recovery and zero
  residual contact energy.
- The wholly rigid wall element carries identically zero stress, stays fixed at `WallRP`, contributes zero
  compliance to the contact penalty scale (which scales purely from the deformable bar), and is excluded from
  the CFL critical increment (enforced by `max_increments: 4000`, whereas an unexcluded $E_{\text{wall}} = 10^{11}\text{ Pa}$
  wall would require over $1.5 \times 10^5$ increments).
