# Torsional oscillation of a deformable shaft with a meshed rigid flywheel (explicit)

A clamped circular `beam2` shaft of length $L = 1.0\text{ m}$ ($10$ elements, radius $R = 0.05\text{ m}$,
$E = 2\times 10^5\text{ Pa}$, $\nu = 0.25$, $G = 8\times 10^4\text{ Pa}$, $\rho = 100\text{ kg/m}^3$,
$J_p = \frac{\pi}{2} R^4$, $I_{\text{shaft}} = \rho J_p L$) is fixed at $x = 0$ and kinematically
coupled (`dofs: [1..6]`) at $x = 1\text{ m}$ to a reference point `FlywheelRP` together with a meshed
$1 \times 16 \times 16$ `hex8` rigid flywheel ($x \in [1.0, 1.1]\text{ m}$, $y, z \in [-0.2, 0.2]\text{ m}$,
$\rho_{\text{fly}} = 1000\text{ kg/m}^3$, $M_{\text{fly}} = 16\text{ kg}$,
$I_{\text{fly}} = \frac{1}{12} M_{\text{fly}} (a_y^2 + a_z^2) = \frac{32}{75}\text{ kg}\cdot\text{m}^2$,
and dummy stiffness $E_{\text{fly}} = 10^{11}\text{ Pa}$).

A step torque $T_0 = \frac{1}{2} G J_p / L = \frac{\pi}{8}\text{ N}\cdot\text{m}$ about $x$ is applied
to `FlywheelRP` and integrated in explicit dynamics (`nonlinear_geometry: true`, `dt_scale: 0.8`) to the
analytical fundamental half-period $T_{1/2} = \pi / \omega_1 = 2.3164119728\text{ s}$, where $\beta_1$
solves the continuous shaft–flywheel frequency equation $\beta_1 \tan \beta_1 = I_{\text{shaft}} / I_{\text{fly}}$
(Timoshenko, Young & Weaver, *Vibration Problems in Engineering*, 4th ed., Wiley 1974).

At $t = T_{1/2}$:
- The flywheel reaches peak twist $\theta_x(T_{1/2}) = 0.9999999389\text{ rad}$ ($\approx 57.3^\circ$,
  close to the single-mode $2 T_0 L / (G J_p) = 1.0\text{ rad}$).
- The rim node at $(1.0, 0.2, 0.0)$ follows exact finite $\mathrm{SO}(3)$ rotation:
  $u_y = 0.2(\cos \theta_x - 1) = -0.0919395285\text{ m}$ (linearised theory gives $0$) and
  $u_z = 0.2 \sin \theta_x = 0.1682941904\text{ m}$ (linearised theory gives $0.2\text{ m}$).
- The wholly rigid flywheel `hex8` elements carry zero stress and are excluded from the critical time
  increment (which stays governed by the deformable shaft at $\Delta t \approx 1.1\times 10^{-3}\text{ s}$
  rather than the dummy $E_{\text{fly}} = 10^{11}\text{ Pa}$'s $\sim 1.8\times 10^{-6}\text{ s}$,
  enforced by `max_increments: 10000`).
