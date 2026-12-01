# Actuator disk in an open duct: confined Rankine–Froude momentum theory

Verifies the lattice-Boltzmann cylindrical actuator-disk momentum-source zone
(`model.fluid_domain.actuator_disk`, Guo et al. 2002 discrete forcing) against
confined 1D actuator-disk momentum theory (Rankine 1865; Froude 1889; Glauert 1935;
Garrett & Cummins, *J. Fluid Mech.* 588:243–251, 2007, §2) and control-volume
global momentum balance:

1. **Open slip-walled duct (`OpenDuctRun`):** A circular actuator disk
   ($R = 4.5\text{ m}$, thickness $h = 2\text{ m}$, discrete cross-section
   $A_{\text{eff}} = 60\text{ m}^2$, thrust $T = 0.072\text{ N}$,
   $\Delta p_t = T / A_{\text{eff}} = 0.0012\text{ Pa}$) in a $56 \times 28 \times 28\text{ m}$
   slip-walled duct ($A_c = 784\text{ m}^2$, blockage ratio
   $B = A_{\text{eff}} / A_c = 60 / 784 \approx 7.653\%$) with uniform free-stream
   velocity $u_0 = 0.04\text{ m/s}$, $\rho = 1\text{ kg/m}^3$, $\nu = 0.005\text{ m}^2/\text{s}$
   ($Re_D = u_0 D / \nu = 72$), and characteristic outflow ($p = 0$).

   Solving the inviscid confined-duct control-volume equations (Garrett & Cummins 2007, §2)
   for the bypass velocity $u_2$, wake velocity $u_1 = \sqrt{u_2^2 + 2\Delta p_t / \rho}$,
   wake area fraction $a_1 = (u_0 - u_2) / (u_1 - u_2)$ satisfying
   $\tfrac{1}{2}(u_0^2 - u_2^2) + B(\Delta p_t / \rho) = a_1 (2\Delta p_t / \rho)$,
   and disk-average velocity $u_{\text{disk}} = u_1 a_1 / B$ gives:
   - $u_2 = 0.038508\text{ m/s}$ (bypass slowdown due to streamtube contraction),
   - $u_1 = 0.062313\text{ m/s}$ (vs $0.063246\text{ m/s}$ unconfined; $-1.47\%$ blockage shift),
   - $u_{\text{disk}} = 0.051021\text{ m/s}$ (vs $0.051623\text{ m/s}$ unconfined; $-1.17\%$ shift),
   - $Q = A_{\text{eff}} u_{\text{disk}} = 3.06128\text{ m}^3/\text{s}$.

   Accounting for the $7.65\%$ blockage brings the LBM measurements within $-1.68\%$ on $Q$
   ($3.0099\text{ m}^3/\text{s}$). The probe sits $9.5\text{ m}$ ($2.1R$) behind the disk, where
   the slipstream has reached only part of its far-wake speed $u_1$: the axis of a semi-infinite
   vortex cylinder of the contracted wake (radius $r_w = \sqrt{A u_{\text{disk}} / (\pi u_1)} =
   3.95\text{ m}$) induces $\tfrac12\left(1 + x/\sqrt{x^2 + r_w^2}\right) = 0.9616$ of the change
   $u_1 - u_0$ (Conway, *J. Fluid Mech.* 297:327–355, 1995), so the reference at the probe is
   $0.061456\text{ m/s}$ and the measurement ($0.061479\text{ m/s}$) is $+0.04\%$ from it.

   Tolerances come from rerunning the case at 1, 2 and 4 cells per metre (domain, disk,
   thrust $T = 0.072\text{ N}$ and viscosity fixed in metres, $\Delta t = \Delta x$; the lattice
   disk area differs, $A_{\text{eff}} = 60, 64, 63.75\text{ m}^2$, and the theory is solved again
   for each). With the error $e_1$ on this grid and $e_2$, $e_4$ on the finer ones, the observed
   order is $p = \log_2\frac{e_1 - e_2}{e_2 - e_4}$, the converged error
   $e_{\text{ref}} = e_4 + \frac{e_4 - e_2}{2^p - 1}$, and the tolerance
   $|e_{\text{ref}}| + 1.25\,|e_1 - e_{\text{ref}}|$: what the theory leaves out plus the grid's
   own error with Roache's three-grid safety factor (*J. Fluids Eng.* 116:405–413, 1994).
   - $Q$: $-1.68, -1.26, -1.13\%$, $p = 1.62$, $e_{\text{ref}} = -1.06\%$ (viscous shear at
     $Re_D = 72$, which the inviscid theory leaves out): $1.84\%$.
   - wake: $+0.04, +0.17, +0.21\%$, $p = 1.92$, $e_{\text{ref}} = +0.22\%$: $0.46\%$.

   The disk-plane velocity is checked through $Q$, its area average; a centreline probe is not
   compared with the area-averaged theory. Because the streamtube accelerates across the 2-cell
   disk in an open duct, part of $\Delta p_t$ converts directly into dynamic pressure between the
   upstream and downstream sample layers, and the total pressure decays along the wake by
   viscosity; the exact static pressure jump $\Delta p = T / A$ is verified in the full-duct case
   below.

2. **Full-duct control volume (`FullDuctRun`):** An actuator disk spanning a
   $32 \times 4 \times 4\text{ m}$ periodic-side channel ($A_{\text{duct}} = 16\text{ m}^2$,
   thrust $T = 0.016\text{ N}$), where continuity enforces uniform axial velocity so the
   entire thrust appears as a static pressure jump
   $p_{\text{down}} - p_{\text{up}} = T / A_{\text{duct}} = 0.001\text{ Pa}$ ($0.12\%$ error: the lattice fluid's compressibility, $3u^2$ at the inlet speed $u = 0.02$, identical at 1, 2 and 4 cells per metre, so the tolerance is $1.25 \times 0.12\% = 0.15\%$)
   and upstream gauge pressure $p_{\text{up}} = -0.001\text{ Pa}$ ($-0.12\%$ error).
