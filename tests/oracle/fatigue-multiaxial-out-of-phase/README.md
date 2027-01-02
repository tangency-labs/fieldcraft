# Multiaxial out-of-phase stress–life (S–N) fatigue (Findley critical plane)

Unit solid `hex8` cube (`[0, 1]^3`, `E = 200 000`, `ν = 0.3`) with minimal 6-DOF rigid-body vertex supports (`o` fixed in XYZ, `px` fixed in YZ, `py` fixed in Z) and two self-equilibrated linear static load cases:

- `Axial`: uniform uniaxial tension `σ_xx = 200` (zero reactions);
- `Shear`: uniform pure shear `σ_xy = 100` (zero reactions).

Material S–N parameters match `fatigue-sn-uniaxial` (illustrative round numbers in MPa: Basquin `σ_f' = 1000`, `b = -0.1`, `S_e = 150`, `S_y = 600`, `S_u = 800`), evaluated with the Findley critical-plane criterion (`k = 0.3`, uniaxial calibration `C_F(k) = (k + sqrt(1 + k^2)) / 2`). Because both linear static stress fields are spatially uniform and exact on a single `hex8` element, no mesh refinement is needed.

Verifies exact closed-form Findley (1959) and Socie & Marquis (2000) values across multi-channel `history` loadings:
1. Uniaxial `R = -1` parity with `fatigue-sn-uniaxial` (`σ_ar = 200`, `N = 4 882 812.5`, `n_f = 0.75`);
2. Pure reversed torsion (`FP = 100 sqrt(1.09)`, `σ_ar = 100 f_{-1}/t_{-1}`);
3. In-phase combined axial + shear (`FP = 100 (k + sqrt(2(1 + k^2)))`);
4. 90° out-of-phase combined axial + shear (`[1, 0, -1, 0]` / `[0, 1, 0, -1]`, exact 3D critical plane `n* = [1, 0, 0]`, `τ_a = 100`, `σ_{n,max} = 200`, `FP = 160`);
5. 90° out-of-phase combined axial + shear with static tensile mean `σ_{xx,m} = 100` (`FP = 190`);
6. Two-block out-of-phase repeating history (2 cycles at `1.5×` + 3 cycles at `1.0×`) verifying concurrent-normal Downing–Socie / ASTM E1049 rainflow counting and Palmgren–Miner linear cumulative damage.
