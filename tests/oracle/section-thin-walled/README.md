# Thin-walled limits (#1306)

Three open sections with walls 1.25 mm thick, meshed at 0.625 mm (two elements across a wall, four
at the coarser solve's half), against the thin-wall formulas they approach as t/b → 0:

- a channel, web midline on z (y = 0), flanges 50 mm long from it to +y, 100 mm between the flange
  midlines: the shear centre lies e = 3 b² t_f/(h t_w + 6 b t_f) = 18.75 mm behind the web, at
  y = −e;
- a doubly symmetric I with 50 mm flanges and 100 mm between their midlines:
  I_w = t_f b³ h²/24;
- an equal angle of legs 50 mm from the corner of their midlines: the shear centre is at that
  corner, and the walls warp only across their thickness. Along a leg at distance s from the
  corner and n across it the warping is ω = −s n, so I_w = 2 ∫₀ᵇ s² ds ∫_{−t/2}^{t/2} n² dn =
  b³ t³/18, which is nothing beside the primary warping of other open sections (order t b⁵).

The solid section differs from the thin-wall idealisation by terms of order (t/b)², which the
solver tests (`thin_walled_*`) measure falling fourfold each time the wall halves; the tolerances
are set from those measurements. The thin-wall formulas are approximations, so the solver's
numbers at a finite thickness are the more exact ones; the case checks that the two meet in the
limit.
