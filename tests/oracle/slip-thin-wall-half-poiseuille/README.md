# Half Poiseuille flows either side of a slip thin wall

A fluid (ν = 0.1 m²/s) between plates at y = 0 and y = 1 m is driven along them by an acceleration (0.1, 0, −0.05) m/s². A thin
wall at y = ¼ m on which the fluid slides without friction parts it. The mid-plane of a plane Poiseuille flow bears no shear
either, so on each side of the sheet the flow is half of one: with s the distance from the plate and h that from the plate to
the sheet, u = g s (2h − s)/(2ν), fastest at the sheet, and different on its two sides.

**Model:** 16 cells across (Δx = 1/16 m), 2 × 2 along with periodic faces; the sheet between the fourth and fifth cells
(`baffles`, `slip`).

**Measures:** the velocity at the centres of the cells beside the sheet and of one between it and the upper plate.

**Run:** Δt = Δx²/(6 ν), 9000 steps, 25.7 times the taller side's slowest decay time 4h²/(π² ν). The lattice carries a parabola
between halfway walls exactly at its default Λ = 3/16, so the closed form is met to the rounding of the saved fields;
`crates/lbm/tests/baffles.rs` checks every cell and that the sheet feels no drag.
