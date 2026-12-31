# Heat through a thin wall beside an obstacle

Two plates L = 1 m apart are held at 1 °C (y = 0) and 0 °C (y = 1 m) with still fluid between them (k_f = 0.05 W/(m·K),
ρ c = 1 J/(m³·K)) and a thin wall of conductance G = 0.05 W/(m²·K) halfway. An insulating post stands from plate to plate
through the wall. Its sides lie along the heat flow, so beside it the heat crosses the fluid and the sheet in series as if it
were not there: q = ΔT/(L/k_f + 1/G) = 0.025 W/m², with the sheet's sides at 0.75 °C and 0.25 °C. Inside the post the sheet
passes nothing: its area is that between fluid and fluid.

**Model:** 4 × 8 cells (Δx = 0.125 m), one across, periodic along the plates. The post (`design.json`, a box larger than the
domain on its other sides) covers the first of the 4 columns.

**Measures:** the solve's `baffles` report: the sheet's area, its flux from the hot side and its sides' mean temperatures.

**Run:** Δt = Δx²/(8 α), 200 s, ten diffusion times L²/α. The discrete steady profile is linear in each layer, so the lattice
gives the closed form to round-off; `crates/lbm/tests/baffles.rs` checks the same and the flow round such bodies.
