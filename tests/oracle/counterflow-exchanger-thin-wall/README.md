# A balanced counterflow heat exchanger with a thin wall

Two streams of one fluid (k = 0.125 W/(m·K), ρ c = 1 J/(m³·K), ν = 0.015625 m²/s) flow at u = 1 m/s in opposite
directions through two passages, each H = 1 m high and L = 16 m long, either side of a conducting sheet
(G = 0.0125 W/(m²·K)). The hot one enters at 0.5 °C, the cold one at −0.5 °C; the outer walls are insulated. The
temperatures lie about 0 °C, the zero of the solver's scalar: the density falls by 0.4 % along a passage, which takes that
share of the scalar with it, and streams far from the zero would show it as a change of temperature of their own.

With equal capacity flows C = ρ c u H the temperature difference across the sheet is the same all along it, so each
stream changes by ΔT N/(1 + N), N = U L/C, and the flux U ΔT/(1 + N) is uniform. For a uniform flux through one of two
plates, laminar flow has Nu = 140/26 on the hydraulic diameter 2H, so 1/U = 1/G + 2 · 2H/(Nu k) = 80 + 5.943 m²·K/W,
N = 0.1862 and the change is 0.156951 °C.

**Model:** 128 × 16 cells (Δx = 0.125 m), one across with periodic faces; the sheet on the face between the passages
(`baffles`) and an inlet and an outlet for each passage (`openings`).

**Measures:** the solve's `ports` report, the mixed temperature leaving through each outlet, and its `baffles` report, the
sheet's mean heat flux.

**Tolerance:** 3.3 % of the change, the sum of what the two-stream solution leaves out: conduction along the streams,
k/(ρ c u L) = 0.8 %; the entrances, where the films (7 % of the resistance) are thinner, by 13 % on average for a uniform
speed all along (the energy equation of the developing layer, solved for that speed) and so by less here, at most 0.8 %;
the density's fall along the passage with the pressure in a weakly compressible lattice, 12 ν u L/H² over c_s² ρ,
0.4 %; and the column of cells at each end, which the inlets and outlets set, so that the sheet acts over L − 2Δx: with
that length the change is 0.154878 °C, 2Δx/(L (1 + N)) = 1.3 % less.

**Refinement:** the same case on other grids, Δt ∝ Δx²:

| cells per passage | change of each stream (°C) | against 0.156951 | mean flux (W/m²) | against 0.00980942 |
|---|---|---|---|---|
| 4 | 0.155953 | −0.6 % | 0.00983769 | +0.3 % |
| 8 (this case) | 0.154830 | −1.4 % | 0.00984021 | +0.3 % |
| 16 | 0.155119 | −1.2 % | 0.00983676 | +0.3 % |

Halving the cells moves the change by 0.2 % and the flux by 0.04 %, far inside the tolerance. The change does not
approach its limit from one side: the end columns and the density's fall both shrink with the cells.

**Run:** Δt = 0.0025 s, 35 s, two passages of the fluid through the box and 4 of its diffusion times H²/α.
