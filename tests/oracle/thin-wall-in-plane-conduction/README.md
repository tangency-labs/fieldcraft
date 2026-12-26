# Conduction along a thin wall

Still fluid (k = 0.05 W/(m·K), ρ c = 1 J/(m³·K)) fills a channel W = 1 m long and 2h = 0.5 m high with insulated walls. Its end
x = 0 takes in q = 0.05 W/m² and the end x = W gives off as much. A thin wall lies along the middle of the channel, from end to
end: 0.05 m thick with an in-plane conductivity of 1 W/(m·K), so K = 0.05 W/K along it, twice the fluid's 2h k, and with a
conductance through it of G = 1 W/(m²·K). Without the wall the temperature would fall evenly by q W/k = 1 °C; with it the
heat gathers in the wall and the ends lie much closer to the mean.

With y the distance from the sheet, T − T_mean is −(q/k)(x − W/2) + Σ aₙ cosh(λₙ(h − y))/cosh(λₙ h) cos(λₙ x), λₙ = nπ/W, n odd.
The even fall of temperature is itself Σ Lₙ cos(λₙ x), Lₙ = (q/k) 4W/(nπ)², whose sum satisfies the ends' flux and the
walls. Each side gives the sheet fₙ = 2G (Lₙ + aₙ − Sₙ) (half of its resistance 1/G is on either side), which the fluid
brings, fₙ = −k λₙ tanh(λₙ h) aₙ, and which leaves along it, 2 fₙ = K λₙ² Sₙ; its insulated ends agree with the cosines. So
fₙ = Lₙ / (1/(2G) + 1/(k λₙ tanh λₙ h) + 2/(K λₙ²)).

**Model:** 32 × 16 cells (Δx = 1/32 m), one across with periodic faces; the sheet with `thickness` and
`in_plane_conductivity`; heat fluxes on x_min and x_max. As much heat enters as leaves, so the mean stays at the initial
10 °C.

**Measures:** the temperature at three cell centres: beside the sheet at its hot end, at that end by the outer wall, and beside
the sheet a quarter of the way along. Without conduction along the sheet the first would be 10.484 °C instead of
10.175 °C.

**Tolerance:** 1 % of the first point's distance from the mean. The five-point finite volumes with the sheet's resistances
and conduction, solved directly on this grid and apart from FieldCraft, give 0.6 % there, and 1.4 % and 0.2 % on grids of 16
and 64: the error of the discretisation, not of the closed form.

**Run:** Δt = 3 Δx²/(25 α), 50 s, 24 times the slowest decay time W²/(π² α) without the sheet.
