# Cantilever under a tip load on a grid (Timoshenko)

The beam of `cantilever-hex20` with no mesh: a bar 1 × 1 in section and 10 long, built with
SolidCraft from `design.json`, fixed at its start and loaded with a total force P = 1 across its
end (E = 1000, ν = 0). With shear, δ = PL³/3EI + PL/κGA = 4 + 0.024 for κ = 5/6.

`solve.static.grid` solves it with nothing given but the point to read at: cells of a twentieth
of the body's diagonal (0.505, two across the section) of degree 3. The faces are planes between
corners at whole coordinates, which no chordal tolerance moves, so the deflection is frozen in
`fixture.json`.
