# Meshing test parts

SolidCraft designs for trying each meshing tool by hand (Geometry and Mesh tabs) and in scripts. Each was
built in SolidCraft from primitives and sketches, checked against its computed volume, and saved
here as the design itself (its timeline is the recipe: open it in SolidCraft to see or edit every
step). Open one in FieldCraft with Geometry › Open, or `geometry.open {"path": ..., "model": "new"}`.

| File | What it is | Volume (mm³) | Tool it exercises |
|---|---|---|---|
| `p1-extrude-l.sc` | L-section prism, 60 × 40 mm, legs 10 mm, 30 mm tall | 27,000 | Hex › Extrude (one level) |
| `p2-extrude-levels.sc` | Stepped block: 60 × 40 × 10 with a 30 × 40 × 15 step | 42,000 | Hex › Extrude across two levels |
| `p3-sweep-duct.sc` | Ø10 pipe along a line, a 90° bend of radius 40 and a line | 8,076 | Hex › Sweep (no other method fits) |
| `p4-revolve-flange.sc` | Flange r 10–40 × 8 with a hub r 10–18 × 22, revolved about Z | 53,181 | Hex › Revolve |
| `p5-mapped-block-sphere.sc` | 40 × 30 × 20 block and a Ø30 sphere | 38,137 | Hex › Mapped (six sides, sphere) |
| `p6-thin-tray-rib.sc` | 80 × 60 × 30 tray, 2 mm walls, open top, one 2 mm rib | 27,744 | Midsurface, then Surface › Quad |
| `p7-touching-bodies.sc` | Two 20 mm cubes side by side and a 40 × 20 × 10 slab across both | 24,000 | Several bodies joined (Hex, Tet, Partitioned) |
| `p8-plate-holes.sc` | 100 × 60 × 5 plate with a 20 × 15 window and a Ø16 bore | 27,495 | Surface › Quad on faces with holes |
| `p9-bracket-complex.sc` | Bracket: plate with a window and two bolt holes, a Ø40 boss with a Ø16 bore, a 6 mm upright wall, a gusset and a 3 mm fillet | 137,851 | No single hex method: Partitioned, Tet, Octree |
