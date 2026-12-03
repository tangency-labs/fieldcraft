# Section properties of polygons (#1306)

`model.section.compute` integrates a section's outline exactly by Green's theorem. Four outlines,
in millimetres, in the section's local axes (y along local 1, z along local 2):

- a 20 × 60 rectangle with its corner at (5, 10): A, centroid, I_y = b h³/12, I_z = h b³/12;
- an L of legs 60 (along y) and 100 (along z), 8 thick, corner at the origin;
- a T: a 60 × 8 flange on top of a web 8 wide, 100 high overall, symmetric about z;
- an asymmetric pentagon (0, 0), (60, 0), (60, 20), (20, 50), (0, 50): a 60 × 20 rectangle,
  a 20 × 30 rectangle on it and the triangle between them.

The references split each section into rectangles and a triangle, take each part's own closed
form about the origin and move the sum to the centroid by the parallel-axis theorem; the L and the
pentagon also have a product of inertia and principal axes. The section solver's sums run over
the polygon's edges instead, so the two agree to rounding (10⁻¹²). The warping solve that the
command also runs (at size 4 mm) does not enter these numbers.
