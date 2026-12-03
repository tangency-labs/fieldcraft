# Torsion of rectangles (#1306)

`model.section.compute` solves Saint-Venant's warping function on quadratic triangles and takes
the torsion constant J from it. Three rectangles 10 mm high, 10, 20 and 100 mm wide, meshed at
0.5 mm, against Saint-Venant's series for J (Timoshenko & Goodier 1970, §109; the same closed form
the `rectangle` profile uses). The shear centre of a doubly symmetric section is its centroid.

The warping formulation gives J from above: the discrete warping function maximises the same
quantity over fewer functions. The solver tests (`rectangle_torsion_converges_to_saint_venants_series`)
measure the order of convergence, 3.65 to 3.9 from 2 mm to 0.25 mm elements: the fourth order of
quadratic elements, a little lower at the corners.
