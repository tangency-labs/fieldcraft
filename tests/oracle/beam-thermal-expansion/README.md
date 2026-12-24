# Axially held and free steel beam under uniform heating

A 1000 mm straight steel beam along X meshed with four `beam2` (Timoshenko) elements, rectangular
cross-section 20 × 40 mm (A = 800 mm²), E = 210 000 MPa, ν = 0.3, α = 1.2 · 10⁻⁵ K⁻¹,
T_ref = 20 °C, heated uniformly to T = 120 °C (ΔT = 100 K).

From Przemieniecki (*Theory of Matrix Structural Analysis*, McGraw-Hill 1968, §5.6) and
Cook, Malkus, Plesha & Witt (*Concepts and Applications of Finite Element Analysis*, 4th ed.,
Wiley 2002):

1. **Both ends fixed (`Held`).** Nodes 1 and 5 are fixed while interior nodes 2, 3, 4 are free.
   The equal and opposite thermal force pairs cancel at every interior node, leaving all
   displacements zero, internal axial force N = −E A α ΔT = −201 600 N in every element, and
   support reactions R_x = +201 600 N at node 1 and R_x = −201 600 N at node 5.
2. **One end fixed (`Free`).** Only node 1 is fixed. The beam expands freely by
   u_x(L) = α ΔT L = 1.2 mm at node 5 with zero internal section force.

Both states are reproduced exactly by the linear axial displacement field of `beam2` on any number
of elements; four elements verify interior-node cancellation and element recovery without mesh
refinement error.
