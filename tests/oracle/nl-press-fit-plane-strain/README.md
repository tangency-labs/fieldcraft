# A shaft pressed into a hub: interference fit, plane strain, facets that do not match

The shaft and the hub of [nl-press-fit](../nl-press-fit/README.md) as a quarter of their cross
section in plane strain, drawn touching, with finite sliding and an interference given as a length
(0.03 mm on the radius). The shaft has 32 × 40 quad4 and the hub 48 × 56: around the joint 40 straight
facets press on 56, whose corners stand up to b Δθ²/8 = 0.006 mm (a fifth of the interference) off
each other. The fit is δ all the same, because each node is pressed out from the gap the mesh shows
there.

Refinement (shaft and hub, radial × around; error against Lamé's solution):

| | 16 × 20, 24 × 28 | 32 × 40, 48 × 56 (the case) | 64 × 80, 96 × 112 |
|---|---|---|---|
| mean pressure | +0.033 % | +0.018 % | +0.014 % |
| resultant along x | +0.109 % | +0.037 % | +0.019 % |
| hoop stress in the hub at r = 45 | −0.010 % | +0.015 % | +0.021 % |
| radial stress in the hub at r = 45 | +0.26 % | +0.030 % | −0.027 % |
| hoop stress in the shaft at r = 20 | −0.041 % | +0.010 % | +0.023 % |
| radial stress in the shaft at r = 20 | −0.041 % | +0.022 % | +0.039 % |
| hoop stress in the shaft at its bore | +3.70 % | +2.05 % | +1.06 % |
| displacement of the hub's outside | −0.024 % | −0.046 % | −0.051 % |

The errors settle at a few hundredths of a percent, below δ/b = 0.1 %: finite sliding solves on the
deformed parts, Lamé's solution on the undeformed ones. The stress at the bore converges with the first
power of the element size.
