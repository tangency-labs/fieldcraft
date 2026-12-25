# Cited material library

The Material menu offers **Browse Material Library** and **Add Library Material**. The same
actions are `model.material.library.list` and `model.material.library.add` in scripts, the CLI and
MCP. Browse every entry, or filter `family` to `steel`, `stainless`, `cast_iron`,
`aluminium`, `copper`, `titanium`, `glass`, `polymer` or `fluid`. Adding an entry creates an ordinary editable
material; it refuses a taken name.

```json
{"command":"model.material.library.list","params":{"family":"stainless"}}
{"command":"model.material.library.add","params":{"entry":"EN10088-14301","name":"Stainless304","reference_temperature":"20 degC"}}
{"command":"model.material.library.add","params":{"entry":"air","name":"Cooling_air","temperature":"40 degC"}}
```

The report gives every supplied value in the current display units, its basis, source
document/edition/table or clause and, where checked against the document, page, with a publisher or catalogue link where available,
and the product/temperature conditions. `material_si`
is explicitly the material as stored, in SI. `values` are the elastic, density and thermal
properties used; `not_applied` contains strength information. `unavailable` names properties
not supplied by this small catalogue. No network request or external data file is needed.

| Entry id | Material and main qualification |
|---|---|
| `EN10025-S235` | S235 hot-rolled steel, nominal thickness up to 40 mm |
| `EN10025-S275` | S275JR hot-rolled steel; published DoP strength minimums for nominal thickness up to 16 mm |
| `EN10025-S355` | S355 hot-rolled steel, nominal thickness up to 40 mm |
| `EN10025-S460N` | S460N normalized fine-grain steel plate; published DoP strength minimums for nominal thickness 3-16 mm |
| `EN10083-C45-QT` | C45+QT quenched and tempered engineering steel; Saarstahl strength minimums for diameter below 16 mm (flat thickness below 8 mm); Ovako typical physical constants |
| `EN10083-42CrMo4-QT` | 42CrMo4+QT quenched and tempered alloy steel; Saarstahl strength minimums for diameter below 16 mm (flat thickness below 8 mm); Ovako typical physical constants |
| `ASME-SA106-B` | SA-106 Gr. B seamless carbon steel pipe; ASME II-A (2025) minimum strengths paired with ASME II-D Metric (2025) room-temperature physical constants |
| `ASME-SA516-70` | SA-516 Gr. 70 carbon steel pressure-vessel plate; ASME II-A (2025) minimum strengths paired with ASME II-D Metric (2025) room-temperature physical constants |
| `API5L-X52` | API 5L X52 (L360) PSL 2 line pipe steel; API 5L 47th Ed. (2026) minimum pipe-body strengths paired with ASME II-D Metric (2025) carbon-steel room-temperature physical constants |
| `API5L-X65` | API 5L X65 (L450) PSL 2 line pipe steel; API 5L 47th Ed. (2026) minimum pipe-body strengths paired with ASME II-D Metric (2025) carbon-steel room-temperature physical constants |
| `ASME-SA387-11-Cl2` | SA-387 Gr. 11 Cl. 2 (1.25Cr-0.5Mo-Si) pressure-vessel plate; ASME II-A (2025) minimum strengths paired with ASME II-D Metric (2025) Group C room-temperature physical constants |
| `ASME-SA387-22-Cl2` | SA-387 Gr. 22 Cl. 2 (2.25Cr-1Mo) pressure-vessel plate; ASME II-A (2025) minimum strengths paired with ASME II-D Metric (2025) Group D room-temperature physical constants |
| `EN10088-14301` | 1.4301 / 304 stainless, hot-rolled plate up to 75 mm |
| `EN10088-14401` | 1.4401 / 316 stainless, hot-rolled plate up to 75 mm |
| `ASME-SA312-TP304` | SA-312 TP304 austenitic stainless steel pipe; ASME II-A (2025) minimum strengths paired with ASME II-D Metric (2025) Group G/Group 3 room-temperature physical constants |
| `ASME-SA312-TP316L` | SA-312 TP316L austenitic stainless steel pipe; ASME II-A (2025) minimum strengths paired with ASME II-D Metric (2025) Group G/Group 3 room-temperature physical constants |
| `EN1561-GJL-250` | EN-GJL-250 grey cast iron (BS EN 1561-2023); lower end of the published 103-118 GPa modulus range and 100-500 C conductivity curve; brittle (Rp0.1 listed in sheet, no Rp0.2) |
| `EN1563-GJS-400-15` | EN-GJS-400-15 ductile cast iron (BS EN 1563 (2018)); specific heat (20-500 C) and expansion (20-400 C) are elevated-temperature interval averages; conductivity omitted (source lists only 300 C) |
| `AA5083-H111` | Rolled 5083-H111 sheet; EN 485-2 strength minimums for 3.0-6.3 mm (Alumeco); thermal properties from Hydro 5083 sheet |
| `AA6061-T6` | Wrought 6061-T6; no product-specific strength selected |
| `AA6063-T6` | Extruded 6063-T6 profile; strength row for wall thickness up to 10 mm |
| `AA6082-T6` | Extruded 6082-T6; strength row for 5-20 mm specimen cross-section |
| `AA7075-T6` | Wrought 7075-T6; no product-specific strength selected |
| `AA2024-T3` | Bare 2024-T3 sheet, 0.010-0.128 inch, explicitly legacy handbook edition |
| `Cu-ETP-R240` | Rolled Cu-ETP (CW004A / C11000) copper strip in R240 temper; Wieland room-temperature physical values |
| `CuZn37-R350` | Rolled CuZn37 (CW508L / C27200) brass strip in R350 temper; Wieland room-temperature physical values |
| `Ti6Al4V-annealed` | Annealed Ti-6Al-4V; strength row for ASTM B265 sheet/plate, 0.025-1 inch |
| `FR-4` | FR-4 glass-epoxy laminate without copper: conductivity 0.81 W/(m K) in the plane, 0.35 through the thickness, density and specific heat; no elastic constants |
| `gap-pad` | A typical thermal interface pad, filled silicone (Bergquist GAP PAD 1500): conductivity, density and specific heat; no elastic constants |
| `air` | Dry air, 200-400 K: viscosity, conductivity and sea-level density curves, perfect-gas specific heat |
| `water` | Liquid water at 0.1 MPa, 273.15-373.15 K: viscosity, conductivity, specific heat and density curves |
| `SiO2-HPFS-7980` | Fused silica (Corning HPFS 7980), values at 25 °C, expansion 0-200 °C; no strength |
| `Borosilicate-33` | Borosilicate glass 3.3 (SCHOTT BOROFLOAT 33), manufacturer's guide figures; no strength |
| `ethylene-glycol-50` | Ethylene glycol and water, 50 % glycol by mass, 243.15-348.15 K: viscosity, conductivity, specific heat and density curves |

## In the app

The ribbon's **Material** button, and **Create** beside a section's material, open on the library: type
part of a name, grade or standard, or choose a family, then click a material to see what it brings
and what it lacks. **Add** puts it in the model under its entry id unless you name it. **Custom**, at the
top of the form, opens the empty material form instead, and **Library** there leads back; what was
typed on one side is not carried to the other.

## Temperature-dependent properties

Some entries give a property as a **curve** of (temperature, value) points instead of a constant;
the report lists them under `curves`, each point in the display units, with its source like a
constant. A curve is linear between its points and held at its end values outside them.

| Entry | Curves | Source |
|---|---|---|
| `EN10025-S235`, `EN10025-S275`, `EN10025-S355`, `EN10025-S460N` | conductivity and specific heat 20-1200 C, through the 5000 J/(kg K) specific heat peak at 735 C | The EN 1993-1-2:2005 (3.4.1) carbon-steel design equations as an open paper reproduces them (Abeysiriwardena and Mahendran, Thin-Walled Structures 180 (2022) 109792, accepted manuscript on QUT ePrints, p. 19, Eqs. (27)-(32)), evaluated densely enough that specific-heat interpolation stays within 0.1 % of its equations |
| `EN1561-GJL-250` | conductivity 100-500 C every 100 K (at default 20 C, the 100 C end value 48.5 W/(m K) is held with a range warning) | Ductile Castings, Grey Cast Irons Technical Data (BS EN 1561-2023, undated sheet), p. 1 |
| `air` | viscosity, conductivity, density, 200-400 K every 10 K | U.S. Standard Atmosphere 1976, eq. (51) and (53) p. 19, eq. (42) at 101325 Pa p. 15 |
| `water` | viscosity, conductivity, specific heat, density of the liquid at 0.1 MPa, 273.15-373.15 K every 2.5 K | IAPWS SR6-08(2011), eq. (1), (2), (7) and (8) with Tables 1, 2, 5 and 6; interpolation stays within 0.2 % of its equations. Metastable above about 372.8 K |
| `ethylene-glycol-50` | viscosity, conductivity, specific heat, density of the liquid at a glycol mass fraction of 0.5, 243.15-348.15 K every 2.5 K, without inhibitors | M. Conde, *Thermophysical Properties of Brines: Models*, 2011, equations for Px and LN(Px) with Table I; the source states no uncertainty |

Adding such an entry makes a material that keeps the whole curves (saved in the model, so a later
library update never changes its results) and takes each curve's value at `temperature`
(default 20 C) as its constant. The heat transfer solver follows the conductivity, specific
heat and density curves: each element takes its properties at its mean temperature, iterated to
convergence (see [heat transfer](heat-transfer.md)), with a warning where the temperatures leave
a curve. A CPU Newtonian fluid step with heat (`thermal`), without turbulence or porous zones,
follows a viscosity curve cell by cell; the fluid's density, conductivity and specific heat,
and the curves of conducting solids in the flow, stay at
their constants there, said in the run's warnings. The library has no
curves of elastic constants, strengths or expansion yet; a material can be given tables of its
elastic constants and expansion by hand ([Linear static](linear-static.md#elastic-constants-that-follow-the-temperature)).
The structural and explicit solvers and the deck writers use the constants of the curves above. A `temperature` outside a curve takes its end value and the
reply warns.

Every curve cites a document a reader can open and check. Aluminium has no curves yet: the
EN 1999-1-2 design equations are not reproduced in any open source we could check.

The air density is that of the perfect gas at the sea-level pressure; at another pressure, edit
the density. The Standard notes its viscosity equation fails at very high and very low
temperatures, so the curves stop at 200 and 400 K.

The material name defaults to the stable entry id. The stress-free `reference_temperature`
defaults to **20 degrees Celsius** in every display system. This is a modelling choice, not a
measured handbook property. Set it to the assembly's actual stress-free temperature when
calculating thermal strain. The report says whether expansion exists to use that reference.

All five [display presets](../../units.md), including imperial and Fahrenheit overrides, use the
existing public `Quantity` conversion boundary. Stored properties remain SI; changing display
units never changes them. The legacy `unspecified` alias means the mm-tonne-second preset,
and `default` follows the user's setting. Thermal properties support the selected temperature
scale, including Fahrenheit.

## Interface materials

`gap-pad` is one product's typical figures (Bergquist GAP PAD 1500, 1.5 W/(m K)), standing for a
common silicone pad. Give it to a meshed pad at its compressed thickness; the contact resistance at
its faces is not in the conductivity. In a flow, a thin layer is better given as a `contacts`
entry of the fluid domain, with this conductivity and its thickness.

## Laminates

`FR-4` conducts more in its plane than through it. Its report gives both, `conductivity` (axes 1
and 2) and `through_conductivity` (axis 3), and the material holds them as [0.81, 0.81, 0.35]
W/(m K). Material axes are the global axes, and the box's axes in a fluid step: model the board
flat, its thickness along z, or reorder the three values in the material's form.

The in-plane value is Graebner's measurement of a board without continuous copper (Electronics
Cooling, October 1995, sample PC5). The one through the thickness, the density and the specific
heat are the Nelco N4000-6 data sheet's, the middle of the range where it gives one (0.3-0.4
W/(m K), 1.2-1.4 J/(g K)). Copper is not in them: the same article measured 8-16 W/(m K) in the
plane of boards with one or two copper planes. The entry has no elastic constants, so it serves
heat transfer and conducting solids in a flow, not stress analysis.

## Scope and source choices

These are constant approximations, isotropic but for `FR-4`'s conductivity, with each property's own basis and conditions.
`design` identifies a source's nominal calculation constant, `minimum` a published minimum for
its specified product/condition, and `typical` a representative physical value. They are not
interchangeable. Yield and tensile strengths are informational only: adding an entry never
enables plasticity, damage, erosion, a safety factor or a failure criterion. A supplier's
certificate and the applicable design standard remain necessary for an engineering decision.

The original small curation in [materials.json](../../../crates/model/data/materials.json) selects
individual cited facts; it does not copy a handbook table layout or another product's material
library. Standards are cited by number, edition, clause or table and, where checked, page; the catalogue does
not link to third-party copies. Steel/stainless calculation constants come from the explicitly
cited EN 1993 editions, with S275JR and S460N minimum strengths taken from published
thyssenkrupp Steel Europe EN 10025-1 Declarations of Performance;
C45+QT (EN 10083-2:2006) and 42CrMo4+QT (EN 10083-3:2006) pair Ovako typical physical constants with Saarstahl
quenched-and-tempered strength minimums for small sections (diameter at most 16 mm);
grey (EN-GJL-250) and ductile (EN-GJS-400-15) cast irons cite Ductile Castings' published
BS EN 1561-2023 and BS EN 1563 (2018) technical data sheets;
5083, 6063 and 6082 elastic constants use EN 1999-1-1, paired with product-specific
Alumeco (5083-H111 strength) and Hydro sheets (5083 thermal properties; 6063 and 6082
thermal and strength values);
Cu-ETP (EN 1652, CW004A) and CuZn37 (EN 1652, CW508L) cite Wieland rolled-strip datasheets (K32 and M37) as
isotropic approximations.
ASME pressure-vessel and piping grades (`ASME-SA106-B`, `ASME-SA516-70`, `ASME-SA387-11-Cl2`,
`ASME-SA387-22-Cl2`, `ASME-SA312-TP304`, `ASME-SA312-TP316L`) and API 5L line-pipe grades
(`API5L-X52`, `API5L-X65`) pair code-minimum room-temperature strengths from ASME BPVC Section II,
Part A (2025) or API Specification 5L (47th Edition, 2026) with room-temperature elastic, density,
and thermal-expansion constants from ASME BPVC Section II, Part D (Metric, 2025). The ASME
stainless pipe entries (`ASME-SA312-TP304`, `ASME-SA312-TP316L`) are kept separate from
`EN10088-14301` and `EN10088-14401` because their standard designations, minimum strengths, and
physical properties differ.
Stainless physical values
are from Outokumpu's public Core/Supra Table 7. NASA's public 1972 alloy handbooks identify the
6061/7075 elastic constants and physical-property temperature ranges. Ti-6Al-4V combines NASA's
nominal design tensile modulus with TIMET's cited room-temperature physical values: it is an
isotropic approximation, not a single measured lot or texture-dependent stiffness tensor.

The 2024-T3 entry explicitly cites **MIL-HDBK-5H (1998), Table 3.2.3.0(b1)**, in the section
reproduced with **Change Notice 1 (2001)**. Its link is the [official DLA
catalogue](https://quicksearch.dla.mil/qsDocDetails.aspx?ident_number=53876), which identifies the
superseding 5J (2003); these values are deliberately not relabelled as that edition. Older
handbook constants do not establish current procurement requirements or design allowables.

Missing properties stay absent. For example, 2024 has elasticity and density here, 6061/7075
have no conductivity or specific heat, C45+QT/42CrMo4+QT and the ASME/API steel entries also omit conductivity and specific
heat (Ovako lists them only as ranges, whereas ASME II-D Table TCD is not openly checkable; EN-GJL-250 stores the lower end of its 103-118 GPa
modulus range as a `minimum` value because solid entries require Young's modulus), 6082 has conductivity but no
specific heat, EN-GJL-250 omits `yield` (the sheet lists Rp0.1 rather than Rp0.2), and
EN-GJS-400-15 has no conductivity (the source lists only a single value at 300 C). Supply
independently justified missing properties with `model.material.edit` before an analysis that
needs them. Mean thermal properties over a stated interval are applied as constants, preferring
the narrower interval starting at 20 C where a sheet lists more than one (for example 20-200 C
over 20-600 C for EN-GJL-250 specific heat, and 20-200 C over 20-400 C for EN-GJL-250 expansion).

## Reproduce a conduction check

Run the original [conduction recipe](../../recipes/material-library-conduction.json):

```sh
fieldcraft-cli run docs/recipes/material-library-conduction.json
```

It adds library 304 stainless and uses its cited constant conductivity, 15 W/(m K) at 20 C,
in a 20 by 30 by 120 mm insulated bar with its ends held at 20 and 30 C. With 36 hex8 cells,
the exact constant-property solution is midpoint 298.15 K, axial heat flux -1250 W/m2 and
0.75 W through either end, with opposite signed reactions. The recipe probes those results.
This is a synthetic implementation check of the material/units/solver path, not experimental
material validation, a transient prediction or a coupled heat exchanger. Real thermal design
must account for property variation, contacts, convection and radiation as appropriate.
