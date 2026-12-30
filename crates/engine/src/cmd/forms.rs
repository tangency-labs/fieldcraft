//! The commands' parameter schemas ([`crate::schema`]), area by area. Each describes the JSON
//! the command's `run` reads, as its `params` doc string does in words.

use fieldcraft_model::units::Quantity;

use crate::schema::Collection as C;
use crate::schema::Dim as D;
use crate::schema::*;

// ---- Shared pieces ----

/// The smallest fan relaxation a form takes (the model takes any in (0, 1]).
const MIN_FAN_RELAXATION: f64 = 1e-6; // unit-factors: a fraction per time step
/// The smallest modal critical damping ratio a form takes.
const MIN_MODAL_DAMPING: f64 = 1e-6; // unit-factors: a dimensionless damping ratio
/// The largest merge distance a form takes: a cap on hostile input, in the display unit it is typed in.
const MAX_MERGE: f64 = 1.0e9; // unit-factors: a cap on a typed number, not a conversion

/// `{"set": …}` or `{"reference_point": …}`.
const TARGET_OPTIONS: &[Field] = &[
    reference("set", "Set", C::Set).help("A named set of nodes, elements or faces."),
    reference("reference_point", "Reference point", C::ReferencePoint).help("A reference point: a single node that stands for a rigid connection."),
];
const fn target(key: &'static str, label: &'static str) -> Field {
    either(key, label, TARGET_OPTIONS)
}

/// The name of an existing definition, for delete commands.
macro_rules! existing {
    ($label:literal, $c:expr) => {
        &[reference("name", $label, $c).req().help(concat!("The ", $label, " to act on, by name."))]
    };
}

pub const SET_DELETE: &[Field] = existing!("Set", C::Set);
pub const MATERIAL_DELETE: &[Field] = existing!("Material", C::Material);
pub const MATERIAL_LIBRARY_LIST: &[Field] =
    &[choice("family", "Family", fieldcraft_model::library::FAMILIES).help("Optional family filter; empty lists every cited entry.")];
pub const MATERIAL_LIBRARY: &[Field] = &[
    choice("entry", "Library entry", fieldcraft_model::library::CHOICES).req().help("Cited properties and temperature curves, isotropic but for a laminate's conductivity, with product/temper/temperature limits in the report. Missing data stays absent; strengths never enable plasticity or damage."),
    text("name", "Material name").hint("entry id").help("Optional unique name; empty uses the stable library entry id."),
    num("reference_temperature", "Stress-free temperature", D::Temperature).hint("20 degC").help("Your modelling choice: temperature of zero thermal strain. Defaults to 20 degrees Celsius, regardless of display units."),
    num("temperature", "Property temperature", D::Temperature).hint("20 degC").help("Where temperature-dependent properties give their constants (the material keeps the whole curves: heat transfer follows them). Defaults to 20 degrees Celsius, regardless of display units."),
];
pub const SECTION_DELETE: &[Field] = existing!("Section", C::Section);
pub const REFERENCE_POINT_DELETE: &[Field] = existing!("Reference point", C::ReferencePoint);
pub const COUPLING_DELETE: &[Field] = existing!("Coupling", C::Coupling);
pub const MASS_DELETE: &[Field] = existing!("Point mass", C::Mass);
pub const SPRING_DELETE: &[Field] = existing!("Spring", C::Spring);
pub const CONNECTOR_DELETE: &[Field] = existing!("Connector", C::Connector);
pub const BOUNDARY_CONDITION_DELETE: &[Field] = existing!("Boundary condition", C::BoundaryCondition);
pub const LOAD_DELETE: &[Field] = existing!("Load", C::Load);
pub const AMPLITUDE_DELETE: &[Field] = existing!("Amplitude", C::Amplitude);
pub const FLUID_DOMAIN_DELETE: &[Field] = existing!("Fluid domain", C::FluidDomain);
pub const FLUID_REGION_DELETE: &[Field] = existing!("Fluid region", C::FluidRegion);
pub const CONTACT_DELETE: &[Field] = existing!("Contact", C::Contact);
pub const TIE_DELETE: &[Field] = existing!("Tie", C::Tie);
pub const BOND_DELETE: &[Field] = existing!("Bond", C::Bond);
pub const STEP_DELETE: &[Field] = existing!("Step", C::Step);
pub const SET_RESOLVE: &[Field] = existing!("Set", C::Set);

pub const MODEL_MASS: &[Field] = &[
    choice("by", "Values for each", &[("section", "Section"), ("body", "Body"), ("instance", "Part instance")])
        .help("Also gives the mass, centre and inertia of each section, body or part instance."),
    xyz("about", "Inertia about", D::Length)
        .help("Also gives the inertia tensor about this point; it is always given about the centre of mass.")
        .hint("the centre of mass"),
    group(
        "expected",
        "Expected",
        &[
            above_zero("mass", "Mass", D::Mass).help("The mass the model should have, from a data sheet or a scale.").req(),
            above("tolerance", "Tolerance", D::None, 0.0, 1.0).help("How far the mass may be from it, as a fraction of it: 0.01 is 1 %.").req(),
        ],
    )
    .help("Compares the mass with this one."),
    choice("mass", "Mass matrix", &[("consistent", "Consistent"), ("lumped", "Lumped")])
        .help("Consistent: the inertia of the body. Lumped: that of its mass gathered at the nodes, as a solve with a lumped mass matrix has it.")
        .def("\"consistent\""),
];

// ---- Model definitions ----

pub const SET: &[Field] = &[
    NAME,
    rows(
        "geometry",
        "Geometry",
        &[
            reference("body", "Body", C::Body).help("A body of the open design.").req(),
            topology("face", "Face", Side3::Face, "body")
                .help("A persistent face name of the body (e.g. F3); the whole body when empty.")
                .hint("persistent face name"),
            topology("edge", "Edge", Side3::Edge, "body").help("A persistent edge name of the body."),
            topology("vertex", "Vertex", Side3::Vertex, "body").help("A persistent vertex name of the body."),
        ],
    )
    .help("Bodies of the design, or their named faces, edges or vertices. Kept by name, so the set survives remeshing.")
    .hint("whole bodies, or their faces, edges or vertices"),
    labels("nodes", "Nodes", LabelOf::Node).help("Mesh node labels, typed (1, 2, 10-20) or picked in the view.").hint("none"),
    labels("elements", "Elements", LabelOf::Element).help("Mesh element labels, typed (1, 2, 10-20) or picked in the view.").hint("none"),
    sides("faces", "Element faces", Side::Face)
        .help(
            "Element faces as element:face (local face number), ranges of elements sharing one: 1-20:3, 25:1. Use selection takes the picked faces.",
        )
        .hint("element:face, e.g. 1-20:3, 25:1"),
    sides("edges", "Element edges", Side::Edge)
        .help("Element edges as element:edge (local edge number), ranges of elements sharing one: 1-20:3, 25:1.")
        .hint("element:edge, e.g. 1-20:3"),
    variants("side", "Shell side", SHELL_SIDE)
        .help(
            "The side of the set's shell elements that pressures and tractions act on: each shell element then adds its face on that side, decided again after every remesh. Inside: the side facing the volume the shells enclose (openings allowed). Solid, plane stress, plane strain and axisymmetric elements are not affected (contact on shells is not supported yet)."
        )
        .hint("none: shells give no faces"),
];

/// The point the shell side faces, or faces away from.
const SIDE_POINT: Field = xyz("point", "Point", D::Length).help("A point the side faces (or faces away from).").req();
/// An axis the shell side faces, or faces away from.
const SIDE_AXIS: &[Field] = &[
    xyz("point", "Point on axis", D::Length).help("A point on the axis.").req(),
    xyz("direction", "Axis direction", D::None).help("The axis direction; its length does not matter.").req(),
];

const SHELL_SIDE: &[Variant] = &[
    variant("inside", "Inside", &[]),
    variant("outside", "Outside", &[]),
    variant("towards", "Towards a point", &[SIDE_POINT]),
    variant("away_from", "Away from a point", &[SIDE_POINT]),
    variant("towards_axis", "Towards an axis", SIDE_AXIS),
    variant("away_from_axis", "Away from an axis", SIDE_AXIS),
    variant("positive", "Positive normal (face 1)", &[]),
    variant("negative", "Negative normal (face 2)", &[]),
];

/// One load's load path in a nonlinear static step's `load_paths`: rows of step fraction (0 to 1)
/// and load factor.
const LOAD_PATH: Field = table("path", "Load path", D::None, &["fraction", "factor"], fieldcraft_model::MAX_LOAD_PATH_POINTS);

const ELASTIC: Field = variants(
    "elastic",
    "Elasticity",
    &[
        variant(
            "isotropic",
            "Isotropic",
            &[
                num("young", "Young's modulus", D::Stress)
                    .help("Stiffness in tension: stress over elastic strain. Steel ≈ 210 GPa, aluminium ≈ 70 GPa, rubber a few MPa.")
                    .req(),
                range("poisson", "Poisson's ratio", D::None, -1.0, 0.5)
                    .help("Lateral contraction over axial stretch, between -1 and 0.5. Metals ≈ 0.3, rubber close to 0.5.")
                    .req(),
            ],
        ),
        variant(
            "engineering_constants",
            "Orthotropic",
            &[
                vector("young", "E1, E2, E3", D::Stress, &["E1", "E2", "E3"]).help("Young's moduli along the three material axes.").req(),
                vector("poisson", "ν12, ν13, ν23", D::None, &["ν12", "ν13", "ν23"])
                    .help("Poisson's ratios between the material axes (contraction along the second axis for a stretch along the first).")
                    .req(),
                vector("shear", "G12, G13, G23", D::Stress, &["G12", "G13", "G23"]).help("Shear moduli in the three material planes.").req(),
            ],
        ),
    ],
)
.help("How the material deforms elastically: the same in every direction (isotropic) or per material axis (orthotropic).")
.def(r#"{"type": "isotropic"}"#);

const HARDENING: &[(&str, &str)] = &[("isotropic", "Isotropic"), ("kinematic", "Kinematic")];

const PLASTIC: Field = variants(
    "plastic",
    "Plasticity",
    &[
        variant(
            "bilinear",
            "Bilinear",
            &[
                positive("yield_stress", "Yield stress", D::Stress).help("The initial yield stress: where elastic behaviour ends and plastic flow starts. 6061-T6 aluminium ≈ 276 MPa, mild steel ≈ 250 MPa.").req(),
                num("hardening_modulus", "Hardening modulus", D::Stress).help("Slope of stress against plastic strain after yield. 0 is perfectly plastic; metals are often 1–5 % of Young's modulus (e.g. 2000 MPa for steel).").def("0"),
                choice("hardening", "Hardening", HARDENING).help("Isotropic: the yield surface grows equally in every direction. Kinematic: it moves with the loading, so reversed loading yields earlier (Bauschinger effect; for cyclic loads).").def("\"isotropic\""),
            ],
        ),
        variant(
            "table",
            "Table",
            &[rows(
                "points",
                "Hardening curve",
                &[positive("strain", "Plastic strain", D::None).help("Equivalent plastic strain of the point; the first point is 0.").req(), positive("stress", "Stress", D::Stress).help("Yield stress at that plastic strain.").req()],
            ).help("Points of yield stress against plastic strain, plastic strain rising from 0 at the initial yield.")
            .req()],
        ),
        variant(
            "johnson_cook",
            "Johnson–Cook",
            &[
                positive("a", "A", D::Stress).help("Johnson–Cook initial yield stress at the reference strain rate and room temperature. Steel ≈ 300–800 MPa.").req(),
                num("b", "B", D::Stress).help("Johnson–Cook hardening coefficient: the stress added by plastic strain.").req(),
                num("n", "n", D::None).help("Johnson–Cook hardening exponent, typically 0.1–0.6.").req(),
                num("c", "C", D::None).help("Johnson–Cook strain-rate coefficient, typically 0.01–0.03; 0 ignores the strain rate.").def("0"),
                num("m", "m", D::None).help("Johnson–Cook thermal softening exponent, typically about 1.").def("1"),
                positive("reference_strain_rate", "Reference strain rate", D::StrainRate).help("The plastic strain rate at which A, B and n were measured, per time unit (often 1/s).").hint("1/s"),
                num("room_temperature", "Room temperature", D::Temperature).help("The temperature at which A, B and n hold; no thermal softening below it.").req(),
                num("melt_temperature", "Melt temperature", D::Temperature).help("The temperature at which strength drops to zero. Steel ≈ 1800 K, aluminium ≈ 900 K.").req(),
                positive("specific_heat", "Specific heat", D::SpecificHeat).help("Heat that raises a unit mass by one degree, for heating by plastic work. Steel ≈ 460 J/(kg·K).").hint("isothermal when empty"),
                range("taylor_quinney", "Taylor–Quinney", D::None, 0.0, 1.0).help("Fraction of plastic work turned into heat, 0 to 1; usually 0.9.").def("0.9"),
            ],
        ),
    ],
).help("Permanent deformation once the stress passes the yield stress: bilinear, a table of points, or Johnson–Cook.");

const DAMAGE: Field = variants(
    "damage",
    "Damage",
    &[variant(
        "johnson_cook",
        "Johnson–Cook",
        &[
            num("d1", "D1", D::None).help("Johnson–Cook failure strain constant. Typical metals: −0.8 to 0.2.").req(),
            num("d2", "D2", D::None).help("Johnson–Cook failure strain constant multiplying the stress-triaxiality exponential.").req(),
            num("d3", "D3", D::None).help("Johnson–Cook stress-triaxiality exponent constant, usually negative.").req(),
            num("d4", "D4", D::None).help("Johnson–Cook strain-rate constant; 0 when empty."),
            num("d5", "D5", D::None).help("Johnson–Cook temperature constant; 0 when empty."),
        ],
    )],
)
.help("When the material fails: Johnson–Cook failure strain built from D1–D5.");
const EROSION: Field = group(
    "erosion",
    "Erosion",
    &[positive("plastic_strain", "Plastic strain", D::None)
        .help("Equivalent plastic strain at which an element is removed, e.g. 0.3–1 for ductile metals.")
        .req()],
)
.help("Removes an element from an explicit analysis once it reaches the plastic strain given.");

const FOAM_TERM: &[Field] = &[
    above_zero("shear", "Shear modulus", D::Stress)
        .help("The term's share of the elastic shear modulus; the first term has what the others leave.")
        .req(),
    num("exponent", "Exponent α", D::None).help("The term's exponent, not 0.").req(),
];

const HYPERELASTIC: Field = variants(
    "hyperelastic",
    "Hyperelasticity",
    &[
        variant("neo_hookean", "Neo-Hookean", &[]),
        variant(
            "mooney_rivlin",
            "Mooney–Rivlin",
            &[num("c01", "C01", D::Stress).help("Mooney–Rivlin second constant; C10 comes from the isotropic shear modulus.").req()],
        ),
        variant(
            "yeoh",
            "Yeoh",
            &[
                num("c20", "C20", D::Stress).help("Yeoh second-order constant.").req(),
                num("c30", "C30", D::Stress).help("Yeoh third-order constant.").req(),
            ],
        ),
        variant(
            "gent",
            "Gent",
            &[above_zero("limit", "Limit Jm", D::None)
                .help("The value of I1 − 3 at which the chains are fully stretched; the stress grows without bound towards it.")
                .req()],
        ),
        variant(
            "arruda_boyce",
            "Arruda–Boyce",
            &[num("locking_stretch", "Locking stretch λm", D::None)
                .help("The stretch, above 1, at which a molecular chain is fully extended.")
                .req()],
        ),
        variant(
            "holzapfel",
            "Holzapfel–Gasser–Ogden (tissue)",
            &[
                above_zero("k1", "Fibre stiffness k1", D::Stress).help("The stiffness of a family of collagen fibres at small stretch.").req(),
                num("k2", "Fibre exponent k2", D::None).help("How fast the fibres stiffen with stretch; zero or more.").req(),
                range("dispersion", "Dispersion", D::None, 0.0, 1.0 / 3.0)
                    .help("How the fibres spread about their direction: 0 all along it, 1/3 none preferred.")
                    .def("0"),
                xyz("fibre", "Fibre direction", D::None)
                    .help("The fibres' direction before loading, in the global axes, of any length.")
                    .req()
                    .def("[1, 0, 0]"),
                xyz("second_fibre", "Second family", D::None).help("The direction of a second family of fibres; none when empty."),
                positive("active_stress", "Active stress", D::Stress)
                    .help("The largest stress that muscle pulls with along the fibres. It comes on with the step's loads; 0 for a tissue that is not muscle.")
                    .def("0"),
                above("optimal_stretch", "Optimal stretch", D::None, 0.0, 10.0)
                    .help("The stretch from the shape as drawn at which the muscle pulls hardest.")
                    .def("1"),
            ],
        ),
        variant(
            "fung",
            "Fung (tissue)",
            &[
                above_zero("c", "Constant c", D::Stress).help("The stress that scales the exponential.").req(),
                vector("normal", "b11, b22, b33", D::None, &["b11", "b22", "b33"])
                    .help("The exponents of the strains along the tissue's axes 1, 2 and 3; zero or more.")
                    .req(),
                vector("coupling", "b12, b13, b23", D::None, &["b12", "b13", "b23"])
                    .help("The exponents of the products of two strains, each counted twice in Q; 0 when empty."),
                vector("shear", "s12, s13, s23", D::None, &["s12", "s13", "s23"])
                    .help("The exponents of the shear strains in the planes of two axes, each times E12² + E21²; zero or more.")
                    .req(),
                xyz("axis_1", "Axis 1", D::None)
                    .help("The tissue's first axis before loading, in the global axes, of any length.")
                    .req()
                    .def("[1, 0, 0]"),
                xyz("axis_2", "Axis 2", D::None)
                    .help("The second axis; what of it lies along the first is left out. The third is normal to both.")
                    .req()
                    .def("[0, 1, 0]"),
            ],
        ),
        variant(
            "foam",
            "Elastomeric foam",
            &[
                num("exponent", "Exponent α", D::None)
                    .help("A large positive one stiffens in tension, a negative one in compression; not 0.")
                    .req(),
                group("second", "Second term", FOAM_TERM).help("Another stretch term, to fit test data better."),
                group("third", "Third term", FOAM_TERM).help("A third stretch term."),
            ],
        ),
        variant(
            "gel",
            "Swelling gel",
            &[
                num("swelling", "Swelling as drawn", D::None)
                    .help("The gel's volume as drawn over its volume without solvent, above 1. It is without stress there.")
                    .req(),
                num("chi", "Mixing constant χ", D::None)
                    .help("Flory's constant: how little the polymer and the solvent like to mix; below 0.5 for a good solvent.")
                    .req(),
                above_zero("mixing_stress", "Mixing stress kT/v", D::Stress)
                    .help("RT over the solvent's molar volume: about 137 MPa for water at 25 °C.")
                    .req(),
                num("potential", "Solvent potential μ/kT", D::None)
                    .help("The solvent's at the end of the step: 0 in the liquid, the logarithm of the relative humidity in its vapour.")
                    .def("0"),
            ],
        ),
    ],
)
.help("A large-strain rubber or soft-tissue model (nonlinear steps), built on the isotropic constants.")
.hint("large strain in nonlinear steps, from the isotropic constants");

/// The material axes 1, 2, 3 (the global X, Y, Z until material orientations land).
const AXES_123: &[&str] = &["1", "2", "3"];

const THERMAL: Field = group(
    "thermal",
    "Thermal",
    &[
        per_axis("conductivity", "Conductivity", D::Conductivity, Some(0.0), AXES_123)
            .help("Thermal conductivity, one value or one per material axis. Steel ≈ 50 W/(m·K)."),
        positive("specific_heat", "Specific heat", D::SpecificHeat).help("Heat that raises a unit mass by one degree. Steel ≈ 460 J/(kg·K)."),
        per_axis("expansion", "Expansion", D::Expansion, None, AXES_123)
            .help("Thermal expansion coefficient, one value or one per material axis. Steel ≈ 1.2e-5, aluminium ≈ 2.3e-5."),
        num("reference_temperature", "Stress-free temperature", D::Temperature)
            .help("The temperature at which there is no thermal strain.")
            .hint("0 °C"),
    ],
)
.help("Heat conduction, specific heat and thermal expansion, for heat-transfer and thermal-stress steps.");
const ELECTROMAGNETIC: Field = group(
    "electromagnetic",
    "Electromagnetic",
    &[
        positive("permittivity", "Relative permittivity", D::None).help("1 in vacuum and nearly so in air; PTFE ≈ 2.1, FR-4 ≈ 4.4.").hint("1"),
        positive("permeability", "Relative permeability", D::None).help("1 for almost every material but a magnetic one.").hint("1"),
        vector("magnetization", "Magnetization", D::Of(Quantity::Magnetization), &["x", "y"])
            .help("Remnant magnetization in the XY plane (A/m), for magnetostatic steps; zero when empty."),
    ],
)
.help("How the material acts on electric and magnetic fields, for cavity and magnetostatic steps.");

/// One domain's coefficients of the Tait equation (melt or solid).
const TAIT_DOMAIN: &[Field] = &[
    positive("b1", "b1", D::Of(Quantity::SpecificVolume))
        .help("Specific volume at the transition temperature b5 and zero pressure. Polymers ≈ 0.8e-3–1.3e-3 m³/kg.")
        .req(),
    positive("b2", "b2", D::Of(Quantity::SpecificVolumePerTemperature)).help("Rise of the zero-pressure specific volume per degree above b5.").req(),
    positive("b3", "b3", D::Stress).help("Pressure sensitivity B of the Tait equation at b5; typically 50–300 MPa.").req(),
    positive("b4", "b4", D::Expansion).help("Fall of the pressure sensitivity with temperature: B = b3 exp(−b4 (T − b5)).").req(),
];

const PVT: Field = variants(
    "pvt",
    "PVT",
    &[variant(
        "tait",
        "Two-domain Tait",
        &[
            group("melt", "Melt", TAIT_DOMAIN).help("Coefficients above the transition temperature.").req(),
            group("solid", "Solid", TAIT_DOMAIN).help("Coefficients at and below the transition temperature.").req(),
            num("b5", "b5", D::Temperature).help("Transition temperature at zero pressure: the glass transition or crystallisation temperature (above absolute zero).").req(),
            positive("b6", "b6", D::Of(Quantity::TemperaturePerPressure)).help("Rise of the transition temperature with pressure, T_t = b5 + b6 p.").req(),
            positive("b7", "b7", D::Of(Quantity::SpecificVolume)).help("Extra solid volume at the transition of a semi-crystalline polymer; 0 for an amorphous one.").def("0"),
            positive("b8", "b8", D::Expansion).help("Temperature rate of the transition volume term b7 exp(b8 (T − b5) − b9 p).").def("0"),
            positive("b9", "b9", D::Of(Quantity::InversePressure)).help("Pressure rate of the transition volume term.").def("0"),
        ],
    )],
)
.help("Specific volume against temperature and pressure (the modified two-domain Tait equation of a polymer): its density ρ = 1/v where the state is known.");

const PHASE_CHANGE: Field = group(
    "phase_change",
    "Phase change",
    &[
        positive("latent_heat", "Latent heat", D::Of(Quantity::SpecificEnergy))
            .help("Heat a unit mass releases as it freezes. Water ≈ 334 kJ/kg, aluminium ≈ 397 kJ/kg.")
            .req(),
        num("solidus", "Solidus", D::Temperature).help("Below it the material is solid and a fluid stops flowing.").req(),
        num("liquidus", "Liquidus", D::Temperature).help("Above it the material is liquid; equal to the solidus for a pure substance.").req(),
    ],
)
.help("Melting and freezing: the latent heat released between the liquidus and the solidus. Needs a specific heat.");

const STRENGTH_FIELDS: &[Field] = &[
    positive("yield", "Yield strength", D::Stress)
        .help("Initial yield strength used for the von Mises factor of safety, and by fatigue for the Soderberg correction and the yield check.")
        .req(),
    positive("ultimate", "Ultimate tensile strength", D::Stress)
        .help("Optional ultimate tensile strength; fatigue reads it for the Goodman and Gerber corrections and the static check of the peak stress."),
];

pub const MATERIAL_STRENGTH: &[Field] =
    &[reference("name", "Material", C::Material).help("The material to change.").req(), STRENGTH_FIELDS[0], STRENGTH_FIELDS[1]];

const FATIGUE: Field = group(
    "fatigue",
    "Fatigue (S-N)",
    &[
        variants(
            "curve",
            "S-N curve",
            &[
                variant(
                    "basquin",
                    "Basquin",
                    &[
                        above_zero("coefficient", "Fatigue strength coefficient σf′", D::Stress)
                            .help("Basquin's σf′ in σa = σf′ (2N)^b: the amplitude at one reversal. From the material's own fully reversed tests.")
                            .req(),
                        above("exponent", "Fatigue strength exponent b", D::None, -1.0, 0.0)
                            .help("Basquin's b, between -1 and 0 (metals about -0.05 to -0.15). The cycle form S = A N^b has A = σf′ 2^b.")
                            .req(),
                    ],
                ),
                variant(
                    "table",
                    "Table",
                    &[rows_up_to(
                        "points",
                        "S-N points",
                        &[
                            positive("cycles", "Cycles to failure", D::None).help("The life N of the point, from 0.5 (one reversal).").req(),
                            above_zero("amplitude", "Stress amplitude", D::Stress).help("The fully reversed stress amplitude at that life.").req(),
                        ],
                        fieldcraft_model::Fatigue::MAX_POINTS,
                    )
                    .help("2 to 64 points, cycles rising and amplitudes falling, joined by straight lines on log-log axes.")
                    .req()],
                ),
            ],
        )
        .help("The stress amplitude a smooth specimen survives for N fully reversed cycles.")
        .req(),
        above_zero("endurance_limit", "Endurance limit", D::Stress)
            .help("The fully reversed amplitude at and below which the life is infinite (the curve's knee). Without it the curve goes on falling.")
            .hint("none: the curve goes on"),
    ],
)
.help("Stress-life data for the fatigue post-processing of linear static results (model.fatigue.set). The strengths it needs are the material's own (Strength). Your own data: FieldCraft ships none.")
.hint("fatigue post-processing only");

/// A property's `[temperature, value]` table.
const fn against_temperature(key: &'static str, label: &'static str, q: Quantity) -> Field {
    table(key, label, D::AgainstTemperature(q), &["temperature", "value"], fieldcraft_model::curves::MAX_POINTS)
}

const TEMPERATURE_DEPENDENT: Field = group(
    "temperature_dependent",
    "Temperature tables",
    &[
        against_temperature("conductivity", "Conductivity", Quantity::ThermalConductivity)
            .help("Conductivity against temperature, at least 2 rows. Needs an isotropic conductivity under Thermal."),
        against_temperature("specific_heat", "Specific heat", Quantity::SpecificHeat)
            .help("Specific heat against temperature, at least 2 rows. Needs a specific heat under Thermal."),
        against_temperature("density", "Density", Quantity::Density).help("Density against temperature, at least 2 rows. Needs a density."),
        against_temperature("viscosity", "Viscosity", Quantity::DynamicViscosity)
            .help("Dynamic viscosity against temperature, at least 2 rows. Needs a Newtonian fluid."),
    ],
)
.help("Properties that follow the temperature, linear between rows of rising temperature. Heat transfer follows the conductivity, specific heat and density, a fluid step with heat the viscosity; the other solvers use the constants.");

/// What a material's optional groups are called in its form.
const BEHAVIOUR: &str = "behaviour";

pub const MATERIAL: &[Field] = &[
    NAME,
    ELASTIC,
    group("strength", "Strength", STRENGTH_FIELDS).help("Explicit strengths for post-processing; separate from constitutive plasticity."),
    positive("density", "Density", D::Density)
        .help("Mass per volume; needed for dynamics, frequencies and gravity. Steel ≈ 7850 kg/m³, aluminium ≈ 2700 kg/m³. Type a value with its unit (7850 kg/m³) to give it in another unit than the field's."),
    PLASTIC.adds(BEHAVIOUR),
    HYPERELASTIC.adds(BEHAVIOUR),
    DAMAGE.adds(BEHAVIOUR),
    EROSION.adds(BEHAVIOUR),
    THERMAL.adds(BEHAVIOUR),
    ELECTROMAGNETIC.adds(BEHAVIOUR),
    PVT.adds(BEHAVIOUR),
    PHASE_CHANGE.adds(BEHAVIOUR),
    FATIGUE.adds(BEHAVIOUR),
    TEMPERATURE_DEPENDENT.adds(BEHAVIOUR),
    variants(
        "fluid",
        "Fluid",
        &[
            variant(
                "newtonian",
                "Newtonian",
                &[positive("viscosity", "Viscosity", D::Viscosity).help("Dynamic viscosity. Water ≈ 1e-3 Pa·s (1e-9 MPa·s), air ≈ 1.8e-5 Pa·s.").req()],
            ),
            variant(
                "power_law",
                "Power law",
                &[
                    positive("consistency", "Consistency K", D::Viscosity)
                        .help("The viscosity at the reference shear rate (K in Pa·sⁿ is the viscosity at 1/s).")
                        .req(),
                    positive("index", "Index n", D::None).help("Flow behaviour index: below 1 shear-thinning, above 1 shear-thickening.").req(),
                    positive("reference_shear_rate", "Reference shear rate", D::StrainRate)
                        .help("The shear rate the consistency is the viscosity at.")
                        .hint("1/s"),
                ],
            ),
            variant(
                "carreau_yasuda",
                "Carreau–Yasuda",
                &[
                    positive("zero_shear_viscosity", "Zero-shear viscosity η₀", D::Viscosity).help("The viscosity at rest.").req(),
                    positive("infinite_shear_viscosity", "Infinite-shear viscosity η∞", D::Viscosity)
                        .help("The viscosity at very high shear rates, at most η₀.")
                        .hint("0"),
                    positive("time_constant", "Time constant λ", D::Time).help("1/λ is the shear rate where shear-thinning sets in.").req(),
                    positive("a", "Yasuda exponent a", D::None).help("How sharp the transition between the plateau and the power law is; 2 is Carreau's model.").hint("2"),
                    positive("index", "Index n", D::None).help("Power-law index of the shear-thinning part.").req(),
                ],
            ),
            variant(
                "cross",
                "Cross",
                &[
                    positive("zero_shear_viscosity", "Zero-shear viscosity η₀", D::Viscosity).help("The viscosity at rest.").req(),
                    positive("time_constant", "Time constant λ", D::Time).help("The viscosity is half η₀ at the shear rate 1/λ.").req(),
                    positive("index", "Index n", D::None).help("Power-law index of the shear-thinning part, between 0 and 1.").req(),
                ],
            ),
            variant(
                "cross_wlf",
                "Cross-WLF",
                &[
                    positive("d1", "D1", D::Viscosity).help("The zero-shear viscosity at the reference temperature D2.").req(),
                    num("d2", "D2", D::Temperature).help("The WLF reference temperature, usually the glass transition.").req(),
                    positive("a1", "A1", D::None).help("The WLF shift's first constant.").req(),
                    positive("a2", "A2", D::TemperatureDifference).help("The WLF shift's second constant; the melt is frozen at D2 − A2.").req(),
                    positive("critical_stress", "Critical stress τ*", D::Stress).help("The shear stress where shear-thinning sets in.").req(),
                    positive("index", "Index n", D::None).help("Power-law index of the shear-thinning part, between 0 and 1.").req(),
                ],
            ),
        ],
    )
    .help("Makes the material a fluid for a lattice Boltzmann flow analysis: a constant viscosity, or one that depends on the shear rate (and for Cross-WLF on the temperature, which needs heat in the fluid).")
    .hint("a fluid needs a density")
    .adds(BEHAVIOUR),
];

pub const MATERIAL_PLASTICITY: &[Field] =
    &[reference("name", "Material", C::Material).help("The material to change.").req(), PLASTIC.req().def(r#"{"type": "bilinear"}"#)];
pub const MATERIAL_PVT: &[Field] =
    &[reference("name", "Material", C::Material).help("The material to change.").req(), PVT.req().def(r#"{"type": "tait"}"#)];
pub const MATERIAL_SPECIFIC_VOLUME: &[Field] = &[
    reference("name", "Material", C::Material).help("The material to evaluate.").req(),
    num("temperature", "Temperature", D::Temperature).help("The temperature of the state.").req(),
    positive("pressure", "Pressure", D::Stress).help("The pressure of the state.").def("0"),
];

pub const MATERIAL_PHASE_CHANGE: &[Field] = &[reference("name", "Material", C::Material).help("The material to change.").req(), PHASE_CHANGE.req()];
pub const MATERIAL_FATIGUE: &[Field] = &[reference("name", "Material", C::Material).help("The material to change.").req(), FATIGUE.req()];

const LOAD_FACTOR: Field = num("", "Load factor", D::None).help("A multiple of the step's load.");
const COUNTING: &[(&str, &str)] = &[("repeated", "Repeated block"), ("once", "Once")];
const STRESS_MEASURES: &[(&str, &str)] = &[("signed_von_mises", "Signed von Mises"), ("max_abs_principal", "Largest principal (signed)")];
const MEAN_STRESS: &[(&str, &str)] =
    &[("none", "None"), ("goodman", "Goodman"), ("gerber", "Gerber"), ("soderberg", "Soderberg"), ("swt", "Smith-Watson-Topper")];
pub const FATIGUE_SET: &[Field] = &[
    reference("step", "Step", C::Step).help("The linear static step whose stress field the repeated load scales.").req(),
    variants(
        "loading",
        "Loading",
        &[
            variant(
                "constant_amplitude",
                "Constant amplitude",
                &[
                    num("max", "Largest load factor", D::None).help("The top of the cycle, as a multiple of the step's load.").req(),
                    num("min", "Smallest load factor", D::None).help("The bottom of the cycle (−1 times max: fully reversed; 0: from zero).").req(),
                ],
            ),
            variant(
                "stress_ratio",
                "Stress ratio",
                &[
                    range("ratio", "Stress ratio R", D::None, -1.0, 1.0).help("R = σmin/σmax: −1 fully reversed, 0 from zero, between 0 and 1 fluctuating.").req(),
                    above_zero("scale", "Load scale", D::None).help("σmax as a multiple of the step's load.").def("1"),
                ],
            ),
            variant(
                "history",
                "Load history",
                &[
                    list("factors", "Load factors", &LOAD_FACTOR, fieldcraft_model::fatigue::MAX_HISTORY)
                        .help("One block of the loading as load factors in time order, rainflow counted.")
                        .req(),
                    choice("counting", "Counting", COUNTING)
                        .help("Repeated: the block repeats and every cycle closes. Once: it happens once, and the ranges left at the end count as half cycles.")
                        .def("\"repeated\""),
                ],
            ),
        ],
    )
    .help("How the step's load repeats: proportional loading, every stress component following the same factor.")
    .req(),
    choice("measure", "Stress measure", STRESS_MEASURES)
        .help("The scalar stress read at each node: von Mises signed as the largest principal stress (ductile metals), or that principal stress (brittle materials).")
        .req(),
    choice("mean_stress", "Mean stress correction", MEAN_STRESS)
        .help("Corrects the amplitude for a tensile mean: Goodman and Gerber need the ultimate strength, Soderberg the yield strength, Smith-Watson-Topper (SWT) no strength. Goodman, Gerber and Soderberg give a compressive mean no correction; SWT reads the cycle through its largest stress.")
        .req(),
    above("stress_factor", "Stress factor", D::None, 0.0, 100.0)
        .help("Multiplies the whole stress history, amplitude and mean alike (the result is linear in the load): a stress concentration the mesh does not hold, or 1/k for a surface or size factor k. One number for both; a fatigue notch factor is usually applied to the amplitude and, where the notch does not yield, the mean too. 1 leaves the stresses as solved.")
        .def("1"),
];
pub const FATIGUE_DELETE: &[Field] = &[reference("step", "Step", C::Step).help("The step whose fatigue assessment is removed.").req()];
pub const MATERIAL_DAMAGE: &[Field] = &[
    reference("name", "Material", C::Material).help("The material to change.").req(),
    DAMAGE.def(r#"{"type": "johnson_cook"}"#).hint("give damage, erosion or both"),
    EROSION,
];

const PROFILE: Field = variants(
    "profile",
    "Profile",
    &[
        variant(
            "rectangle",
            "Rectangle",
            &[
                positive("width", "Width", D::Length).help("Cross-section width, along the section's first axis.").req(),
                positive("height", "Height", D::Length).help("Cross-section height, along the section's second axis.").req(),
            ],
        ),
        variant("circle", "Circle", &[positive("radius", "Radius", D::Length).help("Outer radius of the cross-section.").req()]),
        variant(
            "pipe",
            "Pipe",
            &[
                positive("radius", "Radius", D::Length).help("Outer radius of the pipe.").req(),
                positive("thickness", "Wall", D::Length).help("Wall thickness of the pipe.").req(),
            ],
        ),
        variant(
            "i",
            "I-beam",
            &[
                positive("height", "Height", D::Length).help("Overall height of the I-beam.").req(),
                positive("width", "Width", D::Length).help("Flange width.").req(),
                positive("web", "Web", D::Length).help("Web thickness.").req(),
                positive("flange", "Flange", D::Length).help("Flange thickness.").req(),
            ],
        ),
        variant(
            "box",
            "Box",
            &[
                positive("width", "Width", D::Length).help("Outer width of the box.").req(),
                positive("height", "Height", D::Length).help("Outer height of the box.").req(),
                positive("thickness", "Wall", D::Length).help("Wall thickness of the box.").req(),
            ],
        ),
        variant(
            "general",
            "General",
            &[
                above_zero("area", "Area", D::Area).help("Cross-sectional area.").req(),
                above_zero("iy", "I_y", D::Of(Quantity::SecondMomentOfArea))
                    .help("Second moment of area about the section's first axis (∫ z² dA: bending across the height).")
                    .req(),
                above_zero("iz", "I_z", D::Of(Quantity::SecondMomentOfArea))
                    .help("Second moment of area about the section's second axis (∫ y² dA: bending across the width).")
                    .req(),
                above_zero("torsion", "J", D::Of(Quantity::SecondMomentOfArea)).help("Saint-Venant torsion constant (at most I_y + I_z).").req(),
                above_zero("shear_y", "Shear area y", D::Area).help("Shear area for shear along the section's first axis (at most the area).").req(),
                above_zero("shear_z", "Shear area z", D::Area).help("Shear area for shear along the section's second axis (at most the area).").req(),
            ],
        ),
    ],
)
.help("The beam's cross-section: a shape, or its section properties (general).")
.req()
.def(r#"{"type": "rectangle"}"#);

/// Most points a section outline (with its holes) takes, and most holes.
const SECTION_POINTS: usize = fieldcraft_solver::section::MAX_POINTS;
const SECTION_HOLES: usize = fieldcraft_solver::section::MAX_HOLES;
/// One hole of a section outline.
const SECTION_HOLE: Field = table("", "Hole", D::Length, &["y", "z"], SECTION_POINTS + 1);

pub const SECTION_COMPUTE: &[Field] = &[
    table("outline", "Outline", D::Length, &["y", "z"], SECTION_POINTS + 1)
        .help("The section's outer boundary: three or more y, z points in order round it, in the section's local axes (y along local 1, the width).")
        .req(),
    list("holes", "Holes", &SECTION_HOLE, SECTION_HOLES).help("Holes in the section, each an outline of three or more y, z points."),
    positive("size", "Element size", D::Length)
        .help("Element size of the mesh the warping function is solved on; a second solve on twice the size estimates the error.")
        .req(),
    int("max_elements", "Max elements", 4, 4_000_000).help("Cap on the elements of the finer mesh.").def("400000"),
];
pub const BEAM_ORIENTATION: &[Field] = &[
    int("element", "Element", 1, u32::MAX as i64).help("Beam element (beam2 or beam3) whose local-1 orientation vector is overridden.").req(),
    xyz("orientation", "Orientation", D::None)
        .help("Direction vector in the global frame for the profile's local-1 (width) axis.")
        .req()
        .def("[0, 0, 1]"),
];
pub const BEAM_ORIENTATION_CLEAR: &[Field] =
    &[int("element", "Element", 1, u32::MAX as i64).help("Beam element whose per-element orientation override is cleared.").req()];

pub const SECTION: &[Field] = &[
    NAME,
    reference("set", "Region", C::Set).help("The set of elements the section applies to.").req(),
    reference("material", "Material", C::Material).help("The material of the section.").req(),
    variants(
        "kind",
        "Kind",
        &[
            variant("solid", "Solid", &[]),
            variant(
                "shell",
                "Shell",
                &[
                    positive("thickness", "Thickness", D::Length).help("Shell thickness.").req(),
                    range("offset", "Offset", D::None, -0.5, 0.5)
                        .help("Where the reference surface sits, as a fraction of the thickness: 0 mid-surface, ±0.5 top or bottom.")
                        .def("0")
                        .hint("fraction of the thickness"),
                    int("points", "Integration points", 1, 15)
                        .help("Points through the thickness. 5 is usual; more for plasticity through the thickness.")
                        .def("5"),
                ],
            ),
            variant(
                "beam",
                "Beam",
                &[
                    PROFILE,
                    xyz("orientation", "Orientation", D::None)
                        .help("A direction that sets the beam section's first axis (not along the beam).")
                        .req()
                        .def("[0, 0, 1]"),
                ],
            ),
            variant("rod", "Rod", &[positive("area", "Area", D::Area).help("Cross-section area of the rod.").req()]),
            variant(
                "plane_stress",
                "Plane stress",
                &[positive("thickness", "Thickness", D::Length).help("Out-of-plane thickness of the plane-stress elements.").req().def("1")],
            ),
            variant(
                "plane_strain",
                "Plane strain",
                &[positive("thickness", "Thickness", D::Length)
                    .help("Out-of-plane thickness of the plane-strain slice; results are per this length.")
                    .hint("1 mm")],
            ),
            variant(
                "generalized_plane_strain",
                "Generalized plane strain",
                &[positive("thickness", "Thickness", D::Length)
                    .help("Distance between the slice's bounding planes, which may move apart and rotate; results are per this length.")
                    .hint("1 mm")],
            ),
            variant(
                "axisymmetric",
                "Axisymmetric",
                &[flag("twist", "Twist")
                    .help("A third unknown per node, the hoop displacement, so the body can be twisted about its axis (torque loads).")
                    .def("false")],
            ),
            variant(
                "axisymmetric_shell",
                "Axisymmetric shell",
                &[positive("thickness", "Thickness", D::Length)
                    .help("Wall thickness of the shell of revolution; its beam2 meridians lie on the mid-surface.")
                    .req()],
            ),
        ],
    )
    .help("What the elements are: solids, shells, beams, rods, 2D elements or axisymmetric shells.")
    .req()
    .def(r#"{"type": "solid"}"#),
    reference("reference_point", "Reference point", C::ReferencePoint).help(
        "Generalized plane strain only: the point whose Z motion and rotations about X and Y are the bounding planes' (axial force and bending moments act on it).",
    ),
    group(
        "formulation",
        "Formulation",
        &[
            choice("integration", "Integration", &[("full", "Full"), ("reduced", "Reduced")])
                .help("Full: every integration point. Reduced: fewer points, cheaper and less stiff, but may need hourglass control.")
                .def("\"full\""),
            flag("incompatible_modes", "Incompatible modes")
                .help("Extra bending modes for linear hexahedra, so a coarse hex8 mesh bends without locking.")
                .def("false"),
            flag("hybrid", "Hybrid").help("Pressure as an extra unknown, for nearly incompressible materials such as rubber.").def("false"),
            choice("beam_theory", "Beam theory", &[("timoshenko", "Timoshenko"), ("euler_bernoulli", "Euler–Bernoulli")])
                .help("Beam sections only. Timoshenko: with shear deformation and rotary inertia. Euler–Bernoulli: shear-rigid, for slender members.")
                .def("\"timoshenko\""),
        ],
    )
    .help("How the elements are formulated; the defaults suit most models."),
];

pub const REFERENCE_POINT: &[Field] = &[
    NAME,
    xyz("xyz", "Position", D::Length).help("The point's coordinates.").req().def("[0, 0, 0]"),
    int("label", "Node label", 0, u32::MAX as i64).help("The node label written to decks.").hint("0: the highest free label"),
];

const DOFS: Field = multi("dofs", "Degrees of freedom", &[("1", "UX"), ("2", "UY"), ("3", "UZ"), ("4", "URX"), ("5", "URY"), ("6", "URZ")])
    .help("Which of the six DOFs to couple (1–3 translations, 4–6 rotations); all when empty.")
    .hint("all");

pub const COUPLING: &[Field] = &[
    NAME,
    reference("reference_point", "Reference point", C::ReferencePoint).help("The reference point the region follows.").req(),
    reference("set", "Region", C::Set).help("The nodes or faces coupled to the reference point.").req(),
    choice("kind", "Kind", &[("kinematic", "Kinematic"), ("distributing", "Distributing")])
        .help("Kinematic: the region moves rigidly with the point. Distributing: forces spread over the region, which stays free to deform.")
        .req()
        .def("\"kinematic\""),
    DOFS,
];

pub const MASS: &[Field] = &[
    NAME,
    TARGET,
    per_axis("mass", "Mass", D::Mass, Some(0.0), XYZ)
        .help("A lumped mass at each node of the target: one value, or one per direction X, Y, Z.")
        .hint("per node"),
    vector("inertia", "Inertia", D::Inertia, &["I11", "I22", "I33", "I12", "I13", "I23"])
        .help("Rotary inertia about the reference point: three moments and three products.")
        .hint("about the node; needs a reference point"),
];

const SPRING_FIRST: Field = target("first", "First end").help("Where the spring starts: a set or a reference point.").req();
const SPRING_SECOND: Field = target("second", "Second end").help("Where the spring ends; ground when empty.").hint("ground when empty");
const SPRING_DIRECTION: Field = either(
    "direction",
    "Direction",
    &[
        int("dof", "DOF", 1, 6).help("1–3 translation along X, Y, Z; 4–6 rotation about them."),
        xyz("vector", "Vector", D::None).help("A direction vector; its length does not matter."),
        unit("line", "Along the ends").help("Along the line from the first end to the second."),
    ],
)
.help("The direction the spring acts in: one DOF, a vector, or the line between its ends.")
.req()
.def(r#"{"dof": 1}"#);

pub const SPRING: &[Field] = &[
    NAME,
    variants(
        "",
        "Type",
        &[
            variant(
                "spring",
                "Spring",
                &[
                    SPRING_FIRST,
                    SPRING_SECOND,
                    SPRING_DIRECTION,
                    positive("stiffness", "Stiffness", D::SpringStiffness)
                        .help("Force per unit stretch (moment per radian for a rotational spring).")
                        .req(),
                ],
            ),
            variant(
                "dashpot",
                "Dashpot",
                &[
                    SPRING_FIRST,
                    SPRING_SECOND,
                    SPRING_DIRECTION,
                    positive("coefficient", "Coefficient", D::SpringDamping).help("Damping force per unit velocity.").req(),
                ],
            ),
        ],
    )
    .help("What kind of connector: a spring (stiffness) or a dashpot (damping).")
    .req()
    .def("\"spring\""),
];

pub const CONNECTOR: &[Field] = &[
    NAME,
    choice(
        "kind",
        "Kind",
        &[
            ("rigid", "Rigid"),
            ("hinge", "Hinge"),
            ("slider", "Slider"),
            ("cylindrical", "Cylindrical"),
            ("spherical", "Spherical"),
            ("planar", "Planar"),
            ("bushing", "Bushing"),
        ],
    )
    .help("Joint type: rigid, hinge, slider, cylindrical, spherical, planar or bushing.")
    .req()
    .def("\"hinge\""),
    target("first", "First end").help("Where the connector starts: a set or a reference point.").req(),
    target("second", "Second end").help("Where the connector ends; ground when empty.").hint("ground when empty"),
    xyz("axis", "Primary axis", D::None).help("Local axis 1 (joint axis, or plane normal for planar); global X when empty.").hint("global X"),
    xyz("axis2", "Secondary axis", D::None).help("Optional vector in the local 1–2 plane (requires primary axis).").hint("auto"),
    vector("stiffness", "Stiffness", D::ConnectorStiffness, &["K1", "K2", "K3", "KR1", "KR2", "KR3"])
        .help("Optional local stiffness: three translational and three rotational values on unconstrained DOFs.")
        .hint("none"),
    vector("damping", "Damping", D::ConnectorDamping, &["C1", "C2", "C3", "CR1", "CR2", "CR3"])
        .help("Optional local damping: three translational and three rotational values on unconstrained DOFs.")
        .hint("none"),
];

/// The target of a boundary condition, force, moment or temperature.
const TARGET: Field = target("target", "Target").help("Where it applies: a set or a reference point.").req();

pub const BOUNDARY_CONDITION: &[Field] = &[
    NAME,
    variants(
        "",
        "Type",
        &[
            variant("fixed", "Fixed", &[TARGET]),
            variant(
                "displacement",
                "Displacement",
                &[
                    TARGET,
                    free_vector("values", "Values", D::Motion, &["u1", "u2", "u3", "ur1", "ur2", "ur3"])
                        .help("Displacements u1–u3 along X, Y, Z and rotations ur1–ur3; empty entries stay free.")
                        .req()
                        .def("[0, 0, 0, null, null, null]")
                        .hint("empty: free"),
                ],
            ),
            variant(
                "symmetry",
                "Symmetry",
                &[
                    TARGET,
                    choice("plane", "Plane normal", &[("x", "X"), ("y", "Y"), ("z", "Z")])
                        .help("The axis normal to the symmetry plane: its translation and the two rotations about the other axes are held.")
                        .req()
                        .def("\"x\""),
                ],
            ),
            variant("temperature", "Temperature", &[TARGET, num("value", "Temperature", D::Temperature).help("The prescribed temperature.").req()]),
            variant(
                "magnetic_potential",
                "Magnetic potential",
                &[
                    TARGET,
                    num("value", "Az", D::Of(Quantity::MagneticVectorPotential))
                        .help("The prescribed out-of-plane magnetic vector potential A_z (T·m). The far-field box of a magnetostatic step is usually 0.")
                        .req(),
                ],
            ),
            variant(
                "perfect_conductor",
                "Perfect conductor",
                &[target("target", "Faces").help("A set of element faces: the tangential electric field vanishes on them (cavity steps).").req()],
            ),
            variant(
                "conductor",
                "Conductor",
                &[
                    target("target", "Faces")
                        .help("A set of element faces on a metal wall, which is not meshed: it absorbs power through its surface resistance (cavity steps: each mode's quality factor).")
                        .req(),
                    positive("conductivity", "Conductivity", D::Of(Quantity::ElectricalConductivity))
                        .help("Electrical conductivity σ: copper ≈ 5.8e7 S/m, aluminium ≈ 3.8e7 S/m, brass ≈ 1.6e7 S/m (\"58 MS/m\" carries its unit).")
                        .req(),
                    positive("permeability", "Relative permeability", D::None).help("The metal's relative permeability: 1 for copper, aluminium, silver and gold.").hint("1"),
                ],
            ),
            variant(
                "waveguide_port",
                "Waveguide port",
                &[
                    target("target", "Faces")
                        .help("A set of element faces across a waveguide, in one coordinate plane and filling a rectangle, whose TE₁₀ mode enters and leaves there, or across a coaxial line, a ring between two conductors, whose TEM mode does (driven steps).")
                        .req(),
                    int("port", "Port", 1, 64).help("The port's number in the S-matrix.").req().def("1"),
                ],
            ),
            variant(
                "lumped_port",
                "Lumped port",
                &[
                    target("target", "Faces")
                        .help("A set of element faces on the model's boundary filling a flat rectangle between two conductors: a source with a resistance feeds the model across it (driven steps). Keep its sides well under a tenth of the wavelength.")
                        .req(),
                    int("port", "Port", 1, 64).help("The port's number in the S-matrix.").req().def("1"),
                    positive("resistance", "Resistance", D::Of(Quantity::ElectricalResistance))
                        .help("The port's reference resistance, which its S-parameters are normalised to.")
                        .req()
                        .def("50"),
                    xyz("direction", "Direction", D::None)
                        .help("Along the gap, from one conductor to the other: the way the port's voltage is counted. Its length does not matter.")
                        .req()
                        .def("[0, 0, 1]"),
                ],
            ),
            variant(
                "frictionless",
                "Frictionless support",
                &[target("target", "Faces")
                    .help("A set of element faces, flat or curved (in a 2D model, element edges): the motion normal to them is held at zero, the motion along them is free.")
                    .req()],
            ),
            variant(
                "cylindrical",
                "Cylindrical support",
                &[
                    target("target", "Nodes").help("The set whose nodes are held about the axis, such as a bore's or a pin's faces.").req(),
                    xyz("origin", "Axis point", D::Length).help("A point on the axis.").req().def("[0, 0, 0]"),
                    xyz("axis", "Axis direction", D::None).help("The axis's direction; its length does not matter.").req().def("[0, 0, 1]"),
                    num("radial", "Radial", D::Length).help("The displacement away from the axis; empty leaves it free.").def("0").hint("empty: free"),
                    num("axial", "Axial", D::Length).help("The displacement along the axis; empty leaves it free.").hint("empty: free"),
                    num("tangential", "Tangential", D::Length)
                        .help("The displacement around the axis, along the axis direction × radial; empty leaves it free.")
                        .hint("empty: free"),
            ],
            ),
            variant(
                "absorbing",
                "Absorbing boundary",
                &[target("target", "Faces")
                    .help("A set of element faces on the model's outer boundary: a wave leaving there is absorbed, as by open space (driven steps). It is exact for a wave that meets it head-on from far away, so keep it well clear of the sources and scatterers.")
                    .req()],
            ),
            variant(
                "matched_layer",
                "Matched layer",
                &[
                    target("target", "Elements")
                        .help("A set of elements: a shell a few elements thick around the rest of the model's box, in which waves decay without reflection (driven steps). Its outer faces are a perfect conductor or an absorbing boundary.")
                        .req(),
                    between("reflection", "Reflection", D::None, 0.0, 1.0)
                        .help("What a wave at normal incidence keeps after crossing the layer and back: 1e-6 is −120 dB. The mesh adds a reflection of its own, which a thicker layer of more elements lowers.")
                        .req()
                        .def("1e-6"),
                ],
            ),
        ],
    )
    .help("What is held: everything fixed, given displacements, a symmetry plane, a temperature, a magnetic potential, a perfect conductor, a conductor, a waveguide port, a lumped port, an absorbing boundary, a matched layer, a frictionless support or a cylindrical support.")
    .req()
    .def("\"fixed\""),
    reference("amplitude", "Amplitude", C::Amplitude)
        .help("A time history that scales a prescribed displacement or temperature in explicit dynamic and transient heat steps: the value times its factor at each time. Steps without a time refuse it.")
        .hint("none: the value as given"),
];

/// `model.boundary_condition.remote`: a region that follows a remote point's prescribed motion.
pub const REMOTE: &[Field] = &[
    NAME,
    reference("set", "Region", C::Set).help("The faces or nodes that follow the remote point.").req(),
    free_vector("values", "Values", D::Motion, &["u1", "u2", "u3", "ur1", "ur2", "ur3"])
        .help("Translations u1–u3 along X, Y, Z and rotations ur1–ur3 about them, of the remote point; empty entries stay free.")
        .req()
        .def("[0, 0, 0, null, null, null]")
        .hint("empty: free"),
    xyz("xyz", "Remote point", D::Length).help("Where the remote point is; the centroid of the region's nodes when empty.").hint("the region's centroid"),
    reference("reference_point", "Reference point", C::ReferencePoint)
        .help("An existing reference point to use as the remote point, instead of a position.")
        .hint("a new point"),
    choice("behavior", "Behavior", &[("rigid", "Rigid"), ("deformable", "Deformable")])
        .help("Rigid: the region moves as a rigid body with the point (kinematic coupling). Deformable: the point moves with the region's best rigid fit and the region stays free to deform (distributing coupling).")
        .def("\"rigid\""),
];

const DISTRIBUTION: Field = choice("distribution", "Distribution", &[("total", "Total"), ("per_node", "Per node")])
    .help("Total: the value is split over the target's nodes. Per node: every node gets the full value.")
    .def("\"total\"");
const LOAD_SET: Field = reference("set", "Region", C::Set).help("The faces or elements the load acts on.").req();

pub const LOAD: &[Field] = &[
    NAME,
    variants(
        "",
        "Type",
        &[
            variant(
                "force",
                "Force",
                &[TARGET, xyz("vector", "Force", D::Force).help("The force, X, Y and Z components in the global axes.").req(), DISTRIBUTION],
            ),
            variant(
                "moment",
                "Moment",
                &[TARGET, xyz("vector", "Moment", D::Moment).help("The moment, about the X, Y and Z axes.").req(), DISTRIBUTION],
            ),
            variant(
                "pressure",
                "Pressure",
                &[
                    LOAD_SET,
                    num("magnitude", "Pressure", D::Stress)
                        .help("Pressure normal to the faces; positive pushes into the surface. 1 MPa = 1 N/mm².")
                        .req()
                        .hint("positive pushes in"),
                ],
            ),
            variant(
                "traction",
                "Traction",
                &[LOAD_SET, xyz("vector", "Traction", D::Stress).help("Force per area on the faces, X, Y and Z components.").req()],
            ),
            variant(
                "gravity",
                "Gravity",
                &[
                    xyz("acceleration", "Acceleration", D::Acceleration)
                        .help("Gravity or other acceleration. Earth gravity downward is 9.81 m/s² along −Z.")
                        .req(),
                    reference("set", "Region", C::Set).help("Where gravity acts; the whole model when empty.").hint("the whole model"),
                ],
            ),
            variant(
                "body_force",
                "Body force",
                &[LOAD_SET, xyz("vector", "Force per volume", D::ForcePerVolume).help("A body force per unit volume, X, Y and Z components.").req()],
            ),
            variant(
                "pipe_pressure",
                "Pipe pressure",
                &[
                    reference("set", "Region", C::Set).help("The pipes: beam elements whose profile is a pipe with a bore.").req(),
                    num("internal", "Internal pressure", D::Stress)
                        .help("Pressure of what the pipe carries. It stresses the wall and pulls on the pipe's closed ends and bends.")
                        .def("0"),
                    num("external", "External pressure", D::Stress).help("Pressure around the pipe.").def("0"),
                ],
            ),
            variant(
                "hydrostatic_pressure",
                "Hydrostatic pressure",
                &[
                    reference("set", "Region", C::Set).help("The wetted element faces.").req(),
                    positive("density", "Liquid density", D::Density).help("The density of the liquid at rest. Water ≈ 1000 kg/m³.").req(),
                    num("level", "Free-surface level", D::Length)
                        .help("Height of the free surface along the up direction, measured from the origin. Below it the pressure is ρ g × depth; above it, zero.")
                        .req(),
                    positive("gravity", "Gravity", D::Acceleration)
                        .help("Magnitude of gravity. Empty takes the model's gravity load.")
                        .hint("the model's gravity"),
                    xyz("up", "Up direction", D::None)
                        .help("The direction opposite to gravity, any length. Empty takes the model's gravity load.")
                        .hint("opposite to gravity"),
                ],
            ),
            variant(
                "bearing_load",
                "Bearing load",
                &[
                    reference("set", "Region", C::Set).help("The cylindrical element faces: a bore, or a pin.").req(),
                    xyz("origin", "Point on axis", D::Length).help("A point on the cylinder's axis.").req().def("[0, 0, 0]"),
                    xyz("axis", "Axis", D::None).help("Direction of the cylinder's axis.").req().def("[0, 0, 1]"),
                    xyz("force", "Force", D::Force)
                        .help("The bearing force, normal to the axis: a cosine pressure on the half of the faces it points to, whose resultant is this force.")
                        .req(),
                ],
            ),
            variant(
                "remote_load",
                "Remote load",
                &[
                    reference("set", "Region", C::Set).help("The faces, edges or nodes the remote point is connected to.").req(),
                    xyz("point", "Remote point", D::Length).help("Where the force and moment act.").req(),
                    xyz("force", "Force", D::Force).help("The force at the remote point; empty is zero.").def("[0, 0, 0]"),
                    xyz("moment", "Moment", D::Moment).help("The moment at the remote point; empty is zero.").def("[0, 0, 0]"),
                ],
            ),
            variant(
                "centrifugal",
                "Centrifugal",
                &[
                    num("angular_velocity", "Angular velocity", D::AngularVelocity)
                        .help("Spin speed in radians per time unit. 3000 rpm ≈ 314 rad/s.")
                        .req(),
                    xyz("point", "Point on axis", D::Length).help("A point on the axis of rotation.").req().def("[0, 0, 0]"),
                    xyz("axis", "Axis", D::None).help("Direction of the axis of rotation.").req().def("[0, 0, 1]"),
                    reference("set", "Region", C::Set).help("Where the centrifugal load acts; the whole model when empty.").hint("the whole model"),
                ],
            ),
            variant(
                "surface_flux",
                "Surface heat flux",
                &[LOAD_SET, num("flux", "Flux", D::HeatFlux).help("Heat flow per area into the surface.").req()],
            ),
            variant(
                "convection",
                "Convection",
                &[
                    LOAD_SET,
                    positive("film", "Film coefficient", D::FilmCoefficient)
                        .help("Convective heat transfer coefficient. Still air ≈ 5–25 W/(m²·K), water 500–10000.")
                        .req(),
                    num("sink", "Sink temperature", D::Temperature).help("The temperature of the surrounding fluid.").req(),
                ],
            ),
            variant(
                "radiation",
                "Radiation",
                &[
                    LOAD_SET,
                    EMISSIVITY,
                    num("ambient", "Ambient temperature", D::Temperature)
                        .help("The temperature of the surroundings the faces radiate to (an absolute temperature: 0 K for deep space). Faces see only these surroundings, not each other.")
                        .req(),
                ],
            ),
            variant(
                "heat_source",
                "Heat source",
                &[LOAD_SET, num("power", "Power per volume", D::HeatGeneration).help("Heat generated per unit volume.").req()],
            ),
            variant(
                "current_density",
                "Current density",
                &[
                    LOAD_SET,
                    num("density", "Jz", D::Of(Quantity::ElectricCurrentDensity))
                        .help("Uniform out-of-plane current density J_z (A/m²) in the set's plane elements, for magnetostatic steps.")
                        .req(),
                ],
            ),
            variant("temperature", "Temperature", &[TARGET, num("value", "Temperature", D::Temperature).help("The prescribed temperature.").req()]),
            variant(
                "temperature_field",
                "Temperature field",
                &[
                    TARGET,
                    text("expression", "T(x, y, z)")
                        .help("The temperature at each node as an expression of its coordinates: + - * / ^, parentheses, pi, sqrt, abs, exp, ln, log10, sin, cos, tan, asin, acos, atan, atan2, min, max, pow (angles in radians).")
                        .hint("sqrt(x^2 + y^2) + z")
                        .req(),
                    text("length_unit", "Length unit")
                        .help("The unit of x, y and z in the expression. Left empty: the length unit the numbers are typed in.")
                        .hint("mm")
                        .unit_of(Quantity::Length),
                    text("temperature_unit", "Temperature unit")
                        .help("The unit of the expression's value. Left empty: the temperature unit the numbers are typed in.")
                        .hint("°C")
                        .unit_of(Quantity::Temperature),
                ],
            ),
            variant(
                "dipole",
                "Dipole",
                &[
                    xyz("point", "Point", D::Length).help("Where the dipole is (driven steps).").req().def("[0, 0, 0]"),
                    xyz("moment", "Moment", D::None).help("Its current moment I·l in A·m, along the dipole: a short wire carrying current I over length l.").req().def("[0, 0, 0.001]").hint("A·m"),
                ],
            ),
            variant(
                "plane_wave",
                "Plane wave",
                &[
                    xyz("direction", "Direction", D::None).help("The way the wave travels (driven steps).").req().def("[1, 0, 0]"),
                    xyz("field", "Electric field", D::None)
                        .help("Its electric field E₀ in V/m (peak) at the origin, normal to the direction. The step solves for the field the model scatters.")
                        .req()
                        .def("[0, 0, 1]")
                        .hint("V/m"),
                ],
            ),
        ],
    )
    .help("What kind of load: forces, pressures, gravity, hydrostatic, bearing and remote loads, heat, electromagnetic sources and more.")
    .req()
    .def("\"force\""),
    reference("amplitude", "Amplitude", C::Amplitude)
        .help("A time history that scales a force, moment, traction, pressure, gravity, body force, surface flux or heat source in explicit dynamic and transient heat steps: the load times its factor at each time. Steps without a time refuse it.")
        .hint("none: the load in full"),
];

/// An amplitude: a factor as a function of the step time.
pub const AMPLITUDE: &[Field] = &[
    NAME,
    variants(
        "",
        "Type",
        &[
            variant(
                "tabular",
                "Tabular",
                &[rows_up_to(
                    "points",
                    "Points",
                    &[
                        num("time", "Time", D::Time).help("The step time of the point; the times rise strictly.").req(),
                        num("value", "Factor", D::None).help("The factor at that time.").req(),
                    ],
                    fieldcraft_model::MAX_AMPLITUDE_POINTS,
                )
                .help("(time, factor) points: linear between them, held at the first and last factors outside them. One point is a constant.")
                .req()],
            ),
            variant(
                "smooth_step",
                "Smooth step",
                &[
                    num("start_time", "Start time", D::Time).help("Where the step leaves its start factor.").req().def("0"),
                    num("start_value", "Start factor", D::None).help("The factor up to the start time.").req().def("0"),
                    num("end_time", "End time", D::Time).help("Where it reaches its end factor; after the start time.").req(),
                    num("end_value", "End factor", D::None).help("The factor from the end time on.").req().def("1"),
                ],
            ),
            variant(
                "periodic",
                "Periodic",
                &[
                    positive("frequency", "Circular frequency ω", D::AngularVelocity).help("ω in radians per time unit: 2π over the period.").req(),
                    num("start_time", "Start time", D::Time).help("t0: the series starts here; before it the factor is A0.").def("0"),
                    num("a0", "Mean A0", D::None).help("The constant term, and the factor before the start time.").req().def("0"),
                    rows_up_to(
                        "terms",
                        "Terms",
                        &[
                            num("a", "Aₙ (cosine)", D::None).help("Coefficient of cos nω(t − t0).").req(),
                            num("b", "Bₙ (sine)", D::None).help("Coefficient of sin nω(t − t0).").req(),
                        ],
                        fieldcraft_model::MAX_PERIODIC_TERMS,
                    )
                    .help("Term n (n = 1, 2, …): Aₙ cos nω(t − t0) + Bₙ sin nω(t − t0).")
                    .req(),
                ],
            ),
        ],
    )
    .help("Tabular points, a smooth step with no jump in rate or acceleration at its ends, or a Fourier series.")
    .req()
    .def("\"tabular\""),
];

const CSV_CHANNEL_NAMED: &[Field] = &[
    text("column", "Column").req().help("The channel column header in the CSV file."),
    text("name", "Amplitude").req().help("The amplitude name to create in the model."),
];
const CSV_CHANNEL_ITEM: Field =
    name_or("channel", "Channel", &text("column", "Column").help("The channel column header in the CSV file."), "Named", CSV_CHANNEL_NAMED)
        .help("A CSV column header, or {\"column\", \"name\"} to give the amplitude a different name.");

pub const AMPLITUDE_IMPORT_CSV: &[Field] = &[
    path("path", "CSV file", false).req().help("The CSV file holding a time column and one or more named channels."),
    text("time", "Time column").hint("first column").help("Header name of the time column; uses the first column when empty."),
    list("channels", "Channels", &CSV_CHANNEL_ITEM, fieldcraft_io::csv::MAX_COLUMNS)
        .help("Channel columns to import; imports every column except time when empty."),
    text("prefix", "Name prefix").help("Optional prefix added to each column-derived amplitude name."),
    text("time_unit", "Time unit").hint("s").help("Time unit of the CSV's time column (such as s, ms, us, min). Defaults to seconds."),
    choice("separator", "Separator", &[("auto", "Auto-detect"), (",", "Comma (,)"), (";", "Semicolon (;)"), ("tab", "Tab")])
        .help("Column separator in the CSV file.")
        .def("\"auto\""),
    choice("decimal", "Decimal mark", &[("auto", "Auto-detect"), (".", "Dot (.)"), (",", "Comma (,)")])
        .help("Decimal mark used for numbers in the CSV file.")
        .def("\"auto\""),
    flag("replace", "Replace existing").help("Replace existing amplitudes of the same name instead of failing.").def("false"),
];

const EMISSIVITY: Field = above("emissivity", "Emissivity", D::None, 0.0, 1.0)
    .help("Surface emissivity, above 0 and at most 1. Polished aluminium ≈ 0.05, anodised or painted ≈ 0.8–0.95.")
    .req();

const FACE_CONDITION: &[Variant] = &[
    variant("wall", "Wall", &[]),
    variant("moving_wall", "Moving wall", &[xyz("velocity", "Velocity", D::Velocity).help("The velocity of the moving wall.").req()]),
    variant("slip", "Slip", &[]),
    variant("symmetry", "Symmetry plane", &[]),
    variant(
        "velocity",
        "Velocity inlet",
        &[
            xyz("velocity", "Velocity", D::Velocity).help("Inflow velocity.").req(),
            choice("profile", "Profile", &[("uniform", "Uniform"), ("parabolic", "Parabolic")])
                .help("Uniform across the inlet, or parabolic (fully developed flow).")
                .def("\"uniform\""),
        ],
    ),
    variant(
        "pressure",
        "Pressure outlet",
        &[
            num("pressure", "Pressure", D::Stress).help("Pressure at the outlet, relative to the domain's reference.").req().def("0"),
            choice("outflow", "Outflow", &[("uniform", "Uniform"), ("convective", "Convective"), ("characteristic", "Characteristic")])
                .help(
                    "Uniform: the flow crosses the outlet normally. Convective: the flow leaves as it arrives, for outlets a wake or vortices reach. Characteristic: as uniform, but outgoing pressure waves leave instead of reflecting (CPU only, no checkpoints).",
                )
                .def("\"uniform\""),
            above("sigma", "Relaxation σ", D::None, 0.0, 1.0)
                .help("A characteristic outflow only: how fast its pressure relaxes to the outlet's (above 0, at most 1). Smaller reflects less of the slow waves but lets the mean pressure drift further.")
                .hint("0.25"),
        ],
    ),
    variant("periodic", "Periodic", &[]),
];

const BOX_FACES: &[(&str, &str)] =
    &[("x_min", "X min"), ("x_max", "X max"), ("y_min", "Y min"), ("y_max", "Y max"), ("z_min", "Z min"), ("z_max", "Z max")];
const BOX_FACE: Field = choice("", "Box face", BOX_FACES).help("A face of the domain's box, at the smallest or largest X, Y or Z.").req();
const OBSTACLE_FACE_FIELDS: &[Field] = &[
    reference("body", "Body", C::Body).help("An obstacle body of the design.").req(),
    topology("face", "Face", Side3::Face, "body")
        .help("A persistent face name of the body (e.g. F3); it also selects the face's split pieces.")
        .req(),
];
const OBSTACLE_FACE: Field = group("face", "Face", OBSTACLE_FACE_FIELDS).help("The obstacle face.").req();
const SURFACE_CONDITION: &[Variant] = &[
    variant("wall", "Wall at rest", &[]),
    variant(
        "moving_wall",
        "Moving wall",
        &[xyz("velocity", "Velocity", D::Velocity).help("The wall's tangential velocity; the body itself does not move.").req()],
    ),
];

const THERMAL_CONDITION: &[Variant] = &[
    variant("adiabatic", "Adiabatic", &[]),
    variant("temperature", "Temperature", &[num("value", "Temperature", D::Temperature).help("The temperature held at the boundary.").req()]),
    variant("flux", "Heat flux", &[num("value", "Heat flux", D::HeatFlux).help("Heat per area into the fluid (negative out of it).").req()]),
];

const fn face(key: &'static str, label: &'static str) -> Field {
    variants(key, label, FACE_CONDITION).hint("wall")
}

/// A wall of the fluid: a box face by name, or an obstacle face.
const FLUID_WALL: Field = name_or("", "Wall", &BOX_FACE, "Obstacle face", OBSTACLE_FACE_FIELDS);
/// The walls a monitored force or heat sums.
const MONITOR_FACES: Field =
    list("faces", "Walls", &FLUID_WALL, fieldcraft_model::steps::MAX_MONITOR_FACES).help("Box faces or obstacle faces, summed.").req();
const SIGMA_DYNAMIC: Field = choice("", "Dynamic", &[("dynamic", "From the eddy viscosity")])
    .help("Per cell and step, from the turbulence model's eddy viscosity; not with Spalart–Allmaras.");
const SIGMA_VALUE: Field = above("", "Value", D::None, 0.0, 1.0).help("One value for every cell.").hint("0.99");

const TURBULENT_PRANDTL: Field = range("prandtl", "Turbulent Prandtl", D::None, 0.1, 10.0)
    .help("The turbulent Prandtl number Pr_t of the turbulent heat diffusivity ν_t / Pr_t (with heat only); 0.85 to 0.9 is usual.")
    .hint("0.9");
/// Not listed: the halfway bounce, which the model refuses.
const WALL_MODELS: &[(&str, &str)] = &[
    ("musker", "Musker's profile"),
    ("spalding_bounce", "Spalding bounce, on-node"),
    ("spalding_bounce_matched", "Spalding bounce, matched at 4 cells"),
];
/// The only law that agrees with the ν̃ the model keeps at the wall.
const SA_WALL_MODELS: &[(&str, &str)] = &[("spalart_allmaras_bounce", "Spalart–Allmaras bounce, on-node")];
const fn wall_model(models: &'static [(&'static str, &'static str)]) -> Field {
    choice("wall_model", "Wall model", models)
        .help("Gives the cells next to no-slip walls the stress of a law of the wall, for a first cell above the viscous sublayer.")
        .hint("none: the walls are resolved")
        .notes(&[
            ("musker", "For a first cell at y⁺ 30 to 100."),
            ("spalding_bounce", "Plane no-slip box faces only, the box periodic along them; no obstacles, moving walls or heat."),
            ("spalding_bounce_matched", "As the on-node bounce, with the law read four cells from the wall."),
            ("spalart_allmaras_bounce", "The on-node bounce with the turbulence model's own wall law."),
        ])
}
const TURBULENCE: Field = variants(
    "turbulence",
    "Turbulence",
    &[
        variant(
            "smagorinsky",
            "Smagorinsky",
            &[
                above("constant", "Constant C", D::None, 0.0, 0.5).help("Smagorinsky's constant; 0.1 to 0.2 is usual, 0.17 is Lilly's value for isotropic turbulence.").req(),
                TURBULENT_PRANDTL,
                range("van_driest", "Van Driest A⁺", D::None, 1.0, 100.0)
                    .help("Damps the length scale near no-slip walls; 26 is Van Driest's value.")
                    .hint("no damping"),
                wall_model(WALL_MODELS),
            ],
        ),
        variant(
            "vreman",
            "Vreman",
            &[
                above("constant", "Constant C_s", D::None, 0.0, 0.5)
                    .help("The Smagorinsky-equivalent constant of Vreman's c = 2.5 C_s²; 0.17 gives his c = 0.07.")
                    .req(),
                TURBULENT_PRANDTL,
                wall_model(WALL_MODELS),
            ],
        ),
        variant(
            "spalart_allmaras",
            "Spalart–Allmaras",
            &[
                range("inflow_ratio", "Inflow ν̃/ν", D::None, 0.0, 100.0).help("The model's working viscosity over the fluid's, at the inflows and at the start.").hint("3"),
                TURBULENT_PRANDTL,
                wall_model(SA_WALL_MODELS),
            ],
        ),
    ],
)
.help("The eddy viscosity of what the grid does not resolve: a subgrid model of a large-eddy simulation (Smagorinsky, Vreman), or the Reynolds-averaged Spalart–Allmaras model.")
.hint("no eddy viscosity");

/// A steady-state monitor, one per row.
const FLOW_MONITOR: &[Field] = &[variants(
    "",
    "Monitor",
    &[
        variant("mass_flow", "Mass flow", &[choice("face", "Box face", BOX_FACES).help("The box face the flow passes through.").req()]),
        variant("force", "Force on walls", &[MONITOR_FACES]),
        variant("heat", "Heat into walls", &[MONITOR_FACES]),
        variant("mean_temperature", "Mean temperature", &[]),
    ],
)
.help("What the monitor watches.")
.req()];

const fn thermal_face(key: &'static str, label: &'static str) -> Field {
    variants(key, label, THERMAL_CONDITION).hint("adiabatic")
}

const FLUID_THERMAL: Field = group(
    "thermal",
    "Heat",
    &[
        num("initial_temperature", "Initial temperature", D::Temperature)
            .help("The temperature everywhere at the start, and the reference of the buoyancy.")
            .hint("0 °C"),
        xyz("gravity", "Gravity", D::Acceleration).help("Gravity for the buoyancy; zero for none. Needs the expansion coefficient."),
        positive("expansion", "Expansion β", D::Expansion).help("Volumetric thermal expansion coefficient of the fluid, for the buoyancy."),
        group(
            "faces",
            "Box faces",
            &[
                thermal_face("x_min", "X min").help("Thermal condition on the box face at the smallest X."),
                thermal_face("x_max", "X max").help("Thermal condition on the box face at the largest X."),
                thermal_face("y_min", "Y min").help("Thermal condition on the box face at the smallest Y."),
                thermal_face("y_max", "Y max").help("Thermal condition on the box face at the largest Y."),
                thermal_face("z_min", "Z min").help("Thermal condition on the box face at the smallest Z."),
                thermal_face("z_max", "Z max").help("Thermal condition on the box face at the largest Z."),
            ],
        )
        .help("The thermal condition on each face of the box; a velocity inlet carries its held temperature in."),
        rows(
            "surfaces",
            "Obstacle faces",
            &[
                OBSTACLE_FACE,
                variants("condition", "Condition", THERMAL_CONDITION)
                    .help("The thermal condition on that face.")
                    .req()
                    .def(r#"{"type": "adiabatic"}"#),
            ],
        )
        .help("Thermal conditions on single obstacle faces; every other obstacle face is adiabatic."),
        rows(
            "solids",
            "Conducting solids",
            &[
                reference("body", "Body", C::Body).help("An obstacle body that conducts heat.").req(),
                reference("material", "Material", C::Material)
                    .help("Its material: a density, a conductivity (isotropic, or per axis of the box) and a specific heat.")
                    .req(),
                num("power", "Power", D::Power).help("The heat it generates, spread over its volume (a component's dissipation).").def("0"),
                num("limit", "Temperature limit", D::Temperature)
                    .help("The highest temperature it may reach (a junction or case limit); the solve reports its peak against it.")
                    .hint("none"),
                group(
                    "radiation",
                    "Radiation",
                    &[
                        EMISSIVITY,
                        num("ambient", "Ambient temperature", D::Temperature)
                            .help("The temperature of the surroundings its faces radiate to through the fluid (the enclosure or room walls).")
                            .req(),
                    ],
                )
                .help("Radiation from its faces that touch the fluid to the surroundings, ε σ (T⁴ − T_amb⁴); faces see only the surroundings, not each other. CPU backend only so far.")
                .hint("none"),
            ],
        )
        .help("Obstacles heat conducts through, exchanging heat with the fluid across their faces (conjugate heat transfer); their faces take no thermal condition."),
        rows(
            "contacts",
            "Thermal contacts",
            &[
                references("bodies", "Bodies", C::Body).help("The two touching conducting solids.").req(),
                positive("resistance", "Resistance", D::Of(fieldcraft_model::units::Quantity::ThermalContactResistance))
                    .help("The interface layer's resistance per area (a paste's or pad's data sheet value); or give its thickness and conductivity."),
                positive("thickness", "Layer thickness", D::Length).help("The interface layer's thickness, with its conductivity."),
                positive("conductivity", "Layer conductivity", D::Conductivity).help("The interface layer's conductivity, with its thickness."),
            ],
        )
        .help("Thermal pastes, pads and gap fillers between touching conducting solids, not resolved in the lattice: each adds its resistance to the faces between the two bodies. Solids not listed touch perfectly."),
    ],
)
.help("Heat carried by the flow: needs the material's conductivity and specific heat. Off for an isothermal flow.")
.hint("isothermal when off");

const AXIS: &[(&str, &str)] = &[("x", "X"), ("y", "Y"), ("z", "Z")];

const RESISTANCE: &[Variant] = &[
    variant(
        "darcy_forchheimer",
        "Darcy–Forchheimer",
        &[
            positive("permeability", "Permeability K", D::Area).help("The viscous resistance: a force per volume of μ/K times the velocity.").req(),
            num("inertial", "Inertial C₂", D::InverseLength)
                .help(
                    "The inertial resistance per length: a force per volume of ρ C₂/2 times the velocity squared. Zero for a purely viscous medium.",
                )
                .def("0"),
        ],
    ),
    variant(
        "loss_coefficient",
        "Loss coefficient",
        &[positive("coefficient", "Loss coefficient k", D::None)
            .help("The pressure drop across the zone is k ρ u²/2 at the velocity u through it (a grille's or filter's data sheet value).")
            .req()],
    ),
];

const POROUS_ZONE: &[Field] = &[
    text("name", "Name").help("The vent's name, in the solve report.").req(),
    xyz("min", "Box min", D::Length).help("The zone's corner with the smallest coordinates.").req(),
    xyz("max", "Box max", D::Length).help("The zone's corner with the largest coordinates; it holds the cells whose centres it contains.").req(),
    choice("axis", "Flow axis", AXIS)
        .help("The axis the flow goes through it along: the thickness of a loss coefficient and the direction of its reported flow.")
        .req(),
    variants("resistance", "Resistance", RESISTANCE)
        .help("How the zone resists the flow (in every direction).")
        .req()
        .def(r#"{"type": "loss_coefficient"}"#),
];

const FAN: &[Field] = &[
    text("name", "Name").help("The fan's name, in the solve report.").req(),
    xyz("min", "Box min", D::Length).help("The fan's corner with the smallest coordinates.").req(),
    xyz("max", "Box max", D::Length)
        .help("The fan's corner with the largest coordinates: usually one or a few cells thick along its direction.")
        .req(),
    choice("direction", "Direction", &[("+x", "+X"), ("-x", "−X"), ("+y", "+Y"), ("-y", "−Y"), ("+z", "+Z"), ("-z", "−Z")])
        .help("The direction the fan blows.")
        .req(),
    table("curve", "Fan curve", D::FanCurve, &["flow", "pressure rise"], fieldcraft_model::fluid_zones::MAX_CURVE_POINTS)
        .help("The pressure–flow curve: volume flow (volume per time) increasing from 0, pressure rise not increasing.")
        .req(),
    range("relaxation", "Relaxation", D::None, MIN_FAN_RELAXATION, 1.0)
        .help("How far the pressure rise moves toward the curve each time step; smaller is steadier.")
        .hint("0.01"),
];

const ACTUATOR_DISK: &[Field] = &[
    text("name", "Name").help("The actuator disk's name, unique across zones of the domain.").req(),
    xyz("center", "Center", D::Length).help("Center of the cylindrical actuator disk.").req(),
    xyz("axis", "Thrust axis", D::None).help("Direction of positive axial thrust (normalised by the solver).").req().def("[1, 0, 0]"),
    above_zero("radius", "Outer radius", D::Length).help("Outer radius of the disk.").req(),
    positive("hub_radius", "Hub radius", D::Length)
        .help("Optional inner hub cutout radius (0 for a full disk, smaller than outer radius).")
        .hint("0"),
    above_zero("thickness", "Thickness", D::Length).help("Axial thickness of the disk along its thrust axis (at least one cell size).").req(),
    num("thrust", "Thrust", D::Force).help("Total axial thrust force along the axis (negative opposes the axis).").req(),
    num("torque", "Swirl torque", D::Moment).help("Optional shaft swirl torque about the thrust axis (right-hand rule).").hint("0"),
];

const LIQUID_REGION: &[Field] = &[
    xyz("min", "Box min", D::Length).help("The region's corner with the smallest coordinates.").req(),
    xyz("max", "Box max", D::Length).help("The region's corner with the largest coordinates; it holds the cells whose centres it contains.").req(),
];

const FREE_SURFACE: Field = group(
    "free_surface",
    "Free surface",
    &[rows("liquid", "Liquid at the start", LIQUID_REGION)
        .help("The regions that hold liquid at the start; the rest of the box is gas. Velocity inlets inject liquid, so a filling can start empty.")],
)
.help("Liquid in part of the box and gas elsewhere: the liquid moves through the gas (a filling cavity, a collapsing column, a wave). The gas is at rest at zero gauge pressure; surface tension is not modelled.");

/// What a boundary row of a finite-volume fluid region does to its faces.
const REGION_CONDITION: &[Variant] = &[
    variant("wall", "Wall", &[]),
    variant("moving_wall", "Moving wall", &[xyz("velocity", "Velocity", D::Velocity).help("The wall's sliding velocity.").req()]),
    variant(
        "rotating_wall",
        "Rotating wall",
        &[
            xyz("spin", "Spin", D::AngularVelocity).help("The angular velocity along its axis (right-hand rule).").req(),
            xyz("about", "About", D::Length).help("A point on the rotation axis.").req(),
        ],
    ),
    variant(
        "inflow",
        "Inflow",
        &[
            xyz("velocity", "Velocity", D::Velocity).help("The uniform inflow velocity, raised over the start-up ramp.").req(),
            above("gust", "Start-up gust", D::None, 0.0, 0.5)
                .help("A sideways kick of this fraction of the speed during the start-up ramp, so a symmetric flow starts shedding; empty for none."),
        ],
    ),
    variant("outflow", "Outflow", &[num("pressure", "Pressure", D::Stress).help("The gauge pressure the flow leaves at.").def("0")]),
];

pub const FLUID_REGION: &[Field] = &[
    NAME,
    reference("material", "Fluid", C::Material).help("The fluid: a density and a viscosity.").req(),
    references("bodies", "Bodies", C::Body).help("The bodies whose hex and wedge elements are the cells.").hint("every hex and wedge element"),
    rows(
        "boundaries",
        "Boundaries",
        &[
            face_rows("faces", "Faces").help("The faces this condition applies to.").req().non_empty(),
            variants("condition", "Condition", REGION_CONDITION).help("What the flow does at those faces.").req().def(r#"{"type": "wall"}"#),
        ],
    )
    .help("Conditions on faces of the cells; faces not listed are walls at rest.")
    .hint("walls by default"),
    rows(
        "periodic",
        "Periodic pairs",
        &[
            face_rows("a", "Side A").help("The faces of one side of the pair.").req().non_empty(),
            face_rows("b", "Side B").help("The faces of the other side, matched to side A by a translation.").req().non_empty(),
        ],
    )
    .help("Two face groups whose cells are matched across a translation."),
    choice("depth", "Depth", &[("auto", "Auto: one cell deep is 2D"), ("three_dimensional", "Three-dimensional")])
        .help("Auto pairs the two plane faces of a mesh one cell deep periodic, which makes it two-dimensional.")
        .def("\"auto\""),
    xyz("initial_velocity", "Initial velocity", D::Velocity).help("The fluid's velocity at the start."),
    xyz("acceleration", "Acceleration", D::Acceleration).help("A body acceleration on the fluid, such as gravity."),
    above("mach", "Mach number", D::None, 0.0, 0.3)
        .help("The artificial sound speed's Mach number: lower is closer to incompressible and lengthens the start-up.")
        .hint("0.01"),
];

/// A boundary row of a fluid region: its faces and their condition.
pub const FLUID_REGION_BOUNDARY: &[Field] = &[
    reference("region", "Region", C::FluidRegion).help("The fluid region to change.").req(),
    face_rows("faces", "Faces").help("Click the faces for this boundary in the view.").req().non_empty(),
    variants("condition", "Condition", REGION_CONDITION).help("What the flow does at those faces.").req(),
];

/// The region numbers check: a finite-volume step, or else a region.
pub const FLUID_REGION_CHECK: &[Field] = &[
    reference("step", "Step", C::Step).help("A finite-volume step to check.").hint("the first finite-volume step"),
    reference("region", "Region", C::FluidRegion).help("The region whose first finite-volume step to check."),
];

pub const FLUID_DOMAIN: &[Field] = &[
    NAME,
    reference("material", "Fluid", C::Material).help("The fluid material: needs a density and a viscosity.").req(),
    xyz("min", "Box min", D::Length).help("The box corner with the smallest coordinates.").req(),
    xyz("max", "Box max", D::Length).help("The box corner with the largest coordinates.").req(),
    positive("spacing", "Cell size", D::Length)
        .help("Lattice cell edge length. Smaller is more accurate and costs as the cube of the refinement.")
        .req(),
    group(
        "faces",
        "Box faces",
        &[
            face("x_min", "X min").help("Condition on the box face at the smallest X."),
            face("x_max", "X max").help("Condition on the box face at the largest X."),
            face("y_min", "Y min").help("Condition on the box face at the smallest Y."),
            face("y_max", "Y max").help("Condition on the box face at the largest Y."),
            face("z_min", "Z min").help("Condition on the box face at the smallest Z."),
            face("z_max", "Z max").help("Condition on the box face at the largest Z."),
        ],
    )
    .help("The condition on each face of the box."),
    references("obstacles", "Obstacles", C::Body).help("Bodies of the design the flow goes around."),
    rows(
        "surfaces",
        "Obstacle faces",
        &[
            OBSTACLE_FACE,
            variants("condition", "Condition", SURFACE_CONDITION).help("The flow condition on that face.").req().def(r#"{"type": "wall"}"#),
        ],
    )
    .help("Conditions on single obstacle faces; every other obstacle face is a wall at rest.")
    .hint("walls by default"),
    xyz("initial_velocity", "Initial velocity", D::Velocity).help("The fluid's velocity at the start."),
    xyz("acceleration", "Acceleration", D::Acceleration).help("A body acceleration on the fluid, such as gravity."),
    positive("tolerance", "Obstacle tolerance", D::Length)
        .help("How close a cell must be to an obstacle surface to count as on it.")
        .hint("a tenth of the cell size"),
    FLUID_THERMAL,
    rows("porous", "Vents and filters", POROUS_ZONE)
        .help("Porous resistance zones: vents, grilles, filters and perforated plates without resolving every hole."),
    rows("fans", "Fans", FAN).help("Fans: zones that raise the pressure by their pressure–flow curve; the solve finds the operating point."),
    rows("actuator_disks", "Actuator disks", ACTUATOR_DISK)
        .help("Cylindrical propeller and rotor momentum-source zones applying uniform axial thrust and optional swirl torque (CPU only)."),
    rows(
        "baffles",
        "Thin walls",
        &[
            text("name", "Name").help("Unique in the domain; its two sides report as baffle/<name>/low and /high.").req(),
            choice("axis", "Normal axis", AXIS).help("The axis the sheet is normal to.").req(),
            num("position", "Position", D::Length).help("Where the sheet crosses its axis: on a lattice face inside the box.").req(),
            positive("conductance", "Conductance per area", D::FilmCoefficient)
                .help("The wall's conductivity over its thickness (or one over its resistance per area); zero insulates. Used with heat.")
                .req(),
            xyz("min", "From", D::Length)
                .help("For a sheet over part of its plane: one corner of a box round that part, its sides along the sheet on lattice faces.")
                .hint("the whole plane"),
            xyz("max", "To", D::Length).help("The opposite corner of that box.").hint("the whole plane"),
        ],
    )
    .help("Zero-thickness no-slip sheets across the box or part of it; with heat they conduct through their thickness and each side's temperature and heat flux are reported. For now: closed boxes, clear of obstacles, laminar, no phase change or free surface, CPU only."),
    rows(
        "layers",
        "Absorbing layers",
        &[
            choice("face", "Face", BOX_FACES).help("The box face the layer sits next to: a velocity or pressure face.").req(),
            above_zero("width", "Width", D::Length).help("How far the layer reaches into the box from the face: a whole number of cell sizes.").req(),
            above("reflection", "Reflection", D::None, 0.0, 1.0).help("The fraction of a wave's size the layer may send back, above 0 and below 1.").req(),
            xyz("reference_velocity", "Reference velocity", D::Velocity).help("Pressure face only: the far-field velocity the layer pulls the flow toward."),
        ],
    )
    .help("Absorbing layers next to open faces, kept on edit. The fluid solve refuses them for now (not supported yet)."),
    FREE_SURFACE,
    rows_up_to(
        "refinement",
        "Refinement boxes",
        &[
            int("level", "Level", 1, fieldcraft_model::MAX_REFINEMENT_LEVELS as i64).help("1 for half the cell size, 2 for a quarter, and so on.").req(),
            xyz("min", "Box min", D::Length).help("The box's corner with the smallest coordinates.").req(),
            xyz("max", "Box max", D::Length).help("The box's corner with the largest coordinates.").req(),
        ],
        fieldcraft_model::MAX_REFINEMENT_LEVELS,
    )
    .help("Boxes of finer cells, one per level, each inside the level above; see model.fluid_domain.refine."),
];

pub const FLUID_BOUNDARY: &[Field] = &[
    reference("domain", "Domain", C::FluidDomain).help("The fluid domain to change.").req(),
    name_or("at", "Boundary", &BOX_FACE, "Obstacle face", OBSTACLE_FACE_FIELDS)
        .help("A face of the domain's box, or a named face of an obstacle body.")
        .req()
        .def("\"x_min\""),
    variants("condition", "Condition", FACE_CONDITION).help("The flow condition on that boundary.").req().def(r#"{"type": "velocity"}"#),
];

pub const FLUID_THERMAL_BOUNDARY: &[Field] = &[
    reference("domain", "Domain", C::FluidDomain).help("The fluid domain to change; it needs heat settings.").req(),
    name_or("at", "Boundary", &BOX_FACE, "Obstacle face", OBSTACLE_FACE_FIELDS)
        .help("A face of the domain's box, or a named face of an obstacle body.")
        .req()
        .def("\"x_min\""),
    variants("condition", "Condition", THERMAL_CONDITION).help("The thermal condition on that boundary.").req().def(r#"{"type": "temperature"}"#),
];

pub const FLUID_ABSORBING_LAYER: &[Field] = &[
    reference("domain", "Domain", C::FluidDomain).help("The fluid domain whose face gets the layer.").req(),
    choice("face", "Face", BOX_FACES).help("The box face the layer sits next to: a velocity or pressure face.").req(),
    above_zero("width", "Width", D::Length).help("How far the layer reaches into the box from the face: a whole number of cell sizes.").req(),
    above("reflection", "Reflection", D::None, 0.0, 1.0)
        .help("The fraction of a wave's size the layer may send back, above 0 and below 1. Smaller reflects less and needs a wider layer.")
        .req(),
    xyz("reference_velocity", "Reference velocity", D::Velocity)
        .help("Pressure face only: the far-field velocity the layer pulls the flow toward. Leave empty at a velocity face."),
    flag("remove", "Remove").help("Clear this face's absorbing layer; the other fields are then left out."),
];

pub const FLUID_ACTUATOR_DISK: &[Field] = &[
    reference("domain", "Domain", C::FluidDomain).help("The fluid domain to add or edit the actuator disk on.").req(),
    text("name", "Name").help("The actuator disk's name, unique across zones of the domain.").req(),
    xyz("center", "Center", D::Length).help("Center of the cylindrical actuator disk.").req(),
    xyz("axis", "Thrust axis", D::None).help("Direction of positive axial thrust (normalised by the solver).").req().def("[1, 0, 0]"),
    above_zero("radius", "Outer radius", D::Length).help("Outer radius of the disk.").req(),
    positive("hub_radius", "Hub radius", D::Length)
        .help("Optional inner hub cutout radius (0 for a full disk, smaller than outer radius).")
        .hint("0"),
    above_zero("thickness", "Thickness", D::Length).help("Axial thickness of the disk along its thrust axis (at least one cell size).").req(),
    num("thrust", "Thrust", D::Force).help("Total axial thrust force along the axis (negative opposes the axis).").req(),
    num("torque", "Swirl torque", D::Moment).help("Optional shaft swirl torque about the thrust axis (right-hand rule).").hint("0"),
    flag("remove", "Remove").help("Remove the named actuator disk from the domain; the other fields are then left out."),
];

pub const FLUID_COMPONENT_LIMIT: &[Field] = &[
    reference("domain", "Domain", C::FluidDomain).help("The fluid domain whose conducting solid it is.").req(),
    reference("body", "Body", C::Body).help("A conducting solid of the domain.").req(),
    num("limit", "Temperature limit", D::Temperature)
        .help("The highest temperature it may reach (a junction or case limit); empty for none.")
        .hint("none"),
];

pub const FLUID_REFINE: &[Field] = &[
    reference("domain", "Domain", C::FluidDomain).help("The fluid domain to refine.").req(),
    int("level", "Level", 1, fieldcraft_model::MAX_REFINEMENT_LEVELS as i64)
        .help("1 for half the domain's cell size, 2 for a quarter, and so on; each box sits inside the one above.")
        .req(),
    xyz("min", "Box min", D::Length).help("The box's corner with the smallest coordinates, on cell faces of the level above."),
    xyz("max", "Box max", D::Length)
        .help("The box's corner with the largest coordinates; each face sits on the domain's face or inside the level above."),
    flag("remove", "Remove").help("Removes this level's box; the corners are then left out."),
];

const PROCEDURE: Field = variants(
    "procedure",
    "Procedure",
    &[
        variant("static", "Static, linear", &[]),
        variant(
            "nonlinear_static",
            "Static, nonlinear",
            &[
                flag("nonlinear_geometry", "Nonlinear geometry")
                    .help("Account for large displacements and rotations. Needed for buckling-like and large-deflection problems.")
                    .def("true"),
                reference("continues_from", "Continues from", C::Step)
                    .existing()
                    .help("An earlier nonlinear static step whose final displacements, stresses, plastic history and contact state this step starts from.")
                    .hint("undeformed when empty"),
                range("initial_increment", "Initial increment", D::None, 0.0, 1.0)
                    .help("First increment, as a fraction of the step (0.1 = 10 %).")
                    .def("0.1"),
                range("min_increment", "Min increment", D::None, 0.0, 1.0).help("Smallest increment allowed before the step gives up.").def("1e-5"),
                range("max_increment", "Max increment", D::None, 0.0, 1.0).help("Largest increment, as a fraction of the step.").def("1.0"),
                int("max_increments", "Max increments", 1, 1_000_000).help("The most increments the step may take.").def("100"),
                int("max_iterations", "Iterations per increment", 1, 1000).help("Newton iterations before an increment is cut back.").def("16"),
                group(
                    "tolerances",
                    "Tolerances",
                    &[
                        positive("force", "Force", D::None).help("Residual force (moment), relative to the step's forces (moments).").def("1e-6"),
                        positive("displacement", "Displacement", D::None)
                            .help("Displacement (rotation) correction, relative to the increment's displacement (rotation).")
                            .def("1e-5"),
                        positive("energy", "Energy", D::None).help("Work of the residual, relative to the increment's work.").def("1e-10"),
                    ],
                )
                .help("Convergence tolerances; the defaults suit most models."),
                flag("line_search", "Line search")
                    .help("Scale each Newton correction to reduce the residual; helps with hard convergence.")
                    .def("false"),
                table("load_path", "Load path", D::None, &["fraction", "factor"], fieldcraft_model::MAX_LOAD_PATH_POINTS)
                    .help("How the load factor varies through the step: rows of step fraction (0 to 1) and load factor; a linear ramp when empty.")
                    .hint("a ramp when empty"),
                reference_map("load_paths", "Load paths per load", C::Load, &LOAD_PATH, fieldcraft_model::MAX_LOAD_PATHS).help(
                    "A load path of its own for each load named (rows of step fraction and factor); the other loads follow the load path above. Use one or the other: a step with both is refused.",
                ),
                group(
                    "imperfection",
                    "Imperfection",
                    &[
                        reference("step", "Buckling step", C::Step).help("The solved buckling step whose mode is used.").req().existing(),
                        int("mode", "Mode", 1, 100_000).help("Which buckling mode, from 1.").req().def("1"),
                        num("scale", "Largest component", D::Length)
                            .help("The largest displacement of the scaled mode, e.g. 1 % of the thickness.")
                            .req(),
                    ],
                )
                .help("Seed a buckling mode shape into the geometry, for post-buckling analysis."),
                group(
                    "arc_length",
                    "Arc length",
                    &[
                        choice("constraint", "Constraint", &[("cylindrical", "Cylindrical"), ("spherical", "Spherical")])
                            .help("Cylindrical: displacements only. Spherical: displacements and load factor.")
                            .def("\"cylindrical\""),
                        positive("max_load_factor", "Max load factor", D::None).help("Stop when the load factor reaches this.").def("1"),
                        group(
                            "displacement_limit",
                            "Displacement limit",
                            &[
                                int("node", "Node", 1, u32::MAX as i64).help("The label of the node watched.").req(),
                                int("direction", "Direction", 1, 3).help("1, 2, 3: its translation along X, Y, Z.").req().def("3"),
                                num("displacement", "Displacement", D::DofDisplacement)
                                    .help("The step stops when that translation reaches this size (its sign is ignored).")
                                    .req(),
                            ],
                        )
                        .help("Stop when a node's displacement reaches a value; at the max load factor when empty."),
                    ],
                )
                .help("Follow the load-displacement path through limit points (snap-through), with the load factor as an unknown."),
            ],
        ),
        variant(
            "buckle",
            "Buckling",
            &[
                int("modes", "Modes", 1, 100_000).help("How many buckling modes to find.").req().def("4"),
                num("shift", "Shift", D::None).help("Look for eigenvalues near this value; 0 finds the lowest."),
            ],
        ),
        variant(
            "frequency",
            "Frequency",
            &[
                int("modes", "Modes", 1, 10_000).help("How many natural frequencies to find.").req().def("10"),
                positive("min_hz", "Min frequency", D::Hertz).help("Lowest frequency of interest."),
                positive("max_hz", "Max frequency", D::Hertz).help("Highest frequency of interest."),
            ],
        ),
        variant(
            "explicit_dynamic",
            "Dynamic, explicit",
            &[
                positive("end_time", "End time", D::Time).help("Duration of the step. An impact is typically a few milliseconds.").req(),
                range("dt_scale", "Time step scale", D::None, 0.0, 1.0)
                    .help("Fraction of the stable time step used, 0 to 1; 0.9 is usual.")
                    .def("0.9"),
                int("max_increments", "Max increments", 1, 10_000_000_000).help("The most time increments the step may take.").def("10000000"),
                positive("output_interval", "Field output every", D::Time)
                    .help("Time between saved result frames; ten frames over the step when empty."),
                positive("history_interval", "History every", D::Time).help("Time between history samples."),
                reference("history_nodes", "History nodes", C::Set).help("The nodes whose displacements are recorded over time."),
                rows(
                    "initial_velocities",
                    "Initial velocities",
                    &[
                        reference("set", "Set", C::Set).help("The set given the velocity.").req(),
                        xyz("velocity", "Velocity", D::Velocity).help("Its starting velocity.").req(),
                    ],
                )
                .help("Starting velocities of sets, for impacts and drops."),
                rows(
                    "rigid_walls",
                    "Rigid walls",
                    &[
                        reference("set", "Set", C::Set).help("The nodes the wall stops.").req(),
                        xyz("point", "Point", D::Length).help("A point on the wall.").req(),
                        xyz("normal", "Normal", D::None).help("The wall's normal, pointing to the side the nodes stay on.").req(),
                        FRICTION,
                    ],
                )
                .help("Flat walls the set's nodes cannot pass."),
                group(
                    "hourglass",
                    "Hourglass control",
                    &[
                        choice("type", "Type", &[("viscous", "Viscous"), ("stiffness", "Stiffness")])
                            .help("Viscous: damping, for high-speed events. Stiffness: springs, for slower ones.")
                            .def("\"viscous\""),
                        positive("coefficient", "Coefficient", D::None).help("Strength of the hourglass control, typically 0.03–0.15."),
                    ],
                )
                .help("Suppresses zero-energy modes of reduced-integration elements."),
                group(
                    "bulk_viscosity",
                    "Bulk viscosity",
                    &[
                        positive("linear", "Linear", D::None).help("Linear bulk viscosity coefficient, typically 0.06."),
                        positive("quadratic", "Quadratic", D::None).help("Quadratic bulk viscosity coefficient, typically 1.2."),
                    ],
                )
                .help("Damps shock-wave ringing."),
                flag("nonlinear_geometry", "Nonlinear geometry").help("Account for large displacements and rotations.").def("true"),
                choice("stress_rate", "Stress rate", &[("jaumann", "Jaumann"), ("green_naghdi", "Green–Naghdi")])
                    .help("How stresses rotate with the material: Jaumann or Green–Naghdi."),
                group(
                    "mass_scaling",
                    "Mass scaling",
                    &[
                        positive("target_increment", "Target increment", D::Time).help("The time step mass scaling aims for.").req(),
                        reference("set", "Set", C::Set).help("Where mass is added; the whole model when empty."),
                    ],
                )
                .help("Adds mass to small elements so the time step reaches the target; check the added mass stays small."),
            ],
        ),
        variant(
            "implicit_dynamic",
            "Dynamic, implicit",
            &[
                positive("end_time", "End time", D::Time).help("Duration of the step.").req(),
                above_zero("increment", "Time increment", D::Time)
                    .help("The constant time step: the step is divided into whole increments of at most this. Twenty increments per period of the highest mode of interest keep its period within 1 %.")
                    .req(),
                range("hht_alpha", "HHT α", D::None, fieldcraft_model::steps::MIN_HHT_ALPHA, 0.0)
                    .help("Numerical damping of the modes the increment does not resolve, −1/3 to 0: 0 (Newmark's average acceleration) damps nothing; −0.05 to −0.1 removes high-frequency noise.")
                    .hint("0"),
                group(
                    "damping",
                    "Rayleigh damping",
                    &[
                        positive("alpha", "Rayleigh α", D::StrainRate).help("Mass-proportional damping αM: a mode at ω is damped by ζ = α/(2ω).").hint("0"),
                        positive("beta", "Rayleigh β", D::Time).help("Stiffness-proportional damping βK: a mode at ω is damped by ζ = βω/2.").hint("0"),
                    ],
                )
                .help("Damping besides the model's dashpots; undamped when empty.")
                .hint("undamped"),
                positive("output_interval", "Field output every", D::Time).help("Time between saved result frames; twenty frames over the step when empty."),
                positive("history_interval", "History every", D::Time).help("Time between history samples; a thousand over the step when empty."),
                reference("history_nodes", "History nodes", C::Set).help("The nodes whose displacements are recorded over time."),
                rows(
                    "initial_velocities",
                    "Initial velocities",
                    &[
                        reference("set", "Set", C::Set).help("The set given the velocity.").req(),
                        xyz("velocity", "Velocity", D::Velocity).help("Its starting velocity.").req(),
                    ],
                )
                .help("Starting velocities of sets; the step starts at rest otherwise."),
            ],
        ),
        variant(
            "heat_transfer",
            "Heat transfer",
            &[group(
                "transient",
                "Transient",
                &[
                    positive("end_time", "End time", D::Time).help("Duration of the transient.").req(),
                    positive("increment", "Increment", D::Time).help("Time step of the transient.").req(),
                    range("theta", "θ", D::None, 0.0, 1.0).help("Time integration: 0.5 Crank–Nicolson, 1 backward Euler (default, most stable)."),
                    num("initial_temperature", "Initial temperature", D::Temperature).help("Temperature at the start of the transient.").hint("0 °C"),
                ],
            )
            .help("Solve over time instead of for the steady state.")
            .hint("steady state when off")],
        ),
        variant("coupled_temperature_displacement", "Coupled temperature–displacement", &[]),
        variant("magnetostatic", "Magnetostatic (2D)", &[]),
        variant(
            "cavity",
            "Electromagnetic cavity",
            &[
                int("modes", "Modes", 1, 10_000).help("How many resonant modes to find.").req().def("10"),
                positive("min_hz", "Min frequency", D::Hertz).help("Lowest frequency of interest."),
                positive("max_hz", "Max frequency", D::Hertz).help("Highest frequency of interest."),
                int("order", "Element order", 1, 2)
                    .help("The Nédélec edge elements' order: 1 (6 unknowns per tetrahedron) or 2 (20), far more accurate on the same mesh.")
                    .def("2"),
            ],
        ),
        variant(
            "driven",
            "Electromagnetic driven (S-parameters)",
            &[
                positive("start_hz", "Start frequency", D::Hertz).help("The sweep's first frequency.").req(),
                positive("stop_hz", "Stop frequency", D::Hertz).help("The sweep's last frequency.").req(),
                int("points", "Points", 1, 10_000).help("Frequencies, spaced evenly from start to stop; each is one factorization.").def("1"),
                int("order", "Element order", 1, 2)
                    .help("The Nédélec edge elements' order: 1 (6 unknowns per tetrahedron) or 2 (20), far more accurate on the same mesh.")
                    .def("2"),
            ],
        ),
        variant(
            "harmonic",
            "Harmonic response",
            &[
                above_zero("start_hz", "Start frequency", D::Hertz).help("The sweep's first frequency.").req(),
                above_zero("stop_hz", "Stop frequency", D::Hertz).help("The sweep's last frequency, at or above the start.").req(),
                int("points", "Points", 1, 10_000)
                    .help("Frequencies from start to stop, both included (at least 2 when they differ); each is one factorization.")
                    .def("1"),
                choice("spacing", "Spacing", &[("linear", "Linear"), ("log", "Logarithmic")])
                    .help("Linear: evenly in frequency. Logarithmic: a constant ratio from one frequency to the next.")
                    .def("\"linear\""),
                group(
                    "damping",
                    "Damping",
                    &[
                        positive("alpha", "Rayleigh α", D::StrainRate).help("Mass-proportional damping αM: a mode at ω is damped by ζ = α/(2ω).").hint("0"),
                        positive("beta", "Rayleigh β", D::Time).help("Stiffness-proportional damping βK: a mode at ω is damped by ζ = βω/2.").hint("0"),
                        positive("structural", "Structural η", D::None)
                            .help("The loss factor η of hysteretic damping K(1 + iη): ζ = η/2 at a resonance.")
                            .hint("0"),
                    ],
                )
                .help("Damping besides the model's dashpots; undamped when empty.")
                .hint("undamped"),
                rows(
                    "phases",
                    "Load phases",
                    &[
                        reference("load", "Load", C::Load).help("A load of the step.").req(),
                        num("phase", "Phase", D::Of(Quantity::Angle)).help("The load acts as F cos(ωt + phase).").req(),
                    ],
                )
                .help("Loads that lead or lag the others; a load not listed acts at phase 0.")
                .hint("every load at phase 0"),
            ],
        ),
        variant(
            "fluid",
            "Fluid (lattice Boltzmann)",
            &[
                reference("domain", "Domain", C::FluidDomain).help("The fluid domain to solve.").req(),
                positive("end_time", "End time", D::Time).help("Simulated flow time, or give Steps.").hint("or Steps"),
                int("steps", "Steps", 1, 1_000_000_000_000).help("Lattice time steps, instead of End time."),
                positive("time_step", "Time step", D::Time)
                    .help("The lattice time step; chosen for a Mach number of 0.087 when empty.")
                    .hint("chosen for Mach 0.087"),
                int("frames", "Frames", 1, 100_000).help("How many result frames to keep.").def("10"),
                choice(
                    "collision",
                    "Collision",
                    &[("trt", "Two relaxation times"), ("regularized", "Regularized"), ("mrt", "Multiple relaxation times"), ("hrr", "Hybrid regularized")],
                )
                    .help("The lattice Boltzmann collision. Regularized stays stable with τ close to ½ (fast flows on coarse grids, sharp corners), at a little more cost per step. Hybrid regularized blends in the strain rate of finite differences (σ), which damps the shortest waves.")
                    .def("\"trt\""),
                choice("walls", "Obstacle walls", &[("halfway", "Halfway"), ("interpolated", "Interpolated"), ("interpolated_quadratic", "Interpolated, quadratic")])
                    .help("Where the links into obstacles bounce back. Halfway puts every wall halfway between cells, a staircase on curved walls. Interpolated puts it where the surface crosses each link (Bouzidi et al. 2001): curved walls second order, best with τ ≤ 1; not mass conservative; on the CPU and the GPU. Interpolated, quadratic reads three nodes in line (CPU and GPU), closer to the exact flow rate on walls off the grid; walls at rest only. With a turbulence model, curved or inclined obstacles on halfway walls are warned about.")
                    .def("\"halfway\""),
                positive("magic", "TRT Λ", D::None).help("The two-relaxation-time magic parameter; 0.1875 is usual.").hint("0.1875"),
                name_or_value("sigma", "HRR σ", &SIGMA_DYNAMIC, &SIGMA_VALUE)
                    .help("The hybrid collision's share of the populations' own stress, above 0 and at most 1 (1 is Regularized); the rest comes from finite differences of the velocity. Dynamic takes it per cell from the eddy viscosity and needs a turbulence model other than Spalart–Allmaras, which takes one fixed value.")
                    .value_first()
                    .hint("0.99"),
                flag("trace_bulk_one", "HRR trace relaxation")
                    .help("Hybrid collision only: relaxes the non-equilibrium density (trace) mode at the bulk rate 1 in every cell, which sets the bulk viscosity to 1/9 lattice units and damps density waves. For steady and low-Mach flows; keep it off for aeroacoustics and compressible transients (see the manual, Collision).")
                    .def("false"),
                positive("inlet_ramp", "Inlet ramp", D::Time)
                    .help("The time over which every velocity face rises from the initial field to its velocity. Without it a start from rest sends a pressure wave of 2/Mach dynamic pressures through the box; a ramp of m × 4 L / c_s, L the inlet-to-outlet length, leaves a residual pressure coefficient of about (4/π)(2/Mach) |cos πm| / |4m² − 1| (see the manual).")
                    .hint("none"),
                TURBULENCE,
                group(
                    "steady",
                    "Stop at steady state",
                    &[
                        range("tolerance", "Tolerance", D::None, 0.0, 1.0)
                            .help("The relative change per window: steady when, two windows in a row, every monitored quantity varies by less than this fraction of its largest value.")
                            .def("0.001"),
                        positive("window", "Window", D::Time)
                            .help("Flow time over which the change is measured; each window is sampled 8 times.")
                            .hint("a twentieth of the step"),
                        positive("min_time", "Minimum time", D::Time).help("No decision before this flow time.").hint("0"),
                        positive("divergence", "Divergence limit", D::None)
                            .help("Stop as diverged when a monitored quantity changes by more than this fraction over a window (after the minimum time).")
                            .hint("off"),
                        group(
                            "averaging",
                            "Running means",
                            &[positive("start", "From", D::Time).help("Flow time left out as start-up before the means begin.").req()],
                        )
                        .help("Decide on running means instead of the instantaneous values: for a turbulent flow, which never stops fluctuating.")
                        .hint("the instantaneous values"),
                        rows("monitors", "Also monitor", FLOW_MONITOR)
                            .help("Quantities watched besides the velocity (and temperature) residual: mass flow through a box face, force or heat on walls, the mean temperature.")
                            .hint("the residuals only"),
                    ],
                )
                .help("Stop on its own once the flow stops changing; End time or Steps is then the longest it runs.")
                .hint("runs its full length when off"),
            ],
        ),
        variant(
            "fluid_fv",
            "Fluid (finite volume)",
            &[
                reference("domain", "Region", C::FluidRegion).help("The fluid region to solve.").req(),
                positive("end_time", "End time", D::Time).help("Simulated flow time.").req(),
                positive("time_step", "Time step", D::Time).help("The largest stable time step when empty.").hint("the largest stable"),
                int("frames", "Frames", 1, 1000).help("How many result frames to keep.").def("10"),
                num("frames_from", "Frames from", D::Time).help("The time of the first frame; the frames then spread evenly to the end.").hint("0"),
                positive("ramp", "Start-up ramp", D::Time).help("The time an inflow rises over, from rest.").hint("nine acoustic periods"),
                positive("vorticity_range", "Saved vorticity range", D::None)
                    .help("The vorticity contour range, ± this multiple of U/D (the reference's speed over its length).")
                    .hint("the automatic range"),
                group(
                    "reference",
                    "Force coefficients",
                    &[
                        positive("speed", "Speed", D::Velocity).help("The reference speed U of the coefficients.").req(),
                        positive("length", "Length", D::Length).help("The reference length L of the coefficients.").req(),
                        positive("depth", "Depth", D::Length).help("The depth D the force is spread over, for a two-dimensional case.").req(),
                    ],
                )
                .help("The speed, length and depth the force coefficients are taken against.")
                .hint("from the inflow and the walls (2D)"),
                points("probes", "Probe points", D::Length, fieldcraft_model::fluid_regions::MAX_FV_PROBES)
                    .help("Points where the flow is sampled over time.")
                    .hint("none"),
            ],
        ),
    ],
)
.help("What the step solves: linear or nonlinear static, buckling, frequencies, harmonic response, implicit or explicit dynamics, heat transfer, magnetostatics or flow.");

const OUTPUT: Field = multi(
    "output",
    "Output",
    &[
        ("\"displacement\"", "Displacement"),
        ("\"reaction_force\"", "Reaction force"),
        ("\"stress\"", "Stress"),
        ("\"strain\"", "Strain"),
        ("\"plastic_strain\"", "Plastic strain"),
        ("\"temperature\"", "Temperature"),
        ("\"heat_flux\"", "Heat flux"),
        ("\"magnetic_potential\"", "Magnetic potential"),
        ("\"magnetic_field\"", "Magnetic field"),
    ],
)
.help("Which results to keep; by procedure when none is ticked.")
.hint("by procedure");
const STEP_BCS: Field =
    references("boundary_conditions", "Boundary conditions", C::BoundaryCondition).help("The boundary conditions active in the step.");
const STEP_LOADS: Field = references("loads", "Loads", C::Load).help("The loads active in the step.");

pub const STEP_CREATE: &[Field] = &[
    NAME,
    PROCEDURE.req().def(r#"{"type": "static"}"#),
    OUTPUT,
    STEP_BCS,
    STEP_LOADS,
    reference("before", "Insert before", C::Step).help("The step the new one goes before; last when empty.").hint("last").existing(),
];

pub const STEP_EDIT: &[Field] = &[reference("name", "Step", C::Step).help("The step to change.").req(), PROCEDURE, OUTPUT, STEP_BCS, STEP_LOADS];

pub const STEP_ACTIVATE: &[Field] = &[
    reference("step", "Step", C::Step).help("The step to change.").req(),
    references("boundary_conditions", "Boundary conditions", C::BoundaryCondition).help("The boundary conditions to switch on or off in the step."),
    references("loads", "Loads", C::Load).help("The loads to switch on or off in the step."),
    flag("active", "Active").help("On: they act in the step. Off: they are switched off from it on.").def("true"),
];

pub const DATUM_SUPPRESS: &[Field] = &[
    reference("name", "Datum", C::Datum).help("The datum to keep but leave out of the model.").req(),
    flag("suppressed", "Suppressed").help("On: left out (its partitions stop cutting). Off: back in the model.").def("true"),
];

pub const PARTITION_SUPPRESS: &[Field] = &[
    reference("name", "Partition", C::Partition).help("The partition to keep but leave out: its cells merge back.").req(),
    flag("suppressed", "Suppressed").help("On: the design is cut without it. Off: it cuts again.").def("true"),
];

pub const RENAME: &[Field] = &[
    choice(
        "kind",
        "Kind",
        &[
            ("set", "Set"),
            ("material", "Material"),
            ("section", "Section"),
            ("step", "Step"),
            ("boundary_condition", "Boundary condition"),
            ("load", "Load"),
            ("reference_point", "Reference point"),
            ("coupling", "Coupling"),
            ("contact", "Contact"),
            ("tie", "Tie"),
            ("point_mass", "Point mass"),
            ("spring", "Spring"),
            ("connector", "Connector"),
            ("fluid_domain", "Fluid domain"),
            ("datum", "Datum"),
            ("amplitude", "Amplitude"),
        ],
    )
    .help("What kind of definition to rename.")
    .req(),
    text("from", "Name").help("Its current name.").req(),
    text("to", "New name").help("Every definition that refers to it is changed to the new name.").req(),
];

/// One unit per quantity (`Quantity::ALL` by name, a test checks), for `model.units` overrides.
const UNIT_OVERRIDES: &[Field] = &[
    text("dimensionless", "Dimensionless").help("Shows and takes dimensionless values in this unit.").hint("1 in SI"),
    text("angle", "Angle").help("Shows and takes angle values in this unit.").hint("rad in SI"),
    text("length", "Length").help("Shows and takes length values in this unit.").hint("m in SI"),
    text("area", "Area").help("Shows and takes area values in this unit.").hint("m² in SI"),
    text("volume", "Volume").help("Shows and takes volume values in this unit.").hint("m³ in SI"),
    text("section_modulus", "Section modulus").help("Shows and takes section modulus values in this unit.").hint("m³ in SI"),
    text("second_moment_of_area", "Second moment of area").help("Shows and takes second moment of area values in this unit.").hint("m⁴ in SI"),
    text("warping_constant", "Warping constant").help("Shows and takes warping constant values in this unit.").hint("m⁶ in SI"),
    text("inverse_length", "Inverse length").help("Shows and takes inverse length values in this unit.").hint("1/m in SI"),
    text("mass", "Mass").help("Shows and takes mass values in this unit.").hint("kg in SI"),
    text("rotary_inertia", "Rotary inertia").help("Shows and takes rotary inertia values in this unit.").hint("kg·m² in SI"),
    text("density", "Density").help("Shows and takes density values in this unit.").hint("kg/m³ in SI"),
    text("specific_volume", "Specific volume").help("Shows and takes specific volume values in this unit.").hint("m³/kg in SI"),
    text("specific_volume_per_temperature", "Specific volume per temperature")
        .help("Shows and takes specific volume per temperature values in this unit.")
        .hint("m³/(kg·K) in SI"),
    text("time", "Time").help("Shows and takes time values in this unit.").hint("s in SI"),
    text("frequency", "Frequency")
        .help("Shows and takes frequency values in this unit. auto shows each value with the prefix that suits it (Hz to THz) and takes Hz.")
        .hint("Hz in SI, or auto"),
    text("angular_velocity", "Angular velocity").help("Shows and takes angular velocity values in this unit.").hint("rad/s in SI"),
    text("strain_rate", "Strain rate").help("Shows and takes strain rate values in this unit.").hint("1/s in SI"),
    text("eigenvalue", "Eigenvalue").help("Shows and takes eigenvalue values in this unit.").hint("1/s² in SI"),
    text("velocity", "Velocity").help("Shows and takes velocity values in this unit.").hint("m/s in SI"),
    text("inverse_velocity", "Inverse velocity").help("Shows and takes inverse velocity values in this unit.").hint("s/m in SI"),
    text("acceleration", "Acceleration").help("Shows and takes acceleration values in this unit.").hint("m/s² in SI"),
    text("acceleration_psd", "Acceleration PSD")
        .help("Shows and takes acceleration power spectral density values in this unit.")
        .hint("(m/s²)²/Hz in SI"),
    text("volume_flow", "Volume flow").help("Shows and takes volume flow values in this unit.").hint("m³/s in SI"),
    text("mass_flow", "Mass flow").help("Shows and takes mass flow values in this unit.").hint("kg/s in SI"),
    text("momentum", "Momentum").help("Shows and takes momentum values in this unit.").hint("N·s in SI"),
    text("force", "Force").help("Shows and takes force values in this unit.").hint("N in SI"),
    text("moment", "Moment").help("Shows and takes moment values in this unit.").hint("N·m in SI"),
    text("pressure", "Pressure").help("Shows and takes pressure values in this unit.").hint("Pa in SI"),
    text("inverse_pressure", "Inverse pressure").help("Shows and takes inverse pressure values in this unit.").hint("1/Pa in SI"),
    text("force_per_volume", "Force per volume").help("Shows and takes force per volume values in this unit.").hint("N/m³ in SI"),
    text("stiffness", "Stiffness").help("Shows and takes stiffness values in this unit.").hint("N/m in SI"),
    text("force_per_length", "Force per length").help("Shows and takes force per length values in this unit.").hint("N/m in SI"),
    text("rotational_stiffness", "Rotational stiffness").help("Shows and takes rotational stiffness values in this unit.").hint("N·m/rad in SI"),
    text("damping", "Damping").help("Shows and takes damping values in this unit.").hint("N·s/m in SI"),
    text("rotational_damping", "Rotational damping").help("Shows and takes rotational damping values in this unit.").hint("N·m·s/rad in SI"),
    text("energy", "Energy").help("Shows and takes energy values in this unit.").hint("J in SI"),
    text("power", "Power").help("Shows and takes power values in this unit.").hint("W in SI"),
    text("dynamic_viscosity", "Dynamic viscosity").help("Shows and takes dynamic viscosity values in this unit.").hint("Pa·s in SI"),
    text("kinematic_viscosity", "Kinematic viscosity").help("Shows and takes kinematic viscosity values in this unit.").hint("m²/s in SI"),
    text("temperature", "Temperature").help("Shows and takes temperature values in this unit.").hint("K in SI"),
    text("temperature_difference", "Temperature difference").help("Shows and takes temperature difference values in this unit.").hint("K in SI"),
    text("thermal_expansion", "Thermal expansion").help("Shows and takes thermal expansion values in this unit.").hint("K⁻¹ in SI"),
    text("temperature_per_pressure", "Temperature per pressure")
        .help("Shows and takes temperature per pressure values in this unit.")
        .hint("K/Pa in SI"),
    text("thermal_conductivity", "Thermal conductivity").help("Shows and takes thermal conductivity values in this unit.").hint("W/(m·K) in SI"),
    text("specific_heat", "Specific heat").help("Shows and takes specific heat values in this unit.").hint("J/(kg·K) in SI"),
    text("specific_energy", "Specific energy").help("Shows and takes specific energy values in this unit.").hint("J/kg in SI"),
    text("heat_transfer_coefficient", "Heat transfer coefficient")
        .help("Shows and takes heat transfer coefficient values in this unit.")
        .hint("W/(m²·K) in SI"),
    text("thermal_contact_resistance", "Thermal contact resistance")
        .help("Shows and takes thermal contact resistance values in this unit.")
        .hint("m²·K/W in SI"),
    text("heat_flux", "Heat flux").help("Shows and takes heat flux values in this unit.").hint("W/m² in SI"),
    text("heat_generation", "Heat generation").help("Shows and takes heat generation values in this unit.").hint("W/m³ in SI"),
    text("electrical_conductivity", "Electrical conductivity").help("Shows and takes electrical conductivity values in this unit.").hint("S/m in SI"),
    text("electrical_resistance", "Electrical resistance").help("Shows and takes electrical resistance values in this unit.").hint("Ω in SI"),
    text("electric_current_density", "Electric current density")
        .help("Shows and takes electric current density values in this unit.")
        .hint("A/m² in SI"),
    text("magnetization", "Magnetization").help("Shows and takes magnetization values in this unit.").hint("A/m in SI"),
    text("magnetic_flux_density", "Magnetic flux density").help("Shows and takes magnetic flux density values in this unit.").hint("T in SI"),
    text("magnetic_vector_potential", "Magnetic vector potential")
        .help("Shows and takes magnetic vector potential values in this unit.")
        .hint("T·m in SI"),
];

pub const UNITS: &[Field] = &[
    choice(
        "system",
        "Unit system",
        &[
            ("mm-t-s-N-MPa", "mm, t, s, N, MPa, °C"),
            ("m-kg-s-N-Pa", "m, kg, s, N, Pa, K"),
            ("mm-kg-ms-kN-GPa", "mm, kg, ms, kN, GPa, °C"),
            ("mm-g-ms-N-MPa", "mm, g, ms, N, MPa, °C"),
            ("in-lbf-s-psi", "in, lbf·s²/in, s, lbf, psi, °F"),
            ("default", "My setting"),
        ],
    )
    .help("The units this model is shown and typed in. Every value is stored in SI, so changing them never changes the model: the numbers shown follow.")
    .req()
    .def("\"mm-t-s-N-MPa\""),
    choice("temperature", "Temperature", &[("°C", "°C"), ("K", "K"), ("°F", "°F")])
        .help("The temperature scale, when not the system's. Temperature differences and the per-degree units (expansion, conductivity, specific heat, film coefficient) follow it unless overridden too: with °F, ΔT is in °F and expansion per °F.")
        .hint("the system's"),
    group("overrides", "Overrides", UNIT_OVERRIDES)
        .help("Units for single quantities, each shown and typed in the unit given (J, deg, kN·m…); the system's for the rest.")
        .hint("none"),
];

// ---- Contact ----

const FRICTION: Field = group(
    "friction",
    "Friction",
    &[
        positive("static", "Static μ", D::None)
            .help("Friction coefficient at rest. Steel on steel ≈ 0.15–0.8, rubber on concrete ≈ 0.6–1.")
            .hint("0"),
        positive("kinetic", "Kinetic μ", D::None)
            .help("Friction coefficient while sliding, usually a little lower than the static.")
            .hint("the static μ"),
        positive("decay", "Decay", D::InverseVelocity)
            .help("How fast friction falls from static to kinetic with slip rate.")
            .hint("0; per slip rate"),
    ],
)
.help("Coulomb friction between the surfaces; frictionless when off.")
.hint("frictionless");
const PENALTY: Field = range("penalty_scale", "Penalty scale", D::None, 0.0, 1.0)
    .help("Scales the contact stiffness. Lower softens contact and helps convergence, but lets surfaces interpenetrate more.")
    .def("1");
const PENETRATION: Field = choice("initial_penetration", "Initial penetration", &[("adjust", "Adjust nodes"), ("refuse", "Refuse")])
    .help("Adjust: move secondary nodes onto the main surface at the start. Refuse: report overlaps as errors.")
    .def("\"adjust\"");

pub const CONTACT_PAIR: &[Field] = &[
    NAME,
    reference("main", "Main surface", C::Set).help("The stiffer or coarser surface.").req(),
    reference("secondary", "Secondary surface", C::Set).help("The finer surface; its nodes are kept out of the main surface.").req(),
    FRICTION,
    PENALTY,
    PENETRATION,
];
pub const CONTACT_GENERAL: &[Field] = &[
    NAME,
    reference("surface", "Surface", C::Set).help("The faces that may touch each other; every exterior face when empty.").hint("every exterior face"),
    FRICTION,
    PENALTY,
    PENETRATION,
];
pub const CONTACT_EDIT: &[Field] = &[
    reference("name", "Contact", C::Contact).help("The contact to change.").req(),
    variants(
        "surfaces",
        "Surfaces",
        &[
            variant(
                "pair",
                "Pair",
                &[
                    reference("main", "Main", C::Set).help("The stiffer or coarser surface.").req(),
                    reference("secondary", "Secondary", C::Set).help("The finer surface.").req(),
                ],
            ),
            variant(
                "general",
                "General",
                &[reference("surface", "Surface", C::Set)
                    .help("The faces that may touch; every exterior face when empty.")
                    .hint("every exterior face")],
            ),
        ],
    )
    .help("A pair of surfaces, or general contact among many faces.")
    .req(),
    FRICTION,
    PENALTY,
    PENETRATION,
];
pub const TIE: &[Field] = &[
    NAME,
    reference("main", "Main surface", C::Set).help("The surface the secondary is tied to; usually the coarser mesh.").req(),
    reference("secondary", "Secondary surface", C::Set).help("The surface whose nodes are tied to the main surface.").req(),
    positive("position_tolerance", "Position tolerance", D::Length)
        .help("Secondary nodes farther than this from the main surface are left untied.")
        .hint("half the main element's thickness"),
];
pub const TIE_EDIT: &[Field] = &[
    reference("name", "Tie", C::Tie).help("The tie to change.").req(),
    reference("main", "Main surface", C::Set).help("The surface the secondary is tied to; usually the coarser mesh.").req(),
    reference("secondary", "Secondary surface", C::Set).help("The surface whose nodes are tied to the main surface.").req(),
    positive("position_tolerance", "Position tolerance", D::Length)
        .help("Secondary nodes farther than this from the main surface are left untied.")
        .hint("half the main element's thickness"),
];
/// How two bonded bodies hold each other.
const GRIP: Field = choice("grip", "Grip", &[("bonded", "Bonded"), ("sliding", "Sliding")])
    .help("Bonded: the faces move together, as if glued. Sliding: they slide on each other without friction, and neither part nor press in.")
    .def("\"bonded\"");
const BOND_TOLERANCE: Field =
    above_zero("tolerance", "Tolerance", D::Length).help("Faces farther apart than this do not count as touching.").hint("from the solver's cells");
pub const BOND: &[Field] = &[
    NAME,
    reference("first", "First faces", C::Set).help("Faces of one body.").req(),
    reference("second", "Second faces", C::Set).help("The faces of another body they lie on.").req(),
    GRIP,
    BOND_TOLERANCE,
];
pub const BOND_EDIT: &[Field] = &[
    reference("name", "Bond", C::Bond).help("The bond to change.").req(),
    reference("first", "First faces", C::Set).help("Faces of one body.").req(),
    reference("second", "Second faces", C::Set).help("The faces of another body they lie on.").req(),
    GRIP,
    BOND_TOLERANCE,
];
pub const BOND_FIND: &[Field] = &[
    references("bodies", "Bodies", C::Body)
        .help("The bodies whose faces may touch each other; every body of the design but the cells of a partitioned body when empty.")
        .hint("every body"),
    above_zero("tolerance", "Tolerance", D::Length)
        .help("Faces farther apart than this do not count as touching.")
        .hint("twice the bodies' chordal tolerance"),
    flag("create", "Create bonds").help("Also create a bond, with a set of each side's faces, for each pair of bodies that touch.").def("false"),
    GRIP,
];
pub const CONTACT_FIND: &[Field] = &[
    positive("tolerance", "Tolerance", D::Length).help("Faces closer than this count as touching.").hint("a tenth of the mean face size"),
    flag("create", "Create pairs").help("Also create a contact for each touching pair found.").def("false"),
    FRICTION,
    PENALTY,
    PENETRATION,
];

// ---- Meshing ----

const BODY: Field =
    reference("body", "Body", C::Body).help("The body to mesh; every body of the design when empty.").hint("every body of the design");
const BODIES: Field = references("bodies", "Bodies", C::Body)
    .help("Several bodies to mesh, each as if named alone, in one step; instead of Body.")
    .hint("instead of Body");
const SURFACE: Field =
    int("surface", "Imported surface", 0, 1_000_000).help("An imported surface mesh to mesh instead of a design body.").hint("instead of a body");
const TOLERANCE: Field = positive("tolerance", "Chordal tolerance", D::Length)
    .help("Largest distance between the tessellation and the true curved surface. Smaller follows curves closer, with more elements.")
    .hint("1e-3 of the diagonal");
const WELD: Field = range("weld", "Weld", D::None, 0.0, fieldcraft_mesh::surface::MAX_RELATIVE_WELD)
    .help("Points closer than this fraction of the diagonal are merged when the surface is assembled. For a confirmed tiny seam, choose less than features to preserve; this does not repair inconsistent face orientation.")
    .hint("1e-9 of the diagonal");
const WELD_DISTANCE: Field = positive("weld_distance", "Weld distance", D::Length)
    .help("Absolute distance for merging points when the surface is assembled; the larger of this and Weld times the diagonal is used. For a confirmed tiny seam, choose less than features to preserve. The default kernel tolerance does not cover every boolean retry displacement; welding does not repair inconsistent face orientation.")
    .hint("the surface's own");
const FEATURE_ANGLE: Field = range("feature_angle", "Feature angle", D::Degree, 0.0, 180.0)
    .help("Edges where faces meet at more than this angle are kept as sharp features.")
    .hint("45");

const INTERFACE_PAIR: &[Field] = &[
    text("name", "Interface set").help("Name of the geometry set containing both sides. Several pairs may share this name.").req(),
    group("a", "First CAD face", FACE_ROW).help("The face on the first material region.").req(),
    group("b", "Second CAD face", FACE_ROW).help("The matching face on the neighboring material region.").req(),
];

pub const TET: &[Field] = &[
    BODY,
    BODIES,
    variants(
        "meshing",
        "Body meshing",
        &[
            variant("automatic", "Automatic", &[rows_up_to("interfaces", "Named interfaces", INTERFACE_PAIR, super::tet_join::MAX_PAIRS)
                .help("Optionally name pairs of entire faces. A set is created only when all its pairs match node for node.")]),
            variant("independent", "Independent", &[]),
            variant(
                "together",
                "Mesh together",
                &[rows_up_to("interfaces", "Material interfaces", INTERFACE_PAIR, super::tet_join::MAX_PAIRS)
                    .help("Select opposing planar faces with the same boundary. Each participating body is regenerated with linear tetrahedra.")
                    .req()],
            ),
        ],
    )
    .help("Automatic mode tries to join touching faces and reports any that stay separate. Independent mode keeps bodies separate. Mesh together requires matching Tet4 faces or cancels the operation. Leave the body selection empty or list the paired bodies. The finer body target and local sizes apply on each interface. Exact and minimum divisions apply to straight rim edges.")
    .def(r#"{"type":"automatic"}"#),
    positive("size", "Element size", D::Length)
        .help("Target element edge length. Several elements through the thinnest wall are needed for accurate stresses.")
        .hint("the global size, else 1/20 of the diagonal"),
    choice("order", "Order", &[("linear", "Linear (tet4)"), ("quadratic", "Quadratic (tet10)")])
        .help("Linear (tet4) is fast but stiff in bending; quadratic (tet10) is far more accurate for stress.")
        .def("\"linear\""),
    TOLERANCE,
    flag("quality", "Improve quality").help("Smooth and swap elements after meshing to remove slivers.").def("true"),
    range("quality_target", "Quality target", D::Degree, 5.0, 60.0).help("The smallest dihedral angle quality improvement aims for.").hint("40"),
    range("curvature_angle", "Curvature angle", D::Degree, 0.0, 90.0)
        .help("Angle an element may span on a curved surface; smaller refines curved regions.")
        .hint("22.5"),
    range("grading", "Grading", D::None, 0.05, 2.0).help("How fast element size may grow from small to large; smaller is smoother.").hint("0.3"),
    int("max_passes", "Improvement passes", 0, 200)
        .help("The most quality-improvement passes; improvement ends by itself once three passes make no measurable gain.")
        .hint("200"),
    int("max_points", "Max points", 1, 20_000_000).help("Cap on the points the mesher creates.").hint("1000000"),
    int("max_steiner", "Max Steiner points", 0, 10_000_000).help("Cap on the points added to recover the surface.").hint("50000"),
    int("max_tets", "Max tetrahedra", 1, 50_000_000).help("Cap on the tetrahedra created.").hint("5000000"),
    WELD,
    WELD_DISTANCE,
    FEATURE_ANGLE,
];

const HEX_SIZE: Field =
    positive("size", "Element size", D::Length).help("Target element edge length.").hint("the global size, else 1/25 of the diagonal");
const HEX_ORDER: Field =
    int("order", "Order", 1, 2).help("1: linear hex8. 2: quadratic hex20, more accurate in bending.").def("1").hint("1: hex8, 2: hex20");

const SPHERE_CUBE_RATIO: Field = positive("sphere_cube_ratio", "Sphere cube ratio", D::None)
    .help("Mapped spheres only. Inner cube corner distance from the centre as a fraction of the sphere radius, strictly between 0 and 1.")
    .hint("0.5");

/// What a structured method is held to, for one body; the method finds it when empty.
const HEX_SOURCE: Field = topology("source", "Source face", Side3::Face, "body")
    .help("The face a sweep starts from; for an extrusion, a planar cap whose normal is the direction.")
    .hint("found by the method");
const HEX_TARGET: Field =
    topology("target", "Target face", Side3::Face, "body").help("The face a one-to-one sweep ends on.").hint("found by the method");
const HEX_DIRECTION: Field =
    text("direction", "Direction").help("The extrusion direction: a straight edge's name, or [x, y, z] in a script.").hint("found by the method");
const HEX_AXIS: Field = text("axis", "Axis").help("The axis of revolution: a straight edge's name or a datum axis's.").hint("found by the method");

/// The fields of mesh.hex.generate, then `extra`: mesh.hex.detect takes them all and its own.
macro_rules! hex_generate_fields {
    ($($extra:expr),* $(,)?) => {
        &[
            BODY,
            BODIES,
            HEX_SIZE,
            HEX_ORDER,
            choice(
                "method",
                "Method",
                &[
                    ("auto", "Automatic"),
                    ("extrude", "Extrude"),
                    ("sweep", "Sweep"),
                    ("revolve", "Revolve"),
                    ("mapped", "Mapped"),
                    ("decompose", "Decompose"),
                ],
            )
            .help("How to build the hexes. Automatic tries, in order, an extrusion, a sweep, a revolution and a mapped block, and uses the first that fits.")
            .notes(HEX_METHOD_NOTES)
            .def("\"auto\""),
            SPHERE_CUBE_RATIO,
            HEX_SOURCE,
            HEX_TARGET,
            HEX_DIRECTION,
            HEX_AXIS,
            int("layers", "Layers", 1, fieldcraft_mesh::hex::MAX_LAYERS as i64)
                .help("Extrude and Sweep only: the layers along the whole sweep, split at an extrusion's levels or a sweep's stages.")
                .hint("from the size"),
            range("bias", "Bias", D::None, 1.0 / fieldcraft_mesh::hex::MAX_BIAS, fieldcraft_mesh::hex::MAX_BIAS)
                .help("Extrude only: the last layer's thickness over the first's; above 1 the layers grow along the sweep.")
                .hint("1: even layers"),
            int("segments", "Segments", 1, fieldcraft_mesh::hex::MAX_LAYERS as i64)
                .help("Revolve only: the segments round the whole turn, spread evenly and split at its levels; none may turn more than a quarter turn.")
                .hint("from the size"),
            TOLERANCE,
            WELD,
            WELD_DISTANCE,
            FEATURE_ANGLE,
            $($extra,)*
        ]
    };
}

pub const HEX_GENERATE: &[Field] = hex_generate_fields!();

pub const HEX_DETECT: &[Field] = hex_generate_fields!(
    flag("grid", "Grid").help("Also preview the extrusion's, sweep's or revolution's grid: its quadrilaterals, layers or segments and hexahedra."),
    face_rows("to_surface", "Target surface").help("For one body: the faces an extrusion ends on instead of its opposite caps."),
);

/// What each structured hex method needs of the body, one line each.
const HEX_METHOD_NOTES: &[(&str, &str)] = &[
    ("auto", "Automatic: the first of Extrude, Sweep, Revolve and Mapped that fits the body."),
    ("extrude", "Extrude: the body must be one cross-section carried along a straight direction (levels allowed)."),
    ("sweep", "Sweep: a source face carried to a target face through four-sided linking faces."),
    ("revolve", "Revolve: the body must be one cross-section turned around an axis."),
    ("mapped", "Mapped: either six sides with four edges each or a body bounded by one spherical face."),
    ("decompose", "Decompose: automatic 3D multi-block decomposition for recognised crossing and boolean bodies."),
];

pub const HEX_SWEEP: &[Field] = &[
    BODY,
    BODIES,
    HEX_SIZE,
    HEX_ORDER,
    choice("method", "Method", &[("swept", "Any sweep"), ("extrude", "Extrude"), ("sweep", "Sweep"), ("revolve", "Revolve")])
        .help("How to sweep: any sweep, extrusion, sweep along a path or revolution.")
        .notes(HEX_METHOD_NOTES)
        .def("\"swept\""),
    HEX_SOURCE,
    HEX_TARGET,
    HEX_DIRECTION,
    HEX_AXIS,
    TOLERANCE,
    WELD,
    WELD_DISTANCE,
    FEATURE_ANGLE,
];

pub const HEX_MAPPED: &[Field] = &[BODY, BODIES, HEX_SIZE, HEX_ORDER, SPHERE_CUBE_RATIO, TOLERANCE, WELD, WELD_DISTANCE, FEATURE_ANGLE];

pub const HEX_BLOCKS: &[Field] = &[
    references("bodies", "Cells", C::Body)
        .help("The cells (bodies) to mesh as blocks; every body of the design when empty.")
        .hint("every body of the design"),
    HEX_SIZE,
    HEX_ORDER,
    TOLERANCE,
    WELD,
    WELD_DISTANCE,
    FEATURE_ANGLE,
];

const CELL_METHODS: &[(&str, &str)] = &[
    ("auto", "Auto (hex, else tet)"),
    ("hex", "Hex"),
    ("swept", "Swept"),
    ("extrude", "Extrude"),
    ("sweep", "Sweep"),
    ("revolve", "Revolve"),
    ("mapped", "Mapped"),
    ("decompose", "Decompose"),
    ("tet", "Tet"),
];

pub const CELLS: &[Field] = &[
    references("bodies", "Cells", C::Body)
        .help("The cells (bodies) to mesh: click them in the view. Every body of the design when none is picked.")
        .hint("every body of the design"),
    ref_choices("methods", "Methods", C::Body, CELL_METHODS).help("A meshing method for single cells; the others take Other cells' method."),
    choice(
        "default",
        "Other cells",
        &[("auto", "Auto (hex, else tet)"), ("hex", "Hex"), ("swept", "Swept"), ("mapped", "Mapped"), ("tet", "Tet"), ("blocks", "All hex (conforming blocks)")],
    )
    .help("The method for cells not listed in Methods. All hex meshes every cell as a mapped block, with the division counts of all cells assigned together so shared faces match (mesh.hex.blocks).")
    .notes(&[("blocks", "All hex: every cell must have six sides, each with four edges; leave Methods empty.")])
        .def("\"auto\""),
    HEX_SIZE,
    HEX_ORDER,
    TOLERANCE,
    choice("transition", "Hex–tet joint", &[("pyramid", "Pyramids (conforming)"), ("tie", "Tie")])
        .help("How a tet cell meets the hex cells across its partitions: a layer of pyramids on the hex faces, one conforming mesh (linear elements), or a tie between the two meshes.")
        .def("\"pyramid\""),
];

/// The most grid planes along one direction.
const MAX_GRID_PLANES: usize = super::project::MAX_GRID_CELLS + 1;
/// Most entries of a mesh.hex.project list (operations, face targets, divisions, fixed faces).
const PROJECT_LIST: usize = super::project::MAX_LIST;
/// The most blocks of a projected topology: a block index is below it.
const LAST_BLOCK: i64 = fieldcraft_mesh::project::topology::MAX_BLOCKS as i64 - 1;
/// Most layers of a topology extrusion or connection.
const TOPOLOGY_LAYERS: i64 = fieldcraft_mesh::project::topology::MAX_LAYERS as i64;

const fn topology_block(key: &'static str) -> Field {
    int(key, "Block", 0, LAST_BLOCK).help("A block of the topology, from 0 in the order the template and the operations made them.")
}
/// The directions a block face may be named by.
const FACING: &[(&str, &str)] = &[("+x", "+x"), ("-x", "−x"), ("+y", "+y"), ("-y", "−y"), ("+z", "+z"), ("-z", "−z")];
const BLOCK_FACE_FACING: Field = choice("", "Facing", FACING).help("The direction the block face faces most.");
const BLOCK_FACE_NUMBER: Field =
    int("", "Face number", 1, 6).help("The hex8 face: 1 = corners 1-2-3-4, 2 = 5-6-7-8, 3 = 1-2-6-5, 4 = 2-3-7-6, 5 = 3-4-8-7, 6 = 4-1-5-8.");
const fn block_face(key: &'static str) -> Field {
    name_or_value(key, "Face", &BLOCK_FACE_FACING, &BLOCK_FACE_NUMBER).help("A face of the block: the direction it faces, or its hex8 face number.")
}
/// A face of a block, `[block, face]`.
const BLOCK_SIDE: &[Field] = &[topology_block(""), block_face("")];
const BLOCK_SIDE_ITEM: Field = seq("", "Block face", BLOCK_SIDE).help("A block and one of its faces.");
const TOPOLOGY_LAYER_COUNT: Field = int("layers", "Layers", 1, TOPOLOGY_LAYERS).help("Blocks across the new layer.").hint("1");
const SPLIT_AXIS: Field = choice("", "Nearest axis", &[("x", "x"), ("y", "y"), ("z", "z")])
    .help("The block direction that runs nearest this axis; fractions count from its low end.");
const SPLIT_DIRECTION: Field =
    int("", "Block direction", 1, 3).help("1 along corners 1→2, 2 along 1→4, 3 along 1→5; fractions count from the block's side-0 face.");
const FRACTION: Field = range("", "Fraction", D::None, 0.0, 1.0).help("A fraction of the block's length, from 0 to 1.");
const BLOCK_INDEX: Field = topology_block("");
const O_GRID_EXTRUDE: &[Field] = &[
    xyz("offset", "Offset", D::Length).help("How far and which way the new blocks reach.").req(),
    TOPOLOGY_LAYER_COUNT,
    choice("faces", "Faces", &[("all", "The whole open face (a round branch)"), ("inner", "The inner face (a square stub)")])
        .help("What is extruded: the open face's butterfly, or only its inner block's face.")
        .hint("all"),
];
const OPERATIONS: &[Variant] = &[
    variant(
        "o_grid",
        "O-grid",
        &[
            topology_block("block").req(),
            list("open", "Open faces", &block_face(""), 6).help("Faces of the block left open (the O-grid has no layer there)."),
            per_axis("inset", "Inset", D::None, None, &["1", "2", "3"])
                .help("The inner block's size as a fraction of the block, one value or one per block direction.")
                .hint("0.5"),
            group("extrude", "Extrude", O_GRID_EXTRUDE).help("Extrude the first open face into a branch."),
        ],
    ),
    variant(
        "extrude",
        "Extrude",
        &[
            list("faces", "Faces", &BLOCK_SIDE_ITEM, PROJECT_LIST).help("The block faces extruded together.").req(),
            xyz("offset", "Offset", D::Length).help("How far and which way the new blocks reach.").req(),
            TOPOLOGY_LAYER_COUNT,
        ],
    ),
    variant(
        "connect",
        "Connect",
        &[
            seq("from", "From", BLOCK_SIDE).help("The first block face.").req(),
            seq("to", "To", BLOCK_SIDE).help("The face it is bridged to (closes a handle).").req(),
            TOPOLOGY_LAYER_COUNT,
        ],
    ),
    variant("remove", "Remove", &[list("blocks", "Blocks", &BLOCK_INDEX, PROJECT_LIST).help("The blocks carved away; later blocks renumber.").req()]),
    variant("merge", "Merge", &[positive("distance", "Distance", D::Length).help("Join block vertices closer than this.").req()]),
    variant(
        "split",
        "Split",
        &[
            topology_block("block").req(),
            name_or_value("direction", "Direction", &SPLIT_AXIS, &SPLIT_DIRECTION).help("The block direction cut across.").req(),
            list("at", "At", &FRACTION, PROJECT_LIST)
                .help("Where the cuts are, as fractions along the direction; the whole sheet of blocks the cut runs through is split.")
                .req(),
        ],
    ),
];
const OPERATION: Field = tagged("", "Operation", "op", OPERATIONS).help("One change to the block topology.");
const GRID_PLANE: Field = num("", "Plane", D::Length).help("Where a plane of the grid is.");
const GRID_PLANES: &[Field] = &[
    list("x", "x", &GRID_PLANE, MAX_GRID_PLANES).help("The planes across x, in order.").hint("the bounding box"),
    list("y", "y", &GRID_PLANE, MAX_GRID_PLANES).help("The planes across y, in order.").hint("the bounding box"),
    list("z", "z", &GRID_PLANE, MAX_GRID_PLANES).help("The planes across z, in order.").hint("the bounding box"),
];
const CARVE_RANGE: &[&str] = &["From", "To"];
const CARVE: &[Field] = &[
    tuple_from("i", "i", CARVE_RANGE, 2, true, 0.0).help("The block columns along x carved, from and to (inclusive, from 0).").hint("all"),
    tuple_from("j", "j", CARVE_RANGE, 2, true, 0.0).help("The block columns along y carved, from and to (inclusive, from 0).").hint("all"),
    tuple_from("k", "k", CARVE_RANGE, 2, true, 0.0).help("The block columns along z carved, from and to (inclusive, from 0).").hint("all"),
];
const GRID: &[Field] = &[
    group("planes", "Planes", GRID_PLANES).help("The grid's planes per axis; instead of Cells."),
    tuple("cells", "Cells", &["i", "j", "k"], 3, true).help("Blocks along x, y and z, evenly over the bounding box.").hint("1, 1, 1"),
    rows_up_to("carve", "Carve", CARVE, PROJECT_LIST).help("Ranges of blocks removed from the grid."),
];
/// The corners of a hex8 block, in order.
const HEX8_CORNERS: &[&str] = &["1", "2", "3", "4", "5", "6", "7", "8"];
const GIVEN_BLOCK: Field = tuple_from("", "Block", HEX8_CORNERS, 8, true, 0.0).help("A hex8 block: its eight vertices (from 0) in hex8 order.");
const GIVEN_BLOCKS: &[Field] = &[
    points("vertices", "Vertices", D::Length, super::project::MAX_VERTICES).help("The block vertices.").req(),
    list("blocks", "Blocks", &GIVEN_BLOCK, PROJECT_LIST).help("The blocks, each by its eight vertices.").req(),
];
const BREP_FACE: Field = topology("", "Face", Side3::Face, "body").help("A persistent face name of the body (e.g. F3).");
const FACE_TARGET: &[Field] = &[
    topology_block("block").req(),
    block_face("face").req(),
    list("to", "Body faces", &BREP_FACE, PROJECT_LIST).help("The body's faces the block face lies on.").req(),
];
const DIVISION: &[Field] = &[
    topology_block("block").req(),
    int("direction", "Direction", 1, 3).help("1 along corners 1→2, 2 along 1→4, 3 along 1→5.").req(),
    int("count", "Elements", 1, fieldcraft_mesh::block::MAX_DIVISIONS as i64).help("Elements along the direction.").req(),
];

const LEVEL: Field = num("", "Level", D::Length).help("A level: a height, or for a butterfly a distance along the axis from the centre.");

pub const HEX_PROJECT: &[Field] = &[
    reference("body", "Body", C::Body).help("The body to mesh with a projected block topology.").req(),
    HEX_SIZE,
    choice(
        "template",
        "Template",
        &[("grid", "Block grid (carve)"), ("sphere", "Sphere (7 blocks)"), ("butterfly", "Butterfly (5-block disc, extruded)"), ("blocks", "Blocks (given vertices)")],
    )
    .help("The block topology projected onto the body: a grid of blocks you may carve, the seven-block sphere, the five-block butterfly for round sections, or blocks you list.")
    .def("\"grid\""),
    xyz("center", "Centre", POINT).help("Sphere or butterfly centre.").hint("from the body's bounding box"),
    positive("radius", "Radius", D::Length).help("Sphere or butterfly radius.").hint("from the body"),
    xyz("axis", "Axis", D::None).help("Butterfly axis direction.").hint("0, 0, 1"),
    list("levels", "Levels", &LEVEL, super::project::MAX_LEVELS)
        .help("Sphere and butterfly levels; for a butterfly, distances along the axis from the centre.")
        .hint("from the bounding box"),
    range("inset", "Inset", D::None, 0.05, 0.95).help("Inner square or cube corner at this fraction of the radius.").def("0.55"),
    group("grid", "Grid", GRID).help("The block grid: planes per axis or a cell count, and blocks to carve away.").hint("one block over the bounding box"),
    group("blocks", "Blocks", GIVEN_BLOCKS).help("Template Blocks: the vertices and the hex8 blocks on them."),
    list("operations", "Operations", &OPERATION, PROJECT_LIST)
        .help("O-grids, extrusions, connections, removals, merges and splits applied in order.")
        .hint("none"),
    rows_up_to("faces", "Face targets", FACE_TARGET, PROJECT_LIST)
        .help("Block faces sent to chosen B-rep faces; other outer faces go to the nearest surfaces.")
        .hint("the nearest faces"),
    rows_up_to("divisions", "Divisions", DIVISION, PROJECT_LIST).help("Element counts per block direction.").hint("from the element size"),
    list("fixed", "Fixed faces", &BREP_FACE, PROJECT_LIST)
        .help("Faces of the body another body's mesh already covers: its element faces there are kept as they are and this mesh meets them node to node.")
        .hint("none"),
    choice("smoothing", "Smoothing", &[("elliptic", "Elliptic"), ("elliptic-controlled", "Elliptic, controlled (Thomas–Middlecoff)"), ("laplace", "Laplace"), ("none", "None")])
        .help("How interior nodes are smoothed after projection, with the boundary held on the geometry.")
        .def("\"elliptic\""),
    int("iterations", "Iterations", 1, 100_000).help("Smoothing iterations.").def("100"),
    choice("backend", "Backend", &[("cpu", "CPU"), ("coloured", "Coloured (threads)"), ("gpu", "GPU")])
        .help("Where the smoothing sweeps run: the CPU node by node (the same mesh on every machine), colour by colour on every core, or the GPU FIELDCRAFT_GPU picks (single precision, the same verdicts as coloured, smallest scaled Jacobian within 0.02 of it).")
        .def("\"cpu\""),
    range("min_quality", "Minimum quality", D::None, 0.0, 1.0).help("Smallest scaled Jacobian accepted.").def("0.2"),
    range("max_arc_angle", "Max arc angle", D::Degree, 0.0, 90.0)
        .help("The most a curved face may turn across one element; the divisions grow to keep it. 0 for no limit.")
        .def("30"),
    range("merge", "Merge distance", D::Length, 0.0, MAX_MERGE)
        .help("Join this mesh's nodes with other bodies' meshes within this distance; 0 never.")
        .hint("1e-6 of the diagonal"),
    flag("preview", "Preview only").help("Return the block topology without meshing."),
    TOLERANCE,
];

pub const CLEAR_MESH: &[Field] = &[references("bodies", "Bodies", C::Body)
    .help("The bodies whose meshes go. When none is ticked: the meshes of bodies the open design no longer has because its partitions changed (model.check lists them).")
    .hint("the bodies partitions removed")];

const MIRROR_DATUM: Field = reference("", "Datum plane", C::DatumPlane).help("A datum plane of the model.");
const MIRROR_POINT_NORMAL: &[Field] = &[
    xyz("point", "Point", D::Length).help("A point on the plane.").req(),
    xyz("normal", "Normal", D::None).help("The plane's normal; its length does not matter.").req(),
];

pub const MIRROR: &[Field] = &[
    name_or("plane", "Plane", &MIRROR_DATUM, "Point and normal", MIRROR_POINT_NORMAL)
        .help("The mirror plane: a datum plane, or a point on it and its normal.")
        .req(),
    references("bodies", "Bodies", C::Body).help("The meshed bodies to mirror; every meshed body when empty.").hint("every meshed body"),
    reference_text("as", "Images", C::Body)
        .help("The body each mirrored body becomes; when empty, the design's body at the reflected place, else <body>/mirror.")
        .hint("default"),
];

pub const SYMMETRY: &[Field] = &[
    NAME,
    reference("datum", "Datum plane", C::DatumPlane).help("The symmetry plane.").req(),
    reference("set", "Set", C::Set).help("The faces on the plane; found from the design when empty.").hint("the faces of the design on the plane"),
    references("bodies", "Bodies", C::Body).help("The bodies cut by the symmetry plane; every body when empty.").hint("every body"),
];

pub const CYCLIC_SYMMETRY_CREATE: &[Field] = &[
    NAME,
    xyz("origin", "Axis point", POINT).help("A point on the rotation axis.").req(),
    xyz("direction", "Axis direction", D::None).help("The rotation axis; any length.").req(),
    int("sectors", "Sectors", 2, 1000).help("The number of sectors in the full part.").req(),
    reference("low", "Low cut", C::Set).help("The cut the rotation starts from.").req(),
    reference("high", "High cut", C::Set).help("The cut the low one maps onto after 2π/sectors.").req(),
    number_or_auto("tolerance", "Tolerance", POINT, Some(0.0))
        .help("How far a rotated node may lie from its partner; auto: 1e-6 of the cuts' size.")
        .def("\"auto\""),
];

pub const CYCLIC_SYMMETRY_DELETE: &[Field] = &[NAME];

pub const HEX_OCTREE: &[Field] = &[
    BODY,
    BODIES,
    HEX_SIZE,
    TOLERANCE,
    int("max_depth", "Refinement levels", 0, 5)
        .help("The most times the octree may refine near thin walls, narrow faces and curves; the levels the part needs are found before meshing.")
        .hint("4"),
    int("max_elements", "Max elements", 1, 10_000_000).help("Cap on the elements created."),
    int("attempts", "Attempts", 1, 8).help("How many times to retry with adjusted settings.").hint("4"),
    int("max_sweeps", "Optimiser sweeps", 0, 10_000).help("The most smoothing sweeps.").hint("300"),
    WELD,
    WELD_DISTANCE,
    FEATURE_ANGLE,
];

/// A face by body and persistent name, a row of a face list.
const FACE_ROW: &[Field] = &[
    reference("body", "Body", C::Body).help("A body of the open design.").req(),
    topology("face", "Face", Side3::Face, "body").help("A persistent face name of the body (e.g. F3).").req().hint("persistent face name"),
];
const fn face_rows(key: &'static str, label: &'static str) -> Field {
    rows(key, label, FACE_ROW)
}

pub const HEX_EXTRUDE: &[Field] = &[
    face_rows("source", "Source")
        .help("The section: faces already meshed (by this body or a neighbour, whose nodes are shared), or one face meshed here (planar or curved): click it in the view.")
        .hint("pick the source face"),
    reference("source_set", "Source set", C::Set).help("Instead of Source: a set of quadrilaterals (a 2D mesh, or hex element faces)."),
    face_rows("to_surface", "Target surface")
        .help("The faces the last layer lies on: click them in the view once the source is picked.")
        .req()
        .hint("pick the target surface"),
    face_rows("sides", "Side faces").help("The faces the section's sides follow (they need not be straight); straight paths when empty.").hint("straight sides"),
    flag("normal", "Normal").help("Each node along the section's normal toward the target.").one_of("Path"),
    xyz("direction", "Direction", D::None).help("The direction every node moves along.").hint("the section's normal").one_of("Path"),
    int("layers", "Layers", 1, 10_000).help("The number of element layers; a section meshed here takes the global size.").hint("from the size").one_of("Layering"),
    positive("size", "Size", D::Length).help("Layer thickness, and the element size of a section meshed here.").hint("1/25 of the body").one_of("Layering").automatic(),
    range("bias", "Bias", D::None, 1.0 / fieldcraft_mesh::hex::MAX_BIAS, fieldcraft_mesh::hex::MAX_BIAS).help("The last layer's thickness over the first's: below 1 grades toward the target, above 1 toward the source.").def("1"),
    reference("body", "Body", C::Body).help("The body the elements fill; its mesh is replaced.").hint("the source face's body"),
    TOLERANCE,
];

/// A block's edge directions, from corner 1.
const BLOCK_DIRECTIONS: &[&str] = &["1-2", "1-4", "1-5"];

/// A curved or named edge of a block, by its two corners.
const BLOCK_EDGE: &[Field] = &[
    tuple("corners", "Corners", &["From", "To"], 2, true).help("The edge's two corners (1 to 8; 1 to 4 for 2D).").req(),
    text("name", "Name").help("A name for the edge; sets by geometry select it.").hint("none"),
    group("arc", "Arc", &[xyz("center", "Centre", D::Length).help("The arc's centre; the edge is the shorter arc between its corners.").req()])
        .help("A circular edge."),
    group(
        "ellipse",
        "Ellipse",
        &[
            xyz("center", "Centre", D::Length).help("The ellipse's centre.").req(),
            points("axes", "Axes", D::Length, 2).help("Its two perpendicular semi-axes.").req(),
        ],
    )
    .help("An elliptical edge."),
];
/// The names of a block's six faces, by hex8 face number.
const BLOCK_FACE_NAMES: &[Field] = &[
    text("1", "Face 1 (1-2-3-4)").help("A name for face 1 (corners 1-2-3-4).").hint("none"),
    text("2", "Face 2 (5-6-7-8)").help("A name for face 2 (corners 5-6-7-8).").hint("none"),
    text("3", "Face 3 (1-2-6-5)").help("A name for face 3 (corners 1-2-6-5).").hint("none"),
    text("4", "Face 4 (2-3-7-6)").help("A name for face 4 (corners 2-3-7-6).").hint("none"),
    text("5", "Face 5 (3-4-8-7)").help("A name for face 5 (corners 3-4-8-7).").hint("none"),
    text("6", "Face 6 (4-1-5-8)").help("A name for face 6 (corners 4-1-5-8).").hint("none"),
];
/// The names of a block's corners (four for 2D).
const BLOCK_CORNER_NAMES: &[Field] = &[
    text("1", "Corner 1").help("A name for corner 1.").hint("none"),
    text("2", "Corner 2").help("A name for corner 2.").hint("none"),
    text("3", "Corner 3").help("A name for corner 3.").hint("none"),
    text("4", "Corner 4").help("A name for corner 4.").hint("none"),
    text("5", "Corner 5").help("A name for corner 5 (3D).").hint("none"),
    text("6", "Corner 6").help("A name for corner 6 (3D).").hint("none"),
    text("7", "Corner 7").help("A name for corner 7 (3D).").hint("none"),
    text("8", "Corner 8").help("A name for corner 8 (3D).").hint("none"),
];

pub const BLOCK: &[Field] = &[
    text("body", "Body").help("Name of the new block body.").req().def("\"Block\""),
    choice(
        "kind",
        "Element",
        &[
            ("hex8", "hex8"),
            ("hex20", "hex20"),
            ("tet4", "tet4"),
            ("tet10", "tet10"),
            ("wedge6", "wedge6"),
            ("quad4", "quad4 (2D)"),
            ("quad8", "quad8 (2D)"),
            ("tri3", "tri3 (2D)"),
            ("tri6", "tri6 (2D)"),
        ],
    )
    .help("The element type of the block.")
    .req()
    .def("\"hex8\""),
    points("corners", "Corners", D::Length, 8).help("The eight corner points (four for 2D, at z = 0).").req(),
    tuple("divisions", "Divisions", BLOCK_DIRECTIONS, 2, true)
        .help("Elements along each edge direction: corner 1 to 2, 1 to 4 and 1 to 5; a 2D block takes the first two.")
        .req(),
    tuple("bias", "Bias", BLOCK_DIRECTIONS, 2, false)
        .help("Last over first element size along each direction; 1 is uniform. A 2D block takes the first two.")
        .hint("uniform"),
    rows("edges", "Curved and named edges", BLOCK_EDGE).help("Edges made arcs or ellipses, and edge names.").hint("straight, unnamed"),
    group("faces", "Face names", BLOCK_FACE_NAMES)
        .help("Names of the block's faces, by hex8 face number; sets by geometry select them.")
        .hint("none"),
    group("vertices", "Corner names", BLOCK_CORNER_NAMES).help("Names of the block's corners; sets by geometry select them.").hint("none"),
    text("face", "2D face name").help("Name of a 2D block's face.").hint("area"),
    positive("merge", "Merge distance", D::Length).help("Nodes closer than this merge with existing nodes.").hint("1e-6 of the diagonal"),
];

/// Most points a 2D mesh outline takes (`mesh.planar` refuses more).
const PLANAR_POINTS: usize = 100_000;
/// Most holes a 2D mesh outline takes.
const PLANAR_HOLES: usize = 10_000;
/// One hole of a 2D outline.
const PLANAR_HOLE: Field = table("", "Hole", D::Length, &["x", "y"], PLANAR_POINTS);

pub const PLANAR: &[Field] = &[
    positive("size", "Element size", D::Length).help("Target element edge length.").hint("the global size, else 1/25 of the region's diagonal"),
    choice("kind", "Element", &[("quad4", "quad4"), ("quad8", "quad8"), ("tri3", "tri3"), ("tri6", "tri6")])
        .help("The 2D element type.")
        .def("\"quad4\""),
    BODY,
    topology("face", "Face", Side3::Face, "body").help("A planar face of the body to mesh.").hint("a planar face of the body"),
    TOLERANCE,
    table("polygon", "Polygon", D::Length, &["x", "y"], PLANAR_POINTS)
        .help("An outline to mesh instead of a face: three or more points in the XY plane, in order round it.")
        .hint("instead of a face"),
    list("holes", "Holes", &PLANAR_HOLE, PLANAR_HOLES).help("Holes in the polygon, each an outline of three or more x, y points."),
    text("name", "Body name").help("Name of the new 2D body.").hint("Plane"),
    int("max_elements", "Max elements", 1, 4_000_000).help("Cap on the elements created."),
];

/// Line Mesh sizes its elements by a length or by a count per curve, not both.
const LINE_SIZING: &str = "Size by";
const LINE_MEMBER: Field = text("", "Member").help("A member of the frame, by its body's name.").req();
const LINE_EDGE: Field = text("", "Edge").help("An edge of the body, by its persistent name (geometry.bodies).").req();
const LINE_CURVE: Field = text("", "Curve").help("A drawn curve of the sketch, by its id (l3, a1, or a 3D curve's id).").req();
pub const LINE_GENERATE: &[Field] = &[
    reference("sketch", "Sketch", C::Sketch)
        .help("The sketch whose curves become members: its name, or F<id> as the feature graph names it.")
        .hint("or a body's edges"),
    non_empty_list("curves", "Curves", &LINE_CURVE, super::line_mesh::MAX_LINE_CURVES)
        .help("The curves to mesh; construction geometry is never meshed.")
        .hint("every drawn curve"),
    reference("body", "Body", C::Body).help("A body whose edges become members, in place of a sketch.").hint("instead of a sketch"),
    list("edges", "Edges", &LINE_EDGE, super::line_mesh::MAX_LINE_CURVES)
        .help("The body's edges, by persistent name; its shell or solid mesh's nodes on them are shared."),
    text("frame", "Frame member")
        .help("A SolidCraft Frame Member feature whose members become beams, by name or F<id>, in place of a sketch.")
        .hint("instead of a sketch"),
    list("members", "Members", &LINE_MEMBER, super::line_mesh::MAX_LINE_CURVES)
        .help("The frame's members to mesh, by body name.")
        .hint("every member"),
    reference("material", "Material", C::Material)
        .help("With a frame: each member whose profile is a beam profile gets a section of this material, oriented as it was drawn. Left empty, a first mesh makes no sections and a remesh keeps the material of the sections the last run made.")
        .hint("no sections, or the last run's"),
    choice(
        "kind",
        "Element",
        &[("beam2", "Beam (beam2)"), ("beam3", "Quadratic beam (beam3)"), ("rod2", "Rod (rod2)"), ("rod3", "Quadratic rod (rod3)")],
    )
    .help("Beams carry bending and torsion; rods (trusses) only axial force.")
    .def("\"beam2\""),
    above_zero("size", "Size", D::Length)
        .help("Target element length along the curves.")
        .hint("the global size, else 1/25 of the curves' diagonal")
        .one_of(LINE_SIZING)
        .automatic(),
    int("divisions", "Divisions", 1, super::line_mesh::MAX_LINE_DIVISIONS as i64)
        .help("Elements per curve, or per piece of a curve between joints, in place of a size.")
        .hint("from the size")
        .one_of(LINE_SIZING),
    int("max_elements", "Max elements", 1, fieldcraft_model::MAX_ELEMENTS as i64).help("Cap on the elements created.").hint("1000000"),
];

pub const SHELL: &[Field] = &[
    positive("size", "Element size", D::Length).help("Target element edge length.").hint("the global size, else 1/25 of the bodies' diagonal"),
    choice("kind", "Elements", &[("tri3", "Triangles (tri3)"), ("quad4", "Quadrilaterals (quad4)")])
        .help("The elements to make: triangles, or quadrilaterals as Quad method says.")
        .def("\"tri3\""),
    choice("method", "Quad method", &[("fast", "Fast: recombine"), ("field", "Field-aligned (Instant Meshes)")])
        .help("Quadrilaterals only. Fast: the triangles remeshed at twice the size, recombined in pairs and split once, so all quadrilaterals; with triangles allowed, recombined at the size without that split. Field-aligned: element rows follow the edges and continue across fillets and blends; needs triangles allowed.")
        .def("\"fast\""),
    flag("allow_triangles", "Allow triangles")
        .help("Quadrilaterals only: keep the triangles that pair into no good quadrilateral (quad-dominant). The fast method then skips the final split into quadrilaterals; the field-aligned method needs it for now.")
        .def("false"),
    choice("backend", "Field backend", &[("cpu", "CPU"), ("gpu", "GPU")])
        .help("Field-aligned only: where the fields are smoothed. CPU: the same mesh on every machine. GPU: the one FIELDCRAFT_GPU picks (refused when there is none), in single precision, so the mesh can differ by device; small levels stay on the CPU, so a small mesh may use no GPU. The mesh is checked on the CPU either way.")
        .def("\"cpu\""),
    flag("cleanup", "Clean up irregular nodes")
        .help("Quadrilaterals only: rearrange small groups of them round nodes without exactly four, where the worst corner does not get worse.")
        .def("false"),
    BODY,
    TOLERANCE.hint("size/20, at most 1e-3 of the diagonal; at most size/4"),
    range("corner_angle", "Corner angle", D::Degree, 1.0, 180.0)
        .help("Where a face boundary turns more than this, a node stays at the turn.")
        .hint("30"),
    int("passes", "Passes", 1, fieldcraft_mesh::shell::MAX_PASSES as i64).help("Remeshing passes: split, collapse, flip and smooth.").hint("8"),
    int("max_elements", "Max elements", 1, super::shell::MAX_SHELL_ELEMENTS as i64).help("Cap on the elements created.").hint("1000000"),
    int("order", "Element order", 1, 2).help("2: second-order elements (tri6, quad8), a node on the middle of every edge.").def("1"),
    flag("project_midside", "Project mid-side nodes")
        .help("Second order: put the mid-side nodes on the exact faces and edges (the geometry kernel's closest points), checking every element. Off: on their chords, no extra work.")
        .def("false"),
    flag("straighten", "Straighten folding nodes")
        .help("With projected mid-side nodes: one that would fold an element stays on its chord; off, such a mesh is refused.")
        .def("true"),
    flag("project_corners", "Nodes on exact edges")
        .help("Move the nodes along each edge from its tessellation onto the edge's exact curve (arcs, ellipses, splines), where no element would fold. Off: they follow the tessellation.")
        .def("false"),
];

pub const QUALITY: &[Field] = &[
    labels("elements", "Elements", LabelOf::Element).help("The elements to measure; all when empty.").hint("all"),
    int("bins", "Histogram bins", 1, 1000).help("Number of bars in the quality histogram.").def("10"),
];

/// The quality limits of `mesh.quality.mark` and `mesh.verify`.
const QUALITY_LIMITS: Field = group(
    "limits",
    "Limits",
    &[
        num("scaled_jacobian", "Scaled Jacobian at least", D::None)
            .help("Elements with a lower scaled Jacobian are marked (1 is a perfect element).")
            .hint("0.2"),
        num("min_dihedral", "Min dihedral at least", D::Degree).help("Tetrahedra with a smaller dihedral angle are marked.").hint("10"),
        num("max_dihedral", "Max dihedral at most", D::Degree).help("Tetrahedra with a larger dihedral angle are marked.").hint("165"),
        num("aspect_ratio", "Aspect ratio at most", D::None).help("Elements with a larger aspect ratio are marked.").hint("10"),
        num("min_angle", "Min angle at least", D::Degree).help("Shells with a smaller corner angle are marked.").hint("15"),
        num("max_angle", "Max angle at most", D::Degree)
            .help("Shells with a larger corner angle are marked. A concave quadrilateral's inward corner is over 180°, so the default marks it.")
            .hint("165"),
    ],
)
.help("Elements worse than a limit are marked; a limit left empty keeps its default.");

pub const QUALITY_MARK: &[Field] =
    &[labels("elements", "Elements", LabelOf::Element).help("The elements to check; all when empty.").hint("all"), QUALITY_LIMITS];

pub const VERIFY: &[Field] = &[
    reference("set", "Set", C::Set)
        .help("The set to verify: its elements; the elements its faces or edges belong to; or, for nodes only, the elements using them.")
        .req(),
    int("bins", "Histogram bins", 1, 1000).help("Number of bars in the quality histogram.").def("10"),
    QUALITY_LIMITS,
    flag("mark", "Mark failing elements").help("Draw the set's failing elements in the marker colour (set quality_marked).").def("false"),
];

pub const SURFACE_CHECK: &[Field] = &[
    reference("body", "Body", C::Body).help("The body whose surface to check.").req().hint("or an imported surface"),
    SURFACE,
    TOLERANCE,
    WELD,
    WELD_DISTANCE,
    FEATURE_ANGLE,
];

pub const NODE_ADD: &[Field] = &[
    int("label", "Label", 1, u32::MAX as i64).help("The node label.").req(),
    xyz("xyz", "Position", D::Length).help("The node's coordinates.").req().def("[0, 0, 0]"),
];
pub const LABEL: &[Field] = &[int("label", "Label", 1, u32::MAX as i64).help("The label of the node or element.").req()];
pub const MEMBER_CREATE: &[Field] = &[
    int("start", "Start node", 1, u32::MAX as i64).help("Existing node at the first end of the straight member.").req(),
    int("end", "End node", 1, u32::MAX as i64).help("Existing node at the second end of the straight member.").req(),
    int("divisions", "Divisions", 1, fieldcraft_model::MAX_ELEMENTS as i64).help("Number of equal-length line elements to create.").req(),
    choice("kind", "Element kind", &[("beam2", "Beam"), ("rod2", "Rod")])
        .help("Beam for bending and axial stiffness; rod for axial stiffness.")
        .req(),
];
pub const MEMBER_ARRAY: &[Field] = &[
    reference("set", "Element set", C::Set).help("Element set of line elements to copy.").req(),
    xyz("delta", "Delta", D::Length).help("Translation vector between consecutive copies.").req(),
    int("count", "Copies", 1, fieldcraft_model::MAX_ELEMENTS as i64).help("Number of translated copies to create.").req(),
];
pub const MEMBER_SUBDIVIDE: &[Field] = &[
    int("element", "Element", 1, u32::MAX as i64).help("Existing beam2 or rod2 element to subdivide.").req(),
    int("divisions", "Divisions", 2, fieldcraft_model::MAX_ELEMENTS as i64).help("Number of equal-length line elements to replace it with.").req(),
];
pub const MEMBER_EXTRUDE: &[Field] = &[
    int("node", "Start node", 1, u32::MAX as i64).help("Existing node to extrude from.").req(),
    xyz("delta", "Delta", D::Length).help("Extrusion vector from the start node to the new end node.").req(),
    int("divisions", "Divisions", 1, fieldcraft_model::MAX_ELEMENTS as i64).help("Number of equal-length line elements to create.").req(),
    choice("kind", "Element kind", &[("beam2", "Beam"), ("rod2", "Rod")])
        .help("Beam for bending and axial stiffness; rod for axial stiffness.")
        .req(),
];

pub const ELEMENT_ADD: &[Field] = &[
    int("label", "Label", 1, u32::MAX as i64).help("The element label.").req(),
    choice(
        "kind",
        "Kind",
        &[
            ("rod2", "rod2"),
            ("beam2", "beam2"),
            ("beam3", "beam3"),
            ("tri3", "tri3"),
            ("tri6", "tri6"),
            ("quad4", "quad4"),
            ("quad8", "quad8"),
            ("tet4", "tet4"),
            ("tet10", "tet10"),
            ("wedge6", "wedge6"),
            ("pyramid5", "pyramid5"),
            ("pyramid13", "pyramid13"),
            ("hex8", "hex8"),
            ("hex20", "hex20"),
        ],
    )
    .help("The element type.")
    .req()
    .def("\"hex8\""),
    labels("nodes", "Nodes", LabelOf::Node).help("The element's node labels in order.").req().hint("labels in order: 1, 2, 3, 4"),
];

const MERGE_TOLERANCE: Field =
    positive("tolerance", "Tolerance", D::Length).help("Nodes closer than this are one node.").hint("a millionth of the mesh's size");

pub const NODE_MERGE: &[Field] = &[
    MERGE_TOLERANCE,
    reference("set", "Set", C::Set).help("Merge only the nodes of this set (and of its elements and faces).").hint("every node"),
    choice("keep", "Keep", &[("lowest", "Lowest label"), ("highest", "Highest label")]).help("Which node of each group survives.").def("\"lowest\""),
];

pub const CHECK_DUPLICATES: &[Field] = &[MERGE_TOLERANCE];

pub const NODE_RELAX: &[Field] = &[
    xyz("center", "Centre", D::Length).help("The centre of the sphere of influence; click the mesh to place it.").hint("click the mesh"),
    positive("radius", "Radius", D::Length).help("Nodes closer to the centre than this move; Alt + scroll over the view changes it."),
    int("around_element", "Around element", 1, 99_999_999)
        .help("Instead of a centre: a sphere round this element (radius default twice its longest edge).")
        .hint("none"),
    face_rows("faces", "Faces")
        .help("Instead of a sphere: every node on these CAD faces and the elements touching them, nodes sliding on the faces. Click the faces in the view.")
        .hint("Shift-click faces"),
    labels("nodes", "Nodes", LabelOf::Node).help("Instead of a sphere: these nodes.").hint("none"),
    labels("elements", "Elements", LabelOf::Element).help("Instead of a sphere: the nodes of these elements.").hint("none"),
    references("bodies", "Bodies", C::Body).help("Only the nodes of these bodies.").hint("every body"),
    choice("mode", "Mode", &[("guarded", "Guarded (local)"), ("strong", "Strong (optimise the region)")])
        .help("Guarded: each move keeps the worst element around the node from getting worse. Strong: move the nodes of the bad elements and morph the mesh round them, nodes on CAD edges held.")
        .def("\"guarded\""),
    range("below", "Below", D::None, 0.0, 1.0).help("Strong: the elements below this scaled Jacobian are moved.").hint("0.7"),
    positive("reach", "Reach", D::Length).help("Strong: nodes this close to a moved node follow it, blended to zero at the reach.").hint("five element lengths"),
    choice("guards", "Keep a morph", &[("valid", "Unless an element inverts"), ("strict", "Only when it improves the elements")])
        .help("Strong: valid keeps every morph that inverts no element; strict keeps one only when the worst element it touches improves and no element gets longer.")
        .hint("valid"),
    int("iterations", "Iterations", 1, 200).help("Guarded: sweeps over the nodes (1 to 100). Strong: morph rounds.").hint("5 (strong: 20)"),
    range("strength", "Strength", D::None, 0.0, 1.0).help("How far each node moves toward its relaxed position, 0 to 1.").def("1"),
    choice("falloff", "Falloff", &[("smooth", "Smooth"), ("linear", "Linear"), ("none", "None")])
        .help("How the strength falls from the centre to the radius, so the edit blends into the mesh.")
        .def("\"smooth\""),
    text("field", "Keep as").help("The relaxation field to keep, to apply again after a remesh.").hint("Relax1, Relax2, …"),
    flag("reapply", "Reapply after remesh").help("Apply the field again by itself after each remesh.").def("false"),
];

pub const NODE_MOVE: &[Field] = &[
    labels("nodes", "Nodes", LabelOf::Node).help("The nodes to grab: drag a node in the view, or box-select nodes and Use selection.").hint("drag a node"),
    face_rows("faces", "Faces").help("Instead of nodes: every node on these CAD faces.").hint("none"),
    xyz("center", "Centre", D::Length).help("Instead of nodes: a sphere's centre; every node inside follows by the falloff.").hint("none"),
    xyz("by", "Move by", D::Length).help("The displacement of the grabbed nodes; dragging in the view sets it."),
    xyz("to", "Move to", D::Length).help("Instead of Move by: where the grabbed nodes' centroid (or the centre) goes.").hint("none"),
    positive("radius", "Radius", D::Length)
        .help("Nodes this close to a grabbed node follow it, blended to zero at the radius; Alt + scroll over the view changes it.")
        .hint("only the grabbed nodes"),
    choice("propagate", "Followers", &[("falloff", "Falloff (by distance)"), ("harmonic", "Harmonic (through the mesh)")])
        .help("Falloff: a node follows by the falloff of its distance. Harmonic: the move spreads through the element edges as a membrane carries it, zero at the radius.")
        .def("\"falloff\""),
    choice("falloff", "Falloff", &[("smooth", "Smooth"), ("linear", "Linear"), ("none", "None")])
        .help("Falloff followers: how the share falls from the grabbed nodes to the radius.")
        .hint("smooth"),
    range("strength", "Strength", D::None, 0.0, 1.0).help("Falloff followers: the largest share of the move a follower takes, 0 to 1.").hint("1"),
    flag("on_geometry", "Stay on the geometry")
        .help("Nodes on CAD faces slide on them, on CAD edges along them; nodes on CAD vertices stay.")
        .def("true"),
    choice("guard", "Guard", &[("no_inversion", "Scale back to no inverted element"), ("none", "None")])
        .help("No inversion: the move is scaled back until no element inverts or falls below the smallest quality.")
        .def("\"no_inversion\""),
    range("min_quality", "Smallest quality", D::None, 0.0, 1.0)
        .help("No inversion: the smallest scaled Jacobian the move may leave an element with (one already below keeps its own).")
        .def("0.05"),
];

pub const NODE_RELAX_APPLY: &[Field] = &[
    reference("field", "Field", C::Relaxation).req().help("The relaxation field kept by Relax Nodes."),
    references("bodies", "Bodies", C::Body).help("Only the nodes of these bodies.").hint("the field's bodies"),
    range("polish", "Polish", D::None, 0.0, 1.0).help("Strength of one guarded smoothing sweep after the field is applied; 0 for none.").def("0.3"),
];
pub const NODE_RELAX_DELETE: &[Field] = existing!("Relaxation field", C::Relaxation);

pub const RENUMBER: &[Field] = &[
    choice("what", "Renumber", &[("both", "Nodes and elements"), ("nodes", "Nodes"), ("elements", "Elements")])
        .help("Which labels change.")
        .def("\"both\""),
    choice("by", "Order", &[("compact", "Compact (label order)"), ("bandwidth", "Bandwidth (reverse Cuthill–McKee)"), ("body", "Body by body")])
        .help("The order of the new labels.")
        .def("\"compact\""),
    int("start", "Start", 1, 99_999_999).help("The first new label.").def("1"),
    int("offset", "Offset", -99_999_999, 99_999_999).help("Instead of an order and a start: add this to every label.").hint("none"),
];

/// Design edges by persistent name, `[{"body", "edge"}, …]`.
const SEED_EDGES: &[Field] = &[
    reference("body", "Body", C::Body).help("The body the edge is on.").req(),
    topology("edge", "Edge", Side3::Edge, "body")
        .help("The persistent edge name (geometry.bodies lists them); without its ~k number, every edge of that name.")
        .req(),
];

/// A seed divides its edges by a count or by an element size.
const DIVIDE_BY: &str = "Divide by";

pub const SEED_EDGE: &[Field] = &[
    rows("edges", "Edges", SEED_EDGES)
        .help("The design edges to seed: click them in the view.")
        .req()
        .non_empty()
        .hint("click the edges in the view"),
    int("count", "Count", 1, 100_000).help("Number of elements along each edge.").one_of(DIVIDE_BY),
    positive("size", "Size", D::Length).help("Element length along the edge, instead of a count.").one_of(DIVIDE_BY),
    group(
        "bias",
        "Bias",
        &[
            range("ratio", "Ratio", D::None, 1.0, 1e4).help("Largest element over smallest; 1 is uniform.").req().def("1"),
            choice("toward", "Small toward", &[("start", "Start"), ("end", "End"), ("both", "Both ends")])
                .help("Which end gets the small elements.")
                .req()
                .def("\"end\""),
        ],
    )
    .help("Grade the elements along the edge."),
    choice("constraint", "Constraint", &[("exact", "Exact"), ("min", "At least"), ("free", "Free (a goal)")])
        .help("Exact: the mesher must match the count. At least: it may add more. Free: a goal only.")
        .def("\"exact\""),
];

pub const SEED_FACE: &[Field] = &[
    face_rows("faces", "Faces").help("Faces whose edges to seed: click them in the view.").req().non_empty().hint("click the faces in the view"),
    int("count", "Count", 1, 100_000).help("Number of elements along each edge of the faces.").one_of(DIVIDE_BY),
    positive("size", "Size", D::Length).help("Element length along each edge, instead of a count.").one_of(DIVIDE_BY),
    group(
        "bias",
        "Bias",
        &[
            range("ratio", "Ratio", D::None, 1.0, 1e4).help("Largest element over smallest; 1 is uniform.").req().def("1"),
            choice("toward", "Small toward", &[("both", "Both ends")])
                .help("Each edge gets small elements at both ends; seed an edge for a one-sided grading.")
                .req()
                .def("\"both\""),
        ],
    )
    .help("Grade the elements along each edge."),
    choice("constraint", "Constraint", &[("exact", "Exact"), ("min", "At least"), ("free", "Free (a goal)")])
        .help("Exact: the mesher must match the count. At least: it may add more. Free: a goal only.")
        .def("\"exact\""),
];

pub const SEED_CLEAR: &[Field] = &[
    rows("edges", "Edges", SEED_EDGES).help("The design edges whose seeds to clear; every seed when empty, and no faces.").hint("every seed"),
    face_rows("faces", "Faces").help("The faces to clear; every seed when empty, and no edges.").hint("every seed"),
];

pub const SIZE_SET: &[Field] = &[
    NAME,
    positive("size", "Element size", D::Length).help("The element size in the region.").req(),
    face_rows("faces", "Faces").help("Faces to refine: click them in the view.").hint("or bodies, a box or a sphere"),
    references("bodies", "Bodies", C::Body).help("Whole bodies meshed at this size.").hint("or faces, a box or a sphere"),
    group(
        "box",
        "Box",
        &[
            xyz("min", "Box min", D::Length).help("The box corner with the smallest coordinates.").req(),
            xyz("max", "Box max", D::Length).help("The box corner with the largest coordinates.").req(),
        ],
    )
    .help("An axis-aligned box to refine."),
    group(
        "sphere",
        "Sphere",
        &[
            xyz("center", "Centre", D::Length).help("The sphere's centre; click the model to place it.").req(),
            positive("radius", "Radius", D::Length).help("The sphere's radius.").req(),
        ],
    )
    .help("A sphere to refine."),
    range("growth", "Growth rate", D::None, 0.05, 2.0)
        .help("How fast elements grow away from this region: the largest change of element size per unit length, so neighbouring elements differ by about 1 + rate (0.1: about 1.1 times, 0.5: about 1.5 times).")
        .hint("the model's rate"),
];

pub const SIZE_GLOBAL: &[Field] = &[positive("size", "Element size", D::Length)
    .help("The model's element size: every mesher starts from it when its own size is not given, refined by edge seeds and local sizes.")
    .req()];

pub const SIZE_GROWTH: &[Field] =
    &[range("rate", "Growth rate", D::None, 0.05, 2.0).help("The largest change of element size per unit length away from a local size.").def("0.3")];

pub const SIZE_CLEAR: &[Field] =
    &[references("names", "Local sizes", C::SizeControl).help("The size controls to remove; every one when empty.").hint("every one")];

pub const DELAUNAY_POINTS: &[Field] = &[points("points", "Points", D::Length, 20_000).help("The points to triangulate.").req()];

pub const TAG: &[Field] = &[
    group(
        "geometry",
        "Geometry",
        &[
            reference("body", "Body", C::Body).help("A body of the open design.").req(),
            topology("face", "Face", Side3::Face, "body").help("A persistent face name."),
            topology("edge", "Edge", Side3::Edge, "body").help("A persistent edge name."),
            topology("vertex", "Vertex", Side3::Vertex, "body").help("A persistent vertex name."),
        ],
    )
    .help("The geometry the mesh entities are tagged with.")
    .req(),
    labels("elements", "Elements", LabelOf::Element).help("Element labels."),
    sides("faces", "Element faces", Side::Face).help("Element faces as element:face: 1-20:3, 25:1.").hint("element:face"),
    sides("edges", "Element edges", Side::Edge).help("Element edges as element:edge: 1-20:3, 25:1.").hint("element:edge"),
    labels("nodes", "Nodes", LabelOf::Node).help("Node labels."),
];

pub const MESH_ON: &[Field] = &[
    rows(
        "geometry",
        "Geometry",
        &[
            reference("body", "Body", C::Body).help("A body of the open design.").req(),
            topology("face", "Face", Side3::Face, "body").help("A persistent face name of the body; the whole body when empty."),
            topology("edge", "Edge", Side3::Edge, "body").help("A persistent edge name of the body."),
            topology("vertex", "Vertex", Side3::Vertex, "body").help("A persistent vertex name of the body."),
        ],
    )
    .help("The bodies, faces, edges or vertices whose mesh to find.")
    .req(),
    choice("kind", "Find", &[("nodes", "Nodes"), ("elements", "Elements"), ("faces", "Element faces"), ("edges", "Element edges")])
        .help("What to find on the geometry: its nodes, its elements (those filling it and those touching it by a face or edge), its element faces or its element edges.")
        .req(),
];

// ---- Geometry and files ----

pub const EXPORT_STEP: &[Field] =
    &[path("path", "STEP file", true).help("Save the current bodies with their CAD and geometry set names to a new .step or .stp file.").req()];

pub const OPEN_DESIGN: &[Field] = &[
    path("path", "Design", false).help("The SolidCraft, STEP or IGES file to open.").req(),
    choice("model", "Model", &[("keep", "Keep"), ("new", "New")])
        .help("Keep: the current model takes the new geometry. New: start a new model.")
        .def("\"keep\""),
];
const POINT: Dim = D::Length;
pub const DATUM_PLANE: &[Field] = &[
    NAME,
    variants(
        "by",
        "Definition",
        &[
            variant(
                "offset",
                "Principal plane",
                &[
                    choice("plane", "Plane", &[("yz", "YZ (normal X)"), ("zx", "ZX (normal Y)"), ("xy", "XY (normal Z)")])
                        .help("The principal plane.")
                        .req(),
                    num("offset", "Offset", POINT).help("Distance along the plane's normal.").def("0"),
                ],
            ),
            variant(
                "three_points",
                "Three points",
                &[
                    xyz("a", "Point A", POINT).help("First point.").req(),
                    xyz("b", "Point B", POINT).help("Second point.").req(),
                    xyz("c", "Point C", POINT).help("Third point.").req(),
                ],
            ),
            variant(
                "point_normal",
                "Point and normal",
                &[
                    xyz("point", "Point", POINT).help("A point on the plane.").req(),
                    xyz("normal", "Normal", D::None).help("The plane's normal direction.").req(),
                ],
            ),
            variant(
                "datum_points",
                "Three datum points",
                &[
                    reference("a", "Point A", C::DatumPoint).help("First datum point.").req(),
                    reference("b", "Point B", C::DatumPoint).help("Second datum point.").req(),
                    reference("c", "Point C", C::DatumPoint).help("Third datum point.").req(),
                ],
            ),
            variant(
                "normal_to_axis",
                "Normal to an axis",
                &[
                    reference("axis", "Axis", C::DatumAxis).help("The datum axis the plane is normal to.").req(),
                    reference("point", "Through", C::DatumPoint)
                        .help("A datum point on the plane; the axis's own point when empty.")
                        .hint("the axis's point"),
                ],
            ),
        ],
    )
    .help("How the plane is defined.")
    .req()
    .def(r#"{"type": "offset"}"#),
];
pub const DATUM_AXIS: &[Field] = &[
    NAME,
    variants(
        "by",
        "Definition",
        &[
            variant(
                "principal",
                "Principal axis",
                &[
                    choice("axis", "Axis", &[("x", "X"), ("y", "Y"), ("z", "Z")]).help("The principal direction.").req(),
                    xyz("through", "Through", POINT).help("A point the axis passes through; the origin when empty.").hint("the origin"),
                ],
            ),
            variant(
                "two_points",
                "Two points",
                &[
                    xyz("a", "Point A", POINT).help("First point on the axis.").req(),
                    xyz("b", "Point B", POINT).help("Second point on the axis.").req(),
                ],
            ),
            variant(
                "point_direction",
                "Point and direction",
                &[
                    xyz("point", "Point", POINT).help("A point on the axis.").req(),
                    xyz("direction", "Direction", D::None).help("The axis direction.").req(),
                ],
            ),
            variant(
                "datum_points",
                "Two datum points",
                &[
                    reference("a", "Point A", C::DatumPoint).help("First datum point on the axis.").req(),
                    reference("b", "Point B", C::DatumPoint).help("Second datum point on the axis.").req(),
                ],
            ),
        ],
    )
    .help("How the axis is defined.")
    .req()
    .def(r#"{"type": "principal"}"#),
];
pub const RIGID_WALL: &[Field] = &[
    reference("step", "Step", C::Step)
        .help("The explicit dynamics step the wall acts in; the model's only one when empty.")
        .hint("the explicit step"),
    reference("set", "Set", C::Set).help("The nodes the wall stops: pick them in the view, or choose a set.").req(),
    xyz("point", "Point", D::Length).help("A point on the wall.").req().def("[0, 0, 0]"),
    xyz("normal", "Normal", D::None).help("The wall's normal, pointing to the side the nodes stay on.").req().def("[0, 0, 1]"),
    FRICTION,
];
pub const RIGID_WALL_DELETE: &[Field] = &[
    reference("step", "Step", C::Step).help("The explicit dynamics step.").req(),
    int("index", "Wall", 0, MAX_ROWS as i64).help("The wall's place in the step's rigid walls, from 0.").req(),
];
pub const RIGID_WALL_EDIT: &[Field] = &[
    reference("step", "Step", C::Step)
        .help("The explicit dynamics step the wall acts in; the model's only one when empty.")
        .hint("the explicit step"),
    int("index", "Wall", 0, MAX_ROWS as i64).help("The wall's place in the step's rigid walls, from 0.").req(),
    reference("set", "Set", C::Set).help("The nodes the wall stops.").hint("unchanged"),
    xyz("point", "Point", D::Length).help("A point on the wall.").hint("unchanged"),
    xyz("normal", "Normal", D::None).help("The wall's normal, pointing to the side the nodes stay on.").hint("unchanged"),
    FRICTION,
];
pub const CENTRE: &[Field] = &[
    rows(
        "geometry",
        "Geometry",
        &[
            reference("body", "Body", C::Body).help("A body of the open design.").req(),
            topology("face", "Face", Side3::Face, "body").help("A persistent face name of the body."),
            topology("edge", "Edge", Side3::Edge, "body").help("A persistent edge name of the body."),
            topology("vertex", "Vertex", Side3::Vertex, "body").help("A persistent vertex name of the body."),
        ],
    )
    .help("Faces or edges (a hole's faces or rim give its centre), or one vertex."),
    labels("nodes", "Nodes", LabelOf::Node).help("Mesh node labels: their mean.").hint("none"),
];
pub const DATUM_POINT: &[Field] = &[
    NAME,
    variants(
        "by",
        "Definition",
        &[
            variant("coordinates", "Coordinates", &[xyz("point", "Point", POINT).help("The point's coordinates.").req()]),
            variant(
                "vertex",
                "Vertex",
                &[
                    reference("body", "Body", C::Body).help("The body the vertex belongs to.").req(),
                    topology("vertex", "Vertex", Side3::Vertex, "body")
                        .help("The vertex's persistent name: pick it with Select: Vertices and Use selection (geometry.bodies lists every body's vertices).")
                        .req(),
                ],
            ),
            variant(
                "edge",
                "On an edge",
                &[
                    reference("body", "Body", C::Body).help("The body the edge belongs to.").req(),
                    topology("edge", "Edge", Side3::Edge, "body").help("The edge's persistent name.").req(),
                    range("fraction", "Fraction", D::None, 0.0, 1.0).help("How far along the edge from its start: 0.5 is its midpoint.").def("0.5"),
                ],
            ),
            variant(
                "face_centre",
                "Face centre",
                &[
                    reference("body", "Body", C::Body).help("The body the face belongs to.").req(),
                    topology("face", "Face", Side3::Face, "body").help("The face's persistent name.").req(),
                ],
            ),
            variant(
                "axis_plane",
                "Axis and plane",
                &[
                    reference("axis", "Axis", C::DatumAxis).help("The datum axis.").req(),
                    reference("plane", "Plane", C::DatumPlane).help("The datum plane the axis crosses.").req(),
                ],
            ),
        ],
    )
    .help("How the point is defined.")
    .req()
    .def(r#"{"type": "coordinates"}"#),
];
// The camera of a view or a picture (ui.camera's parameters, `view::camera`).
const CAMERA_POINT: Field = xyz("", "Point", D::Length).help("The point the camera looks at.");
const CAMERA_CENTRE: &[Field] = &[
    choice("center_of", "Centre of", &[("mass", "Mass"), ("bbox", "Bounding box")])
        .help("The centre of mass of the bodies, or of their bounding box.")
        .hint("mass"),
    references("bodies", "Bodies", C::Body).help("The bodies whose centre it looks at.").hint("every body drawn"),
];
// A box the picture fits: its centre is looked at, and the frame fits it at the viewport's aspect.
const CAMERA_BOX: &[Field] = &[
    xyz("min", "Min", D::Length).help("The corner below the others in every axis."),
    xyz("max", "Max", D::Length).help("The corner above the others in every axis."),
];
const CAMERA: &[Field] = &[
    num("yaw", "Yaw", D::Degree).help("The turn about the vertical (z) axis.").req(),
    num("pitch", "Pitch", D::Degree).help("The elevation above the horizontal plane.").req(),
    above_zero("distance", "Distance", D::Length).help("From the camera to the point it looks at; instead of Fit.").hint("the camera's"),
    name_or("target", "Target", &CAMERA_POINT, "Centre of bodies", CAMERA_CENTRE)
        .help("What the camera looks at: a point, or the centre of bodies.")
        .hint("the model's centre of mass"),
    flag("fit", "Fit").help("The target's bodies fill the frame (not with a distance)."),
    group("box", "Box", CAMERA_BOX).help("A box the frame fits (alone: not with a target, distance or fit)."),
    range("fov", "Field of view", D::Degree, 0.0, crate::view::Aim::MAX_FOV)
        .help("The vertical field of view; 0 is orthographic.")
        .hint("the camera's"),
    num("roll", "Roll", D::Degree).help("The turn of the picture about the line of sight.").hint("0, upright"),
];
pub const VIEW_SECTION: &[Field] = &[
    choice("plane", "Plane", &[("x", "Normal to X"), ("y", "Normal to Y"), ("z", "Normal to Z")])
        .help("The plane normal to an axis; the side the axis points to is taken away (flip for the other)."),
    num("at", "At", D::Length).help("Where the plane crosses the axis.").hint("the middle of the mesh"),
    flag("flip", "Flip").help("Take away the other side."),
    xyz("origin", "Origin", D::Length).help("A point on a plane of any direction (with Normal, instead of Plane)."),
    vector("normal", "Normal", D::None, &["X", "Y", "Z"]).help("The direction of the side taken away."),
    flag("off", "Off").help("Draw the model whole again."),
];
pub const VIEW_STYLE: &[Field] =
    &[choice("style", "Style", &[("shaded_edges", "Shaded with edges"), ("shaded", "Shaded"), ("wireframe", "Wireframe")])
        .help("How pictures draw the model.")
        .req()];
pub const VIEW_SAVE: &[Field] = &[
    text("name", "Name").help("The view's name; a view of that name is replaced.").req(),
    group("camera", "Camera", CAMERA).help("The camera kept: where it looks from and at.").hint("the camera last aimed"),
    flag("results", "Results display").help("Keep what the results display shows with the camera.").def("true"),
];
pub const SOLVE_SETTINGS: &[Field] = &[
    reference("step", "Step", C::Step).help("The fluid step the preference is for; other steps choose no backend.").hint("list every step's"),
    choice("backend", "Backend", &[("cpu", "CPU"), ("gpu", "GPU"), ("none", "No preference")])
        .help("The backend the step prefers to be solved on, saved with the model; this machine may override it. A step needs one; with both empty every step's settings are listed.")
        .hint("choose one for a step"),
    choice("fallback", "Fallback", &[("cpu", "CPU"), ("none", "None (refuse)")])
        .help("Where a GPU preference falls back on a machine with no suitable GPU.")
        .hint("CPU"),
];
pub const IMAGE_SAVE: &[Field] = &[
    path("path", "File", true).help("The PNG picture to write.").req(),
    tuple("size", "Size", &["Width", "Height"], 2, true).help("The picture's width and height in pixels, each 16 to 4096.").hint("1600 × 1000"),
    group("camera", "Camera", CAMERA).help("The camera the picture is taken with: where it looks from and at.").hint("the viewport's camera"),
];
pub const VIEW_NAME: &[Field] = &[reference("name", "View", C::SavedView).help("The saved view.").req()];

// ---- The 3D mouse (view.spacemouse.set) ----

const SPACEMOUSE_GAIN: &[Field] = &[
    range("pan_x", "Pan left/right", D::None, 0.0, 10.0).help("Sensitivity of panning left and right, 0 to 10; 1 is the default rate."),
    range("pan_y", "Pan up/down", D::None, 0.0, 10.0).help("Sensitivity of panning up and down, 0 to 10."),
    range("zoom", "Zoom", D::None, 0.0, 10.0).help("Sensitivity of zooming (pushing and pulling the cap), 0 to 10."),
    range("rot_x", "Tilt", D::None, 0.0, 10.0).help("Sensitivity of tilting the model forward and back, 0 to 10."),
    range("rot_y", "Spin", D::None, 0.0, 10.0).help("Sensitivity of spinning the model about the vertical, 0 to 10."),
    range("rot_z", "Roll", D::None, 0.0, 10.0).help("Sensitivity of rolling (the view stays upright, so roll is not used yet), 0 to 10."),
];
const fn spacemouse_flags(what: &'static str) -> [Field; 6] {
    [
        flag("pan_x", "Pan left/right").help(what),
        flag("pan_y", "Pan up/down").help(what),
        flag("zoom", "Zoom").help(what),
        flag("rot_x", "Tilt").help(what),
        flag("rot_y", "Spin").help(what),
        flag("rot_z", "Roll").help(what),
    ]
}
const SPACEMOUSE_INVERT: &[Field] = &spacemouse_flags("Move the other way on this motion.");
const SPACEMOUSE_MUTED: &[Field] = &spacemouse_flags("Turn this motion off: the cap no longer moves the view this way.");
const SPACEMOUSE_SMOOTHING: &[Field] = &[
    flag("enabled", "Smoothing").help("Filter the device's noise (1 euro filter); off passes each reading straight through."),
    range("min_cutoff_hz", "Steadiness cutoff (Hz)", D::None, 0.05, 50.0)
        .help("Filter cutoff while the cap is nearly still, in hertz: lower is steadier but lags more. Default 2."),
    range("beta", "Speed response", D::None, 0.0, 100.0).help("How quickly the filter opens up on fast moves: higher lags less. Default 4."),
    range("derivative_cutoff_hz", "Speed cutoff (Hz)", D::None, 0.05, 50.0).help("Cutoff of the filter's speed estimate, in hertz. Default 1."),
];
pub const SPACEMOUSE_SET: &[Field] = &[
    flag("enabled", "3D mouse").help("Read a 3D mouse at all; off closes the device in the desktop app."),
    range("full_scale", "Full scale (counts)", D::None, 50.0, 2000.0)
        .help("Raw device counts that read as a firm push, 50 to 2000; smaller makes the cap more sensitive. Default 350."),
    range("speed", "Overall speed", D::None, 0.0, 10.0).help("Multiplies every motion, 0 to 10. Default 1."),
    range("dead_zone", "Dead zone", D::None, 0.0, 0.5)
        .help("How far the cap moves before the view does, as a fraction of a firm push, 0 to 0.5. Default 0.05."),
    range("curve", "Response curve", D::None, 0.0, 1.0)
        .help("0 is linear; towards 1 small movements are gentler while a firm push still reaches full speed. Default 0.4."),
    group("gain", "Sensitivity", SPACEMOUSE_GAIN).help("Sensitivity per motion, multiplying the overall speed."),
    group("invert", "Invert", SPACEMOUSE_INVERT).help("Motions that move the other way."),
    group("muted", "Off", SPACEMOUSE_MUTED).help("Motions turned off."),
    choice("lock", "Lock", &[("none", "None"), ("rotation_only", "Rotate only"), ("pan_only", "Pan and zoom only")])
        .help("Rotate only ignores pan and zoom; pan and zoom only ignores rotation."),
    choice("dominant", "Dominant axis", &[("off", "Off"), ("soft", "Soft"), ("strongest", "Strongest only")])
        .help("Off uses every axis; soft damps the weaker ones; strongest only moves on the strongest axis alone."),
    range("dominance_threshold", "Dominance threshold", D::None, 0.05, 0.9)
        .help("For soft dominance: how weak, against the strongest, an axis may be before it is damped, 0.05 to 0.9. Default 0.5."),
    choice("mapping", "Mapping", &[("physical", "Twist turns the model"), ("tilt_turns", "Tilt turns the model")]).help(
        "How the cap's axes turn the model: twisting the cap turns it the way the cap turns (physical), or tilting the cap left or right turns it.",
    ),
    group("smoothing", "Smoothing", SPACEMOUSE_SMOOTHING).help("The noise filter."),
    flag("reset", "Reset to defaults").help("Put every 3D mouse setting back to its default first, then apply the others given."),
];
/// The actions a 3D mouse button can do (`fieldcraft_spacemouse::ButtonAction`, by id), and `default`.
pub const SPACEMOUSE_BUTTON_ACTIONS: &[(&str, &str)] = &[
    ("default", "Its default"),
    ("none", "Nothing"),
    ("menu", "Open the 3D mouse menu"),
    ("fit", "Fit to view"),
    ("view_front", "Front"),
    ("view_back", "Back"),
    ("view_top", "Top"),
    ("view_bottom", "Bottom"),
    ("view_left", "Left"),
    ("view_right", "Right"),
    ("view_iso", "Isometric"),
    ("rotation_lock", "Rotate only on or off"),
    ("pan_lock", "Pan and zoom only on or off"),
];
pub const SPACEMOUSE_BUTTON_SET: &[Field] = &[
    int("button", "Button", 1, 32)
        .help("The button by the number the device reports, 1 to 32 (the 3D Mouse settings page names each one; on a SpaceMouse Wireless 1 is the left button)."),
    choice("action", "Action", SPACEMOUSE_BUTTON_ACTIONS)
        .help("What pressing it does: fit, a standard view, the 3D mouse menu, a lock switched on or off, nothing, or `default` for what the device does by default."),
    flag("reset", "Restore button defaults").help("Put every button back to its device's default first, then apply `button` and `action` if given."),
];
const RENDER_ALL_FRAMES: Field = choice("", "All frames", &[("all", "All frames")]);
const RENDER_FRAME_RANGE: Field = tuple_from("", "Range", &["From", "To"], 2, true, 0.0);

pub const RENDER_SAVE: &[Field] = &[
    text("name", "Name").help("The render's name; a render of that name is replaced.").req(),
    reference("view", "View", C::SavedView).help("The saved view the clip shows (view.save keeps one).").req(),
    reference("step", "Step", C::Step).help("The step whose frames it plays.").hint("the view's step"),
    name_or_value("frames", "Frames", &RENDER_ALL_FRAMES, &RENDER_FRAME_RANGE)
        .help("Every frame, or a range from one frame to another (from 0, inclusive).")
        .hint("all"),
    int("fps", "Frames per second", 1, 120).help("The clip's frame rate.").def("12"),
    group(
        "hold",
        "Hold",
        &[
            int("each", "Each picture", 1, 10_000).help("Clip frames each picture shows.").def("1"),
            int("last", "Last picture", 1, 10_000).help("Clip frames the last picture shows: the settled state held.").def("1"),
        ],
    )
    .help("How long each picture shows, in frames of the clip."),
    tuple("size", "Size", &["Width", "Height"], 2, true)
        .help("The picture's width and height in pixels, 16 to 4096; the caption bar adds its height under it.")
        .hint("[1280, 720]"),
    text("caption", "Caption").help("A line of text under the picture."),
    flag("legend", "Legend").help("The contour legend under the picture.").def("true"),
    flag("time_label", "Time").help("The frame's time under the picture.").def("true"),
    choice("format", "Format", &[("png-sequence", "PNG sequence (encode with ffmpeg)")])
        .help("Numbered PNG pictures and the ffmpeg command line that makes a video of them; FieldCraft bundles no video encoder.")
        .def("\"png-sequence\""),
];
pub const RENDER_NAME: &[Field] = &[reference("name", "Render", C::Render).help("The saved render.").req()];
pub const EXPORT_ANIMATION: &[Field] = &[
    reference("render", "Render", C::Render).help("The saved render to draw (results.render.save keeps one).").req(),
    path("path", "File", true)
        .help("The clip to make: the pictures go beside it (clip_00000.png, …), with the ffmpeg command line that encodes them as it.")
        .req(),
];
pub const VIEW_WIREFRAME: &[Field] = &[
    references("bodies", "Bodies", C::Body).help("The bodies whose mesh is drawn as its element edges only.").req(),
    flag("on", "Wireframe").help("Draw them as wireframe; off draws them shaded again.").def("true"),
];
pub const VIEW_ITEMS: &[Field] = &[rows(
    "items",
    "Items",
    &[
        choice(
            "kind",
            "Kind",
            &[
                ("body", "Body"),
                ("surface", "Surface"),
                ("datum", "Datum"),
                ("boundary_condition", "Boundary condition"),
                ("load", "Load"),
                ("reference_point", "Reference point"),
                ("coupling", "Coupling"),
            ],
        )
        .help("What kind of item it is.")
        .req(),
        text("name", "Name").help("The item's name.").req(),
    ],
)
.help("The viewport items.")
.req()];
pub const DATUM_DELETE: &[Field] = &[
    reference("name", "Datum", C::Datum).req().help("The Datum to act on, by name."),
    flag("cascade", "Delete its partitions").help("Also delete the partitions that cut by it; without it, a datum in use is refused."),
];
pub const PARTITION: &[Field] = &[
    NAME,
    reference("datum", "Datum plane", C::DatumPlane).help("The plane that divides the bodies.").req(),
    references("bodies", "Bodies", C::Body).help("The bodies to divide; every body the plane cuts when empty.").hint("every body the plane divides"),
];
pub const PARTITION_DELETE: &[Field] = existing!("Partition", C::Partition);
pub const FACES_MERGE: &[Field] = &[
    NAME,
    face_rows("faces", "Faces")
        .help("Two or more adjacent faces of one body, meshed as one face. Shift-click faces in the view, then Use selection.")
        .req()
        .hint("Shift-click faces"),
];
pub const FACE_ABSORB: &[Field] = &[
    text("name", "Name").help("The absorption's name (with From check: the prefix of each one's, Name-1, Name-2, …).").hint("Absorb"),
    group("face", "Face", FACE_ROW).help("The tiny or sliver face to absorb; leave empty with From check."),
    topology("into", "Into", Side3::Face, "")
        .help("The neighbour face that absorbs it, by persistent name.")
        .hint("the neighbour sharing the longest edges"),
    flag("from_check", "From check").help("Absorb every small and sliver face the last Check Geometry found, each into its best neighbour."),
];
pub const STITCH: &[Field] = &[
    NAME,
    text("surface", "Surface").help("The imported surface to stitch, by name.").req(),
    positive("tolerance", "Tolerance", D::Length)
        .help("Gaps narrower than this close: open points this close become one, and a point this close to another open edge splits it.")
        .req(),
];
pub const STITCH_DELETE: &[Field] = existing!("Stitch", C::Stitch);
pub const FACE_SPLIT: &[Field] = &[
    NAME,
    group("face", "Face", FACE_ROW).help("The face to split.").req(),
    reference("datum", "Datum plane", C::DatumPlane).help("The plane the face is split along.").req(),
];
pub const FACE_SPLIT_DELETE: &[Field] = existing!("Face split", C::FaceSplit);
pub const FACES_MERGE_DELETE: &[Field] = existing!("Face merge", C::FaceMerge);
pub const DEFEATURE: &[Field] = &[
    NAME,
    text("features", "Features")
        .help("The feature ids to take out for meshing (3 or F3), as Propose Defeaturing and the feature graph list them; separate them with commas.")
        .req(),
];
pub const DEFEATURE_DELETE: &[Field] = existing!("Defeature", C::Defeature);
pub const MIDSURFACE: &[Field] = &[
    NAME,
    reference("body", "Body", C::Body).help("The thin-walled solid to turn into surfaces.").req(),
    above_zero("max_thickness", "Largest thickness", D::Length).help("The thickest wall looked for.").hint("what takes in every clear wall"),
    rows(
        "walls",
        "Walls",
        &[
            topology("a", "Face", Side3::Face, "body").help("One side of the wall, by persistent name.").req(),
            topology("b", "Opposite face", Side3::Face, "body").help("The other side of the wall, by persistent name.").req(),
        ],
    )
    .help("The walls to build, each by its two faces, as Propose Midsurface lists them.")
    .hint("every clear wall"),
    flag("review", "Walls to decide too").help("Without a list of walls: also build the ones Propose Midsurface says need a decision."),
];
pub const MIDSURFACE_DELETE: &[Field] = existing!("Midsurface", C::Midsurface);
pub const MIDSURFACE_PROPOSE: &[Field] = &[
    reference("body", "Body", C::Body).help("The solid whose walls to list.").req(),
    above_zero("max_thickness", "Largest thickness", D::Length).help("The thickest wall looked for.").hint("what takes in every clear wall"),
];
pub const DEFEATURE_PROPOSE: &[Field] = &[
    reference("body", "Body", C::Body).help("The body whose holes, fillets, chamfers and bosses to list.").req(),
    group(
        "below",
        "Propose below",
        &[
            positive("hole_diameter", "Hole diameter", D::Length).help("Propose holes narrower than this."),
            positive("fillet_radius", "Fillet radius", D::Length).help("Propose fillets with a smaller radius."),
            positive("chamfer", "Chamfer", D::Length).help("Propose chamfers smaller than this."),
            positive("boss_height", "Boss height", D::Length).help("Propose bosses lower than this."),
        ],
    )
    .help("Size thresholds: a feature below its threshold is proposed."),
    flag("from_check", "From check").help("Also propose the features with a face the last Check Geometry found."),
    text("name", "Defeature").help("The defeature the list's on/off switches edit.").hint("Defeature"),
];
pub const MESH_PLAN: &[Field] = &[
    reference("body", "Body", C::Body).help("The body of the design to plan (as opened, not a partition cell).").req(),
    text("name", "Name").help("The name the plan is saved under.").hint("Plan-<body>"),
    positive("size", "Element size", D::Length).help("The largest element size; thin walls make it smaller.").hint("1/25 of the diagonal"),
    int("layers", "Layers through walls", 1, 10).help("Elements through the thinnest wall the features give (a shell, a plate).").hint("2"),
    int("max_elements", "Most elements", 1, 5_000_000).help("The size grows past the walls' when more elements would be needed.").hint("300000"),
];
pub const MESH_PLAN_APPLY: &[Field] = &[
    text("plan", "Plan").numbers(crate::units::MESH_PLAN).help("The name of a saved mesh plan (mesh.plan), or a plan object.").req(),
    flag("symmetry", "Use symmetry")
        .help("Mesh one cell of a body that is its own mirror image across planes through its middle, and mirror it.")
        .def("true"),
    flag("corners", "Copy corners")
        .help("With symmetry: when the body's two ends along another axis are alike (an enclosure's corners), mesh one end and mirror it onto the other, the middle meshed to fit both.")
        .def("true"),
    text("name", "Save as").help("The name a plan given as an object is saved under.").hint("Plan-<body>"),
];
pub const MESH_PLAN_DELETE: &[Field] = existing!("Mesh plan", C::MeshPlan);
pub const ASSEMBLY_INSTANCE: &[Field] = &[
    text("component", "Component").help("Only instances of this component or source part.").hint("every component"),
    flag("visible_only", "Visible only").help("Leave out instances marked hidden in the design.").def("false"),
    flag("include_suppressed", "Include suppressed").help("Include suppressed pattern copies and suppressed parts.").def("true"),
];
pub const ASSEMBLY_INSTANCE_RENAME: &[Field] = &[
    reference("instance", "Instance", C::Instance).help("The instance to rename, by id, hierarchical path or unique display name.").one_of("Rename"),
    text("component", "Component").help("Rename this component on every instance placed from it instead of one instance.").one_of("Rename"),
    text("to", "New name").help("The new name; another instance (or component) must not already have it.").req(),
];
pub const ASSEMBLY_INSTANCE_SET: &[Field] = &[
    NAME,
    reference("instance", "Instance", C::Instance).help("An instance by id, hierarchical path or unique display name.").one_of("Set of"),
    text("component", "Component").help("Create the set from every active instance of this component instead of one instance.").one_of("Set of"),
    flag("include_children", "Include sub-assembly parts").help("Include bodies of child instances when Instance names a sub-assembly.").def("true"),
    flag("include_hidden", "Include hidden instances").help("Include instances marked hidden in the design.").def("false"),
];
pub const FEATURES: &[Field] = &[reference("body", "Body", C::Body).help("Only this body's features.").hint("every body")];
pub const GEOMETRY_CHECK: &[Field] = &[
    reference("body", "Body", C::Body).help("The body to check; every body when empty.").hint("every body"),
    positive("size", "Element size", D::Length)
        .help("The element size you intend to mesh with; features are small against it.")
        .hint("1/20 of the diagonal"),
    range("short_edge", "Short edge", D::None, 0.0, 10.0).help("Edges shorter than this fraction of the size are reported.").def("0.3"),
    range("small_face", "Small face", D::None, 0.0, 10.0).help("Faces with area below this fraction of size² are reported.").def("0.1"),
    range("sliver", "Sliver width", D::None, 0.0, 10.0).help("Faces narrower than this fraction of the size are reported.").def("0.3"),
    range("gap", "Gap", D::None, 0.0, 10.0).help("Parallel faces closer than this fraction of the size, but not touching, are reported.").def("0.3"),
    range("parallel_angle", "Parallel within", D::Degree, 0.0, 60.0).help("Faces this close to parallel count for the gap.").def("10"),
    flag("mark", "Mark findings").help("Mark what is found in the viewport until the design changes.").def("true"),
];
pub const TESSELLATE: &[Field] = &[reference("body", "Body", C::Body).help("The body to tessellate.").req(), TOLERANCE];
pub const IMPORT_MESH: &[Field] = &[
    path("path", "Triangle file", false).help("A 3MF, STL, OBJ, PLY or glTF surface mesh: shown, and usable as a fluid obstacle.").req(),
    choice("unit", "Unit", &[("µm", "Micrometres"), ("mm", "Millimetres"), ("cm", "Centimetres"), ("m", "Metres"), ("in", "Inches"), ("ft", "Feet")])
        .help("The length unit of a file that states none (STL, OBJ, PLY, a 3MF without one). A 3MF that states its unit, and glTF (metres), are read in their own.")
        .hint("millimetres"),
];
pub const IMPORT_ORPHAN: &[Field] = &[
    path("path", "MSH file", false)
        .help("ASCII Gmsh MSH 4.1. Unitless coordinates use the current length unit. Replaces the mesh; remove existing mesh selections first, or import into a new model.")
        .req(),
    choice("unmatched", "Unmatched surfaces", &[("refuse", "Refuse"), ("shell", "Keep intentional shells")])
        .help("Boundary surfaces select existing volume faces. Keep shells only for intentional surface elements that match no volume face.")
        .def("\"refuse\""),
];
pub const FILE_OPEN: &[Field] = &[path("path", "Model", false).help("The FieldCraft model file to open.").req()];
const SAVE_RESULTS: Field = flag("results", "Keep results")
    .help("Keep every solved step's results in the file, so it opens showing them without solving again; off for a smaller file.")
    .def("true");
const SAVE_GEOMETRY: Field = choice("geometry", "Geometry", &[("refer", "Refer to the files"), ("embed", "Embed a copy")])
    .help("Refer to the design and meshes by path, or embed a copy of them in the file so it opens anywhere: whoever gets the file then gets your geometry too.")
    .hint("as the model's file");
pub const FILE_SAVE: &[Field] =
    &[path("path", "File", true).help("Where to save; the model's own file when empty.").hint("the model's file"), SAVE_RESULTS, SAVE_GEOMETRY];
pub const FILE_SAVE_AS: &[Field] = &[path("path", "File", true).help("The file to save to.").req(), SAVE_RESULTS, SAVE_GEOMETRY];
pub const RECOVERY_LIST: &[Field] =
    &[path("dir", "Folder", false).help("The recovery folder; the default one when empty.").hint("the recovery folder")];
pub const CRASH_REPORTS: &[Field] = &[
    int("limit", "Limit", 1, 1000).help("At most this many reports, newest first.").hint("20"),
    path("dir", "Folder", false).help("The crash folder; the default one when empty.").hint("the crash folder"),
];
pub const CRASH_REPORT: &[Field] = &[
    text("id", "Report").help("The crash report to show.").req(),
    path("dir", "Folder", false).help("The crash folder; the default one when empty.").hint("the crash folder"),
];
pub const CRASH_REPORTS_DELETE: &[Field] = &[
    text("id", "Report").help("The crash report to delete.").hint("or All"),
    flag("all", "All").help("Delete every crash report instead of one."),
    path("dir", "Folder", false).help("The crash folder; the default one when empty.").hint("the crash folder"),
];
pub const BUG_REPORT: &[Field] = &[
    text("title", "Title").help("The issue's title; one is made up when empty."),
    text("observed", "What happened").help("What went wrong; the last error when empty."),
    text("crash", "Crash report").help("A crash report to report (its id)."),
    flag("share_session", "Share my session").help("Attach the commands that built the model (they can name your files).").def("false"),
    flag("include_model", "Include the model").help("Attach the model file too (with Share my session).").def("false"),
];
pub const CRASH_TEST: &[Field] =
    &[choice("mode", "Mode", &[("panic", "Panic"), ("recovered", "Recovered panic"), ("abort", "Abort")]).help("How to crash.").req()];
pub const RECOVER: &[Field] = &[
    text("id", "Autosave").help("The autosave to recover.").req(),
    path("dir", "Folder", false).help("The recovery folder; the default one when empty.").hint("the recovery folder"),
];
pub const RECOVERY_DISCARD: &[Field] = &[
    text("id", "Autosave").help("The autosave to discard."),
    flag("all", "All").help("Discard every autosave."),
    path("dir", "Folder", false).help("The recovery folder; the default one when empty.").hint("the recovery folder"),
];
pub const SAMPLE: &[Field] = &[choice(
    "name",
    "Sample",
    &[
        ("cantilever", "Cantilever"),
        ("impact", "Impact"),
        ("parts", "Parts"),
        ("ibeam", "I-beam cantilever"),
        ("drop-test", "Drop test"),
        ("rubber-seal", "Rubber seal"),
        ("flow-past", "Flow past a bracket"),
        ("heated-flow", "Heated flow past a bracket"),
        ("cooling-heat-sink", "Heat sink in forced air"),
        ("cooling-enclosure", "Sealed enclosure cooling"),
        ("cooling-aio", "AIO cooler radiator"),
        ("cylinder-wake", "Cylinder wake (Re 100)"),
        ("heated-bracket", "Heated bracket"),
        ("bracket-hex", "Hex-meshed bracket"),
        ("crank-arm", "Bicycle crank arm"),
        ("crank-mirror", "Mirrored crank arm"),
    ],
)
.help("The sample model to open.")
.req()
.def("\"cantilever\"")];
pub const COUNT: &[Field] = &[int("count", "Count", 1, 1_000_000).help("How many steps.").def("1")];
pub const ROLL: &[Field] =
    &[int("to", "Step", 0, super::edit::MAX_JOURNAL_STEP).req().help("Journal step count to roll the model to (0..=journal + redo).")];
pub const EDIT_JOURNAL_STEP: &[Field] = &[
    int("index", "Step", 0, super::edit::MAX_JOURNAL_STEP).req().help("0-based journal index of the step to edit."),
    group("params", "Parameters", &[]).req().help("Replacement parameters for that step, in the session's input units (display units interactively, or the script header's units inside a script)."),
];

pub const DECK: &[Field] = &[
    choice("format", "Format", &[("abaqus", "Abaqus input (.inp)"), ("nastran", "Nastran bulk data (.bdf)"), ("lsdyna", "LS-DYNA keyword (.k)")])
        .help("The solver deck format.")
        .req()
        .def("\"abaqus\""),
    path("path", "File", true).help("Where to write the deck.").req(),
    references("steps", "Steps", C::Step).help("The steps to write; all when empty.").hint("all"),
    choice(
        "units",
        "Units",
        &[
            ("mm-t-s-N-MPa", "mm, t, s, N, MPa"),
            ("m-kg-s-N-Pa", "m, kg, s, N, Pa"),
            ("mm-kg-ms-kN-GPa", "mm, kg, ms, kN, GPa"),
            ("mm-g-ms-N-MPa", "mm, g, ms, N, MPa"),
            ("in-lbf-s-psi", "in, lbf·s²/in, s, lbf, psi"),
        ],
    )
    .help("The consistent unit system the deck is written in, stated in its header.")
    .hint("the display system's"),
];

pub const DECK_READ: &[Field] = &[
    choice("format", "Format", &[("abaqus", "Abaqus input (.inp)")])
        .help("The Abaqus model-data and writer-linear-history input format to read.")
        .req()
        .def("\"abaqus\""),
    path("path", "Input deck", false)
        .help("Abaqus model data plus writer linear history; replaces the current model only after a successful read.")
        .req(),
    choice(
        "units",
        "Input units",
        &[
            ("mm-t-s-N-MPa", "mm, t, s, N, MPa"),
            ("m-kg-s-N-Pa", "m, kg, s, N, Pa"),
            ("mm-kg-ms-kN-GPa", "mm, kg, ms, kN, GPa"),
            ("mm-g-ms-N-MPa", "mm, g, ms, N, MPa"),
            ("in-lbf-s-psi", "in, lbf·s²/in, s, lbf, psi"),
        ],
    )
    .help("A deck has no intrinsic units. Choose its consistent preset; default is the current display preset, ignoring overrides.")
    .hint("current display preset"),
];

pub const DECK_OPENFOAM: &[Field] = &[
    path("path", "Case directory", true).help("Where to write the OpenFOAM case, for running it in OpenFOAM (sh Allrun).").req(),
    STEP,
    int("cell_factor", "Cell factor", 1, 8)
        .help("Background cells of the spacing times this (1, 2, 4, 8); snappyHexMesh refines the obstacles back to the spacing.")
        .hint("1"),
    int("processes", "Processes", 1, fieldcraft_decks::openfoam::MAX_PROCESSES as i64).help("The ranks decomposeParDict and Allrun use.").hint("1"),
    positive("max_courant", "Max Courant", D::None).help("The Courant number the time step adapts to (at most 1; compressible: 0.2 by default, at most 0.5).").hint("1"),
    group(
        "compressible",
        "Compressible",
        &[
            positive("ambient", "Ambient pressure", D::Stress).help("The absolute pressure the model's gauge pressures count from.").req(),
            num("temperature", "Temperature", D::Temperature).help("The initial, inflow and reservoir temperature.").req(),
            positive("gas_constant", "Gas constant", D::SpecificHeat).help("The specific gas constant R/M of the gas.").req(),
            positive("far_field", "Far-field length", D::Length)
                .help("The far-field relaxation length of the non-reflecting outlets (OpenFOAM's waveTransmissive lInf): the distance over which an outlet's pressure relaxes towards the ambient.")
                .req(),
            rows_up_to(
                "initial_pressure",
                "Initial pressure",
                &[
                    xyz("min", "Min", D::Length).help("A corner of the box.").req(),
                    xyz("max", "Max", D::Length).help("The opposite corner.").req(),
                    num("pressure", "Pressure", D::Stress).help("The gauge pressure the box starts at.").req(),
                ],
                fieldcraft_decks::openfoam::gas::MAX_PRESSURE_BOXES,
            )
            .help("Boxes of the fluid that start at their own pressure (setFields)."),
        ],
    )
    .help("Write a compressible case (rhoCentralFoam, a laminar ideal gas) instead of an incompressible one."),
    rows_up_to(
        "refine_boxes",
        "Refine boxes",
        &[
            xyz("min", "Min", D::Length).help("A corner of the box.").req(),
            xyz("max", "Max", D::Length).help("The opposite corner.").req(),
            positive("spacing", "Spacing", D::Length).help("The cell size in the box.").hint("the domain's"),
        ],
        fieldcraft_decks::openfoam::MAX_REFINE_BOXES,
    )
    .help("Boxes refined to their own spacing (rounded to the background cell over a power of two)."),
    xyz("location", "Location", D::Length).help("A point in the fluid, the side snappyHexMesh keeps.").hint("found"),
];

pub const RESULTS_OPENFOAM: &[Field] = &[
    path("path", "Case directory", false)
        .help("An OpenFOAM case written from a fluid step and run in OpenFOAM: reconstructed, or its processor directories.")
        .req(),
    positive("spacing", "Spacing", D::Length).help("The lattice the results are sampled on.").hint("the domain's"),
    int("max_cells", "Max cells", 1, fieldcraft_lbm::Limits::MAX_ADDRESSABLE_CELLS as i64).help("Cap on the lattice cells.").hint("16000000"),
    int("every", "Every", 1, i64::MAX).help("Every n-th written time, always with the last.").hint("1"),
    num("from", "From", D::Time).help("The first written time read (inclusive).").hint("the first"),
    num("to", "To", D::Time).help("The last written time read (inclusive).").hint("the last"),
];

pub const EXPORT_STL: &[Field] = &[
    path("path", "File", true).help("Where to write the STL file.").req(),
    reference("set", "Set", C::Set).help("Write only this set's element faces; the whole outer surface when empty.").hint("the outer surface"),
    choice("format", "Format", &[("binary", "Binary"), ("ascii", "ASCII")]).help("Binary is compact; ASCII is readable text.").def("\"binary\""),
];

pub const EXPORT_VOL: &[Field] = &[
    path("path", "File", true).help("Where to write the mesh. A missing .vol extension is added. Coordinates are in meters.").req(),
    references("materials", "Region sets", C::Set)
        .help("Name mesh regions after these element sets. If supplied, they must cover every element. Sets do not assign material properties.")
        .hint("assigned material or CAD body name"),
    references("boundaries", "Boundary sets", C::Set)
        .help("Edge sets for 2D meshes or face sets for 3D meshes, including interior interfaces.")
        .hint("CAD boundary names"),
];

// ---- Solving ----

const STEP: Field = reference("step", "Step", C::Step).help("The step to solve; the only one when empty.").hint("the only one");
const SOLVED: Field = reference("step", "Step", C::SolvedStep).help("The solved step; the step shown when empty.").hint("the step shown");
const MAX_DOFS: Field = int("max_dofs", "Max DOFs", 1, 6_000_000).help("Cap on the degrees of freedom solved.").hint("6000000");
const MAX_FACTOR: Field = int("max_factor_entries", "Max factor entries", 1, i64::MAX)
    .help("Cap on factor entries (8 bytes each): 400M by default; raise deliberately up to 2B (16 GB of values alone), or more where half this machine's memory holds more. Indices, workspace and other solver storage need additional memory.")
    .hint("400000000");
const MAX_FACTOR_DRIVEN: Field = int("max_factor_entries", "Max factor entries", 1, super::solve::FACTOR_ENTRY_CEILING as i64)
    .help("Cap on factor entries (8 bytes each): 400M by default; raise deliberately up to 2B (16 GB of values alone), shared with the port matrices and right-hand sides. Indices, workspace and other solver storage need additional memory.")
    .hint("400000000");
const THREADS: Field = int("threads", "Threads", 1, 256).help("Threads to use; the session's setting when empty.").hint("the session's");

pub const SOLVE_STATIC: &[Field] = &[STEP, MAX_DOFS, MAX_FACTOR, THREADS];
/// The degrees and the levels of refinement the finite cell solver takes.
const GRID_DEGREES: i64 = fieldcraft_fcm::MAX_DEGREE as i64;
const GRID_LEVELS: i64 = fieldcraft_fcm::MAX_REFINE as i64;
pub const SOLVE_STATIC_GRID: &[Field] = &[
    STEP,
    reference("body", "Body", C::Body).help("One body to solve; leave it empty to solve the bodies below.").hint("the bodies below"),
    references("bodies", "Bodies", C::Body)
        .help("The bodies to solve, held to each other by their bonds; the only body, or every body with a section, when both are empty.")
        .hint("every body with a section"),
    flag("find_bonds", "Find bonds")
        .help("Where the model has no bond between any of the bodies solved, they are bonded where their faces touch, and the summary lists the bonds found. Off: the bodies are solved as the model has them.")
        .def("true"),
    above_zero("cell_size", "Cell size", D::Length)
        .help("The size of the grid's cubic cells; a twentieth of the body's bounding-box diagonal when empty. Smaller cells resolve more and cost more.")
        .hint("automatic")
        .picture("grid.cell_size"),
    int("degree", "Degree", 1, GRID_DEGREES).help("The polynomial degree of the shape functions of every cell. A higher degree resolves more on the same cells.").def("3"),
    choice("basis", "Shape functions", &[("tensor", "Full"), ("trunk", "Reduced")])
        .help("Full: every product of the polynomials along the three axes. Reduced: those of total degree up to the degree only, with fewer unknowns a cell and less accuracy degree for degree.")
        .def("\"tensor\""),
    int("refine", "Refinement levels", 0, GRID_LEVELS)
        .help("How often a cell is halved where the surface in it is curved more tightly than its degree resolves: at fillets and holes.")
        .def("1")
        .picture("grid.refine"),
    int("adapt", "Adaptive rounds", 0, GRID_LEVELS)
        .help("Rounds of solving, dividing the cells the solution is least resolved in, and solving again. Each round is a whole solve.")
        .def("0")
        .picture("grid.adapt"),
    range("settle", "Settled within", D::None, 0.0, 1.0)
        .help("The adaptive rounds end once one changes the strain energy U by no more than this: √|ΔU/U|. At 0 every round runs but one that changes nothing.")
        .def("0"),
    choice("gaps", "Narrow gaps", &[("open", "Open"), ("joined", "Joined")])
        .help("Open: material on the two sides of a gap narrower than a cell stays apart, as in the part. Joined: such a gap is closed wherever a cell reaches across it.")
        .def("\"open\""),
    int("gap_levels", "Levels where gaps end", 0, GRID_LEVELS)
        .help("How often the cells at the end of a narrow gap are halved, so that the cell there holds the two sides together over a shorter length.")
        .def("0"),
    choice("solver", "Solver", &[("auto", "Automatic"), ("factor", "Factorization"), ("iterate", "Iteration")])
        .help("Automatic: factored where the factor fits its cap, iterated on where it does not. A factorization is exact to rounding; the iteration takes less memory.")
        .def("\"auto\""),
    above_zero("tolerance", "Chordal tolerance", D::Length)
        .help("How far the triangles of the body's surface may lie from its curved faces. When empty, fine enough for the smallest cells: facets a fifth of them where the surface is curved as tightly as those cells resolve.")
        .hint("automatic")
        .picture("grid.tolerance"),
    points("at", "Points", D::Length, fieldcraft_fcm_step::MAX_AT).help("Points of the body at which the reply gives the displacement and the stress."),
    MAX_DOFS,
    MAX_FACTOR,
    THREADS,
];
pub const SOLVE_NONLINEAR: &[Field] = &[
    STEP,
    MAX_DOFS,
    MAX_FACTOR,
    int("max_newton_iterations", "Max Newton iterations", 1, 100_000).help("Cap on the Newton iterations over the whole step.").hint("100000"),
    THREADS,
];
pub const SOLVE_FREQUENCY: &[Field] = &[
    STEP,
    choice("mass", "Mass matrix", &[("consistent", "Consistent"), ("lumped", "Lumped")])
        .help("Consistent is more accurate; lumped is cheaper.")
        .def("\"consistent\""),
    num("shift", "Shift", D::Eigenvalue).help("Look for frequencies near this eigenvalue (ω²); 0 finds the lowest.").hint("0"),
    MAX_DOFS,
    MAX_FACTOR,
    int("max_iterations", "Max Lanczos vectors", 1, 3000).help("Cap on the Lanczos vectors.").hint("3000"),
    THREADS,
];
pub const SOLVE_HARMONIC: &[Field] = &[
    STEP,
    choice("mass", "Mass matrix", &[("consistent", "Consistent"), ("lumped", "Lumped")])
        .help("Consistent is more accurate; lumped is cheaper.")
        .def("\"consistent\""),
    MAX_DOFS,
    MAX_FACTOR,
    int("max_result_values", "Max result values", 1, 50_000_000)
        .help("Cap on the result values kept: real and imaginary parts per node and frequency.")
        .hint("50000000"),
    THREADS,
];
const DAMPING_ITEM: Field = range("", "ζ", D::None, MIN_MODAL_DAMPING, 0.999_999);
pub const SOLVE_PSD: &[Field] = &[
    SOLVED,
    xyz("direction", "Base direction", D::None).req().help("Base-excitation direction vector (normalized internally)."),
    range("damping", "Modal damping ζ", D::None, MIN_MODAL_DAMPING, 0.999_999)
        .help("Uniform critical modal damping ratio ζ ∈ (0, 1); omit when passing `modal_damping`.")
        .hint("0.02"),
    list("modal_damping", "Per-mode damping", &DAMPING_ITEM, 10_000).help("Optional array of critical damping ratios ζ_i, one per mode."),
    table("psd", "Base PSD", D::PsdCurve, &["frequency", "spectral density"], fieldcraft_solver::psd::MAX_PSD_POINTS)
        .req()
        .help("One-sided base-acceleration PSD table: ascending [frequency, spectral density] pairs in display units or with explicit units such as `G²/Hz`."),
    choice("interpolation", "Interpolation", &[("log_log", "Log–log"), ("linear", "Linear")])
        .help("Interpolation law between PSD breakpoints.")
        .def("\"log_log\""),
    int("max_modes", "Max modes", 1, 10_000).help("Optional cap on the number of modes from the frequency step to superpose."),
    labels("nodes", "Nodes", LabelOf::Node).help("Optional node labels for detailed 1σ/3σ displacement and stress output."),
    MAX_DOFS,
    MAX_FACTOR,
    int("max_iterations", "Max Lanczos vectors", 1, 3000).help("Cap on the Lanczos vectors.").hint("3000"),
    int("max_newton_iterations", "Max Newton iterations", 1, 500).help("Cap on Newton iterations.").hint("50"),
    int("max_result_values", "Max result values", 1, 50_000_000).help("Cap on the modal stress values held: modes × surfaces × nodes × 6.").hint("50000000"),
];
pub const SOLVE_CAVITY: &[Field] =
    &[STEP, MAX_DOFS, MAX_FACTOR, int("max_iterations", "Max Lanczos vectors", 1, 3000).help("Cap on the Lanczos vectors.").hint("3000"), THREADS];
const FAR_FIELD: &[Field] = &[
    xyz("min", "Box from", D::Length)
        .help("A corner of the Huygens box: round the sources and scatterers, inside the model and clear of its matched layer.")
        .req(),
    xyz("max", "Box to", D::Length).help("The opposite corner of the box.").req(),
    // Whole numbers, so that a count edited in the form reaches the solver as one.
    tuple("panels", "Panels", &["x", "y", "z"], 3, true)
        .help("Panels along x, y and z on each face of the box, each integrated by Gauss points: about one panel per element.")
        .def("[4, 4, 4]"),
    int("points", "Points", 1, fieldcraft_fem::quadrature::MAX_LEGENDRE as i64).help("Gauss points along each side of a panel.").def("4"),
    table("angles", "Directions", D::Degree, &["theta", "phi"], fieldcraft_solver::driven::MAX_ANGLES)
        .help("The directions of the far field: θ from +Z, φ from +X towards +Y, in degrees.")
        .req(),
];
pub const SOLVE_DRIVEN: &[Field] = &[
    STEP,
    group("far_field", "Far field", FAR_FIELD).help("For a step driven by sources: the far field from a box round them, in the given directions."),
    MAX_DOFS,
    MAX_FACTOR_DRIVEN,
    THREADS,
];
pub const SOLVE_BUCKLE: &[Field] =
    &[STEP, MAX_DOFS, MAX_FACTOR, int("max_iterations", "Max Lanczos vectors", 1, 3000).help("Cap on the Lanczos vectors.").hint("3000"), THREADS];
pub const SOLVE_EXPLICIT: &[Field] = &[
    STEP,
    MAX_DOFS,
    int("max_increments", "Max increments", 1, 1_000_000_000).help("Cap on the time increments.").hint("1000000000"),
    int("max_output_values", "Max output values", 1, 50_000_000).help("Cap on the result values kept.").hint("50000000"),
    int("max_contact_faces", "Max contact faces", 1, 10_000_000).help("Cap on the faces in contact search.").hint("10000000"),
    THREADS,
];
pub const SOLVE_IMPLICIT_DYNAMIC: &[Field] = &[
    STEP,
    choice("mass", "Mass matrix", &[("consistent", "Consistent"), ("lumped", "Lumped")])
        .help("Consistent is more accurate; lumped is cheaper.")
        .def("\"consistent\""),
    MAX_DOFS,
    MAX_FACTOR,
    int("max_output_values", "Max output values", 1, 50_000_000)
        .help("Cap on the result values kept: the frames' and the histories'.")
        .hint("50000000"),
    THREADS,
];
pub const SOLVE_HISTORY: &[Field] = &[
    SOLVED.req(),
    int("every", "Keep one in", 1, 1_000_000_000).help("Keep one history sample in this many."),
    references("sets", "Sets", C::Set)
        .help("Nonlinear static steps: the sets whose mean displacement and reaction sum to give per frame; the boundary-condition sets when none."),
    int("node", "Node", 1, 4_294_967_295).help("Nonlinear static steps: a node whose displacement to give per frame."),
];
const OMEGA: Field = above("", "Angular frequency", D::None, 0.0, std::f64::consts::PI).help("Radians per lattice step, above 0 and at most π.");
pub const OUTLET_REFLECTION: &[Field] = &[
    above("sigma", "Relaxation σ", D::None, 0.0, 1.0)
        .help("The characteristic outlet's relaxation, above 0 and at most 1 (0.25 is the outflow's default).")
        .req(),
    list("omegas", "Angular frequencies", &OMEGA, fieldcraft_lbm::reflection::MAX_FREQUENCIES)
        .help("At most 16 angular frequencies, above 0 and at most π radians per lattice step; defaults to [0.01, 0.02, 0.04].")
        .hint("[0.01, 0.02, 0.04]"),
];
/// A health limit's two values, both plain ratios.
const HEALTH_LIMIT: &[Field] = &[
    above_zero("warn", "Warn above", D::None).help("Adds one warning to the reply when a sample passes this value.").hint("no warning"),
    above_zero("stop", "Stop above", D::None).help("Stops the run at the first sample past this value.").hint("no limit"),
];

pub const SOLVE_FLUID: &[Field] = &[
    STEP,
    choice("backend", "Backend", &[("cpu", "CPU"), ("gpu", "GPU")])
        .help("The CPU (double precision, the same result on every machine) or the GPU the build and FIELDCRAFT_GPU pick (single precision).")
        .hint("the step's preference, else CPU"),
    int("max_cells", "Max cells", 1, fieldcraft_lbm::Limits::MAX_ADDRESSABLE_CELLS as i64)
        .help("Cap on the lattice cells: 16M by default; may be raised up to what this machine's memory holds (the estimate below).")
        .hint("16000000"),
    int("max_steps", "Max steps", 1, 10_000_000).help("Cap on the lattice time steps.").hint("10000000"),
    int("max_cell_updates", "Max cell updates", 1, i64::MAX)
        .help("Cap on cells × steps: 1e12 by default; may be raised up to what this machine's memory holds.")
        .hint("1000000000000"),
    int("max_frame_bytes", "Max frame bytes", 1, i64::MAX)
        .help("Cap on the memory for result frames (about 16 bytes per cell per frame, 20 with heat): 2 GB by default; may be raised up to this machine's bound (the estimate below).")
        .hint("2000000000"),
    THREADS,
    path("checkpoint", "CPU restart file", true)
        .help("Optional native CPU checkpoint destination. Saves complete restart state, distinct from the display results in a model file; kept after success or cancellation.")
        .hint("disabled unless a path is supplied"),
    int("checkpoint_every", "Save every steps", 1, 10_000_000)
        .help("Required with a CPU restart file, including on resume: save every N lattice steps and at a sound final stop. Choose for the run size and storage cost; cadence may change on resume.")
        .hint("required with a restart file"),
    flag("resume", "Resume CPU restart")
        .help("Restore the explicit restart file using the same model, geometry and CPU settings. Thread count and checkpoint cadence may change. GPU and browser restart are not supported yet."),
    above("max_seconds", "Stop after (seconds)", D::None, 0.0, f64::MAX)
        .help("Wall-clock seconds this run may take: it then stops with the result so far, saved in the restart file when there is one.")
        .hint("no limit"),
    text("stop_at", "Stop at").help("A time to stop at, with its zone: 2027-01-31T18:30:00Z, or +02:00 in place of Z.").hint("no limit"),
    path("stop_file", "Stop file", false).help("The run stops when a file is at this path (looked for once a second).").hint("none"),
    flag("estimate", "Estimate only").help("Return the run's memory estimate without solving."),
    group(
        "health",
        "Health",
        &[
            int("every", "Sample every steps", 1, 10_000_000).help("Steps between samples; at most 10000 samples in a run. Left out: 100 samples in the run.").hint("a hundredth of the run"),
            group("mach", "Mach number", HEALTH_LIMIT).help("The largest local Mach number over the fluid cells."),
            group("density", "Density departure", HEALTH_LIMIT).help("The largest |ρ/ρ₀ − 1| over the fluid cells."),
            group("mass", "Mass drift", HEALTH_LIMIT)
                .help("The relative change of the total mass, in a box without inlets, outlets or a free surface."),
            group(
                "growth",
                "Growth",
                &[
                    int("window", "Samples", fieldcraft_lbm::health::MIN_WINDOW as i64, fieldcraft_lbm::health::MAX_WINDOW as i64)
                        .help("The last samples the growth is measured over.")
                        .hint("8"),
                    int("horizon", "Steps ahead", 1, 10_000_000)
                        .help("Stop when the Mach number would reach its limit within this many steps.")
                        .hint("the span of the samples"),
                ],
            )
            .help("Stop when the largest Mach number grows exponentially towards its limit."),
        ],
    )
    .help("Sample the run on the CPU and warn or stop when it leaves the range the method holds in."),
];
/// A fluid wall a probe reads: a box face, an obstacle face's name, or body/face.
const PROBE_WALL: Field = text("", "Wall").help("A box face (x_min … z_max), an obstacle face by name (F2:top), or body/face.").req();
/// Most walls a probe reads (`solve.probe` refuses more).
const PROBE_WALLS: usize = 100;

pub const SOLVE_PROBE: &[Field] = &[
    SOLVED.req(),
    labels("nodes", "Nodes", LabelOf::Node).help("Node labels to read.").hint("none"),
    reference("set", "Set", C::Set).help("A set whose nodes to read."),
    points("at", "Points", D::Length, 10_000).help("Points to read at the nearest nodes."),
    int("mode", "Mode", 1, 1_000_000).help("The mode to read, for frequency and buckling steps."),
    int("frame", "Frame", 0, 1_000_000_000).help("The frame to read, for explicit and transient steps."),
    flag("elements", "Element results").help("Also read element results (stresses) around the nodes."),
    points("points", "Fluid points", D::Length, 10_000).help("Points in the fluid to read."),
    list("forces", "Fluid walls", &PROBE_WALL, PROBE_WALLS).help("Walls whose fluid force histories to read."),
    list("heat", "Fluid walls (heat)", &PROBE_WALL, PROBE_WALLS).help("Walls whose heat histories to read."),
    group(
        "line",
        "Fluid line",
        &[
            xyz("from", "From", D::Length).help("The line's first end."),
            xyz("to", "To", D::Length).help("The line's last end."),
            int("count", "Count", 1, crate::flow::line::MAX_POINTS as i64)
                .help("Points evenly along the line, both ends included.")
                .hint("one per cell spacing"),
            choice(
                "field",
                "Field",
                &[
                    ("velocity_x", "Velocity X"),
                    ("velocity_y", "Velocity Y"),
                    ("velocity_z", "Velocity Z"),
                    ("speed", "Speed"),
                    ("pressure", "Pressure"),
                    ("temperature", "Temperature"),
                    ("fill", "Fill level (free surface)"),
                    ("wall_heat_flux", "Wall heat flux (into a box wall)"),
                ],
            )
            .help("The field to read along the line."),
            choice("face", "Wall", BOX_FACES).help("The box wall a wall-heat-flux line lies on."),
        ],
    )
    .help("Read a fluid field along a line, with its largest and smallest value and where they are."),
    group(
        "front",
        "Liquid front",
        &[
            choice("axis", "Axis", AXIS).help("The axis the front moves along.").def("\"x\""),
            choice("end", "End", &[("max", "Upper (max)"), ("min", "Lower (min)")])
                .help("Which end of the liquid's extent: its highest or lowest cell face along the axis.")
                .def("\"max\""),
            points("at", "Arrival points", D::Length, 10_000).help("Points whose coordinate along the axis the front's arrival time is read at."),
        ],
    )
    .help("A free surface's liquid front over time: its extent along an axis and when it reached given positions."),
    group(
        "depth",
        "Liquid depth",
        &[
            choice("axis", "Axis", AXIS).help("The axis the depth is measured along.").def("\"z\""),
            points("at", "Gauges", D::Length, 10_000).help("Points whose columns of cells along the axis are summed."),
        ],
    )
    .help("A free surface's liquid depth in a frame: the fill levels summed along an axis through each point."),
];

// ---- Results ----

pub const DEFORMED: &[Field] = &[
    SOLVED,
    flag("show", "Show").help("Show the deformed shape.").def("true"),
    number_or_auto("scale", "Scale", D::None, Some(0.0)).help("Displacement magnification: auto, or a factor (1 is true scale).").def("\"auto\""),
];
/// The fields a contour shows (every one of results::Field::ALL, a test checks), then "none".
const CONTOUR_FIELDS: &[(&str, &str)] = &[
    ("von_mises", "Von Mises stress"),
    ("safety_factor", "Factor of safety (von Mises)"),
    ("displacement", "Displacement"),
    ("displacement_x", "Displacement X"),
    ("displacement_y", "Displacement Y"),
    ("displacement_z", "Displacement Z"),
    ("velocity", "Velocity magnitude"),
    ("velocity_x", "Velocity X"),
    ("velocity_y", "Velocity Y"),
    ("velocity_z", "Velocity Z"),
    ("vorticity", "Vorticity"),
    ("pressure", "Pressure (fluid)"),
    ("temperature", "Temperature"),
    ("heat_flux", "Heat flux"),
    ("wall_heat_flux", "Wall heat flux (into wall)"),
    ("max_principal", "Max principal"),
    ("mid_principal", "Mid principal"),
    ("min_principal", "Min principal"),
    ("stress_xx", "Stress XX"),
    ("stress_yy", "Stress YY"),
    ("stress_zz", "Stress ZZ"),
    ("stress_xy", "Stress XY"),
    ("stress_xz", "Stress XZ"),
    ("stress_yz", "Stress YZ"),
    ("equivalent_plastic_strain", "Equivalent plastic strain"),
    ("contact_pressure", "Contact pressure"),
    ("contact_gap", "Contact gap"),
    ("contact_status", "Contact status"),
    ("contact_shear", "Contact shear"),
    ("contact_slip", "Contact slip"),
    ("electric_field", "Electric field magnitude"),
    ("electric_field_x", "Electric field X"),
    ("electric_field_y", "Electric field Y"),
    ("electric_field_z", "Electric field Z"),
    ("amplitude", "Displacement amplitude (harmonic)"),
    ("amplitude_x", "Amplitude X"),
    ("amplitude_y", "Amplitude Y"),
    ("amplitude_z", "Amplitude Z"),
    ("phase_x", "Phase X"),
    ("phase_y", "Phase Y"),
    ("phase_z", "Phase Z"),
    ("displacement_imag_x", "Imaginary displacement X"),
    ("displacement_imag_y", "Imaginary displacement Y"),
    ("displacement_imag_z", "Imaginary displacement Z"),
    ("magnetic_potential", "Magnetic potential Az"),
    ("magnetic_field", "Magnetic field magnitude"),
    ("magnetic_field_x", "Magnetic field X"),
    ("magnetic_field_y", "Magnetic field Y"),
    ("magnetic_field_z", "Magnetic field Z"),
    ("fatigue_log_life", "Fatigue life (log₁₀)"),
    ("fatigue_damage", "Fatigue damage"),
    ("fatigue_safety_factor", "Fatigue safety factor"),
    ("none", "None"),
];
/// The nodal fields, without "none": what a path plot or an XY series reads.
const NODAL_FIELDS: &[(&str, &str)] = match CONTOUR_FIELDS.split_last() {
    Some((_, fields)) => fields,
    None => &[],
};

pub const CONTOUR: &[Field] = &[
    SOLVED,
    choice("field", "Field", CONTOUR_FIELDS).help("The result shown as colours.").req().def("\"von_mises\""),
    int("bands", "Bands", 2, 24).help("Number of colour bands.").def("12"),
    group(
        "range",
        "Legend range",
        &[
            num("min", "Min", D::None).help("Values below it take the lowest colour.").hint("the field's minimum"),
            num("max", "Max", D::None).help("Values above it are drawn in the over colour.").hint("the field's maximum"),
        ],
    )
    .help("Clamp the legend, e.g. below a singular peak; empty follows the field."),
];
pub const MODES: &[Field] = &[SOLVED, int("mode", "Mode", 1, 1_000_000).help("The mode shape shown.").def("1")];
pub const ANIMATE: &[Field] = &[flag("on", "Animate").help("Play the deformation or the frames.").def("true")];
pub const FRAME: &[Field] = &[
    SOLVED,
    int("frame", "Frame", 0, 1_000_000_000).help("The frame shown."),
    positive("time", "Time", D::None).help("Show the frame nearest this time (a nonlinear static step: its load factor); the last when empty. A time is in the display system's unit.").hint("the last frame"),
];
const FLUID_FRAME: Field = int("frame", "Frame", 0, 1_000_000_000).help("The frame shown, from 0.").hint("the frame shown");
pub const SLICE: &[Field] = &[
    SOLVED,
    choice(
        "field",
        "Field",
        &[
            ("velocity", "Velocity magnitude"),
            ("pressure", "Pressure"),
            ("temperature", "Temperature (heated flow)"),
            ("vorticity", "Vorticity (finite-volume steps)"),
        ],
    )
    .help("The field coloured on the slice and the obstacles.")
    .hint("the field shown"),
    choice("axis", "Normal", &[("x", "X"), ("y", "Y"), ("z", "Z"), ("none", "None (hide)")])
        .help("The axis the slice is normal to.")
        .hint("the slice shown"),
    number_or_auto("position", "Position", D::Length, None)
        .help("Where the slice crosses its axis; auto: the domain's middle.")
        .hint("the position shown"),
    vector("normal", "Any normal", D::None, &["X", "Y", "Z"])
        .help("Finite-volume steps: the direction a tilted slice is normal to, in place of Normal and Position."),
    xyz("origin", "Through", D::Length).help("Finite-volume steps: a point a tilted slice passes through.").hint("the middle of the cells"),
    FLUID_FRAME,
];
pub const FLOW_SURFACE: &[Field] = &[
    SOLVED,
    flag("show", "Show").help("Colour the obstacles by the selected field.").def("true"),
    choice(
        "field",
        "Field",
        &[("velocity", "Velocity"), ("pressure", "Pressure"), ("temperature", "Temperature"), ("wall_heat_flux", "Wall heat flux (into wall)")],
    )
    .help("Colour the obstacle faces by the adjacent fluid field, or signed wall heat received per area.")
    .hint("the field shown"),
    FLUID_FRAME,
];
/// A finite-volume force group's name (`fluid_forces`' walls).
const FV_WALL: Field = text("", "Wall").help("A wall group of the finite-volume step (its name as the step's results list it).").req();
pub const FLUID_FORCES: &[Field] = &[
    SOLVED,
    num("from", "From", D::Time).help("Start of the statistics; empty: the end of the start-up ramp."),
    list("walls", "Walls", &FV_WALL, 64).help("Wall groups to report; all when empty."),
];
pub const FLUID_MEASURE: &[Field] = &[
    SOLVED,
    int("frame", "Frame", 0, 1_000_000_000).help("Saved frame to measure; defaults to the last frame."),
    text("from", "Pressure from").help("Open box face (x_min, x_max, y_min, y_max, z_min, z_max); supply both faces for a pressure drop."),
    text("to", "Pressure to").help("Open box face to subtract from the first face's area-mean static pressure."),
];
pub const FLUID_ENERGY: &[Field] = &[SOLVED, WINDOW_START, WINDOW_END];
const WINDOW_START: Field = num("start", "Window start", D::Time).help("Average over the saved frames from this time.").hint("the last two frames");
const WINDOW_END: Field = num("end", "Window end", D::Time).help("Average over the saved frames up to this time.").hint("the last frame");
/// The box faces a stream enters or leaves by.
const PORTS: &[(&str, &str)] =
    &[("x_min", "X min"), ("x_max", "X max"), ("y_min", "Y min"), ("y_max", "Y max"), ("z_min", "Z min"), ("z_max", "Z max")];
/// One side of an exchanger.
const EXCHANGER_SIDE: &[Field] = &[
    text("step", "Step").help("The solved fluid step the stream is in.").hint("the step shown"),
    choice("inlet", "Inlet", PORTS).help("The open box face the stream enters by: what flows in there."),
    choice("outlet", "Outlet", PORTS).help("The open box face it leaves by: what flows out there."),
    num("temperature", "Held temperature", D::Temperature)
        .help("Instead of a stream: the temperature this side is held at, such as a surface or a condensing fluid."),
];
pub const FLUID_EXCHANGER: &[Field] = &[
    group("hot", "Hot side", EXCHANGER_SIDE).help("The side that gives the heat: a stream or a held temperature.").req(),
    group("cold", "Cold side", EXCHANGER_SIDE).help("The side that takes the heat: a stream or a held temperature.").req(),
    choice("arrangement", "Arrangement", &[("counterflow", "Counterflow"), ("parallel", "Parallel flow")])
        .help("Which ends face each other, for the log-mean temperature difference.")
        .def("\"counterflow\""),
    WINDOW_START,
    WINDOW_END,
];
pub const STREAMLINES: &[Field] = &[
    SOLVED,
    choice("field", "Field", &[("velocity", "Velocity"), ("pressure", "Pressure (plain lines)"), ("temperature", "Temperature")])
        .help("Colour streamlines by speed or temperature; pressure leaves the lines in one colour.")
        .hint("the field shown"),
    flag("show", "Show").help("Draw the streamlines.").def("true"),
    int("count", "Count", 1, 2000).help("Seeds on the inlet face, or points along the seed line.").def("64"),
    int("max_steps", "Max steps", 1, 100_000).help("Most steps of half a cell each streamline takes.").def("4000"),
    points("seeds", "Seeds", D::Length, 2000).help("The points streamlines start from; the inlet face when empty."),
    group(
        "line",
        "Seed line",
        &[xyz("from", "From", D::Length).help("The seed line's first end."), xyz("to", "To", D::Length).help("The seed line's last end.")],
    )
    .help("Start `count` streamlines evenly along a line instead of the inlet face."),
    flag("return_points", "List points").help("Reply with every line's points and the speed at them.").def("false"),
    FLUID_FRAME,
];
pub const EXPORT_CSV: &[Field] = &[
    choice("what", "Export", &[("reactions", "Reaction sums"), ("probe", "Probed nodes or cells"), ("forces", "Fluid forces (finite volume)")])
        .help("What to write.")
        .req()
        .def("\"reactions\""),
    path("path", "File", true).help("The CSV file to write.").req(),
    SOLVED,
    references("sets", "Sets", C::Set).help("Reactions: the sets to sum; the step's BC sets when empty.").hint("the step's BC sets"),
    xyz("about", "About point", D::Length).help("Reactions: the point moments are taken about."),
    labels("nodes", "Nodes", LabelOf::Node).help("Probe: the node labels."),
    list("walls", "Walls", &FV_WALL, 64).help("Fluid forces: the wall groups; all when empty."),
    int("probe", "Probe", 0, 1_000_000).help("Finite-volume probe: the probe index from 0; all probes when empty."),
    reference("set", "Set", C::Set).help("Probe: a set whose nodes to read."),
    points("at", "Points", D::Length, 10_000).help("Probe: points to read at the nearest nodes."),
    int("mode", "Mode", 1, 1_000_000).help("Probe: the mode to read, for frequency and buckling steps."),
    int("frame", "Frame", 0, 1_000_000_000).help("Probe: the frame to read, for explicit and transient steps."),
];
/// An explicit step's energies (`xy::ENERGIES`, a test checks).
const XY_ENERGIES: &[(&str, &str)] = &[
    ("kinetic", "Kinetic"),
    ("internal", "Internal"),
    ("hourglass", "Hourglass"),
    ("viscous", "Viscous"),
    ("external", "External work"),
    ("constraint", "Constraint work"),
    ("contact", "Contact"),
    ("friction", "Friction"),
    ("plastic", "Plastic work"),
    ("eroded", "Eroded"),
    ("added_kinetic", "Added kinetic (mass scaling)"),
    ("balance", "Energy balance"),
];
/// An explicit step's other histories (`xy::HISTORIES`).
const XY_HISTORIES: &[(&str, &str)] = &[
    ("constraint_force_x", "Constraint force X"),
    ("constraint_force_y", "Constraint force Y"),
    ("constraint_force_z", "Constraint force Z"),
    ("momentum_x", "Momentum X"),
    ("momentum_y", "Momentum Y"),
    ("momentum_z", "Momentum Z"),
    ("increment", "Time increment"),
];
/// What a history node keeps (`xy::NODE_QUANTITIES`).
const XY_NODE_QUANTITIES: &[(&str, &str)] = &[
    ("displacement", "Displacement"),
    ("displacement_x", "Displacement X"),
    ("displacement_y", "Displacement Y"),
    ("displacement_z", "Displacement Z"),
    ("velocity", "Velocity"),
    ("velocity_x", "Velocity X"),
    ("velocity_y", "Velocity Y"),
    ("velocity_z", "Velocity Z"),
];
const XY_COMPONENTS: &[(&str, &str)] = &[("x", "X"), ("y", "Y"), ("z", "Z"), ("magnitude", "Magnitude")];
/// `results.xy`'s `y` by name: a step's own modal series.
const XY_MODAL: Field = choice("", "Modal series", &[("frequency", "Frequencies (frequency step)"), ("load_factor", "Load factors (buckling step)")])
    .help("A frequency step's frequencies or a buckling step's load factors, against the mode.");
/// `results.xy`'s `y` as an object: fill in one pair (a field and a node, an energy, a history,
/// a history node and its quantity, or a reaction set and its component).
const XY_SERIES: &[Field] = &[
    choice("field", "Nodal field", NODAL_FIELDS).help("A nodal field at a node, per frame or mode; with Node."),
    int("node", "Node", 1, 99_999_999).help("The node whose field to plot; with Nodal field."),
    choice("energy", "Energy", XY_ENERGIES).help("An explicit step's energy."),
    choice("history", "History", XY_HISTORIES).help("An explicit step's constraint force, momentum or time increment."),
    int("history_node", "History node", 1, 99_999_999).help("An explicit step's history node; with Quantity."),
    choice("quantity", "Quantity", XY_NODE_QUANTITIES).help("What of the history node to plot."),
    reference("reaction", "Reaction set", C::Set).help("Nonlinear static: the reaction sum on this set per frame; with Component."),
    choice("component", "Component", XY_COMPONENTS).help("The reaction's component."),
    int("probe", "Probe", 0, 1_000_000).help("A finite-volume step's probe, from 0; with Field."),
    text("wall", "Wall").help("A finite-volume step's wall group; with History (c_d, c_l, force_x, force_y, force_z)."),
];

pub const RESULTS_XY: &[Field] = &[
    SOLVED,
    name_or("y", "Quantity", &XY_MODAL, "A series", XY_SERIES)
        .help("What to plot: a nodal field at a node, an explicit energy or history, a history node's quantity, a set's reaction, or a modal series.")
        .req(),
    choice(
        "x",
        "Against",
        &[("auto", "The step's own axis"), ("load_factor", "Load factor"), ("time", "Time"), ("mode", "Mode"), ("frequency", "Frequency")],
    )
    .help("The x axis: the load factor (nonlinear static), time (explicit, heat), mode number (frequency) or frequency (harmonic).")
    .def("\"auto\""),
    int("every", "Keep one in", 1, 1_000_000_000).help("Keep one point in this many; by default enough to fit 100000 points."),
    path("path", "CSV file", true).help("Also write the series as a two-column CSV."),
];
pub const RESULTS_PATH: &[Field] = &[
    SOLVED,
    choice("field", "Nodal field", NODAL_FIELDS).req().help("The nodal field to interpolate along the path.").def("\"displacement\""),
    points("points", "Polyline points", D::Length, 1000).req().help("Two or more points in undeformed reference coordinates."),
    int("samples", "Samples", 2, 10_000).help("Equally spaced arc-length stations along the complete polyline, including both ends.").def("101"),
    int("frame", "Frame", 0, 1_000_000_000).help("A stored field frame; empty means final state."),
    int("mode", "Mode", 1, 1_000_000).help("Frequency results only; empty means mode 1."),
    path("path", "CSV file", true).help("Optional distance,x,y,z,value CSV in display units; gaps have empty values."),
];
pub const RESULTS_FATIGUE: &[Field] = &[
    SOLVED,
    reference("set", "Set", C::Set).help("Summarise over this set's nodes only (to leave out a support's singular stress, say).").hint("every node"),
];
pub const RESULTS_DIFFERENCE: &[Field] = &[
    SOLVED,
    reference("minus", "Minus", C::SolvedStep).req().help("The step to subtract: another load case, or the same step at another frame."),
    choice("field", "Nodal field", NODAL_FIELDS).help("The nodal field to subtract, computed in each result first.").def("\"von_mises\""),
    int("frame", "Frame", 0, 1_000_000_000).help("A stored field frame of the step.").hint("the final state"),
    int("minus_frame", "Minus frame", 0, 1_000_000_000).help("A stored field frame of the step to subtract.").hint("the final state"),
    labels("nodes", "Nodes", LabelOf::Node).help("Node labels to list, each with its own difference.").hint("none"),
    reference("set", "Set", C::Set).help("A set whose nodes to list, instead of node labels."),
];
pub const RESULTS_LINEARIZE: &[Field] = &[
    SOLVED,
    xyz("from", "From", D::Length)
        .req()
        .help("Start of the stress classification line, on one surface of the wall (undeformed reference coordinates)."),
    xyz("to", "To", D::Length).req().help("End of the line, on the opposite surface of the wall."),
    int("points", "Points", crate::linearise::MIN_POINTS as i64, crate::linearise::MAX_POINTS as i64)
        .help("Odd number of equally spaced stations integrated with Simpson's rule.")
        .def("41"),
];
pub const IMPORT_VTU: &[Field] = &[
    path("path", "Results file", false)
        .req()
        .help("A VTU grid, a single-piece PVTU, or a PVD time series. Importing replaces the previous external result series."),
    text("unit", "Length unit")
        .hint("m")
        .help("VTU carries no units. Enter the unit of the coordinates and displacement vectors, such as mm, m, or in. The default is meters."),
];
pub const EXTERNAL_VIEW: &[Field] = &[
    int("frame", "Frame", 0, fieldcraft_io::external::MAX_FRAMES as i64 - 1).help("Frame index, starting at zero."),
    choice("association", "Field location", &[("point", "Points"), ("cell", "Cells")]).help("Where the selected values are stored."),
    text("field", "Contour field").clearable().hint("Current contour").help("Enter an array name, or choose Clear to turn contours off."),
    choice("component", "Component", &[("value", "Scalar"), ("magnitude", "Magnitude"), ("x", "X"), ("y", "Y"), ("z", "Z")])
        .help("Quantity to color."),
    text("displacement", "Displacement field").clearable().hint("Current displacement").help(
        "Enter the name of a two- or three-component point array in the length unit selected at import, or choose Clear to remove deformation.",
    ),
    range("scale", "Deformation scale", D::None, 0.0, crate::results::MAX_DEFORMATION_SCALE)
        .help("Dimensionless multiplier. One shows the actual displacement."),
    flag("show", "Show external results").help("Display the selected result grid. Turn off to return to the model."),
];
pub const EXPORT_VTU: &[Field] = &[
    path("path", "File", true)
        .help("A .vtu file for one state (.vti for a fluid step on a lattice), or a .pvd collection for every frame or mode.")
        .req(),
    SOLVED,
    int("mode", "Mode", 1, 1_000_000).help("Frequency steps: the mode to write; every mode in a .pvd when empty.").hint("all (.pvd) or 1"),
    choice("frames", "Frames", &[("all", "Every frame"), ("last", "The last frame")])
        .help("A .pvd series: every frame or only the last.")
        .def("\"all\""),
    choice("encoding", "Encoding", &[("ascii", "Text"), ("binary", "Binary (base64)")])
        .help("Text is readable; binary is smaller and exact.")
        .def("\"ascii\""),
    flag("slice", "Only the slice").help("Finite-volume steps: write the slice shown (results.slice) instead of the cells."),
];
pub const INITIAL_FIELD_MAP: &[Field] = &[
    NAME,
    choice("quantity", "Quantity", &[("temperature", "Temperature"), ("stress", "Stress")])
        .help("Map a temperature (where thermal strains are measured from) or a residual stress.")
        .req(),
    text("step", "Source step")
        .help("The solved step to map from: a heat transfer or coupled step's temperatures, or a static step's stresses.")
        .req(),
    path("file", "Source model", false)
        .help("The .fc model holding the step and its saved results, on its own mesh; this model when empty.")
        .hint("this model"),
    int("frame", "Frame", 0, 1_000_000_000).help("Heat transfer steps: the frame to map; the last when empty.").hint("the last"),
    reference("set", "Target set", C::Set).help("The nodes to map onto; every node of a solid element when empty.").hint("every solid node"),
    positive("tolerance", "Tolerance", D::Length)
        .help("How far outside the source mesh a node may lie and still take the value at the closest point.")
        .hint("a quarter of the source's element size"),
];
pub const LOAD_FROM_FLUID: &[Field] = &[
    NAME,
    text("step", "Fluid step").help("The solved finite-volume fluid step whose walls load the structure.").req(),
    path("file", "Source model", false).help("The .fc model holding the flow and its saved results; this model when empty.").hint("this model"),
    list("walls", "Walls", &FV_WALL, 64).help("The wall groups the set lies on; all when empty."),
    reference("set", "Region", C::Set).help("The structure's wetted element faces, or its shells.").req(),
    multi("quantities", "Quantities", &[("pressure", "Pressure"), ("shear", "Wall shear")])
        .help("What the flow puts on the structure.")
        .def(r#"["pressure", "shear"]"#),
    int("frame", "Frame", 0, 1_000_000_000).help("The kept frame to take; the last when empty.").hint("the last"),
    num("from", "Mean from", D::Time).help("Take the mean of the frames from this time on, in place of one frame."),
    num("dry_pressure", "Dry side pressure", D::Stress).help("The gauge pressure on the walls' other side, taken off the flow's.").def("0"),
    positive("tolerance", "Tolerance", D::Length)
        .help("How far a wall may lie from the structure's faces and still load them: the gap between the two surfaces.")
        .req(),
    range("max_lost", "Force left out at most", D::None, 0.0, 1.0)
        .help("Refuse when more than this fraction of the wall force reaches no face.")
        .req(),
    xyz("about", "Moment point", D::Length).help("The point the reply takes both sides' moments about.").def("[0, 0, 0]"),
];
pub const INITIAL_FIELD_DELETE: &[Field] = &[reference("name", "Initial field", C::InitialField).req().help("The initial field to remove, by name.")];

const DRIVEN_STEP: Field =
    reference("step", "Step", C::SolvedStep).help("The solved driven step; the driven step shown when empty.").hint("the step shown");
pub const RESULTS_SPARAMETERS: &[Field] = &[DRIVEN_STEP];
pub const RESULTS_PORT_MODES: &[Field] = &[DRIVEN_STEP];
pub const RESULTS_FAR_FIELD: &[Field] = &[DRIVEN_STEP];
pub const REACTIONS: &[Field] = &[
    SOLVED,
    references("sets", "Sets", C::Set)
        .help("The sets whose reaction forces to sum; the step's boundary-condition sets when empty.")
        .hint("the step's BC sets"),
    xyz("about", "About point", D::Length).help("The point moments are taken about."),
    int("frame", "Frame", 0, 1_000_000_000)
        .help("Nonlinear static steps: the frame (converged increment) whose reactions to sum; the final state when empty."),
];

#[cfg(test)]
mod tests {
    use fieldcraft_model::DisplaySystem;
    use fieldcraft_model::units::Preset;
    use serde_json::{Value, json};

    use super::*;
    use crate::{EngineError, Session};

    /// The far field's panel counts are whole numbers in the form, which writes them as
    /// integers, so an edited count reaches the solver's counts.
    #[test]
    fn far_field_panels_are_whole_numbers() {
        let panels = field_at(SOLVE_DRIVEN, "far_field/panels").map(|f| f.kind);
        assert!(matches!(panels, Some(Kind::Tuple { whole: true, min_len: 3, .. })), "{panels:?}");
        let half = json!({"min": [0, 0, 0], "max": [1, 1, 1], "panels": [4.5, 4, 4], "angles": [[90, 0]]});
        assert!(!crate::schema::problems(SOLVE_DRIVEN, &json!({"far_field": half})).is_empty());
    }

    /// The form's starting parameters (and those with the required names and references filled
    /// in from the model) are accepted, or refused only for a required field still empty; never
    /// for a value the form put there itself. Errors other than parameter errors (no design, no
    /// results) come after the parameters were read.
    #[test]
    fn form_defaults_are_accepted_or_need_only_required_fields() {
        let (mut checked, mut failures) = (0, Vec::new());
        for c in crate::commands() {
            let Some(form) = c.form else { continue };
            if c.id.starts_with("file.") && c.id != "file.save_as" || c.id.starts_with("edit.") {
                continue; // they replace or write the session's model; their forms are paths and counts
            }
            for fill_refs in [false, true] {
                let limits = crate::Limits {
                    max_steiner: 10,
                    max_tets: 100,
                    max_hex_elements: 100,
                    max_import_nodes: 10,
                    max_import_elements: 100,
                    max_import_members: 100,
                    threads: 1,
                    memory: 0,
                };
                let mut s = Session { limits, ..Session::default() };
                crate::cmd::define::tests::defined_bar(&mut s);
                s.execute("solve.run", &json!({})).unwrap();
                let mut p = prefill(form, &json!({}));
                if fill_refs {
                    fill_required(&s, form, &mut p);
                }
                let missing: Vec<String> = problems(form, &p).into_iter().filter(|p| p.kind == ProblemKind::Required).map(|p| p.path).collect();
                match s.execute(c.id, &p) {
                    Err(EngineError::Param(e)) if e.kind == ProblemKind::Required && missing.contains(&e.path) => {}
                    Err(EngineError::Param(e)) => {
                        failures.push(format!("{}: {p} refused: {}, but only {missing:?} were missing", c.id, e.for_agents()));
                    }
                    // State, not parameters: the meshers' default is the open design's bodies, the
                    // bar has no explicit step; activation and probes need one of several fields.
                    Err(EngineError::Params(e)) if STATE.iter().any(|m| e.contains(m)) => {}
                    Err(EngineError::Params(e)) if !missing.iter().any(|k| e.contains(k.rsplit('/').next().unwrap_or(k))) => {
                        failures.push(format!("{}: {p} refused for `{e}`, but only {missing:?} were missing", c.id));
                    }
                    Err(EngineError::Params(_)) => {}
                    _ => checked += 1,
                }
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
        assert!(checked > 20, "{checked}");
    }

    /// Every parameter the engine refuses is a field of the command's form: the problem's path
    /// leads to a field, so a form can show it beside that field, by its label. Each field of
    /// each form is given a value of the wrong kind in turn, over the form's starting values.
    #[test]
    fn every_param_error_names_a_field_of_its_form() {
        let hostile = [json!("x"), json!(-1), json!(0), json!(1e300), json!([]), json!({}), json!(null), json!([1, "x"])];
        let (mut seen, mut failures) = (0, Vec::new());
        for c in crate::commands() {
            let Some(form) = c.form else { continue };
            if c.id.starts_with("file.") || c.id.starts_with("edit.") || form.iter().any(|f| matches!(f.kind, Kind::Path { .. })) {
                continue; // they replace the session's model or write files
            }
            let base = prefill(form, &json!({}));
            let mut tries = vec![json!({}), base.clone()];
            for f in form.iter().filter(|f| !f.key.is_empty()) {
                for v in &hostile {
                    let mut p = base.clone();
                    if let Some(o) = p.as_object_mut() {
                        o.insert(f.key.into(), v.clone());
                    }
                    tries.push(p);
                }
            }
            for p in tries {
                let limits = crate::Limits {
                    max_steiner: 10,
                    max_tets: 100,
                    max_hex_elements: 100,
                    max_import_nodes: 10,
                    max_import_elements: 100,
                    max_import_members: 100,
                    threads: 1,
                    memory: 0,
                };
                let mut s = Session { limits, ..Session::default() };
                crate::cmd::define::tests::defined_bar(&mut s);
                if let Err(EngineError::Param(e)) = s.execute(c.id, &p) {
                    seen += 1;
                    if e.field.is_none() || field_at(form, &e.path).is_none() {
                        failures.push(format!("{}: {p} refused `{}`, not a field of the form ({})", c.id, e.path, e.for_agents()));
                    }
                }
            }
        }
        failures.sort();
        failures.dedup();
        assert!(failures.is_empty(), "{failures:#?}");
        assert!(seen > 50, "{seen}");
    }

    /// A required field left empty says what to do by its kind: a name, a path, else "required".
    #[test]
    fn required_fields_are_phrased_by_kind() {
        let form = |fields: &'static [Field]| problems(fields, &json!({})).iter().map(Problem::for_form).collect::<Vec<_>>();
        assert_eq!(form(RECOVER), ["Autosave: required"]);
        assert_eq!(form(FILE_SAVE_AS), ["File: enter a path"]);
        assert!(form(MATERIAL).contains(&"Name: enter a name".to_string()), "{:?}", form(MATERIAL));
    }

    /// The commands whose form is the JSON text alone (no schema yet). None: keep it that way.
    #[test]
    fn every_command_has_a_form() {
        let without: Vec<&str> = crate::commands().iter().filter(|c| c.form.is_none()).map(|c| c.id).collect();
        assert_eq!(without, Vec::<&str>::new());
        // A command that takes nothing has an empty form, and says so.
        for c in crate::commands() {
            assert_eq!(c.form.is_some_and(<[Field]>::is_empty), c.params.trim_start().starts_with("{}"), "{}", c.id);
        }
    }

    const STATE: &[&str] = &[
        "open a design first",
        "has no fatigue assessment",
        "update checks are off",
        "`boundary_conditions` or `loads`",
        "give one of",
        // The 2D mesher takes a polygon or a body's face: one of two groups of fields.
        "give either",
        "is not an explicit",
        "is not a finite-volume step",
        "is neither an explicit dynamic nor a nonlinear static step",
        "has no explicit dynamics step",
        "has a result",
        "has no result; solve it first",
        "no crash report",
        "FIELDCRAFT_CRASH_TEST",
        "no relaxation field",
        "no saved view",
        "cannot be subtracted",
        "no render",
    ];

    /// Fill top-level required names (a fresh one) and references (the first existing item).
    fn fill_required(s: &Session, form: &[Field], p: &mut Value) {
        let Some(obj) = p.as_object_mut() else { return };
        for f in form {
            if !f.required || obj.contains_key(f.key) {
                continue;
            }
            match f.kind {
                Kind::Text => {
                    obj.insert(f.key.into(), json!("Fresh"));
                }
                Kind::Ref(c) => {
                    if let Some(n) = s.names(c).first() {
                        obj.insert(f.key.into(), json!(n));
                    }
                }
                _ => {}
            }
        }
    }

    /// Every field of every form says what it means, and every number with a dimension shows
    /// its unit, or its dimension when the model has no unit system.
    #[test]
    fn every_field_has_help_and_a_unit() {
        fn walk(id: &str, fields: &[Field], missing: &mut Vec<String>) {
            for f in fields {
                if f.help.trim().is_empty() {
                    missing.push(format!("{id}: {} ({}) has no help", f.label, f.key));
                }
                if f.dim().is_some_and(|d| d != D::None) {
                    for preset in Preset::ALL {
                        // Angles are radians: a unit of their own, not a ratio's.
                        if f.unit_label(&DisplaySystem::new(preset)).is_none_or(|u| u.is_empty()) {
                            missing.push(format!("{id}: {} shows no unit in {preset:?}", f.label));
                        }
                    }
                }
                match f.kind {
                    Kind::Group(g) | Kind::Rows { fields: g, .. } | Kind::Either(g) => walk(id, g, missing),
                    Kind::NameOr { name, fields, .. } => {
                        walk(id, std::slice::from_ref(name), missing);
                        walk(id, fields, missing);
                    }
                    Kind::Variants { variants, .. } => variants.iter().for_each(|v| walk(id, v.fields, missing)),
                    _ => {}
                }
            }
        }
        let mut missing = Vec::new();
        for c in crate::commands() {
            walk(c.id, c.form.unwrap_or_default(), &mut missing);
        }
        assert!(missing.is_empty(), "{missing:#?}");
        let stress = positive("s", "S", D::Stress);
        assert_eq!(stress.unit_label(&DisplaySystem::new(Preset::MKgS)).as_deref(), Some("Pa"));
        assert_eq!(stress.unit_label(&DisplaySystem::default()).as_deref(), Some("MPa"));
        assert!(stress.help_text(&DisplaySystem::default()).contains("Unit: MPa."));
    }

    /// Every default is JSON; every variant field's default names a variant.
    #[test]
    fn defaults_parse() {
        fn walk(fields: &[Field]) {
            for f in fields {
                if let Some(d) = f.default {
                    assert!(serde_json::from_str::<serde_json::Value>(d).is_ok(), "{}: {d}", f.key);
                }
                match f.kind {
                    // A drop-down sends the option's own text: quotes would reach the command.
                    Kind::Choice(options) | Kind::RefChoices(_, options) => {
                        assert!(options.iter().all(|(v, _)| !v.contains('"')), "{}: {options:?}", f.key)
                    }
                    Kind::Group(g) | Kind::Rows { fields: g, .. } | Kind::Either(g) => walk(g),
                    Kind::Variants { variants, .. } => variants.iter().for_each(|v| walk(v.fields)),
                    Kind::NameOr { name, fields, .. } => {
                        walk(std::slice::from_ref(name));
                        walk(fields);
                    }
                    Kind::NameOrValue { name, value } => {
                        walk(std::slice::from_ref(name));
                        walk(std::slice::from_ref(value));
                    }
                    Kind::Seq(fields) => walk(fields),
                    Kind::RefMap { item, .. } | Kind::List { item, .. } => walk(std::slice::from_ref(item)),
                    _ => {}
                }
            }
        }
        for c in crate::commands() {
            if let Some(form) = c.form {
                walk(form);
            }
        }
    }

    /// The form of `command`.
    fn form_of(command: &str) -> &'static [Field] {
        crate::find_command(command).and_then(|c| c.form).unwrap_or_default()
    }

    /// The field `key` of `command`'s form.
    fn field_of(command: &str, key: &str) -> Field {
        *form_of(command).iter().find(|f| f.key == key).unwrap_or_else(|| panic!("{command} has `{key}`"))
    }

    /// ux1 J1: what mesh.hex.project takes checks against its typed fields, a wrong value is
    /// named at its own path, and its lengths convert as the command reads them (millimetres).
    #[test]
    fn hex_project_fields_describe_what_it_takes() {
        let ok = json!({
            "body": "Ball",
            "template": "grid",
            "levels": [0, 5, 10],
            "grid": {"planes": {"x": [0, 1, 2], "z": [0, 3]}, "cells": [2, 2, 1], "carve": [{"i": [0, 0], "k": [0, 0]}]},
            "blocks": {"vertices": [[0, 0, 0], [1, 0, 0]], "blocks": [[0, 1, 2, 3, 4, 5, 6, 7]]},
            "faces": [{"block": 0, "face": "+x", "to": ["F1", "F2"]}, {"block": 1, "face": 4, "to": ["F3"]}],
            "divisions": [{"block": 0, "direction": 1, "count": 8}],
            "fixed": ["F3:partition:P:b"],
            "operations": [
                {"op": "o_grid", "block": 8, "open": ["+z", 2], "inset": [0.5, 0.5, 0.4], "extrude": {"offset": [0, 0, 18], "layers": 2, "faces": "inner"}},
                {"op": "extrude", "faces": [[0, "+x"], [1, 4]], "offset": [1, 0, 0]},
                {"op": "connect", "from": [0, "+y"], "to": [3, "-y"], "layers": 3},
                {"op": "remove", "blocks": [0, 1]},
                {"op": "merge", "distance": 0.01},
                {"op": "split", "block": 0, "direction": "x", "at": [0.25, 0.5]},
                {"op": "split", "block": 1, "direction": 2, "at": [0.5]},
            ],
        });
        assert!(problems(HEX_PROJECT, &ok).is_empty(), "{:?}", problems(HEX_PROJECT, &ok));
        let at = |p: Value| problems(HEX_PROJECT, &p).into_iter().map(|p| p.path).collect::<Vec<_>>();
        assert_eq!(at(json!({"body": "B", "faces": [{"block": 0, "face": "+w", "to": ["F1"]}]})), ["faces/0/face"]);
        assert_eq!(at(json!({"body": "B", "faces": [{"block": 0, "face": 7, "to": ["F1"]}]})), ["faces/0/face"]);
        assert_eq!(at(json!({"body": "B", "divisions": [{"block": 0, "direction": 4, "count": 2}]})), ["divisions/0/direction"]);
        assert_eq!(at(json!({"body": "B", "levels": [0, "x"]})), ["levels/1"]);
        assert_eq!(
            at(json!({"body": "B", "operations": [{"op": "extrude", "faces": [[0, "+w"]], "offset": [0, 0, 1]}]})),
            ["operations/0/faces/0/1"]
        );
        assert_eq!(at(json!({"body": "B", "operations": [{"op": "connect", "from": [0], "to": [1, 2]}]})), ["operations/0/from"]);
        assert_eq!(at(json!({"body": "B", "operations": [{"op": "split", "block": 0, "direction": 4, "at": [0.5]}]})), ["operations/0/direction"]);
        assert_eq!(at(json!({"body": "B", "operations": [{"op": "spin"}]})), ["operations/0"]);
        assert_eq!(at(json!({"body": "B", "blocks": {"vertices": [[0, 0, 0]], "blocks": [[0, 1, 2]]}})), ["blocks/blocks/0"]);
        // Lengths given in metres reach the mesher in millimetres; indices and counts as they are.
        let si = crate::units::si();
        let mm = crate::units::convert_params(HEX_PROJECT, &ok, si, crate::units::geometry()).unwrap();
        assert_eq!(mm["levels"], json!([0.0, 5000.0, 10000.0]));
        assert_eq!(mm["grid"]["planes"]["x"], json!([0.0, 1000.0, 2000.0]));
        assert_eq!(mm["grid"]["cells"], json!([2, 2, 1]));
        assert_eq!(mm["blocks"]["vertices"][1], json!([1000.0, 0.0, 0.0]));
        assert_eq!(mm["blocks"]["blocks"], ok["blocks"]["blocks"]);
        assert_eq!(mm["divisions"], ok["divisions"]);
        assert_eq!(mm["operations"][0]["extrude"]["offset"], json!([0.0, 0.0, 18000.0]));
        assert_eq!(mm["operations"][0]["inset"], ok["operations"][0]["inset"], "a fraction");
        assert_eq!(mm["operations"][1]["offset"], json!([1000.0, 0.0, 0.0]));
        assert_eq!(mm["operations"][1]["faces"], ok["operations"][1]["faces"]);
        assert_eq!(mm["operations"][4]["distance"], json!(10.0));
    }

    /// ux1 J1: mesh.block's edges are rows (corners, a name, an arc or an ellipse) and its face
    /// and corner names a group per hex8 number, as the command takes them.
    #[test]
    fn block_names_and_edges_are_typed() {
        let ok = json!({
            "body": "Bar", "kind": "hex20", "corners": vec![[0, 0, 0]; 8], "divisions": [2, 2, 2],
            "faces": {"6": "root"}, "vertices": {"7": "corner"},
            "edges": [{"corners": [5, 8], "name": "top_root"}, {"corners": [1, 2], "arc": {"center": [0, 1, 0]}},
                      {"corners": [2, 3], "ellipse": {"center": [0, 0, 0], "axes": [[1, 0, 0], [0, 2, 0]]}}],
        });
        assert!(problems(BLOCK, &ok).is_empty(), "{:?}", problems(BLOCK, &ok));
        let at = |p: Value| problems(BLOCK, &p).into_iter().map(|p| p.path).collect::<Vec<_>>();
        let base = |k: &str, v: Value| {
            let mut p = json!({"body": "B", "kind": "hex8", "corners": vec![[0, 0, 0]; 8], "divisions": [1, 1, 1]});
            p[k] = v;
            p
        };
        assert_eq!(at(base("faces", json!({"1": 3}))), ["faces/1"]);
        assert_eq!(at(base("edges", json!([{"corners": [1, 2], "arc": {}}]))), ["edges/0/arc/center"]);
    }

    /// ux1 J1: a camera (view.save, view.image.save) is yaw and pitch in degrees, a distance and a
    /// target point that are lengths, or the centre of bodies.
    #[test]
    fn a_camera_is_typed() {
        for form in [VIEW_SAVE, IMAGE_SAVE] {
            for camera in [
                json!({"yaw": -70, "pitch": 18, "fit": true}),
                json!({"yaw": 0, "pitch": 0, "distance": 300, "target": [1, 2, 3], "fov": 30, "roll": 15}),
                json!({"yaw": 0, "pitch": 0, "target": {"center_of": "bbox", "bodies": ["Base"]}}),
            ] {
                let p = json!({"name": "V", "path": "v.png", "camera": camera});
                assert!(problems(form, &p).is_empty(), "{camera}: {:?}", problems(form, &p));
            }
            let at = |c: Value| problems(form, &json!({"name": "V", "path": "v.png", "camera": c})).into_iter().map(|p| p.path).collect::<Vec<_>>();
            assert_eq!(at(json!({"pitch": 0})), ["camera/yaw"]);
            assert_eq!(at(json!({"yaw": 0, "pitch": 0, "target": [1, 2]})), ["camera/target"]);
            assert_eq!(at(json!({"yaw": 0, "pitch": 0, "target": {"center_of": "top"}})), ["camera/target/center_of"]);
            assert_eq!(at(json!({"yaw": 0, "pitch": 0, "fov": 400})), ["camera/fov"]);
        }
        // Lengths follow the display units; angles stay degrees.
        let mm = DisplaySystem::default();
        let p = json!({"name": "V", "camera": {"yaw": 30, "pitch": 20, "distance": 300, "target": [10, 0, 0]}});
        let si = crate::units::convert_params(VIEW_SAVE, &p, &mm, crate::units::si()).unwrap();
        assert_eq!(si["camera"], json!({"yaw": 30, "pitch": 20, "distance": 0.3, "target": [0.01, 0.0, 0.0]}));
    }

    /// The 2D outline is a table of x, y points, read in the display length unit.
    #[test]
    fn planar_polygon_is_a_point_table() {
        let f = field_of("mesh.planar", "polygon");
        assert!(matches!(f.kind, Kind::Points { dim: D::Length, columns: ["x", "y"], .. }), "{f:?}");
        let ok = json!({"size": 1, "polygon": [[0, 0], [10, 0], [10, 4]]});
        assert!(problems(PLANAR, &ok).is_empty(), "{:?}", problems(PLANAR, &ok));
        assert!(!problems(PLANAR, &json!({"size": 1, "polygon": [[0, 0, 0]]})).is_empty());
        let mut s = Session::default();
        s.execute("mesh.planar", &json!({"size": 2, "polygon": [[0, 0], [10, 0], [10, 4], [0, 4]], "name": "Strip"})).unwrap();
        assert!(!s.model.elements().is_empty());
    }

    /// Seeded edges are rows of a body and a persistent edge name (what Use selection fills in).
    #[test]
    fn seed_edges_are_rows_of_body_and_edge() {
        for id in ["mesh.seed.edge", "mesh.seed.clear"] {
            let f = field_of(id, "edges");
            let Kind::Rows { fields, .. } = f.kind else { panic!("{id}: {f:?}") };
            assert!(matches!(fields.first().map(|f| f.kind), Some(Kind::Ref(C::Body))), "{id}");
            assert_eq!(fields.iter().map(|f| f.key).collect::<Vec<_>>(), ["body", "edge"], "{id}");
        }
        assert!(problems(SEED_EDGE, &json!({"edges": [{"body": "Body1", "edge": "F2:top"}], "count": 4})).is_empty());
        assert!(!problems(SEED_EDGE, &json!({"edges": [{"edge": "F2:top"}], "count": 4})).is_empty(), "a row needs its body");
    }

    /// An XY plot's quantity is a modal series by name or one typed pair; the lists match what
    /// `results.xy` reads.
    #[test]
    fn xy_quantity_is_typed() {
        fn names(o: &'static [(&'static str, &'static str)]) -> Vec<&'static str> {
            o.iter().map(|(v, _)| *v).collect()
        }
        assert_eq!(names(XY_ENERGIES), crate::cmd::xy::ENERGIES);
        assert_eq!(names(XY_HISTORIES), crate::cmd::xy::HISTORIES);
        assert_eq!(names(XY_NODE_QUANTITIES), crate::cmd::xy::NODE_QUANTITIES);
        for y in [
            json!("frequency"),
            json!({"field": "displacement_z", "node": 21}),
            json!({"energy": "kinetic"}),
            json!({"reaction": "Top", "component": "z"}),
        ] {
            assert!(problems(RESULTS_XY, &json!({"y": y})).is_empty(), "{y}");
        }
        for y in [json!("mode"), json!({"energy": "nope"}), json!({"field": "nope", "node": 1}), json!(3)] {
            assert!(!problems(RESULTS_XY, &json!({"y": y})).is_empty(), "{y}");
        }
    }

    /// The contour list is every results field and "none"; a path plot picks from the fields.
    #[test]
    fn field_lists_follow_the_results_fields() {
        let mut ids: Vec<&str> = crate::results::Field::ALL.iter().map(|f| f.id()).collect();
        let mut listed: Vec<&str> = NODAL_FIELDS.iter().map(|(v, _)| *v).collect();
        ids.sort_unstable();
        listed.sort_unstable();
        assert_eq!(listed, ids);
        assert_eq!(CONTOUR_FIELDS.last().map(|(v, _)| *v), Some("none"));
        assert!(matches!(field_of("results.path", "field").kind, Kind::Choice(c) if c.len() == ids.len()));
        assert!(!problems(RESULTS_PATH, &json!({"field": "nope", "points": [[0, 0, 0], [1, 0, 0]]})).is_empty());
        assert!(matches!(field_of("results.render.save", "step").kind, Kind::Ref(C::Step)));
    }

    /// A1-10: a field naming a saved view, render, relaxation field or initial field picks it
    /// from the model's list.
    #[test]
    fn names_of_kept_items_are_drop_downs() {
        for (command, key, c) in [
            ("view.restore", "name", C::SavedView),
            ("view.delete", "name", C::SavedView),
            ("results.render.save", "view", C::SavedView),
            ("results.render.delete", "name", C::Render),
            ("results.export.animation", "render", C::Render),
            ("mesh.node.relax.apply", "field", C::Relaxation),
            ("model.initial_field.delete", "name", C::InitialField),
        ] {
            assert!(matches!(field_of(command, key).kind, Kind::Ref(r) if r == c), "{command} {key}");
        }
    }

    /// #1166: every turbulence model, wall model, collision and σ a fluid step takes is in its form,
    /// and a step that uses them opens there without a problem.
    #[test]
    fn a_turbulent_fluid_step_opens_in_its_form() {
        let step = |extra: Value| {
            let mut procedure = json!({"type": "fluid", "domain": "Flow", "end_time": 1});
            for (k, v) in extra.as_object().unwrap() {
                procedure[k] = v.clone();
            }
            json!({"name": "Run", "procedure": procedure})
        };
        for good in [
            json!({"turbulence": {"type": "smagorinsky", "constant": 0.17, "prandtl": 0.9, "van_driest": 26, "wall_model": "musker"}}),
            json!({"turbulence": {"type": "vreman", "constant": 0.17, "wall_model": "spalding_bounce_matched"}}),
            json!({"turbulence": {"type": "spalart_allmaras", "inflow_ratio": 3, "wall_model": "spalart_allmaras_bounce"}}),
            json!({"collision": "mrt"}),
            json!({"collision": "hrr", "sigma": 0.98}),
            json!({"collision": "hrr", "sigma": "dynamic", "turbulence": {"type": "vreman", "constant": 0.18}}),
            json!({"steady": {"tolerance": 1e-3, "averaging": {"start": 4}}}),
        ] {
            let p = step(good);
            assert_eq!(problems(STEP_CREATE, &p).len(), 0, "{p}");
            assert!(serde_json::from_value::<fieldcraft_model::Procedure>(p["procedure"].clone()).is_ok(), "{p}");
        }
        for bad in [
            json!({"turbulence": {"type": "vreman"}}),
            json!({"turbulence": {"type": "vreman", "constant": 0.17, "wall_model": "spalart_allmaras_bounce"}}),
            json!({"sigma": 0}),
            json!({"sigma": 1.5}),
            json!({"sigma": "static"}),
        ] {
            let p = step(bad);
            assert!(!problems(STEP_CREATE, &p).is_empty(), "{p}");
        }
    }

    /// A1-09: lists and name-or-values check each part: a hole's points, a probe's walls, a
    /// monitor's walls, a render's frames.
    #[test]
    fn lists_and_frames_are_typed() {
        assert!(problems(PLANAR, &json!({"size": 1, "polygon": [[0, 0], [9, 0], [9, 9]], "holes": [[[1, 1], [2, 1], [2, 2]]]})).is_empty());
        assert!(!problems(PLANAR, &json!({"size": 1, "holes": [[[1, 1, 1]]]})).is_empty());
        assert!(problems(SOLVE_PROBE, &json!({"step": "Flow", "forces": ["x_min", "F2:top"]})).is_empty());
        assert!(!problems(SOLVE_PROBE, &json!({"step": "Flow", "forces": ["x_min", 3]})).is_empty());
        let monitors = json!([{"type": "mass_flow", "face": "x_max"}, {"type": "force", "faces": ["x_min", {"body": "Ball", "face": "F3"}]}, {"type": "mean_temperature"}]);
        for m in monitors.as_array().unwrap() {
            assert!(object_problems(FLOW_MONITOR, m.as_object().unwrap()).is_empty(), "{m}");
        }
        assert!(!object_problems(FLOW_MONITOR, json!({"type": "mass_flow", "face": "top"}).as_object().unwrap()).is_empty());
        for frames in [json!("all"), json!([0, 4])] {
            assert!(problems(RENDER_SAVE, &json!({"name": "R", "view": "V", "frames": frames})).is_empty(), "{frames}");
        }
        assert!(!problems(RENDER_SAVE, &json!({"name": "R", "view": "V", "frames": [-1, 4]})).is_empty());
    }

    /// A render's frame range reads "From" and "To": the form shows a tuple's short lower-case
    /// labels as axis letters ("to" would read "TO").
    #[test]
    fn render_frame_range_is_from_and_to() {
        let Kind::NameOrValue { value, .. } = field_of("results.render.save", "frames").kind else { panic!("frames") };
        assert!(matches!(value.kind, Kind::Tuple { labels: ["From", "To"], min: Some(0.0), whole: true, .. }), "{value:?}");
    }

    /// A1-11: persistent face, edge and vertex names are topology fields of their sibling body,
    /// which the form's Pick fills from the selection.
    #[test]
    fn persistent_names_are_topology_fields() {
        let geometry = field_of("model.set.create", "geometry");
        let Kind::Rows { fields, .. } = geometry.kind else { panic!("{geometry:?}") };
        let kinds: Vec<_> = fields
            .iter()
            .filter_map(|f| if let Kind::Topology { entity, body_key } = f.kind { Some((f.key, entity, body_key)) } else { None })
            .collect();
        assert_eq!(kinds, [("face", Side3::Face, "body"), ("edge", Side3::Edge, "body"), ("vertex", Side3::Vertex, "body")]);
        for (command, key) in [("mesh.seed.edge", "edges"), ("geometry.centre", "geometry"), ("mesh.hex.extrude", "source")] {
            let Kind::Rows { fields, .. } = field_of(command, key).kind else { panic!("{command}") };
            assert!(fields.iter().any(|f| matches!(f.kind, Kind::Topology { body_key: "body", .. })), "{command}");
        }
        assert!(matches!(field_of("geometry.face.absorb", "into").kind, Kind::Topology { entity: Side3::Face, .. }));
        assert!(matches!(field_of("mesh.planar", "face").kind, Kind::Topology { entity: Side3::Face, body_key: "body" }));
    }

    /// Unit overrides are one unit per quantity, every quantity listed by its name.
    #[test]
    fn unit_overrides_list_every_quantity() {
        let keys: Vec<&str> = UNIT_OVERRIDES.iter().map(|f| f.key).collect();
        let names: Vec<&str> = Quantity::ALL.iter().map(|q| q.name()).collect();
        assert_eq!(keys, names);
        let p = json!({"system": "mm-t-s-N-MPa", "overrides": {"energy": "J", "angle": "deg"}});
        assert!(problems(form_of("model.units"), &p).is_empty());
        let mut s = Session::default();
        let r = s.execute("model.units", &p).unwrap();
        assert_eq!(r["units"]["energy"], "J", "{r}");
    }

    /// A1-13: a picture of the viewport is saved from any workspace's View drop-down.
    #[test]
    fn image_form_types_its_size() {
        assert!(matches!(field_of("view.image.save", "size").kind, Kind::Tuple { min_len: 2, whole: true, .. }));
        assert!(matches!(field_of("view.image.save", "path").kind, Kind::Path { save: true }));
    }

    /// The rubbers of chains with a limit are made and edited by commands, keep their numbers, which have
    /// no units, when the display changes, and one out of range makes no material.
    #[test]
    fn rubbers_with_a_chain_limit_are_made_and_edited_by_commands() {
        use fieldcraft_model::Hyperelastic;
        let mut s = Session::default();
        let elastic = json!({"type": "isotropic", "young": "1 MPa", "poisson": 0.49});
        let give = |s: &mut Session, command: &str, name: &str, hyper: Value| {
            s.execute(command, &json!({"name": name, "elastic": elastic, "hyperelastic": hyper}))
        };
        give(&mut s, "model.material.create", "Rubber", json!({"type": "gent", "limit": 50})).unwrap();
        give(&mut s, "model.material.create", "Chain", json!({"type": "arruda_boyce", "locking_stretch": 2.5})).unwrap();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        assert_eq!(s.model.material("Rubber").unwrap().hyperelastic, Some(Hyperelastic::Gent { limit: 50.0 }));
        assert_eq!(s.model.material("Chain").unwrap().hyperelastic, Some(Hyperelastic::ArrudaBoyce { locking_stretch: 2.5 }));
        give(&mut s, "model.material.edit", "Rubber", json!({"type": "gent", "limit": 60})).unwrap();
        assert_eq!(s.model.material("Rubber").unwrap().hyperelastic, Some(Hyperelastic::Gent { limit: 60.0 }));
        for hyper in [
            json!({"type": "gent", "limit": 0}),
            json!({"type": "gent", "limit": -1}),
            json!({"type": "gent", "limit": 1e300}),
            json!({"type": "gent"}),
            json!({"type": "arruda_boyce", "locking_stretch": 1}),
            json!({"type": "arruda_boyce", "locking_stretch": "2.5 mm"}),
        ] {
            assert!(give(&mut s, "model.material.create", "Refused", hyper.clone()).is_err(), "{hyper}");
            assert!(s.model.material("Refused").is_none(), "{hyper}");
        }
    }

    /// A tissue is made and edited by commands: a stiffness typed in a unit is stored in Pa, and
    /// constants out of range or a zero fibre direction make no material.
    #[test]
    fn a_fibre_tissue_is_made_and_edited_by_commands() {
        use fieldcraft_model::Hyperelastic;
        let mut s = Session::default();
        let elastic = json!({"type": "isotropic", "young": "1 MPa", "poisson": 0.49});
        let artery = json!({"type": "holzapfel", "k1": "1 MPa", "k2": 10, "dispersion": 0.1, "fibre": [0, 1, 0], "second_fibre": [0, -1, 0]});
        s.execute("model.material.create", &json!({"name": "Artery", "elastic": elastic, "hyperelastic": artery})).unwrap();
        match s.model.material("Artery").unwrap().hyperelastic {
            Some(Hyperelastic::Holzapfel { k1, k2, dispersion, second_fibre, .. }) => {
                assert!((k1 - 1.0e6).abs() < 1e-6, "{k1}");
                assert!(k2 == 10.0 && dispersion == 0.1 && second_fibre == Some([0.0, -1.0, 0.0]));
            }
            other => panic!("{other:?}"),
        }
        // Edited: the second family goes, the stiffness is the new one.
        let edited = json!({"type": "holzapfel", "k1": "2 MPa", "k2": 10, "fibre": [0, 1, 0]});
        s.execute("model.material.edit", &json!({"name": "Artery", "elastic": elastic, "hyperelastic": edited})).unwrap();
        match s.model.material("Artery").unwrap().hyperelastic {
            Some(Hyperelastic::Holzapfel { k1, second_fibre, .. }) => assert!((k1 - 2.0e6).abs() < 1e-6 && second_fibre.is_none(), "{k1}"),
            other => panic!("{other:?}"),
        }
        let refused = [
            ("Loose", json!({"type": "holzapfel", "k1": "-1 MPa", "k2": 10, "fibre": [0, 1, 0]})),
            ("Nofibre", json!({"type": "holzapfel", "k1": "1 MPa", "k2": 10, "fibre": [0, 0, 0]})),
        ];
        for (name, hyper) in refused {
            assert!(s.execute("model.material.create", &json!({"name": name, "elastic": elastic, "hyperelastic": hyper})).is_err(), "{name}");
            assert!(s.model.material(name).is_none(), "{name}");
        }
    }

    /// The law of each material made with `base` and the changes of `accepted`, after checking that
    /// none of those in `refused` makes one.
    fn hyperelastics(base: &Value, accepted: &[(&str, Value)], refused: &[Value]) -> Vec<fieldcraft_model::Hyperelastic> {
        let mut s = Session::default();
        let mut make = |name: &str, change: &Value| {
            let mut hyper = base.clone();
            hyper.as_object_mut().unwrap().extend(change.as_object().unwrap().clone());
            let elastic = json!({"type": "isotropic", "young": "1 MPa", "poisson": 0.3});
            let made = s.execute("model.material.create", &json!({"name": name, "elastic": elastic, "hyperelastic": hyper}));
            (made, s.model.material(name).and_then(|m| m.hyperelastic))
        };
        for change in refused {
            let (made, kept) = make("Refused", change);
            assert!(made.is_err() && kept.is_none(), "{change}");
        }
        let all = accepted.iter().map(|(name, change)| {
            let (made, kept) = make(name, change);
            made.unwrap();
            kept.unwrap()
        });
        all.collect()
    }

    /// Fung's law is made by commands: its constant typed in a unit or in the display's is stored in
    /// Pa, the coupling may be left out, and one without axes or with a falling exponent is refused.
    #[test]
    fn a_fung_tissue_is_made_by_commands() {
        use fieldcraft_model::Hyperelastic;
        let base = json!({"type": "fung", "c": "27 kPa", "normal": [1, 0.4, 0.1], "shear": [5, 0, 0], "axis_1": [1, 0, 0], "axis_2": [0, 1, 0]});
        let typed = [("Typed", json!({})), ("Bare", json!({"c": 0.027}))];
        let refused = [
            json!({"c": "-27 kPa"}),
            json!({"c": "27 mm"}),
            json!({"c": null}),
            json!({"normal": [1, -0.1, 1]}),
            json!({"normal": [1, 1]}),
            json!({"coupling": [1e300, 0, 0]}),
            json!({"shear": [0, -1, 0]}),
            json!({"axis_2": [-2, 0, 0]}),
        ];
        for made in hyperelastics(&base, &typed, &refused) {
            let Hyperelastic::Fung { c, coupling, .. } = made else { panic!("{made:?}") };
            assert!((c - 27e3).abs() < 1e-6 && coupling == [0.0; 3], "{c} {coupling:?}");
        }
    }

    /// A gel is made by commands: its mixing stress typed in a unit or in the display's is stored in Pa,
    /// the solvent is the liquid when no potential is given, and one that would collapse is refused.
    #[test]
    fn a_gel_is_made_by_commands() {
        use fieldcraft_model::Hyperelastic;
        let base = json!({"type": "gel", "swelling": 2, "chi": 0.1, "mixing_stress": "137 MPa"});
        let typed = [("Typed", json!({})), ("Bare", json!({"mixing_stress": 137}))];
        let refused = [
            json!({"mixing_stress": 0}),
            json!({"mixing_stress": "137 mm"}),
            json!({"mixing_stress": null}),
            json!({"swelling": 1}),
            json!({"swelling": 1e300}),
            json!({"potential": 0.1}),
            json!({"swelling": 50, "chi": 2}),
        ];
        for made in hyperelastics(&base, &typed, &refused) {
            let Hyperelastic::Gel { swelling, chi, mixing_stress, potential } = made else { panic!("{made:?}") };
            assert!((mixing_stress - 137e6).abs() < 1e-3 && [swelling, chi, potential] == [2.0, 0.1, 0.0], "{made:?}");
        }
    }

    /// A foam is made by commands: a term's shear modulus typed in a unit or in the display's is stored
    /// in Pa, the other terms may be left out, and terms stiffer than the whole are refused.
    #[test]
    fn a_foam_is_made_by_commands() {
        use fieldcraft_model::{FoamTerm, Hyperelastic};
        let base = json!({"type": "foam", "exponent": 8, "second": {"shear": "100 kPa", "exponent": -2}});
        let typed = [("Typed", json!({})), ("Bare", json!({"second": {"shear": 0.1, "exponent": -2}}))];
        let refused = [
            json!({"exponent": 0}),
            json!({"exponent": 1e300}),
            json!({"exponent": null}),
            json!({"second": {"shear": "1 MPa", "exponent": -2}}),
            json!({"second": {"shear": "100 mm", "exponent": -2}}),
            json!({"second": {"shear": "100 kPa"}}),
            json!({"third": {"shear": -0.1, "exponent": 2}}),
        ];
        for made in hyperelastics(&base, &typed, &refused) {
            let Hyperelastic::Foam { exponent, second: Some(FoamTerm { shear, exponent: other }), third: None } = made else { panic!("{made:?}") };
            assert!((shear - 1e5).abs() < 1e-6 && [exponent, other] == [8.0, -2.0], "{made:?}");
        }
    }
}
