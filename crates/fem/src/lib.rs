//! Finite element kernels shared by FieldCraft's structural solvers.
//!
//! Pure functions over element geometry and material constants, with no solver loop and no
//! global state, so the implicit solver (`fieldcraft-solver`) and the explicit solver that follows
//! it use the same element technology:
//! - [`dof`]: degree-of-freedom kinds, what elements declare, and the global numbering
//!   ([`DofLayout`]) every solver assembles on;
//! - [`quadrature`]: Gauss–Legendre and tetrahedron rules;
//! - [`basis`]: the shape-function library of every family (lines, triangles, quadrilaterals,
//!   tetrahedra, wedges, pyramids, hexahedra) with first and second derivatives and their
//!   physical gradients, Hessians and Laplacians; [`jet`] is the automatic differentiation behind
//!   the second derivatives;
//! - [`shape`]: the hand-written first-order functions of tet4, tet10, wedge6, hex8, hex20 that
//!   the solid kernels evaluate;
//! - [`material`]: isotropic and orthotropic elasticity matrices, von Mises stress;
//! - [`constitutive`]: the material point of finite-strain analysis (Kirchhoff stress and
//!   spatial tangent from the deformation gradient, with history): St Venant–Kirchhoff,
//!   neo-Hookean and J2 plasticity;
//! - [`element`]: the element table, stiffness (full, reduced, incompatible modes), consistent
//!   and lumped mass, body forces, integration-point stresses and their extrapolation to nodes;
//! - [`finite`]: total Lagrangian solid and 2D elements (internal forces, the consistent tangent
//!   with its geometric part, mixed u–p at finite strain, Cauchy stress and logarithmic strain),
//!   and the same with small strain for inelastic materials;
//! - [`plane`]: 2D elements (plane stress, plane strain, axisymmetric) on tri3, tri6, quad4 and
//!   quad8, with two displacement components per node;
//! - [`twist`]: axisymmetric elements with twist (the hoop displacement as a third unknown per node, torsion of
//!   bodies of revolution);
//! - [`shell`]: flat MITC4 quadrilateral and MITC3 triangle shells with a drilling rotation, six
//!   degrees of freedom per node;
//! - [`beam`]: two-node Timoshenko and Euler–Bernoulli beams with profile section properties;
//! - [`beam3`]: the three-node Timoshenko beam, straight or curved, with assumed strains;
//! - [`pipe`]: pressure inside and around a pipe: Lamé's wall stresses and the loads on its beam;
//! - [`frame`]: local axes of shells and beams and the rotation of their matrices;
//! - [`face`]: consistent nodal forces of pressure on element faces;
//! - [`contact`]: contact geometry: the closest point of an element face to a point and the
//!   bucket grid of the global search;
//! - [`mortar`]: mortar segmentation of a secondary face against a main face and the integration
//!   points on the overlap, over [`dual`]'s automatic differentiation for the exact tangent;
//! - [`nedelec`]: Nédélec edge elements on tetrahedra (orders 1 and 2) for the electric field,
//!   their curl–curl and mass matrices (docs/rfc/0001-electromagnetics.md);
//! - [`fatigue`]: stress-life (S-N) fatigue at a material point: signed stress measures, rainflow
//!   counting, mean stress corrections, Palmgren–Miner damage;
//! - [`heat`]: heat conduction (conductivity, capacity, sources, surface flux and convection,
//!   heat flux); thermal strain loads and stresses are in [`element`];
//! - [`creeping`]: slow flow of generalised Newtonian fluids (viscous forces and their tangent,
//!   the pressure's coupling);
//! - [`polymer`]: a polymer's stress and its change along a flow, by the logarithm of its
//!   conformation tensor (Oldroyd-B, Giesekus, Phan-Thien–Tanner);
//! - [`magnetostatic`]: 2D magnetostatics (reluctivity, current, magnetization, \(\mathbf{B}=\nabla\times A_z\),
//!   Maxwell stress; docs/rfc/0004-magnetostatics.md);
//! - [`uniform`]: uniform-strain (one-point) hexahedron and tetrahedron kinematics, hourglass
//!   shape vectors and element frequency bounds for explicit dynamics;
//! - [`rotation`]: incrementally objective stress updates (Hughes–Winget Jaumann, Flanagan–Taylor
//!   Green–Naghdi);
//! - [`elastoplastic`]: J2 plasticity at a material point of implicit analysis, at finite strain
//!   (Simo's exponential map for isotropic hardening, Lagrangian logarithmic strain for
//!   kinematic hardening) and at small strain, with the
//!   consistent tangents, on the radial return of [`plasticity`];
//! - [`plasticity`]: J2 radial return with isotropic, kinematic and Johnson–Cook hardening,
//!   Johnson–Cook damage;
//! - [`truss`]: two- and three-node trusses (straight or curved), their stiffness, mass, body
//!   force and axial stress;
//! - [`transfer`]: locating points in a mesh's solid elements and interpolating nodal fields
//!   between non-matching meshes;
//! - [`dense`]: the small dense linear algebra inside an element.
//!
//! Conventions: element matrices are ordered node by node, each node's degrees of freedom in
//! [`DofKind`] order (three translations for solids, six for shells and beams; docs/manual/structural/elements.md); stress
//! and strain 6-vectors in the order xx, yy, zz, xy, xz, yz with engineering shear strains.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]
// Matrix kernels over fixed small dimensions read as the textbook formulas with index loops.
#![allow(clippy::needless_range_loop)]

pub mod axishell;
pub mod basis;
pub mod beam;
pub mod beam3;
pub mod constitutive;
pub mod contact;
pub mod creeping;
pub mod dense;
pub mod dof;
pub mod dual;
pub mod elastoplastic;
pub mod element;
pub mod face;
pub mod fatigue;
pub mod finite;
pub mod frame;
pub mod heat;
pub mod hybrid;
pub mod jet;
pub mod locate;
pub mod magnetostatic;
pub mod material;
pub mod mortar;
pub mod nedelec;
pub mod pipe;
pub mod plane;
pub mod plasticity;
pub mod pml;
pub mod polymer;
pub mod quadrature;
pub mod rotation;
pub mod shape;
pub mod shell;
pub mod surface_load;
pub mod transfer;
pub mod truss;
pub mod twist;
pub mod uniform;

pub use basis::Basis;
pub use dof::{DofKind, DofLayout, DofSet, ElementDofs};
pub use element::{ELEMENT_TYPES, ElementType, Family, Formulation, PointStress, Solid, ThermalStrain, element_type};
pub use material::{Elasticity, elasticity, principal, von_mises};

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum Error {
    #[error("invalid input: {0}")]
    Invalid(String),
    #[error("not supported yet: {0}")]
    NotSupported(String),
    /// An element's geometry is inverted or collapsed.
    #[error("{0}")]
    Degenerate(String),
    /// A matrix that must be positive definite is not.
    #[error("{0}")]
    Singular(String),
}

pub type Result<T> = std::result::Result<T, Error>;

#[cfg(test)]
mod tests;
