//! From the resolved model to the discrete system: the solid, 2D and truss elements with their
//! materials and formulations, point masses, springs and dashpots ([`crate::discrete`]), the
//! reference points couplings or discrete elements use, the degrees of freedom, prescribed values and the
//! load vector of a step.
//!
//! Degrees of freedom ([`DofLayout`]): the kinds each mesh node's elements declare (three
//! translations for solids, six for shells and beams, Ux and Uy for 2D elements (and Uz, the hoop
//! displacement, with twist), Ux, Uy and Rz for the beams of a 2D model), nodes by label, then six
//! per coupled reference point (points by
//! name): translations along X, Y, Z and rotations about them. A generalized plane strain
//! section's reference point is one of them, its Uz, Rx and Ry the bounding planes' relative
//! motion (`fieldcraft_fem::plane`).

use fieldcraft_fem::axishell::AxiShell;
use fieldcraft_fem::beam::{Beam, BeamSection};
use fieldcraft_fem::beam3::Beam3;
use fieldcraft_fem::constitutive::MaterialModel;
use fieldcraft_fem::dense::Matrix;
use fieldcraft_fem::element::{Formulation, Solid, ThermalStrain};
use fieldcraft_fem::finite::{Kinematics, Temperature};
use fieldcraft_fem::pipe::PipePressure;
use fieldcraft_fem::plane::{GENERALIZED_KINDS, Plane, Theory};
use fieldcraft_fem::plasticity::J2;
use fieldcraft_fem::shell::{Shell, ShellSection};
use fieldcraft_fem::truss::{Truss, young_modulus};
use fieldcraft_fem::twist::Twisted;
use fieldcraft_fem::{DofKind, DofLayout, DofSet, Elasticity, ElementDofs, PointStress, elasticity, face, plane};
use fieldcraft_model::nodal::edge_pressure;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use fieldcraft_model::{
    BoundaryCondition, Elastic, ElementKind, Hyperelastic, Integration, Load, Model, Resolved, SectionKind, Step, Target, centrifugal_acceleration,
    step_temperatures,
};

use crate::analysis::MassKind;
use crate::{Error, Result};

/// An element ready for the kernels: a solid, or a 2D element (`theory`).
#[derive(Debug, Clone)]
pub struct Elem {
    pub label: u32,
    pub kind: ElementKind,
    /// Indices into [`Mesh::labels`].
    pub nodes: Vec<usize>,
    pub xyz: Vec<[f64; 3]>,
    pub formulation: Formulation,
    pub d: Elasticity,
    pub density: Option<f64>,
    /// The 2D theory of an element of a 2D section; `None` for solids.
    pub theory: Option<Theory>,
    /// An axisymmetric element with twist: its nodes carry the hoop displacement too.
    pub twist: bool,
    /// The layout slot of a generalized plane strain element's reference point, whose
    /// [`GENERALIZED_KINDS`] follow the nodes' unknowns in the element's matrices.
    pub reference: Option<usize>,
    /// The expansion coefficients along X, Y, Z and the reference temperature, when the
    /// material expands.
    pub expansion: Option<([f64; 3], f64)>,
    /// The large-strain option of the element's material (nonlinear steps).
    pub hyperelastic: Option<Hyperelastic>,
    /// The element's material's plasticity (nonlinear steps), shared by the elements of a
    /// section.
    pub plastic: Option<Arc<J2>>,
}

/// An element's kernel: a solid, a 2D element, or an axisymmetric element with twist.
#[derive(Debug, Clone, Copy)]
pub enum Kernel<'a> {
    Solid(Solid<'a>),
    Plane(Plane<'a>),
    Twist(Twisted<'a>),
}

impl Kernel<'_> {
    /// The element's unknowns, in the order of its matrices.
    pub fn dofs(&self) -> ElementDofs {
        match self {
            Kernel::Solid(s) => s.dofs(),
            Kernel::Plane(p) => p.dofs(),
            Kernel::Twist(t) => t.dofs(),
        }
    }

    pub fn stiffness(&self, d: &Elasticity) -> fieldcraft_fem::Result<fieldcraft_fem::dense::Matrix> {
        match self {
            Kernel::Solid(s) => s.stiffness(d),
            Kernel::Plane(p) => p.stiffness(d),
            Kernel::Twist(t) => t.stiffness(d),
        }
    }

    pub fn mass(&self, density: f64) -> fieldcraft_fem::Result<fieldcraft_fem::dense::Matrix> {
        match self {
            Kernel::Solid(s) => s.mass(density),
            Kernel::Plane(p) => p.mass(density),
            Kernel::Twist(t) => t.plane().mass(density),
        }
    }

    pub fn lumped_mass(&self, density: f64) -> fieldcraft_fem::Result<Vec<f64>> {
        match self {
            Kernel::Solid(s) => s.lumped_mass(density),
            Kernel::Plane(p) => p.lumped_mass(density),
            Kernel::Twist(t) => t.plane().lumped_mass(density),
        }
    }

    /// Consistent nodal forces of a uniform force per volume, as 3-vectors (Z zero for 2D, and
    /// for twist: the model refuses a body force along the hoop).
    pub fn body_force(&self, b: [f64; 3]) -> fieldcraft_fem::Result<Vec<[f64; 3]>> {
        match self {
            Kernel::Solid(s) => s.body_force(b),
            Kernel::Plane(p) => Ok(p.body_force_field(|_| b)?.into_iter().map(|v| [v[0], v[1], 0.0]).collect()),
            Kernel::Twist(t) => Ok(t.plane().body_force_field(|_| b)?.into_iter().map(|v| [v[0], v[1], 0.0]).collect()),
        }
    }

    /// Consistent nodal forces of a force per volume b(x), as 3-vectors (Z zero for 2D).
    pub fn body_force_field(&self, b: impl Fn([f64; 3]) -> [f64; 3]) -> fieldcraft_fem::Result<Vec<[f64; 3]>> {
        match self {
            Kernel::Solid(s) => s.body_force_field(b),
            Kernel::Plane(p) => Ok(p.body_force_field(b)?.into_iter().map(|v| [v[0], v[1], 0.0]).collect()),
            Kernel::Twist(t) => Ok(t.plane().body_force_field(b)?.into_iter().map(|v| [v[0], v[1], 0.0]).collect()),
        }
    }

    /// Integration-point stresses for nodal displacements given as 3-vectors, with a thermal
    /// strain when given.
    pub fn stresses_with(&self, d: &Elasticity, u: &[[f64; 3]], thermal: Option<&ThermalStrain>) -> fieldcraft_fem::Result<Vec<PointStress>> {
        match self {
            Kernel::Solid(s) => s.stresses_with(d, u, thermal),
            Kernel::Plane(p) => p.stresses_with(d, &u.iter().map(|v| [v[0], v[1]]).collect::<Vec<_>>(), thermal),
            Kernel::Twist(t) => t.stresses_with(d, u, thermal),
        }
    }

    /// Integration-point stresses as [`Self::stresses_with`], from an initial stress given at
    /// the nodes when there is one (solid elements only so far), and with a generalized plane
    /// strain element's reference motion (w, θx, θy) in `reference` (empty for the others).
    pub fn stresses_from(
        &self,
        d: &Elasticity,
        u: &[[f64; 3]],
        reference: &[f64],
        thermal: Option<&ThermalStrain>,
        initial: Option<&[[f64; 6]]>,
    ) -> fieldcraft_fem::Result<Vec<PointStress>> {
        match (self, initial) {
            (Kernel::Plane(p), None) => p.stresses_with_reference(d, &u.iter().map(|v| [v[0], v[1]]).collect::<Vec<_>>(), reference, thermal),
            (Kernel::Solid(s), _) => s.stresses_from(d, u, thermal, initial),
            (Kernel::Twist(_), None) => self.stresses_with(d, u, thermal),
            (Kernel::Plane(_) | Kernel::Twist(_), Some(_)) => Err(fieldcraft_fem::Error::NotSupported("an initial stress in 2D elements".into())),
        }
    }

    /// The equivalent nodal forces of an initial stress given at the nodes, as 3-vectors.
    pub fn initial_stress_load(&self, d: &Elasticity, initial: &[[f64; 6]]) -> fieldcraft_fem::Result<Vec<[f64; 3]>> {
        match self {
            Kernel::Solid(s) => s.initial_stress_load(d, initial),
            Kernel::Plane(_) | Kernel::Twist(_) => Err(fieldcraft_fem::Error::NotSupported("an initial stress in 2D elements".into())),
        }
    }

    /// The equivalent nodal forces of a thermal strain, as 3-vectors (Z zero for 2D, and the
    /// hoop component is zero for twist: an expansion has no shear), and a generalized plane
    /// strain element's forces on its reference point's (w, θx, θy) (empty for the others).
    pub fn thermal_load(&self, d: &Elasticity, thermal: &ThermalStrain) -> fieldcraft_fem::Result<(Vec<[f64; 3]>, Vec<f64>)> {
        let in_plane = |(nodes, reference): (Vec<[f64; 2]>, Vec<f64>)| (nodes.into_iter().map(|v| [v[0], v[1], 0.0]).collect(), reference);
        match self {
            Kernel::Solid(s) => Ok((s.thermal_load(d, thermal)?, Vec::new())),
            Kernel::Plane(p) => p.thermal_load(d, thermal).map(in_plane),
            Kernel::Twist(t) => t.plane().thermal_load(d, thermal).map(in_plane),
        }
    }

    /// Nonlinear internal forces and tangent ([`fieldcraft_fem::finite`]) for the element's
    /// displacements `u` (its degrees of freedom in order: 3 per node, or 2 for 2D elements),
    /// total Lagrangian or with small strain. `reference` is a generalized plane strain
    /// element's (w, θx, θy), empty for the others.
    #[allow(clippy::too_many_arguments)]
    pub fn nonlinear(
        &self,
        m: &MaterialModel,
        u: &[f64],
        reference: &[f64],
        kin: Kinematics,
        thermal: Option<&Temperature>,
        committed: &[f64],
        updated: &mut [f64],
        tangent: bool,
    ) -> fieldcraft_fem::Result<fieldcraft_fem::finite::Finite> {
        match self {
            Kernel::Solid(s) if reference.is_empty() => s.nonlinear(m, u.as_chunks::<3>().0, kin, thermal, committed, updated, tangent),
            Kernel::Solid(_) => Err(fieldcraft_fem::Error::Invalid("reference node unknowns on a solid element".into())),
            Kernel::Plane(p) => p.nonlinear_with_reference(m, u.as_chunks::<2>().0, reference, kin, thermal, committed, updated, tangent),
            Kernel::Twist(_) => Err(twist_unsupported()),
        }
    }

    /// The length of the element's history in a nonlinear step: the material's per
    /// integration point, then the incompatible modes.
    pub fn nonlinear_history_len(&self, m: &MaterialModel) -> usize {
        match self {
            Kernel::Solid(s) => s.nonlinear_history_len(m),
            Kernel::Plane(p) => p.nonlinear_history_len(m),
            Kernel::Twist(t) => t.plane().nonlinear_history_len(m),
        }
    }

    /// The integration points' part of a nonlinear history (the incompatible modes follow it).
    pub fn points_history<'h>(&self, m: &MaterialModel, history: &'h [f64]) -> &'h [f64] {
        history.get(..self.rule().points().len() * m.history_len()).unwrap_or_default()
    }

    /// Cauchy stress and strain (logarithmic at finite strain) at the integration points, as
    /// [`Self::nonlinear`].
    pub fn nonlinear_stresses(
        &self,
        m: &MaterialModel,
        u: &[f64],
        reference: &[f64],
        kin: Kinematics,
        thermal: Option<&Temperature>,
        committed: &[f64],
    ) -> fieldcraft_fem::Result<Vec<PointStress>> {
        match self {
            Kernel::Solid(s) if reference.is_empty() => s.nonlinear_stresses(m, u.as_chunks::<3>().0, kin, thermal, committed),
            Kernel::Solid(_) => Err(fieldcraft_fem::Error::Invalid("reference node unknowns on a solid element".into())),
            Kernel::Plane(p) => p.nonlinear_stresses_with_reference(m, u.as_chunks::<2>().0, reference, kin, thermal, committed),
            Kernel::Twist(_) => Err(twist_unsupported()),
        }
    }

    /// The initial-stress stiffness of stresses at the stiffness points.
    pub fn geometric_stiffness(&self, stress: &[[f64; 6]]) -> fieldcraft_fem::Result<fieldcraft_fem::dense::Matrix> {
        match self {
            Kernel::Solid(s) => s.geometric_stiffness(stress),
            Kernel::Plane(p) => p.geometric_stiffness(stress),
            Kernel::Twist(_) => Err(twist_unsupported()),
        }
    }

    pub fn rule(&self) -> fieldcraft_fem::quadrature::Rule {
        match self {
            Kernel::Solid(s) => s.rule(),
            Kernel::Plane(p) => p.rule(),
            Kernel::Twist(t) => t.plane().rule(),
        }
    }

    pub fn ty(&self) -> &'static fieldcraft_fem::ElementType {
        match self {
            Kernel::Solid(s) => s.ty,
            Kernel::Plane(p) => p.ty,
            Kernel::Twist(t) => t.plane().ty,
        }
    }
}

/// The refusal of twist in the steps that have no formulation for it yet.
fn twist_unsupported() -> fieldcraft_fem::Error {
    fieldcraft_fem::Error::NotSupported("axisymmetric elements with twist in nonlinear and buckling steps".into())
}

/// The 2D theory of a section (`None` for the other kinds), with its reference point's position
/// in generalized plane strain.
fn section_theory(model: &Model, name: &str, section: &fieldcraft_model::Section) -> Result<Option<Theory>> {
    // The model refuses a generalized plane strain section without its reference point.
    let reference = match &section.reference_point {
        Some(point) => {
            let p = model.reference_point(point).ok_or_else(|| Error::Invalid(format!("section `{name}`: reference point `{point}` is missing")))?;
            [p.xyz[0], p.xyz[1]]
        }
        None => [0.0; 2],
    };
    Ok(Theory::from_section(&section.kind, reference))
}

impl Elem {
    /// The layout slots of the element's matrices: its nodes, then its reference point.
    pub fn slots(&self) -> std::borrow::Cow<'_, [usize]> {
        match self.reference {
            Some(r) => std::borrow::Cow::Owned(self.nodes.iter().copied().chain([r]).collect()),
            None => std::borrow::Cow::Borrowed(&self.nodes),
        }
    }

    /// The global unknowns of the element's matrices: `kinds` at every node, then its
    /// reference point's [`GENERALIZED_KINDS`].
    pub fn dofs(&self, layout: &DofLayout, kinds: DofSet) -> Result<Vec<usize>> {
        let mut dofs =
            layout.element_dofs(&self.nodes, kinds).ok_or_else(|| Error::Internal(format!("element {} degrees of freedom", self.label)))?;
        dofs.extend(self.reference_dofs(layout)?.into_iter().flatten());
        Ok(dofs)
    }

    /// The global unknowns of the element's reference point ([`GENERALIZED_KINDS`]), if it has
    /// one.
    pub fn reference_dofs(&self, layout: &DofLayout) -> Result<Option<[usize; 3]>> {
        let Some(r) = self.reference else { return Ok(None) };
        let dof = |k| layout.dof(r, k).ok_or_else(|| Error::Internal(format!("element {} reference point unknowns", self.label)));
        Ok(Some([dof(GENERALIZED_KINDS[0])?, dof(GENERALIZED_KINDS[1])?, dof(GENERALIZED_KINDS[2])?]))
    }

    /// The element's reference point motion (w, θx, θy) in the full vector `u` (empty without
    /// one).
    pub fn reference_motion(&self, layout: &DofLayout, u: &[f64]) -> Result<Vec<f64>> {
        Ok(self.reference_dofs(layout)?.into_iter().flatten().map(|d| u.get(d).copied().unwrap_or(0.0)).collect())
    }

    pub fn kernel(&self) -> Result<Kernel<'_>> {
        let k = match self.theory {
            None => Solid::new(self.kind, &self.xyz, self.formulation).map(Kernel::Solid),
            Some(t) if self.twist => Plane::new(self.kind, &self.xyz, self.formulation, t).and_then(Twisted::new).map(Kernel::Twist),
            Some(t) => Plane::new(self.kind, &self.xyz, self.formulation, t).map(Kernel::Plane),
        };
        k.map_err(|e| Error::element(self.label, e))
    }

    /// The element's thermal strain in a temperature field, measured from the nodes' initial
    /// temperatures (`initial`, by node; the material's reference temperature where it has
    /// none); a node the field leaves out stays where it started. `None` when the material does
    /// not expand or nothing changes.
    pub fn thermal_strain(&self, field: &[Option<f64>], initial: &[Option<f64>]) -> Option<ThermalStrain> {
        thermal_strain(self.expansion, &self.nodes, field, initial)
    }

    /// The initial stress at the element's nodes (zero where a node has none); `None` when no
    /// node of it has one.
    pub fn initial_stress(&self, initial: &[Option<[f64; 6]>]) -> Option<Vec<[f64; 6]>> {
        if !self.nodes.iter().any(|n| initial.get(*n).is_some_and(Option::is_some)) {
            return None;
        }
        Some(self.nodes.iter().map(|n| initial.get(*n).copied().flatten().unwrap_or_default()).collect())
    }
}

/// A truss element (rod2, rod3) ready for the kernel.
#[derive(Debug, Clone)]
pub struct Bar {
    pub label: u32,
    pub kind: ElementKind,
    /// Indices into [`Mesh::labels`] (layout slots).
    pub nodes: Vec<usize>,
    pub xyz: Vec<[f64; 3]>,
    pub young: f64,
    pub area: f64,
    pub density: Option<f64>,
    /// The expansion coefficients along X, Y, Z and the reference temperature, when the
    /// material expands.
    pub expansion: Option<([f64; 3], f64)>,
}

impl Bar {
    pub fn truss(&self) -> Result<Truss<'_>> {
        Truss::new(self.kind, &self.xyz).map_err(|e| Error::element(self.label, e))
    }

    /// The member's thermal strain in a temperature field, as for [`Elem::thermal_strain`].
    pub fn thermal_strain(&self, field: &[Option<f64>], initial: &[Option<f64>]) -> Option<ThermalStrain> {
        thermal_strain(self.expansion, &self.nodes, field, initial)
    }
}

/// The thermal strain of an element of nodes `nodes` in a temperature field, measured from the
/// nodes' initial temperatures (the reference temperature where `initial` has none; nodes the
/// field leaves out stay where they started); `None` when the material does not expand or
/// nothing changes.
fn thermal_strain(expansion: Option<([f64; 3], f64)>, nodes: &[usize], field: &[Option<f64>], initial: &[Option<f64>]) -> Option<ThermalStrain> {
    let (alpha, reference) = expansion?;
    let start = |n: usize| initial.get(n).copied().flatten().unwrap_or(reference);
    let delta: Vec<f64> = nodes.iter().map(|n| field.get(*n).copied().flatten().map_or(0.0, |t| t - start(*n))).collect();
    delta.iter().any(|d| *d != 0.0).then_some(ThermalStrain { alpha, delta })
}

/// A solid or 2D element of a section, by model labels, before the mesh numbers its nodes.
struct SolidEntry {
    label: u32,
    kind: ElementKind,
    nodes: Vec<u32>,
    formulation: Formulation,
    d: Elasticity,
    density: Option<f64>,
    theory: Option<Theory>,
    twist: bool,
    /// The generalized plane strain reference point's name.
    reference: Option<String>,
    dofs: ElementDofs,
    expansion: Option<([f64; 3], f64)>,
    hyperelastic: Option<Hyperelastic>,
    plastic: Option<Arc<J2>>,
}

/// What a shell or beam element is made of.
#[derive(Debug, Clone, Copy)]
pub enum Section {
    Shell(ShellSection),
    Beam {
        section: BeamSection,
        orientation: [f64; 3],
    },
    /// The meridian of an axisymmetric shell ([`AxiShell`]), its mid-surface at the nodes.
    AxiShell(ShellSection),
}

/// A shell or beam element ready for its kernel: six degrees of freedom per node.
#[derive(Debug, Clone)]
pub struct Structural {
    pub label: u32,
    pub kind: ElementKind,
    /// Indices into [`Mesh::labels`] (layout slots).
    pub nodes: Vec<usize>,
    pub xyz: Vec<[f64; 3]>,
    pub density: Option<f64>,
    pub section: Section,
}

/// The kernel of a shell or beam element.
#[derive(Debug, Clone)]
pub enum StructuralKernel {
    Shell(Shell),
    Beam(Beam),
    AxiShell(AxiShell),
    /// Boxed: its geometry at five points outweighs the other kernels.
    Beam3(Box<Beam3>),
}

impl Structural {
    pub fn kernel(&self) -> Result<StructuralKernel> {
        let k = match self.section {
            Section::Shell(s) => Shell::new(self.kind, &self.xyz, s).map(StructuralKernel::Shell),
            Section::Beam { section, orientation } if self.kind == ElementKind::Beam3 => {
                Beam3::new(&self.xyz, orientation, section).map(|b| StructuralKernel::Beam3(Box::new(b)))
            }
            Section::Beam { section, orientation } => Beam::new(&self.xyz, orientation, section).map(StructuralKernel::Beam),
            Section::AxiShell(s) => AxiShell::new(&self.xyz, s).map(StructuralKernel::AxiShell),
        };
        k.map_err(|e| Error::element(self.label, e))
    }
}

impl StructuralKernel {
    pub fn stiffness(&self) -> fieldcraft_fem::Result<Matrix> {
        match self {
            StructuralKernel::Shell(s) => s.stiffness(),
            StructuralKernel::Beam(b) => Ok(b.stiffness()),
            StructuralKernel::AxiShell(a) => a.stiffness(),
            StructuralKernel::Beam3(b) => Ok(b.stiffness()),
        }
    }

    /// The consistent or lumped mass over every element degree of freedom.
    pub fn mass(&self, density: f64, kind: MassKind) -> fieldcraft_fem::Result<Matrix> {
        Ok(match (self, kind) {
            (StructuralKernel::Shell(s), MassKind::Consistent) => s.mass(density)?,
            (StructuralKernel::Shell(s), MassKind::Lumped) => diagonal(&s.lumped_mass(density)?),
            (StructuralKernel::Beam(b), MassKind::Consistent) => b.mass(density),
            (StructuralKernel::Beam(b), MassKind::Lumped) => b.lumped_mass(density),
            (StructuralKernel::AxiShell(a), MassKind::Consistent) => a.mass(density)?,
            (StructuralKernel::AxiShell(a), MassKind::Lumped) => diagonal(&a.lumped_mass(density)?),
            (StructuralKernel::Beam3(b), MassKind::Consistent) => b.mass(density),
            (StructuralKernel::Beam3(b), MassKind::Lumped) => b.lumped_mass(density)?,
        })
    }

    /// Consistent nodal forces and moments of a uniform force per volume, six per node.
    pub fn body_force(&self, b: [f64; 3]) -> fieldcraft_fem::Result<Vec<f64>> {
        match self {
            StructuralKernel::Shell(s) => s.body_force(b),
            StructuralKernel::Beam(beam) => Ok(beam.body_force(b)),
            StructuralKernel::AxiShell(a) => a.body_force(b),
            StructuralKernel::Beam3(beam) => Ok(beam.body_force(b)),
        }
    }
}

/// The matrix with `values` on its diagonal.
fn diagonal(values: &[f64]) -> Matrix {
    let mut m = Matrix::zeros(values.len());
    for (i, v) in values.iter().enumerate() {
        m.add(i, i, *v);
    }
    m
}

/// The 2D theory a section puts its model in: its own for 2D continua, axisymmetric for the
/// meridians of axisymmetric shells.
fn model_theory(model: &Model, name: &str, section: &fieldcraft_model::Section) -> Result<Option<Theory>> {
    match section.kind {
        SectionKind::AxisymmetricShell { .. } => Ok(Some(Theory::Axisymmetric)),
        _ => section_theory(model, name, section),
    }
}

/// The translations of a model's nodes: X and Y in a 2D model, else X, Y and Z (in an
/// axisymmetric model with twist Z is the hoop one). Trusses and translational discrete elements
/// declare these.
pub fn translation_kinds(planar: bool, twist: bool) -> DofSet {
    if planar && !twist { DofSet::PLANE } else { DofSet::TRANSLATIONS }
}

/// The rotations a discrete element can act on: all three, or the one about Z in a 2D model.
pub fn rotation_kinds(planar: bool) -> DofSet {
    if planar { DofSet::of(&[DofKind::Rz]) } else { DofSet::ROTATIONS }
}

/// The unknowns a shell or beam node carries: three translations and three rotations, or Ux, Uy
/// and Rz in a 2D model (a beam in the XY plane whose profile has Z as a principal axis: its
/// in-plane block is the plane frame element, and nothing couples it to Uz, Rx and Ry).
pub fn structural_kinds(planar: bool) -> DofSet {
    if planar { DofSet::PLANE_FRAME } else { DofSet::STRUCTURAL }
}

/// Keep the rows and columns of a matrix over three translations per node (node by node) that
/// `kinds` has: the in-plane block of a truss in a 2D model, or the matrix itself.
pub fn translation_block(data: &[f64], nodes: usize, kinds: DofSet) -> Vec<f64> {
    kind_block(data, nodes, DofSet::TRANSLATIONS, kinds)
}

/// Whether each kind of `of`, in order, is in `keep`.
fn kept(of: DofSet, keep: DofSet) -> Vec<bool> {
    of.iter().map(|k| keep.contains(k)).collect()
}

/// Keep the rows and columns of an element matrix over the kinds `of` per node (node by node)
/// that `keep` has: the in-plane block of a truss or beam in a 2D model, or the matrix itself.
pub fn kind_block(data: &[f64], nodes: usize, of: DofSet, keep: DofSet) -> Vec<f64> {
    if keep == of {
        return data.to_vec();
    }
    let mask = kept(of, keep);
    let width = mask.len() * nodes;
    let rows: Vec<usize> = mask.iter().cycle().take(width).enumerate().filter(|(_, k)| **k).map(|(i, _)| i).collect();
    rows.iter().flat_map(|i| rows.iter().map(move |j| data.get(i * width + j).copied().unwrap_or(0.0))).collect()
}

/// The entries of an element vector over the kinds `of` per node that `keep` has.
pub fn kind_entries(data: &[f64], of: DofSet, keep: DofSet) -> Vec<f64> {
    let mask = kept(of, keep);
    data.iter().zip(mask.iter().cycle()).filter(|(_, k)| **k).map(|(v, _)| *v).collect()
}

/// An element vector over the kinds `keep` per node spread over the kinds `of` per node, zero at
/// the kinds `keep` lacks (the out-of-plane motion of a beam in a 2D model).
pub fn kind_spread(data: &[f64], nodes: usize, of: DofSet, keep: DofSet) -> Vec<f64> {
    let mask = kept(of, keep);
    let mut values = data.iter();
    mask.iter().cycle().take(mask.len() * nodes).map(|k| if *k { values.next().copied().unwrap_or(0.0) } else { 0.0 }).collect()
}

/// A reference point some coupling ties to the mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    pub name: String,
    pub label: u32,
    pub xyz: [f64; 3],
}

/// The analysed mesh: the nodes that carry degrees of freedom (those of the solid elements),
/// sorted by label, the elements sorted by label, the coupled reference points by name, and the
/// numbering of their degrees of freedom (mesh node `n` is layout slot `n`, reference point `k`
/// is [`DofLayout::point_slot`]`(k)`).
#[derive(Debug, Clone)]
pub struct Mesh {
    pub labels: Vec<u32>,
    pub xyz: Vec<[f64; 3]>,
    pub elements: Vec<Elem>,
    pub points: Vec<Point>,
    pub layout: DofLayout,
    /// The 2D theory when this is a 2D model (a model is 2D as a whole).
    pub theory: Option<Theory>,
    /// Whether the axisymmetric elements carry twist (the hoop displacement on `Uz`).
    pub twist: bool,
    pub trusses: Vec<Bar>,
    /// Shells and beams, by label.
    pub structural: Vec<Structural>,
    /// What the solver changed or ignored in the model's sections.
    pub warnings: Vec<String>,
    /// Point masses, springs and dashpots ([`crate::discrete`]).
    pub discrete: crate::discrete::Discrete,
    /// The generalized plane strain reference points' unknowns ([`GENERALIZED_KINDS`]).
    pub generalized: Vec<usize>,
    /// The model's largest coordinate magnitude ([`fieldcraft_model::Model::coordinate_scale`]),
    /// the scale coincidence of endpoints is judged against.
    pub coordinate_scale: f64,
}

impl Mesh {
    pub fn node(&self, label: u32) -> Option<usize> {
        self.labels.binary_search(&label).ok()
    }

    pub fn truss(&self, label: u32) -> Option<&Bar> {
        self.trusses.binary_search_by_key(&label, |e| e.label).ok().and_then(|i| self.trusses.get(i))
    }

    /// The index of a shell or beam element in [`Self::structural`].
    pub fn structural_index(&self, label: u32) -> Option<usize> {
        self.structural.binary_search_by_key(&label, |e| e.label).ok()
    }

    /// The kinds trusses and translational discrete elements carry at their nodes
    /// ([`translation_kinds`]).
    pub fn translation_kinds(&self) -> DofSet {
        translation_kinds(self.theory.is_some(), self.twist)
    }

    /// The rotations discrete elements act on (see [`rotation_kinds`]).
    pub fn rotation_kinds(&self) -> DofSet {
        rotation_kinds(self.theory.is_some())
    }

    /// The kinds shell and beam nodes carry ([`structural_kinds`]).
    pub fn structural_kinds(&self) -> DofSet {
        structural_kinds(self.theory.is_some())
    }

    pub fn element(&self, label: u32) -> Option<&Elem> {
        self.elements.binary_search_by_key(&label, |e| e.label).ok().and_then(|i| self.elements.get(i))
    }

    pub fn point(&self, name: &str) -> Option<usize> {
        self.points.binary_search_by(|p| p.name.as_str().cmp(name)).ok()
    }

    /// The degrees of freedom of the mesh nodes; the reference points' follow them.
    pub fn mesh_dofs(&self) -> usize {
        self.layout.node_dofs()
    }

    /// Every degree of freedom.
    pub fn dofs(&self) -> usize {
        self.layout.dofs()
    }

    /// The degree of freedom of `kind` at layout slot `slot` (a mesh node or reference point).
    pub fn dof(&self, slot: usize, kind: DofKind) -> Result<usize> {
        self.layout.dof(slot, kind).ok_or_else(|| Error::Internal(format!("slot {slot} has no {kind:?} degree of freedom")))
    }

    /// The kind of a degree of freedom.
    pub fn kind(&self, dof: usize) -> Option<DofKind> {
        self.layout.locate(dof).map(|(_, kind)| kind)
    }

    /// What a degree of freedom is, in the user's terms.
    pub fn describe_dof(&self, dof: usize) -> String {
        let Some((slot, kind)) = self.layout.locate(dof) else { return format!("degree of freedom {dof}") };
        match self.labels.get(slot) {
            Some(label) => format!("node {label} in {}", kind.describe()),
            None => {
                let name = self.points.get(slot - self.labels.len()).map_or("?", |p| p.name.as_str());
                format!("reference point `{name}` in {}", kind.describe())
            }
        }
    }

    /// Build it from the model and its resolved view, refusing what the solver cannot represent.
    pub fn new(model: &Model, resolved: &Resolved, max_dofs: usize) -> Result<Mesh> {
        let mut elements = Vec::new();
        let mut trusses = Vec::new();
        let mut structural = Vec::new();
        let mut warnings = Vec::new();
        // A model is 2D as a whole (the model check refuses a mix).
        let planar = model.sections().iter().map(|(name, s)| model_theory(model, name, s)).find_map(Result::transpose).transpose()?;
        if matches!(planar, Some(Theory::Axisymmetric))
            && let Some(what) = model
                .sections()
                .values()
                .find_map(|s| match s.kind {
                    SectionKind::Rod { .. } => Some("trusses"),
                    SectionKind::Beam { .. } => Some("beams"),
                    _ => None,
                })
                .or_else(|| {
                    (!model.masses().is_empty() || !model.springs().is_empty() || !model.connectors().is_empty())
                        .then_some("point masses, springs, dashpots and connectors")
                })
        {
            return Err(Error::NotSupported(format!("{what} in axisymmetric models")));
        }
        for (name, section) in model.sections() {
            let theory = section_theory(model, name, section)?;
            let rod = match section.kind {
                SectionKind::Rod { area } => Some(area),
                _ => None,
            };
            let shell = matches!(section.kind, SectionKind::Shell { .. });
            // A beam joins a 2D model like a truss, with the rotation about Z at its nodes.
            let beam = matches!(section.kind, SectionKind::Beam { .. });
            if shell && planar.is_some() {
                return Err(Error::NotSupported(format!("{} sections in 2D models (section `{name}`)", section.kind.name())));
            }
            if section.kind.extent().is_some() != planar.is_some() && rod.is_none() && !beam {
                return Err(Error::NotSupported("2D and solid sections in one model".into()));
            }
            let material = model
                .material(&section.material)
                .ok_or_else(|| Error::Invalid(format!("section `{name}`: material `{}` is missing", section.material)))?;
            let elastic =
                material.elastic.as_ref().ok_or_else(|| Error::Invalid(format!("material `{}` has no elastic constants", section.material)))?;
            if section.formulation.hybrid && !matches!(elastic, Elastic::Isotropic { .. }) {
                return Err(Error::NotSupported(format!(
                    "hybrid elements of the orthotropic material `{}` (section `{name}`): the pressure split needs isotropic elasticity",
                    section.material
                )));
            }
            let set = resolved.sets.get(&section.set).ok_or_else(|| Error::Invalid(format!("set `{}` is not resolved", section.set)))?;
            let bad = |e: fieldcraft_fem::Error| match e {
                fieldcraft_fem::Error::NotSupported(m) => Error::NotSupported(format!("section `{name}`: {m}")),
                e => Error::Invalid(format!("section `{name}`, material `{}`: {e}", section.material)),
            };
            let shared = match &section.kind {
                SectionKind::Shell { thickness, offset, .. } => {
                    if section.formulation.integration == Integration::Reduced {
                        warnings.push(format!(
                            "section `{name}`: shells are MITC elements with full integration; reduced integration is solved the same way"
                        ));
                    }
                    Some(Section::Shell(ShellSection::new(*thickness, *offset, elastic).map_err(bad)?))
                }
                SectionKind::Beam { profile, orientation } => {
                    if planar.is_some() && (orientation[0] != 0.0 || orientation[1] != 0.0) {
                        return Err(Error::Invalid(format!(
                            "section `{name}`: in a 2D model a beam's orientation vector is along Z (the profile's width out of the plane, its height in it)"
                        )));
                    }
                    Some(Section::Beam {
                        section: BeamSection::new(profile, elastic, section.formulation.beam_theory).map_err(bad)?,
                        orientation: *orientation,
                    })
                }
                SectionKind::AxisymmetricShell { thickness } => Some(Section::AxiShell(ShellSection::new(*thickness, 0.0, elastic).map_err(bad)?)),
                _ => None,
            };
            if let Some(body) = shared {
                for &label in &set.elements {
                    let el = model.element(label).ok_or_else(|| Error::Invalid(format!("element {label} is missing")))?;
                    let body = match body {
                        Section::Beam { section: beam_sec, orientation } => {
                            let orient = model.beam_orientation(label).unwrap_or(orientation);
                            if planar.is_some() && (orient[0] != 0.0 || orient[1] != 0.0) {
                                return Err(Error::Invalid(format!(
                                    "element {label} in section `{name}`: in a 2D model a beam's orientation vector is along Z (the profile's width out of the plane, its height in it)"
                                )));
                            }
                            Section::Beam { section: beam_sec, orientation: orient }
                        }
                        other => other,
                    };
                    structural.push((label, el.kind, el.nodes.clone(), material.density, body));
                }
                continue;
            }
            if let Some(area) = rod {
                let young =
                    young_modulus(elastic).map_err(|e| Error::Invalid(format!("material `{}` of section `{name}`: {e}", section.material)))?;
                for &label in &set.elements {
                    let el = model.element(label).ok_or_else(|| Error::Invalid(format!("element {label} is missing")))?;
                    let expansion = material.thermal.and_then(|t| t.expansion.map(|a| (a.axes(), t.reference_temperature)));
                    trusses.push((label, el.kind, el.nodes.clone(), young, area, material.density, expansion));
                }
                continue;
            }
            let d = elasticity(elastic).map_err(|e| Error::Invalid(format!("material `{}`: {e}", section.material)))?;
            let plastic = match &material.plastic {
                Some(p) => Some(Arc::new(
                    J2::from_model(elastic, Some(p), material.damage.as_ref())
                        .map_err(|e| Error::Invalid(format!("material `{}`: {e}", section.material)))?,
                )),
                None => None,
            };
            for &label in &set.elements {
                let el = model.element(label).ok_or_else(|| Error::Invalid(format!("element {label} is missing")))?;
                let (formulation, dofs) = match theory {
                    None => Formulation::from_section(el.kind, &section.formulation).map(|f| (f, f.dofs())),
                    Some(_) => plane::formulation(el.kind, &section.formulation)
                        .map(|f| (f, ElementDofs::new(if section.kind.twist() { DofSet::TRANSLATIONS } else { DofSet::PLANE }))),
                }
                .map_err(|e| Error::element(label, e))?;
                let expansion = material.thermal.and_then(|t| t.expansion.map(|a| (a.axes(), t.reference_temperature)));
                elements.push(SolidEntry {
                    label,
                    kind: el.kind,
                    nodes: el.nodes.clone(),
                    formulation,
                    d,
                    density: material.density,
                    theory,
                    twist: section.kind.twist(),
                    reference: section.reference_point.clone(),
                    dofs,
                    expansion,
                    hyperelastic: material.hyperelastic,
                    plastic: plastic.clone(),
                });
            }
        }
        if let (Some(_), Some(name)) = (planar, model.couplings().keys().next()) {
            return Err(Error::NotSupported(format!("couplings in 2D models (coupling `{name}`)")));
        }
        elements.sort_by_key(|e| e.label);
        trusses.sort_by_key(|e| e.0);
        structural.sort_by_key(|e| e.0);
        let translations = translation_kinds(planar.is_some(), resolved.twist);
        // What discrete elements need: at mesh nodes (some only they use), and at reference
        // points, which then get their six degrees of freedom like coupled ones.
        let needs: Vec<(u32, DofSet)> = crate::discrete::needs(resolved, planar.is_some()).collect();
        let mut labels: Vec<u32> = elements.iter().flat_map(|e| e.nodes.iter().copied()).collect();
        labels.extend(trusses.iter().flat_map(|e| e.2.iter().copied()));
        labels.extend(structural.iter().flat_map(|e| e.2.iter().copied()));
        labels.extend(needs.iter().map(|n| n.0).filter(|l| model.node(*l).is_some()));
        labels.sort_unstable();
        labels.dedup();
        let mut coupled: BTreeSet<&str> = model.couplings().values().map(|c| c.reference_point.as_str()).collect();
        let discrete_labels: BTreeSet<u32> = needs.iter().map(|n| n.0).collect();
        coupled.extend(model.reference_points().iter().filter(|(_, p)| discrete_labels.contains(&p.label)).map(|(n, _)| n.as_str()));
        coupled.extend(elements.iter().filter_map(|e| e.reference.as_deref()));
        let points: Vec<Point> = coupled
            .into_iter()
            .map(|name| {
                let p = model.reference_point(name).ok_or_else(|| Error::Invalid(format!("reference point `{name}` is missing")))?;
                Ok(Point { name: name.to_string(), label: p.label, xyz: p.xyz })
            })
            .collect::<Result<_>>()?;
        let mut layout = DofLayout::builder();
        for e in &elements {
            layout.element(&e.nodes, e.dofs);
        }
        for e in &trusses {
            layout.element(&e.2, fieldcraft_fem::ElementDofs::new(translations));
        }
        for e in &structural {
            layout.element(&e.2, ElementDofs::new(structural_kinds(planar.is_some())));
        }
        for (label, kinds) in needs.iter().filter(|n| model.node(n.0).is_some()) {
            layout.node(*label, *kinds);
        }
        for p in &points {
            layout.point(p.label, DofSet::STRUCTURAL);
        }
        let layout = layout.build();
        let dofs = layout.dofs();
        if dofs > max_dofs {
            return Err(Error::Limit(format!("the model has {dofs} degrees of freedom; the limit is {max_dofs}")));
        }
        let xyz: Vec<[f64; 3]> = labels
            .iter()
            .map(|l| model.node(*l).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("node {l} is missing"))))
            .collect::<Result<_>>()?;
        let mut mesh = Mesh {
            labels,
            xyz,
            elements: Vec::with_capacity(elements.len()),
            points,
            layout,
            theory: planar,
            twist: resolved.twist,
            trusses: Vec::with_capacity(trusses.len()),
            structural: Vec::with_capacity(structural.len()),
            warnings,
            discrete: crate::discrete::Discrete::default(),
            generalized: Vec::new(),
            coordinate_scale: model.coordinate_scale(),
        };
        for e in elements {
            let idx: Vec<usize> = e.nodes.iter().filter_map(|n| mesh.node(*n)).collect();
            let exyz: Vec<[f64; 3]> = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
            let reference = match e.reference.as_deref() {
                Some(name) => Some(
                    mesh.point(name)
                        .map(|k| mesh.layout.point_slot(k))
                        .ok_or_else(|| Error::Internal(format!("reference point `{name}` has no slot")))?,
                ),
                None => None,
            };
            mesh.elements.push(Elem {
                label: e.label,
                kind: e.kind,
                nodes: idx,
                xyz: exyz,
                formulation: e.formulation,
                d: e.d,
                density: e.density,
                theory: e.theory,
                twist: e.twist,
                reference,
                expansion: e.expansion,
                hyperelastic: e.hyperelastic,
                plastic: e.plastic,
            });
        }
        for (label, kind, nodes, young, area, density, expansion) in trusses {
            let idx: Vec<usize> = nodes.iter().filter_map(|n| mesh.node(*n)).collect();
            let exyz: Vec<[f64; 3]> = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
            mesh.trusses.push(Bar { label, kind, nodes: idx, xyz: exyz, young, area, density, expansion });
        }
        for (label, kind, nodes, density, section) in structural {
            let idx: Vec<usize> = nodes.iter().filter_map(|n| mesh.node(*n)).collect();
            let exyz: Vec<[f64; 3]> = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
            mesh.structural.push(Structural { label, kind, nodes: idx, xyz: exyz, density, section });
        }
        mesh.discrete = crate::discrete::Discrete::new(&mesh, resolved)?;
        let mut generalized = BTreeSet::new();
        for e in &mesh.elements {
            generalized.extend(e.reference_dofs(&mesh.layout)?.into_iter().flatten());
        }
        mesh.generalized = generalized.into_iter().collect();
        Ok(mesh)
    }

    /// The reference point unknowns that exist without a constraint row: those discrete
    /// elements act on and the generalized plane strain ones.
    pub fn extra_dofs(&self) -> impl Iterator<Item = usize> + '_ {
        self.discrete.dofs().chain(self.generalized.iter().copied())
    }

    /// The layout slots (mesh nodes, reference points) every element and discrete element
    /// couples, for the matrix pattern.
    pub fn blocks(&self) -> impl Iterator<Item = std::borrow::Cow<'_, [usize]>> {
        let elements = self.elements.iter().map(Elem::slots).chain(
            self.trusses.iter().map(|t| t.nodes.as_slice()).chain(self.structural.iter().map(|s| s.nodes.as_slice())).map(std::borrow::Cow::Borrowed),
        );
        elements.chain(self.discrete.couplings().map(|dofs| {
            let mut slots: Vec<usize> = dofs.iter().filter_map(|d| self.layout.locate(*d).map(|(slot, _)| slot)).collect();
            slots.dedup();
            std::borrow::Cow::Owned(slots)
        }))
    }

    /// The slots of the matrix pattern: the mesh nodes, and the reference points too when a
    /// discrete or generalized plane strain element acts on them (couplings tie points through
    /// constraints, not the matrix).
    pub fn block_count(&self) -> usize {
        if !self.generalized.is_empty() || self.discrete.couplings().flatten().any(|d| d >= self.mesh_dofs()) {
            self.layout.slots()
        } else {
            self.labels.len()
        }
    }
}

/// Loads and reactions balance when they differ by less than this fraction of
/// [`balance_scale`]; heat supplied and removed, of the gross heat flows.
pub const BALANCE_TOLERANCE: f64 = 1e-6; // unit-factors: relative to the balance's scale

/// The scale of the loads-and-reactions balance check: the largest load or reaction, nodal ones
/// too, since reactions that cancel out (a part squeezed between held faces) still set it.
pub(crate) fn balance_scale(applied: &[f64; 3], total: &[f64; 3], reaction: &[[f64; 3]]) -> f64 {
    let largest = reaction.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    applied.iter().chain(total).fold(largest, |m, v| m.max(v.abs()))
}

/// Refuse contact in an analysis that cannot take it (linear static, frequency, buckling): a
/// model's contacts apply to all its steps.
pub fn refuse_contact(model: &Model, analysis: &str) -> Result<()> {
    refuse_contact_in(model, None, analysis)
}

/// [`refuse_contact`], naming the step when it is a linear static step that can be switched to
/// nonlinear static.
pub fn refuse_contact_in_step(model: &Model, step: &Step, analysis: &str) -> Result<()> {
    let linear_step = matches!(step.procedure, fieldcraft_model::Procedure::Static {}).then_some(step.name.as_str());
    refuse_contact_in(model, linear_step, analysis)
}

fn refuse_contact_in(model: &Model, linear_step: Option<&str>, analysis: &str) -> Result<()> {
    match (model.contacts().keys().next(), linear_step) {
        (Some(name), Some(step)) => Err(Error::NotSupported(format!(
            "contact (`{name}`) in {analysis} steps: {}: change step `{step}`'s procedure (one increment is enough for small sliding)",
            fieldcraft_model::check::CONTACT_LINEAR_STEP_HINT
        ))),
        (Some(name), None) => Err(Error::NotSupported(format!(
            "contact (`{name}`) in {analysis} steps: a model's contacts apply to all its steps, so solve its nonlinear static or explicit dynamic steps, or remove the contacts to solve this one"
        ))),
        (None, _) => Ok(()),
    }
}

/// How far a submodel's interpolated displacement may be from another condition's value at the
/// same degree of freedom and still agree with it, relative to the submodel's largest
/// displacement. [`fieldcraft_fem::transfer::Locator`] stops Newton's inverse map when every
/// natural coordinate moves by less than [`fieldcraft_fem::transfer::NEWTON_TOLERANCE`], so by the
/// mean-value theorem `|Σ (Nᵢ(ξ̂) − Nᵢ(ξ)) uᵢ| ≤ MAX_SHAPE_GRADIENT · NEWTON_TOLERANCE · U`
/// (`28 × 10⁻¹³ = 2.8 × 10⁻¹²` of the largest mapped displacement).
const MAPPED_ROUND_OFF: f64 = fieldcraft_fem::transfer::MAX_SHAPE_GRADIENT * fieldcraft_fem::transfer::NEWTON_TOLERANCE;

/// [`MAPPED_ROUND_OFF`] of the largest displacement the step's submodel conditions prescribe;
/// zero without one.
fn mapped_round_off(model: &Model, step: &Step) -> f64 {
    let largest = step.boundary_conditions.iter().filter_map(|name| match model.boundary_condition(name) {
        Some(BoundaryCondition::Submodel { values, .. }) => Some(values.values().flatten().fold(0.0f64, |m, u| m.max(u.abs()))),
        _ => None,
    });
    MAPPED_ROUND_OFF * largest.fold(0.0, f64::max)
}

/// The prescribed value of every degree of freedom (`None` = free) under a step's boundary
/// conditions; `values: false` holds them at zero (frequency steps). Rotations of solid nodes do
/// not exist and are ignored, like the directions of a reference point no coupling ties
/// (`active`); a boundary condition on a reference point that no coupling ties to the mesh holds
/// nothing and is reported in `warnings`. Two conditions that prescribe different values are
/// refused; a submodel's displacement within [`MAPPED_ROUND_OFF`] of another condition's value
/// gives way to it (two non-submodel conditions still require exact agreement).
pub fn prescribed(
    model: &Model,
    resolved: &Resolved,
    mesh: &Mesh,
    step: &Step,
    values: bool,
    active: &[bool],
    warnings: &mut Vec<String>,
) -> Result<Vec<Option<f64>>> {
    let mut out: Vec<Option<f64>> = vec![None; mesh.dofs()];
    let mut from_submodel: Vec<bool> = vec![false; mesh.dofs()];
    let round_off = mapped_round_off(model, step);
    for name in &step.boundary_conditions {
        let bc = model.boundary_condition(name).ok_or_else(|| Error::Invalid(format!("boundary condition `{name}` is missing")))?;
        let mapped = matches!(bc, BoundaryCondition::Submodel { .. });
        if let Target::ReferencePoint(rp) = bc.target()
            && mesh.point(rp).is_none()
        {
            warnings.push(format!(
                "boundary condition `{name}` acts on reference point `{rp}`, which no coupling ties to the mesh and no spring, connector or point mass uses; it holds nothing"
            ));
            continue;
        }
        for &label in resolved.target_nodes(bc.target()) {
            let Some(slot) = mesh.layout.slot(label) else { continue };
            for kind in mesh.layout.kinds(slot).iter() {
                let Some(v) = kind.number().and_then(|dof| bc.value_at(label, dof)) else { continue };
                let index = mesh.dof(slot, kind)?;
                if !active.get(index).copied().unwrap_or(false) {
                    continue;
                }
                let v = if values { v } else { 0.0 };
                let slot = out.get_mut(index).ok_or_else(|| Error::Internal("dof index".into()))?;
                let is_mapped = from_submodel.get_mut(index).ok_or_else(|| Error::Internal("dof index".into()))?;
                let tol = if *is_mapped || mapped { round_off } else { 0.0 };
                match *slot {
                    Some(old) if (old - v).abs() > tol => {
                        return Err(Error::Invalid(format!(
                            "{} is prescribed both {old} and {v} (boundary condition `{name}` and another)",
                            mesh.describe_dof(index)
                        )));
                    }
                    Some(_) if mapped => {}
                    _ => {
                        *slot = Some(v);
                        *is_mapped = mapped;
                    }
                }
            }
        }
    }
    // Axisymmetric: a node on the axis cannot move radially, nor around the axis with twist
    // (u_θ is continuous through r = 0).
    if mesh.theory == Some(Theory::Axisymmetric) {
        let held: &[(DofKind, &str)] = if mesh.twist { &[(DofKind::Ux, "radial"), (DofKind::Uz, "hoop")] } else { &[(DofKind::Ux, "radial")] };
        for (n, p) in mesh.xyz.iter().enumerate() {
            if p[0] != 0.0 {
                continue;
            }
            for (kind, what) in held {
                let index = mesh.dof(n, *kind)?;
                if !active.get(index).copied().unwrap_or(false) {
                    continue;
                }
                let slot = out.get_mut(index).ok_or_else(|| Error::Internal("dof index".into()))?;
                match *slot {
                    Some(v) if v != 0.0 && values => {
                        return Err(Error::Invalid(format!(
                            "{} is on the axis, where the {what} displacement is zero, not {v}",
                            mesh.describe_dof(index)
                        )));
                    }
                    _ => *slot = Some(0.0),
                }
            }
        }
    }
    Ok(out)
}

/// Add a vector's components to the degrees of freedom `dofs` (the first `dofs.len()`
/// components).
fn add(f: &mut [f64], dofs: &[usize], v: [f64; 3]) {
    for (d, c) in dofs.iter().zip(v) {
        if let Some(x) = f.get_mut(*d) {
            *x += c;
        }
    }
}

/// The degrees of freedom of the X, Y and Z components of a force (or, with `rotation`, of a
/// moment) at layout slot `slot`, if it has translations (rotations). A node of a 2D model has
/// no Z translation, and of its rotations only the one about Z (at a beam's nodes).
fn component_dofs(mesh: &Mesh, slot: usize, rotation: bool) -> Option<[Option<usize>; 3]> {
    let kind = |c| if rotation { DofKind::rotation(c) } else { DofKind::translation(c) };
    let dofs = [0, 1, 2].map(|c| kind(c).and_then(|k| mesh.layout.dof(slot, k)));
    match dofs {
        [Some(_), Some(_), Some(_)] => Some(dofs),
        [Some(_), Some(_), None] if !rotation && mesh.theory.is_some() => Some(dofs),
        [None, None, Some(_)] if rotation && mesh.theory.is_some() => Some(dofs),
        _ => None,
    }
}

/// The translations of mesh node `node`: X, Y, Z, or X and Y for a node of a 2D model.
pub(crate) fn translations(mesh: &Mesh, node: usize) -> Result<Vec<usize>> {
    let dofs = component_dofs(mesh, node, false).ok_or_else(|| Error::Internal(format!("mesh node {node} has no translations")))?;
    Ok(dofs.into_iter().flatten().collect())
}

/// The load vector of a static step: nodal forces and tractions as the model distributes them
/// (hydrostatic, bearing and remote loads too), forces and moments on coupled reference points,
/// consistent pressure loads, gravity and body forces.
pub fn loads(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step, active: &[bool]) -> Result<Vec<f64>> {
    let mut f = vec![0.0; mesh.dofs()];
    for name in &step.loads {
        let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` is missing")))?;
        match load {
            // Hydrostatic, bearing and remote loads are resolved to nodal forces like a traction.
            Load::Force { .. }
            | Load::Moment { .. }
            | Load::Traction { .. }
            | Load::HydrostaticPressure { .. }
            | Load::BearingLoad { .. }
            | Load::RemoteLoad { .. } => {
                if let Some(rp) = load.reference_point()
                    && mesh.point(rp).is_none()
                {
                    return Err(Error::Invalid(format!(
                        "load `{name}` acts on reference point `{rp}`, which no coupling ties to the mesh and no spring, connector or point mass uses"
                    )));
                }
                // Moments act on the rotations, which reference points and the nodes of shells
                // and beams have.
                let rotation = matches!(load, Load::Moment { .. });
                // With twist a moment is a torque about the axis, resolved to ring torques Mᵢ about Y:
                // the hoop force of each is −Mᵢ / rᵢ: the hoop direction is the model's Z, and a right-handed
                // rotation about +Y carries +X toward −Z (M_y = z F_x − x F_z).
                if rotation && mesh.twist {
                    for (label, v) in resolved.nodal_loads.get(name).map(Vec::as_slice).unwrap_or_default() {
                        if v[1] == 0.0 {
                            continue;
                        }
                        let slot =
                            mesh.layout.slot(*label).ok_or_else(|| Error::Invalid(format!("load `{name}`: node {label} belongs to no element")))?;
                        let radius = mesh.xyz.get(slot).map_or(0.0, |p| p[0]);
                        if radius <= 0.0 {
                            return Err(Error::Invalid(format!("load `{name}`: node {label} is on the axis, where a torque has no lever arm")));
                        }
                        let dof = mesh.dof(slot, DofKind::Uz)?;
                        if let Some(x) = f.get_mut(dof) {
                            *x -= v[1] / radius;
                        }
                    }
                    continue;
                }
                for (label, v) in resolved.nodal_loads.get(name).map(Vec::as_slice).unwrap_or_default() {
                    let slot =
                        mesh.layout.slot(*label).ok_or_else(|| Error::Invalid(format!("load `{name}`: node {label} belongs to no solid element")))?;
                    let dofs = component_dofs(mesh, slot, rotation).ok_or_else(|| {
                        Error::Invalid(format!(
                            "moment `{name}`: node {label} has no rotations (only shell and beam nodes do); apply it to a coupled reference point"
                        ))
                    })?;
                    for (dof, x) in dofs.into_iter().zip(v) {
                        match dof {
                            Some(dof) => {
                                if *x != 0.0 && !active.get(dof).copied().unwrap_or(false) {
                                    return Err(Error::Invalid(format!(
                                        "load `{name}`: {} is not coupled to the mesh (its coupling leaves that direction free)",
                                        mesh.describe_dof(dof)
                                    )));
                                }
                                if let Some(entry) = f.get_mut(dof) {
                                    *entry += x;
                                }
                            }
                            None if *x != 0.0 => {
                                return Err(Error::Invalid(format!(
                                    "load `{name}`: node {label} of a 2D model takes forces in the XY plane and moments about Z"
                                )));
                            }
                            None => {}
                        }
                    }
                }
            }
            Load::Pressure { set, magnitude } if mesh.theory.is_some() => {
                if resolved.sets.get(set).is_some_and(|s| !s.faces.is_empty()) {
                    return Err(Error::Invalid(format!(
                        "load `{name}`: a 2D model's pressures act on element edges, and set `{set}` has element faces"
                    )));
                }
                for g in resolved.planar_edges(set) {
                    let extent = resolved
                        .planar
                        .get(&g.element)
                        .copied()
                        .ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} is missing", g.element)))?;
                    let labels = model
                        .edge_nodes(g)
                        .ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} edge {} is missing", g.element, g.edge)))?;
                    let idx: Vec<usize> = labels.iter().filter_map(|l| mesh.node(*l)).collect();
                    let xyz: Vec<[f64; 3]> = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
                    let forces = edge_pressure(&xyz, extent, *magnitude)
                        .map_err(|err| Error::element(g.element, fieldcraft_fem::Error::Invalid(err.to_string())))?;
                    for (i, v) in idx.iter().zip(forces) {
                        add(&mut f, &translations(mesh, *i)?, v);
                    }
                }
            }
            Load::Pressure { set, magnitude } => {
                let faces = resolved.sets.get(set).map(|s| s.faces.as_slice()).unwrap_or_default();
                for fc in faces {
                    let labels = model
                        .face_nodes(*fc)
                        .ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} face {} is missing", fc.element, fc.face)))?;
                    let idx: Vec<usize> = labels
                        .iter()
                        .map(|l| mesh.node(*l).ok_or_else(|| Error::Invalid(format!("load `{name}`: node {l} belongs to no solid element"))))
                        .collect::<Result<_>>()?;
                    let xyz: Vec<[f64; 3]> = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
                    let forces = face::pressure(&xyz, *magnitude).map_err(|e| Error::element(fc.element, e))?;
                    for (i, v) in idx.iter().zip(forces) {
                        add(&mut f, &translations(mesh, *i)?, v);
                    }
                }
            }
            Load::Gravity { acceleration, set } => {
                let chosen: Option<&[u32]> = set.as_ref().map(|s| resolved.sets.get(s).map(|r| r.elements.as_slice()).unwrap_or_default());
                for e in &mesh.elements {
                    if chosen.is_some_and(|c| c.binary_search(&e.label).is_err()) {
                        continue;
                    }
                    let rho = e.density.ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} has no density", e.label)))?;
                    body(&mut f, mesh, e, acceleration.map(|a| rho * a))?;
                }
                for t in &mesh.trusses {
                    if chosen.is_some_and(|c| c.binary_search(&t.label).is_err()) {
                        continue;
                    }
                    let rho = t.density.ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} has no density", t.label)))?;
                    bar_body(&mut f, mesh, t, acceleration.map(|a| rho * a))?;
                }
                for e in &mesh.structural {
                    if chosen.is_some_and(|c| c.binary_search(&e.label).is_err()) {
                        continue;
                    }
                    let rho = e.density.ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} has no density", e.label)))?;
                    structural_body(&mut f, mesh, e, acceleration.map(|a| rho * a))?;
                }
                // Point masses take gravity on the whole model.
                if set.is_none() {
                    mesh.discrete.add_gravity(&mut f, *acceleration, mesh);
                }
            }
            // Heat loads act in heat transfer; temperature fields through their thermal strain
            // (add_thermal_loads).
            Load::SurfaceFlux { .. }
            | Load::Convection { .. }
            | Load::Radiation { .. }
            | Load::HeatSource { .. }
            | Load::CurrentDensity { .. }
            | Load::Temperature { .. }
            | Load::TemperatureField { .. } => {}
            Load::BodyForce { set, vector } => {
                for label in resolved.sets.get(set).map(|r| r.elements.as_slice()).unwrap_or_default() {
                    if let Some(t) = mesh.truss(*label) {
                        bar_body(&mut f, mesh, t, *vector)?;
                        continue;
                    }
                    if let Some(e) = mesh.structural_index(*label).and_then(|i| mesh.structural.get(i)) {
                        structural_body(&mut f, mesh, e, *vector)?;
                        continue;
                    }
                    let e = mesh.element(*label).ok_or_else(|| Error::Invalid(format!("load `{name}`: element {label} is not a solid element")))?;
                    body(&mut f, mesh, e, *vector)?;
                }
            }
            Load::Dipole { .. } | Load::PlaneWave { .. } => {
                return Err(Error::Invalid(format!("load `{name}` is an electromagnetic source; it drives driven steps only")));
            }
            Load::PipePressure { set, internal, external } => {
                if mesh.theory.is_some() {
                    return Err(Error::NotSupported(format!("pipe pressure in a 2D model (load `{name}`): planar beams carry no pipe wall")));
                }
                let pressure = PipePressure { internal: *internal, external: *external };
                for label in resolved.sets.get(set).map(|r| r.elements.as_slice()).unwrap_or_default() {
                    let not_a_pipe = || Error::Invalid(format!("load `{name}`: element {label} is not a pipe"));
                    let e = mesh.structural_index(*label).and_then(|i| mesh.structural.get(i)).ok_or_else(not_a_pipe)?;
                    let StructuralKernel::Beam(beam) = e.kernel()? else { return Err(not_a_pipe()) };
                    let forces = beam.pressure_load(pressure).map_err(|err| Error::element(e.label, err))?;
                    add_structural(&mut f, mesh, e, &forces)?;
                }
            }
            Load::Centrifugal { angular_velocity, point, axis, set } => {
                let chosen: Option<&[u32]> = set.as_ref().map(|s| resolved.sets.get(s).map(|r| r.elements.as_slice()).unwrap_or_default());
                if let Some(t) = mesh.trusses.iter().find(|t| chosen.is_none_or(|c| c.binary_search(&t.label).is_ok())) {
                    return Err(Error::NotSupported(format!("centrifugal loads on trusses (load `{name}`, element {})", t.label)));
                }
                if let Some(e) = mesh.structural.iter().find(|e| chosen.is_none_or(|c| c.binary_search(&e.label).is_ok())) {
                    return Err(Error::NotSupported(format!("centrifugal loads on shells and beams (load `{name}`, element {})", e.label)));
                }
                if set.is_none() && !mesh.discrete.masses.is_empty() {
                    return Err(Error::NotSupported(format!("centrifugal loads on point masses (load `{name}`)")));
                }
                for e in &mesh.elements {
                    if chosen.is_some_and(|c| c.binary_search(&e.label).is_err()) {
                        continue;
                    }
                    let rho = e.density.ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} has no density", e.label)))?;
                    let forces = e
                        .kernel()?
                        .body_force_field(|x| centrifugal_acceleration(*angular_velocity, *point, *axis, x).map(|a| rho * a))
                        .map_err(|err| Error::element(e.label, err))?;
                    for (node, v) in e.nodes.iter().zip(forces) {
                        add(&mut f, &translations(mesh, *node)?, v);
                    }
                }
            }
        }
    }
    Ok(f)
}

/// A force `b` per volume on a truss.
fn bar_body(f: &mut [f64], mesh: &Mesh, t: &Bar, b: [f64; 3]) -> Result<()> {
    let forces = t.truss()?.body_force(b, t.area).map_err(|err| Error::element(t.label, err))?;
    for (node, v) in t.nodes.iter().zip(forces) {
        add(f, &translations(mesh, *node)?, v);
    }
    Ok(())
}

/// Consistent forces and moments of a uniform force per volume on a shell or beam.
fn structural_body(f: &mut [f64], mesh: &Mesh, e: &Structural, b: [f64; 3]) -> Result<()> {
    let forces = e.kernel()?.body_force(b).map_err(|err| Error::element(e.label, err))?;
    add_structural(f, mesh, e, &forces)
}

/// Add a shell or beam element's nodal forces and moments (six per node, or the planar kinds in a 2D model).
fn add_structural(f: &mut [f64], mesh: &Mesh, e: &Structural, forces: &[f64]) -> Result<()> {
    let kinds = mesh.structural_kinds();
    let forces = kind_entries(forces, DofSet::STRUCTURAL, kinds);
    let dofs = mesh.layout.element_dofs(&e.nodes, kinds).ok_or_else(|| Error::Internal(format!("element {} degrees of freedom", e.label)))?;
    for (d, v) in dofs.iter().zip(&forces) {
        if let Some(x) = f.get_mut(*d) {
            *x += v;
        }
    }
    Ok(())
}

/// The temperature field of a static step's temperature loads, per mesh node; `None` when the
/// step has none.
pub fn temperature_loads(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step) -> Result<Option<Vec<Option<f64>>>> {
    let xyz = |label| mesh.node(label).and_then(|n| mesh.xyz.get(n).copied());
    let Some(by_label) = step_temperatures(model, resolved, step, xyz)? else { return Ok(None) };
    let mut field = vec![None; mesh.labels.len()];
    for (label, value) in by_label {
        if let Some(slot) = mesh.node(label).and_then(|n| field.get_mut(n)) {
            *slot = Some(value);
        }
    }
    Ok(Some(field))
}

/// Set a node's value, refusing a different one already there (`conflict` names both).
pub(crate) fn hold(slot: Option<&mut Option<f64>>, value: f64, conflict: impl FnOnce(f64) -> String) -> Result<()> {
    let slot = slot.ok_or_else(|| Error::Internal("node index".into()))?;
    match *slot {
        Some(old) if old != value => Err(Error::Invalid(conflict(old))),
        _ => {
            *slot = Some(value);
            Ok(())
        }
    }
}

/// Add the equivalent nodal forces of the thermal strains of a temperature field, measured from
/// the initial temperatures.
pub fn add_thermal_loads(f: &mut [f64], mesh: &Mesh, field: &[Option<f64>], initial: &[Option<f64>]) -> Result<()> {
    add_element_thermal_loads(f, mesh, field, initial, |_| true)?;
    for t in &mesh.trusses {
        let Some(th) = t.thermal_strain(field, initial) else { continue };
        let forces = t.truss()?.thermal_load(t.young, t.area, &th).map_err(|err| Error::element(t.label, err))?;
        for (node, v) in t.nodes.iter().zip(forces) {
            add(f, &translations(mesh, *node)?, v);
        }
    }
    Ok(())
}

/// Add the equivalent nodal forces of the thermal strains of the solid and 2D elements whose
/// index `keep` accepts.
pub fn add_element_thermal_loads(
    f: &mut [f64],
    mesh: &Mesh,
    field: &[Option<f64>],
    initial: &[Option<f64>],
    keep: impl Fn(usize) -> bool,
) -> Result<()> {
    for (_, e) in mesh.elements.iter().enumerate().filter(|(i, _)| keep(*i)) {
        let Some(th) = e.thermal_strain(field, initial) else { continue };
        let (forces, reference) = e.kernel()?.thermal_load(&e.d, &th).map_err(|err| Error::element(e.label, err))?;
        for (node, v) in e.nodes.iter().zip(forces) {
            add(f, &translations(mesh, *node)?, v);
        }
        for (dof, v) in e.reference_dofs(&mesh.layout)?.into_iter().flatten().zip(reference) {
            if let Some(x) = f.get_mut(dof) {
                *x += v;
            }
        }
    }
    Ok(())
}

/// The model's initial fields on a mesh, by mesh node ([`Mesh::labels`] order): empty when the
/// model has none of the kind or the step takes none.
#[derive(Debug, Clone, Default)]
pub struct InitialState {
    pub temperature: Vec<Option<f64>>,
    pub stress: Vec<Option<[f64; 6]>>,
}

impl InitialState {
    /// The initial fields step `step` starts from, with a warning for each kind of item they
    /// leave out: labels the mesh no longer has, shells, beams and trusses under an initial
    /// stress, and steps that take no initial fields. An initial stress on a 2D element is an
    /// error (not supported yet).
    pub fn new(model: &Model, mesh: &Mesh, step: &Step, warnings: &mut Vec<String>) -> Result<InitialState> {
        if model.initial_fields().is_empty() {
            return Ok(InitialState::default());
        }
        if let Some(w) = fieldcraft_model::initial::left_out(model, step) {
            warnings.push(w);
            return Ok(InitialState::default());
        }
        let (temperature, stress) = model.initial_state()?;
        /// The values at the mesh's nodes (empty when there are none), counting the labels it lacks.
        fn place<V: Copy>(mesh: &Mesh, values: BTreeMap<u32, V>, missing: &mut usize) -> Vec<Option<V>> {
            let mut out = Vec::new();
            for (label, v) in values {
                let Some(n) = mesh.node(label) else {
                    *missing += 1;
                    continue;
                };
                if out.is_empty() {
                    out = vec![None; mesh.labels.len()];
                }
                if let Some(slot) = out.get_mut(n) {
                    *slot = Some(v);
                }
            }
            out
        }
        let mut missing = 0usize;
        let state = InitialState { temperature: place(mesh, temperature, &mut missing), stress: place(mesh, stress, &mut missing) };
        if missing > 0 {
            warnings.push(format!(
                "{missing} initial field values are at nodes the mesh does not have; they are left out (map the fields again after remeshing)"
            ));
        }
        if !state.stress.is_empty() {
            let stressed = |nodes: &[usize]| nodes.iter().any(|n| state.stress.get(*n).copied().flatten().is_some());
            if let Some(e) = mesh.elements.iter().find(|e| e.theory.is_some() && stressed(&e.nodes)) {
                return Err(Error::NotSupported(format!("an initial stress in 2D elements (element {})", e.label)));
            }
            if mesh.structural.iter().any(|s| stressed(&s.nodes)) || mesh.trusses.iter().any(|t| stressed(&t.nodes)) {
                warnings.push("shells, beams and trusses take no initial stress yet; it acts in the solid elements only".into());
            }
        }
        Ok(state)
    }

    /// Add the equivalent nodal forces of the initial stress.
    pub fn add_stress_loads(&self, f: &mut [f64], mesh: &Mesh) -> Result<()> {
        if self.stress.is_empty() {
            return Ok(());
        }
        for e in &mesh.elements {
            let Some(sigma0) = e.initial_stress(&self.stress) else { continue };
            let forces = e.kernel()?.initial_stress_load(&e.d, &sigma0).map_err(|err| Error::element(e.label, err))?;
            for (node, v) in e.nodes.iter().zip(forces) {
                add(f, &translations(mesh, *node)?, v);
            }
        }
        Ok(())
    }
}

/// The uniform force per volume a step's gravity and body forces put on each shell and beam
/// element ([`Mesh::structural`] order): beam end forces are recovered with it.
pub fn structural_body_forces(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step) -> Result<Vec<[f64; 3]>> {
    let mut out = vec![[0.0; 3]; mesh.structural.len()];
    for name in &step.loads {
        let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` is missing")))?;
        match load {
            Load::Gravity { acceleration, set } => {
                let chosen: Option<&[u32]> = set.as_ref().map(|s| resolved.sets.get(s).map(|r| r.elements.as_slice()).unwrap_or_default());
                for (e, b) in mesh.structural.iter().zip(out.iter_mut()) {
                    if chosen.is_some_and(|c| c.binary_search(&e.label).is_err()) {
                        continue;
                    }
                    let rho = e.density.ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} has no density", e.label)))?;
                    *b = [0, 1, 2].map(|k| b[k] + rho * acceleration[k]);
                }
            }
            Load::BodyForce { set, vector } => {
                for label in resolved.sets.get(set).map(|r| r.elements.as_slice()).unwrap_or_default() {
                    if let Some(b) = mesh.structural_index(*label).and_then(|i| out.get_mut(i)) {
                        *b = [0, 1, 2].map(|k| b[k] + vector[k]);
                    }
                }
            }
            _ => {}
        }
    }
    Ok(out)
}

/// The pressures a step's pipe pressures put inside and around each shell and beam element
/// ([`Mesh::structural`] order; `None` where none acts): a pipe's wall force and stresses are
/// recovered with them.
pub fn pipe_pressures(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step) -> Result<Vec<Option<PipePressure>>> {
    let mut out = vec![None; mesh.structural.len()];
    for name in &step.loads {
        let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` is missing")))?;
        let Load::PipePressure { set, internal, external } = load else { continue };
        for label in resolved.sets.get(set).map(|r| r.elements.as_slice()).unwrap_or_default() {
            if let Some(p) = mesh.structural_index(*label).and_then(|i| out.get_mut(i)) {
                let sum = p.get_or_insert(PipePressure::default());
                sum.internal += internal;
                sum.external += external;
            }
        }
    }
    Ok(out)
}

fn body(f: &mut [f64], mesh: &Mesh, e: &Elem, b: [f64; 3]) -> Result<()> {
    let forces = e.kernel()?.body_force(b).map_err(|err| Error::element(e.label, err))?;
    for (node, v) in e.nodes.iter().zip(forces) {
        add(f, &translations(mesh, *node)?, v);
    }
    Ok(())
}

/// The linear solvers use the elastic constants alone: a warning for each material in use whose
/// plasticity, damage or erosion they leave out.
pub fn inelastic_warnings(model: &Model) -> Vec<String> {
    let used: BTreeSet<&str> = model.sections().values().map(|s| s.material.as_str()).collect();
    used.into_iter()
        .filter(|name| model.material(name).is_some_and(|m| m.plastic.is_some() || m.damage.is_some() || m.erosion.is_some()))
        .map(|name| {
            format!(
                "material `{name}`: the linear solver uses its elastic constants only (its plasticity acts in nonlinear static steps and explicit dynamics, its damage and erosion in explicit dynamics)"
            )
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use fieldcraft_model::{
        BoundaryCondition, Dofs, Elastic, ElementKind, Formulation, Material, Model, Procedure, Section, SectionKind, Set, Step, Symmetry, Target,
    };

    use crate::{FrequencyOptions, Limits, solve_frequency, solve_static};

    const YOUNG: f64 = 2e11;
    const STRAIN: f64 = 1e-3;

    /// Two unit hex8 cubes along X whose two end faces (`skin`) follow uniaxial tension,
    /// u = ε (x, −ν y, −ν z), through a submodel boundary condition; the four nodes of the middle
    /// plane are free. A static and a frequency step use it.
    fn patch() -> (Model, Vec<u32>) {
        let mut m = Model::default();
        let coords = [
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [1.0, 0.0, 1.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [2.0, 1.0, 1.0],
            [2.0, 0.0, 1.0],
        ];
        for (i, xyz) in coords.into_iter().enumerate() {
            m.set_node((i + 1) as u32, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Hex8, vec![1, 5, 6, 2, 4, 8, 7, 3]).unwrap();
        m.set_element(2, ElementKind::Hex8, vec![5, 9, 10, 6, 8, 12, 11, 7]).unwrap();
        m.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        let cut: Vec<u32> = [1, 2, 3, 4, 9, 10, 11, 12].into();
        m.add_set("skin", Set { nodes: cut.clone(), ..Set::default() }).unwrap();
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
        )
        .unwrap();
        m.add_section(
            "solid",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();

        let values: BTreeMap<u32, [f64; 3]> = cut
            .iter()
            .map(|&n| {
                let p = coords[(n - 1) as usize];
                (n, [STRAIN * p[0], -0.3 * STRAIN * p[1], -0.3 * STRAIN * p[2]])
            })
            .collect();
        m.add_boundary_condition(
            "Sub",
            BoundaryCondition::Submodel {
                target: Target::Set("skin".into()),
                values,
                dofs: Dofs::try_from(vec![1, 2, 3]).unwrap(),
                source: "global, step Pull".into(),
            },
        )
        .unwrap();
        let mut s_step = Step::new("Static", Procedure::Static {});
        s_step.boundary_conditions.insert("Sub".into());
        m.add_step(s_step, None).unwrap();

        let mut f_step = Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None });
        f_step.boundary_conditions.insert("Sub".into());
        m.add_step(f_step, None).unwrap();
        (m, cut)
    }

    /// The mapped displacements `change` edits, in place.
    fn change(m: &mut Model, change: impl FnOnce(&mut BTreeMap<u32, [f64; 3]>)) {
        let mut bc = m.boundary_condition("Sub").unwrap().clone();
        let BoundaryCondition::Submodel { values, .. } = &mut bc else { panic!("a submodel boundary condition") };
        change(values);
        m.replace_boundary_condition("Sub", bc).unwrap();
    }

    /// Displacements of a linear field on the two end faces give the exact uniform stress, and the
    /// free middle plane moves with it; a frequency step holds the same nodes at zero.
    #[test]
    fn submodel_boundary_condition_solves_patch_and_holds_zero_in_frequency() {
        let (m, cut) = patch();
        let res = solve_static(&m, Some("Static"), &Limits::default()).unwrap();
        for (i, s) in res.stress.iter().enumerate() {
            assert!((s[0] - YOUNG * STRAIN).abs() < 1e-3, "node {}: {:?}", i + 1, s);
            for k in 1..6 {
                assert!(s[k].abs() < 1e-3, "node {} component {k}: {:?}", i + 1, s);
            }
        }
        // Frequency step holds the prescribed cut nodes at zero while free mid-plane nodes vibrate.
        let freq = solve_frequency(&m, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
        assert_eq!(freq.modes.len(), 1);
        assert!(freq.modes[0].frequency > 0.0);
        for &n in &cut {
            let idx = freq.nodes.binary_search(&n).unwrap();
            assert_eq!(freq.modes[0].shape[idx], [0.0; 3], "cut node {n} moved in modal step");
        }
    }

    /// Where the cut boundary meets a symmetry plane, the interpolated displacement is zero only to
    /// round-off (`MAPPED_ROUND_OFF` of the largest mapped displacement): the plane's exact zero
    /// holds, in either order of the two conditions. A displacement beyond that bound is refused.
    #[test]
    fn a_mapped_displacement_agrees_with_a_symmetry_plane_to_round_off() {
        for name in ["Before", "Symmetry"] {
            let (mut m, _) = patch();
            // The end faces' nodes on y = 0. Max mapped displacement is 2e-3 m, so
            // round_off = 28 * 1e-13 * 2e-3 = 5.6e-15 m.
            m.add_set("y0", Set { nodes: vec![1, 4, 9, 12], ..Set::default() }).unwrap();
            m.add_boundary_condition(name, BoundaryCondition::Symmetry { target: Target::Set("y0".into()), plane: Symmetry::Y }).unwrap();
            let mut step = m.step("Static").unwrap().clone();
            step.boundary_conditions.insert(name.into());
            m.replace_step(step).unwrap();
            for within in [3e-19, 2e-15] {
                change(&mut m, |values| values.get_mut(&9).unwrap()[1] = within);
                let r = solve_static(&m, Some("Static"), &Limits::default()).unwrap();
                assert_eq!(r.displacement[r.nodes.binary_search(&9).unwrap()][1], 0.0, "{name} ({within:e})");
            }
            for beyond in [1e-14, 1e-6] {
                change(&mut m, |values| values.get_mut(&9).unwrap()[1] = beyond);
                let e = solve_static(&m, Some("Static"), &Limits::default()).unwrap_err().to_string();
                assert!(e.contains("is prescribed both"), "{name} ({beyond:e}): {e}");
            }
        }
    }

    /// A submodel condition in a step never loosens the comparison between two non-submodel
    /// boundary conditions, even when they differ by less than `mapped_round_off` or share a DOF
    /// with the submodel condition.
    #[test]
    fn two_regular_conditions_are_not_loosened_by_a_submodel_in_the_step() {
        // Test on a free interior node (5, outside `skin`) and on a cut node (1, inside `skin`),
        // with both 5e-13 m and 1e-15 m (strictly below `round_off = 2.8e-15 m` for a 1 mm
        // submodel), and in every ordering relative to `Sub`.
        for (node, order) in [(5, ["D1", "D2"]), (1, ["D1", "D2"]), (1, ["D1", "Z2"]), (1, ["Z1", "Z2"])] {
            for delta in [5e-13, 1e-15] {
                let (mut m, _) = patch();
                // Scale mapped displacements so the largest is 1 mm (1e-3 m).
                change(&mut m, |values| {
                    for u in values.values_mut() {
                        for c in u.iter_mut() {
                            *c *= 0.5;
                        }
                    }
                });
                m.add_set("probe", Set { nodes: vec![node], ..Set::default() }).unwrap();
                m.add_boundary_condition(
                    order[0],
                    BoundaryCondition::Displacement { target: Target::Set("probe".into()), values: [None, Some(0.0), None, None, None, None] },
                )
                .unwrap();
                m.add_boundary_condition(
                    order[1],
                    BoundaryCondition::Displacement { target: Target::Set("probe".into()), values: [None, Some(delta), None, None, None, None] },
                )
                .unwrap();
                let mut step = m.step("Static").unwrap().clone();
                step.boundary_conditions.insert(order[0].into());
                step.boundary_conditions.insert(order[1].into());
                m.replace_step(step).unwrap();
                let e = solve_static(&m, Some("Static"), &Limits::default()).unwrap_err().to_string();
                assert!(e.contains("is prescribed both"), "node {node}, order {order:?}, delta {delta:e}: {e}");
            }
        }
    }

    /// A node of the cut boundary without a displacement (after a remesh) is refused, not left free.
    #[test]
    fn a_cut_boundary_node_without_a_displacement_is_refused() {
        let (mut m, _) = patch();
        change(&mut m, |values| {
            values.remove(&9);
        });
        let e = solve_static(&m, Some("Static"), &Limits::default()).unwrap_err().to_string();
        assert!(e.contains("1 of the 8 nodes in set `skin` have no mapped submodel displacement"), "{e}");
    }
}
