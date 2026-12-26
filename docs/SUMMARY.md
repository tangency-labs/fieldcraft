# Summary

[FieldCraft](introduction.md)

# User guide

- [Examples](examples.md)
- [AI agents (MCP)](mcp.md)
- [3D mouse](manual/3d-mouse.md)
- [Units](units.md)
- [File paths](file-paths.md)
- [Read an Abaqus input deck](abaqus-import.md)
- [Contact loading and unloading](recipes/contact-load-unload.md)
- [Path plots](path-plots.md)
- [Stress linearisation](stress-linearisation.md)
- [FieldCraft in the browser](web.md)
- [Updates](updates.md)
- [Crash reports](crash-reports.md)
- [Privacy](privacy.md)

# Solver manual

- [Overview](manual/index.md)
- [Structural]()
  - [Linear static](manual/structural/linear-static.md)
  - [Static on a grid](manual/structural/grid-static.md)
  - [Natural frequencies](manual/structural/frequency.md)
  - [Harmonic response](manual/structural/harmonic.md)
  - [Linear buckling](manual/structural/buckling.md)
  - [Fatigue (stress-life)](manual/structural/fatigue.md)
  - [Heat transfer](manual/structural/heat-transfer.md)
  - [Nonlinear static](manual/structural/nonlinear-static.md)
  - [Explicit dynamics](manual/structural/explicit-dynamics.md)
  - [Implicit dynamics](manual/structural/implicit-dynamics.md)
  - [Element library](manual/structural/elements.md)
  - [Materials](manual/structural/materials.md)
    - [Cited material library](manual/structural/material-library.md)
  - [Contact](manual/structural/contact.md)
  - [Constraints and connectors](manual/structural/constraints-and-connectors.md)
  - [Supports: frictionless, cylindrical, remote](manual/structural/supports.md)
  - [Linear solvers](manual/structural/linear-solvers.md)
- [Fluid]()
  - [Lattice Boltzmann flow](manual/fluid/lattice-boltzmann.md)
  - [Collision operators](manual/fluid/collision.md)
  - [Boundary conditions](manual/fluid/boundary-conditions.md)
  - [Turbulence](manual/fluid/turbulence.md)
  - [Large-eddy simulation](manual/fluid/les.md)
  - [Heat transfer](manual/fluid/heat-transfer.md)
  - [Fans and vents](manual/fluid/fans-and-vents.md)
  - [Free surface](manual/fluid/free-surface.md)
  - [Steady state and averaging](manual/fluid/steady-state-and-averaging.md)
  - [GPU backend](manual/fluid/gpu.md)
  - [Finite-volume flow](manual/fluid/finite-volume.md)
  - [Fluid results](manual/fluid/fluid-results.md)
  - [OpenFOAM cases](manual/fluid/openfoam.md)
  - [What works: verified fluid capabilities](manual/fluid/what-works.md)

# Verification

- [Verification and validation](verification.md)
  - [Oracle results](oracle.md)
- [Capability checklist](parity.md)
- [Meshing test corpus](meshing/corpus.md)
- [The meshing skill on the corpus](meshing/skill-results.md)

# Developer guide

- [Architecture](architecture.md)
- [Control protocol](control-protocol.md)
- [The model file (.fc)](formats/fieldcraft.md)
- [Import external solver results](formats/vtk-results.md)
- [Face-tagged meshes](formats/tagged-mesh.md)
- [Features](features.md)
- [Units inventory](units-inventory.md)
- [Releasing](releasing.md)
- [Libraries and licences](adr/0001-libraries.md)
- [RFC 0001: High-frequency electromagnetics](rfc/0001-electromagnetics.md)
- [RFC 0002: Port WARP3D's fracture capabilities](rfc/0002-warp3d-fracture.md)
- [RFC 0003: Lattice Boltzmann LES, where it stands and what comes next](rfc/0003-lbm-les-roadmap.md)
- [RFC 0004: Low-frequency magnetostatics (machines)](rfc/0004-magnetostatics.md)
- [RFC 0005: SolidCraft and FieldCraft inside each other](rfc/0005-embedding.md)

# Literature

- [Solvers](solvers/literature.md)
- [Volume meshing](meshing/literature.md)
- [Shell meshing](meshing/shell-quad-literature.md)
- [Quad-dominant shell meshing study](meshing/quad-dominant-shell-study.md)
- [The reference map technique](research/reference-map.md)
