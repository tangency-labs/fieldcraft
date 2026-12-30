# Bone stiffness from a CT scan

Bone is stiff where it is dense, and its density varies all through it. **Material from Scan**
(Materials tab, `model.material.scan`) reads a CT scan and gives each solid element the Young's
modulus the scan's density gives where the element lies.

```json
{"command": "model.material.scan", "params": {
  "path": "femur.nii.gz", "set": "Femur",
  "density_per_unit": "0.8 kg/m^3", "density_at_zero": "5 kg/m^3",
  "modulus": "7 GPa", "exponent": 1.5, "poisson": 0.3,
  "min_modulus": "5 MPa"}}
```

The numbers above only show the form. The calibration comes from your scanner and the law from the
literature for your bone.

## What it needs

- **A scan** as a single NIfTI-1 file, `.nii` or `.nii.gz`, one volume of real numbers. DICOM series
  are not read: segmentation programs and converters save them as NIfTI.
- **A mesh in the scan's coordinates**, as a surface segmented from the same scan has. A NIfTI file's
  axes run to the patient's right, front and head (`ras`). Surfaces made in DICOM coordinates run
  to the left and back instead: choose `lps`. When part of the set is outside the scan the command
  says so, with the box the scan spans, and changes nothing.
- **A calibration** from the scan's value to a density, ρ = value × `density_per_unit` +
  `density_at_zero`, usually from a phantom scanned with the bone. A density below zero counts as zero.
- **A law** from the density to the modulus:

  E = `modulus` · (ρ / `reference_density`)^`exponent`

  Published laws mostly take ρ in g/cm³, so `reference_density` is 1 g/cm³ unless given, and
  `modulus` is the law's factor. FieldCraft has no default law. The constants differ from one
  anatomic site to another (Morgan, Bayraktar & Keaveny 2003) and with what density is meant:
  apparent, ash or mineral equivalent. Use a law made for the density your calibration gives.

## What it does

1. The scan is read at integration points of each element, trilinear between voxel centres.
2. Each point's density becomes a modulus, no lower than `min_modulus`.
3. The element's modulus is the mean of those over its volume. This is not the modulus at the mean
   density: the law is not linear, and averaging the modulus came closer to the strains measured on
   a femur (Taddei et al. 2007).
4. Elements are grouped by modulus, so that each is within `tolerance` (2 % unless given) of its
   group's. Each group gets a set, an isotropic material and a solid section, named `Bone-1` (the
   softest), `Bone-2` and so on, or after `name`.

The solid sections the elements had are replaced, and the new ones keep their formulation (reduced
integration, incompatible modes, hybrid). A section that has elements outside the set is refused:
split it first. The old materials stay. Running the command again under the same name replaces what
it made. After a remesh, run it again: the sets list elements of the old mesh.

The reply gives the least, greatest and mean density and modulus, how many elements are at
`min_modulus`, and each group with its modulus, density, volume and number of elements.

## Limits

- The material is isotropic and linear. Bone is neither: this is the stiffness in one mean direction,
  for small loads.
- Each material's mass density is the calibrated density of its group. That is the wet bone's only if
  the calibration gives apparent wet density; for gravity or vibration with another kind, correct it.
- An element larger than a few voxels sees the scan only at its integration points. Keep elements
  near the voxel size, or use second-order ones.
- Surface elements reach into the soft tissue round the bone and read softer than the bone is, by
  the scan's own blur (the partial volume effect). Nothing corrects this.
- NIfTI-2, header and image in two files, colour voxels and a series of volumes are refused. At most
  2²⁸ voxels and 1 GiB unpacked.

## Verified by

`crates/io/src/nifti.rs`: a linear field sampled exactly, placement by the affine map, the quaternion
and the spacing alone, every voxel type, both byte orders, gzip and hostile headers.
`crates/engine/src/cmd/scan_material.rs`: a linear law on a linear density gives each element the
modulus at its middle; a quadratic law gives the closed-form mean, not the value at the mean
density. The tests' scans are made in code. No comparison with an experiment on bone has been made.

## References

- R.W. Cox et al., *A (sort of) new image data format standard: NIfTI-1*, NeuroImage 22 (2004).
- E.F. Morgan, H.H. Bayraktar, T.M. Keaveny, *Trabecular bone modulus–density relationships depend on
  anatomic site*, J. Biomech. 36 (2003) 897–904.
- F. Taddei, E. Schileo, B. Helgason, L. Cristofolini, M. Viceconti, *The material mapping strategy
  influences the accuracy of CT-based finite element models of bones*, Med. Eng. Phys. 29 (2007)
  973–979.
