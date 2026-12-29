# Orbitals from elsewhere

How to bring orbitals into a gausslet basis. From one Cartesian basis to another this works only for the [older bases](older.md).

## Overlaps

```@docs
gto_overlap_matrix
gto_occupancy_matrix
cross_overlap
```

## From PySCF

The manual page [Orbitals from PySCF](../manual/external_cartesian_gto_transfer.md) shows the whole way.

The fingerprints are hashes of the exact numbers in a file. They tell whether two files are the same, not whether a file is right. A wrong order or
normalization of the Gaussians shows in the overlap `S_GG`, which the import computes again. An exchange of directions that is the same in all shells of a
single atom, such as `d_xy` for `d_xz`, does not show there.

```@docs
read_external_cartesian_gto_packet
import_external_gto_orbitals
closest_external_gto_determinant
ExternalGTOOrbitalPacket
ExternalGTOOrbitalSpinBlock
ExternalGTOOrbitalImportResult
ExternalGTOOrbitalSpinImport
external_gto_ordering_fingerprint
external_gto_overlap_fingerprint
```

## From one Cartesian basis to another

These functions work only for the [older bases](older.md). For the results of `cartesian_base_working_basis`,
`cartesian_residual_gto_mwg_system` and `cartesian_collinear_working_basis` the library has no such function yet.

```@docs
basis_projector
transfer_orbitals
CartesianBasisProjector3D
CartesianBasisTransferDiagnostics
CartesianOrbitalTransferResult
CartesianBasisRepresentation3D
CartesianBasisMetadata3D
```

## From radial functions to Cartesian Gaussians

An atomic orbital in radial functions is fitted by Gaussians. These can then be added to a Cartesian basis or projected onto it.

```@docs
fit_radial_ylm_to_solid_harmonic_gto
evaluate_radial_ylm_gto_fit
radial_ylm_fit_cartesian_gto_adapter
project_radial_ylm_gto_adapter_to_cartesian
project_cartesian_gto_to_supplement_subspace
RadialYlmSolidHarmonicGTOFit
RadialYlmCartesianGTOAdapter
RadialYlmCartesianProjectionResult
CartesianGTOSubspaceProjectionResult
```
