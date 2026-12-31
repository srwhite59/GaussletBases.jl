# Older constructions

Programs from before the summer of 2026 use these functions. For new work there are better ones, which are named here. A later version of the library will no
longer have most of the names on this page.

## Bases for two like atoms on a full lattice

Today: [`cartesian_base_hamiltonian`](@ref) for two atoms and [`cartesian_collinear_working_basis`](@ref) for more.

```@docs
bond_aligned_homonuclear_qw_basis
```

## Residual Gaussians on a full lattice

Today: [`cartesian_residual_gto_mwg_system`](@ref). The page [The construction of Qiu and White](../algorithms/qiu_white_residual_gaussian_route.md) describes the older
way.

```@docs
ordinary_cartesian_qiu_white_operators
assembled_one_body_hamiltonian
legacy_s_gaussian_data
```

## Nested bases of 2025 and early 2026

Today: [`cartesian_base_hamiltonian`](@ref) with `nesting = :pqs` or `:wl`. The older functions give a nested basis with its matrices, but no function of the
library makes a Hamiltonian with residual Gaussians from it.

```@docs
bond_aligned_diatomic_nested_fixed_block
bond_aligned_diatomic_nested_fixed_source
bond_aligned_diatomic_nested_geometry_diagnostics
one_center_atomic_full_parent_fixed_block
one_center_atomic_legacy_profile_fixed_block
one_center_atomic_nested_structure_diagnostics
one_center_atomic_nested_structure_report
```

## Positions for pictures

Today: [`centers`](@ref) gives the positions of any basis.

```@docs
bond_aligned_diatomic_geometry_payload
bond_aligned_diatomic_source_geometry_payload
```

## A correction for the energy of the 1s electron

It shifts h so that the 1s level of a bare nucleus has the exact energy −Z²/2. Today: added Gaussians, or [Hartree screening](corrections.md).

```@docs
ordinary_cartesian_corrected_branch
HydrogenicCoreBranchCorrectionSpec
```

## Matrices of one stretched row

Examples 25 and 29 use these functions to compare two calculations of the energy of hydrogen.

```@docs
mapped_ordinary_one_body_operators
mapped_cartesian_hydrogen_energy
```
