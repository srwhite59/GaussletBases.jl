# Older constructions

These calls are used in examples 25, 29 and 38.

## Residual Gaussians on a full lattice

Example 38 builds the Hamiltonian of one atom by [the method of Qiu and White](../algorithms/qiu_white_residual_gaussian_route.md).
For a nested basis with added Gaussians use [`cartesian_residual_gto_mwg_system`](@ref).

```@docs
ordinary_cartesian_qiu_white_operators
legacy_s_gaussian_data
```

## Matrices of one stretched row

Examples 25 and 29 use these functions to compare two calculations of the energy of hydrogen.

```@docs
mapped_ordinary_one_body_operators
mapped_cartesian_hydrogen_energy
```
