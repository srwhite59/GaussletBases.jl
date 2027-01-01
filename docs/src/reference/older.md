# Older constructions

These calls are used in examples 25 and 38. Lengths are in bohr, energies in hartree (Ha), and Gaussian exponents in bohr⁻².

## Residual Gaussians on a full lattice

Example 38 builds the Hamiltonian of one atom by [the method of Qiu and White](../algorithms/qiu_white_residual_gaussian_route.md).
For a nested basis with added Gaussians use [`cartesian_residual_gto_mwg_system`](@ref).

```jldoctest older
julia> using GaussletBases, LinearAlgebra

julia> row = build_basis(MappedUniformBasisSpec(:G10; count = 7, mapping = AsinhMapping(c = 0.2, s = 0.5)));

julia> gaussians = legacy_s_gaussian_data("He", "cc-pVTZ");

julia> atom = ordinary_cartesian_qiu_white_operators(row, gaussians; Z = 2.0);

julia> round(eigmin(Symmetric(atom.one_body_hamiltonian)); digits = 2)          # He⁺
-2.0

julia> target = ordinary_cartesian_projected_gaussian_target(atom, gaussians, [0.0; 1.0; 0.0;;]);

julia> target.exact_target ≈ [2sqrt(0.6669 / pi);;]               # the repulsion in the second Gaussian, exp(-0.6669 r²)
true
```

```@docs
ordinary_cartesian_qiu_white_operators
legacy_s_gaussian_data
```

## Matrices of one stretched row

Example 25 uses these functions to compare two calculations of the energy of hydrogen.

```@docs
mapped_ordinary_one_body_operators
mapped_cartesian_hydrogen_energy
```
