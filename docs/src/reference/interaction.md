# The repulsion V

## Is V divided by the integrals?

In gausslets the repulsion of the electrons needs only two indices. Between the functions `φ_i(r)` of a Cartesian basis it is

    V_ij = ∫∫ φ_i(r) φ_j(r′) / |r − r′| d³r d³r′ / (w_i w_j),    w_i = ∫ φ_i(r) d³r.

In an atom with angular gausslets the functions are `χ_a(r)/r · φ_α(Ω)`. The formula is the same, with `χ_a(r) φ_α(Ω)` in place
of `φ_i(r)` and dr dΩ in place of d³r. With spherical harmonics only the radial part of V is divided, by the integrals `∫ χ_a(r) dr`,
and the angular part has four indices. `atomic_ida_density_interaction_matrix` and the files keep only its diagonal terms.

`V_ij` is the energy of the repulsion between one electron in `φ_i` and another in `φ_j`. The double integral without the division
is a different matrix. A program runs with either, so it is easy to mix up the two. To see which one you have, look at two
functions that are far apart compared with their widths. For localized functions the divided `V_ij` is close to one over the
distance of their centers. For two s functions of an atom it is close to one over the larger of the two radii.

| Is V divided by `w_i w_j`? | Public functions that return V, or its radial part |
| :--- | :--- |
| yes: radial functions, harmonics | `multipole_matrix`, `multipole`, `radial_multipole`, `atomic_operators`, `atomic_ida_operators`, `atomic_ida_density_interaction_matrix`, `atomic_ida_two_electron_problem`, `fullida_dense_payload`, `sliced_ham_payload`, `atomic_hamv6_payload`, `angular_benchmark_exact_hamv6_payload` |
| yes: angular gausslets | `atomic_interaction`, `atomic_gausslet_system`, `build_atomic_injected_angular_hf_style_benchmark`, `build_atomic_injected_angular_hfdmrg_hf_adapter`, `build_atomic_injected_angular_hfdmrg_payload`, `build_atomic_injected_angular_small_ed_benchmark`, `build_atomic_fixed_radial_angular_sequence`, `atomic_fixed_radial_angular_level_dense_payload`, `atomic_fixed_radial_legacy_dmrgatom_payload` |
| yes: Cartesian | `cartesian_base_hamiltonian`, `cartesian_residual_gto_mwg_system`, `cartesian_collinear_operators`, `read_cartesian_ida_hamiltonian`, `ordinary_cartesian_product_operators`, `ordinary_cartesian_qiu_white_operators`, `nested_cartesian_operators`, `apply_ordinary_cartesian_corrections`, `ordinary_cartesian_corrected_branch`; in older nested bases `result.pair_sum` from `one_center_atomic_full_parent_fixed_block` and `one_center_atomic_legacy_profile_fixed_block`, `result.fixed_block.pair_sum` from `bond_aligned_diatomic_nested_fixed_block`, `result.packet.pair_sum` from `build_one_center_atomic_full_parent_shell_sequence` and `build_one_center_atomic_legacy_profile_shell_sequence`, and `source.sequence.packet.pair_sum` from `bond_aligned_diatomic_nested_fixed_source` |
| yes: along a chain; across it V uses the densities of the functions | `sliced_vee`, `sliced_row!` |
| yes, and the V that you pass in must be divided too | `egoi_density_density_correction`, `egoi_stationary_hamiltonian_correction`, `ordinary_cartesian_egoi_stationary_correction`, `screened_hartree_correction`, `ordinary_cartesian_vee_expectation`, `match_hartree_fock` (V stays as it was), `onsite_pair_correction`, `fit_onsite_pair_correction` and `atomic_pair_correction`; `density_density_restricted_fock` makes a Fock matrix from a divided V |
| only with `divide_by_integrals = true` | `angular_moments`, from which `atomic_interaction` makes the angular part of V |
| no: integrals with four orbitals | `gaussian_coulomb_pair_matrix`, `egoi_target_coulomb_matrix`, `ordinary_cartesian_projected_gaussian_target` |
| no 1/r in them | `atomic_contact_integrals`, `materialize_atomic_contact_integrals` |

The files with a Hamiltonian say it too: `meta/manifest/interaction/divided_by_integrals` for atoms, and
`interaction_divided_by_integrals` for Cartesian bases. It is `true` in every file that the library writes. Files of the versions
0.2.0 and 0.2.1 lack the entry, but their V is divided as well.

## V between new functions

Combine gausslets to new functions `φ_f = Σ_i C_if φ_i`. They have integrals of their own. So V goes over to them in another way than
a one-electron matrix:

    V_fg = Σ_ij C_if w_i V_ij w_j C_jg / (w_f w_g),    w_f = Σ_i C_if w_i.

- **This is for functions that are localized like the old ones,** each with an integral `w_f` that is not small. It is wrong for
  orbitals. For the 1s orbital of hydrogen it gives half the right repulsion, and for a p orbital, whose integral is zero, nonsense.
  Two electrons in the orbital `Σ_i c_i φ_i` repel each other with `Σ_ij c_i² V_ij c_j²`.
- **It is for gausslets only.** A residual Gaussian enters V as another Gaussian, divided by the integral of that one. The squares of the two
  have the same center and the same widths. (The older functions for two and more atoms copy its V from the nearest gausslet, if you do not
  choose otherwise.) `gausslet_range` says which functions of a Cartesian basis are gausslets.
- **`integral_weights` gives w** for Cartesian bases and for radial functions. For the function (a, α) of an atom in angular gausslets
  w is `integral_weights(radial)[a] * sqrt(4pi) * angular_moments(angular, 0)[α]`. The pair correction needs the integral over the volume
  instead, with `∫ χ_a r dr` in place of `∫ χ_a dr`, and `integral_weights` of an [`AtomicGaussletSystem`](@ref) gives that one.

## The approximation

```@docs
IntegralDiagonal
AbstractDiagonalApproximation
```

## 1/r as a sum of Gaussians

```@docs
coulomb_gaussian_expansion
CoulombGaussianExpansion
```

## Exact integrals of Gaussian orbitals

For tests and for corrections in small spaces. The table has N⁴ numbers.

```@docs
gaussian_coulomb_pair_matrix
gaussian_coulomb_pair_index
```
