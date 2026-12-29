# Operators and diagnostics

If you want the narrative workflow before the API details, start with:

- [First radial workflow](../tutorials/first_radial_workflow.md)
- [Recommended atomic setup](../howto/recommended_atomic_setup.md)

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
| --- | --- |
| yes: radial functions, harmonics | `multipole_matrix`, `multipole`, `radial_multipole`, `atomic_operators`, `atomic_ida_operators`, `atomic_ida_density_interaction_matrix`, `atomic_ida_two_electron_problem`, `fullida_dense_payload`, `sliced_ham_payload`, `atomic_hamv6_payload`, `angular_benchmark_exact_hamv6_payload` |
| yes: angular gausslets | `atomic_interaction`, `build_atomic_injected_angular_hf_style_benchmark`, `build_atomic_injected_angular_hfdmrg_hf_adapter`, `build_atomic_injected_angular_hfdmrg_payload`, `build_atomic_injected_angular_small_ed_benchmark`, `build_atomic_fixed_radial_angular_sequence`, `atomic_fixed_radial_angular_level_dense_payload`, `atomic_fixed_radial_legacy_dmrgatom_payload` |
| yes: Cartesian | `cartesian_base_hamiltonian`, `cartesian_residual_gto_mwg_system`, `cartesian_collinear_operators`, `read_cartesian_ida_hamiltonian`, `ordinary_cartesian_product_operators`, `ordinary_cartesian_qiu_white_operators`, `nested_cartesian_operators`, `apply_ordinary_cartesian_corrections`, `ordinary_cartesian_corrected_branch`; the field `pair_sum` of the older nested blocks from `one_center_atomic_full_parent_fixed_block`, `one_center_atomic_legacy_profile_fixed_block`, `bond_aligned_diatomic_nested_fixed_block`, `build_one_center_atomic_full_parent_shell_sequence`, `build_one_center_atomic_legacy_profile_shell_sequence` and `bond_aligned_diatomic_nested_fixed_source` |
| yes: along a chain; across it V uses the densities of the functions | `sliced_vee`, `sliced_row!` |
| yes, and the V that you pass in must be divided too | `egoi_density_density_correction`, `egoi_stationary_hamiltonian_correction`, `ordinary_cartesian_egoi_stationary_correction`; `density_density_restricted_fock` makes a Fock matrix from a divided V |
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
- **It is for gausslets only.** A residual Gaussian enters V as another Gaussian, the one with the same center and widths, divided by
  the integral of that one. (The older functions for two and more atoms copy its V from the nearest gausslet.) `gausslet_range` says
  which functions of a Cartesian basis are gausslets.
- **`integral_weights` gives w** for Cartesian bases and for radial functions. For the function (a, α) of an atom in angular gausslets
  w is `integral_weights(radial)[a] * sqrt(4pi) * angular_moments(angular, 0)[α]`.

## Angular functions and the interaction in an atom

```@docs
evaluate_angular_basis
real_spherical_harmonic
angular_moments
atomic_interaction
```

## Experimental atomic contact integrals

```@docs
atomic_contact_integrals
materialize_atomic_contact_integrals
write_atomic_contact_integrals_jld2
```

## Small doctest

```jldoctest operators_and_diagnostics
julia> using GaussletBases

julia> rb = build_basis(RadialBasisSpec(:G10; rmax = 8.0, mapping = AsinhMapping(c = 0.1, s = 0.2), xgaussian_count = 0));

julia> grid = radial_quadrature(rb; accuracy = :medium);

julia> size(kinetic_matrix(rb, grid)) == (length(rb), length(rb))
true
```

This tiny doctest uses `xgaussian_count = 0` to keep the reference example
lightweight. The recommended public atomic setup still uses the default
`xgaussian` supplement unless you have a specific reason to turn it off.

## Operator conventions and resources

The diagonal-approximation convention and finite Coulomb expansion are
operator-construction inputs, not guarantees of continuum accuracy.

```@docs
AbstractDiagonalApproximation
IntegralDiagonal
position_matrix
coulomb_gaussian_expansion
```

## Bond-aligned QW and Coulomb resources

The QW container is a bond-aligned mapped-product basis built through the
public homonuclear or heteronuclear constructors, not a general geometry type.
Its Coulomb resource is a finite Gaussian expansion, not an exact operator or
a universal-interval accuracy claim.

```@docs
BondAlignedDiatomicQWBasis3D
CoulombGaussianExpansion
```

## Experimental QW geometry diagnostics

These route-specific expert functions return read-only inspection records;
they are neither a general molecular-geometry API nor a stable serialization
schema. For a nested-diatomic source, the diagnostic preserves and inspects
that exact source. The basis overload instead
constructs the normalized nested source through its shared-shell,
endcap/panel, packet, retention, split, and protection controls, so it is
not a lightweight geometry-only query. Its result summarizes geometry and
retention contracts, shell counts and dimensions, actual shared-shell
provenance, fixed dimension, contract audit, and atom-growth anatomy.

The chain and square diagnostics only inspect existing experimental bases.
They report their coordinates, mapped centers, local spacings, mapping kinds,
monotonicity, and symmetry checks; the square also reports x-y center
agreement. They construct no nested source, Hamiltonian, solver input,
arbitrary-orientation model, or heteronuclear model.

```@docs
bond_aligned_diatomic_nested_geometry_diagnostics
bond_aligned_homonuclear_chain_geometry_diagnostics
axis_aligned_homonuclear_square_lattice_geometry_diagnostics
```

## Diagnostics and quadrature

```@docs
basis_diagnostics
radial_quadrature
quadrature_points
quadrature_weights
```

## One-body radial operators

```@docs
overlap_matrix
kinetic_matrix
nuclear_matrix
centrifugal_matrix
multipole_matrix
```

`centrifugal_matrix(rb, grid; l)` is a single fixed-`l` radial block. It is
not yet the full explicit atomic `(l,m)` Hamiltonian. The usual next step is:

```julia
radial_ops = atomic_operators(rb, grid; Z = Z, lmax = 2)
atom = atomic_one_body_operators(radial_ops; lmax = 2)
```

which repeats the fixed-`l` radial blocks over the explicit `YlmChannel` list.

## Radial atomic bundle

```@docs
RadialAtomicOperators
atomic_operators
centrifugal
multipole
```

## Primitive contraction and Gaussian factors

These utilities contract explicit primitive representations and construct
Gaussian factors under the documented basis and grid conventions.

```@docs
contract_primitive_vector
contract_primitive_diagonal
contract_primitive_matrix
gaussian_factor_matrix
gaussian_factor_matrices
```

## Coarse timing controls

Timing controls report execution cost; they do not change numerical policy.

```@docs
@timeg
timing_enabled
timing_live_enabled
set_timing!
set_timing_live!
set_timing_thresholds!
reset_timing_report!
current_timing_report
timing_report
```

## Expert cubature-aligned angular profiles

This opt-in same-size rotation preserves the parent span, not general IDA.
Approximate target whitening must be requested explicitly for arbitrary rules.

```@docs
coiflet_angular_profile
```
