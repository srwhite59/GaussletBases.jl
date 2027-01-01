# Corrections

Changes of h and V that remove errors of the approximation.

## A known density, treated exactly

The manual page [Hartree screening](../manual/reference_density_hartree_screening.md) explains the method.

```@docs
screened_hartree_correction
ScreenedHartreeCorrection
screened_hartree_delta_one_body
screened_hartree_energy_constant
screened_hartree_consistency_error
screened_hartree_field_kind
ExactRepresentedHartreeField
FittedReferenceHartreeField
```

## The pair correction

Two electrons on the same gausslet cannot avoid each other within it. So the energy of a pair comes out too high in a coarse basis. The correction
lowers `V_ii` so that a few pairs get the energy that they have in a complete basis. The manual page [The pair correction](../manual/pair_correction.md)
shows how.

First h is matched to an accurate Hartree–Fock calculation:

```@docs
match_hartree_fock
MatchedHamiltonian
neutral_atom_screening
```

Then the strengths are fitted:

```@docs
onsite_shift
symmetric_sites
group_fractions
onsite_pair_correction
OnsitePairCorrection
localize_orbitals
atomic_hybrids
pair_energies
PairEnergies
missing_pair_energy
fit_onsite_pair_correction
atomic_pair_correction
atomic_pair_energies
```

## Exact repulsion for chosen orbitals

A few orbitals are chosen, for example those of the core. V is changed so that their products get the exact repulsion. This is called EGOI, for exact Gaussian
orbital integrals. Then h is changed so that the chosen orbitals stay the Hartree–Fock solution, which holds for closed shells only. The functions must be orthonormal.

For an older Qiu–White basis, `ordinary_cartesian_projected_gaussian_target` gives
`projected_orbitals`, `exact_target` and `occupations`. Pass them after h and V to
`egoi_stationary_hamiltonian_correction`. Check first that the basis is orthonormal.

**Look at the size of the change.** If it is large, or if large terms cancel, the result is not reliable, even when the chosen orbitals are right.

```@docs
egoi_stationary_hamiltonian_correction
HamiltonianCorrectionResult
egoi_density_density_correction
EGOIDensityDensityCorrectionResult
egoi_target_product_matrix
egoi_target_coulomb_matrix
stationary_fock_one_body_correction
projected_orbital_density
density_density_restricted_fock
ordinary_cartesian_projected_gaussian_target
```
