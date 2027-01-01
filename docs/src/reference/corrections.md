# Corrections

These calls change h and V to remove errors of the approximation. h is the matrix of the kinetic energy and the attraction by the nuclei.
V is the repulsion of the electrons with two indices, [divided by the integrals](interaction.md) of the functions. Both are in Ha.
Lengths are in bohr, energies in hartree (Ha), and Gaussian exponents in bohr⁻². The examples on this page continue one another.
They use a small basis for helium:

```jldoctest corrections
julia> using GaussletBases, LinearAlgebra

julia> nuclei = (; atom_symbols = ["He"], nuclear_charges = [2.0], atom_locations = [(0.0, 0.0, 0.0)],
                   nup = 1, ndn = 1);

julia> helium = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 3, core_spacing = 0.3, radius = 6.0),
                                                  supplement = (; basis_by_center = ["cc-pVTZ"], lmax = 0));

julia> h, V = one_body_hamiltonian(helium.hamiltonian), helium.hamiltonian.electron_electron_ida;

julia> round(eigmin(Symmetric(h)); digits = 2)                    # He⁺
-2.0
```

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

A calculation has two steps. [`match_hartree_fock`](@ref) changes h to fit an accurate Hartree–Fock calculation, and then
[`fit_onsite_pair_correction`](@ref) finds the strengths λ. The examples here only show the parts of these steps.

The first part is the screening by neutral atoms. It is computed here, but h stays as it is. The atoms come from PySCF, or from your own orbitals
in Gaussians. Here the "atom" has both electrons in a single Gaussian of the basis, exp(−ζr²), whose self-repulsion (ρ₀|ρ₀) = 8√(ζ/π) is known:

```jldoctest corrections
julia> ζ = 0.6669;

julia> shape = CartesianGaussianShellOrbitalRepresentation3D("1s", (0, 0, 0), (0.0, 0.0, 0.0), [ζ], [1.0],
                                                             :axiswise_normalized_cartesian_gaussian);

julia> gaussian = CartesianGaussianShellSupplementRepresentation3D(:one_gaussian, [shape], (;));

julia> orbital = ExternalGTOOrbitalSpinBlock(:restricted, ones(1, 1), [2.0]);      # coefficients, electrons

julia> atom = ExternalGTOOrbitalPacket(gaussian, ones(1, 1), orbital);             # with the overlap matrix

julia> screening = neutral_atom_screening(helium, [atom]);

julia> n = 2 .* vec(gto_overlap_matrix(helium, gaussian)) .^ 2;                    # its electrons on each function

julia> isapprox(screened_hartree_energy_constant(screening), (dot(n, V, n) - 8sqrt(ζ / pi)) / 2; atol = 1e-6)
true

julia> screened_hartree_field_kind(screening), abs(screened_hartree_consistency_error(screening)) < 1e-6
(:fitted_reference, true)
```

```@docs
match_hartree_fock
MatchedHamiltonian
neutral_atom_screening
```

The second part is the change `V_ii + λ_i b_i` of V. Here λ = 0.5 is only chosen, not fitted:

```jldoctest corrections
julia> gausslets = gausslet_range(helium);

julia> sites = symmetric_sites(centers(helium); mirror = true);

julia> all(V[i, i] ≈ V[j, j] for i in gausslets, j in gausslets if sites[i] == sites[j])
true

julia> group_fractions([2 0; 1 1; 0 0]) == [1 0; 0.5 0.5; 0 0]    # the electrons of two groups on three functions
true

julia> b = onsite_shift(V, integral_weights(helium); gausslets);

julia> λ = 0.5;

julia> onsite_pair_correction(V, λ .* b).interaction ≈ V + λ * Diagonal(b)
true
```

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

`density_density_restricted_fock` makes one Fock matrix for closed shells, from h, a V with two indices and a density. Hartree–Fock repeats this until
the density no longer changes:

```jldoctest corrections
julia> function hartree_fock(h, V)                                # two electrons
           D = zero(h)
           for step in 1:100
               F = density_density_restricted_fock(h, V, D)
               previous, D = D, projected_orbital_density(eigvecs(Symmetric(F))[:, 1:1], [2.0])
               norm(D - previous) < 1e-8 && return tr(D * (h + F)) / 2
           end
           error("not converged")
       end;

julia> round(hartree_fock(h, V); digits = 3)                      # the limit is -2.862 Ha
-2.857
```

Now the orbital exp(−ζr²) from above gets its exact repulsion 2√(ζ/π):

```jldoctest corrections
julia> Q = normalize(gto_overlap_matrix(helium, gaussian));       # one column for each chosen orbital

julia> exact = egoi_target_coulomb_matrix(gaussian_coulomb_pair_matrix(gaussian), ones(1, 1));

julia> exact ≈ [2sqrt(ζ / pi);;]
true

julia> P = egoi_target_product_matrix(Q);

julia> V_exact = egoi_density_density_correction(V, Q, exact).interaction_matrix;

julia> P' * V_exact * P ≈ exact
true
```

And h changes so that the orbital is the Hartree–Fock solution. `egoi_stationary_hamiltonian_correction` does both steps in one call:

```jldoctest corrections
julia> F = density_density_restricted_fock(h, V_exact, projected_orbital_density(Q, [2.0]));

julia> change = stationary_fock_one_body_correction(F, Q);

julia> change.fock_matrix * Q ≈ Q * (Q' * F * Q)                  # an eigenvector with the same energy
true

julia> both = egoi_stationary_hamiltonian_correction(h, V, Q, exact, [2.0]);

julia> both.one_body_hamiltonian ≈ h + change.one_body_delta && both.interaction_matrix ≈ V_exact
true
```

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
