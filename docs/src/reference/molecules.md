# Atoms and molecules in Cartesian gausslets

The manual page [Molecules and chains](../manual/molecules.md) shows how these functions work together and what the settings mean.
Lengths are in bohr, energies in hartree (Ha), and Gaussian exponents in bohr⁻². The examples with the prompt `julia>` continue one another.

## One atom, or two atoms

```@docs
cartesian_residual_gto_mwg_system
cartesian_base_hamiltonian
CartesianIDAHamiltonian
one_body_hamiltonian
nuclear_repulsion
```

## Nuclei on a line

H₂⁺ at 2 bohr in a small basis, without and with Gaussians. The exact energy is −0.6026 Ha:

```jldoctest molecules
julia> using GaussletBases, LinearAlgebra

julia> z, Z, expansion = [-1.0, 1.0], [1.0, 1.0], coulomb_gaussian_expansion();

julia> working = cartesian_collinear_working_basis(z, Z; q = 3, expansion);

julia> energy(ham) = eigmin(Symmetric(one_body_hamiltonian(ham))) + nuclear_repulsion(ham);

julia> round(energy(cartesian_collinear_operators(working, z, Z; expansion)); digits = 3)
-0.585

julia> nuclei = [(0.0, 0.0, -1.0), (0.0, 0.0, 1.0)];

julia> gaussians = legacy_bond_aligned_diatomic_gaussian_supplement("H", "cc-pVTZ", nuclei; lmax = 1);

julia> supplement = basis_representation(gaussians);

julia> ion = cartesian_residual_gto_mwg_system(working, z, Z; supplement, expansion);

julia> round(energy(ion.hamiltonian); digits = 3)
-0.602
```

```@docs
cartesian_collinear_working_basis
cartesian_collinear_operators
```

## The functions, and your own potential

A Cartesian basis, with or without residual Gaussians, gives the values of its functions at any points, their mean
positions, their integrals, and the matrices of x, y, z and of any potential U(x, y, z). So a new problem with one electron
needs no new code in the library:

```julia
using GaussletBases, LinearAlgebra

system = (; atom_symbols = ["H"], nuclear_charges = [1.0], atom_locations = [(0.0, 0.0, 0.0)],
            nup = 1, ndn = 0)
basis = (; core_spacing = 0.3, radius = 10.0, q = 5)
functions = cartesian_base_working_basis(system; basis)
kinetic = cartesian_base_hamiltonian(system; basis).kinetic
H = kinetic + potential_matrix(functions, (x, y, z) -> (x^2 + y^2 + z^2) / 2)
println(eigmin(Symmetric(H)), " Ha")
```

The lowest eigenvalue of this H is 1.5010 Ha. The exact energy is 1.5 Ha.
[`42_your_own_potential.jl`](https://github.com/srwhite59/GaussletBases.jl/blob/main/examples/42_your_own_potential.jl)
also has a screened nucleus and an atom in an electric field.

`evaluate_basis`, `centers` and `integral_weights` work for these bases too. They are described with
[the rows of gausslets](one_dimension.md).

```@docs
position_matrices
potential_matrix
gausslet_range
cartesian_base_working_basis
```

## Gaussian basis sets

The names begin with `legacy` because the file format is an old one. The sets themselves are the usual ones.

```jldoctest molecules
julia> hydride = legacy_bond_aligned_heteronuclear_gaussian_supplement("Li", "cc-pVTZ", "H", "cc-pVTZ", nuclei; lmax = 1);

julia> last(basis_representation(hydride).orbitals).center        # those of the first nucleus come first
(0.0, 0.0, 1.0)

julia> equal = legacy_bond_aligned_heteronuclear_gaussian_supplement("H", "cc-pVTZ", "H", "cc-pVTZ", nuclei; lmax = 1);

julia> gto_overlap_matrix(working, equal) ≈ gto_overlap_matrix(working, gaussians)
true
```

```@docs
legacy_atomic_gaussian_supplement
legacy_bond_aligned_diatomic_gaussian_supplement
legacy_bond_aligned_heteronuclear_gaussian_supplement
LegacyBondAlignedHeteronuclearGaussianSupplement
CartesianGaussianShellSupplementRepresentation3D
CartesianGaussianShellOrbitalRepresentation3D
```

## Long chains of hydrogen atoms

One function for each plane across the chain. The matrices are not stored in full: `H[i, j]`, `mul!` and `sliced_row!` compute what is asked for. Do not
change the arrays inside a chain.

```jldoctest molecules
julia> chain = sliced_hydrogen_chain(5; R = 1.8, spacing = 0.6, left_padding = 3.6);

julia> h, V = sliced_h1(chain), sliced_vee(chain);

julia> sliced_row!(zeros(size(V, 2)), V, 3) ≈ Matrix(V)[3, :]
true

julia> band = sliced_h1_bandwidth(chain);

julia> all(h[i, j] == 0 for i in axes(h, 1), j in axes(h, 2) if abs(i - j) > band)
true

julia> x = ones(size(h, 2));

julia> mul!(similar(x), h, x) ≈ Matrix(h) * x
true
```

```@docs
sliced_hydrogen_chain
SlicedHydrogenChain
sliced_h1
sliced_h1_bandwidth
sliced_vee
sliced_row!
```

## The H₂⁺ table of the paper

The two kinds of shells for the same settings, as in *Projected q-Shells for Nested Gausslet Bases*.

```@docs
pqs_h2plus_comparison
PQSH2PlusComparison
PQSH2PlusRow
```
