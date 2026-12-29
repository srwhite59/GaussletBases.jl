# Atoms and molecules in Cartesian gausslets

The manual page [Molecules and chains](../manual/molecules.md) shows how these functions work together and what the settings mean.

## One atom, or two equal atoms

```@docs
cartesian_residual_gto_mwg_system
cartesian_base_hamiltonian
CartesianIDAHamiltonian
one_body_hamiltonian
nuclear_repulsion
```

## Nuclei on a line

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

```@docs
legacy_atomic_gaussian_supplement
legacy_bond_aligned_diatomic_gaussian_supplement
legacy_bond_aligned_heteronuclear_gaussian_supplement
LegacyAtomicGaussianSupplement
LegacyAtomicGaussianShell
LegacyBondAlignedDiatomicGaussianSupplement
LegacyBondAlignedHeteronuclearGaussianSupplement
CartesianGaussianShellSupplementRepresentation3D
CartesianGaussianShellOrbitalRepresentation3D
```

## Long chains of hydrogen atoms

One function for each plane across the chain. The matrices are not stored in full: `H[i, j]`, `mul!` and `sliced_row!` compute what is asked for. Do not
change the arrays inside a chain.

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
