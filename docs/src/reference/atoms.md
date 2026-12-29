# Atoms in spherical harmonics

The manual page [Atoms](../manual/atoms.md) shows how these functions work together.

```jldoctest atoms
julia> using GaussletBases

julia> radial = build_basis(RadialBasisSpec(:G10; rmax = 8.0, mapping = AsinhMapping(c = 0.1, s = 0.2)));

julia> matrices = atomic_operators(radial, radial_quadrature(radial); Z = 1.0, lmax = 1);

julia> hydrogen = atomic_one_body_operators(matrices; lmax = 1);

julia> size(hydrogen.hamiltonian, 1) == 4 * length(radial)     # one s and three p functions for each radial function
true
```

## Radial functions and their grid

```@docs
RadialBasisSpec
RadialBasis
recommended_xgaussians
radial_quadrature
RadialQuadratureGrid
quadrature_points
quadrature_weights
```

## Radial matrices

```@docs
atomic_operators
RadialAtomicOperators
centrifugal
multipole
overlap_matrix
kinetic_matrix
nuclear_matrix
centrifugal_matrix
multipole_matrix
```

## One electron with harmonics

A *channel* is a harmonic (l, m).

```@docs
atomic_one_body_operators
AtomicOneBodyOperators
ylm_channels
YlmChannel
YlmChannelSet
channel_range
channel_hamiltonian
channel_overlap
```

## The repulsion between the electrons

```@docs
atomic_ida_operators
AtomicIDAOperators
orbitals
AtomicOrbital
radial_multipole
angular_kernel
gaunt_tensor
gaunt_coefficient
atomic_ida_density_interaction_matrix
```

## Hartree–Fock

```@docs
uhf_scf
uhf_step
uhf_energy
density_matrix
direct_matrix
exchange_matrix
fock_matrix
fock_matrix_alpha
fock_matrix_beta
```

## Two electrons exactly

For small bases. The matrices are stored in full.

```@docs
atomic_ida_two_electron_problem
AtomicIDATwoElectronProblem
AtomicIDATwoElectronState
two_electron_states
ground_state_energy
lanczos_ground_state
apply_hamiltonian
apply_overlap
```

## The basis of the paper

*Radial Gausslets* used functions that were made once with 77 digits and are stored in the library: 24 odd combinations, 6 even ones and two
Gaussians, orthonormal and localized, for a row with spacing 1. With `rmax` the plain gausslets of the row follow. They do not reach the
nucleus, so nothing has to be made orthogonal again. The two Gaussians have the widths 0.09358986806 and 0.02357750369. `RadialBasisSpec` rounds them to
0.0936 and 0.0236.

```@docs
build_paper_parity_radial_basis
radial_boundary_prototype
radial_boundary_prototype_names
RadialBoundaryPrototype
```
