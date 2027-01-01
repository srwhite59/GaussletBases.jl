# Atoms in spherical harmonics

The manual page [Atoms](../manual/atoms.md) shows how these functions work together.
Lengths are in bohr, energies in hartree (Ha), and Gaussian exponents in bohr⁻². The examples on this page continue one another.

```jldoctest atoms
julia> using GaussletBases, LinearAlgebra

julia> stretch = AsinhMapping(c = 0.1, s = 0.2);

julia> radial = build_basis(RadialBasisSpec(:G10; rmax = 20.0, mapping = stretch));

julia> matrices = atomic_operators(radial, radial_quadrature(radial); Z = 1.0, lmax = 1);

julia> hydrogen = atomic_one_body_operators(matrices; lmax = 1);

julia> size(hydrogen.hamiltonian, 1) == 4 * length(radial)     # one s and three p for each
true
```

## Radial functions and their grid

An orbital of your own becomes a vector with one coefficient for each radial function. This is the 1s orbital of hydrogen. Its reduced radial
function, r times the radial part, is 2r exp(−r):

```jldoctest atoms
julia> grid = radial_quadrature(radial);

julia> r, weights = quadrature_points(grid), quadrature_weights(grid);

julia> orbital = evaluate_basis(radial, r)' * (weights .* 2r .* exp.(-r));

julia> round(norm(orbital); digits = 6)                          # the basis holds all of it
1.0
```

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

The matrices belong to orthonormal functions, and V is already divided by the integrals. So energies are plain sums over coefficients:

```jldoctest atoms
julia> h = kinetic_matrix(radial, grid) + nuclear_matrix(radial, grid; Z = 1.0);

julia> round(dot(orbital, h, orbital); digits = 6)               # -1/2 Ha
-0.5

julia> V = multipole_matrix(radial, grid; L = 0);                # also multipole(matrices, 0)

julia> round(dot(orbital .^ 2, V, orbital .^ 2); digits = 6)     # two electrons in 1s repel with 5/8 Ha
0.625
```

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

A *channel* is a harmonic (l, m). The rows and columns of h that belong to one harmonic are an independent block,
here with the lowest energy −1/8 Ha of 2p:

```jldoctest atoms
julia> println([(channel.l, channel.m) for channel in ylm_channels(1)])
[(0, 0), (1, -1), (1, 0), (1, 1)]

julia> rows = channel_range(hydrogen, YlmChannel(1, 0));

julia> round(eigmin(Symmetric(hydrogen.hamiltonian[rows, rows])); digits = 4)
-0.125

julia> hydrogen.hamiltonian[rows, rows] == channel_hamiltonian(hydrogen, YlmChannel(1, 0))
true

julia> channel_overlap(hydrogen, YlmChannel(1, 0)) ≈ I
true
```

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

## Matrices with spherical harmonics

```jldoctest atoms
julia> helium = atomic_ida_operators(atomic_operators(radial, grid; Z = 2.0, lmax = 1); lmax = 1);

julia> s, p = YlmChannel(0, 0), YlmChannel(1, 0);

julia> gaunt_coefficient(helium, 1, 0, p, s) ≈ 1 / sqrt(4pi)     # ∫ Y₁₀ Y₁₀ Y₀₀ dΩ
true

julia> n = length(radial);                                       # the s functions come first

julia> atomic_ida_density_interaction_matrix(helium)[1:n, 1:n] ≈ V
true
```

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

`uhf_scf` is the normal way. It stops when the energy and the densities no longer change. Look at `converged` before you use the result:

```jldoctest atoms
julia> atom = uhf_scf(helium; nalpha = 1, nbeta = 1);

julia> atom.converged, round(atom.energy; digits = 5)            # the Hartree–Fock limit in Ha
(true, -2.86168)
```

With `uhf_step` you can look inside. It makes one step without damping. With densities of zero the first Fock matrix is h, so the first
step puts both electrons into the 1s orbital of He⁺:

```jldoctest atoms
julia> up, down = zeros(4n, 4n), zeros(4n, 4n);

julia> for step in 1:50
           next = uhf_step(helium, up, down; nalpha = 1, nbeta = 1)
           global up, down = next.density_alpha, next.density_beta
           next.residual < 1e-10 && break                        # the change of the densities
           step == 50 && error("not converged")
       end

julia> isapprox(uhf_energy(helium, up, down), atom.energy; atol = 1e-8)
true

julia> energies, C = eigen(Symmetric(fock_matrix_alpha(helium, up, down)));

julia> round(energies[1]; digits = 3)                            # the energy of the occupied orbital
-0.918

julia> density_matrix(C[:, 1]) ≈ up
true

julia> fock_matrix_beta(helium, up, down) ≈ fock_matrix_alpha(helium, up, down)      # a closed shell
true
```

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

For small bases. The matrices are stored in full. Here both electrons of helium may use all s functions. The exact energy for that is
−2.879029 Ha:

```jldoctest atoms
julia> pair = atomic_ida_two_electron_problem(helium; orbital_indices = 1:n);

julia> round(ground_state_energy(pair); digits = 5)
-2.87903

julia> energies, states = eigen(Symmetric(pair.hamiltonian), 1:1);

julia> apply_hamiltonian(pair, states[:, 1]) ≈ energies[1] * states[:, 1]
true

julia> ψ = reshape(states[:, 1], n, n);                          # a row for each orbital of one electron

julia> ψ ≈ ψ'                                                    # a singlet
true
```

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

```jldoctest atoms
julia> paper = build_paper_parity_radial_basis(; rmax = 20.0, mapping = stretch);

julia> points = radial_quadrature(paper);

julia> h = kinetic_matrix(paper, points) + nuclear_matrix(paper, points; Z = 1.0);

julia> round(eigmin(Symmetric(h)); digits = 6)                   # hydrogen
-0.5
```

```@docs
build_paper_parity_radial_basis
radial_boundary_prototype
radial_boundary_prototype_names
RadialBoundaryPrototype
```
