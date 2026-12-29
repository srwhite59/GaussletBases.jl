# First steps

This page leads from the installation to the energies of a helium atom and a hydrogen molecule, and on to a calculation of your
own. At the end it says which settings give which error, and what the library cannot do yet.

Energies are in hartree (Ha; 1 mHa is 0.001 Ha) and lengths in bohr. Paste the programs into Julia one after the other, or into one
file. They use each other's results.

## Installation

You need [Julia](https://julialang.org/downloads/), version 1.10 or newer. Then, in Julia:

```
using Pkg
Pkg.add(url = "https://github.com/srwhite59/GaussletBases.jl")
```

This takes a minute or two, because the most used functions of the library are compiled now and not later.

## What a gausslet is

A gausslet is a smooth function, made from a row of Gaussians of equal width. It has two properties that seldom come together:

- Neighbors are orthogonal, although each one is localized around its own point.
- Each one acts like a point of a grid. A gausslet times a smooth function f(x), integrated over x, gives f at the center of the
  gausslet times a number w, the integral of the gausslet.

So one function does the work of an orbital and of a grid point. This makes the repulsion between electrons simple. In a usual
orbital basis with N functions it is a table (ij|kl) with N⁴ numbers. With gausslets a matrix `V_ij` with N² numbers is enough. `V_ij` is
the repulsion of an electron in function i and one in function j. It is an approximation, which gets better as the functions stand closer
together.

Around a nucleus the functions must be closer together than far away. For that the row is stretched, and the gausslets stay
orthogonal.

![Two rows of gausslets](assets/gausslets.svg)

## An atom

The functions of an atom are radial gausslets times spherical harmonics. This is the Hartree–Fock energy of helium:

```julia
using GaussletBases, LinearAlgebra

Z = 2.0
s = 0.2
stretch = AsinhMapping(c = s / (2Z), s = s)
radial = build_basis(RadialBasisSpec(:G10; rmax = 20.0, mapping = stretch))
matrices = atomic_operators(radial, radial_quadrature(radial); Z = Z, lmax = 0)
helium = uhf_scf(atomic_ida_operators(matrices; lmax = 0); nalpha = 1, nbeta = 1)
println(length(radial), " radial functions, energy ", helium.energy, " Ha, converged: ",
        helium.converged)
```

It prints −2.8616799956 Ha, with 36 functions. The exact Hartree–Fock energy is the same to all these digits.

- `c` is the step of the row at the nucleus, here 0.05 bohr. Farther out, at a distance r, neighbors are about s·r apart. `s = 0.2`
  with `c = s / (2Z)` serves every atom.
- `rmax` is how far the row reaches. The last function sits there or up to one step beyond it.
- `lmax` is the largest angular momentum of the harmonics.

For neon take `Z = 10.0`, `lmax = 1` in both places, and five electrons of each spin. The result is −128.547098 Ha, again the exact
Hartree–Fock energy to these digits.

## A molecule

For molecules the functions are products of gausslets along x, y and z. Near the nuclei they form a fine lattice. Farther out they
are combined into shells, one around the other, so that only a few functions sit far from the nuclei. A few Gaussians from an
ordinary basis set are added at each nucleus, where the density has a sharp peak.

```julia
nuclei = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
            atom_locations = [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)], nup = 1, ndn = 1)
basis = (; q = 5, core_spacing = 0.3, xmax_parallel = 10.7, xmax_transverse = 10.0)
gaussians = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1)

molecule = cartesian_residual_gto_mwg_system(nuclei; basis, supplement = gaussians)
h = one_body_hamiltonian(molecule.hamiltonian)          # kinetic energy and the nuclei
V = molecule.hamiltonian.electron_electron_ida          # repulsion between the electrons
E_nuclei = nuclear_repulsion(molecule.hamiltonian)
println(size(h, 1), " functions")
```

The calls for nuclei on a line, and a few others, also print how long their parts take. `set_timing_live!(false)` turns this off.

Three short words stand in many names. `ida` is the integral diagonal approximation, which makes V a matrix with two indices. `gto` means
Gaussian orbitals, such as those of cc-pVTZ. `mwg` means matched-width Gaussians, which stand for the added functions in V. `:G10`, further
up, is the family of gausslets that the papers use.

- `q` is the number of functions along an edge of a shell. It is the main setting: a larger q means more functions and,
  from q = 5 on, a smaller error ([Which settings give which error](@ref)).
- `core_spacing` is the distance between neighbors at a nucleus. The usual choice is 1.2/(Z(q − 1)) for odd q and 1.2/(Zq) for even q.
- `xmax_parallel` and `xmax_transverse` say how far the box reaches from the middle of the molecule, along its axis and across it.
- `lmax = 1` takes the s and p functions of the basis set.
- `nup` and `ndn` are the numbers of electrons with spin up and down. h and V do not depend on them.

Now h and V are two matrices, 945 by 945, and every method that you know can start from them. Hartree–Fock for two electrons is a
short loop. Both electrons are in one orbital c, and each one feels the density of the other, `c .^ 2`:

```julia
lowest(A) = eigen(Symmetric(A), 1:1).vectors[:, 1]

function hartree_fock(h, V)
    c = lowest(h)
    for step in 1:200
        F = h + Diagonal(V * c .^ 2)
        if norm(F * c - dot(c, F, c) * c) < 1e-8          # c is an eigenvector of F
            return (; energy = 2 * dot(c, h, c) + dot(c .^ 2, V, c .^ 2), c, F)
        end
        c = lowest(F - c * c' / 2)
    end
    error("Hartree-Fock did not converge")
end

hf = hartree_fock(h, V)
println("Hartree-Fock: ", hf.energy + E_nuclei, " Ha")
```

This gives −1.13325 Ha. The exact Hartree–Fock energy at this distance is −1.13363 Ha. The term `- c * c' / 2` lowers the energy of the
orbital c by half a hartree. It does not change the result, but without it the steps are too large for a long bond.

## Both electrons exactly

The wave function of two electrons is a matrix: ψ[i, j] is the amplitude for one electron in function i and the other in j. Because V
has only two indices, the Hamiltonian acts on it as `h * ψ + ψ * h + V .* ψ`. The last product is taken element by element. So the
exact ground state of this h and V takes one second:

```julia
function two_electrons(h, V, hf)
    e, U = eigen(Symmetric(hf.F))
    u = V * hf.c .^ 2
    W = V .- u .- u'                # the part of the repulsion that Hartree-Fock leaves out
    ψ, E = hf.c * hf.c', hf.energy
    for step in 1:100
        ψ = -U * ((U' * (W .* ψ) * U) ./ (e .+ e' .- E)) * U'
        ψ /= norm(ψ)
        previous, E = E, 2 * dot(ψ, h * ψ) + dot(ψ, V .* ψ)
        abs(E - previous) < 1e-9 && return (; energy = E, ψ)
    end
    error("The calculation for two electrons did not converge")
end

exact = two_electrons(h, V, hf)
println("Two electrons: ", exact.energy + E_nuclei, " Ha")
```

This gives −1.17382 Ha. The exact energy of the molecule is −1.17448 Ha. Each step solves the Schrödinger equation for ψ, with the
effect of W taken from the step before.

## Something of your own

The object `molecule` answers questions about its functions, so that you can build something new from them. As an example, put the
molecule into an electric field along its axis. The field adds F·z to the energy of each electron. For a weak field the energy
changes by −αF²/2, where α is the polarizability:

```julia
z = position_matrices(molecule).z
function energy_in_field(F)
    h_field = h + F * z
    return two_electrons(h_field, V, hartree_fock(h_field, V)).energy
end

F = 0.005
α = -(energy_in_field(F) + energy_in_field(-F) - 2 * exact.energy) / F^2
println("Polarizability along the axis: ", α, " bohr³")
```

This gives 6.41 bohr³. A full configuration interaction calculation in a large Gaussian basis (aug-cc-pV5Z) gives 6.39.

These are the pieces that a basis gives you. The first five work for `molecule` as they stand.

| What you want | Function |
| :--- | :--- |
| the positions of the functions | `centers(molecule)` |
| their integrals w | `integral_weights(molecule)` |
| their values at the rows of a matrix of points | `evaluate_basis(molecule, points)` |
| the matrices of x, y and z | `position_matrices(molecule)` |
| the matrix of any potential U(x, y, z), also a singular one | `potential_matrix(molecule, U)` |
| the kinetic energy | `molecule.hamiltonian.kinetic` |
| the attraction to each nucleus, for a charge of 1 | `molecule.hamiltonian.nuclear_attraction_unit_by_center` |
| the overlaps with Gaussian orbitals | [`gto_overlap_matrix`](@ref) |
| a file for another program | [`write_cartesian_ida_hamiltonian`](@ref) |

If you make new functions from the old ones, h changes like any matrix, but V does not. The section [V between new functions](@ref)
has the rule.

[`examples/42_your_own_potential.jl`](https://github.com/srwhite59/GaussletBases.jl/blob/main/examples/42_your_own_potential.jl) puts one
electron into a harmonic trap, near a screened nucleus, and into an electric field.

## Which settings give which error

This is the hydrogen molecule of this page with other settings. The spacing follows the rule above, and the box ends 10 bohr beyond the
nuclei. An error is the energy minus the exact one, in mHa.

Without Gaussians:

| q | Spacing | Functions | Hartree–Fock error | Two-electron error |
| :--- | :--- | :--- | :--- | :--- |
| 3 | 0.6 | 299 | 15.4 | 16.4 |
| 4 | 0.3 | 695 | 8.8 | 9.9 |
| 5 | 0.3 | 927 | 1.4 | 1.9 |
| 6 | 0.2 | 2,005 | 0.4 | 0.5 |
| 7 | 0.2 | 2,575 | 0.4 | 0.4 |

With Gaussians, the s and p functions of cc-pVTZ or the s, p and d functions of cc-pVQZ (`lmax = 2`):

| q | cc-pVTZ: functions | Hartree–Fock error | Two-electron error | cc-pVQZ: functions | Hartree–Fock error | Two-electron error |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 3 | 317 | −0.7 | −0.1 | 349 | −1.1 | −0.6 |
| 4 | 713 | −0.2 | 0.5 | 745 | −0.4 | 0.1 |
| 5 | 945 | 0.4 | 0.7 | 977 | 0.1 | 0.4 |
| 6 | 2,023 | 0.3 | 0.3 | 2,055 | 0.1 | 0.1 |
| 7 | 2,593 | 0.3 | 0.3 | 2,625 | 0.1 | 0.1 |

At q = 5 the matrices take about 5 seconds, at q = 7 about 25 seconds and 4 GB of memory.

- **The Gaussians matter most at small q.** Without them the sharp peak at a nucleus is missed.
- **For a curve take q = 5.** With cc-pVTZ the two-electron error at distances from 1 to 6 bohr then lies between 0.2 and 0.7 mHa. At
  q = 4 it lies between 0 and 1 mHa, and at q = 3 between −4.9 and 1.4 mHa. It can jump from one distance to the next, because the
  shells change: at q = 3 it is −0.3 mHa at 1.8 bohr and −4.9 mHa at 1.9 bohr.
- **An energy can lie below the exact one,** because V is an approximation. So do not choose settings by the lowest energy. Look at how
  the energy settles as q grows.
- **The spacing.** Twice the spacing at q = 5 needs 569 functions instead of 945 with cc-pVTZ, and the two-electron error is 0.8
  instead of 0.7 mHa. Without Gaussians it grows from 1.9 to 8.2 mHa.
- **The box.** For this molecule it can end 4 bohr beyond the nuclei. The energy changes by 0.03 mHa, and 635 functions are enough
  instead of 945. An electric field, an excited state or a negative ion needs a larger box.
- **A larger nuclear charge gives larger errors.** For helium with cc-pVQZ and `lmax = 2` the two-electron errors are 6.1, −1.8, 0.4,
  0.2 and 0.2 mHa for q = 3 to 7.

## What it cannot do yet

- **Nuclei at any place.** Today a basis has one atom, or several nuclei on a line. Water, for example, is not possible.
- **Unlike nuclei in one simple call.** The call of this page takes one atom or two equal ones. For LiH you must choose all settings
  yourself. The section [Unlike nuclei: lithium hydride](@ref) shows how.
- **Solvers for many electrons.** The library gives h and V. It has Hartree–Fock for atoms and small solvers for two electrons. For
  more, hand h and V to another program.
- **Pseudopotentials, forces and periodic systems.**

## Where to go next

- [Atoms](manual/atoms.md): radial gausslets with harmonics, or with functions that are localized on the sphere too.
- [Molecules and chains](manual/molecules.md): what the settings mean, chains of hydrogen atoms, unlike nuclei.
- [The papers](papers.md): which function belongs to which paper.
- [Examples](examples.md): short programs, each about one thing.
- [Reference](reference/index.md): the description of every public function. In Julia, type `?` and the name.
