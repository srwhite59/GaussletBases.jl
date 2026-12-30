# GaussletBases.jl

[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://srwhite59.github.io/GaussletBases.jl/stable/)

Gausslets are basis functions for electrons in atoms and molecules. Each one is smooth, localized around a point, and orthogonal to its
neighbors. Each one also acts like a point of a grid. So the repulsion between the electrons needs a matrix `V_ij` with N² numbers, not a
table (ij|kl) with N⁴.

GaussletBases.jl makes these bases and the two matrices of a system: h, with the kinetic energy and the nuclei, and V. Hartree–Fock,
DMRG, coupled cluster and other methods can start from them. The library is made for people who want to do something new with gausslets.

## Installation

You need [Julia](https://julialang.org/downloads/) 1.10 or newer. Then, in Julia:

```julia
using Pkg
Pkg.add(url = "https://github.com/srwhite59/GaussletBases.jl")
```

## A first molecule

This is the Hartree–Fock energy of H₂:

```julia
using GaussletBases, LinearAlgebra

nuclei = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
            atom_locations = [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)], nup = 1, ndn = 1)
basis = (; q = 5)                               # functions along each edge of a shell
gaussians = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1)

molecule = cartesian_residual_gto_mwg_system(nuclei; basis, supplement = gaussians)
h = one_body_hamiltonian(molecule.hamiltonian)          # kinetic energy and the nuclei
V = molecule.hamiltonian.electron_electron_ida          # repulsion between the electrons

# Both electrons are in one orbital c. Each feels the density of the other, c .^ 2.
function hartree_fock(h, V)
    lowest(A) = eigen(Symmetric(A), 1:1).vectors[:, 1]
    c = lowest(h)
    for step in 1:200
        F = h + Diagonal(V * c .^ 2)
        norm(F * c - dot(c, F, c) * c) < 1e-6 && return 2 * dot(c, h, c) + dot(c .^ 2, V, c .^ 2)
        c = lowest(F - c * c' / 2)              # - c * c' / 2 keeps the steps small
    end
    error("Hartree-Fock did not converge")
end
println(hartree_fock(h, V) + nuclear_repulsion(molecule.hamiltonian), " Ha")
```

After about 15 seconds it prints −1.13325 Ha. The exact Hartree–Fock energy is −1.13363 Ha, and the basis has 945 functions.
[First steps](https://srwhite59.github.io/GaussletBases.jl/stable/first_steps/) goes on from here: an atom, both electrons
exactly, a molecule in an electric field, and which settings give which error.

## What you can compute today

| System | What the library gives | How accurate |
| :--- | :--- | :--- |
| An atom in [spherical harmonics](https://srwhite59.github.io/GaussletBases.jl/stable/manual/atoms/) | its matrices, and Hartree–Fock | helium and neon within 10⁻⁷ Ha of the Hartree–Fock limit, with 36 and 44 radial functions |
| An atom in [angular gausslets](https://srwhite59.github.io/GaussletBases.jl/stable/manual/angular_gausslets/), which are localized on the sphere too | h and V | helium with both electrons exact: 0.07 mHa with 828 functions |
| One atom, or [nuclei on a line](https://srwhite59.github.io/GaussletBases.jl/stable/manual/molecules/) | h and V, the positions of the functions, and the matrix of any potential U(x, y, z) | H₂ with 945 functions: 0.4 mHa in Hartree–Fock, 0.7 mHa with both electrons exact |
| Pairs of electrons in a coarse basis, with [the pair correction](https://srwhite59.github.io/GaussletBases.jl/stable/manual/pair_correction/) | a corrected V, with strengths from the atoms of the molecule | LiH with 498 functions in coupled cluster: 0.2 mHa from the exact energy, and 6.6 mHa without the correction |
| Chains of hundreds of hydrogen atoms | h and V in a compact form | a small basis, made for studying the method |

There are also a [correction for the core electrons](https://srwhite59.github.io/GaussletBases.jl/stable/manual/reference_density_hartree_screening/) and a way to
[read orbitals from PySCF](https://srwhite59.github.io/GaussletBases.jl/stable/manual/external_cartesian_gto_transfer/) into a gausslet basis.

**Not yet possible:** nuclei that are not on a line, such as those of water. The library's own solvers stay small. For many electrons hand h and V to a program such as
[HFDMRG.jl](https://github.com/srwhite59/HFDMRG.jl).

## Documentation

- [First steps](https://srwhite59.github.io/GaussletBases.jl/stable/first_steps/), from the installation to a calculation of your own
- The manual: [atoms](https://srwhite59.github.io/GaussletBases.jl/stable/manual/atoms/),
  [angular gausslets](https://srwhite59.github.io/GaussletBases.jl/stable/manual/angular_gausslets/),
  [molecules and chains](https://srwhite59.github.io/GaussletBases.jl/stable/manual/molecules/)
- [The papers](https://srwhite59.github.io/GaussletBases.jl/stable/papers/), and which function belongs to which. Please cite those whose methods you use.
  Known errors in them are on the page [Corrections to published papers](https://srwhite59.github.io/GaussletBases.jl/stable/errata/).
- [Examples](https://srwhite59.github.io/GaussletBases.jl/stable/examples/) and the [reference](https://srwhite59.github.io/GaussletBases.jl/stable/reference/)
- [What changed](CHANGELOG.md) from version to version, and which numbers moved

To change the library, read its [goals](GOALS.md), the [rules](AGENTS.md) and the
[pages for developers](https://srwhite59.github.io/GaussletBases.jl/stable/developer/). Questions and errors are welcome as
[issues](https://github.com/srwhite59/GaussletBases.jl/issues).

## Acknowledgments

This library grew out of earlier Julia modules by Steven R. White. The rewrite began on March 12, 2026, and has been public since March 19, 2026.
The methods are his and his coauthors', and he decides on the direction of the library and on each release. Agents write and check most of the
code: OpenAI's Codex, Anthropic's Claude and Google's Gemini.
