# GaussletBases.jl

Gausslets are basis functions for electrons in atoms and molecules. Each one is smooth, localized around a point, and orthogonal to its
neighbors. Each one also acts like a point of a grid. So the repulsion between the electrons needs a matrix `V_ij` with N² numbers, not a
table (ij|kl) with N⁴.

![Two rows of gausslets](assets/gausslets.svg)

GaussletBases.jl makes these bases and the two matrices of a system: h, with the kinetic energy and the nuclei, and V. Hartree–Fock,
DMRG, coupled cluster and other methods can start from them. The library is made for people who want to do something new with gausslets.

## Where to begin

| You want to | Go to |
| :--- | :--- |
| install the library and get the energies of helium and H₂ | [First steps](first_steps.md) |
| compute an atom | [Atoms](manual/atoms.md) |
| compute an atom beyond Hartree–Fock | [Angular gausslets](manual/angular_gausslets.md) |
| compute a molecule or a chain of atoms | [Molecules and chains](manual/molecules.md) |
| put something new into a gausslet basis: a potential, a field, a function | [Something of your own](@ref), then the program [`42_your_own_potential.jl`](https://github.com/srwhite59/GaussletBases.jl/blob/main/examples/42_your_own_potential.jl) |
| know which function belongs to which paper | [The papers](papers.md) |
| understand how a basis is made | [How a Cartesian basis is built](algorithms/cartesian_ida_overview.md) |
| look up a function | [Reference](reference/index.md) |
| change the library | [For developers](developer/index.md) |

## What you can compute today

| System | What the library gives | How accurate |
| :--- | :--- | :--- |
| An atom in [spherical harmonics](manual/atoms.md) | its matrices, and Hartree–Fock | helium and neon within 10⁻⁷ Ha of the Hartree–Fock limit, with 36 and 44 radial functions |
| An atom in [angular gausslets](manual/angular_gausslets.md), which are localized on the sphere too | h and V | helium with both electrons exact: 0.07 mHa with 828 functions |
| One atom, or [nuclei on a line](manual/molecules.md) | h and V, the positions of the functions, and the matrix of any potential U(x, y, z) | H₂ with 945 functions: 0.4 mHa in Hartree–Fock, 0.7 mHa with both electrons exact |
| Pairs of electrons in a coarse basis, with [the pair correction](manual/pair_correction.md) | a corrected V, with strengths from the atoms of the molecule | LiH with 498 functions in coupled cluster: 0.2 mHa from the exact energy, and 6.6 mHa without the correction |
| Chains of hundreds of hydrogen atoms | h and V in a compact form | a small basis, made for studying the method |

There are also a [correction for the core electrons](manual/reference_density_hartree_screening.md) and a way to
[read orbitals from PySCF](manual/external_cartesian_gto_transfer.md) into a gausslet basis.

Nuclei that are not on a line, such as those of water, are not yet possible. [First steps](first_steps.md) has the full list of what is
missing.

## Which version

The top left corner names the version that these pages describe. `dev` is the newest state, and `stable` the last release. The
[changelog](https://github.com/srwhite59/GaussletBases.jl/blob/main/CHANGELOG.md) says what changed, and which numbers moved.
