# Examples

The folder [`examples`](https://github.com/srwhite59/GaussletBases.jl/tree/main/examples) of the repository holds short programs. The pages
[First steps](first_steps.md), [Atoms](manual/atoms.md), [Angular gausslets](manual/angular_gausslets.md) and
[Molecules and chains](manual/molecules.md) contain longer calculations that you can copy.

To run a program, take a copy of the repository and install its packages once:

```bash
git clone https://github.com/srwhite59/GaussletBases.jl
cd GaussletBases.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples/04_hydrogen_ground_state.jl
```

## Good ones to start with

| Program | What it shows |
| :--- | :--- |
| `01_first_gausslet.jl` | one gausslet: its value, its center, its integral, and the Gaussians it is made of |
| `02_radial_basis.jl` | a small radial basis, and how good it is |
| `03_radial_operators.jl` | the matrices of an atom |
| `04_hydrogen_ground_state.jl` | the energy of the hydrogen atom |
| `42_your_own_potential.jl` | one electron in a harmonic trap, near a screened nucleus, and in an electric field, in three dimensions |

## Atoms in spherical harmonics

| Program | What it shows |
| :--- | :--- |
| `15_atomic_hydrogen_ylm.jl` | the levels of hydrogen with s, p and d functions |
| `16_atomic_ida_ingredients.jl` | the parts of the repulsion between the electrons |
| `19_atomic_ida_direct.jl`, `20_atomic_ida_exchange.jl`, `21_atomic_ida_fock.jl` | the Coulomb, exchange and Fock matrix of a density. The first two compare with the plain sum over all terms. |
| `22_atomic_ida_uhf.jl` | Hartree–Fock for helium, step by step |
| `17_atomic_ida_two_electron.jl`, `18_atomic_ida_two_electron_lanczos.jl` | helium with both electrons exact, in small bases of s functions and of s and p functions |
| `31_atomic_fullida_dense_export.jl`, `32_atomic_sliced_export.jl` | files for other programs. [These files are not complete for p and d functions.](@ref "The repulsion between the electrons") |

## Molecules

| Program | What it shows |
| :--- | :--- |
| `39_pqs_h2plus.jl` | H₂⁺ in the two kinds of shells |
| `41_pqs_h2plus_table1.jl` | the table of H₂⁺ from *Projected q-Shells for Nested Gausslet Bases*. It takes about a minute. |
| `40_screened_hartree_fixed_density.jl` | the correction of [Hartree screening](manual/reference_density_hartree_screening.md) for two Gaussian orbitals |
| `38_qiu_white_reference_vee.jl` | helium with residual Gaussians on a full lattice, as in the paper of Qiu and White |
| `pair_correction/lih.jl`, `pair_correction/diatomic.py` | the [pair correction](manual/pair_correction.md) for LiH, and for any two atoms on to coupled cluster. Both need PySCF. |

## What is inside a basis

Every gausslet is a sum of Gaussians, and all integrals are done with these. This matters if you want to build a new kind of basis.

| Program | What it shows |
| :--- | :--- |
| `05_primitive_sets.jl` | the Gaussians of a gausslet and their matrices, also in stretched coordinates |
| `06_basis_contraction.jl`, `07_position_contraction.jl` | how the matrices of the gausslets follow from those of the Gaussians |
| `08_basis_representation.jl` | functions, coefficients and matrices together in one object |
| `14_radial_primitive_operators.jl` | the same for radial functions |
| `23_cartesian_hydrogen_coulomb_expansion.jl`, `24_mapped_cartesian_hydrogen.jl` | hydrogen in products of gausslets, written out by hand: 1/r becomes a sum of Gaussians, and each one is a product of three factors |
| `25_mapped_cartesian_hydrogen_backends.jl` | the integrals of stretched gausslets, once with a sum of Gaussians and once numerically |

## Older experiments

`09_basis_partition.jl` to `13_global_leaf_contraction.jl` divide a row into boxes and combine the functions in each. In
`29_hybrid_mapped_cartesian_hydrogen.jl` and `30_ordinary_sho_spectra.jl` Gaussians are added to a row. Nothing else in the library builds on these
ideas.

## Pictures of a basis

The folder [`viz`](https://github.com/srwhite59/GaussletBases.jl/tree/main/viz) has three small programs that draw points. `showpoints2d.jl` makes
a picture file, `showpoints3d.jl` and `showpath3d.jl` open a window that you can turn. Their input is a text file with one point in each
line. For a basis in three dimensions `centers(basis)` gives the points. The file `README.md` in the folder describes the format.
