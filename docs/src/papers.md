# The papers

Each paper added one piece to the method. This page says what the piece is, and which functions of the library belong to it.
Errors that were found later are on the page [Corrections to published papers](@ref).

| Paper | What it added | In the library |
| :--- | :--- | :--- |
| S. R. White, *Hybrid grid/basis set discretizations of the Schrödinger equation*, [J. Chem. Phys. **147**, 244102](https://doi.org/10.1063/1.5007066) (2017) | gausslets, and V with two indices | [`Gausslet`](@ref), [`UniformBasisSpec`](@ref), [`MappedUniformBasisSpec`](@ref) |
| S. R. White and E. M. Stoudenmire, *Multisliced gausslet basis sets for electronic structure*, [Phys. Rev. B **99**, 081110](https://doi.org/10.1103/PhysRevB.99.081110) (2019) | bases that are finer near the nuclei | [`AsinhMapping`](@ref) and the other maps |
| Y. Qiu and S. R. White, *Hybrid gausslet/Gaussian basis sets*, [J. Chem. Phys. **155**, 184107](https://doi.org/10.1063/5.0068887) (2021) | residual Gaussians | [`cartesian_residual_gto_mwg_system`](@ref); on a full lattice, as in the paper: [`ordinary_cartesian_qiu_white_operators`](@ref) |
| S. R. White and M. J. Lindsey, *Nested gausslet basis sets*, [J. Chem. Phys. **159**, 234112](https://doi.org/10.1063/5.0180092) (2023) | shells of contracted gausslets | [`cartesian_base_hamiltonian`](@ref) with `nesting = :wl` |
| S. R. White, *Radial gausslets*, [J. Chem. Phys. **164**, 214109](https://doi.org/10.1063/5.0337425) (2026) | the radial functions of an atom | [`RadialBasisSpec`](@ref), [`atomic_operators`](@ref), [`uhf_scf`](@ref) |
| S. R. White, *Angular gausslets*, [J. Chem. Phys. **165**, 124111](https://doi.org/10.1063/5.0352621) (2026) | localized functions on a sphere | [`shell_local_angular_profile`](@ref), [`atomic_interaction`](@ref) |
| S. R. White, *Projected q-Shells for Nested Gausslet Bases*, [arXiv:2608.28005](https://arxiv.org/abs/2608.28005) (2026) | better shells | [`cartesian_base_hamiltonian`](@ref), [`cartesian_residual_gto_mwg_system`](@ref) |
| S. R. White, *Reference-Density Hartree Screening for Gausslet Hamiltonians*, [arXiv:2609.01459](https://arxiv.org/abs/2609.01459) (2026) | a correction for the core electrons | [`screened_hartree_correction`](@ref) |
| S. R. White, *Hartree-Fock Density-Matrix Renormalization Group for Very Long Chains*, [arXiv:2609.16587](https://arxiv.org/abs/2609.16587) (2026) | Hartree–Fock for 100,000 atoms | the chain: [`sliced_hydrogen_chain`](@ref); the method: [HFDMRG.jl](https://github.com/srwhite59/HFDMRG.jl) |
| S. R. White, *Angular Gausslets Revisited: Exact Moments and Quadrature*, [arXiv:2611.36981](https://arxiv.org/abs/2611.36981) (2026) | quadrature alignment | [`coiflet_angular_profile`](@ref) |
| S. R. White, *Electron correlation beyond CCSD(T) in atomic gausslet bases*, [arXiv:2612.12281](https://arxiv.org/abs/2612.12281) (2026) | correlation in atoms beyond CCSD(T) | the bases with the added radial functions: [`atomic_gausslet_system`](@ref); without them: [`coiflet_angular_profile`](@ref), [`build_atomic_shell_local_angular_assembly`](@ref) |
| S. R. White, *On-site pair corrections for atoms and molecules in gausslet bases*, [arXiv:2612.47018](https://arxiv.org/abs/2612.47018) (2026) | the right energy for pairs of electrons in a coarse basis | [`onsite_pair_correction`](@ref), [`atomic_pair_correction`](@ref), [`match_hartree_fock`](@ref) |

## What you can repeat

| Paper | With the public functions | Not yet |
| :--- | :--- | :--- |
| Radial gausslets | the bases, and the Hartree–Fock energies of all atoms from He to Ne | |
| Angular gausslets | the bases and Hamiltonians, and the energy of Ne | the atoms with open shells need HFDMRG.jl |
| Projected q-Shells | the bases, the energies of H₂⁺ ([`pqs_h2plus_comparison`](@ref)) and H₂ | C₂, because the choice of the residual Gaussians has changed since |
| Hartree screening | the Hamiltonians, and the energies of He and Ne without and with the correction ([`neutral_atom_screening`](@ref)) | |
| Very long chains | the Hamiltonians | the energies need HFDMRG.jl |
| Angular Gausslets Revisited | 14 of the 16 point sets, and Ne | |
| Beyond CCSD(T) | the bases, with and without the added radial functions, and the Hartree–Fock matching | the correlated energies, which need programs of their own |
| On-site pair corrections | the bases, the pair energies of the atoms and their strengths; for LiH the strengths, the constant C and the errors of the pairs; for two atoms also coupled cluster, with PySCF | the correlated energies of the atoms, which need programs of their own |

[`test/published`](https://github.com/srwhite59/GaussletBases.jl/tree/main/test/published) holds programs that compute numbers of these papers
with the library. They run before every release, so they also show how the numbers are made.

## Citing

Please cite the papers whose methods you use, and name the version of the library.
