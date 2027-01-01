This note explains code that has no comments yet. It goes when the comments are written.

# Files that the library writes and reads

Most of these files are JLD2 files, Julia's variant of HDF5. A name like `bridge/format` means the dataset `format`
in the group `bridge`. A star (*) marks a function that is not exported: call it as `GaussletBases.name`.

## What holds for all of them

- Lengths are in bohr and energies in hartree. Only the PySCF file names its units.
- Every basis of gausslets is orthonormal, and no file holds its overlap matrix.
- Every two-electron matrix V is already divided by the integrals of the functions, so do not divide it again
  ([formula](../../reference/interaction.md#Is-V-divided-by-the-integrals?)). No Hamiltonian file holds the integrals.
  The entry `interaction_divided_by_integrals`, for atoms `meta/manifest/interaction/divided_by_integrals`, says so. Files of the
  versions 0.2.0 and 0.2.1 lack it, but are divided too.
- There is one exception among older files: `*basis_bundle.jld2` with `ham/interaction_treatment = "mwg"`, written by development
  versions from April 30 to May 5, 2026. In them V is wrong for the residual Gaussians: until May 2 it is not divided, and after that it
  is combined without the integrals. Do not use them.
- No file holds a Cartesian basis itself, and no Hamiltonian file holds its functions. So nobody can draw an orbital, or
  carry it to another basis, from a Hamiltonian file alone.
- The library writes uncorrected Hamiltonians. If a program adds a correction, such as Hartree screening, and
  then writes the file, the file does not say so.

| File | How it names itself | Writer | Reader |
| :--- | :--- | :--- | :--- |
| Cartesian Hamiltonian | `artifact_kind = :cartesian_ida_hamiltonian` | `write_cartesian_ida_hamiltonian` | `read_cartesian_ida_hamiltonian` |
| Hamiltonian with protected Gaussians | `:protected_localized_inherited_site_ida_hamiltonian` | `write_protected_localized_ida_hamiltonian`* | `read_protected_localized_ida_hamiltonian`* |
| Series of such Hamiltonians | `:protected_localized_ladder_bundle` | `build_protected_localized_ladder_bundle`* | `read_protected_localized_ladder_bundle`* |
| Imported orbitals for that basis | `:protected_localized_external_gto_representation` | `write_protected_localized_external_gto_representation`* | `read_protected_localized_external_gto_representation`* |
| Reference density of an atom | `:atomic_hf_reference_density_fit` | `CartesianReferenceDensity.write_atomic_hf_reference_packet`* | `CartesianReferenceDensity.read_atomic_hf_reference_packet`* |
| Orbitals from PySCF | `gaussletbases.external_cartesian_gto` | `bin/export_pyscf_cartesian_gto.py` | `read_external_cartesian_gto_packet` |
| Atom, full matrices | `bridge/format = "fullida_dense_v1"` | `write_fullida_dense_jld2` | other programs |
| Atom, in blocks | `meta/format = "atomic_ida_sliced_v1"` | `write_sliced_ham_jld2` | other programs |
| Atom, in blocks, for slicedmrgutils | `meta/format = "atomic_hamv6_v1"` | `write_atomic_hamv6_jld2` | `HamIO` there |
| Atom, angular gausslets | `bridge/format = "angular_fixed_radial_dense_v1"` | `write_atomic_fixed_radial_angular_level_jld2` | other programs |
| Overlap of two angular bases | `"angular_fixed_radial_profile_overlap_v1"` | `write_atomic_fixed_radial_angular_overlap_sidecar_jld2` | other programs |
| Contact integrals of an atom | no name | `write_atomic_contact_integrals_jld2` | other programs |

`bin/pqs_paper_h2_driver.jl` and `examples/41_pqs_h2plus_table1.jl` also write tables as text. Nothing reads them back.
The last section describes the data files that come with the library.

## Cartesian Hamiltonian

`src/cartesian/cartesian_ida_hamiltonian.jl`. The file holds the matrices of one basis with n functions:

- `kinetic`, n × n, and `electron_electron_ida`, n × n: V, divided by the integrals.
- `nuclear_attraction_unit_by_center`, n × n × (number of nuclei): U\_A = −1/|r − R\_A|, the attraction by a unit
  charge, sign included. The one-electron matrix is `kinetic` + Σ\_A Z\_A U\_A.
- `nuclear_charges`, `nuclear_positions` (one row per nucleus), `nup`, `ndn`.
- `library_commit`: the Git commit of the library that wrote the file, or its version number.
- `artifact_kind` and `format_version = 1`.

The reader checks the last two and the symmetry of the matrices (to 1e-8). It computes the nuclear repulsion from the
charges and positions, returns a `CartesianIDAHamiltonian`, and ignores every other group in the file.

*Order of the functions.* First the gausslets, region by region, then the residual Gaussians. For a residual Gaussian,
V uses its matched-width Gaussian, divided by the integral of that Gaussian.

`cartesian_base_hamiltonian(...; hamfile)` and `cartesian_residual_gto_mwg_hamiltonian(...; hamfile)`\*, which adds
residual Gaussians, write the same file and then add these groups. Read them with JLD2:

- `recipe_provenance/`: nuclei, electrons, `nesting` (`:pqs` or `:wl`), `ns`, `q` (= ns for PQS, ns − 2 for White–Lindsey), `core_spacing`,
  `s_factor`, `reference_spacing`, `tail_spacing`, `angular_resolution_scale` (two atoms), the family of the gausslets (`parent_axis_family`),
  the box (`radius` for an atom, `xmax_parallel` and `xmax_transverse` for two atoms), the way the outer slabs are made (`outer_by_layer`, see
  [Shells and the final basis](shells_and_final_basis.md), Section 4), the number of parent gausslets on each axis, the Gaussian basis set (`basis_by_center` for each nucleus), the
  functions of it that were left out (`leave_out`), and the numbers of gausslets and residual Gaussians. For two nuclei with different spacings
  `core_spacing` is a list. `mapping_s_effective` = `s_factor` · √(Z · `core_spacing`) is the s of the map.
- `producer_provenance/`: the same. Only files without Gaussians have it.
- `supplement_provenance/`: how the residual Gaussians were chosen. `candidate_count` Gaussians went in,
  `residual_dimension` came out, and `occupation_cutoff` is the threshold.
- `coulomb_expansion/`: the sum of Gaussians for 1/r, `:compact` (45 terms) or `:high` (135 terms).
- `hamiltonian_manifest/final_basis_labels/`: one entry per function, among them `sector` (`:base` or `:residual`),
  `unit_label` (the region), and `center_x`, `center_y`, `center_z`. The center is the grid point for a single parent
  gausslet, a mean of grid points weighted by the squared coefficients for a contracted function, and ⟨x⟩, ⟨y⟩, ⟨z⟩ for
  a residual Gaussian. Two entries carry no information: `angular_power_x/y/z` is always −1, and `owner_nucleus_index`
  is 0 for the gausslets of a two-atom basis.
- `hamiltonian_manifest/source_shells/` and two groups like it: the product functions that each shell started from,
  without coefficients.

Files of version 0.2.1 lack `library_commit`, and those with residual Gaussians also `reference_spacing` and `tail_spacing`.
Their basis can only be rebuilt if both were the defaults, 1 and 10 bohr. Chains and rectangles of atoms have no file
format: their calls only return matrices. The calls refuse `hamfile` together with `keep_within`, because the groups after the
matrices describe all gausslets. `write_cartesian_ida_hamiltonian` writes the matrices of such a basis.

## Hamiltonian with protected Gaussians

Same source file, from `_protected_localized_int` to the end. A *protected* Gaussian is one that the basis contains exactly. After its insertion
the basis is rotated, so that each function again sits where one function of the previous basis sat.

- `H1_L`: kinetic energy and all nuclei in one matrix. `Vee_L`: V of the previous basis, taken over without a rotation.
- `sector_counts/base` and `sector_counts/compact_R`: gausslets and residual Gaussians of the previous basis. Their sum
  is n, and the functions keep that order. `row_locality/` holds the mean position of each function and its rank in z.
- `sector_ranges/`: the parts of the basis before the last rotation. There the protected Gaussians come first.
- `basis_controls/`, `geometry_inputs/`: the input. `diagnostics/`: the reader needs 18 fixed names, the writer none.

The series is a folder with one such Hamiltonian for each side count `ns` (`members/ns<N>/`), the overlaps of
neighbors (`transfers/S_ns<target>_ns<source>.jld2`, where the rows of `S_BA` are the target basis), orbitals carried
over with them (`restarts/`: `psiup`, `psidn`), tables (`summaries/`), and `manifest.jld2`. The manifest holds the paths
as given to the call, so a folder that was moved cannot be loaded with its members.

Orbitals that were imported into such a basis have their own file. It holds the overlap `cross_overlap/S_LG` (rows are
the final basis, columns the outside Gaussians), the coefficients `imported/alpha/coefficients`, the occupations, and
SHA-256 sums of the matrices they belong to.

## Files with orbitals from PySCF

Two files with the same stem: `name.toml` describes, `name.f64` holds the numbers (Float64, little-endian, by columns).
Run `python bin/export_pyscf_cartesian_gto.py --checkpoint in.chk --output name.toml`.

- `[state]`: `kind` is `rhf`, `uhf`, `alpha_only` (no β electrons) or `restricted_open` (ROHF, or a density averaged over a shell), with charge,
  numbers of electrons and, since format version 2, the energy (`energy_hartree`).
- `[[nuclei]]`: symbol, charge, position. `closest_external_gto_determinant` compares them with the Hamiltonian and stops if they
  differ. `import_external_gto_orbitals` warns if the basis has no such nucleus.
- `[[aos]]`: one Cartesian Gaussian each, with its powers of x, y, z, center, exponents in bohr⁻², and contraction
  coefficients. The coefficients multiply normalized primitives. Within a shell the power of x falls first, then that
  of y: xx, xy, xz, yy, yz, zz.
- `[[orbital_blocks]]` and `[[arrays]]`: which orbitals are there, and where each matrix starts in `name.f64`. The
  matrices are `source_overlap`, `alpha_coefficients`, `alpha_occupations`, `alpha_energies`, and the same for β. RHF and ROHF orbitals are in the
  α matrices, with the electrons of both spins. Files of format version 1 lack the energies, and still can be read.

*Normalization.* PySCF and this library normalize d and higher Cartesian functions differently. The reader therefore
rescales each Gaussian until its norm agrees with `source_overlap`. Then the whole overlap must agree to 1e-10 plus
1e-10 times its largest element. The orbital coefficients stay as PySCF gave them. The file holds Cartesian functions
only. The exporter converts spherical orbitals with PySCF's own matrix, so no sign convention of harmonics enters.

The reader refuses unknown names, a changed byte, and orbitals that are not orthonormal to 1e-8. The exporter refuses
effective core potentials, complex and periodic calculations. It does not overwrite files, unless you add `--replace`. Then it replaces the two files, one right after the other, when the new ones are complete.
Let only one program at a time write to a name. If a pair does not belong together, the reader refuses it.

*Not recorded:* empty orbitals and the name of the basis set. Nothing in the file
proves that the orbitals solve the Hartree–Fock equations; whoever runs the exporter vouches for that.

## Reference density of an atom

The file holds a closed-shell Hartree–Fock atom in a Gaussian basis, a fit of its density and a fit of its potential.
`reference_densities.md` explains the content.

- `system/`: element, Z, number of electrons. `supplement_basis/`: the Gaussians and their overlap; `basis/` repeats it.
- `hf/`: `occupied_coefficients_AA`, `occupations`, `density_matrix_AA`, `rhf_energy`.
- `density_fit/`: ρ(r) = Σ\_k `weights`[k] (β\_k/π)^{3/2} exp(−β\_k r²), with β = `betas` = 1/`widths`². The sum of the
  weights is the charge. `exact_self_energy` and `fit_self_energy` are (ρ|ρ) without the factor ½.
- `potential_fit/`: J(r) = Σ\_k `total_coefficients`[k] exp(−`total_exponents`[k] r²), the repulsion of an electron by ρ.

The file has no version. The reader checks its kind. It drops the exponents and coefficients of the
Gaussians and returns some data under other names (`C_occ`, `density_AA`). The check `potential_fit_matrix_*` in
`validation/` is always "not run". `provenance/git_commit` is the commit of the library. Until version 0.2.1 it was that of
the folder in which Julia ran.

## Atoms: radial gausslets times spherical harmonics

`src/atomic/`. A *channel* is a pair (l, m). `write_fullida_dense_jld2` stores full matrices:

- `H1`: kinetic, centrifugal and nuclear energy together. `Vee`: V, divided by the integrals of the radial functions.
- `dims_per_shell`: the number of channels for each radial function. `bridge/order/shell_centers_r`: their radii.
- `orders`: just 1, 2, 3, … It is not the number of points on the sphere. `basis_centers`: all zero.
- `Vps`: a second interaction, only if the caller gives one. `bridge/nelec` is 0 if the caller gives no number.
- `meta/`: Z, the version of the library, and the radial basis with its map.

*Order.* Radial function by radial function, from the nucleus outward. Within each, l rises, and m runs from −l to l.

*Harmonics.* V belongs to complex harmonics Y\_lm, and keeps only the terms diagonal in the channels.
`meta/manifest/interaction/harmonics` and `…/complete` say so. Files of version 0.2.1 and before lack these two entries.
`complete` is true only for s functions alone. Real harmonics give other numbers for m ≠ 0. The sign of a harmonic does not
matter here.

`write_sliced_ham_jld2` and `write_atomic_hamv6_jld2` store the same matrices in blocks. A *slice* is one radial function
with all its channels. `layout/offs` holds the first index of each slice, and at the end the number of functions plus one.
`basis/l_flat` and `basis/m_flat` hold l and m of each function. Element [n][m] of `onebody/H1blocks`, `onebody/Tblocks` (with the centrifugal energy),
`onebody/Vnucblocks` and `twobody/Vblocks` is the block between slices n and m, as lists `rows`, `cols`, `vals` of its
nonzero elements. In `Vblocks`, V between function p of slice n and function q of slice m is a diagonal element of a
matrix of pairs: row and column are both (p − 1) · dims[m] + q.

*Order in a slice.* Sliced file: l = 0, then the other l from the largest down, each with m = 0, −1, 1, −2, 2, …
HamV6 file: m = 0, −1, 1, −2, 2, …, each with rising l.

## Atoms: radial gausslets times angular gausslets

`src/angular/angular_sequence_export.jl`. A *shell* is one radial function with all its angular functions. A level file
holds `H1`, `Vee`, and `psiup0` and `psidn0`, orbitals to start from (by default the lowest eigenvectors of H1). V is
divided by the radial and by the angular integrals. The functions are ordered shell by shell. `shell_orders` is the
number of points on the sphere.

*Harmonics.* The entries of `within_shell_labels` look like harmonics (`exact_l1_m0`), but every function sits at one
point of the sphere, and the label only numbers it. The overlaps of the functions with the harmonics are not in the
file. Take `basis.injected_channels` and `basis.injected_overlap` from the same angular basis in memory. They use real
harmonics that keep the factor (−1)^m of the complex ones: m = 1 is −x, m = −1 is −y and m = 0 is z, times √(3/4π)/r.

The overlap file holds one matrix `overlap`: rows are the functions of the `source` basis, columns those of the
`target`. It serves every shell, because the angular functions do not depend on the radius.

The file of contact integrals holds `U`\_ij = ∫ φ\_i² φ\_j², `T`\_ij = ∫ φ\_i³ φ\_j, and **`w`\_i = (∫ φ\_i)², the square of
the integral**. T is not symmetric and changes sign with φ\_i or φ\_j. `harmonics` gives the signs of the added functions
that belong to one spherical harmonic. The file has neither a name nor a version.

## Data files of the library

- `data/angular/SpherePoints.jld2`, read by `sphere_point_set`: `xyzsets[N]` is `(points, ratio)` for N points, or
  `nothing`. The points are N × 3 unit vectors, and the ratio is the largest over the smallest distance between nearest
  neighbors. There are 122 sets from 10 to 580 points, without weights.
- `data/angular/cubature_sphere_points.toml`, read by `cubature_sphere_point_set`: 15 symmetric sets with positive
  weights that add up to 4π, the degree up to which they integrate exactly, and the default `l_inject`, `l_flat`, β.
- `data/radial/paper_parity_g10_k6_x2.jld2`, read by `radial_boundary_prototype`: the 32 innermost radial functions of
  the paper, in the coordinate before the map, each with a positive integral. `runtime/final_coefficients_f64` holds
  their coefficients over half-line Gaussians (centers and one width are given), then over two functions x exp(−x²/2α²).
  The loader does not check the checksums, and it takes the two α from the source, not from the file. The program that
  made the file with 256-bit numbers is in `src/radial/radial_boundary_prototypes.jl` of release 0.4.0 and before. The test
  group `radial` makes the functions again by a numerical construction and compares.
- `data/legacy/BasisSets`, read by `legacy_atomic_gaussian_supplement` and the two calls for diatomics: 59 Gaussian basis
  sets as text. A set starts with `#BASIS SET: <Element> <name>`, a shell with a line like `C    S`, and each primitive
  is a line `exponent coefficient`. The coefficients multiply normalized primitives and need no common scale. The Basis
  Set Exchange writes another header, so change it. A line may have several coefficients, one for each contracted function.
  The reader stops at any line that it does not understand. The library reads the first of these: the option
  `basisfile`, the variable `GAUSSLETBASES_BASISSETS_PATH`, this file, `~/BasisSets`.
