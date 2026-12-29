# How the code is organized

This page is a map of `src` for someone who opens it for the first time and wants to change something.
`src/GaussletBases.jl` lists the public names and then includes the other files. A name that is not in its list is private.
Call it as `GaussletBases.name`, or as `GaussletBases.Module.name` if a module holds it.

## The path of a calculation

A calculation starts with coordinate maps and one-dimensional functions, computes their integrals, and ends with two
matrices. H holds the kinetic energy and the attraction of the nuclei. V is the electron–electron interaction in the
integral-diagonal approximation (IDA): V_ij = ∬ φ_i(r) φ_j(r′) / |r − r′| dr dr′ / (w_i w_j), where w_i = ∫ φ_i(r) dr.
**Radial atom:** `AsinhMapping`, `RadialBasisSpec` and `build_basis` make the radial gausslets, and `radial_quadrature`
makes their grid. `atomic_operators` gives the radial matrices, and `atomic_ida_operators` adds the spherical harmonics.
`uhf_scf` solves the Hartree–Fock equations, and `write_fullida_dense_jld2` saves H and V. **Atom with angular gausslets:**
the start is the same, up to `atomic_operators`. `coiflet_angular_profile` makes one set of angular functions, and
`build_atomic_shell_local_angular_assembly` takes one set for each radial function.
`build_atomic_injected_angular_one_body_benchmark` gives H, and `build_atomic_injected_angular_hfdmrg_payload` adds V and
orbitals to start from. **Molecule in nested Cartesian gausslets:** for one atom at the origin or two equal atoms on the z
axis, `cartesian_base_hamiltonian` does everything, and `write_cartesian_ida_hamiltonian` saves the result. For any nuclei
on this axis, call `cartesian_collinear_working_basis`, then `cartesian_collinear_operators`. To add residual Gaussians,
call `cartesian_residual_gto_mwg_system` instead of `cartesian_base_hamiltonian` or `cartesian_collinear_operators`.

## The folders of `src`

| Folder | Files | Lines | What it holds | Open first |
| --- | --- | --- | --- | --- |
| `foundation` | 17 | 6,119 | coordinate maps, the gausslet families G4 to G10, one-dimensional bases, the radial grid, integrals of Gaussians, timing | `bases.jl` |
| `radial` | 3 | 2,850 | matrices of radial gausslets, the stored boundary functions of the radial paper, fits of radial functions by Gaussians | `operators.jl` |
| `atomic` | 11 | 2,658 | atoms in spherical harmonics: angular integrals, V, Hartree–Fock, two electrons, files | `atomic_ida.jl` |
| `angular` | 7 | 5,373 | atoms in angular gausslets: points on the sphere, the functions, H and V, files | `angular_shell_basis.jl` |
| `ordinary` | 15 | 14,462 | matrices of mapped gausslets along one axis, the Gaussian sum for 1/r, Gaussian basis sets, sliced hydrogen chains, older product and Qiu–White bases | `ordinary_mapped_backends.jl` |
| `cartesian` | 76 | 40,920 | nested bases and their Hamiltonians, residual Gaussians, reference densities, orbitals from other programs | `cartesian_base_hamiltonian.jl` |

With `GaussletBases.jl` these are 130 files and 73,387 lines. Each of the 12 folders inside `cartesian` is one module.

## The Cartesian code, from the nuclei to the Hamiltonian

| Step, for one atom or two equal atoms | File in `src/cartesian` | Main function |
| --- | --- | --- |
| 1. Check the input | `cartesian_base_hamiltonian.jl` | `_cartesian_base_inputs` |
| 2. Map the axes and lay out the parent lattice | `pqs_source_box_route_driver_helpers.jl` | `cartesian_parent` |
| 3. Compute all integrals along each axis | `../ordinary/ordinary_mapped_backends.jl` | `_mapped_ordinary_gausslet_1d_bundle` |
| 4. Divide the lattice into cores, shells and slabs | `cartesian_shellification/terminal_geometry.jl` | `raw_terminal_geometry` |
| 5. Choose how to contract each region | `cartesian_terminal_lowering/selection.jl` | `lower_terminal_regions` |
| 5a. For a shell around two atoms, choose the number of functions on each axis | `cartesian_nested_diatomic.jl` | `_nested_diatomic_source_box_dimension_plan` |
| 6. Build the functions | `cartesian_final_basis_realization/`: `pqs_terminal_basis_realization.jl`, `white_lindsey_terminal_basis_realization.jl` | `pqs_terminal_basis_realization`, `white_lindsey_terminal_basis_realization` |
| 7. Compute the kinetic energy | `cartesian_final_basis_realization/pqs_terminal_one_body.jl` | `_assemble_terminal_product_operator!` |
| 8. Compute the attraction to each nucleus | the same file | `_accumulate_terminal_gaussian_sum!` |
| 9. Compute V | `cartesian_final_basis_realization/pqs_terminal_ida.jl` | `assemble_terminal_ida_interaction!` |
| 10. Make the residual Gaussians | `cartesian_residual_gaussians/residual_basis.jl` | `_build_residual_gaussian_basis` |
| 11. Add their one-electron integrals | `cartesian_gaussian_raw_blocks/`: `non_nuclear_blocks.jl`, `nuclear_blocks.jl` | `gaussian_non_nuclear_raw_blocks`, `gaussian_nuclear_raw_blocks_by_center` |
| 12. Add their part of V | `cartesian_residual_gaussians/mwg_interaction.jl` | `assemble_residual_ida_interaction` |
| 13. Return the result and write the file | `cartesian_ida_hamiltonian.jl` | `CartesianIDAHamiltonian`, `write_cartesian_ida_hamiltonian` |

`cartesian_base_hamiltonian.jl` holds the public calls. Its `_cartesian_base_stages` runs steps 2 to 6 in order, and
`pqs_source_box_route_driver_helpers.jl` passes the data between them. The short file
`pqs_source_box_low_order_materialization.jl` calls steps 7 to 9. Steps 10 to 12 run only if you add Gaussians. For nuclei
on a line, `_collinear_terminal_basis` does steps 4 to 6. Hartree screening is a separate call afterwards,
`screened_hartree_correction`. Four modules only keep lists of what to build and compute no coefficients:
`cartesian_route_core`, `cartesian_retained_units`, `cartesian_retained_unit_transform_contracts` and
`cartesian_raw_product_sources`. `cartesian_pair_block_materialization` only contracts the axes for the choice
`source_span = :mapped_comx`.

**Two generations.** The steps above are the present one. The older one makes a *fixed block*: a whole nested basis with its
matrices. It is in `cartesian_nested_faces.jl`, `cartesian_nested_diatomic.jl`, `cartesian_nested_atomic.jl` and
`cartesian_nested_owned_units.jl`, and `ordinary/ordinary_qw_*.jl` compute its Hamiltonian. Its public calls include
`bond_aligned_diatomic_nested_fixed_block`, `one_center_atomic_full_parent_fixed_block` and `nested_cartesian_operators`. Do
not build anything new on it. The present one still uses about 2,000 lines of these older files:

| File | Lines used | What they do | How they are called |
| --- | --- | --- | --- |
| `cartesian_nested_faces.jl` | 980 | number the lattice points, contract one axis (`_nested_doside_1d`), combine the axes on faces and edges (`_nested_face_product`) | mostly directly |
| `cartesian_nested_diatomic.jl` | 520 | choose the number of functions along a bond | directly |
| `ordinary/ordinary_qw_*.jl` | 420 | integrals of added Gaussians, V of matched-width Gaussians (`_qwrg_split_block_matrices`) | mostly by name, looked up while the code runs |
| `cartesian_cross_overlap.jl` | 80 | overlaps of two sets of Gaussians (`_cartesian_supplement_cross_overlap`) | mostly by name, looked up while the code runs |

Such a lookup is written `getfield(parent, :name)`. Before you rename or remove a function there, search for `:name` too. A
missing name shows up only in a calculation that needs it.

**Other files.** The files with `representation` or `cross_overlap` in their names write a product basis or an older nested
basis as coefficients on its parent lattice, and carry orbitals between two such bases (`transfer_orbitals`).
`cartesian_gto_probes.jl` and `cartesian_external_gto_*.jl` compute overlaps with Gaussians and import orbitals from PySCF.
`gaussian_coulomb_reference.jl` and `hamiltonian_corrections.jl` hold exact Coulomb integrals of Gaussians and corrections
made from them. `cartesian_protected_ladder_bundle.jl` makes series of bases that contain chosen Gaussians exactly, and
their Hamiltonians.

## Words that the papers do not use

| Word in the code | Meaning |
| --- | --- |
| parent | the parent lattice of the PQS paper: all products of the mapped gausslets of x, y and z. One axis is a backbone of White and Lindsey |
| axis bundle, PGDG | all matrices of one axis, with the integrals w. PGDG is White and Lindsey's replacement of distorted Gaussians by plain ones |
| `ns`, `q` | `ns` is the number of functions along the side of a shell. `q` is `ns` for PQS and `ns` − 2 for White–Lindsey |
| terminal region | a direct core (the uncontracted central block), a shell or a slab. The regions do not overlap, and together they cover the lattice |
| slab | a flat shell of one or more layers. Its two long directions are contracted, and every layer stays |
| lowering | the choice of how to contract a region, as PQS or as White–Lindsey, and to how many functions |
| route | the same choice for a whole calculation. You make it with `nesting = :pqs` or `:wl`. The code calls it `:pqs_source_box` or `:white_lindsey_low_order` |
| retained unit | the functions that one contraction makes: of a whole shell in PQS, of one face, edge or corner in White–Lindsey |
| terminal block | the final functions of one retained unit, with their coefficients. All blocks together are the final basis |
| support | the lattice points on which a block has coefficients |
| source box, source modes | the source region of a PQS shell and its full COMX contraction. PQS keeps the products that touch the surface |
| doside | a 1D COMX contraction ("do a side"). It makes the side functions of White and Lindsey |
| CPB | coordinate product box: one range of indices for each axis |
| supplement | the Gaussians that you offer to the basis. The part that the gausslets lack becomes the residual Gaussians |
| MWG | matched-width Gaussian of Qiu and White. It stands for a residual Gaussian in V |
| injection, protected | a change of the basis so that it contains given functions exactly: harmonics up to `l_inject` (L_inj), or Gaussians |
| coiflet | in names of angular functions: made by quadrature alignment, with exact moments up to `l_flat` (L_m) |
| EGOI | exact Gaussian orbital integrals: a change of V that gives chosen orbitals their exact Coulomb integrals |
| shell | three things: a layer around a core; one radial function with its angular functions; contracted Gaussians of one l |
| packet, payload | a packet is a set of arrays, such as imported orbitals or an atom's reference density. A payload is the content of a file, in memory |
| sidecar | extra data next to the main object, in a field or a file of its own |
| benchmark | in names of angular functions: it makes the matrices of an atom. It is not a test |

## Where to change what

| Change | Start in | Tests |
| --- | --- | --- |
| A coordinate map | `foundation/mappings.jl`: a type with methods for `uofx`, `xofu`, `dudx`, `du2dx2`. The nested code picks its maps itself, in `_cartesian_one_center_parent_mapping`, `_cartesian_center_list_parent_axis` and `cartesian_collinear_working_basis` | `core`, `radial`, `cartesian` |
| A set of angular points | give points and weights to `coiflet_angular_profile`, or add them to `data/angular/cubature_sphere_points.toml` | `angular_public` |
| A one-electron operator for radial or angular gausslets | `radial/operators.jl`; `build_atomic_injected_angular_cartesian_moments` as a model | `radial`; `angular` |
| A one-electron operator for nested gausslets | `pqs_source_box_low_order_materialization.jl`; for the residual Gaussians, `non_nuclear_blocks.jl` | `cartesian` |
| The choice of residual Gaussians, or their part of V | `residual_basis.jl`, or `mwg_interaction.jl` | `cartesian`, `misc` |
| The division into cores, shells and slabs | `terminal_geometry.jl` | `cartesian`, `pqs_release` |
| The number of functions along a bond | `_nested_diatomic_choose_shell_axis_retain_count` in `cartesian_nested_diatomic.jl` | `cartesian`, `pqs_release` |
| The Gaussian sum for 1/r | `ordinary/ordinary_coulomb.jl` | `core`, `cartesian` |
| A file format | `cartesian_ida_hamiltonian.jl`, `atomic/fullida_dense_export.jl`, `atomic/sliced_ham_export.jl`; `angular/angular_sequence_export.jl` | `ida`; `angular_public` |
| Orbitals from another program | `cartesian_external_gto_interchange.jl` | `cartesian` |
| Hartree screening | `cartesian_reference_density/screened_hartree_correction.jl` | `screening_release` |
| A public name | the list in `GaussletBases.jl`, and a docstring | `core`, `docs` |

The page [For developers](index.md) says how to run a group of tests.

## Conventions

- Units are Hartree atomic units. Kinetic matrices include the ½, and nuclear matrices include the minus sign.
- `atomic` uses complex harmonics. `angular` uses real ones that keep the factor (−1)^m: for l = 1, the functions m = −1, 0,
  1 are −y, z, −x times √(3/4π)/r. `ylm_channels` lists l upward and, for each l, m from −l to l.
- `atomic_ida_operators` lists all radial functions of the first (l, m), then those of the next. The angular code and
  `fullida_dense_payload` list all angular functions of the first radial function, then those of the next.
- On the parent lattice z runs fastest, then y. The final basis lists the blocks in order, then the residual Gaussians.
- For harmonics, `atomic_ida_density_interaction_matrix` and the files hold only the interaction of the densities |Y_lm|².
  `uhf_scf` and `atomic_ida_two_electron_problem` use all angular terms.
- Every Hamiltonian file holds V already divided by w_i w_j. No public writer saves the functions of a basis. There is no
  writer for nuclei on a line, or for angular functions from `coiflet_angular_profile`.

| Is V divided by w_i w_j? | Public functions that return V, or its radial part |
| --- | --- |
| yes: radial functions, harmonics | `multipole_matrix`, `multipole`, `radial_multipole`, `atomic_operators`, `atomic_ida_operators`, `atomic_ida_density_interaction_matrix`, `atomic_ida_two_electron_problem`, `fullida_dense_payload`, `sliced_ham_payload`, `atomic_hamv6_payload`, `angular_benchmark_exact_hamv6_payload` |
| yes: angular gausslets | `build_atomic_injected_angular_hf_style_benchmark`, `build_atomic_injected_angular_hfdmrg_hf_adapter`, `build_atomic_injected_angular_hfdmrg_payload`, `build_atomic_injected_angular_small_ed_benchmark`, `build_atomic_fixed_radial_angular_sequence`, `atomic_fixed_radial_angular_level_dense_payload`, `atomic_fixed_radial_legacy_dmrgatom_payload` |
| yes: Cartesian | `cartesian_base_hamiltonian`, `cartesian_residual_gto_mwg_system`, `cartesian_collinear_operators`, `read_cartesian_ida_hamiltonian`, `ordinary_cartesian_ida_operators`, `ordinary_cartesian_product_operators`, `ordinary_cartesian_qiu_white_operators`, `nested_cartesian_operators`, `apply_ordinary_cartesian_corrections`, `ordinary_cartesian_corrected_branch`; the field `pair_sum` of the older nested blocks from `one_center_atomic_full_parent_fixed_block`, `one_center_atomic_legacy_profile_fixed_block` and `bond_aligned_diatomic_nested_fixed_block` |
| like the V that you pass in | `egoi_density_density_correction`, `egoi_stationary_hamiltonian_correction`, `ordinary_cartesian_egoi_stationary_correction` |
| only along the chain | `sliced_vee`, `sliced_row!` |
| no | `gaussian_coulomb_pair_matrix`, `egoi_target_coulomb_matrix`, `ordinary_cartesian_projected_gaussian_target`; the contact integrals (no 1/r) `atomic_contact_integrals`, `materialize_atomic_contact_integrals` |

| Writer | What the file holds |
| --- | --- |
| `write_cartesian_ida_hamiltonian` | the kinetic matrix; for each nucleus, the attraction to a unit charge there; V; charges, positions and numbers of electrons. `read_cartesian_ida_hamiltonian` computes the nuclear repulsion. With the keyword `hamfile`, `cartesian_base_hamiltonian` writes this file and adds the input and a center for each function |
| `write_fullida_dense_jld2` | H, V and the number of harmonics for each radial function |
| `write_sliced_ham_jld2`, `write_atomic_hamv6_jld2` | H, its kinetic and nuclear parts, and V, in blocks, one for each pair of radial functions, with l and m. The two list the harmonics in different orders |
| `write_angular_benchmark_exact_hamv6_jld2` | the same, only for the harmonics that an angular basis contains exactly |
| `write_atomic_fixed_radial_angular_level_jld2` | H, V and orbitals to start from |
| `write_atomic_fixed_radial_legacy_dmrgatom_jld2` | for the program `dmrgatom.jl`: H, V and a center for each function |
| `write_atomic_fixed_radial_angular_overlap_sidecar_jld2` | the overlap of two angular bases |
| `write_atomic_contact_integrals_jld2` | ∫ φ_i² φ_j², ∫ φ_i³ φ_j and w_i² |

## Habits in the code

Rules 26 to 33 of `AGENTS.md` come first. These habits make the code easy to read:

- Fill an array with a comprehension when each element has a simple formula: `[f(i, j) for i in 1:n, j in 1:m]`. Keep the
  buffers that `mul!` or a sum reuses.
- Write simple nested loops on one line: `for i in 1:n, j in 1:m`. But do not squeeze an inner loop that is worth following.
- Use array syntax for standard things, such as `offsets = [0; cumsum(dims)]`.
- Take a view of a slice that you use more than once and do not change.
- Pass a keyword by its name alone where the variable has the same name: `solve(H; tolerance)`.
- Form the inverse square root of an overlap matrix as `inv(sqrt(Symmetric(S)))`, and look at its eigenvalues separately.
- Give a function a small result with named fields. If three or more values always travel together, make them one object.

## Parts that nothing uses at present

1. `cartesian_nested_experimental_geometries.jl`, and about 1,500 lines of `cartesian_nested_faces.jl`: the methods that take one
   set of matrices for all three axes. Four functions beside them stay. Every shell needs `_nested_doside_1d`,
   `_nested_interval_data` and `_cartesian_source_box_axis_transform`. The older blocks for one atom need
   `_nested_fixed_block(sequence, bundle)`.
2. `foundation/partitions.jl`, `hierarchical_partitions.jl`, `leaf_pgdg.jl` and `global_leaf_contraction.jl`. Only tests and
   examples 9 to 13 use them. Their 28 names are public, so they go only at a release that the changelog names (rule 26).
3. Records that no result reads. `pqs_source_box_route_driver_skeletons.jl` and the mask from
   `ordinary/ordinary_pgdg_refinement_masks.jl` are made in every run, so remove them together with the lines that make
   them. The functions `cartesian_pair_terms`, `cartesian_assembly` and `cartesian_report` have no caller in the library.

Search the programs outside the library before you remove any of these (rule 9). `represented_molecular_hartree.jl` also has no
caller in the library, but it stays: its test is the only independent check of the fitted field of an atom.
