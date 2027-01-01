# Changelog

## Unreleased

### Removed

- The two older nested bases for one atom (`one_center_atomic_full_parent_fixed_block` and
  `one_center_atomic_legacy_profile_fixed_block`), their shell counts (`one_center_atomic_nested_structure_diagnostics`)
  and their report (`one_center_atomic_nested_structure_report`) are gone. Use
  `cartesian_base_working_basis` for the functions and `cartesian_base_hamiltonian` for h and V.
  Choose `nesting = :wl` for White–Lindsey shells. The old shell report has no equivalent.
- The full lattice for two like atoms (`bond_aligned_homonuclear_qw_basis`) and the older nested bases for two atoms are gone, with
  `bond_aligned_diatomic_nested_fixed_source`, `bond_aligned_diatomic_nested_fixed_block`, `bond_aligned_diatomic_nested_geometry_diagnostics`,
  `bond_aligned_diatomic_geometry_payload` and `bond_aligned_diatomic_source_geometry_payload`. The full lattice for two atoms has no public replacement.
  For two atoms on the z axis, `cartesian_base_working_basis` and `cartesian_base_hamiltonian`
  build nested bases with `nesting = :pqs` or `:wl`. For pictures use `centers` and `gausslet_range`.
  The old source boxes and end caps have no equivalent.
- `ordinary_cartesian_qiu_white_operators` no longer takes a diatomic basis or a nested block. Use
  `cartesian_residual_gto_mwg_system` with added Gaussians or `cartesian_base_hamiltonian` without them.
  The call for one atom on a full lattice stays.
- The hydrogenic 1s shift (`HydrogenicCoreBranchCorrectionSpec` and `ordinary_cartesian_corrected_branch`) and
  `assembled_one_body_hamiltonian` are gone. Use `one_body_hamiltonian(ham)` for a Hamiltonian.
  For a system with added Gaussians use `one_body_hamiltonian(system.hamiltonian)`. For a Qiu–White atom read
  `operators.one_body_hamiltonian`. Added Gaussians or `screened_hartree_correction` can improve the energy near a nucleus.
  Neither forces the 1s energy to be exact.
- The value `residual_keep_policy = :legacy_profile` of `ordinary_cartesian_qiu_white_operators` is gone. It did the same as
  `:near_null_only`, the default.
- The field `transfer_path` in the diagnostics of `basis_projector` and `transfer_orbitals` is gone, because there is only one way to do it now.
- Some records in results that describe how a calculation ran are gone, because nothing read them: `exact_channel_ranges` of atoms in angular gausslets,
  `coulomb.transverse_terms` of the hydrogen chains, and 16 entries of `diagnostics` from `screened_hartree_correction`, such as `q0_min`.
  The result of `ordinary_cartesian_qiu_white_operators` no longer has `nuclear_charges`, `residual_nucleus_indices`, `kinetic_one_body`, `nuclear_one_body_by_center`
  and `nuclear_term_storage`, and its `orbitals` no longer have `owner_nucleus_index`. They were for two atoms.
- A file format for imported orbitals in a basis with protected Gaussians is gone. It was never public, and we found no program that uses it.
- `profile_id` and `level_id` in files of angular gausslets are other ids than in 0.5.0 for the same functions. Do not compare them between versions.
- Example 29 is gone, and with it the row that has Gaussians on each axis (`GaussletBases.hybrid_mapped_ordinary_basis`, which was not public).

### Added

- `transfer_orbitals`, `basis_projector` and `cross_overlap` take any two Cartesian bases, also those with shells made by
  `cartesian_base_working_basis`, `cartesian_residual_gto_mwg_system` and `cartesian_collinear_working_basis`. Before, they took only
  full lattices. The numbers for these stay the same to about 1e-11. For an added Gaussian that the lattice almost describes, large numbers cancel, and the old and
  the new number can differ by up to 1e-8. `materialize_projector = false` now works for every basis. A representation that contradicts itself after a change by hand stops the
  call.
- The pages of the reference have a short example for most groups of functions. They run with every build of the website.
- Example 43 computes LiH from h and V alone: Hartree–Fock, then the correlation energy to second order (MP2). It needs no other program.

### Mistakes that no longer give a wrong number without a message

These calls now stop:
- `match_hartree_fock` for a reference that records more or fewer electrons (`origin`) than it has occupied orbitals for the two spins, as when one spin got lost, or whose orbitals are not orthonormal in the overlap matrix of their Gaussians;
- `onsite_shift` for functions that cannot be gausslets, as when `gausslets` also names the Gaussians that an ordinary set such as cc-pVTZ adds;
- `density_density_restricted_fock`, `stationary_fock_one_body_correction` and the `egoi_` functions for h, V, a density or a target matrix that is not square or not symmetric.
  If only one triangle is filled, pass `Symmetric(A, :U)` or `Symmetric(A, :L)`;
- `fock_matrix`, `fock_matrix_alpha`, `fock_matrix_beta`, `uhf_energy`, `uhf_step` and `uhf_scf` for a density with 1.01 or more electrons of one spin in an
  orbital, such as that of both spins of a closed shell, or one that is not symmetric;
- `atomic_operators` for a grid on which the overlaps of the inner radial functions are wrong by 0.05 or more;
- `nuclear_matrix` and `centrifugal_matrix` for a grid with points that are not numbers, and `direct_matrix` and `exchange_matrix` for an atom put together by hand from parts with different numbers of orbitals;
- `atomic_contact_integrals` for weights on the sphere that do not add up to 4π, and all calls that take radial functions and an angular assembly made for other radii;
- `build_atomic_injected_angular_small_ed_benchmark` for a number of electrons other than two, and with a Hartree–Fock result made for another nucleus, other radial functions or another grid. It gave the energy of that result, without a word;
- `ordinary_cartesian_qiu_white_operators` without the nuclear charge `Z`. It took 2, also with the Gaussians of another atom;
- `egoi_density_density_correction` and `egoi_stationary_hamiltonian_correction` for orbitals that are not normalized, such as columns of `gto_overlap_matrix`. V became too large, and the reported error was nearly zero;
- `build_atomic_injected_angular_hfdmrg_hf_adapter` for an `interaction` that is not symmetric to 1e-4 of its largest element;
- `fullida_dense_payload` and `write_fullida_dense_jld2` for a second interaction `Vps` that is not symmetric in the same sense or has the wrong size;
- `fit_asinh_mapping_for_strength` if the functions reach `xmax` only with a useless spacing at the nucleus. It gave a box of another size;
- `AsinhMapping` and `CombinedInvsqrtMapping` for `tail_spacing = Inf`, which gave coordinates that are infinite or no numbers;
- `shell_local_angular_profile`, and all that builds on it, for points at which a combination of the harmonics vanishes, as for two or three rings of points. The functions were then
  not orthonormal, and the energies wrong. The sets of the library are not affected unless you choose a larger `l_inject`;
- `HalfLineBasisSpec` and `RadialBasisSpec` for a map that moves the point 0. All functions then began at another point;
- `mapped_cartesian_hydrogen_energy(operators, expansion)` if `expansion` is not the sum for 1/r that the operators were made with.

These calls now warn:
- `cartesian_collinear_working_basis` if the outermost nuclei are too far apart for the sum for 1/r: with its 45 terms from about 140 bohr on;
- `pair_energies` and `fit_onsite_pair_correction` if the orbitals miss a solution of restricted or unrestricted Hartree–Fock for h and V by 0.01 Ha or more, as when one of them has another order;
- `atomic_pair_correction` if a reference is the pair energy of another atom in the table, as when those of Li and H⁻ are exchanged;
- `atomic_pair_correction` if the correction is so strong that `V_ii` became zero where the atoms have 0.02 electrons or more, as for LiH at 4.5 bohr with q = 3;
- `match_hartree_fock` if the reference does not say for which nuclei it was made;
- `screened_hartree_correction` if the repulsion of the reference density with a fitted field differs by more than 10% from the value given for this density;
- `cartesian_residual_gto_mwg_system` if a nucleus loses all its added Gaussians through `below_cutoff = :drop`;
- `egoi_stationary_hamiltonian_correction` for occupations other than 0 and 2, because its condition holds for closed shells only. Orbitals with an occupation below 1e-8 now count as empty;
- `atomic_hartree_fock` if an occupied orbital lies above 0, as in He⁻ and Be⁻. That electron is not bound, and the energy depends on `rmax`;
- `import_external_gto_orbitals` if the other program had a nucleus where the basis has none of this charge, as when its lengths were in Å, and both know their nuclei;
- `build_atomic_shell_local_angular_assembly` if harmonics up to l = 256 do not describe the angular functions, as for points crowded at the poles. The energies may then be inaccurate.

### Corrected
- `lanczos_ground_state` could easily call an excited state converged. Without `v0` it began with a vector that stays the same when the two electrons change
  places, so it could miss a lowest state that changes its sign, such as the triplet of two electrons in p functions. For other states a converged
  energy stays the same to about `tol`, but the method now needs more steps, and `krylovdim` and `maxiter` are 400 without a value of yours, not 200.
  A small residual still does not prove that the state is the lowest one. The help says how to check it.
- `build_atomic_injected_angular_hfdmrg_payload` and `build_atomic_injected_angular_hfdmrg_hf_adapter` gave five electrons for `nelec = 4, nup = 3`.
  The other spin now gets the rest, and numbers that do not fit each other stop the call.
- `fullida_dense_payload` and `write_fullida_dense_jld2` stored the second interaction `Vps` in the order of the functions in memory, but h and V in that of the file.
  Now all three have the order of the file. Give `Vps` in the order of `atomic_ida_density_interaction_matrix(ops)`.
- `ordinary_cartesian_qiu_white_operators` with p or d Gaussians mixed px, py and pz as rounding chose, and V depends on the mixture. So two machines, or
  the two values of `gausslet_backend`, gave energies that differed by up to 0.02 mHa for Ne on a good lattice, and by some mHa on a coarse one. For an atom at the center of
  its lattice the functions now stay px, py and pz, and two d functions with equal eigenvalues become 2z² - x² - y² and x² - y².
  Elsewhere the mixture is always the same. This moves the energy of Ne by up to 0.04 mHa on a good lattice
  (a spacing of 0.22 bohr at the nucleus), by 25 mHa on a coarse one (0.63 bohr), and by more in a box too small for the atom. Nothing changes for s functions alone.
- `ordinary_cartesian_qiu_white_operators` with `interaction_treatment = :ggt_nearest` takes V from the nearest gausslet. If several are equally near, as for an atom at the center of a
  lattice with an even number of functions along each axis, rounding chose one. Now it is always the first. In a test with Ne on such a lattice the repulsion
  of two electrons was 3.64 or 3.67 Ha, as rounding chose, and is 3.81 Ha now. The default, `:mwg`, does not change.
- `cartesian_residual_gto_mwg_system` with `below_cutoff = :drop` mixed px, py and pz of an atom, and px and py of atoms on the z axis, in the same way where it left out a
  combination of the Gaussians. Another processor, or another last digit of a spacing, then gave another energy. The functions now stay px, py and pz.
  With the usual cutoff and cc-pV5Z or cc-pV6Z up to f functions something is left out only from q = 7 on, and for Li with d functions from q = 6 on, with
  White–Lindsey shells up to two steps earlier. There the Hartree–Fock energy moved by at most 0.003 mHa in our tests, but empty levels can move by some mHa.
  With a higher cutoff the energy moves more: by 0.007 mHa for C₂ at n_s = 5 with 1e-6, by 1 to 2 mHa for N₂ at q = 4 with 1e-5 and up to 27 mHa at q = 3 in a small box, where leaving functions out already costs 0.3 Ha, and by 5 to 7 mHa for neon at q = 4
  with 1e-4, where the three 2p levels also differed by up to 0.7 mHa. Where nothing is left out, all numbers stay the same bit for bit.
- If a call stops because the gausslets already describe a combination of the added Gaussians, its advice for `leave_out` depended on rounding when several functions do
  equally well. For Li with cc-pV5Z it could name `s3`, `s4` or the contracted 2s function `s5`. Now a single Gaussian that does about as well goes first, and the advice is
  the same each time.
- `UniformBasisSpec` left out the last function for some lengths of the row, as from -24 to 24 in steps of 0.1.
- `integral_weight` of a stretched function was wrong where the map stretches much, and by at most 4e-5 in the
  finished radial functions. No energy uses these numbers of the radial functions.
- `fit_radial_ylm_to_solid_harmonic_gto` left out the narrowest Gaussians for heavy atoms, so the fit was not the best one. The energy of a 3d orbital of
  chromium or krypton came out 5 to 12 mHa too high. For atoms up to neon with the usual sets nothing changes. `fit.diagnostics` always gave the true error.
- `SpherePointSet` for points in single precision (`Float32`), `real_spherical_harmonic` within 1e-6 of the z axis, and the field `final_kinetic` for two points
  that are almost opposite had errors of 1e-8 to 1e-4.
- `widths` and `gaussians` of `legacy_atomic_gaussian_supplement` did not belong to the contracted s functions, because they took the coefficients for Gaussians of
  height 1. `basis_metadata` of a set that stands at another `center` gave its nucleus as (0, 0, 0). The library uses none of these for an energy.
- `one_body_hamiltonian` gave the stored matrix itself for the results of `match_hartree_fock` and `atomic_gausslet_system` and for nuclei on a line, so a change of it also changed the
  result. So did `integral_weights` and `centers` for `atomic_gausslet_system`. They now give a copy, as for molecules.
- A loosely bound pair, such as H⁻ in `atomic_pair_correction`, could need more than 100 steps, and then the call stopped. It now needs fewer, for one H⁻ beside Li
  (q = 3, `padding = 20`) about 20 instead of 72, and up to 1000 are allowed. If a pair still does not converge, the message names the atom. The strengths stay the same.
- `pair_energies` stopped at a residual of 1e-6 Ha, where it could still mix two states less than a millihartree apart and then give the energy of the higher one. It now goes on to 1e-8 Ha,
  as the fit of the strengths always did. Otherwise the numbers change by far less than `tol`, in LiH by less than 1e-9 Ha. In small models with special sites the search also missed the lowest state,
  because it treated all pairs of levels close to the energy alike.
- The example programs `diatomic.py` and `diatomic.jl` for the pair correction put the functions along the bond closer together (`angular_resolution_scale = 1.0`) if a nucleus is heavier than
  beryllium. LiH and H₂ stay the same. Errors with the correction at q = 3: in FH from 3.8 to 10.2 mHa between 1.5 and 2.3 bohr, before from 3.7 to 15.5 mHa; in N₂ from 2.7 to 11.8 mHa between
  1.9 and 2.4 bohr, before from 0.9 to 10.4 mHa. At q = 4 and the usual distances: FH 3.3 mHa, before 3.6; N₂ 0.5 mHa, before −0.6. N₂ needs 577 functions in place of 537 at q = 3 and 1,360 in place of 1,088 at q = 4.
- `atomic_ida_two_electron_problem`, and `build_atomic_injected_angular_small_ed_benchmark` with it, estimates the memory that it needs and stops if that is more than `memory_limit_gib`, 16 GiB if you give nothing. With s, p and d functions of 23 radial functions it asked for 59 GB without a word.
- `cartesian_residual_gto_mwg_system` for nuclei on a line and `gaussian_coulomb_pair_matrix` took the Gaussians of only some of the calls that read a named set
  (`legacy_atomic_gaussian_supplement` and the two for molecules). Now they take the results of all three as they are.
- `bin/pqs_paper_h2_driver.jl` with `system=:h2` stopped since version 0.3.0, because the library's cutoff for added Gaussians had changed. It now asks for the one of the paper, 1e-6.
- A limit for the width of added Gaussians (`max_width`) gave coefficients NaN, or stopped with a message that did not fit, if a file of your own lists all exponents for each
  function, with zeros, and the limit leaves only zeros of one. Now this function is left out. The sets of the library have no such zeros.
- `potential_relative_max` and `potential_relative_l2` of a saved reference atom counted the charge at each grid point twice, and so they measured the grid and not the fit. For the two
  inner electrons of Be they are now 3e-6 both, before 0.0023 and 0.00034. No Hamiltonian uses these two numbers.
- `xofu` of an `AsinhMapping` returned infinity or a far too large distance some hundred bohr from the nucleus, where `sinh` is enormous.
- `bin/export_pyscf_cartesian_gto.py` could leave one of its two files behind if it was interrupted. With the new option `--replace` it replaces the files of an earlier export, but only
  when the new ones are complete. An interruption between the two brings the old files back. The example programs use this option. Before, they deleted the old files first.

### Faster
- h and V of a molecule take down to a third of the time they took. With two processor cores N₂ took 7 seconds in place of 21 at q = 3
  (537 functions with `padding = 20` and `angular_resolution_scale = 1.4`) and 23 in place of 66 at q = 4 (1,088 functions). Lighter molecules gain less: LiH at q = 3 took 1.4 in place of 2.7,
  H₂ at q = 5 2.1 in place of 4.8, and H₂ at q = 3 0.7 in place of 1.0. The numbers are the same to rounding. In a dozen molecules and
  atoms the largest change was 4e-9 Ha in h, for an added Gaussian, and 2e-11 Ha in V.
- `build_basis` of a `HalfLineBasisSpec` is three to seven times as fast, with the same bits.
- For a molecule with added Gaussians `potential_matrix` takes a third to a half of the time it took. With two processor cores a
  quadratic potential took 15 seconds in place of 40 for LiH with 1,521 functions, and −1/r 13 in place of 40 for FH with 2,293.
  The boxes are the same, and so is the matrix to rounding. Rounding errors between added Gaussians had reached 6e-9 Ha. Where they were largest, they are
  now more than a thousand times smaller. For small systems the gain is smaller too, for H₂ with 113 functions a third of the time.

## v0.5.0

### Fewer public names
- Get functions from `basis[i]`, their expansions from `stencil`, and the terms from `terms`. In place of
  `contract_primitive_vector` and `contract_primitive_diagonal`, use `stencil_matrix(basis)' * v`
  and `contract_primitive_matrix(basis, Diagonal(d))`.
- Use the results of the basis, operator, geometry, projection, correction and angular builders directly.
  Their internal types and intermediate steps no longer enter the caller's namespace.
  For a stretched row, `mapped_ordinary_one_body_operators(basis; backend = :auto)` has the matrices of `mapped_pgdg_localized`, and
  `backend = :pgdg_experimental` those of `mapped_pgdg_prototype`. The centers and weights of these functions are not public any more. Those
  from `centers(basis)` and `integral_weights(basis)` belong to the row itself and differ a little.
  Use `one_center_atomic_legacy_profile_fixed_block` for an older atomic block. For hydrogen see examples 24 and 25.
  For two opposite spins in a normalized real orbital c, its repulsion is `dot(c.^2, V, c.^2)`.
- Replace `gto_occupancy_matrix` with `B * Diagonal(weights) * B'` for `B` from `gto_overlap_matrix`.
  Where the weights were left at `:uniform`, this is `B * B'`.
  A radial fit is the sum over k of `fit.coefficients[k, i] * r^(fit.l + 1) * exp(-fit.exponents[k] * r^2)` for u(r) = r R(r) of orbital i. Use
  `project_radial_ylm_gto_adapter_to_cartesian` for a projection onto a working basis.
  The separate `project_cartesian_gto_to_supplement_subspace` has no direct replacement.
- In place of `ordinary_cartesian_egoi_stationary_correction`, pass h, V and then `projected_orbitals`, `exact_target` and `occupations` from
  `ordinary_cartesian_projected_gaussian_target` to `egoi_stationary_hamiltonian_correction` in an orthonormal basis.
  For a symmetric F and orthonormal occupied columns Q, `occupied_virtual_fock_residual` was
  `(I - P) * F * P` with `P = Q * Q'`.
- Replace `curated_sphere_point_set` and its list with `sphere_point_set` and `sphere_point_set_orders`.
  For your own points use `SpherePointSet`. The spiral generator and point optimizer are gone.
  Read `overlap` and `kinetic` of the assembly and the two SCF results directly. Use `build_atomic_injected_angular_hfdmrg_payload`
  for starting orbitals and `write_atomic_hamv6_jld2` for its low-l reference, on the field `exact_ida_reference` of the
  Hartree–Fock benchmark, which is `hf_style.exact_ida_reference` of the one for two electrons.

### Removed
- The experimental partitions and leaf Gaussians of examples 09–13 have no direct successor.
  For one row use `build_basis` and `basis_representation`. For nested regions in space use `cartesian_base_hamiltonian`.
- For unlike atoms use `cartesian_base_hamiltonian`. For chains use `cartesian_collinear_working_basis` and
  `cartesian_collinear_operators`. The older full lattices, including squares and their geometry reports, are gone.
  There is no public builder for a square.
- Use `ordinary_cartesian_qiu_white_operators` in place of `ordinary_cartesian_product_operators` and
  `nested_cartesian_operators`. Use the objects returned by that call, `orbitals` and `legacy_s_gaussian_data`
  in place of the aliases `QiuWhiteResidualGaussianOperators`, `QiuWhiteHybridOrbital3D` and `LegacySGaussianData`.
- For the hydrogenic projector use `ordinary_cartesian_corrected_branch` with `HydrogenicCoreBranchCorrectionSpec`
  and `orbital_selector = :global_lowest`. It returns matrices in place of the operator wrapper from
  `apply_ordinary_cartesian_corrections`.
- For the oscillator use the kinetic matrix and a quadratic `potential_matrix` in a Cartesian basis.
  See example 42. The one-dimensional `ordinary_sho_hamiltonian` and `ordinary_sho_spectrum` of example 30 are gone.
- Replace the old dmrgatom file and payload with `write_atomic_fixed_radial_angular_level_jld2` and
  `atomic_fixed_radial_angular_level_dense_payload`. The file format differs.

### Numbers
- A call that worked in 0.4.0 and is still there gives the same numbers. A replacement can add in another order and differ in the last digits.
- `one_center_atomic_nested_structure_diagnostics` stopped for an atomic basis without any shell around its core. Now it returns counts of 0.

### All 108 names that are no longer public
- These 39 are still in the library, for its own use. `GaussletBases.` before the name reaches them, but they can change without notice:
  `AtomicInjectedAngularHFStyleBenchmark`, `AtomicInjectedAngularSmallEDBenchmark`, `BondAlignedDiatomicGeometryBox3D`,
  `BondAlignedDiatomicGeometryNucleus3D`, `BondAlignedDiatomicGeometryPayload3D`, `BondAlignedDiatomicGeometryPoint3D`,
  `BondAlignedDiatomicQWBasis3D`, `BoundaryGausslet`, `build_atomic_injected_angular_hfdmrg_hf_seeds`,
  `build_one_center_atomic_full_parent_shell_sequence`, `CartesianBasisProjector3D`, `CartesianBasisTransferDiagnostics`,
  `CartesianOrbitalTransferResult`, `CartesianProductOrbital3D`, `FunctionStencil`, `LegacyAtomicGaussianShell`, `LegacyAtomicGaussianSupplement`,
  `LegacyBondAlignedDiatomicGaussianSupplement`, `mapped_pgdg_localized`, `mapped_pgdg_prototype`, `MappedGausslet`, `MappedOrdinaryOneBody1D`,
  `MappedPGDGLocalized1D`, `MappedPGDGPrototype1D`, `OneCenterAtomicNestedLayerStructure`, `OneCenterAtomicNestedStructureDiagnostics`,
  `ordinary_cartesian_vee_expectation`, `OrdinaryCartesianBranchCorrectionResult`, `OrdinaryCartesianOperators3D`, `OrdinaryCartesianOrbital3D`,
  `OrdinaryProjectedHamiltonianCorrectionTarget`, `QWRGResidualSpaceDiagnostics`, `RadialYlmCartesianGTOAdapter`,
  `RadialYlmCartesianProjectionResult`, `RadialYlmSolidHarmonicGTOFit`, `ShellLocalAngularProfileKey`, `ShellLocalAngularProfileOverlap`,
  `StationaryFockCorrectionResult`, `StencilTerm`.
- These 69 are gone:
  `angular_benchmark_exact_hamv6_payload`, `apply_ordinary_cartesian_corrections`, `atomic_fixed_radial_legacy_dmrgatom_payload`,
  `atomic_injected_angular_hf_style_diagnostics`, `atomic_shell_local_angular_diagnostics`, `augment_leaf_pgdg`,
  `axis_aligned_homonuclear_square_lattice_geometry_diagnostics`, `axis_aligned_homonuclear_square_lattice_qw_basis`,
  `AxisAlignedHomonuclearSquareLatticeQWBasis3D`, `basis_partition`, `BasisBox1D`, `BasisPartition1D`, `bond_aligned_diatomic_plane_slice`,
  `bond_aligned_heteronuclear_qw_basis`, `bond_aligned_homonuclear_chain_geometry_diagnostics`, `bond_aligned_homonuclear_chain_qw_basis`,
  `BondAlignedDiatomicGeometryPlaneSlice3D`, `BondAlignedHomonuclearChainQWBasis3D`, `box_block`, `box_children`, `box_coupling`, `box_indices`,
  `box_level`, `box_parent`, `boxes`, `build_global_mapped_primitive_layer`, `build_leaf_pgdg`,
  `build_one_center_atomic_legacy_profile_shell_sequence`, `CartesianGTOSubspaceProjectionResult`, `contract_leaf_boxes`,
  `contract_primitive_diagonal`, `contract_primitive_vector`, `curated_sphere_point_set`, `curated_sphere_point_set_orders`, `CuratedSpherePointSet`,
  `diagnose_qwrg_residual_space`, `evaluate_radial_ylm_gto_fit`, `fibonacci_sphere_point_set`, `GlobalMappedPrimitiveLayer1D`, `gto_occupancy_matrix`,
  `hierarchical_partition`, `HierarchicalBasisBox1D`, `HierarchicalBasisPartition1D`, `HydrogenicCoreProjectorCorrectionSpec`, `leaf_boxes`,
  `leaf_contractions`, `leaf_primitive_indices`, `LeafBoxContraction1D`, `LeafBoxContractionLayer1D`, `LeafGaussianSpec1D`, `LeafLocalPGDG1D`,
  `LegacySGaussianData`, `nested_cartesian_operators`, `occupied_virtual_fock_residual`, `optimize_sphere_point_set`,
  `ordinary_cartesian_egoi_stationary_correction`, `ordinary_cartesian_product_operators`, `ordinary_sho_hamiltonian`, `ordinary_sho_spectrum`,
  `OrdinaryCartesianCorrectionResult`, `primitive_leaf_boxes`, `primitive_origins`, `project_cartesian_gto_to_supplement_subspace`,
  `QiuWhiteHybridOrbital3D`, `QiuWhiteResidualGaussianOperators`, `refine_partition`, `TimedNestedFixedBlockBuild`,
  `write_angular_benchmark_exact_hamv6_jld2`, `write_atomic_fixed_radial_legacy_dmrgatom_jld2`.

## v0.4.0

### Added
- The on-site pair correction, which lowers `V_ii` a little so that pairs of electrons get the right energy in a coarse basis. [The manual](docs/src/manual/pair_correction.md)
  explains it. `onsite_shift`, `group_fractions`, `symmetric_sites` and `onsite_pair_correction` make the corrected V, `pair_energies` solves for each pair of electrons,
  `fit_onsite_pair_correction` finds the strengths, `missing_pair_energy` gives the constant for the pairs that are not fitted, and `atomic_pair_correction` takes the
  strengths from the atoms of a molecule. `atomic_pair_energies` holds the energies of all pairs of electrons in the atoms from He to Ne, `atomic_hybrids`
  makes the hybrids to which they belong, and `localize_orbitals` localizes the orbitals of a molecule. Two programs in `examples/pair_correction` go from PySCF through the correction and, for two atoms, on to coupled cluster.
- `match_hartree_fock` changes h so that the Hartree–Fock state of a PySCF calculation is also the solution in a gausslet basis, with the same energy. In open shells its
  orbitals agree approximately. `neutral_atom_screening` takes the
  repulsion of the neutral atoms of a molecule from their Gaussians. `bin/export_pyscf_cartesian_gto.py` writes the energies for this (format version 2) and accepts
  restricted open shells.
- The atoms of *Beyond CCSD(T)* and of the pair correction, from Li to Ne. `atomic_hartree_fock` computes the Hartree–Fock state in a fine basis, and `atomic_gausslet_system`
  makes h and V in radial and angular gausslets together with the 1s, 2s and 2p orbitals of that state. `match_hartree_fock`, `integral_weights` and `gausslet_range`
  accept the result. `uhf_scf` can begin with densities of your own (`start`), and `atomic_ida_operators` accepts a part of the harmonics of one l.
- The website has a page with [corrections to published papers](docs/src/errata.md). The first two are the energy of the beryllium atom in *Angular gausslets*
  and the number of even functions in *Radial gausslets*.
- `cartesian_residual_gto_mwg_system` and `cartesian_base_hamiltonian` take two unlike nuclei, such as those of LiH. Each nucleus
  has its own spacing and its own Gaussian set. Only `q` is needed now, also for a row of atoms with `cartesian_collinear_working_basis`:
  the spacings and the size of the box have usual values. In a basis for two unlike nuclei, a shell around one nucleus that is more than
  three times as long as wide can get more functions along the bond.
  New settings are `padding` (how far the box reaches beyond the nuclei), `keep_within` (gausslets farther than this from all nuclei
  are left out) and `angular_resolution_scale` (1.0 instead of 1.4 puts more functions along the bond, for molecules with p electrons),
  and for the Gaussians `leave_out`, `cutoff` and `below_cutoff`.

### Changed
- If the gausslets already describe a combination of the added Gaussians (an eigenvalue of 10⁻⁸ or less), the call stops
  and says which function to leave out. Before, it left out the combination, which changed all other added functions of that atom, and the
  energy could jump by some millihartree along a curve. `below_cutoff = :drop` still does this. With the usual spacing this concerns
  single atoms only from q = 6 on with d functions and from q = 7 on without them, and molecules with these atoms, such as LiH at q = 7.
- `cartesian_residual_gto_mwg_system` and `cartesian_base_hamiltonian` stop if a chemical symbol and its nuclear charge do not belong together, for the elements up to uranium and whole charges.

## v0.3.0

### Added
- `cartesian_collinear_working_basis` and `cartesian_collinear_operators`: a nested basis and its matrices for any
  number of nuclei on the z axis, such as a row of hydrogen atoms.
- `coiflet_angular_profile`: another choice of localized functions on a sphere, which integrate low polynomials like a
  point. `evaluate_angular_basis` gives the values of the functions on a sphere in any direction.
- `cubature_sphere_point_set` and `cubature_sphere_point_set_names`: 15 sets of points on the sphere with positive
  weights that integrate all harmonics up to a stated degree exactly. A set is a `CubatureSpherePointSet`.
- `atomic_contact_integrals`, `materialize_atomic_contact_integrals` and `write_atomic_contact_integrals_jld2`: the
  integrals of φ_i² φ_j² and φ_i³ φ_j for an atom in angular gausslets.
- The pieces of an atom, for programs that build something new from them. `evaluate_basis` gives the values and slopes of
  the functions of a one-dimensional basis, `real_spherical_harmonic` a harmonic in any direction, with its sign written
  down, `angular_moments` the integrals of localized functions on a sphere with the harmonics, and `atomic_interaction` the
  interaction between the electrons. `multipole` now accepts any L, and `SpherePointSet` points of your own.
- `potential_matrix`: the matrix of any potential U(x, y, z) in a Cartesian basis, also of one that is singular at the
  nuclei. `position_matrices` gives those of x, y and z. `evaluate_basis`, `centers` and `integral_weights` also accept
  Cartesian bases, with or without residual Gaussians, and `gausslet_range` says which functions are gausslets.
- The functions that return the interaction V, and the files that hold it, say whether it is already divided by the integrals
  of the functions. [One table](docs/src/reference/interaction.md) lists them all. The readers of Cartesian
  Hamiltonians refuse a file that says that it is not.
- A manual for people who are new to gausslets. [First steps](docs/src/first_steps.md) leads from the installation to the energies of
  helium and H₂, and on to a calculation of your own. It also says which settings give which error, and what the library cannot do yet.
  Further pages treat atoms, angular gausslets, molecules and chains, Hartree screening, orbitals from PySCF, and the papers. All
  public functions are described anew, in plain words. The tests run the programs in these documents, except those that need PySCF.

### Faster
- The first molecule of a program takes 8 seconds instead of 32, because the installation already compiles the usual calls. The
  installation takes a minute longer, needs 4 GB of memory for that time, and fills 110 MB on the disk instead of 20. There is a
  switch for people who change the source (see the pages for developers).
  This adds a dependency, PrecompileTools. An environment that uses a working copy of the library needs `Pkg.resolve()` once.
- A radial basis is built five times faster, in 2 seconds instead of 10. The functions are the same to the last bit.

### Numbers that change
Each point says what one change does. A calculation can meet several of them.

- Radial integrals of 1/r are taken panel by panel, up to the kink at equal radii. Version 0.2.1 summed over grid points.
  Its Hartree–Fock energies in a fine basis are too high, by 0.3 µHa for He, 0.6 for Li, 1.0 for Be and 7.9 for Ne. In coarse
  bases it can be more: 48 µHa for the ground state of two s electrons in the basis of example 18 with `accuracy = :high`. A radial grid of your own still gets the sum,
  and so does a grid that is put together again from the points and weights of another one. Keep the grid itself.
- `radial_quadrature` gives other points, for a usual basis of He 8,240 instead of 4,417. So all radial integrals move a
  little: the energy of hydrogen in example 4 by 3 × 10⁻⁹ Ha. The largest elements of V, between narrow functions at the
  nucleus, move by about one percent. Matrices of 1/r² between the simple functions of which a basis is made
  (`primitive_set`) depend strongly on the grid, because some of these functions are not zero at the nucleus. Take
  `centrifugal_matrix(basis, grid; l)` instead, as example 14 now says.
- Residual Gaussians are kept if their eigenvalue is above 10⁻⁸, before above 10⁻⁶. So a basis can hold a few more
  functions, and its energy can move by some millihartree. C₂ at R = 2.35 bohr with `ns = 5` goes from 2,119 to 2,121
  functions, and its Hartree–Fock energy rises by 2.6 mHa.
- `atomic_ida_two_electron_problem` now holds the complete interaction, in which both electrons can change their
  spherical harmonics. Before, p and d functions did not lower the energy of He at all. With the same radial functions
  it goes from −2.87895 to −2.90040 Ha with p functions, and to −2.90263 Ha with d functions. With s functions alone
  this repair changes nothing.
- The Hartree–Fock reference that `build_atomic_injected_angular_hf_style_benchmark` gives for comparison now has the
  complete exchange. It changes for every atom with occupied p functions: for Ne from −126.704 to −128.547, for Mg from
  −196.982 to −199.615 Ha. This repair does not change the energies of the angular gausslets themselves. They move a little
  for two other reasons: the radial integrals above, by 14 µHa for Ne in a coarse basis, and the larger number of terms that
  the last section of this version describes. There is a warning now if one of
  the two Hartree–Fock iterations does not converge, and one if a shell is partly filled, as in C or O: then the reference
  is in another state than the angular gausslets. The fields `projected_exact_interaction` and `exact_interaction` of
  the result are gone, because they held incomplete interactions. `exact_scf_result` now has the energy, its history, the
  convergence and the orbital energies of one spin. For the density, the Fock matrix and the orbitals of the reference, which it held too,
  call `uhf_scf(result.exact_ida_reference; nalpha, nbeta)`. The call stops if the radial operators and the one-body
  benchmark do not belong together.
- `lanczos_ground_state` no longer fails after a few hundred steps with a message from LAPACK.
- `write_fullida_dense_jld2`, `write_sliced_ham_jld2` and `write_atomic_hamv6_jld2` print a warning if the atom has p,
  d, … functions, because their files can hold only a part of the interaction. The files say so too, in
  `meta/manifest/interaction/complete`.
- `ordinary_cartesian_qiu_white_operators` and `nested_cartesian_operators` refuse residual Gaussians on the older nested
  blocks (`one_center_atomic_full_parent_fixed_block`, `one_center_atomic_legacy_profile_fixed_block`,
  `bond_aligned_diatomic_nested_fixed_block`). With `interaction_treatment = :mwg` the interaction between gausslets and
  Gaussians came out too large there, since April 30, 2026 for two atoms and since May 3 for one: several times too large,
  and until May 2 by factors of 100 and more. With `:ggt_nearest` it is copied from the nearest gausslet, which is crude.
  `cartesian_residual_gto_mwg_system` replaces both. The full product grid and nested blocks without Gaussians are not
  affected. Old runs can be repeated with version 0.2.1.
- Gaussian basis sets are read completely. Before, a shell with several columns of coefficients was skipped: cc-pVDZ of B,
  C, O, F and Ne kept one s function of three, and the set `cc-pVDZ-uncon` of N lost two. In cc-pV5Z of Cr the last shell
  (l = 6) was lost. The reader now stops at a line that it cannot read. With `uncontracted = true` each primitive counts
  once, also when two contracted functions share it. This changes 28 sets: the seven above, which get back what they had
  lost, and 21 others. Those 21 span the same space as before, but the centers and widths of their residual Gaussians
  change, and so do energies: for Be with cc-pVTZ and q = 4 by −0.6 mHa. The completed set, see below, adds −1.9 mHa.
- `cross_overlap`, `basis_projector` and `transfer_orbitals` are right for the older bases with contracted residual
  Gaussians (`ordinary_cartesian_qiu_white_operators`). Between two bases with the same gausslets, the overlap of these
  Gaussians with the gausslets came out wrong if the Gaussians differed, or if one basis had none. Two bases that differ in
  both stopped with an error, and now work.
- 1/r is a sum of 135 Gaussians everywhere unless you choose another. Before, the functions for atoms and molecules on
  Cartesian products took 45. With 45 the lowest pair of electrons comes out too high, by 0.02 mHa in C, 0.16 mHa in Ne and
  5.4 mHa in Cr. To repeat an older run, set `coulomb_accuracy = :compact` in `basis` or for
  `bin/cartesian_ham_builder.jl`, which has this new input, or pass `expansion = coulomb_gaussian_expansion(doacc = false)` to
  every call that takes `expansion`. The older functions for atoms and for two atoms stop if the calls differ. A whole build
  takes 1.7 to 1.9 times as long. The energies of reference densities keep 45.
- The lattice and the box of a molecule are measured from the middle between its outer nuclei, no longer from the origin. A
  molecule with its middle at the origin keeps every number. One that was moved along its axis had a box too short on one
  side: H₂ at R = 4 bohr lost 32 of 1,253 functions when moved by 2 bohr, and 1.3 mHa of its Hartree–Fock energy. A row
  of nuclei away from the origin had other lattice points and up to 75 percent more functions. In coarse bases its energy
  differed by up to 20 mHa. The older rows and squares move along in the same way. Bases that you saved with Julia's
  `serialize` must be built again or read with the older version, because the coordinate map has a new entry.
- `one_center_atomic_full_parent_fixed_block` and the other older functions for one atom stop at an even `nside`. Before,
  they built the basis of `nside - 1` without a message. To repeat such a run, ask for `nside - 1`.
  `cartesian_base_hamiltonian` takes even sizes, and so do the older functions for two atoms, as always.
- At even `q` the default core spacing is 1.2/(Zq) bohr, before 1.2/[Z(q − 1)]. It is used by
  `cartesian_collinear_working_basis` when you give `q` alone. For a single H atom the lowest level goes from −0.494135 to
  −0.492817 Ha at q = 4, and from −0.499755 to −0.499789 Ha at q = 6. To repeat an older row of hydrogen atoms at even `q`,
  set both `core_spacing` and `transverse_spacing` to 1.2/(q − 1).
- The set cc-pVTZ of Be has its primitive with exponent 0.1101 again. It was missing in both contracted s functions. The
  Hartree–Fock energy of Be falls by 0.7 mHa at q = 5 and a spacing of 0.15 bohr, and by 17.7 mHa in the Gaussians alone.

### Removed
- `ordinary_cartesian_ida_operators`, its result `OrdinaryCartesianIDAOperators` and the examples 26 to 28 and 33 to 37. This
  older product grid took the kinetic energy without the overlaps along the other two axes, so energies were wrong unless the
  functions were orthonormal. `cartesian_base_hamiltonian` gives H and V of an atom or a molecule of two equal atoms. With
  Gaussians on each axis (`hybrid_mapped_ordinary_basis`) the energy of one electron was right, but not the repulsion
  between electrons. For the 1s pair of He, with 11 gausslets on each axis, it was 1.14 to 1.33 Ha instead of 1.25, and
  with cc-pVQZ and the default choice millions of Ha. Use `cartesian_residual_gto_mwg_system` or
  `ordinary_cartesian_qiu_white_operators` instead. Version 0.2.1 repeats old runs.
- The choice `source_span = :mapped_comx`, another set of polynomials for the sides of a shell. It could not reproduce a
  constant function, because it left out the integrals of the gausslets. `source_span = :ordinary` is still accepted, and
  version 0.2.1 repeats old runs with the other choice.

### Changed
- `cartesian_residual_gto_mwg_system` for nuclei on a line also takes a set from
  `legacy_bond_aligned_heteronuclear_gaussian_supplement` as it is, and `one_body_hamiltonian` and `nuclear_repulsion` accept its
  Hamiltonian.
- `build_atomic_injected_angular_hfdmrg_hf_adapter` warns if it gets `maxiter`, `damping` or `tol`, which never had an effect.
- The calls for one atom or two equal atoms say which call takes other nuclei. The keyword `supplemented` of
  `cartesian_base_working_basis` has no effect any more, because both ways check the input alike.

### Changed (work on the library)
- `AGENTS.md` holds new rules, set by Steven White on December 28, 2026, and `GOALS.md` the goals.
  They replace the earlier rules, permits, roles and logs.
- The documents for developers are now a map of the code, a page of numerical lessons and four notes,
  1,300 lines in all. Git keeps the older design notes, plans and logs: the last commit that has them
  is `ca45967b2`.
- GitHub now tests every branch before it is merged, and a longer set of tests runs once a week.
- `test/published/` compares the library with printed numbers of seven papers, and with some stored ones behind their
  figures. Three comparisons for angular gausslets that used values of an older version now use independent ones.

### Fixed
- Gaussian Coulomb references can run from threaded callers, and concurrent
  angular calls share synchronized point sets, profiles and overlaps.
- Residual MWG rejects direct base-space injection rather than applying an
  unsupported two-index interaction transform.
- Zero-regularization matrix EGOI no longer amplifies directions below its
  existing numerical-rank cutoff; the positive filter is unchanged.
- The external Cartesian-GTO reader checks the occupied metric by maximum
  absolute row sum, and all spin-block constructors validate their inputs.
- Terminal supplemented Cartesian Hamiltonians now own their Gaussian orbital
  data, so later edits to caller inputs cannot change orbital overlaps.
- Angular Cartesian moments use the Hamiltonian's retained radial samples.
  Explicit basis/grid pairs must match those samples; bundles without retained
  samples no longer produce unverifiable moments.
- Lanczos now verifies the returned Ritz residual before reporting convergence.
  Atomic IDA UHF checks the undamped density defect rather than the damped step size.
- Compact sliced hydrogen chains now use the physical lattice phase in both
  near and far nuclear one-body terms, without subtracting singular near tails.
- Cartesian occupied-block transfer rejects rank loss before QR instead of
  completing lost directions. Raw vector and single-column transfers are unchanged.
- Corrected the angular `X2` and `Y2` directional second moments. The radial
  trace and field-free Hamiltonian are unchanged.
- Real spherical harmonics use a normalized recurrence instead of separately forming
  factorial ratios and raw polynomials, avoiding lost high-|m| rows from l = 89 and
  nonfinite values from l = 151. Independent references qualify all m through l = 256;
  phase, normalization, channel order and low-order conventions are unchanged.
  Nonfinite prototype couplings now fail before matrix multiplication. This does not
  certify continuum quadrature accuracy or downstream molecular energies.
- Radial `IntegralDiagonal` multipoles (`multipole_matrix`, `atomic_operators`) now avoid
  artificial global-scaling underflow. The previous `r^L` / `r^-(L+1)` scaling returned partially
  (L = 16-17) and then completely (L >= 18) zero matrices on the examined erf grids that start
  at r ~ 1e-23. The kernel now uses a running
  normalization `(r_q / r_p)^L` recursion. Independent extended-precision regressions cover
  the same discrete quadrature through L = 132 at a 1e-12 relative limit. This does not certify
  continuum quadrature accuracy or remove all Float64 range and cancellation limitations.
- The builder of reference densities stops if `lmax` is too small for the number of electrons, its reader stops at a file of
  another kind, and the screening of a row of H atoms stops if the row is longer than 100 bohr.
- `cartesian_base_hamiltonian` and the calls like it say what is wrong if a box does not suit the molecule: it is too
  small, too long in one direction, or the nuclei are too far apart for it. Before, the message was that a "path" is "not
  yet wired to a terminal basis".
- Files of Hamiltonians in Cartesian gausslets record the commit or the version of the library that wrote them, as
  `library_commit`. Files of localized Hamiltonians and of reference densities had the commit of the folder in which
  Julia ran.
- Files of a molecule with residual Gaussians record the family of the gausslets, `reference_spacing` and `tail_spacing`,
  the spacings of the lattice in the middle and far from the nuclei. Without them a basis with other values than 1 and 10
  bohr could not be rebuilt from its file. Files of contact integrals record the signs of the harmonics. Files of H₂ at
  one geometry no longer hold a fixed number, `h2_self_coulomb_reference`, that was not computed, nor the list
  `validation_check_labels`. Both entries are missing in all new files, so programs that read them must look first.
- Residual Gaussians of uncontracted sets with very narrow functions, such as cc-pV5Z of Ne, can be built. Before, the call
  stopped, because the grid on which they are made orthonormal was a little too coarse. With the finer grid, matrix
  elements of sets with narrow functions change by up to 10⁻⁶ Ha, energies by less than 10⁻⁸ Ha.
- Residual Gaussians need much less memory. For Cr₂ with s, p and d functions at q = 5 it is 7 GiB in all. Before, the call
  expected to need 24 and stopped on every computer, because its limit was fixed in the code. The limit is now an option of
  `cartesian_residual_gto_mwg_system`, `memory_limit_gib`, with the value 16 unless you choose another. A call that needs
  more says how much.
- An unknown or missing entry of `system`, `basis` or `supplement` is named in the error message.
- `screened_hartree_correction` prints a warning if V gives the reference density a self-repulsion that is more than 10
  percent from the exact one, as a V does with its functions in reversed order. Before, no check could see this. Two checks
  that could never fail are gone, and with them the entry `derivative_anchor_error`, which was always zero.
- The builder of reference densities for Hartree screening stops for an atom with an open shell, such as C or O. Before, it
  read the density along one axis and took it as spherical, which gave C a self-repulsion of up to 60 Ha instead of 36.
- The numerical integrals behind `backend = :numerical_reference` missed Gaussian factors with exponents above about 10⁵:
  they gave 0 when no point of the grid met the Gaussian. Now each such Gaussian gets a fine enough grid. The reference
  energy of H in example 29 goes from −0.4911784 to −0.4911747 Ha with 135 Gaussians for 1/r, and the example takes a tenth
  of the time. The energies of examples 24 and 25 that come from this backend fall by 1 µHa for the same reason.
- `basis_representation` of a normal radial basis needs seconds and 1 GB. Before, it asked for up to 52 GB for Ne and more
  for heavier atoms, and its integrals on the half line were correct only to about 10⁻⁶.
- Several functions stop where they used to go on without a word: numerical integrals that are not converged on the
  finest grid; the inverse square root of an overlap, in angular bases and for residual Gaussians in the older route, when
  an eigenvalue is close to zero (before, it was raised); and recipes for series of bases, when they contain an entry that
  nothing reads. For one atom these recipes used to leave out `nesting`. So `QWRGResidualSpaceDiagnostics` no longer has
  the two fields that counted raised and dropped eigenvalues.
- `ordinary_cartesian_projected_gaussian_target` takes two electrons for each orbital by default instead of one, because
  the Fock matrix that uses them is that of closed shells. The scale of an orbital no longer matters. Before, twice the
  coefficients gave 16 times the repulsion. The sum of Gaussians for 1/r is that of the operators.
- Example 20 compares the exchange matrix with a direct sum that had two indices in the wrong order. If you copied it, take the
  new order: `angular_kernels[…][left_channel, left_source, right_source, right_channel]`. `exchange_matrix` was right.
- `transfer_orbitals` says how much of the orbitals the target basis holds: `result.diagnostics.kept_norm` is 1 if nothing
  is lost. Before, it made orbitals orthonormal again without a word about their loss. The number replaces six entries of
  `CartesianBasisTransferDiagnostics`, four of which were always zero or not a number: `source_self_overlap_error`,
  `target_self_overlap_error`, `projector_residual_inf`, `transferred_residual_inf`, `source_metric_trace` and
  `target_metric_trace`.
- `basis_representation` of the operators from `ordinary_cartesian_qiu_white_operators` holds only what the overlaps need. Its
  `parent_data` lost up to 13 inner entries, among them stored overlaps. `cross_overlap` gives the overlaps of two such bases, and
  `gto_overlap_matrix` those with Gaussians.
- With Julia 1.13 the installation no longer warns about the version of the package SHA.
- `basis_representation` and `gto_overlap_matrix` also work for the operators of `ordinary_cartesian_qiu_white_operators`
  without residual Gaussians, and `cross_overlap` for their representations. Before, they stopped with an error.
- The potential of a reference density keeps its digits for atoms away from the origin. For the sharpest Gaussians its
  integrals were off by 1e-6 of their value at 10 bohr, and by 0.3 percent at 1000 bohr.
- `build_protected_localized_ladder_bundle` warns if the stored file that it continues has another number of Gaussians than
  the same set gives now. It cannot notice a set that changed and kept its number, such as cc-pVTZ of Be.
- `basis_diagnostics` of gausslets on a half line uses a finer grid. Before, it gave an `overlap_error` of about 0.01 for the
  usual bases, because its own integrals were too coarse. The right number is below 1e-6.
- `uhf_scf` finds the ground states of the atoms up to Ca, for Be and Ca the closed shells. Before, it started from the orbitals of
  the bare nucleus, where 2s and 2p have the same energy. So lithium with `lmax = 1` ended with a 2p electron in place of the 2s one,
  68 mHa too high, and helium with two electrons of the same spin 43 mHa too high, and the call said `converged`. In B, C, O and F
  rounding chose the p orbitals. Now it starts from a round atom, and in each step it takes as much of the change as gives the lowest
  energy, at most the part `1 - damping`. The default of `maxiter` is 200. With a partly filled d shell it can still end in an excited
  state, and it warns.

### Changed (numerics of default angular builds)
- The shell-local angular IDA interaction (`build_atomic_injected_angular_hfdmrg_payload`,
  `..._hfdmrg_hf_adapter`, `..._hf_style_benchmark`, `..._small_ed_benchmark`,
  `build_atomic_fixed_radial_angular_sequence`) now sums multipoles through the shell interaction
  moment `lcap` (new keyword `interaction_lmax = :auto`). Previously the sum silently stopped at the
  multipoles stored by `atomic_operators`, `L <= 2 * lmax`, e.g. L <= 12 for the common
  `lmax = 6`, while the moment tables reach L = 34 / 46 / 52 / 66 for NΩ = 50 / 98 / 130 / 200.
  Reviewed packet cases: the Be2+ pair energy at s = 0.25 and NΩ = 98 drops by 0.41 µHa, and
  by 2.0 µHa at NΩ = 130; tested s-shell HF shifts are below 1e-12 Ha, not a general energy bound.
  `interaction_lmax = :stored` reproduces the old cap, not the old arithmetic bitwise;
  an integer sets an explicit cap bounded by the moment span.
- `atomic_operators` takes `multipole_lmax` (default `2 * lmax`, unchanged). It also keeps its
  quadrature samples, so the angular builders evaluate missing multipoles on demand.
- Payload, HF-style, and sequence-export metadata record the cap used: `interaction_lmax`,
  `interaction_lmax_required`, `multipole_lmax_stored`, `interaction_truncated`, and the
  `manifest/interaction/*` keys.
- Radial multipole checksum changes can change radial, sequence and level identities even
  in stored mode. Cap requests also enter sequence/level identities. SHA-pinned receipts
  and old/new level mixtures require deliberate downstream-owner review.

## v0.2.1

### Fixed

- Stabilized centered and displaced Gaussian Coulomb arithmetic, including
  determinant cancellation, damping, and product-local polynomial moments.
- Restored three v0.2.0 compatibility exports and the original timing carrier.
- Isolated annotated-tag verification from checkout's local tag references.

### Changed

- Allow five radial construction attempts, retaining early exit and explicit
  no-refinement behavior. Construction cost roughly doubles for affected setups.
- Report unmet construction and quadrature convergence criteria on exhaustion.
  Quadrature schedules and tolerances remain unchanged; returned grids are best
  effort, not a guarantee of whole-matrix convergence or energy accuracy.
- Expanded public documentation and validation. The near-origin inverse-radius
  limitation remains; source relocations do not introduce new numerical methods.

## v0.2.0

### Changed

- Reduced PQS construction cost through support-local shell-seed construction,
  safe call-local workspace reuse, and terminal-buffer reuse.
- Accelerated terminal Gaussian sums with an exact-order four-element path.
- Made path-aware CI fail closed: candidate and code changes retain the full
  numerical gates; proven docs-only main pushes use lightweight package/docs checks.
- Example 41 output and all unchanged release assertions now share one matched H2+
  comparison instead of executing the comparison twice.

### Scope

- These changes preserve accepted public numerics. v0.2.0 is the supported public
  package version closest to software used in the separate PQS and reference-density
  Hartree-screening work, not an exact archive of either paper's complete computational history.

## v0.2.0-rc2

### Added

- A public residual-GTO/MWG working-system constructor through
  `cartesian_residual_gto_mwg_system`.
- Version-1 external Cartesian-GTO transfer with a strict reader, a
  checkpoint-only PySCF exporter, and caller-thresholded closest-determinant
  preparation.

### Changed

- Split public CI into separate Supported-floor, PQS, and Screening gates.

### Fixed

- Removed invalid package exports that did not name usable bindings.

## v0.2.0-rc1

### Added

- A bounded matched H2+ comparison through `PQSH2PlusRow`,
  `PQSH2PlusComparison`, and `pqs_h2plus_comparison`.
- Supplied-field screened-Hartree assembly with explicit exact/fitted field
  identity, a typed correction result, and public correction accessors.
- Public examples 39-41 for PQS/White-Lindsey H2+, fixed-density screening,
  and the focused H2+ comparison table, with bounded release validation.
- Versioned documentation deployment for exact semantic-version tags.

### Changed

- Declared compatibility ranges for all six direct dependencies while retaining
  Julia 1.10 as the supported minimum.
- Expanded reader documentation for the current Cartesian and nested methods,
  including a curated API reference.
- Kept pull-request documentation build-only, deployed `main` to `/dev/`, and
  confined deployment credentials to the deployment step.

### Fixed

- Repaired legal unsplit-H2 packet construction, rectangular/endcap provenance,
  and forwarding of existing endcap policy, `q`, and `L` diagnostics.

### Public-surface reduction

- Removed six PRF-specific root exports while retaining the parent residual
  function implementations as private diagnostic and provenance machinery.

### Scope

- GaussletBases provides basis and operator construction plus bounded
  supplied-field screened-Hartree assembly.
- Self-consistent-field and correlated solvers, and paper-scale calculation
  campaigns, remain external to the package.
