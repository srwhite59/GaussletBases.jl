# Julia compiles a function at its first call. The calls below are made while the package is installed, so that a program does not
# wait half a minute for its first Hamiltonian. The bases are tiny, and nothing uses their numbers. This can be switched off for a
# working copy: see "Working on the source" in docs/src/developer/index.md.
using PrecompileTools: @compile_workload

function _common_calls()
    radial = build_basis(RadialBasisSpec(:G10; rmax = 6.0, mapping = AsinhMapping(c = 0.1, s = 0.5)))
    operators = atomic_operators(radial, radial_quadrature(radial); Z = 2.0, lmax = 1)
    uhf_scf(atomic_ida_operators(operators; lmax = 1); nalpha = 1, nbeta = 1)
    ground_state_energy(atomic_ida_two_electron_problem(atomic_ida_operators(operators; lmax = 0)))
    build_atomic_injected_angular_hfdmrg_payload(operators; shell_orders = fill(10, length(radial)), nelec = 2)
    build_atomic_shell_local_angular_assembly(centers(radial), fill(coiflet_angular_profile("Ih_12"), length(radial)))

    hydrogen = (; atom_symbols = ["H"], nuclear_charges = [1.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 0)
    basis = (; q = 3, core_spacing = 0.6, radius = 3.0)
    one_body_hamiltonian(cartesian_base_hamiltonian(hydrogen; basis))
    functions = cartesian_base_working_basis(hydrogen; basis)
    potential_matrix(functions, (x, y, z) -> x^2 + y^2 + z^2)
    evaluate_basis(functions, [0.0 0.0 0.0; 0.1 0.2 0.3])

    molecule = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0], atom_locations = [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)],
        nup = 1, ndn = 1)
    basis = (; q = 3, core_spacing = 0.6, xmax_parallel = 3.7, xmax_transverse = 3.0)
    functions = cartesian_residual_gto_mwg_system(molecule; basis,
        supplement = (; basis_by_center = ["cc-pVDZ", "cc-pVDZ"], lmax = 1))
    one_body_hamiltonian(functions.hamiltonian)
    position_matrices(functions), centers(functions), integral_weights(functions)

    z, Z, expansion = [-0.9, 0.9], [1.0, 1.0], coulomb_gaussian_expansion()
    chain = cartesian_collinear_working_basis(z, Z; q = 3, padding_parallel = 3.0, padding_transverse = 3.0, expansion)
    cartesian_collinear_operators(chain, z, Z; expansion)
    return nothing
end

@compile_workload begin
    set_timing!(false)
    # The file with basis sets that a user names may lack the one that is used here.
    withenv(_common_calls, "GAUSSLETBASES_BASISSETS_PATH" => nothing)
    # The package starts as if nothing had been called.
    set_timing!(true)
    foreach(table -> table[] = nothing, (_SPHERE_POINT_SET_CACHE, _CURATED_SPHERE_POINT_SET_CACHE, _CUBATURE_SPHERE_CACHE,
        _SHELL_LOCAL_ANGULAR_PROFILE_CACHE, _SHELL_LOCAL_ANGULAR_PROFILE_OVERLAP_CACHE, _RADIAL_BOUNDARY_PROTOTYPE_CACHE))
end
