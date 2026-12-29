# Bases for LiH and Be2 from calculations of December 2026: their sizes, their one-electron levels and their interaction.

@testset "The interaction of a gausslet with itself, on a cubic lattice" begin
    # For G10 with a spacing h it is 2.4105/h.
    basis = build_basis(MappedUniformBasisSpec(:G10; count = 5, mapping = IdentityMapping(), reference_spacing = 1.0))
    # V_ii is the sum over the Gaussians for 1/r of the cube of the integral along one axis, here for the function in the middle.
    expansion = coulomb_gaussian_expansion()
    axis = GaussletBases._mapped_ordinary_gausslet_1d_bundle(
        basis; expansion.exponents, center = 0.0, backend = :numerical_reference).pgdg_intermediate
    V, w = dot(expansion.coefficients, axis.pair_factor_terms[:, 3, 3] .^ 3), axis.weights[3]^3
    @test w ≈ 1 atol = 1e-10
    @test V ≈ 2.4105 atol = 5e-5
end

const _LITHIUM_HYDRIDE = (; atom_symbols = ["Li", "H"], nuclear_charges = [3.0, 1.0],
    atom_locations = [(0.0, 0.0, -3.015 / 2), (0.0, 0.0, 3.015 / 2)], nup = 2, ndn = 2)

# The spacing is 1.2/(Z(q-1)) at each nucleus, also for even q. The lattice ends 20 bohr beyond the nuclei, and gausslets farther than
# 20 bohr from both are left out. Then come the s and p functions of cc-pV5Z at Li and of cc-pV6Z at H and Be.
_december_basis(system, q, sets) = cartesian_residual_gto_mwg_system(system; supplement = (; basis_by_center = sets, lmax = 1),
    basis = (; q, core_spacing = 1.2 ./ (system.nuclear_charges .* (q - 1)), padding = 20.0, keep_within = 20.0))

@testset "Sizes of the LiH bases at q = 4 and 5" begin
    for (q, count) in ((4, 927), (5, 1589))
        result = _december_basis(_LITHIUM_HYDRIDE, q, ["cc-pV5Z", "cc-pV6Z"])
        @test size(result.hamiltonian.kinetic, 1) == count && length(gausslet_range(result)) == count - 42
    end
end

if _RUN_SLOW_TESTS     # one minute
@testset "Size of the Be2 basis at q = 5" begin
    R = 4.636
    beryllium = (; atom_symbols = ["Be", "Be"], nuclear_charges = [4.0, 4.0], atom_locations = [(0.0, 0.0, -R / 2), (0.0, 0.0, R / 2)], nup = 4, ndn = 4)
    result = _december_basis(beryllium, 5, ["cc-pV6Z", "cc-pV6Z"])
    @test size(result.hamiltonian.kinetic, 1) == 1855 && length(gausslet_range(result)) == 1855 - 50
end
end

@testset "LiH at q = 3" begin
    result = cartesian_residual_gto_mwg_system(_LITHIUM_HYDRIDE; basis = (; q = 3, padding = 20.0, keep_within = 20.0),
        supplement = (; basis_by_center = ["cc-pV5Z", "cc-pV6Z"], lmax = 1))
    H, V = result.hamiltonian, result.hamiltonian.electron_electron_ida
    @test size(V, 1) == 498 && length(gausslet_range(result)) == 498 - 42

    # The other numbers are from the files of a calculation of December 8, 2026: the lowest level of one electron in LiH, in H and in
    # Li, each in the whole basis, and the interaction. This library made them, so they only show a change. Independent are the exact
    # levels. The one of LiH is from a calculation in elliptic coordinates. A basis must lie above them.
    for (nuclei, stored, exact) in (([1, 1], -4.831842548278978, -4.832031759817), ([0, 1], -0.49999931626039446, -0.5),
            ([1, 0], -4.499815049717748, -4.5))
        level = eigmin(Symmetric(one_body_hamiltonian(H; center_weights = nuclei)))
        @test level ≈ stored atol = 1e-9
        @test 0 < level - exact < 2e-4
    end
    @test sum(diag(V)) ≈ 1066.6786556728703 atol = 1e-8
    @test sum(V) ≈ 47473.564955892805 atol = 1e-6
end
