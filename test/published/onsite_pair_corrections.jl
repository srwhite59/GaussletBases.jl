# "Accurate Correlation Energies from Small Gausslet Bases using On-Site Pair Corrections": the bases to which the correction is added. The
# correction itself is not in the library yet.

@testset "On-site pair corrections: one gausslet of a cubic lattice" begin
    # The paper's appendix on the error-function interaction: V_ii h = 2.4105 and b_i = -0.1004 hartree.
    basis = build_basis(MappedUniformBasisSpec(:G10; count = 5, mapping = IdentityMapping(), reference_spacing = 1.0))
    # V_ii is the sum over the Gaussians for 1/r of the cube of the integral along one axis, here for the function in the middle.
    expansion = coulomb_gaussian_expansion()
    axis = GaussletBases._mapped_ordinary_gausslet_1d_bundle(
        basis; expansion.exponents, center = 0.0, backend = :numerical_reference).pgdg_intermediate
    V, w = dot(expansion.coefficients, axis.pair_factor_terms[:, 3, 3] .^ 3), axis.weights[3]^3
    @test w ≈ 1 atol = 1e-10
    @test V ≈ 2.4105 atol = 5e-5
    @test -32 * (sqrt(2) - 1) / (3 * pi * w^2 * V^3) ≈ -0.1004 atol = 5e-5
end

"Positions (N x 3) of the functions, taken from the matrices of x, y and z."
_positions(products) = hcat(diag(products.position.x), diag(products.position.y), diag(products.position.z))

"The gausslets not farther than 20 bohr from the nearest nucleus, and the residual Gaussians, which come after the gausslets."
function _kept_functions(products, nuclei, gausslets)
    positions = _positions(products)
    near = findall(i -> minimum(norm(positions[i, :] .- nucleus) for nucleus in nuclei) <= 20.0, 1:gausslets)
    return vcat(near, gausslets+1:size(positions, 1))
end

"""
The gausslets for LiH: a spacing 1.2/(Z(q-1)) at each nucleus along the bond, that of Li across it, and a box that reaches 20 bohr beyond the
nuclei. The public calls refuse two unlike atoms, or give both the same spacing.
"""
function _lithium_hydride_gausslets(q)
    GB, R, Z = GaussletBases, 3.015, [3.0, 1.0]
    nuclei = [(0.0, 0.0, -R / 2), (0.0, 0.0, R / 2)]
    spacing = 1.2 ./ (Z .* (q - 1))
    extent = (20.0, 20.0, 20.0 + R / 2)
    system = GB.cartesian_system((; atom_symbols = (:Li, :H), nuclear_charges = Tuple(Z), atom_locations = Tuple(nuclei), nup = 2, ndn = 2,
        bond_axis = :z, bond_length = R, radius = extent[3], parent_axis_counts = nothing, map_backend = :pgdg_localized_experimental))
    spacing_inputs = (; q, n_s = q, reference_spacing = 1.0, tail_spacing = 10.0, q_to_core_spacing_rule = :pqs_ns_equals_q,
        core_spacing = spacing[1], s_factor = 1.0, xmax_parallel = extent[3], xmax_transverse = extent[1])
    expansion = coulomb_gaussian_expansion(doacc = true)
    parent_inputs = (; parent_axis_bundle_backend = :pgdg_localized_experimental, parent_axis_family = :G10, coulomb_expansion = expansion)
    axes = map((1, 2, 3)) do axis
        bond = axis == 3
        mapping = GB.fit_combined_invsqrt_mapping(; centers = bond ? [n[3] for n in nuclei] : [0.0],
            core_ranges = bond ? sqrt.(spacing ./ Z) : [sqrt(spacing[1] / Z[1])], target_spacings = bond ? spacing : [spacing[1]],
            tail_spacing = 10.0)
        count = GB._qwrg_mapped_odd_count_for_extent(mapping, extent[axis]; reference_spacing = 1.0)
        build_basis(MappedUniformBasisSpec(:G10; count, mapping, reference_spacing = 1.0))
    end
    lattice = GB.CartesianParentGaussletBases.CartesianParentGaussletBasis3D((x = axes[1], y = axes[2], z = axes[3]);
        metadata = (; reference_spacing = 1.0))
    setup = GB._pqs_source_box_route_driver_standard_setup(system, spacing_inputs)
    parent = (; system, spacing_inputs, parent_inputs, standard_setup = setup, atom_count = 2, system.atom_symbols, system.nuclear_charges,
        system.atom_locations, center_table = GB._cartesian_parent_center_table(system, setup),
        system_classification = :bond_aligned_diatomic, bond_axis = :z,
        axis_counts = GB._pqs_route_driver_axis_counts(GB.CartesianParentGaussletBases.parent_axis_counts(lattice)),
        physical_box = setup.parent_box, parent_basis_object = lattice,
        parent_axis_bundle_object = GB._cartesian_axis_bundle_from_parent_basis_object(lattice, parent_inputs))
    recipe = GB.cartesian_recipe(GB._cartesian_base_route(:h2, :pqs, :ordinary))
    units = GB.cartesian_units(parent, GB.cartesian_shells(parent, spacing_inputs, recipe), recipe)
    input = (; symbols = ["Li", "H"], charges = Z, locations = nuclei, nup = 2, ndn = 2, nesting = :pqs, q, ns = q, coulomb_accuracy = :high)
    return (; input, parent, terminal_basis = GB.cartesian_transforms(units, recipe).terminal_basis_realization, coulomb_expansion = expansion)
end

"The s and p functions of cc-pV5Z at Li and of cc-pV6Z at H, and the residual Gaussians made from them."
function _lithium_hydride_gaussians(base)
    GB = GaussletBases
    gaussians = (; basis = GB.basis_representation(GB.legacy_bond_aligned_heteronuclear_gaussian_supplement(
        "Li", "cc-pV5Z", "H", "cc-pV6Z", base.input.locations; lmax = 1)))
    return gaussians, GB.cartesian_residual_gto_augmentation(base, gaussians)
end

@testset "On-site pair corrections: sizes of the LiH bases at q = 4 and 5" begin
    GB = GaussletBases
    for (q, published) in ((4, 927), (5, 1589))
        base = _lithium_hydride_gausslets(q)
        gaussians, residual = _lithium_hydride_gaussians(base)
        products = GB.cartesian_residual_gto_augmented_products(base, gaussians, residual; base_kinetic = GB.cartesian_base_products(base).kinetic)
        @test residual.residual_dimension == 42
        @test length(_kept_functions(products, base.input.locations, residual.base_dimension)) == published
    end
end

@testset "On-site pair corrections: LiH at q = 3" begin
    GB = GaussletBases
    base = _lithium_hydride_gausslets(3)
    nuclei = base.input.locations
    gaussians, residual = _lithium_hydride_gaussians(base)
    products = GB.cartesian_base_products(base)
    nuclear = GB.cartesian_base_unit_nuclear(base)
    gausslets = GB.cartesian_base_hamiltonian_assembly(base, products, nuclear, GB.cartesian_base_vee(base))
    products = GB.cartesian_residual_gto_augmented_products(base, gaussians, residual; base_kinetic = products.kinetic)
    U = GB.cartesian_residual_gto_augmented_unit_nuclear(base, residual, products; base_unit_nuclear = nuclear)
    V = GB.cartesian_residual_gto_augmented_vee(base, gausslets, residual, products, U)
    kept = _kept_functions(products, nuclei, residual.base_dimension)
    @test residual.residual_dimension == 42
    @test length(kept) == 498

    # The other numbers are from the files of the paper's calculation of December 8, 2026: the lowest level of one electron in LiH, in H and in
    # Li, each in the whole basis, and the interaction. This library made them, so they only show a change. Independent are the exact
    # levels. The one of LiH is from a calculation in elliptic coordinates. A basis must lie above them.
    level(charge_li, charge_h) = eigmin(Symmetric((products.kinetic + charge_li * U[1] + charge_h * U[2])[kept, kept]))
    for (charges, stored, exact) in (((3, 1), -4.831842548278978, -4.832031759817), ((0, 1), -0.49999931626039446, -0.5),
            ((3, 0), -4.499815049717748, -4.5))
        @test level(charges...) ≈ stored atol = 1e-9
        @test 0 < level(charges...) - exact < 2e-4
    end
    V = V[kept, kept]
    @test sum(diag(V)) ≈ 1066.6786556728703 atol = 1e-8
    @test sum(V) ≈ 47473.564955892805 atol = 1e-6
end

if _RUN_SLOW_TESTS     # one minute
@testset "On-site pair corrections: size of the Be2 basis at q = 5" begin
    GB, R = GaussletBases, 4.636
    nuclei = [(0.0, 0.0, -R / 2), (0.0, 0.0, R / 2)]
    system = (; atom_symbols = ["Be", "Be"], nuclear_charges = [4.0, 4.0], atom_locations = nuclei, nup = 4, ndn = 4)
    basis = (; ns = 5, nesting = :pqs, core_spacing = 0.075, xmax_parallel = 20.0 + R / 2, xmax_transverse = 20.0, coulomb_accuracy = :high)
    base = GB.cartesian_base_working_basis(system; basis, supplemented = true)
    gaussians = GB.cartesian_residual_gto_supplement_basis(base, (; basis_by_center = ["cc-pV6Z", "cc-pV6Z"], lmax = 1))
    residual = GB.cartesian_residual_gto_augmentation(base, gaussians)
    products = GB.cartesian_residual_gto_augmented_products(base, gaussians, residual; base_kinetic = GB.cartesian_base_products(base).kinetic)
    @test residual.residual_dimension == 50
    @test length(_kept_functions(products, nuclei, residual.base_dimension)) == 1855
end
end
