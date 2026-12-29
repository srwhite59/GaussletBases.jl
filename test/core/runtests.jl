@testset "Package export integrity" begin
    package_modules = Module[GaussletBases]
    for name in names(GaussletBases; all = true, imported = false)
        isdefined(GaussletBases, name) || continue
        child = getfield(GaussletBases, name)
        if child isa Module && parentmodule(child) === GaussletBases
            push!(package_modules, child)
        end
    end

    for package_module in package_modules
        for name in names(package_module; all = false, imported = false)
            @test isdefined(package_module, name)
            isdefined(package_module, name) || continue
            value = getfield(package_module, name)
            if value isa Function
                @test !isempty(methods(value))
            end
        end
    end
end

@testset "v0.2 compatibility bindings" begin
    @test all(name -> name in names(GaussletBases), (:QiuWhiteResidualGaussianOperators,
        :OneCenterAtomicNestedLayerStructure, :TimedNestedFixedBlockBuild))
    @test QiuWhiteResidualGaussianOperators === OrdinaryCartesianOperators3D
    @test fieldnames(OneCenterAtomicNestedLayerStructure) == (:layer_index,
        :face_retained_count, :edge_retained_count, :corner_retained_count,
        :retained_dimension, :provenance)
    report = GaussletBases.TimeG.TimingReport(GaussletBases.TimeG.TimingNode[])
    block = zeros(1, 1)
    timed = TimedNestedFixedBlockBuild(block, report)
    @test typeof(timed) === TimedNestedFixedBlockBuild{Matrix{Float64}}
    @test fieldnames(typeof(timed)) == (:fixed_block, :timings)
    @test fieldtypes(typeof(timed)) == (Matrix{Float64}, GaussletBases.TimeG.TimingReport)
    @test timed.fixed_block === block && timed.timings === report
end

@testset "Uniform basis" begin
    ub = build_basis(UniformBasisSpec(:G10; xmin = -2.0, xmax = 2.0, spacing = 1.0))
    primitive_data = primitives(ub)
    coefficient_matrix = stencil_matrix(ub)
    x = 0.2

    @test ub isa UniformBasis
    @test length(ub) == 5
    @test ub[2] isa Gausslet
    @test centers(ub) == [center(ub[i]) for i in 1:length(ub)]
    @test reference_centers(ub) == centers(ub)
    @test length(primitive_data) == size(coefficient_matrix, 1)
    @test size(coefficient_matrix, 2) == length(ub)
    @test sum(coefficient_matrix[mu, 3] * primitive_data[mu](x) for mu in eachindex(primitive_data)) ≈
          ub[3](x) atol = 1.0e-12 rtol = 1.0e-12
end

@testset "Gausslet construction and evaluation" begin
    g = Gausslet(:G10; center = 0.0, spacing = 1.0)
    x = 0.2

    @test g isa Gausslet
    @test g(x) == value(g, x)
    @test center(g) == 0.0

    st = stencil(g)
    explicit_sum = sum(coefficients(st)[i] * primitives(st)[i](x) for i in eachindex(coefficients(st)))

    @test direct_value(g, x) == explicit_sum
    @test st(x) == explicit_sum
    @test g(x) == explicit_sum
    @test length(coefficients(st)) == length(primitives(st))
    @test integral_weight(g) ≈ 1.0 atol = 1.0e-12
end

@testset "Stencil consistency" begin
    g = Gausslet(:G10; center = 0.0, spacing = 1.0)
    st = stencil(g)

    @test coefficients(st)[1] == coefficients(st)[end]
    @test center(primitives(st)[div(length(primitives(st)) + 1, 2)]) == 0.0
end

@testset "Coordinate mappings" begin
    map = AsinhMapping(c = 0.15, s = 0.15)
    x = 3.0

    @test map(x) == uofx(map, x)
    @test xofu(map, uofx(map, x)) ≈ x atol = 1.0e-12 rtol = 1.0e-12
    @test dudx(map, x) > 0.0
    @test uofx(map, x) > asinh(x / 1.0) / 0.15
end

@testset "AsinhMapping constructor semantics" begin
    c0 = 0.15
    s0 = 0.15
    t0 = 10.0
    map_from_c = AsinhMapping(c = c0, s = s0, tail_spacing = t0)
    map_from_a = AsinhMapping(a = c0 / s0, s = s0, tail_spacing = t0)

    for x in (-2.0, -0.5, 0.0, 0.75, 3.0)
        @test uofx(map_from_c, x) ≈ uofx(map_from_a, x) atol = 1.0e-12 rtol = 1.0e-12
        @test dudx(map_from_c, x) ≈ dudx(map_from_a, x) atol = 1.0e-12 rtol = 1.0e-12
        @test du2dx2(map_from_c, x) ≈ du2dx2(map_from_a, x) atol = 1.0e-12 rtol = 1.0e-12
    end

    @test xofu(map_from_c, 1.25) ≈ xofu(map_from_a, 1.25) atol = 1.0e-12 rtol = 1.0e-12
    @test_throws ArgumentError AsinhMapping(c = c0, a = c0 / s0, s = s0)
    @test_throws ArgumentError AsinhMapping(s = s0)
end

@testset "AsinhMapping keeps the linear tail term" begin
    a0 = 1.0
    s0 = 0.15
    t0 = 10.0
    x = 3.0
    map = AsinhMapping(a = a0, s = s0, tail_spacing = t0)

    @test uofx(map, x) ≈ x / t0 + asinh(x / a0) / s0 atol = 1.0e-12 rtol = 1.0e-12
    @test dudx(map, x) ≈ 1.0 / t0 + 1.0 / (s0 * sqrt(x * x + a0 * a0)) atol = 1.0e-12 rtol = 1.0e-12
end

@testset "White-Lindsey atomic mapping matches the legacy one-center formula" begin
    function legacy_atomic_wl_u(x::Float64, Z::Float64, d::Float64, wi::Float64)
        a = sqrt(d / Z)
        s = sqrt(d * Z)
        return x / wi + asinh(x / a) / s
    end

    function legacy_atomic_wl_dudx(x::Float64, Z::Float64, d::Float64, wi::Float64)
        a = sqrt(d / Z)
        s = sqrt(d * Z)
        return 1.0 / wi + 1.0 / (s * sqrt(x * x + a * a))
    end

    for (Z, d, wi, expected_s) in ((10.0, 0.02, 6.0, sqrt(0.2)), (10.0, 0.03, 6.0, sqrt(0.3)), (2.0, 0.2, 10.0, sqrt(0.4)))
        map = white_lindsey_atomic_mapping(; Z, d, tail_spacing = wi)

        @test map isa AsinhMapping
        @test map.a ≈ sqrt(d / Z) atol = 1.0e-14 rtol = 0.0
        @test map.s ≈ expected_s atol = 1.0e-14 rtol = 0.0
        @test map.a * map.s ≈ d atol = 1.0e-14 rtol = 0.0
        @test map.tail_spacing ≈ wi atol = 1.0e-14 rtol = 0.0

        for x in (-12.0, -1.25, 0.0, 2.5, 11.0)
            xval = Float64(x)
            @test uofx(map, xval) ≈ legacy_atomic_wl_u(xval, Z, d, wi) atol = 1.0e-12 rtol = 1.0e-12
            @test dudx(map, xval) ≈ legacy_atomic_wl_dudx(xval, Z, d, wi) atol = 1.0e-12 rtol = 1.0e-12
        end
    end
end

@testset "CombinedInvsqrtMapping supports bond-aligned diatomic symmetry" begin
    basis = bond_aligned_homonuclear_qw_basis(
        bond_length = 1.4,
        core_spacing = 0.5,
        xmax_parallel = 6.0,
        xmax_transverse = 4.0,
        bond_axis = :z,
    )
    representation = basis_representation(basis)
    @test representation isa CartesianBasisRepresentation3D
    @test keys(representation.axis_representations) == (:x, :y, :z)
    source_axes = (basis.basis_x, basis.basis_y, basis.basis_z)
    for (axis, source_axis) in zip(representation.axis_representations, source_axes)
        @test axis.metadata.basis_kind == :mapped_uniform
        @test axis.metadata.mapping_value === mapping(source_axis)
        @test axis.metadata.center_data == axis.metadata.reference_center_data
        @test axis.metadata.center_data != centers(source_axis)
        @test size(axis.coefficient_matrix) ==
              (length(axis.primitive_set), length(axis.metadata.center_data))
        @test all(matrix -> all(isfinite, matrix), values(axis.basis_matrices))
        @test all(matrix -> isapprox(matrix, transpose(matrix); atol = 1.0e-10, rtol = 1.0e-10), values(axis.basis_matrices))
    end

    @test basis isa BondAlignedDiatomicQWBasis3D
    @test mapping(basis.basis_x) === mapping(basis.basis_y)
    @test mapping(basis.basis_z) isa CombinedInvsqrtMapping
    @test centers(basis.basis_z) ≈ -reverse(centers(basis.basis_z)) atol = 1.0e-12 rtol = 1.0e-12
    @test xofu(mapping(basis.basis_z), uofx(mapping(basis.basis_z), 0.7)) ≈ 0.7 atol = 1.0e-10 rtol = 0.0
    @test xofu(mapping(basis.basis_z), uofx(mapping(basis.basis_z), -0.7)) ≈ -0.7 atol = 1.0e-10 rtol = 0.0
    @test 1.0 / dudx(mapping(basis.basis_z), -0.7) ≈ 0.5 atol = 1.0e-10 rtol = 0.0
    @test 1.0 / dudx(mapping(basis.basis_z), 0.7) ≈ 0.5 atol = 1.0e-10 rtol = 0.0
    @test mapping(basis.basis_x).centers == [0.0]
    @test 1.0 / dudx(mapping(basis.basis_x), 0.0) ≈ 0.5 atol = 1.0e-10 rtol = 0.0
end

@testset "Bond-aligned diatomic unsplit source packet reuse" begin
    basis = bond_aligned_homonuclear_qw_basis(
        family = :G10,
        bond_length = 1.4,
        core_spacing = 0.7,
        xmax_parallel = 2.0,
        xmax_transverse = 2.0,
        bond_axis = :z,
    )
    source = bond_aligned_diatomic_nested_fixed_source(basis)
    result = bond_aligned_diatomic_nested_fixed_block(source)

    @test isempty(source.shared_shell_layers)
    @test !source.geometry.did_split
    @test !isnothing(source.sequence.packet)
    @test result.source === source
    @test result.fixed_block.shell === source.sequence
    @test result.fixed_block.coefficient_matrix === source.sequence.coefficient_matrix
    # Residual Gaussians are refused on these blocks: with `:mwg` their coupling was combined without the integrals of the gausslets.
    supplement = legacy_bond_aligned_diatomic_gaussian_supplement("H", "cc-pVDZ", basis.nuclei; lmax = 0)
    @test_throws ArgumentError nested_cartesian_operators(result.fixed_block, supplement)
    atom = one_center_atomic_full_parent_fixed_block(
        build_basis(MappedUniformBasisSpec(:G10; count = 7, mapping = AsinhMapping(c = 0.3, s = 1.0))); nside = 5)
    supplement = legacy_atomic_gaussian_supplement("He", "cc-pVDZ")
    for add_gaussians in (nested_cartesian_operators, ordinary_cartesian_qiu_white_operators)
        @test_throws "cartesian_residual_gto_mwg_system" add_gaussians(atom, supplement)
    end
    # The block holds V, so it must get the same sum for 1/r as the attraction to the nuclei. In a box of 25 bohr the gausslets at the
    # corners are so wide that both sums give them the same repulsion.
    large_box = bond_aligned_diatomic_nested_fixed_block(bond_aligned_diatomic_nested_fixed_source(bond_aligned_homonuclear_qw_basis(
        family = :G10, bond_length = 1.4, core_spacing = 0.6, xmax_parallel = 25.0, xmax_transverse = 25.0, bond_axis = :z)))
    for block in (result.fixed_block, large_box.fixed_block)
        operators(expansion) = ordinary_cartesian_qiu_white_operators(block; expansion, nuclear_charges = [1.0, 1.0])
        @test operators(coulomb_gaussian_expansion()).interaction_matrix ≈ block.pair_sum atol = 1.0e-12
        @test_throws "another sum" operators(coulomb_gaussian_expansion(doacc = false))
    end
end

@testset "Bond-aligned diatomic endcap diagnostics" begin
    basis = bond_aligned_homonuclear_qw_basis(
        family = :G10,
        bond_length = 1.4,
        core_spacing = 0.7,
        xmax_parallel = 6.0,
        xmax_transverse = 4.0,
        bond_axis = :z,
    )
    default_source = bond_aligned_diatomic_nested_fixed_source(basis)
    default_result = bond_aligned_diatomic_nested_fixed_block(default_source)
    default_fixed = default_result.fixed_block

    @test default_result.source === default_source
    @test length(default_source.shared_shell_layers) == 1
    @test default_source.geometry.working_box == (2:6, 2:6, 2:10)
    @test size(default_fixed.coefficient_matrix) == (539, 347)
    @test sum(default_fixed.coefficient_matrix) ≈ 412.9689205549215 atol = 1.0e-10 rtol = 0.0
    @test norm(default_fixed.coefficient_matrix) ≈ 18.627936010197118 atol = 1.0e-10 rtol = 0.0
    @test tr(default_fixed.overlap) ≈ 347.0 atol = 1.0e-12 rtol = 0.0
    @test tr(default_fixed.kinetic) ≈ 1332.6360164588475 atol = 1.0e-9 rtol = 0.0

    diagnostics = bond_aligned_diatomic_nested_geometry_diagnostics(
        basis;
        shared_shell_layer_policy = :endcap_panel_owned,
        shared_shell_endcap_panel_q = 3,
        shared_shell_endcap_panel_L = 5,
    )
    provenance = only(diagnostics.shared_shell_provenance)
    @test diagnostics.shared_shell_count == 1
    @test provenance == only(diagnostics.source.shared_shell_layers).provenance
    @test provenance.support_contract == :thin_endcap_box_perimeter
    @test provenance.coefficient_contract == :product_doside
    @test provenance.q == 3
    @test provenance.L == 5
end

@testset "CombinedInvsqrtMapping supports first bond-aligned heteronuclear rule" begin
    bond_length = 1.45
    basis = bond_aligned_heteronuclear_qw_basis(;
        atoms = ("He", "H"),
        bond_length,
        core_spacings = (0.25, 0.5),
        nuclear_charges = (2.0, 1.0),
        xmax_parallel = 6.0,
        xmax_transverse = 4.0,
        bond_axis = :z,
    )
    zmap = mapping(basis.basis_z)
    xmap = mapping(basis.basis_x)

    @test basis isa BondAlignedDiatomicQWBasis3D
    @test mapping(basis.basis_x) === mapping(basis.basis_y)
    @test zmap isa CombinedInvsqrtMapping
    @test xmap isa CombinedInvsqrtMapping
    @test 1.0 / dudx(zmap, -0.5 * bond_length) ≈ 0.25 atol = 1.0e-10 rtol = 0.0
    @test 1.0 / dudx(zmap, 0.5 * bond_length) ≈ 0.5 atol = 1.0e-10 rtol = 0.0
    @test xmap.centers == [0.0]
    @test 1.0 / dudx(xmap, 0.0) ≈ 0.25 atol = 1.0e-10 rtol = 0.0
end

@testset "CombinedInvsqrtMapping supports experimental homonuclear chain geometry" begin
    basis4 = bond_aligned_homonuclear_chain_qw_basis(
        natoms = 4,
        spacing = 1.4,
        core_spacing = 0.5,
        xmax_parallel = 4.0,
        xmax_transverse = 3.5,
        chain_axis = :z,
    )
    explicit_basis = bond_aligned_homonuclear_chain_qw_basis(
        chain_coordinates = [-1.4, 0.0, 1.4],
        core_spacing = 0.5,
        xmax_parallel = 4.0,
        xmax_transverse = 3.5,
        chain_axis = :x,
    )
    diagnostics4 = bond_aligned_homonuclear_chain_geometry_diagnostics(basis4)
    explicit_diagnostics = bond_aligned_homonuclear_chain_geometry_diagnostics(explicit_basis)

    @test basis4 isa BondAlignedHomonuclearChainQWBasis3D
    @test explicit_basis isa BondAlignedHomonuclearChainQWBasis3D
    @test mapping(basis4.basis_x) === mapping(basis4.basis_y)
    @test mapping(basis4.basis_z) isa CombinedInvsqrtMapping
    @test mapping(explicit_basis.basis_x) isa CombinedInvsqrtMapping
    @test diagnostics4.axis_monotone
    @test diagnostics4.chain_coordinates ≈ [-2.1, -0.7, 0.7, 2.1] atol = 1.0e-12 rtol = 0.0
    @test centers(basis4.basis_z) ≈ -reverse(centers(basis4.basis_z)) atol = 1.0e-12 rtol = 1.0e-12
    @test diagnostics4.axis_center_symmetry_error < 1.0e-12
    @test diagnostics4.local_spacings_at_nuclei ≈ fill(0.5, 4) atol = 1.0e-10 rtol = 0.0
    @test all(diagnostics4.local_spacings_at_midpoints .> 0.45)
    @test explicit_diagnostics.chain_coordinates ≈ [-1.4, 0.0, 1.4] atol = 1.0e-12 rtol = 0.0
    @test explicit_diagnostics.local_spacings_at_nuclei ≈ fill(0.5, 3) atol = 1.0e-10 rtol = 0.0
    @test xofu(mapping(explicit_basis.basis_x), uofx(mapping(explicit_basis.basis_x), 0.0)) ≈ 0.0 atol = 1.0e-10 rtol = 0.0
end

@testset "CombinedInvsqrtMapping supports experimental homonuclear square-lattice geometry" begin
    basis2 = axis_aligned_homonuclear_square_lattice_qw_basis(
        n = 2,
        spacing = 1.4,
        core_spacing = 0.5,
        xmax_in_plane = 3.5,
        xmax_transverse = 3.0,
    )
    basis3 = axis_aligned_homonuclear_square_lattice_qw_basis(
        n = 3,
        spacing = 1.2,
        core_spacing = 0.5,
        xmax_in_plane = 3.5,
        xmax_transverse = 3.0,
    )
    explicit_basis = axis_aligned_homonuclear_square_lattice_qw_basis(
        x_coordinates = [-1.2, 0.0, 1.2],
        y_coordinates = [-1.2, 0.0, 1.2],
        core_spacing = 0.5,
        xmax_in_plane = 3.5,
        xmax_transverse = 3.0,
    )

    diagnostics2 = axis_aligned_homonuclear_square_lattice_geometry_diagnostics(basis2)
    diagnostics3 = axis_aligned_homonuclear_square_lattice_geometry_diagnostics(basis3)
    explicit_diagnostics = axis_aligned_homonuclear_square_lattice_geometry_diagnostics(explicit_basis)

    @test basis2 isa AxisAlignedHomonuclearSquareLatticeQWBasis3D
    @test basis3 isa AxisAlignedHomonuclearSquareLatticeQWBasis3D
    @test explicit_basis isa AxisAlignedHomonuclearSquareLatticeQWBasis3D
    @test length(basis2.nuclei) == 4
    @test length(basis3.nuclei) == 9
    @test mapping(basis2.basis_x) isa CombinedInvsqrtMapping
    @test mapping(basis2.basis_y) isa CombinedInvsqrtMapping
    @test mapping(basis2.basis_z) isa CombinedInvsqrtMapping
    @test diagnostics2.x_axis_monotone
    @test diagnostics2.y_axis_monotone
    @test diagnostics2.z_axis_monotone
    @test diagnostics2.x_coordinates ≈ [-0.7, 0.7] atol = 1.0e-12 rtol = 0.0
    @test diagnostics2.y_coordinates ≈ [-0.7, 0.7] atol = 1.0e-12 rtol = 0.0
    @test diagnostics3.x_coordinates ≈ [-1.2, 0.0, 1.2] atol = 1.0e-12 rtol = 0.0
    @test diagnostics3.y_coordinates ≈ [-1.2, 0.0, 1.2] atol = 1.0e-12 rtol = 0.0
    @test diagnostics2.x_axis_center_symmetry_error < 1.0e-12
    @test diagnostics2.y_axis_center_symmetry_error < 1.0e-12
    @test diagnostics3.x_axis_center_symmetry_error < 1.0e-12
    @test diagnostics3.y_axis_center_symmetry_error < 1.0e-12
    @test diagnostics2.xy_axis_center_match_error < 1.0e-12
    @test diagnostics3.xy_axis_center_match_error < 1.0e-12
    @test diagnostics2.local_spacings_at_x_coordinates ≈ fill(0.5, 2) atol = 1.0e-10 rtol = 0.0
    @test diagnostics2.local_spacings_at_y_coordinates ≈ fill(0.5, 2) atol = 1.0e-10 rtol = 0.0
    @test diagnostics3.local_spacings_at_x_coordinates ≈ fill(0.5, 3) atol = 1.0e-10 rtol = 0.0
    @test diagnostics3.local_spacings_at_y_coordinates ≈ fill(0.5, 3) atol = 1.0e-10 rtol = 0.0
    @test diagnostics2.local_spacing_at_plane_center_x > 0.45
    @test diagnostics2.local_spacing_at_plane_center_y > 0.45
    @test diagnostics3.local_spacing_at_plane_center_x ≥ 0.5 - 1.0e-10
    @test diagnostics3.local_spacing_at_plane_center_y ≥ 0.5 - 1.0e-10
    @test all(diagnostics3.representative_midpoint_spacings_x .> 0.45)
    @test all(diagnostics3.representative_midpoint_spacings_y .> 0.45)
    @test diagnostics2.local_spacing_at_plane_center_z ≈ 0.5 atol = 1.0e-10 rtol = 0.0
    @test explicit_diagnostics.x_coordinates ≈ [-1.2, 0.0, 1.2] atol = 1.0e-12 rtol = 0.0
    @test explicit_diagnostics.y_coordinates ≈ [-1.2, 0.0, 1.2] atol = 1.0e-12 rtol = 0.0
    @test explicit_diagnostics.xy_axis_center_match_error < 1.0e-12
end

@testset "XGaussian center" begin
    g = XGaussian(alpha = 0.23)
    @test center(g) == 0.23
end

@testset "The check of gausslets on a half line" begin
    # With too coarse a grid every such basis seemed to have an overlap error of 0.0086.
    basis = build_basis(HalfLineBasisSpec(:G10; xmax = 5.0, mapping = AsinhMapping(c = 0.2, s = 0.2)))
    @test basis_diagnostics(basis).overlap_error < 1.0e-6
end

if _RUN_SLOW_TESTS
    @testset "Half-line basis" begin
        spec = HalfLineBasisSpec(:G10;
            xmax = 2.0,
            reference_spacing = 1.0,
            tails = 2,
            mapping = AsinhMapping(a = 1.0, s = 0.25),
        )
        hb = build_basis(spec)
        primitive_data = primitives(hb)
        coefficient_matrix = stencil_matrix(hb)
        st = stencil(hb[2])

        @test hb isa HalfLineBasis
        @test length(hb) >= 3
        @test hb[1] isa BoundaryGausslet
        @test hb[1](0.2) == value(hb[1], 0.2)
        @test hb[1](-0.5) ≈ 0.0 atol = 1.0e-12
        @test sum(coefficient_matrix[mu, 2] * primitive_data[mu](0.3) for mu in eachindex(primitive_data)) ≈
              hb[2](0.3) atol = 1.0e-12 rtol = 1.0e-12
        @test st(0.3) ≈ direct_value(hb[2], 0.3) atol = 1.0e-12 rtol = 1.0e-12
        @test length(coefficients(st)) == length(primitive_data)
        @test collect(coefficients(st)) ≈ coefficient_matrix[:, 2] atol = 1.0e-12 rtol = 1.0e-12
        @test all(primitives(st)[i] === primitive_data[i] for i in eachindex(primitive_data))
        @test all(primitive -> primitive isa Distorted && primitive.primitive isa HalfLineGaussian, primitive_data)
        @test center(hb[2]) ≈ xofu(mapping(hb), reference_center(hb[2])) atol = 1.0e-12 rtol = 1.0e-12
        @test issorted(reference_centers(hb))
        @test issorted(centers(hb))
    end
end

@testset "Radial basis with count" begin
    spec = RadialBasisSpec(:G10;
        count = 6,
        mapping = AsinhMapping(a = 1.0, s = 0.2),
        reference_spacing = 1.0,
        tails = 3,
        odd_even_kmax = 2,
        xgaussians = [XGaussian(alpha = 0.2)],
    )
    rb = build_basis(spec)
    primitive_data = primitives(rb)
    coefficient_matrix = stencil_matrix(rb)
    st = stencil(rb[2])

    @test rb isa RadialBasis
    @test length(rb) == 6
    @test rb[1] isa RadialGausslet
    @test abs(rb[1](0.0)) ≤ 1.0e-8
    @test issorted(reference_centers(rb))
    @test issorted(centers(rb))
    @test sum(coefficient_matrix[mu, 2] * primitive_data[mu](0.3) for mu in eachindex(primitive_data)) ≈
          rb[2](0.3) atol = 1.0e-12 rtol = 1.0e-12
    @test st(0.3) ≈ direct_value(rb[2], 0.3) atol = 1.0e-12 rtol = 1.0e-12
    @test length(coefficients(st)) == length(primitive_data)
    @test collect(coefficients(st)) ≈ coefficient_matrix[:, 2] atol = 1.0e-12 rtol = 1.0e-12
    @test all(primitives(st)[i] === primitive_data[i] for i in eachindex(primitive_data))
    @test any(primitive -> primitive isa Distorted && primitive.primitive isa XGaussian, primitive_data)
end

if _RUN_SLOW_TESTS
    @testset "Radial basis with rmax" begin
        spec = RadialBasisSpec(:G10;
            rmax = 5.0,
            mapping = AsinhMapping(c = 0.15, s = 0.15),
            reference_spacing = 1.0,
            tails = 3,
            odd_even_kmax = 2,
            xgaussians = XGaussian[],
        )
        rb = build_basis(spec)

        @test rb isa RadialBasis
        @test length(rb) >= 3
    end
end

@testset "Construction exits" begin
    steps = Float64[]
    build = h -> (push!(steps, h); h)
    select = GaussletBases._select_construction_data
    result = @test_logs min_level=Logging.Warn select(build, h -> h == .01 ? 1e-6 : 1.0, .02; refine_grid_h=true)
    @test result == .01 && steps == [.02,.01]
    empty!(steps)
    log = Test.TestLogger(min_level=Logging.Warn)
    result = with_logger(log) do; select(build, h -> h == .005 ? 2e-6 : 1.0, .02; refine_grid_h=true); end
    @test result == .005 && steps == [.02,.01,.005,.0025,.00125]
    @test length(log.logs) == 1
    @test Dict(only(log.logs).kwargs)[:best_deviation] == 2e-6
    @test Dict(only(log.logs).kwargs)[:target] == 1e-6
    empty!(steps)
    result = @test_logs min_level=Logging.Warn select(build, _ -> error("must not evaluate quality"), .02; refine_grid_h=false)
    @test result == .02 && steps == [.02]
end

if _RUN_SLOW_TESTS
    @testset "Construction grid controls" begin
        rspec = RadialBasisSpec(:G10;
            count = 4,
            mapping = AsinhMapping(c = 0.15, s = 0.15),
            reference_spacing = 1.0,
            tails = 2,
            odd_even_kmax = 1,
            xgaussians = XGaussian[],
        )
        rb_fixed = build_basis(rspec; grid_h = 0.04, refine_grid_h = false)
        rb_refined = build_basis(rspec; grid_h = 0.04, refine_grid_h = true)
        rdata_fixed = GaussletBases._build_radial_coefficients(rspec; grid_h = 0.04)
        rdata_refined = GaussletBases._select_construction_data(
            h -> GaussletBases._build_radial_coefficients(rspec; grid_h = h),
            GaussletBases._radial_overlap_deviation,
            0.04;
            refine_grid_h = true,
        )

        @test rb_fixed isa RadialBasis
        @test rb_refined isa RadialBasis
        @test GaussletBases._radial_overlap_deviation(rdata_refined) <= GaussletBases._radial_overlap_deviation(rdata_fixed) + 1.0e-12

        hspec = HalfLineBasisSpec(:G10;
            xmax = 2.0,
            reference_spacing = 1.0,
            tails = 2,
            mapping = AsinhMapping(a = 1.0, s = 0.2),
        )
        hb_fixed = build_basis(hspec; grid_h = 0.04, refine_grid_h = false)
        hb_refined = build_basis(hspec; grid_h = 0.04, refine_grid_h = true)
        hdata_fixed = GaussletBases._build_halfline_coefficients(hspec; grid_h = 0.04)
        hdata_refined = GaussletBases._select_construction_data(
            h -> GaussletBases._build_halfline_coefficients(hspec; grid_h = h),
            GaussletBases._halfline_overlap_deviation,
            0.04;
            refine_grid_h = true,
        )

        @test hb_fixed isa HalfLineBasis
        @test hb_refined isa HalfLineBasis
        @test GaussletBases._halfline_overlap_deviation(hdata_refined) <= GaussletBases._halfline_overlap_deviation(hdata_fixed) + 1.0e-12
    end
end

@testset "Primitive contractions" begin
    rb = build_basis(RadialBasisSpec(:G10;
        count = 6,
        mapping = AsinhMapping(c = 0.15, s = 0.15),
        reference_spacing = 1.0,
        tails = 3,
        odd_even_kmax = 2,
        xgaussians = [XGaussian(alpha = 0.2)],
    ))
    coefficient_matrix = stencil_matrix(rb)
    nprimitive = size(coefficient_matrix, 1)
    vmu = collect(1.0:nprimitive)
    dmu = collect(range(1.0, step = 0.1, length = nprimitive))
    Amunu = [1.0 / (i + j) for i in 1:nprimitive, j in 1:nprimitive]

    @test contract_primitive_vector(rb, vmu) ≈ coefficient_matrix' * vmu atol = 1.0e-12 rtol = 1.0e-12
    @test contract_primitive_diagonal(rb, dmu) ≈ coefficient_matrix' * Diagonal(dmu) * coefficient_matrix atol = 1.0e-12 rtol = 1.0e-12
    @test contract_primitive_matrix(rb, Amunu) ≈ coefficient_matrix' * Amunu * coefficient_matrix atol = 1.0e-12 rtol = 1.0e-12
end

@testset "Primitive sets and metadata" begin
    g = Gausslet(:G10; center = 0.0, spacing = 1.0)
    plain_set = PrimitiveSet1D(primitives(stencil(g)); name = :plain_gausslet_stencil)
    overlap_analytic = overlap_matrix(plain_set)
    overlap_numerical = GaussletBases._primitive_overlap_matrix(
        plain_set,
        GaussletBases._NumericalPrimitiveMatrixBackend(),
    )
    position_analytic = position_matrix(plain_set)
    position_numerical = GaussletBases._primitive_position_matrix(
        plain_set,
        GaussletBases._NumericalPrimitiveMatrixBackend(),
    )
    kinetic_analytic = kinetic_matrix(plain_set)
    kinetic_numerical = GaussletBases._primitive_kinetic_matrix(
        plain_set,
        GaussletBases._NumericalPrimitiveMatrixBackend(),
    )

    map = AsinhMapping(c = 0.15, s = 0.15)
    distorted_set = PrimitiveSet1D(
        [Distorted(primitive, map) for primitive in primitives(plain_set)];
        name = :distorted_gausslet_stencil,
    )
    distorted_overlap = overlap_matrix(distorted_set)

    ub = build_basis(UniformBasisSpec(:G10; xmin = -2.0, xmax = 2.0, spacing = 1.0))
    metadata = basis_metadata(ub)

    @test length(plain_set) == length(primitives(stencil(g)))
    @test overlap_analytic ≈ overlap_numerical atol = 1.0e-9 rtol = 1.0e-9
    @test position_analytic ≈ position_numerical atol = 1.0e-9 rtol = 1.0e-9
    @test kinetic_analytic ≈ kinetic_numerical atol = 1.0e-9 rtol = 1.0e-9
    @test all(isfinite, distorted_overlap)
    @test distorted_overlap ≈ transpose(distorted_overlap) atol = 1.0e-10 rtol = 1.0e-10
    @test metadata.basis_kind == :uniform
    @test metadata.family_name == :G10
    @test size(metadata.coefficient_matrix, 1) == length(metadata.primitive_set)
    @test size(metadata.coefficient_matrix, 2) == length(ub)
    @test metadata.center_data == centers(ub)
end

@testset "Basis contraction from primitive layer" begin
    ub = build_basis(UniformBasisSpec(:G10; xmin = -1.0, xmax = 1.0, spacing = 1.0))
    P = primitive_set(ub)
    Smu = overlap_matrix(P)
    Xmu = position_matrix(P)
    Tmu = kinetic_matrix(P)
    Sb = contract_primitive_matrix(ub, Smu)
    Xb = contract_primitive_matrix(ub, Xmu)
    Tb = contract_primitive_matrix(ub, Tmu)
    Sref, Tref = _midpoint_reference_matrices(ub)
    Xref = _midpoint_reference_position_matrix(ub)

    @test Sb ≈ Sref atol = 1.0e-12 rtol = 1.0e-12
    @test Xb ≈ Xref atol = 1.0e-12 rtol = 1.0e-12
    @test Tb ≈ Tref atol = 1.0e-12 rtol = 1.0e-12
end

function _big_gaussian_factor(a, b, exponent, factor_center)
    return setprecision(256) do
        alpha_a = inv(BigFloat(a.width)^2)
        alpha_b = inv(BigFloat(b.width)^2)
        alpha_g = 2 * BigFloat(exponent)
        total = alpha_a + alpha_b + alpha_g
        quadratic = (
            alpha_a * alpha_b * (BigFloat(a.center_value) - BigFloat(b.center_value))^2 +
            alpha_a * alpha_g * (BigFloat(a.center_value) - BigFloat(factor_center))^2 +
            alpha_b * alpha_g * (BigFloat(b.center_value) - BigFloat(factor_center))^2
        ) / total
        Float64(sqrt(2 * big(pi) / total) * exp(-quadratic / 2))
    end
end

function _big_gaussian_pair_factor(a, b, exponent)
    return setprecision(256) do
        alpha_a = inv(BigFloat(a.width)^2)
        alpha_b = inv(BigFloat(b.width)^2)
        g = BigFloat(exponent)
        determinant = alpha_a * alpha_b + 2 * g * (alpha_a + alpha_b)
        quadratic = 2 * g * alpha_a * alpha_b *
            (BigFloat(a.center_value) - BigFloat(b.center_value))^2 / determinant
        Float64(2 * big(pi) / sqrt(determinant) * exp(-quadratic / 2))
    end
end

function _big_factor_axis_integral(alpha_l, center_l, power_l, prefactor_l,
    alpha_r, center_r, power_r, prefactor_r, alpha_f, center_f)
    return setprecision(256) do
        al, ar, af = BigFloat(alpha_l), BigFloat(alpha_r), BigFloat(alpha_f)
        cl, cr, cf = BigFloat(center_l), BigFloat(center_r), BigFloat(center_f)
        gamma = al + ar + af
        mean = (al * cl + ar * cr + af * cf) / gamma
        constant = (al * ar * (cl - cr)^2 + al * af * (cl - cf)^2 +
            ar * af * (cr - cf)^2) / gamma
        value = zero(BigFloat)
        for i in 0:power_l, j in 0:power_r
            moment_power = i + j
            isodd(moment_power) && continue
            moment = sqrt(big(pi) / gamma)
            for k in 1:div(moment_power, 2)
                moment *= BigFloat(2 * k - 1) / (2 * gamma)
            end
            value += binomial(power_l, i) * binomial(power_r, j) *
                (mean - cl)^(power_l - i) * (mean - cr)^(power_r - j) * moment
        end
        Float64(BigFloat(prefactor_l) * BigFloat(prefactor_r) * exp(-constant) * value)
    end
end

@testset "Basic Gaussian relative-coordinate arithmetic" begin
    GI = GaussletBases.GaussianAnalyticIntegrals
    basic = GI.polynomial_gaussian_basic_integral
    failing = (200.37578609661574,-8.074717920578998,0,1.0,1776.776,-8.1,0,5.7993350529830705)
    @test abs(basic(failing...) - 0.2060379396832722746153333949198068445882) <= 5e-16
    for scale in (1e-4, 1.0, 1e4), offset in (0.0, 1e5), (l,r) in ((0,0),(1,1),(2,3))
        a,b,h = scale, 2scale, 0.3scale
        c,d,e = offset, offset + 0.25/sqrt(scale), offset - 0.125/sqrt(scale)
        args = (a,c,l,-0.7,b,d,r,1.2)
        for extra in (0.0,h)
            @test basic(args...; extra_exponent=extra, extra_center=e) ≈ _big_factor_axis_integral(args...,extra,e) rtol=5e-13 atol=1e-24
        end
        ref(p) = _big_factor_axis_integral(a,c,l,-0.7,b,d,p,1.2,0.0,0.0)
        kinetic = -0.5*((r >= 2 ? r*(r-1)*ref(r-2) : 0.0) - 2b*(2r+1)*ref(r) + 4b^2*ref(r+2))
        @test GI.polynomial_gaussian_kinetic_integral(args...) ≈ kinetic rtol=5e-13 atol=1e-20
    end
    for n in (1,2,4), offset in (0.0,1024.0)
        args = (0.7,offset,2,1.0,1.3,offset+0.25,0,1.0)
        ref(k) = _big_factor_axis_integral(0.7,0.0,2+k,1.0,1.3,0.25,0,1.0,0.2,-0.5)
        expected = sum(binomial(n,k)*offset^(n-k)*ref(k) for k in 0:n)
        @test basic(args...; xpower=n, extra_exponent=0.2, extra_center=offset-0.5) ≈ expected rtol=5e-13 atol=1e-20
    end
    for (a,b,h) in ((0.0,1.0,0.0),(-0.5,1.0,0.0),(1.0,-0.5,0.0),(1.0,1.0,-0.5)), prefactor in (-1.0,0.0)
        args = (a,0.25,1,prefactor,b,-0.125,2,1.0)
        expected = _big_factor_axis_integral(args...,h,0.5)
        for n in (-2,0)
            @test basic(args...; xpower=n, extra_exponent=h, extra_center=0.5) ≈ expected rtol=5e-13 atol=1e-24
        end
    end
    @test_throws ArgumentError basic(-1.0,0.0,0,1.0,1.0,0.0,0,1.0)
    @test_throws ArgumentError basic(-2.0,0.0,0,1.0,1.0,0.0,0,1.0)
    @test_throws ArgumentError basic(1.0,0.0,-1,1.0,1.0,0.0,0,1.0)
    @test_throws ArgumentError basic(1.0,0.0,0,1.0,1.0,0.0,-1,1.0)
end

@testset "Displaced finite-expansion arithmetic" begin
    GI = GaussletBases.GaussianAnalyticIntegrals
    Pair = GaussletBases._GaussianCoulombAxisPairTerm
    axis(a,A,b,B,p=0) = Pair(a,A,p,1.0,b,B,p,1.0)
    function reference(l,r,z)
        a,b,c,d = BigFloat.((l.alpha_left,l.alpha_right,r.alpha_left,r.alpha_right))
        A,B,C,E = BigFloat.((l.center_left,l.center_right,r.center_left,r.center_right))
        Z = BigFloat(z); p,q = a+b,c+d; det = p*q+Z*(p+q)
        P,Q = (a*A+b*B)/p,(c*C+d*E)/q
        mx,my = P-Z*q/det*(P-Q),Q+Z*p/det*(P-Q)
        shifts = (mx-A,mx-B,my-C,my-E)
        powers = (l.power_left,l.power_right,r.power_left,r.power_right)
        vx,vy,xy = (q+Z)/(2det),(p+Z)/(2det),Z/(2det)
        moment = big(0.0)
        for i=0:powers[1],j=0:powers[2],k=0:powers[3],h=0:powers[4]
            indices = (i,j,k,h); m,n = i+j,k+h; central = big(0.0)
            for t=0:min(m,n)
                (isodd(m-t)||isodd(n-t)) && continue
                u,v = (m-t)÷2,(n-t)÷2
                central += factorial(big(m))*factorial(big(n)) /
                    (factorial(big(t))*factorial(big(u))*factorial(big(v))*big(2)^(u+v))*vx^u*vy^v*xy^t
            end
            moment += prod(binomial(powers[s],indices[s])*shifts[s]^(powers[s]-indices[s]) for s=1:4)*central
        end
        big(pi)/sqrt(det)*exp(-a*b/p*(A-B)^2-c*d/q*(C-E)^2-Z*p*q/det*(P-Q)^2)*moment
    end
    raw(l,r,z) = GI.polynomial_gaussian_pair_factor_integral(
        l.alpha_left,l.center_left,l.power_left,l.prefactor_left,l.alpha_right,l.center_right,l.power_right,l.prefactor_right,
        r.alpha_left,r.center_left,r.power_left,r.prefactor_left,r.alpha_right,r.center_right,r.power_right,r.prefactor_right,z)
    for offset in (0.,100.,1e6), p in (0,1,2)
        l,r = axis(0.7,offset,1.3,offset+.125,p),axis(2.1,offset+.25,0.9,offset+.375,p)
        ref = reference(l,r,1.)
        @test raw(l,r,1.) ≈ ref rtol=1e-12 atol=1e-300
        @test GaussletBases._gaussian_coulomb_axis_integral(l,r,1.) ≈ ref rtol=1e-12 atol=1e-300
    end
    high = coulomb_gaussian_expansion(doacc=true)
    for (a,A,B,C,E,p,z) in ((1.,100.,100.,100.,100.,2,1.),
        (1.,1e6,1e6+.1,1e6+.2,1e6+.3,0,1.), (1e-4,0.,0.,2.,2.,1,high.exponents[123]),
        (1e5,1e6,1e6+.0001,1e6+.0002,1e6+.0003,2,1.))
        l,r = axis(a,A,a,B,p),axis(a,C,a,E,p); ref = reference(l,r,z)
        @test raw(l,r,z) ≈ ref rtol=1e-12 atol=1e-300
        @test GaussletBases._gaussian_coulomb_axis_integral(l,r,z) ≈ ref rtol=1e-12 atol=1e-300
        @test raw(l,r,z) >= 0
    end
    for ex in (coulomb_gaussian_expansion(doacc=false),high), a in (1e-4,1.,1e5), power in (0,1,2)
        R = a==1e5 ? 0.001953125 : 2.0
        orbital(z) = CartesianGaussianShellOrbitalRepresentation3D("g",(0,0,power),(0.,0.,z),[a],[1.],:axiswise_normalized_cartesian_gaussian)
        base = gaussian_coulomb_pair_matrix([orbital(0.),orbital(R)];expansion=ex)
        moved = gaussian_coulomb_pair_matrix([orbital(100.),orbital(100.0 + R)];expansion=ex)
        @test moved ≈ base rtol=1e-12 atol=1e-300
        @test moved[4,4] ≈ only(gaussian_coulomb_pair_matrix([orbital(100.0 + R)];expansion=ex)) rtol=1e-12
        zaxis,zeroaxis = axis(a,0.,a,0.,power),axis(a,0.,a,0.)
        norm = ((2big(a)/big(pi))^big(1.5)*(4big(a))^power/
            (power==0 ? 1 : prod(big(2k-1) for k=1:power)))^2
        ref = norm*sum(BigFloat(c)*reference(zeroaxis,zeroaxis,z)^2*reference(zaxis,zaxis,z) for (c,z) in zip(ex.coefficients,ex.exponents))
        @test moved[4,4] ≈ ref rtol=1e-12 atol=1e-300
    end
    for ex in (coulomb_gaussian_expansion(doacc=false),high), R in (100.,300.)
        orbital(z) = CartesianGaussianShellOrbitalRepresentation3D("s",(0,0,0),(0.,0.,z),[1.],[1.],:axiswise_normalized_cartesian_gaussian)
        matrix = gaussian_coulomb_pair_matrix([orbital(0.),orbital(R)];expansion=ex)
        for i=1:2,j=1:2,k=1:2,l=1:2
            A,B,C,E = BigFloat.(((i-1)*R,(j-1)*R,(k-1)*R,(l-1)*R))
            P,Q = (A+B)/2,(C+E)/2
            ref = exp(-((A-B)^2+(C-E)^2)/2)*sum(BigFloat(c)/(1+BigFloat(z))^big(1.5)*
                exp(-BigFloat(z)/(1+BigFloat(z))*(P-Q)^2) for (c,z) in zip(ex.coefficients,ex.exponents))
            @test matrix[2(i-1)+j,2(k-1)+l] ≈ ref rtol=1e-12 atol=1e-300
        end
    end
end

@testset "Nested Gaussian Coulomb pair calls" begin
    orbital(z) = CartesianGaussianShellOrbitalRepresentation3D(
        "s", (0, 0, 0), (0.0, 0.0, z), [1.0], [1.0], :axiswise_normalized_cartesian_gaussian)
    inputs = [[orbital(0.0), orbital(z)] for z in (0.0, 0.7)]
    expansion = coulomb_gaussian_expansion(doacc = false)
    serial = [gaussian_coulomb_pair_matrix(input; expansion) for input in inputs]
    nested = similar(serial)
    Threads.@threads :dynamic for i in eachindex(inputs)
        nested[i] = gaussian_coulomb_pair_matrix(inputs[i]; expansion)
    end
    @test nested[1] == serial[1]
    @test nested[2] == serial[2]
end

@testset "Ordinary Coulomb expansion and Gaussian factors" begin
    expansion = coulomb_gaussian_expansion()
    sample_points = [1.0e-3, 1.0e-2, 0.1, 1.0, 5.0, 20.0]

    @test expansion isa CoulombGaussianExpansion
    @test length(expansion) == length(expansion.coefficients) == length(expansion.exponents)
    @test all(expansion.exponents .> 0.0)
    @test sprint(show, expansion) |> x -> occursin("CoulombGaussianExpansion", x)
    @test maximum(abs.(expansion.(sample_points) .* sample_points .- 1.0)) ≤ 1.0e-6

    high = coulomb_gaussian_expansion(doacc = true)
    centered = GaussletBases.GaussianAnalyticIntegrals.centered_polynomial_gaussian_pair_factor_integral
    setprecision(BigFloat, 256) do
        for (b, d, z) in ((2e-4, 2e-4, high.exponents[123]),
            (2e-4, 4e-4, last(high.exponents)), (0.7, 1.3, 0.5),
            (2.5e5, 5e5, last(high.exponents)))
            B, D, Z = BigFloat(b), BigFloat(d), BigFloat(z)
            determinant = B * D + Z * (B + D)
            vx, vy, vxy = (D + Z) / (2determinant),
                (B + Z) / (2determinant), Z / (2determinant)
            prefactor = big(pi) / sqrt(determinant)
            for (m, n, moment) in ((0, 0, one(B)), (1, 1, vxy),
                (2, 0, vx), (2, 2, vx * vy + 2vxy^2))
                @test centered(b, m, d, n, z) ≈ prefactor * moment rtol = 5e-14 atol = 0.0
            end
            @test centered(b, 1, d, 0, z) == 0.0
        end
        a = 1e-4
        diffuse = CartesianGaussianShellOrbitalRepresentation3D(
            "diffuse_s", (0, 0, 0), (0.0, 0.0, 0.0), [a], [1.0],
            :axiswise_normalized_cartesian_gaussian)
        pair = gaussian_coulomb_pair_matrix([diffuse]; expansion = high)
        reference = sum(BigFloat(c) * (BigFloat(a) / (BigFloat(a) + BigFloat(z)))^(big(3) / 2)
            for (c, z) in zip(high.coefficients, high.exponents))
        @test size(pair) == (1, 1) && isfinite(only(pair))
        @test only(pair) ≈ reference rtol = 5e-14 atol = 0.0
    end

    ub = build_basis(UniformBasisSpec(:G10; xmin = -1.0, xmax = 1.0, spacing = 1.0))
    gaussian_basis_matrix = gaussian_factor_matrix(ub; exponent = 0.7, center = 0.25)
    gaussian_reference = _midpoint_reference_gaussian_factor_matrix(ub; exponent = 0.7, center = 0.25)
    @test gaussian_basis_matrix ≈ gaussian_reference atol = 1.0e-10 rtol = 1.0e-10

    map = AsinhMapping(c = 0.15, s = 0.15)
    distorted_set = PrimitiveSet1D(
        [
            Distorted(Gaussian(center = -0.5, width = 0.35), map),
            Distorted(Gaussian(center = 0.0, width = 0.35), map),
            Distorted(Gaussian(center = 0.5, width = 0.35), map),
        ];
        name = :distorted_gaussian_triplet,
    )
    distorted_matrix = gaussian_factor_matrix(distorted_set; exponent = 0.7, center = 0.25)
    @test distorted_matrix ≈ transpose(distorted_matrix) atol = 1.0e-10 rtol = 1.0e-10
    @test all(isfinite, distorted_matrix)

    compact = coulomb_gaussian_expansion(doacc = false)
    high = coulomb_gaussian_expansion(doacc = true)
    direct_resource = GaussletBases._parent_gaussian_direct_resource(
        [(-1.0, 0.0, 0.0), (0.25, 0.0, 0.0), (2.0, 0.0, 0.0)],
        [0.8, 1.1, 1.4], compact)
    direct_kernel = [GaussletBases._parent_gaussian_direct_value(
        direct_resource, i, j) for i in 1:3, j in 1:3]
    @test diag(direct_kernel) ≈ direct_resource.onsite_values atol = 2.0e-15 rtol = 0.0
    @test direct_kernel == transpose(direct_kernel)
    @test all(isfinite, direct_kernel)
    @test minimum(eigvals(Symmetric(direct_kernel))) >= -1.0e-13
    far_value = GaussletBases._parent_gaussian_direct_value(
        (0.0, 0.0, 0.0), direct_resource.gaussian_exponents[1],
        (1.0e6, 0.0, 0.0), direct_resource.gaussian_exponents[2])
    @test far_value * 1.0e6 ≈ 1.0 atol = 1.0e-14 rtol = 0.0
    @test direct_resource.coulomb_expansion_fingerprint ==
        GaussletBases._coulomb_expansion_fingerprint(compact)
    @test_throws ArgumentError GaussletBases._parent_gaussian_direct_resource(
        [(0.0, 0.0, 0.0)], [0.0], compact)
    @test_throws ArgumentError GaussletBases._parent_gaussian_direct_resource(
        [(0.0, 0.0, 0.0)], [NaN], compact)
    oracle_errors = Float64[]
    for offset in (0.0, 1.0e6), exponent in
            (0.0, 0.7, compact.exponents[end], high.exponents[end])
        a = Gaussian(center = offset - 0.37, width = 0.23)
        b = Gaussian(center = offset + 0.41, width = 0.31)
        factor_center = offset + 0.13
        factor = GaussletBases.GaussianAnalyticIntegrals.gaussian_factor(
            a, b, exponent, factor_center)
        pair = GaussletBases.GaussianAnalyticIntegrals.gaussian_pair_factor(
            a, b, exponent)
        factor_oracle = _big_gaussian_factor(a, b, exponent, factor_center)
        pair_oracle = _big_gaussian_pair_factor(a, b, exponent)
        @test isfinite(factor) && factor >= 0.0
        @test isfinite(pair) && pair >= 0.0
        @test factor ≈ factor_oracle atol = 0.0 rtol = 5.0e-14
        @test pair ≈ pair_oracle atol = 0.0 rtol = 5.0e-14
        push!(oracle_errors, abs(factor - factor_oracle) / factor_oracle)
        push!(oracle_errors, abs(pair - pair_oracle) / pair_oracle)

        axis = GaussletBases.CartesianGaussianRawBlocks._factor_axis_integral(
            9.0, offset - 0.37, 0, 1.2,
            6.0, offset + 0.41, 0, 0.8, exponent, factor_center)
        axis_oracle = _big_factor_axis_integral(
            9.0, offset - 0.37, 0, 1.2,
            6.0, offset + 0.41, 0, 0.8, exponent, factor_center)
        @test isfinite(axis) && axis >= 0.0
        @test axis ≈ axis_oracle atol = 0.0 rtol = 5.0e-14
        push!(oracle_errors, abs(axis - axis_oracle) / axis_oracle)
    end
    polynomial = GaussletBases.CartesianGaussianRawBlocks._factor_axis_integral(
        9.0, 1.0e4 - 0.37, 1, 1.2,
        6.0, 1.0e4 + 0.41, 2, 0.8, high.exponents[end], 1.0e4 + 0.13)
    polynomial_oracle = _big_factor_axis_integral(
        9.0, 1.0e4 - 0.37, 1, 1.2,
        6.0, 1.0e4 + 0.41, 2, 0.8, high.exponents[end], 1.0e4 + 0.13)
    @test isfinite(polynomial)
    @test polynomial ≈ polynomial_oracle atol = 1.0e-22 rtol = 5.0e-11
    println("stable_gaussian_bigfloat_max_relative_error=", maximum(oracle_errors),
        " high_tightest_exponent=", high.exponents[end])
end

@testset "Mapped uniform basis" begin
    ub = build_basis(UniformBasisSpec(:G10; xmin = -2.0, xmax = 2.0, spacing = 1.0))
    identity_mapped = build_basis(MappedUniformBasisSpec(:G10;
        count = 5,
        mapping = IdentityMapping(),
        reference_spacing = 1.0,
    ))
    fitted_map = fit_asinh_mapping_for_extent(npoints = 9, xmax = 6.0)
    strength_map = fit_asinh_mapping_for_strength(s = 0.5, npoints = 5, xmax = 6.0)
    mapped = build_basis(MappedUniformBasisSpec(:G10;
        count = 5,
        mapping = fit_asinh_mapping_for_extent(npoints = 5, xmax = 6.0),
        reference_spacing = 1.0,
    ))
    mapped_representation = basis_representation(mapped; operators = (:overlap, :kinetic))
    @test length(identity_mapped) == 5
    @test reference_centers(identity_mapped) == centers(ub)
    @test centers(identity_mapped) == centers(ub)
    @test stencil_matrix(identity_mapped) ≈ stencil_matrix(ub) atol = 1.0e-12 rtol = 1.0e-12
    @test primitive_set(identity_mapped).primitive_data == primitive_set(ub).primitive_data

    @test fitted_map isa AsinhMapping
    @test xofu(fitted_map, 4.0) ≈ 6.0 atol = 1.0e-10 rtol = 0.0
    @test xofu(fitted_map, -4.0) ≈ -6.0 atol = 1.0e-10 rtol = 0.0
    @test strength_map isa AsinhMapping
    @test xofu(strength_map, 2.0) ≈ 6.0 atol = 1.0e-10 rtol = 0.0
    @test xofu(strength_map, -2.0) ≈ -6.0 atol = 1.0e-10 rtol = 0.0

    @test mapped isa MappedUniformBasis
    @test length(mapped) == 5
    @test length(primitives(mapped)) == size(stencil_matrix(mapped), 1)
    @test reference_centers(mapped) == [-2.0, -1.0, 0.0, 1.0, 2.0]
    @test first(centers(mapped)) ≈ -6.0 atol = 1.0e-10 rtol = 0.0
    @test last(centers(mapped)) ≈ 6.0 atol = 1.0e-10 rtol = 0.0
    @test mapped_representation.basis_matrices.overlap ≈
          transpose(mapped_representation.basis_matrices.overlap) atol = 1.0e-10 rtol = 1.0e-10
    @test mapped_representation.basis_matrices.kinetic ≈
          transpose(mapped_representation.basis_matrices.kinetic) atol = 1.0e-10 rtol = 1.0e-10
end

@testset "Mapped PGDG prototype" begin
    uniform = build_basis(UniformBasisSpec(:G10; xmin = -2.0, xmax = 2.0, spacing = 1.0))
    uniform_representation = basis_representation(uniform; operators = (:overlap, :kinetic))
    identity_mapped = build_basis(MappedUniformBasisSpec(:G10;
        count = 5,
        mapping = IdentityMapping(),
        reference_spacing = 1.0,
    ))
    identity_representation = basis_representation(identity_mapped; operators = (:overlap, :kinetic))
    identity_proto = mapped_pgdg_prototype(identity_mapped)
    identity_refined = GaussletBases.mapped_pgdg_logfit_prototype(identity_mapped)

    basis, mapping_value, representation, prototype, localized, refined, refined_localized, exponent, factor_numeric, factor_pgdg, factor_localized, factor_refined, factor_refined_localized =
        _mapped_pgdg_1d_fixture()

    plain_gaussian = x -> exp(-0.5 * ((x - 0.4) / 0.7)^2)
    shifted_gaussian = x -> exp(-0.5 * ((x + 1.3) / 0.5)^2)
    xgaussian_like = x -> x * exp(-0.5 * (x / 0.8)^2)
    span_pre = _subspace_overlap_metric(basis, prototype)
    span_refined = _subspace_overlap_metric(basis, refined)
    projector_pre = _projector_difference_metric(basis, prototype)
    projector_refined = _projector_difference_metric(basis, refined)
    plain_error_pre = _projection_error(prototype, plain_gaussian)
    shifted_error_pre = _projection_error(prototype, shifted_gaussian)
    xgaussian_error_pre = _projection_error(prototype, xgaussian_like)
    plain_error_refined = _projection_error(refined, plain_gaussian)
    shifted_error_refined = _projection_error(refined, shifted_gaussian)
    xgaussian_error_refined = _projection_error(refined, xgaussian_like)

    @test identity_proto isa MappedPGDGPrototype1D
    @test identity_refined isa GaussletBases.MappedPGDGLogFitPrototype1D
    @test length(identity_proto) == length(uniform)
    @test overlap_matrix(identity_proto) ≈ uniform_representation.basis_matrices.overlap atol = 1.0e-12 rtol = 1.0e-12
    @test kinetic_matrix(identity_proto) ≈ uniform_representation.basis_matrices.kinetic atol = 1.0e-12 rtol = 1.0e-12
    @test overlap_matrix(identity_proto) ≈ identity_representation.basis_matrices.overlap atol = 1.0e-12 rtol = 1.0e-12
    @test kinetic_matrix(identity_proto) ≈ identity_representation.basis_matrices.kinetic atol = 1.0e-12 rtol = 1.0e-12
    @test overlap_matrix(identity_refined) ≈ uniform_representation.basis_matrices.overlap atol = 1.0e-12 rtol = 1.0e-12
    @test kinetic_matrix(identity_refined) ≈ uniform_representation.basis_matrices.kinetic atol = 1.0e-12 rtol = 1.0e-12

    @test mapping_value isa AsinhMapping
    @test prototype isa MappedPGDGPrototype1D
    @test localized isa MappedPGDGLocalized1D
    @test refined isa GaussletBases.MappedPGDGLogFitPrototype1D
    @test refined_localized isa MappedPGDGLocalized1D
    @test occursin("experimental", sprint(show, prototype))
    @test occursin("experimental", sprint(show, localized))
    @test occursin("experimental", sprint(show, refined))
    @test length(primitives(prototype)) == size(stencil_matrix(prototype), 1)
    @test overlap_matrix(prototype) ≈ transpose(overlap_matrix(prototype)) atol = 1.0e-10 rtol = 1.0e-10
    @test kinetic_matrix(prototype) ≈ transpose(kinetic_matrix(prototype)) atol = 1.0e-10 rtol = 1.0e-10
    @test factor_pgdg ≈ transpose(factor_pgdg) atol = 1.0e-10 rtol = 1.0e-10
    @test norm(representation.basis_matrices.overlap - overlap_matrix(prototype), Inf) < 0.06
    @test norm(representation.basis_matrices.kinetic - kinetic_matrix(prototype), Inf) < 0.06
    @test norm(factor_numeric - factor_pgdg, Inf) < 0.07
    @test overlap_matrix(localized) ≈ I atol = 1.0e-10 rtol = 1.0e-10
    @test position_matrix(localized) ≈ Diagonal(centers(localized)) atol = 1.0e-10 rtol = 1.0e-10
    @test factor_localized ≈ transpose(factor_localized) atol = 1.0e-10 rtol = 1.0e-10
    @test overlap_matrix(refined) ≈ transpose(overlap_matrix(refined)) atol = 1.0e-10 rtol = 1.0e-10
    @test kinetic_matrix(refined) ≈ transpose(kinetic_matrix(refined)) atol = 1.0e-10 rtol = 1.0e-10
    @test factor_refined ≈ transpose(factor_refined) atol = 1.0e-10 rtol = 1.0e-10
    @test overlap_matrix(refined_localized) ≈ I atol = 1.0e-10 rtol = 1.0e-10
    @test position_matrix(refined_localized) ≈ Diagonal(centers(refined_localized)) atol = 1.0e-10 rtol = 1.0e-10
    @test factor_refined_localized ≈ transpose(factor_refined_localized) atol = 1.0e-10 rtol = 1.0e-10
    @test span_refined.min_sv > span_pre.min_sv
    @test projector_refined.frob < projector_pre.frob
    @test projector_refined.op < projector_pre.op
    @test plain_error_refined ≤ plain_error_pre + 0.01
    @test shifted_error_refined ≤ shifted_error_pre + 0.01
    @test xgaussian_error_refined ≤ xgaussian_error_pre + 0.02
end

@testset "Ternary PGDG refinement mask" begin
    mask = GaussletBases._default_ternary_gaussian_refinement_mask()
    offsets = GaussletBases._refinement_mask_offsets(mask)
    residue_sums = GaussletBases._refinement_mask_residue_sums(mask)
    residue_ripple = GaussletBases._refinement_mask_residue_ripple(mask)

    @test mask.factor == 3
    @test mask.rho ≈ 1.2 atol = 0.0 rtol = 0.0
    @test mask.support_radius == 24
    @test mask.half_window ≈ 8.0 atol = 0.0 rtol = 0.0
    @test length(mask) == 49
    @test offsets == collect(-24:24)
    @test mask.coefficients ≈ reverse(mask.coefficients) atol = 0.0 rtol = 0.0
    @test all(>(0.0), mask.coefficients)
    @test maximum(
        abs(
            coefficient - GaussletBases._analytic_ternary_refinement_coefficient(offset, mask.rho),
        ) for (offset, coefficient) in zip(offsets, mask.coefficients)
    ) == 0.0
    @test abs(sum(mask.coefficients) - 3.0) < 1.0e-10
    @test maximum(abs.(residue_sums .- 1.0)) < 3.0e-11
    @test residue_ripple < 3.0e-11

    one_step = GaussletBases._apply_gaussian_refinement_mask(mask, [1.0])
    two_step_direct = GaussletBases._apply_gaussian_refinement_mask(mask, one_step)
    two_step_repeat = GaussletBases._apply_gaussian_refinement_mask_repeated(mask, [1.0]; levels = 2)
    three_step_repeat = GaussletBases._apply_gaussian_refinement_mask_repeated(mask, [1.0]; levels = 3)

    @test one_step.offset == -mask.support_radius
    @test one_step.coefficients ≈ mask.coefficients atol = 0.0 rtol = 0.0
    @test two_step_direct.offset == two_step_repeat.offset
    @test two_step_direct.coefficients ≈ two_step_repeat.coefficients atol = 1.0e-14 rtol = 1.0e-14
    @test abs(sum(two_step_repeat.coefficients) - sum(mask.coefficients)^2) < 1.0e-9
    @test abs(sum(three_step_repeat.coefficients) - sum(mask.coefficients)^3) < 1.0e-7
    @test three_step_repeat.offset == -(mask.factor^3 - 1) ÷ (mask.factor - 1) * mask.support_radius
end

@testset "Mapped ordinary PGDG intermediate layer" begin
    expansion = coulomb_gaussian_expansion(doacc = false)
    basis = build_basis(MappedUniformBasisSpec(:G10;
        count = 5,
        mapping = fit_asinh_mapping_for_strength(s = 0.5, npoints = 5, xmax = 6.0),
        reference_spacing = 1.0,
    ))

    intermediate = GaussletBases._mapped_ordinary_pgdg_intermediate_1d(
        basis;
        exponents = expansion.exponents[1:3],
        backend = :numerical_reference,
        refinement_levels = 0,
    )
    bundle = GaussletBases._mapped_ordinary_gausslet_1d_bundle(
        basis;
        exponents = expansion.exponents[1:3],
        backend = :numerical_reference,
        refinement_levels = 0,
    )
    experimental_bundle = GaussletBases._mapped_ordinary_gausslet_1d_bundle(
        basis;
        exponents = expansion.exponents[1:3],
        backend = :pgdg_experimental,
        refinement_levels = 0,
    )
    localized_bundle = GaussletBases._mapped_ordinary_gausslet_1d_bundle(
        basis;
        exponents = expansion.exponents[1:3],
        backend = :pgdg_localized_experimental,
        refinement_levels = 0,
    )

    @test intermediate isa GaussletBases._MappedOrdinaryPGDGIntermediate1D
    @test intermediate.refinement_levels == 0
    @test intermediate.refinement_mask.factor == 3
    @test intermediate.refinement_mask.rho ≈ 1.2 atol = 0.0 rtol = 0.0
    @test intermediate.base_layer !== intermediate.auxiliary_layer
    @test size(intermediate.overlap) == (length(basis), length(basis))
    @test size(intermediate.kinetic) == (length(basis), length(basis))
    @test size(intermediate.position) == (length(basis), length(basis))
    @test size(intermediate.x2) == (length(basis), length(basis))
    @test length(intermediate.gaussian_factors) == 3
    @test size(intermediate.gaussian_factor_terms) == (3, length(basis), length(basis))
    @test length(intermediate.pair_factors) == 3
    @test size(intermediate.pair_factor_terms) == (3, length(basis), length(basis))
    @test length(intermediate.weights) == length(basis)
    @test length(intermediate.centers) == length(basis)
    @test intermediate.overlap ≈ transpose(intermediate.overlap) atol = 1.0e-10 rtol = 1.0e-10
    @test norm(intermediate.overlap - I, Inf) < 1.0e-10
    @test intermediate.kinetic ≈ transpose(intermediate.kinetic) atol = 1.0e-10 rtol = 1.0e-10
    first_pair_terms = @view intermediate.pair_factor_terms[1, :, :]
    @test maximum(abs.(first_pair_terms .- transpose(first_pair_terms))) < 1.0e-10
    @test bundle.pgdg_intermediate.refinement_levels == 0
    @test bundle.pgdg_intermediate.gaussian_factor_terms ≈ intermediate.gaussian_factor_terms atol = 0.0 rtol = 0.0
    @test GaussletBases._supports_analytic_gaussian_backend(primitive_set(bundle.pgdg_intermediate.base_layer))
    @test GaussletBases._supports_analytic_gaussian_backend(primitive_set(bundle.pgdg_intermediate.auxiliary_layer))
    for candidate in (experimental_bundle, localized_bundle)
        @test GaussletBases._supports_analytic_gaussian_backend(primitive_set(candidate.layer))
        @test GaussletBases._supports_analytic_gaussian_backend(primitive_set(candidate.pgdg_intermediate.base_layer))
        @test GaussletBases._supports_analytic_gaussian_backend(primitive_set(candidate.pgdg_intermediate.auxiliary_layer))
    end
    @test_throws ArgumentError GaussletBases._mapped_ordinary_pgdg_intermediate_1d(
        basis;
        exponents = expansion.exponents[1:3],
        backend = :numerical_reference,
        refinement_levels = 1,
    )
    @test_throws ArgumentError GaussletBases._mapped_ordinary_pgdg_intermediate_1d(
        basis;
        exponents = expansion.exponents[1:3],
        backend = :pgdg_experimental,
        working_layer = basis,
        refinement_levels = 0,
    )
    @test_throws ArgumentError GaussletBases._mapped_ordinary_pgdg_intermediate_1d(
        basis;
        exponents = expansion.exponents[1:3],
        backend = :pgdg_localized_experimental,
        working_layer = basis,
        refinement_levels = 0,
    )
end

@testset "Basis representation" begin
    ub = build_basis(UniformBasisSpec(:G10; xmin = -1.0, xmax = 1.0, spacing = 1.0))
    rep = basis_representation(ub)
    primitive_layer = primitive_set(ub)
    metadata = basis_metadata(ub)

    overlap_public = overlap_matrix(primitive_layer)
    position_public = position_matrix(primitive_layer)
    kinetic_public = kinetic_matrix(primitive_layer)

    @test rep.metadata.basis_kind == metadata.basis_kind
    @test rep.metadata.family_name == metadata.family_name
    @test rep.coefficient_matrix ≈ stencil_matrix(ub) atol = 1.0e-12 rtol = 1.0e-12
    @test length(rep.primitive_set) == length(primitive_layer)
    @test rep.primitive_matrices.overlap ≈ overlap_public atol = 1.0e-12 rtol = 1.0e-12
    @test rep.primitive_matrices.position ≈ position_public atol = 1.0e-12 rtol = 1.0e-12
    @test rep.primitive_matrices.kinetic ≈ kinetic_public atol = 1.0e-12 rtol = 1.0e-12
    @test rep.basis_matrices.overlap ≈ contract_primitive_matrix(ub, overlap_public) atol = 1.0e-12 rtol = 1.0e-12
    @test rep.basis_matrices.position ≈ contract_primitive_matrix(ub, position_public) atol = 1.0e-12 rtol = 1.0e-12
    @test rep.basis_matrices.kinetic ≈ contract_primitive_matrix(ub, kinetic_public) atol = 1.0e-12 rtol = 1.0e-12
    @test rep.basis_matrices.position ≈ _midpoint_reference_position_matrix(ub) atol = 1.0e-12 rtol = 1.0e-12
    @test GaussletBases._basis_sample_matrix(rep, [0.3, 1.2]) == GaussletBases._basis_sample_matrix(ub, [0.3, 1.2])   # used by programs
end

@testset "Basis partitions" begin
    ub = build_basis(UniformBasisSpec(:G10; xmin = -2.0, xmax = 2.0, spacing = 1.0))
    rep = basis_representation(ub)
    partition = basis_partition(rep, [-2.5, -0.5, 0.5, 2.5])
    overlap = rep.basis_matrices.overlap
    kinetic = rep.basis_matrices.kinetic

    assigned = sort!(vcat([box_indices(partition, i) for i in 1:length(boxes(partition))]...))
    @test assigned == collect(1:length(ub))
    @test length(unique(assigned)) == length(ub)

    assembled = zeros(Float64, length(ub), length(ub))
    for i in 1:length(boxes(partition)), j in 1:length(boxes(partition))
        assembled[box_indices(partition, i), box_indices(partition, j)] .=
            box_coupling(overlap, partition, i, j)
    end

    @test assembled ≈ overlap atol = 1.0e-12 rtol = 1.0e-12
    @test box_block(rep, partition, :overlap, 1) ≈ overlap[1:2, 1:2] atol = 1.0e-12 rtol = 1.0e-12
    @test box_coupling(rep, partition, :kinetic, 1, 2) ≈ kinetic[1:2, 3:3] atol = 1.0e-12 rtol = 1.0e-12
end

@testset "Hierarchical basis partitions" begin
    ub = build_basis(UniformBasisSpec(:G10; xmin = -2.0, xmax = 2.0, spacing = 1.0))
    rep = basis_representation(ub)
    base_partition = basis_partition(rep, [-2.5, -0.5, 0.5, 2.5])
    hierarchy = hierarchical_partition(base_partition)
    refined = refine_partition(hierarchy, 1)
    overlap = rep.basis_matrices.overlap

    leaves = leaf_boxes(refined)
    leaf_indices = sort!(vcat([box.basis_indices for box in leaves]...))
    @test leaf_indices == collect(1:length(ub))
    @test length(unique(leaf_indices)) == length(ub)

    assembled = zeros(Float64, length(ub), length(ub))
    for box_i in leaves, box_j in leaves
        assembled[box_i.basis_indices, box_j.basis_indices] .=
            box_coupling(overlap, refined, box_i.index, box_j.index)
    end

    @test assembled ≈ overlap atol = 1.0e-12 rtol = 1.0e-12
    @test box_parent(refined, 4) == 1
    @test box_parent(refined, 5) == 1
    @test box_children(refined, 1) == [4, 5]
    @test box_level(refined, 1) == 0
    @test box_level(refined, 4) == 1
    @test isempty(box_children(refined, 2))
    @test box_indices(refined, 2) == box_indices(base_partition, 2)
    @test box_indices(refined, 3) == box_indices(base_partition, 3)
    @test box_block(rep, refined, :overlap, 4) ≈ overlap[1:1, 1:1] atol = 1.0e-12 rtol = 1.0e-12
    @test box_coupling(rep, refined, :kinetic, 4, 2) ≈ rep.basis_matrices.kinetic[1:1, 3:3] atol = 1.0e-12 rtol = 1.0e-12
end

@testset "Leaf-local PGDG generation" begin
    ub = build_basis(UniformBasisSpec(:G10; xmin = -2.0, xmax = 2.0, spacing = 1.0))
    rep = basis_representation(ub)
    coarse_hierarchy = hierarchical_partition(rep, [-2.5, -0.5, 0.5, 2.5])
    refined_hierarchy = refine_partition(coarse_hierarchy, 1)

    coarse_pgdg = build_leaf_pgdg(coarse_hierarchy; primitives_per_leaf = 2, width_scale = 0.75)
    refined_pgdg = build_leaf_pgdg(refined_hierarchy; primitives_per_leaf = 2, width_scale = 0.75)
    refined_rep = basis_representation(refined_pgdg)

    @test coarse_pgdg isa LeafLocalPGDG1D
    @test refined_pgdg isa LeafLocalPGDG1D
    @test size(stencil_matrix(refined_pgdg), 1) == length(primitive_set(refined_pgdg))
    @test size(stencil_matrix(refined_pgdg), 2) == length(primitive_set(refined_pgdg))
    @test primitive_set(refined_pgdg).name_value == :leaf_pgdg_1d

    @test length(leaf_primitive_indices(coarse_pgdg, 1)) == 2
    @test length(leaf_primitive_indices(refined_pgdg, 4)) == 2
    @test length(leaf_primitive_indices(refined_pgdg, 5)) == 2
    @test length(leaf_primitive_indices(refined_pgdg, 4)) + length(leaf_primitive_indices(refined_pgdg, 5)) >
          length(leaf_primitive_indices(coarse_pgdg, 1))

    centers_coarse = coarse_pgdg.metadata.center_data
    centers_refined = refined_pgdg.metadata.center_data
    @test centers_refined[leaf_primitive_indices(refined_pgdg, 2)] ≈ centers_coarse[leaf_primitive_indices(coarse_pgdg, 2)] atol = 1.0e-12 rtol = 1.0e-12
    @test centers_refined[leaf_primitive_indices(refined_pgdg, 3)] ≈ centers_coarse[leaf_primitive_indices(coarse_pgdg, 3)] atol = 1.0e-12 rtol = 1.0e-12

    @test all(isfinite, refined_rep.basis_matrices.overlap)
    @test all(isfinite, refined_rep.basis_matrices.kinetic)
    @test refined_rep.basis_matrices.overlap ≈ transpose(refined_rep.basis_matrices.overlap) atol = 1.0e-12 rtol = 1.0e-12
    @test refined_rep.basis_matrices.kinetic ≈ transpose(refined_rep.basis_matrices.kinetic) atol = 1.0e-12 rtol = 1.0e-12
    @test length(refined_pgdg.leaf_box_ids) == length(leaf_boxes(refined_hierarchy))
end

@testset "Leaf-local PGDG augmentation" begin
    ub = build_basis(UniformBasisSpec(:G10; xmin = -2.0, xmax = 2.0, spacing = 1.0))
    rep = basis_representation(ub)
    hierarchy = refine_partition(hierarchical_partition(rep, [-2.5, -0.5, 0.5, 2.5]), 1)
    base_pgdg = build_leaf_pgdg(hierarchy; primitives_per_leaf = 2, width_scale = 0.75)
    augmented_pgdg = augment_leaf_pgdg(
        base_pgdg;
        by_leaf = Dict(
            4 => [LeafGaussianSpec1D(relative_position = 0.5, width_scale = 0.2)],
        ),
    )
    augmented_rep = basis_representation(augmented_pgdg)

    @test length(leaf_primitive_indices(augmented_pgdg, 4)) == length(leaf_primitive_indices(base_pgdg, 4)) + 1
    @test length(leaf_primitive_indices(augmented_pgdg, 5)) == length(leaf_primitive_indices(base_pgdg, 5))
    @test length(leaf_primitive_indices(augmented_pgdg, 2)) == length(leaf_primitive_indices(base_pgdg, 2))
    @test length(primitive_set(augmented_pgdg)) == length(primitive_set(base_pgdg)) + 1

    base_centers = base_pgdg.metadata.center_data
    augmented_centers = augmented_pgdg.metadata.center_data
    @test augmented_centers[leaf_primitive_indices(augmented_pgdg, 5)] ≈ base_centers[leaf_primitive_indices(base_pgdg, 5)] atol = 1.0e-12 rtol = 1.0e-12
    @test augmented_centers[leaf_primitive_indices(augmented_pgdg, 2)] ≈ base_centers[leaf_primitive_indices(base_pgdg, 2)] atol = 1.0e-12 rtol = 1.0e-12
    @test augmented_centers[leaf_primitive_indices(augmented_pgdg, 3)] ≈ base_centers[leaf_primitive_indices(base_pgdg, 3)] atol = 1.0e-12 rtol = 1.0e-12

    @test count(==(:augmented), primitive_origins(augmented_pgdg)) == 1
    @test count(==(:generated), primitive_origins(augmented_pgdg)) == length(primitive_set(base_pgdg))
    @test primitive_leaf_boxes(augmented_pgdg)[last(leaf_primitive_indices(augmented_pgdg, 4))] == 4

    @test all(isfinite, augmented_rep.basis_matrices.overlap)
    @test all(isfinite, augmented_rep.basis_matrices.position)
    @test all(isfinite, augmented_rep.basis_matrices.kinetic)
    @test augmented_rep.basis_matrices.overlap ≈ transpose(augmented_rep.basis_matrices.overlap) atol = 1.0e-12 rtol = 1.0e-12
    @test augmented_rep.basis_matrices.position ≈ transpose(augmented_rep.basis_matrices.position) atol = 1.0e-12 rtol = 1.0e-12
    @test augmented_rep.basis_matrices.kinetic ≈ transpose(augmented_rep.basis_matrices.kinetic) atol = 1.0e-12 rtol = 1.0e-12
end

@testset "Global mapped layer and leaf contraction" begin
    mapping = AsinhMapping(c = 0.15, s = 0.15)
    global_layer = build_global_mapped_primitive_layer(;
        xmin = -2.0,
        xmax = 2.0,
        mapping,
        reference_spacing = 0.5,
        width_scale = 1.0,
    )
    global_rep = basis_representation(global_layer)
    coarse_hierarchy = hierarchical_partition(global_layer, [-2.5, -0.5, 0.5, 2.5])
    refined_hierarchy = refine_partition(coarse_hierarchy, 1)
    coarse_contracted = contract_leaf_boxes(global_layer, coarse_hierarchy; retained_per_leaf = 1)
    refined_contracted = contract_leaf_boxes(global_layer, refined_hierarchy; retained_per_leaf = 1)
    refined_rep = basis_representation(refined_contracted)

    @test global_layer isa GlobalMappedPrimitiveLayer1D
    @test size(stencil_matrix(global_layer), 1) == length(primitive_set(global_layer))
    @test size(stencil_matrix(global_layer), 2) == length(primitive_set(global_layer))
    @test all(isfinite, global_rep.basis_matrices.overlap)
    @test all(isfinite, global_rep.basis_matrices.kinetic)
    @test global_rep.basis_matrices.overlap ≈ transpose(global_rep.basis_matrices.overlap) atol = 1.0e-12 rtol = 1.0e-12
    @test global_rep.basis_matrices.kinetic ≈ transpose(global_rep.basis_matrices.kinetic) atol = 1.0e-12 rtol = 1.0e-12

    @test refined_contracted isa LeafBoxContractionLayer1D
    @test length(leaf_contractions(refined_contracted)) == length(leaf_boxes(refined_hierarchy))
    @test size(stencil_matrix(refined_contracted), 1) == length(primitive_set(global_layer))
    @test size(stencil_matrix(refined_contracted), 2) == length(leaf_boxes(refined_hierarchy))
    @test size(stencil_matrix(refined_contracted), 2) == size(stencil_matrix(coarse_contracted), 2) + 1
    @test leaf_contractions(refined_contracted)[1].leaf_box_index == 4
    @test leaf_contractions(refined_contracted)[1].primitive_indices == box_indices(refined_hierarchy, 4)

    untouched_coarse = Dict(contraction.leaf_box_index => contraction.retained_centers for contraction in leaf_contractions(coarse_contracted))
    untouched_refined = Dict(contraction.leaf_box_index => contraction.retained_centers for contraction in leaf_contractions(refined_contracted))
    @test untouched_refined[2] ≈ untouched_coarse[2] atol = 1.0e-12 rtol = 1.0e-12
    @test untouched_refined[3] ≈ untouched_coarse[3] atol = 1.0e-12 rtol = 1.0e-12

    @test all(isfinite, refined_rep.basis_matrices.overlap)
    @test all(isfinite, refined_rep.basis_matrices.kinetic)
    @test refined_rep.basis_matrices.overlap ≈ transpose(refined_rep.basis_matrices.overlap) atol = 1.0e-12 rtol = 1.0e-12
    @test refined_rep.basis_matrices.kinetic ≈ transpose(refined_rep.basis_matrices.kinetic) atol = 1.0e-12 rtol = 1.0e-12
end
