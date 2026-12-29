@testset "Recommended xgaussian presets" begin
    @test isempty(recommended_xgaussians(0))
    @test [g.alpha for g in recommended_xgaussians(1)] == [0.0936]
    @test [g.alpha for g in recommended_xgaussians(2)] == [0.0936, 0.0236]
    @test_throws ArgumentError recommended_xgaussians(-1)
    @test_throws ArgumentError recommended_xgaussians(3)

    spec_default = RadialBasisSpec(:G10; rmax = 8.0, mapping = AsinhMapping(c = 0.1, s = 0.2))
    spec_none = RadialBasisSpec(:G10; rmax = 8.0, mapping = AsinhMapping(c = 0.1, s = 0.2), xgaussian_count = 0)
    spec_explicit = RadialBasisSpec(:G10; rmax = 8.0, mapping = AsinhMapping(c = 0.1, s = 0.2), xgaussians = XGaussian[])

    @test [g.alpha for g in spec_default.xgaussians] == [0.0936, 0.0236]
    @test isempty(spec_none.xgaussians)
    @test isempty(spec_explicit.xgaussians)
    @test spec_default.rmax_count_policy == :ceil_reference
    @test_throws ArgumentError RadialBasisSpec(
        :G10;
        rmax = 8.0,
        mapping = AsinhMapping(c = 0.1, s = 0.2),
        xgaussian_count = 0,
        xgaussians = recommended_xgaussians(),
    )
    @test_throws ArgumentError RadialBasisSpec(
        :G10;
        rmax = 8.0,
        mapping = AsinhMapping(c = 0.1, s = 0.2),
        rmax_count_policy = :bogus,
    )
end

@testset "Radial rmax count policy can imitate legacy strict trim" begin
    cases = (
        (2.0, 10.0, 31, 30),
        (10.0, 30.0, 47, 46),
    )
    for (Z, rmax, nceil, nlegacy) in cases
        mapping = AsinhMapping(c = 0.2 / (2Z), s = 0.2)
        spec_current = RadialBasisSpec(
            :G10;
            rmax = rmax,
            mapping = mapping,
            tails = 6,
            odd_even_kmax = 6,
            xgaussian_count = 2,
        )
        spec_legacy = RadialBasisSpec(
            :G10;
            rmax = rmax,
            mapping = mapping,
            tails = 6,
            odd_even_kmax = 6,
            xgaussian_count = 2,
            rmax_count_policy = :legacy_strict_trim,
        )
        basis_current = build_basis(spec_current)
        basis_legacy = build_basis(spec_legacy)
        @test length(basis_current) == nceil
        @test length(basis_legacy) == nlegacy
        @test maximum(reference_centers(basis_current)) ≈ maximum(reference_centers(basis_legacy)) + 1.0 atol = 1.0e-10 rtol = 1.0e-10
    end
end

@testset "Named paper-parity radial prototype" begin
    @test radial_boundary_prototype_names() == [:paper_parity_g10_k6_x2]
    @test isfile(joinpath(_PROJECT_ROOT, "data", "radial", "paper_parity_g10_k6_x2.jld2"))
    @test_throws ArgumentError radial_boundary_prototype(:bogus_named_prototype)

    prototype = radial_boundary_prototype()
    @test prototype.name == :paper_parity_g10_k6_x2
    @test prototype.family_value.name == :G10
    @test prototype.reference_spacing == 1.0
    @test prototype.odd_seed_half_width == 24
    @test prototype.even_tail_kmax == 6
    @test [gaussian.alpha for gaussian in prototype.xgaussians] ==
          [0.09358986806, 0.02357750369]
    @test prototype.stage_dimensions ==
          (
              seed_count = 49,
              raw_odd_count = 24,
              raw_even_count = 7,
              cleaned_even_count = 6,
              xgaussian_count = 2,
              canonical_base_count = 51,
              final_dimension = 32,
              runtime_primitive_count = 411,
          )
    @test size(prototype.canonical_coefficients_big) == (51, 32)
    @test size(prototype.canonical_coefficients) == (51, 32)
    @test size(prototype.runtime_coefficients) == (411, 32)
    @test length(prototype.runtime_primitives) == 411
    @test prototype.diagnostics.expected_final_dimension == 32
    @test prototype.diagnostics.retained_dimension == 32
    @test prototype.diagnostics.mode_drop_count == 0
    @test prototype.diagnostics.smallest_overlap_eigenvalue > 1.0e-12
    @test prototype.diagnostics.overlap_identity_error < 1.0e-25
    @test prototype.diagnostics.evaluation_overlap_identity_error < 1.0e-8
    @test prototype.diagnostics.D < 5.0e-5
    @test prototype.diagnostics.centers_monotone
    @test prototype.checksums.reference_centers ==
          "1a62d84b4572b588dbc3bb0d872dbc62804aa481"
    @test prototype.checksums.canonical_coefficients ==
          "5b29d6bdcaf6b6001b80d1b328b47d250ec57490"
    @test prototype.checksums.runtime_coefficients ==
          "8e5a2d1d14cc704db3f65aabb19b4f38825fe436"
    @test prototype.checksums.sampled_basis_u0_10_du0_01 ==
          "d5394fabb5f9376897175b806a1262e2cb7a536d"

    analytic_basis = build_basis(prototype)
    diag_grid = GaussletBases._paper_parity_prototype_grid(IdentityMapping())
    analytic_diag = basis_diagnostics(analytic_basis, diag_grid)
    @test reference_centers(analytic_basis) ≈ prototype.reference_centers atol = 1.0e-12 rtol = 1.0e-12
    @test analytic_diag.overlap_error ≈
          prototype.diagnostics.evaluation_overlap_identity_error atol = 1.0e-12 rtol = 1.0e-8
    @test analytic_diag.D ≈ prototype.diagnostics.D atol = 1.0e-12 rtol = 1.0e-8

    numerical_basis = GaussletBases._paper_parity_numerical_reference_basis()
    @test maximum(abs.(reference_centers(analytic_basis) .- reference_centers(numerical_basis))) <
          5.0e-10
    points = Float64[0.01 * i for i in 0:1000]
    analytic_sample = _basis_sample_matrix(analytic_basis, points)
    numerical_sample = _basis_sample_matrix(numerical_basis, points)
    @test maximum(abs.(analytic_sample .- numerical_sample)) < 5.0e-9
    @test norm(analytic_sample .- numerical_sample) / sqrt(length(analytic_sample)) < 1.0e-9

    paper_map = AsinhMapping(c = 0.2 / (2 * 10.0), s = 0.2)
    analytic_mapped = build_basis(prototype; mapping = paper_map)
    numerical_mapped = GaussletBases._paper_parity_numerical_reference_basis(mapping = paper_map)
    grid_points, grid_weights = GaussletBases._make_erf_grid(
        ;
        h = 0.001,
        rmax = 80.0,
        sigma = 3.0,
        s0 = 6.5,
    )
    paper_grid = RadialQuadratureGrid(grid_points, grid_weights; mapping = paper_map)
    analytic_ops = atomic_operators(analytic_mapped, paper_grid; Z = 10.0, lmax = 2)
    numerical_ops = atomic_operators(numerical_mapped, paper_grid; Z = 10.0, lmax = 2)
    @test opnorm(analytic_ops.overlap - numerical_ops.overlap, Inf) /
          opnorm(numerical_ops.overlap, Inf) < 1.0e-9
    @test opnorm(analytic_ops.kinetic - numerical_ops.kinetic, Inf) /
          opnorm(numerical_ops.kinetic, Inf) < 1.0e-9
    @test opnorm(analytic_ops.nuclear - numerical_ops.nuclear, Inf) /
          opnorm(numerical_ops.nuclear, Inf) < 1.0e-9
    @test opnorm(centrifugal(analytic_ops, 1) - centrifugal(numerical_ops, 1), Inf) /
          opnorm(centrifugal(numerical_ops, 1), Inf) < 2.0e-7
    @test opnorm(multipole(analytic_ops, 0) - multipole(numerical_ops, 0), Inf) /
          opnorm(multipole(numerical_ops, 0), Inf) < 1.0e-9
end

@testset "Paper-parity radial prototype plus tail extension" begin
    prototype = radial_boundary_prototype()

    ne_map = AsinhMapping(c = 0.2 / (2 * 10.0), s = 0.2)
    ne_extended = build_paper_parity_radial_basis(prototype; rmax = 30.0, mapping = ne_map)
    ne_overload = build_basis(prototype; rmax = 30.0, mapping = ne_map)
    ne_reference = build_basis(
        RadialBasisSpec(
            :G10;
            rmax = 30.0,
            mapping = ne_map,
            reference_spacing = 1.0,
            tails = 6,
            odd_even_kmax = 6,
            xgaussians = prototype.xgaussians,
            rmax_count_policy = :legacy_strict_trim,
        ),
    )
    @test length(ne_extended) == 46
    @test last(centers(ne_extended)) ≈ 28.34082360929913 atol = 1.0e-9 rtol = 1.0e-12
    @test reference_centers(ne_overload) ≈ reference_centers(ne_extended) atol = 1.0e-12 rtol = 1.0e-12
    @test maximum(abs.(reference_centers(ne_extended) .- reference_centers(ne_reference))) < 5.0e-8
    ne_points = collect(0.0:0.05:30.0)
    ne_sample_extended = _basis_sample_matrix(ne_extended, ne_points)
    ne_sample_reference = _basis_sample_matrix(ne_reference, ne_points)
    @test maximum(abs.(ne_sample_extended .- ne_sample_reference)) < 1.0e-6
    @test norm(ne_sample_extended .- ne_sample_reference) / sqrt(length(ne_sample_extended)) < 1.0e-8

    he_map = AsinhMapping(c = 0.2 / (2 * 2.0), s = 0.2)
    he_extended = build_paper_parity_radial_basis(prototype; rmax = 10.0, mapping = he_map)
    he_reference = build_basis(
        RadialBasisSpec(
            :G10;
            rmax = 10.0,
            mapping = he_map,
            reference_spacing = 1.0,
            tails = 6,
            odd_even_kmax = 6,
            xgaussians = prototype.xgaussians,
            rmax_count_policy = :legacy_strict_trim,
        ),
    )
    @test length(he_extended) == 30
    @test length(he_extended) < length(build_basis(prototype; mapping = he_map))
    @test maximum(abs.(reference_centers(he_extended) .- reference_centers(he_reference))) < 5.0e-8
    he_points = collect(0.0:0.05:10.0)
    he_sample_extended = _basis_sample_matrix(he_extended, he_points)
    he_sample_reference = _basis_sample_matrix(he_reference, he_points)
    @test maximum(abs.(he_sample_extended .- he_sample_reference)) < 1.0e-6
    @test norm(he_sample_extended .- he_sample_reference) / sqrt(length(he_sample_extended)) < 1.0e-8
end

@testset "Runtime family tables use trimmed machine-significant tails" begin
    high_prec_path = joinpath(_PROJECT_ROOT, "src", "foundation", "internal", "families_high_prec.jl")
    @test isfile(high_prec_path)

    expected_runtime_radii = Dict(:G4 => 54, :G6 => 48, :G8 => 67, :G10 => 75)
    expected_high_prec_radii = Dict(:G4 => 91, :G6 => 104, :G8 => 118, :G10 => 132)
    for family_name in (:G4, :G6, :G8, :G10)
        runtime_radius = length(GaussletFamily(family_name).positive_coefficients) - 1
        high_prec_radius = length(_HIGH_PREC_FAMILY_REFERENCE[family_name]) - 1
        @test runtime_radius == expected_runtime_radii[family_name]
        @test high_prec_radius == expected_high_prec_radii[family_name]
        @test high_prec_radius > runtime_radius
    end

    gausslet = Gausslet(:G10; center = 0.0, spacing = 1.0)
    sample_points = collect(-8.0:0.25:8.0)
    runtime_values = Float64[direct_value(gausslet, point) for point in sample_points]
    high_prec_values = Float64[
        _high_prec_gausslet_value(:G10, point; center = 0.0, spacing = 1.0)
        for point in sample_points
    ]
    @test maximum(abs.(runtime_values .- high_prec_values)) < 1.0e-12

    overlap_points = -10.0:0.02:10.0
    h = step(overlap_points)
    runtime_basis = [
        Float64[direct_value(Gausslet(:G10; center = center_value, spacing = 1.0), point) for point in overlap_points]
        for center_value in (-1.0, 0.0, 1.0)
    ]
    high_prec_basis = [
        Float64[_high_prec_gausslet_value(:G10, point; center = center_value, spacing = 1.0) for point in overlap_points]
        for center_value in (-1.0, 0.0, 1.0)
    ]
    runtime_overlap = h .* reduce(hcat, runtime_basis)' * reduce(hcat, runtime_basis)
    high_prec_overlap = h .* reduce(hcat, high_prec_basis)' * reduce(hcat, high_prec_basis)
    @test runtime_overlap ≈ high_prec_overlap atol = 1.0e-11 rtol = 1.0e-11

    Z = 10.0
    s = 0.2
    radial_basis = build_basis(RadialBasisSpec(:G10;
        rmax = 30.0,
        mapping = AsinhMapping(c = s / (2Z), s = s),
        reference_spacing = 1.0,
        tails = 6,
        odd_even_kmax = 6,
        xgaussians = XGaussian[],
    ))
    runtime_tail_bound = GaussletBases._radial_quadrature_tail_bound(radial_basis)
    high_prec_tail_bound = _high_prec_radial_tail_bound(radial_basis)

    @test runtime_tail_bound < high_prec_tail_bound
    @test runtime_tail_bound / high_prec_tail_bound < 0.8
end

@testset "Radial quadrature extent policy" begin
    Z = 2.0
    s = 0.2
    map = AsinhMapping(c = s / (2Z), s = s)

    basis_tails4 = build_basis(RadialBasisSpec(:G10;
        count = 11,
        mapping = map,
        reference_spacing = 1.0,
        tails = 4,
        odd_even_kmax = 2,
        xgaussian_count = 0,
    ))
    basis_tails6 = build_basis(RadialBasisSpec(:G10;
        count = 11,
        mapping = map,
        reference_spacing = 1.0,
        tails = 6,
        odd_even_kmax = 2,
        xgaussian_count = 0,
    ))

    primitive_spacing = basis_tails4.spec.reference_spacing / 3.0
    family_radius = length(family(basis_tails4).positive_coefficients) - 1
    expected_quadrature_umax =
        maximum(reference_centers(basis_tails4)) +
        primitive_spacing * (family_radius + 12.0)

    @test GaussletBases._radial_quadrature_umax(basis_tails4) ≈ expected_quadrature_umax atol = 1.0e-12 rtol = 1.0e-12
    @test GaussletBases._radial_quadrature_umax(basis_tails6) ≈ expected_quadrature_umax atol = 1.0e-12 rtol = 1.0e-12
    @test GaussletBases._radial_build_umax(basis_tails6) > GaussletBases._radial_build_umax(basis_tails4)
    @test abs(GaussletBases._radial_quadrature_umax(basis_tails6) - GaussletBases._radial_quadrature_umax(basis_tails4)) < 1.0e-9
    @test abs(GaussletBases._radial_quadrature_tail_bound(basis_tails6) - GaussletBases._radial_quadrature_tail_bound(basis_tails4)) < 1.0e-7
end

@testset "Interval-sampled radial setup layer" begin
    family = GaussletFamily(:G10)
    spacing = 1.0
    seed = Gausslet(family; center = 0.0, spacing = spacing)
    js = collect(-2:2)
    xgrid, weights = GaussletBases._make_erf_grid(; h = 0.05, rmax = 6.0)
    phi = (j::Int, x::Float64) -> seed(x - j * spacing)

    _, _, sampled_dense = GaussletBases._seed_scalar_integrals(phi, js, xgrid, weights)
    overlap_dense = sampled_dense' * (weights .* sampled_dense)
    position_dense = sampled_dense' * ((xgrid .* weights) .* sampled_dense)

    _, sampled_intervals = GaussletBases._sample_shifted_gausslets(family, js, xgrid, spacing)
    sampled_interval = GaussletBases._interval_sample_matrix(sampled_intervals, length(xgrid))
    overlap_interval = GaussletBases._interval_gram_matrix(sampled_intervals, weights)
    position_interval = GaussletBases._interval_gram_matrix(sampled_intervals, xgrid .* weights)

    @test sampled_interval ≈ sampled_dense atol = 1.0e-12 rtol = 1.0e-12
    @test overlap_interval ≈ overlap_dense atol = 1.0e-12 rtol = 1.0e-12
    @test position_interval ≈ position_dense atol = 1.0e-12 rtol = 1.0e-12

    xgaussians = recommended_xgaussians(2)
    sampled_x_dense = GaussletBases._xgaussian_sample_matrix(xgaussians, xgrid)
    sampled_x_interval = GaussletBases._interval_sample_matrix(
        GaussletBases._sample_xgaussian_intervals(xgaussians, xgrid),
        length(xgrid),
    )

    @test sampled_x_interval ≈ sampled_x_dense atol = 1.0e-12 rtol = 1.0e-12
end

@testset "Quadrature notification" begin
    spec = RadialBasisSpec(:G10;count=9,mapping=AsinhMapping(c=.15,s=.15))
    basis = @test_logs min_level=Logging.Warn build_basis(spec)
    @test stencil_matrix(basis) == stencil_matrix(build_basis(spec;grid_h=.00125,refine_grid_h=false))
    @test GaussletBases._radial_overlap_deviation(GaussletBases._build_radial_coefficients(spec;grid_h=.00125)) <= 1e-6
    for options in ((;), (;refine=1), (;quadrature_rmax=1.), (;accuracy=:medium), (;accuracy=:veryhigh))
        logger = Test.TestLogger(min_level=Logging.Warn)
        grid = with_logger(logger) do; radial_quadrature(basis;options...); end
        if isempty(logger.logs)
            profile = GaussletBases._quadrature_accuracy_profile(get(options,:accuracy,:high))
            schedule = GaussletBases._quadrature_refine_schedule(profile;refine=get(options,:refine,nothing))
            cutoff = GaussletBases._radial_quadrature_tail_bound(basis)
            index = findfirst(k -> quadrature_points(grid) == quadrature_points(
                GaussletBases._radial_quadrature_grid(basis,cutoff;refine=k)),schedule)
            previous_grid = index == 1 ? nothing : GaussletBases._radial_quadrature_grid(basis,cutoff;refine=schedule[index-1])
            previous = previous_grid === nothing ? nothing : GaussletBases._quadrature_quality_metrics(
                basis,quadrature_points(previous_grid),quadrature_weights(previous_grid))
            latest = GaussletBases._quadrature_quality_metrics(basis,quadrature_points(grid),quadrature_weights(grid))
            @test !haskey(options,:quadrature_rmax) && GaussletBases._quadrature_profile_satisfied(latest,previous,profile)
            continue
        end
        @test length(logger.logs) == 1
        @test occursin("truncating basis tails", string(only(logger.logs).message)) == haskey(options,:quadrature_rmax)
        data = Dict(only(logger.logs).kwargs)
        profile = GaussletBases._quadrature_accuracy_profile(get(options,:accuracy,:high))
        schedule = GaussletBases._quadrature_refine_schedule(profile;refine=get(options,:refine,nothing))
        cutoff = get(options,:quadrature_rmax,GaussletBases._radial_quadrature_tail_bound(basis))
        previous_grid = GaussletBases._radial_quadrature_grid(basis,cutoff;refine=schedule[end-1])
        previous = GaussletBases._quadrature_quality_metrics(basis,quadrature_points(previous_grid),quadrature_weights(previous_grid))
        latest = GaussletBases._quadrature_quality_metrics(basis,quadrature_points(grid),quadrature_weights(grid))
        expected = (latest.overlap_error,norm(latest.overlap-previous.overlap,Inf),
            norm(latest.inverse_radius_matrix-previous.inverse_radius_matrix,Inf),maximum(abs.(latest.moment_centers-previous.moment_centers)))
        @test data[:achieved] == expected && data[:last_refine] == schedule[end]
        @test data[:unmet_criteria] == [data[:criteria][i] for i=1:4 if (i==1||profile.use_stability)&&!(expected[i]<=data[:targets][i])]
        @test data[:targets] == (profile.overlap_tol,profile.overlap_change_tol,profile.inverse_radius_change_tol,profile.moment_center_change_tol)
        @test quadrature_points(grid) == quadrature_points(GaussletBases._radial_quadrature_grid(basis,cutoff;refine=last(schedule)))
    end
    grid = @test_logs min_level=Logging.Warn radial_quadrature(basis;refine=64)
    @test GaussletBases._quadrature_quality_metrics(basis,quadrature_points(grid),quadrature_weights(grid)).overlap_error <= 1e-6
    control = build_basis(RadialBasisSpec(:G10;rmax=30.,mapping=AsinhMapping(c=.01,s=.2),xgaussians=XGaussian[]))
    @test_logs min_level=Logging.Warn radial_quadrature(control)
end

@testset "Recommended radial front-door hydrogen" begin
    Z = 1.0
    s = 0.2
    rb = build_basis(RadialBasisSpec(:G10;
        rmax = 30.0,
        mapping = AsinhMapping(c = s / (2Z), s = s),
    ))
    diag = @test_logs min_level=Logging.Warn basis_diagnostics(rb)
    grid = @test_logs min_level=Logging.Warn radial_quadrature(rb)
    hamiltonian = kinetic_matrix(rb, grid) +
                  nuclear_matrix(rb, grid; Z = Z) +
                  centrifugal_matrix(rb, grid; l = 0)
    ground_energy = minimum(real(eigen(Hermitian(hamiltonian)).values))

    @test length(rb) == 35
    @test diag.overlap_error < 1.5e-5
    @test diag.D < 1.0e-5
    @test abs(ground_energy + 0.5) < 1.0e-6
end

@testset "Radial quadrature and diagnostics" begin
    rb, grid = _quick_radial_operator_fixture()
    @test radial_quadrature(rb) isa RadialQuadratureGrid
    @test radial_quadrature(rb; accuracy = :medium) isa RadialQuadratureGrid
    @test_throws ArgumentError radial_quadrature(rb; accuracy = :low)

    points = quadrature_points(grid)
    weights = quadrature_weights(grid)
    diag_rb = basis_diagnostics(rb, grid)
    mc = moment_center(rb[2], grid)

    @test length(points) == length(weights)
    @test length(points) > length(rb)
    @test all(weight -> weight > 0.0, weights)
    @test issorted(points)
    @test uofx(mapping(rb), points[end]) >= maximum(reference_centers(rb))
    @test isfinite(mc)
    @test mc >= 0.0
    @test :overlap_error in propertynames(diag_rb)
    @test :moment_centers in propertynames(diag_rb)
    @test :center_mismatches in propertynames(diag_rb)
    @test :D in propertynames(diag_rb)
    @test isfinite(diag_rb.overlap_error)
    @test isfinite(diag_rb.D)
end

if _RUN_SLOW_TESTS
    @testset "Quadrature accuracy profiles" begin
        Z = 10.0
        s = 0.2
        rb = build_basis(RadialBasisSpec(:G10;
            rmax = 30.0,
            mapping = AsinhMapping(c = s / (2Z), s = s),
            reference_spacing = 1.0,
            tails = 6,
            odd_even_kmax = 6,
            xgaussians = XGaussian[],
        ))

        grid_medium = radial_quadrature(rb; accuracy = :medium)
        grid_high = radial_quadrature(rb; accuracy = :high)
        grid_veryhigh = radial_quadrature(rb; accuracy = :veryhigh)

        function hydrogenic_error(basis, grid, charge)
            overlap = overlap_matrix(basis, grid)
            hamiltonian = kinetic_matrix(basis, grid) +
                          nuclear_matrix(basis, grid; Z = charge) +
                          centrifugal_matrix(basis, grid; l = 0)
            @test norm(overlap - I, Inf) ≤ 1.0e-5
            # From the lowest eigenvector. The eigenvalue itself is up to 3.3e-12 Ha off by rounding, because near the nucleus the
            # kinetic energy has elements of 3e5 Ha. That is more than the grids differ (4e-13 Ha).
            lowest = eigen(Hermitian(hamiltonian)).vectors[:, 1]
            return dot(lowest, hamiltonian, lowest) / dot(lowest, lowest) + 0.5 * charge * charge
        end

        err_medium = hydrogenic_error(rb, grid_medium, Z)
        err_high = hydrogenic_error(rb, grid_high, Z)
        err_veryhigh = hydrogenic_error(rb, grid_veryhigh, Z)

        @test length(quadrature_points(grid_medium)) <= length(quadrature_points(grid_high))
        @test length(quadrature_points(grid_high)) <= length(quadrature_points(grid_veryhigh))
        # The basis is 3e-8 Ha above the exact −50 Ha, and all three grids say so. Rounding alone makes 1e-12 Ha.
        @test 0 < err_medium < 5.0e-8
        @test err_high ≈ err_medium atol = 1.0e-11
        @test err_veryhigh ≈ err_medium atol = 1.0e-11
        @test basis_diagnostics(rb; accuracy = :veryhigh).overlap_error <=
              basis_diagnostics(rb; accuracy = :medium).overlap_error + 1.0e-9
    end

    @testset "Recommended radial diagnostics cutoff" begin
        for Z in (2.0, 10.0)
            s = 0.2
            rb = build_basis(RadialBasisSpec(:G10;
                rmax = 30.0,
                mapping = AsinhMapping(c = s / (2Z), s = s),
                reference_spacing = 1.0,
                tails = 6,
                odd_even_kmax = 6,
                xgaussians = XGaussian[],
            ))

            Z == 2.0 && @test_logs (:warn, r"truncating basis tails") radial_quadrature(rb; refine = 24, quadrature_rmax = 30.0)

            diag = basis_diagnostics(rb)
            @test diag.overlap_error < 1.0e-5
            @test diag.D < 1.0e-3
        end
    end
end

@testset "Radial operator matrices" begin
    rb, grid = _quick_radial_operator_fixture()
    points = quadrature_points(grid)
    weights = quadrature_weights(grid)

    overlap = overlap_matrix(rb, grid)
    kinetic = kinetic_matrix(rb, grid)
    nuclear = nuclear_matrix(rb, grid; Z = 2.0)
    centr0 = centrifugal_matrix(rb, grid; l = 0)
    centr2 = centrifugal_matrix(rb, grid; l = 2)
    multipole0 = multipole_matrix(rb, grid; L = 0)
    multipole1 = multipole_matrix(rb, grid; L = 1)

    values = [rb[j](points[i]) for i in eachindex(points), j in 1:length(rb)]
    wchi = vec(transpose(values) * weights)
    kernel1 = [
        weights[i] * weights[j] * min(points[i], points[j]) / max(points[i], points[j])^2
        for i in eachindex(points), j in eachindex(points)
    ]
    multipole1_explicit =
        Diagonal(1.0 ./ wchi) * transpose(values) * kernel1 * values * Diagonal(1.0 ./ wchi)

    @test all(isfinite, overlap)
    @test overlap ≈ transpose(overlap) atol = 1.0e-12 rtol = 1.0e-12
    @test norm(overlap - I, Inf) ≤ 2.0e-3

    @test all(isfinite, kinetic)
    @test kinetic ≈ transpose(kinetic) atol = 1.0e-12 rtol = 1.0e-12

    @test all(isfinite, nuclear)
    @test nuclear ≈ transpose(nuclear) atol = 1.0e-12 rtol = 1.0e-12

    @test all(isfinite, centr0)
    @test centr0 ≈ zeros(Float64, length(rb), length(rb)) atol = 1.0e-12 rtol = 1.0e-12
    @test all(isfinite, centr2)
    @test centr2 ≈ transpose(centr2) atol = 1.0e-12 rtol = 1.0e-12
    @test norm(centr2, Inf) > 1.0e-8

    @test multipole0 isa Matrix{Float64}
    @test all(isfinite, multipole0)
    @test multipole0 ≈ transpose(multipole0) atol = 1.0e-12 rtol = 1.0e-12
    @test all(isfinite, multipole1)
    @test multipole1 ≈ transpose(multipole1) atol = 1.0e-12 rtol = 1.0e-12
    # The node-pair oracle defines the untagged discrete rule, not panel integration.
    discrete_grid = RadialQuadratureGrid(points, weights; mapping = mapping(rb))
    @test multipole_matrix(rb, discrete_grid; L = 1) ≈ multipole1_explicit atol = 1.0e-10 rtol = 1.0e-10
end

# Extended-precision evaluation of the same IntegralDiagonal quadrature formula (BigFloat has no
# exponent-range limit, so nothing underflows); used to check the Float64 kernel at high L.
function _bigfloat_integral_diagonal_reference(values, points, weights, L::Int; bits::Int = 192)
    return setprecision(BigFloat, bits) do
        r = BigFloat.(points)
        x = BigFloat.(weights) .* BigFloat.(values)
        npoints, nbasis = size(x)
        rpow = r .^ L
        invrpow = inv.(r .^ (L + 1))
        prefix = cumsum(x .* rpow; dims = 1)
        suffix = zeros(BigFloat, npoints, nbasis)
        for p in (npoints - 1):-1:1
            suffix[p, :] .= suffix[p + 1, :] .+ x[p + 1, :] .* invrpow[p + 1]
        end
        inner = invrpow .* prefix .+ rpow .* suffix
        numerator = [sum(x[:, a] .* inner[:, b]) for a in 1:nbasis, b in 1:nbasis]
        integral_weights = vec(sum(x; dims = 1))
        kernel = numerator ./ (integral_weights * transpose(integral_weights))
        Float64.((kernel .+ transpose(kernel)) ./ 2)
    end
end

@testset "Stabilized radial multipole builder" begin
    rb, grid = _quick_radial_operator_fixture()
    points = quadrature_points(grid)
    weights = quadrature_weights(grid)
    values = GaussletBases._basis_values_matrix(rb, points)

    raw_benign = GaussletBases._integral_diagonal_kernel_matrix_raw(values, points, weights, 3)
    stable_benign = GaussletBases._integral_diagonal_kernel_matrix(values, points, weights, 3)
    @test opnorm(stable_benign - raw_benign, Inf) / opnorm(raw_benign, Inf) < 1.0e-12

    risky_points = exp.(range(log(1.0e-6), log(1.0e6), length = 401))
    risky_weights = fill((risky_points[end] - risky_points[1]) / (length(risky_points) - 1), length(risky_points))
    risky_values = hcat(
        exp.(-risky_points ./ 10.0),
        sqrt.(risky_points) .* exp.(-risky_points ./ 20.0),
    )

    raw_risky =
        GaussletBases._integral_diagonal_kernel_matrix_raw(risky_values, risky_points, risky_weights, 120)
    stable_risky =
        GaussletBases._integral_diagonal_kernel_matrix(risky_values, risky_points, risky_weights, 120)

    @test !all(isfinite, raw_risky)
    @test all(isfinite, stable_risky)
    @test stable_risky ≈ transpose(stable_risky) atol = 1.0e-12 rtol = 1.0e-12
    # Finite is not enough: the previous global-shift kernel returned exact zeros here.
    reference_risky = _bigfloat_integral_diagonal_reference(risky_values, risky_points, risky_weights, 120)
    @test count(==(0.0), stable_risky) == 0
    @test maximum(abs.(stable_risky .- reference_risky)) / maximum(abs, reference_risky) < 1.0e-12
end

@testset "Radial multipole kernel accuracy at high L" begin
    rb, grid = _quick_radial_operator_fixture()
    grid = RadialQuadratureGrid(quadrature_points(grid),quadrature_weights(grid);mapping=mapping(rb))
    points = quadrature_points(grid)
    weights = quadrature_weights(grid)
    values = GaussletBases._basis_values_matrix(rb, points)

    # The quick fixture grid spans r = 8e-8 .. 12; the previous kernel returned an all-zero
    # matrix from L ~ 35 on (L >= 17 on the production erf grids that start at r ~ 1e-23).
    for L in (0, 1, 3, 12, 16, 17, 18, 29, 40, 66, 132)
        multipole = multipole_matrix(rb, grid; L = L)
        reference = _bigfloat_integral_diagonal_reference(values, points, weights, L)
        @test all(isfinite, multipole)
        @test count(==(0.0), multipole) == 0
        @test maximum(abs.(multipole .- reference)) / maximum(abs, reference) < 1.0e-12
        @test multipole == transpose(multipole)
    end

    # The bare multipole sequence must keep decaying smoothly instead of collapsing to zero.
    diagonal_11 = [multipole_matrix(rb, grid; L = L)[1, 1] for L in 0:40]
    @test all(value -> value > 0.0, diagonal_11)
end

@testset "Radial atomic operators multipole range" begin
    rb, grid = _quick_radial_operator_fixture()
    ops = atomic_operators(rb, grid; Z = 2.0, lmax = 1)
    @test length(ops.centrifugal_data) == 2
    @test length(ops.multipole_data) == 3
    @test multipole(ops, 3) == multipole_matrix(rb, grid; L = 3)

    ops_wide = atomic_operators(rb, grid; Z = 2.0, lmax = 1, multipole_lmax = 24)
    @test length(ops_wide.centrifugal_data) == 2
    @test length(ops_wide.multipole_data) == 25
    @test multipole(ops_wide, 2) == multipole(ops, 2)
    @test multipole(ops_wide, 24) == multipole_matrix(rb, grid; L = 24)
    @test GaussletBases._radial_multipole_on_demand(ops, 24) == multipole(ops_wide, 24)
    @test GaussletBases._radial_multipole_on_demand(ops, 1) === multipole(ops, 1)
    @test_throws ArgumentError atomic_operators(rb, grid; Z = 2.0, lmax = 1, multipole_lmax = -1)
end

@testset "Production-like radial multipoles and legacy constructors" begin
    prototype = radial_boundary_prototype(:paper_parity_g10_k6_x2)
    rb = build_basis(prototype; mapping = AsinhMapping(c = 0.25/8, s = 0.25),
        rmax = 30.0, rmax_count_policy = :legacy_strict_trim)
    r, w = GaussletBases._make_physical_erf_grid(mapping(rb), rb.spec.reference_spacing,
        80.0; refine = 200, sigma = 3.0, s0 = 6.5)
    r, w = r[1:20:end], w[1:20:end]
    values = GaussletBases._basis_values_matrix(rb, r)
    @test first(r) < 1.0e-22
    for L in (17, 18, 24)
        actual = GaussletBases._integral_diagonal_kernel_matrix(values, r, w, L)
        reference = _bigfloat_integral_diagonal_reference(values, r, w, L; bits = 256)
        @test maximum(abs, actual - reference) <= 1.0e-12 * maximum(abs, reference)
        @test actual[1, 1] > 0.0
        @test actual[1, 1] ≈ reference[1, 1] rtol = 1.0e-12 atol = 0.0
    end
    for bad in (reverse(r), [NaN; r[2:end]], [Inf; r[2:end]], [0.0; r[2:end]])
        @test_throws ArgumentError GaussletBases._integral_diagonal_kernel_matrix(values, bad, w, 18)
    end
    rb, grid = _quick_radial_operator_fixture()
    ops = atomic_operators(rb, grid; Z = 2.0, lmax = 1)
    args = ntuple(i -> getfield(ops, i), 8)
    for legacy in (RadialAtomicOperators(args...), typeof(ops)(args...))
        @test legacy.multipole_samples === nothing
        @test multipole(legacy, 2) == multipole(ops, 2)
        @test_throws ArgumentError GaussletBases._radial_multipole_on_demand(legacy, 3)
    end
end

@testset "Default radial panel integration" begin
    rb, _ = _quick_radial_operator_fixture()
    grid = radial_quadrature(rb)
    r, w = quadrature_points(grid), quadrature_weights(grid)
    rule = grid.panel_rule
    @test last(rule.edges) == GaussletBases._radial_quadrature_tail_bound(rb)
    for legacy in (RadialQuadratureGrid(r,w;mapping=mapping(rb)),
                   RadialQuadratureGrid(r,w,mapping(rb)),typeof(grid)(r,w,mapping(rb)))
        @test legacy.panel_rule === nothing
        @test quadrature_points(legacy) == r && quadrature_weights(legacy) == w
    end
    copied = RadialQuadratureGrid(r,w;mapping=mapping(rb))
    @test quadrature_points(copied) !== r && quadrature_weights(copied) !== w
    values = GaussletBases._basis_values_matrix(rb,r)
    sample = GaussletBases._RadialMultipoleSamples(copy(r),copy(w),values)
    @test GaussletBases._radial_multipole_from_samples(sample,2,IntegralDiagonal()) ==
        GaussletBases._integral_diagonal_kernel_matrix(values,r,w,2)
    ops = atomic_operators(rb,grid;Z=2.,lmax=1)
    @test GaussletBases._radial_multipole_on_demand(ops,6) == multipole_matrix(rb,grid;L=6)
    for array in (r,w,rule.edges,rule.interpolation)
        index = cld(length(array),2)
        original = array[index]
        array[index] = nextfloat(original)
        @test_throws ArgumentError multipole_matrix(rb,grid;L=0)
        array[index] = original
    end
    @test multipole_matrix(rb,grid;L=0) == multipole(ops,0)
    # Independent analytic one-body moments and triangle Coulomb integral.
    nodes, weights = GaussletBases._radial_gauss_legendre(192)
    u, wu = (nodes.+1)./2, weights./2
    for a in (5.,1450.)
        f = r.*exp.(-a.*r)
        d = (1 .- a.*r).*exp.(-a.*r)
        actual = [dot(w,f.^2),dot(w,d.^2)/2,-5dot(w,f.^2 ./ r),dot(w,f.^2 ./ r.^2)]
        exact = [1/(4a^3),1/(8a),-5/(4a^2),1/(2a)]
        @test actual ≈ exact rtol=1e-10 atol=0.0
        for L in (0,6,132)
            oracle = 4a*dot(wu,u.^(L+1)./(1 .+ u).^3)
            kernel = GaussletBases._radial_panel_kernel_matrix(reshape(f,:,1),r,w,rule,L)
            @test only(kernel) ≈ oracle rtol=1e-9 atol=0.0
        end
    end
    @test_throws ArgumentError radial_quadrature(rb;quadrature_rmax=1.,rmax=1.)
    @test_throws ArgumentError radial_quadrature(rb;refine=0)
    # Independent uniform full-support panels, forming physical functions first.
    references = Matrix{Float64}[]
    edges = range(0.,GaussletBases._radial_quadrature_tail_bound(rb);length=65)
    for q in (64,96)
        eigenrule = eigen(SymTridiagonal(zeros(q),[k/sqrt(4k*k-1) for k in 1:q-1]))
        nodes, weights = eigenrule.values, 2 .* eigenrule.vectors[1,:].^2
        points = reduce(vcat,[(a+b)/2 .+ (b-a)/2 .* nodes for (a,b) in zip(edges[1:end-1],edges[2:end])])
        measure = reduce(vcat,[(b-a)/2 .* weights for (a,b) in zip(edges[1:end-1],edges[2:end])])
        values = GaussletBases._basis_values_matrix(rb,points)
        push!(references,values' * ((measure ./ points.^2) .* values))
    end
    @test maximum(abs,references[1]-references[2]) <= 1e-7
    @test all(abs.(centrifugal_matrix(rb,grid;l=1)-references[2]) .<= 2e-11 .* abs.(references[2]) .+ 5e-7)
end

@testset "Radial primitive operator contraction" begin
    rb, grid = _quick_radial_operator_fixture()
    P = primitive_set(rb)

    overlap_mu = overlap_matrix(P, grid)
    kinetic_mu = kinetic_matrix(P, grid)
    nuclear_mu = nuclear_matrix(P, grid; Z = 2.0)
    # Primitive inverse-square contraction is only a finite-grid diagnostic.
    h = 12/512
    finite_grid = RadialQuadratureGrid(h .* ((1:512) .- 0.5),fill(h,512);mapping=mapping(rb))
    centr2_mu = centrifugal_matrix(P, finite_grid; l = 2)

    overlap_b = contract_primitive_matrix(rb, overlap_mu)
    kinetic_b = contract_primitive_matrix(rb, kinetic_mu)
    nuclear_b = contract_primitive_matrix(rb, nuclear_mu)
    centr2_b = contract_primitive_matrix(rb, centr2_mu)

    @test all(isfinite, overlap_mu)
    @test all(isfinite, kinetic_mu)
    @test all(isfinite, nuclear_mu)
    @test all(isfinite, centr2_mu)

    @test overlap_mu ≈ transpose(overlap_mu) atol = 1.0e-12 rtol = 1.0e-12
    @test kinetic_mu ≈ transpose(kinetic_mu) atol = 1.0e-12 rtol = 1.0e-12
    @test nuclear_mu ≈ transpose(nuclear_mu) atol = 1.0e-12 rtol = 1.0e-12
    @test centr2_mu ≈ transpose(centr2_mu) atol = 1.0e-12 rtol = 1.0e-12

    @test norm(overlap_b - overlap_matrix(rb, grid), Inf) ≤ 1.0e-10
    @test norm(kinetic_b - kinetic_matrix(rb, grid), Inf) ≤ 1.0e-10
    @test norm(nuclear_b - nuclear_matrix(rb, grid; Z = 2.0), Inf) ≤ 1.0e-10
    @test norm(centr2_b - centrifugal_matrix(rb, finite_grid; l = 2), Inf) /
          norm(centrifugal_matrix(rb, finite_grid; l = 2), Inf) ≤ 1.0e-9
end

@testset "Radial Ylm solid-harmonic GTO bridge" begin
    rb, grid = _quick_radial_operator_fixture()
    points = quadrature_points(grid)

    exponents = [0.08, 0.25, 0.9, 2.5]
    l0_design = GaussletBases._radial_ylm_solid_harmonic_gto_design_matrix(points, 0, exponents)
    l0_target = l0_design * [1.2, -0.35, 0.08, 0.015]
    l0_fit = fit_radial_ylm_to_solid_harmonic_gto(grid, l0_target, exponents; l = 0, m = 0)
    l0_reconstructed = evaluate_radial_ylm_gto_fit(l0_fit, grid)

    @test l0_fit isa RadialYlmSolidHarmonicGTOFit
    @test l0_fit.radial_convention == :reduced_u_over_r
    @test l0_fit.diagnostics.cartesian_conversion_status == :deferred_solid_harmonic_to_cartesian
    @test l0_fit.diagnostics.radial_grid_size == length(points)
    @test l0_fit.diagnostics.exponent_count == length(exponents)
    @test l0_fit.diagnostics.effective_rank == length(exponents)
    @test l0_fit.diagnostics.relative_residual_norms[1] < 1.0e-10
    @test norm(l0_reconstructed[:, 1] - l0_target) / norm(l0_target) < 1.0e-10

    l1_design = GaussletBases._radial_ylm_solid_harmonic_gto_design_matrix(points, 1, exponents)
    l1_target = l1_design * [0.4, 0.3, -0.1, 0.02]
    l1_fit_mneg = fit_radial_ylm_to_solid_harmonic_gto(grid, l1_target, exponents; l = 1, m = -1)
    l1_fit_mpos = fit_radial_ylm_to_solid_harmonic_gto(grid, l1_target, exponents; l = 1, m = 1)
    @test l1_fit_mneg.diagnostics.l == 1
    @test l1_fit_mneg.diagnostics.m == -1
    @test l1_fit_mpos.diagnostics.m == 1
    @test l1_fit_mneg.coefficients ≈ l1_fit_mpos.coefficients atol = 1.0e-12 rtol = 1.0e-12
    @test l1_fit_mneg.diagnostics.relative_residual_norms ≈
          l1_fit_mpos.diagnostics.relative_residual_norms atol = 1.0e-12 rtol = 1.0e-12

    l2_design = GaussletBases._radial_ylm_solid_harmonic_gto_design_matrix(points, 2, exponents)
    l2_targets = hcat(
        l2_design * [0.2, -0.05, 0.03, 0.01],
        l2_design * [-0.1, 0.2, 0.04, -0.02],
    )
    l2_fit_m0 = fit_radial_ylm_to_solid_harmonic_gto(grid, l2_targets, exponents; l = 2, m = 0)
    l2_fit_m2 = fit_radial_ylm_to_solid_harmonic_gto(grid, l2_targets, exponents; l = 2, m = 2)
    @test l2_fit_m0.diagnostics.orbital_count == 2
    @test l2_fit_m0.coefficients ≈ l2_fit_m2.coefficients atol = 1.0e-12 rtol = 1.0e-12
    @test l2_fit_m0.diagnostics.metric_singular_values ≈
          l2_fit_m2.diagnostics.metric_singular_values atol = 1.0e-12 rtol = 1.0e-12

    poor_exponents = [8.0, 24.0]
    poor_fit = fit_radial_ylm_to_solid_harmonic_gto(grid, l0_target, poor_exponents; l = 0, m = 0)
    @test poor_fit.diagnostics.relative_residual_norms[1] > 1.0e-3
    @test poor_fit.diagnostics.relative_residual_norms[1] >
          l0_fit.diagnostics.relative_residual_norms[1] + 1.0e-3

    radial_coefficients = zeros(Float64, length(rb), 2)
    radial_coefficients[1, 1] = 1.0
    radial_coefficients[min(2, length(rb)), 2] = 1.0
    basis_fit = fit_radial_ylm_to_solid_harmonic_gto(
        rb,
        radial_coefficients,
        exponents;
        l = 0,
        m = 0,
        radial_grid = grid,
    )
    @test basis_fit.diagnostics.radial_basis_size == length(rb)
    @test basis_fit.diagnostics.orbital_count == 2
    @test all(isfinite, basis_fit.diagnostics.residual_norms)

    @test_throws ArgumentError fit_radial_ylm_to_solid_harmonic_gto(grid, l0_target, exponents; l = 1, m = 2)
    @test_throws ArgumentError fit_radial_ylm_to_solid_harmonic_gto(grid, l0_target, [-1.0]; l = 0, m = 0)
end

@testset "Radial Ylm Cartesian GTO adapter" begin
    function synthetic_fit(l, m, exponents, coefficient_columns)
        coefficients_matrix =
            coefficient_columns isa AbstractVector ?
            reshape(Float64.(coefficient_columns), :, 1) :
            Matrix{Float64}(coefficient_columns)
        return RadialYlmSolidHarmonicGTOFit(
            :reduced_u_over_r,
            l,
            m,
            Float64.(exponents),
            coefficients_matrix,
            (; radial_convention = :reduced_u_over_r, l, m),
        )
    end

    function normalized_direction(direction)
        values = Float64.(collect(direction))
        values ./= norm(values)
        return values
    end

    function unnormalized_r2_supplement(beta)
        orbitals = CartesianGaussianShellOrbitalRepresentation3D[
            CartesianGaussianShellOrbitalRepresentation3D(
                "r2_x2",
                (2, 0, 0),
                (0.0, 0.0, 0.0),
                [beta],
                [1.0],
                :axiswise_normalized_cartesian_gaussian,
            ),
            CartesianGaussianShellOrbitalRepresentation3D(
                "r2_y2",
                (0, 2, 0),
                (0.0, 0.0, 0.0),
                [beta],
                [1.0],
                :axiswise_normalized_cartesian_gaussian,
            ),
            CartesianGaussianShellOrbitalRepresentation3D(
                "r2_z2",
                (0, 0, 2),
                (0.0, 0.0, 0.0),
                [beta],
                [1.0],
                :axiswise_normalized_cartesian_gaussian,
            ),
        ]
        supplement = CartesianGaussianShellSupplementRepresentation3D(
            :test_r2_probe,
            orbitals,
            (; source = :radial_adapter_test),
        )
        coefficients = [
            inv(GaussletBases._radial_ylm_cartesian_primitive_prefactor(beta, orbital.angular_powers))
            for orbital in orbitals
        ]
        return supplement, coefficients
    end

    beta = 0.7
    s_adapter = radial_ylm_fit_cartesian_gto_adapter(synthetic_fit(0, 0, [beta], [1.0]))
    @test s_adapter isa RadialYlmCartesianGTOAdapter
    @test s_adapter.diagnostics.gto_overlap_matrix_compatible
    @test s_adapter.diagnostics.real_ylm_normalization == :included_in_cartesian_coefficient_map
    @test s_adapter.diagnostics.cartesian_primitive_normalization == :axiswise_normalized_cartesian_gaussian
    @test s_adapter.supplement isa CartesianGaussianShellSupplementRepresentation3D
    @test [orbital.angular_powers for orbital in s_adapter.supplement.orbitals] == [(0, 0, 0)]
    @test size(s_adapter.coefficient_map) == (1, 1)

    p_expectations = Dict(
        -1 => ((0, 1, 0), -1.0),
        0 => ((0, 0, 1), 1.0),
        1 => ((1, 0, 0), -1.0),
    )
    for m in -1:1
        adapter = radial_ylm_fit_cartesian_gto_adapter(synthetic_fit(1, m, [beta], [1.0]))
        expected_powers, expected_sign = p_expectations[m]
        @test [orbital.angular_powers for orbital in adapter.supplement.orbitals] == [expected_powers]
        @test sign(adapter.coefficient_map[1, 1]) == expected_sign
    end

    d_expected_powers = Dict(
        -2 => [(1, 1, 0)],
        -1 => [(0, 1, 1)],
        0 => [(2, 0, 0), (0, 2, 0), (0, 0, 2)],
        1 => [(1, 0, 1)],
        2 => [(2, 0, 0), (0, 2, 0)],
    )
    r2_supplement, r2_coefficients = unnormalized_r2_supplement(beta)
    for m in -2:2
        adapter = radial_ylm_fit_cartesian_gto_adapter(synthetic_fit(2, m, [beta], [1.0]))
        @test [orbital.angular_powers for orbital in adapter.supplement.orbitals] == d_expected_powers[m]
        overlap = GaussletBases._cartesian_supplement_cross_overlap(
            adapter.supplement,
            r2_supplement,
        )
        r2_projection = dot(adapter.coefficient_map[:, 1], overlap * r2_coefficients)
        @test abs(r2_projection) < 1.0e-12
    end

    directions = (
        normalized_direction((1.0, 2.0, 3.0)),
        normalized_direction((-2.0, 0.5, 1.5)),
        normalized_direction((0.25, -1.0, 0.75)),
    )
    radii = (0.6, 1.4)
    for l in 0:2, m in -l:l
        channel = YlmChannel(l, m)
        terms = GaussletBases._radial_ylm_real_solid_harmonic_terms(channel)
        for direction in directions, radius in radii
            point_vector = radius .* direction
            point = (point_vector[1], point_vector[2], point_vector[3])
            polynomial_value = GaussletBases._radial_ylm_polynomial_value(terms, point)
            expected_value =
                radius^l * GaussletBases._real_spherical_harmonic(channel, direction)
            @test polynomial_value ≈ expected_value atol = 1.0e-12 rtol = 1.0e-12
        end
    end

    exponents = [0.25, 1.1]
    fit = synthetic_fit(1, 0, exponents, [0.8, -0.2])
    adapter = radial_ylm_fit_cartesian_gto_adapter(fit)
    basis = build_basis(MappedUniformBasisSpec(:G10;
        count = 5,
        mapping = fit_asinh_mapping_for_strength(s = 0.5, npoints = 5, xmax = 4.0),
        reference_spacing = 1.0,
    ))
    overlap = gto_overlap_matrix(basis, adapter.supplement)
    projected_overlap = overlap * adapter.coefficient_map
    @test size(overlap) == (length(basis)^3, length(adapter.supplement.orbitals))
    @test size(projected_overlap) == (length(basis)^3, 1)
    @test all(isfinite, projected_overlap)

    @test_throws ArgumentError radial_ylm_fit_cartesian_gto_adapter(synthetic_fit(3, 0, [beta], [1.0]))
end

@testset "Radial Ylm Cartesian projection diagnostics" begin
    function projection_synthetic_fit(l, m, exponents, coefficient_columns)
        coefficients_matrix =
            coefficient_columns isa AbstractVector ?
            reshape(Float64.(coefficient_columns), :, 1) :
            Matrix{Float64}(coefficient_columns)
        column_count = size(coefficients_matrix, 2)
        return RadialYlmSolidHarmonicGTOFit(
            :reduced_u_over_r,
            l,
            m,
            Float64.(exponents),
            coefficients_matrix,
            (
                radial_convention = :reduced_u_over_r,
                l = l,
                m = m,
                residual_norms = fill(1.0e-5, column_count),
                relative_residual_norms = fill(2.0e-5, column_count),
            ),
        )
    end

    basis = build_basis(MappedUniformBasisSpec(:G10;
        count = 5,
        mapping = fit_asinh_mapping_for_strength(s = 0.5, npoints = 5, xmax = 4.0),
        reference_spacing = 1.0,
    ))

    s_adapter = radial_ylm_fit_cartesian_gto_adapter(
        projection_synthetic_fit(0, 0, [0.4], [0.75]),
    )
    p_adapter = radial_ylm_fit_cartesian_gto_adapter(
        projection_synthetic_fit(1, 0, [0.25, 1.1], [0.8, -0.2]),
    )

    result = project_radial_ylm_gto_adapter_to_cartesian(basis, p_adapter)
    direct = gto_overlap_matrix(basis, p_adapter.supplement) * p_adapter.coefficient_map
    @test result isa RadialYlmCartesianProjectionResult
    @test result.projected_overlap == result.cartesian_coefficients
    @test result.projected_overlap ≈ direct atol = 0.0 rtol = 0.0
    @test size(result.gto_overlap) == (length(basis)^3, length(p_adapter.supplement.orbitals))
    @test size(result.cartesian_coefficients) == (length(basis)^3, 1)
    @test all(isfinite, result.cartesian_coefficients)
    @test all(isfinite, result.diagnostics.source_norms)
    @test all(isfinite, result.diagnostics.projected_norms)
    @test all(isfinite, result.diagnostics.norm_losses)
    @test all(isfinite, result.diagnostics.relative_norm_losses)
    @test result.diagnostics.final_basis_policy == :assume_orthonormal_final_basis
    @test result.diagnostics.final_overlap_source == :not_available_assumed_identity
    @test result.diagnostics.self_overlap_use == :not_used
    @test result.diagnostics.projection_formula == :S_FG_times_coefficient_map
    @test result.diagnostics.fit_relative_residual_norms == [2.0e-5]
    @test result.diagnostics.projected_subspace_singular_values ==
          result.diagnostics.source_orthonormal_projected_singular_values
    @test length(result.diagnostics.raw_projected_overlap_singular_values) == 1
    @test length(result.diagnostics.source_orthonormal_projected_singular_values) == 1

    scaled_p_adapter = radial_ylm_fit_cartesian_gto_adapter(
        projection_synthetic_fit(1, 0, [0.25, 1.1], [8.0, -2.0]),
    )
    scaled_result = project_radial_ylm_gto_adapter_to_cartesian(basis, scaled_p_adapter)
    @test only(scaled_result.diagnostics.raw_projected_overlap_singular_values) ≈
          10.0 * only(result.diagnostics.raw_projected_overlap_singular_values) rtol = 1.0e-12
    @test only(scaled_result.diagnostics.source_orthonormal_projected_singular_values) ≈
          only(result.diagnostics.source_orthonormal_projected_singular_values) rtol = 1.0e-12
    @test only(scaled_result.diagnostics.projected_subspace_singular_values) ≈
          only(result.diagnostics.projected_subspace_singular_values) rtol = 1.0e-12

    multi_column_adapter = radial_ylm_fit_cartesian_gto_adapter(
        projection_synthetic_fit(
            1,
            0,
            [0.25, 1.1],
            [0.8 0.1; -0.2 0.3],
        ),
    )
    multi_result = project_radial_ylm_gto_adapter_to_cartesian(basis, multi_column_adapter)
    @test size(multi_result.cartesian_coefficients) == (length(basis)^3, 2)
    @test length(multi_result.diagnostics.source_norms) == 2
    @test length(multi_result.diagnostics.projected_norms) == 2
    @test length(multi_result.diagnostics.projected_subspace_singular_values) == 2
    @test length(multi_result.diagnostics.raw_projected_overlap_singular_values) == 2
    @test multi_result.diagnostics.source_gram_effective_rank == 2
    @test multi_result.diagnostics.fit_relative_residual_norms == [2.0e-5, 2.0e-5]

    combined_result = project_radial_ylm_gto_adapter_to_cartesian(
        basis,
        [s_adapter, p_adapter],
    )
    @test combined_result.diagnostics.adapter_count == 2
    @test size(combined_result.cartesian_coefficients) == (length(basis)^3, 2)
    @test length(combined_result.diagnostics.source_norms) == 2
    @test all(isfinite, combined_result.diagnostics.projected_subspace_singular_values)
    @test all(isfinite, combined_result.diagnostics.source_gram_singular_values)

    final_dimension = length(basis)^3
    overlap_3d_diagnostics = GaussletBases._radial_ylm_final_overlap_diagnostics(
        (overlap_3d = Matrix{Float64}(I, final_dimension, final_dimension),),
        final_dimension;
        diagnostic_final_overlap = nothing,
        final_overlap_tol = 1.0e-10,
        fail_on_bad_final_overlap = true,
    )
    @test overlap_3d_diagnostics.final_overlap_source == :working_overlap_3d_field
    @test overlap_3d_diagnostics.self_overlap_use ==
          :diagnostic_only_not_used_for_projection

    bad_overlap = Matrix{Float64}(I, final_dimension, final_dimension)
    bad_overlap[1, 1] = 1.25
    @test_throws ArgumentError project_radial_ylm_gto_adapter_to_cartesian(
        basis,
        p_adapter;
        diagnostic_final_overlap = bad_overlap,
        final_overlap_tol = 1.0e-10,
    )
    bad_diagnostic_result = project_radial_ylm_gto_adapter_to_cartesian(
        basis,
        p_adapter;
        diagnostic_final_overlap = bad_overlap,
        final_overlap_tol = 1.0e-10,
        fail_on_bad_final_overlap = false,
    )
    @test bad_diagnostic_result.diagnostics.final_overlap_source ==
          :explicit_diagnostic_final_overlap
    @test !bad_diagnostic_result.diagnostics.final_overlap_trustworthy
    @test bad_diagnostic_result.diagnostics.self_overlap_use ==
          :diagnostic_only_not_used_for_projection
end

@testset "Cartesian GTO supplement subspace projection diagnostics" begin
    function subspace_synthetic_fit(l, m, exponents, coefficient_columns)
        coefficients_matrix =
            coefficient_columns isa AbstractVector ?
            reshape(Float64.(coefficient_columns), :, 1) :
            Matrix{Float64}(coefficient_columns)
        return RadialYlmSolidHarmonicGTOFit(
            :reduced_u_over_r,
            l,
            m,
            Float64.(exponents),
            coefficients_matrix,
            (; radial_convention = :reduced_u_over_r, l, m),
        )
    end

    beta = 0.7
    d_adapter = radial_ylm_fit_cartesian_gto_adapter(
        subspace_synthetic_fit(2, 0, [beta], [1.0]),
    )
    d_supplement = d_adapter.supplement

    identity_result = project_cartesian_gto_to_supplement_subspace(
        d_supplement,
        d_supplement,
    )
    @test identity_result isa CartesianGTOSubspaceProjectionResult
    @test identity_result.subspace_coefficients ≈
          Matrix{Float64}(I, length(d_supplement.orbitals), length(d_supplement.orbitals)) atol = 1.0e-10
    @test maximum(identity_result.diagnostics.residual_norms) < 1.0e-7
    @test identity_result.diagnostics.source_kind == :cartesian_gto_supplement
    @test identity_result.diagnostics.source_column_kind == :default_source_columns
    @test all(identity_result.diagnostics.normalized_capture_singular_values .≈ 1.0)

    complete_result = project_cartesian_gto_to_supplement_subspace(
        d_adapter,
        d_supplement,
    )
    @test size(complete_result.subspace_coefficients) == (length(d_supplement.orbitals), 1)
    @test only(complete_result.diagnostics.residual_norms) < 1.0e-7
    @test only(complete_result.diagnostics.relative_residual_norms) < 1.0e-7
    @test only(complete_result.diagnostics.normalized_capture_singular_values) ≈ 1.0 atol = 1.0e-10
    @test complete_result.diagnostics.source_kind == :radial_ylm_cartesian_gto_adapter
    @test complete_result.diagnostics.source_labels == [orbital.label for orbital in d_supplement.orbitals]
    @test complete_result.diagnostics.subspace_labels == [orbital.label for orbital in d_supplement.orbitals]

    incomplete_supplement = CartesianGaussianShellSupplementRepresentation3D(
        :incomplete_d_probe,
        d_supplement.orbitals[1:2],
        (; source = :subspace_projection_test),
    )
    incomplete_result = project_cartesian_gto_to_supplement_subspace(
        d_adapter,
        incomplete_supplement,
    )
    @test only(incomplete_result.diagnostics.residual_norms) > 1.0e-6
    @test only(incomplete_result.diagnostics.relative_residual_norms) > 1.0e-6
    @test only(incomplete_result.diagnostics.normalized_capture_singular_values) < 1.0
    @test incomplete_result.diagnostics.subspace_labels ==
          [orbital.label for orbital in incomplete_supplement.orbitals]

    scaled_result = project_cartesian_gto_to_supplement_subspace(
        d_adapter,
        d_supplement;
        source_coefficients = 10.0 .* d_adapter.coefficient_map,
    )
    @test only(scaled_result.diagnostics.raw_subspace_coefficients_singular_values) ≈
          10.0 * only(complete_result.diagnostics.raw_subspace_coefficients_singular_values) rtol = 1.0e-12
    @test only(scaled_result.diagnostics.normalized_capture_singular_values) ≈
          only(complete_result.diagnostics.normalized_capture_singular_values) rtol = 1.0e-12

    @test complete_result.diagnostics.source_orbital_count == length(d_supplement.orbitals)
    @test complete_result.diagnostics.subspace_orbital_count == length(d_supplement.orbitals)
    @test complete_result.diagnostics.source_column_count == 1
    @test complete_result.diagnostics.source_metric_rank == length(d_supplement.orbitals)
    @test complete_result.diagnostics.subspace_metric_rank == length(d_supplement.orbitals)
end

@testset "Radial atomic operators" begin
    rb, grid, ops, _, _, _ = _quick_radial_atomic_fixture()

    @test ops isa RadialAtomicOperators
    @test ops.overlap ≈ overlap_matrix(rb, grid) atol = 1.0e-12 rtol = 1.0e-12
    @test ops.kinetic ≈ kinetic_matrix(rb, grid) atol = 1.0e-12 rtol = 1.0e-12
    @test ops.nuclear ≈ nuclear_matrix(rb, grid; Z = 2.0) atol = 1.0e-12 rtol = 1.0e-12
    @test centrifugal(ops, 2) ≈ centrifugal_matrix(rb, grid; l = 2) atol = 1.0e-12 rtol = 1.0e-12
    @test multipole(ops, 1) ≈ multipole_matrix(rb, grid; L = 1) atol = 1.0e-12 rtol = 1.0e-12
    @test size(multipole(ops, 4)) == (length(rb), length(rb))
    @test multipole(ops, 5) == multipole_matrix(rb, grid; L = 5)
end
