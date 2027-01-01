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

@testset "The last radial function at rmax: beyond it, or as in the paper before it" begin
    settings = (; rmax = 10.0, mapping = AsinhMapping(c = 0.05, s = 0.2), tails = 6, odd_even_kmax = 6, xgaussian_count = 2)
    beyond = build_basis(RadialBasisSpec(:G10; settings...))
    before = build_basis(RadialBasisSpec(:G10; settings..., rmax_count_policy = :legacy_strict_trim))
    @test (length(beyond), length(before)) == (31, 30)
    @test maximum(centers(before)) < 10 < maximum(centers(beyond))
    @test maximum(reference_centers(beyond)) ≈ maximum(reference_centers(before)) + 1.0 atol = 1.0e-10 rtol = 1.0e-10
    # The paper's count also leaves out a function that lies exactly at rmax.
    at_rmax(rmax_count_policy) = build_basis(RadialBasisSpec(:G10; rmax = 6.0, mapping = IdentityMapping(), odd_even_kmax = 0, xgaussian_count = 0, rmax_count_policy))
    @test length.(at_rmax.((:ceil_reference, :legacy_strict_trim))) == (6, 5)
end

@testset "Named paper-parity radial prototype" begin
    @test radial_boundary_prototype_names() == [:paper_parity_g10_k6_x2]
    @test isfile(joinpath(_PROJECT_ROOT, "data", "radial", "paper_parity_g10_k6_x2.jld2"))
    @test_throws ArgumentError radial_boundary_prototype(:bogus_named_prototype)

    prototype = radial_boundary_prototype()
    @test prototype.name == :paper_parity_g10_k6_x2
    # A change in the arrays of a basis must not reach the stored functions.
    @test !Base.mightalias(stencil_matrix(build_basis(prototype)), prototype.runtime_coefficients)
    @test !Base.mightalias(reference_centers(build_basis(prototype)), prototype.reference_centers)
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
    even_grid = RadialQuadratureGrid(GaussletBases._make_erf_grid(; h = 0.001, rmax = 80.0)...)
    analytic_diag = basis_diagnostics(analytic_basis, even_grid)
    @test reference_centers(analytic_basis) ≈ prototype.reference_centers atol = 1.0e-12 rtol = 1.0e-12
    @test analytic_diag.overlap_error ≈
          prototype.diagnostics.evaluation_overlap_identity_error atol = 1.0e-12 rtol = 1.0e-8
    @test analytic_diag.D ≈ prototype.diagnostics.D atol = 1.0e-12 rtol = 1.0e-8

    # The same functions from the usual construction in Float64, with the same grid in u.
    usual(mapping) = build_basis(basis_spec(build_basis(prototype; mapping)); grid_h = 0.001, refine_grid_h = false)
    numerical_basis = usual(IdentityMapping())
    @test maximum(abs.(reference_centers(analytic_basis) .- reference_centers(numerical_basis))) <
          5.0e-10
    points = Float64[0.01 * i for i in 0:1000]
    analytic_sample = _basis_sample_matrix(analytic_basis, points)
    numerical_sample = _basis_sample_matrix(numerical_basis, points)
    @test maximum(abs.(analytic_sample .- numerical_sample)) < 5.0e-9
    @test norm(analytic_sample .- numerical_sample) / sqrt(length(analytic_sample)) < 1.0e-9

    paper_map = AsinhMapping(c = 0.2 / (2 * 10.0), s = 0.2)
    analytic_mapped = build_basis(prototype; mapping = paper_map)
    numerical_mapped = usual(paper_map)
    # Steps of 0.001 bohr miss the narrower of the two Gaussians at this nucleus, which is 0.0002 bohr wide.
    coarse = RadialQuadratureGrid(GaussletBases._make_erf_grid(; h = 0.001, rmax = 80.0, sigma = 3.0, s0 = 6.5)...; mapping = paper_map)
    @test_throws "overlaps of the inner radial functions are wrong" atomic_operators(analytic_mapped, coarse; Z = 10.0, lmax = 2)
    paper_grid = radial_quadrature(analytic_mapped)
    analytic_ops = atomic_operators(analytic_mapped, paper_grid; Z = 10.0, lmax = 2)
    numerical_ops = atomic_operators(numerical_mapped, paper_grid; Z = 10.0, lmax = 2)
    @test analytic_ops.overlap ≈ I atol = 1.0e-12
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
    # Stored functions whose Gaussians the row cannot continue.
    for primitive in (HalfLineGaussian(center = 0.51, width = 1 / 3), Gaussian(center = 0.0, width = 1 / 3))
        broken = deepcopy(prototype)
        broken.runtime_primitives[findfirst(f -> center(f) >= 0.0, broken.runtime_primitives)] = primitive
        @test_throws ArgumentError build_basis(broken; rmax = 28.0)
    end
    mktempdir() do directory
        path = joinpath(directory, "stored.jld2")
        for (field, wrong) in ("mode_drop_count" => 1, "retained_dimension" => 33)
            cp(joinpath(_PROJECT_ROOT, "data", "radial", "paper_parity_g10_k6_x2.jld2"), path; force = true)
            jldopen(path, "r+") do file
                delete!(file, "diagnostics/$field")
                file["diagnostics/$field"] = wrong
            end
            @test_throws ArgumentError GaussletBases._load_radial_boundary_prototype(path)
        end
    end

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
    @test basis_tails6.build_umax > basis_tails4.build_umax
    @test abs(GaussletBases._radial_quadrature_umax(basis_tails6) - GaussletBases._radial_quadrature_umax(basis_tails4)) < 1.0e-9
    @test abs(GaussletBases._radial_quadrature_tail_bound(basis_tails6) - GaussletBases._radial_quadrature_tail_bound(basis_tails4)) < 1.0e-7
end

@testset "Interval-sampled radial setup layer" begin
    family = GaussletFamily(:G10)
    spacing = 1.0
    js = -2:2
    xgaussians = recommended_xgaussians(2)
    xgrid, weights = GaussletBases._make_erf_grid(; h = 0.05, rmax = 6.0)
    functions = [[Gausslet(family; center = j * spacing, spacing) for j in js]; xgaussians]
    dense = [f(x) for x in xgrid, f in functions]

    samples, ranges = GaussletBases._sample_seeds(family, js, spacing, xgaussians, xgrid)
    @test samples ≈ dense atol = 1.0e-12 rtol = 1.0e-12
    for w in (weights, xgrid .* weights)
        @test GaussletBases._gram_matrix(samples, ranges, w) ≈ dense' * (w .* dense) atol = 1.0e-12 rtol = 1.0e-12
    end
end

@testset "Quadrature notification" begin
    spec = RadialBasisSpec(:G10;count=9,mapping=AsinhMapping(c=.15,s=.15))
    basis = @test_logs min_level=Logging.Warn build_basis(spec)
    @test stencil_matrix(basis) == stencil_matrix(build_basis(spec;grid_h=.00125,refine_grid_h=false))
    @test GaussletBases._overlap_deviation(GaussletBases._build_radial_coefficients(spec;grid_h=.00125)) <= 1e-6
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
    @test length(points) == length(weights)
    @test all(>(0.0), weights)
    @test issorted(points)
    @test uofx(mapping(rb), points[end]) >= maximum(reference_centers(rb))
    # The numbers of the diagnostics, from sums over the grid
    diagnostics = basis_diagnostics(rb, grid)
    chi = evaluate_basis(rb, points)
    overlap = chi' * (weights .* chi)
    @test diagnostics.overlap_error ≈ norm(overlap - I, Inf) rtol = 1.0e-6
    means = vec(sum(weights .* points .* chi; dims = 1) ./ sum(weights .* chi; dims = 1))
    @test diagnostics.moment_centers ≈ means rtol = 1.0e-10
    @test moment_center(rb[2], grid) ≈ means[2] rtol = 1.0e-10
    @test diagnostics.center_mismatches ≈ centers(rb) - means atol = 1.0e-10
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

    for matrix in (overlap, kinetic, nuclear, centr2, multipole0, multipole1)
        @test matrix ≈ matrix' atol = 1.0e-12 rtol = 1.0e-12
    end
    @test norm(overlap - I, Inf) ≤ 2.0e-3
    @test centr0 ≈ zeros(length(rb), length(rb)) atol = 1.0e-12
    @test centrifugal_matrix(rb, RadialQuadratureGrid([0.5], [Inf]); l = 0) == zeros(length(rb), length(rb))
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
    risky_points = exp.(range(log(1.0e-6), log(1.0e6), length = 401))
    risky_weights = fill((risky_points[end] - risky_points[1]) / (length(risky_points) - 1), length(risky_points))
    risky_values = hcat(
        exp.(-risky_points ./ 10.0),
        sqrt.(risky_points) .* exp.(-risky_points ./ 20.0),
    )

    stable_risky =
        GaussletBases._integral_diagonal_kernel_matrix(risky_values, risky_points, risky_weights, 120)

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

    # Points of one's own are allowed if they do the integrals. Equal steps do not.
    own = RadialQuadratureGrid(quadrature_points(grid), quadrature_weights(grid))
    @test atomic_operators(rb, own; Z = 2.0).kinetic == ops.kinetic
    steps = collect(0.05:0.05:10.0)
    @test_throws "Take the grid of `radial_quadrature(basis)`" atomic_operators(rb, RadialQuadratureGrid(steps, fill(0.05, length(steps))); Z = 2.0)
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

    for (of_gaussians, of_basis) in ((overlap_mu, overlap_matrix(rb, grid)), (kinetic_mu, kinetic_matrix(rb, grid)), (nuclear_mu, nuclear_matrix(rb, grid; Z = 2.0)))
        @test of_gaussians ≈ of_gaussians' atol = 1.0e-12 rtol = 1.0e-12
        @test norm(contract_primitive_matrix(rb, of_gaussians) - of_basis, Inf) ≤ 1.0e-10
    end
    centr2 = centrifugal_matrix(rb, finite_grid; l = 2)
    @test norm(contract_primitive_matrix(rb, centr2_mu) - centr2, Inf) ≤ 1.0e-9 * norm(centr2, Inf)
end

@testset "A radial function as a sum of Gaussians" begin
    rb, grid = _quick_radial_operator_fixture()
    r = quadrature_points(grid)
    exponents = [0.08, 0.25, 0.9, 2.5]
    gaussians(l, exponents = exponents) = [x^(l + 1) * exp(-a * x^2) for x in r, a in exponents]
    # u(r) = sum_k c_k r^(l+1) exp(-a_k r^2). One or two functions, and the same result for every m.
    for (l, orders, c) in ((0, (0,), [1.2, -0.35, 0.08, 0.015]), (1, (-1, 1), [0.4, 0.3, -0.1, 0.02]), (2, (0, 2), [0.2 -0.1; -0.05 0.2; 0.03 0.04; 0.01 -0.02]))
        u = gaussians(l) * c
        fits = [fit_radial_ylm_to_solid_harmonic_gto(grid, u, exponents; l, m) for m in orders]
        overlaps = [(2sqrt(a * b) / (a + b))^(l + 3 / 2) for a in exponents, b in exponents]        # of normalized Gaussians up to r = Inf
        for (fit, m) in zip(fits, orders)
            @test norm(gaussians(l) * coefficients(fit) - u) < 1.0e-10 * norm(u)
            @test all(<(1.0e-10), fit.diagnostics.relative_residual_norms)
            @test coefficients(fit) ≈ coefficients(fits[1]) atol = 1.0e-12 rtol = 1.0e-12
            @test fit.diagnostics.metric_singular_values ≈ svdvals(overlaps) atol = 1.0e-7
            for name in (:metric_singular_values, :relative_residual_norms)
                @test getproperty(fit.diagnostics, name) ≈ getproperty(fits[1].diagnostics, name) atol = 1.0e-12 rtol = 1.0e-12
            end
            @test (fit.diagnostics.l, fit.diagnostics.m, fit.diagnostics.effective_rank) == (l, m, 4)
        end
    end
    # Two Gaussians that are too narrow do not fit, and the result says how badly.
    u = gaussians(0) * [1.2, -0.35, 0.08, 0.015]
    poor = fit_radial_ylm_to_solid_harmonic_gto(grid, u, [8.0, 24.0]; l = 0)
    left_over = sqrt.(quadrature_weights(grid)) .* (u - gaussians(0, [8.0, 24.0]) * poor.coefficients)
    @test only(poor.diagnostics.residual_norms) ≈ norm(left_over) rtol = 1.0e-8
    @test only(poor.diagnostics.relative_residual_norms) ≈ norm(left_over) / norm(sqrt.(quadrature_weights(grid)) .* u) rtol = 1.0e-8
    @test only(poor.diagnostics.relative_residual_norms) > 1.0e-3
    # The same from the coefficients in a radial basis
    chosen = Matrix(1.0I, length(rb), 2)
    from_basis = fit_radial_ylm_to_solid_harmonic_gto(rb, chosen, exponents; l = 0, m = 0, radial_grid = grid)
    @test from_basis.coefficients ≈ fit_radial_ylm_to_solid_harmonic_gto(grid, evaluate_basis(rb, r)[:, 1:2], exponents; l = 0).coefficients rtol = 1.0e-8
    @test_throws ArgumentError fit_radial_ylm_to_solid_harmonic_gto(grid, u, exponents; l = 1, m = 2)
    @test_throws ArgumentError fit_radial_ylm_to_solid_harmonic_gto(grid, u, [-1.0]; l = 0, m = 0)
    @test_throws ArgumentError fit_radial_ylm_to_solid_harmonic_gto(grid, u, exponents; l = 1, m = typemin(Int8))
    @test_throws ArgumentError fit_radial_ylm_to_solid_harmonic_gto(grid, u, [big"1e400"]; l = 0)
    # Values for another grid, and coefficients for another number of radial functions.
    @test_throws ArgumentError fit_radial_ylm_to_solid_harmonic_gto(grid, u[1:end-1], exponents; l = 0)
    @test_throws ArgumentError fit_radial_ylm_to_solid_harmonic_gto(rb, chosen[1:end-1, :], exponents; l = 0, radial_grid = grid)
end

@testset "A fit with very narrow Gaussians is the best one" begin
    # The 3d orbital of one electron around chromium, as exp(-Zr/3) r³, in the d functions of cc-pV5Z.
    Z, l = 24, 2
    grid = radial_quadrature(build_basis(RadialBasisSpec(:G10; rmax = 30.0, mapping = AsinhMapping(c = 0.1 / Z, s = 0.2))))
    r, w = quadrature_points(grid), quadrature_weights(grid)
    u = r .^ 3 .* exp.(-Z .* r ./ 3)
    u ./= sqrt(sum(w .* u .^ 2))
    set = legacy_atomic_gaussian_supplement("Cr", "cc-pV5Z"; lmax = l)
    exponents = unique(reduce(vcat, [shell.exponents for shell in set.shells if shell.l == l]))
    fit = fit_radial_ylm_to_solid_harmonic_gto(grid, u, exponents; l)
    columns = sqrt.(w) .* [x^(l + 1) * exp(-a * x^2) for x in r, a in exponents]
    norms = norm.(eachcol(columns))
    best = norm(sqrt.(w) .* u - (columns ./ norms') * ((columns ./ norms') \ (sqrt.(w) .* u)))
    @test best < 1.0e-3 && only(fit.diagnostics.relative_residual_norms) < 1.01 * best
end

# sum_k c_k r^l exp(-a_k r^2) Y_lm, one function for each column of c
_gaussians_times_harmonic(l, m, exponents, c; diagnostics...) =
    GaussletBases.RadialYlmSolidHarmonicGTOFit(:reduced_u_over_r, l, m, exponents, reshape(c, length(exponents), :), (; diagnostics...))

@testset "Gaussians times harmonics as Cartesian Gaussians" begin
    # Their values at some points. Each Cartesian Gaussian x^i y^j z^k exp(-a r^2) is normalized.
    norm_1d(a, k) = (2a / pi)^(1 / 4) * (4a)^(k / 2) / sqrt(prod(1:2:2k-1))
    value_at(f, x) = prod(f.coefficients[1] * norm_1d(only(f.exponents), k) * t^k * exp(-only(f.exponents) * t^2) for (t, k) in zip(x, f.angular_powers))
    exponents, c = [0.25, 1.1], [0.8, -0.2]
    for l in 0:2, m in -l:l
        adapter = radial_ylm_fit_cartesian_gto_adapter(_gaussians_times_harmonic(l, m, exponents, c))
        for x in ((0.2, 0.4, 0.5), (-1.1, 0.3, 0.8), (0.3, -1.2, 0.7))
            r = norm(x)
            value = sum(value_at(f, x) * only(w) for (f, w) in zip(adapter.supplement.orbitals, eachrow(adapter.coefficient_map)))
            @test value ≈ r^l * real_spherical_harmonic(l, m, x) * sum(c .* exp.(-exponents .* r^2)) atol = 1.0e-12 rtol = 1.0e-12
        end
    end
    @test_throws ArgumentError radial_ylm_fit_cartesian_gto_adapter(_gaussians_times_harmonic(3, 0, [0.7], [1.0]))
end

@testset "Gaussians times harmonics in a Cartesian basis" begin
    basis = build_basis(MappedUniformBasisSpec(:G10; count = 5, mapping = fit_asinh_mapping_for_strength(s = 0.5, npoints = 5, xmax = 4.0), reference_spacing = 1.0))
    errors = (; residual_norms = [1.0e-5], relative_residual_norms = [2.0e-5])
    s, p, larger, two = radial_ylm_fit_cartesian_gto_adapter.((_gaussians_times_harmonic(0, 0, [0.4], [0.75]), _gaussians_times_harmonic(1, 0, [0.25, 1.1], [0.8, -0.2]; errors...),
        _gaussians_times_harmonic(1, 0, [0.25, 1.1], [8.0, -2.0]), _gaussians_times_harmonic(1, 0, [0.25, 1.1], [0.8 0.1; -0.2 0.3])))
    project(adapter; options...) = project_radial_ylm_gto_adapter_to_cartesian(basis, adapter; options...)
    result = project(p)
    @test result.cartesian_coefficients == result.projected_overlap == gto_overlap_matrix(basis, p.supplement) * p.coefficient_map
    @test (result.diagnostics.fit_residual_norms, result.diagnostics.fit_relative_residual_norms) == Tuple(errors)
    @test project([s, p]).cartesian_coefficients ≈ [project(s).cartesian_coefficients result.cartesian_coefficients] atol = 1.0e-14
    # How much of the functions the basis holds does not depend on their size or on the mixture of several. The other norms do.
    exact_norm = sqrt(3 / 8 * sqrt(pi) * sum(a * b / (x + y)^2.5 for (a, x) in ((0.8, 0.25), (-0.2, 1.1)), (b, y) in ((0.8, 0.25), (-0.2, 1.1))))
    for (factor, d) in ((1, result.diagnostics), (10, project(larger).diagnostics))
        whole, kept = factor * exact_norm, factor * norm(result.cartesian_coefficients)
        for (found, expected) in ((d.source_norms, whole), (d.projected_norms, kept), (d.raw_projected_overlap_singular_values, kept),
                (d.norm_losses, whole - kept), (d.relative_norm_losses, 1 - kept / whole), (d.projected_subspace_singular_values, kept / whole),
                (d.source_orthonormal_projected_singular_values, kept / whole))
            @test only(found) ≈ expected rtol = 1.0e-12
        end
    end
    both = project(two)
    mixed = both.diagnostics
    @test mixed.raw_projected_overlap_singular_values ≈ svdvals(both.cartesian_coefficients) rtol = 1.0e-12
    between = [3 / 8 * sqrt(pi) / (x + y)^2.5 for x in (0.25, 1.1), y in (0.25, 1.1)]
    @test mixed.source_gram_singular_values ≈ reverse(svdvals([0.8 -0.2; 0.1 0.3] * between * [0.8 0.1; -0.2 0.3])) rtol = 1.0e-12
    @test length(mixed.projected_subspace_singular_values) == mixed.source_gram_effective_rank == 2
    @test all(0 .< mixed.projected_subspace_singular_values .<= 1 + 1.0e-8)
    # A basis that is not orthonormal is refused, unless the caller only wants to hear of it.
    bad = Matrix(1.0I, length(basis)^3, length(basis)^3)
    bad[1, 1] = 1.25
    @test_throws ArgumentError project(p; diagnostic_final_overlap = bad)
    @test_throws ArgumentError project(p; diagnostic_final_overlap = bad, final_overlap_tol = 0.2)
    @test project(p; diagnostic_final_overlap = bad, final_overlap_tol = 0.3).diagnostics.final_overlap_trustworthy
    @test !project(p; diagnostic_final_overlap = bad, fail_on_bad_final_overlap = false).diagnostics.final_overlap_trustworthy
    @test_throws DimensionMismatch project(p; diagnostic_final_overlap = bad[1:end-1, 1:end-1])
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
