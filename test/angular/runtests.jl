@testset "Vendored angular sphere-point access" begin
    orders = sphere_point_set_orders()

    @test first(orders) == 10
    @test last(orders) == 580
    @test length(orders) == 122
    @test issorted(orders)
    @test 15 in orders
    @test 32 in orders
    @test 51 in orders
    @test 100 in orders
    @test 580 in orders
    @test_throws ArgumentError sphere_point_set(9)
    @test_throws ArgumentError sphere_point_set(101)

    set10 = sphere_point_set(10)
    set15_full = sphere_point_set(15)
    set100 = sphere_point_set(100)
    set580 = sphere_point_set(580)

    set15, set32, set51 = set15_full, sphere_point_set(32), sphere_point_set(51)
    for set in (set10, set15, set32, set51, set100, set580)
        @test set isa SpherePointSet
        @test set.cardinality == set.order
        @test size(set.coordinates) == (set.cardinality, 3)
        @test all(isfinite, set.coordinates)
        @test set.nn_ratio >= 1.0
        @test set.provenance.source_tag == "optimized_sphere_points_full_vendor"
        @test set.provenance.source_project == "GaussletModules/Radial"
        @test occursin("SpherePoints.jld2", set.provenance.source_artifact)
        @test occursin("xyzsets", set.provenance.source_note)

        norms = sqrt.(sum(abs2, set.coordinates; dims = 2))
        @test maximum(abs.(norms .- 1.0)) < 1.0e-12
    end

    @test set15.nn_ratio ≈ 1.1233641689852316 atol = 0.0 rtol = 1.0e-14
    @test set32.nn_ratio ≈ 1.0000000159730313 atol = 0.0 rtol = 1.0e-14
    @test set51.nn_ratio ≈ 1.0802896662822246 atol = 0.0 rtol = 1.0e-14
    # The first 15-point table must still agree with the full collection.
    expected15 = [
        0.5449408412377406 -0.022962554521322145 0.838160008972606
        -0.28984207679209356 -0.4565171130055759 0.8411799427315777
        -0.24792181410000072 0.48320710440842063 0.839669975849199
        0.4183181658282536 -0.8024824917114274 0.425478275161852
        -0.902852608087424 0.04096316212925796 0.42799437778796656
        0.48817115233091307 0.7634081000240248 0.42296217188965834
        -0.5380954112138001 -0.8428793497451874 0.0027803244021646053
        -0.4609070247134726 0.887448429245201 -4.878506625422915e-15
        0.9990024359088738 -0.04456907946497281 -0.002780324402159609
        -0.9052770817184317 0.039703985528413796 -0.4229621718883611
        0.4857466811253835 0.7621489187530621 -0.42799437778925725
        0.41589368946687383 -0.8037416726952347 -0.425478275161844
        -0.252706446717119 0.48072214786194595 -0.8396699758492054
        0.5401562070684833 -0.025447512874800692 -0.8411799427315636
        -0.294626711780132 -0.4590020697825372 -0.8381600089726149
    ]
    @test set15.coordinates ≈ expected15 atol = 0.0 rtol = 1.0e-14
    @test all(isapprox(set15.coordinates[i, :], expected15[i, :]; atol = 0.0, rtol = 1.0e-14) for i in 1:15)     # each point by itself, too
    @test set15.coordinates[1, :] ≈ [0.5449408412377406, -0.022962554521322145, 0.838160008972606] atol = 0.0 rtol = 1.0e-14
    @test set32.coordinates[1, :] ≈ [0.40002938831494556, -0.0010525966270966628, 0.9165017078678638] atol = 0.0 rtol = 1.0e-14
end

@testset "Shell-local injected angular basis" begin
    shell15 = _shell_local_injected_angular_fixture(15)
    shell32 = _shell_local_injected_angular_fixture(32)
    shell51 = _shell_local_injected_angular_fixture(51)

    @test shell15 isa ShellLocalInjectedAngularBasis
    @test shell32 isa ShellLocalInjectedAngularBasis
    @test shell51 isa ShellLocalInjectedAngularBasis

    @test shell15.l_inject == 1
    @test shell32.l_inject == 3
    @test shell51.l_inject == 4

    for shell in (shell15, shell32, shell51)
        diagnostics = shell_local_injected_angular_diagnostics(shell)
        expected_kinetic = Diagonal(diagnostics.expected_injected_kinetic_eigenvalues)

        @test shell.prototype_count == shell.point_set.order
        @test shell.final_count == shell.prototype_count
        @test shell.injected_count == (shell.l_inject + 1)^2
        @test shell.whitened_complement_count ≥ shell.final_count - shell.injected_count
        @test size(shell.prototype_overlap) == (shell.prototype_count, shell.prototype_count)
        @test size(shell.final_overlap) == (shell.final_count, shell.final_count)
        @test size(shell.final_kinetic) == (shell.final_count, shell.final_count)
        @test size(shell.injected_overlap) == (shell.injected_count, shell.final_count)
        @test sum(shell.shell_weights) ≈ 4 * pi atol = 1.0e-12 rtol = 1.0e-12
        @test minimum(shell.theta_nn) > 0.0
        @test minimum(shell.kappa) > 0.0
        @test diagnostics.overlap_error ≤ 1.0e-10
        @test diagnostics.injected_exactness_error ≤ 1.0e-10
        @test diagnostics.injected_kinetic_error ≤ 1.0e-9
        @test norm(shell.injected_kinetic - expected_kinetic, Inf) ≤ 1.0e-9
        @test issorted(diagnostics.expected_injected_kinetic_eigenvalues)
        @test sort(diagnostics.injected_kinetic_eigenvalues) ≈
              diagnostics.expected_injected_kinetic_eigenvalues atol = 1.0e-9 rtol = 1.0e-9
    end
end

@testset "Normalized high-L real harmonics and shell moments" begin
    # Independent raw polynomial recurrence and exact factorials, not the normalized kernel.
    function reference_harmonic(l, m, direction)
        # sin θ from x and y, because 1 - z² has lost its digits near the z axis.
        x, y, z = BigFloat.(direction) ./ norm(BigFloat.(direction))
        phi, mm = atan(y, x), abs(m)
        p0 = (-1)^mm * prod((BigFloat(2k - 1) for k in 1:mm); init = BigFloat(1)) * hypot(x, y)^mm
        p = p0
        if l > mm
            p1 = z * (2mm + 1) * p0
            for ell in (mm + 2):l
                p0, p1 = p1, ((2ell - 1) * z * p1 - (ell + mm - 1) * p0) / (ell - mm)
            end
            p = p1
        end
        p *= sqrt(BigFloat(2l + 1) / (4 * BigFloat(pi)) *
                  BigFloat(factorial(big(l - mm))) / BigFloat(factorial(big(l + mm))))
        return Float64(m == 0 ? p : sqrt(BigFloat(2)) * p * (m > 0 ? cos(mm * phi) : sin(mm * phi)))
    end
    setprecision(BigFloat, 256) do
        directions = [normalize([0.4, -0.7, 0.59]), [cos(0.3), sin(0.3), 0.0],
                      normalize([1e-7, 2e-7, 1.0]), normalize([1e-7, 2e-7, -1.0]),
                      [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]
        for l in (0, 1, 2, 87, 88, 89, 151, 256), direction in directions
            reference = [reference_harmonic(l, m, direction) for m in -l:l]
            actual = [GaussletBases._real_spherical_harmonic(YlmChannel(l, m), direction) for m in -l:l]
            @test maximum(abs, actual - reference) <= 1e-12 * max(1.0, maximum(abs, reference))
            @test abs(sum(abs2, actual) / ((2l + 1) / (4pi)) - 1) <= 1e-12
        end
        x, y, z = directions[1]
        formulas = ([ -sqrt(3 / (4pi)) * y, sqrt(3 / (4pi)) * z, -sqrt(3 / (4pi)) * x ],
                    [sqrt(15 / (4pi)) * x * y, -sqrt(15 / (4pi)) * y * z,
                     sqrt(5 / (16pi)) * (3z^2 - 1), -sqrt(15 / (4pi)) * x * z,
                     sqrt(15 / (16pi)) * (x^2 - y^2)])
        for l in 1:2
            actual = [GaussletBases._real_spherical_harmonic(YlmChannel(l, m), directions[1]) for m in -l:l]
            @test actual ≈ formulas[l] atol = 1e-12 rtol = 0
        end
        shell = _shell_local_injected_angular_fixture(15)
        for l in (2, 87, 88, 89)
            channels = YlmChannelSet(l, [YlmChannel(l, m) for m in -l:l])
            raw_reference = [4pi * GaussletBases._scaled_spherical_besseli(l, shell.kappa[j]) *
                             reference_harmonic(l, m, view(shell.point_set.coordinates, j, :))
                             for m in -l:l, j in 1:shell.prototype_count]
            raw = GaussletBases._ylm_prototype_overlap(shell.point_set.coordinates, shell.kappa, channels)
            reference = raw_reference * shell.prototype_coefficients
            if l <= shell.l_inject
                reference .+= shell.ylm_coefficients[GaussletBases._ylm_rows_for_l(shell.injected_channels, l), :]
            end
            moments = GaussletBases._shell_local_ylm_moment_block(shell, l)
            moment_scale = abs.(raw_reference) * abs.(shell.prototype_coefficients)
            for row in axes(raw, 1)
                @test maximum(abs, raw[row, :] - raw_reference[row, :]) <= 1e-12 * maximum(abs, raw_reference[row, :])
                @test maximum(abs, moments[row, :] - reference[row, :]) <= 1e-12 * max(maximum(abs, reference[row, :]), maximum(moment_scale[row, :]))
            end
        end
        @test_throws ArgumentError GaussletBases._ylm_prototype_overlap([0.0 0.0 NaN], [1.0], ylm_channels(1))
    end
end

@testset "Points that cannot carry the harmonics, or are given roughly" begin
    # Rings at the zeros of a polynomial in z: that harmonic vanishes at all points, and the functions would not be orthonormal.
    ring(z, n) = reduce(vcat, [[sqrt(1 - z^2) * cospi(2k / n) sqrt(1 - z^2) * sinpi(2k / n) z] for k in 1:n])
    @test_throws "cannot tell the harmonics up to l = 2 apart" shell_local_angular_profile(SpherePointSet([ring(-1 / sqrt(3), 9); ring(1 / sqrt(3), 9)]))
    @test_throws "cannot tell the harmonics up to l = 6 apart" shell_local_angular_profile(sphere_point_set(50); l_inject = 6)
    @test shell_local_angular_profile(sphere_point_set(50)).basis.final_overlap ≈ I atol = 1.0e-10
    rough = SpherePointSet(Float32.(sphere_point_set(50).coordinates))
    @test all(row -> abs(norm(row) - 1) < 1.0e-15, eachrow(rough.coordinates))

    # Next to the z axis Y_11 is −√(3/4π) x, and Y_10 is √(3/4π) z everywhere.
    for x in (1.0e-3, 1.0e-6, 1.0e-9)
        @test real_spherical_harmonic(1, 1, (x, 0.0, 1.0)) ≈ -sqrt(3 / 4pi) * x / hypot(x, 1) rtol = 1.0e-12
        @test real_spherical_harmonic(1, 1, (x, 0.0, -1.0)) ≈ -sqrt(3 / 4pi) * x / hypot(x, 1) rtol = 1.0e-12
        @test real_spherical_harmonic(1, 0, (1.0, 0.0, x)) ≈ sqrt(3 / 4pi) * x / hypot(x, 1) rtol = 1.0e-12         # close to the equator
    end

    # The kinetic energy between two functions at almost opposite points, against higher precision.
    function kinetic(k, c)
        k, c = big(k), big(c)
        r = sqrt(2k^2 * (1 + c))
        z0, z1 = sinh(r) / r, (cosh(r) - sinh(r) / r) / r^2
        return 2pi * exp(-2k) * k^2 * (c * (z0 - z1) - (k + k * c)^2 * (z0 - 3z1) / r^2)
    end
    for angle in (1.0e-6, 1.0e-4, 1.0e-2, 0.03, 0.1)
        points = [0.0 0.0 1.0; sin(angle) 0.0 -cos(angle)]
        c = setprecision(() -> -cos(big(angle)), 256)
        @test GaussletBases._prototype_kinetic(points, [2.5, 2.5], 1, 2) ≈ Float64(setprecision(() -> kinetic(2.5, c), 256)) rtol = 1.0e-10
    end
end

@testset "Shell-local angular profiles" begin
    profile15 = _shell_local_angular_profile_fixture(15)
    profile15_again = shell_local_angular_profile(15)
    profile15_uncached =
        GaussletBases._build_shell_local_angular_profile(sphere_point_set(15), GaussletBases._shell_local_profile_key(sphere_point_set(15)))
    profile32 = _shell_local_angular_profile_fixture(32)
    overlap15_32 = _shell_local_angular_profile_overlap_fixture(15, 32)
    overlap15_32_again = adjacent_shell_local_angular_profile_overlap(profile15, profile32)

    @test profile15 isa ShellLocalAngularProfile
    @test profile15.key.order == 15
    @test profile15.key.point_set_source_tag == sphere_point_set(15).provenance.source_tag
    @test profile15.key.gauge_version == :v1_seed_order_dominant_positive
    @test profile15 === profile15_again
    @test build_shell_local_injected_angular_basis(15) === profile15.basis
    @test profile15.profile_id == profile15_uncached.profile_id
    @test profile15.labels == profile15_uncached.labels
    @test profile15.block_kinds == profile15_uncached.block_kinds
    @test profile15.diagnostics.grand_coefficients_checksum ==
          profile15_uncached.diagnostics.grand_coefficients_checksum

    expected_exact_labels = [
        "exact_l$(channel.l)_m$(channel.m)" for channel in profile15.basis.injected_channels.channel_data
    ]
    @test profile15.exact_labels == expected_exact_labels
    @test profile15.labels[1:profile15.basis.injected_count] == expected_exact_labels
    @test profile15.mixed_labels == ["mixed_$(i)" for i in 1:(profile15.basis.final_count - profile15.basis.injected_count)]
    @test profile15.block_kinds ==
          vcat(fill(:exact, profile15.basis.injected_count), fill(:mixed, profile15.basis.final_count - profile15.basis.injected_count))
    @test all(diag(profile15.basis.injected_overlap[:, 1:profile15.basis.injected_count]) .> 0.0)

    mixed_offset = profile15.basis.injected_count
    mixed_metadata = profile15.gauge_metadata
    @test mixed_metadata.mixed_orientation_strategy == :seed_order
    @test length(mixed_metadata.mixed_dominant_grand_indices) == profile15.basis.final_count - profile15.basis.injected_count
    @test length(mixed_metadata.mixed_signs) == profile15.basis.final_count - profile15.basis.injected_count
    for j in 1:(profile15.basis.final_count - profile15.basis.injected_count)
        idx = mixed_metadata.mixed_dominant_grand_indices[j]
        @test profile15.basis.grand_coefficients[idx, mixed_offset + j] > 0.0
    end

    @test overlap15_32 isa GaussletBases.ShellLocalAngularProfileOverlap
    @test overlap15_32 === overlap15_32_again
    @test size(overlap15_32.overlap) == (profile15.basis.final_count, profile32.basis.final_count)
    @test overlap15_32.source_labels == profile15.labels
    @test overlap15_32.target_labels == profile32.labels
    @test overlap15_32.source_exact_count == profile15.basis.injected_count
    @test overlap15_32.target_exact_count == profile32.basis.injected_count
    @test overlap15_32.shell_independent
    @test overlap15_32.diagnostics.min_singular_value > 1.0e-8
    @test isfinite(overlap15_32.diagnostics.exact_block_inf_norm)
    # A call that could name the gauge would put these functions into the table under the name of the aligned ones.
    @test_throws MethodError shell_local_angular_profile(15; gauge_version = :other)
end

@testset "Atomic shell-local angular assembly" begin
    assembly = _atomic_shell_local_angular_fixture()
    scheduled_orders = assign_atomic_angular_shell_orders(
        [0.05, 0.5, 1.2, 3.0, 8.0];
        ord_min = 15,
        ord_max = 51,
        r_lo = 0.2,
        r_hi = 4.5,
        w_lo = 0.2,
        w_hi = 0.7,
    )
    scheduled_orders_full = assign_atomic_angular_shell_orders(
        [0.05, 0.5, 1.2, 3.0, 8.0];
        ord_min = 24,
        ord_max = 58,
        r_lo = 0.2,
        r_hi = 4.5,
        w_lo = 0.2,
        w_hi = 0.7,
    )

    @test assembly isa AtomicShellLocalInjectedAngularAssembly
    @test assembly.shell_orders == [15, 32, 51, 32]
    @test assembly.shell_dimensions == [15, 32, 51, 32]
    @test assembly.shell_offsets == [1, 16, 48, 99]
    @test assembly.shell_exact_lmax == [1, 3, 4, 3]
    @test assembly.profiles[1] === shell_local_angular_profile(15)
    @test assembly.profiles[2] === shell_local_angular_profile(32)
    @test assembly.profiles[2] === assembly.profiles[4]
    @test assembly.shells[2] === assembly.profiles[2].basis
    @test assembly.shells[2] === assembly.shells[4]
    @test size(assembly.overlap) == (130, 130)
    @test size(assembly.kinetic) == (130, 130)
    @test length(assembly.shells) == 4
    for (a, shell) in enumerate(assembly.shells)
        d = shell_local_injected_angular_diagnostics(shell)
        @test d.overlap_error ≤ 1.0e-10
        @test d.injected_exactness_error ≤ 1.0e-10
        @test d.injected_kinetic_error ≤ 1.0e-9
        ia = assembly.shell_offsets[a] .+ (0:assembly.shell_dimensions[a]-1)
        @test opnorm(assembly.overlap[ia, ia] - I, Inf) ≤ 1.0e-10
        expected = Diagonal([GaussletBases._kinetic_eigenvalue(c) for c in shell.injected_channels])
        @test opnorm(shell.injected_kinetic - expected, Inf) ≤ 1.0e-9
        for blocks in (assembly.overlap_blocks, assembly.kinetic_blocks), b in a:length(assembly.shells)
            @test opnorm(blocks[a, b] - transpose(blocks[b, a]), Inf) ≤ 1.0e-10
        end
        @test assembly.shell_interaction_lcap[a] ≥ assembly.shell_interaction_lexpand[a] ≥ assembly.shell_exact_lmax[a]
    end
    @test 2 * maximum(assembly.shell_interaction_lexpand) ≥ 2 * maximum(assembly.shell_exact_lmax)
    @test maximum(assembly.shell_interaction_tail) ≤ 1.0e-6

    @test scheduled_orders[1] == 15
    @test scheduled_orders[end] == 15
    @test all(order in sphere_point_set_orders() for order in scheduled_orders)
    @test any(order ∉ (15, 32, 51) for order in scheduled_orders)
    @test maximum(scheduled_orders) ≥ 32
    @test all(order in sphere_point_set_orders() for order in scheduled_orders_full)
    @test any(order ∉ (15, 32, 51) for order in scheduled_orders_full)
    own(available_orders) = assign_atomic_angular_shell_orders([0.1, 1.0, 9.0]; ord_min = 10, ord_max = 20, available_orders)
    @test own(Int32[20, 10]) == [10, 20, 10]
    @test_throws ArgumentError own(Int[])
    # Radii that are not numbered from 1
    from_two = view([0.0, 0.1, 1.0], Base.IdentityUnitRange(2:3))
    @test assign_atomic_angular_shell_orders(from_two; ord_min = 10, ord_max = 20) == [10, 20]
    @test build_atomic_shell_local_angular_assembly(from_two; shell_orders = [10, 15]).shell_radii == [0.1, 1.0]
end

@testset "Estimated angular correlation allocation" begin
    GB = GaussletBases
    weights = [zeros(2, 2), [2.0 3.0; 3.0 5.0]]
    @test GB._angular_correlation_score(weights, [1, 2]) == 8.0
    @test GB._angular_correlation_score(weights, [1, 1]) == 13.0
    @test GB._angular_correlation_keeps(weights, 1, 14.0) == [1, 1]
    @test GB._angular_correlation_keeps(weights, 1, 10.0) == [1, 2]
    @test GB._angular_correlation_keeps(weights, 2, 100.0) == [2, 2]
    @test GB._angular_correlation_keeps([zeros(13, 13), zeros(13, 13)], 1, 1.0) == [fill(1, 12); 2]
    for inverse_r2 in (zeros(1, 1), fill(1e-10, 1, 1), fill(-1.0, 1, 1))
        w = GB._angular_correlation_weights(zeros(1, 1), inverse_r2, [zeros(1, 1), ones(1, 1)])
        @test only(only(w)) == Inf
        @test GB._angular_correlation_keeps([zeros(1, 1), only(w)], 1, 1e100) == [2]
    end
    @test only(only(GB._angular_correlation_weights(fill(-2.0, 1, 1), ones(1, 1),
                                                   [ones(1, 1), fill(2.0, 1, 1)]))) ≈ 4.0
    _, _, ops, _, _, _ = _quick_radial_atomic_fixture()
    assign(; kwargs...) = assign_atomic_angular_shell_orders(ops; kwargs...)
    for cutoff in (0.0, -1.0, Inf, NaN, true)
        @test_throws ArgumentError assign(ord_max=18, estimated_energy_cutoff=cutoff)
    end
    for order in (9, 18.0, 101, 460, true)
        @test_throws ArgumentError assign(ord_max=order, estimated_energy_cutoff=1e-10)
    end
    for l in (0, 3, true, 1.5)
        @test_throws ArgumentError assign(ord_max=18, estimated_energy_cutoff=1e-10, required_l=l)
    end
    replace_ops(; radii=ops.shell_centers_r, overlap=ops.overlap, centrifugal_data=ops.centrifugal_data,
                multipoles=ops.multipole_data, samples=ops.multipole_samples) = RadialAtomicOperators(
        overlap, ops.kinetic, ops.nuclear, centrifugal_data, multipoles, radii,
        ops.source_manifest, ops.approximation, samples)
    for radii in (Float64[], collect(1.0:41.0), reverse(ops.shell_centers_r),
                  fill(NaN, length(ops.shell_centers_r)), fill(0.0, length(ops.shell_centers_r)))
        @test_throws ArgumentError assign_atomic_angular_shell_orders(replace_ops(; radii);
            ord_max=18, estimated_energy_cutoff=1e-10)
    end
    for bad in (replace_ops(overlap=zeros(1,1)), replace_ops(overlap=fill(NaN,size(ops.overlap))),
                replace_ops(centrifugal_data=Matrix{Float64}[]), replace_ops(samples=nothing))
        @test_throws ArgumentError assign_atomic_angular_shell_orders(bad; ord_max=18, estimated_energy_cutoff=1e-10)
    end
    orders = assign(ord_max=18, estimated_energy_cutoff=1e100)
    floor_orders = assign(ord_max=18, estimated_energy_cutoff=1e100, required_l=2)
    @test orders isa Vector{Int}
    @test orders == [i <= 12 ? 10 : 18 for i in eachindex(orders)]
    @test floor_orders == fill(18, length(orders))
    @test assign(ord_max=18, estimated_energy_cutoff=1e-300) == floor_orders
    @test assign(ord_max=100, estimated_energy_cutoff=1e-300) == fill(100, length(orders))
    default = build_atomic_injected_angular_one_body_benchmark(ops; ord_min=10, ord_max=10)
    constant = build_atomic_injected_angular_one_body_benchmark(ops; shell_orders=fill(10, length(orders)))
    @test default.angular_assembly.shell_orders == constant.angular_assembly.shell_orders
    @test default.hamiltonian == constant.hamiltonian
    for counts in (orders, floor_orders)
        b = build_atomic_injected_angular_one_body_benchmark(ops; shell_orders=counts)
        projected = b.exact_transform * b.hamiltonian * transpose(b.exact_transform)
        nchannels = length(b.exact_channels)
        low = [nchannels*(a-1)+c for a in eachindex(orders) for c in 1:4]
        @test projected[low,low] ≈ constant.exact_hamiltonian atol=1e-10 rtol=1e-10
        @test b.exact_overlap[low,low] ≈ constant.exact_overlap atol=1e-12 rtol=1e-12
    end
end

@testset "Atomic injected angular one-body benchmark" begin
    benchmark = _atomic_injected_angular_one_body_benchmark_fixture()
    diagnostics = atomic_injected_angular_one_body_diagnostics(benchmark)
    _, _, radial_ops, _, _, _ = _quick_radial_atomic_fixture()
    exact_atom = atomic_one_body_operators(radial_ops; lmax = diagnostics.exact_common_lmax)
    exact_benchmark_spectrum =
        GaussletBases._generalized_spectrum(benchmark.exact_hamiltonian, benchmark.exact_overlap)
    exact_atom_spectrum =
        GaussletBases._generalized_spectrum(exact_atom.hamiltonian, exact_atom.overlap)

    @test benchmark isa AtomicInjectedAngularOneBodyBenchmark
    @test benchmark.angular_assembly isa AtomicShellLocalInjectedAngularAssembly
    @test benchmark.angular_assembly.shell_radii == radial_ops.shell_centers_r
    @test benchmark.exact_common_lmax ≥ 1
    @test length(benchmark.exact_channels) == (benchmark.exact_common_lmax + 1)^2
    @test size(benchmark.overlap) == size(benchmark.hamiltonian)
    @test size(benchmark.overlap, 1) == sum(benchmark.angular_assembly.shell_dimensions)
    @test size(benchmark.exact_overlap) == size(exact_atom.overlap)
    @test size(benchmark.exact_hamiltonian) == size(exact_atom.hamiltonian)
    @test exact_benchmark_spectrum ≈ exact_atom_spectrum atol = 1.0e-10 rtol = 1.0e-10

    @test diagnostics.overlap_symmetry_error ≤ 1.0e-10
    @test diagnostics.hamiltonian_symmetry_error ≤ 1.0e-10
    @test diagnostics.min_overlap_eigenvalue > 1.0e-6
    @test diagnostics.projected_exact_overlap_error ≤ 1.0e-9
    @test diagnostics.projected_exact_hamiltonian_error ≤ 1.0e-8
    @test diagnostics.projected_exact_low_eigenvalue_count == 4
    @test diagnostics.projected_exact_low_eigenvalue_error ≤ 1.0e-8
    @test diagnostics.benchmark_ground_state_error ≤ 1.0e-8
    @test diagnostics.benchmark_ground_state_energy ≈ diagnostics.exact_ground_state_energy atol = 1.0e-8 rtol = 1.0e-8
end

@testset "Atomic injected angular Cartesian moments" begin
    rb, grid, radial_ops, benchmark, bundle, bundle_reconstructed =
        _paper_style_angular_cartesian_moments_fixture(15; Z = 2.0, lmax = 2)

    @test bundle isa AtomicInjectedAngularCartesianMomentBundle
    @test bundle.radial_operators === radial_ops
    @test bundle.angular_assembly === benchmark.angular_assembly
    @test bundle.shell_ranges == benchmark.shell_ranges
    @test bundle.S ≈ benchmark.overlap atol = 1.0e-12 rtol = 1.0e-12
    @test bundle.radial_moment_source == :explicit_basis_and_grid
    @test bundle_reconstructed.radial_moment_source == :retained_quadrature_samples
    @test bundle_reconstructed.S ≈ bundle.S atol = 0.0 rtol = 0.0
    @test bundle_reconstructed.X ≈ bundle.X atol = 1.0e-10 rtol = 1.0e-10
    @test bundle_reconstructed.Y ≈ bundle.Y atol = 1.0e-10 rtol = 1.0e-10
    @test bundle_reconstructed.Z ≈ bundle.Z atol = 1.0e-10 rtol = 1.0e-10
    @test bundle_reconstructed.X2 ≈ bundle.X2 atol = 1.0e-10 rtol = 1.0e-10
    @test bundle_reconstructed.Y2 ≈ bundle.Y2 atol = 1.0e-10 rtol = 1.0e-10
    @test bundle_reconstructed.Z2 ≈ bundle.Z2 atol = 1.0e-10 rtol = 1.0e-10
    @test bundle_reconstructed.R2 ≈ bundle.R2 atol = 1.0e-10 rtol = 1.0e-10

    for matrix in (bundle.S, bundle.X, bundle.Y, bundle.Z, bundle.X2, bundle.Y2, bundle.Z2, bundle.R2)
        @test all(isfinite, matrix)
        @test opnorm(matrix - transpose(matrix), Inf) ≤ 1.0e-8
    end

    @test opnorm(bundle.X, Inf) > 1.0e-8
    @test opnorm(bundle.Y, Inf) > 1.0e-8
    @test opnorm(bundle.Z, Inf) > 1.0e-8
    @test opnorm(bundle.X2, Inf) > 1.0e-8
    @test opnorm(bundle.Y2, Inf) > 1.0e-8
    @test opnorm(bundle.Z2, Inf) > 1.0e-8
    @test bundle.R2 ≈ bundle.X2 + bundle.Y2 + bundle.Z2 atol = 1.0e-8 rtol = 1.0e-8

    s_exact = build_atomic_injected_angular_one_body_benchmark(
        radial_ops;
        shell_orders = fill(10, length(radial_ops.shell_centers_r)),
        l_inject = 0,
    )
    s_bundle = build_atomic_injected_angular_cartesian_moments(
        s_exact;
        radial_basis = rb,
        radial_grid = grid,
    )
    exact_transform = s_exact.exact_transform
    projected_X = exact_transform * s_bundle.X * transpose(exact_transform)
    projected_Y = exact_transform * s_bundle.Y * transpose(exact_transform)
    projected_Z = exact_transform * s_bundle.Z * transpose(exact_transform)
    projected_X2 = exact_transform * s_bundle.X2 * transpose(exact_transform)
    projected_Y2 = exact_transform * s_bundle.Y2 * transpose(exact_transform)
    projected_Z2 = exact_transform * s_bundle.Z2 * transpose(exact_transform)
    projected_R2 = exact_transform * s_bundle.R2 * transpose(exact_transform)

    @test s_exact.exact_common_lmax == 0
    @test projected_X ≈ zeros(size(projected_X)) atol = 1.0e-10 rtol = 0.0
    @test projected_Y ≈ zeros(size(projected_Y)) atol = 1.0e-10 rtol = 0.0
    @test projected_Z ≈ zeros(size(projected_Z)) atol = 1.0e-10 rtol = 0.0
    @test projected_X2 ≈ projected_Y2 atol = 1.0e-9 rtol = 1.0e-9
    @test projected_Y2 ≈ projected_Z2 atol = 1.0e-9 rtol = 1.0e-9
    @test projected_R2 ≈ projected_X2 + projected_Y2 + projected_Z2 atol = 1.0e-9 rtol = 1.0e-9
end

@testset "Atomic injected angular HF-style benchmark" begin
    benchmark = _atomic_injected_angular_hf_style_benchmark_fixture()
    full, exact = benchmark.scf_result, benchmark.exact_scf_result

    @test benchmark isa GaussletBases.AtomicInjectedAngularHFStyleBenchmark
    @test benchmark.one_body isa AtomicInjectedAngularOneBodyBenchmark
    @test benchmark.exact_ida_reference isa AtomicIDAOperators
    @test size(benchmark.interaction) == size(benchmark.one_body.overlap)

    @test opnorm(benchmark.interaction - transpose(benchmark.interaction), Inf) ≤ 1.0e-10
    for solution in (full, exact)
        @test solution.converged
        @test last(solution.residuals) ≤ 1.0e-8
        @test solution.electron_count_error ≤ 1.0e-10
        @test isfinite(solution.energy)
    end
    @test abs(full.energy - exact.energy) ≤ 1.0e-8
    @test abs(full.orbital_energies[1] - exact.orbital_energies[1]) ≤ 1.0e-8

    # One step is too few, for the angular gausslets and for the reference. Both must say so.
    stopped = @test_logs (:warn,) (:warn,) build_atomic_injected_angular_hf_style_benchmark(
        benchmark.one_body.radial_operators, benchmark.one_body; maxiter = 1)
    @test !stopped.scf_result.converged && !stopped.exact_scf_result.converged
    # Six electrons fill the p shell only partly, so the comparison means nothing. That is a third warning.
    @test_logs (:warn,) (:warn,) (:warn,) build_atomic_injected_angular_hf_style_benchmark(
        benchmark.one_body.radial_operators, benchmark.one_body; nelec = 6, maxiter = 1)

    hfdmrg = _local_hfdmrg_module()
    if hfdmrg !== nothing
        payload = build_atomic_injected_angular_hfdmrg_payload(benchmark)
        @test payload isa AtomicInjectedAngularHFDMRGHFAdapter
        @test payload.route == :dense_density_density
        @test payload.solver_mode == :restricted_closed_shell
        @test payload.nup == 1
        @test payload.ndn == 1
        hfdmrg_result = run_atomic_injected_angular_hfdmrg_hf(
            payload;
            hfmod = hfdmrg,
            nblockcenter = 1,
            maxiter = 40,
            cutoff = 1.0e-10,
            scf_cutoff = 1.0e-11,
            verbose = false,
        )
        @test hfdmrg_result.route == payload.route
        @test hfdmrg_result.solver_mode == :restricted_closed_shell
        @test hfdmrg_result.nblockcenter == 1
        @test hfdmrg_result.blocksize == min(size(payload.hamiltonian, 1), 64)
        @test abs(full.energy - hfdmrg_result.energy) ≤ 1.0e-8
    end
end

@testset "Atomic injected angular HFDMRG-facing HF adapter" begin
    adapter = _atomic_injected_angular_hfdmrg_hf_adapter_fixture()
    diagnostics = atomic_injected_angular_hfdmrg_hf_adapter_diagnostics(adapter)
    benchmark = _atomic_injected_angular_hf_style_benchmark_fixture()
    from_benchmark = build_atomic_injected_angular_hfdmrg_hf_adapter(benchmark)
    payload_from_benchmark = build_atomic_injected_angular_hfdmrg_payload(benchmark)
    from_small_ed =
        build_atomic_injected_angular_hfdmrg_hf_adapter(_atomic_injected_angular_small_ed_benchmark_fixture())
    benchmark_diagnostics = atomic_injected_angular_hfdmrg_hf_adapter_diagnostics(from_benchmark)
    open_shell_seeds =
        GaussletBases.build_atomic_injected_angular_hfdmrg_hf_seeds(benchmark; nup = 2, ndn = 1)
    explicit_psiup0 = open_shell_seeds.psiup0[:, [2, 1]]
    explicit_psidn0 = open_shell_seeds.psidn0
    open_shell_adapter = build_atomic_injected_angular_hfdmrg_hf_adapter(
        benchmark;
        nup = 2,
        ndn = 1,
    )
    explicit_open_shell_adapter = build_atomic_injected_angular_hfdmrg_hf_adapter(
        benchmark;
        nup = 2,
        ndn = 1,
        psiup0 = explicit_psiup0,
        psidn0 = explicit_psidn0,
    )
    # The number of all electrons together with that of one spin, and three numbers that do not fit.
    _, _, radial_ops, _, _, _ = _quick_radial_atomic_fixture()
    spins(; keep...) = (a = build_atomic_injected_angular_hfdmrg_hf_adapter(radial_ops; keep...); (size(a.psiup0, 2), size(a.psidn0, 2)))
    @test [spins(nelec = 4, nup = 3), spins(nelec = 4, ndn = 1), spins(nup = 3), spins(nelec = 4, nup = 3, ndn = 1)] == fill((3, 1), 4)
    @test [spins(nelec = 3), spins()] == [(2, 1), (1, 1)]
    @test_throws "nelec = 4 does not fit 3 + 2" spins(nelec = 4, nup = 3, ndn = 2)
    @test_throws "for two electrons, but nelec = 4" build_atomic_injected_angular_small_ed_benchmark(radial_ops; nelec = 4)
    @test_throws "GiB of memory" build_atomic_injected_angular_small_ed_benchmark(radial_ops; memory_limit_gib = 0)
    mixed_seed_adapter = build_atomic_injected_angular_hfdmrg_hf_adapter(
        benchmark;
        nup = 2,
        ndn = 1,
        psiup0 = explicit_psiup0,
    )

    @test adapter isa AtomicInjectedAngularHFDMRGHFAdapter
    @test adapter.one_body isa AtomicInjectedAngularOneBodyBenchmark
    @test isnothing(adapter.hf_style)
    @test adapter.route == :dense_density_density
    @test size(adapter.hamiltonian) == size(adapter.interaction)
    @test size(adapter.hamiltonian, 1) == diagnostics.basis_dim
    @test size(adapter.psiup0) == (diagnostics.basis_dim, diagnostics.nup)
    @test size(adapter.psidn0) == (diagnostics.basis_dim, diagnostics.ndn)
    @test diagnostics.nup == 1
    @test diagnostics.ndn == 1
    @test diagnostics.solver_mode == :restricted_closed_shell
    @test diagnostics.overlap_identity_error ≤ 2.0e-6
    @test diagnostics.hamiltonian_symmetry_error ≤ 1.0e-8
    @test diagnostics.interaction_symmetry_error ≤ 1.0e-10
    @test diagnostics.psiup0_orthogonality_error ≤ 1.0e-12
    @test diagnostics.psidn0_orthogonality_error ≤ 1.0e-12
    @test diagnostics.psiup0_source == :default_one_body_orbitals
    @test diagnostics.psidn0_source == :default_one_body_orbitals
    @test !diagnostics.has_benchmark_reference
    @test ismissing(diagnostics.benchmark_full_energy)
    @test ismissing(diagnostics.benchmark_exact_energy)
    @test from_benchmark.hf_style === benchmark
    @test payload_from_benchmark.hf_style === benchmark
    @test benchmark_diagnostics.has_benchmark_reference
    @test benchmark_diagnostics.solver_mode == :restricted_closed_shell
    @test isfinite(benchmark_diagnostics.benchmark_full_energy)
    @test isfinite(benchmark_diagnostics.benchmark_exact_energy)
    @test benchmark_diagnostics.benchmark_full_converged && benchmark_diagnostics.benchmark_exact_converged
    @test from_benchmark.route == adapter.route
    @test from_benchmark.nup == adapter.nup
    @test from_benchmark.ndn == adapter.ndn
    @test from_benchmark.hamiltonian ≈ adapter.hamiltonian atol = 1.0e-12 rtol = 1.0e-12
    @test from_benchmark.interaction ≈ adapter.interaction atol = 1.0e-12 rtol = 1.0e-12
    @test from_benchmark.psiup0 ≈ adapter.psiup0 atol = 1.0e-12 rtol = 1.0e-12
    @test from_benchmark.psidn0 ≈ adapter.psidn0 atol = 1.0e-12 rtol = 1.0e-12
    @test payload_from_benchmark.route == from_benchmark.route
    @test payload_from_benchmark.solver_mode == from_benchmark.solver_mode
    @test payload_from_benchmark.hamiltonian ≈ from_benchmark.hamiltonian atol = 1.0e-12 rtol = 1.0e-12
    @test payload_from_benchmark.interaction ≈ from_benchmark.interaction atol = 1.0e-12 rtol = 1.0e-12
    @test payload_from_benchmark.psiup0 ≈ from_benchmark.psiup0 atol = 1.0e-12 rtol = 1.0e-12
    @test payload_from_benchmark.psidn0 ≈ from_benchmark.psidn0 atol = 1.0e-12 rtol = 1.0e-12
    @test from_small_ed.route == adapter.route
    @test from_small_ed.nup == adapter.nup
    @test from_small_ed.ndn == adapter.ndn
    @test from_small_ed.hamiltonian ≈ adapter.hamiltonian atol = 1.0e-12 rtol = 1.0e-12
    # The pinned small-ED fixture keeps the legacy cap (interaction_lmax = :stored).
    @test from_small_ed.interaction_lmax_plan.interaction_lmax_mode == :stored
    @test from_small_ed.interaction ≈ GaussletBases._assemble_atomic_injected_angular_interaction(
        adapter.one_body.radial_operators,
        adapter.one_body.angular_assembly;
        interaction_lmax = :stored,
    ) atol = 1.0e-12 rtol = 1.0e-12
    @test from_small_ed.psiup0 ≈ adapter.psiup0 atol = 1.0e-12 rtol = 1.0e-12
    @test from_small_ed.psidn0 ≈ adapter.psidn0 atol = 1.0e-12 rtol = 1.0e-12
    @test size(open_shell_seeds.psiup0) == (diagnostics.basis_dim, 2)
    @test size(open_shell_seeds.psidn0) == (diagnostics.basis_dim, 1)
    @test open_shell_adapter.nup == 2
    @test open_shell_adapter.ndn == 1
    @test open_shell_adapter.solver_mode == :unrestricted
    @test open_shell_adapter.psiup0_source == :default_one_body_orbitals
    @test open_shell_adapter.psidn0_source == :default_one_body_orbitals
    @test opnorm(transpose(open_shell_adapter.psiup0) * open_shell_adapter.psiup0 - Matrix{Float64}(I, 2, 2), Inf) ≤ 1.0e-12
    @test opnorm(transpose(open_shell_adapter.psidn0) * open_shell_adapter.psidn0 - Matrix{Float64}(I, 1, 1), Inf) ≤ 1.0e-12
    @test explicit_open_shell_adapter.solver_mode == :unrestricted
    @test explicit_open_shell_adapter.psiup0_source == :explicit_seed
    @test explicit_open_shell_adapter.psidn0_source == :explicit_seed
    @test explicit_open_shell_adapter.psiup0 ≈ explicit_psiup0 atol = 1.0e-12 rtol = 1.0e-12
    @test explicit_open_shell_adapter.psidn0 ≈ explicit_psidn0 atol = 1.0e-12 rtol = 1.0e-12
    @test mixed_seed_adapter.solver_mode == :unrestricted
    @test mixed_seed_adapter.psiup0_source == :explicit_seed
    @test mixed_seed_adapter.psidn0_source == :default_one_body_orbitals
    @test mixed_seed_adapter.psiup0 ≈ explicit_psiup0 atol = 1.0e-12 rtol = 1.0e-12
    @test mixed_seed_adapter.psidn0 ≈ open_shell_seeds.psidn0 atol = 1.0e-12 rtol = 1.0e-12
end

@testset "Angular He legacy-trim HF payload anchors" begin
    hfdmrg = _local_hfdmrg_module()
    if isnothing(hfdmrg)
        @test_skip "local HFDMRG checkout unavailable"
    else
    he_anchor_reference = -2.861679990485
    anchor_settings = (
        nblockcenter = 2,
        blocksize = 100,
        maxiter = 100,
        cutoff = 1.0e-8,
        scf_cutoff = 1.0e-9,
        verbose = false,
    )

    payload10 = _paper_style_angular_hfdmrg_payload_fixture(10)
    payload15 = _paper_style_angular_hfdmrg_payload_fixture(15)
    result10 = _solve_hfdmrg_from_payload_direct(payload10, hfdmrg; anchor_settings...)
    result15 = _solve_hfdmrg_from_payload_direct(payload15, hfdmrg; anchor_settings...)

    @test payload10.solver_mode == :restricted_closed_shell
    @test payload15.solver_mode == :restricted_closed_shell
    @test payload10.nup == 1
    @test payload10.ndn == 1
    @test payload15.nup == 1
    @test payload15.ndn == 1
    @test first(payload10.one_body.angular_assembly.shell_orders) == 10
    @test first(payload15.one_body.angular_assembly.shell_orders) == 15
    @test all(==(10), payload10.one_body.angular_assembly.shell_orders)
    @test all(==(15), payload15.one_body.angular_assembly.shell_orders)
    @test result10.energy ≈ he_anchor_reference atol = 5.0e-6 rtol = 1.0e-6
    @test result15.energy ≈ he_anchor_reference atol = 5.0e-6 rtol = 1.0e-6
    @test abs(result15.energy - he_anchor_reference) ≤ abs(result10.energy - he_anchor_reference)
    end
end

@testset "Angular Be legacy-trim one-body anchors" begin
    for order in (10, 15)
        benchmark = _paper_style_angular_one_body_benchmark_fixture(order)
        full_spectrum = sort(real(eigvals(Hermitian(benchmark.hamiltonian), Hermitian(benchmark.overlap))))
        exact_spectrum =
            sort(real(eigvals(Hermitian(benchmark.exact_hamiltonian), Hermitian(benchmark.exact_overlap))))
        low_count = 8
        closed_shell_noninteracting = 2.0 * (full_spectrum[1] + full_spectrum[2])
        one_s_like_count = count(<(-4.0), full_spectrum[1:10])

        @test benchmark.exact_common_lmax == 1
        @test benchmark.angular_assembly.shell_orders == fill(order, length(benchmark.angular_assembly.shell_orders))
        @test all(lcap ≥ benchmark.exact_common_lmax + 4 for lcap in benchmark.angular_assembly.shell_kinetic_lcap)
        @test one_s_like_count == 1
        @test full_spectrum[1] < -7.0
        @test full_spectrum[2] > -3.0
        @test closed_shell_noninteracting > -22.0
        @test closed_shell_noninteracting < -18.0
        @test full_spectrum[1:low_count] ≈ exact_spectrum[1:low_count] atol = 1.0e-8 rtol = 1.0e-8
    end
end

@testset "Angular Ne legacy-trim one-body discriminator" begin
    for order in (10, 15, 32)
        benchmark = _paper_style_angular_one_body_benchmark_fixture(order; Z = 10.0, lmax = 6)
        full_spectrum = sort(real(eigvals(Hermitian(benchmark.hamiltonian), Hermitian(benchmark.overlap))))
        exact_spectrum =
            sort(real(eigvals(Hermitian(benchmark.exact_hamiltonian), Hermitian(benchmark.exact_overlap))))
        low_count = 8
        nocc = 5
        closed_shell_noninteracting = 2.0 * sum(full_spectrum[1:nocc])
        exact_noninteracting = 2.0 * sum(exact_spectrum[1:nocc])
        one_s_like_count = count(<(-20.0), full_spectrum[1:nocc])

        @test benchmark.angular_assembly.shell_orders == fill(order, length(benchmark.angular_assembly.shell_orders))
        if order in (10, 15)
            @test benchmark.exact_common_lmax == 1
        else
            @test benchmark.exact_common_lmax ≥ 3
        end
        @test one_s_like_count == 1
        @test full_spectrum[1] < -40.0
        @test full_spectrum[2] > -20.0
        @test closed_shell_noninteracting > -201.0
        @test closed_shell_noninteracting < -199.0
        @test closed_shell_noninteracting ≈ exact_noninteracting atol = 1.0e-5 rtol = 1.0e-7
        @test full_spectrum[1:low_count] ≈ exact_spectrum[1:low_count] atol = 1.0e-6 rtol = 1.0e-8
    end
end

"""
The integrals R[a, b] = int int f_a(r) f_b(s) min(r,s)^L / max(r,s)^(L+1) dr ds / (w_a w_b) of a radial basis for each L in `orders`, where w
are the integrals of the functions. Gauss-Legendre panels follow the spacing of the basis, with shorter ones next to the nucleus for the
narrow Gaussians there. The inner integral runs from the start of a panel to r, so the kink at s = r is treated exactly.
"""
function _radial_integrals(basis, rmax, orders; points = 16)
    legendre = eigen(SymTridiagonal(zeros(points), [k / sqrt(4k^2 - 1) for k in 1:points-1]))
    x, w = legendre.values, 2 .* legendre.vectors[1, :] .^ 2
    lower = [(1 + xi) / 2 .* (1 .+ x) .- 1 for xi in x]                  # the points on the part of a panel below its i-th point
    lagrange(t, j) = prod((t - x[m]) / (x[j] - x[m]) for m in 1:points if m != j)
    from_panel = [[lagrange(t, j) for t in ts, j in 1:points] for ts in lower]
    edges = xofu.(Ref(mapping(basis)), [0; 2.0 .^ (-6:-1); 1:uofx(mapping(basis), rmax)+1])
    panels = [(a, b, (a + b) / 2 .+ (b - a) / 2 .* x) for (a, b) in zip(edges, edges[2:end])]
    functions = [basis[i] for i in 1:length(centers(basis))]
    values = [[value(f, t) for t in r, f in functions] for (a, b, r) in panels]
    integrals = sum((b - a) / 2 .* (w' * F) for ((a, b, r), F) in zip(panels, values))
    return map(orders) do L
        R, below = zeros(length(functions), length(functions)), zeros(1, length(functions))
        for ((a, b, r), F) in zip(panels, values)
            for i in 1:points
                s = (a + b) / 2 .+ (b - a) / 2 .* lower[i]
                inner = ((r[i] - a) / 2 .* w .* (s ./ r[i]) .^ L)' * (from_panel[i] * F) .+ below .* (a / r[i])^L
                R .+= ((b - a) / 2 * w[i] / r[i]) .* F[i, :] .* inner
            end
            below = below .* (a / b)^L .+ ((b - a) / 2 .* w .* (r ./ b) .^ L)' * F
        end
        (R .+ R') ./ (integrals .* integrals')                           # the part s > r is the transpose
    end
end

@testset "Angular interaction multipole cap follows the moment tables" begin
    benchmark = _paper_style_angular_one_body_benchmark_fixture(15; Z = 2.0, lmax = 2)
    radial_ops, assembly = benchmark.radial_operators, benchmark.angular_assembly
    lcap, stored = maximum(assembly.shell_interaction_lcap), length(radial_ops.multipole_data) - 1
    assemble(cap; ops = radial_ops) = GaussletBases._assemble_atomic_injected_angular_interaction(
        ops, assembly; interaction_lmax = cap)
    V_auto, plan = GaussletBases._assemble_atomic_injected_angular_interaction_with_plan(radial_ops, assembly)
    V_stored = assemble(:stored)
    @test stored == 4 && lcap > 2 * stored
    @test (plan.interaction_lmax, plan.interaction_lmax_required, plan.multipole_lmax_stored) == (lcap, lcap, stored)
    @test plan.interaction_lmax_mode == :auto && !plan.interaction_truncated
    @test maximum(abs, V_auto - V_stored) > 1.0e-4 * maximum(abs, V_auto)
    @test V_auto ≈ transpose(V_auto) atol = 1.0e-12 rtol = 1.0e-12
    # The same matrix from radial integrals that use neither the grid nor the kernel of the library.
    rb, grid, _ = _paper_style_angular_anchor_radial_fixture(; Z = 2.0, lmax = 2)
    radial = _radial_integrals(rb, maximum(quadrature_points(grid)), 0:lcap)
    oracle = zeros(size(V_auto))
    for L in 0:lcap, a in eachindex(benchmark.shell_ranges), b in eachindex(benchmark.shell_ranges)
        ma, mb = assembly.shell_interaction_moment_blocks[a], assembly.shell_interaction_moment_blocks[b]
        haskey(ma, L) && haskey(mb, L) || continue
        left = ma[L] ./ reshape(sqrt(4pi) .* vec(ma[0]), 1, :)
        right = mb[L] ./ reshape(sqrt(4pi) .* vec(mb[0]), 1, :)
        oracle[benchmark.shell_ranges[a], benchmark.shell_ranges[b]] .+= (4pi / (2L+1)) * radial[L+1][a,b] .* (left' * right)
    end
    @test maximum(abs, V_auto - oracle) <= 1.0e-12 * max(1.0, maximum(abs, oracle))
    full = atomic_operators(rb, grid; Z = 2.0, lmax = 2, multipole_lmax = lcap)
    @test assemble(:stored; ops = full) == V_auto
    @test assemble(stored) == V_stored
    @test assemble(lcap + 1) == V_auto
    @test assemble(big(typemax(Int)) + lcap) == V_auto
    deltas = [maximum(abs, assemble(L) - V_auto) / maximum(abs, V_auto) for L in (4,6,8,10)]
    @test issorted(deltas; rev = true)
    @test all(deltas[k+1] < 0.1 * deltas[k] for k in 1:3) && deltas[end] < 1.0e-8
    args = ntuple(i -> getfield(radial_ops, i), 8)
    for legacy in (RadialAtomicOperators(args...), typeof(radial_ops)(args...))
        @test_throws ArgumentError assemble(:auto; ops = legacy)
        @test assemble(:stored; ops = legacy) == V_stored
    end
    for cap in (:everything, -1, true, false)
        @test_throws ArgumentError assemble(cap)
    end
    payload = build_atomic_injected_angular_hfdmrg_payload(benchmark)
    diagnostics = atomic_injected_angular_hfdmrg_hf_adapter_diagnostics(payload)
    @test payload.interaction == V_auto
    @test diagnostics.interaction_lmax == lcap && diagnostics.interaction_lmax_required == lcap
    @test diagnostics.multipole_lmax_stored == stored && !diagnostics.interaction_truncated
    legacy_payload = build_atomic_injected_angular_hfdmrg_payload(benchmark; interaction_lmax = :stored)
    @test legacy_payload.interaction == V_stored
    @test atomic_injected_angular_hfdmrg_hf_adapter_diagnostics(legacy_payload).interaction_truncated
    hf_style = build_atomic_injected_angular_hf_style_benchmark(radial_ops, benchmark; nelec = 2)
    @test hf_style.interaction_lmax_plan.interaction_lmax == lcap
    @test build_atomic_injected_angular_hfdmrg_payload(hf_style).interaction_lmax_plan == plan
    for external in (V_stored, copy(hf_style.interaction))
        adapter = build_atomic_injected_angular_hfdmrg_payload(benchmark; interaction = external, hf_style)
        @test ismissing(adapter.interaction_lmax_plan.interaction_lmax)
        @test ismissing(adapter.interaction_lmax_plan.interaction_truncated)
        @test adapter.interaction_lmax_plan.interaction_lmax_mode == :external
        @test_throws ArgumentError build_atomic_injected_angular_hfdmrg_payload(
            benchmark; interaction = external, interaction_lmax = :auto)
    end
    # Same interaction but different one-body identity must not attest the external matrix.
    other = _paper_style_angular_one_body_benchmark_fixture(10; Z = 2.0, lmax = 2)
    @test ismissing(build_atomic_injected_angular_hfdmrg_payload(other;
        interaction = zeros(size(other.hamiltonian)), hf_style).interaction_lmax_plan.interaction_lmax)
end

@testset "Angular Ne legacy-trim interaction moment-span discriminator" begin
    for order in (10, 15)
        benchmark = _paper_style_angular_one_body_benchmark_fixture(order; Z = 10.0, lmax = 6)
        assembly = benchmark.angular_assembly
        bare_moment_lmax =
            maximum(maximum(keys(blocks)) for blocks in assembly.shell_moment_blocks)
        interaction_moment_lmax =
            maximum(maximum(keys(blocks)) for blocks in assembly.shell_interaction_moment_blocks)
        required_product_lmax = 2 * benchmark.exact_common_lmax
        current_interaction =
            GaussletBases._assemble_atomic_injected_angular_interaction(
                benchmark.radial_operators,
                assembly,
            )
        interaction_pair_plan = 2 * maximum(assembly.shell_interaction_lexpand)

        @test benchmark.exact_common_lmax == 1
        @test bare_moment_lmax == benchmark.exact_common_lmax
        @test bare_moment_lmax < required_product_lmax
        @test interaction_moment_lmax > bare_moment_lmax
        @test interaction_moment_lmax ≥ required_product_lmax
        @test interaction_pair_plan ≥ required_product_lmax
        @test opnorm(current_interaction - transpose(current_interaction), Inf) ≤ 1.0e-10
        @test minimum(diag(current_interaction)) > 0.0
    end
end

@testset "Angular Ne legacy-trim HF branch repair" begin
    benchmark10 = _paper_style_angular_hf_style_benchmark_fixture(10)
    benchmark15 = _paper_style_angular_hf_style_benchmark_fixture(15)
    benchmark32 = _paper_style_angular_hf_style_benchmark_fixture(32)
    energy10 = benchmark10.scf_result.energy
    energy15 = benchmark15.scf_result.energy
    energy32 = benchmark32.scf_result.energy

    @test energy10 < -128.4
    @test energy15 < -128.5
    @test abs(energy10 - energy32) < 0.1
    @test abs(energy15 - energy32) < 0.05
    # The Hartree-Fock energy of this radial basis with s and p functions, calculated from its radial integrals and the closed-shell
    # formulas alone. Without the exchange between different harmonics it would be -126.704.
    @test benchmark10.exact_scf_result.converged
    @test benchmark10.exact_scf_result.energy ≈ -128.547098079851 atol = 1.0e-9
end

@testset "Atomic injected angular small-ED benchmark" begin
    benchmark = _atomic_injected_angular_small_ed_benchmark_fixture()
    diagnostics = atomic_injected_angular_small_ed_diagnostics(benchmark)
    exact_problem = benchmark.exact_reference_problem

    @test benchmark isa GaussletBases.AtomicInjectedAngularSmallEDBenchmark
    @test benchmark.hf_style isa GaussletBases.AtomicInjectedAngularHFStyleBenchmark
    @test benchmark.orbital_count == size(benchmark.hf_style.one_body.overlap, 1)
    @test benchmark.state_count == benchmark.orbital_count^2
    @test size(benchmark.orbital_overlap) == (benchmark.orbital_count, benchmark.orbital_count)
    @test size(benchmark.orbital_one_body) == size(benchmark.orbital_overlap)
    @test size(benchmark.orbital_interaction) == size(benchmark.orbital_overlap)
    @test exact_problem isa AtomicIDATwoElectronProblem

    @test diagnostics.orbital_overlap_symmetry_error ≤ 1.0e-10
    @test diagnostics.orbital_one_body_symmetry_error ≤ 1.0e-8
    @test diagnostics.orbital_interaction_symmetry_error ≤ 1.0e-10
    @test diagnostics.orbital_overlap_identity_error ≤ 2.0e-6
    @test diagnostics.state_overlap_identity_error_estimate ≤ 3.0e-6
    @test diagnostics.min_orbital_overlap_eigenvalue > 1.0e-6
    @test diagnostics.min_state_overlap_eigenvalue_estimate > 1.0e-6
    @test diagnostics.state_interaction_diagonal_min > 0.0
    @test diagnostics.state_interaction_diagonal_max > diagnostics.state_interaction_diagonal_min
    @test diagnostics.full_converged
    @test diagnostics.full_residual ≤ 1.0e-7
    # Both energies are from separate calculations with the radial integrals of _radial_integrals and an eigenvalue solver of their own.
    @test diagnostics.exact_reference_energy ≈ 12.982325201968 atol = 1.0e-9
    @test diagnostics.full_energy ≈ 12.976438248657 atol = 1.0e-9
    @test diagnostics.energy_difference_to_exact_reference < -1.0e-3

    # A Hartree-Fock result belongs to its radial functions.
    one, two = map(1:2) do count
        basis = build_basis(RadialBasisSpec(:G10; count, odd_even_kmax = count - 1, xgaussian_count = 0, mapping = AsinhMapping(c = 0.3, s = 1.0)))
        atomic_operators(basis, radial_quadrature(basis); Z = 2, lmax = 1)
    end
    hf_style = GaussletBases.build_atomic_injected_angular_hf_style_benchmark(two; shell_orders = [10, 10], l_inject = 0)
    @test_throws "another number of radial functions" GaussletBases.build_atomic_injected_angular_small_ed_benchmark(one, hf_style)
end

@testset "Atomic Ylm one-body layer" begin
    rb, grid, radial_ops, channels, atom = _quick_radial_atomic_fixture()[1:5]

    @test length(channels) == 9
    @test channels[1] == YlmChannel(0, 0)
    @test channels[2] == YlmChannel(1, -1)
    @test channels[4] == YlmChannel(1, 1)
    @test channels[end] == YlmChannel(2, 2)
    @test size(atom.overlap) == (9 * length(rb), 9 * length(rb))
    @test size(atom.hamiltonian) == size(atom.overlap)

    for (i, channel) in enumerate(channels)
        block = channel_range(atom, i)
        direct_block = radial_ops.kinetic + radial_ops.nuclear + centrifugal(radial_ops, channel.l)
        @test block == ((i - 1) * length(rb) + 1):(i * length(rb))
        @test channel_range(atom, channel) == block
        @test channel_overlap(atom, i) ≈ radial_ops.overlap atol = 1.0e-12 rtol = 1.0e-12
        @test channel_overlap(atom, channel) ≈ radial_ops.overlap atol = 1.0e-12 rtol = 1.0e-12
        @test channel_hamiltonian(atom, i) ≈ direct_block atol = 1.0e-12 rtol = 1.0e-12
        @test channel_hamiltonian(atom, channel) ≈ direct_block atol = 1.0e-12 rtol = 1.0e-12

        for j in 1:length(channels)
            i == j && continue
            other = channel_range(atom, j)
            @test atom.overlap[block, other] == zeros(Float64, length(rb), length(rb))
            @test atom.hamiltonian[block, other] == zeros(Float64, length(rb), length(rb))
        end
    end
end

@testset "Gaunt table backend" begin
    table = GaussletBases.build_gaunt_table(2; Lmax = 4, atol = 1.0e-14, basis = :complex)
    rb, grid, radial_ops, channels, atom, ida = _quick_radial_atomic_fixture()

    @test table isa GaussletBases.GauntTable{Float64}
    @test GaussletBases.gaunt_lmax(table) == 2
    @test GaussletBases.gaunt_Lmax(table) == 4
    @test GaussletBases.gaunt_nnz(table) > 0
    @test GaussletBases.gaunt_hasblock(table, 0, 0, 0)
    @test !GaussletBases.gaunt_hasblock(table, 1, 0, 0)
    @test GaussletBases.gaunt_value(table, 0, 0, 0, 0, 0, 0) ≈ inv(sqrt(4 * pi)) atol = 1.0e-12 rtol = 1.0e-12

    for L in 0:GaussletBases.gaunt_Lmax(table)
        counted = 0
        for (l1, l2, entries) in GaussletBases.gaunt_each_block(table, L)
            @test GaussletBases.gaunt_legal_triple(l1, l2, L)
            previous = nothing
            for entry in entries
                counted += 1
                @test GaussletBases.gaunt_legal_ms(l1, entry.m1, l2, entry.m2, L, entry.M)
                @test entry.M == entry.m1 - entry.m2
                current = (entry.M, entry.m1, entry.m2)
                previous === nothing || @test previous <= current
                previous = current
            end
        end
        @test counted == GaussletBases.gaunt_nnz(table, L)

        expected_tensor = [
            GaussletBases.gaunt_value(
                table,
                L,
                channels[alpha].l,
                channels[alpha].m,
                channels[alphap].l,
                channels[alphap].m,
                M,
            )
            for alpha in 1:length(channels), alphap in 1:length(channels), M in -L:L
        ]
        @test gaunt_tensor(ida, L) ≈ expected_tensor atol = 1.0e-12 rtol = 1.0e-12
    end
end

@testset "Angular kernel sectorization" begin
    _, _, _, channels, _, ida = _quick_radial_atomic_fixture()
    sectors = ida.angular_sectors
    nchannels = length(channels)

    @test sectors.nchannels == nchannels
    @test length(sectors.pair_to_sector) == nchannels^2
    @test length(sectors.pair_to_local) == nchannels^2
    @test sum(length(sector.pair_indices) for sector in sectors.sectors) == nchannels^2
    @test length(sectors.exchange_pair_to_sector) == nchannels^2
    @test length(sectors.exchange_pair_to_local) == nchannels^2
    @test sum(length(sector.pair_indices) for sector in sectors.exchange_sectors) == nchannels^2

    for (sector_index, sector) in enumerate(sectors.sectors)
        @test issorted(sector.pair_indices)
        matrix_by_L = sectors.sector_matrices

        for local_index in eachindex(sector.pair_indices)
            pair_index = sector.pair_indices[local_index]
            alpha = sector.left_channel_indices[local_index]
            beta = sector.right_channel_indices[local_index]
            @test channels[alpha].m + channels[beta].m == sector.msum
            @test sectors.pair_to_sector[pair_index] == sector_index
            @test sectors.pair_to_local[pair_index] == local_index
        end

        @test length(matrix_by_L) == GaussletBases.gaunt_Lmax(ida.gaunt_table) + 1
        for level in matrix_by_L
            @test size(level[sector_index]) == (length(sector.pair_indices), length(sector.pair_indices))
        end
    end

    for (sector_index, sector) in enumerate(sectors.exchange_sectors)
        @test issorted(sector.pair_indices)
        for local_index in eachindex(sector.pair_indices)
            pair_index = sector.pair_indices[local_index]
            alpha = sector.left_channel_indices[local_index]
            beta = sector.right_channel_indices[local_index]
            @test channels[alpha].m - channels[beta].m == sector.msum
            @test sectors.exchange_pair_to_sector[pair_index] == sector_index
            @test sectors.exchange_pair_to_local[pair_index] == local_index
        end

        @test length(sectors.exchange_sector_matrices) == GaussletBases.gaunt_Lmax(ida.gaunt_table) + 1
        for level in sectors.exchange_sector_matrices
            @test size(level[sector_index]) == (length(sector.pair_indices), length(sector.pair_indices))
        end
    end

    for L in 0:GaussletBases.gaunt_Lmax(ida.gaunt_table)
        expected_kernel = _direct_dense_angular_kernel(ida.gaunt_table, channels, L)
        @test angular_kernel(ida, L) ≈ expected_kernel atol = 1.0e-12 rtol = 1.0e-12

        for alpha in 1:nchannels, beta in 1:nchannels, alphap in 1:nchannels, betap in 1:nchannels
            value = GaussletBases._angular_kernel_sector_value(sectors, L, alpha, beta, alphap, betap)
            @test value ≈ expected_kernel[alpha, alphap, beta, betap] atol = 1.0e-12 rtol = 1.0e-12

            if channels[alpha].m + channels[beta].m != channels[alphap].m + channels[betap].m
                @test value == 0.0
            end
        end
    end
end

@testset "Hydrogen Ylm spectrum" begin
    rb, grid, radial_ops, atom = _quick_hydrogen_ylm_fixture()

    @test norm(atom.overlap - I, Inf) ≤ 1.0e-5
    spectrum = sort(real(eigen(Hermitian(atom.hamiltonian)).values))
    E0 = spectrum[1]

    l1_channels = [YlmChannel(1, m) for m in -1:1]
    l1_energies = [
        begin
            @test norm(channel_overlap(atom, channel) - I, Inf) ≤ 1.0e-5
            minimum(real(eigen(Hermitian(channel_hamiltonian(atom, channel))).values))
        end
        for channel in l1_channels
    ]
    l2_channels = [YlmChannel(2, m) for m in -2:2]
    l2_energies = [
        begin
            @test norm(channel_overlap(atom, channel) - I, Inf) ≤ 1.0e-5
            minimum(real(eigen(Hermitian(channel_hamiltonian(atom, channel))).values))
        end
        for channel in l2_channels
    ]

    @test abs(E0 + 0.5) ≤ 5.0e-5
    @test maximum(abs.(l1_energies .- l1_energies[1])) ≤ 1.0e-10
    @test maximum(abs.(l2_energies .- l2_energies[1])) ≤ 1.0e-10
    @test abs(l1_energies[1] + 0.125) ≤ 5.0e-3
    @test abs(l2_energies[1] + 1.0 / 18.0) ≤ 5.0e-3
end
