include(joinpath(@__DIR__, "cartesian_ida_hamiltonian_runtests.jl"))


@testset "Atomic IDA ingredients" begin
    rb, grid, radial_ops, channels, atom, ida = _quick_radial_atomic_fixture()
    nchannels = length(channels)
    radial_dim = length(rb)

    @test ida isa AtomicIDAOperators
    @test length(orbitals(ida)) == nchannels * radial_dim
    @test size(radial_multipole(ida, 1)) == (radial_dim, radial_dim)
    @test size(gaunt_tensor(ida, 1)) == (nchannels, nchannels, 3)
    @test size(angular_kernel(ida, 1)) == (nchannels, nchannels, nchannels, nchannels)
    @test channel_overlap(ida, YlmChannel(1, 0)) ≈ channel_overlap(atom, YlmChannel(1, 0)) atol = 1.0e-12 rtol = 1.0e-12
    @test channel_hamiltonian(ida, YlmChannel(2, 1)) ≈ channel_hamiltonian(atom, YlmChannel(2, 1)) atol = 1.0e-12 rtol = 1.0e-12
    @test channel_range(ida, YlmChannel(1, -1)) == channel_range(atom, YlmChannel(1, -1))

    q0 = angular_kernel(ida, 0)
    for alpha in 1:nchannels, alphap in 1:nchannels, beta in 1:nchannels, betap in 1:nchannels
        expected = (alpha == alphap && beta == betap) ? 1.0 : 0.0
        @test q0[alpha, alphap, beta, betap] ≈ expected atol = 1.0e-12 rtol = 1.0e-12
    end

    @test gaunt_coefficient(ida, 0, 0, YlmChannel(0, 0), YlmChannel(0, 0)) ≈ inv(sqrt(4 * pi)) atol = 1.0e-12 rtol = 1.0e-12
    @test gaunt_coefficient(ida, 1, 0, YlmChannel(0, 0), YlmChannel(0, 0)) == 0.0
    @test gaunt_coefficient(ida, 1, 1, YlmChannel(1, 0), YlmChannel(1, 0)) == 0.0
    @test abs(gaunt_coefficient(ida, 1, 0, YlmChannel(1, 0), YlmChannel(0, 0))) > 1.0e-12
    # With a negative `atol` the table also holds the integrals that are zero, but only those with M = m1 - m2.
    table = GaussletBases.build_gaunt_table(2; atol = -1.0, T = Float32)
    @test GaussletBases.gaunt_nnz(table) == 126
    @test GaussletBases.gaunt_value(table, 0, 0, 0, 0, 0, 0) === Float32(inv(sqrt(4 * pi)))

    orbital_data = orbitals(ida)
    @test orbital_data[1].index == 1
    @test orbital_data[1].channel == YlmChannel(0, 0)
    @test orbital_data[1].radial_index == 1
    @test orbital_data[radial_dim + 1].channel == YlmChannel(1, -1)
    @test orbital_data[radial_dim + 1].radial_index == 1
end

# Every entry of `file` named in `expected` has its value. NaN counts as equal to NaN.
function _same_entries(file, expected, group = "")
    for (key, value) in expected
        @test isequal(key => file[group * key], key => value)
    end
end

# The file holds exactly what the payload has: each part such as `layout_values` in a group `layout`, and the matrices of `payload` at the top.
function _same_as_payload(file, payload)
    for (part, values) in pairs(payload)
        group = part == :payload ? "" : first(split(string(part), '_')) * "/"
        @test [key for (key, value) in values if !isequal(file[group * key], value)] == []
    end
end

@testset "Files with the Hamiltonian of an atom" begin
    ida = _quick_radial_atomic_fixture()[6]
    radii = Float64.(ida.radial_operators.shell_centers_r)
    nr, n = length(radii), 9 * length(radii)
    # All harmonics with the first radial function come first, then those with the second. Within them the three files have three orders.
    by_l = [(0, 0), (1, -1), (1, 0), (1, 1), (2, -2), (2, -1), (2, 0), (2, 1), (2, 2)]
    highest_l_first = [(0, 0), (2, 0), (2, -1), (2, 1), (2, -2), (2, 2), (1, 0), (1, -1), (1, 1)]
    by_m = [(0, 0), (1, 0), (2, 0), (1, -1), (2, -1), (1, 1), (2, 1), (2, -2), (2, 2)]
    place(order) = [(findfirst(==(lm), by_l) - 1) * nr + a for a in 1:nr for lm in order]
    T, attraction, V = zeros(n, n), zeros(n, n), zeros(n, n)
    for (i, (l, _)) in enumerate(by_l), (j, _) in enumerate(by_l)
        rows, columns = ((i - 1) * nr + 1):(i * nr), ((j - 1) * nr + 1):(j * nr)
        if i == j
            T[rows, rows] = ida.radial_operators.kinetic + centrifugal(ida.radial_operators, l)
            attraction[rows, rows] = ida.radial_operators.nuclear
        end
        V[rows, columns] = sum(angular_kernel(ida, L)[i, i, j, j] .* radial_multipole(ida, L) for L in 0:4)
    end
    # Without `ordering` all radial functions with the first harmonic come first, as in h. The files hold the same numbers, not only close ones.
    h, interaction = ida.one_body.hamiltonian, atomic_ida_density_interaction_matrix(ida)
    @test h ≈ T + attraction rtol = 1.0e-14                 # it has elements of 1000 hartree, rounded in another order
    @test interaction ≈ V atol = 1.0e-12
    for (ordering, places) in ((:channel_major, 1:n), (:shell_major, place(by_l)), (:sliced_native, place(highest_l_first)), (:hamv6, place(by_m)), (place(by_m), place(by_m)))
        @test atomic_ida_density_interaction_matrix(ida; ordering) == interaction[places, places]
    end
    count_given = Dict("public_extent_kind" => "count", "public_count" => 6, "has_public_count" => true, "public_rmax" => NaN, "has_public_rmax" => false)
    notes = Dict("Z" => 2.0, "note" => "a test", "nchannels" => 9, "nradial" => nr, "manifest/interaction/complete" => false,
        "manifest/interaction/harmonics" => "complex", "manifest/interaction/divided_by_integrals" => true,
        "manifest/producer/version" => string(Base.pkgversion(GaussletBases)))
    basis = Dict("atomic_charge" => 2.0, "supplement_count" => 1, "radial_dimension" => nr, "basis_family" => "G10", "reference_spacing" => 1.0, "tails" => 3, "odd_even_kmax" => 2,
        "supplement/xgaussian_alphas" => [0.2], "mapping/type" => "AsinhMapping", "mapping/is_identity" => false, "mapping/a" => 1.0, "mapping/c" => 0.15, "mapping/s" => 0.15,
        "mapping/tail_spacing" => 10.0, "channel_count" => 9, "channel_lmax" => 2, "channel_l" => first.(by_l), "channel_m" => last.(by_l))
    options = (; nelec = 2, meta = (note = "a test",))
    function check_notes(file)
        _same_entries(file, merge(notes, count_given), "meta/")
        _same_entries(file, merge(basis, count_given), "meta/manifest/source/")
    end
    mktempdir() do dir
        # A file for an atom with p and d functions lacks part of the interaction, and says so. One with s functions alone is complete.
        path = @test_logs (:warn,) write_fullida_dense_jld2(joinpath(dir, "dense.jld2"), ida; options...)
        jldopen(path, "r") do file
            places = place(by_l)
            _same_as_payload(file, @test_logs (:warn,) fullida_dense_payload(ida; options...))
            _same_entries(file, Dict("H1" => h[places, places], "Vee" => interaction[places, places], "dims_per_shell" => fill(9, nr), "orders" => 1:nr,
                "basis_centers" => zeros(n, 3)))
            check_notes(file)
            _same_entries(file, Dict("format" => "fullida_dense_v1", "version" => 1, "norb" => n, "nelec" => 2, "has_nelec" => true,
                "onebody_key" => "H1", "interaction_key" => "Vee", "optional_interaction_key" => "Vps", "has_optional_interaction" => false,
                "site_type" => "Electron", "interaction_model" => "density_density", "order/convention" => "shell_major_by_radial_index",
                "order/within_shell" => "ylm_channel_order", "order/dims_per_shell" => fill(9, nr), "order/orders_per_shell" => 1:nr,
                "order/shell_index" => repeat(1:nr; inner = 9), "order/shell_offsets" => 1:9:n+1, "order/shell_centers_r" => radii,
                "order/basis_radius" => maximum(radii), "order/permutation_from_in_memory" => places), "bridge/")
        end
        # In blocks: element [a][b] belongs to radial functions a and b. V between functions p and q is the element of their pair.
        blocks(list; pairs = false) = reduce(vcat, [reduce(hcat, [begin
                block = zeros(pairs ? (81, 81) : (9, 9))
                foreach((i, j, value) -> block[i, j] = value, b.rows, b.cols, b.vals)
                pairs ? (@test isdiag(block); permutedims(reshape(diag(block), 9, 9))) : block
            end for b in row]) for row in list])
        for (write_file, make_payload, order, format, name, consumer) in (
                (write_sliced_ham_jld2, sliced_ham_payload, highest_l_first, "atomic_ida_sliced_v1", "l0_desc_mzigzag", "slicedmrgutils.HamIO"),
                (write_atomic_hamv6_jld2, atomic_hamv6_payload, by_m, "atomic_hamv6_v1", "mzigzag_then_l", "slicedmrgutils.HamIO/HamV6"))
            path, places = write_file(joinpath(dir, format), ida; options...), place(order)
            jldopen(path, "r") do file
                _same_as_payload(file, make_payload(ida; options...))
                for (key, matrix) in ("onebody/H1blocks" => h, "onebody/Tblocks" => T, "onebody/Vnucblocks" => attraction)
                    @test blocks(file[key]) == matrix[places, places]
                end
                @test blocks(file["twobody/Vblocks"]; pairs = true) == interaction[places, places]
                check_notes(file)
                _same_entries(file, Dict("layout/nslices" => nr, "layout/dims" => fill(9, nr), "layout/offs" => 1:9:n+1, "layout/slice_coord" => radii, "layout/slice_index" => 1:nr,
                    "basis/l_flat" => repeat(first.(order), nr), "basis/m_flat" => repeat(last.(order), nr), "basis/l_by_slice" => fill(first.(order), nr),
                    "basis/m_by_slice" => fill(last.(order), nr), "basis/labels_by_slice" => [["r=$a,l=$l,m=$m" for (l, m) in order] for a in 1:nr],
                    "ordering/major" => "slice_major", "ordering/within_slice" => name, "ordering/permutation_from_in_memory" => places,
                    "onebody/stored" => "coo", "onebody/is_hermitian" => true, "twobody/stored" => "coo_all",
                    "twobody/convention" => "density_density_pairdiag_v1", "twobody/symmetry" => "pair_diagonal_density_density"))
                _same_entries(file, Dict("format" => format, "consumer_shape" => consumer, "norb" => n, "nelec" => 2, "has_nelec" => true,
                    "slice_kind" => "radial_shell", "slice_coord_kind" => "physical_radial_center", "slice_index_kind" => "radial_index",
                    "twobody_encoding" => "pair_diagonal_density_density", "orbital_ordering" => "slice_major_by_radial_index_then_" * name,
                    "permutation_from_in_memory" => places), "meta/")
            end
        end
    end
    # A harmonic without its place in the matrices must not become a block of zeros in the file.
    broken = deepcopy(ida)
    pop!(broken.one_body.channel_ranges)
    @test_throws BoundsError sliced_ham_payload(broken)
    @test_throws BoundsError atomic_hamv6_payload(broken)
    # A second interaction comes in the order of h and goes into the file in the order of `Vee`.
    second = with_logger(() -> fullida_dense_payload(ida; Vps = interaction), NullLogger()).payload
    @test second["Vps"] == second["Vee"]
    @test_throws DimensionMismatch with_logger(() -> fullida_dense_payload(ida; Vps = interaction[1:5, 1:5]), NullLogger())
    s_functions_only = _tiny_atomic_ida_lanczos_fixture()[4]
    @test (@test_logs fullida_dense_payload(s_functions_only)).meta_values["manifest/interaction/complete"]
    # A radial basis that was given by its outer radius
    radial_ops, atom = _quick_hydrogen_ylm_fixture()[3:4]
    hydrogen = atomic_ida_operators(radial_ops; lmax = atom.channels.lmax)
    for payload in (fullida_dense_payload(hydrogen), sliced_ham_payload(hydrogen), atomic_hamv6_payload(hydrogen))
        _same_entries(payload.meta_values, Dict("Z" => 1.0, "manifest/source/atomic_charge" => 1.0))
        for group in ("", "manifest/source/")
            _same_entries(payload.meta_values, Dict("public_extent_kind" => "rmax", "public_rmax" => 30.0, "has_public_rmax" => true, "has_public_count" => false), group)
        end
    end
end

@testset "Atomic IDA direct matrix" begin
    rb, grid, radial_ops, channels, atom, ida = _quick_radial_atomic_fixture()
    radial_dim = length(rb)
    nchannels = length(channels)
    norbitals = length(orbitals(ida))
    orbital_index(channel_index, radial_index) = (channel_index - 1) * radial_dim + radial_index

    density = zeros(Float64, norbitals, norbitals)
    density[orbital_index(1, 1), orbital_index(1, 1)] = 1.2
    density[orbital_index(3, 1), orbital_index(3, 1)] = 0.4
    density[orbital_index(1, 1), orbital_index(3, 1)] = 0.3
    density[orbital_index(3, 1), orbital_index(1, 1)] = 0.3
    density[orbital_index(7, 2), orbital_index(7, 2)] = 0.5
    density[orbital_index(7, 2), orbital_index(3, 2)] = -0.15
    density[orbital_index(3, 2), orbital_index(7, 2)] = -0.15
    density[orbital_index(4, 1), orbital_index(8, 3)] = 0.9
    density[orbital_index(8, 3), orbital_index(4, 1)] = 0.9

    direct = direct_matrix(ida, density)
    reference = _dense_direct_reference(ida, density)

    @test size(direct) == (norbitals, norbitals)
    @test direct ≈ reference atol = 1.0e-12 rtol = 1.0e-12
    exact = BigFloat.(density) ./ 55
    @test direct_matrix(ida, exact) == direct_matrix(ida, Float64.(exact))
    @test direct ≈ transpose(direct) atol = 1.0e-12 rtol = 1.0e-12

    radial_projected_density = copy(density)
    for left_channel in 1:nchannels, right_channel in 1:nchannels, left_radial in 1:radial_dim, right_radial in 1:radial_dim
        left_radial == right_radial && continue
        radial_projected_density[orbital_index(left_channel, left_radial), orbital_index(right_channel, right_radial)] = 0.0
    end
    @test direct ≈ direct_matrix(ida, radial_projected_density) atol = 1.0e-12 rtol = 1.0e-12

    for left_channel in 1:nchannels, right_channel in 1:nchannels, left_radial in 1:radial_dim, right_radial in 1:radial_dim
        left_radial == right_radial && continue
        @test direct[orbital_index(left_channel, left_radial), orbital_index(right_channel, right_radial)] == 0.0
    end

    selection_density = zeros(Float64, norbitals, norbitals)
    selection_density[orbital_index(3, 1), orbital_index(1, 1)] = 1.0
    selection_density[orbital_index(1, 1), orbital_index(3, 1)] = 1.0
    selection_direct = direct_matrix(ida, selection_density)
    target_delta_m = channels[1].m - channels[3].m

    for left_channel in 1:nchannels, right_channel in 1:nchannels, radial_index in 1:radial_dim
        delta_m = channels[left_channel].m - channels[right_channel].m
        value = selection_direct[orbital_index(left_channel, radial_index), orbital_index(right_channel, radial_index)]
        if delta_m != target_delta_m && delta_m != -target_delta_m
            @test abs(value) ≤ 1.0e-12
        end
    end
end

@testset "Atomic IDA exchange matrix" begin
    rb, grid, radial_ops, channels, atom, ida = _quick_radial_atomic_fixture()
    radial_dim = length(rb)
    nchannels = length(channels)
    norbitals = length(orbitals(ida))
    orbital_index(channel_index, radial_index) = (channel_index - 1) * radial_dim + radial_index

    density = zeros(Float64, norbitals, norbitals)
    density[orbital_index(1, 1), orbital_index(1, 1)] = 0.9
    density[orbital_index(3, 1), orbital_index(1, 1)] = 0.25
    density[orbital_index(1, 1), orbital_index(3, 1)] = 0.25
    density[orbital_index(1, 1), orbital_index(3, 2)] = -0.2
    density[orbital_index(3, 2), orbital_index(1, 1)] = -0.2
    density[orbital_index(7, 3), orbital_index(4, 3)] = 0.35
    density[orbital_index(4, 3), orbital_index(7, 3)] = 0.35

    exchange = exchange_matrix(ida, density)
    reference = _dense_exchange_reference(ida, density)

    @test size(exchange) == (norbitals, norbitals)
    @test exchange ≈ reference atol = 1.0e-12 rtol = 1.0e-12
    @test exchange ≈ transpose(exchange) atol = 1.0e-12 rtol = 1.0e-12

    zeroed_density = copy(density)
    zeroed_density[orbital_index(1, 1), orbital_index(3, 2)] = 0.0
    zeroed_density[orbital_index(3, 2), orbital_index(1, 1)] = 0.0
    zeroed_exchange = exchange_matrix(ida, zeroed_density)
    @test exchange != zeroed_exchange

    selection_density = zeros(Float64, norbitals, norbitals)
    selection_density[orbital_index(3, 1), orbital_index(1, 2)] = 1.0
    selection_density[orbital_index(1, 2), orbital_index(3, 1)] = 1.0
    selection_exchange = exchange_matrix(ida, selection_density)
    target_mdiff = channels[3].m - channels[1].m

    for left_channel in 1:nchannels, right_channel in 1:nchannels, left_radial in 1:radial_dim, right_radial in 1:radial_dim
        value = selection_exchange[orbital_index(left_channel, left_radial), orbital_index(right_channel, right_radial)]
        if channels[left_channel].m - channels[right_channel].m != target_mdiff
            @test abs(value) ≤ 1.0e-12
        end
    end

    channel_index_by_lm(l::Int, m::Int) =
        findfirst(channel -> channel.l == l && channel.m == m, channels.channel_data)
    s_channel = channel_index_by_lm(0, 0)
    radial_index = min(3, radial_dim)
    s_orbital = orbital_index(s_channel, radial_index)
    for shell_l in 1:2
        shell_density = zeros(Float64, norbitals, norbitals)
        direct_values = Float64[]
        exchange_values = Float64[]
        for m in -shell_l:shell_l
            shell_channel = channel_index_by_lm(shell_l, m)
            shell_orbital = orbital_index(shell_channel, radial_index)
            density_m = zeros(Float64, norbitals, norbitals)
            density_m[shell_orbital, shell_orbital] = 1.0
            shell_density[shell_orbital, shell_orbital] = 1.0
            push!(direct_values, direct_matrix(ida, density_m)[s_orbital, s_orbital])
            push!(exchange_values, exchange_matrix(ida, density_m)[s_orbital, s_orbital])
        end
        @test direct_values ≈ fill(direct_values[1], length(direct_values)) atol = 1.0e-12 rtol = 1.0e-12
        @test exchange_values ≈ fill(exchange_values[1], length(exchange_values)) atol = 1.0e-12 rtol = 1.0e-12
        @test minimum(abs.(exchange_values)) > 1.0e-12
        @test direct_matrix(ida, shell_density)[s_orbital, s_orbital] ≈ sum(direct_values) atol = 1.0e-12 rtol = 1.0e-12
        @test exchange_matrix(ida, shell_density)[s_orbital, s_orbital] ≈ sum(exchange_values) atol = 1.0e-12 rtol = 1.0e-12
    end

    # Put together from two atoms: the angular part ends at L = 0, the Gaunt coefficients do not. A sum up to L = 0 would be a wrong number.
    s_sectors = atomic_ida_operators(radial_ops; lmax = 0).angular_sectors
    mixed = AtomicIDAOperators((name == :angular_sectors ? s_sectors : getfield(ida, name) for name in fieldnames(AtomicIDAOperators))...)
    @test_throws BoundsError exchange_matrix(mixed, density)
    # A list of Bool is not taken as a choice of orbitals.
    @test_throws BoundsError atomic_ida_density_interaction_matrix(ida; ordering = [true; falses(norbitals - 1)])
end

@testset "Atomic IDA Fock matrix" begin
    rb, grid, radial_ops, channels, atom, ida = _quick_radial_atomic_fixture()
    radial_dim = length(rb)
    norbitals = length(orbitals(ida))
    orbital_index(channel_index, radial_index) = (channel_index - 1) * radial_dim + radial_index

    density = zeros(Float64, norbitals, norbitals)
    density[orbital_index(1, 1), orbital_index(1, 1)] = 0.9
    density[orbital_index(3, 1), orbital_index(1, 1)] = 0.25
    density[orbital_index(1, 1), orbital_index(3, 1)] = 0.25
    density[orbital_index(1, 1), orbital_index(3, 2)] = -0.2
    density[orbital_index(3, 2), orbital_index(1, 1)] = -0.2
    density[orbital_index(4, 2), orbital_index(4, 2)] = 0.4

    direct = direct_matrix(ida, density)
    exchange = exchange_matrix(ida, density)
    fock = fock_matrix(ida, density)
    reference = ida.one_body.hamiltonian + _dense_direct_reference(ida, density) - _dense_exchange_reference(ida, density)
    reference = 0.5 .* (reference .+ transpose(reference))

    @test size(fock) == size(ida.one_body.hamiltonian)
    @test fock ≈ ida.one_body.hamiltonian + direct - exchange atol = 1.0e-12 rtol = 1.0e-12
    @test fock ≈ reference atol = 1.0e-12 rtol = 1.0e-12
    @test fock ≈ transpose(fock) atol = 1.0e-12 rtol = 1.0e-12
    # The density of both spins of a closed shell, and only a half of a matrix.
    @test_throws "there is room for one of each spin" fock_matrix(ida, 2 .* density)
    @test_throws "there is room for one of each spin" fock_matrix_alpha(ida, density, 2 .* density)
    @test_throws "must be symmetric" fock_matrix(ida, UpperTriangular(density))
    @test_throws "there is room for one of each spin" uhf_energy(ida, 2 .* density, density)
    # Densities for another number of radial functions or harmonics, more electrons than orbitals, and an orbital that does not exist.
    smaller = density[1:end-1, 1:end-1]
    for make in (direct_matrix, exchange_matrix, fock_matrix)
        @test_throws DimensionMismatch make(ida, smaller)
    end
    for make in (fock_matrix_alpha, fock_matrix_beta, uhf_energy), densities in ((density, smaller), (smaller, density))
        @test_throws DimensionMismatch make(ida, densities...)
    end
    @test_throws ArgumentError uhf_scf(ida; nalpha = norbitals + 1, nbeta = 0)
    @test_throws BoundsError atomic_ida_two_electron_problem(ida; orbital_indices = [1, norbitals + 1])

    block = channel_range(ida, YlmChannel(0, 0))
    @test size(fock[block, block]) == (radial_dim, radial_dim)
end

@testset "Atomic IDA spin-aware Fock matrices" begin
    rb, grid, radial_ops, channels, atom, ida = _quick_radial_atomic_fixture()
    radial_dim = length(rb)
    norbitals = length(orbitals(ida))
    orbital_index(channel_index, radial_index) = (channel_index - 1) * radial_dim + radial_index

    density_alpha = zeros(Float64, norbitals, norbitals)
    density_beta = zeros(Float64, norbitals, norbitals)

    density_alpha[orbital_index(1, 1), orbital_index(1, 1)] = 0.8
    density_alpha[orbital_index(3, 1), orbital_index(1, 1)] = 0.2
    density_alpha[orbital_index(1, 1), orbital_index(3, 1)] = 0.2
    density_alpha[orbital_index(1, 1), orbital_index(3, 2)] = -0.15
    density_alpha[orbital_index(3, 2), orbital_index(1, 1)] = -0.15

    density_beta[orbital_index(4, 2), orbital_index(4, 2)] = 0.5
    density_beta[orbital_index(2, 1), orbital_index(2, 1)] = 0.3
    density_beta[orbital_index(2, 1), orbital_index(4, 2)] = 0.1
    density_beta[orbital_index(4, 2), orbital_index(2, 1)] = 0.1

    total_density = density_alpha + density_beta
    direct_total = direct_matrix(ida, total_density)
    exchange_alpha = exchange_matrix(ida, density_alpha)
    exchange_beta = exchange_matrix(ida, density_beta)

    fock_alpha = fock_matrix_alpha(ida, density_alpha, density_beta)
    fock_beta = fock_matrix_beta(ida, density_alpha, density_beta)

    @test fock_alpha ≈ ida.one_body.hamiltonian + direct_total - exchange_alpha atol = 1.0e-12 rtol = 1.0e-12
    @test fock_beta ≈ ida.one_body.hamiltonian + direct_total - exchange_beta atol = 1.0e-12 rtol = 1.0e-12
    @test fock_alpha ≈ transpose(fock_alpha) atol = 1.0e-12 rtol = 1.0e-12
    @test fock_beta ≈ transpose(fock_beta) atol = 1.0e-12 rtol = 1.0e-12

    beta_shift = copy(density_beta)
    beta_shift[orbital_index(1, 2), orbital_index(1, 2)] += 0.4
    beta_shift[orbital_index(1, 2), orbital_index(3, 2)] -= 0.1
    beta_shift[orbital_index(3, 2), orbital_index(1, 2)] -= 0.1
    fock_alpha_shift = fock_matrix_alpha(ida, density_alpha, beta_shift)
    @test fock_alpha_shift - fock_alpha ≈ direct_matrix(ida, beta_shift - density_beta) atol = 1.0e-12 rtol = 1.0e-12

    alpha_shift = copy(density_alpha)
    alpha_shift[orbital_index(1, 3), orbital_index(1, 3)] += 0.25
    alpha_shift[orbital_index(1, 3), orbital_index(3, 3)] += 0.05
    alpha_shift[orbital_index(3, 3), orbital_index(1, 3)] += 0.05
    fock_beta_shift = fock_matrix_beta(ida, alpha_shift, density_beta)
    @test fock_beta_shift - fock_beta ≈ direct_matrix(ida, alpha_shift - density_alpha) atol = 1.0e-12 rtol = 1.0e-12

    closed_shell_density = density_alpha
    closed_alpha = fock_matrix_alpha(ida, closed_shell_density, closed_shell_density)
    closed_beta = fock_matrix_beta(ida, closed_shell_density, closed_shell_density)
    @test closed_alpha ≈ closed_beta atol = 1.0e-12 rtol = 1.0e-12
    @test closed_alpha ≈ ida.one_body.hamiltonian + direct_matrix(ida, 2.0 .* closed_shell_density) - exchange_matrix(ida, closed_shell_density) atol = 1.0e-12 rtol = 1.0e-12

    spinless_helper = fock_matrix(ida, density_alpha)
    @test spinless_helper ≈ ida.one_body.hamiltonian + direct_matrix(ida, density_alpha) - exchange_matrix(ida, density_alpha) atol = 1.0e-12 rtol = 1.0e-12
end

@testset "Atomic IDA UHF" begin
    ida, exact_problem = _tiny_atomic_ida_lanczos_fixture()[4:5]
    scf = uhf_scf(ida; nalpha = 1, nbeta = 1, maxiter = 80, damping = 0.25, tol = 1.0e-10)
    exact_energy = ground_state_energy(exact_problem)
    norbitals = length(orbitals(ida))

    coeffs = [1.0 0.0; 0.0 1.0; 0.0 0.0]
    @test density_matrix(coeffs) ≈ [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 0.0] atol = 1.0e-12 rtol = 1.0e-12
    @test density_matrix(view(coeffs, :, 1)) ≈ [1.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0] atol = 1.0e-12 rtol = 1.0e-12

    initial_alpha = zeros(Float64, norbitals, norbitals)
    initial_beta = zeros(Float64, norbitals, norbitals)
    initial_alpha[1, 1] = 1.0
    initial_beta[1, 1] = 1.0
    step = uhf_step(ida, initial_alpha, initial_beta; nalpha = 1, nbeta = 1)

    @test step.fock_alpha ≈ fock_matrix_alpha(ida, initial_alpha, initial_beta) atol = 1.0e-12 rtol = 1.0e-12
    @test step.fock_beta ≈ fock_matrix_beta(ida, initial_alpha, initial_beta) atol = 1.0e-12 rtol = 1.0e-12
    @test step.density_alpha ≈ density_matrix(step.occupied_coefficients_alpha) atol = 1.0e-12 rtol = 1.0e-12
    @test step.density_beta ≈ density_matrix(step.occupied_coefficients_beta) atol = 1.0e-12 rtol = 1.0e-12
    @test step.energy ≈ uhf_energy(ida, step.density_alpha, step.density_beta) atol = 1.0e-12 rtol = 1.0e-12

    @test scf.converged
    @test 1 <= scf.iterations <= 80
    @test !isempty(scf.energies)
    @test length(scf.energies) == scf.iterations
    @test length(scf.residuals) == scf.iterations
    @test scf.fock_alpha ≈ transpose(scf.fock_alpha) atol = 1.0e-12 rtol = 1.0e-12
    @test scf.fock_beta ≈ transpose(scf.fock_beta) atol = 1.0e-12 rtol = 1.0e-12
    @test scf.fock_alpha ≈ fock_matrix_alpha(ida, scf.density_alpha, scf.density_beta) atol = 1.0e-12 rtol = 1.0e-12
    @test scf.fock_beta ≈ fock_matrix_beta(ida, scf.density_alpha, scf.density_beta) atol = 1.0e-12 rtol = 1.0e-12
    @test scf.energy ≈ uhf_energy(ida, scf.density_alpha, scf.density_beta) atol = 1.0e-12 rtol = 1.0e-12
    @test norm(scf.fock_alpha - scf.fock_beta, Inf) ≤ 1.0e-8
    @test norm(scf.density_alpha - scf.density_beta, Inf) ≤ 1.0e-8
    @test scf.energy >= exact_energy - 1.0e-9
    @test scf.energy < -2.7

    fresh = uhf_step(ida, scf.density_alpha, scf.density_beta; nalpha = 1, nbeta = 1)
    @test fresh.residual <= 1.0e-10
    @test norm(density_matrix(scf.occupied_coefficients_alpha) - scf.density_alpha, Inf) <= 1.0e-10
    @test norm(density_matrix(scf.occupied_coefficients_beta) - scf.density_beta, Inf) <= 1.0e-10
    damped = uhf_scf(ida; nalpha = 2, nbeta = 0, damping = 1 - 1e-9, maxiter = 8, tol = 1e-8)
    @test !damped.converged && damped.iterations == 8
    @test last(damped.residuals) <= 1e-8 && damped.energy_change <= 1e-8
    @test norm(density_matrix(damped.occupied_coefficients_alpha) - damped.density_alpha, Inf) > 1e-2
end

@testset "Hartree-Fock of atoms finds the lowest state" begin
    # The limits of lithium and of helium with two electrons of the same spin. With an electron in 2p they would be -7.365 and -2.131 Ha.
    # Then carbon with three electrons of each spin, in 2pz and 2px, from PySCF with 24 s and 15 p Gaussians. With both electrons in 2pz it
    # would be -37.6035 Ha. The last one is beryllium with three electrons of one spin, from PySCF and from a second program with Gaussians.
    for (Z, up, down, lmax, limit) in ((3.0, 2, 1, 1, -7.432750921), (2.0, 2, 0, 1, -2.174250778), (6.0, 3, 3, 1, -37.6596966), (4.0, 3, 1, 2, -14.5137200))
        radial = build_basis(RadialBasisSpec(:G10; rmax = 15.0, mapping = AsinhMapping(c = 0.3 / 2Z, s = 0.3)))
        atom = atomic_ida_operators(atomic_operators(radial, radial_quadrature(radial); Z, lmax); lmax)
        result = uhf_scf(atom; nalpha = up, nbeta = down)
        @test result.converged
        @test result.energy ≈ limit atol = 4e-6 rtol = 0
        @test maximum(diff(result.energies)) < 1e-8
    end
    # Titanium has two d electrons. If every step went the same part of the way, the energy would rise by 0.3 Ha within these 12 steps.
    radial = build_basis(RadialBasisSpec(:G10; rmax = 8.0, mapping = AsinhMapping(c = 0.5 / 44, s = 0.5)))
    titanium = atomic_ida_operators(atomic_operators(radial, radial_quadrature(radial); Z = 22.0, lmax = 2); lmax = 2)
    result = @test_logs (:warn, r"d or f shell is partly filled") uhf_scf(titanium; nalpha = 12, nbeta = 10, maxiter = 12)
    @test maximum(diff(result.energies)) < 1e-8
    # Copper comes near its end slowly. Steps that lower the energy by less than 1e-10 of it still have the right length, so it rises by less
    # than 1e-9 Ha. With whole steps there it would rise by 6e-8 Ha. Its d shell is full, so there is no warning.
    copper = atomic_ida_operators(atomic_operators(radial, radial_quadrature(radial); Z = 29.0, lmax = 2); lmax = 2)
    result = @test_logs uhf_scf(copper; nalpha = 15, nbeta = 14, damping = 0.0, maxiter = 60)
    @test maximum(diff(result.energies)) < 5e-9
end

@enum ChosenOrbital first_orbital=1 third_orbital=3

@testset "Atomic IDA two-electron problem" begin
    rb, grid, radial_ops, ida, problem = _tiny_atomic_ida_two_electron_fixture()
    norbitals = length(orbitals(problem))
    states = two_electron_states(problem)

    @test problem isa AtomicIDATwoElectronProblem
    @test size(problem.overlap) == (norbitals^2, norbitals^2)
    @test size(problem.one_body) == size(problem.overlap)
    @test size(problem.two_body) == size(problem.overlap)
    @test size(problem.hamiltonian) == size(problem.overlap)
    @test length(states) == norbitals^2
    @test states[1].index == 1
    @test states[1].up_orbital == orbitals(problem)[1]
    @test states[1].down_orbital == orbitals(problem)[1]
    @test states[2].up_orbital == orbitals(problem)[1]
    @test states[2].down_orbital == orbitals(problem)[2]
    @test states[norbitals + 1].up_orbital == orbitals(problem)[2]
    @test states[norbitals + 1].down_orbital == orbitals(problem)[1]
    @test norm(problem.orbital_overlap - I, Inf) ≤ 1.0e-5
    @test norm(problem.overlap - I, Inf) ≤ 2.0e-5
    @test problem.hamiltonian ≈ transpose(problem.hamiltonian) atol = 1.0e-12 rtol = 1.0e-12
    @test problem.overlap ≈ transpose(problem.overlap) atol = 1.0e-12 rtol = 1.0e-12

    coefficients = collect(range(1.0, length = length(states)))
    @test apply_hamiltonian(problem, coefficients) ≈ problem.hamiltonian * coefficients atol = 1.0e-12 rtol = 1.0e-12
    @test apply_overlap(problem, coefficients) ≈ problem.overlap * coefficients atol = 1.0e-12 rtol = 1.0e-12

    E0 = ground_state_energy(problem)
    # From a separate program with harmonics, radial integrals and an eigenvalue solver of its own. The p functions lower the energy
    # only through terms in which both electrons change their harmonics. Without these terms it stays at the value of the s functions.
    @test E0 ≈ -2.899144627012 atol = 1.0e-10
    s_functions = findall(orbital -> orbital.channel.l == 0, orbitals(ida))
    @test orbitals(atomic_ida_two_electron_problem(ida; orbital_indices = [first_orbital, third_orbital])) == orbitals(ida)[[1, 3]]
    @test ground_state_energy(atomic_ida_two_electron_problem(ida; orbital_indices = s_functions)) > E0 + 0.02
    # With d functions, in the smallest radial basis of the tests. The value is from a separate program as well.
    @test ground_state_energy(atomic_ida_two_electron_problem(_quick_radial_atomic_fixture()[6])) ≈ 12.977607554469 atol = 1.0e-9
end

@testset "Atomic IDA Lanczos" begin
    _rb, _grid, _radial_ops, _ida, problem = _tiny_atomic_ida_lanczos_fixture()
    dense = ground_state_energy(problem)
    lanczos = lanczos_ground_state(problem; krylovdim = 256, maxiter = 256, tol = 1.0e-7)
    supplied = lanczos_ground_state(problem; krylovdim = 256, maxiter = 256,
        tol = 1.0e-7, v0 = ones(size(problem.hamiltonian, 1)))
    maximum_step = lanczos_ground_state(problem;
        krylovdim = 2, maxiter = 1, tol = eps(Float64))
    own_start = vec(problem.hamiltonian[:, 1])
    first_step = lanczos_ground_state(problem; maxiter = 1, v0 = own_start)
    @test first_step.value ≈ dot(own_start, problem.hamiltonian, own_start) / dot(own_start, own_start) rtol = 1.0e-12
    breakdown = GaussletBases._lanczos_ground_state_apply(
        (output, input) -> copyto!(output, input), 3)

    @test lanczos.converged
    @test lanczos.residual ≤ 1.0e-7
    @test abs(lanczos.value - dense) ≤ 1.0e-10
    @test abs(norm(lanczos.vector) - 1.0) ≤ 1.0e-10
    @test norm(problem.orbital_overlap - I, Inf) ≤ 5.0e-6
    @test norm(problem.overlap - I, Inf) ≤ 1.0e-5
    @test -2.95 < dense < -2.85
    @test supplied.converged
    @test abs(supplied.value - dense) ≤ 1.0e-10
    @test keys(supplied) == (:value, :vector, :residual, :iterations, :converged)
    @test !maximum_step.converged && maximum_step.iterations == 1
    @test breakdown.converged && breakdown.iterations == 1 && breakdown.residual < eps(Float64)

    # He with p functions needs several hundred steps.
    rb = build_basis(RadialBasisSpec(:G10; rmax = 5.0, mapping = AsinhMapping(c = 0.5, s = 2.0)))
    radial_ops = atomic_operators(rb, radial_quadrature(rb; accuracy = :medium); Z = 2.0, lmax = 1)
    with_p = atomic_ida_two_electron_problem(atomic_ida_operators(radial_ops; lmax = 1))
    @test_throws "GiB of memory" atomic_ida_two_electron_problem(atomic_ida_operators(radial_ops; lmax = 1); memory_limit_gib = 1.0e-6)
    long = lanczos_ground_state(with_p; krylovdim = 600, maxiter = 600, tol = 1.0e-7)
    @test long.converged && long.iterations > 300
    @test long.value ≈ ground_state_energy(with_p) atol = 1.0e-10

    # Two electrons in p functions alone, Z = 4: the lowest state changes its sign when they change places. A start without a sign change misses it.
    rb = build_basis(RadialBasisSpec(:G10; count = 7, mapping = AsinhMapping(c = 0.25, s = 0.5), xgaussian_count = 0))
    p_functions = YlmChannelSet(1, [YlmChannel(1, m) for m in -1:1])
    triplet = atomic_ida_two_electron_problem(atomic_ida_operators(atomic_operators(rb, radial_quadrature(rb); Z = 4.0, lmax = 1), p_functions))
    n, dimension = length(orbitals(triplet.operators)), size(triplet.hamiltonian, 1)
    lowest = ground_state_energy(triplet)
    found = lanczos_ground_state(triplet; krylovdim = dimension, maxiter = dimension, tol = 1.0e-7)
    @test found.converged
    @test found.value ≈ lowest atol = 1.0e-10
    @test norm(reshape(found.vector, n, n) + reshape(found.vector, n, n)') < 1.0e-5
    exchange = Matrix{Float64}(I, dimension, dimension)[:, vec(permutedims(reshape(1:dimension, n, n)))]
    without_change = eigmin(Symmetric(triplet.hamiltonian + 1.0e3 .* (I - exchange) ./ 2))          # the states that change sign lie 1000 Ha higher here
    @test without_change - lowest ≈ 0.306811859 atol = 1.0e-6

    weak = [-1.0 5e-9; 5e-9 -2.0]
    start = [1.0, 0.0]
    actions = Ref(0)
    apply_weak! = (out, v) -> begin
        actions[] += 1
        mul!(out, weak, v)
    end
    stopped = GaussletBases._lanczos_ground_state_apply(apply_weak!, 2; v0 = start, maxiter = 1, tol = 1e-12)
    @test !stopped.converged && stopped.iterations == 1 && actions[] == 2
    @test stopped.residual == norm(weak * stopped.vector - stopped.value * stopped.vector) == 5e-9
    actions[] = 0
    resolved = GaussletBases._lanczos_ground_state_apply(apply_weak!, 2; v0 = start, maxiter = 2, tol = 1e-12)
    @test resolved.converged && resolved.iterations == 2 && actions[] == 3
    @test resolved.value ≈ eigmin(Symmetric(weak)) atol = 1e-12 rtol = 0
    @test resolved.residual <= 1e-12 && norm(weak * resolved.vector - resolved.value * resolved.vector) <= 1e-12
    sector = GaussletBases._lanczos_ground_state_apply(
        (out, v) -> mul!(out, Diagonal([-1.0, -2.0]), v), 2; v0 = start, tol = 1e-12)
    @test sector.converged && sector.iterations == 1 && sector.value == -1.0 && sector.residual == 0.0
    for kwargs in ((; krylovdim = 1), (; maxiter = 0), (; tol = 0.0))
        @test_throws ArgumentError lanczos_ground_state(problem; kwargs...)
    end
    @test_throws DimensionMismatch lanczos_ground_state(problem; v0 = zeros(size(problem.hamiltonian, 1) - 1))
    @test_throws ArgumentError lanczos_ground_state(problem; v0 = zeros(size(problem.hamiltonian, 1)))
    malformed = AtomicIDATwoElectronProblem(
        problem.operators, problem.orbital_data, problem.orbital_overlap, problem.state_data,
        problem.overlap, problem.one_body, problem.two_body, problem.hamiltonian[:, 1:(end - 1)])
    @test_throws DimensionMismatch lanczos_ground_state(malformed)
end

@testset "Minimal sliced hydrogen chain" begin
    function laplace_quadrature(integrand; step = 0.02, limit = 24.0)
        count = round(Int, 2limit / step)
        total = 0.0
        for index in 0:count
            s = -limit + index * step
            value = exp(s) * integrand(exp(2s))
            total += (index == 0 || index == count ? 0.5 : 1.0) * value
        end
        return 2step * total / sqrt(pi)
    end

    function direct_transverse_density_factor(chain, exponent, a, b)
        transverse = chain.transverse
        value = 0.0
        for p in eachindex(transverse.pair_exponents),
            q in eachindex(transverse.pair_exponents)
            ep = transverse.pair_exponents[p]
            eq = transverse.pair_exponents[q]
            value += transverse.density_coefficients[p, a] *
                transverse.density_coefficients[q, b] * pi^2 /
                (ep * eq + exponent * (ep + eq))
        end
        return value
    end

    function direct_vee(chain, i, j)
        longitudinal = chain.longitudinal
        a = longitudinal.class_indices[i]
        b = longitudinal.class_indices[j]
        delta = longitudinal.centers[i] - longitudinal.centers[j]
        return laplace_quadrature() do exponent
            direct_transverse_density_factor(chain, exponent, a, b) *
                GaussletBases._sliced_longitudinal_pair_factor(
                    longitudinal, delta, exponent) / longitudinal.integral_weight^2
        end
    end

    function direct_transverse_product_factor(chain, exponent, a, b, prefactors)
        transverse = chain.transverse
        value = 0.0
        for p in eachindex(transverse.exponents), q in eachindex(transverse.exponents)
            value += transverse.coefficients[p, a] * transverse.coefficients[q, b] *
                (prefactors[p] * prefactors[q])^2 * pi /
                (transverse.exponents[p] + transverse.exponents[q] + exponent)
        end
        return value
    end

    function direct_h1(chain, i, j)
        longitudinal = chain.longitudinal
        transverse = chain.transverse
        a = longitudinal.class_indices[i]
        b = longitudinal.class_indices[j]
        delta = longitudinal.centers[i] - longitudinal.centers[j]
        distance = abs(longitudinal.lattice_indices[i] - longitudinal.lattice_indices[j])
        midpoint = (longitudinal.centers[i] + longitudinal.centers[j]) / 2
        value = GaussletBases._sliced_longitudinal_pair(longitudinal, delta, true) *
            GaussletBases._sliced_transverse_bilinear(transverse, transverse.overlap, a, b) +
            GaussletBases._sliced_longitudinal_pair(longitudinal, delta, false) *
            GaussletBases._sliced_transverse_bilinear(transverse, transverse.kinetic, a, b)
        prefactors = [GaussletBases.GaussianAnalyticIntegrals.
            polynomial_gaussian_shell_prefactor(exponent, 0)
            for exponent in transverse.exponents]
        for nucleus in chain.nuclei
            value -= laplace_quadrature() do exponent
                direct_transverse_product_factor(chain, exponent, a, b, prefactors) *
                    GaussletBases._sliced_longitudinal_nuclear(
                        longitudinal, distance, midpoint, exponent, nucleus)
            end
        end
        return value
    end

    scalar_allocations(operator, row, column) = @allocated operator[row, column]
    row_allocations(destination, operator, row) = @allocated sliced_row!(destination, operator, row)
    action_allocations(destination, operator, source) = @allocated mul!(destination, operator, source)

    common = (; R = 3.6, phase = 0.0, left_padding = 2.0,
        alignment = :atom_centered, one_body_tolerance = 1e-8,
        interaction_tolerance = 1e-5)
    finite = sliced_hydrogen_chain(2; common..., spacing = 0.2,
        transverse_mode = :finite)
    periodic = sliced_hydrogen_chain(2; common..., spacing = 0.2,
        transverse_mode = :periodic_template)
    periodic_by_count = sliced_hydrogen_chain(2; common..., sites_per_atom = 18,
        transverse_mode = :periodic_template)
    singleton = sliced_hydrogen_chain(1; R = 3.6, phase = 0.0,
        left_padding = 0.0, right_padding = 0.0, alignment = :atom_centered,
        spacing = 0.2, transverse_mode = :finite,
        one_body_tolerance = 1e-8, interaction_tolerance = 1e-5)

    @test finite isa SlicedHydrogenChain
    @test length(finite) == length(periodic) == 39
    @test finite.nuclei == periodic.nuclei == [-1.8, 1.8]
    @test finite.sites_per_atom == periodic.sites_per_atom == 18
    @test finite.longitudinal.centers == periodic.longitudinal.centers
    @test periodic.longitudinal.centers == periodic_by_count.longitudinal.centers
    @test periodic.transverse.coefficients == periodic_by_count.transverse.coefficients
    @test periodic.h1_bands == periodic_by_count.h1_bands
    @test sliced_h1_bandwidth(singleton) == 0
    @test length(singleton) == 1
    @test periodic.longitudinal.prototype_errors[1] < 1e-12
    @test periodic.longitudinal.prototype_errors[2] < 1e-12
    @test periodic.longitudinal.prototype_errors[3] < 1e-12
    @test periodic.diagnostics.longitudinal_overlap_error < 1e-12
    @test periodic.diagnostics.transverse_normalization_error < 1e-12
    @test periodic.diagnostics.periodic_class_error < 1e-12
    @test periodic.diagnostics.omitted_projected_norm < 1e-7
    @test all(periodic.transverse.ranks .>= 1)
    @test all(periodic.transverse.gaps .> periodic.one_body_tolerance)
    @test all(periodic.transverse.coefficients[
        periodic.transverse.phase_pivots[class], class] > 0
        for class in axes(periodic.transverse.coefficients, 2))
    @test finite.coulomb.vee_tail_bound > 0
    @test finite.coulomb.vee_transition_error > 0
    @test finite.coulomb.vee_tail_bound + finite.coulomb.vee_transition_error <
        finite.interaction_tolerance

    finite_h1 = sliced_h1(finite)
    finite_vee = sliced_vee(finite)
    finite_mid = cld(length(finite), 2)
    finite_band = sliced_h1_bandwidth(finite)
    periodic_band = sliced_h1_bandwidth(periodic)
    @test 0 <= finite_band < length(finite)
    @test 0 <= periodic_band < length(periodic)
    @test finite_band < length(finite) - 1
    @test periodic_band < length(periodic) - 1
    @test all(finite_h1[i, j] == 0.0 for j in 1:length(finite),
        i in 1:length(finite) if abs(i - j) > finite_band)
    @test all(sliced_h1(periodic)[i, j] == 0.0 for j in 1:length(periodic),
        i in 1:length(periodic) if abs(i - j) > periodic_band)
    sliced_h1_bandwidth(finite)
    @test @allocated(sliced_h1_bandwidth(finite)) == 0
    @test finite_h1[finite_mid, finite_mid] ≈ direct_h1(finite, finite_mid, finite_mid) atol = 1e-8
    @test finite_vee[finite_mid, finite_mid] ≈ direct_vee(finite, finite_mid, finite_mid) atol = 1e-8
    @test finite_vee[finite_mid, finite_mid + 1] ≈ direct_vee(finite, finite_mid, finite_mid + 1) atol = 1e-8

    for phase in (0.08, -1e-6)
        shifted = sliced_hydrogen_chain(2; R = 3.6, spacing = 0.2, phase,
            left_padding = 36.0, right_padding = 2.0, alignment = :explicit_phase,
            transverse_mode = :finite)
        centers = shifted.longitudinal.centers
        near = argmin(abs.(centers .- first(shifted.nuclei)))
        radius = shifted.coulomb.h1_tail_distance
        @test sliced_h1_bandwidth(shifted) >= 1
        @test isapprox(centers[near] - first(shifted.nuclei), phase; atol = 1e-14, rtol = 0)
        @test all(abs.(centers[near] .- shifted.nuclei) .<= radius)
        midpoint = (centers[near] + centers[near + 1]) / 2
        @test all(abs.(midpoint .- shifted.nuclei) .<= radius)
        @test all(abs.(first(centers) .- shifted.nuclei) .> radius)
        for (i, j) in ((near, near), (near, near + 1), (1, 1))
            @test sliced_h1(shifted)[i, j] ≈ direct_h1(shifted, i, j) atol = 1e-8 rtol = 0
        end
    end

    h10 = sliced_hydrogen_chain(10; common..., spacing = 0.2,
        transverse_mode = :periodic_template)
    h1 = sliced_h1(h10)
    vee = sliced_vee(h10)
    n = length(h10)
    mid = cld(n, 2)
    dense_h1 = Matrix(h1)
    dense_vee = Matrix(vee)
    @test n == 183
    @test all(isfinite, dense_h1)
    @test all(isfinite, dense_vee)
    @test dense_h1 ≈ dense_h1' atol = 1e-12 rtol = 0
    @test dense_vee ≈ dense_vee' atol = 1e-12 rtol = 0
    @test minimum(diag(dense_vee)) > 0
    @test h1[1, 1] ≈ direct_h1(h10, 1, 1) atol = 1e-8
    @test h1[mid, mid] ≈ direct_h1(h10, mid, mid) atol = 1e-8
    @test vee[mid, mid] ≈ direct_vee(h10, mid, mid) atol = 1e-8
    @test vee[mid, mid + 1] ≈ direct_vee(h10, mid, mid + 1) atol = 1e-8
    @test vee[1, n] ≈ direct_vee(h10, 1, n) atol = 1e-8
    @test vee[mid, mid + 18] == vee[mid + 18, mid + 36]
    @test h10.coulomb.h1_offband_bound + h10.coulomb.h1_tail_bound +
        h10.coulomb.h1_transition_error < h10.one_body_tolerance

    row = zeros(n)
    source = sin.(collect(1:n))
    destination = zeros(n)
    sliced_row!(row, h1, mid)
    @test row == dense_h1[mid, :]
    sliced_row!(row, vee, mid)
    @test row == dense_vee[mid, :]
    @test sliced_row!(Vector{Any}(undef, n), vee, mid) == dense_vee[mid, :]
    mul!(destination, h1, source)
    @test destination ≈ dense_h1 * source atol = 1e-11 rtol = 1e-12
    mul!(destination, vee, source)
    @test destination ≈ dense_vee * source atol = 1e-11 rtol = 1e-12
    # Vectors that are not numbered from 1 stop, because the loops do not check their places.
    from_two(v) = view([0.0; v], Base.IdentityUnitRange(2:(n + 1)))
    for operator in (h1, vee)
        @test_throws ArgumentError sliced_row!(from_two(row), operator, mid)
        @test_throws ArgumentError mul!(zeros(n), operator, from_two(source))
        @test_throws ArgumentError mul!(from_two(row), operator, source)
    end
    @test scalar_allocations(h1, mid, mid) == 0
    @test scalar_allocations(vee, mid, mid) == 0
    @test row_allocations(row, h1, mid) == 0
    @test row_allocations(row, vee, mid) == 0
    @test action_allocations(destination, h1, source) == 0
    @test action_allocations(destination, vee, source) == 0

    h1000 = sliced_hydrogen_chain(1000; common..., spacing = 0.2,
        transverse_mode = :periodic_template)
    @test length(h1000) == 18_003
    @test Base.summarysize(h1000) < 10_000_000
    @test size(h1000.h1_bands, 2) == length(h1000)
    @test size(h1000.coulomb.periodic_blocks) == (18, 18, 1003)
    @test h1000.diagnostics.retained_bytes < Base.summarysize(h1000)
    @test maximum(h1000.longitudinal.centers) - minimum(h1000.longitudinal.centers) > 3500

    @test_throws ArgumentError sliced_hydrogen_chain(0; common..., spacing = 0.2)
    @test_throws ArgumentError sliced_hydrogen_chain(2; common..., spacing = 0.2,
        sites_per_atom = 18)
    @test_throws ArgumentError sliced_hydrogen_chain(2; common..., spacing = 0.19)
    @test_throws ArgumentError sliced_hydrogen_chain(2; common..., spacing = 0.2,
        phase = 0.1)
    @test_throws ArgumentError sliced_hydrogen_chain(2; common..., spacing = 0.2,
        boundary = :periodic)
    @test_throws ArgumentError sliced_hydrogen_chain(2; common..., spacing = 0.2,
        basis_name = "STO-3G")
    @test_throws ArgumentError sliced_hydrogen_chain(2; common..., spacing = 0.2,
        one_body_tolerance = 0.0)
    identity2 = Matrix{Float64}(I, 2, 2)
    @test_throws ArgumentError GaussletBases._sliced_transverse_vector(0.0, Float64[],
        [1.0, 2.0], ones(2), ones(2), identity2, identity2, identity2, 1e-8)
    @test_throws ArgumentError GaussletBases._sliced_longitudinal(0.2,
        [-0.2, 0.0, 0.2], [-1, 0, 1], [1, 2, 3], 1.0)
    @test_throws ArgumentError sliced_hydrogen_chain(2; common..., spacing = 0.2,
        interaction_tolerance = 1e-30)
end
