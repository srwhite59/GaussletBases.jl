# The order of the harmonics in the two kinds of files: l = 0, then falling l, each with m = 0, -1, 1, -2, 2, ...; and by m in this order, then by l.
# Both functions return the places of the orbitals and of the harmonics.
function _atomic_sliced_permutation(ops::AtomicIDAOperators)
    order = sortperm(ops.one_body.channels.channel_data; by = channel -> (channel.l != 0, -channel.l, abs(channel.m), channel.m))
    return _radial_major_permutation(ops, order), order
end
function _atomic_hamv6_permutation(ops::AtomicIDAOperators)
    order = sortperm(ops.one_body.channels.channel_data; by = channel -> (abs(channel.m), channel.m, channel.l))
    return _radial_major_permutation(ops, order), order
end

# The matrix cut into blocks of `blocksize` rows and columns, each as the list of its elements above `threshold`. A block of V is written as a
# diagonal matrix between pairs of orbitals (`pairs = true`).
function _coo_blocks(matrix::Matrix{Float64}, blocksize::Int; threshold::Real, pairs::Bool = false)
    function block(n, m)
        part = view(matrix, (n - 1) * blocksize .+ (1:blocksize), (m - 1) * blocksize .+ (1:blocksize))
        places = [(row, col) for row in 1:blocksize for col in 1:blocksize if abs(part[row, col]) > threshold]
        pair_index = [(row - 1) * blocksize + col for (row, col) in places]
        return (rows = pairs ? pair_index : first.(places), cols = pairs ? copy(pair_index) : last.(places),
            vals = [part[row, col] for (row, col) in places])
    end
    nblocks = size(matrix, 1) ÷ blocksize
    return [[block(n, m) for m in 1:nblocks] for n in 1:nblocks]
end

function _atomic_onebody_component_matrices(ops::AtomicIDAOperators)
    T, Vnuc = zero(ops.one_body.hamiltonian), zero(ops.one_body.hamiltonian)
    for (index, channel) in enumerate(ops.one_body.channels.channel_data)
        range = channel_range(ops, index)
        T[range, range] = ops.radial_operators.kinetic + centrifugal(ops.radial_operators, channel.l)
        Vnuc[range, range] = ops.radial_operators.nuclear
    end
    return (; H1 = ops.one_body.hamiltonian, T, Vnuc)
end

function _atomic_sliced_payload_impl(
    ops::AtomicIDAOperators;
    orbital_perm::Vector{Int},
    channel_perm::Vector{Int},
    within_slice::AbstractString,
    ordering_description::AbstractString,
    orbital_ordering::AbstractString,
    producer_entrypoint::AbstractString,
    consumer_shape::AbstractString,
    format_name::AbstractString,
    threshold::Real = 0.0,
    nelec::Union{Nothing,Int} = nothing,
    meta = nothing,
)
    ordered_channels = ops.one_body.channels.channel_data[channel_perm]
    nchannels = length(ordered_channels)
    nradial = size(ops.radial_operators.overlap, 1)
    norb = nchannels * nradial
    blocks(matrix) = _coo_blocks(matrix[orbital_perm, orbital_perm], nchannels; threshold)
    H1, T, Vnuc = _atomic_onebody_component_matrices(ops)
    Vee = atomic_ida_density_interaction_matrix(ops; ordering = orbital_perm)
    m_by_slice = [[channel.m for channel in ordered_channels] for _ in 1:nradial]
    l_by_slice = [[channel.l for channel in ordered_channels] for _ in 1:nradial]

    layout_values = Dict{String,Any}(
        "nslices" => nradial,
        "dims" => fill(nchannels, nradial),
        "offs" => collect(1:nchannels:(norb + 1)),
        "slice_coord" => copy(ops.radial_operators.shell_centers_r),
        "slice_index" => collect(1:nradial),
    )
    basis_values = Dict{String,Any}(
        "m_by_slice" => m_by_slice,
        "l_by_slice" => l_by_slice,
        "m_flat" => vcat(m_by_slice...),
        "l_flat" => vcat(l_by_slice...),
        "labels_by_slice" => [["r=$(slice),l=$(channel.l),m=$(channel.m)" for channel in ordered_channels] for slice in 1:nradial],
    )
    ordering_values = Dict{String,Any}(
        "major" => "slice_major",
        "slice_meaning" => "radial_shell",
        "within_slice" => within_slice,
        "description" => ordering_description,
        "permutation_from_in_memory" => copy(orbital_perm),
    )
    onebody_values = Dict{String,Any}(
        "stored" => "coo",
        "is_hermitian" => true,
        "decomposition" => "H1blocks = Tblocks + Vnucblocks, with Tblocks including the centrifugal contribution",
        "H1blocks" => blocks(H1),
        "Tblocks" => blocks(T),
        "Vnucblocks" => blocks(Vnuc),
    )
    twobody_values = Dict{String,Any}(
        "stored" => "coo_all",
        "convention" => "density_density_pairdiag_v1",
        "symmetry" => "pair_diagonal_density_density",
        "description" => "pair-diagonal COO blocks encoding the current two-index IDA density-density interaction model",
        "Vblocks" => _coo_blocks(Vee, nchannels; threshold, pairs = true),
    )

    meta_values = _atomic_export_meta_values(
        ops;
        producer_entrypoint = producer_entrypoint,
        interaction_model = "density_density_ida",
        interaction_detail = "two_index_ida_pair_diagonal",
        extra_values = Dict{String,Any}(
            "format" => format_name,
            "consumer_shape" => consumer_shape,
            "onebody_model" => "H1 = Tblocks + Vnucblocks, with centrifugal included in Tblocks",
            "twobody_encoding" => "pair_diagonal_density_density",
            "slice_kind" => "radial_shell",
            "slice_coord_kind" => "physical_radial_center",
            "slice_index_kind" => "radial_index",
            "orbital_ordering" => orbital_ordering,
            "norb" => norb,
            "nelec" => something(nelec, 0),
            "has_nelec" => nelec !== nothing,
            "permutation_from_in_memory" => orbital_perm,
        ),
        meta = meta,
    )

    return (; layout_values, basis_values, ordering_values, onebody_values, twobody_values, meta_values)
end

"""
    sliced_ham_payload(ops; nelec = nothing, meta = nothing, threshold = 0.0)

What [`write_sliced_ham_jld2`](@ref) writes, without a file. Each group of the file is a dictionary: `layout_values`, `basis_values`, `ordering_values`,
`onebody_values`, `twobody_values` and `meta_values`. The interaction is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the radial functions.
"""
function sliced_ham_payload(
    ops::AtomicIDAOperators;
    nelec::Union{Nothing,Int} = nothing,
    meta = nothing,
    threshold::Real = 0.0,
)
    orbital_perm, channel_perm = _atomic_sliced_permutation(ops)
    return _atomic_sliced_payload_impl(
        ops;
        orbital_perm,
        channel_perm,
        within_slice = "l0_desc_mzigzag",
        ordering_description = "slice-major by radial index; within slice l=0 first, then descending l with m-zigzag order",
        orbital_ordering = "slice_major_by_radial_index_then_l0_desc_mzigzag",
        producer_entrypoint = "GaussletBases.write_sliced_ham_jld2",
        consumer_shape = "slicedmrgutils.HamIO",
        format_name = "atomic_ida_sliced_v1",
        threshold,
        nelec,
        meta,
    )
end

"""
    atomic_hamv6_payload(ops; nelec = nothing, meta = nothing, threshold = 0.0)

What [`write_atomic_hamv6_jld2`](@ref) writes, without a file, with the fields of [`sliced_ham_payload`](@ref). The interaction is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the radial functions.
"""
function atomic_hamv6_payload(
    ops::AtomicIDAOperators;
    nelec::Union{Nothing,Int} = nothing,
    meta = nothing,
    threshold::Real = 0.0,
)
    orbital_perm, channel_perm = _atomic_hamv6_permutation(ops)
    return _atomic_sliced_payload_impl(
        ops;
        orbital_perm,
        channel_perm,
        within_slice = "mzigzag_then_l",
        ordering_description = "slice-major; within slice m=0,-1,+1,-2,+2,...; for each m, l increasing",
        orbital_ordering = "slice_major_by_radial_index_then_mzigzag_then_l",
        producer_entrypoint = "GaussletBases.write_atomic_hamv6_jld2",
        consumer_shape = "slicedmrgutils.HamIO/HamV6",
        format_name = "atomic_hamv6_v1",
        threshold,
        nelec,
        meta,
    )
end

"""
    write_atomic_hamv6_jld2(path, ops; nelec = nothing, meta = nothing, threshold = 0.0)

Saves an atom like [`write_sliced_ham_jld2`](@ref), with the harmonics of each radial function in the order that the program `HamV6`
expects: by m, in the order 0, −1, 1, −2, 2, …, and by l for the same m. With p, d, … functions the file lacks part of the interaction, as
[`write_fullida_dense_jld2`](@ref) explains.
"""
write_atomic_hamv6_jld2(path::AbstractString, ops::AtomicIDAOperators; options...) =
    _write_sliced_payload(path, atomic_hamv6_payload(ops; options...))

"""
    write_sliced_ham_jld2(path, ops; nelec = nothing, meta = nothing, threshold = 0.0)

Saves an atom from [`atomic_ida_operators`](@ref) in a JLD2 file for programs that go through the radial functions one after the other, such
as `slicedmrgutils` (`HamIO.jl`). The matrices are cut into blocks, one for each pair of radial functions, and each block lists its elements
above `threshold` in size. The groups in the file are `layout`, `basis`, `ordering`, `onebody`, `twobody` and `meta`. A file that exists is
overwritten.

The interaction has two indices and is [already divided by the integrals](@ref "Is V divided by the integrals?") of the radial functions.
With p, d, … functions the file lacks part of it, as [`write_fullida_dense_jld2`](@ref) explains.
"""
write_sliced_ham_jld2(path::AbstractString, ops::AtomicIDAOperators; options...) =
    _write_sliced_payload(path, sliced_ham_payload(ops; options...))

function _write_sliced_payload(path::AbstractString, data)
    jldopen(path, "w") do file
        for group in ("layout", "basis", "ordering", "onebody", "twobody", "meta")
            _write_prefixed_values!(file, group, getproperty(data, Symbol(group, "_values")))
        end
    end
    return path
end
