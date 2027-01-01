"""
    AtomicOrbital

One function of an atom, a radial function times a harmonic: `radial_index` is the number of the radial function, `channel.l` and
`channel.m` are those of the harmonic, and `index` is its place in the matrices. [`orbitals`](@ref) lists them.
"""
struct AtomicOrbital
    index::Int
    channel::YlmChannel
    radial_index::Int

    function AtomicOrbital(index::Int, channel::YlmChannel, radial_index::Int)
        index >= 1 || throw(ArgumentError("AtomicOrbital requires index >= 1"))
        radial_index >= 1 || throw(ArgumentError("AtomicOrbital requires radial_index >= 1"))
        return new(index, channel, radial_index)
    end
end

Base.show(io::IO, orbital::AtomicOrbital) = print(io, "AtomicOrbital(index=", orbital.index, ", channel=", orbital.channel,
    ", radial_index=", orbital.radial_index, ")")

"""
    AtomicIDAOperators

What [`atomic_ida_operators`](@ref) returns: h, and the repulsion between the electrons as a radial and an angular part.
"""
struct AtomicIDAOperators{A <: AbstractDiagonalApproximation}
    one_body::AtomicOneBodyOperators
    radial_operators::RadialAtomicOperators{A}
    gaunt_table::GauntTable{Float64}
    angular_sectors::AngularKernelSectors
    channel_lookup::Dict{Tuple{Int,Int},Int}
    orbital_data::Vector{AtomicOrbital}
end

Base.show(io::IO, ops::AtomicIDAOperators) = print(io, "AtomicIDAOperators(nchannels=", length(ops.one_body.channels),
    ", norbitals=", length(ops.orbital_data), ", Lmax=", gaunt_Lmax(ops.gaunt_table), ")")

orbitals(ops::AtomicIDAOperators) = ops.orbital_data

channel_range(ops::AtomicIDAOperators, channel::_ChannelOrIndex) = channel_range(ops.one_body, channel)
channel_hamiltonian(ops::AtomicIDAOperators, channel::_ChannelOrIndex) = channel_hamiltonian(ops.one_body, channel)
channel_overlap(ops::AtomicIDAOperators, channel::_ChannelOrIndex) = channel_overlap(ops.one_body, channel)
radial_multipole(ops::AtomicIDAOperators, L::Int) = multipole(ops.radial_operators, L)

function _check_gaunt_L(ops::AtomicIDAOperators, L::Int, name)
    L >= 0 || throw(ArgumentError("$name requires L >= 0"))
    L <= gaunt_Lmax(ops.gaunt_table) || throw(BoundsError(ops.gaunt_table.blocks, L + 1))
end

function gaunt_tensor(ops::AtomicIDAOperators, L::Int)
    _check_gaunt_L(ops, L, "gaunt_tensor")
    nchannels = length(ops.one_body.channels)
    tensor = zeros(Float64, nchannels, nchannels, 2 * L + 1)
    for (slot, entries) in enumerate(_gaunt_entries_by_M(ops.gaunt_table, ops.channel_lookup, L)), (left, right, value) in entries
        tensor[left, right, slot] = value
    end
    return tensor
end

function angular_kernel(ops::AtomicIDAOperators, L::Int)
    _check_gaunt_L(ops, L, "angular_kernel")
    sectors = ops.angular_sectors
    m, gaunt = sectors.m, sectors.gaunt[L + 1]
    kernel = zeros(ntuple(_ -> length(m), 4))
    # An element that is not zero is the product of a Gaunt coefficient for M and one for -M.
    pairs_for_M = [Tuple.(findall((m .- m' .== M) .& .!iszero.(gaunt))) for M in -L:L]
    for (of_one, of_other) in zip(pairs_for_M, reverse(pairs_for_M)), (beta, betap) in of_other, (alpha, alphap) in of_one
        kernel[alpha, alphap, beta, betap] = _angular_kernel_sector_value(sectors, L, alpha, beta, alphap, betap)
    end
    return kernel
end

function gaunt_coefficient(ops::AtomicIDAOperators, L::Int, M::Int, left::YlmChannel, right::YlmChannel)
    L >= 0 || throw(ArgumentError("gaunt_coefficient requires L >= 0"))
    abs(M) <= L || throw(ArgumentError("gaunt_coefficient requires |M| <= L"))
    return gaunt_value(ops.gaunt_table, L, left.l, left.m, right.l, right.m, M)
end

"""
    atomic_ida_operators(radial_operators; lmax)
    atomic_ida_operators(radial_operators, channels::YlmChannelSet)

An atom with several electrons, in radial functions times all harmonics up to `lmax`, or times those in `channels`. `radial_operators` comes from
[`atomic_operators`](@ref) and must have the same `lmax` or a larger one. The result is what [`uhf_scf`](@ref) and
[`atomic_ida_two_electron_problem`](@ref) need. It holds

- h for one electron, as [`atomic_one_body_operators`](@ref) makes it: `one_body.hamiltonian`,
- the radial part of the repulsion for each L, [already divided by the integrals](@ref "Is V divided by the integrals?"), see
  [`radial_multipole`](@ref),
- the angular part, from integrals over three harmonics (Gaunt coefficients), see [`angular_kernel`](@ref).
"""
function atomic_ida_operators(radial_ops::RadialAtomicOperators, channels::YlmChannelSet)
    maximum_l = _maximum_l(channels)
    maximum_l >= 0 || throw(ArgumentError("atomic_ida_operators requires at least one channel"))
    2 * maximum_l < length(radial_ops.multipole_data) || throw(ArgumentError("interacting atomic assembly requires radial multipoles through " *
        "L = $(2 * maximum_l), but the supplied RadialAtomicOperators only contain data through L = $(length(radial_ops.multipole_data) - 1)"))

    one_body = atomic_one_body_operators(radial_ops, channels)
    gaunt_table = build_gaunt_table(maximum_l; Lmax = 2 * maximum_l, atol = 1.0e-14, basis = :complex)
    lookup = Dict((channel.l, channel.m) => index for (index, channel) in enumerate(channels.channel_data))
    angular_sectors = _build_angular_kernel_sectors(gaunt_table, channels, lookup)
    nradial = size(radial_ops.overlap, 1)
    orbital_data = [AtomicOrbital((index - 1) * nradial + r, channel, r) for (index, channel) in enumerate(channels.channel_data) for r in 1:nradial]
    return AtomicIDAOperators(one_body, radial_ops, gaunt_table, angular_sectors, lookup, orbital_data)
end

atomic_ida_operators(radial_ops::RadialAtomicOperators; lmax::Int) = atomic_ida_operators(radial_ops, ylm_channels(lmax))
