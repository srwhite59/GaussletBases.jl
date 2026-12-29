"""
    YlmChannel(l, m)

The numbers (l, m) of a spherical harmonic. The functions for atoms in spherical harmonics (`atomic_ida_operators` and what is built on it)
use complex harmonics. The angular gausslets use the real ones of [`real_spherical_harmonic`](@ref).
"""
struct YlmChannel
    l::Int
    m::Int

    function YlmChannel(l::Int, m::Int)
        l >= 0 || throw(ArgumentError("YlmChannel requires l >= 0"))
        abs(m) <= l || throw(ArgumentError("YlmChannel requires |m| <= l"))
        return new(l, m)
    end
end

Base.:(==)(a::YlmChannel, b::YlmChannel) = a.l == b.l && a.m == b.m
Base.hash(channel::YlmChannel, h::UInt) = hash((channel.l, channel.m), h)

function Base.show(io::IO, channel::YlmChannel)
    print(io, "YlmChannel(l=", channel.l, ", m=", channel.m, ")")
end

"""
    YlmChannelSet

All harmonics up to some l, in the order of [`ylm_channels`](@ref).
"""
struct YlmChannelSet
    lmax::Int
    channel_data::Vector{YlmChannel}
end

Base.length(channels::YlmChannelSet) = length(channels.channel_data)
Base.firstindex(channels::YlmChannelSet) = firstindex(channels.channel_data)
Base.lastindex(channels::YlmChannelSet) = lastindex(channels.channel_data)
Base.getindex(channels::YlmChannelSet, index::Integer) = channels.channel_data[index]
Base.iterate(channels::YlmChannelSet, state...) = iterate(channels.channel_data, state...)

function Base.show(io::IO, channels::YlmChannelSet)
    print(io, "YlmChannelSet(lmax=", channels.lmax, ", nchannels=", length(channels), ")")
end

_maximum_l(channels::YlmChannelSet) = isempty(channels.channel_data) ? -1 : maximum(channel.l for channel in channels.channel_data)

"""
    ylm_channels(lmax)

All harmonics (l, m) with l from 0 to `lmax` and m from −l to l, first by l, then by m.
"""
function ylm_channels(lmax::Int)
    lmax >= 0 || throw(ArgumentError("ylm_channels requires lmax >= 0"))
    channel_data = YlmChannel[YlmChannel(l, m) for l in 0:lmax for m in -l:l]
    return YlmChannelSet(lmax, channel_data)
end

"""
    AtomicOneBodyOperators

What [`atomic_one_body_operators`](@ref) returns. `hamiltonian` is h for one electron in all functions (radial function times harmonic), and
`overlap` their overlap matrix. All radial functions of the first harmonic come first, then those of the next.
"""
struct AtomicOneBodyOperators
    channels::YlmChannelSet
    channel_ranges::Vector{UnitRange{Int}}
    overlap::Matrix{Float64}
    hamiltonian::Matrix{Float64}
end

function Base.show(io::IO, ops::AtomicOneBodyOperators)
    print(
        io,
        "AtomicOneBodyOperators(nchannels=",
        length(ops.channels),
        ", matrix_size=",
        size(ops.hamiltonian),
        ")",
    )
end

function _channel_index(channels::YlmChannelSet, channel::YlmChannel)
    index = findfirst(==(channel), channels.channel_data)
    index === nothing && throw(ArgumentError("channel $(channel) is not present in the supplied YlmChannelSet"))
    return index
end

"""
    channel_range(operators, index)
    channel_range(operators, channel::YlmChannel)

The rows and columns of the matrices that belong to one harmonic.
"""
function channel_range(ops::AtomicOneBodyOperators, index::Int)
    index in eachindex(ops.channel_ranges) || throw(BoundsError(ops.channel_ranges, index))
    return ops.channel_ranges[index]
end

function channel_range(ops::AtomicOneBodyOperators, channel::YlmChannel)
    return ops.channel_ranges[_channel_index(ops.channels, channel)]
end

"""
    channel_hamiltonian(radial_operators::RadialAtomicOperators, channel::YlmChannel)

The radial Hamiltonian for one harmonic: kinetic energy, attraction to the nucleus and centrifugal term.
"""
function channel_hamiltonian(radial_ops::RadialAtomicOperators, channel::YlmChannel)
    return radial_ops.kinetic + radial_ops.nuclear + centrifugal(radial_ops, channel.l)
end

"""
    channel_hamiltonian(operators::AtomicOneBodyOperators, index)
    channel_hamiltonian(operators::AtomicOneBodyOperators, channel::YlmChannel)

The part of h that belongs to one harmonic.
"""
function channel_hamiltonian(ops::AtomicOneBodyOperators, index::Int)
    block = channel_range(ops, index)
    return ops.hamiltonian[block, block]
end

function channel_hamiltonian(ops::AtomicOneBodyOperators, channel::YlmChannel)
    block = channel_range(ops, channel)
    return ops.hamiltonian[block, block]
end

"""
    channel_overlap(operators, index)
    channel_overlap(operators, channel::YlmChannel)

The part of the overlap matrix that belongs to one harmonic.
"""
function channel_overlap(ops::AtomicOneBodyOperators, index::Int)
    block = channel_range(ops, index)
    return ops.overlap[block, block]
end

function channel_overlap(ops::AtomicOneBodyOperators, channel::YlmChannel)
    block = channel_range(ops, channel)
    return ops.overlap[block, block]
end

"""
    atomic_one_body_operators(radial_operators; lmax)
    atomic_one_body_operators(radial_operators, channels::YlmChannelSet)

h for one electron in an atom, in radial functions times all harmonics up to `lmax`. `radial_operators` comes from
[`atomic_operators`](@ref). The result has the fields `hamiltonian` and `overlap`. The nucleus attracts the same way in all directions, so h
does not connect different harmonics.

```julia
stretch = AsinhMapping(c = 0.1, s = 0.2)
radial = build_basis(RadialBasisSpec(:G10; rmax = 30.0, mapping = stretch))
matrices = atomic_operators(radial, radial_quadrature(radial); Z = 1.0, lmax = 1)
hydrogen = atomic_one_body_operators(matrices; lmax = 1)
hydrogen.hamiltonian                 # its lowest eigenvalue is -0.5 Ha, to about 1e-9
```
"""
function atomic_one_body_operators(radial_ops::RadialAtomicOperators, channels::YlmChannelSet)
    radial_dim = size(radial_ops.overlap, 1)
    nchannels = length(channels)
    total_dim = radial_dim * nchannels
    maximum_l = _maximum_l(channels)
    maximum_l < length(radial_ops.centrifugal_data) ||
        throw(
            ArgumentError(
                "angular channels require radial centrifugal data through l = $(maximum_l), " *
                "but the supplied RadialAtomicOperators only contain data through l = $(length(radial_ops.centrifugal_data) - 1)",
            ),
        )

    overlap = zeros(Float64, total_dim, total_dim)
    hamiltonian = zeros(Float64, total_dim, total_dim)
    channel_ranges = Vector{UnitRange{Int}}(undef, nchannels)

    for i in eachindex(channels.channel_data)
        block = ((i - 1) * radial_dim + 1):(i * radial_dim)
        channel_ranges[i] = block
        overlap[block, block] = radial_ops.overlap
        hamiltonian[block, block] = channel_hamiltonian(radial_ops, channels[i])
    end

    return AtomicOneBodyOperators(channels, channel_ranges, overlap, hamiltonian)
end

function atomic_one_body_operators(radial_ops::RadialAtomicOperators; lmax::Int)
    return atomic_one_body_operators(radial_ops, ylm_channels(lmax))
end
