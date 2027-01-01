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

Base.show(io::IO, channel::YlmChannel) = print(io, "YlmChannel(l=", channel.l, ", m=", channel.m, ")")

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

Base.show(io::IO, channels::YlmChannelSet) = print(io, "YlmChannelSet(lmax=", channels.lmax, ", nchannels=", length(channels), ")")

_maximum_l(channels::YlmChannelSet) = maximum((channel.l for channel in channels.channel_data); init = -1)

"""
    ylm_channels(lmax)

All harmonics (l, m) with l from 0 to `lmax` and m from −l to l, first by l, then by m.
"""
function ylm_channels(lmax::Int)
    lmax >= 0 || throw(ArgumentError("ylm_channels requires lmax >= 0"))
    return YlmChannelSet(lmax, [YlmChannel(l, m) for l in 0:lmax for m in -l:l])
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

Base.show(io::IO, ops::AtomicOneBodyOperators) =
    print(io, "AtomicOneBodyOperators(nchannels=", length(ops.channels), ", matrix_size=", size(ops.hamiltonian), ")")

# A harmonic is named by its numbers (l, m) or by its place in the list.
const _ChannelOrIndex = Union{Int, YlmChannel}
_channel_index(channels::YlmChannelSet, index::Int) = index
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
channel_range(ops::AtomicOneBodyOperators, channel::_ChannelOrIndex) = ops.channel_ranges[_channel_index(ops.channels, channel)]

"""
    channel_hamiltonian(radial_operators::RadialAtomicOperators, channel::YlmChannel)

The radial Hamiltonian for one harmonic: kinetic energy, attraction to the nucleus and centrifugal term.
"""
channel_hamiltonian(radial_ops::RadialAtomicOperators, channel::YlmChannel) =
    radial_ops.kinetic + radial_ops.nuclear + centrifugal(radial_ops, channel.l)

"""
    channel_hamiltonian(operators::AtomicOneBodyOperators, index)
    channel_hamiltonian(operators::AtomicOneBodyOperators, channel::YlmChannel)

The part of h that belongs to one harmonic.
"""
function channel_hamiltonian(ops::AtomicOneBodyOperators, channel::_ChannelOrIndex)
    block = channel_range(ops, channel)
    return ops.hamiltonian[block, block]
end

"""
    channel_overlap(operators, index)
    channel_overlap(operators, channel::YlmChannel)

The part of the overlap matrix that belongs to one harmonic.
"""
function channel_overlap(ops::AtomicOneBodyOperators, channel::_ChannelOrIndex)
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
    nradial = size(radial_ops.overlap, 1)
    maximum_l = _maximum_l(channels)
    maximum_l < length(radial_ops.centrifugal_data) || throw(ArgumentError("angular channels require radial centrifugal data through l = " *
        "$(maximum_l), but the supplied RadialAtomicOperators only contain data through l = $(length(radial_ops.centrifugal_data) - 1)"))

    channel_ranges = [((i - 1) * nradial + 1):(i * nradial) for i in 1:length(channels)]
    overlap, hamiltonian = (zeros(Float64, nradial * length(channels), nradial * length(channels)) for _ in 1:2)
    for (block, channel) in zip(channel_ranges, channels.channel_data)
        overlap[block, block] = radial_ops.overlap
        hamiltonian[block, block] = channel_hamiltonian(radial_ops, channel)
    end
    return AtomicOneBodyOperators(channels, channel_ranges, overlap, hamiltonian)
end

atomic_one_body_operators(radial_ops::RadialAtomicOperators; lmax::Int) = atomic_one_body_operators(radial_ops, ylm_channels(lmax))
