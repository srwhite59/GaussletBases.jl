function _normalize_meta_dict(meta)
    meta === nothing && return Dict{String,Any}()
    meta isa Union{NamedTuple,AbstractDict} || throw(ArgumentError("meta must be nothing, a NamedTuple, or an AbstractDict"))
    return Dict{String,Any}(string(key) => value for (key, value) in pairs(meta))
end

function _write_prefixed_values!(file, prefix::AbstractString, values::AbstractDict{String,Any})
    for (key, value) in values
        file[string(prefix, "/", key)] = value
    end
    return nothing
end

# How far the radial functions were asked to reach: `rmax`, or the number of functions.
_public_extent(spec::RadialBasisSpec) = Dict{String,Any}(
    "public_extent_kind" => spec.rmax === nothing ? "count" : "rmax",
    "public_rmax" => something(spec.rmax, NaN),
    "public_count" => something(spec.count, 0),
    "has_public_rmax" => spec.rmax !== nothing,
    "has_public_count" => spec.count !== nothing,
)

# How the radial basis was made
function _radial_basis_manifest(spec::RadialBasisSpec)
    stretch = spec.mapping_value
    a, c, s, tail_spacing = stretch isa AsinhMapping ? (stretch.a, stretch.a * stretch.s, stretch.s, stretch.tail_spacing) : (NaN, NaN, NaN, NaN)
    values = Dict{String,Any}(
        "manifest/source/basis_spec_type" => "RadialBasisSpec",
        "manifest/source/basis_family" => string(spec.family_value.name),
        "manifest/source/reference_spacing" => spec.reference_spacing,
        "manifest/source/tails" => spec.tails,
        "manifest/source/odd_even_kmax" => spec.odd_even_kmax,
        "manifest/source/supplement_kind" => "xgaussian",
        "manifest/source/supplement_count" => length(spec.xgaussians),
        "manifest/source/supplement/xgaussian_alphas" => Float64[xgaussian.alpha for xgaussian in spec.xgaussians],
        "manifest/source/mapping/type" => string(nameof(typeof(stretch))),
        "manifest/source/mapping/a" => a,
        "manifest/source/mapping/c" => c,
        "manifest/source/mapping/s" => s,
        "manifest/source/mapping/tail_spacing" => tail_spacing,
    )
    return merge!(values, Dict("manifest/source/$key" => value for (key, value) in _public_extent(spec)))
end

function _atomic_source_manifest(ops::AtomicIDAOperators)
    source = ops.radial_operators.source_manifest
    spec = source.basis_spec
    channels = ops.one_body.channels
    alphas = Float64[xgaussian.alpha for xgaussian in spec.xgaussians]
    return merge!(_radial_basis_manifest(spec), Dict{String,Any}(
        "manifest/source/branch" => "atomic_ida",
        "manifest/source/model" => "radial_atomic_ida",
        "manifest/source/atomic_charge" => source.nuclear_charge,
        "manifest/source/basis_description" => "RadialBasisSpec($(_extent(spec)), family=$(spec.family_value.name))",
        "manifest/source/supplement_description" =>
            isempty(alphas) ? "none" : "XGaussian(alpha=$(join(string.(alphas), ",")))",
        "manifest/source/radial_dimension" => size(ops.radial_operators.overlap, 1),
        "manifest/source/channel_count" => length(channels),
        "manifest/source/channel_lmax" => channels.lmax,
        "manifest/source/channel_l" => Int[channel.l for channel in channels],
        "manifest/source/channel_m" => Int[channel.m for channel in channels],
        "manifest/source/channel_convention" =>
            issorted((channel.l, channel.m) for channel in collect(channels)) ? "ylm_channels_increasing_l_then_m" : "ylm_channels_as_listed",
        "manifest/source/mapping/is_identity" => spec.mapping_value isa IdentityMapping,
    ))
end

function _atomic_export_meta_values(
    ops::AtomicIDAOperators;
    producer_entrypoint::AbstractString,
    interaction_model::AbstractString,
    interaction_detail::AbstractString,
    extra_values::AbstractDict{String,Any} = Dict{String,Any}(),
    meta = nothing,
)
    source = ops.radial_operators.source_manifest
    meta_values = _normalize_meta_dict(meta)
    complete = length(ops.one_body.channels) == 1
    complete || @warn "This Hamiltonian holds only the part of the interaction in which each electron keeps its l and m. " *
        "It lacks exchange between different harmonics and all angular correlation."
    merge!(
        meta_values,
        Dict{String,Any}(
            "Z" => source.nuclear_charge,
            "producer" => producer_entrypoint,
            "producer_type" => "AtomicIDAOperators",
            "source_branch" => "atomic_ida",
            "source_model" => "radial_atomic_ida",
            "interaction_model" => interaction_model,
            "interaction_detail" => interaction_detail,
            "nchannels" => length(ops.one_body.channels),
            "nradial" => size(ops.radial_operators.overlap, 1),
            "manifest/producer/package" => "GaussletBases",
            "manifest/producer/version" => string(Base.pkgversion(@__MODULE__)),
            "manifest/producer/entrypoint" => producer_entrypoint,
            "manifest/producer/object_type" => "AtomicIDAOperators",
            "manifest/interaction/model" => interaction_model,
            "manifest/interaction/detail" => interaction_detail,
            "manifest/interaction/complete" => complete,
            "manifest/interaction/divided_by_integrals" => true,
            "manifest/interaction/harmonics" => "complex",
        ),
    )
    return merge!(meta_values, _public_extent(source.basis_spec), _atomic_source_manifest(ops), extra_values)
end

# The places of the orbitals, radial function by radial function, with the harmonics in the given order.
function _radial_major_permutation(ops::AtomicIDAOperators, channel_order)
    nradial = size(ops.radial_operators.overlap, 1)
    return Int[(channel - 1) * nradial + radial for radial in 1:nradial for channel in channel_order]
end
_atomic_shell_major_permutation(ops::AtomicIDAOperators) = _radial_major_permutation(ops, 1:length(ops.one_body.channels))

"""
    fullida_dense_payload(ops; Vps = nothing, nelec = nothing, meta = nothing)

What [`write_fullida_dense_jld2`](@ref) writes, without a file: `payload` with the matrices, such as `result.payload["H1"]`, and
`bridge_meta` and `meta_values` with the notes.
The interaction in it is [already divided by the integrals](@ref "Is V divided by the integrals?") of the radial functions.
"""
function fullida_dense_payload(
    ops::AtomicIDAOperators;
    Vps = nothing,
    nelec::Union{Nothing,Int} = nothing,
    meta = nothing,
)
    perm = _atomic_shell_major_permutation(ops)
    nchannels = length(ops.one_body.channels)
    nradial = size(ops.radial_operators.overlap, 1)
    norb = nchannels * nradial
    shell_centers_r = copy(ops.radial_operators.shell_centers_r)
    dims_per_shell = fill(nchannels, nradial)
    orders = collect(1:nradial)

    bridge_meta = Dict{String,Any}(
        "format" => "fullida_dense_v1",
        "version" => 1,
        "site_type" => "Electron",
        "interaction_model" => "density_density",
        "model_detail" => "two_index_ida",
        "source_branch" => "atomic_ida",
        "onebody_key" => "H1",
        "interaction_key" => "Vee",
        "optional_interaction_key" => "Vps",
        "has_optional_interaction" => Vps !== nothing,
        "norb" => norb,
        "nelec" => something(nelec, 0),
        "has_nelec" => nelec !== nothing,
        "order/convention" => "shell_major_by_radial_index",
        "order/within_shell" => "ylm_channel_order",
        "order/dims_per_shell" => dims_per_shell,
        "order/shell_offsets" => collect(1:nchannels:(norb + 1)),
        "order/shell_index" => repeat(orders; inner = nchannels),
        "order/orders_per_shell" => orders,
        "order/basis_centers_kind" => "origin_only_atomic_orbitals",
        "order/shell_centers_r" => shell_centers_r,
        "order/basis_radius" => maximum(shell_centers_r),
        "order/permutation_from_in_memory" => perm,
    )

    meta_values = _atomic_export_meta_values(
        ops;
        producer_entrypoint = "GaussletBases.write_fullida_dense_jld2",
        interaction_model = "density_density_ida",
        interaction_detail = "two_index_ida",
        meta = meta,
    )

    payload = Dict{String,Any}(
        "H1" => ops.one_body.hamiltonian[perm, perm],
        "Vee" => atomic_ida_density_interaction_matrix(ops; ordering = perm),
        "dims_per_shell" => dims_per_shell,
        "orders" => orders,
        "basis_centers" => zeros(Float64, norb, 3),
    )
    if Vps !== nothing
        second = _hc_input("Vps", Matrix{Float64}(Vps))
        size(second) == (norb, norb) || throw(DimensionMismatch("Vps must have size ($norb, $norb), got $(size(second))"))
        payload["Vps"] = second[perm, perm]
    end

    return (; payload, bridge_meta, meta_values)
end

"""
    write_fullida_dense_jld2(path, ops; Vps = nothing, nelec = nothing, meta = nothing)

Saves an atom from [`atomic_ida_operators`](@ref) in a JLD2 file, with full matrices. A file that exists is overwritten. The new file holds

- `H1`: h for one electron;
- `Vee`: a V with two indices, [already divided by the integrals](@ref "Is V divided by the integrals?") of the radial functions, and `Vps`
  if you give one. Give it in the order of [`orbitals`](@ref), as h and V of the library are. The file gets it in the order of `Vee`;
- `dims_per_shell`, the number of harmonics for each radial function, and `orders`, the numbers of the radial functions;
- `bridge/…` and `meta/…`: how the file was made. `nelec` is the number of electrons, and `meta` can hold notes of your own.

The order is not that of [`orbitals`](@ref): all harmonics with the first radial function come first, then those with the second.
The harmonics keep their order among each other.

**For s functions alone the file is complete.** `Vee` holds only the terms in which each electron keeps its complex harmonic `Y_lm`. With p,
d, … functions it lacks part of the exchange and all angular correlation. The call then prints a warning, and
`meta/manifest/interaction/complete` in the file is `false`.
"""
write_fullida_dense_jld2(path::AbstractString, ops::AtomicIDAOperators; options...) = _write_dense_payload(path, fullida_dense_payload(ops; options...))

# A file with the matrices of `data.payload` and the notes in the groups "bridge" and "meta"
function _write_dense_payload(path::AbstractString, data)
    jldopen(path, "w") do file
        for (key, value) in data.payload
            file[key] = value
        end
        _write_prefixed_values!(file, "bridge", data.bridge_meta)
        _write_prefixed_values!(file, "meta", data.meta_values)
    end
    return path
end
