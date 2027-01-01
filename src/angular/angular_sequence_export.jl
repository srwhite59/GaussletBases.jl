"""
    write_atomic_contact_integrals_jld2(path, result)

Saves the result of [`atomic_contact_integrals`](@ref) in a new JLD2 file, with the matrices `U` and `T` and the vector `w`. A file that
exists is not overwritten.
"""
function write_atomic_contact_integrals_jld2(path::AbstractString, result)
    (ispath(path) || islink(path)) && throw(ArgumentError("contact companion destination already exists"))
    @timeg "write contact JLD2 companion" begin
        dense = materialize_atomic_contact_integrals(result)
        jldopen(path, "w") do file
            for key in (:factors, :site_map, :diagnostics, :provenance)
                file[string(key)] = getproperty(result, key)
            end
            file["U"], file["T"], file["w"] = dense.U, dense.T, dense.w
            file["harmonics"] = "real, with the factor (-1)^m: for l = 1, m = -1, 0, 1 are -y, z, -x"
        end
    end
    return path
end

"""
    AtomicFixedRadialAngularSequenceLevel

One atom of an [`AtomicFixedRadialAngularSequence`](@ref), with `N_sph` functions on the sphere for each radial function. `payload` has h
and V ([`AtomicInjectedAngularHFDMRGHFAdapter`](@ref)), and `profile` the angular functions.
"""
struct AtomicFixedRadialAngularSequenceLevel
    sequence_id::String
    level_id::String
    level_index::Int
    N_sph::Int
    radial_basis_id::String
    shell_ids::Vector{Int}
    shell_centers_r::Vector{Float64}
    shell_dimensions::Vector{Int}
    shell_orders::Vector{Int}
    profile::ShellLocalAngularProfile
    payload::AtomicInjectedAngularHFDMRGHFAdapter
end

"""
    AtomicFixedRadialAngularSequenceOverlapSidecar

The overlaps between the angular functions of two atoms of an [`AtomicFixedRadialAngularSequence`](@ref). `overlap` has a row for each
function of the first and a column for each function of the second. It is the same for all radial functions.
"""
struct AtomicFixedRadialAngularSequenceOverlapSidecar
    sequence_id::String
    source_level_index::Int
    target_level_index::Int
    source_N_sph::Int
    target_N_sph::Int
    source_level_id::String
    target_level_id::String
    source_profile_id::String
    target_profile_id::String
    source_gauge_version::Symbol
    target_gauge_version::Symbol
    pair_kind::Symbol
    source_labels::Vector{String}
    target_labels::Vector{String}
    overlap::Matrix{Float64}
    source_exact_count::Int
    source_mixed_count::Int
    target_exact_count::Int
    target_mixed_count::Int
    shell_independent::Bool
    diagnostics::NamedTuple
end

"""
    AtomicFixedRadialAngularSequence

The same atom with more and more points on the sphere and always the same radial functions, made by
[`build_atomic_fixed_radial_angular_sequence`](@ref). `levels` has an [`AtomicFixedRadialAngularSequenceLevel`](@ref) for each number of
points, `adjacent_overlaps` the overlaps between neighbors in this list, and `direct_overlaps` those between all other pairs.
"""
struct AtomicFixedRadialAngularSequence
    sequence_id::String
    radial_basis_id::String
    shell_ids::Vector{Int}
    shell_centers_r::Vector{Float64}
    N_sph_values::Vector{Int}
    profile_settings::NamedTuple
    levels::Vector{AtomicFixedRadialAngularSequenceLevel}
    adjacent_overlaps::Vector{AtomicFixedRadialAngularSequenceOverlapSidecar}
    direct_overlaps::Vector{AtomicFixedRadialAngularSequenceOverlapSidecar}
end

Base.show(io::IO, level::AtomicFixedRadialAngularSequenceLevel) = print(io, "AtomicFixedRadialAngularSequenceLevel(level_index=", level.level_index,
    ", N_sph=", level.N_sph, ", dim=", size(level.payload.hamiltonian, 1), ", profile_id=", repr(level.profile.profile_id), ")")
Base.show(io::IO, s::AtomicFixedRadialAngularSequenceOverlapSidecar) = print(io, "AtomicFixedRadialAngularSequenceOverlapSidecar(", s.source_N_sph, "->",
    s.target_N_sph, ", size=", size(s.overlap), ", kind=", s.pair_kind, ", shell_independent=", s.shell_independent, ")")
Base.show(io::IO, sequence::AtomicFixedRadialAngularSequence) = print(io, "AtomicFixedRadialAngularSequence(levels=", length(sequence.levels),
    ", N_sph_values=", sequence.N_sph_values, ", radial_basis_id=", repr(sequence.radial_basis_id),
    ", direct_overlaps=", length(sequence.direct_overlaps), ")")

# The checksums below name the radial basis, the series and each atom in it. Files hold them, so the texts must stay as they are.
function _fixed_radial_sequence_source_values(radial_ops::RadialAtomicOperators)
    source = radial_ops.source_manifest
    return merge!(_radial_basis_manifest(source.basis_spec), Dict{String,Any}(
        "manifest/source/branch" => "atomic_fixed_radial_angular",
        "manifest/source/model" => "radial_atomic_substrate",
        "manifest/source/atomic_charge" => source.nuclear_charge,
        "manifest/source/radial_dimension" => size(radial_ops.overlap, 1),
        "manifest/source/centrifugal_lmax" => length(radial_ops.centrifugal_data) - 1,
        "manifest/source/multipole_Lmax" => length(radial_ops.multipole_data) - 1,
        "manifest/source/approximation" => string(nameof(typeof(radial_ops.approximation))),
    ))
end

function _fixed_radial_basis_id(radial_ops::RadialAtomicOperators)
    values = _fixed_radial_sequence_source_values(radial_ops)
    text(value) = value isa AbstractVector ? join(string.(value), ",") : string(value)
    return _angular_digest_strings([
        [string(key, "=", text(values[key])) for key in sort!(collect(keys(values)))];
        "shell_centers_checksum=" * _angular_digest_floats(radial_ops.shell_centers_r);
        "overlap_checksum=" * _angular_digest_floats(radial_ops.overlap);
        "kinetic_checksum=" * _angular_digest_floats(radial_ops.kinetic);
        "nuclear_checksum=" * _angular_digest_floats(radial_ops.nuclear);
        "centrifugal_l0_checksum=" * _angular_digest_floats(centrifugal(radial_ops, 0));
        "multipole_l0_checksum=" * _angular_digest_floats(multipole(radial_ops, 0))])
end

function _fixed_radial_overlap(sequence_id, source, target; pair_kind::Symbol)
    overlap = adjacent_shell_local_angular_profile_overlap(source.profile, target.profile)
    return AtomicFixedRadialAngularSequenceOverlapSidecar(sequence_id, source.level_index, target.level_index, source.N_sph, target.N_sph,
        source.level_id, target.level_id, overlap.source_profile_id, overlap.target_profile_id, source.profile.key.gauge_version,
        target.profile.key.gauge_version, pair_kind, copy(overlap.source_labels), copy(overlap.target_labels), copy(overlap.overlap),
        overlap.source_exact_count, overlap.source_mixed_count, overlap.target_exact_count, overlap.target_mixed_count,
        overlap.shell_independent, overlap.diagnostics)
end

"""
    build_atomic_fixed_radial_angular_sequence(radial_operators, numbers; nelec, beta = 2.0, l_inject = :auto, interaction_lmax = :auto)
    build_atomic_fixed_radial_angular_sequence(radial_basis, grid, numbers; Z, lmax = 1, kwargs...)

The same atom with several numbers of points on the sphere, for example `[12, 18, 32]`. Orbitals of one can start the calculation with the
next, because the overlaps between the angular functions are kept too. The result is an [`AtomicFixedRadialAngularSequence`](@ref).

Every radial function gets the same number of points, from the library's sets. `nelec` is the nuclear charge if it is not given. V is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the functions. The other keywords are those of
[`shell_local_angular_profile`](@ref) and [`atomic_interaction`](@ref).
"""
function build_atomic_fixed_radial_angular_sequence(
    radial_ops::RadialAtomicOperators,
    N_sph_values::AbstractVector{<:Integer};
    beta::Real = 2.0,
    l_inject::Union{Int,Symbol} = :auto,
    tau::Real = 1.0e-12,
    whiten::Symbol = :svd,
    nelec::Int = round(Int, radial_ops.source_manifest.nuclear_charge),
    interaction_lmax::Union{Symbol,Integer} = :auto,
)
    isempty(N_sph_values) &&
        throw(ArgumentError("build_atomic_fixed_radial_angular_sequence requires at least one N_sph value"))
    N_sph_values = Vector{Int}(N_sph_values)
    all(>(0), N_sph_values) || throw(ArgumentError("N_sph values must be positive"))
    radial_basis_id = _fixed_radial_basis_id(radial_ops)
    profile_settings = (
        beta = Float64(beta),
        l_inject_request = l_inject,
        tau = Float64(tau),
        whiten = whiten,
        gauge_version = _SHELL_LOCAL_ANGULAR_PROFILE_GAUGE_VERSION,
        # Another limit of L gives another V in the same functions, so it is part of the name of the series.
        interaction_lmax_request = interaction_lmax isa Integer ? string(interaction_lmax) : interaction_lmax,
    )
    sequence_id = _angular_digest_strings(["radial_basis_id=" * radial_basis_id; "N_sph_values=" * join(N_sph_values, ",");
        [string(key, "=", value) for (key, value) in pairs(profile_settings)]])
    radii = Vector{Float64}(radial_ops.shell_centers_r)
    shell_ids = collect(eachindex(radii))
    levels = map(enumerate(N_sph_values)) do (k, N_sph)
        profile = shell_local_angular_profile(N_sph; beta, l_inject, tau, whiten)
        payload = build_atomic_injected_angular_hfdmrg_payload(radial_ops; shell_orders = fill(N_sph, length(radii)),
            beta, l_inject, tau, whiten, nelec, interaction_lmax)
        level_id = _angular_digest_strings([sequence_id, string(k), string(N_sph), profile.profile_id])
        assembly = payload.one_body.angular_assembly
        AtomicFixedRadialAngularSequenceLevel(sequence_id, level_id, k, N_sph, radial_basis_id, copy(shell_ids), copy(radii),
            copy(assembly.shell_dimensions), copy(assembly.shell_orders), profile, payload)
    end
    n = length(levels)
    adjacent_overlaps = AtomicFixedRadialAngularSequenceOverlapSidecar[
        _fixed_radial_overlap(sequence_id, levels[k], levels[k+1]; pair_kind = :adjacent) for k in 1:n-1]
    direct_overlaps = AtomicFixedRadialAngularSequenceOverlapSidecar[
        _fixed_radial_overlap(sequence_id, levels[j], levels[k]; pair_kind = :direct) for j in 1:n-2 for k in j+2:n]
    return AtomicFixedRadialAngularSequence(sequence_id, radial_basis_id, shell_ids, radii, N_sph_values, profile_settings,
        levels, adjacent_overlaps, direct_overlaps)
end

function build_atomic_fixed_radial_angular_sequence(
    basis::RadialBasis,
    grid::RadialQuadratureGrid,
    N_sph_values::AbstractVector{<:Integer};
    Z::Real,
    lmax::Int = 1,
    approximation::AbstractDiagonalApproximation = IntegralDiagonal(),
    kwargs...,
)
    return build_atomic_fixed_radial_angular_sequence(atomic_operators(basis, grid; Z, lmax, approximation), N_sph_values; kwargs...)
end

_fixed_radial_producer(entrypoint, object_type) = Dict{String,Any}(
    "manifest/producer/package" => "GaussletBases",
    "manifest/producer/version" => string(Base.pkgversion(@__MODULE__)),
    "manifest/producer/entrypoint" => entrypoint,
    "manifest/producer/object_type" => object_type,
)

"""
    atomic_fixed_radial_angular_level_dense_payload(level; meta = nothing)

What [`write_atomic_fixed_radial_angular_level_jld2`](@ref) writes, without a file. The matrices are in the field `payload`, a dictionary
with the names of the file, such as `result.payload["H1"]`. The interaction `Vee` is
[already divided by the integrals](@ref "Is V divided by the integrals?") of the functions.
"""
function atomic_fixed_radial_angular_level_dense_payload(
    level::AtomicFixedRadialAngularSequenceLevel;
    meta = nothing,
)
    profile, atom = level.profile, level.payload
    names = Dict{String,Any}(
        "sequence_id" => level.sequence_id,
        "level_id" => level.level_id,
        "level_index" => level.level_index,
        "N_sph" => level.N_sph,
        "radial_basis_id" => level.radial_basis_id,
        "angular_profile_id" => profile.profile_id,
    )
    shells = Dict{String,Any}(
        "shell_ids" => level.shell_ids,
        "shell_centers_r" => level.shell_centers_r,
        "shell_dimensions" => level.shell_dimensions,
        "shell_orders" => level.shell_orders,
    )
    bridge_meta = merge(names, shells, Dict{String,Any}(
        "format" => "angular_fixed_radial_dense_v1",
        "version" => 1,
        "gauge_version" => string(profile.key.gauge_version),
        "shell_count" => length(level.shell_ids),
        "within_shell_label_count" => length(profile.labels),
        "within_shell_exact_count" => profile.basis.injected_count,
        "within_shell_mixed_count" => profile.basis.final_count - profile.basis.injected_count,
        "route" => string(atom.route),
        "solver_mode" => string(atom.solver_mode),
    ))
    payload = merge(shells, Dict{String,Any}(
        "H1" => atom.hamiltonian,
        "Vee" => atom.interaction,
        "psiup0" => atom.psiup0,
        "psidn0" => atom.psidn0,
        "within_shell_labels" => profile.labels,
        "within_shell_block_kinds" => String.(profile.block_kinds),
        "within_shell_exact_labels" => profile.exact_labels,
        "within_shell_mixed_labels" => profile.mixed_labels,
    ))
    plan = atom.interaction_lmax_plan
    meta_values = merge(_normalize_meta_dict(meta), names,
        _fixed_radial_producer("GaussletBases.write_atomic_fixed_radial_angular_level_jld2", "AtomicFixedRadialAngularSequenceLevel"),
        _fixed_radial_sequence_source_values(atom.one_body.radial_operators),
        Dict{String,Any}(
            "manifest/sequence/kind" => "fixed_radial_n_sph_ladder",
            "manifest/sequence/shell_independent_adjacent_overlap" => true,
            "manifest/interaction/multipole_Lmax_used" => coalesce(plan.interaction_lmax, "unknown"),
            "manifest/interaction/multipole_Lmax_required" => coalesce(plan.interaction_lmax_required, "unknown"),
            "manifest/interaction/multipole_Lmax_mode" => string(plan.interaction_lmax_mode),
            "manifest/interaction/truncated" => coalesce(plan.interaction_truncated, "unknown"),
            "manifest/interaction/divided_by_integrals" => true,
        ))
    return (; payload = deepcopy(payload), bridge_meta = deepcopy(bridge_meta), meta_values)
end

"""
    write_atomic_fixed_radial_angular_level_jld2(path, level; meta = nothing)

Saves one atom of an [`AtomicFixedRadialAngularSequence`](@ref) in a JLD2 file: h (`H1`), V (`Vee`,
[already divided by the integrals](@ref "Is V divided by the integrals?") of the functions), starting orbitals, and which functions belong
to which radial function. `meta` can hold notes of your own. The angular functions themselves are not in the file.
"""
function write_atomic_fixed_radial_angular_level_jld2(
    path::AbstractString,
    level::AtomicFixedRadialAngularSequenceLevel;
    meta = nothing,
)
    return _write_dense_payload(path, atomic_fixed_radial_angular_level_dense_payload(level; meta))
end

"""
    atomic_fixed_radial_angular_overlap_sidecar_payload(sidecar; meta = nothing)

What [`write_atomic_fixed_radial_angular_overlap_sidecar_jld2`](@ref) writes, without a file. The matrix is `result.payload["overlap"]`.
"""
function atomic_fixed_radial_angular_overlap_sidecar_payload(
    sidecar::AtomicFixedRadialAngularSequenceOverlapSidecar;
    meta = nothing,
)
    values(fields...) = Dict{String,Any}(string(field) => getfield(sidecar, field) for field in fields)
    names = values(:sequence_id, :source_level_index, :target_level_index, :source_N_sph, :target_N_sph, :source_profile_id, :target_profile_id)
    bridge_meta = merge(names,
        values(:source_level_id, :target_level_id, :source_exact_count, :source_mixed_count, :target_exact_count, :target_mixed_count, :shell_independent),
        Dict{String,Any}(
            "format" => "angular_fixed_radial_profile_overlap_v1",
            "version" => 1,
            "source_gauge_version" => string(sidecar.source_gauge_version),
            "target_gauge_version" => string(sidecar.target_gauge_version),
            "pair_kind" => string(sidecar.pair_kind),
            "min_singular_value" => sidecar.diagnostics.min_singular_value,
            "max_singular_value" => sidecar.diagnostics.max_singular_value,
            "overlap_inf_norm" => sidecar.diagnostics.inf_norm,
            "overlap_frobenius_norm" => sidecar.diagnostics.frobenius_norm,
            "exact_block_inf_norm" => sidecar.diagnostics.exact_block_inf_norm,
        ))
    meta_values = merge(_normalize_meta_dict(meta), names, _fixed_radial_producer(
        "GaussletBases.write_atomic_fixed_radial_angular_overlap_sidecar_jld2", "AtomicFixedRadialAngularSequenceOverlapSidecar"))
    return (; payload = deepcopy(values(:overlap, :source_labels, :target_labels)), bridge_meta, meta_values)
end

"""
    write_atomic_fixed_radial_angular_overlap_sidecar_jld2(path, sidecar; meta = nothing)

Saves the overlaps between the angular functions of two atoms of a series ([`AtomicFixedRadialAngularSequenceOverlapSidecar`](@ref)) in a
JLD2 file.
"""
function write_atomic_fixed_radial_angular_overlap_sidecar_jld2(
    path::AbstractString,
    sidecar::AtomicFixedRadialAngularSequenceOverlapSidecar;
    meta = nothing,
)
    return _write_dense_payload(path, atomic_fixed_radial_angular_overlap_sidecar_payload(sidecar; meta))
end
