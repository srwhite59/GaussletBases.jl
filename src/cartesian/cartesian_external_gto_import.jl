"""
    ExternalGTOOrbitalSpinBlock(spin, coefficients, occupations; energies = nothing)

Orbitals of another program: a column of `coefficients` for each orbital, in the order of that program's Gaussians, and the number of
electrons in each. `spin` is `:restricted` for orbitals that both spins share, `:alpha` or `:beta`. `energies` are the energies of the
orbitals in hartree.
"""
struct ExternalGTOOrbitalSpinBlock
    spin::Symbol
    coefficients::Matrix{Float64}
    occupations::Vector{Float64}
    energies::Union{Nothing,Vector{Float64}}

    function ExternalGTOOrbitalSpinBlock(spin::Symbol, C::Matrix{Float64}, occ::Vector{Float64}; energies = nothing)
        size(C, 2) == length(occ) || throw(
            DimensionMismatch(
                "external GTO spin block $(spin) has $(size(C, 2)) orbitals but $(length(occ)) occupations",
            ),
        )
        spin in (:restricted, :alpha, :beta) || throw(
            ArgumentError("external GTO spin block must be :restricted, :alpha, or :beta; got $(spin)"),
        )
        all(isfinite, C) || throw(ArgumentError("external GTO MO coefficients for $(spin) are not finite"))
        all(isfinite, occ) || throw(ArgumentError("external GTO occupations for $(spin) are not finite"))
        isnothing(energies) || (length(energies) == length(occ) && all(isfinite, energies)) ||
            throw(ArgumentError("external GTO orbital energies for $(spin) must be finite, one for each orbital"))
        return new(spin, C, occ, energies)
    end
end

ExternalGTOOrbitalSpinBlock(spin, coefficients, occupations) = ExternalGTOOrbitalSpinBlock(
    convert(Symbol, spin), convert(Matrix{Float64}, coefficients), convert(Vector{Float64}, occupations))

function ExternalGTOOrbitalSpinBlock(
    spin::Symbol,
    coefficients::AbstractMatrix{<:Real},
    occupations::AbstractVector{<:Real},
)
    return ExternalGTOOrbitalSpinBlock(spin, Matrix{Float64}(coefficients), Vector{Float64}(occupations))
end

ExternalGTOOrbitalSpinBlock(
    coefficients::AbstractMatrix{<:Real},
    occupations::AbstractVector{<:Real};
    spin::Symbol = :restricted,
) = ExternalGTOOrbitalSpinBlock(spin, coefficients, occupations)

"""
    ExternalGTOOrbitalPacket(gaussians, overlap, alpha; beta = nothing, ao_labels, provenance)

Orbitals of another program with all that is needed to read them into a basis: its Gaussians in their order, the overlap matrix of these
Gaussians, and the orbitals ([`ExternalGTOOrbitalSpinBlock`](@ref)). [`read_external_cartesian_gto_packet`](@ref) makes it from a file.

Take `overlap` from the program that made the orbitals. The import computes the overlap again from the Gaussians and stops if the two
differ, so this shows a wrong order or normalization. It cannot show an exchange of directions that is the same in all shells of a single
atom, such as `d_xy` for `d_xz`.

The two checksums `ordering_fingerprint` and `S_GG_fingerprint` show less. If you do not pass them, they are made from the packet itself,
and their check only notices a packet that was changed afterwards.
"""
struct ExternalGTOOrbitalPacket{P, PR}
    probes::P
    centers::Vector{NTuple{3,Float64}}
    angular_powers::Vector{NTuple{3,Int}}
    exponents::Vector{Vector{Float64}}
    contraction_coefficients::Vector{Vector{Float64}}
    primitive_normalizations::Vector{Symbol}
    ao_labels::Vector{String}
    ordering_fingerprint::String
    S_GG::Matrix{Float64}
    S_GG_fingerprint::String
    alpha::ExternalGTOOrbitalSpinBlock
    beta::Union{Nothing,ExternalGTOOrbitalSpinBlock}
    provenance::PR
end

function _external_gto_require_spins(alpha, beta)
    spins = isnothing(beta) ? (alpha.spin,) : (alpha.spin, beta.spin)
    spins in ((:restricted,), (:alpha,), (:alpha, :beta)) || throw(ArgumentError(
        "an external GTO packet holds orbitals with the spins :restricted, :alpha, or :alpha and :beta, not $(join(spins, " and "))"))
    return nothing
end

function ExternalGTOOrbitalPacket(
    probes::CartesianGaussianShellSupplementRepresentation3D,
    S_GG::AbstractMatrix{<:Real},
    alpha::ExternalGTOOrbitalSpinBlock;
    beta::Union{Nothing,ExternalGTOOrbitalSpinBlock} = nothing,
    ao_labels::AbstractVector{<:AbstractString} = [orbital.label for orbital in probes.orbitals],
    ordering_fingerprint::AbstractString = external_gto_ordering_fingerprint(
        probes; ao_labels = ao_labels),
    S_GG_fingerprint::AbstractString = external_gto_overlap_fingerprint(S_GG),
    provenance = (;),
)
    n = length(probes.orbitals)
    labels = String[String(label) for label in ao_labels]
    length(labels) == n || throw(
        DimensionMismatch("external GTO packet has $(length(labels)) AO labels for $(n) probe orbitals"),
    )
    S = Matrix{Float64}(S_GG)
    size(S) == (n, n) || throw(
        DimensionMismatch("external GTO S_GG has size $(size(S)); expected ($(n), $(n))"),
    )
    size(alpha.coefficients, 1) == n || throw(
        DimensionMismatch("alpha/restricted coefficient row count $(size(alpha.coefficients, 1)) does not match AO count $(n)"),
    )
    isnothing(beta) || size(beta.coefficients, 1) == n || throw(
        DimensionMismatch("beta coefficient row count $(size(beta.coefficients, 1)) does not match AO count $(n)"),
    )
    _external_gto_require_spins(alpha, beta)
    all(isfinite, S) || throw(ArgumentError("external GTO S_GG is not finite"))
    centers = NTuple{3,Float64}[orbital.center for orbital in probes.orbitals]
    powers = NTuple{3,Int}[orbital.angular_powers for orbital in probes.orbitals]
    exponents = [Vector{Float64}(orbital.exponents) for orbital in probes.orbitals]
    coefficients = [Vector{Float64}(orbital.coefficients) for orbital in probes.orbitals]
    normalizations = Symbol[orbital.primitive_normalization for orbital in probes.orbitals]
    return ExternalGTOOrbitalPacket(
        probes,
        centers,
        powers,
        exponents,
        coefficients,
        normalizations,
        labels,
        String(ordering_fingerprint),
        S,
        String(S_GG_fingerprint),
        alpha,
        beta,
        provenance,
    )
end

"""
    ExternalGTOOrbitalSpinImport

The orbitals of one spin after [`import_external_gto_orbitals`](@ref). `imported_coefficients` has them in its columns. `orbital_captures`
says for each which part of its density the new basis holds, `worst_orbital_capture` is the smallest of these numbers, and
`density_trace_loss` the number of electrons that are lost.
"""
struct ExternalGTOOrbitalSpinImport
    spin::Symbol
    imported_coefficients::Matrix{Float64}
    source_orthogonality_error::Float64
    capture_matrix::Matrix{Float64}
    orbital_captures::Vector{Float64}
    density_trace_source::Float64
    density_trace_capture::Float64
    density_trace_loss::Float64
    worst_orbital_capture::Float64
end

"""
    ExternalGTOOrbitalImportResult

The result of [`import_external_gto_orbitals`](@ref). `alpha` and `beta` are the orbitals of the two spins
([`ExternalGTOOrbitalSpinImport`](@ref)). If both spins share the orbitals, they are in `alpha`, and `beta` is `nothing`. It is also
`nothing` if there are no electrons with spin down.
"""
struct ExternalGTOOrbitalImportResult
    cross_overlap_size::Tuple{Int,Int}
    cross_overlap_finite::Bool
    ordering_fingerprint_valid::Bool
    S_GG_fingerprint_valid::Bool
    S_GG_symmetry_error::Float64
    S_GG_expected_error::Float64
    alpha::ExternalGTOOrbitalSpinImport
    beta::Union{Nothing,ExternalGTOOrbitalSpinImport}
end

"""
    external_gto_overlap_fingerprint(S)

A checksum of a matrix. It shows that a stored matrix was changed. Two matrices that differ by rounding have different checksums.
"""
function external_gto_overlap_fingerprint(S::AbstractMatrix{<:Real})
    data = Matrix{Float64}(S)
    return bytes2hex(sha256(reinterpret(UInt8, vec(data))))
end

"""
    external_gto_ordering_fingerprint(gaussians; ao_labels)

A checksum of a list of Gaussians, with their order and names. It shows that a stored list was changed.
"""
function external_gto_ordering_fingerprint(
    probes::CartesianGaussianShellSupplementRepresentation3D;
    ao_labels::AbstractVector{<:AbstractString} = [orbital.label for orbital in probes.orbitals],
)
    signatures = [
        (
            label = String(ao_labels[index]),
            angular_powers = orbital.angular_powers,
            center = orbital.center,
            exponents = Tuple(Float64.(orbital.exponents)),
            coefficients = Tuple(Float64.(orbital.coefficients)),
            primitive_normalization = orbital.primitive_normalization,
        )
        for (index, orbital) in pairs(probes.orbitals)
    ]
    return bytes2hex(sha256(codeunits(repr(signatures))))
end

function _external_gto_validate_packet!(
    packet::ExternalGTOOrbitalPacket;
    validate_fingerprints::Bool,
    S_GG_atol::Real,
    S_GG_rtol::Real,
    S_GG_symmetry_atol::Real,
)
    expected_ordering = external_gto_ordering_fingerprint(
        packet.probes; ao_labels = packet.ao_labels)
    ordering_ok = packet.ordering_fingerprint == expected_ordering
    expected_overlap = external_gto_overlap_fingerprint(packet.S_GG)
    overlap_ok = packet.S_GG_fingerprint == expected_overlap
    _external_gto_require_spins(packet.alpha, packet.beta)
    if validate_fingerprints
        ordering_ok || throw(ArgumentError("external GTO packet AO ordering fingerprint mismatch"))
        overlap_ok || throw(ArgumentError("external GTO packet S_GG fingerprint mismatch"))
    end
    symmetry_error = norm(packet.S_GG - transpose(packet.S_GG), Inf)
    symmetry_error <= S_GG_symmetry_atol || throw(
        ArgumentError(
            "external GTO packet S_GG is not symmetric; error $(symmetry_error) exceeds $(S_GG_symmetry_atol)",
        ),
    )
    S_GG_expected = Matrix{Float64}(_cartesian_supplement_cross_overlap(packet.probes, packet.probes))
    expected_error = norm(packet.S_GG - S_GG_expected, Inf)
    expected_scale = max(norm(S_GG_expected, Inf), 1.0)
    expected_error <= S_GG_atol + S_GG_rtol * expected_scale || throw(
        ArgumentError(
            "external GTO packet S_GG does not match the overlap recomputed from packet.probes; error $(expected_error) exceeds $(S_GG_atol + S_GG_rtol * expected_scale)",
        ),
    )
    return ordering_ok, overlap_ok, Float64(symmetry_error), Float64(expected_error)
end

function _external_gto_spin_import(
    S_FG::AbstractMatrix{<:Real},
    S_GG::AbstractMatrix{<:Real},
    block::ExternalGTOOrbitalSpinBlock;
    orthogonality_atol::Real,
)
    C_G = block.coefficients
    C_F = Matrix{Float64}(S_FG * C_G)
    source_gram = transpose(C_G) * S_GG * C_G
    source_error =
        isempty(source_gram) ? 0.0 :
        norm(source_gram - I(size(source_gram, 1)), Inf)
    source_error <= orthogonality_atol || throw(
        ArgumentError(
            "external GTO $(block.spin) source orbitals are not orthonormal in S_GG; error $(source_error) exceeds $(orthogonality_atol)",
        ),
    )
    capture = Matrix{Float64}(transpose(C_F) * C_F)
    captures = isempty(capture) ? Float64[] : Vector{Float64}(diag(capture))
    density_source = sum(block.occupations)
    density_capture = isempty(captures) ? 0.0 : dot(block.occupations, captures)
    worst_capture = isempty(captures) ? 1.0 : minimum(captures)
    return ExternalGTOOrbitalSpinImport(
        block.spin,
        C_F,
        Float64(source_error),
        capture,
        captures,
        Float64(density_source),
        Float64(density_capture),
        Float64(density_source - density_capture),
        Float64(worst_capture),
    )
end

"""
    import_external_gto_orbitals(working, packet; orthogonality_atol = 1e-8)

Projects the orbitals of another program on a Cartesian basis: C = S C₀, with the overlaps S between the functions of the basis and that
program's Gaussians. `working` is one of the bases that [`gto_overlap_matrix`](@ref) takes, and `packet` comes from
[`read_external_cartesian_gto_packet`](@ref). The result is an [`ExternalGTOOrbitalImportResult`](@ref).

What the basis cannot describe is lost, so the orbitals are not quite orthonormal afterwards. [`closest_external_gto_determinant`](@ref)
makes them orthonormal again.

The call stops if the orbitals are not orthonormal in the other program (`orthogonality_atol`), or if its overlap matrix does not belong to
its Gaussians. If both know their nuclei, it warns when the other program had one where `working` has none of this charge, as when its lengths were in Å.
"""
function import_external_gto_orbitals(
    working,
    packet::ExternalGTOOrbitalPacket;
    validate_fingerprints::Bool = true,
    orthogonality_atol::Real = 1.0e-8,
    S_GG_atol::Real = 1.0e-10,
    S_GG_rtol::Real = 1.0e-10,
    S_GG_symmetry_atol::Real = 1.0e-12,
)
    ordering_ok, overlap_ok, symmetry_error, expected_error = _external_gto_validate_packet!(packet; validate_fingerprints,
        S_GG_atol, S_GG_rtol, S_GG_symmetry_atol)
    _warn_about_other_nuclei(working, packet)
    cross = Matrix{Float64}(gto_overlap_matrix(working, packet.probes))
    all(isfinite, cross) || throw(ArgumentError("external GTO final/GTO overlap is not finite"))
    size(cross, 2) == size(packet.S_GG, 1) || throw(DimensionMismatch("cross-overlap column count does not match packet AO count"))
    alpha = _external_gto_spin_import(cross, packet.S_GG, packet.alpha; orthogonality_atol)
    beta = isnothing(packet.beta) ? nothing : _external_gto_spin_import(cross, packet.S_GG, packet.beta; orthogonality_atol)
    return ExternalGTOOrbitalImportResult(size(cross), true, ordering_ok, overlap_ok, symmetry_error, expected_error, alpha, beta)
end

# A file from PySCF knows its nuclei, and so does the result of `cartesian_residual_gto_mwg_system` unless it was made from a working basis.
# Anything else may stand in `provenance`, so without charges and a row x, y, z for each there is nothing to compare.
function _warn_about_other_nuclei(working, packet)
    known(object) = all(name -> hasproperty(object, name), (:nuclear_charges, :nuclear_positions)) && object.nuclear_charges isa AbstractVector{<:Real} &&
        object.nuclear_positions isa AbstractMatrix{<:Real} && size(object.nuclear_positions) == (length(object.nuclear_charges), 3)
    hamiltonian = hasproperty(working, :hamiltonian) ? working.hamiltonian : nothing
    identity = packet.provenance isa NamedTuple ? get(packet.provenance, :external_cartesian_gto, nothing) : nothing
    known(hamiltonian) && known(identity) || return
    nuclei(charges, places) = [(Z, Tuple(place)) for (Z, place) in zip(charges, eachrow(places)) if Z != 0]
    ours = nuclei(hamiltonian.nuclear_charges, hamiltonian.nuclear_positions)
    theirs = nuclei(identity.nuclear_charges, identity.nuclear_positions)
    strange = filter(((Z, place),) -> !any(Z == charge && maximum(abs, place .- other) < 1.0e-6 for (charge, other) in ours), theirs)
    isempty(strange) || @warn "The orbitals were made for other nuclei. These (charge, place in bohr) are missing in the basis: $strange. It has $ours. " *
        "Is a length in Å?"
    return
end
