"""
    ScreenedHartreeCorrection

The result of [`screened_hartree_correction`](@ref). Read it with [`screened_hartree_delta_one_body`](@ref),
[`screened_hartree_energy_constant`](@ref), [`screened_hartree_consistency_error`](@ref) and [`screened_hartree_field_kind`](@ref). Its
fields can change.
"""
struct ScreenedHartreeCorrection
    delta_one_body::Matrix{Float64}
    energy_constant::Float64
    q0::Vector{Float64}
    P0::Matrix{Float64}
    J0_G::Matrix{Float64}
    f_app_direct::Matrix{Float64}
    Vq0::Vector{Float64}
    E0_G::Float64
    q0Vq0::Float64
    energy_accounting::String
    diagnostics::NamedTuple
    packet_summary::NamedTuple
end

function represented_reference_p0_q0(
    coefficients::AbstractMatrix{<:Real},
    occupations::AbstractVector{<:Real},
)
    C = Matrix{Float64}(coefficients)
    occ = Vector{Float64}(occupations)
    size(C, 2) == length(occ) || throw(
        DimensionMismatch(
            "represented reference has $(size(C, 2)) orbitals but $(length(occ)) occupations",
        ),
    )
    all(isfinite, C) ||
        throw(ArgumentError("represented reference coefficients must be finite"))
    all(isfinite, occ) ||
        throw(ArgumentError("represented reference occupations must be finite"))
    all(>=(0.0), occ) ||
        throw(ArgumentError("represented reference occupations must be nonnegative"))
    P = _sym(C * Diagonal(occ) * transpose(C))
    q = Vector{Float64}(diag(P))
    gram = transpose(C) * C
    return (;
        P0 = P,
        q0 = q,
        trace = tr(P),
        occupation_sum = sum(occ),
        trace_loss = sum(occ) - tr(P),
        occupied_orthogonality_error =
            size(gram, 1) == 0 ? 0.0 :
            norm(gram - Matrix{Float64}(I, size(gram, 1), size(gram, 2)), Inf),
        coefficient_count = size(C, 2),
        dimension = size(C, 1),
    )
end
function represented_additive_reference_p0_q0(coefficient_blocks, occupation_blocks)
    length(coefficient_blocks) == length(occupation_blocks) &&
        !isempty(coefficient_blocks) || throw(ArgumentError(
            "additive represented reference needs matching nonempty blocks"))
    references = map(coefficient_blocks, occupation_blocks) do coefficients::AbstractMatrix{<:Real}, occupations::AbstractVector{<:Real}
        C = Matrix{Float64}(coefficients)
        occ = Vector{Float64}(occupations)
        size(C, 2) == length(occ) || throw(DimensionMismatch(
            "represented reference has $(size(C, 2)) orbitals but $(length(occ)) occupations"))
        all(isfinite, C) || throw(ArgumentError("represented reference coefficients must be finite"))
        all(isfinite, occ) || throw(ArgumentError("represented reference occupations must be finite"))
        all(>=(0.0), occ) || throw(ArgumentError("represented reference occupations must be nonnegative"))
        gram = transpose(C) * C
        trace = dot(occ, diag(gram))
        (; dimension = size(C, 1), trace, trace_loss = sum(occ) - trace,
            occupied_orthogonality_error = size(gram, 1) == 0 ? 0.0 :
                norm(gram - Matrix{Float64}(I, size(gram, 1), size(gram, 2)), Inf))
    end
    all(reference -> reference.dimension == first(references).dimension, references) ||
        throw(DimensionMismatch("additive represented reference dimensions differ"))
    combined = represented_reference_p0_q0(
        hcat(coefficient_blocks...), vcat(occupation_blocks...))
    cross_overlap_max = maximum((maximum(abs, transpose(Matrix{Float64}(coefficient_blocks[a])) *
        Matrix{Float64}(coefficient_blocks[b]))
        for a in eachindex(coefficient_blocks) for b in (a + 1):length(coefficient_blocks));
        init = 0.0)
    return merge(combined, (;
        trace_loss = sum(reference.trace_loss for reference in references),
        occupied_orthogonality_error =
            maximum(reference.occupied_orthogonality_error for reference in references),
        cross_overlap_max,
        block_traces = [reference.trace for reference in references]))
end

function _screened_hartree_matrix(name, matrix)
    M = Matrix{Float64}(matrix)
    size(M, 1) == size(M, 2) ||
        throw(DimensionMismatch("$(name) must be square"))
    all(isfinite, M) || throw(ArgumentError("$(name) must be finite"))
    return _sym(M), norm(M - transpose(M), Inf)
end

function _public_hartree_field(name, matrix, self_integral, provenance)
    M, symmetry_error = _screened_hartree_matrix(name, matrix)
    symmetry_error <= 1.0e-10 || throw(ArgumentError(
        "$(name) symmetry error $(symmetry_error) exceeds 1.0e-10"))
    value = Float64(self_integral)
    isfinite(value) || throw(ArgumentError("Coulomb self integral must be finite"))
    provenance isa AbstractString ||
        throw(ArgumentError("Hartree-field provenance must be a string"))
    description = strip(String(provenance))
    isempty(description) &&
        throw(ArgumentError("Hartree-field provenance must not be empty"))
    return M, value, description
end

"""
    ExactRepresentedHartreeField(J, self_repulsion; provenance)

The potential of a reference density ρ₀ in the basis, for [`screened_hartree_correction`](@ref). J is the matrix of ∫ ρ₀(r′)/|r − r′| d³r′,
and `self_repulsion` the integral (ρ₀|ρ₀) = ∫∫ ρ₀(r) ρ₀(r′)/|r − r′| d³r d³r′. The density must be exactly that of orbitals in the basis,
because the call checks that Tr(P₀ J) = (ρ₀|ρ₀). `provenance` is a note of your own and is needed.
"""
struct ExactRepresentedHartreeField
    matrix::Matrix{Float64}
    reference_coulomb_self_integral::Float64
    provenance::String

    function ExactRepresentedHartreeField(
        matrix,
        reference_coulomb_self_integral;
        provenance,
    )
        M, value, description = _public_hartree_field(
            "reference Hartree field", matrix,
            reference_coulomb_self_integral, provenance)
        return new(M, value, description)
    end
end

"""
    FittedReferenceHartreeField(J, self_repulsion; provenance)

The same for a potential that was fitted, for example with Gaussians. `self_repulsion` is (ρ₀|ρ₀) of the density itself. Then Tr(P₀ J) and
(ρ₀|ρ₀) differ by the error of the fit. [`screened_hartree_consistency_error`](@ref) returns the difference.
"""
struct FittedReferenceHartreeField
    matrix::Matrix{Float64}
    density_coulomb_self_integral::Float64
    provenance::String

    function FittedReferenceHartreeField(
        matrix,
        density_coulomb_self_integral;
        provenance,
    )
        M, value, description = _public_hartree_field(
            "fitted reference Hartree field", matrix,
            density_coulomb_self_integral, provenance)
        return new(M, value, description)
    end
end

function _screened_hartree_trace_product(A, B)
    size(A) == size(B) || throw(DimensionMismatch("trace-product size mismatch"))
    A64 = A isa Matrix{Float64} ? A : Matrix{Float64}(A)
    B64 = B isa Matrix{Float64} ? B : Matrix{Float64}(B)
    return Float64(dot(A64, B64))
end

function _screened_hartree_validate_reference(
    reference;
    representation_atol::Real,
    q0_atol::Real,
)
    abs(reference.trace_loss) <= representation_atol || throw(ArgumentError(
        reference.trace_loss < 0 ? "the orbitals of the reference hold $(-reference.trace_loss) electrons too many in this basis, more than $(representation_atol). Are they normalized?" :
        "the basis misses $(reference.trace_loss) electrons of the reference density, more than $(representation_atol). Is the box large enough? " *
        "Leave out `keep_within` or make it larger, take a larger `padding`, or add the Gaussians of the reference"))
    reference.occupied_orthogonality_error <= representation_atol ||
        throw(ArgumentError(
            "screened-Hartree represented occupied orbitals are not orthonormal; error $(reference.occupied_orthogonality_error) exceeds $(representation_atol)"))
    all(isfinite, reference.q0) ||
        throw(ArgumentError("screened-Hartree q0 contains non-finite entries"))
    minimum(reference.q0) >= -q0_atol || throw(ArgumentError(
        "screened-Hartree q0 has negative entries below tolerance $(q0_atol)"))
    return nothing
end

function _packet_self_energy_nohalf(packet)
    hasproperty(packet, :density_fit) ||
        throw(ArgumentError("packet does not expose density_fit self-energy data"))
    return Float64(packet.density_fit.row.fit_self_energy)
end

function _packet_summary(packet, reference, source)
    packet === nothing && return (;
        source,
        represented_dimension = reference.dimension,
        reference_orbital_count = reference.coefficient_count,
        represented_trace = reference.trace,
        represented_trace_loss = reference.trace_loss,
        represented_orthogonality_error = reference.occupied_orthogonality_error,
    )
    atom = hasproperty(packet, :atom) ? packet.atom :
        hasproperty(packet, :spec) ? packet.spec.atom : "unknown"
    electron_count = hasproperty(packet, :electron_count) ? packet.electron_count :
        hasproperty(packet, :spec) ? packet.spec.electron_count : NaN
    basis_name = hasproperty(packet, :basis_name) ? packet.basis_name :
        hasproperty(packet, :spec) ? packet.spec.basis_name : "unknown"
    lmax = hasproperty(packet, :lmax) ? packet.lmax :
        hasproperty(packet, :spec) ? packet.spec.lmax : -1
    fill = hasproperty(packet, :fill_shell_convention) ? packet.fill_shell_convention :
        hasproperty(packet, :spec) ? packet.spec.fill_shell_convention : "unknown"
    path = hasproperty(packet, :path) ? packet.path : ""
    density_row = packet.density_fit.row
    potential_row = packet.potential_fit.row
    return (;
        source,
        packet_path = path,
        atom,
        electron_count,
        basis_name,
        lmax,
        fill_shell_convention = fill,
        represented_dimension = reference.dimension,
        reference_orbital_count = reference.coefficient_count,
        represented_trace = reference.trace,
        represented_trace_loss = reference.trace_loss,
        represented_orthogonality_error = reference.occupied_orthogonality_error,
        density_fit_charge = density_row.charge,
        density_fit_charge_error = density_row.charge_error,
        density_fit_self_energy_nohalf = density_row.fit_self_energy,
        density_fit_exact_self_energy_nohalf = density_row.exact_self_energy,
        density_fit_self_energy_relative_error =
            density_row.self_energy_relative_error,
        potential_fit_term_count = length(packet.potential_fit.coefficients),
        potential_fit_source_coulomb_terms = potential_row.source_coulomb_terms,
        potential_fit_retained_rank = potential_row.retained_rank,
        potential_fit_radial_relmax = potential_row.relmax,
        potential_fit_tail_charge_error = potential_row.tail_charge_error,
        potential_fit_consistency_error = potential_row.consistency_error,
    )
end

function _build_screened_hartree_correction(
    V_IDA,
    J0_G,
    E0_G::Real,
    reference,
    additive_reference,
    expected_fit_consistency;
    packet = nothing,
    J0_G_exact = nothing,
    source::Symbol = :explicit_same_basis_inputs,
    representation_atol::Real = 1.0e-8,
    q0_atol::Real = 1.0e-12,
    input_symmetry_atol::Real = 1.0e-10,
    anchor_atol::Real = 1.0e-8,
)
    if packet !== nothing
        _require_atomic_reference_converged(packet, "screened-Hartree packet consumption")
        _reject_retired_potential_moment_polish(packet,
            "screened-Hartree packet consumption")
        _packet_potential_fit_consistency_error(
            packet, "screened-Hartree packet consumption")
    end
    V, V_input_symmetry_error = _screened_hartree_matrix("V_IDA", V_IDA)
    J, J_input_symmetry_error = _screened_hartree_matrix("J0_G", J0_G)
    V_input_symmetry_error <= input_symmetry_atol || throw(ArgumentError(
        "screened-Hartree V_IDA input symmetry error $(V_input_symmetry_error) exceeds $(input_symmetry_atol)"))
    J_input_symmetry_error <= input_symmetry_atol || throw(ArgumentError(
        "screened-Hartree J0_G input symmetry error $(J_input_symmetry_error) exceeds $(input_symmetry_atol)"))
    size(V) == size(J) ||
        throw(DimensionMismatch("V_IDA and J0_G dimensions differ"))
    isfinite(E0_G) || throw(ArgumentError("E0_G must be finite"))
    reference.dimension == size(V, 1) ||
        throw(DimensionMismatch(
            "represented reference dimension $(reference.dimension) does not match matrix dimension $(size(V, 1))",
        ))
    _screened_hartree_validate_reference(
        reference;
        representation_atol,
        q0_atol,
    )
    q0 = reference.q0
    Vq0 = Vector{Float64}(V * q0)
    f_app_direct = Matrix{Float64}(Diagonal(Vq0))
    delta_raw = Matrix{Float64}(J0_G) - f_app_direct
    delta_input_symmetry_error = norm(delta_raw - transpose(delta_raw), Inf)
    delta = _sym(J - f_app_direct)
    q0Vq0 = Float64(dot(q0, Vq0))
    constant = Float64(0.5 * q0Vq0 - 0.5 * Float64(E0_G))
    current_direct = Float64(0.5 * q0Vq0)
    delta_expectation = _screened_hartree_trace_product(reference.P0, delta)
    corrected_direct = current_direct + delta_expectation + constant
    exact_direct = Float64(0.5 * Float64(E0_G))
    exact_diff = nothing
    exact_relative_fro = NaN
    exact_max_abs = NaN
    exact_energy_identity_error = NaN
    if J0_G_exact !== nothing
        exact, exact_input_symmetry_error = _screened_hartree_matrix(
            "J0_G_exact", J0_G_exact)
        exact_input_symmetry_error <= input_symmetry_atol || throw(ArgumentError(
            "screened-Hartree J0_G_exact input symmetry error $(exact_input_symmetry_error) exceeds $(input_symmetry_atol)"))
        size(exact) == size(J) ||
            throw(DimensionMismatch("J0_G_exact dimension differs from J0_G"))
        exact_diff = _sym(J - exact)
        exact_relative_fro = norm(exact_diff) / max(norm(exact), eps(Float64))
        exact_max_abs = maximum(abs, exact_diff)
        exact_energy_identity_error =
            _screened_hartree_trace_product(reference.P0, exact) - E0_G
        abs(exact_energy_identity_error) <= anchor_atol || throw(ArgumentError(
            "screened-Hartree exact reference energy identity error $(exact_energy_identity_error) exceeds $(anchor_atol)"))
    end
    consistency_error = corrected_direct - exact_direct
    fit_validation_error = NaN
    if expected_fit_consistency === nothing
        abs(consistency_error) <= anchor_atol || throw(ArgumentError(
            "screened-Hartree direct energy anchor error $(consistency_error) exceeds $(anchor_atol)"))
    elseif !isnan(expected_fit_consistency)
        fit_validation_error = consistency_error - Float64(expected_fit_consistency)
        abs(fit_validation_error) <= representation_atol || throw(ArgumentError(
            "screened-Hartree fitted-potential consistency validation error $(fit_validation_error) exceeds $(representation_atol)"))
    else
        # Nobody knows the error of this fit. A field in another order than the orbitals usually gives far more than any fit, but not always.
        abs(consistency_error) <= 0.1 * abs(E0_G) || @warn "The field gives the reference density a self-repulsion that is far from the " *
            "one it comes with. Perhaps its functions stand in another order than those of the orbitals, or it belongs to another density." from_field = E0_G + consistency_error exact = Float64(E0_G)
    end
    # No other check sees a wrong order in V. Both numbers are the self-repulsion of the same density, once from V and once from
    # integrals. They agree to 4.8 percent or better in 86 bases of He, Be, Ne and Cr with ns = 3 to 6 and up to twice the default
    # core spacing.
    abs(q0Vq0 - E0_G) <= 0.1 * abs(E0_G) || @warn "V gives the reference density a self-repulsion that is far from the exact " *
        "one. Its functions may stand in another order than those of the field, or it is not divided by their integrals, or the " *
        "lattice is much too coarse for this density." from_V = q0Vq0 exact = Float64(E0_G)
    diagnostics = merge(isnothing(additive_reference) ? (;) : (; additive_reference), (;
        accounting =
            :screened_direct_electron_electron_interaction_not_physical_h1,
        q0_charge = sum(q0),
        q0_min = minimum(q0),
        q0_max = maximum(q0),
        P0_trace = reference.trace,
        P0_trace_loss = reference.trace_loss,
        P0_occupation_sum = reference.occupation_sum,
        represented_orthogonality_error = reference.occupied_orthogonality_error,
        J0_G_finite = all(isfinite, J),
        J0_G_input_symmetry_error = J_input_symmetry_error,
        J0_G_symmetry_error = norm(J - transpose(J), Inf),
        Delta_J0_finite = all(isfinite, delta),
        Delta_J0_input_symmetry_error = delta_input_symmetry_error,
        Delta_J0_symmetry_error = norm(delta - transpose(delta), Inf),
        E0_G_nohalf = Float64(E0_G),
        E_exact_direct = exact_direct,
        E_current_direct = current_direct,
        E_delta_expectation = delta_expectation,
        energy_constant = constant,
        E_corrected_direct_at_P0 = corrected_direct,
        direct_hartree_energy_anchor_error =
            expected_fit_consistency === nothing ? consistency_error : NaN,
        potential_fit_consistency_error =
            expected_fit_consistency === nothing ? NaN : consistency_error,
        potential_fit_expected_consistency_error =
            expected_fit_consistency === nothing ? NaN : Float64(expected_fit_consistency),
        potential_fit_consistency_validation_error = fit_validation_error,
        exact_reference_energy_identity_error = exact_energy_identity_error,
        potential_fit_exact_relative_fro = exact_relative_fro,
        potential_fit_exact_max_abs = exact_max_abs,
        V_IDA_input_symmetry_error = V_input_symmetry_error,
        V_IDA_symmetry_error = norm(V - transpose(V), Inf),
        V_IDA_finite = all(isfinite, V),
    ))
    return ScreenedHartreeCorrection(
        delta,
        constant,
        q0,
        reference.P0,
        J,
        f_app_direct,
        Vq0,
        Float64(E0_G),
        q0Vq0,
        "Delta_J0 + C is accounted as screened direct electron-electron/Hartree interaction, not as a physical kinetic/nuclear one-body change.",
        diagnostics,
        _packet_summary(packet, reference, source),
    )
end
function build_screened_hartree_correction(
    V_IDA, J0_G, E0_G::Real, reference_coefficients::AbstractMatrix{<:Real},
    occupations::AbstractVector{<:Real}; kwargs...)
    return _build_screened_hartree_correction(V_IDA, J0_G, E0_G,
        represented_reference_p0_q0(reference_coefficients, occupations), nothing,
        nothing;
        kwargs...)
end

function _public_screened_hartree_tolerances(representation_atol,
    density_nonnegativity_atol, symmetry_atol, closure_atol)
    values = Float64[representation_atol, density_nonnegativity_atol,
        symmetry_atol, closure_atol]
    all(isfinite, values) && all(>=(0.0), values) ||
        throw(ArgumentError("screened-Hartree tolerances must be finite and nonnegative"))
    return values
end

"""
    screened_hartree_correction(V, field, orbitals, occupations; representation_atol = 1e-8, density_nonnegativity_atol = 1e-12, symmetry_atol = 1e-10,
        closure_atol = 1e-8)

Gives a reference density ρ₀ its exact Coulomb energy and potential, and leaves V only the difference to it. The page
[Hartree screening](@ref) explains the method and has an example.

- `V` is the interaction, [already divided by the integrals](@ref "Is V divided by the integrals?") of the functions.
- `orbitals` are the orbitals of ρ₀, in columns, in the same orthonormal basis. They must be orthonormal, or the call stops. `occupations`
  are their numbers of electrons, both spins together. They can be fractions.
- `field` is the potential of ρ₀: an [`ExactRepresentedHartreeField`](@ref) or a [`FittedReferenceHartreeField`](@ref). The call does not
  compute it.

The functions must have the same order in `V`, `field` and `orbitals`. The call cannot check the order. It warns if V
or a fitted field gives the density a self-repulsion that is far from its own.

Add [`screened_hartree_delta_one_body`](@ref) to h and [`screened_hartree_energy_constant`](@ref) to the energy, and keep V as it is. The
keywords are the limits of the checks.
"""
function screened_hartree_correction(
    V_IDA,
    field::ExactRepresentedHartreeField,
    reference_coefficients,
    occupations;
    representation_atol::Real = 1.0e-8,
    density_nonnegativity_atol::Real = 1.0e-12,
    symmetry_atol::Real = 1.0e-10,
    closure_atol::Real = 1.0e-8,
)
    _public_screened_hartree_tolerances(representation_atol,
        density_nonnegativity_atol, symmetry_atol, closure_atol)
    reference = represented_reference_p0_q0(reference_coefficients, occupations)
    return _build_screened_hartree_correction(V_IDA, field.matrix,
        field.reference_coulomb_self_integral, reference, nothing, nothing;
        source = :exact_represented,
        representation_atol,
        q0_atol = density_nonnegativity_atol,
        input_symmetry_atol = symmetry_atol,
        anchor_atol = closure_atol)
end

function screened_hartree_correction(
    V_IDA,
    field::FittedReferenceHartreeField,
    reference_coefficients,
    occupations;
    representation_atol::Real = 1.0e-8,
    density_nonnegativity_atol::Real = 1.0e-12,
    symmetry_atol::Real = 1.0e-10,
    closure_atol::Real = 1.0e-8,
)
    _public_screened_hartree_tolerances(representation_atol,
        density_nonnegativity_atol, symmetry_atol, closure_atol)
    reference = represented_reference_p0_q0(reference_coefficients, occupations)
    # NaN: the right consistency error of this fit is not known here, so it is only reported.
    return _build_screened_hartree_correction(V_IDA, field.matrix,
        field.density_coulomb_self_integral, reference, nothing, NaN;
        source = :fitted_reference,
        representation_atol,
        q0_atol = density_nonnegativity_atol,
        input_symmetry_atol = symmetry_atol,
        anchor_atol = closure_atol)
end

"""
    screened_hartree_delta_one_body(correction)

The matrix that you add to h: J₀ − diagonal(V q₀), with the density q₀ of the reference on the functions.
"""
screened_hartree_delta_one_body(c::ScreenedHartreeCorrection) = copy(c.delta_one_body)

"""
    screened_hartree_energy_constant(correction)

The number that you add to the energy: ½ q₀ᵀ V q₀ − ½ (ρ₀|ρ₀).
"""
screened_hartree_energy_constant(c::ScreenedHartreeCorrection) = c.energy_constant

"""
    screened_hartree_consistency_error(correction)

Tr(P₀ J₀) − (ρ₀|ρ₀). It is zero up to rounding for an exact potential. For a fitted one it shows the error of the fit. It is not the error
of the energy.
"""
screened_hartree_consistency_error(c::ScreenedHartreeCorrection) =
    _screened_hartree_trace_product(c.P0, c.J0_G) - c.E0_G

"""
    screened_hartree_field_kind(correction)

`:exact_represented` or `:fitted_reference`, for the two kinds of `field`.
"""
function screened_hartree_field_kind(correction::ScreenedHartreeCorrection)
    kind = correction.packet_summary.source
    kind in (:exact_represented, :fitted_reference) ||
        throw(ArgumentError("correction was not assembled by the public supplied-field route"))
    return kind
end
function build_additive_screened_hartree_correction(
    V_IDA, J0_G, E0_G::Real, coefficient_blocks, occupation_blocks;
    packets = nothing,
    component_field_expectations = nothing,
    density_pair_energies = nothing,
    consistency_atol::Real = 1.0e-8,
    kwargs...)
    tolerance = Float64(consistency_atol)
    isfinite(tolerance) && tolerance >= 0 || throw(ArgumentError(
        "additive consistency_atol must be finite and nonnegative"))
    packet_backed = !isnothing(packets)
    fitted_backed = J0_G isa FittedReferenceHartreeField
    if fitted_backed
        packet_backed && throw(ArgumentError("explicit fitted field must not supply RHF packets"))
        E0_G == J0_G.density_coulomb_self_integral ||
            throw(ArgumentError("fitted field density energy mismatch"))
        J0_G = J0_G.matrix
    end
    if packet_backed || fitted_backed
        (!packet_backed || length(packets) == length(coefficient_blocks)) ||
            throw(DimensionMismatch("additive packet and coefficient block counts differ"))
        component_field_expectations !== nothing && density_pair_energies !== nothing ||
            throw(ArgumentError(
                "packet-backed additive correction requires component fields and density energies"))
    elseif component_field_expectations !== nothing || density_pair_energies !== nothing
        throw(ArgumentError(
            "additive fitted-potential component diagnostics require validated packets"))
    end
    foreach(something(packets, ())) do packet
        _require_atomic_reference_converged(packet,
            "additive screened-Hartree packet consumption")
        _reject_retired_potential_moment_polish(packet,
            "additive screened-Hartree packet consumption")
    end
    reference = represented_additive_reference_p0_q0(
        coefficient_blocks, occupation_blocks)
    additive_reference = (;
        block_count = length(coefficient_blocks),
        block_traces = reference.block_traces,
        interpacket_occupied_overlap_max = reference.cross_overlap_max)
    expected_fit_consistency = nothing
    if packet_backed || fitted_backed
        fields = Matrix{Float64}(component_field_expectations)
        energies = Matrix{Float64}(density_pair_energies)
        n = length(coefficient_blocks)
        size(fields) == (n, n) && size(energies) == (n, n) ||
            throw(DimensionMismatch("additive consistency matrix dimensions differ"))
        all(isfinite, fields) && all(isfinite, energies) || throw(ArgumentError(
            "additive consistency matrices must be finite"))
        if fitted_backed
            norm(energies - transpose(energies), Inf) <= tolerance &&
                abs(sum(energies) - E0_G) <= tolerance || throw(ArgumentError(
                    "fitted density energies must be symmetric and sum to the field energy"))
        end
        self_errors = diag(fields - energies)
        if packet_backed
            expected_self_errors = [_packet_potential_fit_consistency_error(packet,
                "additive screened-Hartree packet consumption") for packet in packets]
            self_validation_errors = self_errors - expected_self_errors
            maximum(abs, self_validation_errors) <= tolerance || throw(ArgumentError(
                "additive packet self-consistency mismatch exceeds $(tolerance)"))
            additive_reference = merge(additive_reference, (;
                expected_self_consistency_errors = expected_self_errors,
                self_consistency_validation_errors = self_validation_errors))
        end
        pair_cross_errors = fields + transpose(fields) - energies - transpose(energies)
        pair_cross_errors[diagind(pair_cross_errors)] .= 0.0
        decomposition_total = sum(self_errors) + 0.5 * sum(pair_cross_errors)
        assembled_total = _screened_hartree_trace_product(reference.P0, J0_G) - E0_G
        assembly_error = decomposition_total - assembled_total
        abs(assembly_error) <= tolerance || throw(ArgumentError(
            "additive fitted-potential self/cross decomposition error $(assembly_error) exceeds $(tolerance)"))
        expected_fit_consistency = decomposition_total
        additive_reference = merge(additive_reference, (;
            component_field_expectations = fields,
            density_pair_energies = energies,
            self_consistency_errors = self_errors,
            pair_cross_consistency_errors = pair_cross_errors,
            consistency_decomposition_total = decomposition_total,
            consistency_assembled_total = assembled_total,
            consistency_assembly_error = assembly_error))
    end
    return _build_screened_hartree_correction(V_IDA, J0_G, E0_G,
        reference, additive_reference, expected_fit_consistency;
        source = fitted_backed ? :fitted_reference : packet_backed ? :additive_atomic_packets :
            :explicit_additive_same_basis_inputs,
        kwargs...)
end

function _screened_hartree_vee(ham_or_matrix)
    if hasproperty(ham_or_matrix, :electron_electron_ida)
        return ham_or_matrix.electron_electron_ida
    end
    return ham_or_matrix
end

function _build_validated_atomic_packet_screened_hartree_correction(
    V_IDA, J0_G, E0_G, reference_coefficients, occupations, packet;
    source::Symbol, J0_G_exact = nothing, kwargs...)
    _require_atomic_reference_converged(
        packet, "screened-Hartree atomic packet consumption")
    _reject_retired_potential_moment_polish(packet,
        "screened-Hartree atomic packet consumption")
    source in (:potential_fit, :density_fit) ||
        throw(ArgumentError("source must be :potential_fit or :density_fit"))
    expected = source == :potential_fit ?
        _packet_potential_fit_consistency_error(
            packet, "screened-Hartree atomic packet consumption") : nothing
    return _build_screened_hartree_correction(V_IDA, J0_G, E0_G,
        represented_reference_p0_q0(reference_coefficients, occupations), nothing,
        expected; packet, J0_G_exact, source, kwargs...)
end

function build_atomic_packet_screened_hartree_correction(
    base,
    ham_or_V_IDA,
    packet;
    reference_coefficients::AbstractMatrix{<:Real},
    occupations::AbstractVector{<:Real} =
        hasproperty(packet, :occupations) ? packet.occupations :
        hasproperty(packet, :C_occ) ? fill(2.0, size(packet.C_occ, 2)) :
        throw(ArgumentError("packet occupations are required")),
    source::Symbol = :potential_fit,
    check_density_fit_matrix::Bool = false,
    center = nothing,
    kwargs...,
)
    _require_atomic_reference_converged(
        packet, "screened-Hartree atomic packet consumption")
    source in (:potential_fit, :density_fit) ||
        throw(ArgumentError("source must be :potential_fit or :density_fit"))
    J0 = isnothing(center) ?
        atomic_reference_packet_terminal_hartree_gg(base, packet; source) :
        atomic_reference_packet_terminal_hartree_gg(base, packet; source, center)
    J0_exact =
        check_density_fit_matrix && source == :potential_fit ?
        isnothing(center) ?
        atomic_reference_packet_terminal_hartree_gg(base, packet; source = :density_fit) :
        atomic_reference_packet_terminal_hartree_gg(base, packet; source = :density_fit, center) :
        nothing
    return _build_validated_atomic_packet_screened_hartree_correction(
        _screened_hartree_vee(ham_or_V_IDA),
        J0,
        _packet_self_energy_nohalf(packet),
        reference_coefficients,
        occupations,
        packet;
        J0_G_exact = J0_exact,
        source,
        kwargs...,
    )
end
