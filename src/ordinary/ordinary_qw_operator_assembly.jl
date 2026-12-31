function _qwrg_capture_timeg_report(
    build::F,
    label::AbstractString,
    timing::Bool;
    timing_io::IO = stdout,
) where {F<:Function}
    if !timing
        return @timeg label build()
    end

    old_config = TimeG._TIMING_CONFIG[]
    state = TimeG._timing_state()
    parent = isempty(state.stack) ? nothing : state.stack[end]
    root_count = length(state.roots)
    child_count = isnothing(parent) ? 0 : length(parent.children)
    try
        set_timing!(true)
        set_timing_live!(false)
        set_timing_thresholds!(expand = 0.0, drop = 0.0)
        result = @timeg label build()
        node = isnothing(parent) ? state.roots[root_count + 1] : parent.children[child_count + 1]
        isnothing(node) && throw(
            ArgumentError("QW TimeG capture expected exactly one root timing node"),
        )
        timing_report(timing_io, TimeG.TimingReport(TimeG.TimingNode[deepcopy(node)]))
        return result
    finally
        TimeG._TIMING_CONFIG[] = old_config
    end
end

function _qwrg_print_basis_counts(
    io::IO,
    carried_label::AbstractString,
    carried_count::Integer,
    raw_to_final::AbstractMatrix{<:Real},
)
    total_basis_dim = size(raw_to_final, 2)
    residual_count = total_basis_dim - carried_count
    println(
        io,
        "QW-RG basis counts  ",
        carried_label,
        "=",
        carried_count,
        "  residual_count=",
        residual_count,
        "  total_basis_dim=",
        total_basis_dim,
    )
    flush(io)
    return nothing
end

function _qwrg_square_dimension(matrix::AbstractMatrix, label::AbstractString)
    size(matrix, 1) == size(matrix, 2) || throw(
        DimensionMismatch("ordinary QW final packaging requires square $(label)"),
    )
    return size(matrix, 1)
end

function _qwrg_finalize_ordinary_cartesian_operators(
    basis,
    gaussian_data,
    gausslet_backend::Symbol,
    interaction_treatment::Symbol,
    expansion::CoulombGaussianExpansion;
    overlap::AbstractMatrix{<:Real},
    one_body_hamiltonian::AbstractMatrix{<:Real},
    interaction_matrix::AbstractMatrix{<:Real},
    orbital_data::AbstractVector{<:OrdinaryCartesianOrbital3D},
    gausslet_count::Integer,
    raw_to_final::AbstractMatrix{<:Real},
    residual_centers::AbstractMatrix{<:Real},
    residual_widths::AbstractMatrix{<:Real},
)
    final_dimension = _qwrg_square_dimension(overlap, "overlap matrix")
    _qwrg_square_dimension(one_body_hamiltonian, "one-body matrix") == final_dimension || throw(
        DimensionMismatch("ordinary QW final packaging requires one-body dimension to match overlap"),
    )
    _qwrg_square_dimension(interaction_matrix, "interaction matrix") == final_dimension || throw(
        DimensionMismatch("ordinary QW final packaging requires interaction dimension to match overlap"),
    )

    gausslet_count_value = Int(gausslet_count)
    0 <= gausslet_count_value <= final_dimension || throw(
        ArgumentError("ordinary QW final packaging requires 0 <= gausslet_count <= final dimension"),
    )
    residual_count = final_dimension - gausslet_count_value
    length(orbital_data) == final_dimension || throw(
        DimensionMismatch("ordinary QW final packaging requires one orbital record per final basis function"),
    )

    raw_to_final_matrix = Matrix{Float64}(raw_to_final)
    size(raw_to_final_matrix, 2) == final_dimension || throw(
        DimensionMismatch("ordinary QW final packaging requires raw_to_final columns to match final dimension"),
    )

    residual_centers_matrix = Matrix{Float64}(residual_centers)
    residual_widths_matrix = Matrix{Float64}(residual_widths)
    size(residual_centers_matrix) == (residual_count, 3) || throw(
        DimensionMismatch("ordinary QW final packaging requires residual_centers size to match residual count"),
    )
    size(residual_widths_matrix) == (residual_count, 3) || throw(
        DimensionMismatch("ordinary QW final packaging requires residual_widths size to match residual count"),
    )
    if residual_count > 0 && interaction_treatment == :mwg
        all(isfinite, residual_widths_matrix) && all(>(0.0), residual_widths_matrix) || throw(
            ArgumentError("ordinary QW final packaging requires finite positive residual_widths for :mwg"),
        )
    end

    return OrdinaryCartesianOperators3D(
        basis,
        gaussian_data,
        gausslet_backend,
        interaction_treatment,
        expansion,
        Matrix{Float64}(overlap),
        Matrix{Float64}(one_body_hamiltonian),
        Matrix{Float64}(interaction_matrix),
        OrdinaryCartesianOrbital3D[orbital for orbital in orbital_data],
        gausslet_count_value,
        residual_count,
        raw_to_final_matrix,
        residual_centers_matrix,
        residual_widths_matrix,
        :total_only,
    )
end

function _qwrg_supported_symbol_list(symbols::Tuple{Vararg{Symbol}})
    return join((string(":", value) for value in symbols), " or ")
end

function _qwrg_backend_validation_error(capabilities, gausslet_backend::Symbol)
    route_label = capabilities.route_label
    allowed_gausslet_backends = capabilities.allowed_gausslet_backends
    return "$(route_label) currently supports gausslet_backend = $(_qwrg_supported_symbol_list(allowed_gausslet_backends)); broader PGDG production-contract support is not yet implemented here (got gausslet_backend = :$(gausslet_backend))"
end

function _validate_operator_route_backend(context, gausslet_backend::Symbol)
    allowed_gausslet_backends = context.capabilities.allowed_gausslet_backends
    gausslet_backend in allowed_gausslet_backends || throw(
        ArgumentError(
            _qwrg_backend_validation_error(context.capabilities, gausslet_backend),
        ),
    )
    return gausslet_backend
end

function _validate_operator_route_interaction_treatment(
    context,
    interaction_treatment::Symbol,
)
    allowed_interaction_treatments = context.capabilities.allowed_interaction_treatments
    interaction_treatment in allowed_interaction_treatments && return interaction_treatment
    throw(ArgumentError(context.capabilities.interaction_treatment_error_message))
end

struct _QWRGAtomicBuildContext{B,GD,CM}
    basis::B
    gaussian_data::GD
    capabilities::CM
end

function _normalized_atomic_build_context(
    basis::MappedUniformBasis,
    gaussian_data::LegacyAtomicGaussianSupplement,
)
    return _QWRGAtomicBuildContext(
        basis,
        gaussian_data,
        (
            route_label = "ordinary_cartesian_qiu_white_operators",
            allowed_gausslet_backends = (:numerical_reference, :pgdg_localized_experimental),
            allowed_interaction_treatments = (:ggt_nearest, :mwg),
            interaction_treatment_error_message =
                "Qiu-White interaction_treatment must be :ggt_nearest or :mwg",
            timing_label = "qwrg.atomic_shell.total",
            bundle_label = "qwrg.atomic_shell.shared_bundle",
            raw_blocks_label = "qwrg.atomic_shell.raw_blocks",
            residual_space_label = "qwrg.atomic_shell.residual_space",
            one_body_label = "qwrg.atomic_shell.one_body",
            centers_label = "qwrg.atomic_shell.centers",
            interaction_label = "qwrg.atomic_shell.interaction",
            carried_count_label = "gausslet_count",
            residual_center_label = "Qiu-White residual-center extraction",
        ),
    )
end

"""
    ordinary_cartesian_vee_expectation(operators::OrdinaryCartesianOperators3D, orbital; overlap_tol = 1.0e-8)

Return the Coulomb repulsion of two electrons with opposite spins in the same orbital, `sum(p .* (V * p))` with
`p = orbital .^ 2 / norm(orbital)^2`. The basis must be orthonormal to within `overlap_tol`.
"""
function ordinary_cartesian_vee_expectation(
    operators::OrdinaryCartesianOperators3D,
    orbital::AbstractVector;
    overlap_tol::Real = 1.0e-8,
)
    length(orbital) == length(operators.orbital_data) ||
        throw(ArgumentError("orbital length must match the Qiu-White ordinary Cartesian orbital dimension"))
    overlap_error = norm(operators.overlap - I, Inf)
    overlap_error <= Float64(overlap_tol) || throw(
        ArgumentError(
            "ordinary_cartesian_vee_expectation currently requires an orthonormal final basis; got overlap error $(overlap_error)",
        ),
    )
    weights = Float64[abs2(coefficient) for coefficient in orbital]
    norm2 = sum(weights)
    norm2 > 0.0 || throw(ArgumentError("orbital must have nonzero norm"))
    weights ./= norm2
    return Float64(real(dot(weights, operators.interaction_matrix * weights)))
end

"""
    ordinary_cartesian_1s2_check(operators::OrdinaryCartesianOperators3D; overlap_tol = 1.0e-8)

Return the lowest orbital of one electron, its energy, and the Coulomb repulsion of two electrons in it. For one nucleus of
charge Z the exact values are -Z^2/2 and 5Z/8 hartree, so this is a quick test of a basis.
"""
function ordinary_cartesian_1s2_check(
    operators::OrdinaryCartesianOperators3D;
    overlap_tol::Real = 1.0e-8,
)
    decomposition = eigen(Hermitian(operators.one_body_hamiltonian))
    orbital = decomposition.vectors[:, 1]
    return (
        orbital_energy = Float64(decomposition.values[1]),
        orbital = orbital,
        vee_expectation = ordinary_cartesian_vee_expectation(
            operators,
            orbital;
            overlap_tol = overlap_tol,
        ),
        overlap_error = norm(operators.overlap - I, Inf),
    )
end

function _qwrg_carried_plus_residual_split(
    raw_to_final::AbstractMatrix{<:Real},
    carried_count::Integer,
    added_count::Integer;
    structure_tol::Real = 1.0e-12,
)
    size(raw_to_final, 1) == carried_count + added_count || return nothing
    size(raw_to_final, 2) >= carried_count || return nothing

    carried_block = Matrix{Float64}(raw_to_final[:, 1:carried_count])
    carried_identity = Matrix{Float64}(I, carried_count, carried_count)
    isapprox(
        carried_block[1:carried_count, :],
        carried_identity;
        atol = structure_tol,
        rtol = 0.0,
    ) || return nothing
    if added_count > 0 &&
       maximum(abs.(carried_block[(carried_count + 1):end, :])) > structure_tol
        return nothing
    end

    return (
        residual_carried_coefficients = Matrix{Float64}(raw_to_final[1:carried_count, (carried_count + 1):end]),
        residual_added_coefficients = Matrix{Float64}(raw_to_final[(carried_count + 1):end, (carried_count + 1):end]),
    )
end

function _qwrg_structured_final_one_body_matrices(
    carried_one_body::AbstractMatrix{<:Real},
    one_body_ga::AbstractMatrix{<:Real},
    one_body_aa::AbstractMatrix{<:Real},
    raw_to_final::AbstractMatrix{<:Real};
    structure_tol::Real = 1.0e-12,
)
    carried_count = size(carried_one_body, 1)
    size(carried_one_body, 2) == carried_count || throw(
        ArgumentError("structured final one-body mix requires a square carried block"),
    )
    size(one_body_ga, 1) == carried_count || throw(
        ArgumentError("structured final one-body mix requires a GA block with carried-row count"),
    )

    added_count = size(one_body_ga, 2)
    size(one_body_aa, 1) == added_count || throw(
        ArgumentError("structured final one-body mix requires a square added-added block"),
    )
    size(one_body_aa, 2) == added_count || throw(
        ArgumentError("structured final one-body mix requires a square added-added block"),
    )

    split = _qwrg_carried_plus_residual_split(
        raw_to_final,
        carried_count,
        added_count;
        structure_tol = structure_tol,
    )
    isnothing(split) && return nothing

    carried = Matrix{Float64}(carried_one_body)
    residual_count = size(raw_to_final, 2) - carried_count
    residual_count >= 0 || throw(
        ArgumentError("structured final one-body mix requires final dimension >= carried dimension"),
    )
    if residual_count == 0
        return nothing, 0.5 .* (carried .+ transpose(carried))
    end

    coupling = Matrix{Float64}(one_body_ga)
    added = Matrix{Float64}(one_body_aa)
    residual_carried_coefficients = split.residual_carried_coefficients
    residual_added_coefficients = split.residual_added_coefficients

    carried_residual =
        carried * residual_carried_coefficients +
        coupling * residual_added_coefficients
    residual_carried =
        transpose(residual_carried_coefficients) * carried +
        transpose(residual_added_coefficients) * transpose(coupling)
    residual_residual =
        transpose(residual_carried_coefficients) * carried_residual +
        transpose(residual_added_coefficients) *
        (
            transpose(coupling) * residual_carried_coefficients +
            added * residual_added_coefficients
        )

    final_one_body = Matrix{Float64}(undef, size(raw_to_final, 2), size(raw_to_final, 2))
    final_one_body[1:carried_count, 1:carried_count] = carried
    final_one_body[1:carried_count, (carried_count + 1):end] = carried_residual
    final_one_body[(carried_count + 1):end, 1:carried_count] = residual_carried
    final_one_body[(carried_count + 1):end, (carried_count + 1):end] = residual_residual
    return nothing, 0.5 .* (final_one_body .+ transpose(final_one_body))
end

function _qwrg_final_one_body_matrix_from_blocks(
    carried_one_body::AbstractMatrix{<:Real},
    one_body_ga::AbstractMatrix{<:Real},
    one_body_aa::AbstractMatrix{<:Real},
    raw_to_final::AbstractMatrix{<:Real},
)
    structured = _qwrg_structured_final_one_body_matrices(
        carried_one_body,
        one_body_ga,
        one_body_aa,
        raw_to_final,
    )
    !isnothing(structured) && return structured

    raw_one_body = [
        Matrix{Float64}(carried_one_body) Matrix{Float64}(one_body_ga)
        Matrix{Float64}(transpose(one_body_ga)) Matrix{Float64}(one_body_aa)
    ]
    final_one_body = Matrix{Float64}(transpose(raw_to_final) * raw_one_body * raw_to_final)
    return raw_one_body, 0.5 .* (final_one_body .+ transpose(final_one_body))
end

function _qwrg_one_body_matrices(
    gausslet_one_body::AbstractMatrix{<:Real},
    one_body_ga::AbstractMatrix{<:Real},
    one_body_aa::AbstractMatrix{<:Real},
    raw_to_final::AbstractMatrix{<:Real},
)
    return _qwrg_final_one_body_matrix_from_blocks(
        gausslet_one_body,
        one_body_ga,
        one_body_aa,
        raw_to_final,
    )
end

function _qwrg_nearest_indices(
    gausslet_orbitals::AbstractVector{<:CartesianProductOrbital3D},
    residual_centers::AbstractMatrix{<:Real},
)
    return Int[
        argmin(
            [
                (orbital.x - residual_centers[index, 1])^2 +
                (orbital.y - residual_centers[index, 2])^2 +
                (orbital.z - residual_centers[index, 3])^2 for orbital in gausslet_orbitals
            ],
        ) for index in axes(residual_centers, 1)
    ]
end

function _qwrg_effective_gaussians(
    residual_centers::AbstractMatrix{<:Real},
    residual_widths::AbstractMatrix{<:Real},
)
    nresidual = size(residual_centers, 1)
    x_gaussians = Gaussian[]
    y_gaussians = Gaussian[]
    z_gaussians = Gaussian[]
    for index in 1:nresidual
        push!(
            x_gaussians,
            Gaussian(center = residual_centers[index, 1], width = residual_widths[index, 1]),
        )
        push!(
            y_gaussians,
            Gaussian(center = residual_centers[index, 2], width = residual_widths[index, 2]),
        )
        push!(
            z_gaussians,
            Gaussian(center = residual_centers[index, 3], width = residual_widths[index, 3]),
        )
    end
    return x_gaussians, y_gaussians, z_gaussians
end

function _qwrg_interaction_matrix_nearest(
    gausslet_interaction::AbstractMatrix{<:Real},
    gausslet_orbitals::AbstractVector{<:CartesianProductOrbital3D},
    residual_centers::AbstractMatrix{<:Real},
)
    ngausslet = size(gausslet_interaction, 1)
    nresidual = size(residual_centers, 1)
    interaction = zeros(Float64, ngausslet + nresidual, ngausslet + nresidual)
    interaction[1:ngausslet, 1:ngausslet] .= Matrix{Float64}(gausslet_interaction)
    nearest = _qwrg_nearest_indices(gausslet_orbitals, residual_centers)
    for residual in 1:nresidual
        index = nearest[residual]
        interaction[1:ngausslet, ngausslet + residual] .= gausslet_interaction[:, index]
        interaction[ngausslet + residual, 1:ngausslet] .= gausslet_interaction[:, index]
    end
    for i in 1:nresidual, j in i:nresidual
        value = gausslet_interaction[nearest[i], nearest[j]]
        interaction[ngausslet + i, ngausslet + j] = value
        interaction[ngausslet + j, ngausslet + i] = value
    end
    return interaction
end

function _qwrg_mwg_interaction_components(
    bundle_x::_MappedOrdinaryGausslet1DBundle,
    bundle_y::_MappedOrdinaryGausslet1DBundle,
    bundle_z::_MappedOrdinaryGausslet1DBundle,
    expansion::CoulombGaussianExpansion,
    residual_centers::AbstractMatrix{<:Real},
    residual_widths::AbstractMatrix{<:Real},
)
    nresidual = size(residual_centers, 1)
    x_gaussians, y_gaussians, z_gaussians = _qwrg_effective_gaussians(residual_centers, residual_widths)
    pair_x = _qwrg_split_block_matrices(bundle_x, x_gaussians, expansion)
    pair_y = _qwrg_split_block_matrices(bundle_y, y_gaussians, expansion)
    pair_z = _qwrg_split_block_matrices(bundle_z, z_gaussians, expansion)
    analytic_x = _qwrg_gaussian_analytic_blocks(x_gaussians, expansion)
    analytic_y = _qwrg_gaussian_analytic_blocks(y_gaussians, expansion)
    analytic_z = _qwrg_gaussian_analytic_blocks(z_gaussians, expansion)
    # MWG pair factors are density-normalized kernel averages. The residual
    # effective Gaussians are unnormalized primitives, so raw pair integrals
    # must be divided by integral weights before the 3D products are assembled.
    x_weights = _qwrg_supplement_integral_weights(x_gaussians)
    y_weights = _qwrg_supplement_integral_weights(y_gaussians)
    z_weights = _qwrg_supplement_integral_weights(z_gaussians)
    pair_x_ga = _qwrg_density_normalized_pair_matrices(
        pair_x.pair_ga,
        pair_x.weight_gg,
        x_weights;
        label = "MWG x gausslet-residual",
    )
    pair_y_ga = _qwrg_density_normalized_pair_matrices(
        pair_y.pair_ga,
        pair_y.weight_gg,
        y_weights;
        label = "MWG y gausslet-residual",
    )
    pair_z_ga = _qwrg_density_normalized_pair_matrices(
        pair_z.pair_ga,
        pair_z.weight_gg,
        z_weights;
        label = "MWG z gausslet-residual",
    )
    pair_x_aa = _qwrg_density_normalized_pair_matrices(
        analytic_x.pair_aa,
        x_weights,
        x_weights;
        label = "MWG x residual-residual",
    )
    pair_y_aa = _qwrg_density_normalized_pair_matrices(
        analytic_y.pair_aa,
        y_weights,
        y_weights;
        label = "MWG y residual-residual",
    )
    pair_z_aa = _qwrg_density_normalized_pair_matrices(
        analytic_z.pair_aa,
        z_weights,
        z_weights;
        label = "MWG z residual-residual",
    )

    ngausslet =
        size(bundle_x.pgdg_intermediate.overlap, 1) *
        size(bundle_y.pgdg_intermediate.overlap, 1) *
        size(bundle_z.pgdg_intermediate.overlap, 1)
    gausslet_residual = zeros(Float64, ngausslet, nresidual)
    scratch = zeros(Float64, ngausslet)
    for residual in 1:nresidual
        column = view(gausslet_residual, :, residual)
        for term in eachindex(expansion.coefficients)
            fx = view(pair_x_ga[term], :, residual)
            fy = view(pair_y_ga[term], :, residual)
            fz = view(pair_z_ga[term], :, residual)
            _qwrg_fill_product_column!(scratch, fx, fy, fz)
            column .+= expansion.coefficients[term] .* scratch
        end
    end

    residual_residual = zeros(Float64, nresidual, nresidual)
    for i in 1:nresidual, j in i:nresidual
        value = 0.0
        for term in eachindex(expansion.coefficients)
            value += expansion.coefficients[term] *
                pair_x_aa[term][i, j] *
                pair_y_aa[term][i, j] *
                pair_z_aa[term][i, j]
        end
        residual_residual[i, j] = value
        residual_residual[j, i] = value
    end

    return (
        gausslet_residual = gausslet_residual,
        residual_residual = residual_residual,
    )
end

# Alg QW-RG step 8b, 8c, and 8d: Match exact residual moments by effective
# Gaussians and keep RG terms in the same two-index IDA representation.
# See docs/src/algorithms/qiu_white_residual_gaussian_route.md.
function _qwrg_interaction_matrix_mwg(
    gausslet_bundle::_MappedOrdinaryGausslet1DBundle,
    gausslet_interaction::AbstractMatrix{<:Real},
    expansion::CoulombGaussianExpansion,
    residual_centers::AbstractMatrix{<:Real},
    residual_widths::AbstractMatrix{<:Real},
)
    ngausslet = size(gausslet_interaction, 1)
    nresidual = size(residual_centers, 1)
    interaction = zeros(Float64, ngausslet + nresidual, ngausslet + nresidual)
    interaction[1:ngausslet, 1:ngausslet] .= Matrix{Float64}(gausslet_interaction)
    components = _qwrg_mwg_interaction_components(
        gausslet_bundle,
        gausslet_bundle,
        gausslet_bundle,
        expansion,
        residual_centers,
        residual_widths,
    )
    residual_range = (ngausslet + 1):(ngausslet + nresidual)
    interaction[1:ngausslet, residual_range] .= components.gausslet_residual
    interaction[residual_range, 1:ngausslet] .= transpose(components.gausslet_residual)
    interaction[residual_range, residual_range] .= components.residual_residual

    return interaction
end

function _qwrg_orbital_data(
    gausslet_orbitals::AbstractVector{<:CartesianProductOrbital3D},
    residual_centers::AbstractMatrix{<:Real},
    residual_widths::AbstractMatrix{<:Real},
)
    orbitals_out = OrdinaryCartesianOrbital3D[]
    for orbital in gausslet_orbitals
        push!(
            orbitals_out,
            OrdinaryCartesianOrbital3D(
                orbital.index,
                :gausslet,
                "g($(orbital.ix),$(orbital.iy),$(orbital.iz))",
                orbital.x,
                orbital.y,
                orbital.z,
                NaN,
                NaN,
                NaN,
            ),
        )
    end
    base_index = length(gausslet_orbitals)
    for index in axes(residual_centers, 1)
        push!(
            orbitals_out,
            OrdinaryCartesianOrbital3D(
                base_index + index,
                :residual_gaussian,
                string("rg", index),
                residual_centers[index, 1],
                residual_centers[index, 2],
                residual_centers[index, 3],
                residual_widths[index, 1],
                residual_widths[index, 2],
                residual_widths[index, 3],
            ),
        )
    end
    return orbitals_out
end

function _qwrg_raw_residual_moment_block(
    carried::AbstractMatrix{<:Real},
    ga::AbstractMatrix{<:Real},
    aa::AbstractMatrix{<:Real},
)
    return [Matrix{Float64}(carried) ga; transpose(ga) aa]
end

function _qwrg_residual_centers_and_widths_from_raw_moments(
    residual_data,
    carried_count::Integer,
    position_moments;
    interaction_treatment::Symbol,
    residual_accept_tol::Real,
    residual_center_label::AbstractString,
    x2_moment_builder = nothing,
)
    center_data = _qwrg_residual_center_data(
        residual_data.raw_overlap,
        position_moments.x,
        position_moments.y,
        position_moments.z,
        residual_data.raw_to_final,
        Int(carried_count),
    )
    residual_centers = center_data.centers
    residual_widths = fill(NaN, size(residual_centers, 1), 3)
    center_data.overlap_error <= Float64(residual_accept_tol) || throw(
        ArgumentError("$residual_center_label requires an orthonormal residual block"),
    )

    if interaction_treatment == :mwg
        x2_moment_builder === nothing && throw(
            ArgumentError("$residual_center_label MWG residual widths require second-moment blocks"),
        )
        x2_moments = x2_moment_builder()
        moment_data = _qwrg_residual_moment_data(
            residual_data.raw_overlap,
            position_moments.x,
            x2_moments.x,
            x2_moments.y,
            x2_moments.z,
            center_data,
        )
        residual_centers = moment_data.centers
        residual_widths = moment_data.widths
    end

    return residual_centers, residual_widths
end

function _qwrg_atomic_carried_data(
    gausslet_bundle,
)
    gg_blocks = _qwrg_gausslet_1d_blocks(gausslet_bundle)
    orbitals = _mapped_cartesian_orbitals(gausslet_bundle.pgdg_intermediate.centers)
    count = length(orbitals)
    overlap = zeros(Float64, count, count)
    _qwrg_fill_product_matrix!(
        overlap,
        gg_blocks.overlap_gg,
        gg_blocks.overlap_gg,
        gg_blocks.overlap_gg,
    )
    return (
        count = count,
        orbitals = orbitals,
        overlap = overlap,
        gg_blocks = gg_blocks,
    )
end

function _qwrg_atomic_residual_space(
    carried_data,
    blocks,
    residual_keep_policy::Symbol,
    residual_keep_tol::Float64,
    residual_accept_tol::Float64,
)
    return _qwrg_residual_space(
        carried_data.overlap,
        blocks.overlap_ga,
        blocks.overlap_aa;
        keep_policy = residual_keep_policy,
        keep_abs_tol = residual_keep_tol,
        accept_tol = residual_accept_tol,
    )
end

function _qwrg_atomic_final_one_body(
    carried_data,
    gausslet_bundle,
    blocks,
    expansion::CoulombGaussianExpansion,
    Z::Real,
    raw_to_final::AbstractMatrix{<:Real},
)
    one_body_aa = _qwrg_atomic_cartesian_one_body_aa(blocks, expansion; Z = Z)
    gg_blocks = carried_data.gg_blocks
    gausslet_one_body = _qwrg_gausslet_one_body_matrix(gg_blocks, expansion; Z = Z)
    one_body_ga = Matrix{Float64}(blocks.kinetic_ga)
    for term in eachindex(expansion.coefficients)
        one_body_ga .-= Float64(Z) * expansion.coefficients[term] .* blocks.factor_ga[term]
    end
    return _qwrg_one_body_matrices(
        gausslet_one_body,
        one_body_ga,
        one_body_aa,
        raw_to_final,
    )[2]
end

function _qwrg_atomic_residual_centers_and_widths(
    context::_QWRGAtomicBuildContext,
    carried_data,
    gausslet_bundle,
    blocks,
    residual_data,
    residual_accept_tol::Float64,
    interaction_treatment::Symbol,
)
    gg_blocks = carried_data.gg_blocks
    x_gg = _qwrg_gausslet_axis_matrix(gg_blocks, :x)
    y_gg = _qwrg_gausslet_axis_matrix(gg_blocks, :y)
    z_gg = _qwrg_gausslet_axis_matrix(gg_blocks, :z)
    position_moments = (
        x = _qwrg_raw_residual_moment_block(x_gg, blocks.position_x_ga, blocks.position_x_aa),
        y = _qwrg_raw_residual_moment_block(y_gg, blocks.position_y_ga, blocks.position_y_aa),
        z = _qwrg_raw_residual_moment_block(z_gg, blocks.position_z_ga, blocks.position_z_aa),
    )
    return _qwrg_residual_centers_and_widths_from_raw_moments(
        residual_data,
        carried_data.count,
        position_moments;
        interaction_treatment,
        residual_accept_tol,
        residual_center_label = context.capabilities.residual_center_label,
        x2_moment_builder = () -> begin
            gg_x2 = (
                overlap_gg = gg_blocks.overlap_gg,
                position_gg = gg_blocks.position_gg,
                x2_gg = gg_blocks.x2_gg,
            )
            x2_x_gg = _qwrg_gausslet_axis_matrix(gg_x2, :x; squared = true)
            x2_y_gg = _qwrg_gausslet_axis_matrix(gg_x2, :y; squared = true)
            x2_z_gg = _qwrg_gausslet_axis_matrix(gg_x2, :z; squared = true)
            return (
                x = _qwrg_raw_residual_moment_block(x2_x_gg, blocks.x2_x_ga, blocks.x2_x_aa),
                y = _qwrg_raw_residual_moment_block(x2_y_gg, blocks.x2_y_ga, blocks.x2_y_aa),
                z = _qwrg_raw_residual_moment_block(x2_z_gg, blocks.x2_z_ga, blocks.x2_z_aa),
            )
        end,
    )
end

function _qwrg_atomic_interaction_matrix(
    carried_data,
    gausslet_bundle,
    expansion::CoulombGaussianExpansion,
    residual_centers::AbstractMatrix{<:Real},
    residual_widths::AbstractMatrix{<:Real},
    interaction_treatment::Symbol,
)
    gausslet_interaction = _qwrg_gausslet_interaction_matrix(
        carried_data.gg_blocks,
        expansion,
    )
    if interaction_treatment == :ggt_nearest
        return _qwrg_interaction_matrix_nearest(
            gausslet_interaction,
            carried_data.orbitals,
            residual_centers,
        )
    end
    return _qwrg_interaction_matrix_mwg(
        gausslet_bundle,
        gausslet_interaction,
        expansion,
        residual_centers,
        residual_widths,
    )
end

function _ordinary_cartesian_qiu_white_operators_atomic(
    context::_QWRGAtomicBuildContext;
    expansion::CoulombGaussianExpansion,
    Z::Real,
    interaction_treatment::Symbol,
    gausslet_backend::Symbol,
    residual_keep_policy::Symbol = :near_null_only,
    timing::Bool,
)
    resolved_gausslet_backend = _resolve_mapped_ordinary_gausslet_backend(gausslet_backend)
    _validate_operator_route_backend(context, resolved_gausslet_backend)
    _validate_operator_route_interaction_treatment(context, interaction_treatment)
    residual_keep_policy_value = _qwrg_atomic_residual_keep_policy(residual_keep_policy)
    residual_keep_tol = _qwrg_atomic_residual_keep_tol()
    residual_accept_tol = _qwrg_atomic_residual_accept_tol()

    return _qwrg_capture_timeg_report(context.capabilities.timing_label, timing) do
        gausslet_bundle = @timeg context.capabilities.bundle_label begin
            _mapped_ordinary_gausslet_1d_bundle(
                context.basis;
                exponents = expansion.exponents,
                center = 0.0,
                backend = resolved_gausslet_backend,
            )
        end

        supplement3d = _atomic_cartesian_shell_supplement_3d(context.gaussian_data)
        blocks = @timeg context.capabilities.raw_blocks_label begin
            _qwrg_atomic_cartesian_blocks_3d(
                gausslet_bundle,
                supplement3d,
                expansion,
            )
        end

        carried_data = _qwrg_atomic_carried_data(
        gausslet_bundle)
        residual_data = @timeg context.capabilities.residual_space_label begin
            _qwrg_atomic_residual_space(
                carried_data,
                blocks,
                residual_keep_policy_value,
                residual_keep_tol,
                residual_accept_tol,
            )
        end
        timing && _qwrg_print_basis_counts(
            stdout,
            context.capabilities.carried_count_label,
            carried_data.count,
            residual_data.raw_to_final,
        )

        final_one_body = @timeg context.capabilities.one_body_label begin
            _qwrg_atomic_final_one_body(
                carried_data,
                gausslet_bundle,
                blocks,
                expansion,
                Z,
                residual_data.raw_to_final,
            )
        end

        residual_centers, residual_widths = @timeg context.capabilities.centers_label begin
            _qwrg_atomic_residual_centers_and_widths(
                context,
                carried_data,
                gausslet_bundle,
                blocks,
                residual_data,
                residual_accept_tol,
                interaction_treatment,
            )
        end

        interaction_matrix = @timeg context.capabilities.interaction_label begin
            _qwrg_atomic_interaction_matrix(
                carried_data,
                gausslet_bundle,
                expansion,
                residual_centers,
                residual_widths,
                interaction_treatment,
            )
        end

        return _qwrg_finalize_ordinary_cartesian_operators(
            context.basis,
            context.gaussian_data,
            resolved_gausslet_backend,
            interaction_treatment,
            expansion;
            overlap = residual_data.final_overlap,
            one_body_hamiltonian = final_one_body,
            interaction_matrix = 0.5 .* (interaction_matrix .+ transpose(interaction_matrix)),
            orbital_data = _qwrg_orbital_data(
                carried_data.orbitals,
                residual_centers,
                residual_widths,
            ),
            gausslet_count = carried_data.count,
            raw_to_final = residual_data.raw_to_final,
            residual_centers = residual_centers,
            residual_widths = residual_widths,
        )
    end
end

"""
    ordinary_cartesian_qiu_white_operators(
        basis::MappedUniformBasis,
        gaussian_data;
        expansion = coulomb_gaussian_expansion(),
        Z = 2.0,
        interaction_treatment = :mwg,
        gausslet_backend = :auto,
        residual_keep_policy = :near_null_only,
        timing = false,
    )

Build the paper-faithful Qiu-White residual-Gaussian ordinary Cartesian
reference Hamiltonian.

This path is intentionally separate from the current COMX/localized hybrid
route. It:

- keeps the full 3D gausslet product basis fixed
- orthogonalizes the added 3D Gaussian supplement against that full 3D space
- builds the one-body matrices exactly in the raw gausslet-plus-GTO space
- keeps the two-electron interaction in the same two-index integral-diagonal
  approximation (IDA) representation used for the gausslet channel

Allowed `interaction_treatment` values are:

- `:ggt_nearest`
- `:mwg`

`gausslet_backend = :auto` resolves to `:pgdg_localized_experimental`; use
`:numerical_reference` only when explicitly running the validation/debug
quadrature backend.

Set `timing = true` to print a TimeG phase tree for debugging the reference
implementation. This is intentionally narrow and does not add timing noise to
the broader library.

This is a reference path for validating the Qiu-White formulation, not yet a
claim that the ordinary branch is solver-ready.

This path now uses the explicit atomic-centered 3D Cartesian shell route for
all active atomic supplement content up to `lmax <= 6`, including pure `s`
shells.

`residual_keep_policy = :near_null_only` is now the canonical atomic
supplement keep contract. It keeps orthogonalized residual directions with
residual-overlap eigenvalue `> 1e-7`.

`residual_keep_policy = :legacy_profile` remains accepted only as a
compatibility alias for `:near_null_only`.

After residual directions are selected, the retained residual block is
explicitly stabilized back to overlap-orthonormality before any downstream
center/width extraction or raw-to-final transforms are used. The atomic
residual-center acceptance gate on that stabilized block is `1e-7`.
"""
function ordinary_cartesian_qiu_white_operators(
    basis::MappedUniformBasis,
    gaussian_data::LegacyAtomicGaussianSupplement;
    expansion::CoulombGaussianExpansion = coulomb_gaussian_expansion(),
    Z::Real = 2.0,
    interaction_treatment::Symbol = :mwg,
    gausslet_backend::Symbol = :auto,
    residual_keep_policy::Symbol = :near_null_only,
    timing::Bool = false,
    )
    context = _normalized_atomic_build_context(basis, gaussian_data)
    return _ordinary_cartesian_qiu_white_operators_atomic(
        context;
        expansion = expansion,
        Z = Z,
        interaction_treatment = interaction_treatment,
        gausslet_backend = gausslet_backend,
        residual_keep_policy = residual_keep_policy,
        timing = timing,
    )
end

"""
    ordinary_cartesian_qiu_white_operators(fixed_block, gaussian_data; kwargs...)

Stop with an error. `fixed_block` is an older nested basis, for one nucleus or two. Until version 0.2.1 this call added residual Gaussians to an older kind of nested basis. With
`interaction_treatment = :mwg` it left out the integrals w of the gausslets, so that the interaction between gausslets and
Gaussians came out several times too large. With `:ggt_nearest` it copied this interaction from the nearest gausslet, which is
crude. Use [`cartesian_residual_gto_mwg_system`](@ref), whose nested basis follows the paper on projected q-shells. It takes
other arguments: `cartesian_residual_gto_mwg_system(system; basis, supplement)`, three named tuples.
"""
function ordinary_cartesian_qiu_white_operators(
    ::_NestedFixedBlock3D,
    ::Union{
        LegacyAtomicGaussianSupplement,
        LegacyBondAlignedDiatomicGaussianSupplement,
        LegacyBondAlignedHeteronuclearGaussianSupplement,
    };
    kwargs...,
)
    throw(ArgumentError(
        "residual Gaussians can no longer be added to this older kind of nested basis. With interaction_treatment = :mwg " *
        "their interaction with the gausslets came out several times too large, and :ggt_nearest is a crude approximation. " *
        "Use cartesian_residual_gto_mwg_system(system; basis, supplement). Its documentation shows the three arguments. " *
        "Version 0.2.1 repeats old runs."))
end
