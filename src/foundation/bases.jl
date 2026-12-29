const _BASIS_GRID_SIGMA = 3.0
const _BASIS_GRID_S0 = 6.5
const _BASIS_GRID_MARGIN = 20.0
const _BASIS_EIG_TOL = 1.0e-10
const _CONSTRUCTION_GRID_TOL = 1.0e-6
const _CONSTRUCTION_GRID_MAXITER = 5

_as_family(family_value::GaussletFamily) = family_value
_as_family(family_value::Symbol) = GaussletFamily(family_value)

function _identity_mapping(mapping_value::AbstractCoordinateMapping)
    return mapping_value isa IdentityMapping
end

function _basis_grid_h(reference_spacing::Float64, grid_h_value::Union{Nothing, Real} = nothing)
    if grid_h_value === nothing
        return min(0.02, reference_spacing / 25.0)
    end
    h = Float64(grid_h_value)
    h > 0.0 || throw(ArgumentError("grid_h must be positive"))
    return h
end

function _select_construction_data(
    build_once::Function,
    quality_measure::Function,
    start_h::Float64;
    refine_grid_h::Bool,
)
    if !refine_grid_h
        return build_once(start_h)
    end

    h_try = start_h
    best_data = nothing
    best_deviation = Inf
    for _ in 1:_CONSTRUCTION_GRID_MAXITER
        data = build_once(h_try)
        deviation = quality_measure(data)
        if deviation < best_deviation
            best_data = data
            best_deviation = deviation
        end
        deviation <= _CONSTRUCTION_GRID_TOL && return data
        h_try /= 2.0
    end
    @warn "basis construction exhausted its half-grid overlap refinement; returning the best attempt" best_deviation target = _CONSTRUCTION_GRID_TOL
    return best_data
end

function _make_erf_grid(; h::Real, rmax::Real, sigma::Real = _BASIS_GRID_SIGMA, s0::Real = _BASIS_GRID_S0)
    h > 0 || throw(ArgumentError("internal grid spacing must be positive"))
    rmax > 0 || throw(ArgumentError("internal grid extent must be positive"))

    points = Float64[]
    weights = Float64[]
    k = 0
    root_pi = sqrt(pi)
    while true
        s = k + 0.5
        z = (s / sigma) - s0
        gate = 0.5 * _erfc(-z)
        gate_prime = exp(-(z * z)) / (root_pi * sigma)
        point = h * s * gate
        weight = h * (gate + s * gate_prime)
        push!(points, point)
        push!(weights, weight)
        point >= rmax && break
        k += 1
    end
    return points, weights
end

_integrate(values::AbstractVector{<:Real}, weights::AbstractVector{<:Real}) = sum(weights .* values)
_integrate_x(values::AbstractVector{<:Real}, x::AbstractVector{<:Real}, weights::AbstractVector{<:Real}) =
    sum(weights .* x .* values)

function _seed_scalar_integrals(phi::Function, js::Vector{Int}, x::Vector{Float64}, weights::Vector{Float64})
    nseed = length(js)
    norms = zeros(Float64, nseed)
    totals = zeros(Float64, nseed)
    sampled = zeros(Float64, length(x), nseed)
    for column in 1:nseed
        values = [phi(js[column], xi) for xi in x]
        sampled[:, column] = values
        norms[column] = _integrate(values .* values, weights)
        totals[column] = _integrate(values, weights)
    end
    return norms, totals, sampled
end

struct _IntervalSampledSetupVector
    first_index::Int
    values::Vector{Float64}
end

_interval_last_index(sample::_IntervalSampledSetupVector) = sample.first_index + length(sample.values) - 1

function _grid_active_interval(xgrid::Vector{Float64}, lower::Float64, upper::Float64)
    first_index = searchsortedfirst(xgrid, lower)
    last_index = searchsortedlast(xgrid, upper)
    if first_index > last_index || first_index > length(xgrid) || last_index < 1
        return 1, 0
    end
    return max(1, first_index), min(length(xgrid), last_index)
end

struct _GaussletSetupSampler
    gausslet_spacing::Float64
    primitive_spacing::Float64
    support_radius::Float64
    coefficients::Vector{Float64}
    relative_centers::Vector{Float64}
end

function _gausslet_setup_sampler(family_value::GaussletFamily, spacing::Float64)
    coefficients_full = _full_family_coefficients(family_value.positive_coefficients)
    family_radius = length(family_value.positive_coefficients) - 1
    primitive_spacing = spacing / 3.0
    scale = 1.0 / sqrt(2.0 * pi * spacing)
    coefficients = Float64[scale * coefficient for coefficient in coefficients_full]
    relative_centers = Float64[primitive_spacing * offset for offset in (-family_radius):family_radius]
    support_radius = primitive_spacing * (family_radius + 12.0)
    return _GaussletSetupSampler(spacing, primitive_spacing, support_radius, coefficients, relative_centers)
end

function _sample_shifted_gausslet(
    sampler::_GaussletSetupSampler,
    shift_index::Int,
    xgrid::Vector{Float64},
)
    center_value = shift_index * sampler.gausslet_spacing
    first_index, last_index = _grid_active_interval(
        xgrid,
        center_value - sampler.support_radius,
        center_value + sampler.support_radius,
    )
    last_index < first_index && return _IntervalSampledSetupVector(1, Float64[])

    values = Vector{Float64}(undef, last_index - first_index + 1)
    nterms = length(sampler.coefficients)
    @inbounds for grid_index in first_index:last_index
        x = xgrid[grid_index]
        total = 0.0
        # The Gaussians stand one width apart. Those more than 12 widths away give less than 1e-31.
        nearest = round(Int, (x - center_value) / sampler.primitive_spacing) + (nterms + 1) ÷ 2
        for term in max(1, nearest - 13):min(nterms, nearest + 13)
            z = (x - center_value - sampler.relative_centers[term]) / sampler.primitive_spacing
            total += sampler.coefficients[term] * exp(-0.5 * z * z)
        end
        values[grid_index - first_index + 1] = total
    end
    return _IntervalSampledSetupVector(first_index, values)
end

function _shifted_gausslet_value(
    sampler::_GaussletSetupSampler,
    shift_index::Int,
    x::Float64,
)
    center_value = shift_index * sampler.gausslet_spacing
    abs(x - center_value) > sampler.support_radius && return 0.0

    total = 0.0
    @inbounds for term in eachindex(sampler.coefficients)
        z = (x - center_value - sampler.relative_centers[term]) / sampler.primitive_spacing
        total += sampler.coefficients[term] * exp(-0.5 * z * z)
    end
    return total
end

function _sample_shifted_gausslets(
    family_value::GaussletFamily,
    js::Vector{Int},
    xgrid::Vector{Float64},
    spacing::Float64,
)
    sampler = _gausslet_setup_sampler(family_value, spacing)
    samples = Vector{_IntervalSampledSetupVector}(undef, length(js))
    for index in eachindex(js)
        samples[index] = _sample_shifted_gausslet(sampler, js[index], xgrid)
    end
    return sampler, samples
end

function _sample_xgaussian_interval(xgaussian::XGaussian, xgrid::Vector{Float64})
    lower, upper = _reference_bounds(xgaussian)
    first_index, last_index = _grid_active_interval(xgrid, lower, upper)
    last_index < first_index && return _IntervalSampledSetupVector(1, Float64[])

    values = Vector{Float64}(undef, last_index - first_index + 1)
    @inbounds for grid_index in first_index:last_index
        x = xgrid[grid_index]
        values[grid_index - first_index + 1] = value(xgaussian, x)
    end
    return _IntervalSampledSetupVector(first_index, values)
end

function _sample_xgaussian_intervals(xgaussians::Vector{XGaussian}, xgrid::Vector{Float64})
    samples = Vector{_IntervalSampledSetupVector}(undef, length(xgaussians))
    for index in eachindex(xgaussians)
        samples[index] = _sample_xgaussian_interval(xgaussians[index], xgrid)
    end
    return samples
end

function _interval_weighted_sum(sample::_IntervalSampledSetupVector, weights::Vector{Float64})
    total = 0.0
    @inbounds for local_index in eachindex(sample.values)
        grid_index = sample.first_index + local_index - 1
        total += sample.values[local_index] * weights[grid_index]
    end
    return total
end

function _interval_weighted_dot(
    a::_IntervalSampledSetupVector,
    b::_IntervalSampledSetupVector,
    weights::Vector{Float64},
)
    overlap_first = max(a.first_index, b.first_index)
    overlap_last = min(_interval_last_index(a), _interval_last_index(b))
    overlap_last < overlap_first && return 0.0

    offset_a = overlap_first - a.first_index + 1
    offset_b = overlap_first - b.first_index + 1
    total = 0.0
    @inbounds for grid_index in overlap_first:overlap_last
        total += a.values[offset_a] * b.values[offset_b] * weights[grid_index]
        offset_a += 1
        offset_b += 1
    end
    return total
end

function _interval_gram_matrix(
    samples::Vector{_IntervalSampledSetupVector},
    weights::Vector{Float64},
)
    nsamples = length(samples)
    gram = zeros(Float64, nsamples, nsamples)
    for a in 1:nsamples
        gram[a, a] = _interval_weighted_dot(samples[a], samples[a], weights)
        for b in (a + 1):nsamples
            value_ab = _interval_weighted_dot(samples[a], samples[b], weights)
            gram[a, b] = value_ab
            gram[b, a] = value_ab
        end
    end
    return gram
end

function _interval_cross_gram_matrix(
    left_samples::Vector{_IntervalSampledSetupVector},
    right_samples::Vector{_IntervalSampledSetupVector},
    weights::Vector{Float64},
)
    gram = zeros(Float64, length(left_samples), length(right_samples))
    for a in eachindex(left_samples)
        for b in eachindex(right_samples)
            gram[a, b] = _interval_weighted_dot(left_samples[a], right_samples[b], weights)
        end
    end
    return gram
end

function _interval_sample_matrix(samples::Vector{_IntervalSampledSetupVector}, npoints::Int)
    matrix = zeros(Float64, npoints, length(samples))
    for column in eachindex(samples)
        sample = samples[column]
        isempty(sample.values) && continue
        last_index = _interval_last_index(sample)
        matrix[sample.first_index:last_index, column] = sample.values
    end
    return matrix
end

function _assemble_halfline_seed(
    phi::Function,
    js::Vector{Int},
    x::Vector{Float64},
    weights::Vector{Float64};
    scale::Union{Nothing, Vector{Float64}} = nothing,
)
    nseed = length(js)
    overlap = zeros(Float64, nseed, nseed)
    position = zeros(Float64, nseed, nseed)
    for a in 1:nseed
        va = [phi(js[a], xi) for xi in x]
        if scale !== nothing
            va .*= scale[a]
        end
        for b in a:nseed
            vb = [phi(js[b], xi) for xi in x]
            if scale !== nothing
                vb .*= scale[b]
            end
            product = va .* vb
            s_ab = _integrate(product, weights)
            x_ab = _integrate_x(product, x, weights)
            overlap[a, b] = s_ab
            overlap[b, a] = s_ab
            position[a, b] = x_ab
            position[b, a] = x_ab
        end
    end
    return overlap, position
end

function _pivot_projection_transform(seed::Gausslet, js::Vector{Int}, scale::Vector{Float64}, spacing::Float64)
    nseed = length(js)
    values_at_origin = zeros(Float64, nseed)
    for index in 1:nseed
        values_at_origin[index] = scale[index] * seed(-js[index] * spacing)
    end
    pivot = argmax(abs.(values_at_origin))
    pivot_value = values_at_origin[pivot]
    pivot_value == 0.0 && throw(ArgumentError("failed to identify a delta-at-origin pivot direction"))

    transform = zeros(Float64, nseed, nseed - 1)
    column = 1
    for row in 1:nseed
        row == pivot && continue
        transform[row, column] = 1.0
        transform[pivot, column] -= values_at_origin[row] / pivot_value
        column += 1
    end
    return transform
end

function _s_invsqrt_reduced(overlap::AbstractMatrix{<:Real}; tol::Float64 = _BASIS_EIG_TOL)
    decomposition = eigen(Symmetric(Matrix{Float64}(overlap)))
    keep = findall(>(tol), decomposition.values)
    isempty(keep) && throw(ArgumentError("no overlap eigenvalues exceeded the internal cutoff"))
    vectors = decomposition.vectors[:, keep]
    invhalf = Diagonal(1.0 ./ sqrt.(decomposition.values[keep]))
    return vectors, invhalf
end

function _comx_reduced(vectors::AbstractMatrix{<:Real}, invhalf::Diagonal, position::AbstractMatrix{<:Real})
    projected = Matrix(Symmetric(vectors' * position * vectors))
    localized = Matrix(Symmetric(invhalf * projected * invhalf))
    decomposition = eigen(Symmetric(localized))
    return decomposition.vectors, decomposition.values
end

function _sign_fix_columns!(coefficients_matrix::Matrix{Float64}, sampled_values::Matrix{Float64}, weights::Vector{Float64})
    integrals = vec((weights' * sampled_values) * coefficients_matrix)
    for column in 1:size(coefficients_matrix, 2)
        if integrals[column] < 0.0
            coefficients_matrix[:, column] .*= -1.0
        end
    end
    return coefficients_matrix
end

function _finalize_localized_basis(
    base_coefficients::Matrix{Float64},
    sampled_values::Matrix{Float64},
    position_seed::Matrix{Float64},
    weights::Vector{Float64},
)
    weighted_values = sampled_values * base_coefficients
    weighted_values .*= sqrt.(weights)
    factorization = qr(weighted_values)
    ortho_coefficients = base_coefficients / Matrix(factorization.R)
    localized_position = Matrix(Symmetric(ortho_coefficients' * position_seed * ortho_coefficients))
    decomposition = eigen(Symmetric(localized_position))
    final_coefficients = ortho_coefficients * decomposition.vectors
    _sign_fix_columns!(final_coefficients, sampled_values, weights)
    return final_coefficients, decomposition.values
end

function _halfline_seed_primitive_layer(js::Vector{Int}, family_value::GaussletFamily, spacing::Float64)
    full_coefficients = _full_family_coefficients(family_value.positive_coefficients)
    radius = length(family_value.positive_coefficients) - 1
    primitive_indices = collect((3 * first(js) - radius):(3 * last(js) + radius))
    matrix = zeros(Float64, length(primitive_indices), length(js))
    scale = 1.0 / sqrt(2.0 * pi * spacing)
    stencil_coefficients = Float64[scale * coefficient for coefficient in full_coefficients]

    for column in eachindex(js)
        j = js[column]
        row = 1
        for offset in primitive_indices
            local_offset = offset - 3 * j
            if -radius <= local_offset <= radius
                matrix[row, column] = stencil_coefficients[local_offset + radius + 1]
            end
            row += 1
        end
    end

    primitive_spacing = spacing / 3.0
    primitive_list = AbstractPrimitiveFunction1D[
        HalfLineGaussian(center = index * primitive_spacing, width = primitive_spacing)
        for index in primitive_indices
    ]
    return matrix, primitive_list
end

function _fullline_basis_primitive_layer(
    center_data::Vector{Float64},
    family_value::GaussletFamily,
    spacing::Float64,
)
    full_coefficients = _full_family_coefficients(family_value.positive_coefficients)
    radius = length(family_value.positive_coefficients) - 1
    primitive_indices = collect((-radius):(3 * (length(center_data) - 1) + radius))
    matrix = zeros(Float64, length(primitive_indices), length(center_data))
    scale = 1.0 / sqrt(2.0 * pi * spacing)
    stencil_coefficients = Float64[scale * coefficient for coefficient in full_coefficients]

    for column in eachindex(center_data)
        j = column - 1
        row = 1
        for offset in primitive_indices
            local_offset = offset - 3 * j
            if -radius <= local_offset <= radius
                matrix[row, column] = stencil_coefficients[local_offset + radius + 1]
            end
            row += 1
        end
    end

    primitive_spacing = spacing / 3.0
    first_center = first(center_data)
    primitive_list = AbstractPrimitiveFunction1D[
        Gaussian(center = first_center + index * primitive_spacing, width = primitive_spacing)
        for index in primitive_indices
    ]
    return primitive_list, matrix
end

function _with_mapping(primitives_ref::Vector{AbstractPrimitiveFunction1D}, mapping_value::AbstractCoordinateMapping)
    if _identity_mapping(mapping_value)
        return primitives_ref
    end
    return AbstractPrimitiveFunction1D[Distorted(primitive, mapping_value) for primitive in primitives_ref]
end

function _shared_stencil_from_column(
    coefficient_matrix::AbstractMatrix{Float64},
    column::Integer,
    primitive_list::Vector{AbstractPrimitiveFunction1D},
)
    return FunctionStencil(view(coefficient_matrix, :, column), primitive_list)
end

function _integral_weights_from_representation(
    primitive_list::Vector{AbstractPrimitiveFunction1D},
    coefficient_matrix::AbstractMatrix{Float64},
)
    primitive_weights = Float64[integral_weight(primitive) for primitive in primitive_list]
    return vec(transpose(coefficient_matrix) * primitive_weights)
end

function _build_halfline_coefficients(spec; grid_h::Float64)
    spacing = spec.reference_spacing
    reference_max = uofx(spec.mapping_value, spec.xmax)
    reference_max > 0.0 || throw(ArgumentError("HalfLineBasisSpec requires xmax to map to a positive reference range"))

    jneg = spec.tails
    jpos_save = max(1, ceil(Int, reference_max / spacing))
    jpos_build = jpos_save + spec.tails

    seed = Gausslet(spec.family_value; center = 0.0, spacing = spacing)
    phi = (j::Int, x::Float64) -> seed(x - j * spacing)
    grid_max = max(reference_max + _BASIS_GRID_MARGIN * spacing, (jpos_build + _BASIS_GRID_MARGIN) * spacing)
    xgrid, weights = _make_erf_grid(; h = grid_h, rmax = grid_max)
    js = collect(-jneg:jpos_build)

    norms, _, sampled_values = _seed_scalar_integrals(phi, js, xgrid, weights)
    scale = 1.0 ./ sqrt.(norms)
    projection = _pivot_projection_transform(seed, js, scale, spacing)
    overlap_seed, position_seed = _assemble_halfline_seed(phi, js, xgrid, weights; scale = scale)

    reduced_overlap = Matrix(Symmetric(projection' * overlap_seed * projection))
    reduced_position = Matrix(Symmetric(projection' * position_seed * projection))
    vectors, invhalf = _s_invsqrt_reduced(reduced_overlap)
    localizer, reference_centers_full = _comx_reduced(vectors, invhalf, reduced_position)
    coefficients_full = Diagonal(scale) * (projection * (vectors * (invhalf * localizer)))
    _sign_fix_columns!(coefficients_full, sampled_values, weights)

    nkeep = jneg + jpos_save
    return (
        grid_h = grid_h,
        grid_max = grid_max,
        spacing = spacing,
        seed = seed,
        js = js,
        coefficient_seed = coefficients_full[:, 1:nkeep],
        reference_center_data = collect(reference_centers_full[1:nkeep]),
    )
end

function _halfline_overlap_deviation(data)
    phi = (j::Int, x::Float64) -> data.seed(x - j * data.spacing)
    xcheck, weights_check = _make_erf_grid(; h = data.grid_h / 2.0, rmax = data.grid_max)
    _, _, sampled_seed = _seed_scalar_integrals(phi, data.js, xcheck, weights_check)
    basis_values = sampled_seed * data.coefficient_seed
    overlap = basis_values' * (weights_check .* basis_values)
    return norm(overlap - I, Inf)
end

function _xgaussian_sample_matrix(xgaussians::Vector{XGaussian}, xgrid::Vector{Float64})
    matrix = zeros(Float64, length(xgrid), length(xgaussians))
    for column in eachindex(xgaussians)
        matrix[:, column] = [value(xgaussians[column], x) for x in xgrid]
    end
    return matrix
end

function _radial_rmax_target_odd_count(spec, spacing::Float64)
    reference_max = uofx(spec.mapping_value, spec.rmax)
    reference_max > 0.0 || throw(ArgumentError("RadialBasisSpec requires rmax to map to a positive reference range"))
    ratio = reference_max / spacing
    if spec.rmax_count_policy == :ceil_reference
        return max(1, ceil(Int, ratio))
    elseif spec.rmax_count_policy == :legacy_strict_trim
        return max(1, floor(Int, prevfloat(ratio)))
    end
    throw(ArgumentError("unsupported rmax_count_policy=$(spec.rmax_count_policy)"))
end

function _build_radial_coefficients(spec; grid_h::Float64)
    spacing = spec.reference_spacing
    ninj = length(spec.xgaussians)
    target_odd_count =
        if spec.count !== nothing
            spec.count > spec.odd_even_kmax + ninj ||
                throw(ArgumentError("RadialBasisSpec count must exceed odd_even_kmax + length(xgaussians)"))
            spec.count - spec.odd_even_kmax - ninj
        else
            _radial_rmax_target_odd_count(spec, spacing)
        end

    lseed = target_odd_count + spec.tails
    lseed >= 1 || throw(ArgumentError("radial construction requires at least one odd mode"))
    spec.odd_even_kmax <= lseed ||
        throw(ArgumentError("odd_even_kmax must not exceed the internal seed-window size"))

    reference_target =
        spec.count === nothing ? uofx(spec.mapping_value, spec.rmax) : target_odd_count * spacing
    grid_max = max(reference_target + _BASIS_GRID_MARGIN * spacing, (lseed + _BASIS_GRID_MARGIN) * spacing)
    xgrid, weights = _make_erf_grid(; h = grid_h, rmax = grid_max)
    xweights = xgrid .* weights
    js = collect(-lseed:lseed)

    seed_sampler, sampled_seed_intervals = _sample_shifted_gausslets(spec.family_value, js, xgrid, spacing)
    overlap_seed = _interval_gram_matrix(sampled_seed_intervals, weights)
    position_seed = _interval_gram_matrix(sampled_seed_intervals, xweights)

    nseed = length(js)
    odd_block = zeros(Float64, nseed, lseed)
    for k in 1:lseed
        ip = (lseed + 1) + k
        im = (lseed + 1) - k
        odd_block[ip, k] = 1.0
        odd_block[im, k] = -1.0
    end

    even_block = zeros(Float64, nseed, spec.odd_even_kmax + 1)
    even_block[lseed + 1, 1] = 1.0
    for k in 1:spec.odd_even_kmax
        ip = (lseed + 1) + k
        im = (lseed + 1) - k
        even_block[ip, k + 1] = 1.0
        even_block[im, k + 1] = 1.0
    end

    function normalize_columns(block::Matrix{Float64})
        overlap = overlap_seed * block
        norms = vec(sum(block .* overlap; dims = 1))
        any(norms .<= 0.0) && throw(ArgumentError("encountered a nonpositive block norm during radial construction"))
        return block * Diagonal(1.0 ./ sqrt.(norms))
    end

    odd_normalized = normalize_columns(odd_block)
    odd_overlap = Matrix(Symmetric(odd_normalized' * overlap_seed * odd_normalized))
    odd_position = Matrix(Symmetric(odd_normalized' * position_seed * odd_normalized))
    odd_vectors, odd_invhalf = _s_invsqrt_reduced(odd_overlap)
    odd_localizer, _ = _comx_reduced(odd_vectors, odd_invhalf, odd_position)
    odd_coefficients = odd_normalized * (odd_vectors * (odd_invhalf * odd_localizer))

    even_clean = Matrix{Float64}(undef, nseed, 0)
    if spec.odd_even_kmax > 0
        even_normalized = normalize_columns(even_block)
        even_projection = odd_coefficients' * (overlap_seed * even_normalized)
        even_clean = even_normalized .- (odd_coefficients * even_projection)

        delta_values = [_shifted_gausslet_value(seed_sampler, j, 0.0) for j in js]
        delta_direction = vec(delta_values' * even_clean)
        denom = dot(delta_direction, delta_direction)
        if denom > 0.0
            unit = delta_direction ./ sqrt(denom)
            sign_value = unit[1] >= 0.0 ? 1.0 : -1.0
            reflector = copy(unit)
            reflector[1] += sign_value
            beta = dot(reflector, reflector)
            beta == 0.0 && throw(ArgumentError("failed to remove the radial delta direction"))
            householder = Matrix{Float64}(I, length(unit), length(unit)) .-
                          (2.0 / beta) .* (reflector * reflector')
            even_clean = even_clean * householder[:, 2:end]
        end
    end

    combined_base = hcat(odd_coefficients, even_clean)
    sampled_combined = _interval_sample_matrix(sampled_seed_intervals, length(xgrid))
    position_combined = position_seed

    if ninj > 0
        sampled_x_intervals = _sample_xgaussian_intervals(spec.xgaussians, xgrid)
        sampled_x = _interval_sample_matrix(sampled_x_intervals, length(xgrid))
        position_sx = _interval_cross_gram_matrix(sampled_seed_intervals, sampled_x_intervals, xweights)
        position_xx = _interval_gram_matrix(sampled_x_intervals, xweights)
        position_combined = [position_seed position_sx; position_sx' position_xx]
        sampled_combined = hcat(sampled_combined, sampled_x)
        combined_base = hcat(
            vcat(combined_base, zeros(Float64, ninj, size(combined_base, 2))),
            vcat(zeros(Float64, nseed, ninj), Matrix{Float64}(I, ninj, ninj)),
        )
    end

    final_coefficients, reference_centers_full = _finalize_localized_basis(
        combined_base,
        sampled_combined,
        position_combined,
        weights,
    )

    target_count =
        spec.count === nothing ?
        target_odd_count + spec.odd_even_kmax + ninj :
        spec.count
    return (
        grid_h = grid_h,
        grid_max = grid_max,
        spacing = spacing,
        seed_sampler = seed_sampler,
        js = js,
        xgaussians = copy(spec.xgaussians),
        coefficient_full = final_coefficients[:, 1:target_count],
        reference_center_data = collect(reference_centers_full[1:target_count]),
    )
end

function _radial_overlap_deviation(data)
    xcheck, weights_check = _make_erf_grid(; h = data.grid_h / 2.0, rmax = data.grid_max)
    sampled_seed = _interval_sample_matrix(
        _IntervalSampledSetupVector[
            _sample_shifted_gausslet(data.seed_sampler, j, xcheck) for j in data.js
        ],
        length(xcheck),
    )
    sampled_combined =
        isempty(data.xgaussians) ?
        sampled_seed :
        hcat(sampled_seed, _interval_sample_matrix(_sample_xgaussian_intervals(data.xgaussians, xcheck), length(xcheck)))
    basis_values = sampled_combined * data.coefficient_full
    overlap = basis_values' * (weights_check .* basis_values)
    return norm(overlap - I, Inf)
end

function _boundary_primitive_layer(
    js::Vector{Int},
    coefficients_seed::Matrix{Float64},
    family_value::GaussletFamily,
    spacing::Float64,
    mapping_value::AbstractCoordinateMapping,
)
    primitive_matrix, primitive_ref = _halfline_seed_primitive_layer(js, family_value, spacing)
    public_primitives = _with_mapping(primitive_ref, mapping_value)
    primitive_coefficients = primitive_matrix * coefficients_seed
    return public_primitives, primitive_coefficients
end

function _radial_primitive_layer(
    js::Vector{Int},
    coefficients_full::Matrix{Float64},
    family_value::GaussletFamily,
    spacing::Float64,
    xgaussians::Vector{XGaussian},
    mapping_value::AbstractCoordinateMapping,
)
    nseed = length(js)
    ninj = length(xgaussians)
    primitive_matrix, primitive_ref_halfline = _halfline_seed_primitive_layer(js, family_value, spacing)
    seed_coefficients = coefficients_full[1:nseed, :]
    radial_coefficients = primitive_matrix * seed_coefficients
    primitive_ref = AbstractPrimitiveFunction1D[primitive_ref_halfline...]

    if ninj > 0
        inj_coefficients = coefficients_full[(nseed + 1):end, :]
        radial_coefficients = vcat(radial_coefficients, inj_coefficients)
        append!(primitive_ref, AbstractPrimitiveFunction1D[x for x in xgaussians])
    end

    public_primitives = _with_mapping(primitive_ref, mapping_value)
    return public_primitives, radial_coefficients
end

function _gausslet_reference_support_umax(
    reference_center_data::AbstractVector{<:Real},
    family_value::GaussletFamily,
    reference_spacing::Float64,
)
    primitive_spacing = reference_spacing / 3.0
    family_radius = length(family_value.positive_coefficients) - 1
    return maximum(reference_center_data) + primitive_spacing * (family_radius + 12.0)
end

function _xgaussian_reference_support_umax(xgaussians::AbstractVector{XGaussian})
    isempty(xgaussians) && return -Inf
    return maximum(last(_reference_bounds(xgaussian)) for xgaussian in xgaussians)
end

function _physical_centers(reference_center_data::Vector{Float64}, mapping_value::AbstractCoordinateMapping)
    if _identity_mapping(mapping_value)
        return copy(reference_center_data)
    end
    return Float64[xofu(mapping_value, value) for value in reference_center_data]
end

"""
    UniformBasisSpec(family; xmin, xmax, spacing=1.0)

The recipe for a row of equal gausslets, `spacing` apart, from `xmin` to `xmax`. `family` is the kind of gausslet, usually `:G10`.
"""
struct UniformBasisSpec <: AbstractBasisSpec
    family_value::GaussletFamily
    xmin::Float64
    xmax::Float64
    spacing::Float64

    function UniformBasisSpec(family_value::GaussletFamily, xmin::Real, xmax::Real, spacing::Real)
        xmin_value = Float64(xmin)
        xmax_value = Float64(xmax)
        spacing_value = Float64(spacing)
        xmax_value >= xmin_value || throw(ArgumentError("UniformBasisSpec requires xmax >= xmin"))
        spacing_value > 0.0 || throw(ArgumentError("UniformBasisSpec requires spacing > 0"))
        new(family_value, xmin_value, xmax_value, spacing_value)
    end
end

UniformBasisSpec(family_value::Union{GaussletFamily, Symbol}; xmin::Real, xmax::Real, spacing::Real = 1.0) =
    UniformBasisSpec(_as_family(family_value), xmin, xmax, spacing)

"""
    MappedUniformBasisSpec(family; count, mapping, reference_spacing=1.0)

The recipe for a row of `count` gausslets, stretched by `mapping`. Before the stretching they are `reference_spacing` apart, with the
middle of the row at u = 0. Function i is centered where

    u(x) = (i - (count + 1) / 2) * reference_spacing.
"""
struct MappedUniformBasisSpec{M <: AbstractCoordinateMapping} <: AbstractBasisSpec
    family_value::GaussletFamily
    count::Int
    mapping_value::M
    reference_spacing::Float64

    function MappedUniformBasisSpec(
        family_value::GaussletFamily,
        count::Int,
        mapping_value::M,
        reference_spacing::Real,
    ) where {M <: AbstractCoordinateMapping}
        count > 0 || throw(ArgumentError("MappedUniformBasisSpec requires count > 0"))
        spacing_value = Float64(reference_spacing)
        spacing_value > 0.0 || throw(ArgumentError("MappedUniformBasisSpec requires reference_spacing > 0"))
        new{M}(family_value, count, mapping_value, spacing_value)
    end
end

MappedUniformBasisSpec(
    family_value::Union{GaussletFamily, Symbol};
    count::Int,
    mapping::AbstractCoordinateMapping,
    reference_spacing::Real = 1.0,
) = MappedUniformBasisSpec(_as_family(family_value), count, mapping, reference_spacing)

"""
    HalfLineBasisSpec(family; xmax, reference_spacing=1.0, tails=6,
                      mapping=IdentityMapping())

The recipe for gausslets on the half line from 0 to `xmax`. They describe smooth functions up to the boundary at 0. For that, `tails`
gausslets from the other side of 0 are used too. The radial functions of an atom need [`RadialBasisSpec`](@ref) instead.
"""
struct HalfLineBasisSpec{M <: AbstractCoordinateMapping} <: AbstractBasisSpec
    family_value::GaussletFamily
    xmax::Float64
    reference_spacing::Float64
    tails::Int
    mapping_value::M

    function HalfLineBasisSpec(
        family_value::GaussletFamily,
        xmax::Real,
        reference_spacing::Real,
        tails::Int,
        mapping_value::M,
    ) where {M <: AbstractCoordinateMapping}
        xmax_value = Float64(xmax)
        spacing_value = Float64(reference_spacing)
        xmax_value > 0.0 || throw(ArgumentError("HalfLineBasisSpec requires xmax > 0"))
        spacing_value > 0.0 || throw(ArgumentError("HalfLineBasisSpec requires reference_spacing > 0"))
        tails >= 0 || throw(ArgumentError("HalfLineBasisSpec requires tails >= 0"))
        new{M}(family_value, xmax_value, spacing_value, tails, mapping_value)
    end
end

HalfLineBasisSpec(
    family_value::Union{GaussletFamily, Symbol};
    xmax::Real,
    reference_spacing::Real = 1.0,
    tails::Int = 6,
    mapping::AbstractCoordinateMapping = IdentityMapping(),
) = HalfLineBasisSpec(_as_family(family_value), xmax, reference_spacing, tails, mapping)

"""
    RadialBasisSpec(family; rmax, mapping, xgaussian_count=2, xgaussians=nothing, odd_even_kmax=6, tails=6,
                    reference_spacing=1.0, rmax_count_policy=:ceil_reference)
    RadialBasisSpec(family; count, mapping, ...)

The recipe for the radial functions of an atom. They are the functions χ(r) = r R(r), which are zero at the nucleus. `build_basis` makes
them.

- `family` is the kind of gausslet, usually `:G10`.
- `rmax` is the center of the last function in bohr. It lies there, or up to one spacing beyond. The number of functions, `count`, can take
  its place.
- `mapping` says how close together the functions are, for example `AsinhMapping(c = 0.1, s = 0.2)`.
- `xgaussian_count` narrow functions are added at the nucleus: 0, 1 or 2. `xgaussians` takes a list of your own.
- `odd_even_kmax` and `tails` say how many even combinations, and how many functions beyond the last one, take part in the construction.
- `reference_spacing` is the distance of the gausslets before they are stretched.
- With `rmax_count_policy = :legacy_strict_trim` the last function lies before `rmax`, as in the paper.

The page [Radial functions and their integrals](@ref) explains the construction, and [Atoms](@ref) how to choose `c`, `s` and `rmax`.
"""
struct RadialBasisSpec{M <: AbstractCoordinateMapping} <: AbstractBasisSpec
    family_value::GaussletFamily
    rmax::Union{Nothing, Float64}
    count::Union{Nothing, Int}
    mapping_value::M
    reference_spacing::Float64
    tails::Int
    odd_even_kmax::Int
    xgaussians::Vector{XGaussian}
    rmax_count_policy::Symbol

    function RadialBasisSpec(
        family_value::GaussletFamily,
        rmax::Union{Nothing, Real},
        count::Union{Nothing, Int},
        mapping_value::M,
        reference_spacing::Real,
        tails::Int,
        odd_even_kmax::Int,
        xgaussians::AbstractVector{XGaussian},
        rmax_count_policy::Symbol,
    ) where {M <: AbstractCoordinateMapping}
        ((rmax === nothing) == (count === nothing)) &&
            throw(ArgumentError("provide exactly one of rmax or count"))
        spacing_value = Float64(reference_spacing)
        spacing_value > 0.0 || throw(ArgumentError("RadialBasisSpec requires reference_spacing > 0"))
        tails >= 0 || throw(ArgumentError("RadialBasisSpec requires tails >= 0"))
        odd_even_kmax >= 0 || throw(ArgumentError("RadialBasisSpec requires odd_even_kmax >= 0"))
        rmax_count_policy in (:ceil_reference, :legacy_strict_trim) ||
            throw(ArgumentError("RadialBasisSpec requires rmax_count_policy to be :ceil_reference or :legacy_strict_trim"))
        rmax_value = rmax === nothing ? nothing : Float64(rmax)
        rmax_value === nothing || rmax_value > 0.0 || throw(ArgumentError("RadialBasisSpec requires rmax > 0"))
        count === nothing || count > 0 || throw(ArgumentError("RadialBasisSpec requires count > 0"))
        new{M}(family_value, rmax_value, count, mapping_value, spacing_value, tails, odd_even_kmax, collect(xgaussians), rmax_count_policy)
    end
end

RadialBasisSpec(
    family_value::Union{GaussletFamily, Symbol};
    rmax::Union{Nothing, Real} = nothing,
    count::Union{Nothing, Int} = nothing,
    mapping::AbstractCoordinateMapping,
    reference_spacing::Real = 1.0,
    tails::Int = 6,
    odd_even_kmax::Int = 6,
    xgaussian_count::Int = 2,
    xgaussians::Union{Nothing, AbstractVector{XGaussian}} = nothing,
    rmax_count_policy::Symbol = :ceil_reference,
) = begin
    xgaussians !== nothing && xgaussian_count != 2 &&
        throw(ArgumentError("pass either explicit xgaussians or xgaussian_count, not both"))
    chosen_xgaussians = xgaussians === nothing ? recommended_xgaussians(xgaussian_count) : xgaussians
    RadialBasisSpec(_as_family(family_value), rmax, count, mapping, reference_spacing, tails, odd_even_kmax, chosen_xgaussians, rmax_count_policy)
end

"""
    UniformBasis

A row of equal gausslets, made by `build_basis` from a [`UniformBasisSpec`](@ref). `basis[i]` is the function i, and `basis[i](x)` its
value.
"""
struct UniformBasis
    spec::UniformBasisSpec
    primitive_data::Vector{AbstractPrimitiveFunction1D}
    coefficient_matrix::Matrix{Float64}
    center_data::Vector{Float64}
    integral_weight_data::Vector{Float64}
end

"""
    MappedUniformBasis

A stretched row of gausslets, made by `build_basis` from a [`MappedUniformBasisSpec`](@ref). `basis[i]` is the function i, and `basis[i](x)`
its value.
"""
struct MappedUniformBasis{M <: AbstractCoordinateMapping}
    spec::MappedUniformBasisSpec{M}
    primitive_data::Vector{AbstractPrimitiveFunction1D}
    coefficient_matrix::Matrix{Float64}
    reference_center_data::Vector{Float64}
    center_data::Vector{Float64}
    integral_weight_data::Vector{Float64}
end

"""
    HalfLineBasis

Gausslets on a half line, made by `build_basis` from a [`HalfLineBasisSpec`](@ref). `basis[i]` is the function i, and `basis[i](x)` its
value.
"""
struct HalfLineBasis{M <: AbstractCoordinateMapping}
    spec::HalfLineBasisSpec{M}
    primitive_data::Vector{AbstractPrimitiveFunction1D}
    coefficient_matrix::Matrix{Float64}
    reference_center_data::Vector{Float64}
    center_data::Vector{Float64}
    integral_weight_data::Vector{Float64}
end

"""
    RadialBasis

The radial functions χ(r) = r R(r) of an atom, made by `build_basis` from a [`RadialBasisSpec`](@ref). `basis[i]` is the function i, and
`basis[i](r)` its value. The functions are orthonormal: `∫ χ_a(r) χ_b(r) dr = δ_ab`.
"""
struct RadialBasis{M <: AbstractCoordinateMapping}
    spec::RadialBasisSpec{M}
    primitive_data::Vector{AbstractPrimitiveFunction1D}
    coefficient_matrix::Matrix{Float64}
    reference_center_data::Vector{Float64}
    center_data::Vector{Float64}
    integral_weight_data::Vector{Float64}
    build_umax::Float64
end

"""
    BoundaryGausslet

One function of a [`HalfLineBasis`](@ref), `basis[i]`.
"""
struct BoundaryGausslet{B <: HalfLineBasis} <: AbstractBasisFunction1D
    basis::B
    index::Int
end

"""
    RadialGausslet

One function χ(r) = r R(r) of a [`RadialBasis`](@ref), `basis[i]`.
"""
struct RadialGausslet{B <: RadialBasis} <: AbstractBasisFunction1D
    basis::B
    index::Int
end

"""
    MappedGausslet

One function of a [`MappedUniformBasis`](@ref), `basis[i]`.
"""
struct MappedGausslet{B <: MappedUniformBasis} <: AbstractBasisFunction1D
    basis::B
    index::Int
end

function Base.show(io::IO, spec::UniformBasisSpec)
    print(
        io,
        "UniformBasisSpec(",
        repr(spec.family_value.name),
        "; xmin=",
        spec.xmin,
        ", xmax=",
        spec.xmax,
        ", spacing=",
        spec.spacing,
        ")",
    )
end

function Base.show(io::IO, spec::MappedUniformBasisSpec)
    print(
        io,
        "MappedUniformBasisSpec(",
        repr(spec.family_value.name),
        "; count=",
        spec.count,
        ", reference_spacing=",
        spec.reference_spacing,
        ", mapping=",
    )
    show(io, spec.mapping_value)
    print(io, ")")
end

function Base.show(io::IO, spec::HalfLineBasisSpec)
    print(
        io,
        "HalfLineBasisSpec(",
        repr(spec.family_value.name),
        "; xmax=",
        spec.xmax,
        ", reference_spacing=",
        spec.reference_spacing,
        ", tails=",
        spec.tails,
        ", mapping=",
    )
    show(io, spec.mapping_value)
    print(io, ")")
end

function Base.show(io::IO, spec::RadialBasisSpec)
    print(io, "RadialBasisSpec(", repr(spec.family_value.name), "; ")
    if spec.count === nothing
        print(io, "rmax=", spec.rmax)
    else
        print(io, "count=", spec.count)
    end
    print(
        io,
        ", mapping=",
    )
    show(io, spec.mapping_value)
    print(
        io,
        ", reference_spacing=",
        spec.reference_spacing,
        ", tails=",
        spec.tails,
        ", odd_even_kmax=",
        spec.odd_even_kmax,
        ", xgaussians=",
        length(spec.xgaussians),
    )
    if spec.rmax_count_policy != :ceil_reference
        print(io, ", rmax_count_policy=", spec.rmax_count_policy)
    end
    print(io, ")")
end

function Base.show(io::IO, basis::UniformBasis)
    print(
        io,
        "UniformBasis(length=",
        length(basis),
        ", family=",
        repr(basis.spec.family_value.name),
        ", xmin=",
        basis.spec.xmin,
        ", xmax=",
        basis.spec.xmax,
        ", spacing=",
        basis.spec.spacing,
        ")",
    )
end

function Base.show(io::IO, basis::MappedUniformBasis)
    print(
        io,
        "MappedUniformBasis(length=",
        length(basis),
        ", family=",
        repr(basis.spec.family_value.name),
        ", reference_spacing=",
        basis.spec.reference_spacing,
        ", mapping=",
    )
    show(io, basis.spec.mapping_value)
    print(io, ")")
end

function Base.show(io::IO, basis::HalfLineBasis)
    print(
        io,
        "HalfLineBasis(length=",
        length(basis),
        ", family=",
        repr(basis.spec.family_value.name),
        ", xmax=",
        basis.spec.xmax,
        ", reference_spacing=",
        basis.spec.reference_spacing,
        ", mapping=",
    )
    show(io, basis.spec.mapping_value)
    print(io, ")")
end

function Base.show(io::IO, basis::RadialBasis)
    print(io, "RadialBasis(length=", length(basis), ", family=", repr(basis.spec.family_value.name), ", ")
    if basis.spec.count === nothing
        print(io, "rmax=", basis.spec.rmax)
    else
        print(io, "count=", basis.spec.count)
    end
    print(io, ", reference_spacing=", basis.spec.reference_spacing, ", mapping=")
    show(io, basis.spec.mapping_value)
    print(io, ")")
end

Base.length(basis::UniformBasis) = size(basis.coefficient_matrix, 2)
Base.length(basis::MappedUniformBasis) = size(basis.coefficient_matrix, 2)
Base.length(basis::HalfLineBasis) = size(basis.coefficient_matrix, 2)
Base.length(basis::RadialBasis) = size(basis.coefficient_matrix, 2)

function Base.getindex(basis::UniformBasis, index::Integer)
    return Gausslet(basis.spec.family_value; center = basis.center_data[index], spacing = basis.spec.spacing)
end

Base.getindex(basis::MappedUniformBasis, index::Integer) = MappedGausslet(basis, index)
Base.getindex(basis::HalfLineBasis, index::Integer) = BoundaryGausslet(basis, index)
Base.getindex(basis::RadialBasis, index::Integer) = RadialGausslet(basis, index)

basis_spec(basis::UniformBasis) = basis.spec
basis_spec(basis::MappedUniformBasis) = basis.spec
basis_spec(basis::HalfLineBasis) = basis.spec
basis_spec(basis::RadialBasis) = basis.spec

family(basis::UniformBasis) = basis.spec.family_value
family(basis::MappedUniformBasis) = basis.spec.family_value
family(basis::HalfLineBasis) = basis.spec.family_value
family(basis::RadialBasis) = basis.spec.family_value

mapping(::UniformBasis) = IdentityMapping()
mapping(basis::MappedUniformBasis) = basis.spec.mapping_value
mapping(basis::HalfLineBasis) = basis.spec.mapping_value
mapping(basis::RadialBasis) = basis.spec.mapping_value

centers(basis::UniformBasis) = basis.center_data
centers(basis::MappedUniformBasis) = basis.center_data
centers(basis::HalfLineBasis) = basis.center_data
centers(basis::RadialBasis) = basis.center_data

reference_centers(basis::UniformBasis) = basis.center_data
reference_centers(basis::MappedUniformBasis) = basis.reference_center_data
reference_centers(basis::HalfLineBasis) = basis.reference_center_data
reference_centers(basis::RadialBasis) = basis.reference_center_data

integral_weights(basis::UniformBasis) = basis.integral_weight_data
integral_weights(basis::MappedUniformBasis) = basis.integral_weight_data
integral_weights(basis::HalfLineBasis) = basis.integral_weight_data
integral_weights(basis::RadialBasis) = basis.integral_weight_data

# Internal mapped-coordinate setup extent used while building/localizing the
# radial basis.
_radial_build_umax(basis::RadialBasis) = basis.build_umax

# Internal mapped-coordinate operator extent derived from retained basis
# support, not from broader construction padding.
function _radial_quadrature_umax(basis::RadialBasis)
    gausslet_umax = _gausslet_reference_support_umax(
        reference_centers(basis),
        family(basis),
        basis.spec.reference_spacing,
    )
    xgaussian_umax = _xgaussian_reference_support_umax(basis.spec.xgaussians)
    return max(gausslet_umax, xgaussian_umax)
end

"""
    primitives(basis)

The simple functions of which all functions of `basis` are sums, mostly Gaussians. The coefficients are in [`stencil_matrix`](@ref).
"""
primitives(basis::UniformBasis) = basis.primitive_data
primitives(basis::MappedUniformBasis) = basis.primitive_data
primitives(basis::HalfLineBasis) = basis.primitive_data
primitives(basis::RadialBasis) = basis.primitive_data

"""
    stencil_matrix(basis)

The coefficients S of the basis functions in the simple functions of [`primitives`](@ref): `φ_i(x) = Σ_μ S[μ, i] p_μ(x)`.
"""
stencil_matrix(basis::UniformBasis) = basis.coefficient_matrix
stencil_matrix(basis::MappedUniformBasis) = basis.coefficient_matrix
stencil_matrix(basis::HalfLineBasis) = basis.coefficient_matrix
stencil_matrix(basis::RadialBasis) = basis.coefficient_matrix

stencil(f::MappedGausslet) = _shared_stencil_from_column(f.basis.coefficient_matrix, f.index, f.basis.primitive_data)
stencil(f::BoundaryGausslet) = _shared_stencil_from_column(f.basis.coefficient_matrix, f.index, f.basis.primitive_data)
stencil(f::RadialGausslet) = _shared_stencil_from_column(f.basis.coefficient_matrix, f.index, f.basis.primitive_data)

center(f::MappedGausslet) = f.basis.center_data[f.index]
center(f::BoundaryGausslet) = f.basis.center_data[f.index]
center(f::RadialGausslet) = f.basis.center_data[f.index]

reference_center(f::MappedGausslet) = f.basis.reference_center_data[f.index]
reference_center(f::BoundaryGausslet) = f.basis.reference_center_data[f.index]
reference_center(f::RadialGausslet) = f.basis.reference_center_data[f.index]

integral_weight(f::MappedGausslet) = f.basis.integral_weight_data[f.index]
integral_weight(f::BoundaryGausslet) = f.basis.integral_weight_data[f.index]
integral_weight(f::RadialGausslet) = f.basis.integral_weight_data[f.index]

"""
    contract_primitive_vector(basis, v)

Makes Sᵀ v, with S from [`stencil_matrix`](@ref). If v holds the integrals of the simple functions, these are the integrals of the basis
functions.
"""
function contract_primitive_vector(basis, vmu::AbstractVector)
    coefficient_matrix = stencil_matrix(basis)
    length(vmu) == size(coefficient_matrix, 1) ||
        throw(DimensionMismatch("primitive vector length does not match stencil_matrix(basis) rows"))
    return coefficient_matrix' * vmu
end

"""
    contract_primitive_diagonal(basis, d)

Makes Sᵀ D S, with S from [`stencil_matrix`](@ref) and the diagonal matrix D of the numbers d.
"""
function contract_primitive_diagonal(basis, dmu::AbstractVector)
    coefficient_matrix = stencil_matrix(basis)
    length(dmu) == size(coefficient_matrix, 1) ||
        throw(DimensionMismatch("primitive diagonal length does not match stencil_matrix(basis) rows"))
    return coefficient_matrix' * Diagonal(dmu) * coefficient_matrix
end

"""
    contract_primitive_matrix(basis, A)

Makes Sᵀ A S, with S from [`stencil_matrix`](@ref): from the matrix of an operator between the simple functions its matrix between the basis
functions.
"""
function contract_primitive_matrix(basis, Amunu::AbstractMatrix)
    coefficient_matrix = stencil_matrix(basis)
    size(Amunu, 1) == size(coefficient_matrix, 1) ||
        throw(DimensionMismatch("primitive matrix row count does not match stencil_matrix(basis) rows"))
    size(Amunu, 2) == size(coefficient_matrix, 1) ||
        throw(DimensionMismatch("primitive matrix column count does not match stencil_matrix(basis) rows"))
    return coefficient_matrix' * Amunu * coefficient_matrix
end

function _uniform_centers(xmin::Float64, xmax::Float64, spacing::Float64)
    centers_out = Float64[]
    x = xmin
    while x <= xmax + 1.0e-12 * spacing
        push!(centers_out, x)
        x += spacing
    end
    return centers_out
end

function _mapped_uniform_reference_centers(count::Int, reference_spacing::Float64)
    midpoint = 0.5 * (count + 1)
    return Float64[(index - midpoint) * reference_spacing for index in 1:count]
end

"""
    build_basis(spec)

Makes the functions that a recipe describes:

| Recipe | Result |
| :--- | :--- |
| [`RadialBasisSpec`](@ref) | [`RadialBasis`](@ref), the radial functions of an atom |
| [`UniformBasisSpec`](@ref) | [`UniformBasis`](@ref), a row of equal gausslets |
| [`MappedUniformBasisSpec`](@ref) | [`MappedUniformBasis`](@ref), a stretched row |
| [`HalfLineBasisSpec`](@ref) | [`HalfLineBasis`](@ref), gausslets on a half line |

```julia
stretch = AsinhMapping(c = 0.1, s = 0.2)
radial = build_basis(RadialBasisSpec(:G10; rmax = 30.0, mapping = stretch))
length(radial), centers(radial)
```
"""
function build_basis(spec::UniformBasisSpec)
    center_data = _uniform_centers(spec.xmin, spec.xmax, spec.spacing)
    primitive_data, coefficient_matrix = _fullline_basis_primitive_layer(center_data, spec.family_value, spec.spacing)
    integral_weight_data = _integral_weights_from_representation(primitive_data, coefficient_matrix)
    return UniformBasis(spec, primitive_data, coefficient_matrix, center_data, integral_weight_data)
end

"""
    build_basis(spec::MappedUniformBasisSpec)

Makes a stretched row of gausslets. The coefficients of the Gaussians in it are those of the even row.
"""
function build_basis(spec::MappedUniformBasisSpec)
    reference_center_data = _mapped_uniform_reference_centers(spec.count, spec.reference_spacing)
    primitive_ref, coefficient_matrix =
        _fullline_basis_primitive_layer(reference_center_data, spec.family_value, spec.reference_spacing)
    primitive_data = _with_mapping(primitive_ref, spec.mapping_value)
    center_data = _physical_centers(reference_center_data, spec.mapping_value)
    integral_weight_data = _integral_weights_from_representation(primitive_data, coefficient_matrix)
    return MappedUniformBasis(
        spec,
        primitive_data,
        coefficient_matrix,
        reference_center_data,
        center_data,
        integral_weight_data,
    )
end

"""
    build_basis(spec::HalfLineBasisSpec; grid_h=nothing, refine_grid_h=true)

Makes gausslets on a half line. The integrals for this are done on a grid in the variable u of the map, with the spacing `grid_h`. If you
give none, it is 0.02, or less if the lattice step is below 0.5. The spacing is halved up to four times, until the functions are orthonormal
to 1e-6 on a grid twice as fine. If that does not happen, the call warns and returns the best result. `refine_grid_h = false` takes the
first grid without a check.
"""
function build_basis(spec::HalfLineBasisSpec; grid_h = nothing, refine_grid_h::Bool = true)
    start_h = _basis_grid_h(spec.reference_spacing, grid_h)
    data = _select_construction_data(
        h -> _build_halfline_coefficients(spec; grid_h = h),
        _halfline_overlap_deviation,
        start_h;
        refine_grid_h = refine_grid_h,
    )
    primitive_data, coefficient_matrix = _boundary_primitive_layer(
        data.js,
        data.coefficient_seed,
        spec.family_value,
        spec.reference_spacing,
        spec.mapping_value,
    )
    center_data = _physical_centers(data.reference_center_data, spec.mapping_value)
    integral_weight_data = _integral_weights_from_representation(primitive_data, coefficient_matrix)
    return HalfLineBasis(
        spec,
        primitive_data,
        coefficient_matrix,
        data.reference_center_data,
        center_data,
        integral_weight_data,
    )
end

"""
    build_basis(spec::RadialBasisSpec; grid_h=nothing, refine_grid_h=true)

Makes the radial functions of an atom. The integrals for this are done on a grid in the variable u of the map, with the spacing `grid_h`. If
you give none, it is 0.02, or less if the lattice step is below 0.5. The spacing is halved up to four times, until the functions are
orthonormal to 1e-6 on a grid twice as fine. If that does not happen, the call warns and returns the best result. `refine_grid_h = false`
takes the first grid without a check.
"""
function build_basis(spec::RadialBasisSpec; grid_h = nothing, refine_grid_h::Bool = true)
    start_h = _basis_grid_h(spec.reference_spacing, grid_h)
    data = _select_construction_data(
        h -> _build_radial_coefficients(spec; grid_h = h),
        _radial_overlap_deviation,
        start_h;
        refine_grid_h = refine_grid_h,
    )
    primitive_data, coefficient_matrix = _radial_primitive_layer(
        data.js,
        data.coefficient_full,
        spec.family_value,
        spec.reference_spacing,
        spec.xgaussians,
        spec.mapping_value,
    )
    center_data = _physical_centers(data.reference_center_data, spec.mapping_value)
    integral_weight_data = _integral_weights_from_representation(primitive_data, coefficient_matrix)
    return RadialBasis(
        spec,
        primitive_data,
        coefficient_matrix,
        data.reference_center_data,
        center_data,
        integral_weight_data,
        data.grid_max,
    )
end
