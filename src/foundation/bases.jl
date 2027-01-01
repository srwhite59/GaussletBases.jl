const _BASIS_GRID_SIGMA = 3.0
const _BASIS_GRID_S0 = 6.5
const _BASIS_GRID_MARGIN = 20.0
const _BASIS_EIG_TOL = 1.0e-10
const _CONSTRUCTION_GRID_TOL = 1.0e-6
const _CONSTRUCTION_GRID_MAXITER = 5

_as_family(family_value::GaussletFamily) = family_value
_as_family(family_value::Symbol) = GaussletFamily(family_value)

function _basis_grid_h(reference_spacing::Float64, grid_h_value::Union{Nothing, Real} = nothing)
    if grid_h_value === nothing
        return min(0.02, reference_spacing / 25.0)
    end
    h = Float64(grid_h_value)
    h > 0.0 || throw(ArgumentError("grid_h must be positive"))
    return h
end

function _select_construction_data(build_once::Function, quality_measure::Function, start_h::Float64; refine_grid_h::Bool)
    refine_grid_h || return build_once(start_h)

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

# The gausslets `js` of a row and then the x-Gaussians on a grid, a column for each, and the points between which each differs from zero.
function _sample_seeds(family_value::GaussletFamily, js, spacing::Float64, xgaussians::Vector{XGaussian}, points::Vector{Float64})
    coefficients = _gausslet_coefficients(family_value, spacing)
    width, radius, nterms = spacing / 3.0, _family_radius(family_value), length(coefficients)
    places = Float64[width * place for place in -radius:radius]
    reach = width * (radius + 12.0)
    between(lower, upper) = searchsortedfirst(points, lower):searchsortedlast(points, upper)

    samples = zeros(Float64, length(points), length(js) + length(xgaussians))
    ranges = [between(j * spacing - reach, j * spacing + reach) for j in js]
    @inbounds for (column, j) in enumerate(js), i in ranges[column]
        # The Gaussians stand one width apart. Those more than 12 widths away give less than 1e-31.
        nearest = round(Int, (points[i] - j * spacing) / width) + radius + 1
        total = 0.0
        for term in max(1, nearest - 13):min(nterms, nearest + 13)
            z = (points[i] - j * spacing - places[term]) / width
            total += coefficients[term] * exp(-0.5 * z * z)
        end
        samples[i, column] = total
    end
    for xgaussian in xgaussians
        range = between(_reference_bounds(xgaussian)...)
        push!(ranges, range)
        samples[range, length(ranges)] = value.(Ref(xgaussian), view(points, range))
    end
    return samples, ranges
end

# The integrals of the products of these functions, two at a time.
function _gram_matrix(samples::Matrix{Float64}, ranges::Vector{UnitRange{Int}}, weights::Vector{Float64})
    gram = zeros(Float64, length(ranges), length(ranges))
    for b in eachindex(ranges), a in 1:b
        total = 0.0
        @inbounds for i in intersect(ranges[a], ranges[b])
            total += samples[i, a] * samples[i, b] * weights[i]
        end
        gram[a, b] = gram[b, a] = total
    end
    return gram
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

# The gausslets `js` of a row in their Gaussians, which stand a third of the spacing apart: the places of the Gaussians, counted in these
# steps, and the coefficients.
function _row_of_gausslets(js::AbstractUnitRange, family_value::GaussletFamily, spacing::Float64)
    coefficients = _gausslet_coefficients(family_value, spacing)
    radius = _family_radius(family_value)
    places = (3 * first(js) - radius):(3 * last(js) + radius)
    matrix = zeros(Float64, length(places), length(js))
    for (column, j) in enumerate(js)
        matrix[3 * (j - first(js)) .+ eachindex(coefficients), column] = coefficients
    end
    return places, matrix
end

function _fullline_basis_primitive_layer(center_data::Vector{Float64}, family_value::GaussletFamily, spacing::Float64)
    places, matrix = _row_of_gausslets(0:(length(center_data) - 1), family_value, spacing)
    width = spacing / 3.0
    return AbstractPrimitiveFunction1D[Gaussian(center = first(center_data) + place * width, width = width) for place in places], matrix
end

# The fields of a stretched basis after its recipe, from the functions before the stretching.
function _stretched_fields(
    primitives_ref::Vector{AbstractPrimitiveFunction1D},
    coefficient_matrix::Matrix{Float64},
    reference_center_data::Vector{Float64},
    mapping_value::AbstractCoordinateMapping,
)
    primitive_data = _with_mapping(primitives_ref, mapping_value)
    center_data = Float64[xofu(mapping_value, u) for u in reference_center_data]
    return primitive_data, coefficient_matrix, reference_center_data, center_data, _integrals_of_sums(primitive_data, coefficient_matrix)
end

# The same for functions on the half line. Their coefficients have a row for each gausslet in `data.js`, and then for each x-Gaussian.
function _halfline_fields(data, xgaussians::Vector{XGaussian}, spec)
    places, matrix = _row_of_gausslets(data.js, spec.family_value, spec.reference_spacing)
    width, nseed = spec.reference_spacing / 3.0, length(data.js)
    gaussians = AbstractPrimitiveFunction1D[HalfLineGaussian(center = place * width, width = width) for place in places]
    coefficient_matrix = [matrix * data.coefficients[1:nseed, :]; data.coefficients[(nseed + 1):end, :]]
    return _stretched_fields([gaussians; xgaussians], coefficient_matrix, data.reference_centers, spec.mapping_value)
end

_with_mapping(primitives_ref::Vector{AbstractPrimitiveFunction1D}, mapping_value::AbstractCoordinateMapping) =
    mapping_value isa IdentityMapping ? primitives_ref :
    AbstractPrimitiveFunction1D[Distorted(primitive, mapping_value) for primitive in primitives_ref]

_integrals_of_sums(primitive_data::Vector{AbstractPrimitiveFunction1D}, coefficient_matrix::Matrix{Float64}) =
    vec(transpose(coefficient_matrix) * Float64[integral_weight(primitive) for primitive in primitive_data])

function _build_halfline_coefficients(spec; grid_h::Float64)
    spacing = spec.reference_spacing
    reference_max = uofx(spec.mapping_value, spec.xmax)
    reference_max > 0.0 || throw(ArgumentError("HalfLineBasisSpec requires xmax to map to a positive reference range"))

    nkeep = spec.tails + max(1, ceil(Int, reference_max / spacing))
    js = -spec.tails:nkeep
    seed = Gausslet(spec.family_value; spacing = spacing)
    sample_seeds(points) = Float64[seed(x - j * spacing) for x in points, j in js]
    grid_max = max(reference_max + _BASIS_GRID_MARGIN * spacing, (nkeep + _BASIS_GRID_MARGIN) * spacing)
    points, weights = _make_erf_grid(; h = grid_h, rmax = grid_max)
    samples = sample_seeds(points)
    scale = [1.0 / sqrt(sum(weights .* (column .* column))) for column in eachcol(samples)]

    # Combinations that vanish at 0: each function less a part of the one that is largest there.
    at_origin = [scale[index] * seed(-j * spacing) for (index, j) in enumerate(js)]
    pivot = argmax(abs.(at_origin))
    projection = zeros(Float64, length(js), length(js) - 1)
    for (column, row) in enumerate(filter(!=(pivot), eachindex(js)))
        projection[row, column] = 1.0
        projection[pivot, column] -= at_origin[row] / at_origin[pivot]
    end

    scaled = samples .* scale'
    function projected_integrals(weights)
        matrix = zeros(Float64, length(js), length(js))
        for b in eachindex(js), a in 1:b
            matrix[a, b] = matrix[b, a] = @views sum(weights .* (scaled[:, a] .* scaled[:, b]))
        end
        return Matrix(Symmetric(projection' * matrix * projection))
    end
    vectors, invhalf = _s_invsqrt_reduced(projected_integrals(weights))
    localizer, reference_centers = _comx_reduced(vectors, invhalf, projected_integrals(weights .* points))
    coefficients = Diagonal(scale) * (projection * (vectors * (invhalf * localizer)))
    _sign_fix_columns!(coefficients, samples, weights)
    return (; grid_h, grid_max, js, sample_seeds, coefficients = coefficients[:, 1:nkeep], reference_centers = reference_centers[1:nkeep])
end

# How far the functions are from orthonormal on a grid that is twice as fine.
function _overlap_deviation(data)
    points, weights = _make_erf_grid(; h = data.grid_h / 2.0, rmax = data.grid_max)
    values = data.sample_seeds(points) * data.coefficients
    return norm(values' * (weights .* values) - I, Inf)
end

# How many odd combinations are kept for the given rmax.
function _radial_rmax_target_odd_count(spec)
    reference_max = uofx(spec.mapping_value, spec.rmax)
    reference_max > 0.0 || throw(ArgumentError("RadialBasisSpec requires rmax to map to a positive reference range"))
    ratio = reference_max / spec.reference_spacing
    return max(1, spec.rmax_count_policy == :ceil_reference ? ceil(Int, ratio) : floor(Int, prevfloat(ratio)))
end

# The construction of docs/src/algorithms/radial_interval_sampled_build_and_extents.md, in the variable u.
function _build_radial_coefficients(spec; grid_h::Float64)
    (; family_value, xgaussians, odd_even_kmax) = spec
    spacing = spec.reference_spacing
    ninj = length(xgaussians)
    spec.count === nothing || spec.count > odd_even_kmax + ninj ||
        throw(ArgumentError("RadialBasisSpec count must exceed odd_even_kmax + length(xgaussians)"))
    nodd = spec.count === nothing ? _radial_rmax_target_odd_count(spec) : spec.count - odd_even_kmax - ninj
    lseed = nodd + spec.tails
    odd_even_kmax <= lseed || throw(ArgumentError("odd_even_kmax must not exceed the internal seed-window size"))

    js = -lseed:lseed
    sample_seeds(points) = first(_sample_seeds(family_value, js, spacing, xgaussians, points))
    reference_target = spec.count === nothing ? uofx(spec.mapping_value, spec.rmax) : nodd * spacing
    grid_max = max(reference_target + _BASIS_GRID_MARGIN * spacing, (lseed + _BASIS_GRID_MARGIN) * spacing)
    points, weights = _make_erf_grid(; h = grid_h, rmax = grid_max)
    samples, ranges = _sample_seeds(family_value, js, spacing, xgaussians, points)
    nseed = length(js)
    overlap = _gram_matrix(samples, ranges[1:nseed], weights)
    position = _gram_matrix(samples, ranges, points .* weights)

    # G_k - G_-k and G_k + G_-k, normalized.
    odd = zeros(Float64, nseed, lseed)
    even = zeros(Float64, nseed, odd_even_kmax + 1)
    even[lseed + 1, 1] = 1.0
    for k in 1:lseed
        odd[lseed + 1 + k, k], odd[lseed + 1 - k, k] = 1.0, -1.0
        k <= odd_even_kmax && (even[lseed + 1 + k, k + 1] = even[lseed + 1 - k, k + 1] = 1.0)
    end
    function normalized(block)
        norms = vec(sum(block .* (overlap * block); dims = 1))
        any(<=(0.0), norms) && throw(ArgumentError("encountered a nonpositive block norm during radial construction"))
        return block * Diagonal(1.0 ./ sqrt.(norms))
    end

    odd = normalized(odd)
    vectors, invhalf = _s_invsqrt_reduced(Matrix(Symmetric(odd' * overlap * odd)))
    localizer, _ = _comx_reduced(vectors, invhalf, Matrix(Symmetric(odd' * position[1:nseed, 1:nseed] * odd)))
    odd = odd * (vectors * (invhalf * localizer))      # fewer than lseed if the grid is coarse

    if odd_even_kmax > 0
        # Take away from the even ones what the odd ones describe, and then the one combination that is not zero at u = 0.
        even = normalized(even)
        even = even .- odd * (odd' * (overlap * even))
        at_origin = vec(sample_seeds([0.0])[:, 1:nseed] * even)
        if dot(at_origin, at_origin) > 0.0
            reflector = at_origin ./ sqrt(dot(at_origin, at_origin))
            reflector[1] += reflector[1] >= 0.0 ? 1.0 : -1.0
            householder = I - (2.0 / dot(reflector, reflector)) .* (reflector * reflector')
            even = even * householder[:, 2:end]
        end
    else
        even = zeros(Float64, nseed, 0)
    end

    base = [odd even zeros(nseed, ninj); zeros(ninj, size(odd, 2) + size(even, 2)) Matrix(1.0I, ninj, ninj)]
    coefficients, reference_centers = _finalize_localized_basis(base, samples, position, weights)
    nkeep = nodd + odd_even_kmax + ninj
    return (; grid_h, grid_max, js, sample_seeds, coefficients = coefficients[:, 1:nkeep], reference_centers = reference_centers[1:nkeep])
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

# The functions are made for u ≥ 0 and carried over with x(u). If u(0) is not 0, they start at another point.
function _check_map_keeps_zero(mapping, spacing)
    u = uofx(mapping, 0.0)
    abs(u) <= 1.0e-8 * spacing || throw(ArgumentError("the functions must start at 0, but the mapping moves this point to u = $u. " *
        "A map for a half line needs u(0) = 0, as `AsinhMapping` has it"))
    return nothing
end

"""
    HalfLineBasisSpec(family; xmax, reference_spacing=1.0, tails=6,
                      mapping=IdentityMapping())

The recipe for gausslets on the half line from 0 to `xmax`. All of them are zero at 0. They describe smooth functions that vanish there, up to
the boundary. For that, `tails` gausslets from the other side of 0 are used too. A `mapping` must leave the point 0 where it is. The radial
functions of an atom need [`RadialBasisSpec`](@ref) instead.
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
        _check_map_keeps_zero(mapping_value, spacing_value)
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
- `mapping` says how close together the functions are, for example `AsinhMapping(c = 0.1, s = 0.2)`. It must leave the point 0 where it is.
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
        _check_map_keeps_zero(mapping_value, spacing_value)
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

_kind(spec::AbstractBasisSpec) = repr(spec.family_value.name)
_extent(spec::RadialBasisSpec) = spec.count === nothing ? "rmax=$(spec.rmax)" : "count=$(spec.count)"

Base.show(io::IO, spec::UniformBasisSpec) =
    print(io, "UniformBasisSpec(", _kind(spec), "; xmin=", spec.xmin, ", xmax=", spec.xmax, ", spacing=", spec.spacing, ")")
Base.show(io::IO, spec::MappedUniformBasisSpec) = print(io, "MappedUniformBasisSpec(", _kind(spec), "; count=", spec.count,
    ", reference_spacing=", spec.reference_spacing, ", mapping=", spec.mapping_value, ")")
Base.show(io::IO, spec::HalfLineBasisSpec) = print(io, "HalfLineBasisSpec(", _kind(spec), "; xmax=", spec.xmax,
    ", reference_spacing=", spec.reference_spacing, ", tails=", spec.tails, ", mapping=", spec.mapping_value, ")")
Base.show(io::IO, spec::RadialBasisSpec) = print(io, "RadialBasisSpec(", _kind(spec), "; ", _extent(spec), ", mapping=", spec.mapping_value,
    ", reference_spacing=", spec.reference_spacing, ", tails=", spec.tails, ", odd_even_kmax=", spec.odd_even_kmax,
    ", xgaussians=", length(spec.xgaussians), spec.rmax_count_policy == :ceil_reference ? "" : ", rmax_count_policy=$(spec.rmax_count_policy)", ")")

Base.show(io::IO, basis::UniformBasis) = print(io, "UniformBasis(length=", length(basis), ", family=", _kind(basis.spec),
    ", xmin=", basis.spec.xmin, ", xmax=", basis.spec.xmax, ", spacing=", basis.spec.spacing, ")")
Base.show(io::IO, basis::MappedUniformBasis) = print(io, "MappedUniformBasis(length=", length(basis), ", family=", _kind(basis.spec),
    ", reference_spacing=", basis.spec.reference_spacing, ", mapping=", mapping(basis), ")")
Base.show(io::IO, basis::HalfLineBasis) = print(io, "HalfLineBasis(length=", length(basis), ", family=", _kind(basis.spec),
    ", xmax=", basis.spec.xmax, ", reference_spacing=", basis.spec.reference_spacing, ", mapping=", mapping(basis), ")")
Base.show(io::IO, basis::RadialBasis) = print(io, "RadialBasis(length=", length(basis), ", family=", _kind(basis.spec),
    ", ", _extent(basis.spec), ", reference_spacing=", basis.spec.reference_spacing, ", mapping=", mapping(basis), ")")

# The four kinds of bases have the same fields, except that an even row has no centers before the stretching and no map.
const _StretchedBasis = Union{MappedUniformBasis, HalfLineBasis, RadialBasis}
const _Basis = Union{UniformBasis, _StretchedBasis}

Base.length(basis::_Basis) = size(basis.coefficient_matrix, 2)

Base.getindex(basis::UniformBasis, index::Integer) =
    Gausslet(basis.spec.family_value; center = basis.center_data[index], spacing = basis.spec.spacing)
Base.getindex(basis::MappedUniformBasis, index::Integer) = MappedGausslet(basis, index)
Base.getindex(basis::HalfLineBasis, index::Integer) = BoundaryGausslet(basis, index)
Base.getindex(basis::RadialBasis, index::Integer) = RadialGausslet(basis, index)

basis_spec(basis::_Basis) = basis.spec
family(basis::_Basis) = basis.spec.family_value
mapping(::UniformBasis) = IdentityMapping()
mapping(basis::_StretchedBasis) = basis.spec.mapping_value
centers(basis::_Basis) = basis.center_data
reference_centers(basis::UniformBasis) = basis.center_data
reference_centers(basis::_StretchedBasis) = basis.reference_center_data
integral_weights(basis::_Basis) = basis.integral_weight_data

# Where the last of the functions ends, in the variable u.
function _radial_quadrature_umax(spec::RadialBasisSpec, reference_centers::Vector{Float64})
    gausslets_end = maximum(reference_centers) + spec.reference_spacing / 3.0 * (_family_radius(spec.family_value) + 12.0)
    return maximum((last(_reference_bounds(xgaussian)) for xgaussian in spec.xgaussians); init = gausslets_end)
end
_radial_quadrature_umax(basis::RadialBasis) = _radial_quadrature_umax(basis.spec, reference_centers(basis))

"""
    primitives(basis)

The simple functions of which all functions of `basis` are sums, mostly Gaussians. The coefficients are in [`stencil_matrix`](@ref).
"""
primitives(basis::_Basis) = basis.primitive_data

"""
    stencil_matrix(basis)

The coefficients S of the basis functions in the simple functions of [`primitives`](@ref): `φ_i(x) = Σ_μ S[μ, i] p_μ(x)`.
"""
stencil_matrix(basis::_Basis) = basis.coefficient_matrix

const _StretchedFunction = Union{MappedGausslet, BoundaryGausslet, RadialGausslet}
stencil(f::_StretchedFunction) = FunctionStencil(view(f.basis.coefficient_matrix, :, f.index), f.basis.primitive_data)
center(f::_StretchedFunction) = f.basis.center_data[f.index]
reference_center(f::_StretchedFunction) = f.basis.reference_center_data[f.index]
integral_weight(f::_StretchedFunction) = f.basis.integral_weight_data[f.index]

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
    count = floor(Int, (xmax - xmin) / spacing + 1.0e-9) + 1
    return Float64[xmin + (index - 1) * spacing for index in 1:count]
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
    return UniformBasis(spec, primitive_data, coefficient_matrix, center_data, _integrals_of_sums(primitive_data, coefficient_matrix))
end

"""
    build_basis(spec::MappedUniformBasisSpec)

Makes a stretched row of gausslets. The coefficients of the Gaussians in it are those of the even row.
"""
function build_basis(spec::MappedUniformBasisSpec)
    reference_center_data = _mapped_uniform_reference_centers(spec.count, spec.reference_spacing)
    primitive_ref, coefficient_matrix =
        _fullline_basis_primitive_layer(reference_center_data, spec.family_value, spec.reference_spacing)
    return MappedUniformBasis(spec, _stretched_fields(primitive_ref, coefficient_matrix, reference_center_data, spec.mapping_value)...)
end

"""
    build_basis(spec::HalfLineBasisSpec; grid_h=nothing, refine_grid_h=true)

Makes gausslets on a half line. The integrals for this are done on a grid in the variable u of the map, with the spacing `grid_h`. If you
give none, it is 0.02, or less if the lattice step is below 0.5. The spacing is halved up to four times, until the functions are orthonormal
to 1e-6 on a grid twice as fine. If that does not happen, the call warns and returns the best result. `refine_grid_h = false` takes the
first grid without a check.
"""
function build_basis(spec::HalfLineBasisSpec; grid_h = nothing, refine_grid_h::Bool = true)
    data = _select_construction_data(h -> _build_halfline_coefficients(spec; grid_h = h), _overlap_deviation,
        _basis_grid_h(spec.reference_spacing, grid_h); refine_grid_h)
    return HalfLineBasis(spec, _halfline_fields(data, XGaussian[], spec)...)
end

"""
    build_basis(spec::RadialBasisSpec; grid_h=nothing, refine_grid_h=true)

Makes the radial functions of an atom. The integrals for this are done on a grid in the variable u of the map, with the spacing `grid_h`. If
you give none, it is 0.02, or less if the lattice step is below 0.5. The spacing is halved up to four times, until the functions are
orthonormal to 1e-6 on a grid twice as fine. If that does not happen, the call warns and returns the best result. `refine_grid_h = false`
takes the first grid without a check.
"""
function build_basis(spec::RadialBasisSpec; grid_h = nothing, refine_grid_h::Bool = true)
    data = _select_construction_data(h -> _build_radial_coefficients(spec; grid_h = h), _overlap_deviation,
        _basis_grid_h(spec.reference_spacing, grid_h); refine_grid_h)
    return RadialBasis(spec, _halfline_fields(data, spec.xgaussians, spec)..., data.grid_max)
end
