function _nested_diatomic_candidate_counts(
    length_value::Int,
    minimum_retained::Int,
)
    length_value >= 1 || throw(
        ArgumentError("diatomic adaptive retain-count generation requires a positive line length"),
    )
    lower = min(length_value, max(1, minimum_retained))
    return lower:length_value
end

function _nested_diatomic_line_points_for_interval(
    bundles::_CartesianNestedAxisBundles3D,
    axis::Symbol,
    interval::UnitRange{Int};
    retained_count::Int,
)
    centers_axis = _nested_axis_pgdg(bundles, axis).centers
    if retained_count >= length(interval)
        return Float64[Float64(centers_axis[index]) for index in interval]
    end
    side = _nested_doside_1d(
        _nested_axis_pgdg(bundles, axis),
        interval,
        retained_count,
    )
    return Float64[Float64(value) for value in side.localized_centers]
end

function _nested_diatomic_uniform_line_points(
    low::Real,
    high::Real,
    retained_count::Int,
)
    retained_count >= 1 || throw(
        ArgumentError("diatomic ideal reference line construction requires retained_count >= 1"),
    )
    if retained_count == 1
        return Float64[0.5 * (Float64(low) + Float64(high))]
    end
    return collect(Float64, range(Float64(low), Float64(high); length = retained_count))
end

function _nested_diatomic_line_theta_stats(
    line_points::AbstractVector{<:Real},
    line_axis::Symbol,
    fixed_coords::NTuple{2,<:Real},
    basis,
)
    length(line_points) <= 1 && return (
        theta_min = NaN,
        theta_max = NaN,
    )
    theta_min = Inf
    theta_max = 0.0
    for index in 1:(length(line_points) - 1)
        left = Float64(line_points[index])
        right = Float64(line_points[index + 1])
        midpoint = 0.5 * (left + right)
        x, y, z =
            line_axis == :x ? (midpoint, Float64(fixed_coords[1]), Float64(fixed_coords[2])) :
            line_axis == :y ? (Float64(fixed_coords[1]), midpoint, Float64(fixed_coords[2])) :
            line_axis == :z ? (Float64(fixed_coords[1]), Float64(fixed_coords[2]), midpoint) :
            throw(
                ArgumentError(
                    "diatomic line angular diagnostics require line_axis = :x, :y, or :z",
                ),
            )
        gap = right - left
        rmin = minimum(
            sqrt(
                (x - Float64(nucleus[1]))^2 +
                (y - Float64(nucleus[2]))^2 +
                (z - Float64(nucleus[3]))^2,
            ) for nucleus in basis.nuclei
        )
        theta = rmin > 0.0 ? gap / rmin : Inf
        theta_min = min(theta_min, theta)
        theta_max = max(theta_max, theta)
    end
    return (
        theta_min = theta_min,
        theta_max = theta_max,
    )
end

function _nested_diatomic_aggregate_line_theta_stats(
    line_points::AbstractVector{<:Real},
    line_axis::Symbol,
    fixed_coord_pairs::AbstractVector{<:NTuple{2,<:Real}},
    basis,
)
    isempty(fixed_coord_pairs) && throw(
        ArgumentError(
            "diatomic aggregated line-theta statistics require at least one fixed-coordinate pair",
        ),
    )
    theta_min = Inf
    theta_max = 0.0
    for fixed_coords in fixed_coord_pairs
        stats = _nested_diatomic_line_theta_stats(line_points, line_axis, fixed_coords, basis)
        theta_min = min(theta_min, stats.theta_min)
        theta_max = max(theta_max, stats.theta_max)
    end
    return (
        theta_min = theta_min,
        theta_max = theta_max,
    )
end

function _nested_diatomic_unique_fixed_coord_pairs(
    pairs::AbstractVector{<:NTuple{2,<:Real}};
    atol::Float64 = 1.0e-12,
)
    unique_pairs = NTuple{2,Float64}[]
    for pair in pairs
        candidate = (Float64(pair[1]), Float64(pair[2]))
        any(
            existing ->
                isapprox(candidate[1], existing[1]; atol = atol, rtol = 0.0) &&
                isapprox(candidate[2], existing[2]; atol = atol, rtol = 0.0),
            unique_pairs,
        ) && continue
        push!(unique_pairs, candidate)
    end
    return unique_pairs
end

function _nested_diatomic_boundary_fixed_coord_pairs(
    bundles::_CartesianNestedAxisBundles3D,
    box::NTuple{3,UnitRange{Int}},
    line_axis::Symbol,
)
    centers_x = _nested_axis_pgdg(bundles, :x).centers
    centers_y = _nested_axis_pgdg(bundles, :y).centers
    centers_z = _nested_axis_pgdg(bundles, :z).centers
    pairs =
        line_axis == :x ? [(Float64(centers_y[iy]), Float64(centers_z[iz])) for iy in (first(box[2]), last(box[2])), iz in (first(box[3]), last(box[3]))] :
        line_axis == :y ? [(Float64(centers_x[ix]), Float64(centers_z[iz])) for ix in (first(box[1]), last(box[1])), iz in (first(box[3]), last(box[3]))] :
        line_axis == :z ? [(Float64(centers_x[ix]), Float64(centers_y[iy])) for ix in (first(box[1]), last(box[1])), iy in (first(box[2]), last(box[2]))] :
        throw(
            ArgumentError(
                "diatomic boundary fixed-coordinate selection requires line_axis = :x, :y, or :z",
            ),
        )
    return _nested_diatomic_unique_fixed_coord_pairs(vec(pairs))
end

function _nested_diatomic_reference_bounds(
    bundles::_CartesianNestedAxisBundles3D,
    box::NTuple{3,UnitRange{Int}},
)
    widths = _nested_box_physical_widths(bundles, box)
    side_length = minimum(widths)
    centers_x = _nested_axis_pgdg(bundles, :x).centers
    centers_y = _nested_axis_pgdg(bundles, :y).centers
    centers_z = _nested_axis_pgdg(bundles, :z).centers
    lows = (
        Float64(centers_x[first(box[1])]),
        Float64(centers_y[first(box[2])]),
        Float64(centers_z[first(box[3])]),
    )
    highs = (
        Float64(centers_x[last(box[1])]),
        Float64(centers_y[last(box[2])]),
        Float64(centers_z[last(box[3])]),
    )
    mids = ntuple(index -> 0.5 * (lows[index] + highs[index]), 3)
    return ntuple(index -> (mids[index] - 0.5 * side_length, mids[index] + 0.5 * side_length), 3)
end

function _nested_diatomic_reference_fixed_coord_pairs(
    reference_bounds::NTuple{3,NTuple{2,Float64}},
    line_axis::Symbol,
)
    pairs =
        line_axis == :x ? [(reference_bounds[2][iy], reference_bounds[3][iz]) for iy in 1:2, iz in 1:2] :
        line_axis == :y ? [(reference_bounds[1][ix], reference_bounds[3][iz]) for ix in 1:2, iz in 1:2] :
        line_axis == :z ? [(reference_bounds[1][ix], reference_bounds[2][iy]) for ix in 1:2, iy in 1:2] :
        throw(
            ArgumentError(
                "diatomic ideal-reference fixed-coordinate selection requires line_axis = :x, :y, or :z",
            ),
        )
    return _nested_diatomic_unique_fixed_coord_pairs(vec(pairs))
end

function _nested_diatomic_shared_shell_reference_band(
    basis, bundles, box; nside::Int, angular_resolution_scale::Float64,
)
    return @timeg "diatomic.source.reference_band" begin
        angular_resolution_scale > 0.0 || throw(ArgumentError(
            "diatomic shared-shell angular-resolution scaling requires angular_resolution_scale > 0"))
        n = min(nside, minimum(length.(box)))
        cube = _nested_diatomic_reference_bounds(bundles, box)
        stats = ntuple(3) do i
            axis = (:x, :y, :z)[i]
            points = _nested_diatomic_uniform_line_points(cube[i]..., n)
            _nested_diatomic_aggregate_line_theta_stats(points, axis,
                _nested_diatomic_reference_fixed_coord_pairs(cube, axis), basis)
        end
        (; theta_min = angular_resolution_scale * minimum(s -> s.theta_min, stats),
           theta_max = angular_resolution_scale * maximum(s -> s.theta_max, stats))
    end
end

function _nested_diatomic_choose_shell_axis_retain_count(
    basis, bundles, axis, interval, box, band; minimum_retained::Int,
)
    edges = _nested_diatomic_boundary_fixed_coord_pairs(bundles, box, axis)
    # Prefer the first count that meets both limits. If none does, take
    # the first that meets the upper limit, or the whole interval.
    fallback = nothing
    for n in _nested_diatomic_candidate_counts(length(interval), minimum_retained)
        points = _nested_diatomic_line_points_for_interval(bundles, axis, interval; retained_count = n)
        stats = _nested_diatomic_aggregate_line_theta_stats(points, axis, edges, basis)
        if stats.theta_max <= band.theta_max
            stats.theta_min >= band.theta_min && return n
            isnothing(fallback) && (fallback = n)
        end
    end
    return something(fallback, length(interval))
end

function _shell_source_dimensions(basis, bundles, box, inner, ns, scale)
    ns >= 3 || throw(ArgumentError("nested complete-shell retention requires nside >= 3"))
    return @timeg "diatomic.source.adaptive_shell_retention" begin
        band = _nested_diatomic_shared_shell_reference_band(basis, bundles, box;
            nside = ns, angular_resolution_scale = scale)
        # The two endpoints are outside the interval used to choose the count.
        shape = ntuple(3) do i
            axis = (:x, :y, :z)[i]
            @timeg "diatomic.source.axis_choice.$axis" begin
                _nested_diatomic_choose_shell_axis_retain_count(
                    basis, bundles, axis, inner[i], box, band; minimum_retained = ns - 2) + 2
            end
        end
        all(shape .<= length.(box)) ||
            throw(ArgumentError("diatomic source-box dimensions must fit inside the physical box"))
        shape
    end
end
