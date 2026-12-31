function _nested_diatomic_projected_q_shell_retained_count(
    raw_source_dims::NTuple{3,Int},
)
    all(dim -> dim >= 3, raw_source_dims) || throw(
        ArgumentError("projected q-shell raw source dimensions must all be at least 3"),
    )
    inner_dims = ntuple(axis -> raw_source_dims[axis] - 2, 3)
    return prod(raw_source_dims) - prod(inner_dims)
end

function _nested_diatomic_source_box_dimension_plan(
    basis,
    bundles::_CartesianNestedAxisBundles3D,
    boundary_box::NTuple{3,UnitRange{Int}},
    selector_box::NTuple{3,UnitRange{Int}},
    retention::CartesianNestedCompleteShellRetentionContract;
    bond_axis::Symbol,
    nside::Int,
    selected_q::Union{Nothing,Int} = nothing,
    shared_shell_angular_resolution_scale::Float64,
    source_mode_padding::Int = 2,
    support_count::Union{Nothing,Int} = nothing,
)
    source_mode_padding >= 0 || throw(
        ArgumentError("diatomic source-box dimension padding must be nonnegative"),
    )
    adaptive_retention = _nested_diatomic_adaptive_shell_retention(
        basis,
        bundles,
        boundary_box,
        selector_box,
        retention;
        nside = nside,
        shared_shell_angular_resolution_scale = shared_shell_angular_resolution_scale,
    )
    axis_selector_retained_counts = (
        adaptive_retention.chosen_x.retain,
        adaptive_retention.chosen_y.retain,
        adaptive_retention.chosen_z.retain,
    )
    source_mode_dims =
        ntuple(axis -> axis_selector_retained_counts[axis] + source_mode_padding, 3)
    physical_box_lengths = length.(boundary_box)
    selector_box_lengths = length.(selector_box)
    all(axis -> source_mode_dims[axis] <= physical_box_lengths[axis], 1:3) || throw(
        ArgumentError("diatomic source-box dimensions must fit inside the physical box"),
    )
    bond_axis_index = _nested_axis_index(bond_axis)
    transverse_source_dims =
        Tuple(source_mode_dims[axis] for axis in 1:3 if axis != bond_axis_index)
    transverse_source_dims_equal = transverse_source_dims[1] == transverse_source_dims[2]
    raw_q = transverse_source_dims_equal ? transverse_source_dims[1] : nothing
    raw_q_matches_selected_q =
        !isnothing(selected_q) && transverse_source_dims_equal &&
        transverse_source_dims[1] == selected_q
    return (
        dimension_policy = :diatomic_adaptive_angular_source_box,
        source_mode_dims = source_mode_dims,
        side_dimensions = source_mode_dims,
        raw_source_dims = source_mode_dims,
        source_mode_padding = source_mode_padding,
        axis_selector_retained_counts = axis_selector_retained_counts,
        axis_choices = (
            x = adaptive_retention.chosen_x,
            y = adaptive_retention.chosen_y,
            z = adaptive_retention.chosen_z,
        ),
        angular_reference = adaptive_retention.reference,
        adaptive_retention = adaptive_retention,
        bond_axis = bond_axis,
        bond_axis_index = bond_axis_index,
        bond_axis_dimension = source_mode_dims[bond_axis_index],
        raw_L = source_mode_dims[bond_axis_index],
        selected_q = selected_q,
        transverse_source_dims = transverse_source_dims,
        transverse_source_dims_equal = transverse_source_dims_equal,
        raw_q = raw_q,
        raw_q_matches_selected_q = raw_q_matches_selected_q,
        physical_box_lengths = physical_box_lengths,
        selector_box_lengths = selector_box_lengths,
        support_count = isnothing(support_count) ? prod(physical_box_lengths) : support_count,
        total_source_dimensions_primary = true,
        diagnostics = (
            source = :_nested_diatomic_source_box_dimension_plan,
            dimension_policy = :diatomic_adaptive_angular_source_box,
            angular_spacing_policy = :shared_shell_reference_band,
            source_mode_dims_are_total_lengths = true,
            axis_selector_retained_counts_are_diagnostic = true,
            source_mode_padding = source_mode_padding,
            selected_q = selected_q,
            transverse_source_dims_equal = transverse_source_dims_equal,
            raw_q_matches_selected_q = raw_q_matches_selected_q,
            public_api = false,
        ),
    )
end

function _nested_diatomic_axis_minimum_retain(
    retention::CartesianNestedCompleteShellRetentionContract,
    axis::Symbol,
)
    if axis == :x
        return maximum((retention.retain_xy[1], retention.retain_xz[1], retention.retain_x_edge))
    elseif axis == :y
        return maximum((retention.retain_xy[2], retention.retain_yz[1], retention.retain_y_edge))
    elseif axis == :z
        return maximum((retention.retain_xz[2], retention.retain_yz[2], retention.retain_z_edge))
    end
    throw(ArgumentError("diatomic adaptive retain lookup requires axis = :x, :y, or :z"))
end

function _nested_diatomic_candidate_counts(
    length_value::Int,
    minimum_retained::Int,
)
    length_value >= 1 || throw(
        ArgumentError("diatomic adaptive retain-count generation requires a positive line length"),
    )
    lower = min(length_value, max(1, minimum_retained))
    return collect(lower:length_value)
end

function _nested_diatomic_line_points_for_interval(
    bundles::_CartesianNestedAxisBundles3D,
    axis::Symbol,
    interval::UnitRange{Int};
    retained_count::Int,
    enforce_symmetric_odd::Bool = false,
)
    centers_axis = _nested_axis_pgdg(bundles, axis).centers
    if retained_count >= length(interval)
        return Float64[Float64(centers_axis[index]) for index in interval]
    end
    side = _nested_doside_1d(
        _nested_axis_pgdg(bundles, axis),
        interval,
        retained_count;
        enforce_symmetric_odd = enforce_symmetric_odd,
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

function _nested_diatomic_reference_band(
    basis,
    bundles::_CartesianNestedAxisBundles3D,
    box::NTuple{3,UnitRange{Int}};
    nside::Int,
    reference_fudge_factor::Float64,
)
    return @timeg "diatomic.source.reference_band" begin
        reference_fudge_factor > 0.0 || throw(
            ArgumentError("diatomic ideal-reference tolerance expansion requires reference_fudge_factor > 0"),
        )
        reference_retain = min(nside, minimum(length.(box)))
        reference_bounds = _nested_diatomic_reference_bounds(bundles, box)
        axis_stats = Pair{Symbol,NamedTuple}[]
        for axis in (:x, :y, :z)
            bounds = axis == :x ? reference_bounds[1] : axis == :y ? reference_bounds[2] : reference_bounds[3]
            points = _nested_diatomic_uniform_line_points(bounds[1], bounds[2], reference_retain)
            stats = _nested_diatomic_aggregate_line_theta_stats(
                points,
                axis,
                _nested_diatomic_reference_fixed_coord_pairs(reference_bounds, axis),
                basis,
            )
            push!(axis_stats, axis => stats)
        end
        ideal_theta_min = minimum(last(pair).theta_min for pair in axis_stats)
        ideal_theta_max = maximum(last(pair).theta_max for pair in axis_stats)
        (
            reference_bounds = reference_bounds,
            reference_retain = reference_retain,
            ideal_theta_min = ideal_theta_min,
            ideal_theta_max = ideal_theta_max,
            theta_min = ideal_theta_min / reference_fudge_factor,
            theta_max = ideal_theta_max * reference_fudge_factor,
            reference_fudge_factor = reference_fudge_factor,
        )
    end
end

function _nested_diatomic_shared_shell_reference_band(
    basis,
    bundles::_CartesianNestedAxisBundles3D,
    box::NTuple{3,UnitRange{Int}};
    nside::Int,
    angular_resolution_scale::Float64,
)
    return @timeg "diatomic.source.reference_band" begin
        angular_resolution_scale > 0.0 || throw(
            ArgumentError(
                "diatomic shared-shell angular-resolution scaling requires angular_resolution_scale > 0",
            ),
        )
        reference = _nested_diatomic_reference_band(
            basis,
            bundles,
            box;
            nside = nside,
            reference_fudge_factor = 1.0,
        )
        (
            reference_bounds = reference.reference_bounds,
            reference_retain = reference.reference_retain,
            ideal_theta_min = reference.ideal_theta_min,
            ideal_theta_max = reference.ideal_theta_max,
            theta_min = angular_resolution_scale * reference.ideal_theta_min,
            theta_max = angular_resolution_scale * reference.ideal_theta_max,
            angular_resolution_scale = angular_resolution_scale,
        )
    end
end

function _nested_diatomic_choose_candidate_from_stats(
    length_value::Int,
    candidate_stats::AbstractVector,
    reference_band,
)
    feasible = findall(
        stat -> stat.theta_min >= reference_band.theta_min && stat.theta_max <= reference_band.theta_max,
        candidate_stats,
    )
    if !isempty(feasible)
        chosen = candidate_stats[first(feasible)]
        return (
            retain = chosen.retained_count,
            mode = chosen.retained_count == length_value ? :direct : :doside,
            theta_min = chosen.theta_min,
            theta_max = chosen.theta_max,
            parent_limited = false,
            lower_band_limited = false,
            candidates = candidate_stats,
        )
    end
    upper_safe = findall(stat -> stat.theta_max <= reference_band.theta_max, candidate_stats)
    if !isempty(upper_safe)
        chosen = candidate_stats[first(upper_safe)]
        return (
            retain = chosen.retained_count,
            mode = chosen.retained_count == length_value ? :direct : :doside,
            theta_min = chosen.theta_min,
            theta_max = chosen.theta_max,
            parent_limited = false,
            lower_band_limited = true,
            candidates = candidate_stats,
        )
    end
    chosen = candidate_stats[end]
    return (
        retain = chosen.retained_count,
        mode = :direct,
        theta_min = chosen.theta_min,
        theta_max = chosen.theta_max,
        parent_limited = chosen.theta_max > reference_band.theta_max,
        lower_band_limited = false,
        candidates = candidate_stats,
    )
end

function _nested_diatomic_choose_shell_axis_retain_count(
    basis,
    bundles::_CartesianNestedAxisBundles3D,
    line_axis::Symbol,
    line_interval::UnitRange{Int},
    boundary_box::NTuple{3,UnitRange{Int}},
    reference_band;
    minimum_retained::Int,
)
    candidate_stats = NamedTuple[]
    for count in _nested_diatomic_candidate_counts(length(line_interval), minimum_retained)
        points = _nested_diatomic_line_points_for_interval(
            bundles,
            line_axis,
            line_interval;
            retained_count = count,
        )
        stats = _nested_diatomic_aggregate_line_theta_stats(
            points,
            line_axis,
            _nested_diatomic_boundary_fixed_coord_pairs(bundles, boundary_box, line_axis),
            basis,
        )
        push!(
            candidate_stats,
            (
                retained_count = count,
                theta_min = stats.theta_min,
                theta_max = stats.theta_max,
            ),
        )
    end
    return _nested_diatomic_choose_candidate_from_stats(
        length(line_interval),
        candidate_stats,
        reference_band,
    )
end

function _nested_diatomic_adaptive_shell_retention(
    basis,
    bundles::_CartesianNestedAxisBundles3D,
    boundary_box::NTuple{3,UnitRange{Int}},
    inner_box::NTuple{3,UnitRange{Int}},
    retention::CartesianNestedCompleteShellRetentionContract;
    nside::Int,
    shared_shell_angular_resolution_scale::Float64,
)
    return @timeg "diatomic.source.adaptive_shell_retention" begin
        reference = _nested_diatomic_shared_shell_reference_band(
            basis,
            bundles,
            boundary_box;
            nside = nside,
            angular_resolution_scale = shared_shell_angular_resolution_scale,
        )
        chosen_x = @timeg "diatomic.source.axis_choice.x" begin
            _nested_diatomic_choose_shell_axis_retain_count(
                basis,
                bundles,
                :x,
                inner_box[1],
                boundary_box,
                reference;
                minimum_retained = _nested_diatomic_axis_minimum_retain(retention, :x),
            )
        end
        chosen_y = @timeg "diatomic.source.axis_choice.y" begin
            _nested_diatomic_choose_shell_axis_retain_count(
                basis,
                bundles,
                :y,
                inner_box[2],
                boundary_box,
                reference;
                minimum_retained = _nested_diatomic_axis_minimum_retain(retention, :y),
            )
        end
        chosen_z = @timeg "diatomic.source.axis_choice.z" begin
            _nested_diatomic_choose_shell_axis_retain_count(
                basis,
                bundles,
                :z,
                inner_box[3],
                boundary_box,
                reference;
                minimum_retained = _nested_diatomic_axis_minimum_retain(retention, :z),
            )
        end
        (
            reference = reference,
            chosen_x = chosen_x,
            chosen_y = chosen_y,
            chosen_z = chosen_z,
        )
    end
end
