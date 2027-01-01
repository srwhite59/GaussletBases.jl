# The number of functions of a shell along each axis, chosen by equal angles. The angle step of two neighboring points on a line is their distance
# divided by the distance from the point halfway between them to the nearest nucleus. A box is given by its `ends`, the first and last coordinate on each axis.

# The smallest and the largest step on the four edges of the box along `axis`. (Each edge is taken twice, from both of its corners.)
function _angle_steps(points, axis, ends, nuclei)
    low, high = Inf, 0.0
    for corner in Iterators.product(ends...), i in 2:length(points)
        middle = Base.setindex(corner, 0.5 * (points[i-1] + points[i]), axis)
        step = (points[i] - points[i-1]) / minimum(nucleus -> sqrt(sum(abs2, middle .- nucleus)), nuclei)
        low, high = min(low, step), max(high, step)
    end
    return (; low, high)
end

function _box_ends(bundles, box)
    return ntuple(3) do axis
        centers = _nested_axis_pgdg(bundles, (:x, :y, :z)[axis]).centers
        (centers[first(box[axis])], centers[last(box[axis])])
    end
end

# The limits for the steps: `scale` times the steps of ns equally spaced points along the edges of a cube. The cube has the center of the box and its smallest width.
function _angle_limits(nuclei, bundles, box, ns, scale)
    ends = _box_ends(bundles, box)
    half = 0.5 * minimum(((low, high),) -> high - low, ends)
    cube = map(((low, high),) -> (0.5 * (low + high) - half, 0.5 * (low + high) + half), ends)
    n = min(ns, minimum(length, box))
    steps = ntuple(axis -> _angle_steps(range(cube[axis]...; length = n), axis, cube, nuclei), 3)
    return (; low = scale * minimum(s -> s.low, steps), high = scale * maximum(s -> s.high, steps))
end

# The smallest number of functions on `interval`, from `fewest` up, whose centers keep both limits along the edges of the box. If none does, the first that keeps
# the upper limit, or every site.
function _functions_along_edge(nuclei, bundles, axis, interval, box, limits, fewest)
    pgdg = _nested_axis_pgdg(bundles, (:x, :y, :z)[axis])
    ends = _box_ends(bundles, box)
    fallback = nothing
    for n in max(2, fewest):length(interval)      # one point has no step
        points = n == length(interval) ? pgdg.centers[interval] : _nested_doside_1d(pgdg, interval, n).localized_centers
        steps = _angle_steps(points, axis, ends, nuclei)
        steps.high <= limits.high || continue
        steps.low >= limits.low && return n
        fallback = something(fallback, n)
    end
    return something(fallback, length(interval))
end

function _shell_source_dimensions(nuclei, bundles, box, inner, ns, scale)
    ns >= 3 || throw(ArgumentError("a shell needs at least 3 functions along each edge"))
    scale > 0 || throw(ArgumentError("angular_resolution_scale must be positive"))
    any(isempty, inner) && throw(ArgumentError("a shell needs at least one site inside it along each axis"))
    return @timeg "diatomic.source.adaptive_shell_retention" begin
        limits = _angle_limits(nuclei, bundles, box, ns, scale)
        # The functions at the two ends of an edge come on top of those in between.
        shape = ntuple(axis -> 2 + _functions_along_edge(nuclei, bundles, axis, inner[axis], box, limits, ns - 2), 3)
        all(shape .<= length.(box)) || throw(ArgumentError("a shell cannot have more functions along an edge than sites"))
        shape
    end
end
