# A box of sites is given by the numbers of its sites along x, y and z.
_grow(box) = map(r -> first(r)-1:last(r)+1, box)
_fits(box, dims) = all(a -> first(box[a]) >= 1 && last(box[a]) <= dims[a], 1:3)
_hull(boxes) = ntuple(a -> minimum(box -> first(box[a]), boxes):maximum(box -> last(box[a]), boxes), 3)

# The slabs between two boxes: at the two sides along x, then y, then z.
function _outer_mismatch_pieces(parent_box, inner_box)
    pieces = Vector{@NamedTuple{role::Symbol, box::NTuple{3,UnitRange{Int}}, axis::Symbol, side::Symbol}}()
    for axis in 1:3, side in (:low, :high)
        interval = side === :low ?
            (first(parent_box[axis]):first(inner_box[axis])-1) :
            (last(inner_box[axis])+1:last(parent_box[axis]))
        isempty(interval) && continue
        box = ntuple(a -> a < axis ? inner_box[a] :
            a == axis ? interval : parent_box[a], 3)
        push!(pieces, (role = Symbol((:x, :y, :z)[axis], "_", side, "_outer_mismatch_slab"),
            box, axis = (:x, :y, :z)[axis], side))
    end
    return pieces
end

function _collinear_terminal_geometry(direct!, shell!, slab!, axes, z, core_side, outer_count)
    dims = ntuple(a -> length(axes[a]), 3)
    # Ordered collinear boxes have identical transverse intervals and monotone
    # longitudinal endpoints. This partitions the overlap graph without mutating pairs.
    function components(boxes)
        groups = UnitRange{Int}[]
        first_index = 1
        for i in 2:length(boxes)
            if first(boxes[i][3]) > last(boxes[i-1][3])
                push!(groups, first_index:i-1)
                first_index = i
            end
        end
        push!(groups, first_index:length(boxes))
        return groups
    end
    radius = div(core_side - 1, 2)
    centers = [(argmin(abs.(axes[1])), argmin(abs.(axes[2])),
        argmin(abs.(axes[3] .- position))) for position in z]
    initial = [ntuple(a -> c[a]-radius:c[a]+radius, 3) for c in centers]
    all(box -> _fits(box, dims), initial) || throw(ArgumentError("collinear core lies outside parent"))
    boxes = [_hull(@view initial[g]) for g in components(initial)]
    for box in boxes
        direct!(box, empty(boxes))
    end
    while true
        grown = _grow.(boxes)
        all(box -> _fits(box, dims), grown) || break
        groups = components(grown)
        next = empty(boxes)
        for group in groups
            previous = @view boxes[group]
            inner, outer = _hull(previous), _hull(@view grown[group])
            direct!(inner, previous)
            shell!(outer, inner)
            push!(next, outer)
        end
        boxes = next
    end
    inner = _hull(boxes)
    direct!(inner, boxes)
    for piece in _outer_mismatch_pieces(map(n -> 1:n, dims), inner)
        normal = findfirst(==(piece.axis), (:x, :y, :z))
        all(a == normal || outer_count <= length(piece.box[a]) for a in 1:3) ||
            throw(ArgumentError("outer_face_count exceeds an in-plane slab length"))
        slab!(piece)
    end
    return nothing
end

function _h4_rectangle_snap(axis, position)
    n = length(axis)
    isodd(n) && n >= 3 && all(>(0), diff(axis)) &&
        maximum(abs, axis + reverse(axis)) <= 8eps(maximum(abs, axis)) ||
        throw(ArgumentError("rectangle parent axis must be ordered, odd and centered"))
    mid = (n + 1) ÷ 2
    iszero(position) && return mid
    hi = searchsortedfirst(axis, position)
    mid < hi <= n || throw(ArgumentError("rectangle nucleus lies outside positive parent half"))
    midpoint = (axis[hi-1] + axis[hi]) / 2
    index = position >= midpoint - 8eps(max(abs(position), abs(midpoint))) ? hi : hi-1
    index > mid || throw(ArgumentError("rectangle centers collapse onto the same index"))
    return index
end

function _h4_rectangle_geometry(direct!, shell!, exterior!, axes, half_sides, core_side)
    dims = length.(axes)
    snap = ntuple(a -> _h4_rectangle_snap(axes[a], a == 3 ? 0.0 : half_sides[a]), 3)
    radius = core_side ÷ 2
    hull(rs) = first(first(rs)):last(last(rs))
    merge_axis(rs) = length(rs) == 2 && first(last(rs)) <= last(first(rs)) ? [hull(rs)] : rs
    expand(r) = first(r)-1:last(r)+1
    ranges = ntuple(3) do a
        hi = snap[a]
        lo = dims[a] + 1 - hi
        all(i -> radius < i <= dims[a]-radius, (lo, hi)) ||
            throw(ArgumentError("rectangle core lies outside parent"))
        merge_axis([i-radius:i+radius for i in (a == 3 ? (hi,) : (lo, hi))])
    end
    foreach(box -> direct!(:core, box, ()), Iterators.product(ranges...))
    while true
        grown = ntuple(a -> merge_axis(expand.(ranges[a])), 3)
        all(a -> 1 <= first(hull(grown[a])) && last(hull(grown[a])) <= dims[a], 1:3) || break
        for outer in Iterators.product(grown...)
            previous = ntuple(a -> filter(r -> first(r) in outer[a], ranges[a]), 3)
            inner = map(hull, previous)
            direct!(:contact, inner, Iterators.product(previous...))
            shell!(outer, inner, (length(grown[1]) == 1, length(grown[2]) == 1, false))
        end
        ranges = grown
    end
    inner = map(hull, ranges)
    direct!(:gap, inner, Iterators.product(ranges...))
    pieces = ntuple(a -> (1:first(inner[a])-1, inner[a], last(inner[a])+1:dims[a]), 3)
    for box in Iterators.product(pieces...)
        (box == inner || any(isempty, box)) || exterior!(box, box .== inner)
    end
    return nothing
end

"""
Divide the lattice into cores, shells and slabs for one nucleus, or for two on a line parallel to z. Each nucleus starts at its
nearest site. A shell owns its outer box minus the inner box. A slab has at most `ns` layers.
"""
function raw_terminal_geometry(axes, nuclei; core_side::Int, ns::Int, outer_by_layer = false)
    core_side > 0 && isodd(core_side) || throw(ArgumentError("core_side must be a positive odd integer"))
    ns > 0 || throw(ArgumentError("ns must be positive"))
    all(nucleus -> length(nucleus) == 3, nuclei) || throw(ArgumentError("the place of a nucleus needs three numbers"))
    length(nuclei) in (1, 2) || throw(ArgumentError("the shells can be built for one atom or for two"))
    dims = length.(axes)
    whole = map(n -> 1:n, dims)
    regions = TerminalRegion[]
    # `atom` is 0 for a region around both atoms, and `stack` the number of a slab and how many lie on each other.
    function push_region!(role, kind, box, inner = nothing; atom = 0, shell = 0,
        normal = :unavailable, side = :unavailable, stack = (0, 0))
        thickness = normal === :unavailable ? 0 : length(box[findfirst(==(normal), (:x, :y, :z))])
        thickness <= ns || throw(ArgumentError(
            "the box is too long in one direction: at its side a slab of $thickness layers of grid points is left over, and a " *
            "slab can have at most ns = $ns. Bring xmax_parallel, counted from the nucleus, and xmax_transverse closer together"))
        push!(regions, TerminalRegion(role, kind, box, inner, atom, shell, atom == 0 ? :z : nothing, normal, side, thickness, stack...))
    end
    function push_outer_slabs!(outer, inner, shell; atom = 0)
        for (; role, box, axis, side) in _outer_mismatch_pieces(outer, inner)
            push_region!(role, :outer_mismatch_slab, box; atom, shell, normal = axis, side, stack = (1, 1))
        end
    end

    centers = [ntuple(a -> argmin(abs.(axes[a] .- nucleus[a])), 3) for nucleus in nuclei]
    allequal(center[1:2] for center in centers) || throw(ArgumentError("two nuclei must have the same x and the same y"))
    radius = div(core_side - 1, 2)
    cores = [map(i -> i-radius:i+radius, center) for center in centers]
    all(core -> _fits(core, dims), cores) || throw(ArgumentError(
        "the box is too small: it has $(join(dims, " × ")) grid points, and the innermost block around a " *
        "nucleus, $core_side points on each side, does not fit. Make the box larger"))

    if length(nuclei) == 1
        box, shell = only(cores), 1
        push_region!(:atom_local_core, :direct_core, box; atom = 1)
        while _fits(_grow(box), dims)
            push_region!(:atom_local_shell, :complete_shell, _grow(box), box; atom = 1, shell)
            box, shell = _grow(box), shell + 1
        end
        push_outer_slabs!(whole, box, shell; atom = 1)
        return regions
    end

    left, right = centers[1][3] <= centers[2][3] ? (1, 2) : (2, 1)
    low, high = cores[left], cores[right]
    gap() = first(high[3]) - last(low[3]) - 1
    if gap() < ns
        # Two cores that share sites, touch or nearly touch become one: the smallest box around both. Its length along z can be even.
        push_region!(:atom_contact_core, :direct_atom_contact_core, _hull(cores))
    else
        push_region!(:atom_local_core, :direct_core, low; atom = left)
        push_region!(:atom_local_core, :direct_core, high; atom = right)
        shell = 1
        while gap() > 1 && _fits(_grow(low), dims) && _fits(_grow(high), dims)
            push_region!(:atom_local_shell, :complete_shell, _grow(low), low; atom = left, shell)
            push_region!(:atom_local_shell, :complete_shell, _grow(high), high; atom = right, shell)
            low, high, shell = _grow(low), _grow(high), shell + 1
        end
        gap() < ns || throw(ArgumentError(
            "the two nuclei are too far apart for this box: the shells around each nucleus reach a side of the box before " *
            "they meet, and $(gap()) layers of grid points are left between them. Make xmax_transverse and xmax_parallel " *
            "larger, or calculate the two atoms separately"))
        x, y, _ = _hull((low, high))
        for (k, z) in enumerate(last(low[3])+1:first(high[3])-1)
            push_region!(:midpoint_slab, :direct_midpoint_slab, (x, y, z:z); shell = k, normal = :z, side = :midpoint, stack = (k, gap()))
        end
    end

    # The 45-degree rule. t is the smallest distance from the bond to a side face of the box. The box gets longer until each
    # end face is at least t beyond the nucleus at that end, but it leaves the layers of sites that later shells need.
    function lengthened((x, y, z))
        t = minimum(min(nuclei[left][a] - _site_edge(axes[a], first(r), :low), _site_edge(axes[a], last(r), :high) - nuclei[left][a])
            for (a, r) in ((1, x), (2, y)))
        t > 0 || return (x, y, z)
        later = minimum(min(first(r) - 1, dims[a] - last(r)) for (a, r) in ((1, x), (2, y)))
        bottom, top = first(z), last(z)
        while bottom > 1 + later && _site_edge(axes[3], bottom, :low) > nuclei[left][3] - t
            bottom -= 1
        end
        while top < dims[3] - later && _site_edge(axes[3], top, :high) < nuclei[right][3] + t
            top += 1
        end
        return x, y, bottom:top
    end

    box, shell = _hull((low, high)), 1
    while _fits(_grow(box), dims)
        grown = _grow(box)
        push_region!(:shared_molecular_shell, :complete_shell, grown, box; shell)
        x, y, z = grown
        box = lengthened(grown)
        # The new layers, counted away from the box, in slabs of ns. So a slab with fewer layers lies outermost.
        for (side, layers) in ((:low, first(z)-1:-1:first(box[3])), (:high, last(z)+1:last(box[3])))
            stacks = collect(Iterators.partition(layers, ns))
            for (k, stack) in enumerate(stacks)
                push_region!(:angular_z_extension_slab, :angular_z_extension_slab, (x, y, UnitRange(extrema(stack)...));
                    shell, normal = :z, side, stack = (k, length(stacks)))
            end
        end
        shell += 1
    end
    # What is left over at the sides. One slab for each side covers the whole width of the lattice, however near its first
    # layer is to the nuclei. With `outer_by_layer` the box grows on by one layer at a time on the sides that have room.
    while box != whole
        next = outer_by_layer ? ntuple(a -> max(first(box[a]) - 1, 1):min(last(box[a]) + 1, dims[a]), 3) : whole
        push_outer_slabs!(next, box, shell)
        box, shell = next, shell + 1
    end
    return regions
end
