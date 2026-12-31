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
    parent = ntuple(a -> 1:dims[a], 3)
    hull(boxes) = ntuple(a -> minimum(first(b[a]) for b in boxes):
        maximum(last(b[a]) for b in boxes), 3)
    inside(b) = all(first(b[a]) >= 1 && last(b[a]) <= dims[a] for a in 1:3)
    expand(b) = ntuple(a -> first(b[a])-1:last(b[a])+1, 3)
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
    all(inside, initial) || throw(ArgumentError("collinear core lies outside parent"))
    boxes = [hull(@view initial[g]) for g in components(initial)]
    for box in boxes
        direct!(box, empty(boxes))
    end
    while true
        grown = expand.(boxes)
        all(inside, grown) || break
        groups = components(grown)
        next = empty(boxes)
        for group in groups
            previous = @view boxes[group]
            inner, outer = hull(previous), hull(@view grown[group])
            direct!(inner, previous)
            shell!(outer, inner)
            push!(next, outer)
        end
        boxes = next
    end
    inner = hull(boxes)
    direct!(inner, boxes)
    for piece in _outer_mismatch_pieces(parent, inner)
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
Divide the lattice into cores, shells and slabs. Each nucleus starts at its
nearest site. A shell owns its outer box minus the inner box.
"""
function raw_terminal_geometry(
    parent_axes::NTuple{3,<:AbstractVector},
    nuclear_positions;
    core_side::Int = 5,
    q::Int = core_side,
    bond_axis::Symbol = :auto,
    outer_by_layer::Bool = false,
)
    shell_side = q
    core_side > 0 && isodd(core_side) ||
        throw(ArgumentError("core_side must be a positive odd integer"))
    shell_side > 0 || throw(ArgumentError("shell_side must be a positive integer"))
    all(!isempty, parent_axes) ||
        throw(ArgumentError("parent axes must be nonempty"))

    parent_dims = length.(parent_axes)
    parent_box = ntuple(axis -> 1:parent_dims[axis], 3)

    as_position_tuple(position) = begin
        length(position) == 3 ||
            throw(ArgumentError("each nuclear position must have length 3"))
        return (Float64(position[1]), Float64(position[2]), Float64(position[3]))
    end

    nuclei =
        nuclear_positions isa Tuple &&
        length(nuclear_positions) == 3 &&
        all(x -> x isa Real, nuclear_positions) ?
        [as_position_tuple(nuclear_positions)] :
        [as_position_tuple(position) for position in nuclear_positions]

    length(nuclei) in (1, 2) ||
        throw(
            ArgumentError(
                "the shells can be built for one atom or for two",
            ),
        )

    nearest_index(axis_values, x) = begin
        distances = abs.(Float64.(axis_values) .- Float64(x))
        return findmin(distances)[2]
    end

    nuclear_indices = [
        ntuple(axis -> nearest_index(parent_axes[axis], nucleus[axis]), 3)
        for nucleus in nuclei
    ]

    box_shape(box) = Tuple(length(box[axis]) for axis in 1:3)
    box_count(box) = prod(box_shape(box))
    same_box(a, b) = all(a[axis] == b[axis] for axis in 1:3)

    function box_inside_parent(box)
        return all(
            first(parent_box[axis]) <= first(box[axis]) &&
            last(box[axis]) <= last(parent_box[axis])
            for axis in 1:3
        )
    end

    function centered_box(center::NTuple{3,Int}, side::Int)
        radius = div(side - 1, 2)
        box = ntuple(axis -> (center[axis] - radius):(center[axis] + radius), 3)
        box_inside_parent(box) || throw(ArgumentError(
            "the box is too small: it has $(join(length.(parent_box), " × ")) grid points, and the innermost block around a " *
            "nucleus, $side points on each side, does not fit. Make the box larger"))
        return box
    end

    function can_expand(box)
        return all(
            first(parent_box[axis]) < first(box[axis]) &&
            last(box[axis]) < last(parent_box[axis])
            for axis in 1:3
        )
    end

    expand_box(box) =
        ntuple(axis -> (first(box[axis]) - 1):(last(box[axis]) + 1), 3)

    function hull_box(boxes...)
        return ntuple(
            axis -> begin
                lo = minimum(first(box[axis]) for box in boxes)
                hi = maximum(last(box[axis]) for box in boxes)
                lo:hi
            end,
            3,
        )
    end

    axis_symbol(axis) = (:x, :y, :z)[axis]
    shell_count(outer_box, inner_box) = box_count(outer_box) - box_count(inner_box)

    regions = TerminalRegion[]
    function push_region!(; role, region_kind, outer_box, inner_box = nothing,
        atom_index = 0, shell_index = 0, bond_axis = nothing,
        slab_normal_axis = :unavailable, slab_side = :unavailable,
        slab_stack_index = 0, slab_stack_count = 0)
        n = isnothing(inner_box) ? box_count(outer_box) : shell_count(outer_box, inner_box)
        n > 0 || throw(ArgumentError("terminal shellification region $role has nonpositive support"))
        thickness = 0
        if slab_normal_axis !== :unavailable
            axis = findfirst(==(slab_normal_axis), (:x, :y, :z))
            thickness = length(outer_box[axis])
            thickness <= q || throw(ArgumentError(
                "the box is too long in one direction: at its side a slab of $thickness layers of grid points is left over, and a " *
                "slab can have at most ns = $q. Bring xmax_parallel, counted from the nucleus, and xmax_transverse closer together"))
        end
        push!(regions, TerminalRegion(role, region_kind, outer_box, inner_box,
            atom_index, shell_index, bond_axis, slab_normal_axis, slab_side, thickness,
            slab_stack_index, slab_stack_count))
    end

    function ordered_diatomic_indices(indices)
        length(indices) == 2 ||
            throw(ArgumentError("ordered_diatomic_indices requires two nuclei"))
        axis = if bond_axis == :auto
            deltas = ntuple(a -> abs(indices[2][a] - indices[1][a]), 3)
            findmax(deltas)[2]
        elseif bond_axis == :x
            1
        elseif bond_axis == :y
            2
        elseif bond_axis == :z
            3
        else
            throw(ArgumentError("bond_axis must be :auto, :x, :y, or :z"))
        end

        for a in 1:3
            a == axis && continue
            indices[1][a] == indices[2][a] ||
                throw(
                    ArgumentError(
                        "diatomic nuclei must be bond-aligned on the parent grid; transverse index mismatch on axis $a",
                    ),
                )
        end

        if indices[1][axis] <= indices[2][axis]
            return axis, 1, 2
        else
            return axis, 2, 1
        end
    end

    gap_between(left_box, right_box, axis) =
        first(right_box[axis]) - last(left_box[axis]) - 1

    function central_gap_box_between(left_box, right_box, axis)
        gap = gap_between(left_box, right_box, axis)
        gap > 0 || return nothing
        ranges = Vector{UnitRange{Int}}(undef, 3)
        for a in 1:3
            if a == axis
                ranges[a] = (last(left_box[a]) + 1):(first(right_box[a]) - 1)
            else
                lo = min(first(left_box[a]), first(right_box[a]))
                hi = max(last(left_box[a]), last(right_box[a]))
                ranges[a] = lo:hi
            end
        end
        return Tuple(ranges)
    end

    function local_axis_spacing(axis_values, index::Int)
        n = length(axis_values)
        n == 1 && return 1.0
        if index == 1
            return abs(Float64(axis_values[2]) - Float64(axis_values[1]))
        elseif index == n
            return abs(Float64(axis_values[n]) - Float64(axis_values[n - 1]))
        else
            left = abs(Float64(axis_values[index]) - Float64(axis_values[index - 1]))
            right = abs(Float64(axis_values[index + 1]) - Float64(axis_values[index]))
            return (left + right) / 2
        end
    end

    physical_edge(a, i, side) = Float64(parent_axes[a][i]) +
        (side == :low ? -1 : 1) * local_axis_spacing(parent_axes[a], i) / 2

    function push_central_gap_regions!(left_box, right_box, axis)
        gap_width = gap_between(left_box, right_box, axis)
        gap_width == 0 && return nothing
        gap_width > 0 ||
            throw(ArgumentError("atom-local boxes overlap before central gap handling"))

        gap_width < shell_side || throw(ArgumentError(
            "the two nuclei are too far apart for this box: the shells around each nucleus reach a side of the box before " *
            "they meet, and $gap_width layers of grid points are left between them. Make xmax_transverse and xmax_parallel " *
            "larger, or calculate the two atoms separately"))

        gap_box = central_gap_box_between(left_box, right_box, axis)
        for (slice_index, slice) in enumerate(gap_box[axis])
            slab_box = ntuple(a -> a == axis ? (slice:slice) : gap_box[a], 3)
            push_region!(
                role = :midpoint_slab,
                region_kind = :direct_midpoint_slab,
                outer_box = slab_box,
                shell_index = slice_index,
                bond_axis = axis_symbol(axis), slab_normal_axis = axis_symbol(axis),
                slab_side = :midpoint, slab_stack_index = slice_index, slab_stack_count = gap_width,
            )
        end
        return gap_box
    end

    outer_mismatch_pieces(inner_box) =
        _outer_mismatch_pieces(parent_box, inner_box)

    # What the shared shells leave over at the sides. One slab for each side covers the whole width of the lattice, however near
    # its first layer is to the nuclei. With `outer_by_layer` the box grows on by one layer at a time on the sides that have room.
    function push_diatomic_outer_remainder!(current, axis, shell_index)
        while !same_box(current, parent_box)
            next = outer_by_layer ? ntuple(a -> max(first(current[a]) - 1, first(parent_box[a])):
                min(last(current[a]) + 1, last(parent_box[a])), 3) : parent_box
            for piece in _outer_mismatch_pieces(next, current)
                push_region!(role = piece.role, region_kind = :outer_mismatch_slab,
                    outer_box = piece.box, shell_index = shell_index,
                    bond_axis = axis_symbol(axis), slab_normal_axis = piece.axis,
                    slab_side = piece.side, slab_stack_index = 1, slab_stack_count = 1)
            end
            current, shell_index = next, shell_index + 1
        end
    end

    function transverse_scale_for_box(box, axis, atom)
        return minimum(
            min(
                nuclei[atom][a] - physical_edge(a, first(box[a]), :low),
                physical_edge(a, last(box[a]), :high) - nuclei[atom][a],
            )
            for a in 1:3 if a != axis
        )
    end

    function angular_target_box(ordinary_body, axis, left_atom, right_atom)
        axis_symbol(axis) == :z || return ordinary_body
        transverse_scale = transverse_scale_for_box(ordinary_body, axis, left_atom)
        transverse_scale > 0.0 || return ordinary_body
        lo = first(ordinary_body[axis])
        hi = last(ordinary_body[axis])
        low_target = nuclei[left_atom][axis] - transverse_scale
        high_target = nuclei[right_atom][axis] + transverse_scale
        while lo > first(parent_box[axis]) && physical_edge(axis, lo, :low) > low_target
            lo -= 1
        end
        while hi < last(parent_box[axis]) && physical_edge(axis, hi, :high) < high_target
            hi += 1
        end
        future_shell_layers = minimum(
            min(
                first(ordinary_body[a]) - first(parent_box[a]),
                last(parent_box[a]) - last(ordinary_body[a]),
            )
            for a in 1:3 if a != axis
        )
        lo = min(first(ordinary_body[axis]),
            max(lo, first(parent_box[axis]) + future_shell_layers))
        hi = max(last(ordinary_body[axis]),
            min(hi, last(parent_box[axis]) - future_shell_layers))
        return ntuple(a -> a == axis ? (lo:hi) : ordinary_body[a], 3)
    end

    function push_angular_z_extension_slabs!(
        ordinary_body, angular_target, axis, shell_index,
    )
        same_box(ordinary_body, angular_target) && return nothing
        for (side, extension) in (
            (:low, first(angular_target[axis]):(first(ordinary_body[axis]) - 1)),
            (:high, (last(ordinary_body[axis]) + 1):last(angular_target[axis])),
        )
            isempty(extension) && continue
            stack_count = cld(length(extension), shell_side)
            for stack_index in 1:stack_count
                if side == :low
                    hi = last(extension) - (stack_index - 1) * shell_side
                    lo = max(first(extension), hi - shell_side + 1)
                else
                    lo = first(extension) + (stack_index - 1) * shell_side
                    hi = min(last(extension), lo + shell_side - 1)
                end
                slab_range = lo:hi
                box = ntuple(a -> a == axis ? slab_range : ordinary_body[a], 3)
                push_region!(role = :angular_z_extension_slab,
                    region_kind = :angular_z_extension_slab, outer_box = box,
                    shell_index = shell_index, slab_side = side,
                    slab_normal_axis = axis_symbol(axis), bond_axis = axis_symbol(axis),
                    slab_stack_index = stack_index, slab_stack_count = stack_count)
            end
        end
        return nothing
    end

    function grow_shared_molecular_shells!(current, axis, left_atom, right_atom)
        shared_shell_index = 0
        while can_expand(current)
            ordinary_body = expand_box(current)
            angular_target = angular_target_box(ordinary_body, axis, left_atom, right_atom)
            shared_shell_index += 1
            push_region!(role = :shared_molecular_shell, region_kind = :complete_shell,
                outer_box = ordinary_body, inner_box = current, shell_index = shared_shell_index,
                bond_axis = axis_symbol(axis),
            )
            push_angular_z_extension_slabs!(
                ordinary_body, angular_target, axis,
                shared_shell_index,
            )
            current = angular_target
        end
        push_diatomic_outer_remainder!(current, axis, shared_shell_index + 1)
        return current
    end

    function grow_single_atom!(atom_index::Int, center::NTuple{3,Int})
        core = centered_box(center, core_side)
        push_region!(
            role = :atom_local_core,
            region_kind = :direct_core,
            outer_box = core,
            atom_index = atom_index,
            shell_index = 0,
        )

        current = core
        shell_index = 0
        while can_expand(current)
            next_box = expand_box(current)
            shell_index += 1
            push_region!(
                role = :atom_local_shell,
                region_kind = :complete_shell,
                outer_box = next_box,
                inner_box = current,
                atom_index = atom_index,
                shell_index = shell_index,
            )
            current = next_box
        end

        for piece in outer_mismatch_pieces(current)
            push_region!(
                role = piece.role,
                region_kind = :outer_mismatch_slab,
                outer_box = piece.box,
                slab_normal_axis = piece.axis,
                slab_side = piece.side, slab_stack_index = 1, slab_stack_count = 1,
                atom_index = atom_index,
                shell_index = shell_index + 1,
            )
        end
        return current
    end

    function grow_diatomic!()
        axis, left_atom, right_atom = ordered_diatomic_indices(nuclear_indices)

        left_core = centered_box(nuclear_indices[left_atom], core_side)
        right_core = centered_box(nuclear_indices[right_atom], core_side)
        initial_gap = gap_between(left_core, right_core, axis)
        if initial_gap < shell_side
            # Alg PQS-SHELL diatomic atom-contact core: if q-side atom seed
            # boxes overlap, touch, or have a sub-q gap, use exactly their
            # discrete hull as the direct core. Do not force double-core
            # volume or odd bond-axis length.
            # See docs/src/algorithms/pqs_shell_construction.md.
            contact_core = hull_box(left_core, right_core)
            push_region!(
                role = :atom_contact_core,
                region_kind = :direct_atom_contact_core,
                outer_box = contact_core,
                shell_index = 0,
                bond_axis = axis_symbol(axis),
            )

            grow_shared_molecular_shells!(contact_core, axis, left_atom, right_atom)

            return nothing
        end

        push_region!(
            role = :atom_local_core,
            region_kind = :direct_core,
            outer_box = left_core,
            atom_index = left_atom,
            shell_index = 0,
        )
        push_region!(
            role = :atom_local_core,
            region_kind = :direct_core,
            outer_box = right_core,
            atom_index = right_atom,
            shell_index = 0,
        )

        left_box = left_core
        right_box = right_core
        shell_index = 0

        while gap_between(left_box, right_box, axis) > 1 &&
              can_expand(left_box) &&
              can_expand(right_box)
            next_left = expand_box(left_box)
            next_right = expand_box(right_box)
            gap_between(next_left, next_right, axis) >= 0 || break

            shell_index += 1
            push_region!(
                role = :atom_local_shell,
                region_kind = :complete_shell,
                outer_box = next_left,
                inner_box = left_box,
                atom_index = left_atom,
                shell_index = shell_index,
            )
            push_region!(
                role = :atom_local_shell,
                region_kind = :complete_shell,
                outer_box = next_right,
                inner_box = right_box,
                atom_index = right_atom,
                shell_index = shell_index,
            )
            left_box = next_left
            right_box = next_right
        end

        central_gap = push_central_gap_regions!(left_box, right_box, axis)
        molecular_inner =
            isnothing(central_gap) ?
            hull_box(left_box, right_box) :
            hull_box(left_box, central_gap, right_box)

        grow_shared_molecular_shells!(molecular_inner, axis, left_atom, right_atom)

        return nothing
    end

    if length(nuclear_indices) == 1
        grow_single_atom!(1, only(nuclear_indices))
    else
        grow_diatomic!()
    end
    return regions
end
