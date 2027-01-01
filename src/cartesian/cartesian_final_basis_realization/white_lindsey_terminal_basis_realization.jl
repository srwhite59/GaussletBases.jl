# The order of these 26 pieces fixes the column order of a White–Lindsey shell.
function _wl_shell_boxes(box, inner)
    all(a -> length(inner[a]) > 1 && first(inner[a]) == first(box[a]) + 1 && last(inner[a]) == last(box[a]) - 1, 1:3) ||
        throw(ArgumentError("a White–Lindsey shell is one layer of sites around a box with at least two sites on each edge"))
    pieces = NTuple{3,UnitRange{Int}}[]
    ends(a) = (first(box[a]), last(box[a]))
    for a in 1:3, x in ends(a)
        push!(pieces, Base.setindex(inner, x:x, a))
    end
    for (a, b) in ((1, 2), (1, 3), (2, 3)), x in ends(a), y in ends(b)
        edge = Base.setindex(inner, x:x, a)
        push!(pieces, Base.setindex(edge, y:y, b))
    end
    for x in ends(1), y in ends(2), z in ends(3)
        push!(pieces, (x:x, y:y, z:z))
    end
    return pieces
end

# The functions of a face, an edge or a corner: products of shape[a] − 2 functions along each axis a on which the piece has more than one site.
function _wl_piece(piece, shape, bundles)
    indices, states = _box_sites(piece, _nested_axis_lengths(bundles))
    return indices, states, kron(ntuple(a -> length(piece[a]) == 1 ? ones(1, 1) : _axis_functions(bundles, a, piece[a], shape[a] - 2), 3)...)
end

function _append_white_lindsey_shell!(blocks, key, box, inner, shape, bundles, overlaps, nextcol)
    firstcol = nextcol
    all(>(2), shape) || throw(ArgumentError("a White-Lindsey shell needs at least 3 functions along each edge"))
    for (i, piece) in pairs(_wl_shell_boxes(box, inner))
        label = Symbol(key, "_white_lindsey_boundary_strata_stratum_unit_", i)
        indices, states, coefficients = _wl_piece(piece, shape, bundles)
        _check_orthonormal(states, coefficients, overlaps, 1e-8, label)
        nextcol = _push_block!(blocks, label, indices, states, coefficients, nextcol)
    end
    nextcol - firstcol == prod(shape) - prod(shape .- 2) ||
        throw(ArgumentError("White-Lindsey shell columns do not match the common outer shape"))
    return nextcol
end
