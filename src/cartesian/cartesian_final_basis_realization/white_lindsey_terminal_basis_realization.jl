# The order of these 26 pieces fixes the column order of a White–Lindsey shell.
function _wl_shell_boxes(box, inner)
    all(r -> length(r) > 1, box) ||
        throw(ArgumentError("complete-shell outer box must be a filled CPB"))
    all(r -> length(r) > 1, inner) ||
        throw(ArgumentError("complete-shell inner box must be a filled CPB"))
    for a in 1:3
        length(box[a]) >= 3 ||
            throw(ArgumentError("complete-shell outer intervals must have length at least 3"))
        first(inner[a]) == first(box[a]) + 1 ||
            throw(ArgumentError("inner interval must remove exactly the low boundary point"))
        last(inner[a]) == last(box[a]) - 1 ||
            throw(ArgumentError("inner interval must remove exactly the high boundary point"))
    end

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
    sum(piece -> prod(length, piece), pieces) == prod(length, box) - prod(length, inner) ||
        throw(ArgumentError("complete-shell CPB strata do not cover the shell support count"))
    return pieces
end

function _wl_block_from_product(product, bundles)
    dims = _nested_axis_lengths(bundles)
    indices = Int.(product.support_indices)
    states = NTuple{3,Int}[_cartesian_unflat_index(index, dims) for index in indices]
    coefficients = Matrix{Float64}(product.coefficient_matrix[indices, :])
    return indices, states, coefficients
end

function _wl_boundary_stratum_block(piece, box, shape, bundles)
    dims = _nested_axis_lengths(bundles)
    retained = shape .- 2
    all(>(0), retained) || throw(ArgumentError("White-Lindsey source-mode inner counts must be positive"))
    axes = (:x, :y, :z)
    side(a) = _nested_doside_1d(_nested_axis_pgdg(bundles, axes[a]), piece[a], retained[a])
    endpoint(a) = first(piece[a]) == first(box[a]) ? :low : :high
    fixed = findall(==(1), length.(piece))
    if length(fixed) == 1
        a = only(fixed)
        b, c = findall(>(1), length.(piece))
        product = _nested_face_product(_terminal_face_kind(axes[a]), endpoint(a),
            side(b), side(c), only(piece[a]), dims)
        return _wl_block_from_product(product, bundles)
    elseif length(fixed) == 2
        b, c = fixed
        a = only(findall(>(1), length.(piece)))
        product = _nested_edge_product(axes[a], (endpoint(b), endpoint(c)), side(a),
            (only(piece[b]), only(piece[c])), dims)
        size(product.coefficient_matrix, 2) == retained[a] ||
            throw(ArgumentError("White-Lindsey shell edge counts are inconsistent"))
        return _wl_block_from_product(product, bundles)
    end
    state = only.(piece)
    return [_cartesian_flat_index(state..., dims)], [state], reshape([1.0], 1, 1)
end

function _wl_validate_coefficients(states, coefficients, overlaps, identity_atol)
    gram = transpose(coefficients) *
           _support_action(states, states, coefficients, overlaps)
    error = _matrix_identity_error(Symmetric((gram + transpose(gram)) ./ 2))
    error <= identity_atol ||
        throw(ArgumentError("White-Lindsey boundary block overlap is not identity"))
    return nothing
end

function _append_white_lindsey_shell!(blocks, key, box, inner, shape, bundles, overlaps, nextcol)
    firstcol = nextcol
    for (i, piece) in pairs(_wl_shell_boxes(box, inner))
        label = Symbol(key, "_white_lindsey_boundary_strata_stratum_unit_", i)
        indices, states, coefficients = _wl_boundary_stratum_block(piece, box, shape, bundles)
        _wl_validate_coefficients(states, coefficients, overlaps, 1e-8)
        nextcol = _push_block!(blocks, label, indices, states, coefficients, nextcol)
    end
    nextcol - firstcol == prod(shape) - prod(shape .- 2) ||
        throw(ArgumentError("White-Lindsey shell columns do not match the common outer shape"))
    return nextcol
end
