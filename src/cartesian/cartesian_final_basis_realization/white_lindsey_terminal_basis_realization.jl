const ParentGaussletBases = Base.parentmodule(@__MODULE__)

function _wl_block_from_product(product, bundles)
    dims = _nested_axis_lengths(bundles)
    indices = Int.(product.support_indices)
    states = NTuple{3,Int}[_cartesian_unflat_index(index, dims) for index in indices]
    coefficients = Matrix{Float64}(product.coefficient_matrix[indices, :])
    return indices, states, coefficients
end

function _wl_boundary_stratum_block(cpb, shape, bundles)
    intervals = CartesianCPB.intervals(cpb)
    dims = _nested_axis_lengths(bundles)
    retained_counts = shape .- 2
    all(>(0), retained_counts) || throw(ArgumentError("White-Lindsey source-mode inner counts must be positive"))
    retained_count(axis) = retained_counts[_terminal_face_axis_index(axis)]
    side(axis) = ParentGaussletBases._nested_doside_1d(
        _nested_axis_pgdg(bundles, axis), intervals[_terminal_face_axis_index(axis)],
        retained_count(axis))
    stratum_kind = cpb.metadata.stratum_kind
    if stratum_kind === :facet_cpb
        fixed_axis = cpb.metadata.axis
        active_axes = _terminal_face_active_axes(fixed_axis)
        product = ParentGaussletBases._nested_face_product(
            _terminal_face_kind(fixed_axis), cpb.metadata.side,
            side(active_axes[1]), side(active_axes[2]),
            first(intervals[_terminal_face_axis_index(fixed_axis)]), dims)
        return _wl_block_from_product(product, bundles)
    elseif stratum_kind === :edge_cpb
        free_axis = cpb.metadata.free_axis
        fixed_axes = _terminal_face_active_axes(free_axis)
        meta_axes = cpb.metadata.fixed_axes
        meta_sides = cpb.metadata.sides
        fixed_sides = ntuple(
            i -> meta_sides[findfirst(==(fixed_axes[i]), meta_axes)],
            2,
        )
        fixed_indices =
            ntuple(i -> first(intervals[_terminal_face_axis_index(fixed_axes[i])]), 2)
        product = ParentGaussletBases._nested_edge_product(
            free_axis, fixed_sides, side(free_axis), fixed_indices, dims)
        return _wl_block_from_product(product, bundles)
    elseif stratum_kind === :corner_cpb
        indices = _nested_box_support_indices(intervals..., dims)
        states = [_cartesian_unflat_index(only(indices), dims)]
        return indices, states, reshape([1.0], 1, 1)
    end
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
    strata = CartesianCPB.complete_shell_boundary_strata(
        CartesianCPB.cpb(box), CartesianCPB.cpb(inner))
    firstcol = nextcol
    for (i, cpb) in enumerate(strata.all_strata)
        label = Symbol(key, "_white_lindsey_boundary_strata_stratum_unit_", i)
        indices, states, coefficients = _wl_boundary_stratum_block(cpb, shape, bundles)
        _wl_validate_coefficients(states, coefficients, overlaps, 1e-8)
        if cpb.metadata.stratum_kind === :edge_cpb
            axis = _terminal_face_axis_index(cpb.metadata.free_axis)
            size(coefficients, 2) == shape[axis] - 2 ||
                throw(ArgumentError("White-Lindsey shell edge counts are inconsistent"))
        end
        nextcol = _push_block!(blocks, label, indices, states, coefficients, nextcol)
    end
    nextcol - firstcol == prod(shape) - prod(shape .- 2) ||
        throw(ArgumentError("White-Lindsey shell columns do not match the common outer shape"))
    return nextcol
end
