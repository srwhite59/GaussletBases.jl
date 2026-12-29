"""
    _CartesianNestedDoSide1D

First local one-dimensional nested-face contraction primitive on the finalized
QW-PGDG fixed line.

The object records the contracted side basis for one interval:

- the source interval in the finalized 1D fixed basis
- local overlap / position / weight / center data
- the retained local side basis in interval coordinates
- the same basis embedded back into the full 1D fixed line
- the localized side centers and signed local weights
"""
const _CartesianCoefficientMap =
    Union{Matrix{Float64},SparseArrays.SparseMatrixCSC{Float64,Int}}

function _cartesian_coefficient_map_storage(
    value::AbstractMatrix{<:Real},
)::_CartesianCoefficientMap
    if value isa SparseArrays.SparseMatrixCSC{Float64,Int}
        return copy(value)
    elseif SparseArrays.issparse(value)
        rows, cols, values = SparseArrays.findnz(value)
        return SparseArrays.sparse(
            Vector{Int}(rows),
            Vector{Int}(cols),
            Float64.(values),
            size(value, 1),
            size(value, 2),
        )
    end
    return Matrix{Float64}(value)
end

function _nested_sparse_coefficient_map(
    row_indices::AbstractVector{<:Integer},
    col_indices::AbstractVector{<:Integer},
    values::AbstractVector{<:Real},
    nrows::Integer,
    ncols::Integer,
)::_CartesianCoefficientMap
    isempty(values) && return SparseArrays.spzeros(Float64, Int(nrows), Int(ncols))
    return SparseArrays.sparse(
        Int.(row_indices),
        Int.(col_indices),
        Float64.(values),
        Int(nrows),
        Int(ncols),
    )
end

function _nested_hcat_sparse_csc_maps(
    blocks::AbstractVector,
)::_CartesianCoefficientMap
    isempty(blocks) && return SparseArrays.spzeros(Float64, 0, 0)
    nrows = size(first(blocks), 1)
    all(size(block, 1) == nrows for block in blocks) || throw(
        ArgumentError("nested sparse coefficient-map concatenation requires a common parent row count"),
    )
    total_columns = sum(size(block, 2) for block in blocks)
    total_nnz = sum(SparseArrays.nnz(block) for block in blocks)
    colptr = Vector{Int}(undef, total_columns + 1)
    rowvals = Vector{Int}(undef, total_nnz)
    nzvals = Vector{Float64}(undef, total_nnz)
    colptr[1] = 1
    column_offset = 0
    nz_offset = 0
    for block in blocks
        block = block::SparseArrays.SparseMatrixCSC{Float64,Int}
        block_nnz = SparseArrays.nnz(block)
        if block_nnz > 0
            copyto!(rowvals, nz_offset + 1, SparseArrays.rowvals(block), 1, block_nnz)
            copyto!(nzvals, nz_offset + 1, SparseArrays.nonzeros(block), 1, block_nnz)
        end
        block_colptr = SparseArrays.getcolptr(block)
        for column in 1:size(block, 2)
            colptr[column_offset + column + 1] = nz_offset + block_colptr[column + 1]
        end
        column_offset += size(block, 2)
        nz_offset += block_nnz
    end
    return SparseArrays.SparseMatrixCSC{Float64,Int}(nrows, total_columns, colptr, rowvals, nzvals)
end

function _nested_hcat_coefficient_maps(
    blocks::AbstractVector{<:AbstractMatrix{<:Real}},
)::_CartesianCoefficientMap
    isempty(blocks) && return zeros(Float64, 0, 0)
    nrows = size(first(blocks), 1)
    all(size(block, 1) == nrows for block in blocks) || throw(
        ArgumentError("nested coefficient-map concatenation requires a common parent row count"),
    )
    if all(block -> !SparseArrays.issparse(block), blocks)
        return Matrix{Float64}(hcat(blocks...))
    end
    if all(block -> block isa SparseArrays.SparseMatrixCSC{Float64,Int}, blocks)
        return _nested_hcat_sparse_csc_maps(blocks)
    end

    row_indices = Int[]
    col_indices = Int[]
    values = Float64[]
    total_columns = 0
    for block in blocks
        if SparseArrays.issparse(block)
            rows, cols, nzvals = SparseArrays.findnz(block)
            append!(row_indices, Int.(rows))
            append!(col_indices, Int.(cols) .+ total_columns)
            append!(values, Float64.(nzvals))
        else
            for col in axes(block, 2), row in axes(block, 1)
                value = Float64(block[row, col])
                iszero(value) && continue
                push!(row_indices, row)
                push!(col_indices, col + total_columns)
                push!(values, value)
            end
        end
        total_columns += size(block, 2)
    end
    return _nested_sparse_coefficient_map(row_indices, col_indices, values, nrows, total_columns)
end

function _nested_support_coefficient_slice(
    coefficient_matrix::_CartesianCoefficientMap,
    support_indices::AbstractVector{Int},
)
    return coefficient_matrix[support_indices, :]
end

function _nested_support_coefficient_slice(
    coefficient_matrix::AbstractMatrix{<:Real},
    support_indices::AbstractVector{Int},
)::_CartesianCoefficientMap
    return Matrix{Float64}(coefficient_matrix[support_indices, :])
end

const _NESTED_SPARSE_SUPPORT_CHUNK_ROWS = 96

function _nested_support_reference_chunk_row_count(
    support_coefficients::SparseArrays.SparseMatrixCSC{Float64,Int},
    nsupport::Int,
    _nfixed::Int,
)
    return min(nsupport, _NESTED_SPARSE_SUPPORT_CHUNK_ROWS)
end

function _nested_support_reference_chunk_row_count(
    _support_coefficients::AbstractMatrix{<:Real},
    nsupport::Int,
    _nfixed::Int,
)
    return nsupport
end

function _nested_support_reference_workspaces(
    support_coefficients::SparseArrays.SparseMatrixCSC{Float64,Int},
    nsupport::Int,
    nfixed::Int,
)
    _nested_support_reference_chunk_row_count(support_coefficients, nsupport, nfixed)
    return Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, 0, 0)
end

function _nested_support_reference_workspaces(
    support_coefficients::AbstractMatrix{<:Real},
    nsupport::Int,
    nfixed::Int,
)
    _nested_support_reference_chunk_row_count(support_coefficients, nsupport, nfixed)
    return Matrix{Float64}(undef, nsupport, nsupport), Matrix{Float64}(undef, nfixed, nsupport)
end

struct _CartesianNestedDoSide1D
    interval::UnitRange{Int}
    retained_count::Int
    local_overlap::Matrix{Float64}
    local_position::Matrix{Float64}
    local_weights::Vector{Float64}
    local_centers::Vector{Float64}
    local_coefficients::Matrix{Float64}
    coefficient_matrix::_CartesianCoefficientMap
    localized_centers::Vector{Float64}
    localized_weights::Vector{Float64}
end

abstract type _AbstractCartesianNestedShellLayer3D end

"""
    _CartesianNestedShellPacket3D

First shell-level transformed operator packet carried by the narrow nested
Cartesian face construction.

The packet stores the shell-basis transforms of the currently most important
fixed-block ingredients:

- overlap
- kinetic
- Cartesian position operators
- Cartesian second-moment operators
- contracted integral weights for the nested IDA transfer
- retained Gaussian-factor and pair-factor sums
"""
struct _CartesianNestedShellPacket3D
    overlap::Matrix{Float64}
    kinetic::Matrix{Float64}
    position_x::Matrix{Float64}
    position_y::Matrix{Float64}
    position_z::Matrix{Float64}
    x2_x::Matrix{Float64}
    x2_y::Matrix{Float64}
    x2_z::Matrix{Float64}
    weights::Vector{Float64}
    gaussian_sum::Union{Nothing,Matrix{Float64}}
    pair_sum::Union{Nothing,Matrix{Float64}}
end

"""
    _CartesianNestedFace3D

Uniform shell-face object for the first generalized shell-packet interface.

Each face stores:

- the face kind `:xy`, `:xz`, or `:yz`
- the fixed axis and whether it is the low or high face
- the two tangential `doside` contractions
- the full parent-space coefficient matrix for that face piece
- the parent-space support rows for the face interior
"""
struct _CartesianNestedFace3D
    face_kind::Symbol
    fixed_axis::Symbol
    fixed_side::Symbol
    fixed_index::Int
    side_first::_CartesianNestedDoSide1D
    side_second::_CartesianNestedDoSide1D
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
end

"""
    _CartesianNestedShell3D

First generalized shell-packet interface built from a uniform collection of
shell faces.

The object is intended to look like a plausible future consumer input for the
existing Cartesian/QW-PGDG assembly style: one shell-level fixed basis plus one
transformed shell-level packet carrying the same operator ingredients as the
current fixed block.
"""
struct _CartesianNestedShell3D <: _AbstractCartesianNestedShellLayer3D
    faces::Vector{_CartesianNestedFace3D}
    face_column_ranges::Vector{UnitRange{Int}}
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
    support_states::Vector{NTuple{3,Int}}
    packet::_CartesianNestedShellPacket3D
end

"""
    _CartesianNestedEdge3D

First codimension-2 shell-edge primitive for the complete shell-layer
decomposition.

Each edge stores:

- the free axis along the edge
- the two fixed axes and whether they are on the low or high boundary
- one one-dimensional `doside` contraction on the free interval
- the parent-space coefficient matrix for that edge piece
- the parent-space support rows for the open edge
"""
struct _CartesianNestedEdge3D
    free_axis::Symbol
    fixed_axes::NTuple{2,Symbol}
    fixed_sides::NTuple{2,Symbol}
    fixed_indices::NTuple{2,Int}
    side::_CartesianNestedDoSide1D
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
end

"""
    _CartesianNestedCorner3D

First codimension-3 shell-corner primitive for the complete shell-layer
decomposition.

The first pass keeps corners as direct retained pieces.
"""
struct _CartesianNestedCorner3D
    fixed_sides::NTuple{3,Symbol}
    fixed_indices::NTuple{3,Int}
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
end

"""
    _CartesianNestedShellLayerProvenance3D

Glass-box provenance for one complete shell layer.

`source_box` is the outer box being peeled, while `next_inner_box` is the
remaining inner box after that shell is removed. `source_point_count` records
the annulus point count peeled by the shell, not the full outer-box volume.
"""
struct _CartesianNestedShellLayerProvenance3D
    source_box::NTuple{3,UnitRange{Int}}
    next_inner_box::NTuple{3,UnitRange{Int}}
    source_point_count::Int
    retained_fixed_count::Int
end

function Base.:(==)(
    left::_CartesianNestedShellLayerProvenance3D,
    right::_CartesianNestedShellLayerProvenance3D,
)
    return (
        left.source_box == right.source_box &&
        left.next_inner_box == right.next_inner_box &&
        left.source_point_count == right.source_point_count &&
        left.retained_fixed_count == right.retained_fixed_count
    )
end

"""
    _CartesianNestedCompleteShell3D

First complete nonrecursive shell-layer object.

This augments the earlier face-only shell language with explicit edge and
corner pieces so the shell annulus is partitioned without leftovers.
"""
struct _CartesianNestedCompleteShell3D <: _AbstractCartesianNestedShellLayer3D
    faces::Vector{_CartesianNestedFace3D}
    face_column_ranges::Vector{UnitRange{Int}}
    edges::Vector{_CartesianNestedEdge3D}
    edge_column_ranges::Vector{UnitRange{Int}}
    corners::Vector{_CartesianNestedCorner3D}
    corner_column_ranges::Vector{UnitRange{Int}}
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
    support_states::Vector{NTuple{3,Int}}
    packet::_CartesianNestedShellPacket3D
    provenance::_CartesianNestedShellLayerProvenance3D
end

"""
    _CartesianNestedShellSequence3D

First nonrecursive multi-shell fixed-space source in the same fixed-block
language as the existing shell-plus-core adapter path.

The object keeps one retained interior core block and an ordered list of shell
layers, together with one combined coefficient matrix and one propagated packet
that downstream fixed-block consumers can read without any new consumer logic.
"""
struct _CartesianNestedShellSequence3D{S<:_AbstractCartesianNestedShellLayer3D}
    core_indices::Vector{Int}
    core_states::Vector{NTuple{3,Int}}
    core_column_range::UnitRange{Int}
    shell_layers::Vector{S}
    layer_column_ranges::Vector{UnitRange{Int}}
    working_box::NTuple{3,UnitRange{Int}}
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
    support_states::Union{Nothing,Vector{NTuple{3,Int}}}
    packet::Union{Nothing,_CartesianNestedShellPacket3D}
end

"""
    _NestedFixedBlock3D

Adapter object exposing one generalized nested shell packet in the same
fixed-block language that a downstream Cartesian/QW-PGDG consumer can read.

The object keeps:

- the parent mapped basis used to define the raw fixed-to-Gaussian blocks
- the shell-level contraction map
- the propagated fixed-fixed packet on the nested shell basis
- the integrals of the functions, `weights`
- the matrix of 1/r around the origin, `gaussian_sum`, and the interaction, `pair_sum`, which is already divided by `weights`
- simple shell-center metadata for nearest/GGT diagnostics
"""
struct _NestedFixedBlock3D{B,S}
    parent_basis::B
    shell::S
    gausslet_backend::Symbol
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
    overlap::Matrix{Float64}
    kinetic::Matrix{Float64}
    position_x::Matrix{Float64}
    position_y::Matrix{Float64}
    position_z::Matrix{Float64}
    x2_x::Matrix{Float64}
    x2_y::Matrix{Float64}
    x2_z::Matrix{Float64}
    weights::Vector{Float64}
    gaussian_sum::Union{Nothing,Matrix{Float64}}
    pair_sum::Union{Nothing,Matrix{Float64}}
    fixed_centers::Matrix{Float64}
    factorized_cartesian_parent_basis::Base.RefValue{Any}
    staged_by_center_sidecar::Base.RefValue{Any}
end

function _NestedFixedBlock3D(
    parent_basis,
    shell,
    coefficient_matrix,
    support_indices,
    overlap,
    kinetic,
    position_x,
    position_y,
    position_z,
    x2_x,
    x2_y,
    x2_z,
    weights,
    gaussian_sum,
    pair_sum,
    fixed_centers,
    factorized_cartesian_parent_basis,
    staged_by_center_sidecar,
)
    return _NestedFixedBlock3D(
        parent_basis,
        shell,
        :unknown,
        coefficient_matrix,
        support_indices,
        overlap,
        kinetic,
        position_x,
        position_y,
        position_z,
        x2_x,
        x2_y,
        x2_z,
        weights,
        gaussian_sum,
        pair_sum,
        fixed_centers,
        factorized_cartesian_parent_basis,
        staged_by_center_sidecar,
    )
end

struct _CartesianNestedProductStagedAxis3D
    kind::Symbol
    fixed_index::Union{Nothing,Int}
    interval::Union{Nothing,UnitRange{Int}}
    coefficient_matrix::_CartesianCoefficientMap
end

struct _CartesianNestedProductStagedByCenterUnit3D
    role::Symbol
    kind::Symbol
    column_range::UnitRange{Int}
    support_indices::Vector{Int}
    support_states::Vector{NTuple{3,Int}}
    coefficient_matrix::_CartesianCoefficientMap
    axes::NTuple{3,_CartesianNestedProductStagedAxis3D}
    axis_function_indices::Vector{NTuple{3,Int}}
    provenance::Any
    diagnostics::Any
end

struct _CartesianNestedProductStagedByCenterSidecar3D
    dims::NTuple{3,Int}
    units::Vector{_CartesianNestedProductStagedByCenterUnit3D}
    provenance::Any
    diagnostics::Any
end

function _nested_factorized_basis_cache()
    return Base.RefValue{Any}(nothing)
end

function _nested_factorized_basis_cache(
    factorized_basis,
)
    return Base.RefValue{Any}(factorized_basis)
end

function _nested_staged_by_center_sidecar_cache()
    return Base.RefValue{Any}(nothing)
end

function _nested_staged_by_center_sidecar_cache(sidecar)
    return Base.RefValue{Any}(sidecar)
end

function _nested_product_staged_fixed_axis(index::Integer)
    return _CartesianNestedProductStagedAxis3D(
        :fixed,
        Int(index),
        nothing,
        Matrix{Float64}(I, 1, 1),
    )
end

function _nested_product_staged_active_axis(
    interval::UnitRange{Int},
    coefficients::AbstractMatrix{<:Real},
)
    return _CartesianNestedProductStagedAxis3D(
        :active,
        nothing,
        interval,
        _cartesian_coefficient_map_storage(coefficients),
    )
end

function _nested_product_axis_function_indices(
    fixed_axis::Int,
    first_axis::Int,
    first_count::Int,
    second_axis::Int,
    second_count::Int,
)
    length(unique((fixed_axis, first_axis, second_axis))) == 3 || throw(
        ArgumentError("product staged by-center sidecar requires one fixed axis and two distinct active axes"),
    )
    indices = NTuple{3,Int}[]
    sizehint!(indices, first_count * second_count)
    for first_index in 1:first_count, second_index in 1:second_count
        axis_indices = ntuple(axis -> begin
            axis == fixed_axis && return 1
            axis == first_axis && return first_index
            axis == second_axis && return second_index
            throw(ArgumentError("inconsistent product staged by-center axis metadata"))
        end, 3)
        push!(indices, axis_indices)
    end
    return indices
end

function _nested_product_staged_unit_from_owned_unit(
    unit;
    column_range::UnitRange{Int},
    dims::NTuple{3,Int},
)
    metadata = unit.metadata
    metadata.coefficient_contract == :product_doside || throw(
        ArgumentError("product staged by-center unit requires product_doside owned-unit metadata"),
    )
    fixed_axis = Int(metadata.fixed_axis)
    first_axis = Int(metadata.first_axis)
    second_axis = Int(metadata.second_axis)
    first_coefficients = _cartesian_coefficient_map_storage(metadata.first_coefficients)
    second_coefficients = _cartesian_coefficient_map_storage(metadata.second_coefficients)
    first_count = size(first_coefficients, 2)
    second_count = size(second_coefficients, 2)
    length(column_range) == first_count * second_count || throw(
        ArgumentError("product staged by-center unit column range does not match active-axis retained counts"),
    )
    axes = ntuple(axis -> begin
        axis == fixed_axis && return _nested_product_staged_fixed_axis(metadata.fixed_index)
        axis == first_axis && return _nested_product_staged_active_axis(
            metadata.first_interval,
            first_coefficients,
        )
        axis == second_axis && return _nested_product_staged_active_axis(
            metadata.second_interval,
            second_coefficients,
        )
        throw(ArgumentError("inconsistent product staged by-center unit axes"))
    end, 3)
    support_states = [_cartesian_unflat_index(index, dims) for index in unit.support_indices]
    diagnostics = (
        support_count = length(unit.support_indices),
        retained_count = length(column_range),
        fixed_axis = fixed_axis,
        fixed_index = Int(metadata.fixed_index),
        active_axes = (first_axis, second_axis),
        active_retained_counts = (first_count, second_count),
    )
    return _CartesianNestedProductStagedByCenterUnit3D(
        unit.role,
        :product_doside,
        column_range,
        copy(unit.support_indices),
        support_states,
        _cartesian_coefficient_map_storage(unit.coefficient_matrix),
        axes,
        _nested_product_axis_function_indices(
            fixed_axis,
            first_axis,
            first_count,
            second_axis,
            second_count,
        ),
        metadata,
        diagnostics,
    )
end

function _nested_product_staged_generic_unit(
    role::Symbol,
    coefficient_block::AbstractMatrix{<:Real},
    column_range::UnitRange{Int},
    dims::NTuple{3,Int};
    atol::Real = 1.0e-14,
    provenance = (;),
)
    local_rows = _nested_nonzero_coefficient_rows(coefficient_block; atol)
    isempty(local_rows) && throw(
        ArgumentError("product staged by-center generic unit $role has no parent support"),
    )
    support_indices = Int.(local_rows)
    support_states = [_cartesian_unflat_index(index, dims) for index in support_indices]
    support_coefficients = _cartesian_coefficient_map_storage(coefficient_block[local_rows, :])
    axes = ntuple(_axis -> _nested_product_staged_fixed_axis(1), 3)
    axis_indices = fill((1, 1, 1), length(column_range))
    diagnostics = (
        support_count = length(support_indices),
        retained_count = length(column_range),
    )
    return _CartesianNestedProductStagedByCenterUnit3D(
        role,
        :support_dense,
        column_range,
        support_indices,
        support_states,
        support_coefficients,
        axes,
        axis_indices,
        provenance,
        diagnostics,
    )
end

function _nested_product_staged_sidecar_from_sequence(
    parent_basis,
    shell::_CartesianNestedShellSequence3D,
    coefficient_matrix::AbstractMatrix{<:Real};
    atol::Real = 1.0e-14,
)
    dims = _nested_parent_axis_counts(parent_basis)
    units = _CartesianNestedProductStagedByCenterUnit3D[]
    product_count = 0
    generic_count = 0

    core_block = coefficient_matrix[:, shell.core_column_range]
    push!(
        units,
        _nested_product_staged_generic_unit(
            :core,
            core_block,
            shell.core_column_range,
            dims;
            atol,
            provenance = (; source = :sequence_core),
        ),
    )
    generic_count += 1

    for (layer, layer_range) in zip(shell.shell_layers, shell.layer_column_ranges)
        if hasproperty(layer, :owned_units) &&
           hasproperty(layer, :unit_column_ranges) &&
           getproperty(layer, :owned_units).coefficient_contract == :product_doside
            layer_first = first(layer_range)
            for (owned_unit, unit_range) in zip(
                getproperty(layer, :owned_units).units,
                getproperty(layer, :unit_column_ranges),
            )
                global_range = (layer_first + first(unit_range) - 1):(layer_first + last(unit_range) - 1)
                push!(
                    units,
                    _nested_product_staged_unit_from_owned_unit(
                        owned_unit;
                        column_range = global_range,
                        dims,
                    ),
                )
                product_count += 1
            end
        else
            layer_block = coefficient_matrix[:, layer_range]
            push!(
                units,
                _nested_product_staged_generic_unit(
                    Symbol(:layer_, length(units)),
                    layer_block,
                    layer_range,
                    dims;
                    atol,
                    provenance = (; source = :sequence_layer, layer_type = nameof(typeof(layer))),
                ),
            )
            generic_count += 1
        end
    end

    product_count == 0 && return nothing
    covered_columns = sort!(reduce(vcat, (collect(unit.column_range) for unit in units)))
    ncolumns = size(coefficient_matrix, 2)
    covered_columns == collect(1:ncolumns) || throw(
        ArgumentError("product staged by-center sidecar units must cover every final representative exactly once"),
    )
    support_counts = Int[unit.diagnostics.support_count for unit in units]
    diagnostics = (
        parent_dimension = prod(dims),
        final_dimension = ncolumns,
        unit_count = length(units),
        product_unit_count = product_count,
        generic_unit_count = generic_count,
        support_counts = support_counts,
        max_support_count = maximum(support_counts),
    )
    return _CartesianNestedProductStagedByCenterSidecar3D(
        dims,
        units,
        (; source = :nested_shell_sequence, support_contract = :product_owned_units),
        diagnostics,
    )
end

function _nested_product_staged_by_center_sidecar_cache(
    parent_basis,
    shell,
    coefficient_matrix::AbstractMatrix{<:Real},
)
    sidecar = shell isa _CartesianNestedShellSequence3D ?
        _nested_product_staged_sidecar_from_sequence(parent_basis, shell, coefficient_matrix) :
        nothing
    return _nested_staged_by_center_sidecar_cache(sidecar)
end

function _nested_factorized_basis_optional_failure(err)
    err isa ArgumentError || return false
    message = sprint(showerror, err)
    return occursin("nested factorized-basis extraction failed to reconstruct", message)
end

function _nested_box_point_count(
    box::NTuple{3,UnitRange{Int}},
)
    return length(box[1]) * length(box[2]) * length(box[3])
end

function _nested_box_dimension_string(
    box::NTuple{3,UnitRange{Int}},
)
    return string(length(box[1]), "x", length(box[2]), "x", length(box[3]))
end

function _nested_complete_shell_provenance(
    x_interval::UnitRange{Int},
    y_interval::UnitRange{Int},
    z_interval::UnitRange{Int},
    x_fixed::Tuple{Int,Int},
    y_fixed::Tuple{Int,Int},
    z_fixed::Tuple{Int,Int},
    retained_fixed_count::Integer,
)
    source_box = (
        x_fixed[1]:x_fixed[2],
        y_fixed[1]:y_fixed[2],
        z_fixed[1]:z_fixed[2],
    )
    next_inner_box = (x_interval, y_interval, z_interval)
    source_point_count = _nested_box_point_count(source_box) - _nested_box_point_count(next_inner_box)
    return _CartesianNestedShellLayerProvenance3D(
        source_box,
        next_inner_box,
        source_point_count,
        Int(retained_fixed_count),
    )
end

"""
    _CartesianNestedAxisBundles3D

Narrow mixed-axis parent bundle container for the first bond-aligned diatomic
nested fixed-block route.

The atomic shell language already assumes localized 1D PGDG data on each axis.
This object lifts that assumption to three explicit axes so the shell language
can be reused on a rectangular parent box with unequal axis lengths.
"""
struct _CartesianNestedAxisBundles3D{BX,BY,BZ}
    bundle_x::BX
    bundle_y::BY
    bundle_z::BZ
end

struct CartesianNestedCompleteShellRetentionContract
    nside::Int
    retain_xy::NTuple{2,Int}
    retain_xz::NTuple{2,Int}
    retain_yz::NTuple{2,Int}
    retain_x_edge::Int
    retain_y_edge::Int
    retain_z_edge::Int
    face_retained_count::Int
    edge_retained_count::Int
    corner_retained_count::Int
    shell_increment::Int
    matches_nside_default::Bool
end

struct CartesianNestedSequenceContractAudit
    parent_dims::NTuple{3,Int}
    working_box::NTuple{3,UnitRange{Int}}
    full_parent_working_box::Bool
    support_count::Int
    expected_support_count::Int
    missing_row_count::Int
    ownership_group_count_min::Int
    ownership_group_count_max::Int
    ownership_unowned_row_count::Int
    ownership_multi_owned_row_count::Int
end


"""
    TimedNestedFixedBlockBuild(fixed_block, timings::TimeG.TimingReport)

Compatibility carrier retained from v0.2.0 for a fixed block and its timing
report. This is not a new construction interface or an active builder result.
"""
struct TimedNestedFixedBlockBuild{F}
    fixed_block::F
    timings::TimeG.TimingReport
end

struct _CartesianNestedSupportAxes3D
    x::Vector{Int}
    y::Vector{Int}
    z::Vector{Int}
end

struct _CartesianNestedFactorizedBasis3D
    dims::NTuple{3,Int}
    x_functions::Matrix{Float64}
    y_functions::Matrix{Float64}
    z_functions::Matrix{Float64}
    basis_triplets::Vector{NTuple{3,Int}}
    basis_amplitudes::Vector{Float64}
    reconstruction_max_error::Float64
end

struct _CartesianNestedFactorizedAxisBaseTables
    overlap::Matrix{Float64}
    kinetic::Matrix{Float64}
    position::Matrix{Float64}
    x2::Matrix{Float64}
end

function Base.show(io::IO, side::_CartesianNestedDoSide1D)
    print(
        io,
        "_CartesianNestedDoSide1D(interval=",
        side.interval,
        ", retained=",
        side.retained_count,
        ")",
    )
end

function Base.show(io::IO, face::_CartesianNestedFace3D)
    print(
        io,
        "_CartesianNestedFace3D(",
        face.face_kind,
        ", ",
        face.fixed_side,
        ", ncols=",
        size(face.coefficient_matrix, 2),
        ")",
    )
end

function Base.show(io::IO, shell::_CartesianNestedShell3D)
    print(
        io,
        "_CartesianNestedShell3D(nfaces=",
        length(shell.faces),
        ", nshell=",
        size(shell.coefficient_matrix, 2),
        ", nsupport=",
        length(shell.support_indices),
        ")",
    )
end

function Base.show(io::IO, edge::_CartesianNestedEdge3D)
    print(
        io,
        "_CartesianNestedEdge3D(",
        edge.free_axis,
        ", ",
        edge.fixed_sides,
        ", ncols=",
        size(edge.coefficient_matrix, 2),
        ")",
    )
end

function Base.show(io::IO, corner::_CartesianNestedCorner3D)
    print(
        io,
        "_CartesianNestedCorner3D(indices=",
        corner.fixed_indices,
        ")",
    )
end

function Base.show(io::IO, shell::_CartesianNestedCompleteShell3D)
    print(
        io,
        "_CartesianNestedCompleteShell3D(nfaces=",
        length(shell.faces),
        ", nedges=",
        length(shell.edges),
        ", ncorners=",
        length(shell.corners),
        ", source_box=",
        _nested_box_dimension_string(shell.provenance.source_box),
        ", source_points=",
        shell.provenance.source_point_count,
        ", retained_fixed_count=",
        shell.provenance.retained_fixed_count,
        ", next_inner_box=",
        _nested_box_dimension_string(shell.provenance.next_inner_box),
        ")",
    )
end

function Base.show(io::IO, shell::_CartesianNestedShellSequence3D)
    print(
        io,
        "_CartesianNestedShellSequence3D(ncore=",
        length(shell.core_indices),
        ", nlayers=",
        length(shell.shell_layers),
        ", nshell=",
        size(shell.coefficient_matrix, 2),
        ")",
    )
end

function Base.show(io::IO, fixed_block::_NestedFixedBlock3D)
    print(
        io,
        "_NestedFixedBlock3D(nfixed=",
        size(fixed_block.overlap, 1),
        ", nsupport=",
        length(fixed_block.support_indices),
        ", backend=:",
        fixed_block.gausslet_backend,
        ")",
    )
end

function Base.show(io::IO, bundles::_CartesianNestedAxisBundles3D)
    dims = _nested_axis_lengths(bundles)
    print(
        io,
        "_CartesianNestedAxisBundles3D(nx=",
        dims[1],
        ", ny=",
        dims[2],
        ", nz=",
        dims[3],
        ")",
    )
end

function _nested_axis_bundle(
    bundles::_CartesianNestedAxisBundles3D,
    axis::Symbol,
)
    axis == :x && return bundles.bundle_x
    axis == :y && return bundles.bundle_y
    axis == :z && return bundles.bundle_z
    throw(ArgumentError("nested axis bundle lookup requires axis :x, :y, or :z"))
end

function _nested_axis_pgdg(
    bundles::_CartesianNestedAxisBundles3D,
    axis::Symbol,
)
    return _nested_axis_bundle(bundles, axis).pgdg_intermediate
end

function _nested_axis_lengths(bundles::_CartesianNestedAxisBundles3D)
    return (
        size(_nested_axis_pgdg(bundles, :x).overlap, 1),
        size(_nested_axis_pgdg(bundles, :y).overlap, 1),
        size(_nested_axis_pgdg(bundles, :z).overlap, 1),
    )
end

function _nested_metric_norm(
    vector::AbstractVector{<:Real},
    overlap::AbstractMatrix{<:Real},
)
    value = Float64(dot(vector, overlap * vector))
    return sqrt(abs(value))
end

function _nested_metric_normalize(
    vector::AbstractVector{<:Real},
    overlap::AbstractMatrix{<:Real};
    tol::Float64 = 1.0e-12,
)
    norm_value = _nested_metric_norm(vector, overlap)
    norm_value > tol || throw(ArgumentError("nested doside construction encountered a near-null local direction"))
    return Float64.(vector) ./ norm_value
end

function _nested_metric_orthogonalize(
    vector::AbstractVector{<:Real},
    basis::AbstractMatrix{<:Real},
    overlap::AbstractMatrix{<:Real},
)
    size(basis, 2) == 0 && return Float64.(vector)
    projected = Float64.(vector) .- Matrix{Float64}(basis) * vec(transpose(basis) * (overlap * vector))
    projected .-= Matrix{Float64}(basis) * vec(transpose(basis) * (overlap * projected))
    return projected
end

function _nested_standard_basis_direction(
    overlap::AbstractMatrix{<:Real},
    basis::AbstractMatrix{<:Real},
)
    nlocal = size(overlap, 1)
    for index in 1:nlocal
        candidate = zeros(Float64, nlocal)
        candidate[index] = 1.0
        candidate = _nested_metric_orthogonalize(candidate, basis, overlap)
        _nested_metric_norm(candidate, overlap) > 1.0e-12 && return candidate
    end
    throw(ArgumentError("nested doside construction could not find an additional independent local direction"))
end

function _nested_ordinary_retained_span(
    local_weights::AbstractVector{<:Real},
    local_centers::AbstractVector{<:Real},
    local_position::AbstractMatrix{<:Real},
    local_overlap::AbstractMatrix{<:Real},
    retained_count::Int,
)
    nlocal = length(local_weights)
    retained_count >= 1 || throw(ArgumentError("nested doside construction requires retained_count >= 1"))
    retained_count <= nlocal || throw(ArgumentError("nested doside retained_count must not exceed the interval size"))

    start_vector = Float64.(local_weights)
    if _nested_metric_norm(start_vector, local_overlap) <= 1.0e-12
        start_vector = sqrt.(abs.(Float64.(local_weights)))
    end
    if _nested_metric_norm(start_vector, local_overlap) <= 1.0e-12
        start_vector .= 1.0
    end

    raw_basis = zeros(Float64, nlocal, retained_count)
    raw_basis[:, 1] .= _nested_metric_normalize(start_vector, local_overlap)

    for column in 2:retained_count
        previous = view(raw_basis, :, column - 1)
        candidate = Float64.(local_position * previous)
        candidate = _nested_metric_orthogonalize(candidate, view(raw_basis, :, 1:(column - 1)), local_overlap)
        if _nested_metric_norm(candidate, local_overlap) <= 1.0e-12
            power_direction = (Float64.(local_centers) .^ (column - 1)) .* start_vector
            candidate = _nested_metric_orthogonalize(power_direction, view(raw_basis, :, 1:(column - 1)), local_overlap)
        end
        if _nested_metric_norm(candidate, local_overlap) <= 1.0e-12
            candidate = _nested_standard_basis_direction(local_overlap, view(raw_basis, :, 1:(column - 1)))
        end
        raw_basis[:, column] .= _nested_metric_normalize(candidate, local_overlap)
    end
    return raw_basis
end

function _nested_interval_data(
    pgdg::_MappedOrdinaryPGDGIntermediate1D,
    interval::UnitRange{Int},
)
    n1d = size(pgdg.overlap, 1)
    first(interval) >= 1 || throw(ArgumentError("nested doside interval must start inside the finalized fixed line"))
    last(interval) <= n1d || throw(ArgumentError("nested doside interval must end inside the finalized fixed line"))
    local_overlap = Matrix{Float64}(pgdg.overlap[interval, interval])
    local_position = Matrix{Float64}(pgdg.position[interval, interval])
    local_weights = Float64[pgdg.weights[index] for index in interval]
    local_centers = Float64[pgdg.centers[index] for index in interval]
    return (
        overlap = local_overlap,
        position = local_position,
        weights = local_weights,
        centers = local_centers,
        n1d = n1d,
    )
end

function _nested_zero_symmetry_error(values::AbstractVector{<:Real})
    isempty(values) && return 0.0
    errors = Float64[
        abs(Float64(values[index]) + Float64(values[end - index + 1])) for
        index in 1:length(values)
    ]
    return maximum(errors)
end

function _nested_is_symmetric_about_zero(
    values::AbstractVector{<:Real};
    tol::Float64 = 1.0e-8,
)
    error = _nested_zero_symmetry_error(values)
    return error <= tol, error
end

# An even number of functions on an interval centered at a nucleus has none at the nucleus.
function _nested_check_doside_count(
    local_centers::AbstractVector{<:Real},
    retained_count::Int;
    enforce_symmetric_odd::Bool = true,
)
    retained_count >= 1 || throw(
        ArgumentError("nested doside retained local count must be at least 1"),
    )
    enforce_symmetric_odd && iseven(retained_count) && first(_nested_is_symmetric_about_zero(local_centers)) &&
        throw(ArgumentError("this older nested basis needs an odd number of functions on an interval centered at 0, " *
            "but $(retained_count) were asked for"))
    return nothing
end

function _embed_local_side_coefficients(
    local_coefficients::AbstractMatrix{<:Real},
    interval::UnitRange{Int},
    n1d::Int,
)
    row_indices = Int[]
    col_indices = Int[]
    values = Float64[]
    for col in axes(local_coefficients, 2), (local_row, full_row) in enumerate(interval)
        value = Float64(local_coefficients[local_row, col])
        iszero(value) && continue
        push!(row_indices, full_row)
        push!(col_indices, col)
        push!(values, value)
    end
    return _nested_sparse_coefficient_map(
        row_indices,
        col_indices,
        values,
        n1d,
        size(local_coefficients, 2),
    )
end

# Alg Nested-Face step 3: Build a local 1D doside contraction on one interval.
# Intervals symmetric about zero need an odd number of functions.
# See docs/src/algorithms/cartesian_nested_face_construction.md.
function _nested_doside_1d(
    pgdg::_MappedOrdinaryPGDGIntermediate1D,
    interval::UnitRange{Int},
    retained_count::Int,
    ;
    enforce_symmetric_odd::Bool = true,
)
    interval_data = _nested_interval_data(pgdg, interval)
    _nested_check_doside_count(interval_data.centers, retained_count; enforce_symmetric_odd)
    raw_basis = _nested_ordinary_retained_span(
        interval_data.weights,
        interval_data.centers,
        interval_data.position,
        interval_data.overlap,
        retained_count,
    )
    overlap_seed = Matrix{Float64}(transpose(raw_basis) * interval_data.overlap * raw_basis)
    position_seed = Matrix{Float64}(transpose(raw_basis) * interval_data.position * raw_basis)
    sign_vector = vec(transpose(raw_basis) * interval_data.weights)
    transform, localized_centers = _cleanup_comx_transform(overlap_seed, position_seed, sign_vector)
    local_coefficients = Matrix{Float64}(raw_basis * transform)
    localized_weights = vec(transpose(interval_data.weights) * local_coefficients)
    coefficient_matrix = _embed_local_side_coefficients(local_coefficients, interval, interval_data.n1d)
    return _CartesianNestedDoSide1D(
        interval,
        retained_count,
        interval_data.overlap,
        interval_data.position,
        interval_data.weights,
        interval_data.centers,
        local_coefficients,
        coefficient_matrix,
        localized_centers,
        localized_weights,
    )
end

function _nested_doside_1d(
    bundle::_MappedOrdinaryGausslet1DBundle,
    interval::UnitRange{Int},
    retained_count::Int,
    ;
    enforce_symmetric_odd::Bool = true,
)
    return _nested_doside_1d(
        bundle.pgdg_intermediate,
        interval,
        retained_count;
        enforce_symmetric_odd = enforce_symmetric_odd,
    )
end

function _cartesian_source_box_axis_transform(
    pgdg::_MappedOrdinaryPGDGIntermediate1D,
    interval::UnitRange{Int},
    source_mode_dim::Int;
    axis::Union{Nothing,Symbol} = nothing,
    enforce_symmetric_odd::Bool = false,
)
    side = _nested_doside_1d(
        pgdg,
        interval,
        source_mode_dim;
        enforce_symmetric_odd = enforce_symmetric_odd,
    )
    coefficient_overlap_error = norm(
        transpose(side.coefficient_matrix) * pgdg.overlap * side.coefficient_matrix -
        Matrix{Float64}(I, source_mode_dim, source_mode_dim),
        Inf,
    )
    return (
        object_kind = :cartesian_source_box_axis_transform_1d,
        axis = axis,
        interval = side.interval,
        source_mode_dim = source_mode_dim,
        source_dim = source_mode_dim,
        side = side,
        local_coefficients = side.local_coefficients,
        coefficient_matrix = side.coefficient_matrix,
        localized_centers = side.localized_centers,
        localized_weights = side.localized_weights,
        integration_contract = :pgdg_exact,
        integration_contract_label = "pgdg-exact",
        diagnostics = (
            source = :cartesian_source_box_axis_transform,
            pgdg_backend = pgdg.backend,
            pgdg_basis_interpretation = :gaussian_proxy_basis,
            integration_contract = :pgdg_exact,
            integration_contract_label = "pgdg-exact",
            source_mode_dims_are_total_lengths = true,
            enforce_symmetric_odd = enforce_symmetric_odd,
            coefficient_overlap_error = coefficient_overlap_error,
            exact_with_respect_to_pgdg_proxy_basis = true,
            numerical_reference_fallback = pgdg.backend == :numerical_reference,
            public_api = false,
        ),
    )
end

function _cartesian_source_box_axis_transform_plan(
    bundles::_CartesianNestedAxisBundles3D,
    source_box::NTuple{3,UnitRange{Int}},
    source_mode_dims::NTuple{3,Int};
    enforce_symmetric_odd::Bool = false,
)
    axis_symbols = (:x, :y, :z)
    axes = ntuple(axis -> begin
        _cartesian_source_box_axis_transform(
            _nested_axis_pgdg(bundles, axis_symbols[axis]),
            source_box[axis],
            source_mode_dims[axis];
            axis = axis_symbols[axis],
            enforce_symmetric_odd = enforce_symmetric_odd,
        )
    end, 3)
    source_mode_dims_resolved =
        ntuple(axis -> axes[axis].source_mode_dim, 3)
    return (
        object_kind = :cartesian_source_box_axis_transform_plan_3d,
        source_box = source_box,
        source_mode_dims_requested = source_mode_dims,
        source_mode_dims = source_mode_dims_resolved,
        source_mode_count = prod(source_mode_dims_resolved),
        axes = axes,
        diagnostics = (
            source = :cartesian_source_box_axis_transform_plan,
            integration_contract = :pgdg_exact,
            integration_contract_label = "pgdg-exact",
            source_mode_dims_are_total_lengths = true,
            source_mode_dims_adjusted = source_mode_dims_resolved != source_mode_dims,
            max_axis_overlap_error =
                maximum(axis.diagnostics.coefficient_overlap_error for axis in axes),
            public_api = false,
        ),
    )
end

function _cartesian_flat_index(
    ix::Int,
    iy::Int,
    iz::Int,
    dims::NTuple{3,Int},
)
    nx, ny, nz = dims
    1 <= ix <= nx || throw(ArgumentError("x index must lie inside the parent Cartesian box"))
    1 <= iy <= ny || throw(ArgumentError("y index must lie inside the parent Cartesian box"))
    1 <= iz <= nz || throw(ArgumentError("z index must lie inside the parent Cartesian box"))
    return (ix - 1) * ny * nz + (iy - 1) * nz + iz
end

function _cartesian_unflat_index(index::Int, dims::NTuple{3,Int})
    nx, ny, nz = dims
    1 <= index <= nx * ny * nz || throw(
        ArgumentError("flat parent index must lie inside the parent Cartesian box"),
    )
    shifted = index - 1
    plane = ny * nz
    ix = shifted ÷ plane + 1
    remainder = shifted % plane
    iy = remainder ÷ nz + 1
    iz = remainder % nz + 1
    return (ix, iy, iz)
end

function _nested_face_axes(face_kind::Symbol)
    if face_kind == :xy
        return ((:x, :y), :z)
    elseif face_kind == :xz
        return ((:x, :z), :y)
    elseif face_kind == :yz
        return ((:y, :z), :x)
    else
        throw(ArgumentError("nested face kind must be :xy, :xz, or :yz"))
    end
end

function _nested_face_support_indices(
    face_kind::Symbol,
    interval_first::UnitRange{Int},
    interval_second::UnitRange{Int},
    fixed_index::Int,
    dims::NTuple{3,Int},
)
    support = Int[]
    if face_kind == :xy
        for ix in interval_first, iy in interval_second
            push!(support, _cartesian_flat_index(ix, iy, fixed_index, dims))
        end
    elseif face_kind == :xz
        for ix in interval_first, iz in interval_second
            push!(support, _cartesian_flat_index(ix, fixed_index, iz, dims))
        end
    elseif face_kind == :yz
        for iy in interval_first, iz in interval_second
            push!(support, _cartesian_flat_index(fixed_index, iy, iz, dims))
        end
    else
        throw(ArgumentError("nested face support requires face kind :xy, :xz, or :yz"))
    end
    return support
end

function _nested_edge_support_indices(
    free_axis::Symbol,
    free_interval::UnitRange{Int},
    fixed_indices::NTuple{2,Int},
    dims::NTuple{3,Int},
)
    support = Int[]
    if free_axis == :x
        iy, iz = fixed_indices
        for ix in free_interval
            push!(support, _cartesian_flat_index(ix, iy, iz, dims))
        end
    elseif free_axis == :y
        ix, iz = fixed_indices
        for iy in free_interval
            push!(support, _cartesian_flat_index(ix, iy, iz, dims))
        end
    elseif free_axis == :z
        ix, iy = fixed_indices
        for iz in free_interval
            push!(support, _cartesian_flat_index(ix, iy, iz, dims))
        end
    else
        throw(ArgumentError("nested edge support requires free axis :x, :y, or :z"))
    end
    return support
end

function _nested_edge_product(
    free_axis::Symbol,
    fixed_sides::NTuple{2,Symbol},
    side::_CartesianNestedDoSide1D,
    fixed_indices::NTuple{2,Int},
    dims::NTuple{3,Int},
)
    limits =
        free_axis == :x ? (dims[2], dims[3]) :
        free_axis == :y ? (dims[1], dims[3]) :
        (dims[1], dims[2])
    1 <= fixed_indices[1] <= limits[1] || throw(
        ArgumentError("nested edge requires the first fixed index inside the finalized Cartesian line"),
    )
    1 <= fixed_indices[2] <= limits[2] || throw(
        ArgumentError("nested edge requires the second fixed index inside the finalized Cartesian line"),
    )
    row_indices = Int[]
    col_indices = Int[]
    values = Float64[]
    for col in 1:size(side.coefficient_matrix, 2)
        for (local_index, free_index) in enumerate(side.interval)
            value = Float64(side.local_coefficients[local_index, col])
            iszero(value) && continue
            flat =
                free_axis == :x ? _cartesian_flat_index(free_index, fixed_indices[1], fixed_indices[2], dims) :
                free_axis == :y ? _cartesian_flat_index(fixed_indices[1], free_index, fixed_indices[2], dims) :
                _cartesian_flat_index(fixed_indices[1], fixed_indices[2], free_index, dims)
            push!(row_indices, flat)
            push!(col_indices, col)
            push!(values, value)
        end
    end
    coefficient_matrix = _nested_sparse_coefficient_map(
        row_indices,
        col_indices,
        values,
        prod(dims),
        size(side.coefficient_matrix, 2),
    )
    fixed_axes =
        free_axis == :x ? (:y, :z) :
        free_axis == :y ? (:x, :z) :
        (:x, :y)
    support_indices = _nested_edge_support_indices(free_axis, side.interval, fixed_indices, dims)
    return _CartesianNestedEdge3D(
        free_axis,
        fixed_axes,
        fixed_sides,
        fixed_indices,
        side,
        coefficient_matrix,
        support_indices,
    )
end

function _nested_corner_piece(
    fixed_sides::NTuple{3,Symbol},
    fixed_indices::NTuple{3,Int},
    dims::NTuple{3,Int},
)
    flat = _cartesian_flat_index(fixed_indices[1], fixed_indices[2], fixed_indices[3], dims)
    coefficient_matrix = _nested_sparse_coefficient_map([flat], [1], [1.0], prod(dims), 1)
    return _CartesianNestedCorner3D(
        fixed_sides,
        fixed_indices,
        coefficient_matrix,
        [flat],
    )
end

function _nested_box_support_indices(
    x_interval::UnitRange{Int},
    y_interval::UnitRange{Int},
    z_interval::UnitRange{Int},
    dims::NTuple{3,Int},
)
    support = Int[]
    for ix in x_interval, iy in y_interval, iz in z_interval
        push!(support, _cartesian_flat_index(ix, iy, iz, dims))
    end
    return support
end

function _nested_direct_core_coefficients(
    support_indices::AbstractVector{Int},
    nparent::Int,
)
    return _nested_sparse_coefficient_map(
        Int.(support_indices),
        collect(1:length(support_indices)),
        ones(Float64, length(support_indices)),
        nparent,
        length(support_indices),
    )
end

function _nested_projected_q_shell_full_sides(
    bundles::_CartesianNestedAxisBundles3D,
    current_box::NTuple{3,UnitRange{Int}},
    source_mode_dims::NTuple{3,Int},
)
    plan = _cartesian_source_box_axis_transform_plan(
        bundles,
        current_box,
        source_mode_dims;
        enforce_symmetric_odd = false,
    )
    return ntuple(axis -> plan.axes[axis].side, 3)
end

function _nested_projected_q_shell_boundary_comx_product_modes(
    source_mode_dims::NTuple{3,Int},
)
    nx, ny, nz = source_mode_dims
    mode_indices = NTuple{3,Int}[]
    column_indices = Int[]
    for mode_x in 1:nx, mode_y in 1:ny, mode_z in 1:nz
        if mode_x == 1 ||
           mode_x == nx ||
           mode_y == 1 ||
           mode_y == ny ||
           mode_z == 1 ||
           mode_z == nz
            push!(mode_indices, (mode_x, mode_y, mode_z))
            push!(
                column_indices,
                (mode_x - 1) * ny * nz + (mode_y - 1) * nz + mode_z,
            )
        end
    end
    return (
        mode_indices = mode_indices,
        column_indices = column_indices,
        selection_rule = :any_axis_mode_index_first_or_last,
    )
end


function _nested_sequence_support_indices(
    core_indices::AbstractVector{Int},
    shell_layers::AbstractVector{<:_AbstractCartesianNestedShellLayer3D},
)
    support = Int[]
    seen = Set{Int}()
    for index in core_indices
        if index in seen
            throw(ArgumentError("nested shell-sequence construction requires distinct core support rows"))
        end
        push!(support, index)
        push!(seen, index)
    end
    for shell in shell_layers
        for index in shell.support_indices
            if index in seen
                throw(ArgumentError("nested shell-sequence construction requires disjoint core and shell-layer supports"))
            end
            push!(support, index)
            push!(seen, index)
        end
    end
    sort!(support)
    return support
end

function _nested_sequence_working_box(
    core_indices::AbstractVector{Int},
    shell_layers::AbstractVector{<:_AbstractCartesianNestedShellLayer3D},
    dims::NTuple{3,Int},
)
    xmin = typemax(Int)
    ymin = typemax(Int)
    zmin = typemax(Int)
    xmax = typemin(Int)
    ymax = typemin(Int)
    zmax = typemin(Int)

    function update_bounds(state::NTuple{3,Int})
        ix, iy, iz = state
        xmin = min(xmin, ix)
        ymin = min(ymin, iy)
        zmin = min(zmin, iz)
        xmax = max(xmax, ix)
        ymax = max(ymax, iy)
        zmax = max(zmax, iz)
        return nothing
    end

    for index in core_indices
        update_bounds(_cartesian_unflat_index(index, dims))
    end
    for shell in shell_layers, state in shell.support_states
        update_bounds(state)
    end

    xmin <= xmax || throw(ArgumentError("nested shell-sequence construction requires at least one retained parent row"))
    return (xmin:xmax, ymin:ymax, zmin:zmax)
end

function _nested_assert_sequence_coverage(
    core_indices::AbstractVector{Int},
    shell_layers::AbstractVector{<:_AbstractCartesianNestedShellLayer3D},
    support_indices::AbstractVector{Int},
    dims::NTuple{3,Int},
)
    working_box = _nested_sequence_working_box(core_indices, shell_layers, dims)
    target_indices = _nested_box_support_indices(working_box..., dims)
    if target_indices != support_indices
        support_set = Set(support_indices)
        target_set = Set(target_indices)
        missing = length(setdiff(target_set, support_set))
        extra = length(setdiff(support_set, target_set))
        throw(ArgumentError("nested shell-sequence construction requires full coverage of the inferred working box $(working_box): missing $missing parent rows and extra $extra rows"))
    end
    return working_box
end

function _nested_shell_sequence_piece_ownership_audit(
    sequence::_CartesianNestedShellSequence3D,
)
    range_groups = UnitRange{Int}[sequence.core_column_range]
    append!(range_groups, sequence.layer_column_ranges)
    group_counts = Int[]
    coefficient_matrix = sequence.coefficient_matrix
    for row in axes(coefficient_matrix, 1)
        nzcols = findall(!iszero, @view coefficient_matrix[row, :])
        touched_groups = 0
        for range in range_groups
            any(col -> col in range, nzcols) && (touched_groups += 1)
        end
        push!(group_counts, touched_groups)
    end
    return (
        min_group_count = minimum(group_counts),
        max_group_count = maximum(group_counts),
        unowned_row_count = count(iszero, group_counts),
        multi_owned_row_count = count(>(1), group_counts),
    )
end

function _nested_shell_sequence_contract_audit(
    sequence::_CartesianNestedShellSequence3D,
    parent_dims::NTuple{3,Int},
)
    expected_box = (
        1:parent_dims[1],
        1:parent_dims[2],
        1:parent_dims[3],
    )
    ownership = _nested_shell_sequence_piece_ownership_audit(sequence)
    expected_support_count = prod(parent_dims)
    support_count = length(sequence.support_indices)
    return CartesianNestedSequenceContractAudit(
        parent_dims,
        sequence.working_box,
        sequence.working_box == expected_box,
        support_count,
        expected_support_count,
        expected_support_count - support_count,
        ownership.min_group_count,
        ownership.max_group_count,
        ownership.unowned_row_count,
        ownership.multi_owned_row_count,
    )
end

function _nested_complete_shell_retention_from_nside(nside::Int)
    nside >= 3 || throw(ArgumentError("nested complete-shell retention requires nside >= 3"))
    retained_side = nside - 2
    return CartesianNestedCompleteShellRetentionContract(
        nside,
        (retained_side, retained_side),
        (retained_side, retained_side),
        (retained_side, retained_side),
        retained_side,
        retained_side,
        retained_side,
        6 * retained_side^2,
        12 * retained_side,
        8,
        nside^3 - (nside - 2)^3,
        true,
    )
end

function _nested_resolve_complete_shell_retention(
    nside::Int;
    retain_xy::Union{Nothing,Tuple{Int,Int}} = nothing,
    retain_xz::Union{Nothing,Tuple{Int,Int}} = nothing,
    retain_yz::Union{Nothing,Tuple{Int,Int}} = nothing,
    retain_x_edge::Union{Nothing,Int} = nothing,
    retain_y_edge::Union{Nothing,Int} = nothing,
    retain_z_edge::Union{Nothing,Int} = nothing,
)
    default_contract = _nested_complete_shell_retention_from_nside(nside)
    actual_retain_xy = something(retain_xy, default_contract.retain_xy)
    actual_retain_xz = something(retain_xz, default_contract.retain_xz)
    actual_retain_yz = something(retain_yz, default_contract.retain_yz)
    actual_retain_x_edge = something(retain_x_edge, default_contract.retain_x_edge)
    actual_retain_y_edge = something(retain_y_edge, default_contract.retain_y_edge)
    actual_retain_z_edge = something(retain_z_edge, default_contract.retain_z_edge)
    face_retained_count =
        2 * (actual_retain_xy[1] * actual_retain_xy[2] +
             actual_retain_xz[1] * actual_retain_xz[2] +
             actual_retain_yz[1] * actual_retain_yz[2])
    edge_retained_count =
        4 * (actual_retain_x_edge + actual_retain_y_edge + actual_retain_z_edge)
    return CartesianNestedCompleteShellRetentionContract(
        nside,
        actual_retain_xy,
        actual_retain_xz,
        actual_retain_yz,
        actual_retain_x_edge,
        actual_retain_y_edge,
        actual_retain_z_edge,
        face_retained_count,
        edge_retained_count,
        8,
        face_retained_count + edge_retained_count + 8,
        actual_retain_xy == default_contract.retain_xy &&
        actual_retain_xz == default_contract.retain_xz &&
        actual_retain_yz == default_contract.retain_yz &&
        actual_retain_x_edge == default_contract.retain_x_edge &&
        actual_retain_y_edge == default_contract.retain_y_edge &&
        actual_retain_z_edge == default_contract.retain_z_edge,
    )
end

function _nested_face_product(
    face_kind::Symbol,
    fixed_side::Symbol,
    side_first::_CartesianNestedDoSide1D,
    side_second::_CartesianNestedDoSide1D,
    fixed_index::Int,
    dims::NTuple{3,Int},
)
    max_fixed =
        face_kind == :xy ? dims[3] :
        face_kind == :xz ? dims[2] :
        dims[1]
    1 <= fixed_index <= max_fixed || throw(ArgumentError("nested face requires a fixed index inside the finalized Cartesian line"))
    (fixed_side == :low || fixed_side == :high) || throw(ArgumentError("nested face fixed_side must be :low or :high"))
    _, fixed_axis = _nested_face_axes(face_kind)
    nfirst = size(side_first.coefficient_matrix, 2)
    nsecond = size(side_second.coefficient_matrix, 2)
    row_indices = Int[]
    col_indices = Int[]
    values = Float64[]
    column = 0
    for ifirst in 1:nfirst, isecond in 1:nsecond
        column += 1
        for (local_first, index_first) in enumerate(side_first.interval)
            value_first = Float64(side_first.local_coefficients[local_first, ifirst])
            iszero(value_first) && continue
            for (local_second, index_second) in enumerate(side_second.interval)
                value_second = Float64(side_second.local_coefficients[local_second, isecond])
                iszero(value_second) && continue
                flat_index =
                    face_kind == :xy ? _cartesian_flat_index(index_first, index_second, fixed_index, dims) :
                    face_kind == :xz ? _cartesian_flat_index(index_first, fixed_index, index_second, dims) :
                    _cartesian_flat_index(fixed_index, index_first, index_second, dims)
                push!(row_indices, flat_index)
                push!(col_indices, column)
                push!(values, value_first * value_second)
            end
        end
    end
    coefficients = _nested_sparse_coefficient_map(
        row_indices,
        col_indices,
        values,
        prod(dims),
        nfirst * nsecond,
    )
    support_indices = _nested_face_support_indices(
        face_kind,
        side_first.interval,
        side_second.interval,
        fixed_index,
        dims,
    )
    return _CartesianNestedFace3D(
        face_kind,
        fixed_axis,
        fixed_side,
        fixed_index,
        side_first,
        side_second,
        coefficients,
        support_indices,
    )
end

function _nested_support_axes(
    support_states::AbstractVector{<:NTuple{3,Int}},
)
    x = Vector{Int}(undef, length(support_states))
    y = Vector{Int}(undef, length(support_states))
    z = Vector{Int}(undef, length(support_states))
    @inbounds for index in eachindex(support_states)
        ix, iy, iz = support_states[index]
        x[index] = ix
        y[index] = iy
        z[index] = iz
    end
    return _CartesianNestedSupportAxes3D(x, y, z)
end

function _nested_normalize_packet_kernel(packet_kernel::Symbol)
    packet_kernel in (:support_reference, :factorized_direct) || throw(
        ArgumentError("nested packet kernel must be :support_reference or :factorized_direct"),
    )
    return packet_kernel
end

function _nested_zero_small!(values::AbstractVector{Float64}; atol::Float64)
    @inbounds for index in eachindex(values)
        abs(values[index]) <= atol && (values[index] = 0.0)
    end
    return values
end

function _nested_axis_functions_match(
    existing::AbstractVector{Float64},
    candidate::AbstractVector{Float64};
    atol::Float64,
)
    length(existing) == length(candidate) || return false
    @inbounds for index in eachindex(existing)
        abs(existing[index] - candidate[index]) <= atol || return false
    end
    return true
end

function _nested_axis_function_lookup_key(
    candidate::AbstractVector{Float64};
    atol::Float64,
)
    signature_scale = max(16.0 * atol, eps(Float64))
    first_nonzero = 0
    last_nonzero = 0
    nonzero_count = 0
    l1_norm = 0.0
    l2_norm = 0.0
    quarter_index = max(1, Int(cld(length(candidate), 4)))
    middle_index = max(1, Int(cld(length(candidate), 2)))
    three_quarter_index = max(1, Int(cld(3 * length(candidate), 4)))
    quarter_value = candidate[quarter_index]
    middle_value = candidate[middle_index]
    three_quarter_value = candidate[three_quarter_index]
    end_value = candidate[end]
    @inbounds for index in eachindex(candidate)
        value = candidate[index]
        if value != 0.0
            nonzero_count += 1
            first_nonzero == 0 && (first_nonzero = index)
            last_nonzero = index
        end
        l1_norm += abs(value)
        l2_norm += value * value
    end
    return hash(
        (
            length(candidate),
            first_nonzero,
            last_nonzero,
            nonzero_count,
            round(quarter_value / signature_scale),
            round(middle_value / signature_scale),
            round(three_quarter_value / signature_scale),
            round(end_value / signature_scale),
            round(l1_norm / signature_scale),
            round(l2_norm / signature_scale),
        ),
        zero(UInt),
    )
end

function _nested_find_or_push_axis_function!(
    functions::Vector{Vector{Float64}},
    lookup::Dict{UInt,Vector{Int}},
    candidate::AbstractVector{Float64};
    atol::Float64,
)
    key = _nested_axis_function_lookup_key(candidate; atol = atol)
    candidate_indices = get(lookup, key, Int[])
    for index in candidate_indices
        existing = functions[index]
        _nested_axis_functions_match(existing, candidate; atol = atol) && return index
    end
    for (index, existing) in enumerate(functions)
        _nested_axis_functions_match(existing, candidate; atol = atol) || continue
        push!(get!(lookup, key, Int[]), index)
        return index
    end
    push!(functions, Vector{Float64}(candidate))
    index = length(functions)
    push!(get!(lookup, key, Int[]), index)
    return index
end

function _nested_record_timeg_leaf!(
    label::Union{Nothing,String},
    elapsed_ns::UInt64,
    call_count::Int,
)
    (isnothing(label) || !TimeG.timing_enabled()) && return nothing
    elapsed_seconds = Float64(elapsed_ns) / 1.0e9
    TimeG._timing_attach_node!(
        TimeG.TimingNode(label, elapsed_seconds, elapsed_seconds, call_count, TimeG.TimingNode[]),
    )
    return nothing
end

function _nested_extract_factorized_basis(
    coefficient_matrix::AbstractMatrix{<:Real},
    dims::NTuple{3,Int};
    atol::Float64 = 1.0e-12,
    timing_prefix::Union{Nothing,String} = nothing,
    verify_reconstruction::Bool = true,
)
    nparent = prod(dims)
    size(coefficient_matrix, 1) == nparent || throw(
        ArgumentError("nested factorized-basis extraction requires parent rows matching the Cartesian box volume"),
    )
    nx, ny, nz = dims
    yz_plane = ny * nz
    nfixed = size(coefficient_matrix, 2)
    x_functions = Vector{Vector{Float64}}()
    y_functions = Vector{Vector{Float64}}()
    z_functions = Vector{Vector{Float64}}()
    sizehint!(x_functions, nfixed)
    sizehint!(y_functions, nfixed)
    sizehint!(z_functions, nfixed)
    x_lookup = Dict{UInt,Vector{Int}}()
    y_lookup = Dict{UInt,Vector{Int}}()
    z_lookup = Dict{UInt,Vector{Int}}()
    basis_triplets = Vector{NTuple{3,Int}}(undef, nfixed)
    basis_amplitudes = Vector{Float64}(undef, nfixed)
    reconstruction_max_error = verify_reconstruction ? 0.0 : NaN
    x_vector = Vector{Float64}(undef, nx)
    y_vector = Vector{Float64}(undef, ny)
    z_vector = Vector{Float64}(undef, nz)
    anchor_search_label =
        isnothing(timing_prefix) ? nothing : string(timing_prefix, ".anchor_search")
    axis_vector_extraction_label =
        isnothing(timing_prefix) ? nothing : string(timing_prefix, ".axis_vector_extraction")
    reconstruction_check_label =
        isnothing(timing_prefix) ? nothing : string(timing_prefix, ".reconstruction_check")
    axis_function_dedup_label =
        isnothing(timing_prefix) ? nothing : string(timing_prefix, ".axis_function_dedup")
    record_extraction_timing = !isnothing(timing_prefix) && TimeG.timing_enabled()
    anchor_search_elapsed_ns = UInt64(0)
    axis_vector_extraction_elapsed_ns = UInt64(0)
    reconstruction_check_elapsed_ns = UInt64(0)
    axis_function_dedup_elapsed_ns = UInt64(0)

    for column in 1:nfixed
        coefficients = @view coefficient_matrix[:, column]
        anchor = 0
        if record_extraction_timing
            start_ns = time_ns()
            @inbounds for index in 1:nparent
                abs(Float64(coefficients[index])) > atol || continue
                anchor = index
                break
            end
            anchor_search_elapsed_ns += time_ns() - start_ns
        else
            @inbounds for index in 1:nparent
                abs(Float64(coefficients[index])) > atol || continue
                anchor = index
                break
            end
        end
        anchor == 0 && throw(
            ArgumentError("nested factorized-basis extraction requires every retained fixed column to have at least one nonzero parent row"),
        )
        ix0, iy0, iz0 = _cartesian_unflat_index(anchor, dims)
        amplitude = Float64(coefficients[anchor])
        amplitude_inv = inv(amplitude)
        if record_extraction_timing
            start_ns = time_ns()
            x_offset = (iy0 - 1) * nz + iz0
            @inbounds for ix in 1:nx
                x_vector[ix] = Float64(coefficients[(ix - 1) * yz_plane + x_offset]) * amplitude_inv
            end
            y_offset = (ix0 - 1) * yz_plane + iz0
            @inbounds for iy in 1:ny
                y_vector[iy] = Float64(coefficients[y_offset + (iy - 1) * nz]) * amplitude_inv
            end
            z_offset = (ix0 - 1) * yz_plane + (iy0 - 1) * nz
            @inbounds for iz in 1:nz
                z_vector[iz] = Float64(coefficients[z_offset + iz]) * amplitude_inv
            end
            _nested_zero_small!(x_vector; atol = atol)
            _nested_zero_small!(y_vector; atol = atol)
            _nested_zero_small!(z_vector; atol = atol)
            axis_vector_extraction_elapsed_ns += time_ns() - start_ns
        else
            x_offset = (iy0 - 1) * nz + iz0
            @inbounds for ix in 1:nx
                x_vector[ix] = Float64(coefficients[(ix - 1) * yz_plane + x_offset]) * amplitude_inv
            end
            y_offset = (ix0 - 1) * yz_plane + iz0
            @inbounds for iy in 1:ny
                y_vector[iy] = Float64(coefficients[y_offset + (iy - 1) * nz]) * amplitude_inv
            end
            z_offset = (ix0 - 1) * yz_plane + (iy0 - 1) * nz
            @inbounds for iz in 1:nz
                z_vector[iz] = Float64(coefficients[z_offset + iz]) * amplitude_inv
            end
            _nested_zero_small!(x_vector; atol = atol)
            _nested_zero_small!(y_vector; atol = atol)
            _nested_zero_small!(z_vector; atol = atol)
        end

        if verify_reconstruction
            column_error = 0.0
            if record_extraction_timing
                start_ns = time_ns()
                @inbounds for ix in 1:nx
                    x_scale = amplitude * x_vector[ix]
                    x_base = (ix - 1) * yz_plane
                    for iy in 1:ny
                        xy_scale = x_scale * y_vector[iy]
                        yz_base = x_base + (iy - 1) * nz
                        for iz in 1:nz
                            error =
                                abs(xy_scale * z_vector[iz] - Float64(coefficients[yz_base + iz]))
                            column_error = max(column_error, error)
                        end
                    end
                end
                reconstruction_check_elapsed_ns += time_ns() - start_ns
            else
                @inbounds for ix in 1:nx
                    x_scale = amplitude * x_vector[ix]
                    x_base = (ix - 1) * yz_plane
                    for iy in 1:ny
                        xy_scale = x_scale * y_vector[iy]
                        yz_base = x_base + (iy - 1) * nz
                        for iz in 1:nz
                            error =
                                abs(xy_scale * z_vector[iz] - Float64(coefficients[yz_base + iz]))
                            column_error = max(column_error, error)
                        end
                    end
                end
            end
            reconstruction_max_error = max(reconstruction_max_error, column_error)
            column_error <= 1.0e3 * atol || throw(
                ArgumentError("nested factorized-basis extraction failed to reconstruct fixed column $column to roundoff (max error = $column_error)"),
            )
        end

        x_index = 0
        y_index = 0
        z_index = 0
        if record_extraction_timing
            start_ns = time_ns()
            x_index = _nested_find_or_push_axis_function!(x_functions, x_lookup, x_vector; atol = atol)
            y_index = _nested_find_or_push_axis_function!(y_functions, y_lookup, y_vector; atol = atol)
            z_index = _nested_find_or_push_axis_function!(z_functions, z_lookup, z_vector; atol = atol)
            axis_function_dedup_elapsed_ns += time_ns() - start_ns
        else
            x_index = _nested_find_or_push_axis_function!(x_functions, x_lookup, x_vector; atol = atol)
            y_index = _nested_find_or_push_axis_function!(y_functions, y_lookup, y_vector; atol = atol)
            z_index = _nested_find_or_push_axis_function!(z_functions, z_lookup, z_vector; atol = atol)
        end
        basis_triplets[column] = (x_index, y_index, z_index)
        basis_amplitudes[column] = amplitude
    end

    _nested_record_timeg_leaf!(anchor_search_label, anchor_search_elapsed_ns, nfixed)
    _nested_record_timeg_leaf!(
        axis_vector_extraction_label,
        axis_vector_extraction_elapsed_ns,
        nfixed,
    )
    verify_reconstruction && _nested_record_timeg_leaf!(
        reconstruction_check_label,
        reconstruction_check_elapsed_ns,
        nfixed,
    )
    _nested_record_timeg_leaf!(axis_function_dedup_label, axis_function_dedup_elapsed_ns, nfixed)

    return _CartesianNestedFactorizedBasis3D(
        dims,
        hcat(x_functions...),
        hcat(y_functions...),
        hcat(z_functions...),
        basis_triplets,
        basis_amplitudes,
        reconstruction_max_error,
    )
end

function _nested_parent_axis_counts(parent_basis)
    if parent_basis isa MappedUniformBasis
        n = length(parent_basis)
        return (n, n, n)
    elseif hasproperty(parent_basis, :basis_x) &&
           hasproperty(parent_basis, :basis_y) &&
           hasproperty(parent_basis, :basis_z)
        return (
            length(parent_basis.basis_x),
            length(parent_basis.basis_y),
            length(parent_basis.basis_z),
        )
    end
    throw(
        ArgumentError(
            "nested factorized parent extraction requires a parent basis with Cartesian axis counts",
        ),
    )
end

function _nested_factorized_parent_basis(fixed_block::_NestedFixedBlock3D)
    cached = fixed_block.factorized_cartesian_parent_basis[]
    cached isa _CartesianNestedFactorizedBasis3D && return cached
    isnothing(cached) || throw(
        ArgumentError("nested fixed block carried a non-factorized factorized-basis sidecar"),
    )
    factorized_basis = _nested_extract_factorized_basis(
        fixed_block.coefficient_matrix,
        _nested_parent_axis_counts(fixed_block.parent_basis),
    )
    fixed_block.factorized_cartesian_parent_basis[] = factorized_basis
    return factorized_basis
end

function _nested_nonzero_coefficient_rows(
    coefficients::AbstractMatrix{<:Real};
    atol::Real = 1.0e-14,
)
    row_used = falses(size(coefficients, 1))
    if coefficients isa SparseArrays.SparseMatrixCSC
        rows = SparseArrays.rowvals(coefficients)
        values = SparseArrays.nonzeros(coefficients)
        @inbounds for index in eachindex(values)
            abs(Float64(values[index])) > atol && (row_used[rows[index]] = true)
        end
    else
        @inbounds for column in axes(coefficients, 2), row in axes(coefficients, 1)
            if abs(Float64(coefficients[row, column])) > atol
                row_used[row] = true
            end
        end
    end
    return findall(row_used)
end

function _nested_staged_by_center_sidecar(fixed_block::_NestedFixedBlock3D)
    cached = fixed_block.staged_by_center_sidecar[]
    cached isa _CartesianNestedProductStagedByCenterSidecar3D && return cached
    isnothing(cached) && return nothing
    throw(ArgumentError("nested fixed block carried an incompatible staged by-center sidecar"))
end

function _nested_by_center_sidecar_path(fixed_block::_NestedFixedBlock3D)
    cached = fixed_block.factorized_cartesian_parent_basis[]
    cached isa _CartesianNestedFactorizedBasis3D && return :factorized_final
    isnothing(cached) || return :unknown_factorized_sidecar
    staged = fixed_block.staged_by_center_sidecar[]
    staged isa _CartesianNestedProductStagedByCenterSidecar3D && return :product_staged_factorized
    isnothing(staged) && return :general_parent_dense
    return :unknown_staged_sidecar
end

function _nested_eager_factorized_basis_cache(
    parent_basis,
    coefficient_matrix::AbstractMatrix{<:Real},
)
    dims = _nested_parent_axis_counts(parent_basis)
    try
        return _nested_factorized_basis_cache(
            _nested_extract_factorized_basis(
                coefficient_matrix,
                dims,
            ),
        )
    catch err
        _nested_factorized_basis_optional_failure(err) || rethrow()
        return _nested_factorized_basis_cache()
    end
end

function _nested_factorized_axis_weight_projections(
    axis_functions::AbstractMatrix{<:Real},
    weights::AbstractVector{<:Real},
)
    size(axis_functions, 1) == length(weights) || throw(
        ArgumentError("nested factorized axis-weight projection requires one weight per parent-axis site"),
    )
    return vec(transpose(axis_functions) * weights)
end

function _nested_factorized_axis_term_tables(
    operator_terms::Array{Float64,3},
    axis_functions::AbstractMatrix{<:Real},
)
    nterms = size(operator_terms, 1)
    nfunctions = size(axis_functions, 2)
    left_scratch = Matrix{Float64}(undef, nfunctions, size(axis_functions, 1))
    term_tables = Array{Float64,3}(undef, nterms, nfunctions, nfunctions)
    for term in 1:nterms
        mul!(left_scratch, transpose(axis_functions), @view(operator_terms[term, :, :]))
        mul!(@view(term_tables[term, :, :]), left_scratch, axis_functions)
    end
    return term_tables
end

function _nested_factorized_axis_matrix_table(
    operator::AbstractMatrix{<:Real},
    axis_functions::AbstractMatrix{<:Real},
    left_scratch::AbstractMatrix{<:Real},
)
    nfunctions = size(axis_functions, 2)
    size(left_scratch) == (nfunctions, size(axis_functions, 1)) || throw(
        ArgumentError("nested factorized axis matrix tables require scratch sized to the intermediate-function count and parent-axis length"),
    )
    table = Matrix{Float64}(undef, nfunctions, nfunctions)
    mul!(left_scratch, transpose(axis_functions), operator)
    mul!(table, left_scratch, axis_functions)
    return table
end

function _nested_factorized_axis_base_tables(
    axis_functions::AbstractMatrix{<:Real},
    overlap::AbstractMatrix{<:Real},
    kinetic::AbstractMatrix{<:Real},
    position::AbstractMatrix{<:Real},
    x2::AbstractMatrix{<:Real},
)
    nfunctions = size(axis_functions, 2)
    left_scratch = Matrix{Float64}(undef, nfunctions, size(axis_functions, 1))
    return _CartesianNestedFactorizedAxisBaseTables(
        _nested_factorized_axis_matrix_table(overlap, axis_functions, left_scratch),
        _nested_factorized_axis_matrix_table(kinetic, axis_functions, left_scratch),
        _nested_factorized_axis_matrix_table(position, axis_functions, left_scratch),
        _nested_factorized_axis_matrix_table(x2, axis_functions, left_scratch),
    )
end

function _nested_factorized_normalized_pair_term_tables(
    raw_term_tables::Array{Float64,3},
    axis_weight_projections::AbstractVector{<:Real},
)
    nterms, nfunctions_left, nfunctions_right = size(raw_term_tables)
    nfunctions_left == length(axis_weight_projections) == nfunctions_right || throw(
        ArgumentError("nested factorized pair normalization requires one axis weight per unique intermediate function"),
    )
    normalized = similar(raw_term_tables)
    @inbounds for j in 1:nfunctions_right, i in 1:nfunctions_left
        scale = Float64(axis_weight_projections[i]) * Float64(axis_weight_projections[j])
        abs(scale) > 1.0e-14 || throw(
            ArgumentError("nested factorized pair normalization requires nonzero axis-weight projection pairs"),
        )
        for term in 1:nterms
            normalized[term, i, j] = raw_term_tables[term, i, j] / scale
        end
    end
    return normalized
end

function _nested_fill_factorized_weighted_term_sum!(
    destination::AbstractMatrix{<:Real},
    factorized_basis::_CartesianNestedFactorizedBasis3D,
    term_coefficients::AbstractVector{<:Real},
    operator_terms_x::Array{Float64,3},
    operator_terms_y::Array{Float64,3},
    operator_terms_z::Array{Float64,3};
    include_basis_amplitudes::Bool,
)
    nterms = length(term_coefficients)
    nbasis = length(factorized_basis.basis_triplets)
    size(destination) == (nbasis, nbasis) || throw(
        ArgumentError("nested factorized weighted term-sum fill requires square output sized to the retained fixed basis"),
    )
    nterms == size(operator_terms_x, 1) == size(operator_terms_y, 1) == size(operator_terms_z, 1) || throw(
        ArgumentError("nested factorized weighted term-sum fill requires matching term counts"),
    )
    amplitudes = factorized_basis.basis_amplitudes
    triplets = factorized_basis.basis_triplets
    @inbounds for column in 1:nbasis
        xj, yj, zj = triplets[column]
        amplitude_j = include_basis_amplitudes ? amplitudes[column] : 1.0
        for row in 1:column
            xi, yi, zi = triplets[row]
            scale = include_basis_amplitudes ? amplitudes[row] * amplitude_j : 1.0
            value = 0.0
            for term in 1:nterms
                value +=
                    Float64(term_coefficients[term]) *
                    operator_terms_x[term, xi, xj] *
                    operator_terms_y[term, yi, yj] *
                    operator_terms_z[term, zi, zj]
            end
            value *= scale
            destination[row, column] = value
            destination[column, row] = value
        end
    end
    return destination
end

function _nested_fill_factorized_product_matrix!(
    destination::AbstractMatrix{<:Real},
    factorized_basis::_CartesianNestedFactorizedBasis3D,
    operator_x::AbstractMatrix{<:Real},
    operator_y::AbstractMatrix{<:Real},
    operator_z::AbstractMatrix{<:Real};
    include_basis_amplitudes::Bool = true,
)
    nbasis = length(factorized_basis.basis_triplets)
    size(destination) == (nbasis, nbasis) || throw(
        ArgumentError("nested factorized product fill requires square output sized to the retained fixed basis"),
    )
    amplitudes = factorized_basis.basis_amplitudes
    triplets = factorized_basis.basis_triplets
    @inbounds for column in 1:nbasis
        xj, yj, zj = triplets[column]
        amplitude_j = include_basis_amplitudes ? amplitudes[column] : 1.0
        for row in 1:column
            xi, yi, zi = triplets[row]
            scale = include_basis_amplitudes ? amplitudes[row] * amplitude_j : 1.0
            value =
                scale *
                operator_x[xi, xj] *
                operator_y[yi, yj] *
                operator_z[zi, zj]
            destination[row, column] = value
            destination[column, row] = value
        end
    end
    return destination
end

function _nested_fill_factorized_sum_of_products!(
    destination::AbstractMatrix{<:Real},
    factorized_basis::_CartesianNestedFactorizedBasis3D,
    terms;
    include_basis_amplitudes::Bool = true,
)
    nbasis = length(factorized_basis.basis_triplets)
    size(destination) == (nbasis, nbasis) || throw(
        ArgumentError("nested factorized sum-of-products fill requires square output sized to the retained fixed basis"),
    )
    amplitudes = factorized_basis.basis_amplitudes
    triplets = factorized_basis.basis_triplets
    @inbounds for column in 1:nbasis
        xj, yj, zj = triplets[column]
        amplitude_j = include_basis_amplitudes ? amplitudes[column] : 1.0
        for row in 1:column
            xi, yi, zi = triplets[row]
            scale = include_basis_amplitudes ? amplitudes[row] * amplitude_j : 1.0
            value = 0.0
            for term in terms
                value +=
                    term[1][xi, xj] *
                    term[2][yi, yj] *
                    term[3][zi, zj]
            end
            value *= scale
            destination[row, column] = value
            destination[column, row] = value
        end
    end
    return destination
end

function _nested_factorized_product_matrix(
    factorized_basis::_CartesianNestedFactorizedBasis3D,
    operator_x::AbstractMatrix{<:Real},
    operator_y::AbstractMatrix{<:Real},
    operator_z::AbstractMatrix{<:Real},
    include_basis_amplitudes::Bool = true,
)
    nbasis = length(factorized_basis.basis_triplets)
    matrix = Matrix{Float64}(undef, nbasis, nbasis)
    _nested_fill_factorized_product_matrix!(
        matrix,
        factorized_basis,
        operator_x,
        operator_y,
        operator_z;
        include_basis_amplitudes = include_basis_amplitudes,
    )
    return matrix
end

function _nested_factorized_sum_of_products(
    factorized_basis::_CartesianNestedFactorizedBasis3D,
    terms,
    include_basis_amplitudes::Bool = true,
)
    nbasis = length(factorized_basis.basis_triplets)
    matrix = Matrix{Float64}(undef, nbasis, nbasis)
    _nested_fill_factorized_sum_of_products!(
        matrix,
        factorized_basis,
        terms;
        include_basis_amplitudes = include_basis_amplitudes,
    )
    return matrix
end

function _nested_factorized_gaussian_terms(
    factorized_basis::_CartesianNestedFactorizedBasis3D,
    gaussian_terms_x::Array{Float64,3},
    gaussian_terms_y::Array{Float64,3},
    gaussian_terms_z::Array{Float64,3},
    ;
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
)
    axis_term_tables_x, axis_term_tables_y, axis_term_tables_z, nbasis = @timeg "diatomic.packet.gaussian_terms.setup" begin
        axis_term_tables_x = _nested_factorized_axis_term_tables(
            gaussian_terms_x,
            factorized_basis.x_functions,
        )
        axis_term_tables_y = _nested_factorized_axis_term_tables(
            gaussian_terms_y,
            factorized_basis.y_functions,
        )
        axis_term_tables_z = _nested_factorized_axis_term_tables(
            gaussian_terms_z,
            factorized_basis.z_functions,
        )
        nbasis = length(factorized_basis.basis_triplets)
        (
            axis_term_tables_x,
            axis_term_tables_y,
            axis_term_tables_z,
            nbasis,
        )
    end
    isnothing(term_coefficients) && throw(
        ArgumentError("nested Gaussian-factor sums require explicit term coefficients"),
    )
    return @timeg "diatomic.packet.gaussian_terms.contract" begin
        gaussian_sum_local = zeros(Float64, nbasis, nbasis)
        _nested_fill_factorized_weighted_term_sum!(
            gaussian_sum_local,
            factorized_basis,
            term_coefficients,
            axis_term_tables_x,
            axis_term_tables_y,
            axis_term_tables_z;
            include_basis_amplitudes = true,
        )
        gaussian_sum_local
    end
end

function _nested_factorized_weight_aware_pair_terms(
    factorized_basis::_CartesianNestedFactorizedBasis3D,
    weights_x::AbstractVector{<:Real},
    weights_y::AbstractVector{<:Real},
    weights_z::AbstractVector{<:Real},
    pair_terms_x::Array{Float64,3},
    pair_terms_y::Array{Float64,3},
    pair_terms_z::Array{Float64,3},
    ;
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
)
    axis_weight_x, axis_weight_y, axis_weight_z, basis_weights = @timeg "diatomic.packet.pair_terms.weights" begin
        axis_weight_x = _nested_factorized_axis_weight_projections(factorized_basis.x_functions, weights_x)
        axis_weight_y = _nested_factorized_axis_weight_projections(factorized_basis.y_functions, weights_y)
        axis_weight_z = _nested_factorized_axis_weight_projections(factorized_basis.z_functions, weights_z)
        basis_weights = Vector{Float64}(undef, length(factorized_basis.basis_triplets))
        @inbounds for index in eachindex(factorized_basis.basis_triplets)
            ix, iy, iz = factorized_basis.basis_triplets[index]
            basis_weights[index] =
                factorized_basis.basis_amplitudes[index] *
                axis_weight_x[ix] *
                axis_weight_y[iy] *
                axis_weight_z[iz]
        end
        all(isfinite, basis_weights) || throw(
            ArgumentError("nested factorized pair contraction requires finite retained fixed integral weights"),
        )
        minimum(basis_weights) > 0.0 || throw(
            ArgumentError("nested factorized pair contraction requires positive retained fixed integral weights"),
        )
        (
            axis_weight_x,
            axis_weight_y,
            axis_weight_z,
            basis_weights,
        )
    end
    axis_term_tables_x, axis_term_tables_y, axis_term_tables_z = @timeg "diatomic.packet.pair_terms.coefficients" begin
        axis_term_tables_x = _nested_factorized_normalized_pair_term_tables(
            _nested_factorized_axis_term_tables(pair_terms_x, factorized_basis.x_functions),
            axis_weight_x,
        )
        axis_term_tables_y = _nested_factorized_normalized_pair_term_tables(
            _nested_factorized_axis_term_tables(pair_terms_y, factorized_basis.y_functions),
            axis_weight_y,
        )
        axis_term_tables_z = _nested_factorized_normalized_pair_term_tables(
            _nested_factorized_axis_term_tables(pair_terms_z, factorized_basis.z_functions),
            axis_weight_z,
        )
        (
            axis_term_tables_x,
            axis_term_tables_y,
            axis_term_tables_z,
        )
    end
    nbasis = length(factorized_basis.basis_triplets)
    isnothing(term_coefficients) && throw(
        ArgumentError("nested pair-factor sums require explicit term coefficients"),
    )
    pair_sum = @timeg "diatomic.packet.pair_terms.contract" begin
        pair_sum_local = zeros(Float64, nbasis, nbasis)
        _nested_fill_factorized_weighted_term_sum!(
            pair_sum_local,
            factorized_basis,
            term_coefficients,
            axis_term_tables_x,
            axis_term_tables_y,
            axis_term_tables_z;
            include_basis_amplitudes = false,
        )
        pair_sum_local
    end
    return (
        weights = basis_weights,
        pair_sum = pair_sum,
    )
end

function _nested_fill_support_product_matrix!(
    workspace::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    operator_x::AbstractMatrix{<:Real},
    operator_y::AbstractMatrix{<:Real},
    operator_z::AbstractMatrix{<:Real},
)
    nsupport = length(support_axes.x)
    size(workspace) == (nsupport, nsupport) || throw(
        ArgumentError("nested support workspace must have size ($(nsupport), $(nsupport))"),
    )
    xstates = support_axes.x
    ystates = support_axes.y
    zstates = support_axes.z
    @inbounds for row in 1:nsupport
        ix = xstates[row]
        iy = ystates[row]
        iz = zstates[row]
        for col in 1:nsupport
            workspace[row, col] =
                Float64(operator_x[ix, xstates[col]]) *
                Float64(operator_y[iy, ystates[col]]) *
                Float64(operator_z[iz, zstates[col]])
        end
    end
    return workspace
end

function _nested_fill_support_weighted_term_sum_matrix!(
    workspace::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    term_coefficients::AbstractVector{<:Real},
    operator_terms_x::Array{Float64,3},
    operator_terms_y::Array{Float64,3},
    operator_terms_z::Array{Float64,3};
    assume_symmetric::Bool = false,
)
    nsupport = length(support_axes.x)
    size(workspace) == (nsupport, nsupport) || throw(
        ArgumentError("nested support weighted term-sum workspace must have size ($(nsupport), $(nsupport))"),
    )
    nterms = size(operator_terms_x, 1)
    nterms == size(operator_terms_y, 1) == size(operator_terms_z, 1) || throw(
        ArgumentError("nested support weighted term sum requires matching term counts"),
    )
    length(term_coefficients) == nterms || throw(
        DimensionMismatch("nested support weighted term sum requires one coefficient per term slice"),
    )
    xstates = support_axes.x
    ystates = support_axes.y
    zstates = support_axes.z
    if assume_symmetric
        @inbounds for col in 1:nsupport
            jx = xstates[col]
            jy = ystates[col]
            jz = zstates[col]
            for row in 1:col
                ix = xstates[row]
                iy = ystates[row]
                iz = zstates[row]
                value = 0.0
                for term in 1:nterms
                    value +=
                        Float64(term_coefficients[term]) *
                        Float64(operator_terms_x[term, ix, jx]) *
                        Float64(operator_terms_y[term, iy, jy]) *
                        Float64(operator_terms_z[term, iz, jz])
                end
                workspace[row, col] = value
                workspace[col, row] = value
            end
        end
    else
        @inbounds for row in 1:nsupport
            ix = xstates[row]
            iy = ystates[row]
            iz = zstates[row]
            for col in 1:nsupport
                value = 0.0
                for term in 1:nterms
                    value +=
                        Float64(term_coefficients[term]) *
                        Float64(operator_terms_x[term, ix, xstates[col]]) *
                        Float64(operator_terms_y[term, iy, ystates[col]]) *
                        Float64(operator_terms_z[term, iz, zstates[col]])
                end
                workspace[row, col] = value
            end
        end
    end
    return workspace
end

function _nested_fill_symmetric_support_product_matrix!(
    workspace::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    operator_x::AbstractMatrix{<:Real},
    operator_y::AbstractMatrix{<:Real},
    operator_z::AbstractMatrix{<:Real},
)
    nsupport = length(support_axes.x)
    size(workspace) == (nsupport, nsupport) || throw(
        ArgumentError("nested support workspace must have size ($(nsupport), $(nsupport))"),
    )
    xstates = support_axes.x
    ystates = support_axes.y
    zstates = support_axes.z
    @inbounds for col in 1:nsupport
        jx = xstates[col]
        jy = ystates[col]
        jz = zstates[col]
        for row in 1:col
            value =
                Float64(operator_x[xstates[row], jx]) *
                Float64(operator_y[ystates[row], jy]) *
                Float64(operator_z[zstates[row], jz])
            workspace[row, col] = value
            workspace[col, row] = value
        end
    end
    return workspace
end

function _nested_fill_support_product_matrix_chunk!(
    workspace::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    row_range::UnitRange{Int},
    operator_x::AbstractMatrix{<:Real},
    operator_y::AbstractMatrix{<:Real},
    operator_z::AbstractMatrix{<:Real},
)
    nsupport = length(support_axes.x)
    size(workspace) == (length(row_range), nsupport) || throw(
        ArgumentError("nested support chunk workspace must have size ($(length(row_range)), $(nsupport))"),
    )
    xstates = support_axes.x
    ystates = support_axes.y
    zstates = support_axes.z
    @inbounds for (local_row, row) in enumerate(row_range)
        ix = xstates[row]
        iy = ystates[row]
        iz = zstates[row]
        for col in 1:nsupport
            workspace[local_row, col] =
                Float64(operator_x[ix, xstates[col]]) *
                Float64(operator_y[iy, ystates[col]]) *
                Float64(operator_z[iz, zstates[col]])
        end
    end
    return workspace
end

function _nested_fill_support_weighted_term_sum_matrix_chunk!(
    workspace::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    row_range::UnitRange{Int},
    term_coefficients::AbstractVector{<:Real},
    operator_terms_x::Array{Float64,3},
    operator_terms_y::Array{Float64,3},
    operator_terms_z::Array{Float64,3},
)
    nsupport = length(support_axes.x)
    size(workspace) == (length(row_range), nsupport) || throw(
        ArgumentError("nested support weighted term-sum chunk workspace must have size ($(length(row_range)), $(nsupport))"),
    )
    nterms = size(operator_terms_x, 1)
    nterms == size(operator_terms_y, 1) == size(operator_terms_z, 1) || throw(
        ArgumentError("nested support weighted term sum requires matching term counts"),
    )
    length(term_coefficients) == nterms || throw(
        DimensionMismatch("nested support weighted term sum requires one coefficient per term slice"),
    )
    xstates = support_axes.x
    ystates = support_axes.y
    zstates = support_axes.z
    @inbounds for (local_row, row) in enumerate(row_range)
        ix = xstates[row]
        iy = ystates[row]
        iz = zstates[row]
        for col in 1:nsupport
            value = 0.0
            for term in 1:nterms
                value +=
                    Float64(term_coefficients[term]) *
                    Float64(operator_terms_x[term, ix, xstates[col]]) *
                    Float64(operator_terms_y[term, iy, ystates[col]]) *
                    Float64(operator_terms_z[term, iz, zstates[col]])
            end
            workspace[local_row, col] = value
        end
    end
    return workspace
end

function _nested_support_reference_weighted_term_sum(
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::AbstractMatrix{<:Real},
    support_workspace::AbstractMatrix{<:Real},
    contraction_scratch::AbstractMatrix{<:Real},
    term_coefficients::AbstractVector{<:Real},
    operator_terms_x::Array{Float64,3},
    operator_terms_y::Array{Float64,3},
    operator_terms_z::Array{Float64,3},
    sum_fill_label::AbstractString,
    project_label::AbstractString;
    assume_symmetric::Bool = false,
)
    nfixed = size(support_coefficients, 2)
    destination = Matrix{Float64}(undef, nfixed, nfixed)
    @timeg sum_fill_label begin
        _nested_fill_support_weighted_term_sum_matrix!(
            support_workspace,
            support_axes,
            term_coefficients,
            operator_terms_x,
            operator_terms_y,
            operator_terms_z;
            assume_symmetric = assume_symmetric,
        )
    end
    @timeg project_label begin
        mul!(contraction_scratch, transpose(support_coefficients), support_workspace)
        mul!(destination, contraction_scratch, support_coefficients, 1.0, 0.0)
    end
    return destination
end

function _nested_support_reference_weighted_term_sum(
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::SparseArrays.SparseMatrixCSC{Float64,Int},
    _support_workspace::AbstractMatrix{<:Real},
    _contraction_scratch::AbstractMatrix{<:Real},
    term_coefficients::AbstractVector{<:Real},
    operator_terms_x::Array{Float64,3},
    operator_terms_y::Array{Float64,3},
    operator_terms_z::Array{Float64,3},
    sum_fill_label::AbstractString,
    project_label::AbstractString;
    assume_symmetric::Bool = false,
)
    assume_symmetric
    nsupport = length(support_axes.x)
    nfixed = size(support_coefficients, 2)
    destination = Matrix{Float64}(undef, nfixed, nfixed)
    chunk_rows = _nested_support_reference_chunk_row_count(support_coefficients, nsupport, nfixed)
    workspace_chunk = Matrix{Float64}(undef, chunk_rows, nsupport)
    contraction_chunk = Matrix{Float64}(undef, chunk_rows, nfixed)
    first_chunk = true
    row_start = 1
    while row_start <= nsupport
        row_stop = min(nsupport, row_start + chunk_rows - 1)
        row_range = row_start:row_stop
        workspace_view = @view(workspace_chunk[1:length(row_range), :])
        contraction_view = @view(contraction_chunk[1:length(row_range), :])
        @timeg sum_fill_label begin
            _nested_fill_support_weighted_term_sum_matrix_chunk!(
                workspace_view,
                support_axes,
                row_range,
                term_coefficients,
                operator_terms_x,
                operator_terms_y,
                operator_terms_z,
            )
        end
        @timeg project_label begin
            mul!(contraction_view, workspace_view, support_coefficients)
            support_coefficients_chunk = support_coefficients[row_range, :]
            mul!(
                destination,
                transpose(support_coefficients_chunk),
                contraction_view,
                1.0,
                first_chunk ? 0.0 : 1.0,
            )
        end
        first_chunk = false
        row_start = row_stop + 1
    end
    return destination
end

function _nested_support_reference_gaussian_sum(
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::AbstractMatrix{<:Real},
    support_workspace::AbstractMatrix{<:Real},
    contraction_scratch::AbstractMatrix{<:Real},
    term_coefficients::AbstractVector{<:Real},
    operator_terms_x::Array{Float64,3},
    operator_terms_y::Array{Float64,3},
    operator_terms_z::Array{Float64,3},
)
    return _nested_support_reference_weighted_term_sum(
        support_axes,
        support_coefficients,
        support_workspace,
        contraction_scratch,
        term_coefficients,
        operator_terms_x,
        operator_terms_y,
        operator_terms_z,
        "diatomic.packet.gaussian_terms.sum_fill",
        "diatomic.packet.gaussian_terms.project";
        assume_symmetric = true,
    )
end

function _nested_support_reference_pair_sum(
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::AbstractMatrix{<:Real},
    support_workspace::AbstractMatrix{<:Real},
    contraction_scratch::AbstractMatrix{<:Real},
    term_coefficients::AbstractVector{<:Real},
    operator_terms_x::Array{Float64,3},
    operator_terms_y::Array{Float64,3},
    operator_terms_z::Array{Float64,3},
)
    return _nested_support_reference_weighted_term_sum(
        support_axes,
        support_coefficients,
        support_workspace,
        contraction_scratch,
        term_coefficients,
        operator_terms_x,
        operator_terms_y,
        operator_terms_z,
        "diatomic.packet.pair_terms.sum_fill",
        "diatomic.packet.pair_terms.project";
        assume_symmetric = true,
    )
end

function _nested_contract_support_product_sparse!(
    destination::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::SparseArrays.SparseMatrixCSC{Float64,Int},
    operator_x::AbstractMatrix{<:Real},
    operator_y::AbstractMatrix{<:Real},
    operator_z::AbstractMatrix{<:Real};
    alpha::Float64 = 1.0,
    beta::Float64 = 0.0,
)
    nsupport = length(support_axes.x)
    nfixed = size(support_coefficients, 2)
    size(destination) == (nfixed, nfixed) || throw(
        ArgumentError("nested support contraction destination must have size ($(nfixed), $(nfixed))"),
    )
    chunk_rows = _nested_support_reference_chunk_row_count(support_coefficients, nsupport, nfixed)
    workspace_chunk = Matrix{Float64}(undef, chunk_rows, nsupport)
    contraction_chunk = Matrix{Float64}(undef, chunk_rows, nfixed)
    first_chunk = true
    row_start = 1
    while row_start <= nsupport
        row_stop = min(nsupport, row_start + chunk_rows - 1)
        row_range = row_start:row_stop
        workspace_view = @view(workspace_chunk[1:length(row_range), :])
        contraction_view = @view(contraction_chunk[1:length(row_range), :])
        _nested_fill_support_product_matrix_chunk!(
            workspace_view,
            support_axes,
            row_range,
            operator_x,
            operator_y,
            operator_z,
        )
        mul!(contraction_view, workspace_view, support_coefficients)
        support_coefficients_chunk = support_coefficients[row_range, :]
        mul!(
            destination,
            transpose(support_coefficients_chunk),
            contraction_view,
            alpha,
            first_chunk ? beta : 1.0,
        )
        first_chunk = false
        row_start = row_stop + 1
    end
    return destination
end

function _nested_contract_support_product!(
    destination::AbstractMatrix{<:Real},
    workspace::AbstractMatrix{<:Real},
    contraction_scratch::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::AbstractMatrix{<:Real},
    operator_x::AbstractMatrix{<:Real},
    operator_y::AbstractMatrix{<:Real},
    operator_z::AbstractMatrix{<:Real};
    alpha::Float64 = 1.0,
    beta::Float64 = 0.0,
    assume_symmetric::Bool = false,
)
    nsupport = length(support_axes.x)
    nfixed = size(support_coefficients, 2)
    size(destination) == (nfixed, nfixed) || throw(
        ArgumentError("nested support contraction destination must have size ($(nfixed), $(nfixed))"),
    )
    size(workspace) == (nsupport, nsupport) || throw(
        ArgumentError("nested support contraction workspace must have size ($(nsupport), $(nsupport))"),
    )
    size(contraction_scratch) == (nfixed, nsupport) || throw(
        ArgumentError("nested support contraction scratch must have size ($(nfixed), $(nsupport))"),
    )
    if assume_symmetric
        _nested_fill_symmetric_support_product_matrix!(
            workspace,
            support_axes,
            operator_x,
            operator_y,
            operator_z,
        )
    else
        _nested_fill_support_product_matrix!(
            workspace,
            support_axes,
            operator_x,
            operator_y,
            operator_z,
        )
    end
    mul!(contraction_scratch, transpose(support_coefficients), workspace)
    mul!(destination, contraction_scratch, support_coefficients, alpha, beta)
    return destination
end

function _nested_contract_support_product!(
    destination::AbstractMatrix{<:Real},
    _workspace::AbstractMatrix{<:Real},
    _contraction_scratch::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::SparseArrays.SparseMatrixCSC{Float64,Int},
    operator_x::AbstractMatrix{<:Real},
    operator_y::AbstractMatrix{<:Real},
    operator_z::AbstractMatrix{<:Real};
    alpha::Float64 = 1.0,
    beta::Float64 = 0.0,
    assume_symmetric::Bool = false,
)
    assume_symmetric
    return _nested_contract_support_product_sparse!(
        destination,
        support_axes,
        support_coefficients,
        operator_x,
        operator_y,
        operator_z;
        alpha = alpha,
        beta = beta,
    )
end

function _nested_contract_sum_of_support_products!(
    destination::AbstractMatrix{<:Real},
    workspace::AbstractMatrix{<:Real},
    contraction_scratch::AbstractMatrix{<:Real},
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::AbstractMatrix{<:Real},
    terms;
    beta::Float64 = 0.0,
    assume_symmetric::Bool = false,
)
    isempty(terms) && return (iszero(beta) ? fill!(destination, 0.0) : rmul!(destination, beta))
    first_term = true
    for term in terms
        _nested_contract_support_product!(
            destination,
            workspace,
            contraction_scratch,
            support_axes,
            support_coefficients,
            term[1],
            term[2],
            term[3];
            alpha = 1.0,
            beta = first_term ? beta : 1.0,
            assume_symmetric = assume_symmetric,
        )
        first_term = false
    end
    return destination
end

function _nested_support_weights(
    support_states::AbstractVector{<:NTuple{3,Int}},
    weights_x::AbstractVector{<:Real},
    weights_y::AbstractVector{<:Real},
    weights_z::AbstractVector{<:Real},
)
    weights = zeros(Float64, length(support_states))
    for (index, state) in enumerate(support_states)
        ix, iy, iz = state
        weights[index] =
            Float64(weights_x[ix]) *
            Float64(weights_y[iy]) *
            Float64(weights_z[iz])
    end
    return weights
end

function _nested_weight_aware_pair_terms(
    bundles::_CartesianNestedAxisBundles3D,
    support_states::AbstractVector{<:NTuple{3,Int}},
    support_axes::_CartesianNestedSupportAxes3D,
    support_coefficients::AbstractMatrix{<:Real},
    support_workspace::AbstractMatrix{<:Real},
    contraction_scratch::AbstractMatrix{<:Real},
    ;
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
)
    pgdg_x = _nested_axis_pgdg(bundles, :x)
    pgdg_y = _nested_axis_pgdg(bundles, :y)
    pgdg_z = _nested_axis_pgdg(bundles, :z)
    nterms = size(pgdg_x.pair_factor_terms, 1)
    nterms == size(pgdg_y.pair_factor_terms, 1) == size(pgdg_z.pair_factor_terms, 1) || throw(
        ArgumentError("mixed-axis nested IDA transfer requires the same Gaussian expansion term count on all axes"),
    )
    nfixed = size(support_coefficients, 2)
    fixed_weights = @timeg "diatomic.packet.pair_terms.weights" begin
        support_weights = _nested_support_weights(
            support_states,
            pgdg_x.weights,
            pgdg_y.weights,
            pgdg_z.weights,
        )
        fixed_weights_local = vec(transpose(support_coefficients) * support_weights)
        all(isfinite, fixed_weights_local) || throw(
            ArgumentError("mixed-axis nested fixed-block IDA transfer requires finite contracted integral weights"),
        )
        minimum(fixed_weights_local) > 0.0 || throw(
            ArgumentError("mixed-axis nested fixed-block IDA transfer requires positive contracted integral weights"),
        )
        fixed_weights_local
    end
    weighted_support_coefficients = @timeg "diatomic.packet.pair_terms.coefficients" begin
        support_coefficients .* reshape(1.0 ./ fixed_weights, 1, :)
    end

    raw_pair_terms_x = pgdg_x.pair_factor_terms_raw
    raw_pair_terms_y = pgdg_y.pair_factor_terms_raw
    raw_pair_terms_z = pgdg_z.pair_factor_terms_raw
    isnothing(term_coefficients) && throw(
        ArgumentError("nested pair-factor sums require explicit term coefficients"),
    )
    pair_sum = _nested_support_reference_pair_sum(
        support_axes,
        weighted_support_coefficients,
        support_workspace,
        contraction_scratch,
        term_coefficients,
        raw_pair_terms_x,
        raw_pair_terms_y,
        raw_pair_terms_z,
    )

    return (
        weights = fixed_weights,
        pair_sum = pair_sum,
    )
end

function _nested_shell_packet(
    bundles::_CartesianNestedAxisBundles3D,
    coefficient_matrix::AbstractMatrix{<:Real},
    support_indices::AbstractVector{Int},
    ;
    packet_kernel::Symbol = :support_reference,
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
    verify_factorized_reconstruction::Bool = true,
)
    return @timeg "diatomic.packet.total" begin
        packet_kernel, pgdg_x, pgdg_y, pgdg_z, support_states, nshell, nsupport, nterms, support_axes, support_coefficients, factorized_basis, factorized_base_tables_x, factorized_base_tables_y, factorized_base_tables_z, support_workspace, contraction_scratch = @timeg "diatomic.packet.setup" begin
            packet_kernel = _nested_normalize_packet_kernel(packet_kernel)
            dims = _nested_axis_lengths(bundles)
            pgdg_x = _nested_axis_pgdg(bundles, :x)
            pgdg_y = _nested_axis_pgdg(bundles, :y)
            pgdg_z = _nested_axis_pgdg(bundles, :z)
            support_states = [_cartesian_unflat_index(index, dims) for index in support_indices]
            nshell = size(coefficient_matrix, 2)
            nsupport = length(support_states)
            nterms = size(pgdg_x.gaussian_factor_terms, 1)
            nterms == size(pgdg_y.gaussian_factor_terms, 1) == size(pgdg_z.gaussian_factor_terms, 1) || throw(
                ArgumentError("mixed-axis nested shell packets require the same Gaussian expansion term count on all axes"),
            )
            support_axes = packet_kernel == :support_reference ? _nested_support_axes(support_states) : nothing
            support_coefficients =
                packet_kernel == :support_reference ?
                _nested_support_coefficient_slice(coefficient_matrix, support_indices) :
                nothing
            factorized_basis = if packet_kernel == :factorized_direct
                @timeg "diatomic.packet.setup.factorized_basis" begin
                    _nested_extract_factorized_basis(
                        coefficient_matrix,
                        dims;
                        timing_prefix = "diatomic.packet.setup.factorized_basis",
                        verify_reconstruction = verify_factorized_reconstruction,
                    )
                end
            else
                nothing
            end
            factorized_base_tables_x = if packet_kernel == :factorized_direct
                @timeg "diatomic.packet.setup.base_tables.x" begin
                    _nested_factorized_axis_base_tables(
                        factorized_basis.x_functions,
                        pgdg_x.overlap,
                        pgdg_x.kinetic,
                        pgdg_x.position,
                        pgdg_x.x2,
                    )
                end
            else
                nothing
            end
            factorized_base_tables_y = if packet_kernel == :factorized_direct
                @timeg "diatomic.packet.setup.base_tables.y" begin
                    _nested_factorized_axis_base_tables(
                        factorized_basis.y_functions,
                        pgdg_y.overlap,
                        pgdg_y.kinetic,
                        pgdg_y.position,
                        pgdg_y.x2,
                    )
                end
            else
                nothing
            end
            factorized_base_tables_z = if packet_kernel == :factorized_direct
                @timeg "diatomic.packet.setup.base_tables.z" begin
                    _nested_factorized_axis_base_tables(
                        factorized_basis.z_functions,
                        pgdg_z.overlap,
                        pgdg_z.kinetic,
                        pgdg_z.position,
                        pgdg_z.x2,
                    )
                end
            else
                nothing
            end
            support_workspace, contraction_scratch =
                packet_kernel == :support_reference ?
                _nested_support_reference_workspaces(support_coefficients, nsupport, nshell) :
                (Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, 0, 0))
            (
                packet_kernel,
                pgdg_x,
                pgdg_y,
                pgdg_z,
                support_states,
                nshell,
                nsupport,
                nterms,
                support_axes,
                support_coefficients,
                factorized_basis,
                factorized_base_tables_x,
                factorized_base_tables_y,
                factorized_base_tables_z,
                support_workspace,
                contraction_scratch,
            )
        end

        overlap = @timeg "diatomic.packet.base.overlap" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_product_matrix(
                factorized_basis,
                factorized_base_tables_x.overlap,
                factorized_base_tables_y.overlap,
                factorized_base_tables_z.overlap,
            ) :
            begin
                overlap_local = Matrix{Float64}(undef, nshell, nshell)
                _nested_contract_support_product!(
                    overlap_local,
                    support_workspace,
                    contraction_scratch,
                    support_axes,
                    support_coefficients,
                    pgdg_x.overlap,
                    pgdg_y.overlap,
                    pgdg_z.overlap;
                    beta = 0.0,
                    assume_symmetric = true,
                )
                overlap_local
            end
        end

        kinetic = @timeg "diatomic.packet.base.kinetic" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_sum_of_products(
                factorized_basis,
                (
                    (factorized_base_tables_x.kinetic, factorized_base_tables_y.overlap, factorized_base_tables_z.overlap),
                    (factorized_base_tables_x.overlap, factorized_base_tables_y.kinetic, factorized_base_tables_z.overlap),
                    (factorized_base_tables_x.overlap, factorized_base_tables_y.overlap, factorized_base_tables_z.kinetic),
                ),
            ) :
            begin
                kinetic_local = Matrix{Float64}(undef, nshell, nshell)
                _nested_contract_sum_of_support_products!(
                    kinetic_local,
                    support_workspace,
                    contraction_scratch,
                    support_axes,
                    support_coefficients,
                    (
                        (pgdg_x.kinetic, pgdg_y.overlap, pgdg_z.overlap),
                        (pgdg_x.overlap, pgdg_y.kinetic, pgdg_z.overlap),
                        (pgdg_x.overlap, pgdg_y.overlap, pgdg_z.kinetic),
                    );
                    beta = 0.0,
                    assume_symmetric = true,
                )
                kinetic_local
            end
        end

        position_x = @timeg "diatomic.packet.base.position_x" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_product_matrix(
                factorized_basis,
                factorized_base_tables_x.position,
                factorized_base_tables_y.overlap,
                factorized_base_tables_z.overlap,
            ) :
            begin
                position_x_local = Matrix{Float64}(undef, nshell, nshell)
                _nested_contract_support_product!(
                    position_x_local,
                    support_workspace,
                    contraction_scratch,
                    support_axes,
                    support_coefficients,
                    pgdg_x.position,
                    pgdg_y.overlap,
                    pgdg_z.overlap;
                    beta = 0.0,
                    assume_symmetric = true,
                )
                position_x_local
            end
        end

        position_y = @timeg "diatomic.packet.base.position_y" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_product_matrix(
                factorized_basis,
                factorized_base_tables_x.overlap,
                factorized_base_tables_y.position,
                factorized_base_tables_z.overlap,
            ) :
            begin
                position_y_local = Matrix{Float64}(undef, nshell, nshell)
                _nested_contract_support_product!(
                    position_y_local,
                    support_workspace,
                    contraction_scratch,
                    support_axes,
                    support_coefficients,
                    pgdg_x.overlap,
                    pgdg_y.position,
                    pgdg_z.overlap;
                    beta = 0.0,
                    assume_symmetric = true,
                )
                position_y_local
            end
        end

        position_z = @timeg "diatomic.packet.base.position_z" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_product_matrix(
                factorized_basis,
                factorized_base_tables_x.overlap,
                factorized_base_tables_y.overlap,
                factorized_base_tables_z.position,
            ) :
            begin
                position_z_local = Matrix{Float64}(undef, nshell, nshell)
                _nested_contract_support_product!(
                    position_z_local,
                    support_workspace,
                    contraction_scratch,
                    support_axes,
                    support_coefficients,
                    pgdg_x.overlap,
                    pgdg_y.overlap,
                    pgdg_z.position;
                    beta = 0.0,
                    assume_symmetric = true,
                )
                position_z_local
            end
        end

        x2_x = @timeg "diatomic.packet.base.x2_x" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_product_matrix(
                factorized_basis,
                factorized_base_tables_x.x2,
                factorized_base_tables_y.overlap,
                factorized_base_tables_z.overlap,
            ) :
            begin
                x2_x_local = Matrix{Float64}(undef, nshell, nshell)
                _nested_contract_support_product!(
                    x2_x_local,
                    support_workspace,
                    contraction_scratch,
                    support_axes,
                    support_coefficients,
                    pgdg_x.x2,
                    pgdg_y.overlap,
                    pgdg_z.overlap;
                    beta = 0.0,
                    assume_symmetric = true,
                )
                x2_x_local
            end
        end

        x2_y = @timeg "diatomic.packet.base.x2_y" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_product_matrix(
                factorized_basis,
                factorized_base_tables_x.overlap,
                factorized_base_tables_y.x2,
                factorized_base_tables_z.overlap,
            ) :
            begin
                x2_y_local = Matrix{Float64}(undef, nshell, nshell)
                _nested_contract_support_product!(
                    x2_y_local,
                    support_workspace,
                    contraction_scratch,
                    support_axes,
                    support_coefficients,
                    pgdg_x.overlap,
                    pgdg_y.x2,
                    pgdg_z.overlap;
                    beta = 0.0,
                    assume_symmetric = true,
                )
                x2_y_local
            end
        end

        x2_z = @timeg "diatomic.packet.base.x2_z" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_product_matrix(
                factorized_basis,
                factorized_base_tables_x.overlap,
                factorized_base_tables_y.overlap,
                factorized_base_tables_z.x2,
            ) :
            begin
                x2_z_local = Matrix{Float64}(undef, nshell, nshell)
                _nested_contract_support_product!(
                    x2_z_local,
                    support_workspace,
                    contraction_scratch,
                    support_axes,
                    support_coefficients,
                    pgdg_x.overlap,
                    pgdg_y.overlap,
                    pgdg_z.x2;
                    beta = 0.0,
                    assume_symmetric = true,
                )
                x2_z_local
            end
        end

        pair_data = @timeg "diatomic.packet.pair_terms" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_weight_aware_pair_terms(
                factorized_basis,
                pgdg_x.weights,
                pgdg_y.weights,
                pgdg_z.weights,
                pgdg_x.pair_factor_terms_raw,
                pgdg_y.pair_factor_terms_raw,
                pgdg_z.pair_factor_terms_raw,
                term_coefficients = term_coefficients,
            ) :
            _nested_weight_aware_pair_terms(
                bundles,
                support_states,
                support_axes,
                support_coefficients,
                support_workspace,
                contraction_scratch,
                term_coefficients = term_coefficients,
            )
        end
        gaussian_sum = @timeg "diatomic.packet.gaussian_terms" begin
            packet_kernel == :factorized_direct ?
            _nested_factorized_gaussian_terms(
                factorized_basis,
                pgdg_x.gaussian_factor_terms,
                pgdg_y.gaussian_factor_terms,
                pgdg_z.gaussian_factor_terms,
                term_coefficients = term_coefficients,
            ) :
            begin
                isnothing(term_coefficients) && throw(
                    ArgumentError("nested Gaussian-factor sums require explicit term coefficients"),
                )
                _nested_support_reference_gaussian_sum(
                    support_axes,
                    support_coefficients,
                    support_workspace,
                    contraction_scratch,
                    term_coefficients,
                    pgdg_x.gaussian_factor_terms,
                    pgdg_y.gaussian_factor_terms,
                    pgdg_z.gaussian_factor_terms,
                )
            end
        end

        (
            packet = _CartesianNestedShellPacket3D(
                overlap,
                kinetic,
                position_x,
                position_y,
                position_z,
                x2_x,
                x2_y,
                x2_z,
                pair_data.weights,
                gaussian_sum,
                pair_data.pair_sum,
            ),
            support_states = support_states,
        )
    end
end

function _nested_shell_support_indices(
    faces::AbstractVector{<:_CartesianNestedFace3D},
)
    support = Int[]
    seen = Set{Int}()
    for face in faces
        for index in face.support_indices
            if index in seen
                throw(ArgumentError("nested shell assembly requires disjoint face interiors"))
            end
            push!(support, index)
            push!(seen, index)
        end
    end
    sort!(support)
    return support
end

function _nested_complete_shell_support_indices(
    faces::AbstractVector{<:_CartesianNestedFace3D},
    edges::AbstractVector{<:_CartesianNestedEdge3D},
    corners::AbstractVector{<:_CartesianNestedCorner3D},
)
    support = Int[]
    seen = Set{Int}()
    for piece in Iterators.flatten((faces, edges, corners))
        for index in piece.support_indices
            if index in seen
                throw(ArgumentError("nested complete shell assembly requires disjoint face, edge, and corner supports"))
            end
            push!(support, index)
            push!(seen, index)
        end
    end
    sort!(support)
    return support
end

function _nested_rectangular_shell(
    bundles::_CartesianNestedAxisBundles3D,
    x_interval::UnitRange{Int},
    y_interval::UnitRange{Int},
    z_interval::UnitRange{Int};
    retain_xy::Tuple{Int,Int},
    retain_xz::Tuple{Int,Int},
    retain_yz::Tuple{Int,Int},
    x_fixed::Tuple{Int,Int} = (1, _nested_axis_lengths(bundles)[1]),
    y_fixed::Tuple{Int,Int} = (1, _nested_axis_lengths(bundles)[2]),
    z_fixed::Tuple{Int,Int} = (1, _nested_axis_lengths(bundles)[3]),
    enforce_symmetric_odd::Bool = true,
    packet_kernel::Symbol = :support_reference,
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
    verify_factorized_reconstruction::Bool = true,
)
    dims = _nested_axis_lengths(bundles)
    side_x_xy = _nested_doside_1d(
        _nested_axis_pgdg(bundles, :x),
        x_interval,
        retain_xy[1];
        enforce_symmetric_odd = enforce_symmetric_odd,
    )
    side_y_xy = _nested_doside_1d(
        _nested_axis_pgdg(bundles, :y),
        y_interval,
        retain_xy[2];
        enforce_symmetric_odd = enforce_symmetric_odd,
    )
    side_x_xz = _nested_doside_1d(
        _nested_axis_pgdg(bundles, :x),
        x_interval,
        retain_xz[1];
        enforce_symmetric_odd = enforce_symmetric_odd,
    )
    side_z_xz = _nested_doside_1d(
        _nested_axis_pgdg(bundles, :z),
        z_interval,
        retain_xz[2];
        enforce_symmetric_odd = enforce_symmetric_odd,
    )
    side_y_yz = _nested_doside_1d(
        _nested_axis_pgdg(bundles, :y),
        y_interval,
        retain_yz[1];
        enforce_symmetric_odd = enforce_symmetric_odd,
    )
    side_z_yz = _nested_doside_1d(
        _nested_axis_pgdg(bundles, :z),
        z_interval,
        retain_yz[2];
        enforce_symmetric_odd = enforce_symmetric_odd,
    )

    faces = _CartesianNestedFace3D[
        _nested_face_product(:xy, :low, side_x_xy, side_y_xy, z_fixed[1], dims),
        _nested_face_product(:xy, :high, side_x_xy, side_y_xy, z_fixed[2], dims),
        _nested_face_product(:xz, :low, side_x_xz, side_z_xz, y_fixed[1], dims),
        _nested_face_product(:xz, :high, side_x_xz, side_z_xz, y_fixed[2], dims),
        _nested_face_product(:yz, :low, side_y_yz, side_z_yz, x_fixed[1], dims),
        _nested_face_product(:yz, :high, side_y_yz, side_z_yz, x_fixed[2], dims),
    ]

    coefficient_blocks = AbstractMatrix{Float64}[face.coefficient_matrix for face in faces]
    coefficient_matrix = _nested_hcat_coefficient_maps(coefficient_blocks)
    face_column_ranges = UnitRange{Int}[]
    column_start = 1
    for face in faces
        ncols = size(face.coefficient_matrix, 2)
        push!(face_column_ranges, column_start:(column_start + ncols - 1))
        column_start += ncols
    end

    support_indices = _nested_shell_support_indices(faces)
    shell_data = _nested_shell_packet(
        bundles,
        coefficient_matrix,
        support_indices,
        packet_kernel = packet_kernel,
        term_coefficients = term_coefficients,
        verify_factorized_reconstruction = verify_factorized_reconstruction,
    )
    return _CartesianNestedShell3D(
        faces,
        face_column_ranges,
        coefficient_matrix,
        support_indices,
        shell_data.support_states,
        shell_data.packet,
    )
end

function _nested_complete_rectangular_shell(
    bundles::_CartesianNestedAxisBundles3D,
    x_interval::UnitRange{Int},
    y_interval::UnitRange{Int},
    z_interval::UnitRange{Int};
    retain_xy::Tuple{Int,Int},
    retain_xz::Tuple{Int,Int},
    retain_yz::Tuple{Int,Int},
    retain_x_edge::Int = 3,
    retain_y_edge::Int = 3,
    retain_z_edge::Int = 3,
    x_fixed::Tuple{Int,Int} = (1, _nested_axis_lengths(bundles)[1]),
    y_fixed::Tuple{Int,Int} = (1, _nested_axis_lengths(bundles)[2]),
    z_fixed::Tuple{Int,Int} = (1, _nested_axis_lengths(bundles)[3]),
    enforce_symmetric_odd::Bool = true,
    packet_kernel::Symbol = :support_reference,
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
    verify_factorized_reconstruction::Bool = true,
)
    dims = _nested_axis_lengths(bundles)
    shell_faces, edges, corners, coefficient_matrix, face_column_ranges, edge_column_ranges, corner_column_ranges, support_indices = @timeg "shell_layer.nonpacket" begin
        shell_faces = _nested_rectangular_shell(
            bundles,
            x_interval,
            y_interval,
            z_interval;
            retain_xy = retain_xy,
            retain_xz = retain_xz,
            retain_yz = retain_yz,
            x_fixed = x_fixed,
            y_fixed = y_fixed,
            z_fixed = z_fixed,
            enforce_symmetric_odd = enforce_symmetric_odd,
            packet_kernel = packet_kernel,
            term_coefficients = term_coefficients,
            verify_factorized_reconstruction = verify_factorized_reconstruction,
        )

        side_x_edge = _nested_doside_1d(
            _nested_axis_pgdg(bundles, :x),
            x_interval,
            retain_x_edge;
            enforce_symmetric_odd = enforce_symmetric_odd,
        )
        side_y_edge = _nested_doside_1d(
            _nested_axis_pgdg(bundles, :y),
            y_interval,
            retain_y_edge;
            enforce_symmetric_odd = enforce_symmetric_odd,
        )
        side_z_edge = _nested_doside_1d(
            _nested_axis_pgdg(bundles, :z),
            z_interval,
            retain_z_edge;
            enforce_symmetric_odd = enforce_symmetric_odd,
        )

        edges = _CartesianNestedEdge3D[
            _nested_edge_product(:x, (:low, :low), side_x_edge, (y_fixed[1], z_fixed[1]), dims),
            _nested_edge_product(:x, (:low, :high), side_x_edge, (y_fixed[1], z_fixed[2]), dims),
            _nested_edge_product(:x, (:high, :low), side_x_edge, (y_fixed[2], z_fixed[1]), dims),
            _nested_edge_product(:x, (:high, :high), side_x_edge, (y_fixed[2], z_fixed[2]), dims),
            _nested_edge_product(:y, (:low, :low), side_y_edge, (x_fixed[1], z_fixed[1]), dims),
            _nested_edge_product(:y, (:low, :high), side_y_edge, (x_fixed[1], z_fixed[2]), dims),
            _nested_edge_product(:y, (:high, :low), side_y_edge, (x_fixed[2], z_fixed[1]), dims),
            _nested_edge_product(:y, (:high, :high), side_y_edge, (x_fixed[2], z_fixed[2]), dims),
            _nested_edge_product(:z, (:low, :low), side_z_edge, (x_fixed[1], y_fixed[1]), dims),
            _nested_edge_product(:z, (:low, :high), side_z_edge, (x_fixed[1], y_fixed[2]), dims),
            _nested_edge_product(:z, (:high, :low), side_z_edge, (x_fixed[2], y_fixed[1]), dims),
            _nested_edge_product(:z, (:high, :high), side_z_edge, (x_fixed[2], y_fixed[2]), dims),
        ]

        corners = _CartesianNestedCorner3D[
            _nested_corner_piece((:low, :low, :low), (x_fixed[1], y_fixed[1], z_fixed[1]), dims),
            _nested_corner_piece((:low, :low, :high), (x_fixed[1], y_fixed[1], z_fixed[2]), dims),
            _nested_corner_piece((:low, :high, :low), (x_fixed[1], y_fixed[2], z_fixed[1]), dims),
            _nested_corner_piece((:low, :high, :high), (x_fixed[1], y_fixed[2], z_fixed[2]), dims),
            _nested_corner_piece((:high, :low, :low), (x_fixed[2], y_fixed[1], z_fixed[1]), dims),
            _nested_corner_piece((:high, :low, :high), (x_fixed[2], y_fixed[1], z_fixed[2]), dims),
            _nested_corner_piece((:high, :high, :low), (x_fixed[2], y_fixed[2], z_fixed[1]), dims),
            _nested_corner_piece((:high, :high, :high), (x_fixed[2], y_fixed[2], z_fixed[2]), dims),
        ]

        coefficient_blocks = AbstractMatrix{Float64}[face.coefficient_matrix for face in shell_faces.faces]
        append!(coefficient_blocks, [edge.coefficient_matrix for edge in edges])
        append!(coefficient_blocks, [corner.coefficient_matrix for corner in corners])
        coefficient_matrix = _nested_hcat_coefficient_maps(coefficient_blocks)

        face_column_ranges = shell_faces.face_column_ranges
        edge_column_ranges = UnitRange{Int}[]
        column_start = size(shell_faces.coefficient_matrix, 2) + 1
        for edge in edges
            ncols = size(edge.coefficient_matrix, 2)
            push!(edge_column_ranges, column_start:(column_start + ncols - 1))
            column_start += ncols
        end
        corner_column_ranges = UnitRange{Int}[]
        for corner in corners
            ncols = size(corner.coefficient_matrix, 2)
            push!(corner_column_ranges, column_start:(column_start + ncols - 1))
            column_start += ncols
        end

        support_indices = _nested_complete_shell_support_indices(shell_faces.faces, edges, corners)
        (
            shell_faces,
            edges,
            corners,
            coefficient_matrix,
            face_column_ranges,
            edge_column_ranges,
            corner_column_ranges,
            support_indices,
        )
    end
    shell_data = _nested_shell_packet(
        bundles,
        coefficient_matrix,
        support_indices,
        packet_kernel = packet_kernel,
        term_coefficients = term_coefficients,
        verify_factorized_reconstruction = verify_factorized_reconstruction,
    )
    provenance = _nested_complete_shell_provenance(
        x_interval,
        y_interval,
        z_interval,
        x_fixed,
        y_fixed,
        z_fixed,
        size(coefficient_matrix, 2),
    )

    return _CartesianNestedCompleteShell3D(
        shell_faces.faces,
        face_column_ranges,
        edges,
        edge_column_ranges,
        corners,
        corner_column_ranges,
        coefficient_matrix,
        support_indices,
        shell_data.support_states,
        shell_data.packet,
        provenance,
    )
end

function _nested_shell_sequence(
    bundles::_CartesianNestedAxisBundles3D,
    x_interval::UnitRange{Int},
    y_interval::UnitRange{Int},
    z_interval::UnitRange{Int},
    shell_layers::AbstractVector{<:_AbstractCartesianNestedShellLayer3D};
    enforce_coverage::Bool = true,
    packet_kernel::Symbol = :support_reference,
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
    build_packet::Bool = true,
    verify_factorized_reconstruction::Bool = true,
)
    dims = _nested_axis_lengths(bundles)
    core_indices = _nested_box_support_indices(x_interval, y_interval, z_interval, dims)
    core_coefficients = _nested_direct_core_coefficients(core_indices, prod(dims))
    return _nested_shell_sequence_from_core_block(
        bundles,
        core_indices,
        core_coefficients,
        shell_layers;
        enforce_coverage = enforce_coverage,
        packet_kernel = packet_kernel,
        term_coefficients = term_coefficients,
        build_packet = build_packet,
        verify_factorized_reconstruction = verify_factorized_reconstruction,
    )
end

function _nested_shell_sequence_from_core_block(
    bundles::_CartesianNestedAxisBundles3D,
    core_indices::AbstractVector{Int},
    core_coefficients::AbstractMatrix{<:Real},
    shell_layers::AbstractVector{<:_AbstractCartesianNestedShellLayer3D};
    enforce_coverage::Bool = true,
    packet_kernel::Symbol = :support_reference,
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
    build_packet::Bool = true,
    verify_factorized_reconstruction::Bool = true,
)
    dims = _nested_axis_lengths(bundles)
    support_indices, working_box, coefficient_matrix = @timeg "sequence_merge.nonpacket" begin
        support_indices = _nested_sequence_support_indices(core_indices, shell_layers)
        working_box =
            enforce_coverage ?
            _nested_assert_sequence_coverage(core_indices, shell_layers, support_indices, dims) :
            _nested_sequence_working_box(core_indices, shell_layers, dims)
        coefficient_blocks = _CartesianCoefficientMap[core_coefficients]
        append!(coefficient_blocks, [shell.coefficient_matrix for shell in shell_layers])
        coefficient_matrix = @timeg "diatomic.sequence.coefficient_concat" begin
            _nested_hcat_coefficient_maps(coefficient_blocks)
        end
        (support_indices, working_box, coefficient_matrix)
    end
    shell_data = if build_packet
        @timeg "diatomic.sequence.packet" begin
            _nested_shell_packet(
                bundles,
                coefficient_matrix,
                support_indices,
                packet_kernel = packet_kernel,
                term_coefficients = term_coefficients,
                verify_factorized_reconstruction = verify_factorized_reconstruction,
            )
        end
    else
        nothing
    end

    ncore = size(core_coefficients, 2)
    layer_column_ranges = UnitRange{Int}[]
    column_start = ncore + 1
    for shell in shell_layers
        ncols = size(shell.coefficient_matrix, 2)
        push!(layer_column_ranges, column_start:(column_start + ncols - 1))
        column_start += ncols
    end

    return _CartesianNestedShellSequence3D(
        collect(core_indices),
        [_cartesian_unflat_index(index, dims) for index in core_indices],
        1:ncore,
        collect(shell_layers),
        layer_column_ranges,
        working_box,
        coefficient_matrix,
        support_indices,
        isnothing(shell_data) ? nothing : shell_data.support_states,
        isnothing(shell_data) ? nothing : shell_data.packet,
    )
end

function _nested_can_shrink_box(box::NTuple{3,UnitRange{Int}})
    return all(length(interval) >= 3 for interval in box)
end

function _nested_inner_box(box::NTuple{3,UnitRange{Int}})
    _nested_can_shrink_box(box) || throw(
        ArgumentError("nested box shrink requires at least three raw sites along each axis"),
    )
    return (
        (first(box[1]) + 1):(last(box[1]) - 1),
        (first(box[2]) + 1):(last(box[2]) - 1),
        (first(box[3]) + 1):(last(box[3]) - 1),
    )
end

function _nested_complete_shell_sequence_for_box(
    bundles::_CartesianNestedAxisBundles3D,
    box::NTuple{3,UnitRange{Int}};
    nside::Int = 5,
    retain_xy::Union{Nothing,Tuple{Int,Int}} = nothing,
    retain_xz::Union{Nothing,Tuple{Int,Int}} = nothing,
    retain_yz::Union{Nothing,Tuple{Int,Int}} = nothing,
    retain_x_edge::Union{Nothing,Int} = nothing,
    retain_y_edge::Union{Nothing,Int} = nothing,
    retain_z_edge::Union{Nothing,Int} = nothing,
    packet_kernel::Symbol = :support_reference,
    term_coefficients::Union{Nothing,AbstractVector{<:Real}} = nothing,
)
    retention = _nested_resolve_complete_shell_retention(
        nside;
        retain_xy = retain_xy,
        retain_xz = retain_xz,
        retain_yz = retain_yz,
        retain_x_edge = retain_x_edge,
        retain_y_edge = retain_y_edge,
        retain_z_edge = retain_z_edge,
    )
    current_box = box
    shell_layers = _CartesianNestedCompleteShell3D[]
    while minimum(length.(current_box)) > nside
        _nested_can_shrink_box(current_box) || break
        inner_box = _nested_inner_box(current_box)
        push!(
            shell_layers,
            _nested_complete_rectangular_shell(
                bundles,
                inner_box...;
                retain_xy = retention.retain_xy,
                retain_xz = retention.retain_xz,
                retain_yz = retention.retain_yz,
                retain_x_edge = retention.retain_x_edge,
                retain_y_edge = retention.retain_y_edge,
                retain_z_edge = retention.retain_z_edge,
                x_fixed = (first(current_box[1]), last(current_box[1])),
                y_fixed = (first(current_box[2]), last(current_box[2])),
                z_fixed = (first(current_box[3]), last(current_box[3])),
                packet_kernel = packet_kernel,
                term_coefficients = term_coefficients,
            ),
        )
        current_box = inner_box
    end
    return _nested_shell_sequence(
        bundles,
        current_box...,
        shell_layers,
        packet_kernel = packet_kernel,
        term_coefficients = term_coefficients,
    )
end



function _nested_interval_physical_width(
    centers_axis::AbstractVector{<:Real},
    interval::UnitRange{Int},
)
    length(interval) <= 1 && return 0.0
    return Float64(centers_axis[last(interval)] - centers_axis[first(interval)])
end

function _nested_box_physical_widths(
    bundles::_CartesianNestedAxisBundles3D,
    box::NTuple{3,UnitRange{Int}},
)
    return (
        _nested_interval_physical_width(_nested_axis_pgdg(bundles, :x).centers, box[1]),
        _nested_interval_physical_width(_nested_axis_pgdg(bundles, :y).centers, box[2]),
        _nested_interval_physical_width(_nested_axis_pgdg(bundles, :z).centers, box[3]),
    )
end

function _nested_diatomic_split_plane_index(
    centers_axis::AbstractVector{<:Real},
    interval::UnitRange{Int},
    midpoint::Real;
    prefer_midpoint_tie_side::Symbol = :left,
    atol::Float64 = 1.0e-12,
    rtol::Float64 = 1.0e-10,
)
    length(interval) >= 2 || throw(
        ArgumentError("diatomic split-plane selection requires at least two raw sites on the bond axis"),
    )
    prefer_midpoint_tie_side in (:left, :right) || throw(
        ArgumentError("diatomic split-plane selection requires prefer_midpoint_tie_side = :left or :right"),
    )
    candidates = collect(first(interval):(last(interval) - 1))
    plane_positions = Float64[
        0.5 * (Float64(centers_axis[index]) + Float64(centers_axis[index + 1])) for index in candidates
    ]
    distances = abs.(plane_positions .- Float64(midpoint))
    minimum_distance = minimum(distances)
    tied = Int[
        candidates[index] for index in eachindex(candidates) if
        isapprox(distances[index], minimum_distance; atol = atol, rtol = rtol)
    ]
    length(tied) >= 1 || throw(ArgumentError("diatomic split-plane selection failed to find a nearest candidate"))
    if prefer_midpoint_tie_side == :left
        return maximum(tied)
    else
        return minimum(tied)
    end
end

function _nested_diatomic_child_boxes(
    box::NTuple{3,UnitRange{Int}},
    bond_axis::Symbol,
    split_index::Int,
)
    axis = bond_axis == :x ? 1 : bond_axis == :y ? 2 : bond_axis == :z ? 3 : 0
    axis != 0 || throw(ArgumentError("bond-axis child-box construction requires bond_axis = :x, :y, or :z"))
    interval = box[axis]
    first(interval) <= split_index < last(interval) || throw(
        ArgumentError("diatomic child-box construction requires the split index to lie strictly inside the working box"),
    )
    left_axis = first(interval):split_index
    right_axis = (split_index + 1):last(interval)
    left_box =
        axis == 1 ? (left_axis, box[2], box[3]) :
        axis == 2 ? (box[1], left_axis, box[3]) :
        (box[1], box[2], left_axis)
    right_box =
        axis == 1 ? (right_axis, box[2], box[3]) :
        axis == 2 ? (box[1], right_axis, box[3]) :
        (box[1], box[2], right_axis)
    return left_box, right_box
end

function _nested_axis_index(axis::Symbol)
    axis == :x && return 1
    axis == :y && return 2
    axis == :z && return 3
    throw(ArgumentError("nested axis lookup requires axis = :x, :y, or :z"))
end


function _nested_fixed_block(
    shell::_CartesianNestedShellSequence3D,
    parent_basis::MappedUniformBasis,
    gausslet_backend::Symbol = :unknown,
)
    isnothing(shell.packet) && throw(
        ArgumentError("nested fixed-block construction requires a shell sequence with an assembled packet"),
    )
    packet = shell.packet
    fixed_centers = hcat(
        diag(packet.position_x),
        diag(packet.position_y),
        diag(packet.position_z),
    )
    return _NestedFixedBlock3D(
        parent_basis,
        shell,
        gausslet_backend,
        shell.coefficient_matrix,
        shell.support_indices,
        packet.overlap,
        packet.kinetic,
        packet.position_x,
        packet.position_y,
        packet.position_z,
        packet.x2_x,
        packet.x2_y,
        packet.x2_z,
        packet.weights,
        packet.gaussian_sum,
        packet.pair_sum,
        Matrix{Float64}(fixed_centers),
        _nested_eager_factorized_basis_cache(parent_basis, shell.coefficient_matrix),
        _nested_product_staged_by_center_sidecar_cache(parent_basis, shell, shell.coefficient_matrix),
    )
end

function _nested_fixed_block(
    shell::_CartesianNestedShellSequence3D,
    parent_basis,
    gausslet_backend::Symbol = :unknown,
)
    isnothing(shell.packet) && throw(
        ArgumentError("nested fixed-block construction requires a shell sequence with an assembled packet"),
    )
    packet = shell.packet
    fixed_centers = hcat(
        diag(packet.position_x),
        diag(packet.position_y),
        diag(packet.position_z),
    )
    return _NestedFixedBlock3D(
        parent_basis,
        shell,
        gausslet_backend,
        shell.coefficient_matrix,
        shell.support_indices,
        packet.overlap,
        packet.kinetic,
        packet.position_x,
        packet.position_y,
        packet.position_z,
        packet.x2_x,
        packet.x2_y,
        packet.x2_z,
        packet.weights,
        packet.gaussian_sum,
        packet.pair_sum,
        Matrix{Float64}(fixed_centers),
        _nested_eager_factorized_basis_cache(parent_basis, shell.coefficient_matrix),
        _nested_product_staged_by_center_sidecar_cache(parent_basis, shell, shell.coefficient_matrix),
    )
end

function _nested_fixed_block(
    shell::_CartesianNestedShellSequence3D,
    bundle::_MappedOrdinaryGausslet1DBundle,
)
    return _nested_fixed_block(shell, bundle.basis, bundle.backend)
end
