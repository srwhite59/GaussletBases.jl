const _CartesianCoefficientMap =
    Union{Matrix{Float64},SparseArrays.SparseMatrixCSC{Float64,Int}}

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

struct _CartesianNestedDoSide1D
    interval::UnitRange{Int}
    retained_count::Int
    local_coefficients::Matrix{Float64}
    coefficient_matrix::_CartesianCoefficientMap
    localized_centers::Vector{Float64}
    localized_weights::Vector{Float64}
end

struct _CartesianNestedFace3D
    face_kind::Symbol
    fixed_side::Symbol
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
end

struct _CartesianNestedEdge3D
    free_axis::Symbol
    fixed_sides::NTuple{2,Symbol}
    coefficient_matrix::_CartesianCoefficientMap
    support_indices::Vector{Int}
end

struct _CartesianNestedAxisBundles3D{BX,BY,BZ}
    bundle_x::BX
    bundle_y::BY
    bundle_z::BZ
end

struct CartesianNestedCompleteShellRetentionContract
    retain_xy::NTuple{2,Int}
    retain_xz::NTuple{2,Int}
    retain_yz::NTuple{2,Int}
    retain_x_edge::Int
    retain_y_edge::Int
    retain_z_edge::Int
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

# Intervals symmetric about zero need an odd number of functions.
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
        local_coefficients,
        coefficient_matrix,
        localized_centers,
        localized_weights,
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
    support_indices = _nested_edge_support_indices(free_axis, side.interval, fixed_indices, dims)
    return _CartesianNestedEdge3D(
        free_axis,
        fixed_sides,
        coefficient_matrix,
        support_indices,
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


function _nested_complete_shell_retention_from_nside(nside::Int)
    nside >= 3 || throw(ArgumentError("nested complete-shell retention requires nside >= 3"))
    retained_side = nside - 2
    return CartesianNestedCompleteShellRetentionContract(
        (retained_side, retained_side),
        (retained_side, retained_side),
        (retained_side, retained_side),
        retained_side,
        retained_side,
        retained_side,
    )
end

function _nested_resolve_complete_shell_retention(nside::Int)
    return _nested_complete_shell_retention_from_nside(nside)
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
    _nested_face_axes(face_kind)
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
        fixed_side,
        coefficients,
        support_indices,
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

function _nested_axis_index(axis::Symbol)
    axis == :x && return 1
    axis == :y && return 2
    axis == :z && return 3
    throw(ArgumentError("nested axis lookup requires axis = :x, :y, or :z"))
end
