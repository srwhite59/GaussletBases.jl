struct _CartesianNestedAxisBundles3D{BX,BY,BZ}
    bundle_x::BX
    bundle_y::BY
    bundle_z::BZ
end

function Base.show(io::IO, bundles::_CartesianNestedAxisBundles3D)
    nx, ny, nz = _nested_axis_lengths(bundles)
    print(io, "_CartesianNestedAxisBundles3D(nx=", nx, ", ny=", ny, ", nz=", nz, ")")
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

_nested_axis_pgdg(bundles::_CartesianNestedAxisBundles3D, axis::Symbol) = _nested_axis_bundle(bundles, axis).pgdg_intermediate

_nested_axis_lengths(bundles::_CartesianNestedAxisBundles3D) =
    map(axis -> size(_nested_axis_pgdg(bundles, axis).overlap, 1), (:x, :y, :z))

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

# `retained_count` localized functions on the sites `interval` of one axis: their coefficients on these sites, and their centers.
function _nested_doside_1d(
    pgdg::_MappedOrdinaryPGDGIntermediate1D,
    interval::UnitRange{Int},
    retained_count::Int,
)
    1 <= first(interval) && last(interval) <= size(pgdg.overlap, 1) ||
        throw(ArgumentError("nested doside interval must lie inside the finalized fixed line"))
    overlap = Matrix{Float64}(pgdg.overlap[interval, interval])
    position = Matrix{Float64}(pgdg.position[interval, interval])
    weights, centers = Float64.(pgdg.weights[interval]), Float64.(pgdg.centers[interval])
    raw_basis = _nested_ordinary_retained_span(weights, centers, position, overlap, retained_count)
    transform, localized_centers = _cleanup_comx_transform(
        Matrix{Float64}(transpose(raw_basis) * overlap * raw_basis),
        Matrix{Float64}(transpose(raw_basis) * position * raw_basis),
        vec(transpose(raw_basis) * weights))
    return (; local_coefficients = Matrix{Float64}(raw_basis * transform), localized_centers)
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

# The spacing of the lattice at a site, and the end of the cell of the site on the side `:low` or `:high`, half a spacing away.
_site_spacing(centers, i) =
    length(centers) < 2 ? throw(ArgumentError("one site has no spacing")) :
    i == 1 ? centers[2] - centers[1] :
    i == length(centers) ? centers[i] - centers[i-1] :
    ((centers[i] - centers[i-1]) + (centers[i+1] - centers[i])) / 2
_site_edge(centers, i, side) = centers[i] + (side === :low ? -_site_spacing(centers, i) / 2 : _site_spacing(centers, i) / 2)

# The products of three functions that hold the first or the last function of at least one axis, in the order of the columns of a PQS shell.
_nested_projected_q_shell_boundary_comx_product_modes(dims::NTuple{3,Int}) =
    [(x, y, z) for x in 1:dims[1] for y in 1:dims[2] for z in 1:dims[3] if x in (1, dims[1]) || y in (1, dims[2]) || z in (1, dims[3])]
