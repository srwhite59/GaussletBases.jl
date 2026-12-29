"""
    CartesianProductOrbital3D

One orbital index in the current ordinary Cartesian product basis.

The object records the Cartesian product indices `(ix, iy, iz)` together with
the corresponding product-basis center `(x, y, z)`.
"""
struct CartesianProductOrbital3D
    index::Int
    ix::Int
    iy::Int
    iz::Int
    x::Float64
    y::Float64
    z::Float64
end

function Base.show(io::IO, orbital::CartesianProductOrbital3D)
    print(
        io,
        "CartesianProductOrbital3D(index=",
        orbital.index,
        ", ix=",
        orbital.ix,
        ", iy=",
        orbital.iy,
        ", iz=",
        orbital.iz,
        ", center=(",
        orbital.x,
        ", ",
        orbital.y,
        ", ",
        orbital.z,
        "))",
    )
end

_gaussian_pair_factor(a::Gaussian, b::Gaussian, exponent::Float64) =
    GaussianAnalyticIntegrals.gaussian_pair_factor(a, b, exponent)

function _primitive_pair_gaussian_factor_matrix(
    set::PrimitiveSet1D,
    ::_AnalyticPrimitiveMatrixBackend;
    exponent::Float64,
)
    matrix = zeros(Float64, length(set), length(set))
    for a in 1:length(set)
        pa = primitives(set)[a]
        for b in a:length(set)
            pb = primitives(set)[b]
            value_ab = _gaussian_pair_factor(pa, pb, exponent)
            matrix[a, b] = value_ab
            matrix[b, a] = value_ab
        end
    end
    return matrix
end

function _primitive_pair_gaussian_factor_matrices(
    set::PrimitiveSet1D,
    backend;
    exponents::AbstractVector{<:Real},
)
    return [
        _primitive_pair_gaussian_factor_matrix(
            set,
            backend;
            exponent = Float64(exponent),
        ) for exponent in exponents
    ]
end

function _primitive_pair_gaussian_factor_matrices(
    set::PrimitiveSet1D,
    ::_NumericalPrimitiveMatrixBackend;
    exponents::AbstractVector{<:Real},
    h = nothing,
)
    exponent_values = Float64[Float64(exponent) for exponent in exponents]
    isempty(exponent_values) && return Matrix{Float64}[]
    all(exponent -> exponent >= 0.0, exponent_values) ||
        throw(ArgumentError("pair-factor exponents must be >= 0"))
    _red_alert_numerical_quadrature(
        "primitive pair-factor matrices",
        set;
        detail = (exponent_count = length(exponent_values), requested_h = h),
    )
    xlo, xhi = _primitive_set_bounds(set)
    h_try = h === nothing ? _primitive_matrix_start_h(set) : Float64(h)
    h_try > 0.0 || throw(ArgumentError("numerical pair-factor matrices require h > 0"))

    previous = nothing
    current = nothing
    for _ in 1:_PRIMITIVE_MATRIX_MAXITER
        points, weights = _make_midpoint_grid(xlo, xhi, h_try)
        values = _primitive_sample_matrix(set, points)
        weighted_values = weights .* values
        current = Matrix{Float64}[]
        for exponent in exponent_values
            kernel = exp.(-exponent .* ((points .- transpose(points)) .^ 2))
            matrix = _symmetrize_primitive_matrix(transpose(weighted_values) * (kernel * weighted_values))
            push!(current, matrix)
        end
        if previous !== nothing
            maxdiff = maximum(norm(current[index] - previous[index], Inf) for index in eachindex(current))
            maxdiff <= _PRIMITIVE_MATRIX_TOL && return current
        end
        previous = current
        h_try /= 2.0
    end
    return current
end

function _pair_gaussian_factor_matrices(
    layer;
    exponents::AbstractVector{<:Real},
)
    primitive_layer = primitive_set(layer)
    primitive_matrices = _primitive_pair_gaussian_factor_matrices(
        primitive_layer,
        _select_primitive_matrix_backend(primitive_layer);
        exponents = exponents,
    )
    return [Matrix{Float64}(contract_primitive_matrix(layer, matrix)) for matrix in primitive_matrices]
end

function _mapped_cartesian_orbitals(
    x_centers::AbstractVector{<:Real},
    y_centers::AbstractVector{<:Real},
    z_centers::AbstractVector{<:Real},
)
    orbitals_out = CartesianProductOrbital3D[]
    index = 0
    for ix in eachindex(x_centers), iy in eachindex(y_centers), iz in eachindex(z_centers)
        index += 1
        push!(
            orbitals_out,
            CartesianProductOrbital3D(
                index,
                ix,
                iy,
                iz,
                Float64(x_centers[ix]),
                Float64(y_centers[iy]),
                Float64(z_centers[iz]),
            ),
        )
    end
    return orbitals_out
end

function _mapped_cartesian_orbitals(centers_1d::AbstractVector{<:Real})
    return _mapped_cartesian_orbitals(centers_1d, centers_1d, centers_1d)
end
