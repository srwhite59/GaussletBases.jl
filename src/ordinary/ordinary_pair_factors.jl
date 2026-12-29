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
)
    all(exponent -> exponent >= 0.0, exponents) ||
        throw(ArgumentError("pair-factor exponents must be >= 0"))
    extents = _primitive_extents(set)
    lower, upper = minimum(first, extents), maximum(extent -> extent[2], extents)
    narrowest = minimum(last, extents)
    return map(exponents) do exponent
        width = 1 / sqrt(2exponent)
        # The same points for x and x', on panels that are fine enough for the Gaussian too. For one that is narrower than all
        # functions, x' = x + t with its own points for t.
        grid = width > narrowest ? [extents; (lower, upper, width)] : extents
        only(_converged_integrals(grid, "pair-factor matrix") do points, weights
            weighted_values = weights .* _primitive_sample_matrix(set, points)
            partner = if width > narrowest
                exp.(-exponent .* (points .- transpose(points)) .^ 2) * weighted_values
            else
                shifts, shift_weights = _make_midpoint_grid(-10width, 10width, 0.55width)
                sum(w * exp(-exponent * t^2) .* _primitive_sample_matrix(set, points .+ t) for (t, w) in zip(shifts, shift_weights))
            end
            (_symmetrize_primitive_matrix(transpose(weighted_values) * partner),)
        end)
    end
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
