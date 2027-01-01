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

Base.show(io::IO, orbital::CartesianProductOrbital3D) = print(io, "CartesianProductOrbital3D(index=", orbital.index,
    ", ix=", orbital.ix, ", iy=", orbital.iy, ", iz=", orbital.iz, ", center=(", orbital.x, ", ", orbital.y, ", ", orbital.z, "))")

# For each exponent ζ the matrix ∫∫ φ_i(x) exp(-ζ (x-x')²) φ_j(x') dx dx'.
function _pair_gaussian_factor_matrices(layer; exponents::AbstractVector{<:Real})
    gaussians = primitives(primitive_set(layer))
    all(primitive -> primitive isa Gaussian, gaussians) || throw(ArgumentError(
        "pair factors are only calculated for sums of plain Gaussians, not for functions cut at 0 or distorted by a map"))
    return map(exponents) do exponent
        matrix = zeros(Float64, length(gaussians), length(gaussians))
        for b in eachindex(gaussians), a in 1:b
            matrix[a, b] = matrix[b, a] = GaussianAnalyticIntegrals.gaussian_pair_factor(gaussians[a], gaussians[b], Float64(exponent))
        end
        Matrix{Float64}(contract_primitive_matrix(layer, matrix))
    end
end

# The products of the functions along x, y and z with these centers. z runs fastest.
_mapped_cartesian_orbitals(x, y = x, z = x) = [CartesianProductOrbital3D(index, ix, iy, iz, x[ix], y[iy], z[iz])
    for (index, (ix, iy, iz)) in enumerate(_cartesian_product_states((length(x), length(y), length(z))))]
