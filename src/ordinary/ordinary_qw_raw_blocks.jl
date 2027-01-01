function _qwrg_proxy_gaussian_primitives(proxy_layer)
    return Gaussian[primitive for primitive in primitives(primitive_set(proxy_layer))]
end

_qwrg_gaussian_exponent(gaussian::Gaussian) =
    GaussianAnalyticIntegrals.gaussian_exponent(gaussian)

function _qwrg_atomic_shell_prefactor(exponent::Float64, power::Int)
    power >= 0 || throw(ArgumentError("atomic shell prefactor requires power >= 0"))
    return GaussianAnalyticIntegrals.polynomial_gaussian_shell_prefactor(exponent, power)
end

function _qwrg_atomic_basic_integral(
    alpha_left::Float64,
    center_left::Float64,
    power_left::Int,
    prefactor_left::Float64,
    alpha_right::Float64,
    center_right::Float64,
    power_right::Int,
    prefactor_right::Float64;
    xpower::Int = 0,
    extra_exponent::Float64 = 0.0,
    extra_center::Float64 = 0.0,
)
    gamma = alpha_left + alpha_right + extra_exponent
    gamma > 0.0 ||
        throw(ArgumentError("atomic shell integral requires positive total Gaussian exponent"))
    return GaussianAnalyticIntegrals.polynomial_gaussian_basic_integral(
        alpha_left,
        center_left,
        power_left,
        prefactor_left,
        alpha_right,
        center_right,
        power_right,
        prefactor_right;
        xpower,
        extra_exponent,
        extra_center,
    )
end

# For programs outside the library: the integrals along one axis between the Gaussians of two functions, and the functions' own sum over them.
function _qwrg_atomic_axis_aa_data(left::_AtomicCartesianShellOrbital3D, right::_AtomicCartesianShellOrbital3D, axis::Symbol, expansion::CoulombGaussianExpansion)
    function along_axis(orbital)
        n = length(orbital.exponents)
        powers = fill(CartesianGaussianRawBlocks._axis_power(orbital, axis), n)
        return orbital.exponents, fill(CartesianGaussianRawBlocks._axis_coordinate(orbital, axis), n), powers, _cartesian_gaussian_axis_prefactors(orbital.exponents, powers)
    end
    table(term; factor...) = _cartesian_gaussian_axis_integral_table(along_axis(left)..., along_axis(right)..., term; factor...)
    return (; overlap = table(:overlap), kinetic = table(:kinetic), position = table(:position), x2 = table(:x2),
        factor = [table(:factor; factor_exponent) for factor_exponent in expansion.exponents])
end

_qwrg_atomic_weighted_hadamard(left_coefficients, x, y, z, right_coefficients) = _cartesian_weighted_hadamard3(left_coefficients, right_coefficients, x, y, z)

# The matrices of the added Gaussians, with the lattice (`ga`) and among themselves (`aa`). `nuclear` is the attraction to a charge 1 at the origin.
function _qwrg_atomic_blocks(bundle, supplement, expansion)
    layer = bundle.pgdg_intermediate.auxiliary_layer
    proxy = (; x = layer, y = layer, z = layer, ncart = length(bundle.pgdg_intermediate.centers)^3)
    blocks = CartesianGaussianRawBlocks.gaussian_non_nuclear_raw_blocks(proxy, supplement, expansion)
    nuclear = CartesianGaussianRawBlocks.gaussian_nuclear_raw_blocks_by_center(proxy, supplement, expansion, [(0.0, 0.0, 0.0)])
    return (; ga = (; blocks.ga..., nuclear = only(nuclear.ga)), aa = (; blocks.aa..., nuclear = only(nuclear.aa)))
end

function _qwrg_left_contract_cross_matrix(
    proxy_layer,
    primitive_cross::AbstractMatrix{<:Real},
)
    coefficient_matrix = Matrix{Float64}(stencil_matrix(proxy_layer))
    size(primitive_cross, 1) == size(coefficient_matrix, 1) || throw(
        DimensionMismatch("Qiu-White proxy cross contraction requires primitive row count to match proxy coefficients"),
    )
    return Matrix{Float64}(transpose(coefficient_matrix) * primitive_cross)
end

function _qwrg_fill_product_column!(
    destination::AbstractVector{<:Real},
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    z::AbstractVector{<:Real},
)
    length(destination) == length(x) * length(y) * length(z) || throw(
        ArgumentError("Qiu-White separable 3D column assembly requires a matching destination length"),
    )
    index = 0
    @inbounds for ix in eachindex(x), iy in eachindex(y), iz in eachindex(z)
        index += 1
        destination[index] = x[ix] * y[iy] * z[iz]
    end
    return destination
end
