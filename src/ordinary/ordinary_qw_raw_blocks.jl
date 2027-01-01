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

function _qwrg_atomic_orbital_axis_power(
    orbital::_AtomicCartesianShellOrbital3D,
    axis::Symbol,
)
    axis == :x && return orbital.lx
    axis == :y && return orbital.ly
    axis == :z && return orbital.lz
    throw(ArgumentError("axis must be :x, :y, or :z"))
end

function _qwrg_atomic_axis_cross_data(
    proxy_layer,
    orbital::_AtomicCartesianShellOrbital3D,
    axis::Symbol,
    expansion::CoulombGaussianExpansion,
)
    proxy_gaussians = _qwrg_proxy_gaussian_primitives(proxy_layer)
    center_value = axis == :x ? orbital.center[1] : axis == :y ? orbital.center[2] : orbital.center[3]
    power = _qwrg_atomic_orbital_axis_power(orbital, axis)
    nproxy = length(proxy_gaussians)
    nprimitive = length(orbital.exponents)
    left_exponents = Float64[
        GaussianAnalyticIntegrals.gaussian_exponent(gaussian)
        for gaussian in proxy_gaussians
    ]
    left_centers = Float64[gaussian.center_value for gaussian in proxy_gaussians]
    left_powers = zeros(Int, nproxy)
    left_prefactors = ones(Float64, nproxy)
    right_exponents = Float64.(orbital.exponents)
    right_centers = fill(Float64(center_value), nprimitive)
    right_powers = fill(power, nprimitive)
    right_prefactors =
        _cartesian_gaussian_axis_prefactors(right_exponents, right_powers)

    overlap = _cartesian_gaussian_axis_integral_table(
        left_exponents,
        left_centers,
        left_powers,
        left_prefactors,
        right_exponents,
        right_centers,
        right_powers,
        right_prefactors,
        :overlap,
    )
    kinetic = _cartesian_gaussian_axis_integral_table(
        left_exponents,
        left_centers,
        left_powers,
        left_prefactors,
        right_exponents,
        right_centers,
        right_powers,
        right_prefactors,
        :kinetic,
    )
    position = _cartesian_gaussian_axis_integral_table(
        left_exponents,
        left_centers,
        left_powers,
        left_prefactors,
        right_exponents,
        right_centers,
        right_powers,
        right_prefactors,
        :position,
    )
    x2 = _cartesian_gaussian_axis_integral_table(
        left_exponents,
        left_centers,
        left_powers,
        left_prefactors,
        right_exponents,
        right_centers,
        right_powers,
        right_prefactors,
        :x2,
    )
    factor = [
        _cartesian_gaussian_axis_integral_table(
            left_exponents,
            left_centers,
            left_powers,
            left_prefactors,
            right_exponents,
            right_centers,
            right_powers,
            right_prefactors,
            :factor;
            factor_exponent = Float64(exponent),
            factor_center = 0.0,
        ) for exponent in expansion.exponents
    ]

    return (
        overlap = _qwrg_left_contract_cross_matrix(proxy_layer, overlap),
        kinetic = _qwrg_left_contract_cross_matrix(proxy_layer, kinetic),
        position = _qwrg_left_contract_cross_matrix(proxy_layer, position),
        x2 = _qwrg_left_contract_cross_matrix(proxy_layer, x2),
        factor = [_qwrg_left_contract_cross_matrix(proxy_layer, matrix) for matrix in factor],
    )
end

function _qwrg_atomic_axis_aa_data(
    left::_AtomicCartesianShellOrbital3D,
    right::_AtomicCartesianShellOrbital3D,
    axis::Symbol,
    expansion::CoulombGaussianExpansion,
)
    center_left = axis == :x ? left.center[1] : axis == :y ? left.center[2] : left.center[3]
    center_right = axis == :x ? right.center[1] : axis == :y ? right.center[2] : right.center[3]
    power_left = _qwrg_atomic_orbital_axis_power(left, axis)
    power_right = _qwrg_atomic_orbital_axis_power(right, axis)
    nleft = length(left.exponents)
    nright = length(right.exponents)
    left_exponents = Float64.(left.exponents)
    left_centers = fill(Float64(center_left), nleft)
    left_powers = fill(power_left, nleft)
    left_prefactors = _cartesian_gaussian_axis_prefactors(left_exponents, left_powers)
    right_exponents = Float64.(right.exponents)
    right_centers = fill(Float64(center_right), nright)
    right_powers = fill(power_right, nright)
    right_prefactors =
        _cartesian_gaussian_axis_prefactors(right_exponents, right_powers)

    overlap = _cartesian_gaussian_axis_integral_table(
        left_exponents,
        left_centers,
        left_powers,
        left_prefactors,
        right_exponents,
        right_centers,
        right_powers,
        right_prefactors,
        :overlap,
    )
    kinetic = _cartesian_gaussian_axis_integral_table(
        left_exponents,
        left_centers,
        left_powers,
        left_prefactors,
        right_exponents,
        right_centers,
        right_powers,
        right_prefactors,
        :kinetic,
    )
    position = _cartesian_gaussian_axis_integral_table(
        left_exponents,
        left_centers,
        left_powers,
        left_prefactors,
        right_exponents,
        right_centers,
        right_powers,
        right_prefactors,
        :position,
    )
    x2 = _cartesian_gaussian_axis_integral_table(
        left_exponents,
        left_centers,
        left_powers,
        left_prefactors,
        right_exponents,
        right_centers,
        right_powers,
        right_prefactors,
        :x2,
    )
    factor = [
        _cartesian_gaussian_axis_integral_table(
            left_exponents,
            left_centers,
            left_powers,
            left_prefactors,
            right_exponents,
            right_centers,
            right_powers,
            right_prefactors,
            :factor;
            factor_exponent = Float64(exponent),
            factor_center = 0.0,
        ) for exponent in expansion.exponents
    ]

    return (
        overlap = overlap,
        kinetic = kinetic,
        position = position,
        x2 = x2,
        factor = factor,
    )
end

function _qwrg_atomic_weighted_hadamard(
    left_coefficients::AbstractVector{<:Real},
    x::AbstractMatrix{<:Real},
    y::AbstractMatrix{<:Real},
    z::AbstractMatrix{<:Real},
    right_coefficients::AbstractVector{<:Real},
)
    return _cartesian_weighted_hadamard3(left_coefficients, right_coefficients, x, y, z)
end

function _qwrg_cartesian_shell_cross_moment_blocks_3d(
    proxy_layers::NamedTuple{(:x,:y,:z)},
    supplement,
    expansion::CoulombGaussianExpansion,
    ngausslet3d::Integer,
)
    norbital = length(supplement.orbitals)
    ncart = Int(ngausslet3d)
    overlap_ga = zeros(Float64, ncart, norbital)
    kinetic_ga = zeros(Float64, ncart, norbital)
    position_x_ga = zeros(Float64, ncart, norbital)
    position_y_ga = zeros(Float64, ncart, norbital)
    position_z_ga = zeros(Float64, ncart, norbital)
    x2_x_ga = zeros(Float64, ncart, norbital)
    x2_y_ga = zeros(Float64, ncart, norbital)
    x2_z_ga = zeros(Float64, ncart, norbital)
    factor_ga = [zeros(Float64, ncart, norbital) for _ in expansion.exponents]

    cross_cache = Dict{Tuple{Int,Symbol},Any}()
    scratch = zeros(Float64, ncart)

    for (orbital_index, orbital) in pairs(supplement.orbitals)
        x_data = get!(cross_cache, (orbital_index, :x)) do
            _qwrg_atomic_axis_cross_data(proxy_layers.x, orbital, :x, expansion)
        end
        y_data = get!(cross_cache, (orbital_index, :y)) do
            _qwrg_atomic_axis_cross_data(proxy_layers.y, orbital, :y, expansion)
        end
        z_data = get!(cross_cache, (orbital_index, :z)) do
            _qwrg_atomic_axis_cross_data(proxy_layers.z, orbital, :z, expansion)
        end

        for primitive in eachindex(orbital.coefficients)
            coefficient = Float64(orbital.coefficients[primitive])
            _qwrg_fill_product_column!(
                scratch,
                view(x_data.overlap, :, primitive),
                view(y_data.overlap, :, primitive),
                view(z_data.overlap, :, primitive),
            )
            overlap_ga[:, orbital_index] .+= coefficient .* scratch

            _qwrg_fill_product_column!(
                scratch,
                view(x_data.kinetic, :, primitive),
                view(y_data.overlap, :, primitive),
                view(z_data.overlap, :, primitive),
            )
            kinetic_ga[:, orbital_index] .+= coefficient .* scratch
            _qwrg_fill_product_column!(
                scratch,
                view(x_data.overlap, :, primitive),
                view(y_data.kinetic, :, primitive),
                view(z_data.overlap, :, primitive),
            )
            kinetic_ga[:, orbital_index] .+= coefficient .* scratch
            _qwrg_fill_product_column!(
                scratch,
                view(x_data.overlap, :, primitive),
                view(y_data.overlap, :, primitive),
                view(z_data.kinetic, :, primitive),
            )
            kinetic_ga[:, orbital_index] .+= coefficient .* scratch

            _qwrg_fill_product_column!(
                scratch,
                view(x_data.position, :, primitive),
                view(y_data.overlap, :, primitive),
                view(z_data.overlap, :, primitive),
            )
            position_x_ga[:, orbital_index] .+= coefficient .* scratch
            _qwrg_fill_product_column!(
                scratch,
                view(x_data.overlap, :, primitive),
                view(y_data.position, :, primitive),
                view(z_data.overlap, :, primitive),
            )
            position_y_ga[:, orbital_index] .+= coefficient .* scratch
            _qwrg_fill_product_column!(
                scratch,
                view(x_data.overlap, :, primitive),
                view(y_data.overlap, :, primitive),
                view(z_data.position, :, primitive),
            )
            position_z_ga[:, orbital_index] .+= coefficient .* scratch

            _qwrg_fill_product_column!(
                scratch,
                view(x_data.x2, :, primitive),
                view(y_data.overlap, :, primitive),
                view(z_data.overlap, :, primitive),
            )
            x2_x_ga[:, orbital_index] .+= coefficient .* scratch
            _qwrg_fill_product_column!(
                scratch,
                view(x_data.overlap, :, primitive),
                view(y_data.x2, :, primitive),
                view(z_data.overlap, :, primitive),
            )
            x2_y_ga[:, orbital_index] .+= coefficient .* scratch
            _qwrg_fill_product_column!(
                scratch,
                view(x_data.overlap, :, primitive),
                view(y_data.overlap, :, primitive),
                view(z_data.x2, :, primitive),
            )
            x2_z_ga[:, orbital_index] .+= coefficient .* scratch

            for term in eachindex(expansion.exponents)
                _qwrg_fill_product_column!(
                    scratch,
                    view(x_data.factor[term], :, primitive),
                    view(y_data.factor[term], :, primitive),
                    view(z_data.factor[term], :, primitive),
                )
                factor_ga[term][:, orbital_index] .+= coefficient .* scratch
            end
        end
    end

    return (
        overlap_ga = overlap_ga,
        kinetic_ga = kinetic_ga,
        position_x_ga = position_x_ga,
        position_y_ga = position_y_ga,
        position_z_ga = position_z_ga,
        x2_x_ga = x2_x_ga,
        x2_y_ga = x2_y_ga,
        x2_z_ga = x2_z_ga,
        factor_ga = factor_ga,
    )
end

function _qwrg_cartesian_shell_self_moment_blocks_3d(
    supplement,
    expansion::CoulombGaussianExpansion,
)
    norbital = length(supplement.orbitals)
    overlap_aa = zeros(Float64, norbital, norbital)
    kinetic_aa = zeros(Float64, norbital, norbital)
    position_x_aa = zeros(Float64, norbital, norbital)
    position_y_aa = zeros(Float64, norbital, norbital)
    position_z_aa = zeros(Float64, norbital, norbital)
    x2_x_aa = zeros(Float64, norbital, norbital)
    x2_y_aa = zeros(Float64, norbital, norbital)
    x2_z_aa = zeros(Float64, norbital, norbital)
    factor_aa = [zeros(Float64, norbital, norbital) for _ in expansion.exponents]

    aa_cache = Dict{Tuple{Int,Int,Symbol},Any}()
    for (left_index, left) in pairs(supplement.orbitals), (right_index, right) in pairs(supplement.orbitals)
        x_data = get!(aa_cache, (left_index, right_index, :x)) do
            _qwrg_atomic_axis_aa_data(left, right, :x, expansion)
        end
        y_data = get!(aa_cache, (left_index, right_index, :y)) do
            _qwrg_atomic_axis_aa_data(left, right, :y, expansion)
        end
        z_data = get!(aa_cache, (left_index, right_index, :z)) do
            _qwrg_atomic_axis_aa_data(left, right, :z, expansion)
        end
        overlap_aa[left_index, right_index] = _qwrg_atomic_weighted_hadamard(
            left.coefficients,
            x_data.overlap,
            y_data.overlap,
            z_data.overlap,
            right.coefficients,
        )
        kinetic_aa[left_index, right_index] =
            _qwrg_atomic_weighted_hadamard(
                left.coefficients,
                x_data.kinetic,
                y_data.overlap,
                z_data.overlap,
                right.coefficients,
            ) +
            _qwrg_atomic_weighted_hadamard(
                left.coefficients,
                x_data.overlap,
                y_data.kinetic,
                z_data.overlap,
                right.coefficients,
            ) +
            _qwrg_atomic_weighted_hadamard(
                left.coefficients,
                x_data.overlap,
                y_data.overlap,
                z_data.kinetic,
                right.coefficients,
            )
        position_x_aa[left_index, right_index] = _qwrg_atomic_weighted_hadamard(
            left.coefficients,
            x_data.position,
            y_data.overlap,
            z_data.overlap,
            right.coefficients,
        )
        position_y_aa[left_index, right_index] = _qwrg_atomic_weighted_hadamard(
            left.coefficients,
            x_data.overlap,
            y_data.position,
            z_data.overlap,
            right.coefficients,
        )
        position_z_aa[left_index, right_index] = _qwrg_atomic_weighted_hadamard(
            left.coefficients,
            x_data.overlap,
            y_data.overlap,
            z_data.position,
            right.coefficients,
        )
        x2_x_aa[left_index, right_index] = _qwrg_atomic_weighted_hadamard(
            left.coefficients,
            x_data.x2,
            y_data.overlap,
            z_data.overlap,
            right.coefficients,
        )
        x2_y_aa[left_index, right_index] = _qwrg_atomic_weighted_hadamard(
            left.coefficients,
            x_data.overlap,
            y_data.x2,
            z_data.overlap,
            right.coefficients,
        )
        x2_z_aa[left_index, right_index] = _qwrg_atomic_weighted_hadamard(
            left.coefficients,
            x_data.overlap,
            y_data.overlap,
            z_data.x2,
            right.coefficients,
        )
        for term in eachindex(expansion.exponents)
            factor_aa[term][left_index, right_index] = _qwrg_atomic_weighted_hadamard(
                left.coefficients,
                x_data.factor[term],
                y_data.factor[term],
                z_data.factor[term],
                right.coefficients,
            )
        end
    end

    return (
        overlap_aa = overlap_aa,
        kinetic_aa = kinetic_aa,
        position_x_aa = position_x_aa,
        position_y_aa = position_y_aa,
        position_z_aa = position_z_aa,
        x2_x_aa = x2_x_aa,
        x2_y_aa = x2_y_aa,
        x2_z_aa = x2_z_aa,
        factor_aa = factor_aa,
    )
end

# The matrices of the added Gaussians A, with the lattice (ga) and among themselves (aa). 1/r is the sum of `factor` with the coefficients of `expansion`.
function _qwrg_atomic_blocks(bundle, supplement, expansion)
    layer = bundle.pgdg_intermediate.auxiliary_layer
    c = _qwrg_cartesian_shell_cross_moment_blocks_3d((x = layer, y = layer, z = layer), supplement, expansion, length(bundle.pgdg_intermediate.centers)^3)
    s = _qwrg_cartesian_shell_self_moment_blocks_3d(supplement, expansion)
    return (; ga = (; overlap = c.overlap_ga, kinetic = c.kinetic_ga, position = (c.position_x_ga, c.position_y_ga, c.position_z_ga), x2 = (c.x2_x_ga, c.x2_y_ga, c.x2_z_ga), factor = c.factor_ga),
        aa = (; overlap = s.overlap_aa, kinetic = s.kinetic_aa, position = (s.position_x_aa, s.position_y_aa, s.position_z_aa), x2 = (s.x2_x_aa, s.x2_y_aa, s.x2_z_aa), factor = s.factor_aa))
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
