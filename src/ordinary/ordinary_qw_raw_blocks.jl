function _qwrg_gausslet_1d_blocks(bundle::_MappedOrdinaryGausslet1DBundle)
    pgdg_intermediate = bundle.pgdg_intermediate
    return (
        overlap_gg = pgdg_intermediate.overlap,
        kinetic_gg = pgdg_intermediate.kinetic,
        position_gg = pgdg_intermediate.position,
        x2_gg = pgdg_intermediate.x2,
        factor_gg = pgdg_intermediate.gaussian_factors,
        factor_gg_terms = pgdg_intermediate.gaussian_factor_terms,
        pair_gg = pgdg_intermediate.pair_factors,
        pair_gg_terms = pgdg_intermediate.pair_factor_terms,
        weight_gg = pgdg_intermediate.weights,
        center_gg = pgdg_intermediate.centers,
    )
end

function _qwrg_proxy_gaussian_primitives(proxy_layer)
    return Gaussian[primitive for primitive in primitives(primitive_set(proxy_layer))]
end

function _qwrg_validate_supplement_proxy_layer(proxy_layer, label::AbstractString)
    nprimitive = length(_qwrg_proxy_gaussian_primitives(proxy_layer))
    size(stencil_matrix(proxy_layer), 1) == nprimitive || throw(
        DimensionMismatch("$label proxy coefficient rows must match primitive count"),
    )
    return proxy_layer
end

function _qwrg_supplement_primitives_and_contraction(
    gaussians::AbstractVector{<:Gaussian},
)
    primitive_gaussians = Gaussian[gaussian for gaussian in gaussians]
    contraction_matrix = Matrix{Float64}(I, length(primitive_gaussians), length(primitive_gaussians))
    return primitive_gaussians, contraction_matrix
end

function _qwrg_supplement_integral_weights(supplement)
    gaussians, contraction_matrix = _qwrg_supplement_primitives_and_contraction(supplement)
    primitive_weights = Float64[integral_weight(gaussian) for gaussian in gaussians]
    weights = vec(transpose(Matrix{Float64}(contraction_matrix)) * primitive_weights)
    return weights
end

function _qwrg_validate_pair_density_weights(
    weights::AbstractVector{<:Real},
    label::AbstractString,
)
    for (index, weight) in pairs(weights)
        weight_value = Float64(weight)
        isfinite(weight_value) ||
            throw(ArgumentError("$label pair-density normalization weight $index is not finite"))
        abs(weight_value) > 1.0e-12 ||
            throw(ArgumentError("$label pair-density normalization weight $index is near zero"))
    end
    return nothing
end

function _qwrg_density_normalized_pair_matrices(
    matrices::AbstractVector{<:AbstractMatrix{<:Real}},
    left_weights::AbstractVector{<:Real},
    right_weights::AbstractVector{<:Real};
    label::AbstractString,
)
    _qwrg_validate_pair_density_weights(left_weights, "$label left")
    _qwrg_validate_pair_density_weights(right_weights, "$label right")
    normalized = Vector{Matrix{Float64}}(undef, length(matrices))
    for (index, matrix) in pairs(matrices)
        size(matrix) == (length(left_weights), length(right_weights)) || throw(
            DimensionMismatch("$label pair-density matrix dimensions must match normalization weights"),
        )
        normalized_matrix = zeros(Float64, size(matrix))
        @inbounds for column in axes(matrix, 2), row in axes(matrix, 1)
            denominator = Float64(left_weights[row]) * Float64(right_weights[column])
            normalized_matrix[row, column] = Float64(matrix[row, column]) / denominator
        end
        normalized[index] = normalized_matrix
    end
    return normalized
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
    ;
    include_factor_terms::Bool = true,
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
    factor = include_factor_terms ?
        [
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
        ] :
        Matrix{Float64}[]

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
    ;
    include_factor_terms::Bool = true,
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
    factor = include_factor_terms ?
        [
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
        ] :
        Matrix{Float64}[]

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

function _qwrg_gausslet_axis_matrix(data, axis::Symbol; squared::Bool = false)
    gg_axis = squared ? data.x2_gg : data.position_gg
    overlap_gg = data.overlap_gg
    ngausslet3d = length(_mapped_cartesian_orbitals(1:size(overlap_gg, 1)))
    gg_block = zeros(Float64, ngausslet3d, ngausslet3d)
    if axis == :x
        _qwrg_fill_product_matrix!(gg_block, gg_axis, overlap_gg, overlap_gg)
    elseif axis == :y
        _qwrg_fill_product_matrix!(gg_block, overlap_gg, gg_axis, overlap_gg)
    elseif axis == :z
        _qwrg_fill_product_matrix!(gg_block, overlap_gg, overlap_gg, gg_axis)
    else
        throw(ArgumentError("axis must be :x, :y, or :z"))
    end
    return gg_block
end

function _qwrg_atomic_cartesian_one_body_aa(
    blocks,
    expansion::CoulombGaussianExpansion;
    Z::Real,
)
    matrix = Matrix{Float64}(blocks.kinetic_aa)
    z_value = Float64(Z)
    for term in eachindex(expansion.coefficients)
        matrix .-= z_value * expansion.coefficients[term] .* blocks.factor_aa[term]
    end
    return Matrix{Float64}(0.5 .* (matrix .+ transpose(matrix)))
end

function _qwrg_cartesian_shell_cross_moment_blocks_3d(
    proxy_layers::NamedTuple{(:x,:y,:z)},
    supplement,
    expansion::CoulombGaussianExpansion,
    ngausslet3d::Integer;
    include_factor_terms::Bool,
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
    factor_ga = include_factor_terms ?
        [zeros(Float64, ncart, norbital) for _ in expansion.exponents] :
        Matrix{Float64}[]

    cross_cache = Dict{Tuple{Int,Symbol},Any}()
    scratch = zeros(Float64, ncart)

    for (orbital_index, orbital) in pairs(supplement.orbitals)
        x_data = get!(cross_cache, (orbital_index, :x)) do
            _qwrg_atomic_axis_cross_data(
                proxy_layers.x,
                orbital,
                :x,
                expansion;
                include_factor_terms,
            )
        end
        y_data = get!(cross_cache, (orbital_index, :y)) do
            _qwrg_atomic_axis_cross_data(
                proxy_layers.y,
                orbital,
                :y,
                expansion;
                include_factor_terms,
            )
        end
        z_data = get!(cross_cache, (orbital_index, :z)) do
            _qwrg_atomic_axis_cross_data(
                proxy_layers.z,
                orbital,
                :z,
                expansion;
                include_factor_terms,
            )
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

            if include_factor_terms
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
    expansion::CoulombGaussianExpansion;
    include_factor_terms::Bool,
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
    factor_aa = include_factor_terms ?
        [zeros(Float64, norbital, norbital) for _ in expansion.exponents] :
        Matrix{Float64}[]

    aa_cache = Dict{Tuple{Int,Int,Symbol},Any}()
    for (left_index, left) in pairs(supplement.orbitals), (right_index, right) in pairs(supplement.orbitals)
        x_data = get!(aa_cache, (left_index, right_index, :x)) do
            _qwrg_atomic_axis_aa_data(left, right, :x, expansion; include_factor_terms)
        end
        y_data = get!(aa_cache, (left_index, right_index, :y)) do
            _qwrg_atomic_axis_aa_data(left, right, :y, expansion; include_factor_terms)
        end
        z_data = get!(aa_cache, (left_index, right_index, :z)) do
            _qwrg_atomic_axis_aa_data(left, right, :z, expansion; include_factor_terms)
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
        if include_factor_terms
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

function _qwrg_mapped_supplement_proxy_layer(
    _basis::MappedUniformBasis,
    gausslet_bundle::_MappedOrdinaryGausslet1DBundle,
)
    return _qwrg_validate_supplement_proxy_layer(
        gausslet_bundle.pgdg_intermediate.auxiliary_layer,
        "explicit atomic Cartesian shell supplement",
    )
end

function _qwrg_atomic_cartesian_blocks_3d(
    gausslet_bundle::_MappedOrdinaryGausslet1DBundle,
    supplement::_AtomicCartesianShellSupplement3D,
    expansion::CoulombGaussianExpansion,
)
    proxy_layer = _qwrg_mapped_supplement_proxy_layer(gausslet_bundle.basis, gausslet_bundle)

    n1d = size(gausslet_bundle.pgdg_intermediate.overlap, 1)
    ngausslet3d = n1d^3
    cross = _qwrg_cartesian_shell_cross_moment_blocks_3d(
        (x = proxy_layer, y = proxy_layer, z = proxy_layer),
        supplement,
        expansion,
        ngausslet3d;
        include_factor_terms = true,
    )
    self = _qwrg_cartesian_shell_self_moment_blocks_3d(
        supplement,
        expansion;
        include_factor_terms = true,
    )

    return (
        overlap_ga = cross.overlap_ga,
        overlap_aa = self.overlap_aa,
        kinetic_ga = cross.kinetic_ga,
        kinetic_aa = self.kinetic_aa,
        position_x_ga = cross.position_x_ga,
        position_y_ga = cross.position_y_ga,
        position_z_ga = cross.position_z_ga,
        position_x_aa = self.position_x_aa,
        position_y_aa = self.position_y_aa,
        position_z_aa = self.position_z_aa,
        x2_x_ga = cross.x2_x_ga,
        x2_y_ga = cross.x2_y_ga,
        x2_z_ga = cross.x2_z_ga,
        x2_x_aa = self.x2_x_aa,
        x2_y_aa = self.x2_y_aa,
        x2_z_aa = self.x2_z_aa,
        factor_ga = cross.factor_ga,
        factor_aa = self.factor_aa,
    )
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

function _qwrg_diatomic_supplement_proxy_layer(
    _axis_basis::MappedUniformBasis,
    bundle::_MappedOrdinaryGausslet1DBundle,
    axis::Symbol,
)
    return _qwrg_validate_supplement_proxy_layer(
        bundle.pgdg_intermediate.auxiliary_layer,
        "bond-aligned diatomic molecular supplement $(axis) axis",
    )
end

function _qwrg_right_contract_cross_matrix(
    primitive_cross::AbstractMatrix{<:Real},
    contraction_matrix::AbstractMatrix{<:Real},
)
    size(primitive_cross, 2) == size(contraction_matrix, 1) || throw(
        DimensionMismatch("Qiu-White proxy cross contraction requires primitive column count to match supplement contraction rows"),
    )
    return Matrix{Float64}(Matrix{Float64}(primitive_cross) * Matrix{Float64}(contraction_matrix))
end

function _qwrg_gaussian_cross_matrix(
    left::AbstractVector{<:Gaussian},
    right::AbstractVector{<:Gaussian},
    builder,
)
    matrix = zeros(Float64, length(left), length(right))
    @inbounds for j in eachindex(right), i in eachindex(left)
        matrix[i, j] = builder(left[i], right[j])
    end
    return matrix
end

function _qwrg_gaussian_cross_matrices(
    left::AbstractVector{<:Gaussian},
    right::AbstractVector{<:Gaussian},
    builders::NamedTuple,
)
    return (
        overlap = _qwrg_gaussian_cross_matrix(left, right, builders.overlap),
        kinetic = _qwrg_gaussian_cross_matrix(left, right, builders.kinetic),
        position = _qwrg_gaussian_cross_matrix(left, right, builders.position),
        x2 = _qwrg_gaussian_cross_matrix(left, right, builders.x2),
    )
end

function _qwrg_gaussian_cross_matrices(
    left::AbstractVector{<:Gaussian},
    right::AbstractVector{<:Gaussian},
    exponents::AbstractVector{<:Real},
    builder,
)
    matrices = Matrix{Float64}[]
    for exponent in exponents
        push!(matrices, _qwrg_gaussian_cross_matrix(left, right, (a, b) -> builder(a, b, Float64(exponent))))
    end
    return matrices
end

function _qwrg_cross_1d_blocks_proxy(
    proxy_layer,
    supplement,
    expansion::CoulombGaussianExpansion,
)
    gaussians, contraction_matrix = _qwrg_supplement_primitives_and_contraction(supplement)
    proxy_gaussians = _qwrg_proxy_gaussian_primitives(proxy_layer)
    scalar_raw = _qwrg_gaussian_cross_matrices(
        proxy_gaussians,
        gaussians,
        (
            overlap = _gaussian_overlap,
            kinetic = _gaussian_kinetic,
            position = _gaussian_position,
            x2 = _gaussian_x2,
        ),
    )
    factor_raw = _qwrg_gaussian_cross_matrices(
        proxy_gaussians,
        gaussians,
        expansion.exponents,
        (a, b, exponent) -> _gaussian_factor(a, b, exponent, 0.0),
    )
    pair_raw = _qwrg_gaussian_cross_matrices(
        proxy_gaussians,
        gaussians,
        expansion.exponents,
        _gaussian_pair_factor,
    )

    return (
        overlap_ga = _qwrg_right_contract_cross_matrix(
            _qwrg_left_contract_cross_matrix(proxy_layer, scalar_raw.overlap),
            contraction_matrix,
        ),
        kinetic_ga = _qwrg_right_contract_cross_matrix(
            _qwrg_left_contract_cross_matrix(proxy_layer, scalar_raw.kinetic),
            contraction_matrix,
        ),
        position_ga = _qwrg_right_contract_cross_matrix(
            _qwrg_left_contract_cross_matrix(proxy_layer, scalar_raw.position),
            contraction_matrix,
        ),
        x2_ga = _qwrg_right_contract_cross_matrix(
            _qwrg_left_contract_cross_matrix(proxy_layer, scalar_raw.x2),
            contraction_matrix,
        ),
        factor_ga = [
            _qwrg_right_contract_cross_matrix(
                _qwrg_left_contract_cross_matrix(proxy_layer, matrix),
                contraction_matrix,
            ) for matrix in factor_raw
        ],
        pair_ga = [
            _qwrg_right_contract_cross_matrix(
                _qwrg_left_contract_cross_matrix(proxy_layer, matrix),
                contraction_matrix,
            ) for matrix in pair_raw
        ],
    )
end

function _qwrg_cross_1d_blocks(
    gausslet_bundle::_MappedOrdinaryGausslet1DBundle,
    supplement,
    expansion::CoulombGaussianExpansion,
)
    # Alg QW-RG step 6: Build the gausslet-Gaussian raw 1D cross blocks on the
    # same contracted proxy route used successfully for the pair terms:
    # analytic Gaussian primitive cross blocks plus contraction only on the
    # gausslet side. This keeps the base PGDG one-body side off midpoint
    # sampling as well.
    # See docs/src/algorithms/qiu_white_residual_gaussian_route.md.
    proxy_layer = _qwrg_mapped_supplement_proxy_layer(gausslet_bundle.basis, gausslet_bundle)
    return _qwrg_cross_1d_blocks_proxy(proxy_layer, supplement, expansion)
end

function _qwrg_split_block_matrices(
    gausslet_bundle::_MappedOrdinaryGausslet1DBundle,
    supplement,
    expansion::CoulombGaussianExpansion,
)
    # Alg QW-RG step 6: Build split 1D raw-space blocks in the legacy style:
    # gausslet-gausslet from the existing gausslet side, Gaussian-Gaussian
    # analytically, and gausslet-Gaussian by a dedicated cross-block route.
    # See docs/src/algorithms/qiu_white_residual_gaussian_route.md.
    gausslet_blocks = _qwrg_gausslet_1d_blocks(gausslet_bundle)
    gaussian_blocks = _qwrg_gaussian_analytic_blocks(supplement, expansion)
    cross_blocks = _qwrg_cross_1d_blocks(gausslet_bundle, supplement, expansion)
    return merge(gausslet_blocks, cross_blocks, gaussian_blocks)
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

function _qwrg_fill_product_matrix!(
    destination::AbstractMatrix{<:Real},
    x::AbstractMatrix{<:Real},
    y::AbstractMatrix{<:Real},
    z::AbstractMatrix{<:Real},
)
    size(destination, 1) == size(x, 1) * size(y, 1) * size(z, 1) || throw(
        ArgumentError("Qiu-White separable 3D matrix assembly requires matching row dimensions"),
    )
    size(destination, 2) == size(x, 2) * size(y, 2) * size(z, 2) || throw(
        ArgumentError("Qiu-White separable 3D matrix assembly requires matching column dimensions"),
    )
    row = 0
    @inbounds for ix in axes(x, 1), iy in axes(y, 1), iz in axes(z, 1)
        row += 1
        column = 0
        for jx in axes(x, 2), jy in axes(y, 2), jz in axes(z, 2)
            column += 1
            destination[row, column] =
                x[ix, jx] * y[iy, jy] * z[iz, jz]
        end
    end
    return destination
end

function _qwrg_gausslet_one_body_matrix(
    data,
    expansion::CoulombGaussianExpansion;
    Z::Real,
)
    overlap = data.overlap_gg
    kinetic = data.kinetic_gg
    n3 = size(overlap, 1)^3
    hamiltonian = zeros(Float64, n3, n3)
    scratch = zeros(Float64, n3, n3)
    _qwrg_fill_product_matrix!(hamiltonian, kinetic, overlap, overlap)
    _qwrg_fill_product_matrix!(scratch, overlap, kinetic, overlap)
    hamiltonian .+= scratch
    _qwrg_fill_product_matrix!(scratch, overlap, overlap, kinetic)
    hamiltonian .+= scratch
    hamiltonian .+= _mapped_coulomb_expanded_symmetric_matrix(
        -Float64(Z) .* expansion.coefficients,
        data.factor_gg_terms,
        data.factor_gg_terms,
        data.factor_gg_terms,
    )
    return 0.5 .* (hamiltonian .+ transpose(hamiltonian))
end

function _qwrg_gausslet_interaction_matrix(data, expansion::CoulombGaussianExpansion)
    return _mapped_coulomb_expanded_symmetric_matrix(
        expansion.coefficients,
        data.pair_gg_terms,
        data.pair_gg_terms,
        data.pair_gg_terms,
    )
end

function _qwrg_gaussian_analytic_blocks(
    supplement,
    expansion::CoulombGaussianExpansion,
)
    gaussians, contraction_matrix = _qwrg_supplement_primitives_and_contraction(supplement)
    gaussian_set = PrimitiveSet1D(
        AbstractPrimitiveFunction1D[gaussian for gaussian in gaussians];
        name = :qiu_white_analytic_gaussians,
    )
    primitive_factors = Matrix{Float64}[
        Matrix{Float64}(gaussian_factor_matrix(
            gaussian_set;
            exponent = exponent,
            center = 0.0,
        )) for exponent in expansion.exponents
    ]
    primitive_pair_factors = _primitive_pair_gaussian_factor_matrices(
        gaussian_set,
        _select_primitive_matrix_backend(gaussian_set);
        exponents = expansion.exponents,
    )
    factor_terms = _congruence_transform_terms(_term_tensor(primitive_factors), contraction_matrix)
    pair_terms = _congruence_transform_terms(_term_tensor(primitive_pair_factors), contraction_matrix)
    return (
        overlap_aa = _congruence_transform(Matrix{Float64}(overlap_matrix(gaussian_set)), contraction_matrix),
        kinetic_aa = _congruence_transform(Matrix{Float64}(kinetic_matrix(gaussian_set)), contraction_matrix),
        position_aa = _congruence_transform(Matrix{Float64}(position_matrix(gaussian_set)), contraction_matrix),
        x2_aa = _congruence_transform(Matrix{Float64}(_x2_matrix(gaussian_set)), contraction_matrix),
        factor_aa = _tensor_to_matrix_vector(factor_terms),
        pair_aa = _tensor_to_matrix_vector(pair_terms),
    )
end

function _qwrg_same_nuclei(
    left::AbstractVector{<:NTuple{3,<:Real}},
    right::AbstractVector{<:NTuple{3,<:Real}};
    tol::Real = 1.0e-12,
)
    length(left) == length(right) || return false
    for index in eachindex(left, right)
        for axis in 1:3
            abs(Float64(left[index][axis]) - Float64(right[index][axis])) <= tol || return false
        end
    end
    return true
end
