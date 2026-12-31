function _cartesian_product_states(axis_counts::NTuple{3,Int})
    nx, ny, nz = axis_counts
    states = Vector{NTuple{3,Int}}(undef, nx * ny * nz)
    index = 0
    for ix in 1:nx, iy in 1:ny, iz in 1:nz
        index += 1
        states[index] = (ix, iy, iz)
    end
    return states
end

# Overlaps can be computed for a product basis, for a contraction of one, and for one of these with residual Gaussians.
function _cartesian_supports_exact_hybrid_overlap(representation::CartesianBasisRepresentation3D)
    kind = representation.metadata.parent_kind
    kind == :cartesian_product_basis && return true
    kind == :cartesian_plus_supplement_raw || return false
    (; cartesian_parent_representation, supplement_representation) = representation.parent_data
    return cartesian_parent_representation.metadata.parent_kind == :cartesian_product_basis && all(
        orbital -> orbital.primitive_normalization == :axiswise_normalized_cartesian_gaussian, supplement_representation.orbitals)
end

_cartesian_cross_overlap_error(left, right) = ArgumentError(
    "overlaps are only calculated for product bases, contractions of them, and these with residual Gaussians made of normalized " *
    "Gaussians, not for parents of the kinds :$(left.metadata.parent_kind) and :$(right.metadata.parent_kind)")

function _cartesian_parent_state_basis(
    representation::CartesianBasisRepresentation3D,
)
    if representation.contraction_kind == :dense &&
       representation.support_indices !== nothing &&
       representation.support_states !== nothing
        return (
            states = representation.support_states,
            coefficients = Matrix{Float64}(representation.coefficient_matrix[representation.support_indices, :]),
        )
    elseif representation.contraction_kind == :dense
        return (
            states = _cartesian_product_states(representation.metadata.parent_axis_counts),
            coefficients = Matrix{Float64}(representation.coefficient_matrix),
        )
    elseif representation.contraction_kind == :identity
        return (
            states = _cartesian_product_states(representation.metadata.parent_axis_counts),
            coefficients = nothing,
        )
    end
    throw(
        ArgumentError(
            "unsupported Cartesian representation contraction kind :$(representation.contraction_kind)",
        ),
    )
end

function _cartesian_basis_supplement_axis_primitive_cross(
    basis::BasisRepresentation1D,
    orbital::CartesianGaussianShellOrbitalRepresentation3D,
    axis::Symbol,
)
    basis_primitives = collect(primitives(primitive_set(basis)))
    all(primitive -> primitive isa Gaussian, basis_primitives) || throw(
        ArgumentError(
            "the overlap with Gaussians needs a basis whose one-dimensional functions are sums of Gaussians",
        ),
    )
    center_value =
        axis == :x ? orbital.center[1] :
        axis == :y ? orbital.center[2] :
        axis == :z ? orbital.center[3] :
        throw(ArgumentError("axis must be :x, :y, or :z"))
    power =
        axis == :x ? orbital.angular_powers[1] :
        axis == :y ? orbital.angular_powers[2] :
        axis == :z ? orbital.angular_powers[3] :
        throw(ArgumentError("axis must be :x, :y, or :z"))
    primitive_cross = zeros(Float64, length(basis_primitives), length(orbital.exponents))
    for (row, primitive) in pairs(basis_primitives)
        alpha_basis = _qwrg_gaussian_exponent(primitive::Gaussian)
        for column in eachindex(orbital.exponents)
            exponent = Float64(orbital.exponents[column])
            prefactor = _qwrg_atomic_shell_prefactor(exponent, power)
            primitive_cross[row, column] = _qwrg_atomic_basic_integral(
                alpha_basis,
                primitive.center_value,
                0,
                1.0,
                exponent,
                center_value,
                power,
                prefactor,
            )
        end
    end
    return Matrix{Float64}(transpose(basis.coefficient_matrix) * primitive_cross)
end

function _cartesian_basis_supplement_cross(
    basis::CartesianBasisRepresentation3D,
    supplement::CartesianGaussianShellSupplementRepresentation3D,
)
    isempty(supplement.orbitals) && return zeros(Float64, basis.metadata.final_dimension, 0)
    parent = _cartesian_parent_state_basis(basis)
    raw_cross = zeros(Float64, length(parent.states), length(supplement.orbitals))
    for (column, orbital) in pairs(supplement.orbitals)
        overlap_x = _cartesian_basis_supplement_axis_primitive_cross(
            basis.axis_representations.x,
            orbital,
            :x,
        )
        overlap_y = _cartesian_basis_supplement_axis_primitive_cross(
            basis.axis_representations.y,
            orbital,
            :y,
        )
        overlap_z = _cartesian_basis_supplement_axis_primitive_cross(
            basis.axis_representations.z,
            orbital,
            :z,
        )
        @inbounds for (row, (ix, iy, iz)) in pairs(parent.states)
            value = 0.0
            for primitive in eachindex(orbital.coefficients)
                value +=
                    Float64(orbital.coefficients[primitive]) *
                    overlap_x[ix, primitive] *
                    overlap_y[iy, primitive] *
                    overlap_z[iz, primitive]
            end
            raw_cross[row, column] = value
        end
    end
    if parent.coefficients !== nothing
        return Matrix{Float64}(transpose(parent.coefficients) * raw_cross)
    end
    return raw_cross
end

function _cartesian_supplement_orbital_axis_overlap_matrix(
    left::CartesianGaussianShellOrbitalRepresentation3D,
    right::CartesianGaussianShellOrbitalRepresentation3D,
    axis::Symbol,
)
    left.primitive_normalization == :axiswise_normalized_cartesian_gaussian || throw(
        ArgumentError("unsupported left supplement primitive normalization :$(left.primitive_normalization)"),
    )
    right.primitive_normalization == :axiswise_normalized_cartesian_gaussian || throw(
        ArgumentError("unsupported right supplement primitive normalization :$(right.primitive_normalization)"),
    )
    center_left =
        axis == :x ? left.center[1] :
        axis == :y ? left.center[2] :
        axis == :z ? left.center[3] :
        throw(ArgumentError("axis must be :x, :y, or :z"))
    center_right =
        axis == :x ? right.center[1] :
        axis == :y ? right.center[2] :
        right.center[3]
    power_left =
        axis == :x ? left.angular_powers[1] :
        axis == :y ? left.angular_powers[2] :
        left.angular_powers[3]
    power_right =
        axis == :x ? right.angular_powers[1] :
        axis == :y ? right.angular_powers[2] :
        right.angular_powers[3]
    matrix = zeros(Float64, length(left.exponents), length(right.exponents))
    for j in eachindex(right.exponents)
        exponent_right = Float64(right.exponents[j])
        prefactor_right = _qwrg_atomic_shell_prefactor(exponent_right, power_right)
        for i in eachindex(left.exponents)
            exponent_left = Float64(left.exponents[i])
            prefactor_left = _qwrg_atomic_shell_prefactor(exponent_left, power_left)
            matrix[i, j] = _qwrg_atomic_basic_integral(
                exponent_left,
                center_left,
                power_left,
                prefactor_left,
                exponent_right,
                center_right,
                power_right,
                prefactor_right,
            )
        end
    end
    return matrix
end

function _cartesian_supplement_cross_overlap(
    left::CartesianGaussianShellSupplementRepresentation3D,
    right::CartesianGaussianShellSupplementRepresentation3D,
)
    matrix = zeros(Float64, length(left.orbitals), length(right.orbitals))
    for (row, left_orbital) in pairs(left.orbitals), (column, right_orbital) in pairs(right.orbitals)
        overlap_x = _cartesian_supplement_orbital_axis_overlap_matrix(
            left_orbital,
            right_orbital,
            :x,
        )
        overlap_y = _cartesian_supplement_orbital_axis_overlap_matrix(
            left_orbital,
            right_orbital,
            :y,
        )
        overlap_z = _cartesian_supplement_orbital_axis_overlap_matrix(
            left_orbital,
            right_orbital,
            :z,
        )
        primitive_overlap =
            Matrix{Float64}(overlap_x) .* Matrix{Float64}(overlap_y) .* Matrix{Float64}(overlap_z)
        matrix[row, column] =
            Float64(dot(left_orbital.coefficients, primitive_overlap * right_orbital.coefficients))
    end
    return matrix
end

# A basis with residual Gaussians in parts: its gausslets, its Gaussians, and the matrix that makes the final functions of both.
function _cartesian_raw_components(representation::CartesianBasisRepresentation3D)
    _cartesian_supports_exact_hybrid_overlap(representation) ||
        throw(_cartesian_cross_overlap_error(representation, representation))
    representation.metadata.parent_kind == :cartesian_product_basis && return (gausslets = representation,
        gaussians = _cartesian_empty_supplement_representation(), raw_to_final = LinearAlgebra.I)
    return (gausslets = representation.parent_data.cartesian_parent_representation,
        gaussians = representation.parent_data.supplement_representation, raw_to_final = representation.coefficient_matrix)
end
