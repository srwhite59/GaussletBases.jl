_cartesian_product_states((nx, ny, nz)::NTuple{3,Int}) = [(ix, iy, iz) for ix in 1:nx for iy in 1:ny for iz in 1:nz]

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

# The lattice sites of a representation, and the coefficients of its functions there. Without coefficients the functions are the gausslets.
function _cartesian_parent_state_basis(representation::CartesianBasisRepresentation3D)
    (; contraction_kind, coefficient_matrix, support_indices, support_states) = representation
    contraction_kind in (:dense, :identity) ||
        throw(ArgumentError("unsupported Cartesian representation contraction kind :$contraction_kind"))
    contraction_kind == :dense && !isnothing(support_indices) && !isnothing(support_states) &&
        return (states = support_states, coefficients = Matrix{Float64}(coefficient_matrix[support_indices, :]))
    return (states = _cartesian_product_states(representation.metadata.parent_axis_counts),
        coefficients = contraction_kind == :dense ? Matrix{Float64}(coefficient_matrix) : nothing)
end

# The overlaps of the functions of one axis (1, 2 or 3) with the parts of a Gaussian orbital on this axis.
function _cartesian_basis_supplement_axis_primitive_cross(
    basis::BasisRepresentation1D, orbital::CartesianGaussianShellOrbitalRepresentation3D, axis::Int)
    gaussians = collect(primitives(primitive_set(basis)))
    all(g -> g isa Gaussian, gaussians) || throw(ArgumentError(
        "the overlap with Gaussians needs a basis whose one-dimensional functions are sums of Gaussians"))
    center, power = orbital.center[axis], orbital.angular_powers[axis]
    cross = Float64[_qwrg_atomic_basic_integral(_qwrg_gaussian_exponent(g), g.center_value, 0, 1.0,
        exponent, center, power, _qwrg_atomic_shell_prefactor(exponent, power)) for g in gaussians, exponent in orbital.exponents]
    return Matrix{Float64}(transpose(basis.coefficient_matrix) * cross)
end

function _cartesian_basis_supplement_cross(
    basis::CartesianBasisRepresentation3D,
    supplement::CartesianGaussianShellSupplementRepresentation3D,
)
    isempty(supplement.orbitals) && return zeros(Float64, basis.metadata.final_dimension, 0)
    parent = _cartesian_parent_state_basis(basis)
    raw_cross = zeros(Float64, length(parent.states), length(supplement.orbitals))
    for (column, orbital) in pairs(supplement.orbitals)
        x, y, z = ntuple(axis -> _cartesian_basis_supplement_axis_primitive_cross(basis.axis_representations[axis], orbital, axis), 3)
        @inbounds for (row, (ix, iy, iz)) in pairs(parent.states)
            value = 0.0
            for primitive in eachindex(orbital.coefficients)
                value += orbital.coefficients[primitive] * x[ix, primitive] * y[iy, primitive] * z[iz, primitive]
            end
            raw_cross[row, column] = value
        end
    end
    return isnothing(parent.coefficients) ? raw_cross : Matrix{Float64}(transpose(parent.coefficients) * raw_cross)
end

# The overlaps between the parts of two Gaussian orbitals on one axis (1, 2 or 3).
function _cartesian_supplement_orbital_axis_overlap_matrix(
    left::CartesianGaussianShellOrbitalRepresentation3D, right::CartesianGaussianShellOrbitalRepresentation3D, axis::Int)
    part(orbital, exponent) = (exponent, orbital.center[axis], orbital.angular_powers[axis],
        _qwrg_atomic_shell_prefactor(exponent, orbital.angular_powers[axis]))
    return Float64[_qwrg_atomic_basic_integral(a..., b...)
        for a in part.(Ref(left), left.exponents), b in part.(Ref(right), right.exponents)]
end

function _cartesian_supplement_cross_overlap(
    left::CartesianGaussianShellSupplementRepresentation3D,
    right::CartesianGaussianShellSupplementRepresentation3D,
)
    for orbital in [left.orbitals; right.orbitals]
        orbital.primitive_normalization == :axiswise_normalized_cartesian_gaussian || throw(ArgumentError(
            "Gaussian $(orbital.label): unsupported primitive normalization :$(orbital.primitive_normalization)"))
    end
    matrix = zeros(Float64, length(left.orbitals), length(right.orbitals))
    for (column, b) in pairs(right.orbitals), (row, a) in pairs(left.orbitals)
        x, y, z = ntuple(axis -> _cartesian_supplement_orbital_axis_overlap_matrix(a, b, axis), 3)
        matrix[row, column] = dot(a.coefficients, (x .* y .* z) * b.coefficients)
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
