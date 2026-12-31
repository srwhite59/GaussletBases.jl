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

function _cartesian_product_cross_overlap(
    left_states::AbstractVector{<:NTuple{3,Int}},
    right_states::AbstractVector{<:NTuple{3,Int}},
    overlap_x::AbstractMatrix{<:Real},
    overlap_y::AbstractMatrix{<:Real},
    overlap_z::AbstractMatrix{<:Real},
)
    matrix = zeros(Float64, length(left_states), length(right_states))
    for (row, (ix_left, iy_left, iz_left)) in pairs(left_states)
        for (column, (ix_right, iy_right, iz_right)) in pairs(right_states)
            matrix[row, column] =
                overlap_x[ix_left, ix_right] *
                overlap_y[iy_left, iy_right] *
                overlap_z[iz_left, iz_right]
        end
    end
    return matrix
end

struct _CartesianNestedFactorizedBasis3D
    x_functions::Matrix{Float64}
    y_functions::Matrix{Float64}
    z_functions::Matrix{Float64}
    basis_triplets::Vector{NTuple{3,Int}}
    basis_amplitudes::Vector{Float64}
end

function _nested_zero_small!(values::AbstractVector{Float64}; atol::Float64)
    @inbounds for index in eachindex(values)
        abs(values[index]) <= atol && (values[index] = 0.0)
    end
    return values
end

function _nested_axis_functions_match(
    existing::AbstractVector{Float64},
    candidate::AbstractVector{Float64};
    atol::Float64,
)
    length(existing) == length(candidate) || return false
    @inbounds for index in eachindex(existing)
        abs(existing[index] - candidate[index]) <= atol || return false
    end
    return true
end

function _nested_axis_function_lookup_key(
    candidate::AbstractVector{Float64};
    atol::Float64,
)
    signature_scale = max(16.0 * atol, eps(Float64))
    first_nonzero = 0
    last_nonzero = 0
    nonzero_count = 0
    l1_norm = 0.0
    l2_norm = 0.0
    quarter_index = max(1, Int(cld(length(candidate), 4)))
    middle_index = max(1, Int(cld(length(candidate), 2)))
    three_quarter_index = max(1, Int(cld(3 * length(candidate), 4)))
    quarter_value = candidate[quarter_index]
    middle_value = candidate[middle_index]
    three_quarter_value = candidate[three_quarter_index]
    end_value = candidate[end]
    @inbounds for index in eachindex(candidate)
        value = candidate[index]
        if value != 0.0
            nonzero_count += 1
            first_nonzero == 0 && (first_nonzero = index)
            last_nonzero = index
        end
        l1_norm += abs(value)
        l2_norm += value * value
    end
    return hash(
        (
            length(candidate),
            first_nonzero,
            last_nonzero,
            nonzero_count,
            round(quarter_value / signature_scale),
            round(middle_value / signature_scale),
            round(three_quarter_value / signature_scale),
            round(end_value / signature_scale),
            round(l1_norm / signature_scale),
            round(l2_norm / signature_scale),
        ),
        zero(UInt),
    )
end

function _nested_find_or_push_axis_function!(
    functions::Vector{Vector{Float64}},
    lookup::Dict{UInt,Vector{Int}},
    candidate::AbstractVector{Float64};
    atol::Float64,
)
    key = _nested_axis_function_lookup_key(candidate; atol = atol)
    candidate_indices = get(lookup, key, Int[])
    for index in candidate_indices
        existing = functions[index]
        _nested_axis_functions_match(existing, candidate; atol = atol) && return index
    end
    for (index, existing) in enumerate(functions)
        _nested_axis_functions_match(existing, candidate; atol = atol) || continue
        push!(get!(lookup, key, Int[]), index)
        return index
    end
    push!(functions, Vector{Float64}(candidate))
    index = length(functions)
    push!(get!(lookup, key, Int[]), index)
    return index
end

function _nested_extract_factorized_basis(
    coefficient_matrix::AbstractMatrix{<:Real},
    dims::NTuple{3,Int};
    atol::Float64 = 1.0e-12,
)
    nparent = prod(dims)
    size(coefficient_matrix, 1) == nparent || throw(
        ArgumentError("nested factorized-basis extraction requires parent rows matching the Cartesian box volume"),
    )
    nx, ny, nz = dims
    yz_plane = ny * nz
    nfixed = size(coefficient_matrix, 2)
    x_functions = Vector{Vector{Float64}}()
    y_functions = Vector{Vector{Float64}}()
    z_functions = Vector{Vector{Float64}}()
    sizehint!(x_functions, nfixed)
    sizehint!(y_functions, nfixed)
    sizehint!(z_functions, nfixed)
    x_lookup = Dict{UInt,Vector{Int}}()
    y_lookup = Dict{UInt,Vector{Int}}()
    z_lookup = Dict{UInt,Vector{Int}}()
    basis_triplets = Vector{NTuple{3,Int}}(undef, nfixed)
    basis_amplitudes = Vector{Float64}(undef, nfixed)
    x_vector = Vector{Float64}(undef, nx)
    y_vector = Vector{Float64}(undef, ny)
    z_vector = Vector{Float64}(undef, nz)

    for column in 1:nfixed
        coefficients = @view coefficient_matrix[:, column]
        anchor = 0
        @inbounds for index in 1:nparent
            abs(Float64(coefficients[index])) > atol || continue
            anchor = index
            break
        end
        anchor == 0 && throw(
            ArgumentError("nested factorized-basis extraction requires every retained fixed column to have at least one nonzero parent row"),
        )
        ix0, iy0, iz0 = _cartesian_unflat_index(anchor, dims)
        amplitude = Float64(coefficients[anchor])
        amplitude_inv = inv(amplitude)
        x_offset = (iy0 - 1) * nz + iz0
        @inbounds for ix in 1:nx
            x_vector[ix] = Float64(coefficients[(ix - 1) * yz_plane + x_offset]) * amplitude_inv
        end
        y_offset = (ix0 - 1) * yz_plane + iz0
        @inbounds for iy in 1:ny
            y_vector[iy] = Float64(coefficients[y_offset + (iy - 1) * nz]) * amplitude_inv
        end
        z_offset = (ix0 - 1) * yz_plane + (iy0 - 1) * nz
        @inbounds for iz in 1:nz
            z_vector[iz] = Float64(coefficients[z_offset + iz]) * amplitude_inv
        end
        _nested_zero_small!(x_vector; atol = atol)
        _nested_zero_small!(y_vector; atol = atol)
        _nested_zero_small!(z_vector; atol = atol)

        column_error = 0.0
        @inbounds for ix in 1:nx
            x_scale = amplitude * x_vector[ix]
            x_base = (ix - 1) * yz_plane
            for iy in 1:ny
                xy_scale = x_scale * y_vector[iy]
                yz_base = x_base + (iy - 1) * nz
                for iz in 1:nz
                    error =
                        abs(xy_scale * z_vector[iz] - Float64(coefficients[yz_base + iz]))
                    column_error = max(column_error, error)
                end
            end
        end
        column_error <= 1.0e3 * atol || throw(
            ArgumentError("nested factorized-basis extraction failed to reconstruct fixed column $column to roundoff (max error = $column_error)"),
        )

        x_index = _nested_find_or_push_axis_function!(x_functions, x_lookup, x_vector; atol = atol)
        y_index = _nested_find_or_push_axis_function!(y_functions, y_lookup, y_vector; atol = atol)
        z_index = _nested_find_or_push_axis_function!(z_functions, z_lookup, z_vector; atol = atol)
        basis_triplets[column] = (x_index, y_index, z_index)
        basis_amplitudes[column] = amplitude
    end

    return _CartesianNestedFactorizedBasis3D(
        hcat(x_functions...),
        hcat(y_functions...),
        hcat(z_functions...),
        basis_triplets,
        basis_amplitudes,
    )
end

function _cartesian_identity_factorized_basis(
    axis_counts::NTuple{3,Int},
)
    nx, ny, nz = axis_counts
    return _CartesianNestedFactorizedBasis3D(
        Matrix{Float64}(LinearAlgebra.I, nx, nx),
        Matrix{Float64}(LinearAlgebra.I, ny, ny),
        Matrix{Float64}(LinearAlgebra.I, nz, nz),
        _cartesian_product_states(axis_counts),
        ones(Float64, nx * ny * nz),
    )
end

function _cartesian_factorized_parent_basis(
    representation::CartesianBasisRepresentation3D,
)
    representation.metadata.parent_kind == :cartesian_product_basis || throw(
        ArgumentError(
            "Cartesian factorized parent extraction requires a pure Cartesian-product parent space, got :$(representation.metadata.parent_kind)",
        ),
    )
    if representation.contraction_kind == :identity
        return _cartesian_identity_factorized_basis(representation.metadata.parent_axis_counts)
    elseif representation.contraction_kind == :dense
        representation.coefficient_matrix === nothing && throw(
            ArgumentError(
                "Cartesian factorized parent extraction requires an explicit coefficient matrix",
            ),
        )
        return _nested_extract_factorized_basis(
            representation.coefficient_matrix,
            representation.metadata.parent_axis_counts,
        )
    end
    throw(
        ArgumentError(
            "Cartesian factorized parent extraction does not support contraction kind :$(representation.contraction_kind)",
        ),
    )
end

function _cartesian_factorized_axis_cross_table(
    left_functions::AbstractMatrix{<:Real},
    left_axis::BasisRepresentation1D,
    right_functions::AbstractMatrix{<:Real},
    right_axis::BasisRepresentation1D,
)
    basis_cross = _basis_cross_overlap_1d(left_axis, right_axis)
    scratch = Matrix{Float64}(undef, size(left_functions, 2), size(basis_cross, 2))
    table = Matrix{Float64}(undef, size(left_functions, 2), size(right_functions, 2))
    mul!(scratch, transpose(left_functions), basis_cross)
    mul!(table, scratch, right_functions)
    return table
end

# The three one-dimensional overlap tables. Equal axes share one.
function _cartesian_factorized_axis_cross_tables(
    left::CartesianBasisRepresentation3D,
    right::CartesianBasisRepresentation3D,
    left_factorized::_CartesianNestedFactorizedBasis3D,
    right_factorized::_CartesianNestedFactorizedBasis3D,
)
    x, y, z = (
        (left_factorized.x_functions, left.axis_representations.x, right_factorized.x_functions, right.axis_representations.x),
        (left_factorized.y_functions, left.axis_representations.y, right_factorized.y_functions, right.axis_representations.y),
        (left_factorized.z_functions, left.axis_representations.z, right_factorized.z_functions, right.axis_representations.z),
    )
    same(a, b) = isequal(a[1], b[1]) && isequal(a[3], b[3]) &&
        _structural_isequal(a[2].metadata, b[2].metadata) && _structural_isequal(a[4].metadata, b[4].metadata)
    table_x = _cartesian_factorized_axis_cross_table(x...)
    table_y = same(x, y) ? table_x : _cartesian_factorized_axis_cross_table(y...)
    table_z = same(x, z) ? table_x : same(y, z) ? table_y : _cartesian_factorized_axis_cross_table(z...)
    return (x = table_x, y = table_y, z = table_z)
end

function _cartesian_factorized_contract_axis_x(
    overlap_x::AbstractMatrix{<:Real},
    tensor::Array{Float64,4},
)
    contracted = overlap_x * reshape(tensor, size(tensor, 1), :)
    return reshape(
        contracted,
        size(overlap_x, 1),
        size(tensor, 2),
        size(tensor, 3),
        size(tensor, 4),
    )
end

function _cartesian_factorized_contract_axis_y(
    overlap_y::AbstractMatrix{<:Real},
    tensor::Array{Float64,4},
)
    permuted = PermutedDimsArray(tensor, (2, 1, 3, 4))
    contracted = overlap_y * reshape(permuted, size(tensor, 2), :)
    return permutedims(
        reshape(
            contracted,
            size(overlap_y, 1),
            size(tensor, 1),
            size(tensor, 3),
            size(tensor, 4),
        ),
        (2, 1, 3, 4),
    )
end

function _cartesian_factorized_contract_axis_z(
    overlap_z::AbstractMatrix{<:Real},
    tensor::Array{Float64,4},
)
    permuted = PermutedDimsArray(tensor, (3, 1, 2, 4))
    contracted = overlap_z * reshape(permuted, size(tensor, 3), :)
    return permutedims(
        reshape(
            contracted,
            size(overlap_z, 1),
            size(tensor, 1),
            size(tensor, 2),
            size(tensor, 4),
        ),
        (2, 3, 1, 4),
    )
end

function _cartesian_factorized_cartesian_cross_overlap(
    left_factorized::_CartesianNestedFactorizedBasis3D,
    right_factorized::_CartesianNestedFactorizedBasis3D,
    axis_cross_tables::NamedTuple{(:x, :y, :z)};
    block_columns::Int = 32,
)
    ncols = length(right_factorized.basis_triplets)
    left_dimension = length(left_factorized.basis_triplets)
    result = zeros(Float64, left_dimension, ncols)
    right_triplets = right_factorized.basis_triplets
    right_amplitudes = right_factorized.basis_amplitudes
    left_triplets = left_factorized.basis_triplets
    left_amplitudes = left_factorized.basis_amplitudes
    nx_right = size(right_factorized.x_functions, 2)
    ny_right = size(right_factorized.y_functions, 2)
    nz_right = size(right_factorized.z_functions, 2)

    for first_column in 1:block_columns:ncols
        last_column = min(ncols, first_column + block_columns - 1)
        block_range = first_column:last_column
        block_size = length(block_range)
        aggregated = zeros(Float64, nx_right, ny_right, nz_right, block_size)
        @inbounds for (local_column, global_column) in enumerate(block_range)
            ix, iy, iz = right_triplets[global_column]
            aggregated[ix, iy, iz, local_column] = right_amplitudes[global_column]
        end

        aggregated = _cartesian_factorized_contract_axis_x(axis_cross_tables.x, aggregated)
        aggregated = _cartesian_factorized_contract_axis_y(axis_cross_tables.y, aggregated)
        aggregated = _cartesian_factorized_contract_axis_z(axis_cross_tables.z, aggregated)

        @inbounds for basis_index in eachindex(left_triplets)
            ix, iy, iz = left_triplets[basis_index]
            amplitude = left_amplitudes[basis_index]
            for (local_column, global_column) in enumerate(block_range)
                result[basis_index, global_column] =
                    amplitude * aggregated[ix, iy, iz, local_column]
            end
        end
    end
    return result
end

function _cartesian_factorized_cartesian_cross_apply(
    left_factorized::_CartesianNestedFactorizedBasis3D,
    right_factorized::_CartesianNestedFactorizedBasis3D,
    axis_cross_tables::NamedTuple{(:x, :y, :z)},
    right_coefficients::AbstractMatrix{<:Real},
    ;
    block_columns::Int = 8,
)
    nright = length(right_factorized.basis_triplets)
    size(right_coefficients, 1) == nright || throw(
        DimensionMismatch(
            "factorized Cartesian cross apply expected $nright source Cartesian rows, got $(size(right_coefficients, 1))",
        ),
    )
    ncols = size(right_coefficients, 2)
    result = zeros(Float64, length(left_factorized.basis_triplets), ncols)
    right_triplets = right_factorized.basis_triplets
    right_amplitudes = right_factorized.basis_amplitudes
    left_triplets = left_factorized.basis_triplets
    left_amplitudes = left_factorized.basis_amplitudes
    nx_right = size(right_factorized.x_functions, 2)
    ny_right = size(right_factorized.y_functions, 2)
    nz_right = size(right_factorized.z_functions, 2)

    for first_column in 1:block_columns:ncols
        last_column = min(ncols, first_column + block_columns - 1)
        block_range = first_column:last_column
        block_size = length(block_range)
        aggregated = zeros(Float64, nx_right, ny_right, nz_right, block_size)
        @inbounds for source_index in eachindex(right_triplets)
            ix, iy, iz = right_triplets[source_index]
            amplitude = right_amplitudes[source_index]
            for (local_column, global_column) in enumerate(block_range)
                aggregated[ix, iy, iz, local_column] +=
                    amplitude * Float64(right_coefficients[source_index, global_column])
            end
        end

        aggregated = _cartesian_factorized_contract_axis_x(axis_cross_tables.x, aggregated)
        aggregated = _cartesian_factorized_contract_axis_y(axis_cross_tables.y, aggregated)
        aggregated = _cartesian_factorized_contract_axis_z(axis_cross_tables.z, aggregated)

        @inbounds for target_index in eachindex(left_triplets)
            ix, iy, iz = left_triplets[target_index]
            amplitude = left_amplitudes[target_index]
            for (local_column, global_column) in enumerate(block_range)
                result[target_index, global_column] =
                    amplitude * aggregated[ix, iy, iz, local_column]
            end
        end
    end
    return result
end

function _cartesian_same_parent_raw_identity(
    left::CartesianBasisRepresentation3D,
    right::CartesianBasisRepresentation3D,
)
    left.metadata.parent_kind == :cartesian_product_basis || return false
    right.metadata.parent_kind == :cartesian_product_basis || return false
    left.metadata.parent_axis_counts == right.metadata.parent_axis_counts || return false
    left.metadata.parent_dimension == right.metadata.parent_dimension || return false
    isequal(left.parent_labels, right.parent_labels) || return false
    isequal(left.parent_centers, right.parent_centers) || return false
    return true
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

function _cartesian_parent_cross_overlap(
    left::CartesianBasisRepresentation3D,
    right::CartesianBasisRepresentation3D,
)
    overlap_x = _basis_cross_overlap_1d(left.axis_representations.x, right.axis_representations.x)
    overlap_y = _basis_cross_overlap_1d(left.axis_representations.y, right.axis_representations.y)
    overlap_z = _basis_cross_overlap_1d(left.axis_representations.z, right.axis_representations.z)

    if left.contraction_kind == :identity && right.contraction_kind == :identity
        return Matrix{Float64}(kron(overlap_x, kron(overlap_y, overlap_z)))
    end

    left_parent = _cartesian_parent_state_basis(left)
    right_parent = _cartesian_parent_state_basis(right)
    raw_cross = _cartesian_product_cross_overlap(
        left_parent.states,
        right_parent.states,
        overlap_x,
        overlap_y,
        overlap_z,
    )

    if left_parent.coefficients !== nothing
        raw_cross = Matrix{Float64}(transpose(left_parent.coefficients) * raw_cross)
    end
    if right_parent.coefficients !== nothing
        raw_cross = Matrix{Float64}(raw_cross * right_parent.coefficients)
    end
    return raw_cross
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

# <left|right> with residual Gaussians on one side or on both. The four blocks belong to gausslets and Gaussians.
function _cartesian_mixed_raw_cross_overlap(left::CartesianBasisRepresentation3D, right::CartesianBasisRepresentation3D)
    a, b = _cartesian_raw_components(left), _cartesian_raw_components(right)
    left_basis, right_basis = _cartesian_factorized_parent_basis(a.gausslets), _cartesian_factorized_parent_basis(b.gausslets)
    tables = _cartesian_factorized_axis_cross_tables(a.gausslets, b.gausslets, left_basis, right_basis)
    raw = [
        _cartesian_factorized_cartesian_cross_overlap(left_basis, right_basis, tables) _cartesian_basis_supplement_cross(a.gausslets, b.gaussians)
        transpose(_cartesian_basis_supplement_cross(b.gausslets, a.gaussians)) _cartesian_supplement_cross_overlap(a.gaussians, b.gaussians)
    ]
    return Matrix{Float64}(transpose(a.raw_to_final) * raw * b.raw_to_final)
end

# The same matrix times the columns of right_coefficients, without the large block between the gausslets.
function _cartesian_mixed_raw_cross_apply(
    left::CartesianBasisRepresentation3D,
    right::CartesianBasisRepresentation3D,
    right_coefficients::AbstractMatrix{<:Real},
)
    size(right_coefficients, 1) == right.metadata.final_dimension || throw(DimensionMismatch(
        "the coefficients have $(size(right_coefficients, 1)) rows, the basis has $(right.metadata.final_dimension) functions"))
    a, b = _cartesian_raw_components(left), _cartesian_raw_components(right)
    left_basis, right_basis = _cartesian_factorized_parent_basis(a.gausslets), _cartesian_factorized_parent_basis(b.gausslets)
    tables = _cartesian_factorized_axis_cross_tables(a.gausslets, b.gausslets, left_basis, right_basis)
    coefficients = b.raw_to_final * right_coefficients
    ngausslets = b.gausslets.metadata.final_dimension
    c, g = coefficients[1:ngausslets, :], coefficients[(ngausslets + 1):end, :]
    raw = [
        _cartesian_factorized_cartesian_cross_apply(left_basis, right_basis, tables, c) .+
            _cartesian_basis_supplement_cross(a.gausslets, b.gaussians) * g
        transpose(_cartesian_basis_supplement_cross(b.gausslets, a.gaussians)) * c .+
            _cartesian_supplement_cross_overlap(a.gaussians, b.gaussians) * g
    ]
    return Matrix{Float64}(transpose(a.raw_to_final) * raw)
end

function _cartesian_uses_exact_mixed_raw_cross_overlap(
    left::CartesianBasisRepresentation3D,
    right::CartesianBasisRepresentation3D,
)
    return (
        left.metadata.parent_kind == :cartesian_plus_supplement_raw ||
        right.metadata.parent_kind == :cartesian_plus_supplement_raw
    ) &&
           _cartesian_supports_exact_hybrid_overlap(left) &&
           _cartesian_supports_exact_hybrid_overlap(right)
end

"""
    cross_overlap(left::CartesianBasisRepresentation3D, right::CartesianBasisRepresentation3D)

The exact overlap matrix `<left|right>` of two Cartesian bases, one row for each function of `left`. Each basis is a product
basis, a contraction of one, or one of these with residual Gaussians. With residual Gaussians the
one-dimensional functions must be sums of Gaussians. [`CartesianBasisRepresentation3D`](@ref) says for which bases this works.
"""
function cross_overlap(
    left::CartesianBasisRepresentation3D,
    right::CartesianBasisRepresentation3D,
)
    if left.metadata.parent_kind == :cartesian_product_basis &&
       right.metadata.parent_kind == :cartesian_product_basis
        return _cartesian_parent_cross_overlap(left, right)
    elseif _cartesian_uses_exact_mixed_raw_cross_overlap(left, right)
        return _cartesian_mixed_raw_cross_overlap(left, right)
    end
    throw(_cartesian_cross_overlap_error(left, right))
end
