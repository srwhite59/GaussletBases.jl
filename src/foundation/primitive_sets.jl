abstract type _PrimitiveMatrixBackend end

struct _AnalyticPrimitiveMatrixBackend <: _PrimitiveMatrixBackend
end

struct _NumericalPrimitiveMatrixBackend <: _PrimitiveMatrixBackend
end

"""
    PrimitiveSet1D(primitives; name=nothing, labels=nothing)

A list of simple functions, for example Gaussians, plain or stretched. `overlap_matrix`, `kinetic_matrix`, `position_matrix` and
`gaussian_factor_matrix` make matrices between them. For plain Gaussians these are exact formulas, otherwise numerical integrals.
"""
struct PrimitiveSet1D
    primitive_data::Vector{AbstractPrimitiveFunction1D}
    name_value::Union{Nothing, Symbol}
    label_data::Vector{String}
end

function PrimitiveSet1D(
    primitive_data::AbstractVector{<:AbstractPrimitiveFunction1D};
    name::Union{Nothing, Symbol} = nothing,
    labels::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
)
    primitive_list = AbstractPrimitiveFunction1D[primitive for primitive in primitive_data]
    label_list =
        if labels === nothing
            ["mu$(i)" for i in eachindex(primitive_list)]
        else
            length(labels) == length(primitive_list) ||
                throw(ArgumentError("primitive labels must match the primitive count"))
            String[String(label) for label in labels]
        end
    return PrimitiveSet1D(primitive_list, name, label_list)
end

Base.length(set::PrimitiveSet1D) = length(set.primitive_data)
Base.getindex(set::PrimitiveSet1D, index::Integer) = set.primitive_data[index]
primitives(set::PrimitiveSet1D) = set.primitive_data
primitives(layer) = primitives(primitive_set(layer))       # layers of a lattice, and representations
primitive_set(set::PrimitiveSet1D) = set

function Base.show(io::IO, set::PrimitiveSet1D)
    print(io, "PrimitiveSet1D(length=", length(set))
    set.name_value === nothing || print(io, ", name=:", set.name_value)
    print(io, ")")
end

"""
    BasisMetadata1D

What [`basis_metadata`](@ref) returns for a one-dimensional basis: its kind, the kind of its gausslets, its map, the centers and integrals
of its functions, and the simple functions with the coefficients that make them.
"""
struct BasisMetadata1D{M}
    basis_kind::Symbol
    family_name::Union{Nothing, Symbol}
    mapping_value::M
    center_data::Vector{Float64}
    reference_center_data::Vector{Float64}
    integral_weight_data::Vector{Float64}
    basis_labels::Vector{String}
    primitive_set::PrimitiveSet1D
    coefficient_matrix::Matrix{Float64}
end

function Base.show(io::IO, metadata::BasisMetadata1D)
    print(
        io,
        "BasisMetadata1D(kind=:",
        metadata.basis_kind,
        ", nbasis=",
        length(metadata.basis_labels),
        ", nprimitive=",
        length(metadata.primitive_set),
        ")",
    )
end

"""
    BasisRepresentation1D

What [`basis_representation`](@ref) returns for a one-dimensional basis: its simple functions, the coefficients, and matrices.
"""
struct BasisRepresentation1D{M, PT <: NamedTuple, BT <: NamedTuple}
    metadata::BasisMetadata1D{M}
    primitive_set::PrimitiveSet1D
    coefficient_matrix::Matrix{Float64}
    primitive_matrices::PT
    basis_matrices::BT
end

function Base.show(io::IO, representation::BasisRepresentation1D)
    print(
        io,
        "BasisRepresentation1D(kind=:",
        representation.metadata.basis_kind,
        ", nbasis=",
        size(representation.coefficient_matrix, 2),
        ", nprimitive=",
        length(representation.primitive_set),
        ", operators=",
        collect(keys(representation.basis_matrices)),
        ")",
    )
end

function _basis_kind(::UniformBasis)
    return :uniform
end

function _basis_kind(::MappedUniformBasis)
    return :mapped_uniform
end

function _basis_kind(::HalfLineBasis)
    return :halfline
end

function _basis_kind(::RadialBasis)
    return :radial
end

function _basis_family_name(basis)
    return family(basis).name
end

function _basis_label_vector(length_value::Int)
    return ["phi$(i)" for i in 1:length_value]
end

"""
    primitive_set(basis)

The simple functions of a one-dimensional basis as a [`PrimitiveSet1D`](@ref). [`stencil_matrix`](@ref) has the coefficients.
"""
function primitive_set(basis::Union{UniformBasis, MappedUniformBasis, HalfLineBasis, RadialBasis})
    return PrimitiveSet1D(
        primitives(basis);
        name = Symbol(_basis_kind(basis), "_primitives"),
    )
end

function basis_metadata(basis::Union{UniformBasis, MappedUniformBasis, HalfLineBasis, RadialBasis})
    primitive_layer = primitive_set(basis)
    return BasisMetadata1D(
        _basis_kind(basis),
        _basis_family_name(basis),
        mapping(basis),
        Float64[Float64(value) for value in centers(basis)],
        Float64[Float64(value) for value in reference_centers(basis)],
        Float64[Float64(value) for value in integral_weights(basis)],
        _basis_label_vector(length(basis)),
        primitive_layer,
        Matrix{Float64}(stencil_matrix(basis)),
    )
end

basis_metadata(representation::BasisRepresentation1D) = representation.metadata
primitive_set(representation::BasisRepresentation1D) = representation.primitive_set
stencil_matrix(representation::BasisRepresentation1D) = representation.coefficient_matrix

function _representation_operator_matrix(set::PrimitiveSet1D, operator_name::Symbol)
    operator_name === :overlap && return overlap_matrix(set)
    operator_name === :position && return position_matrix(set)
    operator_name === :kinetic && return kinetic_matrix(set)
    throw(ArgumentError("unsupported basis representation operator :$operator_name"))
end

function _basis_representation_from_metadata(
    metadata::BasisMetadata1D;
    operators = (:overlap, :position, :kinetic),
)
    operator_names = Tuple(Symbol(operator_name) for operator_name in operators)
    length(unique(operator_names)) == length(operator_names) ||
        throw(ArgumentError("basis representation operator names must be unique"))

    primitive_layer = metadata.primitive_set
    coefficient_matrix = metadata.coefficient_matrix

    primitive_matrix_values =
        Tuple(_representation_operator_matrix(primitive_layer, operator_name) for operator_name in operator_names)
    basis_matrix_values =
        Tuple(
            Matrix{Float64}(transpose(coefficient_matrix) * matrix * coefficient_matrix)
            for matrix in primitive_matrix_values
        )

    return BasisRepresentation1D(
        metadata,
        primitive_layer,
        coefficient_matrix,
        NamedTuple{operator_names}(primitive_matrix_values),
        NamedTuple{operator_names}(basis_matrix_values),
    )
end


"""
    basis_representation(basis; operators = (:overlap, :position, :kinetic))

A one-dimensional basis in numbers, for programs that do not know this library. The fields are `metadata`, `primitive_set` (the simple
functions), `coefficient_matrix`, and the matrices of `operators` between the simple functions (`primitive_matrices`) and between the basis
functions (`basis_matrices`).
"""
function basis_representation(
    basis::Union{UniformBasis, MappedUniformBasis, HalfLineBasis, RadialBasis};
    operators = (:overlap, :position, :kinetic),
)
    return _basis_representation_from_metadata(basis_metadata(basis); operators = operators)
end

function _structural_isequal(left, right)
    typeof(left) === typeof(right) || return false
    if left === nothing || left isa Number || left isa AbstractString || left isa Symbol || left isa Bool
        return isequal(left, right)
    elseif left isa AbstractArray
        axes(left) == axes(right) || return false
        for index in eachindex(left, right)
            _structural_isequal(left[index], right[index]) || return false
        end
        return true
    elseif left isa NamedTuple
        keys(left) == keys(right) || return false
        for key in keys(left)
            _structural_isequal(getfield(left, key), getfield(right, key)) || return false
        end
        return true
    elseif left isa Tuple
        length(left) == length(right) || return false
        for index in eachindex(left)
            _structural_isequal(left[index], right[index]) || return false
        end
        return true
    end

    nfields = fieldcount(typeof(left))
    nfields == 0 && return true
    for field_index in 1:nfields
        _structural_isequal(getfield(left, field_index), getfield(right, field_index)) ||
            return false
    end
    return true
end

function _basis_cross_overlap_1d(
    left::BasisRepresentation1D,
    right::BasisRepresentation1D,
)
    if _structural_isequal(left.metadata, right.metadata) && haskey(left.basis_matrices, :overlap)
        return Matrix{Float64}(left.basis_matrices.overlap)
    end

    primitive_cross =
        if _structural_isequal(left.primitive_set, right.primitive_set) &&
           haskey(left.primitive_matrices, :overlap)
            Matrix{Float64}(left.primitive_matrices.overlap)
        else
            _primitive_cross_overlap_matrix(
                left.primitive_set,
                right.primitive_set,
                _select_primitive_cross_overlap_backend(left.primitive_set, right.primitive_set),
            )
        end

    return Matrix{Float64}(transpose(left.coefficient_matrix) * primitive_cross * right.coefficient_matrix)
end

"""
    cross_overlap(left::BasisRepresentation1D, right::BasisRepresentation1D)

The overlaps between the functions of two one-dimensional bases: a row for each function of `left`, a column for each function of `right`.
"""
function cross_overlap(
    left::BasisRepresentation1D,
    right::BasisRepresentation1D,
)
    return _basis_cross_overlap_1d(left, right)
end

function _primitive_support_bounds(primitive::Gaussian)
    return _reference_bounds(primitive)
end

function _primitive_support_bounds(primitive::HalfLineGaussian)
    return _reference_bounds(primitive)
end

function _primitive_support_bounds(primitive::XGaussian)
    return _reference_bounds(primitive)
end

function _primitive_support_bounds(primitive::Distorted)
    ulo, uhi = _reference_bounds(primitive.primitive)
    return xofu(primitive.mapping, ulo), xofu(primitive.mapping, uhi)
end

function _primitive_length_scale(primitive::Gaussian)
    return primitive.width
end

function _primitive_length_scale(primitive::HalfLineGaussian)
    return primitive.width
end

function _primitive_length_scale(primitive::XGaussian)
    return primitive.alpha
end

function _primitive_length_scale(primitive::Distorted)
    local_scale = _primitive_length_scale(primitive.primitive)
    return local_scale / dudx(primitive.mapping, center(primitive))
end

# Where a function differs from zero, and the length over which it changes.
_primitive_extent(primitive) = (_primitive_support_bounds(primitive)..., _primitive_length_scale(primitive))
_primitive_extents(sets::PrimitiveSet1D...) = [_primitive_extent(primitive) for set in sets for primitive in primitives(set)]
_gaussian_extent(exponent, center) = (center - 7 / sqrt(exponent), center + 7 / sqrt(exponent), 1 / sqrt(2exponent))

# The values of some functions, or their derivatives: a row for each point and a column for each function.
_primitive_sample_matrix(set::PrimitiveSet1D, points; kwargs...) = _primitive_sample_matrix(primitives(set), points; kwargs...)
function _primitive_sample_matrix(functions::AbstractVector, points::AbstractVector{Float64}; derivative_order::Int = 0)
    samples = zeros(Float64, length(points), length(functions))
    for (mu, f) in enumerate(functions)
        if derivative_order == 0
            samples[:, mu] = [value(f, point) for point in points]
        else
            samples[:, mu] = [derivative(f, point; order = derivative_order) for point in points]
        end
    end
    return samples
end

# Points and weights on panels between lower and upper with ten Gauss-Legendre points each. A panel is at most twice as long as
# the narrowest function in it. Each function starts at the end of a panel, because functions on the half line start abruptly at 0.
function _panel_grid(extents, (lower, upper), divisions::Int)
    ends = [Float64(lower)]
    while last(ends) < upper
        x = last(ends)
        next = minimum(start > x ? start : x + 2scale for (start, stop, scale) in extents if stop > x; init = Float64(upper))
        push!(ends, max(next, nextfloat(x)))
    end
    nodes, node_weights = _radial_gauss_legendre(10)
    points, weights = Float64[], Float64[]
    for (a, b) in zip(ends, Iterators.drop(ends, 1)), part in 1:divisions
        half = (b - a) / (2divisions)
        append!(points, a .+ half .* (2part - 1 .+ nodes))
        append!(weights, half .* node_weights)
    end
    return points, weights
end

# Integrals on these panels, which are halved until no matrix changes by more than 1e-10, or 1e-13 of its largest element.
# `integrals(points, weights)` returns the matrices, `extents` describes the functions in them.
function _converged_integrals(integrals, extents, label::AbstractString; bounds = (minimum(first, extents), maximum(e -> e[2], extents)))
    previous = integrals(_panel_grid(extents, bounds, 1)...)
    changes = [Inf]
    for divisions in (2, 4, 8, 16)
        current = integrals(_panel_grid(extents, bounds, divisions)...)
        changes = [norm(new - old, Inf) for (new, old) in zip(current, previous)]
        # The kinetic energy near a heavy nucleus has elements of 1e6, which change by more than 1e-10 from rounding alone.
        all(changes .<= [max(1.0e-10, 1.0e-13 * norm(new, Inf)) for new in current]) && return current
        previous = current
    end
    throw(ArgumentError("the numerical $label is not converged: it still changes by $(maximum(changes)) on the finest grid"))
end

function _symmetrize_primitive_matrix(matrix::AbstractMatrix{<:Real})
    return 0.5 .* (Matrix{Float64}(matrix) .+ Matrix{Float64}(transpose(matrix)))
end

function _primitive_overlap_matrix(
    set::PrimitiveSet1D,
    ::_NumericalPrimitiveMatrixBackend,
)
    return only(_converged_integrals(_primitive_extents(set), "overlap matrix") do points, weights
        values = _primitive_sample_matrix(set, points)
        (_symmetrize_primitive_matrix(transpose(values) * (weights .* values)),)
    end)
end

function _primitive_cross_overlap_matrix(
    left::PrimitiveSet1D,
    right::PrimitiveSet1D,
    ::_NumericalPrimitiveMatrixBackend,
)
    return only(_converged_integrals(_primitive_extents(left, right), "cross-overlap matrix") do points, weights
        (transpose(_primitive_sample_matrix(left, points)) * (weights .* _primitive_sample_matrix(right, points)),)
    end)
end

function _primitive_kinetic_matrix(
    set::PrimitiveSet1D,
    ::_NumericalPrimitiveMatrixBackend,
)
    return only(_converged_integrals(_primitive_extents(set), "kinetic matrix") do points, weights
        derivatives = _primitive_sample_matrix(set, points; derivative_order = 1)
        (_symmetrize_primitive_matrix(0.5 .* (transpose(derivatives) * (weights .* derivatives))),)
    end)
end

function _primitive_position_matrix(
    set::PrimitiveSet1D,
    ::_NumericalPrimitiveMatrixBackend,
)
    return only(_converged_integrals(_primitive_extents(set), "position matrix") do points, weights
        values = _primitive_sample_matrix(set, points)
        (_symmetrize_primitive_matrix(transpose(values) * (weights .* points .* values)),)
    end)
end

_gaussian_overlap(a::Gaussian, b::Gaussian) =
    GaussianAnalyticIntegrals.gaussian_overlap(a, b)

_gaussian_kinetic(a::Gaussian, b::Gaussian) =
    GaussianAnalyticIntegrals.gaussian_kinetic(a, b)

_gaussian_position(a::Gaussian, b::Gaussian) =
    GaussianAnalyticIntegrals.gaussian_position(a, b)

_gaussian_x2(a::Gaussian, b::Gaussian) =
    GaussianAnalyticIntegrals.gaussian_x2(a, b)

function _primitive_overlap_matrix(set::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend)
    matrix = zeros(Float64, length(set), length(set))
    for a in 1:length(set)
        pa = primitives(set)[a]
        for b in a:length(set)
            pb = primitives(set)[b]
            value_ab = _gaussian_overlap(pa, pb)
            matrix[a, b] = value_ab
            matrix[b, a] = value_ab
        end
    end
    return matrix
end

function _primitive_cross_overlap_matrix(
    left::PrimitiveSet1D,
    right::PrimitiveSet1D,
    ::_AnalyticPrimitiveMatrixBackend,
)
    matrix = zeros(Float64, length(left), length(right))
    for a in 1:length(left)
        pa = primitives(left)[a]
        for b in 1:length(right)
            pb = primitives(right)[b]
            matrix[a, b] = _gaussian_overlap(pa, pb)
        end
    end
    return matrix
end

function _primitive_position_matrix(set::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend)
    matrix = zeros(Float64, length(set), length(set))
    for a in 1:length(set)
        pa = primitives(set)[a]
        for b in a:length(set)
            pb = primitives(set)[b]
            value_ab = _gaussian_position(pa, pb)
            matrix[a, b] = value_ab
            matrix[b, a] = value_ab
        end
    end
    return matrix
end

function _primitive_kinetic_matrix(set::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend)
    matrix = zeros(Float64, length(set), length(set))
    for a in 1:length(set)
        pa = primitives(set)[a]
        for b in a:length(set)
            pb = primitives(set)[b]
            value_ab = _gaussian_kinetic(pa, pb)
            matrix[a, b] = value_ab
            matrix[b, a] = value_ab
        end
    end
    return matrix
end

function _supports_analytic_gaussian_backend(set::PrimitiveSet1D)
    return all(primitive -> primitive isa Gaussian, primitives(set))
end

function _require_analytic_primitive_backend(
    set::PrimitiveSet1D,
    context_label::AbstractString,
)
    _supports_analytic_gaussian_backend(set) || throw(
        ArgumentError(
            "$(context_label) requires a plain-Gaussian primitive layer; numerical primitive quadrature fallback is outside the PGDG production contract",
        ),
    )
    return _AnalyticPrimitiveMatrixBackend()
end

function _select_primitive_matrix_backend(set::PrimitiveSet1D)
    return _supports_analytic_gaussian_backend(set) ?
           _AnalyticPrimitiveMatrixBackend() :
           _NumericalPrimitiveMatrixBackend()
end

function _select_primitive_cross_overlap_backend(
    left::PrimitiveSet1D,
    right::PrimitiveSet1D,
)
    return _supports_analytic_gaussian_backend(left) &&
           _supports_analytic_gaussian_backend(right) ?
           _AnalyticPrimitiveMatrixBackend() :
           _NumericalPrimitiveMatrixBackend()
end

"""
    overlap_matrix(set::PrimitiveSet1D)

The overlaps `∫ p_μ p_ν dx` of simple functions.
"""
function overlap_matrix(set::PrimitiveSet1D)
    return _primitive_overlap_matrix(set, _select_primitive_matrix_backend(set))
end

"""
    position_matrix(set::PrimitiveSet1D)

The matrix `∫ p_μ x p_ν dx` between simple functions.
"""
function position_matrix(set::PrimitiveSet1D)
    return _primitive_position_matrix(set, _select_primitive_matrix_backend(set))
end

"""
    kinetic_matrix(set::PrimitiveSet1D)

The matrix `½ ∫ p_μ′ p_ν′ dx` of the kinetic energy between simple functions.
"""
function kinetic_matrix(set::PrimitiveSet1D)
    return _primitive_kinetic_matrix(set, _select_primitive_matrix_backend(set))
end

function _primitive_x2_matrix(
    set::PrimitiveSet1D,
    ::_NumericalPrimitiveMatrixBackend,
)
    return only(_converged_integrals(_primitive_extents(set), "x2 matrix") do points, weights
        values = _primitive_sample_matrix(set, points)
        (_symmetrize_primitive_matrix(transpose(values) * (weights .* points .^ 2 .* values)),)
    end)
end

function _primitive_x2_matrix(set::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend)
    matrix = zeros(Float64, length(set), length(set))
    for a in 1:length(set)
        pa = primitives(set)[a]
        for b in a:length(set)
            pb = primitives(set)[b]
            value_ab = _gaussian_x2(pa, pb)
            matrix[a, b] = value_ab
            matrix[b, a] = value_ab
        end
    end
    return matrix
end

function _x2_matrix(set::PrimitiveSet1D)
    return _primitive_x2_matrix(set, _select_primitive_matrix_backend(set))
end

function _x2_matrix(basis_like)
    return contract_primitive_matrix(basis_like, _x2_matrix(primitive_set(basis_like)))
end
