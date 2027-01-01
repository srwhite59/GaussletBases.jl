# How the matrices between simple functions are made: with formulas, for plain Gaussians, or with numerical integrals.
struct _AnalyticPrimitiveMatrixBackend end
struct _NumericalPrimitiveMatrixBackend end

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
    labels === nothing || length(labels) == length(primitive_data) ||
        throw(ArgumentError("primitive labels must match the primitive count"))
    return PrimitiveSet1D(AbstractPrimitiveFunction1D[primitive_data...], name,
        labels === nothing ? ["mu$(i)" for i in eachindex(primitive_data)] : String[labels...])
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

Base.show(io::IO, metadata::BasisMetadata1D) = print(io, "BasisMetadata1D(kind=:", metadata.basis_kind,
    ", nbasis=", length(metadata.basis_labels), ", nprimitive=", length(metadata.primitive_set), ")")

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

Base.show(io::IO, representation::BasisRepresentation1D) =
    print(io, "BasisRepresentation1D(kind=:", representation.metadata.basis_kind, ", nbasis=", size(representation.coefficient_matrix, 2),
        ", nprimitive=", length(representation.primitive_set), ", operators=", collect(keys(representation.basis_matrices)), ")")

_basis_kind(::UniformBasis) = :uniform
_basis_kind(::MappedUniformBasis) = :mapped_uniform
_basis_kind(::HalfLineBasis) = :halfline
_basis_kind(::RadialBasis) = :radial
_basis_family_name(basis) = family(basis).name
_basis_label_vector(length_value::Int) = ["phi$(i)" for i in 1:length_value]

"""
    primitive_set(basis)

The simple functions of a one-dimensional basis as a [`PrimitiveSet1D`](@ref). [`stencil_matrix`](@ref) has the coefficients.
"""
primitive_set(basis::_Basis) = PrimitiveSet1D(primitives(basis); name = Symbol(_basis_kind(basis), "_primitives"))

basis_metadata(basis::_Basis) = BasisMetadata1D(_basis_kind(basis), _basis_family_name(basis), mapping(basis), copy(centers(basis)),
    copy(reference_centers(basis)), copy(integral_weights(basis)), _basis_label_vector(length(basis)), primitive_set(basis),
    copy(stencil_matrix(basis)))

basis_metadata(representation::BasisRepresentation1D) = representation.metadata
primitive_set(representation::BasisRepresentation1D) = representation.primitive_set
stencil_matrix(representation::BasisRepresentation1D) = representation.coefficient_matrix

function _representation_operator_matrix(set::PrimitiveSet1D, operator_name::Symbol)
    operator_name === :overlap && return overlap_matrix(set)
    operator_name === :position && return position_matrix(set)
    operator_name === :kinetic && return kinetic_matrix(set)
    throw(ArgumentError("unsupported basis representation operator :$operator_name"))
end

function _basis_representation_from_metadata(metadata::BasisMetadata1D; operators = (:overlap, :position, :kinetic))
    operator_names = Tuple(Symbol(operator_name) for operator_name in operators)
    allunique(operator_names) || throw(ArgumentError("basis representation operator names must be unique"))
    (; primitive_set, coefficient_matrix) = metadata
    primitive_matrices = map(name -> _representation_operator_matrix(primitive_set, name), operator_names)
    basis_matrices = map(matrix -> Matrix{Float64}(transpose(coefficient_matrix) * matrix * coefficient_matrix), primitive_matrices)
    return BasisRepresentation1D(metadata, primitive_set, coefficient_matrix,
        NamedTuple{operator_names}(primitive_matrices), NamedTuple{operator_names}(basis_matrices))
end

"""
    basis_representation(basis; operators = (:overlap, :position, :kinetic))

A one-dimensional basis in numbers, for programs that do not know this library. The fields are `metadata`, `primitive_set` (the simple
functions), `coefficient_matrix`, and the matrices of `operators` between the simple functions (`primitive_matrices`) and between the basis
functions (`basis_matrices`).
"""
basis_representation(basis::_Basis; operators = (:overlap, :position, :kinetic)) =
    _basis_representation_from_metadata(basis_metadata(basis); operators)

# Whether two objects are of the same type and hold the same numbers.
function _structural_isequal(left, right)
    typeof(left) === typeof(right) || return false
    left isa Union{Nothing, Number, AbstractString, Symbol} && return isequal(left, right)
    left isa AbstractArray &&
        return axes(left) == axes(right) && all(_structural_isequal(left[index], right[index]) for index in eachindex(left, right))
    return all(_structural_isequal(getfield(left, field), getfield(right, field)) for field in 1:nfields(left))
end

"""
    cross_overlap(left::BasisRepresentation1D, right::BasisRepresentation1D)

The overlaps between the functions of two one-dimensional bases: a row for each function of `left`, a column for each function of `right`.
"""
function cross_overlap(left::BasisRepresentation1D, right::BasisRepresentation1D)
    if _structural_isequal(left.metadata, right.metadata) && haskey(left.basis_matrices, :overlap)
        return Matrix{Float64}(left.basis_matrices.overlap)
    end
    primitive_cross =
        if _structural_isequal(left.primitive_set, right.primitive_set) && haskey(left.primitive_matrices, :overlap)
            left.primitive_matrices.overlap
        else
            _primitive_cross_overlap_matrix(left.primitive_set, right.primitive_set,
                _select_primitive_cross_overlap_backend(left.primitive_set, right.primitive_set))
        end
    return Matrix{Float64}(transpose(left.coefficient_matrix) * primitive_cross * right.coefficient_matrix)
end
const _basis_cross_overlap_1d = cross_overlap   # programs use this older name

_primitive_length_scale(primitive::Union{Gaussian, HalfLineGaussian}) = primitive.width
_primitive_length_scale(primitive::XGaussian) = primitive.alpha
_primitive_length_scale(primitive::Distorted) = _primitive_length_scale(primitive.primitive) / dudx(primitive.mapping, center(primitive))

# Where a function differs from zero, and the length over which it changes.
_primitive_extent(primitive) = (_primitive_physical_bounds(primitive)..., _primitive_length_scale(primitive))
_primitive_extents(sets::PrimitiveSet1D...) = [_primitive_extent(primitive) for set in sets for primitive in primitives(set)]
_gaussian_extent(exponent, center) = (center - 7 / sqrt(exponent), center + 7 / sqrt(exponent), 1 / sqrt(2exponent))

# The values of some functions, or their derivatives: a row for each point and a column for each function.
_primitive_sample_matrix(set::PrimitiveSet1D, points; kwargs...) = _primitive_sample_matrix(primitives(set), points; kwargs...)
function _primitive_sample_matrix(functions::AbstractVector, points::AbstractVector{Float64}; derivative_order::Int = 0)
    samples = zeros(Float64, length(points), length(functions))
    for (mu, f) in enumerate(functions)
        samples[:, mu] = derivative_order == 0 ? value.(Ref(f), points) : derivative.(Ref(f), points; order = derivative_order)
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

_symmetrize_matrix(matrix::AbstractMatrix{<:Real}) = 0.5 .* (Matrix{Float64}(matrix) .+ Matrix{Float64}(transpose(matrix)))
const _symmetrize_primitive_matrix = _symmetrize_matrix

# The matrix of a formula for two functions.
function _analytic_matrix(formula, set::PrimitiveSet1D)
    functions = primitives(set)
    matrix = zeros(Float64, length(functions), length(functions))
    for b in eachindex(functions), a in 1:b
        matrix[a, b] = matrix[b, a] = formula(functions[a], functions[b])
    end
    return matrix
end

# The integrals of factor(x) between all pairs of functions, or of their derivatives, times `scale`.
function _numerical_matrix(factor, set::PrimitiveSet1D, label; derivative_order = 0, scale = 1.0)
    return only(_converged_integrals(_primitive_extents(set), label) do points, weights
        values = _primitive_sample_matrix(set, points; derivative_order)
        (_symmetrize_matrix(scale .* (transpose(values) * (weights .* factor.(points) .* values))),)
    end)
end

_primitive_overlap_matrix(set::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend) = _analytic_matrix(_gaussian_overlap, set)
_primitive_position_matrix(set::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend) = _analytic_matrix(GaussianAnalyticIntegrals.gaussian_position, set)
_primitive_x2_matrix(set::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend) = _analytic_matrix(GaussianAnalyticIntegrals.gaussian_x2, set)
_primitive_kinetic_matrix(set::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend) = _analytic_matrix(GaussianAnalyticIntegrals.gaussian_kinetic, set)

_primitive_overlap_matrix(set::PrimitiveSet1D, ::_NumericalPrimitiveMatrixBackend) = _numerical_matrix(one, set, "overlap matrix")
_primitive_position_matrix(set::PrimitiveSet1D, ::_NumericalPrimitiveMatrixBackend) = _numerical_matrix(identity, set, "position matrix")
_primitive_x2_matrix(set::PrimitiveSet1D, ::_NumericalPrimitiveMatrixBackend) = _numerical_matrix(abs2, set, "x2 matrix")
_primitive_kinetic_matrix(set::PrimitiveSet1D, ::_NumericalPrimitiveMatrixBackend) =
    _numerical_matrix(one, set, "kinetic matrix"; derivative_order = 1, scale = 0.5)

_gaussian_overlap(a::Gaussian, b::Gaussian) = GaussianAnalyticIntegrals.gaussian_overlap(a, b)

_primitive_cross_overlap_matrix(left::PrimitiveSet1D, right::PrimitiveSet1D, ::_AnalyticPrimitiveMatrixBackend) =
    Float64[_gaussian_overlap(a, b) for a in primitives(left), b in primitives(right)]
function _primitive_cross_overlap_matrix(left::PrimitiveSet1D, right::PrimitiveSet1D, ::_NumericalPrimitiveMatrixBackend)
    return only(_converged_integrals(_primitive_extents(left, right), "cross-overlap matrix") do points, weights
        (transpose(_primitive_sample_matrix(left, points)) * (weights .* _primitive_sample_matrix(right, points)),)
    end)
end

_supports_analytic_gaussian_backend(set::PrimitiveSet1D) = all(primitive -> primitive isa Gaussian, primitives(set))

function _require_analytic_primitive_backend(set::PrimitiveSet1D, context_label::AbstractString)
    _supports_analytic_gaussian_backend(set) || throw(ArgumentError("$(context_label) requires a plain-Gaussian primitive layer; " *
        "numerical primitive quadrature fallback is outside the PGDG production contract"))
    return _AnalyticPrimitiveMatrixBackend()
end

_select_primitive_matrix_backend(sets::PrimitiveSet1D...) =
    all(_supports_analytic_gaussian_backend, sets) ? _AnalyticPrimitiveMatrixBackend() : _NumericalPrimitiveMatrixBackend()
const _select_primitive_cross_overlap_backend = _select_primitive_matrix_backend

"""
    overlap_matrix(set::PrimitiveSet1D)

The overlaps `∫ p_μ p_ν dx` of simple functions.
"""
overlap_matrix(set::PrimitiveSet1D) = _primitive_overlap_matrix(set, _select_primitive_matrix_backend(set))

"""
    position_matrix(set::PrimitiveSet1D)

The matrix `∫ p_μ x p_ν dx` between simple functions.
"""
position_matrix(set::PrimitiveSet1D) = _primitive_position_matrix(set, _select_primitive_matrix_backend(set))

"""
    kinetic_matrix(set::PrimitiveSet1D)

The matrix `½ ∫ p_μ′ p_ν′ dx` of the kinetic energy between simple functions.
"""
kinetic_matrix(set::PrimitiveSet1D) = _primitive_kinetic_matrix(set, _select_primitive_matrix_backend(set))

_x2_matrix(set::PrimitiveSet1D) = _primitive_x2_matrix(set, _select_primitive_matrix_backend(set))
_x2_matrix(basis_like) = contract_primitive_matrix(basis_like, _x2_matrix(primitive_set(basis_like)))
