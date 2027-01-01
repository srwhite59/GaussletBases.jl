"""
    MappedOrdinaryOneBody1D

Bundle of one-dimensional one-body ingredients for the mapped ordinary branch.

The object stores:

- the source basis or hybrid basis
- the backend label
- the overlap matrix
- the kinetic matrix
- Gaussianized one-body factor matrices for the requested exponents

It is the common input of the functions for hydrogen and the harmonic
oscillator on a product grid.
"""
struct MappedOrdinaryOneBody1D{B}
    basis::B
    backend::Symbol
    overlap::Matrix{Float64}
    kinetic::Matrix{Float64}
    gaussian_factors::Vector{Matrix{Float64}}
    exponents::Vector{Float64}
    center::Float64
end

# All integrals along one axis. The functions are those of `auxiliary_layer`. `gaussian_factor_terms[k, i, j]` belongs to exp(-ζ_k (x - center)²) and
# `pair_factor_terms_raw[k, i, j]` to exp(-ζ_k (x - x')²). `pair_factors` is divided by the integrals `weights` of the two functions. The names with
# `_terms` are single arrays, the others lists of matrices.
struct _MappedOrdinaryPGDGIntermediate1D{B,L,A}
    basis::B
    backend::Symbol
    base_layer::L               # the functions whose integrals were calculated. They differ from `auxiliary_layer` only for :numerical_reference
    auxiliary_layer::A
    overlap::Matrix{Float64}
    kinetic::Matrix{Float64}
    position::Matrix{Float64}
    x2::Matrix{Float64}
    gaussian_factors::Vector{Matrix{Float64}}
    gaussian_factor_terms::Array{Float64,3}
    pair_factor_terms_raw::Array{Float64,3}
    pair_factors::Vector{Matrix{Float64}}
    pair_factor_terms::Array{Float64,3}
    exponents::Vector{Float64}
    center::Float64
    weights::Vector{Float64}
    centers::Vector{Float64}
end

struct _MappedOrdinaryGausslet1DBundle{B,P}
    basis::B
    pgdg_intermediate::P
end

_resolve_mapped_ordinary_gausslet_backend(backend::Symbol) = backend === :auto ? :pgdg_localized_experimental : backend

function Base.show(io::IO, operators::MappedOrdinaryOneBody1D)
    print(
        io,
        "MappedOrdinaryOneBody1D(backend=:",
        operators.backend,
        ", nbasis=",
        size(operators.overlap, 1),
        ", nfactors=",
        length(operators.gaussian_factors),
    )
    if operators.backend != :numerical_reference
        print(io, ", experimental=true")
    end
    print(io, ")")
end

_term_tensor(matrices, n) = Float64[matrix[i, j] for matrix in matrices, i in 1:n, j in 1:n]

function _congruence_transform(matrix, transform)
    transformed = transpose(transform) * matrix * transform
    return 0.5 .* (transformed .+ transpose(transformed))
end

# The functions of a backend. Each takes a plain Gaussian for each stretched one of the gausslets, except :numerical_reference for the one-body matrices.
function _mapped_ordinary_backend_layer(basis::MappedUniformBasis, backend::Symbol)
    backend === :numerical_reference && return basis
    backend === :pgdg_experimental && return mapped_pgdg_prototype(basis)
    backend === :pgdg_localized_experimental && return mapped_pgdg_localized(basis)
    throw(ArgumentError("mapped ordinary backend must be :auto, :numerical_reference, :pgdg_experimental, or :pgdg_localized_experimental"))
end

# The functions along an axis, made orthonormal and localized, with their description for a product basis.
function _mapped_ordinary_working_basis_representation(basis::MappedUniformBasis; operators = (:overlap, :position, :kinetic))
    layer = mapped_pgdg_localized(basis)
    metadata = BasisMetadata1D(:mapped_uniform, _basis_family_name(basis), mapping(basis), centers(layer), copy(centers(layer)), integral_weights(layer),
        _basis_label_vector(length(basis)), primitive_set(layer), stencil_matrix(layer))
    return _basis_representation_from_metadata(metadata; operators)
end

# All integrals along one axis, for the `exponents` of a sum of Gaussians for 1/r. :numerical_reference takes the same functions as
# :pgdg_localized_experimental, but calculates the matrices before it localizes the functions.
function _mapped_ordinary_gausslet_1d_bundle(basis::MappedUniformBasis; exponents::AbstractVector{<:Real} = Float64[], center::Real = 0.0,
    backend::Symbol = :pgdg_experimental)
    backend = _resolve_mapped_ordinary_gausslet_backend(backend)
    exponents, center = Float64[x for x in exponents], Float64(center)
    late = backend === :numerical_reference
    base_layer = late ? mapped_pgdg_prototype(basis) : _mapped_ordinary_backend_layer(basis, backend)
    layer = late ? mapped_pgdg_localized(base_layer) : base_layer
    transform = late ? first(_pgdg_localizing_transform(base_layer)) : nothing
    finish(matrix) = late ? _congruence_transform(matrix, transform) : Matrix{Float64}(matrix)
    overlap, kinetic, position, x2 = finish.((overlap_matrix(base_layer), kinetic_matrix(base_layer), position_matrix(base_layer), _x2_matrix(base_layer)))
    gaussian_factors = finish.(gaussian_factor_matrices(base_layer; exponents, center))
    raw_pairs = finish.(_pair_gaussian_factor_matrices(base_layer; exponents))
    weights = integral_weights(layer)
    pair_factors = [matrix ./ (weights .* transpose(weights)) for matrix in raw_pairs]
    n = length(basis)
    return _MappedOrdinaryGausslet1DBundle(basis, _MappedOrdinaryPGDGIntermediate1D(basis, backend, base_layer, layer, overlap, kinetic, position, x2,
        gaussian_factors, _term_tensor(gaussian_factors, n), _term_tensor(raw_pairs, n), pair_factors, _term_tensor(pair_factors, n),
        exponents, center, weights, Float64.(centers(layer))))
end

"""
    mapped_ordinary_one_body_operators(
        basis::MappedUniformBasis;
        exponents = Real[],
        center = 0.0,
        backend = :pgdg_experimental,
    )

Build the one-dimensional mapped ordinary one-body ingredients for a full-line
mapped basis.

The backend choice is explicit:

- `:auto` resolves to `:pgdg_localized_experimental`
- `:numerical_reference` keeps the trusted mapped numerical path
- `:pgdg_experimental` uses the quadrature-free local-linear analytic
  PGDG-style Gaussian proxy
- `:pgdg_localized_experimental` applies overlap cleanup and COMX-style
  localization to that same analytic proxy

The experimental backends are intended for mild-to-moderate distortion
regimes, with the numerical path retained as the reference route.
"""
function mapped_ordinary_one_body_operators(
    basis::MappedUniformBasis;
    exponents::AbstractVector{<:Real} = Float64[],
    center::Real = 0.0,
    backend::Symbol = :pgdg_experimental,
)
    backend = _resolve_mapped_ordinary_gausslet_backend(backend)
    exponents, center = Float64[x for x in exponents], Float64(center)
    layer = _mapped_ordinary_backend_layer(basis, backend)
    (; overlap, kinetic) = backend === :numerical_reference ? basis_representation(basis; operators = (:overlap, :kinetic)).basis_matrices :
        (; overlap = overlap_matrix(layer), kinetic = kinetic_matrix(layer))
    return MappedOrdinaryOneBody1D(basis, backend, overlap, kinetic, gaussian_factor_matrices(layer; exponents, center), exponents, center)
end

"""
    mapped_cartesian_hydrogen_energy(basis; expansion = coulomb_gaussian_expansion(), Z = 1.0, backend = :pgdg_experimental)
    mapped_cartesian_hydrogen_energy(operators, expansion; Z = 1.0)

The lowest energy of one electron at a nucleus of charge `Z`, in hartree. The basis is the product of one stretched row of functions along x, y and
z. `operators` are the integrals of the row from [`mapped_ordinary_one_body_operators`](@ref), made with the exponents of `expansion`.
"""
function mapped_cartesian_hydrogen_energy(
    basis::MappedUniformBasis;
    expansion::CoulombGaussianExpansion = coulomb_gaussian_expansion(),
    Z::Real = 1.0,
    backend::Symbol = :pgdg_experimental,
)
    return mapped_cartesian_hydrogen_energy(mapped_ordinary_one_body_operators(basis; expansion.exponents, backend), expansion; Z)
end

function mapped_cartesian_hydrogen_energy(operators::MappedOrdinaryOneBody1D, expansion::CoulombGaussianExpansion; Z::Real = 1.0)
    _check_coulomb_exponents(operators.exponents, expansion,
        "expansion is not the sum for 1/r that the operators were made with. Use the same one in both calls"; check_count = true)
    length(operators.gaussian_factors) == length(expansion) ||
        throw(DimensionMismatch("the operators have $(length(operators.gaussian_factors)) matrices for the $(length(expansion)) Gaussians for 1/r"))
    values, vectors = eigen(Symmetric(operators.overlap))
    invhalf = vectors * Diagonal(1.0 ./ sqrt.(values)) * transpose(vectors)
    kinetic = invhalf * operators.kinetic * invhalf
    one = Matrix{Float64}(I, size(kinetic))
    hamiltonian = kron(kinetic, one, one) + kron(one, kinetic, one) + kron(one, one, kinetic)
    for (coefficient, matrix) in zip(expansion.coefficients, operators.gaussian_factors)
        factor = invhalf * matrix * invhalf
        hamiltonian .-= Float64(Z) * coefficient .* kron(factor, kron(factor, factor))
    end
    return minimum(eigen(Hermitian(hamiltonian)).values)
end
