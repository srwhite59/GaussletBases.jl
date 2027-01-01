"""
    CartesianBasisTransferDiagnostics

What is known about a transfer between two Cartesian bases:

- `source_dimension` and `target_dimension`,
- `kept_norm`: the smallest norm that a normalized combination of the source orbitals still has in the target basis. It
  is 1 if the target holds them completely, and `nothing` for a transfer matrix without orbitals. The scale of an orbital
  does not matter, and orbitals that depend on each other up to rounding count as one.
"""
struct CartesianBasisTransferDiagnostics
    source_dimension::Int
    target_dimension::Int
    kept_norm::Union{Nothing,Float64}
end

function Base.show(io::IO, diagnostics::CartesianBasisTransferDiagnostics)
    print(io, "CartesianBasisTransferDiagnostics(source_dim=", diagnostics.source_dimension,
        ", target_dim=", diagnostics.target_dimension)
    isnothing(diagnostics.kept_norm) || print(io, ", kept_norm=", diagnostics.kept_norm)
    print(io, ")")
end

"""
    CartesianBasisProjector3D

The result of [`basis_projector`](@ref). `matrix` has a row for each function of the new basis and a column for each function of the old
one.
"""
struct CartesianBasisProjector3D
    matrix::Matrix{Float64}
    diagnostics::CartesianBasisTransferDiagnostics
end

Base.show(io::IO, projector::CartesianBasisProjector3D) = print(io, "CartesianBasisProjector3D(size=", size(projector.matrix), ")")

"""
    CartesianOrbitalTransferResult

The result of [`transfer_orbitals`](@ref): the orbitals in the new basis (`coefficients`), the matrix that was used (`projector`, or
`nothing`), and `diagnostics`, a `CartesianBasisTransferDiagnostics`.
"""
struct CartesianOrbitalTransferResult{CT <: Union{Vector{Float64},Matrix{Float64}}}
    coefficients::CT
    projector::Union{Nothing,CartesianBasisProjector3D}
    diagnostics::CartesianBasisTransferDiagnostics
end

function Base.show(io::IO, result::CartesianOrbitalTransferResult)
    print(io, "CartesianOrbitalTransferResult(size=", size(result.coefficients),
        ", projector_size=", isnothing(result.projector) ? "none" : size(result.projector.matrix), ")")
end

function _cartesian_gram_is_nearly_identity(
    gram::AbstractMatrix{Float64};
    atol::Float64 = 1.0e-8,
)
    identity = Matrix{Float64}(LinearAlgebra.I, size(gram, 1), size(gram, 2))
    return norm(gram - identity, Inf) <= atol
end

function _cartesian_euclidean_orthonormalize_columns(
    coefficients::AbstractMatrix{<:Real},
)
    ncols = size(coefficients, 2)
    factorization = qr(Matrix{Float64}(coefficients))
    orthonormal = Matrix{Float64}(factorization.Q[:, 1:ncols])
    rblock = Matrix{Float64}(factorization.R[1:ncols, 1:ncols])
    for column in 1:ncols
        if rblock[column, column] < 0.0
            orthonormal[:, column] .*= -1.0
        end
    end
    return orthonormal
end

function _cartesian_finalize_transferred_coefficients(
    source_coefficients::AbstractVector{<:Real},
    transferred_coefficients_matrix::AbstractMatrix{<:Real},
)
    return vec(Matrix{Float64}(transferred_coefficients_matrix))
end

function _cartesian_finalize_transferred_coefficients(
    source_coefficients::AbstractMatrix{<:Real},
    transferred_coefficients_matrix::AbstractMatrix{<:Real},
)
    source_coefficients_matrix = _cartesian_coefficients_matrix(source_coefficients)
    transferred_matrix = Matrix{Float64}(transferred_coefficients_matrix)
    if size(source_coefficients_matrix, 2) > 1 && _cartesian_gram_is_nearly_identity(
        transpose(source_coefficients_matrix) * source_coefficients_matrix,
    )
        gram = transpose(transferred_matrix) * transferred_matrix
        all(isfinite, gram) ||
            throw(ArgumentError("occupied transfer raw projected Gram is nonfinite"))
        if !_cartesian_gram_is_nearly_identity(gram)
            eigenvalues = eigvals(Symmetric(gram))
            smallest = first(eigenvalues)
            floor = max(size(transferred_matrix)...) * eps(Float64) * max(1.0, last(eigenvalues))
            if smallest <= floor
                rank = count(>(floor), eigenvalues)
                throw(ArgumentError(
                    "occupied transfer lost numerical rank: raw rank $rank/$(size(transferred_matrix, 2)), " *
                    "minimum Gram eigenvalue $smallest, floor $floor, raw trace $(tr(gram))",
                ))
            end
            return _cartesian_euclidean_orthonormalize_columns(transferred_matrix)
        end
    end
    return transferred_matrix
end

# The smallest norm that a normalized combination of the source orbitals keeps in the target. `apply` takes orbitals from the source to the
# target. The scale of an orbital does not matter, and orbitals that depend on each other to the last digits count as one.
function _cartesian_kept_norm(source_coefficients::AbstractVecOrMat{<:Real}, apply)
    orbitals = _cartesian_coefficients_matrix(source_coefficients)
    columns = [normalize(column ./ maximum(abs, column)) for column in eachcol(orbitals) if any(!iszero, column)]
    isempty(columns) && return nothing
    factors = svd(stack(columns))
    kept = apply(factors.U[:, factors.S .> maximum(size(orbitals)) * eps() * first(factors.S)])
    # With more orbitals than functions of the target some combination is lost completely.
    return size(kept, 2) > size(kept, 1) ? 0.0 : minimum(svdvals(kept))
end

function _cartesian_coefficients_matrix(source_coefficients::AbstractVector{<:Real})
    return _cartesian_coefficients_matrix(reshape(source_coefficients, :, 1))
end

function _cartesian_coefficients_matrix(source_coefficients::AbstractMatrix{<:Real})
    all(isfinite, source_coefficients) || throw(ArgumentError("the coefficients of the orbitals must be finite numbers, also in the new basis"))
    return Matrix{Float64}(source_coefficients)
end

"""
    basis_projector(source, target)

What takes orbitals from one Cartesian basis to another. `result.matrix` holds the overlaps between the functions of `target` (rows) and `source`
(columns), see [`cross_overlap`](@ref). If there are several sets of orbitals to transfer, give the result to [`transfer_orbitals`](@ref) in
place of the two bases.
"""
function basis_projector(source::_CartesianBasis, target::_CartesianBasis)
    matrix = cross_overlap(target, source)
    return CartesianBasisProjector3D(matrix, CartesianBasisTransferDiagnostics(size(matrix, 2), size(matrix, 1), nothing))
end

function _cartesian_transfer_coefficients(
    source_coefficients::AbstractVector{<:Real},
    projector::CartesianBasisProjector3D,
)
    source_dimension = size(projector.matrix, 2)
    length(source_coefficients) == source_dimension || throw(
        DimensionMismatch(
            "source coefficient vector length $(length(source_coefficients)) does not match source basis dimension $source_dimension",
        ),
    )
    return Vector{Float64}(projector.matrix * Vector{Float64}(source_coefficients))
end

function _cartesian_transfer_coefficients(
    source_coefficients::AbstractMatrix{<:Real},
    projector::CartesianBasisProjector3D,
)
    source_dimension = size(projector.matrix, 2)
    size(source_coefficients, 1) == source_dimension || throw(
        DimensionMismatch(
            "source coefficient matrix row count $(size(source_coefficients, 1)) does not match source basis dimension $source_dimension",
        ),
    )
    return Matrix{Float64}(projector.matrix * Matrix{Float64}(source_coefficients))
end

function transfer_orbitals(source_coefficients::AbstractVecOrMat{<:Real}, projector::CartesianBasisProjector3D)
    transferred = _cartesian_coefficients_matrix(_cartesian_transfer_coefficients(source_coefficients, projector))
    coefficients = _cartesian_finalize_transferred_coefficients(source_coefficients, transferred)
    (; source_dimension, target_dimension) = projector.diagnostics
    return CartesianOrbitalTransferResult(coefficients, projector, CartesianBasisTransferDiagnostics(source_dimension, target_dimension,
        _cartesian_kept_norm(source_coefficients, orbitals -> projector.matrix * orbitals)))
end

"""
    transfer_orbitals(coefficients, source, target; materialize_projector = true)
    transfer_orbitals(coefficients, projector)

Takes orbitals from one Cartesian basis to another: C′ = S C, with the overlaps S between the two bases ([`cross_overlap`](@ref)). The orbitals
are the columns of `coefficients`, `source` is the basis that they are in, and `target` the new one. Both are bases as `cross_overlap` takes them.
Nothing notices if you exchange two bases of the same size. The second form takes the result of [`basis_projector`](@ref). The orbitals in the new
basis are in `result.coefficients`.

If there are two or more source orbitals and they are orthonormal, the returned ones are made orthonormal again, and the call stops if one
of them is lost completely. A single orbital, or orbitals that are not orthonormal, are returned as they come out. In both cases
`result.diagnostics.kept_norm` says how much of them the target basis holds: 1 is everything.

With `materialize_projector = false` the matrix S is not made. For a few orbitals in large bases this is faster and saves memory. `result.projector`
is then `nothing`.

```julia
nuclei = (; atom_symbols = ["He"], nuclear_charges = [2.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 1)
helium(q) = cartesian_residual_gto_mwg_system(nuclei; basis = (; q, core_spacing = 0.3, radius = 6.0),
                                              supplement = (; basis_by_center = ["cc-pVTZ"], lmax = 0))
small, large = helium(3), helium(5)
orbital = eigvecs(Symmetric(one_body_hamiltonian(small.hamiltonian)))[:, 1]        # the 1s orbital of He⁺
result = transfer_orbitals(orbital, small, large)
start = normalize(result.coefficients)
result.diagnostics.kept_norm, dot(start, one_body_hamiltonian(large.hamiltonian), start)
```
"""
function transfer_orbitals(source_coefficients::AbstractVecOrMat{<:Real}, source::_CartesianBasis, target::_CartesianBasis;
        materialize_projector::Bool = true)
    materialize_projector && return transfer_orbitals(source_coefficients, basis_projector(source, target))
    orbitals = _cartesian_coefficients_matrix(source_coefficients)
    apply = _orbital_transfer(target, source)
    transferred = _cartesian_coefficients_matrix(apply(orbitals))
    coefficients = _cartesian_finalize_transferred_coefficients(source_coefficients, transferred)
    return CartesianOrbitalTransferResult(coefficients, nothing, CartesianBasisTransferDiagnostics(
        size(orbitals, 1), size(transferred, 1), _cartesian_kept_norm(source_coefficients, apply)))
end
