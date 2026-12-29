"""
    CartesianBasisTransferDiagnostics

What is known about a transfer between two Cartesian bases:

- `source_dimension` and `target_dimension`,
- `transfer_path`: how the overlap of the two bases was made,
- `kept_norm`: the smallest norm that a normalized combination of the source orbitals still has in the target basis. It
  is 1 if the target holds them completely, and `nothing` for a transfer matrix without orbitals.
"""
struct CartesianBasisTransferDiagnostics
    source_dimension::Int
    target_dimension::Int
    transfer_path::Symbol
    kept_norm::Union{Nothing,Float64}
end

function Base.show(io::IO, diagnostics::CartesianBasisTransferDiagnostics)
    print(io, "CartesianBasisTransferDiagnostics(source_dim=", diagnostics.source_dimension,
        ", target_dim=", diagnostics.target_dimension, ", path=:", diagnostics.transfer_path)
    isnothing(diagnostics.kept_norm) || print(io, ", kept_norm=", diagnostics.kept_norm)
    print(io, ")")
end

"""
    CartesianBasisProjector3D

Exact metric-consistent Cartesian basis transfer matrix together with light
diagnostics describing how it was built.
"""
struct CartesianBasisProjector3D
    matrix::Matrix{Float64}
    diagnostics::CartesianBasisTransferDiagnostics
end

function Base.show(io::IO, projector::CartesianBasisProjector3D)
    print(
        io,
        "CartesianBasisProjector3D(size=",
        size(projector.matrix),
        ", path=:",
        projector.diagnostics.transfer_path,
        ")",
    )
end

"""
    CartesianOrbitalTransferResult

Returned by `transfer_orbitals(...)`. Bundles the transferred coefficients,
the exact basis projector when one was materialized, and transfer diagnostics.

`projector === nothing` means the caller selected a supported no-projector
transfer path, so the exact `C_B = S_BA * C_A` transfer was applied directly to
the supplied coefficient block without storing the dense `S_BA` matrix.
"""
struct CartesianOrbitalTransferResult{CT <: Union{Vector{Float64},Matrix{Float64}}}
    coefficients::CT
    projector::Union{Nothing,CartesianBasisProjector3D}
    diagnostics::CartesianBasisTransferDiagnostics
end

function Base.show(io::IO, result::CartesianOrbitalTransferResult)
    print(
        io,
        "CartesianOrbitalTransferResult(size=",
        size(result.coefficients),
        ", path=:",
        result.diagnostics.transfer_path,
        ", projector_size=",
        result.projector === nothing ? "none" : string(size(result.projector.matrix)),
        ")",
    )
end

function _cartesian_transfer_path(
    source::CartesianBasisRepresentation3D,
    target::CartesianBasisRepresentation3D,
)
    if source.metadata.parent_kind == :cartesian_plus_supplement_raw ||
       target.metadata.parent_kind == :cartesian_plus_supplement_raw
        return :hybrid_mixed_raw_cross_overlap_transfer
    end
    return _cartesian_same_parent_raw_identity(source, target) ?
           :same_parent_cross_overlap_transfer :
           :pure_cartesian_cross_overlap_transfer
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

# The smallest singular value of the overlap matrix on the space of the source orbitals C, from C and the product with them.
function _cartesian_kept_norm(source_coefficients::AbstractVecOrMat{<:Real}, transferred::AbstractMatrix{<:Real})
    factors = svd(_cartesian_coefficients_matrix(source_coefficients))
    nonzero = findall(>(1.0e-12 * maximum(factors.S; init = 0.0)), factors.S)
    isempty(nonzero) && return nothing
    # More orbitals than functions of the target: some combination of them is lost completely.
    length(nonzero) > size(transferred, 1) && return 0.0
    return minimum(svdvals(transferred * factors.V[:, nonzero] / Diagonal(factors.S[nonzero])))
end

function _cartesian_coefficients_matrix(source_coefficients::AbstractVector{<:Real})
    return reshape(Float64[Float64(value) for value in source_coefficients], :, 1)
end

function _cartesian_coefficients_matrix(source_coefficients::AbstractMatrix{<:Real})
    return Matrix{Float64}(source_coefficients)
end

function _cartesian_basis_projector_with_stage_timings(
    source::CartesianBasisRepresentation3D,
    target::CartesianBasisRepresentation3D,
)
    overlap_result =
        _cartesian_uses_exact_mixed_raw_cross_overlap(target, source) ?
        _cartesian_mixed_raw_cross_overlap_with_stage_timings(target, source) :
        (matrix = Matrix{Float64}(cross_overlap(target, source)), stage_timings = nothing)
    diagnostics = CartesianBasisTransferDiagnostics(source.metadata.final_dimension, target.metadata.final_dimension,
        _cartesian_transfer_path(source, target), nothing)
    return (
        projector = CartesianBasisProjector3D(overlap_result.matrix, diagnostics),
        stage_timings = overlap_result.stage_timings,
    )
end

"""
    basis_projector(
        source::CartesianBasisRepresentation3D,
        target::CartesianBasisRepresentation3D,
    )

Return the exact metric-consistent basis-to-basis transfer operator from
`source` into `target` for the currently supported Cartesian representations.

For the final working-basis contract used in this repo, the transfer matrix is
the exact final-basis cross overlap

`T_{B <- A} = S_{BA} = <B|A>`.

This first pass supports the same representation families as `cross_overlap(...)`,
including hybrid residual-Gaussian final bases whose public representation
exposes the exact mixed raw-space identity.

"""
function basis_projector(
    source::CartesianBasisRepresentation3D,
    target::CartesianBasisRepresentation3D,
)
    return _cartesian_basis_projector_with_stage_timings(source, target).projector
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

function transfer_orbitals(
    source_coefficients::AbstractVecOrMat{<:Real},
    projector::CartesianBasisProjector3D,
)
    transferred = _cartesian_coefficients_matrix(_cartesian_transfer_coefficients(source_coefficients, projector))
    coefficients = _cartesian_finalize_transferred_coefficients(source_coefficients, transferred)
    basis = projector.diagnostics
    return CartesianOrbitalTransferResult(coefficients, projector, CartesianBasisTransferDiagnostics(basis.source_dimension,
        basis.target_dimension, basis.transfer_path, _cartesian_kept_norm(source_coefficients, transferred)))
end

"""
    transfer_orbitals(
        source_coefficients::AbstractVecOrMat,
        source::CartesianBasisRepresentation3D,
        target::CartesianBasisRepresentation3D,
        ;
        materialize_projector::Bool = true,
    )

For the final orthonormal working-basis contract used in this repo, the transfer
formula is

`C_B = S_{BA} * C_A`.

With the default `materialize_projector = true`, this preserves the historical
explicit-projector route: build the exact dense projector `S_BA` with
`basis_projector(...)`, then apply it to `source_coefficients`.

With `materialize_projector = false`, supported mixed-raw hybrid transfers apply
the same exact formula directly to the supplied coefficient block and may return
`CartesianOrbitalTransferResult.projector === nothing`. Unsupported source/target
pairs throw rather than silently falling back to projector materialization.

If there are two or more source orbitals and they are orthonormal, the returned ones are made orthonormal again, and the
call stops if one of them is lost completely. A single orbital, or orbitals that are not orthonormal, are returned as they
come out. In both cases `result.diagnostics.kept_norm` says how much of them the target basis holds: 1 is everything.
"""
function transfer_orbitals(
    source_coefficients::AbstractVecOrMat{<:Real},
    source::CartesianBasisRepresentation3D,
    target::CartesianBasisRepresentation3D;
    materialize_projector::Bool = true,
)
    if !materialize_projector
        _cartesian_uses_exact_mixed_raw_cross_overlap(target, source) || throw(
            ArgumentError(
                "materialize_projector=false currently requires an exact mixed-raw Cartesian transfer path",
            ),
        )
        source_coefficients_matrix = _cartesian_coefficients_matrix(source_coefficients)
        transfer_result = _cartesian_mixed_raw_cross_apply_with_stage_timings(
            target,
            source,
            source_coefficients_matrix,
        )
        coefficients = _cartesian_finalize_transferred_coefficients(source_coefficients, transfer_result.coefficients)
        return CartesianOrbitalTransferResult(coefficients, nothing, CartesianBasisTransferDiagnostics(
            source.metadata.final_dimension, target.metadata.final_dimension, _cartesian_transfer_path(source, target),
            _cartesian_kept_norm(source_coefficients, transfer_result.coefficients)))
    end
    projector = basis_projector(source, target)
    return transfer_orbitals(source_coefficients, projector)
end
