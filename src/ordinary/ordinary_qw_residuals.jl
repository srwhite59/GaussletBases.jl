const _QWRG_ATOMIC_RESIDUAL_KEEP_ABS_TOL = 1.0e-7
const _QWRG_ATOMIC_RESIDUAL_ACCEPT_TOL = 1.0e-7

# Makes the columns of `coefficients` orthonormal, where `overlap` is the overlap of the functions that they combine.
function _qwrg_stabilize_residual_coefficients(overlap::AbstractMatrix{<:Real}, coefficients::AbstractMatrix{<:Real})
    S = transpose(coefficients) * overlap * coefficients
    values, vectors = eigen(Symmetric(0.5 .* (S .+ transpose(S))))
    limit = 1.0e-12 * max(1.0, maximum(abs, values))
    minimum(values) >= limit || throw(ArgumentError(
        "the residual Gaussians are nearly dependent: their overlap has an eigenvalue of $(minimum(values)), below $limit. Leave out a Gaussian"))
    coefficients = coefficients * (vectors * Diagonal(1.0 ./ sqrt.(values)) * transpose(vectors))
    for _ in 1:2
        S = transpose(coefficients) * overlap * coefficients
        max(norm(S - I, Inf), norm(S - transpose(S), Inf)) <= 1.0e-10 && break
        coefficients = coefficients / cholesky(Symmetric(0.5 .* (S .+ transpose(S)))).U
    end
    return coefficients
end

# Alg QW-RG step 4: Define residual Gaussians by orthogonalizing 3D GTOs
# to the full 3D fixed working space. For the active PGDG-mediated route,
# the carried 1D PGDG auxiliary line includes the COMX cleanup step inside the
# bundle, so this fixed block should already be orthonormal to numerical
# precision before the residual construction.
# See docs/src/algorithms/qiu_white_residual_gaussian_route.md.
function _qwrg_residual_space(overlap_gg::AbstractMatrix{<:Real}, overlap_ga::AbstractMatrix{<:Real}, overlap_aa::AbstractMatrix{<:Real})
    norm(overlap_gg - I, Inf) <= 1.0e-8 || throw(ArgumentError("the products of the gausslets must be orthonormal"))
    nG, nA = size(overlap_ga)
    raw_overlap = [overlap_gg overlap_ga; transpose(overlap_ga) overlap_aa]
    # What the gausslets leave of each Gaussian, and the combinations of these remainders that are not nearly zero.
    remainders = [-(cholesky(Symmetric(overlap_gg)) \ overlap_ga); Matrix(1.0I, nA, nA)]
    values, vectors = eigen(Symmetric(transpose(remainders) * raw_overlap * remainders))
    _qwrg_separate_equal_directions!(vectors, values)
    keep = findall(>(_QWRG_ATOMIC_RESIDUAL_KEEP_ABS_TOL), values)
    isempty(keep) && throw(ArgumentError("the Gaussians add nothing to the gausslets"))
    added = _qwrg_stabilize_residual_coefficients(raw_overlap, remainders * vectors[:, keep] * Diagonal(1.0 ./ sqrt.(values[keep])))
    raw_to_final = [[Matrix(1.0I, nG, nG); zeros(nA, nG)] added]
    final_overlap = transpose(raw_to_final) * raw_overlap * raw_to_final
    final_overlap = 0.5 .* (final_overlap .+ transpose(final_overlap))
    error = norm(final_overlap - I, Inf)
    error <= _QWRG_ATOMIC_RESIDUAL_ACCEPT_TOL || throw(ArgumentError("the final basis is not orthonormal: its overlap has an error of $error"))
    return (; raw_overlap, raw_to_final, final_overlap)
end

# p functions along x, y and z have equal eigenvalues, and so have some d functions. Their eigenvectors are any mixture of them, which rounding decides,
# and V is different for each mixture. So for equal eigenvalues the first function gets all of the largest Gaussian, the second all of the largest
# that is left, and so on. For p functions these are px, py and pz.
function _qwrg_separate_equal_directions!(vectors, values)
    tolerance = 1.0e-10 * maximum(abs, values)
    first_one = 1
    for k in eachindex(values)
        k < length(values) && values[k + 1] - values[k] <= tolerance && continue
        for j in first_one:(k - 1)
            rest = view(vectors, :, j:k)
            sizes = vec(sum(abs2, rest; dims = 2))
            row = findfirst(>=((1 - 1.0e-6) * maximum(sizes)), sizes)
            rest .= rest * qr(reshape(rest[row, :], :, 1)).Q
        end
        first_one = k + 1
    end
    return vectors
end
