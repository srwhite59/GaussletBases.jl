const _QWRG_ATOMIC_RESIDUAL_KEEP_ABS_TOL = 1.0e-7
const _QWRG_ATOMIC_RESIDUAL_ACCEPT_TOL = 1.0e-7
const _QWRG_RESIDUAL_NULL_ABS_TOL = 1.0e-12
const _QWRG_RESIDUAL_NULL_REL_TOL = 1.0e-12
const _QWRG_RESIDUAL_STABILIZATION_TARGET_TOL = 1.0e-10
const _QWRG_RESIDUAL_STABILIZATION_MAX_PASSES = 3

function _qwrg_residual_null_rank_tol(values::AbstractVector{<:Real})
    isempty(values) && return _QWRG_RESIDUAL_NULL_ABS_TOL
    max_value = maximum(abs.(Float64.(values)))
    return max(_QWRG_RESIDUAL_NULL_ABS_TOL, _QWRG_RESIDUAL_NULL_REL_TOL * max_value)
end

function _qwrg_atomic_residual_keep_policy(keep_policy::Symbol)
    keep_policy == :legacy_profile && return :near_null_only
    keep_policy == :near_null_only && return keep_policy
    throw(ArgumentError("QW residual keep policy must be :near_null_only or the compatibility alias :legacy_profile"))
end

function _qwrg_stabilize_residual_coefficients(
    raw_overlap::AbstractMatrix{<:Real},
    residual_coefficients::AbstractMatrix{<:Real},
)
    function summarize_overlap_block(
        overlap_block::AbstractMatrix{<:Real},
        null_tol::Float64,
    )
        overlap_value = Matrix{Float64}(overlap_block)
        overlap_sym = Matrix{Float64}(0.5 .* (overlap_value .+ transpose(overlap_value)))
        decomposition = eigen(Symmetric(overlap_sym))
        values = Float64[decomposition.values...]
        return (
            symmetrized = overlap_sym,
            vectors = Matrix{Float64}(decomposition.vectors),
            values = values,
            overlap_error = norm(
                overlap_value - Matrix{Float64}(I, size(overlap_value, 1), size(overlap_value, 2)),
                Inf,
            ),
            symmetry_defect = norm(overlap_value - transpose(overlap_value), Inf),
            min_eigenvalue = isempty(values) ? 1.0 : minimum(values),
            negative_count = count(<(-null_tol), values),
        )
    end

    raw_overlap_value = Matrix{Float64}(raw_overlap)
    stabilized_coefficients = Matrix{Float64}(residual_coefficients)

    pre_overlap = Matrix{Float64}(transpose(stabilized_coefficients) * raw_overlap_value * stabilized_coefficients)
    pre_overlap_sym = Matrix{Float64}(0.5 .* (pre_overlap .+ transpose(pre_overlap)))
    null_tol = _qwrg_residual_null_rank_tol(eigvals(Symmetric(pre_overlap_sym)))
    pre_summary = summarize_overlap_block(pre_overlap, null_tol)
    pre_summary.min_eigenvalue >= null_tol || throw(ArgumentError(
        "the residual Gaussians are nearly dependent: their overlap has an eigenvalue of $(pre_summary.min_eigenvalue), " *
        "below $null_tol. Leave out a Gaussian"))
    inverse_sqrt = Matrix{Float64}(
        pre_summary.vectors *
        Diagonal(1.0 ./ sqrt.(pre_summary.values)) *
        transpose(pre_summary.vectors),
    )
    stabilized_coefficients = Matrix{Float64}(stabilized_coefficients * inverse_sqrt)
    correction_passes = 1
    current_overlap = Matrix{Float64}(transpose(stabilized_coefficients) * raw_overlap_value * stabilized_coefficients)
    current_summary = summarize_overlap_block(current_overlap, null_tol)
    current_summary.negative_count == 0 || throw(
        ArgumentError(
            "QW residual-space stabilization produced a numerically indefinite kept residual overlap block",
        ),
    )
    while correction_passes < _QWRG_RESIDUAL_STABILIZATION_MAX_PASSES &&
        (current_summary.overlap_error > _QWRG_RESIDUAL_STABILIZATION_TARGET_TOL ||
         current_summary.symmetry_defect > _QWRG_RESIDUAL_STABILIZATION_TARGET_TOL)
        cholesky_factor = cholesky(Symmetric(current_summary.symmetrized))
        stabilized_coefficients = Matrix{Float64}(stabilized_coefficients / cholesky_factor.U)
        correction_passes += 1
        current_overlap = Matrix{Float64}(transpose(stabilized_coefficients) * raw_overlap_value * stabilized_coefficients)
        current_summary = summarize_overlap_block(current_overlap, null_tol)
        current_summary.negative_count == 0 || throw(
            ArgumentError(
                "QW residual-space stabilization produced a numerically indefinite kept residual overlap block",
            ),
        )
    end

    return stabilized_coefficients
end

# Alg QW-RG step 4: Define residual Gaussians by orthogonalizing 3D GTOs
# to the full 3D fixed working space. For the active PGDG-mediated route,
# the carried 1D PGDG auxiliary line includes the COMX cleanup step inside the
# bundle, so this fixed block should already be orthonormal to numerical
# precision before the residual construction.
# See docs/src/algorithms/qiu_white_residual_gaussian_route.md.
function _qwrg_residual_space(
    gausslet_overlap::AbstractMatrix{<:Real},
    overlap_ga::AbstractMatrix{<:Real},
    overlap_aa::AbstractMatrix{<:Real};
    keep_abs_tol::Real,
)
    gausslet_overlap_value = Matrix{Float64}(gausslet_overlap)
    overlap_error = norm(
        gausslet_overlap_value - Matrix{Float64}(I, size(gausslet_overlap_value, 1), size(gausslet_overlap_value, 2)),
        Inf,
    )
    overlap_error <= 1.0e-8 || throw(
        ArgumentError(
            "Qiu-White / QW-PGDG residual construction requires an orthonormal fixed 3D overlap block",
        ),
    )

    ngausslet = size(gausslet_overlap_value, 1)
    ngaussian = size(overlap_aa, 1)
    overlap_ga_value = Matrix{Float64}(overlap_ga)
    overlap_aa_value = Matrix{Float64}(overlap_aa)
    raw_overlap = [
        gausslet_overlap_value overlap_ga_value
        transpose(overlap_ga_value) overlap_aa_value
    ]
    # The fixed block is required to be orthonormal above; keep the exact
    # projection solve but use an explicit SPD factorization for this block.
    gausslet_overlap_factor = cholesky(Symmetric(gausslet_overlap_value))
    seed_projector = vcat(
        -(gausslet_overlap_factor \ overlap_ga_value),
        Matrix{Float64}(I, ngaussian, ngaussian),
    )
    residual_overlap = Matrix{Float64}(transpose(seed_projector) * raw_overlap * seed_projector)
    residual_decomposition = eigen(Symmetric(residual_overlap))
    _qwrg_separate_equal_directions!(residual_decomposition.vectors, residual_decomposition.values)
    keep = findall(>(Float64(keep_abs_tol)), residual_decomposition.values)
    isempty(keep) && throw(
        ArgumentError("Qiu-White residual-Gaussian construction produced no nontrivial 3D residual directions"),
    )
    kept_residual_coefficients = Matrix{Float64}(
        seed_projector *
        residual_decomposition.vectors[:, keep] *
        Diagonal(1.0 ./ sqrt.(residual_decomposition.values[keep])),
    )
    residual_coefficients = _qwrg_stabilize_residual_coefficients(raw_overlap, kept_residual_coefficients)
    gausslet_coefficients = vcat(
        Matrix{Float64}(I, ngausslet, ngausslet),
        zeros(Float64, ngaussian, ngausslet),
    )
    raw_to_final = hcat(gausslet_coefficients, residual_coefficients)
    final_overlap = Matrix{Float64}(transpose(raw_to_final) * raw_overlap * raw_to_final)
    final_overlap = Matrix{Float64}(0.5 .* (final_overlap .+ transpose(final_overlap)))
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

function _qwrg_residual_center_data(
    raw_overlap::AbstractMatrix{<:Real},
    x_raw::AbstractMatrix{<:Real},
    y_raw::AbstractMatrix{<:Real},
    z_raw::AbstractMatrix{<:Real},
    raw_to_final::AbstractMatrix{<:Real},
    ngausslet::Int,
)
    residual_coefficients = Matrix{Float64}(raw_to_final[:, (ngausslet + 1):end])
    nresidual = size(residual_coefficients, 2)
    centers = zeros(Float64, nresidual, 3)
    norms = zeros(Float64, nresidual)

    overlap_residual = Matrix{Float64}(transpose(residual_coefficients) * raw_overlap * residual_coefficients)
    for index in 1:nresidual
        vector = view(residual_coefficients, :, index)
        norm_value = Float64(dot(vector, raw_overlap * vector))
        norm_value > 1.0e-12 || throw(
            ArgumentError("residual center extraction requires nonzero residual norm"),
        )

        norms[index] = norm_value
        centers[index, 1] = Float64(dot(vector, x_raw * vector) / norm_value)
        centers[index, 2] = Float64(dot(vector, y_raw * vector) / norm_value)
        centers[index, 3] = Float64(dot(vector, z_raw * vector) / norm_value)
    end

    overlap_error = norm(overlap_residual - I, Inf)
    return (
        centers = centers,
        overlap_error = overlap_error,
        residual_coefficients = residual_coefficients,
        norms = norms,
    )
end

function _qwrg_residual_width_data(
    x2_raw::AbstractMatrix{<:Real},
    y2_raw::AbstractMatrix{<:Real},
    z2_raw::AbstractMatrix{<:Real},
    center_data,
)
    residual_coefficients = center_data.residual_coefficients
    centers = center_data.centers
    norms = center_data.norms
    nresidual = size(residual_coefficients, 2)
    widths = zeros(Float64, nresidual, 3)

    for index in 1:nresidual
        vector = view(residual_coefficients, :, index)
        norm_value = norms[index]
        x1 = centers[index, 1]
        y1 = centers[index, 2]
        z1 = centers[index, 3]
        x2 = Float64(dot(vector, x2_raw * vector) / norm_value)
        y2 = Float64(dot(vector, y2_raw * vector) / norm_value)
        z2 = Float64(dot(vector, z2_raw * vector) / norm_value)

        varx = x2 - x1^2
        vary = y2 - y1^2
        varz = z2 - z1^2
        min(varx, vary, varz) > 1.0e-12 || throw(
            ArgumentError("MWG residual moment extraction requires positive residual variances"),
        )

        widths[index, 1] = sqrt(2.0 * varx)
        widths[index, 2] = sqrt(2.0 * vary)
        widths[index, 3] = sqrt(2.0 * varz)
    end

    return widths
end
