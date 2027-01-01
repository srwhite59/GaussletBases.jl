const _RG_PARENT = parentmodule(@__MODULE__)

function _moment_matched_gaussian_rows(operators, rows, label)
    indices = collect(rows)
    centers, widths = zeros(Float64, length(indices), 3), zeros(Float64, length(indices), 3)
    for (axis_index, axis) in pairs((:x, :y, :z))
        position, second = operators.position[axis], operators.x2[axis]
        size(position) == size(second) && size(position, 1) == size(position, 2) ||
            throw(DimensionMismatch("$label moment operator dimensions differ"))
        isempty(indices) || maximum(indices) <= size(position, 1) ||
            throw(DimensionMismatch("$label moment rows exceed the operator dimension"))
        all(isfinite, position) && all(isfinite, second) ||
            throw(ArgumentError("$label moment operators must be finite"))
        for (result_index, row) in pairs(indices)
            center = Float64(position[row, row])
            variance = Float64(second[row, row]) - center^2
            isfinite(center) && isfinite(variance) && variance > 0.0 || throw(
                ArgumentError("$label MWG moment variance must be finite positive"))
            width = sqrt(2.0 * variance)
            isfinite(width) && width > 0.0 || throw(
                ArgumentError("$label MWG width must be finite positive"))
            centers[result_index, axis_index] = center
            widths[result_index, axis_index] = width
        end
    end
    return centers, widths
end

function moment_matched_gaussians(operators, residual)
    nG, nR = residual.base_dimension, residual.residual_dimension
    return _moment_matched_gaussian_rows(
        operators, (nG + 1):(nG + nR), "residual")
end
# For each axis and each term exp(-ζ(x-x')²) of the sum for 1/r: the integrals over x and x', divided by those of the two functions. `ga` has the
# gausslets along the axis and the effective Gaussians of the added functions, `aa` these Gaussians among themselves.
function _mwg_axis_pairs(bundles, expansion, residual_centers, residual_widths)
    expansion isa _RG_PARENT.CoulombGaussianExpansion ||
        throw(ArgumentError("residual MWG requires a producer-owned Coulomb expansion"))
    (; gaussian_pair_factor) = _RG_PARENT.GaussianAnalyticIntegrals
    checked(weights, label) = all(w -> isfinite(w) && abs(w) > 1.0e-12, weights) ? weights :
        throw(ArgumentError("V needs the integral of every function: one along $label is zero or not finite"))
    axes = map(1:3, (:x, :y, :z)) do axis, label
        row = getproperty(bundles, Symbol(:bundle_, label)).pgdg_intermediate
        _check_coulomb_exponents(row.exponents, expansion,
            "residual MWG PGDG Coulomb exponent sequence mismatch"; check_count = true)
        gaussians = [_RG_PARENT.Gaussian(center = residual_centers[i, axis], width = residual_widths[i, axis]) for i in 1:size(residual_centers, 1)]
        primitives = _RG_PARENT._qwrg_proxy_gaussian_primitives(row.auxiliary_layer)
        row_weights = checked(row.weights, label)
        weights = checked([_RG_PARENT.integral_weight(g) for g in gaussians], label)
        table(left, right, exponent) = Float64[gaussian_pair_factor(a, b, exponent) for a in left, b in right]
        (; ga = [_RG_PARENT._qwrg_left_contract_cross_matrix(row.auxiliary_layer, table(primitives, gaussians, exponent)) ./ (row_weights .* transpose(weights))
                for exponent in expansion.exponents],
            aa = [table(gaussians, gaussians, exponent) ./ (weights .* transpose(weights)) for exponent in expansion.exponents])
    end
    return (; ga = Tuple(a.ga for a in axes), aa = Tuple(a.aa for a in axes))
end
function _mwg_support_weights(states, bundles)
    axis_pgdg = getfield(_RG_PARENT, :_nested_axis_pgdg)
    wx, wy, wz = axis_pgdg(bundles, :x).weights, axis_pgdg(bundles, :y).weights, axis_pgdg(bundles, :z).weights
    return [wx[s[1]] * wy[s[2]] * wz[s[3]] for s in states]
end
function _terminal_mwg_fixed_residual(basis, bundles, pair_terms, coefficients)
    nR = size(first(pair_terms.ga[1]), 2)
    V_GM = zeros(Float64, basis.final_dimension, nR)
    for block in basis.blocks
        local_values = zeros(Float64, length(block.support_states), nR)
        for residual in 1:nR
            column = view(local_values, :, residual)
            @inbounds for (row, state) in pairs(block.support_states)
                ix, iy, iz = state
                value = 0.0
                for term in eachindex(coefficients)
                    value += Float64(coefficients[term]) * pair_terms.ga[1][term][ix, residual] *
                        pair_terms.ga[2][term][iy, residual] * pair_terms.ga[3][term][iz, residual]
                end
                column[row] = value
            end
        end
        if block.coefficients === nothing
            V_GM[block.column_range, :] .= local_values
        else
            support_weights = _mwg_support_weights(block.support_states, bundles)
            final_weights = vec(transpose(block.coefficients) * support_weights)
            all(weight -> isfinite(weight) && weight > 1.0e-12, final_weights) ||
                throw(ArgumentError("residual MWG final density weights must be finite positive"))
            density_coefficients = block.coefficients .* reshape(support_weights, :, 1) ./ reshape(final_weights, 1, :)
            mul!(view(V_GM, block.column_range, :), transpose(density_coefficients), local_values)
        end
    end
    return V_GM
end
function _mwg_residual_residual(pair_terms, coefficients)
    nR = size(first(pair_terms.aa[1]), 1)
    V_MM = zeros(Float64, nR, nR)
    for i in 1:nR, j in i:nR
        value = sum(Float64(coefficients[term]) * pair_terms.aa[1][term][i, j] *
            pair_terms.aa[2][term][i, j] * pair_terms.aa[3][term][i, j] for term in eachindex(coefficients))
        V_MM[i, j] = value; V_MM[j, i] = value
    end
    return V_MM
end

function parent_backed_injected_mwg_blocks(
    basis,
    bundles,
    residual,
    augmented_operators;
    expansion,
)
    nG = basis.final_dimension
    nB = residual.base_dimension
    nP = nB - nG
    nE = residual.residual_dimension
    nP >= 0 || throw(DimensionMismatch(
        "parent-backed MWG base is smaller than its terminal sector"))
    parent_centers, parent_widths = _moment_matched_gaussian_rows(
        augmented_operators, (nG + 1):nB, "parent residual")
    external_centers, external_widths = moment_matched_gaussians(
        augmented_operators, residual)
    if nE == 0
        return (; terminal_external = zeros(Float64, nG, 0),
            parent_residual_external = zeros(Float64, nP, 0),
            external_external = zeros(Float64, 0, 0),
            parent_residual_centers = parent_centers,
            parent_residual_widths = parent_widths,
            external_centers, external_widths)
    end

    centers = vcat(parent_centers, external_centers)
    widths = vcat(parent_widths, external_widths)
    pair_terms = _mwg_axis_pairs(bundles, expansion, centers, widths)
    terminal_moment = _terminal_mwg_fixed_residual(
        basis, bundles, pair_terms, expansion.coefficients)
    moment_moment = _mwg_residual_residual(pair_terms, expansion.coefficients)
    parent_range = 1:nP
    external_range = (nP + 1):(nP + nE)
    terminal_external = Matrix{Float64}(terminal_moment[:, external_range])
    parent_residual_external = Matrix{Float64}(
        moment_moment[parent_range, external_range])
    external_external = Matrix{Float64}(
        moment_moment[external_range, external_range])
    all(isfinite, terminal_external) && all(isfinite, parent_residual_external) &&
        all(isfinite, external_external) || throw(ArgumentError(
        "parent-backed separated MWG blocks must be finite"))
    norm(external_external - transpose(external_external), Inf) <= 1.0e-10 ||
        throw(ArgumentError("parent-backed external MWG block must be symmetric"))
    return (; terminal_external, parent_residual_external, external_external,
        parent_residual_centers = parent_centers,
        parent_residual_widths = parent_widths,
        external_centers, external_widths)
end

function assemble_residual_ida_interaction(base_V_GG, basis, bundles, residual, augmented_operators; expansion)
    isnothing(residual.injected_G) || throw(ArgumentError("direct injected-G MWG interaction is unsupported"))
    nG, nR = residual.base_dimension, residual.residual_dimension
    size(base_V_GG) == (nG, nG) || throw(DimensionMismatch("residual MWG base V_GG dimension mismatch"))
    centers, widths = moment_matched_gaussians(augmented_operators, residual)
    pair_terms = _mwg_axis_pairs(bundles, expansion, centers, widths)
    V_GM = _terminal_mwg_fixed_residual(basis, bundles, pair_terms, expansion.coefficients)
    V_MM = _mwg_residual_residual(pair_terms, expansion.coefficients)
    V = zeros(Float64, nG + nR, nG + nR); residual_range = (nG + 1):(nG + nR)
    V[1:nG, 1:nG] .= base_V_GG
    V[1:nG, residual_range] .= V_GM
    V[residual_range, 1:nG] .= transpose(view(V, 1:nG, residual_range))
    V[residual_range, residual_range] .= V_MM
    return V
end
