struct CartesianResidualGaussianBasis
    base_dimension::Int
    candidate_count::Int
    residual_dimension::Int
    candidate_labels::Vector{String}
    candidate_owner_indices::Vector{Int}
    candidate_centers::Vector{NTuple{3,Float64}}
    compact_source_candidate_indices::Union{Nothing,Vector{Int}}
    residual_source_owner_indices::Vector{Int}
    residual_occupations::Vector{Float64}
    owner_retained_counts::Vector{Int}
    residual_labels::Vector{String}
    T_G::Matrix{Float64}
    T_A::Matrix{Float64}
    injected_G::Union{Nothing,Matrix{Float64}}
    injected_A::Union{Nothing,Matrix{Float64}}
    occupation_cutoff::Float64
    residual_injection_cutoff::Float64
    tau_neg_abs::Float64
    tau_neg_rel::Float64
    tau_merge_abs::Float64
    tau_merge_rel::Float64
    selection_rule::Symbol
    orientation::Symbol
    sign_rule::Symbol
end
residual_gaussian_center(center) = (Float64(center[1]), Float64(center[2]), Float64(center[3]))
residual_gaussian_float_centers(centers) = NTuple{3,Float64}[residual_gaussian_center(center) for center in centers]
residual_gaussian_candidate_labels(supplement) = String[String(orbital.label) for orbital in supplement.orbitals]
residual_gaussian_candidate_centers(supplement) = NTuple{3,Float64}[residual_gaussian_center(orbital.center) for orbital in supplement.orbitals]
_rg_sym(matrix) = Matrix{Float64}(0.5 .* (matrix .+ transpose(matrix)))
_rg_distance(a, b) = sqrt(sum((a[i] - b[i])^2 for i in 1:3))
function _rg_median(values)
    sorted = sort(values)
    mid = length(sorted) ÷ 2
    return isodd(length(sorted)) ? sorted[mid + 1] : 0.5 * (sorted[mid] + sorted[mid + 1])
end
function _rg_weighted_contracted_tail(orbital, distance)
    coefficients = abs.(Float64.(orbital.coefficients))
    weights = coefficients ./ max(sum(coefficients), eps(Float64))
    return sum(weights .* exp.(-Float64.(orbital.exponents) .* distance^2))
end
function _rg_weighted_width(orbital)
    coefficients = abs.(Float64.(orbital.coefficients))
    weights = coefficients ./ max(sum(coefficients), eps(Float64))
    return sum(weights .* inv.(sqrt.(Float64.(orbital.exponents))))
end
function residual_candidate_owner(center, nuclei)
    matches = findall(==(center), nuclei)
    length(matches) == 1 ||
        throw(ArgumentError("residual-Gaussian candidate center must exactly match one nucleus"))
    return first(matches)
end
function residual_gaussian_owner_centers(candidate_centers, candidate_owner_indices)
    owner_centers = Vector{Union{Nothing,NTuple{3,Float64}}}(nothing, maximum(candidate_owner_indices))
    for (center, owner) in zip(candidate_centers, candidate_owner_indices)
        if isnothing(owner_centers[owner])
            owner_centers[owner] = center
        else
            owner_centers[owner] == center ||
                throw(ArgumentError("residual-Gaussian compactness owner centers are inconsistent"))
        end
    end
    return NTuple{3,Float64}[center::NTuple{3,Float64} for center in owner_centers]
end
function residual_gaussian_candidate_tail_compactness_values(supplement, candidate_centers, candidate_owner_indices, metric)
    metric_symbol = Symbol(metric)
    owner_centers = residual_gaussian_owner_centers(candidate_centers, candidate_owner_indices)
    length(owner_centers) == 2 || throw(ArgumentError("residual-Gaussian tail compactness currently supports diatomics"))
    length(supplement.orbitals) == length(candidate_centers) ||
        throw(DimensionMismatch("residual-Gaussian compactness supplement count mismatch"))
    midpoint = ntuple(i -> 0.5 * (owner_centers[1][i] + owner_centers[2][i]), 3)
    distances = if metric_symbol == :midpoint_weighted_tail
        [_rg_distance(owner_centers[owner], midpoint) for owner in candidate_owner_indices]
    elseif metric_symbol == :other_center_weighted_tail
        [_rg_distance(owner_centers[owner], owner_centers[3 - owner]) for owner in candidate_owner_indices]
    else
        throw(ArgumentError("unknown residual-Gaussian compactness metric $(metric)"))
    end
    return Float64[_rg_weighted_contracted_tail(orbital, distance)
        for (orbital, distance) in zip(supplement.orbitals, distances)]
end
function residual_gaussian_compactness_keep_mask(residual_compactness, candidate_count, candidate_centers, candidate_owner_indices)
    isnothing(residual_compactness) && return trues(candidate_count)
    cutoff = Float64(getproperty(residual_compactness, :cutoff))
    values = hasproperty(residual_compactness, :values) ?
        Float64.(getproperty(residual_compactness, :values)) :
        residual_gaussian_candidate_tail_compactness_values(
            getproperty(residual_compactness, :supplement), candidate_centers,
            candidate_owner_indices, getproperty(residual_compactness, :metric))
    length(values) == candidate_count ||
        throw(DimensionMismatch("residual-Gaussian compactness value count mismatch"))
    all(isfinite, values) || throw(ArgumentError("residual-Gaussian compactness values must be finite"))
    return values .<= cutoff
end
function residual_gaussian_compactness_selector(residual_compactness)
    isnothing(residual_compactness) && return :owner_local_residual_occupation
    return hasproperty(residual_compactness, :selector) ?
        Symbol(getproperty(residual_compactness, :selector)) : :owner_local_residual_occupation
end
function residual_gaussian_order_values(residual_compactness, candidate_count, candidate_centers, candidate_owner_indices)
    isnothing(residual_compactness) &&
        throw(ArgumentError("ordered compact-first residual selection requires residual_compactness"))
    hasproperty(residual_compactness, :supplement) ||
        throw(ArgumentError("ordered compact-first residual selection requires residual_compactness.supplement"))
    supplement = getproperty(residual_compactness, :supplement)
    length(supplement.orbitals) == candidate_count ||
        throw(DimensionMismatch("residual-Gaussian compactness supplement count mismatch"))
    return (;
        width = Float64[_rg_weighted_width(orbital) for orbital in supplement.orbitals],
        midpoint_tail = residual_gaussian_candidate_tail_compactness_values(
            supplement, candidate_centers, candidate_owner_indices, :midpoint_weighted_tail),
        other_center_tail = residual_gaussian_candidate_tail_compactness_values(
            supplement, candidate_centers, candidate_owner_indices, :other_center_weighted_tail))
end
function canonicalize_residual_signs!(T_A, T_G)
    for column in axes(T_A, 2)
        row = argmax(abs.(view(T_A, :, column)))
        if T_A[row, column] < 0
            T_A[:, column] .*= -1
            T_G[:, column] .*= -1
        end
    end
    return T_A, T_G
end
residual_gaussian_overlap(T_G, T_A, X, S_AA) =
    transpose(T_G) * T_G + transpose(T_G) * X * T_A +
    transpose(T_A) * transpose(X) * T_G + transpose(T_A) * S_AA * T_A
residual_gaussian_inner(lG, lA, rG, rA, X, S_AA) =
    dot(lG, rG) + dot(lG, X * rA) + dot(lA, transpose(X) * rG) + dot(lA, S_AA * rA)
injection_complement(B, nG) = size(B, 2) == 0 ? Matrix{Float64}(I, nG, nG) :
    (qr(B).Q * I)[:, (size(B, 2) + 1):end]
injection_complement(residual) = injection_complement(residual.injected_G, residual.base_dimension)
injected_dimension(residual) = isnothing(residual.injected_G) ? 0 : size(residual.injected_G, 2)
function check_residual_gaussian_metric(values, tau_abs, tau_rel, label)
    tau = max(Float64(tau_abs), Float64(tau_rel) * max(maximum(values), 1.0))
    minimum(values) >= -tau ||
        throw(ArgumentError("$(label) has a negative eigenvalue beyond tolerance"))
    return tau
end
# The shell of a Gaussian, from its label: "s5" is the fifth s function of a set, and "a_px2", "a_py2" and "a_pz2" are "p2".
function gaussian_shell(label)
    parts = match(r"(?:^|[ _])([spdfghi])[xyz0-9_]*?(\d+)$", label)
    return isnothing(parts) ? String(label) : parts[1] * parts[2]
end

# The shells to leave out at a nucleus so that the overlap matrix of what the others add has all eigenvalues above the cutoff.
# Each time it is the shell without which the fewest eigenvalues fail and, if none does, the smallest is largest. Several often do equally well, because that
# eigenvalue then belongs to functions of another angular momentum. Rounding must not decide, so an eigenvalue below the cutoff has no size, and above it
# all shells count that reach half of the best value: a single Gaussian goes before a contracted function, a small shell before a large one, next the one
# counts that helps its own angular momentum most, and at last the order of the set.
function shells_below_cutoff(overlap, orbitals, cutoff)
    shells = [gaussian_shell(orbital.label) for orbital in orbitals]
    momenta = [sum(orbital.angular_powers) for orbital in orbitals]
    contracted = shells[[length(orbital.exponents) > 1 for orbital in orbitals]]
    function quality(rows)
        any(rows) || return (0, 1.0)
        values = eigvals(Symmetric(overlap[rows, rows]))
        failing = count(<=(cutoff), values)
        return (-failing, failing > 0 ? 0.0 : first(values))
    end
    function best(value, list, margin)
        qualities = value.(list)
        (fewest, largest) = maximum(qualities)
        return [shell for (shell, (failing, smallest)) in zip(list, qualities) if failing == fewest && smallest >= (1 - margin) * largest]
    end
    kept, left_out = trues(length(shells)), String[]
    while first(quality(kept)) < 0
        without(shell) = kept .& (shells .!= shell)
        among_its_own(shell) = quality(without(shell) .& (momenta .== momenta[findfirst(==(shell), shells)]))
        equal = best(quality ∘ without, unique(shells[kept]), 0.5)
        single = setdiff(equal, contracted)
        isempty(single) || (equal = single)
        sizes = [count(==(shell), shells) for shell in equal]
        push!(left_out, first(best(among_its_own, equal[sizes .== minimum(sizes)], 1.0e-3)))
        kept = without(last(left_out))
    end
    return left_out
end

# The Gaussians of a nucleus become orthonormal with the inverse square root of an overlap matrix. If they are nearly dependent, the
# call stops and says which to leave out. Leaving out a combination in place of a function would change all others, so that the
# energy would jump where its eigenvalue passes the cutoff.
# `already_out` lists what `leave_out` names for each nucleus. It is nothing for a call that takes the Gaussians themselves.
function check_independence(X, S_AA, orbitals, owners, nuclei, already_out, cutoff)
    overlap = _rg_sym(S_AA - transpose(X) * X)
    left_out = map(1:nuclei) do nucleus
        rows = findall(==(nucleus), owners)
        # A little above the cutoff, so that the next step, which computes the eigenvalues again, leaves out nothing.
        shells_below_cutoff(overlap[rows, rows], orbitals[rows], cutoff + 1.0e-12)
    end
    all(isempty, left_out) && return
    all(gaussian_shell(orbital.label) in left_out[owner] for (orbital, owner) in zip(orbitals, owners)) && throw(ArgumentError(
        "none of the added Gaussians adds more to the gausslets than the cutoff $cutoff. Take a smaller cutoff, or a basis without Gaussians"))
    names = ["$(join(shells, ", ")) at nucleus $nucleus" for (nucleus, shells) in enumerate(left_out) if !isempty(shells)]
    how = isnothing(already_out) ? "of the Gaussians in `supplement`" : "so leave_out = $(map(vcat, already_out, left_out))"
    throw(ArgumentError("the gausslets already describe a combination of the added Gaussians: what it adds is below the cutoff $cutoff. " *
        "Leave out $(join(names, " and ")), $how. On a curve leave out the same functions at every distance. " *
        "With below_cutoff = :drop only the combination is left out, but then the energy can jump by some mHa"))
end

# Functions such as px and py of an atom have equal eigenvalues λ. Their eigenvectors are any mixture of them, which rounding decides, and V is different
# for each mixture. So for equal λ the first function gets all of the Gaussian that they contain most, the second all of the one that is left, and so on.
# These are then pz, py and px. Of equally large Gaussians the last one counts. For the d functions of an atom with equal λ it is z², the last of x², y² and z²
# in the sets of the library, so the first function is 2z² − x² − y² and the second x² − y², as in a molecule, where their λ differ, and x and y stay equivalent.
# A λ is a difference of numbers near 1 and has their rounding errors, up to 2e-13 in atoms with q = 8, however small it is itself. So the limit does not
# depend on the largest λ, which can be 1e-5.
function separate_equal_directions!(vectors, values; tolerance = 1.0e-10)
    first_one = 1
    for k in eachindex(values)
        k < length(values) && values[k + 1] - values[k] <= tolerance && continue
        for j in first_one:(k - 1)
            rest = view(vectors, :, j:k)
            sizes = vec(sum(abs2, rest; dims = 2))
            row = findlast(>=((1 - 1.0e-3) * maximum(sizes)), sizes)          # with d functions at q = 8 rounding changes some sizes by more than 1e-6
            rest .= rest * qr(reshape(rest[row, :], :, 1)).Q
        end
        first_one = k + 1
    end
    return vectors
end

function owner_residual_gaussian_block(X, S_AA, owner_indices, owner, nA, cutoff,
    tau_neg_abs, tau_neg_rel; candidate_keep = trues(nA))
    indices = [index for index in findall(==(owner), owner_indices) if candidate_keep[index]]
    isempty(indices) && return nothing
    M = Matrix{Float64}(S_AA[indices, indices] - transpose(X[:, indices]) * X[:, indices])
    M = 0.5 .* (M .+ transpose(M))
    values, vectors = eigen(Symmetric(M))
    check_residual_gaussian_metric(
        values, tau_neg_abs, tau_neg_rel, "owner-local residual metric")
    # The cutoff can fall between equal λ, such as those of px, py and pz. Rounding must not split them, so then all of them go.
    from = something(findfirst(>(cutoff), values), length(values) + 1)
    while 1 < from <= length(values) && values[from] - values[from - 1] <= min(1.0e-10, 0.01 * values[from])
        from += 1
    end
    from > length(values) && return nothing
    if from == 1
        transform = Matrix{Float64}(inv(sqrt(Symmetric(M))))
        labels = String["r$(owner)_$(column)_$(index)" for (column, index) in pairs(indices)]
    else
        # The largest λ first.
        values, vectors = values[from:end], vectors[:, from:end]
        transform = reverse(separate_equal_directions!(vectors, values) * Diagonal(1.0 ./ sqrt.(values)); dims = 2)
        values = reverse(values)
        labels = String["r$(owner)_mode$(column)" for column in eachindex(values)]
    end
    T_A = zeros(Float64, nA, length(values))
    T_A[indices, :] .= transform
    return (; owner, T_A, occupations = Float64[values...], labels)
end
function owner_ordered_mgs_residual_gaussian_block(X, S_AA, owner_indices, owner, nA, cutoff,
    tau_neg_abs, tau_neg_rel, order_values; candidate_keep = trues(nA))
    indices = [index for index in findall(==(owner), owner_indices) if candidate_keep[index]]
    isempty(indices) && return nothing
    accepted_G = Vector{Vector{Float64}}()
    accepted_A = Vector{Vector{Float64}}()
    occupations = Float64[]
    labels = String[]
    source_indices = Int[]
    order = sort(indices; by = index ->
        (order_values.width[index], order_values.midpoint_tail[index],
            order_values.other_center_tail[index], index))
    for index in order
        G = -Vector{Float64}(X[:, index])
        A = zeros(Float64, nA); A[index] = 1.0
        for _pass in 1:2, column in eachindex(accepted_A)
            coeff = residual_gaussian_inner(
                accepted_G[column], accepted_A[column], G, A, X, S_AA)
            G .-= coeff .* accepted_G[column]
            A .-= coeff .* accepted_A[column]
        end
        residual_norm = residual_gaussian_inner(G, A, G, A, X, S_AA)
        check_residual_gaussian_metric(
            [residual_norm], tau_neg_abs, tau_neg_rel, "owner-local ordered residual metric")
        residual_norm = max(residual_norm, 0.0)
        residual_norm > cutoff || continue
        scale = inv(sqrt(residual_norm))
        G .*= scale; A .*= scale
        push!(accepted_G, G)
        push!(accepted_A, A)
        push!(occupations, residual_norm)
        push!(labels, "r$(owner)_mgs$(length(accepted_A))_$(index)")
        push!(source_indices, index)
    end
    isempty(accepted_A) && return nothing
    return (; owner, T_A = hcat(accepted_A...), occupations, labels, source_indices)
end
function injection_principal_block(X, S_AA, owner_indices, owner, nA, candidate_overlap_tol, tau_abs, tau_rel; candidate_keep = trues(nA))
    indices = [index for index in findall(==(owner), owner_indices) if candidate_keep[index]]
    isempty(indices) && return nothing
    values, vectors = eigen(Symmetric(_rg_sym(S_AA[indices, indices])))
    check_residual_gaussian_metric(values, tau_abs, tau_rel, "owner-local candidate metric")
    rank_tol = max(candidate_overlap_tol.atol, candidate_overlap_tol.rtol * maximum(values))
    keep = findall(>(rank_tol), values); isempty(keep) && return nothing
    P = zeros(Float64, nA, length(keep))
    P[indices, :] .= vectors[:, keep] * Diagonal(1.0 ./ sqrt.(values[keep]))
    C = X * P
    occupations, modes = eigen(Symmetric(_rg_sym(Matrix{Float64}(I, length(keep), length(keep)) - transpose(C) * C)))
    check_residual_gaussian_metric(occupations, tau_abs, tau_rel, "owner-local residual metric")
    return (; owner, modes = P * modes, occupations)
end
function injected_fixed_sector(X, S_AA, modes, nG, nA, atol, rtol)
    if isempty(modes)
        return (; injected_G = zeros(Float64, nG, 0), injected_A = zeros(Float64, nA, 0))
    end
    Y0 = hcat(modes...)
    values, vectors = eigen(Symmetric(_rg_sym(transpose(Y0) * S_AA * Y0)))
    check_residual_gaussian_metric(
        values, atol, rtol, "global injected-mode Gram")
    rank_tol = max(Float64(atol), Float64(rtol) * max(maximum(values), 1.0))
    keep = findall(>(rank_tol), values); isempty(keep) &&
        throw(ArgumentError("residual injection merge removed all injected modes"))
    Y = Matrix{Float64}(Y0 * vectors[:, keep] * Diagonal(1.0 ./ sqrt.(values[keep])))
    B = X * Y
    minimum(svdvals(B)) > rank_tol || throw(ArgumentError("residual injection projection is rank deficient"))
    nY = size(Y, 2); nY < nG ||
        throw(ArgumentError("residual injection subspace must be smaller than fixed sector"))
    return (; injected_G = B, injected_A = Y)
end

function injected_owner_residual_block(block, fixed, X, S_AA, nA, cutoff, injection_cutoff, tau_abs, tau_rel)
    indices = findall(>(injection_cutoff), block.occupations); isempty(indices) && return nothing
    modes = block.modes[:, indices]
    Y, Qp = fixed.injected_A, injection_complement(fixed.injected_G, size(X, 1))
    C = vcat(transpose(Y) * (S_AA * modes), transpose(Qp) * (X * modes))
    values, vectors = eigen(Symmetric(_rg_sym(Matrix{Float64}(I, size(modes, 2), size(modes, 2)) - transpose(C) * C)))
    check_residual_gaussian_metric(values, tau_abs, tau_rel, "injected residual metric")
    keep = findall(>(cutoff), values); isempty(keep) && return nothing
    natural = sort(keep; by = index -> (-values[index], index))
    W = vectors[:, natural] * Diagonal(1.0 ./ sqrt.(values[natural]))
    CW = C * W
    nY = size(Y, 2)
    T_A = modes * W - Y * view(CW, 1:nY, :)
    T_G = -Qp * view(CW, (nY + 1):size(CW, 1), :)
    labels = String["r$(block.owner)_mode$(column)" for column in eachindex(natural)]
    return (; block.owner, T_G, T_A, occupations = Float64[values[natural]...], labels)
end
function residual_gaussian_block_metadata(blocks, owner_count)
    source_owners = Int[vcat((fill(block.owner, size(block.T_A, 2)) for block in blocks)...)...]
    occupations = Float64[vcat((block.occupations for block in blocks)...)...]
    labels = String[vcat((block.labels for block in blocks)...)...]
    return source_owners, occupations, [count(==(owner), source_owners) for owner in 1:owner_count], labels
end
function finalize_residual_gaussian_transform(T_G0, T_A0, X, S_AA, tau_merge_abs, tau_merge_rel, identity_atol)
    C = X * T_A0
    D = T_G0 + C
    S_merge = _rg_sym(transpose(D) * D + transpose(T_A0) * S_AA * T_A0 - transpose(C) * C)
    merge_values = eigvals(Symmetric(S_merge))
    tau_merge = check_residual_gaussian_metric(
        merge_values, tau_merge_abs, tau_merge_rel, "residual-Gaussian final merge metric")
    minimum(merge_values) > tau_merge || throw(ArgumentError("residual-Gaussian final merge metric is near singular"))
    transform = Matrix{Float64}(inv(sqrt(Symmetric(S_merge))))
    T_A, T_G = Matrix{Float64}(T_A0 * transform), Matrix{Float64}(T_G0 * transform)
    canonicalize_residual_signs!(T_A, T_G)
    S_RR = _rg_sym(residual_gaussian_overlap(T_G, T_A, X, S_AA))
    identity_error, identity_scale = maximum(abs, S_RR - I), maximum(abs, S_RR)
    identity_error <= Float64(identity_atol) * (1.0 + max(1.0, identity_scale)) || throw(ArgumentError("residual-Gaussian R' S R validation failed"))
    return T_G, T_A
end
function protected_original_gram_clean(S_AA, indices, nA, atol, rtol)
    isempty(indices) && return (; Z = zeros(Float64, nA, 0), values = Float64[], keep = Int[])
    values, vectors = eigen(Symmetric(_rg_sym(S_AA[indices, indices])))
    rank_tol = max(Float64(atol), Float64(rtol) * maximum(values))
    keep = findall(>(rank_tol), values)
    isempty(keep) && throw(ArgumentError("protected-original candidate Gram cleanup removed all columns"))
    Z = zeros(Float64, nA, length(keep))
    Z[indices, :] .= vectors[:, keep] * Diagonal(1.0 ./ sqrt.(values[keep]))
    return (; Z, values = Float64[values...], keep)
end
function protected_original_complement(S_AA, source, fixed, atol, rtol;
    allow_empty::Bool = false)
    size(source, 2) == 0 && return (; Z = zeros(Float64, size(S_AA, 1), 0))
    Q0 = source - fixed * (transpose(fixed) * S_AA * source)
    values, vectors = eigen(Symmetric(_rg_sym(transpose(Q0) * S_AA * Q0)))
    rank_tol = max(Float64(atol), Float64(rtol) * maximum(values))
    keep = findall(>(rank_tol), values)
    isempty(keep) && !allow_empty &&
        throw(ArgumentError("protected-original complement Gram cleanup removed all columns"))
    Z = isempty(keep) ? zeros(Float64, size(S_AA, 1), 0) :
        Matrix{Float64}(Q0 * vectors[:, keep] * Diagonal(1.0 ./ sqrt.(values[keep])))
    return (; Z)
end
function protected_occupied_union(S_AA, occupied_blocks; overlap_atol::Real = 1.0e-10,
    overlap_rtol::Real = 1.0e-10)
    blocks = Matrix{Float64}[Matrix{Float64}(block) for block in occupied_blocks]
    isempty(blocks) && return nothing
    nA = size(S_AA, 1)
    all(block -> size(block, 1) == nA && size(block, 2) > 0, blocks) ||
        throw(DimensionMismatch("protected occupied blocks have incompatible dimensions"))
    tolerance = max(Float64(overlap_atol),
        Float64(overlap_rtol) * max(opnorm(Matrix{Float64}(S_AA), Inf), 1.0))
    maximum(norm(transpose(block) * S_AA * block - I, Inf) for block in blocks) <= tolerance ||
        throw(ArgumentError("protected occupied packet block is not S_AA-orthonormal"))
    all_columns = hcat(blocks...)
    gram = _rg_sym(transpose(all_columns) * S_AA * all_columns)
    values, vectors = eigen(Symmetric(gram))
    check_residual_gaussian_metric(values, overlap_atol, overlap_rtol,
        "protected occupied union Gram")
    rank_tol = max(Float64(overlap_atol),
        Float64(overlap_rtol) * max(maximum(values), 1.0))
    keep = findall(>(rank_tol), values)
    isempty(keep) && throw(ArgumentError("protected occupied union has no retained rank"))
    basis = Matrix{Float64}(all_columns * vectors[:, keep] *
        Diagonal(1.0 ./ sqrt.(values[keep])))
    recovery_singular_values = [Float64[svdvals(transpose(basis) * S_AA * block)...]
        for block in blocks]
    recovery_losses = [maximum(abs.(1.0 .- singulars))
        for singulars in recovery_singular_values]
    maximum(recovery_losses) <= tolerance ||
        throw(ArgumentError("protected occupied packet recovery failed"))
    return (; basis, gram_eigenvalues = Float64[values...], retained_rank = length(keep),
        recovery_singular_values, recovery_losses)
end
protected_original_projection_block(X, S_AA, T_G, T_A, Z) = begin
    XZ = X * Z
    vcat(XZ, transpose(T_G) * XZ + transpose(T_A) * (S_AA * Z))
end
function protected_original_fake_rdm_operator(S_AA, Z)
    W = S_AA * Z
    return _rg_sym(transpose(W) * (W ./ reshape(diag(S_AA), :, 1)))
end
function protected_original_m_errors(T_G, T_A, X, S_AA)
    GR = T_G + X * T_A
    RR = residual_gaussian_overlap(T_G, T_A, X, S_AA)
    return (; g_r_max = maximum(abs, GR), r_r_max = maximum(abs, RR - I))
end
function protected_original_q_sample_error(qrobj, nrows, start_column)
    start_column > nrows && return (; count = 0, max = 0.0, fro = 0.0)
    sample = sort(unique(vcat(collect(start_column:min(nrows, start_column + 9)),
        collect(max(start_column, nrows - 9):nrows))))
    E = zeros(Float64, nrows, length(sample))
    for (j, column) in pairs(sample)
        E[column, j] = 1.0
    end
    Q = Matrix(qrobj.Q * E)
    err = transpose(Q) * Q - I
    return (; count = length(sample), max = maximum(abs, err), fro = norm(err))
end
function protected_original_geometry_diagnostics(X, S_AA, T_G, T_A, Z_protected, Z, B)
    nZ, nM = size(Z, 2), size(B, 1)
    bsv = svdvals(B)
    zerr = transpose(Z) * S_AA * Z - I
    qrb = qr(B)
    qtb = Matrix(adjoint(qrb.Q) * B)
    qtail = qtb[(nZ + 1):end, :]
    qsample = protected_original_q_sample_error(qrb, nM, nZ + 1)
    merr = protected_original_m_errors(T_G, T_A, X, S_AA)
    nP = size(Z_protected, 2)
    protected_block = transpose(Z_protected) * S_AA * Z[:, 1:nP]
    protected_cross = nP == nZ ? zeros(Float64, nP, 0) :
        transpose(Z_protected) * S_AA * Z[:, (nP + 1):end]
    protected_svals = svdvals(protected_block)
    return (; b_singular_values = bsv, b_min = minimum(bsv), b_median = _rg_median(bsv),
        b_max = maximum(bsv), b_lt_0p999 = count(<(0.999), bsv),
        b_lt_0p99 = count(<(0.99), bsv), b_lt_0p98 = count(<(0.98), bsv),
        b_lt_0p95 = count(<(0.95), bsv), b_lt_0p9 = count(<(0.9), bsv),
        z_identity_max = maximum(abs, zerr), z_identity_fro = norm(zerr),
        z_m_qperp_max = maximum(abs, qtail), z_m_qperp_fro = norm(qtail),
        qperp_identity_sample_count = qsample.count,
        qperp_identity_sample_max = qsample.max,
        qperp_identity_sample_fro = qsample.fro,
        f_s_f_identity_block_max = maximum((maximum(abs, zerr), maximum(abs, qtail),
            qsample.max, merr.g_r_max, merr.r_r_max)),
        protected_span_min_sv = minimum(protected_svals),
        protected_span_max_sv = maximum(protected_svals),
        protected_identity_max = maximum(abs, protected_block - I),
        protected_cross_max = isempty(protected_cross) ? 0.0 : maximum(abs, protected_cross),
        m_g_r_max = merr.g_r_max, m_r_r_max = merr.r_r_max)
end
function protected_original_direction_summary(candidate_labels, candidate_owner_indices, A, values)
    rows = NamedTuple[]
    for column in axes(A, 2)
        weights = abs2.(view(A, :, column))
        index = argmax(weights)
        channel = split(replace(candidate_labels[index], r"\d+$" => ""), "_")[end]
        push!(rows, (; value = values[column], owner = candidate_owner_indices[index],
            label = candidate_labels[index], channel, coefficient_fraction =
                weights[index] / max(sum(weights), eps(Float64))))
    end
    return rows
end
function staged_protected_original_injection_geometry(base_dimension::Integer, X, S_AA,
    candidate_labels::Vector{String}, candidate_centers::Vector{NTuple{3,Float64}},
    candidate_owner_indices::Vector{Int}, residual::CartesianResidualGaussianBasis;
    occupied_blocks = Matrix{Float64}[], s_cut::Real = 0.95, occ_cut::Real = 0.003,
    candidate_overlap_atol::Real = 1.0e-12, candidate_overlap_rtol::Real = 1.0e-8,
    occupied_overlap_atol::Real = 1.0e-10, occupied_overlap_rtol::Real = 1.0e-10)
    nG, nA = Int(base_dimension), length(candidate_labels)
    size(X) == (nG, nA) || throw(DimensionMismatch("protected-original mixed overlap has wrong shape"))
    size(S_AA) == (nA, nA) || throw(DimensionMismatch("protected-original supplement overlap has wrong shape"))
    residual.base_dimension == nG && residual.candidate_count == nA ||
        throw(DimensionMismatch("protected-original compact residual dimensions do not match"))
    residual.candidate_labels == candidate_labels &&
        residual.candidate_owner_indices == candidate_owner_indices &&
        residual.candidate_centers == candidate_centers ||
        throw(ArgumentError("protected-original compact residual candidate metadata do not match"))
    protected_indices = residual.compact_source_candidate_indices
    isnothing(protected_indices) && throw(ArgumentError(
        "staged protected-original geometry requires compact residual source indices"))
    T_G, T_A = residual.T_G, residual.T_A
    Zcompact = protected_original_gram_clean(
        S_AA, protected_indices, nA, candidate_overlap_atol, candidate_overlap_rtol).Z
    occupied = protected_occupied_union(S_AA, occupied_blocks;
        overlap_atol = occupied_overlap_atol, overlap_rtol = occupied_overlap_rtol)
    Zp = if isnothing(occupied)
        Zcompact
    else
        compact_perp = protected_original_complement(S_AA, Zcompact, occupied.basis,
            candidate_overlap_atol, candidate_overlap_rtol; allow_empty = true)
        hcat(occupied.basis, compact_perp.Z)
    end
    if !isnothing(occupied)
        occupied_B = protected_original_projection_block(X, S_AA, T_G, T_A, occupied.basis)
        occupied_singulars = Float64[svdvals(occupied_B)...]
        minimum(occupied_singulars) >= Float64(s_cut) || throw(ArgumentError(
            "mandatory occupied union is insufficiently represented by compact M; minimum singular value $(minimum(occupied_singulars))"))
    else
        occupied_singulars = Float64[]
    end
    broad_indices = setdiff(collect(1:nA), protected_indices)
    E_broad = zeros(Float64, nA, length(broad_indices))
    for (column, index) in pairs(broad_indices); E_broad[index, column] = 1.0; end
    broad = protected_original_complement(
        S_AA, E_broad, Zp, candidate_overlap_atol, candidate_overlap_rtol)
    B_W = protected_original_projection_block(X, S_AA, T_G, T_A, broad.Z)
    fake_W = protected_original_fake_rdm_operator(S_AA, broad.Z)
    rep_values, rep_vectors = eigen(Symmetric(_rg_sym(transpose(B_W) * B_W)))
    rep_singulars = sqrt.(max.(rep_values, 0.0))
    keep_rep = sort(findall(>=(Float64(s_cut)), rep_singulars);
        by = index -> (-rep_singulars[index], index))
    isempty(keep_rep) && throw(ArgumentError("protected-original representability filter retained no columns"))
    Vrep = Matrix{Float64}(rep_vectors[:, keep_rep])
    Zrep = broad.Z * Vrep
    fake_rep = _rg_sym(transpose(Vrep) * fake_W * Vrep)
    fake_values, fake_vectors = eigen(Symmetric(fake_rep))
    fake_values = max.(fake_values, 0.0)
    keep_fake = sort(findall(>=(Float64(occ_cut)), fake_values);
        by = index -> (-fake_values[index], index))
    isempty(keep_fake) && throw(ArgumentError("protected-original fake-RDM filter retained no columns"))
    Zb = Zrep * Matrix{Float64}(fake_vectors[:, keep_fake])
    Z = hcat(Zp, Zb)
    B = protected_original_projection_block(X, S_AA, T_G, T_A, Z)
    diagnostics = protected_original_geometry_diagnostics(X, S_AA, T_G, T_A, Zp, Z, B)
    dropped_fake = setdiff(eachindex(fake_values), keep_fake)
    dropped_Z = Zrep * Matrix{Float64}(fake_vectors[:, dropped_fake])
    return merge(diagnostics, (;
        protected_original_count = size(Zp, 2),
        broad_gram_kept_count = size(broad.Z, 2),
        representability_kept_count = length(keep_rep),
        fake_rdm_kept_count = length(keep_fake),
        z_dimension = size(Z, 2),
        fake_rdm_trace_retained = sum(fake_values[keep_fake]; init = 0.0),
        fake_rdm_trace_dropped = sum(diag(fake_W)) - sum(fake_values[keep_fake]; init = 0.0),
        representability_singular_values = rep_singulars,
        dropped_representability_singular_values = rep_singulars[setdiff(eachindex(rep_singulars), keep_rep)],
        retained_fake_rdm_occupations = fake_values[keep_fake],
        dropped_fake_rdm_occupations = fake_values[dropped_fake],
        protected_original_source_indices = protected_indices,
        T_G, T_A,
        Z_protected = Zp,
        Z_broad = Zb,
        Z, B,
        additive_reference = isnothing(occupied) ? nothing : (;
            union_gram_eigenvalues = occupied.gram_eigenvalues,
            union_rank = occupied.retained_rank,
            packet_recovery_Z_singular_values = occupied.recovery_singular_values,
            packet_recovery_Z_losses = occupied.recovery_losses,
            occupied_representability_singular_values = occupied_singulars),
        dropped_fake_direction_summary = protected_original_direction_summary(
            candidate_labels, candidate_owner_indices, dropped_Z, fake_values[dropped_fake])))
end
function build_injected_residual_gaussian_basis(base_dimension, X, S_AA, labels, centers, owners, cutoff, injection_cutoff, candidate_overlap_atol, candidate_overlap_rtol, injected_overlap_atol, injected_overlap_rtol, tau_neg_abs, tau_neg_rel, tau_merge_abs, tau_merge_rel, orthogonality_atol, identity_atol, candidate_keep)
    injection_cutoff >= cutoff || throw(ArgumentError("residual_injection_cutoff must be at least residual_occupation_cutoff"))
    nG, nA = Int(base_dimension), length(labels)
    ctol = (; atol = Float64(candidate_overlap_atol), rtol = Float64(candidate_overlap_rtol))
    principal = filter(!isnothing, [injection_principal_block(X, S_AA, owners,
        owner, nA, ctol, tau_neg_abs, tau_neg_rel; candidate_keep) for owner in unique(owners)])
    injected = Matrix{Float64}[]
    for block in principal, index in findall(<=(injection_cutoff), block.occupations)
        push!(injected, block.modes[:, index:index])
    end
    fixed = injected_fixed_sector(X, S_AA, injected, nG, nA, injected_overlap_atol, injected_overlap_rtol)
    B, Y = fixed.injected_G, fixed.injected_A
    Qp = injection_complement(B, nG)
    YSY = transpose(Y) * S_AA * Y
    BQp = transpose(B) * Qp
    QpQp = transpose(Qp) * Qp
    y_error = isempty(YSY) ? 0.0 : maximum(abs, YSY - I)
    cross_error = isempty(BQp) ? 0.0 : maximum(abs, BQp)
    qperp_error = maximum(abs, QpQp - I)
    identity_error = max(y_error, cross_error, qperp_error)
    identity_scale = max(isempty(YSY) ? 0.0 : maximum(abs, YSY),
        isempty(BQp) ? 0.0 : maximum(abs, BQp), maximum(abs, QpQp))
    identity_error <= Float64(identity_atol) * (1.0 + max(1.0, identity_scale)) ||
        throw(ArgumentError("residual-Gaussian F' S F validation failed"))
    blocks = filter(!isnothing, [injected_owner_residual_block(block, fixed, X, S_AA, nA,
        cutoff, injection_cutoff, tau_neg_abs, tau_neg_rel) for block in principal])
    isempty(blocks) && throw(ArgumentError("residual-Gaussian candidate metric has no retained directions"))
    T_G0, T_A0 = hcat((b.T_G for b in blocks)...), hcat((b.T_A for b in blocks)...)
    T_G, T_A = finalize_residual_gaussian_transform(
        T_G0, T_A0, X, S_AA, tau_merge_abs, tau_merge_rel, identity_atol)
    FR = vcat(transpose(Y) * (transpose(X) * T_G + S_AA * T_A),
        transpose(Qp) * (T_G + X * T_A))
    norm(FR, Inf) <= orthogonality_atol ||
        throw(ArgumentError("residual-Gaussian F' S R validation failed"))
    source_owners, occupations, owner_counts, residual_labels =
        residual_gaussian_block_metadata(blocks, maximum(owners))
    return CartesianResidualGaussianBasis(nG, length(labels), size(T_A, 2), labels, owners,
        centers, nothing, source_owners, occupations, owner_counts, residual_labels, T_G, T_A,
        fixed.injected_G, fixed.injected_A, cutoff, injection_cutoff,
        Float64(tau_neg_abs), Float64(tau_neg_rel), Float64(tau_merge_abs), Float64(tau_merge_rel),
        :owner_local_residual_occupation, :injected_fixed_sector_owner_local_residual_final_merge_lowdin,
        :largest_T_A_entry_positive)
end
function build_residual_gaussian_basis(base_dimension::Integer, X, S_AA,
    labels::Vector{String}, centers::Vector{NTuple{3,Float64}}, owners::Vector{Int}; kwargs...)
    return _build_residual_gaussian_basis(_matrix_residual_finalize,
        base_dimension, X, S_AA, labels, centers, owners; kwargs...)
end
function _matrix_residual_finalize(G, A, X, S, abs_tol, rel_tol, identity_tol, cross_tol)
    G, A = finalize_residual_gaussian_transform(G, A, X, S, abs_tol, rel_tol, identity_tol)
    norm(G + X * A, Inf) <= cross_tol ||
        throw(ArgumentError("residual-Gaussian G' S R validation failed"))
    return G, A
end
function _build_residual_gaussian_basis(finalizer, base_dimension::Integer, X, S_AA,
    candidate_labels::Vector{String}, candidate_centers::Vector{NTuple{3,Float64}},
    candidate_owner_indices::Vector{Int}; residual_occupation_cutoff::Real = 1.0e-8,
    residual_injection_cutoff::Real = 0.0, candidate_overlap_atol::Real = 1.0e-12,
    candidate_overlap_rtol::Real = 1.0e-8, injected_overlap_atol::Real = 1.0e-12,
    injected_overlap_rtol::Real = 1.0e-10,
    tau_neg_abs::Real = 1.0e-12, tau_neg_rel::Real = 1.0e-12,
    tau_merge_abs::Real = 1.0e-12, tau_merge_rel::Real = 1.0e-12,
    orthogonality_atol::Real = 1.0e-10, identity_atol::Real = 5.0e-8,
    residual_compactness = nothing)
    candidate_count = length(candidate_labels)
    length(candidate_centers) == candidate_count &&
        length(candidate_owner_indices) == candidate_count ||
        throw(DimensionMismatch("residual-Gaussian candidate metadata count mismatch"))
    size(X) == (Int(base_dimension), candidate_count) ||
        throw(DimensionMismatch("residual-Gaussian mixed overlap has wrong shape"))
    size(S_AA) == (candidate_count, candidate_count) ||
        throw(DimensionMismatch("residual-Gaussian supplement overlap has wrong shape"))
    cutoff = Float64(residual_occupation_cutoff)
    injection_cutoff = Float64(residual_injection_cutoff)
    selector = residual_gaussian_compactness_selector(residual_compactness)
    selector in (:owner_local_residual_occupation, :ordered_compact_first_mgs) ||
        throw(ArgumentError("unknown residual-Gaussian selector $(selector)"))
    candidate_keep = residual_gaussian_compactness_keep_mask(
        residual_compactness, candidate_count, candidate_centers, candidate_owner_indices)
    injection_cutoff > 0 && selector == :ordered_compact_first_mgs &&
        throw(ArgumentError("ordered compact-first residual selection does not support residual injection"))
    injection_cutoff > 0 && return build_injected_residual_gaussian_basis(
        base_dimension, X, S_AA, candidate_labels, candidate_centers,
        candidate_owner_indices, cutoff, injection_cutoff, candidate_overlap_atol,
        candidate_overlap_rtol, injected_overlap_atol, injected_overlap_rtol,
        tau_neg_abs, tau_neg_rel, tau_merge_abs, tau_merge_rel,
        orthogonality_atol, identity_atol, candidate_keep)
    owner_blocks, selection_rule, orientation = if selector == :ordered_compact_first_mgs
        order_values = residual_gaussian_order_values(
            residual_compactness, candidate_count, candidate_centers, candidate_owner_indices)
        blocks = filter(!isnothing, [owner_ordered_mgs_residual_gaussian_block(
            X, S_AA, candidate_owner_indices, owner, candidate_count, cutoff,
            tau_neg_abs, tau_neg_rel, order_values; candidate_keep)
            for owner in unique(candidate_owner_indices)])
        blocks, :owner_local_ordered_compact_first_mgs,
            :owner_local_ordered_mgs_final_merge_inverse_sqrt
    else
        blocks = filter(!isnothing, [owner_residual_gaussian_block(
            X, S_AA, candidate_owner_indices, owner, candidate_count, cutoff,
            tau_neg_abs, tau_neg_rel; candidate_keep)
            for owner in unique(candidate_owner_indices)])
        blocks, :owner_local_residual_occupation,
            :owner_local_residual_occupation_final_merge_lowdin
    end
    isempty(owner_blocks) &&
        throw(ArgumentError("residual-Gaussian candidate metric has no retained directions"))
    without = setdiff(candidate_owner_indices[candidate_keep], getproperty.(owner_blocks, :owner))
    isempty(without) || @warn "With the cutoff $cutoff no added Gaussian is left at nucleus $(join(without, ", ")). The gausslets alone describe the electrons there"
    T_A0 = hcat((block.T_A for block in owner_blocks)...)
    T_G0 = Matrix{Float64}(-X * T_A0)
    T_G, T_A = finalizer(T_G0, T_A0, X, S_AA,
        tau_merge_abs, tau_merge_rel, identity_atol, orthogonality_atol)
    residual_source_owner_indices, residual_occupations, owner_counts, residual_labels =
        residual_gaussian_block_metadata(owner_blocks, maximum(candidate_owner_indices))
    compact_sources = selection_rule == :owner_local_ordered_compact_first_mgs ?
        sort(unique(vcat((block.source_indices for block in owner_blocks)...))) : nothing
    return CartesianResidualGaussianBasis(
        Int(base_dimension), candidate_count, size(T_A, 2), candidate_labels,
        candidate_owner_indices, candidate_centers, compact_sources, residual_source_owner_indices,
        residual_occupations, owner_counts, residual_labels, T_G, T_A,
        nothing, nothing, cutoff, 0.0, Float64(tau_neg_abs),
        Float64(tau_neg_rel), Float64(tau_merge_abs), Float64(tau_merge_rel),
        selection_rule, orientation, :largest_T_A_entry_positive)
end
