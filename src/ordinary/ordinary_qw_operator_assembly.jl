# The result of `build()`, and a table of the times of its steps. The settings for other timings stay as they were.
function _qwrg_with_times(build, label)
    settings = TimeG._TIMING_CONFIG[]
    state = TimeG._timing_state()
    measured = isempty(state.stack) ? state.roots : last(state.stack).children
    try
        TimeG._TIMING_CONFIG[] = TimeG.TimingConfig(true, false, 0.0, 0.0)
        result = @timeg label build()
        timing_report(stdout, TimeG.TimingReport([last(measured)]))
        return result
    finally
        TimeG._TIMING_CONFIG[] = settings
    end
end

"""
    ordinary_cartesian_vee_expectation(operators::OrdinaryCartesianOperators3D, orbital; overlap_tol = 1.0e-8)

Return the Coulomb repulsion of two electrons with opposite spins in the same orbital, `sum(p .* (V * p))` with
`p = orbital .^ 2 / norm(orbital)^2`. The basis must be orthonormal to within `overlap_tol`.
"""
function ordinary_cartesian_vee_expectation(operators::OrdinaryCartesianOperators3D, orbital::AbstractVector; overlap_tol::Real = 1.0e-8)
    length(orbital) == length(operators.orbital_data) ||
        throw(ArgumentError("orbital length must match the Qiu-White ordinary Cartesian orbital dimension"))
    overlap_error = norm(operators.overlap - I, Inf)
    overlap_error <= overlap_tol || throw(ArgumentError("the basis must be orthonormal, but the error of its overlap is $overlap_error"))
    density = Float64[abs2(coefficient) for coefficient in orbital]
    electrons = sum(density)
    electrons > 0.0 || throw(ArgumentError("orbital must have nonzero norm"))
    density ./= electrons
    return Float64(dot(density, operators.interaction_matrix * density))
end

"""
    ordinary_cartesian_1s2_check(operators::OrdinaryCartesianOperators3D; overlap_tol = 1.0e-8)

Return the lowest orbital of one electron, its energy, and the Coulomb repulsion of two electrons in it. For one nucleus of
charge Z the exact values are -Z^2/2 and 5Z/8 hartree, so this is a quick test of a basis.
"""
function ordinary_cartesian_1s2_check(operators::OrdinaryCartesianOperators3D; overlap_tol::Real = 1.0e-8)
    energies, orbitals = eigen(Hermitian(operators.one_body_hamiltonian))
    orbital = orbitals[:, 1]
    return (; orbital_energy = energies[1], orbital, vee_expectation = ordinary_cartesian_vee_expectation(operators, orbital; overlap_tol),
        overlap_error = norm(operators.overlap - I, Inf))
end

# V between the gausslets and the added functions, and among these. In V an added function counts as a Gaussian with its center and its widths.
function _qwrg_mwg_interaction_components(bundle, expansion::CoulombGaussianExpansion, centers::AbstractMatrix{<:Real}, widths::AbstractMatrix{<:Real})
    pairs = CartesianResidualGaussians._mwg_axis_pairs((; bundle_x = bundle, bundle_y = bundle, bundle_z = bundle), expansion, centers, widths)
    gausslet_residual = zeros(length(bundle.pgdg_intermediate.centers)^3, size(centers, 1))
    scratch = zeros(size(gausslet_residual, 1))
    for (r, column) in enumerate(eachcol(gausslet_residual)), (term, coefficient) in enumerate(expansion.coefficients)
        _qwrg_fill_product_column!(scratch, view(pairs.ga[1][term], :, r), view(pairs.ga[2][term], :, r), view(pairs.ga[3][term], :, r))
        column .+= coefficient .* scratch
    end
    return (; gausslet_residual, residual_residual = CartesianResidualGaussians._mwg_residual_residual(pairs, expansion.coefficients))
end

# The sum of c_k t_k ⊗ t_k ⊗ t_k with the symmetric matrices t_k = terms[k, :, :].
function _qwrg_sum_of_products(coefficients, terms::AbstractArray{Float64,3})
    length(coefficients) == size(terms, 1) > 0 || throw(ArgumentError(
        "the sum of Gaussians for 1/r has $(length(coefficients)) coefficients and $(size(terms, 1)) exponents"))
    n = size(terms, 2)
    states = _cartesian_product_states((n, n, n))
    matrix = zeros(length(states), length(states))
    for (j, (jx, jy, jz)) in pairs(states), i in j:length(states)
        ix, iy, iz = states[i]
        value = 0.0
        @inbounds for k in eachindex(coefficients)
            value += coefficients[k] * terms[k, ix, jx] * terms[k, iy, jy] * terms[k, iz, jz]
        end
        matrix[i, j] = matrix[j, i] = value
    end
    return matrix
end

# Alg QW-RG step 6: h in the final basis, whose first functions are the gausslets. The others are the columns G (their gausslets) and A (their Gaussians).
function _qwrg_final_one_body(row, blocks, expansion, Z::Float64, G, A)
    S, T = row.overlap, row.kinetic
    h = kron(T, S, S) + kron(S, T, S) + kron(S, S, T)
    h .+= _qwrg_sum_of_products(-Z .* expansion.coefficients, row.gaussian_factor_terms)
    h_gg = 0.5 .* (h .+ transpose(h))
    h_ga, h_aa = (block.kinetic .+ Z .* block.nuclear for block in (blocks.ga, blocks.aa))
    h_gr = h_gg * G + h_ga * A
    h_rr = transpose(G) * h_gr + transpose(A) * (transpose(h_ga) * G + h_aa * A)
    h = [h_gg h_gr; transpose(h_gr) h_rr]
    return 0.5 .* (h .+ transpose(h))
end

# Alg QW-RG step 8b: the centers of the added functions, and the widths along x, y and z of the Gaussians with the same mean square distances from them.
# For :ggt_nearest no widths are needed.
function _qwrg_centers_and_widths(row, blocks, overlap, coefficients, treatment::Symbol)
    norms = [dot(c, overlap * c) for c in eachcol(coefficients)]
    along(axis, matrix) = kron(ntuple(a -> a == axis ? matrix : row.overlap, 3)...)
    function mean(axis, gg, ga, aa)
        operator = [along(axis, gg) ga; transpose(ga) aa]
        return [dot(c, operator * c) for c in eachcol(coefficients)] ./ norms
    end
    centers = reduce(hcat, [mean(a, row.position, blocks.ga.position[a], blocks.aa.position[a]) for a in 1:3])
    treatment === :ggt_nearest && return centers, fill(NaN, size(centers))
    variances = reduce(hcat, [mean(a, row.x2, blocks.ga.x2[a], blocks.aa.x2[a]) for a in 1:3]) .- centers .^ 2
    all(>(1.0e-12), variances) || throw(ArgumentError("an added function has no width along an axis: its variances are $(extrema(variances))"))
    return centers, sqrt.(2.0 .* variances)
end

# The gausslet next to each added function. Around a center between the sites several are equally near. Then it is the first one, so that rounding does not choose.
function _qwrg_nearest_gausslets(lattice, centers)
    return map(eachrow(centers)) do c
        distances = [(g.x - c[1])^2 + (g.y - c[2])^2 + (g.z - c[3])^2 for g in lattice]
        findfirst(<=(minimum(distances) + 1.0e-8), distances)
    end
end

# Alg QW-RG steps 7 and 8: V in the final basis. :ggt_nearest gives an added function the V of the gausslet next to it.
function _qwrg_interaction_matrix(bundle, expansion, lattice, centers, widths, treatment::Symbol)
    V = _qwrg_sum_of_products(expansion.coefficients, bundle.pgdg_intermediate.pair_factor_terms)
    if treatment === :ggt_nearest
        rows = [eachindex(lattice); _qwrg_nearest_gausslets(lattice, centers)]
        return V[rows, rows]
    end
    (; gausslet_residual, residual_residual) = _qwrg_mwg_interaction_components(bundle, expansion, centers, widths)
    return [V gausslet_residual; transpose(gausslet_residual) residual_residual]
end

"""
    ordinary_cartesian_qiu_white_operators(
        basis::MappedUniformBasis,
        gaussian_data;
        expansion = coulomb_gaussian_expansion(),
        Z = 2.0,
        interaction_treatment = :mwg,
        gausslet_backend = :auto,
        residual_keep_policy = :near_null_only,
        timing = false,
    )

The Hamiltonian of one atom at the origin, by [the method of Qiu and White](../algorithms/qiu_white_residual_gaussian_route.md). The basis holds all products of the functions of
`basis` along x, y and z, and what the Gaussians of `gaussian_data` add to them. `gaussian_data` comes from [`legacy_s_gaussian_data`](@ref) or
[`legacy_atomic_gaussian_supplement`](@ref), up to `lmax = 6`. The result has the fields `one_body_hamiltonian` for the nuclear charge `Z` and `interaction_matrix`.

The full lattice is large: with 15 functions along each axis it has 3,375. [`cartesian_residual_gto_mwg_system`](@ref) needs far fewer and also takes molecules.

- `interaction_treatment`: how V treats an added function. `:mwg` takes a Gaussian with the same center and with its own width along each of x, y and z.
  For an atom at the center of its lattice the functions that come from p shells stay px, py and pz.
  `:ggt_nearest` takes the V of the nearest gausslet.
- `gausslet_backend`: `:auto`, or `:numerical_reference`, which does two steps in another order. Both take a plain Gaussian for each stretched one of the gausslets, and the energies agree to
  rounding. The sign of an added function can differ, so orbitals of one run do not fit the other.
- `residual_keep_policy`: only `:near_null_only`, which leaves out a combination of the Gaussians if the overlap matrix of what they add to the lattice has an eigenvalue of 1e-7 or less for it.
- `timing = true` prints a table of the times of all steps at the end.
"""
function ordinary_cartesian_qiu_white_operators(
    basis::MappedUniformBasis,
    gaussian_data::LegacyAtomicGaussianSupplement;
    expansion::CoulombGaussianExpansion = coulomb_gaussian_expansion(),
    Z::Real = 2.0,
    interaction_treatment::Symbol = :mwg,
    gausslet_backend::Symbol = :auto,
    residual_keep_policy::Symbol = :near_null_only,
    timing::Bool = false,
)
    backend = _resolve_mapped_ordinary_gausslet_backend(gausslet_backend)
    backend in (:numerical_reference, :pgdg_localized_experimental) || throw(
        ArgumentError("ordinary_cartesian_qiu_white_operators requires gausslet_backend = :auto, " *
            ":numerical_reference or :pgdg_localized_experimental, got :$gausslet_backend"),
    )
    interaction_treatment in (:ggt_nearest, :mwg) || throw(
        ArgumentError("Qiu-White interaction_treatment must be :ggt_nearest or :mwg"),
    )
    residual_keep_policy === :near_null_only ||
        throw(ArgumentError("residual_keep_policy can only be :near_null_only, got :$residual_keep_policy"))

    function build()
        bundle = @timeg "qwrg.atomic_shell.shared_bundle" _mapped_ordinary_gausslet_1d_bundle(basis; exponents = expansion.exponents, center = 0.0, backend)
        blocks = @timeg "qwrg.atomic_shell.raw_blocks" _qwrg_atomic_blocks(bundle, _atomic_cartesian_shell_supplement_3d(gaussian_data), expansion)
        row = bundle.pgdg_intermediate
        lattice = _mapped_cartesian_orbitals(row.centers)
        n = length(lattice)
        (; raw_overlap, raw_to_final, final_overlap) = @timeg "qwrg.atomic_shell.residual_space" _qwrg_residual_space(
            kron(row.overlap, row.overlap, row.overlap), blocks.ga.overlap, blocks.aa.overlap)
        added = raw_to_final[:, (n + 1):end]
        timing && println("QW-RG basis counts  gausslet_count=", n, "  residual_count=", size(added, 2), "  total_basis_dim=", n + size(added, 2))
        h = @timeg "qwrg.atomic_shell.one_body" _qwrg_final_one_body(row, blocks, expansion, Float64(Z), added[1:n, :], added[(n + 1):end, :])
        centers, widths = @timeg "qwrg.atomic_shell.centers" _qwrg_centers_and_widths(row, blocks, raw_overlap, added, interaction_treatment)
        V = @timeg "qwrg.atomic_shell.interaction" _qwrg_interaction_matrix(bundle, expansion, lattice, centers, widths, interaction_treatment)
        functions = [OrdinaryCartesianOrbital3D(g.index, :gausslet, "g($(g.ix),$(g.iy),$(g.iz))", g.x, g.y, g.z, NaN, NaN, NaN) for g in lattice]
        append!(functions, [OrdinaryCartesianOrbital3D(n + r, :residual_gaussian, "rg$r", centers[r, :]..., widths[r, :]...) for r in axes(centers, 1)])
        return OrdinaryCartesianOperators3D(basis, gaussian_data, backend, interaction_treatment, expansion, final_overlap, h,
            0.5 .* (V .+ transpose(V)), functions, n, size(added, 2), raw_to_final, centers, widths)
    end
    return timing ? _qwrg_with_times(build, "qwrg.atomic_shell.total") : @timeg "qwrg.atomic_shell.total" build()
end
