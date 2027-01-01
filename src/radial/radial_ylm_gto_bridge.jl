"""
    RadialYlmSolidHarmonicGTOFit

Radial orbitals as sums of Gaussians, made by [`fit_radial_ylm_to_solid_harmonic_gto`](@ref):
`u(r) = r R(r) ≈ Σ_k C_k r^(l+1) exp(−ζ_k r²)`, with the `ζ_k` in `exponents` and a column of `coefficients` for each orbital. `diagnostics`
has the errors of the fit.
"""
struct RadialYlmSolidHarmonicGTOFit
    radial_convention::Symbol
    l::Int
    m::Int
    exponents::Vector{Float64}
    coefficients::Matrix{Float64}
    diagnostics::NamedTuple
end

coefficients(fit::RadialYlmSolidHarmonicGTOFit) = fit.coefficients

"""
    RadialYlmCartesianGTOAdapter

A `RadialYlmSolidHarmonicGTOFit` in Cartesian Gaussians, made by [`radial_ylm_fit_cartesian_gto_adapter`](@ref). `supplement` has
the Gaussians, and a column of `coefficient_map` makes each orbital from them.
"""
struct RadialYlmCartesianGTOAdapter
    supplement::CartesianGaussianShellSupplementRepresentation3D
    coefficient_map::Matrix{Float64}
    source_fit::RadialYlmSolidHarmonicGTOFit
    diagnostics::NamedTuple
end

"""
    RadialYlmCartesianProjectionResult

The result of [`project_radial_ylm_gto_adapter_to_cartesian`](@ref): the orbitals in the Cartesian basis (`cartesian_coefficients`), and in
`diagnostics` how much of each the basis holds.
"""
struct RadialYlmCartesianProjectionResult
    cartesian_coefficients::Matrix{Float64}
    gto_overlap::Matrix{Float64}
    projected_overlap::Matrix{Float64}
    diagnostics::NamedTuple
end

function _radial_ylm_validate_exponents(exponents::AbstractVector{<:Real})
    values = collect(Float64, exponents)
    isempty(values) && throw(ArgumentError("radial/Ylm GTO fitting requires at least one exponent"))
    all(isfinite, values) || throw(ArgumentError("radial/Ylm GTO exponents must be finite"))
    all(>(0.0), values) || throw(ArgumentError("radial/Ylm GTO exponents must be positive"))
    return values
end

function _radial_ylm_validate_grid(points::Vector{Float64}, weights::Vector{Float64})
    length(points) == length(weights) ||
        throw(ArgumentError("radial/Ylm GTO fitting requires matching point and weight counts"))
    isempty(points) && throw(ArgumentError("radial/Ylm GTO fitting requires a nonempty radial grid"))
    for (values, name) in ((points, "points"), (weights, "weights"))
        all(isfinite, values) || throw(ArgumentError("radial/Ylm GTO quadrature $name must be finite"))
        all(>=(0.0), values) || throw(ArgumentError("radial/Ylm GTO quadrature $name must be nonnegative"))
    end
    any(>(0.0), weights) || throw(ArgumentError("radial/Ylm GTO fitting requires at least one positive quadrature weight"))
end

# r^l times a harmonic of `real_spherical_harmonic` as a polynomial in x, y and z.
function _radial_ylm_real_solid_harmonic_terms(channel::YlmChannel)
    channel.l > 2 && throw(ArgumentError("radial/Ylm Cartesian GTO adapter currently supports l = 0, 1, 2; got l = $(channel.l)"))
    term(powers, coefficient) = (; powers, coefficient)
    s, p = inv(sqrt(4.0 * pi)), sqrt(3.0 / (4.0 * pi))
    d, d0, d2 = sqrt(15.0 / (4.0 * pi)), sqrt(5.0 / (16.0 * pi)), sqrt(15.0 / (16.0 * pi))
    polynomials = Dict(
        (0, 0) => [term((0, 0, 0), s)],
        (1, -1) => [term((0, 1, 0), -p)],
        (1, 0) => [term((0, 0, 1), p)],
        (1, 1) => [term((1, 0, 0), -p)],
        (2, -2) => [term((1, 1, 0), d)],
        (2, -1) => [term((0, 1, 1), -d)],
        (2, 0) => [term((2, 0, 0), -d0), term((0, 2, 0), -d0), term((0, 0, 2), 2.0 * d0)],
        (2, 1) => [term((1, 0, 1), -d)],
        (2, 2) => [term((2, 0, 0), d2), term((0, 2, 0), -d2)],
    )
    return polynomials[(channel.l, channel.m)]
end

_radial_ylm_cartesian_primitive_prefactor(exponent::Float64, powers::NTuple{3,Int}) =
    prod(GaussianAnalyticIntegrals.polynomial_gaussian_shell_prefactor(exponent, power) for power in powers)

function _radial_ylm_column_matrix(values::AbstractVecOrMat{<:Real}, expected_rows::Int, label::AbstractString)
    size(values, 1) == expected_rows || throw(ArgumentError("$label row count must be $expected_rows"))
    return Matrix{Float64}(reshape(values, expected_rows, :))
end

_radial_ylm_solid_harmonic_gto_design_matrix(points::AbstractVector{<:Real}, l::Integer, exponents::AbstractVector{<:Real}) =
    Float64[r^(l + 1) * exp(-beta * r * r) for r in points, beta in exponents]

function _fit_radial_ylm_values_to_solid_harmonic_gto(
    grid::RadialQuadratureGrid,
    reduced_radial_values::AbstractVecOrMat{<:Real},
    exponents::AbstractVector{<:Real},
    radial_basis_size;
    l::Integer,
    m::Integer = 0,
    metric_svd_cutoff::Real = 1.0e-12,
    regularization::Real = 0.0,
)
    l, m, metric_svd_cutoff, regularization = Int(l), Int(m), Float64(metric_svd_cutoff), Float64(regularization)
    l >= 0 || throw(ArgumentError("radial/Ylm GTO fitting requires l >= 0"))
    abs(m) <= l || throw(ArgumentError("radial/Ylm GTO fitting requires -l <= m <= l"))
    points, weights = quadrature_points(grid), quadrature_weights(grid)
    _radial_ylm_validate_grid(points, weights)
    exponent_values = _radial_ylm_validate_exponents(exponents)
    metric_svd_cutoff >= 0.0 || throw(ArgumentError("metric_svd_cutoff must be nonnegative"))
    regularization >= 0.0 || throw(ArgumentError("regularization must be nonnegative"))
    targets = _radial_ylm_column_matrix(reduced_radial_values, length(points), "reduced_radial_values")
    all(isfinite, targets) || throw(ArgumentError("reduced_radial_values must be finite"))

    design = _radial_ylm_solid_harmonic_gto_design_matrix(points, l, exponent_values)
    metric = transpose(design) * (design .* weights)
    metric = 0.5 .* (metric .+ transpose(metric))
    rhs = transpose(design) * (targets .* weights)
    # Normalized Gaussians. Otherwise the cutoff below leaves out the narrow ones, which have a small norm.
    scales = [value > 0 ? 1 / sqrt(value) : 0.0 for value in diag(metric)]
    metric .*= scales .* scales'
    rhs .*= scales

    decomposition = svd(metric)
    singular_values = decomposition.S
    rank_cutoff = metric_svd_cutoff * maximum(singular_values)
    retained = filter(>(rank_cutoff), singular_values)
    isempty(retained) && throw(ArgumentError("Gaussian radial fit metric is numerically rank zero"))
    inverse_values = [sigma > rank_cutoff ? sigma / (sigma * sigma + regularization * regularization) : 0.0 for sigma in singular_values]
    fit_coefficients = scales .* (decomposition.Vt' * (Diagonal(inverse_values) * (decomposition.U' * rhs)))

    column_norms(values) = sqrt.(vec(sum(abs2.(values) .* weights; dims = 1)))
    residual_norms, target_norms = column_norms(targets - design * fit_coefficients), column_norms(targets)

    diagnostics = (;
        radial_convention = :reduced_u_over_r,
        cartesian_conversion_status = :deferred_solid_harmonic_to_cartesian,
        l,
        m,
        radial_basis_size,
        radial_grid_size = length(points),
        orbital_count = size(targets, 2),
        exponent_count = length(exponent_values),
        exponent_min = minimum(exponent_values),
        exponent_max = maximum(exponent_values),
        metric_singular_values = singular_values,
        metric_condition = maximum(retained) / minimum(retained),
        metric_svd_cutoff,
        metric_rank_cutoff = rank_cutoff,
        effective_rank = length(retained),
        regularization,
        residual_norms,
        relative_residual_norms = _relative_or_absolute.(residual_norms, target_norms),
        target_norms,
    )
    return RadialYlmSolidHarmonicGTOFit(:reduced_u_over_r, l, m, exponent_values, fit_coefficients, diagnostics)
end

_relative_or_absolute(error::Float64, size::Float64) = size > 0.0 ? error / size : error

"""
    fit_radial_ylm_to_solid_harmonic_gto(grid, u, exponents; l, m = 0)

Fits radial orbitals with Gaussians: `u(r) = r R(r) ≈ Σ_k C_k r^(l+1) exp(−ζ_k r²)` for the given `exponents` `ζ_k`. `u` holds the values at
`quadrature_points(grid)`, a column for each orbital. The fit makes ∫ (u − fit)² dr as small as possible. l and m say which spherical
harmonic the orbitals belong to. `coefficients(fit)` gives one column per orbital. See `fit.diagnostics` for the errors.
"""
fit_radial_ylm_to_solid_harmonic_gto(
    grid::RadialQuadratureGrid,
    reduced_radial_values::AbstractVecOrMat{<:Real},
    exponents::AbstractVector{<:Real};
    options...,
) = _fit_radial_ylm_values_to_solid_harmonic_gto(grid, reduced_radial_values, exponents, nothing; options...)

"""
    fit_radial_ylm_to_solid_harmonic_gto(basis, coefficients, exponents; l, m = 0, radial_grid = nothing)

The same for orbitals given by their coefficients in a radial basis.
"""
function fit_radial_ylm_to_solid_harmonic_gto(
    basis::RadialBasis,
    radial_coefficients::AbstractVecOrMat{<:Real},
    exponents::AbstractVector{<:Real};
    quadrature_accuracy = :high,
    radial_grid::Union{Nothing,RadialQuadratureGrid} = nothing,
    options...,
)
    grid = radial_grid === nothing ? radial_quadrature(basis; accuracy = quadrature_accuracy) : radial_grid
    values = _basis_values_matrix(basis, quadrature_points(grid)) *
        _radial_ylm_column_matrix(radial_coefficients, length(basis), "radial_coefficients")
    return _fit_radial_ylm_values_to_solid_harmonic_gto(grid, values, exponents, length(basis); options...)
end

"""
    radial_ylm_fit_cartesian_gto_adapter(fit; center = (0, 0, 0), label_prefix = "radial_ylm")

Writes fitted radial orbitals, times their spherical harmonic, in Cartesian Gaussians at `center`. It works for l = 0, 1 and 2. The
harmonics are those of [`real_spherical_harmonic`](@ref). The result has the Gaussians in `supplement` and the orbital coefficients in `coefficient_map`.
"""
function radial_ylm_fit_cartesian_gto_adapter(
    fit::RadialYlmSolidHarmonicGTOFit;
    center = (0.0, 0.0, 0.0),
    label_prefix::AbstractString = "radial_ylm",
)
    length(center) == 3 || throw(ArgumentError("radial/Ylm Cartesian adapter center must have length 3"))
    center_tuple = (Float64(center[1]), Float64(center[2]), Float64(center[3]))
    all(isfinite, center_tuple) || throw(ArgumentError("radial/Ylm Cartesian adapter center must be finite"))
    terms = _radial_ylm_real_solid_harmonic_terms(YlmChannel(fit.l, fit.m))

    orbitals = CartesianGaussianShellOrbitalRepresentation3D[]
    rows = Vector{Float64}[]
    for (exponent_index, exponent) in pairs(fit.exponents), (term_index, term) in pairs(terms)
        x, y, z = term.powers
        prefactor = _radial_ylm_cartesian_primitive_prefactor(exponent, term.powers)
        prefactor > 0.0 || throw(ArgumentError("Cartesian primitive prefactor must be positive"))
        push!(rows, (term.coefficient / prefactor) .* fit.coefficients[exponent_index, :])
        push!(orbitals, CartesianGaussianShellOrbitalRepresentation3D(
            "$(label_prefix)_l$(fit.l)_m$(fit.m)_e$(exponent_index)_t$(term_index)_x$(x)y$(y)z$(z)",
            term.powers, center_tuple, [exponent], [1.0], :axiswise_normalized_cartesian_gaussian))
    end
    coefficient_map = permutedims(reduce(hcat, rows; init = zeros(size(fit.coefficients, 2), 0)))

    counts = (; fit.l, fit.m, center = center_tuple, exponent_count = length(fit.exponents),
        fitted_orbital_count = size(fit.coefficients, 2), cartesian_orbital_count = length(orbitals))
    conventions = (
        supported_lmax = 2,
        real_ylm_convention = :GaussletBases_real_YlmChannel,
        real_ylm_normalization = :included_in_cartesian_coefficient_map,
        solid_harmonic_polynomial_normalization = :repo_real_ylm_r_power,
        cartesian_primitive_normalization = :axiswise_normalized_cartesian_gaussian,
        fit_radial_coefficients = :unnormalized_reduced_radial,
    )
    supplement_metadata = (; source_kind = :radial_ylm_solid_harmonic_gto_fit, fit.radial_convention,
        cartesian_bridge = :centered_real_solid_harmonic_to_cartesian_gto, counts..., conventions...)
    diagnostics = (; fit.radial_convention, counts..., polynomial_terms = terms, coefficient_map_size = size(coefficient_map),
        gto_overlap_matrix_compatible = true, conventions...)
    supplement = CartesianGaussianShellSupplementRepresentation3D(:radial_ylm_centered_cartesian_gto_bridge, orbitals, supplement_metadata)
    return RadialYlmCartesianGTOAdapter(supplement, coefficient_map, fit, diagnostics)
end

# The Gaussians of several adapters in one list, and the coefficients of all their orbitals.
function _radial_ylm_combined_adapters(adapters::AbstractVector{<:RadialYlmCartesianGTOAdapter})
    isempty(adapters) && throw(ArgumentError("project_radial_ylm_gto_adapter_to_cartesian requires at least one adapter"))
    orbitals = reduce(vcat, [adapter.supplement.orbitals for adapter in adapters])
    all(size(adapter.coefficient_map, 1) == length(adapter.supplement.orbitals) for adapter in adapters) ||
        throw(DimensionMismatch("adapter coefficient_map row count must match supplement orbitals"))
    coefficient_map = cat((adapter.coefficient_map for adapter in adapters)...; dims = (1, 2))
    metadata = (
        source_kind = :radial_ylm_cartesian_gto_adapter_collection,
        adapter_count = length(adapters),
        cartesian_orbital_count = length(orbitals),
        fitted_orbital_count = size(coefficient_map, 2),
        gto_overlap_matrix_compatible = true,
        final_basis_policy = :assume_orthonormal_final_basis,
    )
    return CartesianGaussianShellSupplementRepresentation3D(:radial_ylm_centered_cartesian_gto_bridge_collection, orbitals, metadata), coefficient_map
end

function _radial_ylm_diagnostic_final_overlap(working, diagnostic_final_overlap)
    diagnostic_final_overlap === nothing || return Matrix{Float64}(diagnostic_final_overlap), :explicit_diagnostic_final_overlap
    hasproperty(working, :overlap) && return Matrix{Float64}(working.overlap), :working_overlap_field
    hasproperty(working, :overlap_3d) && return Matrix{Float64}(working.overlap_3d), :working_overlap_3d_field
    return nothing, :not_available_assumed_identity
end

function _radial_ylm_final_overlap_diagnostics(
    working,
    final_dimension::Int;
    diagnostic_final_overlap,
    final_overlap_tol::Real,
    fail_on_bad_final_overlap::Bool,
)
    tolerance = Float64(final_overlap_tol)
    tolerance >= 0.0 ||
        throw(ArgumentError("final_overlap_tol must be nonnegative"))
    final_overlap, source = _radial_ylm_diagnostic_final_overlap(working, diagnostic_final_overlap)
    symmetry_error, identity_error = nothing, nothing
    if final_overlap !== nothing
        size(final_overlap) == (final_dimension, final_dimension) || throw(DimensionMismatch(
            "diagnostic final overlap size $(size(final_overlap)) does not match final dimension $final_dimension"))
        all(isfinite, final_overlap) || throw(ArgumentError("diagnostic final overlap must be finite"))
        symmetry_error = norm(final_overlap - transpose(final_overlap), Inf)
        identity_error = norm(final_overlap - I, Inf)
        fail_on_bad_final_overlap && identity_error > tolerance && throw(ArgumentError("Cartesian final basis overlap error $identity_error " *
            "exceeds tolerance $tolerance; projection diagnostics are not trustworthy"))
    end
    return (
        final_overlap_source = source,
        final_overlap_error = identity_error,
        final_overlap_symmetry_error = symmetry_error,
        final_overlap_tolerance = tolerance,
        final_overlap_trustworthy = identity_error === nothing || identity_error <= tolerance,
        final_basis_policy = :assume_orthonormal_final_basis,
        self_overlap_use = final_overlap === nothing ? :not_used : :diagnostic_only_not_used_for_projection,
    )
end

# How much of the orbitals the basis holds: the norms before and after the projection, and the singular values of the projection of an
# orthonormal set of the same orbitals.
function _radial_ylm_projection_norm_diagnostics(
    supplement::CartesianGaussianShellSupplementRepresentation3D,
    coefficient_map::Matrix{Float64},
    projected_overlap::Matrix{Float64},
)
    source_gram = transpose(coefficient_map) * _cartesian_supplement_cross_overlap(supplement, supplement) * coefficient_map
    projected_gram = transpose(projected_overlap) * projected_overlap
    source_norms, projected_norms = sqrt.(max.(diag(source_gram), 0.0)), sqrt.(max.(diag(projected_gram), 0.0))
    norm_losses = source_norms .- projected_norms

    decomposition = eigen(Symmetric((source_gram + transpose(source_gram)) ./ 2))
    metric_values = max.(decomposition.values, 0.0)
    tolerance = size(source_gram, 1) * eps(Float64) * max(maximum(metric_values; init = 0.0), 1.0)
    retained = findall(>(tolerance), metric_values)
    orthonormalizer = decomposition.vectors[:, retained] * Diagonal(1.0 ./ sqrt.(metric_values[retained]))
    singular_values = isempty(retained) ? Float64[] : svdvals(projected_overlap * orthonormalizer)
    return (;
        source_norms,
        projected_norms,
        norm_losses,
        relative_norm_losses = _relative_or_absolute.(norm_losses, source_norms),
        source_gram,
        projected_gram,
        source_gram_singular_values = metric_values,
        source_gram_effective_rank = length(retained),
        source_gram_inverse_sqrt_tolerance = tolerance,
        raw_projected_overlap_singular_values = svdvals(projected_overlap),
        source_orthonormal_projected_singular_values = singular_values,
        projected_subspace_singular_values = singular_values,
    )
end

"""
    project_radial_ylm_gto_adapter_to_cartesian(working, adapter)

Projects orbitals from [`radial_ylm_fit_cartesian_gto_adapter`](@ref) on a Cartesian basis. Pass one result or a list of them.
`working` is one of the bases that [`gto_overlap_matrix`](@ref) takes. Read the orbitals from `cartesian_coefficients`
and the norms retained by the basis from `diagnostics`.
"""
function project_radial_ylm_gto_adapter_to_cartesian(
    working,
    adapter_or_adapters;
    final_overlap_tol::Real = 1.0e-8,
    fail_on_bad_final_overlap::Bool = true,
    diagnostic_final_overlap = nothing,
)
    adapters = adapter_or_adapters isa RadialYlmCartesianGTOAdapter ? [adapter_or_adapters] : adapter_or_adapters
    supplement, coefficient_map = adapter_or_adapters isa RadialYlmCartesianGTOAdapter ?
        (adapter_or_adapters.supplement, adapter_or_adapters.coefficient_map) : _radial_ylm_combined_adapters(adapters)
    # Without the errors of the fit, NaN for each orbital.
    fit_errors(name) = Float64[x for a in adapters for x in get(a.source_fit.diagnostics, name, fill(NaN, size(a.coefficient_map, 2)))]

    gto_overlap = gto_overlap_matrix(working, supplement)
    projected_overlap = gto_overlap * coefficient_map
    diagnostics = (;
        adapter_count = length(adapters),
        adapter_diagnostics = Tuple(adapter.diagnostics for adapter in adapters),
        coefficient_map_size = size(coefficient_map),
        gto_overlap_size = size(gto_overlap),
        projected_overlap_size = size(projected_overlap),
        fit_residual_norms = fit_errors(:residual_norms),
        fit_relative_residual_norms = fit_errors(:relative_residual_norms),
        projection_formula = :S_FG_times_coefficient_map,
        final_basis_policy = :assume_orthonormal_final_basis,
        _radial_ylm_final_overlap_diagnostics(working, size(projected_overlap, 1);
            diagnostic_final_overlap, final_overlap_tol, fail_on_bad_final_overlap)...,
        _radial_ylm_projection_norm_diagnostics(supplement, coefficient_map, projected_overlap)...,
    )
    return RadialYlmCartesianProjectionResult(projected_overlap, gto_overlap, projected_overlap, diagnostics)
end
