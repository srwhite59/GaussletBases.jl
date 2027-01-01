"""
    basis_diagnostics(basis)
    basis_diagnostics(basis, grid)

Checks a one-dimensional or radial basis with numerical integrals. Without `grid` it makes its own, except for a stretched row along the
whole axis (`MappedUniformBasis`), which needs one. The result has the fields

- `overlap_error`: how far the overlap matrix is from the unit matrix (its largest element). About 1e-8 is normal, and up to 1e-6 on a half
  line.
- `moment_centers`: the mean positions `∫ x φ_i dx / ∫ φ_i dx`.
- `center_mismatches`: `centers(basis)` minus these.
- `D`: the sum of the squares of these differences. A gausslet acts like a point if its two centers agree, so `D` should be small.
"""
function basis_diagnostics(basis, grid)
    points, weights = quadrature_points(grid), quadrature_weights(grid)
    overlap_error, _, moment_centers = _overlap_and_moment_centers(_basis_values_matrix(basis, points), points, weights)
    center_mismatches = centers(basis) .- moment_centers
    return (; overlap_error, moment_centers, center_mismatches, D = sum(abs2, center_mismatches))
end

function basis_diagnostics(basis::UniformBasis)
    lower, upper = _basis_support_bounds(basis)
    upper > lower || throw(ArgumentError("grid upper bound must exceed lower bound"))
    step = basis.spec.spacing / 8.0
    edges = [lower]
    while last(edges) + step < upper
        last(edges) + step > last(edges) || throw(ArgumentError("the spacing of the basis is too small for a grid"))
        push!(edges, last(edges) + step)
    end
    push!(edges, upper)
    return basis_diagnostics(basis, RadialQuadratureGrid(0.5 .* (edges[1:(end - 1)] .+ edges[2:end]), diff(edges)))
end

function basis_diagnostics(basis::HalfLineBasis)
    _, cutoff = _basis_support_bounds(basis)
    return basis_diagnostics(basis,
        RadialQuadratureGrid(_make_physical_erf_grid(mapping(basis), basis.spec.reference_spacing, cutoff; refine = 16)...))
end

basis_diagnostics(basis::RadialBasis; accuracy = :high) = basis_diagnostics(basis, radial_quadrature(basis; accuracy))
