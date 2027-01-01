const _QUADRATURE_GRID_SIGMA = 6.5
const _QUADRATURE_GRID_S0 = 3.0
const _QUADRATURE_PUBLIC_OVERLAP_TOL = 1.5e-5

# What `radial_quadrature` does for each accuracy: the grids it tries, and whether it compares each with the one before.
function _quadrature_accuracy_profile(accuracy)
    refines, use_stability, overlap_change_tol, inverse_radius_change_tol, moment_center_change_tol =
        accuracy === :medium ? ((8, 16, 24, 32, 48), false, Inf, Inf, Inf) :
        accuracy === :high ? ((24, 32, 48, 64), true, 1.0e-10, 2.0e-10, 1.0e-12) :
        accuracy === :veryhigh ? ((48, 64, 96, 128), true, 5.0e-11, 5.0e-11, 5.0e-13) :
        throw(ArgumentError("radial_quadrature requires accuracy to be one of :medium, :high, or :veryhigh"))
    return (; name = accuracy, refines, overlap_tol = 1.0e-6, use_stability, overlap_change_tol, inverse_radius_change_tol, moment_center_change_tol)
end

function _quadrature_refine_schedule(profile; refine)
    refine === nothing && return Int[profile.refines...]
    refine isa Integer || throw(ArgumentError("radial_quadrature requires refine to be an integer or nothing"))
    refine > 0 || throw(ArgumentError("radial_quadrature requires refine > 0"))
    return Int[Int(refine) * 2^doublings for doublings in 0:(length(profile.refines) - 1)]
end

# Where a simple function differs from zero.
_primitive_physical_bounds(primitive) = _reference_bounds(primitive)
_primitive_physical_bounds(primitive::Distorted) = xofu.(Ref(primitive.mapping), _reference_bounds(primitive.primitive))

function _basis_support_bounds(basis)
    bounds = _primitive_physical_bounds.(primitives(basis))
    return Float64(minimum(first, bounds)), Float64(maximum(last, bounds))
end

_radial_quadrature_tail_bound(basis::RadialBasis) = xofu(mapping(basis), _radial_quadrature_umax(basis))

function _make_physical_erf_grid(
    mapping_value::AbstractCoordinateMapping,
    reference_spacing::Float64,
    cutoff::Float64;
    refine::Int,
    sigma::Real = _QUADRATURE_GRID_SIGMA,
    s0::Real = _QUADRATURE_GRID_S0,
)
    refine > 0 || throw(ArgumentError("refine must be positive"))
    cutoff > 0.0 || throw(ArgumentError("quadrature cutoff must be positive"))

    h = reference_spacing / refine
    reference_points, reference_weights = _make_erf_grid(; h = h, rmax = uofx(mapping_value, cutoff), sigma = sigma, s0 = s0)

    points = [xofu(mapping_value, u) for u in reference_points]        # a map may return another type
    return Vector{Float64}(points), Float64[weight / dudx(mapping_value, x) for (x, weight) in zip(points, reference_weights)]
end

struct _RadialPanelRule
    edges::Vector{Float64}
    interpolation::Matrix{Float64}
    geometry_digest::Vector{UInt8}
end

function _radial_gauss_legendre(n)
    e = eigen(SymTridiagonal(zeros(n), [k / sqrt(4k*k-1) for k in 1:n-1]))
    return e.values, 2 .* e.vectors[1,:].^2
end

"""
    RadialQuadratureGrid(points, weights; mapping=nothing)

Points and weights for integrals over the radius. [`radial_quadrature`](@ref) makes a grid that fits a basis. With points of your own,
the repulsion integrals are plain sums over the points. They are less exact, above all near the nucleus and for large L.
"""
struct RadialQuadratureGrid{M}
    point_data::Vector{Float64}
    weight_data::Vector{Float64}
    mapping_value::M
    panel_rule::Union{Nothing,_RadialPanelRule}
end

RadialQuadratureGrid(points::Vector{Float64}, weights::Vector{Float64}, mapping) =
    RadialQuadratureGrid{typeof(mapping)}(points, weights, mapping, nothing)
RadialQuadratureGrid{M}(points, weights, mapping) where {M} =
    RadialQuadratureGrid{M}(points, weights, mapping, nothing)

function RadialQuadratureGrid(
    points::AbstractVector{<:Real},
    weights::AbstractVector{<:Real};
    mapping = nothing,
)
    length(points) == length(weights) ||
        throw(ArgumentError("quadrature point and weight counts must match"))
    mapping === nothing || mapping isa AbstractCoordinateMapping ||
        throw(ArgumentError("quadrature mapping must be nothing or an AbstractCoordinateMapping"))
    return RadialQuadratureGrid{typeof(mapping)}(collect(Float64, points), collect(Float64, weights), mapping)
end

function Base.show(io::IO, grid::RadialQuadratureGrid)
    print(io, "RadialQuadratureGrid(length=", length(grid.point_data))
    if !isempty(grid.point_data)
        print(io, ", rmin=", first(grid.point_data), ", rmax=", last(grid.point_data))
    end
    print(io, ", mapping=", grid.mapping_value, ")")
end

"""
    quadrature_points(grid)

The points of a grid, in bohr.
"""
quadrature_points(grid::RadialQuadratureGrid) = grid.point_data

"""
    quadrature_weights(grid)

The weights of a grid: `∫ f(r) dr ≈ Σ_k weights[k] f(points[k])`.
"""
quadrature_weights(grid::RadialQuadratureGrid) = grid.weight_data

"""
    radial_quadrature(basis::RadialBasis; accuracy=:high, refine=nothing, quadrature_rmax=nothing)

A grid for the integrals of a radial basis. Pass it on to `atomic_operators`. The axis is divided into intervals with 16 Gauss–Legendre
points each. It ends where the last function has died out, beyond `rmax`. The intervals are made shorter until the overlaps no longer
change.

- `accuracy = :high` also checks the integrals of 1/r between the functions and their mean positions. `:veryhigh` asks for more, and
  `:medium` checks only the overlaps. If a check fails to the end, the call warns, says what is missing, and returns its last and finest
  grid.
- `refine` says how short the intervals are: at most 24/`refine` of the distance between neighbors. The call begins with this number and
  doubles it until the checks hold: for `:high` and `:veryhigh` at least once, because they compare each grid with the one before, and at
  most to eight times the number. Without `refine` the numbers go from 24 to 64 for `:high` and from 48 to 128 for `:veryhigh`. Take 128 for
  a finer grid.
- `quadrature_rmax` sets the end of the grid. If it cuts off a function, the call warns.

The checks compare numbers in the matrices, not energies.
"""
function radial_quadrature(
    basis::RadialBasis;
    accuracy = :high,
    refine = nothing,
    quadrature_rmax = nothing,
    rmax = nothing,
)
    quadrature_rmax === nothing || rmax === nothing ||
        throw(ArgumentError("provide at most one of quadrature_rmax or rmax"))
    profile = _quadrature_accuracy_profile(accuracy)
    refines = _quadrature_refine_schedule(profile; refine = refine)

    tail_bound = _radial_quadrature_tail_bound(basis)
    cutoff_input = quadrature_rmax === nothing ? rmax : quadrature_rmax
    cutoff = cutoff_input === nothing ? tail_bound : Float64(cutoff_input)
    cutoff > 0.0 || throw(ArgumentError("radial_quadrature requires quadrature_rmax > 0"))
    explicit_cutoff = cutoff_input !== nothing

    grid = latest = previous = nothing
    for refine_try in refines
        grid = _radial_quadrature_grid(basis, cutoff; refine = refine_try)
        latest, previous = _quadrature_quality_metrics(basis, quadrature_points(grid), quadrature_weights(grid)), latest
        _quadrature_profile_satisfied(latest, previous, profile) && return grid
    end
    !explicit_cutoff && profile.name == :medium && latest.overlap_error <= _QUADRATURE_PUBLIC_OVERLAP_TOL && return grid

    criteria = (:overlap_error, :overlap_change, :inverse_radius_change, :moment_center_change)
    achieved = (latest.overlap_error, _quadrature_changes(latest, previous)...)
    targets = (profile.overlap_tol, profile.overlap_change_tol,
               profile.inverse_radius_change_tol, profile.moment_center_change_tol)
    unmet = [criteria[i] for i in eachindex(criteria)
             if (i == 1 || profile.use_stability) && !(achieved[i] <= targets[i])]
    message = explicit_cutoff && cutoff < tail_bound ?
        "radial_quadrature did not reach the requested accuracy; the requested quadrature_rmax may be truncating basis tails" :
        "radial_quadrature did not reach the requested accuracy; returning the last best-effort grid"
    @warn(message, accuracy = profile.name, refine_start = first(refines),
        last_refine = last(refines), unmet_criteria = unmet, criteria = criteria,
        achieved = achieved, targets = targets, used_quadrature_rmax = cutoff,
        conservative_tail_bound = tail_bound)
    return grid
end

"""
    moment_center(f, grid)

The mean position ∫ x f(x) dx / ∫ f(x) dx of a function, integrated on `grid`.
"""
function moment_center(f::AbstractFunction1D, grid)
    points, weights = quadrature_points(grid), quadrature_weights(grid)
    values = Float64[value(f, point) for point in points]
    denominator = sum(weights .* values)
    return denominator == 0.0 ? NaN : sum(weights .* points .* values) / denominator
end

# Values of the functions of a one-dimensional basis, or their derivatives: a row for each point, a column for each function.
_basis_values_matrix(basis, points; order::Int = 0) =
    _primitive_sample_matrix(primitives(basis), Vector{Float64}(points); derivative_order = order) * stencil_matrix(basis)
_basis_derivative_matrix(basis, points; order::Int = 1) = _basis_values_matrix(basis, points; order)
const _basis_sample_matrix = _basis_values_matrix   # programs use this older name

"""
    evaluate_basis(basis, points; derivative = 0)

Values of the functions of a one-dimensional basis: one row for each point and one column for each function. With
`derivative = 1` it returns their first derivatives. Higher ones exist only for a basis without a map. The functions of a
`RadialBasis` are χ(r) = r R(r).

```julia
stretch = AsinhMapping(c = 0.1, s = 0.2)
basis = build_basis(RadialBasisSpec(:G10; rmax = 10.0, mapping = stretch))
grid = radial_quadrature(basis)
chi = evaluate_basis(basis, quadrature_points(grid))
overlap = chi' * (quadrature_weights(grid) .* chi)      # the unit matrix, to about 1e-8
```
"""
evaluate_basis(basis::_Basis, points::AbstractVector{<:Real};
    derivative::Integer = 0) = _basis_values_matrix(basis, points; order = Int(derivative))

function _overlap_and_moment_centers(values, points, weights)
    overlap = transpose(values) * (weights .* values)
    integrals, moments = vec(transpose(values) * weights), vec(transpose(values) * (points .* weights))
    moment_centers = [integral == 0.0 ? NaN : moment / integral for (moment, integral) in zip(moments, integrals)]
    return (; overlap_error = norm(overlap - I, Inf), overlap, moment_centers)
end

function _quadrature_quality_metrics(basis, points::AbstractVector{Float64}, weights::AbstractVector{Float64})
    values = _basis_values_matrix(basis, points)
    inverse_radius_matrix = transpose(values) * ((weights ./ max.(points, eps(Float64))) .* values)
    return (; _overlap_and_moment_centers(values, points, weights)..., inverse_radius_matrix)
end

# The largest changes from one grid to the next, in the order of `criteria` in `radial_quadrature`.
_quadrature_changes(metrics, ::Nothing) = (Inf, Inf, Inf)
_quadrature_changes(metrics, previous) = (
    norm(metrics.overlap - previous.overlap, Inf),
    norm(metrics.inverse_radius_matrix - previous.inverse_radius_matrix, Inf),
    maximum(abs.(metrics.moment_centers .- previous.moment_centers)),
)

function _quadrature_profile_satisfied(metrics, previous_metrics, profile)
    metrics.overlap_error <= profile.overlap_tol || return false
    return !profile.use_stability || all(_quadrature_changes(metrics, previous_metrics) .<=
        (profile.overlap_change_tol, profile.inverse_radius_change_tol, profile.moment_center_change_tol))
end

function _radial_quadrature_grid(basis::RadialBasis, cutoff::Float64; refine::Int)
    refine > 0 || throw(ArgumentError("refine must be positive"))
    isfinite(cutoff) && cutoff > 0 || throw(ArgumentError("cutoff must be finite and positive"))
    mp = mapping(basis)
    h = basis.spec.reference_spacing
    narrow = minimum(x.alpha for x in basis.spec.xgaussians; init = h/3)
    first_edge = xofu(mp, uofx(mp, 0.0) + narrow * sqrt(eps(Float64)) * 24 / refine)
    isfinite(first_edge) && first_edge > 0 ||
        throw(ArgumentError("quadrature origin scale must be finite and positive"))
    edges = [0.0, min(first_edge, cutoff)]
    while last(edges) < cutoff
        a = last(edges)
        b = min(a * exp(2 / refine), cutoff)
        while uofx(mp,b)-uofx(mp,a) > 24h/refine
            b = (a+b)/2
            b > a || error("panel edge cannot advance")
        end
        isfinite(b) && b > a || error("panel edge cannot advance")
        push!(edges, b)
    end
    q = 16
    x, wx = _radial_gauss_legendre(q)
    P = ones(q,q)
    P[:,2] .= x
    for k in 2:q-1
        P[:,k+1] .= ((2k-1).*x.*P[:,k] .- (k-1).*P[:,k-1])./k
    end
    transform = Diagonal((2 .* (0:q-1) .+ 1)./2) * transpose(P) * Diagonal(wx)
    points, weights = Float64[], Float64[]
    for p in 1:length(edges)-1
        a, b = edges[p], edges[p+1]
        append!(points, (a+b)/2 .+ (b-a)/2 .* x)
        append!(weights, (b-a)/2 .* wx)
    end
    digest = sha256(reinterpret(UInt8, [points; weights; edges; vec(transform)]))
    rule = _RadialPanelRule(edges, transform, digest)
    return RadialQuadratureGrid{typeof(mp)}(points, weights, mp, rule)
end
