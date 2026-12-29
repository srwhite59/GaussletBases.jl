"""
    CoulombGaussianExpansion(coefficients, exponents; del, s, c, maxu)

1/r as a sum of Gaussians, `Σ_k coefficients[k] exp(−exponents[k] r²)`. [`coulomb_gaussian_expansion`](@ref) makes it. `expansion(r)` is its
value.
"""
struct CoulombGaussianExpansion
    coefficients::Vector{Float64}
    exponents::Vector{Float64}
    del::Float64
    s::Float64
    c::Float64
    maxu::Float64

    function CoulombGaussianExpansion(
        coefficients::AbstractVector{<:Real},
        exponents::AbstractVector{<:Real};
        del::Real,
        s::Real,
        c::Real,
        maxu::Real,
    )
        length(coefficients) == length(exponents) ||
            throw(ArgumentError("CoulombGaussianExpansion requires matching coefficient and exponent counts"))
        all(exponent -> exponent > 0.0, exponents) ||
            throw(ArgumentError("CoulombGaussianExpansion requires positive exponents"))
        return new(
            Float64[Float64(value) for value in coefficients],
            Float64[Float64(value) for value in exponents],
            Float64(del),
            Float64(s),
            Float64(c),
            Float64(maxu),
        )
    end
end

Base.length(expansion::CoulombGaussianExpansion) = length(expansion.coefficients)

# The axis tables have one entry per exponent, in order. When building the
# parent and its residual interaction we also check the number of coefficients.
function _check_coulomb_exponents(stored, expansion, message; check_count = false)
    (!check_count || length(stored) == length(expansion)) && stored == expansion.exponents ||
        throw(ArgumentError(message))
    return nothing
end

function _check_pgdg_expansion(pgdg, expansion)
    length(pgdg) == 3 || throw(DimensionMismatch("PQS IDA requires three PGDG axes"))
    for axis in pgdg
        _check_coulomb_exponents(axis.exponents, expansion,
            "expansion is not the sum for 1/r that the basis was made with. Use the same one in both calls")
    end
    return nothing
end

function Base.show(io::IO, expansion::CoulombGaussianExpansion)
    print(
        io,
        "CoulombGaussianExpansion(length=",
        length(expansion),
        ", del=",
        expansion.del,
        ", s=",
        expansion.s,
        ", c=",
        expansion.c,
        ", maxu=",
        expansion.maxu,
        ")",
    )
end

function (expansion::CoulombGaussianExpansion)(r::Real)
    rval = abs(Float64(r))
    return sum(expansion.coefficients .* exp.(-expansion.exponents .* (rval^2)))
end

"""
    _short_gaucoulomb_coefficients(doacc=true; del=nothing, s=nothing, c=nothing, maxu=nothing)

Near-literal internal port of the legacy `ShortGaucoulomb.jl` construction.

Purpose
-------
A deterministic Gaussian expansion of `1/r`:

    sum_i co[i] * exp(-zeta[i] * r^2)  ~=  1/r

This uses the sinh-mapping construction of White and Lindsey. The
coefficients and exponents are produced analytically from a fixed uniform grid
in the auxiliary variable `u`.

Mapping and weights
-------------------
- Grid in `u`: `u = 0.5 * del, 1.5 * del, ...` up to `maxu`
- Map to `x` by: `x(u) = c * sinh(s * u)`
- Convert to Gaussian exponent: `zeta = x(u)^2`
- Weight for each term:

      co = (2 * del / sqrt(pi)) * dx/du

  written in the original code through

      dudx(x) = 1 / (s * sqrt(x^2 + c^2))

  and then

      co = (2 * del / sqrt(pi)) / dudx(x)

The `doacc=true` preset follows the legacy high-accuracy branch with

- `del = 1.0`
- `s = 0.16`
- `c = 0.01`
- `maxu = 135.0`

The lower-cost `doacc=false` preset follows the same file with

- `del = 0.6`
- `s = 0.5`
- `c = 0.03`
- `maxu = 27.0`

The keyword overrides are kept only as a light adaptation for the current repo
wrapper. The core construction is otherwise intentionally a direct
transcription of `ShortGaucoulomb.jl`.
"""
function _short_gaucoulomb_coefficients(
    doacc::Bool = true;
    del::Union{Nothing, Real} = nothing,
    s::Union{Nothing, Real} = nothing,
    c::Union{Nothing, Real} = nothing,
    maxu::Union{Nothing, Real} = nothing,
)
    del_value = 0.6
    maxu_value = 27.0
    s_value = 0.5
    c_value = 0.03
    if doacc
        del_value = 1.0
        s_value = 0.16
        c_value = 0.01
        maxu_value = 135.0
    end

    del !== nothing && (del_value = Float64(del))
    s !== nothing && (s_value = Float64(s))
    c !== nothing && (c_value = Float64(c))
    maxu !== nothing && (maxu_value = Float64(maxu))

    del_value > 0.0 || throw(ArgumentError("_short_gaucoulomb_coefficients requires del > 0"))
    s_value > 0.0 || throw(ArgumentError("_short_gaucoulomb_coefficients requires s > 0"))
    c_value > 0.0 || throw(ArgumentError("_short_gaucoulomb_coefficients requires c > 0"))
    maxu_value > 0.0 || throw(ArgumentError("_short_gaucoulomb_coefficients requires maxu > 0"))

    dudx(x) = 1.0 / sqrt(x^2 + c_value^2) / s_value
    xofu(u) = c_value * sinh(s_value * u)
    uset = collect((0.5 * del_value):del_value:maxu_value)
    xset = xofu.(uset)
    exponents = xset .^ 2
    coefficients = 2.0 * del_value / sqrt(pi) ./ dudx.(xset)
    return coefficients, exponents, (del = del_value, s = s_value, c = c_value, maxu = maxu_value)
end

"""
    coulomb_gaussian_expansion(; doacc = true)

1/r as a sum of Gaussians, `Σ_k coefficients[k] exp(−exponents[k] r²)`. In a product of three rows every Gaussian of r is a product of three
factors, and that makes the integrals of Cartesian bases easy.

The sum has 135 terms, and 45 with `doacc = false`. At a nucleus it does not follow 1/r all the way. So the attraction of a 1s-like Gaussian
to the nucleus is too weak, by this much for each unit of charge:

| Exponent of the Gaussian | 135 terms | 45 terms |
| :--- | :--- | :--- |
| 4,000 | 3e-9 Ha | 0.003 Ha |
| 100,000 | 3.5e-7 Ha | 0.41 Ha |
| 1,000,000 | 1.1e-5 Ha | |

`del`, `s`, `c` and `maxu` change the construction: the exponents are (c sinh(s u))² for u = del/2, 3 del/2, … up to `maxu`.
"""
function coulomb_gaussian_expansion(;
    doacc::Bool = true,
    del::Union{Nothing, Real} = nothing,
    s::Union{Nothing, Real} = nothing,
    c::Union{Nothing, Real} = nothing,
    maxu::Union{Nothing, Real} = nothing,
)
    coefficients, exponents, parameters = _short_gaucoulomb_coefficients(
        doacc;
        del = del,
        s = s,
        c = c,
        maxu = maxu,
    )
    return CoulombGaussianExpansion(
        coefficients,
        exponents;
        del = parameters.del,
        s = parameters.s,
        c = parameters.c,
        maxu = parameters.maxu,
    )
end

struct _ParentGaussianDirectResource
    centers::Vector{NTuple{3,Float64}}
    onsite_values::Vector{Float64}
    gaussian_exponents::Vector{Float64}
    coulomb_expansion_fingerprint::String
    validation::NamedTuple
end

function _coulomb_expansion_fingerprint(expansion::CoulombGaussianExpansion)
    values = vcat(
        Float64(length(expansion)), expansion.del, expansion.s, expansion.c, expansion.maxu,
        expansion.coefficients, expansion.exponents)
    return bytes2hex(sha256(reinterpret(UInt8, values)))
end

function _parent_gaussian_direct_resource(centers, onsite_values,
    expansion::CoulombGaussianExpansion)
    center_values = NTuple{3,Float64}[Tuple(Float64.(center)) for center in centers]
    onsite = Float64.(onsite_values)
    length(center_values) == length(onsite) || throw(DimensionMismatch(
        "parent Gaussian-direct centers and onsite values must match"))
    !isempty(onsite) || throw(ArgumentError(
        "parent Gaussian-direct resource requires at least one parent site"))
    all(center -> all(isfinite, center), center_values) || throw(ArgumentError(
        "parent Gaussian-direct centers must be finite"))
    all(value -> isfinite(value) && value > 0.0, onsite) || throw(ArgumentError(
        "parent Gaussian-direct onsite values must be finite and positive"))
    exponents = (pi / 2) .* abs2.(onsite)
    all(value -> isfinite(value) && value > 0.0, exponents) || throw(ArgumentError(
        "parent Gaussian-direct exponents must be finite and positive"))
    return _ParentGaussianDirectResource(
        center_values,
        onsite,
        exponents,
        _coulomb_expansion_fingerprint(expansion),
        (; parent_site_count = length(onsite), term_count = length(expansion),
            onsite_minimum = minimum(onsite), onsite_maximum = maximum(onsite)),
    )
end

function _parent_gaussian_direct_value(
    center_a, alpha_a::Real, center_b, alpha_b::Real)
    aa, ab = Float64(alpha_a), Float64(alpha_b)
    isfinite(aa) && aa > 0.0 && isfinite(ab) && ab > 0.0 || throw(ArgumentError(
        "parent Gaussian-direct exponents must be finite and positive"))
    ca, cb = NTuple{3,Float64}(Tuple(Float64.(center_a))),
             NTuple{3,Float64}(Tuple(Float64.(center_b)))
    all(isfinite, ca) && all(isfinite, cb) || throw(ArgumentError(
        "parent Gaussian-direct centers must be finite"))
    beta = aa * ab / (aa + ab)
    distance = sqrt(sum(abs2(ca[axis] - cb[axis]) for axis in 1:3))
    return iszero(distance) ? 2 * sqrt(beta / pi) : erf(sqrt(beta) * distance) / distance
end

function _parent_gaussian_direct_value(resource::_ParentGaussianDirectResource, p::Int, q::Int)
    checkbounds(resource.centers, p)
    checkbounds(resource.centers, q)
    return _parent_gaussian_direct_value(
        resource.centers[p], resource.gaussian_exponents[p],
        resource.centers[q], resource.gaussian_exponents[q])
end

function _gaussian_factor(a::Gaussian, b::Gaussian, exponent::Float64, center_value::Float64)
    exponent >= 0.0 || throw(ArgumentError("gaussian_factor_matrix requires exponent >= 0"))
    return GaussianAnalyticIntegrals.gaussian_factor(a, b, exponent, center_value)
end

function _primitive_gaussian_factor_matrix(
    set::PrimitiveSet1D,
    ::_AnalyticPrimitiveMatrixBackend;
    exponent::Float64,
    center::Float64,
)
    matrix = zeros(Float64, length(set), length(set))
    for a in 1:length(set)
        pa = primitives(set)[a]
        for b in a:length(set)
            pb = primitives(set)[b]
            value_ab = _gaussian_factor(pa, pb, exponent, center)
            matrix[a, b] = value_ab
            matrix[b, a] = value_ab
        end
    end
    return matrix
end

function _primitive_gaussian_factor_matrix(
    set::PrimitiveSet1D,
    backend::_NumericalPrimitiveMatrixBackend;
    exponent::Float64,
    center::Float64,
)
    return only(_primitive_gaussian_factor_matrices(set, backend; exponents = [exponent], center))
end

function _primitive_gaussian_factor_matrices(
    set::PrimitiveSet1D,
    ::_AnalyticPrimitiveMatrixBackend;
    exponents::AbstractVector{<:Real},
    center::Float64,
)
    matrices = Matrix{Float64}[]
    for exponent in exponents
        push!(
            matrices,
            _primitive_gaussian_factor_matrix(
                set,
                _AnalyticPrimitiveMatrixBackend();
                exponent = Float64(exponent),
                center = center,
            ),
        )
    end
    return matrices
end

function _primitive_gaussian_factor_matrices(
    set::PrimitiveSet1D,
    ::_NumericalPrimitiveMatrixBackend;
    exponents::AbstractVector{<:Real},
    center::Float64,
)
    all(exponent -> exponent >= 0.0, exponents) ||
        throw(ArgumentError("gaussian factor exponents must be nonnegative"))
    extents = _primitive_extents(set)
    lower, upper = minimum(first, extents), maximum(extent -> extent[2], extents)
    return map(exponents) do exponent
        factor = _gaussian_extent(exponent, center)
        bounds = (max(lower, factor[1]), min(upper, factor[2]))
        bounds[1] < bounds[2] || return zeros(length(set), length(set))
        only(_converged_integrals([extents; factor], "Gaussian factor matrix"; bounds) do points, weights
            values = _primitive_sample_matrix(set, points)
            (_symmetrize_primitive_matrix(transpose(values) * (weights .* exp.(-exponent .* (points .- center) .^ 2) .* values)),)
        end)
    end
end

function _gaussian_factor_matrices(
    set::PrimitiveSet1D;
    exponents::AbstractVector{<:Real},
    center::Real = 0.0,
)
    return _primitive_gaussian_factor_matrices(
        set,
        _select_primitive_matrix_backend(set);
        exponents = exponents,
        center = Float64(center),
    )
end

function _gaussian_factor_matrices(
    basis;
    exponents::AbstractVector{<:Real},
    center::Real = 0.0,
)
    primitive_matrices = _gaussian_factor_matrices(
        primitive_set(basis);
        exponents = exponents,
        center = center,
    )
    return [contract_primitive_matrix(basis, matrix) for matrix in primitive_matrices]
end

"""
    gaussian_factor_matrices(basis; exponents, center = 0.0)

For each exponent ζ the matrix `∫ φ_i exp(−ζ (x − center)²) φ_j dx`. `basis` is a one-dimensional basis or a list of simple functions.
"""
function gaussian_factor_matrices(
    set::PrimitiveSet1D;
    exponents::AbstractVector{<:Real},
    center::Real = 0.0,
)
    return _gaussian_factor_matrices(
        set;
        exponents = exponents,
        center = center,
    )
end

function gaussian_factor_matrices(
    basis;
    exponents::AbstractVector{<:Real},
    center::Real = 0.0,
)
    return _gaussian_factor_matrices(
        basis;
        exponents = exponents,
        center = center,
    )
end

"""
    gaussian_factor_matrix(basis; exponent, center = 0.0)

The matrix `∫ φ_i exp(−exponent (x − center)²) φ_j dx`. `basis` is a one-dimensional basis or a list of simple functions. For plain
Gaussians this is an exact formula. Otherwise it is integrated numerically until the matrix no longer changes.
"""
function gaussian_factor_matrix(
    set::PrimitiveSet1D;
    exponent::Real,
    center::Real = 0.0,
)
    exponent_value = Float64(exponent)
    center_value = Float64(center)
    return _primitive_gaussian_factor_matrix(
        set,
        _select_primitive_matrix_backend(set);
        exponent = exponent_value,
        center = center_value,
    )
end

function gaussian_factor_matrix(
    basis;
    exponent::Real,
    center::Real = 0.0,
)
    primitive_matrix = gaussian_factor_matrix(
        primitive_set(basis);
        exponent = exponent,
        center = center,
    )
    return contract_primitive_matrix(basis, primitive_matrix)
end
