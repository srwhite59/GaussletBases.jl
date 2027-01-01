# The integrals of three harmonics, conj(Y_l1m1) Y_LM Y_l2m2 over the sphere, or of three real harmonics. Most are zero, so the table keeps only the
# others. This file needs nothing else from the library, and programs also include it alone.

struct GauntEntry{T <: Real}
    m1::Int
    M::Int
    m2::Int
    val::T
end

# `blocks[L + 1][l1 + 1, l2 + 1]` is the list of the entries for these three numbers, sorted by M, m1 and m2.
struct GauntTable{T <: Real}
    lmax::Int
    Lmax::Int
    blocks::Vector{Matrix{Vector{GauntEntry{T}}}}
end

gaunt_lmax(table::GauntTable) = table.lmax
gaunt_Lmax(table::GauntTable) = table.Lmax

gaunt_legal_triple(l1::Int, l2::Int, L::Int) = abs(l1 - l2) <= L <= l1 + l2 && iseven(l1 + l2 + L)

@inline function gaunt_block(table::GauntTable, L::Int, l1::Int, l2::Int)
    0 <= L <= table.Lmax || throw(BoundsError(table.blocks, L + 1))
    0 <= l1 <= table.lmax || throw(BoundsError(table.blocks[L + 1], l1 + 1))
    0 <= l2 <= table.lmax || throw(BoundsError(table.blocks[L + 1], l2 + 1))
    return table.blocks[L + 1][l1 + 1, l2 + 1]
end

gaunt_hasblock(table::GauntTable, L::Int, l1::Int, l2::Int) = !isempty(gaunt_block(table, L, l1, l2))
gaunt_nnz(table::GauntTable) = sum(gaunt_nnz(table, L) for L in 0:table.Lmax)
gaunt_nnz(table::GauntTable, L::Int) = sum(length, table.blocks[L + 1])

function gaunt_each_block(table::GauntTable, L::Int)
    blocks = table.blocks[L + 1]
    return ((l1 - 1, l2 - 1, blocks[l1, l2])
        for l1 in axes(blocks, 1), l2 in axes(blocks, 2)
        if !isempty(blocks[l1, l2]))
end

function gaunt_value(table::GauntTable{T}, L::Int, l1::Int, m1::Int, l2::Int, m2::Int, M::Int) where {T}
    for entry in gaunt_block(table, L, l1, l2)
        entry.m1 == m1 && entry.M == M && entry.m2 == m2 && return entry.val
    end
    return zero(T)
end

# The 3j symbol by the formula of Racah. `factorials[n + 1]` is n!.
function _wigner3j(factorials::Vector{BigFloat}, j1::Int, j2::Int, j3::Int, m1::Int, m2::Int, m3::Int)
    m1 + m2 + m3 == 0 && abs(m1) <= j1 && abs(m2) <= j2 && abs(m3) <= j3 || return 0.0
    gaunt_legal_triple(j1, j2, j3) || return 0.0
    fact(n) = factorials[n + 1]

    delta = sqrt(
        fact(j1 + j2 - j3) *
        fact(j1 - j2 + j3) *
        fact(-j1 + j2 + j3) /
        fact(j1 + j2 + j3 + 1),
    )

    prefactor = (isodd(j1 - j2 - m3) ? -one(BigFloat) : one(BigFloat)) * delta
    prefactor *= sqrt(
        fact(j1 + m1) *
        fact(j1 - m1) *
        fact(j2 + m2) *
        fact(j2 - m2) *
        fact(j3 + m3) *
        fact(j3 - m3),
    )

    tmin = max(0, j2 - j3 - m1, j1 - j3 + m2)
    tmax = min(j1 + j2 - j3, j1 - m1, j2 + m2)
    tmin <= tmax || return 0.0

    total = zero(BigFloat)
    for t in tmin:tmax
        denominator =
            fact(t) *
            fact(j1 + j2 - j3 - t) *
            fact(j1 - m1 - t) *
            fact(j2 + m2 - t) *
            fact(j3 - j2 + m1 + t) *
            fact(j3 - j1 - m2 + t)
        total += (isodd(t) ? -one(BigFloat) : one(BigFloat)) / denominator
    end

    return Float64(prefactor * total)
end

function _gaunt_complex(factorials::Vector{BigFloat}, l1::Int, m1::Int, l2::Int, m2::Int, L::Int, M::Int)
    M == m1 - m2 || return 0.0
    prefactor = (isodd(m1) ? -1.0 : 1.0) * sqrt(((2 * l1 + 1) * (2 * l2 + 1) * (2 * L + 1)) / (4 * pi))
    return prefactor * _wigner3j(factorials, l1, L, l2, 0, 0, 0) * _wigner3j(factorials, l1, L, l2, -m1, M, m2)
end

# The harmonics of `real_spherical_harmonic` as sums of complex ones: (m, coefficient, whether the coefficient is times i).
function _to_real_pairs(l::Int, μ::Int)
    μ == 0 && return ((0, 1.0, false),)
    m, coefficient = abs(μ), inv(sqrt(2.0))
    return ((m, μ > 0 ? coefficient : -coefficient, μ < 0), (-m, (iseven(m) ? 1.0 : -1.0) * coefficient, μ < 0))
end

function _gaunt_real(factorials::Vector{BigFloat}, l1::Int, μ1::Int, l2::Int, μ2::Int, L::Int, Μ::Int)
    real_part = 0.0
    imag_part = 0.0

    for (m1, c1, imag1) in _to_real_pairs(l1, μ1), (m2, c2, imag2) in _to_real_pairs(l2, μ2), (mM, cM, imagM) in _to_real_pairs(L, Μ)
        term = (imag1 ? -c1 : c1) * c2 * cM * _gaunt_complex(factorials, l1, m1, l2, m2, L, mM)
        factors_i = imag1 + imag2 + imagM                     # i^0, i^1, i^2 or i^3
        factors_i >= 2 && (term = -term)
        iseven(factors_i) ? (real_part += term) : (imag_part += term)
    end

    abs(imag_part) <= 1.0e-12 * (abs(real_part) + 1.0) ||
        throw(ArgumentError("real Gaunt construction produced a non-negligible imaginary residue"))
    return real_part
end

function _gaunt_entries(::Type{T}, factorials::Vector{BigFloat}, L::Int, l1::Int, l2::Int, atol::Real, basis::Symbol) where {T <: Real}
    entries = GauntEntry{T}[]
    gaunt_legal_triple(l1, l2, L) || return entries
    for M in -L:L, m1 in -l1:l1, m2 in -l2:l2
        basis === :real || M == m1 - m2 || continue
        value = (basis === :real ? _gaunt_real : _gaunt_complex)(factorials, l1, m1, l2, m2, L, M)
        abs(value) > atol && push!(entries, GauntEntry{T}(m1, M, m2, T(value)))
    end
    return entries
end

# The table up to l1 = l2 = lmax, with the integrals above `atol` in size as numbers of the type `T`, for complex or real harmonics (`basis`).
function build_gaunt_table(lmax::Int; Lmax::Int = 2 * lmax, atol::Real = 0.0, basis::Symbol = :complex, T::Type{<:Real} = Float64)
    lmax >= 0 || throw(ArgumentError("build_gaunt_table requires lmax >= 0"))
    Lmax >= 0 || throw(ArgumentError("build_gaunt_table requires Lmax >= 0"))
    basis in (:complex, :real) || throw(ArgumentError("build_gaunt_table basis must be :complex or :real"))
    factorials = [BigFloat(factorial(big(n))) for n in 0:(2 * lmax + Lmax + 1)]
    blocks = [[_gaunt_entries(T, factorials, L, l1, l2, atol, basis) for l1 in 0:lmax, l2 in 0:lmax] for L in 0:Lmax]
    return GauntTable{T}(lmax, Lmax, blocks)
end
