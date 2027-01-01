# The angular part of the repulsion of two electrons in an atom, for each L:
#
#     K[a, b; c, d] = 4 pi / (2L + 1) (-1)^M G[a, c] G[b, d]   if m_a + m_b = m_c + m_d, and otherwise 0.
#
# a and c are harmonics of one electron, b and d those of the other, M = m_a - m_c, and G[a, c] is the integral of conj(Y_a) Y_LM Y_c, a Gaunt
# coefficient. In the exchange matrix a stands with b and c with d. There the matrices for all pairs fall into groups with the same m_a - m_b.
struct AngularKernelSectors
    m::Vector{Int}
    gaunt::Vector{Matrix{Float64}}                       # G for each L
    exchange_pairs::Vector{Vector{Tuple{Int,Int}}}       # the groups
    exchange_matrices::Vector{Vector{Matrix{Float64}}}   # for each L and each group
end

# The Gaunt coefficients for one L, for each M from -L to L: (harmonic on the left, harmonic on the right, value).
function _gaunt_entries_by_M(table::GauntTable{Float64}, lookup::Dict{Tuple{Int,Int},Int}, L::Int)
    entries_by_M = [Tuple{Int,Int,Float64}[] for _ in -L:L]
    for (l1, l2, entries) in gaunt_each_block(table, L), entry in entries
        left, right = get(lookup, (l1, entry.m1), 0), get(lookup, (l2, entry.m2), 0)
        left == 0 || right == 0 || push!(entries_by_M[entry.M + L + 1], (left, right, entry.val))
    end
    return entries_by_M
end

function _build_angular_kernel_sectors(table::GauntTable{Float64}, channels::YlmChannelSet, lookup::Dict{Tuple{Int,Int},Int})
    m = [channel.m for channel in channels.channel_data]
    gaunt = [zeros(length(m), length(m)) for _ in 0:gaunt_Lmax(table)]
    for L in 0:gaunt_Lmax(table), (M, entries) in zip(-L:L, _gaunt_entries_by_M(table, lookup, L)), (a, c, value) in entries
        m[a] - m[c] == M || throw(ArgumentError("the angular part of the repulsion needs the Gaunt coefficients of complex harmonics"))
        gaunt[L + 1][a, c] = value
    end

    groups = [[(a, b) for a in eachindex(m) for b in eachindex(m) if m[a] - m[b] == difference] for difference in sort(unique(m .- m'))]
    exchange_matrices = [[[_angular_kernel_value(m, gaunt[L + 1], L, a, d, c, b) for (a, b) in group, (c, d) in group] for group in groups]
        for L in 0:gaunt_Lmax(table)]
    return AngularKernelSectors(m, gaunt, groups, exchange_matrices)
end

function _angular_kernel_value(m, gaunt, L, a, b, c, d)
    m[a] + m[b] == m[c] + m[d] || return 0.0
    sign = isodd(m[a] - m[c]) ? -1.0 : 1.0
    return 4 * pi / (2 * L + 1) * sign * gaunt[a, c] * gaunt[b, d] + 0.0   # the sum turns -0.0 into 0.0
end

_angular_kernel_sector_value(sectors::AngularKernelSectors, L::Int, a::Int, b::Int, c::Int, d::Int) =
    _angular_kernel_value(sectors.m, sectors.gaunt[L + 1], L, a, b, c, d)
