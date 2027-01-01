# The density as D[r, a, s, b], between the radial function r with the harmonic a and s with b.
function _density_by_harmonics(ops::AtomicIDAOperators, density::AbstractMatrix{<:Real})
    norbitals, nchannels, nradial = length(ops.orbital_data), length(ops.one_body.channels), size(radial_multipole(ops, 0), 1)
    size(density) == (norbitals, norbitals) ||
        throw(DimensionMismatch("density matrix must have size ($(norbitals), $(norbitals))"))
    return reshape(convert(Matrix{Float64}, density), nradial, nchannels, nradial, nchannels)
end

"""
    direct_matrix(operators::AtomicIDAOperators, density)

The matrix J of the repulsion by the electrons with the density matrix `density`, which is summed over both spins. In this approximation
only elements of the density between functions with the same radial function count, and J connects only such functions.
"""
function direct_matrix(ops::AtomicIDAOperators, density::AbstractMatrix{<:Real})
    D = _density_by_harmonics(ops, density)
    nradial = size(D, 1)
    direct = zeros(Float64, size(D))

    for L in 0:gaunt_Lmax(ops.gaunt_table)
        entries_by_M = _gaunt_entries_by_M(ops.gaunt_table, ops.channel_lookup, L)
        charge = zeros(Float64, nradial, 2 * L + 1)
        for (slot, entries) in enumerate(entries_by_M), (a, b, value) in entries, r in 1:nradial
            charge[r, slot] += value * D[r, a, r, b]
        end
        potential = radial_multipole(ops, L) * charge
        for (M, entries) in zip(-L:L, entries_by_M), (a, b, value) in entries, r in 1:nradial
            scale = 4 * pi / (2 * L + 1) * (isodd(M) ? -1.0 : 1.0)
            direct[r, a, r, b] += scale * value * potential[r, -M + L + 1]
        end
    end

    matrix = reshape(direct, size(density))
    return 0.5 .* (matrix .+ transpose(matrix))
end
