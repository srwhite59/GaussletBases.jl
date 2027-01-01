"""
    exchange_matrix(operators::AtomicIDAOperators, density)

The exchange matrix K for the electrons of one spin with the density matrix `density`. The page [The exchange matrix of an atom](@ref) has
the formula.
"""
function exchange_matrix(ops::AtomicIDAOperators, density::AbstractMatrix{<:Real})
    D = _density_by_harmonics(ops, density)
    exchange = zeros(Float64, size(D))
    radial_matrices = [radial_multipole(ops, L) for L in 0:gaunt_Lmax(ops.gaunt_table)]
    sectors = ops.angular_sectors

    for r in axes(D, 1), s in axes(D, 3), (group, pairs) in enumerate(sectors.exchange_pairs)
        x = Float64[D[r, a, s, b] for (a, b) in pairs]
        y = zeros(Float64, length(pairs))
        for (radial, angular) in zip(radial_matrices, sectors.exchange_matrices)
            radial[r, s] == 0.0 || (y .+= radial[r, s] .* (angular[group] * x))
        end
        for ((a, b), value) in zip(pairs, y)
            exchange[r, a, s, b] = value
        end
    end

    matrix = reshape(exchange, size(density))
    return 0.5 .* (matrix .+ transpose(matrix))
end
