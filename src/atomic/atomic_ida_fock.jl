"""
    fock_matrix(operators::AtomicIDAOperators, density)

h + J − K, both from the same density. This is the Fock matrix of electrons that all have the same spin. For an atom with both spins use
[`fock_matrix_alpha`](@ref) and [`fock_matrix_beta`](@ref).
"""
function fock_matrix(ops::AtomicIDAOperators, density::AbstractMatrix{<:Real})
    size(density) == size(ops.one_body.hamiltonian) ||
        throw(DimensionMismatch("density matrix must have size $(size(ops.one_body.hamiltonian))"))

    one_body = ops.one_body.hamiltonian
    direct = direct_matrix(ops, density)
    exchange = exchange_matrix(ops, density)
    fock = one_body + direct - exchange
    return 0.5 .* (fock .+ transpose(fock))
end

"""
    fock_matrix_alpha(operators::AtomicIDAOperators, density_alpha, density_beta)

The Fock matrix h + J[A + B] − K[A] for the electrons of the first spin. A and B are the density matrices of the two spins.
"""
function fock_matrix_alpha(
    ops::AtomicIDAOperators,
    density_alpha::AbstractMatrix{<:Real},
    density_beta::AbstractMatrix{<:Real},
)
    size(density_alpha) == size(ops.one_body.hamiltonian) ||
        throw(DimensionMismatch("density_alpha must have size $(size(ops.one_body.hamiltonian))"))
    size(density_beta) == size(ops.one_body.hamiltonian) ||
        throw(DimensionMismatch("density_beta must have size $(size(ops.one_body.hamiltonian))"))

    total_density = Matrix{Float64}(density_alpha) + Matrix{Float64}(density_beta)
    fock = ops.one_body.hamiltonian + direct_matrix(ops, total_density) - exchange_matrix(ops, density_alpha)
    return 0.5 .* (fock .+ transpose(fock))
end

"""
    fock_matrix_beta(operators::AtomicIDAOperators, density_alpha, density_beta)

The Fock matrix h + J[A + B] − K[B] for the electrons of the second spin. A and B are the density matrices of the two spins.
"""
function fock_matrix_beta(
    ops::AtomicIDAOperators,
    density_alpha::AbstractMatrix{<:Real},
    density_beta::AbstractMatrix{<:Real},
)
    size(density_alpha) == size(ops.one_body.hamiltonian) ||
        throw(DimensionMismatch("density_alpha must have size $(size(ops.one_body.hamiltonian))"))
    size(density_beta) == size(ops.one_body.hamiltonian) ||
        throw(DimensionMismatch("density_beta must have size $(size(ops.one_body.hamiltonian))"))

    total_density = Matrix{Float64}(density_alpha) + Matrix{Float64}(density_beta)
    fock = ops.one_body.hamiltonian + direct_matrix(ops, total_density) - exchange_matrix(ops, density_beta)
    return 0.5 .* (fock .+ transpose(fock))
end
