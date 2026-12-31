# h + J[both spins] - K[this spin], for densities that are already checked.
function _fock_of_one_spin(ops::AtomicIDAOperators, this::Matrix{Float64}, other::Matrix{Float64})
    fock = ops.one_body.hamiltonian + direct_matrix(ops, this + other) - exchange_matrix(ops, this)
    return 0.5 .* (fock .+ transpose(fock))
end

"""
    fock_matrix(operators::AtomicIDAOperators, density)

h + J − K, both from the same density. This is the Fock matrix of electrons that all have the same spin. For an atom with both spins use
[`fock_matrix_alpha`](@ref) and [`fock_matrix_beta`](@ref). No orbital can hold more than one electron of a spin. The call stops at 1.01 electrons
or more, as in the density of both spins of a closed shell.
"""
function fock_matrix(ops::AtomicIDAOperators, density::AbstractMatrix{<:Real})
    checked = _validate_spin_density(ops, density, "density")
    return _fock_of_one_spin(ops, checked, zero(checked))
end

"""
    fock_matrix_alpha(operators::AtomicIDAOperators, density_alpha, density_beta)

The Fock matrix h + J[A + B] − K[A] for the electrons of the first spin. A and B are the density matrices of the two spins.
"""
function fock_matrix_alpha(ops::AtomicIDAOperators, density_alpha::AbstractMatrix{<:Real}, density_beta::AbstractMatrix{<:Real})
    return _fock_of_one_spin(ops, _validate_spin_density(ops, density_alpha, "density_alpha"), _validate_spin_density(ops, density_beta, "density_beta"))
end

"""
    fock_matrix_beta(operators::AtomicIDAOperators, density_alpha, density_beta)

The Fock matrix h + J[A + B] − K[B] for the electrons of the second spin. A and B are the density matrices of the two spins.
"""
function fock_matrix_beta(ops::AtomicIDAOperators, density_alpha::AbstractMatrix{<:Real}, density_beta::AbstractMatrix{<:Real})
    return _fock_of_one_spin(ops, _validate_spin_density(ops, density_beta, "density_beta"), _validate_spin_density(ops, density_alpha, "density_alpha"))
end
