"""
    density_matrix(C)

The density matrix C Cᵀ of the occupied orbitals in the columns of `C`. A vector is one orbital.
"""
function density_matrix(coefficients::AbstractVector{<:Real})
    orbitals = Vector{Float64}(coefficients)
    density = orbitals * transpose(orbitals)
    return 0.5 .* (density .+ transpose(density))
end

function density_matrix(coefficients::AbstractMatrix{<:Real})
    occupied = Matrix{Float64}(coefficients)
    density = occupied * transpose(occupied)
    return 0.5 .* (density .+ transpose(density))
end

function _validate_spin_density(ops::AtomicIDAOperators, density::AbstractMatrix{<:Real}, name::AbstractString)
    size(density) == size(ops.one_body.hamiltonian) ||
        throw(DimensionMismatch("$(name) must have size $(size(ops.one_body.hamiltonian))"))
    result = Matrix{Float64}(density)
    maximum(abs, result - transpose(result)) < 1.0e-6 || throw(ArgumentError("$name must be symmetric"))
    largest = eigmax(Symmetric(result))
    largest < 1.01 || throw(ArgumentError("an orbital of $name holds $largest electrons, but there is room for one of each spin. " *
        "Take the density of one spin, from orthonormal orbitals"))
    return result
end

function _validate_occupation_count(norbitals::Int, nocc::Integer, name::AbstractString)
    nocc >= 0 || throw(ArgumentError("$(name) must be nonnegative"))
    nocc <= norbitals || throw(ArgumentError("$(name) cannot exceed the orbital dimension"))
    return Int(nocc)
end

function _occupied_columns(coefficients::AbstractMatrix{<:Real}, nocc::Int)
    return nocc == 0 ? coefficients[:, 1:0] : coefficients[:, 1:nocc]
end

function _diagonalize_fock(fock::AbstractMatrix{<:Real}, nocc::Int)
    eig = eigen(Hermitian(Matrix{Float64}(fock)))
    occupied = _occupied_columns(eig.vectors, nocc)
    density = density_matrix(occupied)
    return (
        fock = Matrix{Float64}(fock),
        orbital_energies = Vector{Float64}(real(eig.values)),
        coefficients = Matrix{Float64}(eig.vectors),
        occupied_coefficients = Matrix{Float64}(occupied),
        density = density,
    )
end

"""
    uhf_energy(operators::AtomicIDAOperators, density_alpha, density_beta)

The energy of an atom for the density matrices A and B of the two spins,

    E = tr h(A + B) + ½ tr J[A + B](A + B) − ½ tr K[A]A − ½ tr K[B]B,

with J from [`direct_matrix`](@ref) and K from [`exchange_matrix`](@ref).
"""
function uhf_energy(
    ops::AtomicIDAOperators,
    density_alpha::AbstractMatrix{<:Real},
    density_beta::AbstractMatrix{<:Real},
)
    density_alpha_matrix = _validate_spin_density(ops, density_alpha, "density_alpha")
    density_beta_matrix = _validate_spin_density(ops, density_beta, "density_beta")

    total_density = density_alpha_matrix + density_beta_matrix
    one_body = ops.one_body.hamiltonian
    direct = direct_matrix(ops, total_density)
    exchange_alpha = exchange_matrix(ops, density_alpha_matrix)
    exchange_beta = exchange_matrix(ops, density_beta_matrix)

    return sum(one_body .* total_density) +
           0.5 * sum(direct .* total_density) -
           0.5 * sum(exchange_alpha .* density_alpha_matrix) -
           0.5 * sum(exchange_beta .* density_beta_matrix)
end

"""
    uhf_step(operators::AtomicIDAOperators, density_alpha, density_beta; nalpha, nbeta)

One step of [`uhf_scf`](@ref) without damping: makes the Fock matrices of the two densities, fills the `nalpha` and `nbeta` lowest orbitals,
and returns the new densities with the Fock matrices and the change of the densities.
"""
function uhf_step(
    ops::AtomicIDAOperators,
    density_alpha::AbstractMatrix{<:Real},
    density_beta::AbstractMatrix{<:Real};
    nalpha::Int,
    nbeta::Int,
)
    density_alpha_matrix = _validate_spin_density(ops, density_alpha, "density_alpha")
    density_beta_matrix = _validate_spin_density(ops, density_beta, "density_beta")
    norbitals = size(ops.one_body.hamiltonian, 1)
    nalpha = _validate_occupation_count(norbitals, nalpha, "nalpha")
    nbeta = _validate_occupation_count(norbitals, nbeta, "nbeta")

    fock_alpha = _fock_of_one_spin(ops, density_alpha_matrix, density_beta_matrix)
    fock_beta = _fock_of_one_spin(ops, density_beta_matrix, density_alpha_matrix)
    alpha_solution = _diagonalize_fock(fock_alpha, nalpha)
    beta_solution = _diagonalize_fock(fock_beta, nbeta)

    residual_alpha = norm(alpha_solution.density - density_alpha_matrix, Inf)
    residual_beta = norm(beta_solution.density - density_beta_matrix, Inf)
    residual = max(residual_alpha, residual_beta)
    energy = uhf_energy(ops, alpha_solution.density, beta_solution.density)

    return (
        density_alpha = alpha_solution.density,
        density_beta = beta_solution.density,
        fock_alpha = alpha_solution.fock,
        fock_beta = beta_solution.fock,
        coefficients_alpha = alpha_solution.coefficients,
        coefficients_beta = beta_solution.coefficients,
        occupied_coefficients_alpha = alpha_solution.occupied_coefficients,
        occupied_coefficients_beta = beta_solution.occupied_coefficients,
        orbital_energies_alpha = alpha_solution.orbital_energies,
        orbital_energies_beta = beta_solution.orbital_energies,
        energy = energy,
        residual_alpha = residual_alpha,
        residual_beta = residual_beta,
        residual = residual,
    )
end

# The densities to start from. They come from a round atom: every shell holds its electrons evenly, and an electron feels h and the field of
# all the others. Without that field 2s and 2p lie at the same energy, and lithium ends with a 2p electron.
#
# A small term then splits each shell into real orbitals, in the opposite order for the other spin. So rounding does not choose the orbitals of
# a partly filled shell, and electrons of different spin avoid the same one.
function _initial_uhf_densities(ops::AtomicIDAOperators, nalpha::Int, nbeta::Int)
    h, channels, electrons = ops.one_body.hamiltonian, ops.one_body.channels.channel_data, nalpha + nbeta
    nradial = length(channel_range(ops, 1))
    field, highest = zeros(nradial), 0.0
    for _ in 1:20
        levels = Tuple{Float64,Vector{Float64}}[]
        for range in channel_range.(Ref(ops), eachindex(channels))
            energies, orbitals = eigen(Symmetric(h[range, range] + Diagonal(field)))
            append!(levels, zip(energies, [abs2.(orbital) for orbital in eachcol(orbitals)]))
        end
        sort!(levels; by = first)
        charges, left = zeros(nradial), electrons
        while left > 0
            highest = first(levels[1])
            shell = findall(level -> first(level) <= highest + 1e-6abs(highest), levels)
            filled = min(left, 2length(shell))
            charges .+= filled / length(shell) .* sum(last, levels[shell])
            left -= filled
            deleteat!(levels, shell)
        end
        field = (field + (1 - 1 / max(electrons, 1)) .* (radial_multipole(ops, 0) * charges)) / 2
    end

    split = [a.l == b.l ? (a.m == b.m) * abs(a.m) + (a.m == -b.m) / 4 : 0.0 for a in channels, b in channels]
    term = 0.01abs(highest) .* kron(split, Matrix(1.0I, nradial, nradial))
    round_atom = h + Diagonal(repeat(field, length(channels)))
    return map((nalpha => term, nbeta => -term)) do (count, term)
        density_matrix(_occupied_columns(eigen(Symmetric(round_atom + term)).vectors, count))
    end
end

# Whether a shell with l = 2 or more holds only a part of the electrons that it can take. A little d in an s orbital does not count.
# In the 3d metals 3d, 4s and 4p lie close together, and the start does not always put the right number of electrons into each.
function _open_d_shell(ops::AtomicIDAOperators, density)
    held = Dict{Int,Float64}()
    for orbital in orbitals(ops)
        l = orbital.channel.l
        held[l] = get(held, l, 0.0) + density[orbital.index, orbital.index]
    end
    return any(l >= 2 && abs(electrons / (2l + 1) - round(electrons / (2l + 1))) > 0.02 for (l, electrons) in held)
end

"""
    uhf_scf(operators::AtomicIDAOperators; nalpha, nbeta, maxiter=200, damping=0.25, tol=1e-8, start=nothing)

Unrestricted Hartree–Fock for an atom with `nalpha` electrons of one spin and `nbeta` of the other. It starts from a round atom, in which
each shell holds its electrons evenly. In each step it fills the lowest orbitals and keeps the part `damping` of the old densities, or more
if that gives a lower energy. It stops when the energy and the densities change by less than `tol`. From N on, rounding does not allow a
`tol` much below 1e-8. `start` replaces the round atom by densities of your own, one matrix for each spin.

**Look at `converged` in the result.** The call does not stop with an error if the iteration did not converge. Other fields are
`energy`, `density_alpha`, `occupied_coefficients_alpha`, `orbital_energies_alpha`, `fock_alpha`, the same with `beta`, and `iterations`.

An atom with a partly filled p shell, such as C or O, is not round and needs `lmax = 3`. With a partly filled d shell, as in Ti, the calculation
can end in an excited state, and it prints a warning. For Be and Ca it keeps the closed shells, although states with different densities for
the two spins lie 0.3 and 0.1 mHa lower.

```julia
stretch = AsinhMapping(c = 0.1, s = 0.2)
radial = build_basis(RadialBasisSpec(:G10; rmax = 20.0, mapping = stretch))
matrices = atomic_operators(radial, radial_quadrature(radial); Z = 2.0, lmax = 0)
helium = uhf_scf(atomic_ida_operators(matrices; lmax = 0); nalpha = 1, nbeta = 1)
helium.converged, helium.energy                       # true, -2.86168 Ha
```
"""
function uhf_scf(
    ops::AtomicIDAOperators;
    nalpha::Int,
    nbeta::Int,
    maxiter::Int = 200,
    damping::Real = 0.25,
    tol::Real = 1.0e-8,
    start = nothing,
)
    norbitals = size(ops.one_body.hamiltonian, 1)
    nalpha = _validate_occupation_count(norbitals, nalpha, "nalpha")
    nbeta = _validate_occupation_count(norbitals, nbeta, "nbeta")
    maxiter >= 1 || throw(ArgumentError("uhf_scf requires maxiter >= 1"))
    0 <= damping < 1 || throw(ArgumentError("uhf_scf requires 0 <= damping < 1"))
    tol > 0 || throw(ArgumentError("uhf_scf requires tol > 0"))

    density_alpha, density_beta = start === nothing ? _initial_uhf_densities(ops, nalpha, nbeta) :
        (_validate_spin_density(ops, start[1], "start[1]"), _validate_spin_density(ops, start[2], "start[2]"))
    fock_alpha = _fock_of_one_spin(ops, density_alpha, density_beta)
    fock_beta = _fock_of_one_spin(ops, density_beta, density_alpha)
    one_body = ops.one_body.hamiltonian
    energy = (dot(one_body + fock_alpha, density_alpha) + dot(one_body + fock_beta, density_beta)) / 2
    energies = Float64[]
    residuals = Float64[]
    energy_change = Inf
    converged = false
    iterations = 0

    for iteration in 1:maxiter
        iterations = iteration
        new_alpha = _diagonalize_fock(fock_alpha, nalpha).density
        new_beta = _diagonalize_fock(fock_beta, nbeta).density
        change_alpha, change_beta = new_alpha - density_alpha, new_beta - density_beta
        fock_change_alpha = _fock_of_one_spin(ops, new_alpha, new_beta) - fock_alpha
        fock_change_beta = _fock_of_one_spin(ops, new_beta, new_alpha) - fock_beta

        # With the part x of the change the energy is E + slope x + curvature x^2. Take the x with the lowest energy, at most 1 - damping. So
        # the energy does not rise, and the iteration cannot run in circles (Cances and Le Bris, 2000). Slopes below 1e-12 of the energy count
        # as rounding, so a rise of that size is possible.
        slope = dot(fock_alpha, change_alpha) + dot(fock_beta, change_beta)
        curvature = (dot(fock_change_alpha, change_alpha) + dot(fock_change_beta, change_beta)) / 2
        part = -slope > 1e-12abs(energy) && curvature > 0 ? min(-slope / 2curvature, 1 - damping) : 1 - damping
        density_alpha += part * change_alpha
        density_beta += part * change_beta
        fock_alpha += part * fock_change_alpha
        fock_beta += part * fock_change_beta

        change = max(norm(change_alpha, Inf), norm(change_beta, Inf))
        energy = (dot(one_body + fock_alpha, density_alpha) + dot(one_body + fock_beta, density_beta)) / 2
        energy_change = isempty(energies) ? Inf : abs(energy - energies[end])
        push!(energies, energy)
        push!(residuals, part * change)
        if change <= tol && energy_change <= tol
            converged = true
            break
        end
    end

    final_alpha = _fock_of_one_spin(ops, density_alpha, density_beta)
    final_beta = _fock_of_one_spin(ops, density_beta, density_alpha)
    alpha_solution = _diagonalize_fock(final_alpha, nalpha)
    beta_solution = _diagonalize_fock(final_beta, nbeta)
    final_energy = uhf_energy(ops, density_alpha, density_beta)

    if _open_d_shell(ops, density_alpha) || _open_d_shell(ops, density_beta)
        @warn "A d or f shell is partly filled. The calculation may have ended in an excited state, so compare the energy with a known " *
            "one. Another `damping` can lead to another state." energy = final_energy converged
    end

    return (
        density_alpha = density_alpha,
        density_beta = density_beta,
        fock_alpha = final_alpha,
        fock_beta = final_beta,
        coefficients_alpha = alpha_solution.coefficients,
        coefficients_beta = beta_solution.coefficients,
        occupied_coefficients_alpha = alpha_solution.occupied_coefficients,
        occupied_coefficients_beta = beta_solution.occupied_coefficients,
        orbital_energies_alpha = alpha_solution.orbital_energies,
        orbital_energies_beta = beta_solution.orbital_energies,
        energy = final_energy,
        energies = energies,
        residuals = residuals,
        energy_change = energy_change,
        iterations = iterations,
        converged = converged,
    )
end
