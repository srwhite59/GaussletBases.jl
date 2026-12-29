# Hartree-Fock with a two-index interaction, for the tests of published numbers.
#
# In an orthonormal gausslet basis the interaction is V_ij, already divided by the integrals of the functions. With n
# doubly occupied orbitals C, the density matrix P = C C' and the occupations p_i = P_ii, the energy is
#     E = 2 sum(P .* h) + 2 p' V p - sum(V .* P .^ 2).
# These loops are written here, and not taken from the library, so that a test does not rest on the library's own solver.

using LinearAlgebra

_lowest_orbitals(F, n) = eigen(Symmetric((F + F') / 2), 1:n).vectors

"Mix the last Fock matrices so that their errors F P - P F cancel as well as possible (Pulay's DIIS)."
function _mixed_fock!(focks, errors, F, commutator; keep = 8)
    push!(focks, F); push!(errors, commutator)
    length(focks) > keep && (popfirst!(focks); popfirst!(errors))
    m = length(focks)
    equations = [i <= m && j <= m ? dot(errors[i], errors[j]) : Float64(i != j) for i in 1:m+1, j in 1:m+1]
    c = pinv(equations) * [zeros(m); 1.0]
    return sum(c[i] * focks[i] for i in 1:m)
end

"""
    closed_shell_hartree_fock(h, V, pairs; start) -> (energy, orbitals, orbital_energies)

Restricted Hartree-Fock energy without the nuclear repulsion. It starts from the lowest eigenvectors of `h` unless `start`
gives orbitals, and stops with an error if it does not converge.
"""
function closed_shell_hartree_fock(h, V, pairs; start = _lowest_orbitals(h, pairs), tolerance = 1.0e-8, steps = 200)
    C, focks, errors = start, Matrix{Float64}[], Matrix{Float64}[]
    for _ in 1:steps
        P = C * C'
        p = diag(P)
        F = h + Diagonal(2 * (V * p)) - V .* P
        commutator = F * P - P * F
        if norm(commutator) < tolerance
            energies = eigvals(Symmetric(C' * F * C))
            return (; energy = 2 * dot(P, h) + 2 * dot(p, V * p) - dot(P, V .* P), orbitals = C, orbital_energies = energies)
        end
        C = _lowest_orbitals(_mixed_fock!(focks, errors, F, commutator), pairs)
    end
    error("Hartree-Fock did not converge in $steps steps")
end

"""
    closed_shell_atom_hartree_fock(radial, filled) -> energy

Restricted Hartree-Fock energy of an atom with `filled[l + 1]` closed shells for each l = 0, 1, from its radial matrices alone. The sums
over the angles leave the squares of the 3j symbols (l l' k; 0 0 0).
"""
function closed_shell_atom_hartree_fock(radial, filled; tolerance = 1.0e-8, steps = 200)
    squares = Dict((0, 0) => (0 => 1.0,), (0, 1) => (1 => 1/3,), (1, 0) => (1 => 1/3,), (1, 1) => (0 => 1/3, 2 => 2/15))
    momenta, V, n = 0:length(filled)-1, radial.multipole_data, size(radial.kinetic, 1)
    h = [radial.kinetic + radial.nuclear + radial.centrifugal_data[l+1] for l in momenta]
    orbitals, focks, errors = _lowest_orbitals.(h, filled), Matrix{Float64}[], Matrix{Float64}[]
    for _ in 1:steps
        P = [C * C' for C in orbitals]
        potential = Diagonal(V[1] * sum(2 * (2l + 1) * diag(P[l+1]) for l in momenta))
        F = [h[l+1] + potential - sum((2m + 1) * c * P[m+1] .* V[k+1] for m in momenta for (k, c) in squares[(l, m)]) for l in momenta]
        commutator = reduce(hcat, [A * D - D * A for (A, D) in zip(F, P)])
        norm(commutator) < tolerance && return sum((2l + 1) * dot(P[l+1], h[l+1] + F[l+1]) for l in momenta)
        mixed = _mixed_fock!(focks, errors, reduce(hcat, F), commutator)
        orbitals = [_lowest_orbitals(mixed[:, (1:n) .+ n * l], filled[l+1]) for l in momenta]
    end
    error("Hartree-Fock did not converge in $steps steps")
end

"""
    lowest_closed_shell_energy(h, V, C) -> energy

Go downhill in the energy from the doubly occupied orbitals `C`, by conjugate gradients. The iteration of
`closed_shell_hartree_fock` wanders if the energy hardly depends on some rotation of the orbitals. This finds the minimum.
"""
function lowest_closed_shell_energy(h, V, C; tolerance = 2.0e-6, steps = 1000)
    function energy_and_field(C)
        P = C * C'
        FC = h * C + Diagonal(2 * (V * diag(P))) * C - (V .* P) * C
        return dot(C, h * C + FC), FC
    end
    function move(C, direction, t)
        D = C + t * direction
        D = D * inv(sqrt(Symmetric(D' * D)))
        return (t, D, energy_and_field(D)...)
    end
    P = C * C'
    levels, U = eigen(Symmetric(h + Diagonal(2 * (V * diag(P))) - V .* P))
    energy, FC = energy_and_field(C)
    direction, old, product, step = zero(C), zero(C), 1.0, 1.0
    for _ in 1:steps
        gradient = FC - C * (C' * FC)
        norm(gradient) < tolerance && return energy
        # Divide each part of the gradient by the distance between its level and the occupied one.
        e, X = eigen(Symmetric(C' * FC))
        divided = U * ((U' * gradient * X) ./ max.(levels .- e', 0.15)) * X'
        divided -= C * (C' * divided)
        mixing = max(0.0, dot(divided, gradient - old) / product)
        product, old = dot(divided, gradient), gradient
        direction = mixing * (direction - C * (C' * direction)) - divided
        dot(direction, gradient) < 0 || (direction = -divided)
        # Try the last step, and the lowest point of the parabola through what is then known.
        slope = 4 * dot(direction, gradient)
        first = move(C, direction, step)
        bend = (first[3] - energy - slope * step) / step^2
        second = move(C, direction, bend > 0 ? clamp(-slope / 2bend, 0.05, 3.0) : min(2step, 3.0))
        t, D, lower, FD = first[3] < second[3] ? first : second
        if lower < energy
            C, energy, FC, step = D, lower, FD, t
        else
            step, direction = 0.3step, zero(C)
        end
    end
    error("The descent did not reach a minimum in $steps steps")
end

"""
    unrestricted_hartree_fock(h, V, up, down) -> energy

Unrestricted Hartree-Fock energy without the nuclear repulsion. The columns of `up` and `down` are the orbitals to start from.
"""
function unrestricted_hartree_fock(h, V, up, down; tolerance = 1.0e-7, steps = 200)
    N, orbitals, focks, errors = size(h, 1), [up, down], Matrix{Float64}[], Matrix{Float64}[]
    for _ in 1:steps
        P = [C * C' for C in orbitals]
        potential = Diagonal(V * (diag(P[1]) + diag(P[2])))
        F = [h + potential - V .* D for D in P]
        commutator = reduce(hcat, [A * D - D * A for (A, D) in zip(F, P)])
        norm(commutator) < tolerance && return sum(dot(D, h + A) for (A, D) in zip(F, P)) / 2
        mixed = _mixed_fock!(focks, errors, reduce(hcat, F), commutator)
        orbitals = [_lowest_orbitals(mixed[:, (1:N) .+ N * (s - 1)], size(orbitals[s], 2)) for s in 1:2]
    end
    error("Hartree-Fock did not converge in $steps steps")
end
