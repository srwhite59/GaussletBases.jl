# Lithium hydride from h and V alone: Hartree-Fock, and then the correlation energy to second order (MP2).
# It shows how a method for many electrons becomes short when V has two indices. Replace the last part by a method of your own.
# Lengths are in bohr and energies in hartree.
using GaussletBases
using LinearAlgebra
set_timing_live!(false)

nuclei = (; atom_symbols = ["Li", "H"], nuclear_charges = [3.0, 1.0],
            atom_locations = [(0.0, 0.0, 0.0), (0.0, 0.0, 3.015)], nup = 2, ndn = 2)
molecule = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 5),
    supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1))
h = Matrix(one_body_hamiltonian(molecule.hamiltonian))
V = Matrix(molecule.hamiltonian.electron_electron_ida)
E_nuclei = nuclear_repulsion(molecule.hamiltonian)

# Hartree-Fock. D is the density matrix of one spin: the repulsion of the whole density is a vector, and exchange is V .* D.
# `pairs` is the number of orbitals that hold two electrons.
function closed_shell_hartree_fock(h, V, pairs)
    F = h
    for step in 1:200
        occupied = eigen(Symmetric(F), 1:pairs).vectors
        D = occupied * occupied'
        F = h + Diagonal(2 * V * diag(D)) - V .* D
        energy = dot(D, h + F)
        if norm(F * occupied - occupied * (occupied' * F * occupied)) < 1e-7
            levels, C = eigen(Symmetric(F))
            abs(det(C[:, 1:pairs]' * occupied)) > 0.999 || error("Hartree-Fock stopped in a state whose occupied orbitals are not the lowest ones")
            return (; energy, levels, C)
        end
        F -= 0.5 * D                            # lowers the occupied orbitals for the next step only: the steps get smaller
    end
    error("Hartree-Fock did not converge")
end

# MP2. The products of an occupied orbital i and an empty one a are densities on the functions, so the integrals (ia|jb) are P' V P.
function mp2(V, levels, C, pairs)
    n = length(levels)
    filled, empty = 1:pairs, pairs+1:n
    P = reduce(hcat, C[:, i] .* C[:, empty] for i in filled)
    J = reshape(P' * V * P, n - pairs, pairs, n - pairs, pairs)          # J[a, i, b, j] = (ia|jb)
    return sum(J[a, i, b, j] * (2 * J[a, i, b, j] - J[b, i, a, j]) / (levels[i] + levels[j] - levels[pairs+a] - levels[pairs+b])
        for a in 1:n-pairs, i in filled, b in 1:n-pairs, j in filled)
end

hf = closed_shell_hartree_fock(h, V, 2)
correlation = mp2(V, hf.levels, hf.C, 2)
println(size(h, 1), " functions")
println("Hartree-Fock: ", round(hf.energy + E_nuclei; digits = 5), " Ha")
println("MP2 adds:     ", round(1000 * correlation; digits = 2), " mHa")
println("Together:     ", round(hf.energy + E_nuclei + correlation; digits = 5), " Ha")
