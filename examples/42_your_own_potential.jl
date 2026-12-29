# One electron in potentials of your own.
#
# A nested gausslet basis gives the matrix of any potential U(x, y, z), and the matrices of x, y and z. Here one electron
# moves in a harmonic trap, near a screened nucleus, and near a proton in an electric field. The exact numbers are known.
using GaussletBases
using LinearAlgebra

system = (; atom_symbols = ["H"], nuclear_charges = [1.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 0)
basis = (; core_spacing = 0.3, radius = 10.0, q = 5)
functions = cartesian_base_working_basis(system; basis)
hamiltonian = cartesian_base_hamiltonian(system; basis)
kinetic = hamiltonian.kinetic
println(size(kinetic, 1), " functions. The one at the nucleus has its center at ", round.(centers(functions)[argmin(
    norm.(eachrow(centers(functions)))), :], digits = 10))

lowest(H) = eigvals(Symmetric(H))[1]
in_potential(U) = lowest(kinetic + potential_matrix(functions, U))

trap = in_potential((x, y, z) -> (x^2 + y^2 + z^2) / 2)
println("harmonic trap r²/2:          ", trap, " Ha, exact 1.5")

screened = in_potential((x, y, z) -> (r = sqrt(x^2 + y^2 + z^2); -exp(-r / 10) / r))
println("screened nucleus −e^(−r/10)/r: ", screened, " Ha, exact −0.40705803")

# In a weak field F along z the energy falls by α F²/2. The polarizability α of H is 9/2 bohr³.
H = one_body_hamiltonian(hamiltonian)
z = position_matrices(functions).z
field = 0.002
polarizability = -(lowest(H + field * z) + lowest(H - field * z) - 2lowest(H)) / field^2
println("polarizability of H:         ", polarizability, " bohr³, exact 4.5")
