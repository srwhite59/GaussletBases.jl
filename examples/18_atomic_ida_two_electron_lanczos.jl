using GaussletBases
using LinearAlgebra

Z = 2.0
s = 2.0
lmax = 1

rb = build_basis(RadialBasisSpec(:G10;
    rmax = 5.0,
    mapping = AsinhMapping(c = s / (2Z), s = s),
))

grid = radial_quadrature(rb; accuracy = :medium)
radial_ops = atomic_operators(rb, grid; Z = Z, lmax = lmax)
ida = atomic_ida_operators(radial_ops; lmax = lmax)
problem = atomic_ida_two_electron_problem(ida)

orbital_overlap_error = norm(problem.orbital_overlap - Matrix{Float64}(I, size(problem.orbital_overlap)...), Inf)
two_electron_overlap_error = norm(problem.overlap - Matrix{Float64}(I, size(problem.overlap)...), Inf)
result = lanczos_ground_state(problem; krylovdim = 600, maxiter = 600, tol = 1.0e-7)
result.converged || error("the Lanczos iteration did not converge; allow more steps with krylovdim and maxiter")

# With p functions both electrons can change their harmonics, and stay apart better. Compare with the s functions alone.
s_functions = findall(orbital -> orbital.channel.l == 0, orbitals(ida))
s_energy = ground_state_energy(atomic_ida_two_electron_problem(ida; orbital_indices = s_functions))

println("Helium in a small basis: the lowest state of both electrons for this h and V")
println("harmonics: ", ida.one_body.channels)
println("radial functions for each harmonic: ", length(rb))
println("spatial orbitals: ", length(orbitals(problem)))
println("two-electron product states: ", length(two_electron_states(problem)))
println("Hamiltonian size: ", size(problem.hamiltonian))
println("orbital overlap error: ", orbital_overlap_error)
println("two-electron overlap error: ", two_electron_overlap_error)
println("Lanczos iterations: ", result.iterations)
println("Lanczos residual: ", result.residual)
println("ground-state energy with s functions alone: ", s_energy, " Ha")
println("ground-state energy with s and p functions: ", result.value, " Ha")
