# "Beyond CCSD(T)": the bare Ne bases with 18 radial shells. On every shell the angular functions have exact moments up to l = 2 or
# more, so all three grids give the Hartree-Fock energy of spherical harmonics with the same radial functions. The energy is the
# value stored with the paper's Hamiltonians of 216 and 576 functions, whose radial integrals came from a program of their own.
# The larger bases of this paper, with orbitals and the correction X, are those of the pair correction: see atoms_of_the_pair_correction.jl.

@testset "Beyond CCSD(T): bare Ne bases" begin
    Z = 10
    basis = build_basis(radial_boundary_prototype(:paper_parity_g10_k6_x2);
        mapping = AsinhMapping(c = 0.16, s = 0.5), rmax = 15.0, rmax_count_policy = :legacy_strict_trim)
    radial = atomic_operators(basis, radial_quadrature(basis); Z, lmax = 6)
    radii = radial.shell_centers_r
    @test length(radii) == 18
    points(name) = coiflet_angular_profile(name)
    valence(shell) = 7 <= shell <= 14
    for (N, profiles) in (
            (216, fill(points("Ih_12"), 18)),
            (312, [points(valence(shell) ? "McLaren_24" : "Ih_12") for shell in 1:18]),
            (576, fill(points("Ih_32"), 18)))
        assembly = build_atomic_shell_local_angular_assembly(radii, profiles)
        atom = build_atomic_injected_angular_hfdmrg_payload(build_atomic_injected_angular_one_body_benchmark(radial, assembly); nup = 5, ndn = 5)
        @test size(atom.hamiltonian, 1) == N
        result = closed_shell_hartree_fock(Matrix(atom.hamiltonian), Matrix(atom.interaction), 5)
        @test result.energy ≈ -128.544662855440 atol = 1.0e-9 rtol = 0
    end
end
