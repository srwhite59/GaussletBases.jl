# "Angular Gausslets Revisited": restricted Hartree-Fock for Ne with quadrature alignment. The exact moments and Coulomb integrals of
# that paper are tested in test/driver_public/angular_fixed_radial_sequence_runtests.jl.

# Energy and spread of the three 2p orbital energies, with the same angular functions on every radial shell.
function _ne_with_angular_functions(radial, profile)
    n = length(radial.shell_centers_r)
    assembly = build_atomic_shell_local_angular_assembly(radial.shell_centers_r, fill(profile, n))
    atom = build_atomic_injected_angular_hfdmrg_payload(build_atomic_injected_angular_one_body_benchmark(radial, assembly); nup = 5, ndn = 5)
    result = closed_shell_hartree_fock(Matrix(atom.hamiltonian), Matrix(atom.interaction), 5)
    return size(atom.hamiltonian, 1), result.energy, maximum(result.orbital_energies[3:5]) - minimum(result.orbital_energies[3:5])
end

@testset "Angular Gausslets Revisited: Hartree-Fock energies of Ne" begin
    Z = 10
    radial_operators(s, rmax; options...) = begin
        basis = build_basis(RadialBasisSpec(:G10; rmax, mapping = AsinhMapping(c = s / (2Z), s = s), rmax_count_policy = :legacy_strict_trim, options...))
        atomic_operators(basis, radial_quadrature(basis); Z, lmax = 6)
    end

    # The example with 12 aligned points on each of 38 shells.
    dimension, energy, _ = _ne_with_angular_functions(radial_operators(0.20, 9.0), coiflet_angular_profile("Ih_12"))
    @test dimension == 456
    @test energy ≈ -128.54709807 atol = 1.0e-8 rtol = 0

    # The table for 21 radial functions: energy against the one with spherical harmonics, and spread of the 2p energies, in microhartree.
    # The energy with spherical harmonics is that of a separate program with accurate radial integrals. The paper's -128.5460448678 used
    # sums over a grid and is 67 microhartree higher. The differences in the table do not change.
    radial = radial_operators(0.45, 15.0; tails = 4, odd_even_kmax = 4)
    spherical = uhf_scf(atomic_ida_operators(radial; lmax = 1); nalpha = 5, nbeta = 5, maxiter = 400, damping = 0.3, tol = 1.0e-10)
    @test spherical.energy ≈ -128.5461115626 atol = 2.0e-9 rtol = 0
    starting(N) = shell_local_angular_profile(N)
    for (profile, N, difference, spread) in (
            (starting(15), 315, 11499, 2280), (starting(32), 672, -4.60, 0.001), (starting(50), 1050, 8.38, 203.7),
            (coiflet_angular_profile("Ih_12"), 252, 0, 0), (coiflet_angular_profile("Ih_32"), 672, 0, 0))
        dimension, energy, splitting = _ne_with_angular_functions(radial, profile)
        @test dimension == N
        @test 1e6 * (energy - spherical.energy) ≈ difference atol = max(0.006, 5.0e-5 * abs(difference))
        @test 1e6 * splitting ≈ spread atol = max(0.01, 5.0e-4 * spread)
    end
end
