# "Angular Gausslets Revisited": two electrons on a sphere, and restricted Hartree-Fock for Ne, with quadrature alignment. The exact
# moments and Coulomb integrals of that paper are tested in test/driver_public/angular_fixed_radial_sequence_runtests.jl.

@testset "Angular Gausslets Revisited: two electrons on a sphere" begin
    # Radius 1 bohr, 32 aligned functions, in microhartree: the error of the basis with all integrals between four functions, against the
    # exact energy, and what the interaction with two indices adds.
    exact, N = 0.852781065, 32
    directions, weights = _sphere_rule(48)
    Y = _harmonics(30, directions)
    kernel = [4pi / (2l + 1) for l in 0:30 for _ in -l:l]
    for (beta, basis_error, interaction_error) in ((1.8, 1715, 228), (2.0, 1792, 203), (2.2, 1877, 172))
        profile = coiflet_angular_profile("Ih_32"; beta)
        F = evaluate_angular_basis(profile, directions)
        moments = F' * (weights .* Y)
        charges = moments ./ (sqrt(4pi) .* moments[:, 1])
        V = (charges .* kernel') * charges'
        pairs = [F[p, a] * F[p, b] for p in axes(F, 1), a in 1:N, b in 1:N]
        pairs = reshape(pairs, :, N^2)' * (weights .* Y)
        four = reshape((pairs .* kernel') * pairs', N, N, N, N)                          # (ac|bd), stored as a, c, b, d
        four = reshape(permutedims(four, (1, 3, 2, 4)), N^2, N^2)
        T = kron(Matrix(I, N, N), profile.basis.final_kinetic) + kron(profile.basis.final_kinetic, Matrix(I, N, N))
        energy = eigmin(Symmetric(T + four))
        @test 1e6 * (energy - exact) ≈ basis_error atol = 0.6
        @test 1e6 * (eigmin(Symmetric(T + Diagonal(vec(V)))) - energy) ≈ interaction_error atol = 0.6
    end
end

# Energy and spread of the three 2p orbital energies. `profile` gives the angular functions of a shell from its radius.
function _ne_with_angular_functions(radial, profile)
    assembly = build_atomic_shell_local_angular_assembly(radial.shell_centers_r, map(profile, radial.shell_centers_r))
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

    # The examples with 12 aligned points on each shell: 38 shells with the printed energy, and 32 and 42 shells with the printed errors.
    # The paper does not say where the last two end. With 9 and 9.6 bohr the numbers of shells are right.
    twelve(r) = coiflet_angular_profile("Ih_12")
    exact = -128.547098109382
    for (s, rmax, shells, printed, digits) in ((0.20, 9.0, 38, -128.54709807, 1.0e-8), (0.25, 9.0, 32, exact + 5.5e-7, 5.0e-9),
            (0.18, 9.6, 42, exact + 1.0e-8, 5.0e-10))
        dimension, energy, _ = _ne_with_angular_functions(radial_operators(s, rmax), twelve)
        @test dimension == 12 * shells
        @test energy ≈ printed atol = digits rtol = 0
    end

    # The table for 21 radial functions: energy against the one with spherical harmonics, and spread of the 2p energies, in microhartree.
    # `tails` and `odd_even_kmax` are not printed. They stand in the programs of the paper.
    # The energy with spherical harmonics is that of a separate program with accurate radial integrals. The paper's -128.5460448678 used
    # sums over a grid and is 67 microhartree higher. The differences in the table do not change.
    radial = radial_operators(0.45, 15.0; tails = 4, odd_even_kmax = 4)
    spherical = closed_shell_atom_hartree_fock(radial, (2, 1))
    @test spherical ≈ -128.5461115626 atol = 2.0e-10 rtol = 0
    starting(N) = r -> shell_local_angular_profile(N)
    shells(r, a, b, c) = r <= 0.06 ? a : r <= 0.18 ? b : r <= 3.5 ? c : b         # the last two rows: 14, 26, 86 and 26 points
    for (profile, N, difference, spread, tolerances) in (
            (starting(15), 315, 11499, 2280, (0.6, 1.1)),
            (starting(32), 672, -4.60, 0.001, (0.006, 0.01)),
            (starting(50), 1050, 8.38, 203.7, (0.006, 0.1)),
            (r -> shell_local_angular_profile(shells(r, 14, 26, 86)), 870, 1.02, 50.9, (0.006, 0.06)),
            # With exact moments the paper prints a difference below 1e-4, and a spread below 1e-3, or 0.001, or 0.010 in the last row.
            (twelve, 252, 0, 0, (1.0e-4, 2.0e-3)),
            (r -> coiflet_angular_profile("Ih_32"), 672, 0, 0, (1.0e-4, 2.0e-3)),
            (r -> coiflet_angular_profile(shells(r, "Oh_14", "Oh_26", "Oh_86_Leb")), 870, 0, 0, (1.0e-4, 1.1e-2)))
        dimension, energy, splitting = _ne_with_angular_functions(radial, profile)
        @test dimension == N
        @test 1e6 * (energy - spherical) ≈ difference atol = tolerances[1] rtol = 0
        @test 1e6 * splitting ≈ spread atol = tolerances[2] rtol = 0
    end
end
