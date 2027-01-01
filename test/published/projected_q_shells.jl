# "Projected q-Shells": the table on H2+ and Hartree-Fock energies of H2 and C2. The row n_s = 5, state g, and the even state of the parent
# basis are also tested with the public comparison in test/pqs_h2plus_table1_release_runtests.jl.

@testset "Projected q-Shells: H2+ at R = 2 bohr" begin
    # Errors in millihartree against the parent basis of 12,789 functions, for the lowest even (g) and odd (u) state. The paper puts these
    # two energies 0.394 and 0.379 millihartree above the exact ones.
    parent = (-1.1022405729510156, -0.6671556763187894)
    system = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0], atom_locations = [(0.0, 0.0, -1.0), (0.0, 0.0, 1.0)], nup = 1, ndn = 0)
    for (ns, nesting, N, even, odd) in (
            (4, :pqs, 923, 4.6243, 17.6105), (4, :wl, 923, 31.8493, 101.5540),
            (5, :pqs, 1285, 0.2683, 2.1703), (5, :wl, 1285, 0.3652, 8.0184),
            (6, :pqs, 1999, 0.0412, 0.2443), (6, :wl, 1999, 0.2135, 1.5049))
        H = cartesian_base_hamiltonian(system; basis = (; ns, nesting, core_spacing = 0.30, tail_spacing = 2.8,
            xmax_parallel = 11.0, xmax_transverse = 10.0, coulomb_accuracy = :high))
        h = one_body_hamiltonian(H)
        @test size(h, 1) == N
        energies = eigvals(Symmetric(h), 1:2)
        @test 1000 * (energies[1] - parent[1]) ≈ even atol = 6.0e-5
        @test 1000 * (energies[2] - parent[2]) ≈ odd atol = 6.0e-5
    end
end

@testset "Projected q-Shells: Hartree-Fock energy of H2" begin
    # R = 2 and 4 bohr, n_s = 4, with the s and p functions of cc-pV6Z. The energies are the values behind the figure. They were made with
    # this library, so they only show a change. They lie 0.565 and 0.740 mHa below the paper's reference from Gaussians.
    for (R, N, published) in ((2.0, 835, -1.0921836903774669), (4.0, 915, -0.9124583342874821))
        system = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0], atom_locations = [(0.0, 0.0, -R / 2), (0.0, 0.0, R / 2)], nup = 1, ndn = 1)
        basis = (; ns = 4, nesting = :pqs, core_spacing = 0.4, xmax_parallel = R / 2 + 10.0, xmax_transverse = 10.0, tail_spacing = 2.8, coulomb_accuracy = :high)
        H = cartesian_residual_gto_mwg_system(system; basis, supplement = (; basis_by_center = ["cc-pV6Z", "cc-pV6Z"], lmax = 1)).hamiltonian
        h = one_body_hamiltonian(H)
        @test size(h, 1) == N
        result = closed_shell_hartree_fock(h, H.electron_electron_ida, 1)
        @test result.energy + nuclear_repulsion(H) ≈ published atol = 1.0e-9 rtol = 0
    end
end

if _RUN_SLOW_TESTS     # six minutes
@testset "Projected q-Shells: Hartree-Fock energy of C2" begin
    # R = 2.35 bohr, n_s = 5, with the s and p functions of cc-pV6Z: 4.470 mHa below the reference with projected q-shells and 33.488 mHa
    # with White-Lindsey shells, from 2,119 functions. The paper left out combinations of the Gaussians with an eigenvalue below 1e-6.
    # Today the cutoff is 1e-8, which keeps two more functions and gives -1.869 mHa in the first case. The reference is a limit from
    # Gaussian calculations with aug-cc-pV5Z and aug-cc-pV6Z functions.
    R, reference = 2.35, -75.44366117217022
    system = (; atom_symbols = ["C", "C"], nuclear_charges = [6.0, 6.0], atom_locations = [(0.0, 0.0, -R / 2), (0.0, 0.0, R / 2)], nup = 6, ndn = 6)
    for (nesting, published) in ((:pqs, -4.470), (:wl, -33.488))
        basis = (; ns = 5, nesting, core_spacing = 1.2 / (6 * 4), xmax_parallel = R / 2 + 10.0, xmax_transverse = 10.0, tail_spacing = 2.8,
            coulomb_accuracy = :high)
        result = cartesian_residual_gto_mwg_system(system; basis,
            supplement = (; basis_by_center = ["cc-pV6Z", "cc-pV6Z"], lmax = 1, cutoff = 1.0e-6, below_cutoff = :drop))
        H = result.hamiltonian
        h, V = one_body_hamiltonian(H), H.electron_electron_ida
        @test size(h, 1) == 2119

        # The solution with the symmetry of the molecule is not the lowest. In the lowest one a pair of electrons has moved from one of the
        # two equal pi orbitals to a sigma orbital. The other pi orbital points along the diagonal between x and y. Along x it costs 0.15 mHa
        # more (0.43 mHa with White-Lindsey shells). The paper turned px and py of the residual Gaussians by an angle that rounding
        # chose. Depending on it, the first energy lies between -4.463 and -4.474 mHa and the second one between -33.487 and -33.497. The
        # library takes px and py themselves, which gives -4.463 and -33.487.
        C = closed_shell_hartree_fock(h, V, 6).orbitals
        P = C * C'
        levels = _lowest_orbitals(h + Diagonal(2 * (V * diag(P))) - V .* P, 7)
        x, y = eachcol(centers(result))
        pi_pair = levels[:, 5:6]
        diagonal = pi_pair * _lowest_orbitals(pi_pair' * Diagonal(x .* y) * pi_pair, 1)
        energy = lowest_closed_shell_energy(h, V, [levels[:, 1:4] diagonal levels[:, 7]])
        @test 1000 * (energy + nuclear_repulsion(H) - reference) ≈ published atol = 0.012
    end
end
end
