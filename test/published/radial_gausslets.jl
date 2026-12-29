# "Radial Gausslets": Hartree-Fock energies of atoms with radial gausslets and spherical harmonics. The energy of He is the exact one, to
# which Fig. 5 compares. The others are from Table I, whose digits also agree with a real-space program (MRCHEM). Its settings:
# s = 0.15, c = s/(2Z), functions out to 30 bohr. In these atoms the p shell is empty, half full (N) or full, so the atom is round and
# l <= 1 is enough. The other atoms of the table need l up to 8 and a solver that can hold the occupied shell.

@testset "Radial Gausslets: Hartree-Fock energies" begin
    s = 0.15
    for (atom, Z, up, down, lmax, published, tolerance) in (
            ("He", 2, 1, 1, 0, -2.8616799956122, 1.0e-9),
            ("Li", 3, 2, 1, 0, -7.4327509211, 1.0e-9),
            ("Be", 4, 2, 2, 0, -14.573023168, 1.5e-9),
            ("N", 7, 5, 2, 1, -54.404548303, 1.0e-9),
            ("Ne", 10, 5, 5, 1, -128.547098109, 4.0e-9))
        basis = build_basis(RadialBasisSpec(:G10; rmax = 30.0, mapping = AsinhMapping(c = s / (2Z), s = s)))
        operators = atomic_operators(basis, radial_quadrature(basis); Z, lmax)
        # Below 1e-8 the changes from step to step are rounding in Ne.
        result = uhf_scf(atomic_ida_operators(operators; lmax); nalpha = up, nbeta = down, maxiter = 400, damping = 0.3, tol = 1.0e-8)
        @test result.converged
        @test result.energy ≈ published atol = tolerance rtol = 0
        if up == down
            @test result.energy ≈ closed_shell_atom_hartree_fock(operators, lmax == 0 ? (up,) : (2, 1)) atol = 1.0e-9 rtol = 0
        end
    end
end
