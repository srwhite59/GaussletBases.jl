# The atomic bases of the paper on the pair correction, which are also the larger ones of "Beyond CCSD(T)": their sizes, their Hartree-Fock energies
# and, for lithium and beryllium, the strengths of the correction.

# nup, ndn, the Hartree-Fock limit, the number of functions with 12/32/72 points, and those with 12/24/12 and with 24 points on each shell
const _ATOMS_OF_THE_PAPER = Dict(3 => (2, 1, -7.432750921, 834, 302, 386), 4 => (2, 2, -14.573023168, 834, 302, 386), 5 => (3, 2, -24.533158458, 869, 329, 413),
    6 => (4, 2, -37.693740387, 869, 329, 413), 7 => (5, 2, -54.404548303, 829, 329, 413), 8 => (5, 3, -74.818980157, 881, 353, 437),
    9 => (5, 4, -99.416306021, 881, 353, 437), 10 => (5, 5, -128.547098109, 841, 353, 437))

@testset "Sizes of the atomic bases from Li to Ne" begin
    for (Z, (nup, ndn, _, large, mixed, even)) in _ATOMS_OF_THE_PAPER
        # The sizes do not depend on the accuracy of the added orbitals, so a coarse calculation is enough.
        atom = atomic_hartree_fock(Z; nup, ndn, lmax = 3, radial = build_paper_parity_radial_basis(; rmax = 20.0, mapping = AsinhMapping(c = 0.8 / Z, s = 0.4)))
        @test length(atomic_gausslet_system(atom).shells) == large
        shells = Z < 5 ? 16 : Z < 8 ? 17 : 18
        names = [3 < shell <= shells - 4 ? "McLaren_24" : "Ih_12" for shell in 1:shells]
        @test length(atomic_gausslet_system(atom; spheres = names).shells) == mixed
        @test length(atomic_gausslet_system(atom; spheres = "McLaren_24").shells) == even
    end
end

# With one strength for the whole atom, the sum of all pairs with opposite spins has its reference energy. With two, for the core and the valence electrons,
# the 1s pair has it too. Each function has its own share of the two, without a mean over the shell.
@testset "Strengths of the pair correction: $name" for (name, Z, references, one, two) in (
        ("Li", 3, [-42846.98; -1822.26;;], 0.735, [0.729, 1.143]), ("Be", 4, [-42674.82 -2260.85; -2260.85 -46143.70], 0.773, [0.756, 0.833]))
    nup, ndn, limit = _ATOMS_OF_THE_PAPER[Z]
    atom = atomic_gausslet_system(atomic_hartree_fock(Z; nup, ndn))
    matched = match_hartree_fock(atom; spherical = true)
    @test matched.energy ≈ limit atol = 1.0e-9
    h, V, up, down, weights, gausslets = matched.one_body, matched.interaction, matched.up, matched.down, integral_weights(atom), gausslet_range(atom)
    fit = fit_onsite_pair_correction(h, V, up, down, weights; gausslets, groups = [(up = collect(1:nup), down = collect(1:ndn))], references = [sum(references) / 1.0e6])
    @test only(fit.lambdas) ≈ one atol = 6.0e-4

    b, core = onsite_shift(V, weights; gausslets), up[:, 1] .^ 2 + down[:, 1] .^ 2
    fractions = group_fractions(hcat(core, vec(sum(abs2, [up[:, 2:end] down[:, 2:end]]; dims = 2))))
    function errors(strengths)
        corrected = onsite_pair_correction(V, (fractions * strengths) .* b).interaction
        pairs = 1.0e6 .* pair_energies(h, V, up, down; corrected).opposite - references
        return [pairs[1, 1], sum(pairs)]
    end
    # In microhartree. The errors are almost linear in the strengths, so the slopes at the start are good enough for all steps.
    strengths = fill(only(fit.lambdas), 2)
    here = errors(strengths)
    slopes = hcat(errors(strengths + [0.02, 0]) - here, errors(strengths + [0, 0.02]) - here) ./ 0.02
    for _ in 1:2
        strengths -= slopes \ here
        here = errors(strengths)
    end
    @test maximum(abs, here) < 0.01
    # An error of 0.01 microhartree changes the second strength of lithium by 0.005, because only the pair 1s2s of 1.8 mHa depends on it.
    @test strengths[1] ≈ two[1] atol = 6.0e-4
    @test strengths[2] ≈ two[2] atol = (Z == 3 ? 1.0e-2 : 6.0e-4)
end

if _RUN_SLOW_TESTS     # three minutes
    @testset "Hartree-Fock limits of the open shells, and Ne" begin
        for Z in (5, 6, 8, 9, 10)
            nup, ndn, limit = _ATOMS_OF_THE_PAPER[Z]
            @test atomic_hartree_fock(Z; nup, ndn).energy ≈ limit atol = 3.0e-9
        end
    end
end
