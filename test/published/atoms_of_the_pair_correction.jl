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

# The table of strengths. With one strength for the whole atom, the sum of all pairs with opposite spins has its reference energy. With two, for the core and the valence
# electrons, the 1s pair has it too. Each function has its own share of the two, without a mean over the shell.
const _STRENGTHS_OF_THE_PAPER = Dict("Li" => (3, 0.735, 0.729, 1.143), "Be" => (4, 0.773, 0.756, 0.833), "B" => (5, 0.865, 0.780, 0.970), "C" => (6, 0.887, 0.782, 0.951),
    "N" => (7, 0.892, 0.823, 0.926), "O" => (8, 0.916, 0.892, 0.923), "F" => (9, 0.909, 0.893, 0.912), "Ne" => (10, 0.899, 0.875, 0.903))

@testset "Strengths of the pair correction: $name" for name in (_RUN_SLOW_TESTS ? ["Li", "Be", "B", "C", "N", "O", "F", "Ne"] : ["Li", "Be"])
    Z, one, two... = _STRENGTHS_OF_THE_PAPER[name]
    nup, ndn, limit = _ATOMS_OF_THE_PAPER[Z]
    atom = atomic_gausslet_system(atomic_hartree_fock(Z; nup, ndn))
    matched, references = match_hartree_fock(atom), atomic_pair_energies(name)
    @test matched.energy ≈ limit atol = 3.0e-9
    hybrids(C) = Z < 5 ? C : hcat(C[:, 1], atomic_hybrids(Diagonal.(eachcol(centers(atom))), C[:, 2:end]))
    h, V, up, down, weights, gausslets = matched.one_body, matched.interaction, hybrids(matched.up), hybrids(matched.down), integral_weights(atom), gausslet_range(atom)
    fit = fit_onsite_pair_correction(h, V, up, down, weights; gausslets, groups = [(up = collect(1:nup), down = collect(1:ndn))], references = [references.opposite])
    @test only(fit.lambdas) ≈ one atol = 6.0e-4

    b, core = onsite_shift(V, weights; gausslets), up[:, 1] .^ 2 + down[:, 1] .^ 2
    fractions = group_fractions(hcat(core, vec(sum(abs2, [up[:, 2:end] down[:, 2:end]]; dims = 2))))
    function errors(strengths)
        corrected = onsite_pair_correction(V, (fractions * strengths) .* b).interaction
        pairs = pair_energies(h, V, up, down; corrected).opposite
        return 1.0e6 .* [pairs[1, 1] - references.core, sum(pairs) - references.opposite]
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
    println("   ", name, " ", length(atom.shells), " functions, strengths ", round.([only(fit.lambdas); strengths]; digits = 4))
end

if _RUN_SLOW_TESTS     # three minutes
    @testset "Hartree-Fock limits of the open shells, and Ne" begin
        for Z in (5, 6, 8, 9, 10)
            nup, ndn, limit = _ATOMS_OF_THE_PAPER[Z]
            @test atomic_hartree_fock(Z; nup, ndn).energy ≈ limit atol = 3.0e-9
        end
    end
end
