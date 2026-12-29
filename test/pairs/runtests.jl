# The on-site pair correction: its formulas, the energies of pairs, and the fit of the strengths.

using Random

# A second way to the energy of a pair, without the library: the two electrons in all products of orbitals that are not frozen, and the
# integrals (pq|rs) between these. All electrons other than the two are frozen, and the energy is that of all of them.
function _pair_energy_by_full_diagonalization(h, V, corrected, up, down, (s, a), (t, c))
    orbitals = (up, down)
    frozen(spin) = orbitals[spin][:, [k for k in axes(orbitals[spin], 2) if (spin, k) != (s, a) && (spin, k) != (t, c)]]
    integral(W, p, q, r, u) = (p .* q)' * W * (r .* u)
    core(p, q, spin) = p' * h * q + sum((integral(V, p, q, f, f) - (spin == other) * integral(V, p, f, f, q)
        for other in 1:2 for f in eachcol(frozen(other))); init = 0.0)
    free(spin) = eachcol(nullspace(frozen(spin)'))
    states = s == t ? [(p, q) for (i, p) in enumerate(free(s)) for (j, q) in enumerate(free(t)) if i < j] : [(p, q) for p in free(s) for q in free(t)]
    function element((p, q), (r, u), W)
        e = core(p, r, s) * dot(q, u) + dot(p, r) * core(q, u, t) + integral(W, p, r, q, u)
        s == t && (e -= core(p, u, s) * dot(q, r) + dot(p, u) * core(q, r, s) + integral(W, p, u, q, r))
        return e
    end
    start = (orbitals[s][:, a], orbitals[t][:, c])
    return eigmin(Symmetric([element(x, y, corrected) for x in states, y in states])) - element(start, start, V)
end

function _small_model(n; seed)
    rng = MersenneTwister(seed)
    place = sort(4 .* rand(rng, n))
    h = Matrix(Diagonal(0.3 .* (place .- 2) .^ 2)) - 0.4 .* [i != j ? exp(-abs(x - y)) : 0.0 for (i, x) in enumerate(place), (j, y) in enumerate(place)]
    V = [0.8 / (0.6 + abs(x - y)) for x in place, y in place]
    return h, V, 0.4 .+ rand(rng, n)
end

@testset "On-site pair correction: the shift, the symmetric sites and the fractions" begin
    # A gausslet like a cube of side a has the integral a^(3/2) and V_ii = 1.88/a, so its shift does not depend on a.
    side = [0.5, 1.0, 3.0]
    b = onsite_shift(Diagonal(1.88 ./ side), side .^ 1.5)
    @test b ≈ fill(-32 * (sqrt(2) - 1) / (3pi * 1.88^3), 3) rtol = 1.0e-14
    @test onsite_shift(Diagonal(1.88 ./ side), side .^ 1.5; gausslets = 1:2)[3] == 0
    @test_throws "function 2" onsite_shift([1.0 0.0; 0.0 0.0], [1.0, 1.0])
    @test_throws DimensionMismatch onsite_shift([1.0 0.0; 0.0 1.0], [1.0])

    places = [1.0 0.5 0.7; -0.5 1.0 0.7+1e-9; 0.5 -1.0 -0.7; 1.0 0.5 0.8; 0.0 0.0 0.7]
    @test symmetric_sites(places) == [1, 1, 2, 3, 4]
    @test symmetric_sites(places; mirror = true) == [1, 1, 1, 2, 3]

    occupations = [1.8 0.2; 0.6 0.6; 0.0 0.4; 0.0 0.0]
    @test group_fractions(occupations) ≈ [0.9 0.1; 0.5 0.5; 0.0 1.0; 0.0 0.0]
    @test group_fractions(occupations; sites = [1, 7, 1, 7]) ≈ [0.75 0.25; 0.5 0.5; 0.75 0.25; 0.5 0.5]
    @test_throws ArgumentError group_fractions([-1.0 0.0])

    V = [1.0 0.2; 0.2 0.3]
    correction = onsite_pair_correction(V, [-0.4, -0.5])
    @test correction.interaction ≈ [0.6 0.2; 0.2 0.0] && correction.shifts ≈ [-0.4, -0.3] && correction.set_to_zero == [2]
    @test V == [1.0 0.2; 0.2 0.3]
end

@testset "On-site pair correction: pair energies and the fit" begin
    h, V, weights = _small_model(7; seed = 3)
    orbitals = eigen(Symmetric(h + Diagonal(vec(sum(V; dims = 2)) ./ 3))).vectors
    up, down = orbitals[:, 1:3] * qr(randn(MersenneTwister(5), 3, 3)).Q, orbitals[:, 1:2]
    b = onsite_shift(V, weights; gausslets = 1:6)
    corrected = onsite_pair_correction(V, 0.05 .* b).interaction
    for W in (V, corrected)
        energies = pair_energies(h, V, up, down; corrected = W)
        reference(one, two) = _pair_energy_by_full_diagonalization(h, V, W, up, down, one, two)
        @test energies.opposite ≈ [reference((1, a), (2, c)) for a in 1:3, c in 1:2] atol = 1.0e-11
        @test energies.up ≈ [a < c ? reference((1, a), (1, c)) : 0.0 for a in 1:3, c in 1:3] atol = 1.0e-11
        @test energies.down ≈ [a < c ? reference((2, a), (2, c)) : 0.0 for a in 1:2, c in 1:2] atol = 1.0e-11
    end
    # With the same orbitals for both spins the call takes a shorter way.
    closed = pair_energies(h, V, down, down; corrected)
    @test closed.opposite ≈ [_pair_energy_by_full_diagonalization(h, V, corrected, down, down, (1, a), (2, c)) for a in 1:2, c in 1:2] atol = 1.0e-11
    plain = pair_energies(h, V, down, down)
    @test missing_pair_energy(closed, plain) ≈ sum(closed.opposite - plain.opposite) atol = 1.0e-12
    @test closed.up ≈ plain.up atol = 1.0e-12       # two electrons of one spin are never on the same function

    # The fit finds the strengths that made the reference energies. Three groups, two of which share one strength.
    groups = [(up = [1], down = [1]), [(up = [2], down = [2]), (up = [3], down = [3])]]
    three = orbitals[:, 1:3] * qr(randn(MersenneTwister(8), 3, 3)).Q
    fractions = group_fractions(hcat(2 .* three[:, 1] .^ 2, 2 .* (three[:, 2] .^ 2 + three[:, 3] .^ 2)))
    target = pair_energies(h, V, three, three; corrected = onsite_pair_correction(V, (fractions * [0.06, 0.03]) .* b).interaction).opposite
    fit = fit_onsite_pair_correction(h, V, three, three, weights; groups, references = [target[1, 1], target[2, 2] + target[3, 3]],
        gausslets = 1:6, start = [0.02, 0.05])
    @test fit.lambdas ≈ [0.06, 0.03] atol = 1.0e-6
    @test fit.correction.shifts ≈ (fractions * [0.06, 0.03]) .* b atol = 1.0e-7
    @test 0.9 < fit.kept < 1

    @test_throws "must stand in one group" fit_onsite_pair_correction(h, V, three, three, weights; groups = groups[1:1], references = [-0.1])
    @test_throws "no pair with opposite spins" fit_onsite_pair_correction(h, V, up, down, weights; references = [-0.1, -0.1],
        groups = [(up = [1, 2], down = [1, 2]), (up = [3], down = Int[])])
    @test_throws "orthonormal" pair_energies(h, V, 2 .* down, down)
    @test_throws DimensionMismatch pair_energies(h, V, down[1:3, :], down)
end
