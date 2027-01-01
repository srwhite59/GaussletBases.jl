# The on-site pair correction: its formulas, the energies of pairs, and the fit of the strengths.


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

# Numbers between 0 and 1 without a pattern, the same in every version of Julia.
_numbers(seed, size...) = reshape([mod(43758.5453 * sin(12.9898 * k + 78.233 * seed), 1.0) for k in 1:prod(size)], size...)

function _small_model(n; seed)
    place = sort(4 .* _numbers(seed, n))
    h = Matrix(Diagonal(0.3 .* (place .- 2) .^ 2)) - 0.4 .* [i != j ? exp(-abs(x - y)) : 0.0 for (i, x) in enumerate(place), (j, y) in enumerate(place)]
    V = [0.8 / (0.6 + abs(x - y)) for x in place, y in place]
    return h, V, 0.4 .+ _numbers(seed + 1, n)
end

@testset "On-site pair correction: the shift, the symmetric sites and the fractions" begin
    # A gausslet like a cube of side a has the integral a^(3/2) and V_ii = 1.88/a, so its shift does not depend on a.
    side = [0.5, 1.0, 3.0]
    b = onsite_shift(Diagonal(1.88 ./ side), side .^ 1.5; gausslets = eachindex(side))
    @test b ≈ fill(-32 * (sqrt(2) - 1) / (3pi * 1.88^3), 3) rtol = 1.0e-14
    @test onsite_shift(Diagonal(1.88 ./ side), side .^ 1.5; gausslets = 1:2)[3] == 0
    @test_throws "function 2" onsite_shift([1.0 0.0; 0.0 0.0], [1.0, 1.0]; gausslets = 1:2)
    @test_throws DimensionMismatch onsite_shift([1.0 0.0; 0.0 1.0], [1.0]; gausslets = 1:1)
    @test_throws "gausslets" onsite_shift([1.0 0.0; 0.0 1.0], [1.0, 1.0])      # added Gaussians must not be forgotten

    places = [1.0 0.5 0.7; -0.5 1.0 0.7+1e-9; 0.5 -1.0 -0.7; 1.0 0.5 0.8; 0.0 0.0 0.7]
    @test symmetric_sites(places) == [1, 1, 2, 3, 4]
    @test symmetric_sites(places; mirror = true) == [1, 1, 1, 2, 3]

    # Where V_ii + d_i would be negative it is 0. If V is negative elsewhere in that row, two electrons could still be bound there.
    corrected = onsite_pair_correction([1.0 0.1; 0.1 0.2], [-0.3, -0.5])
    @test corrected.interaction ≈ [0.7 0.1; 0.1 0.0] && corrected.shifts ≈ [-0.3, -0.2] && corrected.set_to_zero == [2]
    @test_throws "V[1, 2] = -0.1 is negative" onsite_pair_correction([1.0 -0.1; -0.1 0.2], [-0.3, -0.5])
    @test onsite_pair_correction([1.0 -0.1; -0.1 0.2], [-0.3, -0.1]).set_to_zero == []

    occupations = [1.8 0.2; 0.6 0.6; 0.0 0.4; 0.0 0.0]
    @test group_fractions(occupations) ≈ [0.9 0.1; 0.5 0.5; 0.0 1.0; 0.0 0.0]
    @test group_fractions(occupations; sites = [1, 7, 1, 7]) ≈ [0.75 0.25; 0.5 0.5; 0.75 0.25; 0.5 0.5]
    @test_throws ArgumentError group_fractions([-1.0 0.0])

    V = [1.0 0.2; 0.2 0.3]
    correction = onsite_pair_correction(V, [-0.4, -0.5])
    @test correction.interaction ≈ [0.6 0.2; 0.2 0.0] && correction.shifts ≈ [-0.4, -0.3] && correction.set_to_zero == [2]
    @test V == [1.0 0.2; 0.2 0.3]
end

# The orbitals of the small model are no Hartree-Fock orbitals, which the calls would say each time.
_model_pairs(args...; keep...) = Logging.with_logger(() -> pair_energies(args...; keep...), Logging.NullLogger())
_model_fit(args...; keep...) = Logging.with_logger(() -> fit_onsite_pair_correction(args...; keep...), Logging.NullLogger())

@testset "On-site pair correction: pair energies and the fit" begin
    h, V, weights = _small_model(7; seed = 3)
    orbitals = eigen(Symmetric(h + Diagonal(vec(sum(V; dims = 2)) ./ 3))).vectors
    up, down = orbitals[:, 1:3] * qr(_numbers(5, 3, 3) .- 0.5).Q, orbitals[:, 1:2]
    b = onsite_shift(V, weights; gausslets = 1:6)
    corrected = onsite_pair_correction(V, 0.05 .* b).interaction
    for W in (V, corrected)
        energies = _model_pairs(h, V, up, down; corrected = W)
        reference(one, two) = _pair_energy_by_full_diagonalization(h, V, W, up, down, one, two)
        @test energies.opposite ≈ [reference((1, a), (2, c)) for a in 1:3, c in 1:2] atol = 1.0e-11
        @test energies.up ≈ [a < c ? reference((1, a), (1, c)) : 0.0 for a in 1:3, c in 1:3] atol = 1.0e-11
        @test energies.down ≈ [a < c ? reference((2, a), (2, c)) : 0.0 for a in 1:2, c in 1:2] atol = 1.0e-11
    end
    # With the same orbitals for both spins the call takes a shorter way.
    closed = _model_pairs(h, V, down, down; corrected)
    @test closed.opposite ≈ [_pair_energy_by_full_diagonalization(h, V, corrected, down, down, (1, a), (2, c)) for a in 1:2, c in 1:2] atol = 1.0e-11
    plain = _model_pairs(h, V, down, down)
    @test missing_pair_energy(closed, plain) ≈ sum(closed.opposite - plain.opposite) atol = 1.0e-12
    @test closed.up ≈ plain.up atol = 1.0e-12       # two electrons of one spin are never on the same function

    # The fit finds the strengths that made the reference energies. Three groups, two of which share one strength.
    groups = [(up = [1], down = [1]), [(up = [2], down = [2]), (up = [3], down = [3])]]
    three = orbitals[:, 1:3] * qr(_numbers(8, 3, 3) .- 0.5).Q
    fractions = group_fractions(hcat(2 .* three[:, 1] .^ 2, 2 .* (three[:, 2] .^ 2 + three[:, 3] .^ 2)))
    target = _model_pairs(h, V, three, three; corrected = onsite_pair_correction(V, (fractions * [0.06, 0.03]) .* b).interaction).opposite
    fit = _model_fit(h, V, three, three, weights; groups, references = [target[1, 1], target[2, 2] + target[3, 3]],
        gausslets = 1:6, start = [0.02, 0.05], tol = 1.0e-10)
    @test fit.lambdas ≈ [0.06, 0.03] atol = 1.0e-6
    @test fit.correction.shifts ≈ (fractions * [0.06, 0.03]) .* b atol = 1.0e-7
    @test 0.9 < fit.kept < 1

    # References of the wrong kind
    @test_throws "pair energies are negative" _model_fit(h, V, three, three, weights; groups, references = [-target[1, 1], -0.1], gausslets = 1:6)
    low = _model_pairs(h, V, down[:, 1:1], down[:, 1:1]).opposite[1] + 1.0e-4                  # the pair is already lower than that
    @test_logs (:warn, r"is negative") match_mode = :any fit_onsite_pair_correction(h, V, down[:, 1:1], down[:, 1:1], weights; groups = [(up = [1], down = [1])], references = [low], gausslets = 1:6,
        start = [0.01])
    @test_throws "did not come within" _model_fit(h, V, down[:, 1:1], down[:, 1:1], weights; groups = [(up = [1], down = [1])],
        references = [low], gausslets = 1:6)

    # An electron without a partner takes the strength of another group, and its pairs do not count.
    lone = (up = [1], down = [1], others = (up = [2, 3], down = [2]))
    alone = _model_fit(h, V, up, down, weights; groups = [lone], references = [_model_pairs(h, V, up, down;
        corrected = onsite_pair_correction(V, 0.05 .* b).interaction).opposite[1, 1]], gausslets = 1:6, start = [0.02])
    @test alone.lambdas ≈ [0.05] atol = 1.0e-6
    @test alone.correction.shifts ≈ 0.05 .* b atol = 1.0e-7

    @test_throws "must stand in one group" _model_fit(h, V, three, three, weights; gausslets = 1:6, groups = groups[1:1], references = [-0.1])
    @test_throws "no pair with opposite spins" _model_fit(h, V, up, down, weights; gausslets = 1:6, references = [-0.1, -0.1],
        groups = [(up = [1, 2], down = [1, 2]), (up = [3], down = Int[])])
    # C counts the pairs with parallel spins of both spins, too.
    lacking = PairEnergies(plain.opposite .- 0.02, plain.up - [0 0.001; 0 0], plain.down - [0 0.004; 0 0])
    @test missing_pair_energy(lacking, plain) ≈ -4 * 0.02 - 0.001 - 0.004 atol = 1.0e-14

    # Two groups with the same share on every function: only the sum of their strengths can be found.
    two = three[:, 1:2]
    same = _model_pairs(h, V, two, two; corrected = onsite_pair_correction(V, 0.03 .* b).interaction).opposite
    @test_logs (:warn, r"may be poorly determined") match_mode = :any fit_onsite_pair_correction(h, V, two, two, weights; groups = [(up = [1], down = [1]), (up = [2], down = [2])],
        references = [same[1, 1], same[2, 2]], gausslets = 1:6, sites = ones(Int, 7), start = [0.03, 0.03])

    # Orbitals that were rounded in a file give the same energies as those that are orthonormal again.
    rounded = round.(down[:, 1:1]; digits = 6)
    @test abs(norm(rounded) - 1) > 1.0e-9
    @test only(_model_pairs(h, V, rounded, rounded).opposite) ≈ only(_model_pairs(h, V, normalize(rounded), normalize(rounded)).opposite) atol = 1.0e-11

    # A loosely bound pair on a row of 26 sites needs more steps than the search keeps vectors. Against all 676 states of the pair.
    row = SymTridiagonal([1 - 0.35 / sqrt(1 + (i - 7)^2) for i in 1:26], fill(-0.5, 25))
    repulsion = [0.8 / sqrt(1 + (i - j)^2) for i in 1:26, j in 1:26]
    alone = eigvecs(Symmetric(Matrix(row)))[:, 1:1]
    both = eigmin(Symmetric(kron(row, I(26)) + kron(I(26), row) + Diagonal(vec(repulsion)))) - 2 * dot(alone, row, alone) - dot(alone .^ 2, repulsion, alone .^ 2)
    @test_throws ErrorException _model_pairs(Matrix(row), repulsion, alone, alone; maxiter = 18)
    @test only(_model_pairs(Matrix(row), repulsion, alone, alone).opposite) ≈ both atol = 1.0e-11
    # Two lowest states 1e-4 Ha apart, and a start that is almost the upper one.
    close, start = Diagonal([-1.0, -0.9999, 0.3, 0.7]), normalize([0.0015, 1.0, 0.3, -0.2])
    turn = Matrix(qr([1.0 2 3 4; 2 1 -1 0; 0 1 1 -2; 3 0 1 1]).Q)
    turned = turn * close * turn'
    c4 = reshape(turn * start, :, 1)
    @test only(_model_pairs((turned + turned') / 2, fill(0.3, 4, 4), c4, c4).opposite) ≈ -2 - 2 * dot(start, close, start) atol = 1.0e-9

    # Two sites and two states of the pair that hardly mix. A strength of 1 makes `shift` of V_ii.
    exact(h, W, V, c) = eigmin(Symmetric(kron(h, I(length(c))) + kron(I(length(c)), h) + Diagonal(vec(W)))) - 2 * dot(c, h, c) - dot(c .^ 2, V, c .^ 2)
    function two_sites(h, V, c, shift, target; start = 1.0)
        weights = 3 .* sqrt.(-onsite_shift(V, 3 .* ones(2); gausslets = 1:2) ./ shift)
        fit = fit_onsite_pair_correction(h, V, c, c, weights; gausslets = 1:2, groups = [(up = [1], down = [1])], references = [target], start = [start])
        return exact(h, fit.correction.interaction, V, c)
    end
    # Three starts that solve Hartree-Fock, and several sums of levels close to the energy. If the search treats those alike, it ends in a higher state.
    h1, V1, c1 = [0.0 0.0; 0.0 -0.0375], [0.03 0.01875; 0.01875 0.25125], [2.0; 1.0;;] / sqrt(5)
    W1 = onsite_pair_correction(V1, [-0.02, -0.18625]).interaction
    @test exact(h1, W1, V1, c1) ≈ -0.039 atol = 1.0e-12
    @test only(pair_energies(h1, V1, c1, c1; corrected = W1).opposite) ≈ -0.039 atol = 1.0e-12
    one, two = [sqrt(0.8); sqrt(0.2); 0; 0;;], [0; 0; 0.5; sqrt(0.75);;]
    V1 = [0.1 0.04 0.025 0.018; 0.04 0.1 0.029 0.002; 0.025 0.029 0.1 0.04; 0.018 0.002 0.04 0.1]
    h1 = diagm([-0.011, 0.0, -0.011, 0.0])
    @test only(pair_energies(h1, V1, one, two).opposite) ≈ -0.004 atol = 1.0e-12
    @test pair_energies(h1, V1, [one two], zeros(4, 0)).up[1, 2] ≈ -0.004 atol = 1.0e-12
    third, V1 = fill(1 / sqrt(3), 3, 1), [0.7 0.4 0.4; 0.4 0.5 0.3; 0.4 0.3 0.5]
    W1 = onsite_pair_correction(V1, [-0.24, -0.25, -0.11]).interaction
    h1 = diagm([-0.1, 0.0, 0.0])
    @test only(pair_energies(h1, V1, third, third; corrected = W1).opposite) ≈ exact(h1, W1, V1, third) atol = 1.0e-12
    # Twenty sites whose levels lie within a few microhartree, so that the search needs several hundred steps.
    n = 20
    even, b = fill(1 / sqrt(n), n, 1), range(0.0004, 0.004; length = n)
    V1 = [0.2 * (i == j) + 0.001 / sqrt(1 + (i - j)^2) + b[i] + b[j] for i in 1:n, j in 1:n]
    h1 = -Diagonal(V1 * vec(even) .^ 2) - 1.0e-6 * even * even'
    @test only(pair_energies(h1, V1, even, even).opposite) ≈ exact(h1, V1, V1, even) atol = 1.0e-9
    # Two full orbitals that differ by rounding between the spins. Nothing can move.
    turned = [cos(1.0e-10) -sin(1.0e-10); sin(1.0e-10) cos(1.0e-10)]
    @test all(abs.(pair_energies(diagm([1.0, 2.0]), Matrix(1.0I, 2, 2), Matrix(1.0I, 2, 2), turned).opposite) .< 1.0e-12)
    # Equal sites and a correction of some microhartree.
    h2, V2, c2 = [0.0 -1.5e-6; -1.5e-6 0.0], [0.6000044 0.6; 0.6 0.6000044], sqrt.([0.5; 0.5;;])
    for shift in (2.6e-6, 1.8e-6)
        target = exact(h2, V2 - shift * I, V2, c2)
        @test two_sites(h2, V2, c2, shift, target; start = 0.9) ≈ target atol = 2.0e-8
    end
    # Here the correction brings the second state just below the first. The fit finds it, or, if the two mix too little, it stops.
    h2, V2, c2 = [-0.52 -2.0e-7; -2.0e-7 0.0], [0.6 0.06; 0.06 0.4], sqrt.([43 / 44; 1 / 44;;])
    target = exact(h2, V2, V2, c2)
    @test two_sites(h2, V2, c2, 0.04, target) ≈ target atol = 2.0e-8
    h2[1, 2] = h2[2, 1] = -1.0e-9
    @test_throws "not if they start from their Hartree–Fock orbitals" two_sites(h2, V2, c2, 0.04, exact(h2, V2, V2, c2))

    # Two sites, and the exact energy of the pair. With h, V or one spin in another order the orbitals are no solution of Hartree-Fock.
    h3, V3, c3 = [-2.48 -0.8; -0.8 -0.88], [1.0 0.4; 0.4 0.8], [2.0; 1.0;;] / sqrt(5)
    @test only((@test_logs pair_energies(h3, V3, c3, c3)).opposite) ≈ exact(h3, V3, V3, c3) atol = 1.0e-10
    for (V4, up4) in ((V3, reverse(c3; dims = 1)), (reverse(V3), c3))
        @test_logs (:warn, r"not the Hartree–Fock orbitals of h and V") pair_energies(h3, V4, up4, c3)
    end
    # Three sites with a restricted open shell. Its energy is lowest when both spins share the closed orbital, but each spin alone would change.
    h5 = [0.0 -1.0 0.0; -1.0 41/48 -1.0; 0.0 -1.0 0.0]
    V5 = [1.0 0.5 0.25; 0.5 1.0 0.5; 0.25 0.5 1.0]
    closed, open_shell, empty = [1.0, 1.0, 1.0] / sqrt(3), [1.0, 0.0, -1.0] / sqrt(2), [1.0, -2.0, 1.0] / sqrt(6)
    @test_logs pair_energies(h5, V5, [closed open_shell], closed[:, :])
    @test_logs pair_energies(h5, V5, closed[:, :], [open_shell closed])
    @test_logs (:warn, r"not the Hartree–Fock orbitals of h and V") pair_energies(h5, V5, [closed empty], closed[:, :])
    @test_logs (:warn, r"not the Hartree–Fock orbitals of h and V") pair_energies(h5 + Diagonal([0.0, 0.1, 0.0]), V5, [closed open_shell], closed[:, :])

    @test_throws "h must be symmetric" pair_energies(h + [i == 1 && j == 2 for i in 1:7, j in 1:7], V, down, down)
    @test_throws "corrected must be symmetric" pair_energies(h, V, down, down; corrected = V + [i == 1 && j == 2 for i in 1:7, j in 1:7])
    @test_throws "real numbers" pair_energies(complex(h), V, down, down)
    @test_throws "V must be symmetric" pair_energies(h, Float32.(V) + Float32[1.0e-4 * (i == 1 && j == 2) for i in 1:7, j in 1:7], down, down)
    @test_throws "V must be symmetric" onsite_pair_correction([1.0 0.2; -1.0 0.1], [0.0, -0.2])
    @test_throws "orthonormal" pair_energies(h, V, 2 .* down, down)
    @test_throws DimensionMismatch pair_energies(h, V, down[1:3, :], down)
end

@testset "Localized orbitals" begin
    # The hybrids of an atom in a model with s, x, y and z, where x connects s with the x orbital, and so on.
    positions = [[Set((m, n)) == Set((1, axis)) ? 1.0 : 0.0 for m in 1:4, n in 1:4] for axis in 2:4]
    centers(C) = [dot(c, matrix, c) for c in eachcol(C), matrix in positions]
    for p in 1:3                                        # s with one, two or three p orbitals: sp, sp² and sp³
        C = localize_orbitals(positions, Matrix(1.0I, 4, 4)[:, 1:p+1])
        @test C' * C ≈ I
        @test C[1, :] .^ 2 ≈ fill(1 / (p + 1), p + 1) atol = 1.0e-4
        # Their centers are equally far from the nucleus, and from each other.
        products = centers(C) * centers(C)'
        @test products ≈ products[1, 1] .* [i == j ? 1 : -1 / p for i in 1:p+1, j in 1:p+1] atol = 1.0e-3
    end
    # For an atom the directions are given, whatever the order, the signs and the mixture of the p orbitals.
    places(C) = [dot(c, matrix, c) for c in eachcol(C), matrix in positions]
    turned(k) = Matrix(qr(_numbers(k, 3, 3) .- 0.5).Q)
    corners = [1 1 1; 1 -1 -1; -1 1 -1; -1 -1 1]
    for k in 1:3
        atom = cat(-1.0, turned(k); dims = (1, 2))
        C = atomic_hybrids(positions, atom)
        @test C' * C ≈ I && C[1, :] .^ 2 ≈ fill(1 / 4, 4)
        @test places(C) ≈ corners ./ 2
    end
    sp2 = atomic_hybrids(positions, [1.0 0 0; 0 0.6 0.8; 0 -0.8 0.6; 0 0 0])                   # p_x and p_y
    @test sp2' * sp2 ≈ I && places(sp2) ≈ (sqrt(8) / 3) .* [1 0 0; -1/2 sqrt(3)/2 0; -1/2 -sqrt(3)/2 0]
    @test places(atomic_hybrids(positions, [1.0 0; 0 0; 0 0; 0 -1])) ≈ [0 0 1; 0 0 -1]          # p_z
    @test atomic_hybrids(positions, [1.0; 0; 0; 0;;]) == [1.0; 0; 0; 0;;]
    @test atomic_hybrids(positions, zeros(4, 0)) == zeros(4, 0)        # one spin of lithium has no valence orbital
    @test_throws "first orbital must be the 2s" atomic_hybrids(positions, Matrix(1.0I, 4, 4)[:, [2, 1, 3]])
    @test_throws "first orbital must be the 2s" atomic_hybrids(1.0e-5 .* positions, Matrix(1.0I, 4, 4)[:, 1:2])       # such as 1s and 2s

    # The space stays, and no small rotation makes the orbitals more compact.
    positions = [Symmetric(_numbers(k, 8, 8) .- 0.5) for k in 1:3]
    start = Matrix(qr(_numbers(4, 8, 4) .- 0.5).Q)
    C = localize_orbitals(positions, start)
    @test C * C' ≈ start * start' atol = 1.0e-10
    generator = _numbers(5, 4, 4)
    @test all(sum(abs2, centers(C * exp(t * (generator - generator')))) < sum(abs2, centers(C)) for t in (-1.0e-3, 1.0e-3))
    @test_throws "orthonormal" localize_orbitals(positions, 2 .* start)
    @test_throws DimensionMismatch localize_orbitals(positions, start[1:7, :])
end

# Files of PySCF, see data/make.py.
_pyscf_packet(name) = read_external_cartesian_gto_packet(joinpath(@__DIR__, "data", name * ".toml"))

# Hartree-Fock without the library: many steps with a mean of the old and the new density, from the lowest orbitals of h alone.
function _hartree_fock_from_h(h, V, nup, ndn; steps = 120)
    spins = nup == ndn ? (nup,) : (nup, ndn)          # with equal numbers both spins have the same orbitals
    lowest(F, n) = eigen(Symmetric(F), 1:n).vectors
    densities = map(n -> (C = lowest(h, n); C * C'), spins)
    for _ in 1:steps
        mean = h + Diagonal(V * (diag(first(densities)) + diag(last(densities))))
        densities = map((P, n) -> (C = lowest(mean - V .* P, n); (P + C * C') / 2), densities, spins)
    end
    up, down = first(densities), last(densities)
    n = diag(up) + diag(down)
    return dot(h, up + down) + (n' * V * n - dot(up, V .* up) - dot(down, V .* down)) / 2, up
end

@testset "Hartree-Fock matching and neutral atoms: LiH, and lithium alone in its basis" begin
    distance = 3.015
    nuclei = (; atom_symbols = ["Li", "H"], nuclear_charges = [3.0, 1.0], atom_locations = [(0.0, 0.0, -distance / 2), (0.0, 0.0, distance / 2)], nup = 2, ndn = 2)
    system = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 3),
        supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1))
    h, V = one_body_hamiltonian(system.hamiltonian), system.hamiltonian.electron_electron_ida
    lih, li, li_atom, h_atom = _pyscf_packet.(("lih", "li", "li_atom", "h_atom"))
    @test lih.provenance.external_cartesian_gto.energy ≈ -7.986061590719936 atol = 1.0e-10
    @test length(lih.alpha.energies) == 2 && lih.alpha.energies[1] < lih.alpha.energies[2] < 0

    # The density of the atoms: its field in h, its energy in V, and a constant that joins the two.
    screening = neutral_atom_screening(system, [li_atom, h_atom])
    density = sum(((atom, place),) -> begin
            moved = GaussletBases._moved(atom.probes, place)
            C = gto_overlap_matrix(system, moved) * atom.alpha.coefficients
            vec(C .^ 2 * atom.alpha.occupations)
        end, zip((li_atom, h_atom), nuclei.atom_locations))
    # Half the repulsion of this density with itself, from PySCF: 5.280533812739 Ha. The library fits the densities, and allows 1e-6 Ha for it.
    @test screened_hartree_energy_constant(screening) ≈ dot(density, V, density) / 2 - 5.280533812739 atol = 1.0e-6

    for (reference, options, electrons) in ((lih, (; atoms = [li_atom, h_atom]), (2, 2)), (lih, (;), (2, 2)),
            (li, (; atoms = [li_atom, nothing], center_weights = [1, 0], shift = (0, 0, -distance / 2)), (2, 1)))
        matched = match_hartree_fock(system, reference; options...)
        @test (size(matched.up, 2), size(matched.down, 2)) == electrons && minimum(matched.captures) > 0.9999
        @test matched.interaction == V && one_body_hamiltonian(matched) == matched.one_body && issymmetric(matched.matching)
        # The orbitals of the reference solve the new Hamiltonian, and its energy is that of the reference.
        energy, up = _hartree_fock_from_h(matched.one_body, V, electrons...)
        @test energy + matched.constant ≈ reference.provenance.external_cartesian_gto.energy atol = 1.0e-8
        @test matched.energy == reference.provenance.external_cartesian_gto.energy
        packet = GaussletBases._moved(reference.probes, get(options, :shift, (0.0, 0.0, 0.0)))
        projected = svd(gto_overlap_matrix(system, packet) * reference.alpha.coefficients).U
        @test norm(up - projected * projected') < (electrons == (2, 2) ? 1.0e-6 : 1.0e-3)
        @test rank(matched.matching; atol = 1.0e-7) <= 2 * maximum(electrons)
    end
    @test norm(match_hartree_fock(system, lih; atoms = [li_atom, h_atom]).matching) < norm(match_hartree_fock(system, lih).matching)
    @test match_hartree_fock(system, lih; energy = -8.0).energy == -8.0

    @test_throws "not those of the system" match_hartree_fock(system, li)
    @test_throws "not those of the system" match_hartree_fock(system, li; center_weights = [1, 0])
    @test_throws "has the weight 0" match_hartree_fock(system, li; atoms = [li_atom, h_atom], center_weights = [1, 0], shift = (0, 0, -distance / 2))
    @test_throws "2 nuclei, but 1 atoms" neutral_atom_screening(system, [li_atom])
    @test_throws "at least one atom" neutral_atom_screening(system, [nothing, nothing])
    @test_throws "at the origin" neutral_atom_screening(system, [lih, h_atom])
    bare = ExternalGTOOrbitalPacket(lih.probes, lih.S_GG, ExternalGTOOrbitalSpinBlock(:restricted, lih.alpha.coefficients, lih.alpha.occupations))
    @test_throws "no orbital energies" match_hartree_fock(system, bare; energy = -7.98)
    @test_throws "has no energy" match_hartree_fock(system, bare)
    @test_throws "must be full" match_hartree_fock(system, li_atom; center_weights = [1, 0], shift = (0, 0, -distance / 2))

    # Files that somebody has changed: without the nuclei, without one spin, or with the coefficients made orthonormal as if the Gaussians were.
    rebuilt(packet; provenance = packet.provenance, alpha = packet.alpha, beta = packet.beta) = ExternalGTOOrbitalPacket(packet.probes, packet.S_GG, alpha; beta, provenance)
    unknown = @test_logs (:warn, r"does not say for which nuclei") match_hartree_fock(system, rebuilt(lih; provenance = (;)); energy = -7.986061590719936)
    known = @test_logs match_hartree_fock(system, rebuilt(lih))
    # Nuclei without the numbers of electrons are enough for the check of the nuclei.
    (; nuclear_charges, nuclear_positions, energy) = lih.provenance.external_cartesian_gto
    @test known.one_body == (@test_logs match_hartree_fock(system, rebuilt(lih; provenance = (; external_cartesian_gto = (; nuclear_charges, nuclear_positions, energy))))).one_body
    @test unknown.one_body == known.one_body && known.energy == lih.provenance.external_cartesian_gto.energy
    @test_logs (:warn, r"does not say for which nuclei") match_hartree_fock(system, rebuilt(lih; provenance = (; external_cartesian_gto = (; energy))))
    alone = (; center_weights = [1, 0], shift = (0, 0, -distance / 2))
    @test_throws "2 + 1 electrons of the two spins, but it holds 2 + 0" match_hartree_fock(system, rebuilt(li; beta = nothing); alone...)
    total = (; external_cartesian_gto = Base.structdiff(li.provenance.external_cartesian_gto, NamedTuple{(:nalpha, :nbeta)}))
    @test_throws "made for 3 electrons, but it holds 2 + 0" match_hartree_fock(system, rebuilt(li; beta = nothing, provenance = total); alone...)
    turned = ExternalGTOOrbitalSpinBlock(:restricted, Matrix(qr(lih.alpha.coefficients).Q), lih.alpha.occupations; lih.alpha.energies)
    @test_throws "not orthonormal in the overlap matrix" match_hartree_fock(system, rebuilt(lih; alpha = turned))

    # Orbitals for other nuclei, as when a length was in Å.
    @test_logs import_external_gto_orbitals(system, lih)
    stretched = (; external_cartesian_gto = (; nuclear_charges, nuclear_positions = nuclear_positions ./ 0.529177210903, energy))
    @test_logs (:warn,) import_external_gto_orbitals(system, rebuilt(lih; provenance = stretched))
    # Nothing to compare: a system made from a working basis does not know its nuclei, and a provenance can be anything.
    places = vec(nuclear_positions[:, 3])
    expansion = coulomb_gaussian_expansion(doacc = false)
    working = cartesian_collinear_working_basis(places, nuclear_charges; q = 3, expansion)
    bare = cartesian_residual_gto_mwg_system(working, places, nuclear_charges; supplement = lih.probes, expansion)
    lying = (; external_cartesian_gto = (; nuclear_charges, nuclear_positions = Matrix(nuclear_positions'), energy))
    for (basis, packet) in ((bare, lih), (system, rebuilt(lih; provenance = "LiH")), (system, rebuilt(lih; provenance = nothing)), (system, rebuilt(lih; provenance = lying)))
        imported = @test_logs import_external_gto_orbitals(basis, packet)
        @test norm(imported.alpha.imported_coefficients)^2 ≈ 2 atol = 1.0e-3
    end
    small = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 3, keep_within = 4.0), supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1))
    @test_throws ArgumentError match_hartree_fock(small, lih; atoms = [li_atom, h_atom])

    # The shift holds for gausslets only. With all functions the call stops.
    weights, gausslets = integral_weights(system), gausslet_range(system)
    @test all(i -> 5 < weights[i]^2 * V[i, i]^3 < 20, gausslets)
    @test_throws "do not fit together for a gausslet" onsite_shift(V, weights; gausslets = eachindex(weights))

    # With a large cutoff nothing is left of the Gaussians of lithium.
    @test_logs (:warn, r"no added Gaussian is left at nucleus 1") cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 3),
        supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1, cutoff = 0.05, below_cutoff = :drop))
end

@testset "One change of h for two spins that hardly differ" begin
    # Up and down orbitals that differ by an angle of 0.05, and fields that differ a little in another direction.
    n, angle, field = 6, 0.05, 0.01
    unit(k) = [i == k ? 1.0 : 0.0 for i in 1:n]
    up, down = reshape(unit(1), n, 1), reshape(cos(angle) .* unit(1) .+ sin(angle) .* unit(2), n, 1)
    X = GaussletBases._common_change((up, down), (reshape(0.3 .* unit(3) .+ field .* unit(4), n, 1), reshape(0.3 .* unit(3) .- field .* unit(4), n, 1)))
    @test X ≈ X' && norm(X * up - 0.3 .* unit(3)) < 1.0e-3            # what the two have in common, and not field / angle
end

@testset "The pair correction of LiH from its atoms" begin
    distance = 3.015
    places = [(0.0, 0.0, -distance / 2), (0.0, 0.0, distance / 2)]
    nuclei = (; atom_symbols = ["Li", "H"], nuclear_charges = [3.0, 1.0], atom_locations = places, nup = 2, ndn = 2)
    system = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 3), supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1))
    lih, li, li_atom, h_atom, h_minus = _pyscf_packet.(("lih", "li", "li_atom", "h_atom", "h_minus"))
    lithium = (; neutral = li_atom, reference = li, groups = [(up = [1], down = [1], others = (up = [2], down = Int[]))], references = [-0.042846977])
    hydrogen = (; neutral = h_atom, reference = h_minus, groups = [(up = [1], down = [1])], references = [-0.039821282])
    result = @test_logs atomic_pair_correction(system, [lithium, hydrogen])
    # The number of another atom in the table, against this atom's own one and a number that nobody knows.
    check(packet, reference) = GaussletBases._check_references(packet, [reference])
    @test_logs (:warn, r"pair energy of H-.*file with the pairs is of Li") (:warn, r"pair energy of Li.*file with the pairs is of H-") atomic_pair_correction(
        system, [(; lithium..., hydrogen.references), (; hydrogen..., lithium.references)])
    @test_logs (:warn, r"pair energy of Be") check(li, atomic_pair_energies("Be").valence)
    @test_logs (check(li, -0.042847); check(li, -0.0415); check(h_minus, -0.03982))

    # Each strength gives the pair energy of its atom.
    V, weights, gausslets = system.hamiltonian.electron_electron_ida, integral_weights(system), gausslet_range(system)
    b = onsite_shift(V, weights; gausslets)
    for (a, atom) in enumerate((lithium, hydrogen))
        alone = match_hartree_fock(system, atom.reference; atoms = [k == a ? atom.neutral : nothing for k in 1:2], center_weights = [k == a for k in 1:2], shift = places[a])
        corrected = onsite_pair_correction(V, only(result.lambdas[a]) .* b).interaction
        @test pair_energies(alone.one_body, V, alone.up, alone.down; corrected).opposite[1, 1] ≈ only(atom.references) atol = 1.0e-7
    end
    # The pair of H⁻ is loosely bound, and there are many states just above it. Without the state of the step before, a restart loses most of what was found.
    hydride = match_hartree_fock(system, h_minus; atoms = [nothing, h_atom], center_weights = [0, 1], shift = places[2])
    pair = GaussletBases._pair(hydride.one_body, V, [hydride.up, hydride.down], (1, 1), (2, 1))
    @test GaussletBases._solve(pair, V; tol = 1.0e-8, maxiter = 40).energy ≈ hydride.energy - hydride.constant + pair_energies(hydride.one_body, V, hydride.up, hydride.down).opposite[1, 1] atol = 1.0e-7
    @test_throws "atom 2" GaussletBases._naming_the_atom(2, 1.0) do
        GaussletBases._solve(pair, V; tol = 1.0e-8, maxiter = 5)
    end
    # Beside a nucleus a gausslet has the strength of that atom, and everywhere one between the two.
    strengths = result.correction.shifts[gausslets] ./ b[gausslets]
    positions = centers(system)[gausslets, :]
    low, high = extrema(only.(result.lambdas))
    for (place, lambda) in zip(places, only.(result.lambdas))
        nearest = argmin(vec(sum(abs2, positions .- collect(place)'; dims = 2)))
        @test strengths[nearest] ≈ lambda rtol = 0.02
    end
    inside = setdiff(eachindex(strengths), result.correction.set_to_zero)
    @test all(low - 1.0e-10 .<= strengths[inside] .<= high + 1.0e-10)
    # Most of the error of the pairs in the molecule is gone. The reference is a calculation at q = 7 with the bases of the paper.
    molecule = match_hartree_fock(system, lih; atoms = [li_atom, h_atom])
    reference = [-42782.798 -1150.222; -1150.222 -37282.431] ./ 1.0e6
    error(; keep...) = pair_energies(molecule.one_body, V, molecule.up, molecule.down; keep...).opposite - reference
    @test abs(sum(error(; corrected = result.correction.interaction))) < 0.1 * abs(sum(error()))
    @test result.kept > 0.99

    # At 4.5 bohr this basis fits badly, and the strength of hydrogen takes V away where the electrons are.
    far = cartesian_residual_gto_mwg_system((; nuclei..., atom_locations = [(0.0, 0.0, -2.25), (0.0, 0.0, 2.25)]); basis = (; q = 3),
        supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1))
    @test_logs (:warn, r"too strong for this basis at this geometry") atomic_pair_correction(far, [lithium, hydrogen])

    @test_throws "2 nuclei, but 1 atoms" atomic_pair_correction(system, [lithium])
    @test_throws "the neutral atom has 2" atomic_pair_correction(system, [merge(lithium, (; reference = h_minus, groups = hydrogen.groups)), hydrogen])
    # The orbitals of the neutral atom can be named by themselves.
    @test GaussletBases._shells(lithium) == GaussletBases._shells((; lithium..., shells = [1:2])) == [[1, 2]]
    @test_throws "the neutral atom has 2" atomic_pair_correction(system, [(; lithium..., shells = [[1]]), hydrogen])
    @test_throws "has 2.0 electrons" atomic_pair_correction(system, [lithium, (; hydrogen..., neutral = h_minus)])
end

@testset "The pair correction of an atom with a core and a valence shell" begin
    nucleus = (; atom_symbols = ["Ne"], nuclear_charges = [10.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 5, ndn = 5)
    system = cartesian_residual_gto_mwg_system(nucleus; basis = (; q = 3, padding = 4.0), supplement = (; basis_by_center = ["cc-pV6Z"], lmax = 1))
    ne, energies = _pyscf_packet("ne"), atomic_pair_energies("Ne")
    groups, references = [(up = [1], down = [1]), (up = 2:5, down = 2:5)], [energies.core, energies.valence]
    neon = (; neutral = ne, reference = ne, groups, references)
    result = atomic_pair_correction(system, [neon])

    # The same fit step by step, with the hybrids.
    V, weights, gausslets = system.hamiltonian.electron_electron_ida, integral_weights(system), gausslet_range(system)
    alone = match_hartree_fock(system, ne; atoms = [ne])
    orbitals = hcat(alone.up[:, 1], atomic_hybrids(position_matrices(system), alone.up[:, 2:5]))
    fit = fit_onsite_pair_correction(alone.one_body, V, orbitals, orbitals, weights; gausslets, groups, references)
    core, valence = fit.lambdas
    @test only(result.lambdas) ≈ [core, valence] rtol = 1.0e-5
    # Beside the nucleus nearly all electrons are in the core, and far out all are in the valence shell.
    strengths = result.correction.shifts[gausslets] ./ onsite_shift(V, weights; gausslets)[gausslets]
    distances = sqrt.(vec(sum(abs2, centers(system)[gausslets, :]; dims = 2)))
    outside = setdiff(findall(>(1.5), distances), result.correction.set_to_zero)
    @test strengths[argmin(distances)] ≈ core rtol = 0.1
    @test all(isapprox.(strengths[outside], valence; rtol = 0.02))

    # The order of the orbitals in the file of the neutral atom does not matter.
    turned = ne.alpha
    turned = ExternalGTOOrbitalSpinBlock(turned.spin, turned.coefficients[:, [2, 1, 3, 4, 5]], turned.occupations[[2, 1, 3, 4, 5]]; energies = turned.energies[[2, 1, 3, 4, 5]])
    again = atomic_pair_correction(system, [(; neon..., neutral = ExternalGTOOrbitalPacket(ne.probes, ne.S_GG, turned; ne.provenance))])
    @test again.correction.shifts ≈ result.correction.shifts rtol = 1.0e-6
    @test_throws "must have the order of the groups" atomic_pair_correction(system, [(; neon..., shells = [2:5, [1]])])
    # The numbers of electrons alone do not show it in beryllium, which has two in each shell.
    closed = [(; coefficients = zeros(2, 2), occupations = [2.0, 2.0])]
    pair(k) = (up = [k], down = [k])
    @test isnothing(GaussletBases._check_shells(closed, [[1], [2]], [pair(1), pair(2)]))
    @test_throws "must have the order of the groups" GaussletBases._check_shells(closed, [[2], [1]], [pair(1), pair(2)])
end

@testset "Pair energies of the atoms" begin
    # The sums over the pairs, in microhartree, as they were computed with more digits than the table has.
    sums = Dict("He" => (-42044.38, 0.0), "Li" => (-44669.24, -711.49), "Be" => (-93340.22, -1734.30), "B" => (-126570.84, -8487.13), "C" => (-144342.83, -23028.16),
        "N" => (-148509.39, -45199.64), "O" => (-212272.16, -54789.72), "F" => (-271361.50, -72839.25), "Ne" => (-326501.72, -98812.21))
    electrons = Dict("H-" => (1, 1), "He" => (1, 1), "Li" => (2, 1), "Be" => (2, 2), "B" => (3, 2), "C" => (4, 2), "N" => (5, 2), "O" => (5, 3), "F" => (5, 4), "Ne" => (5, 5))
    for (symbol, (up, down)) in electrons
        atom = atomic_pair_energies(symbol)
        number(chosen) = sum(pair.count for pair in atom.pairs if chosen(pair.spins); init = 0)
        rounding = 0.006e-6 * number(spin -> true)
        @test number(==(:opposite)) == up * down && number(!=(:opposite)) == up * (up - 1) ÷ 2 + down * (down - 1) ÷ 2
        symbol == "H-" || @test all(isapprox.((atom.opposite, atom.parallel), sums[symbol] .* 1.0e-6; atol = rounding))
    end
    # Two electrons are a single pair: with it the energies are the exact ones.
    helium, hydride, beryllium = atomic_pair_energies.(("He", "H-", "Be"))
    @test helium.hartree_fock + helium.core ≈ -2.903724377 atol = 6.0e-9
    @test hydride.hartree_fock + hydride.core ≈ -0.5277510165 atol = 6.0e-9
    @test beryllium.core ≈ -0.04267482 && beryllium.valence ≈ -0.0461437 && helium.valence == 0
    @test_throws "not for \"Na\"" atomic_pair_energies("Na")
    # The constant C needs the same pairs on both sides.
    found = PairEnergies(fill(-0.01, 2, 2), [0.0 -0.001; 0.0 0.0], [0.0 -0.001; 0.0 0.0])
    @test missing_pair_energy(beryllium, found) ≈ beryllium.opposite + beryllium.parallel + 0.042
    @test_throws "6 pairs with opposite" missing_pair_energy(atomic_pair_energies("B"), found)
end

@testset "Atoms in fine radial functions times harmonics" begin
    # The Hartree-Fock limits, as in the tables of the papers.
    for (Z, nup, ndn, limit) in ((3, 2, 1, -7.432750921), (4, 2, 2, -14.573023168), (7, 5, 2, -54.404548303))
        atom = atomic_hartree_fock(Z; nup, ndn)
        @test atom.energy ≈ limit atol = 1.0e-9
        @test (size(atom.up, 2), size(atom.down, 2)) == (nup, ndn) && atom.up' * atom.up ≈ I && atom.down' * atom.down ≈ I
    end
    hydrogen = atomic_hartree_fock(1; nup = 1, ndn = 0)
    @test hydrogen.energy ≈ -0.5 atol = 1.0e-9
    @test match_hartree_fock(atomic_gausslet_system(hydrogen; spheres = "Ih_12")).energy == hydrogen.energy
    # Three electrons of one spin, one of them in a p orbital: here the matching needs several steps, and the other spin stays empty.
    radial = build_paper_parity_radial_basis(; rmax = 15.0, mapping = AsinhMapping(c = 1.6 / 3, s = 0.8))
    matched = match_hartree_fock(atomic_gausslet_system(atomic_hartree_fock(3; nup = 3, ndn = 0, lmax = 3, radial); spheres = "Ih_12"))
    fock, C = GaussletBases._spin_fock(matched.one_body, matched.interaction, matched.up, matched.down)[1], matched.up
    @test size(matched.down, 2) == 0 && C' * C ≈ I && norm(fock * C - C * (C' * fock * C)) < 1.0e-8
    @test eigvals(Symmetric(C' * fock * C)) ≈ eigvals(Symmetric(fock))[1:3] atol = 1.0e-9

    # He⁻ is not bound in Hartree–Fock: its energy is above that of He, and depends on where the basis ends.
    unbound = @test_logs (:warn, r"does not bind") atomic_hartree_fock(2; nup = 2, ndn = 1)
    @test unbound.energy > -2.861679995612 + 0.005
    @test_throws "only the shells 1s, 2s and 2p" atomic_hartree_fock(11; nup = 6, ndn = 5)
    @test_throws "not more down" atomic_hartree_fock(4; nup = 1, ndn = 3)
    @test_throws "for one spin only" atomic_hartree_fock(6; nup = 3, ndn = 3)
    @test_throws "needs lmax = 3" atomic_hartree_fock(5; nup = 3, ndn = 2, lmax = 1)
end

@testset "Atoms with a partly filled shell: harmonics against angular gausslets" begin
    for (Z, nup, ndn, along_z) in ((5, 3, 2, (:up, 3)), (8, 5, 3, (:down, 3)))
        # Both calculations have the same radial functions, so only the directions differ.
        radial = build_paper_parity_radial_basis(; rmax = 15.0, mapping = AsinhMapping(c = 1.6 / Z, s = 0.8))
        atom = atomic_hartree_fock(Z; nup, ndn, lmax = 3, radial)
        # All harmonics up to l = 3, with the start of the library, give the same energies. The orientation of the atom is another one.
        operators = atomic_ida_operators(atomic_operators(radial, radial_quadrature(radial); Z, lmax = 3); lmax = 3)
        full = uhf_scf(operators; nalpha = nup, nbeta = ndn)
        @test full.converged
        @test atom.energy ≈ full.energy atol = 1.0e-9
        @test atom.up_energies ≈ full.orbital_energies_alpha[1:nup] atol = 1.0e-6
        again = uhf_scf(operators; nalpha = nup, nbeta = ndn, start = (full.density_alpha, full.density_beta))
        @test again.converged && again.iterations < 5
        @test again.energy ≈ full.energy atol = 1.0e-10
        # The lone p electron of a spin is in p_z.
        orbital = reshape(getfield(atom, along_z[1])[:, along_z[2]], length(radial), :)
        @test sum(abs2, orbital[:, [c.m == 0 for c in atom.channels]]) ≈ 1 atol = 1.0e-8

        # The energy of the orbitals in angular gausslets. A wrong sign of a harmonic would raise it by 1e-3 Ha.
        system = atomic_gausslet_system(atom; radial, spheres = "Ih_32", orbitals = String[])
        @test length(system.shells) == 32 * length(radial) && gausslet_range(system) == eachindex(system.shells)
        @test sum(abs2, system.up; dims = 1) ≈ ones(1, nup) atol = 1.0e-4
        h, V = one_body_hamiltonian(system), system.interaction
        n = vec(sum(abs2, system.up; dims = 2) + sum(abs2, system.down; dims = 2))
        exchange = sum(dot(C * C', V .* (C * C')) for C in (system.up, system.down))
        @test dot(system.up, h, system.up) + dot(system.down, h, system.down) + (dot(n, V, n) - exchange) / 2 ≈ atom.energy atol = 2.0e-5

        # X does the same to p_x, p_y and p_z, although the density of the atom is no sphere.
        small = atomic_gausslet_system(atom; radial, spheres = "Ih_12", orbitals = String[])
        p = kron(I(length(radial)), angular_moments(coiflet_angular_profile("Ih_12"), 1)')
        # What X does to a p function of one shell and one of another, minus the mean over the three directions
        directions(X) = (Y = reshape(p' * X * p, 3, length(radial), 3, length(radial)); Y .- [m == k ? sum(Y[q, a, q, b] for q in 1:3) / 3 : 0.0
            for m in 1:3, a in eachindex(centers(radial)), k in 1:3, b in eachindex(centers(radial))])
        X = match_hartree_fock(small).matching
        @test maximum(abs, directions(X)) < 1.0e-10 * maximum(abs, p' * X * p)
        @test_throws "already hold" atomic_gausslet_system(atom; radial, spheres = "Ih_12", orbitals = ["1s"])
    end
end

@testset "Atoms with orbitals of a finer calculation" begin
    # A p orbital that is added to neon, against the formulas of Slater. All integrals are sums over a grid of the test.
    neon = atomic_hartree_fock(10; nup = 5, ndn = 5)
    radial = build_paper_parity_radial_basis(; rmax = 15.0, mapping = AsinhMapping(c = 1.6 / 10, s = 0.5))
    system = atomic_gausslet_system(neon; radial, spheres = "Ih_12", orbitals = ["2p"])
    x, y, z = last(gausslet_range(system)) .+ (3, 1, 2)
    t = ((1:40000) .- 0.5) .* (10.5 / 40000)          # the middle of each step, because the integrand of the kinetic energy is not zero at r = 0
    r, w = 0.01 .* sinh.(t), step(t) .* 0.01 .* cosh.(t)
    orbital = reshape(neon.up[:, 3], length(neon.radial), :)
    part = orbital[:, argmax(norm.(eachcol(orbital)))]
    chi, dchi = evaluate_basis(radial, r), evaluate_basis(radial, r; derivative = 1)
    u, du = evaluate_basis(neon.radial, r) * part, evaluate_basis(neon.radial, r; derivative = 1) * part
    inside = chi' * (w .* u)
    R, dR = u - chi * inside, du - dchi * inside
    size_of_R = sqrt(sum(w .* R .^ 2))
    R, dR = R / size_of_R, dR / size_of_R
    # The potential of the density R² for one L, and its energy with another density.
    inner(f) = cumsum(w .* f) - w .* f ./ 2
    potential(L) = inner(R .^ 2 .* r .^ L) ./ r .^ (L + 1) + (f = R .^ 2 ./ r .^ (L + 1); (sum(w .* f) .- inner(f)) .* r .^ L)
    F0, F2 = (sum(w .* R .^ 2 .* potential(L)) for L in (0, 2))
    V, h = system.interaction, system.one_body
    @test V[z, z] ≈ F0 + 4F2 / 25 rtol = 1.0e-6
    @test V[x, z] ≈ F0 - 2F2 / 25 rtol = 1.0e-6
    @test V[x, x] ≈ V[y, y] ≈ V[z, z] && V[x, y] ≈ V[x, z] ≈ V[y, z]
    @test h[x, x] ≈ h[y, y] ≈ h[z, z]
    @test h[z, z] ≈ sum(w .* (dR .^ 2 ./ 2 + (1 ./ r .^ 2 - 10 ./ r) .* R .^ 2)) rtol = 1.0e-6
    # With a gausslet: the mean over a sphere holds only the potential for L = 0.
    sphere = cubature_sphere_point_set("Ih_12")
    for shell in (4, 9, 14)
        on_shell = findall(==(shell), system.shells)
        point = chi[:, shell] ./ sum(w .* chi[:, shell])
        @test dot(sphere.cubature_weights, V[on_shell, z]) / 4pi ≈ sum(w .* point .* potential(0)) rtol = 1.0e-6
        @test integral_weights(system)[on_shell] ≈ sqrt.(sphere.cubature_weights) .* sum(w .* r .* chi[:, shell]) rtol = 1.0e-6
    end
    @test integral_weights(system)[[x, y, z]] == zeros(3)
    # A gausslet sits on its shell in the direction of its point on the sphere.
    @test centers(system) ≈ [kron(centers(radial), sphere.point_set.coordinates); zeros(3, 3)] rtol = 1.0e-6

    # With all orbitals the basis holds the finer state, because in neon both spins have the same orbitals. So h gives its one-electron energy, whatever the angular functions are.
    system = atomic_gausslet_system(neon; radial, spheres = "Ih_12")
    @test length(system.shells) == 18 * 12 + 5 && gausslet_range(system) == 1:216
    @test system.up' * system.up ≈ I && system.down' * system.down ≈ I
    fine = atomic_one_body_operators(atomic_operators(neon.radial, radial_quadrature(neon.radial); Z = 10.0, lmax = 1); lmax = 1).hamiltonian
    @test dot(system.up, system.one_body, system.up) ≈ dot(neon.up, fine, neon.up) atol = 1.0e-7

    # After the matching, Hartree-Fock from h alone finds the energy of the finer calculation.
    for (Z, nup, ndn) in ((4, 2, 2), (3, 2, 1))
        atom = atomic_hartree_fock(Z; nup, ndn)
        small = atomic_gausslet_system(atom; spheres = "Ih_12")
        @test length(small.shells) == 194
        matched = match_hartree_fock(small)
        energy, up = _hartree_fock_from_h(matched.one_body, matched.interaction, nup, ndn)
        @test energy + matched.constant ≈ atom.energy atol = 1.0e-8
        @test norm(up - small.up * small.up') < (nup == ndn ? 1.0e-6 : 2.0e-3)
        @test match_hartree_fock(small; energy = -15.0).energy == -15.0
    end
    @test_throws "but not \"3d\"" atomic_gausslet_system(neon; radial, spheres = "Ih_12", orbitals = ["3d"])
end
