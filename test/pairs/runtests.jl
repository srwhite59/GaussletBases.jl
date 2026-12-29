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
    b = onsite_shift(Diagonal(1.88 ./ side), side .^ 1.5)
    @test b ≈ fill(-32 * (sqrt(2) - 1) / (3pi * 1.88^3), 3) rtol = 1.0e-14
    @test onsite_shift(Diagonal(1.88 ./ side), side .^ 1.5; gausslets = 1:2)[3] == 0
    @test_throws "function 2" onsite_shift([1.0 0.0; 0.0 0.0], [1.0, 1.0])
    @test_throws DimensionMismatch onsite_shift([1.0 0.0; 0.0 1.0], [1.0])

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

@testset "On-site pair correction: pair energies and the fit" begin
    h, V, weights = _small_model(7; seed = 3)
    orbitals = eigen(Symmetric(h + Diagonal(vec(sum(V; dims = 2)) ./ 3))).vectors
    up, down = orbitals[:, 1:3] * qr(_numbers(5, 3, 3) .- 0.5).Q, orbitals[:, 1:2]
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
    three = orbitals[:, 1:3] * qr(_numbers(8, 3, 3) .- 0.5).Q
    fractions = group_fractions(hcat(2 .* three[:, 1] .^ 2, 2 .* (three[:, 2] .^ 2 + three[:, 3] .^ 2)))
    target = pair_energies(h, V, three, three; corrected = onsite_pair_correction(V, (fractions * [0.06, 0.03]) .* b).interaction).opposite
    fit = fit_onsite_pair_correction(h, V, three, three, weights; groups, references = [target[1, 1], target[2, 2] + target[3, 3]],
        gausslets = 1:6, start = [0.02, 0.05], tol = 1.0e-10)
    @test fit.lambdas ≈ [0.06, 0.03] atol = 1.0e-6
    @test fit.correction.shifts ≈ (fractions * [0.06, 0.03]) .* b atol = 1.0e-7
    @test 0.9 < fit.kept < 1

    # An electron without a partner takes the strength of another group, and its pairs do not count.
    lone = (up = [1], down = [1], others = (up = [2, 3], down = [2]))
    alone = fit_onsite_pair_correction(h, V, up, down, weights; groups = [lone], references = [pair_energies(h, V, up, down;
        corrected = onsite_pair_correction(V, 0.05 .* b).interaction).opposite[1, 1]], gausslets = 1:6, start = [0.02])
    @test alone.lambdas ≈ [0.05] atol = 1.0e-6
    @test alone.correction.shifts ≈ 0.05 .* b atol = 1.0e-7

    @test_throws "must stand in one group" fit_onsite_pair_correction(h, V, three, three, weights; groups = groups[1:1], references = [-0.1])
    @test_throws "no pair with opposite spins" fit_onsite_pair_correction(h, V, up, down, weights; references = [-0.1, -0.1],
        groups = [(up = [1, 2], down = [1, 2]), (up = [3], down = Int[])])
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
    @test_throws "2 nuclei, but 1 atoms" neutral_atom_screening(system, [li_atom])
    @test_throws "at least one atom" neutral_atom_screening(system, [nothing, nothing])
    @test_throws "at the origin" neutral_atom_screening(system, [lih, h_atom])
    bare = ExternalGTOOrbitalPacket(lih.probes, lih.S_GG, ExternalGTOOrbitalSpinBlock(:restricted, lih.alpha.coefficients, lih.alpha.occupations))
    @test_throws "no orbital energies" match_hartree_fock(system, bare; energy = -7.98)
    @test_throws "has no energy" match_hartree_fock(system, bare)
    @test_throws "must be full" match_hartree_fock(system, li_atom; center_weights = [1, 0], shift = (0, 0, -distance / 2))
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
    result = atomic_pair_correction(system, [lithium, hydrogen])

    # Each strength gives the pair energy of its atom.
    V, weights, gausslets = system.hamiltonian.electron_electron_ida, integral_weights(system), gausslet_range(system)
    b = onsite_shift(V, weights; gausslets)
    for (a, atom) in enumerate((lithium, hydrogen))
        alone = match_hartree_fock(system, atom.reference; atoms = [k == a ? atom.neutral : nothing for k in 1:2], center_weights = [k == a for k in 1:2], shift = places[a])
        corrected = onsite_pair_correction(V, only(result.lambdas[a]) .* b).interaction
        @test pair_energies(alone.one_body, V, alone.up, alone.down; corrected).opposite[1, 1] ≈ only(atom.references) atol = 1.0e-7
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

    @test_throws "2 nuclei, but 1 atoms" atomic_pair_correction(system, [lithium])
    @test_throws "the neutral atom has 2" atomic_pair_correction(system, [merge(lithium, (; reference = h_minus, groups = hydrogen.groups)), hydrogen])
    # The orbitals of the neutral atom can be named by themselves.
    @test GaussletBases._shells(lithium) == GaussletBases._shells((; lithium..., shells = [1:2])) == [[1, 2]]
    @test_throws "the neutral atom has 2" atomic_pair_correction(system, [(; lithium..., shells = [[1]]), hydrogen])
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
end
