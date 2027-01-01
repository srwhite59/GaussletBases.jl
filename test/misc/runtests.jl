using SHA

@testset "Union of protected occupied orbitals" begin
    CRG = GaussletBases.CartesianResidualGaussians
    S = Matrix{Float64}(I, 3, 3)
    Y1 = reshape([1.0, 0.0, 0.0], 3, 1)
    Y2 = reshape([0.6, 0.8, 0.0], 3, 1)
    union_result = CRG.protected_occupied_union(S, [Y1, Y2])
    @test union_result.retained_rank == 2
    @test union_result.gram_eigenvalues ≈ [0.4, 1.6]
    @test maximum(union_result.recovery_losses) < 1.0e-12
    duplicate_result = CRG.protected_occupied_union(S, [Y1, Y1])
    @test duplicate_result.retained_rank == 1
    @test maximum(duplicate_result.recovery_losses) < 1.0e-12
    @test_throws ArgumentError CRG.protected_occupied_union(S, [1.1 .* Y1, Y2])
end

@testset "numerical-complete residual metric contract" begin
    CRG = GaussletBases.CartesianResidualGaussians
    labels = ["a_s1", "a_s2"]
    centers = NTuple{3,Float64}[(0.0, 0.0, 0.0), (0.0, 0.0, 0.0)]
    owners = [1, 1]
    S_AA = Matrix{Float64}(I, 2, 2)
    X = Diagonal([sqrt(1.0 - 2.0e-10), 1.0]) |> Matrix
    residual = CRG.build_residual_gaussian_basis(
        2, X, S_AA, labels, centers, owners;
        residual_occupation_cutoff = 1.0e-10,
        residual_injection_cutoff = 0.0,
        residual_compactness = nothing)
    @test residual.candidate_count == 2
    @test residual.residual_dimension == 1
    @test residual.residual_occupations[1] > 1.0e-10
    @test isnothing(residual.injected_G)
    @test norm(residual.T_G + X * residual.T_A, Inf) <= 1.0e-10
    @test norm(CRG.residual_gaussian_overlap(
        residual.T_G, residual.T_A, X, S_AA) - I, Inf) <= 1.0e-10

    malformed_X = copy(X)
    malformed_X[1, 1] = sqrt(1.0 + 1.0e-6)
    @test_throws ArgumentError CRG.build_residual_gaussian_basis(
        2, malformed_X, S_AA, labels, centers, owners;
        residual_occupation_cutoff = 1.0e-10,
        residual_injection_cutoff = 0.0,
        residual_compactness = nothing)
end

@testset "residual premerge cancellation and injected contribution" begin
    CRG = GaussletBases.CartesianResidualGaussians
    setprecision(BigFloat, 256) do
        X = [sin(i + 2j) / 8 for i in 1:16, j in 1:3]
        A0 = 3000 .* [1.0 0.2 0.0; 0.0 1.0 0.3; 0.1 0.0 1.0]
        S = X' * X + Matrix{Float64}(I, 3, 3) / 3000^2
        B = BigFloat.([Matrix{Float64}(I, 16, 16) X; X' S])
        for amplitude in (0.0, 0.25)
            D = [amplitude * cos(2i + j) for i in 1:16, j in 1:3]
            G0 = -X * A0 + D
            G, A = CRG.finalize_residual_gaussian_transform(
                G0, A0, X, S, 1e-12, 1e-12, 5e-8)
            R = BigFloat.([G; A])
            @test maximum(abs, R' * B * R - I) <= 5e-8
            @test maximum(abs, CRG.residual_gaussian_overlap(G, A, X, S) - I) <= 1e-7
            if amplitude > 0
                C = BigFloat.(X) * BigFloat.(A0)
                exact = BigFloat.([G0; A0])' * B * BigFloat.([G0; A0])
                without_D = BigFloat.(A0)' * BigFloat.(S) * BigFloat.(A0) - C' * C
                @test maximum(abs, exact - without_D) > 0.1
            end
        end
        @test_throws ArgumentError CRG.finalize_residual_gaussian_transform(
            -X * A0, A0, X, S, 1e-12, 1e-12, 0.0)
        for Sbad in ([-1.0 0.0; 0.0 1.0], [1e-14 0.0; 0.0 1.0])
            @test_throws ArgumentError CRG.finalize_residual_gaussian_transform(
                zeros(2, 2), Matrix{Float64}(I, 2, 2), zeros(2, 2), Sbad,
                1e-12, 1e-12, 5e-8)
        end
    end
end

@testset "residual selection before finalization" begin
    R=GaussletBases.CartesianResidualGaussians
    X=[sqrt(.999) 0.;0. inv(sqrt(2.));0. 0.]; S=Matrix{Float64}(I,2,2)
    labels=["near","residual"]; centers=fill((0.,0.,0.),2); owners=[1,1]
    seen=Ref(false)
    function finalize(G,A,x,s,ta,tr,it,ot)
        seen[]=true
        @test G == -x*A
        @test A == R.owner_residual_gaussian_block(x,s,owners,1,2,1e-8,1e-12,1e-12).T_A
        R._matrix_residual_finalize(G,A,x,s,ta,tr,it,ot)
    end
    a=R.build_residual_gaussian_basis(3,X,S,labels,centers,owners)
    b=R._build_residual_gaussian_basis(finalize,3,X,S,labels,centers,owners)
    @test seen[] && all(getfield(a,k)==getfield(b,k) for k in fieldnames(typeof(a)))
    seen[]=false
    a=R.build_residual_gaussian_basis(3,X,S,labels,centers,owners;residual_injection_cutoff=.01)
    b=R._build_residual_gaussian_basis(finalize,3,X,S,labels,centers,owners;residual_injection_cutoff=.01)
    @test !seen[] && all(getfield(a,k)==getfield(b,k) for k in fieldnames(typeof(a)))
    @test a.injected_G !== nothing
    @test_throws r"direct injected-G MWG interaction is unsupported" R.assemble_residual_ida_interaction(nothing,nothing,nothing,a,nothing; expansion=nothing)
    @test_throws ArgumentError R.build_residual_gaussian_basis(3,zeros(3,2),ones(2,2),labels,centers,[1,2])
end

@testset "vendored legacy BasisSets provenance" begin
    path = joinpath(_PROJECT_ROOT, "data", "legacy", "BasisSets")
    text = read(path, String)
    body_start = findfirst("#BASIS SET:", text)
    @test body_start !== nothing
    body = text[first(body_start):end]
    normalized_body = join((replace(line, r"[ \t]+$" => "")
        for line in split(body, '\n'; keepempty = true)), '\n')
    @test bytes2hex(sha256(codeunits(normalized_body))) ==
        "47e8c865cb1132280289da8f3cc81575b5fea643dbb7e2403049b8b85ac59585"
    @test count(line -> startswith(line, "#BASIS SET:"), eachline(path)) == 60

    expected = [
        ("H", "cc-pVTZ", 6, 8),
        ("H", "cc-pVQZ", 10, 12),
        ("Be", "cc-pV5Z", 21, 42),
        ("Ne", "cc-pV5Z", 21, 54),
        ("Cr", "cc-pV5Z", 33, 435),
        ("C", "cc-pVDZ", 6, 22),
    ]
    for (atom, basis, shell_count, primitive_count) in expected
        shells, parsed_path = GaussletBases._legacy_basis_shells(
            atom, basis; basisfile = path)
        @test parsed_path == path
        @test length(shells) == shell_count
        @test sum(length(shell[2]) for shell in shells) == primitive_count
    end
end

@testset "Gaussian basis sets are read completely" begin
    RD = GaussletBases.CartesianReferenceDensity
    # One electron at the nucleus, in the s functions of the sets whose first shell has two columns of coefficients. The energies
    # are from PySCF, which has its own copy of these sets.
    for (atom, Z, name, energy) in (("B", 5, "cc-pVDZ", -12.45345023258454), ("C", 6, "cc-pVDZ", -17.95310204436264),
            ("N", 7, "cc-pVDZ-uncon", -24.451968336519073), ("O", 8, "cc-pVDZ", -31.950664528504536),
            ("F", 9, "cc-pVDZ", -40.44890871984782), ("Ne", 10, "cc-pVDZ", -49.946808272114794),
            ("Be", 4, "cc-pVTZ", -7.979314211620148))
        gaussians = basis_representation(legacy_atomic_gaussian_supplement(atom, name))
        S, T = RD._supplement_overlap_kinetic(gaussians)
        attraction = RD._nuclear_matrix(gaussians, Z, (0.0, 0.0, 0.0), coulomb_gaussian_expansion())
        @test eigvals(Symmetric(T + attraction), Symmetric(S))[1] ≈ energy atol = 1.0e-8 rtol = 0
    end
    # Uncontracted, each primitive counts once: 9 s, 4 p and 1 d.
    for atom in ("C", "N")
        gaussians = basis_representation(legacy_atomic_gaussian_supplement(atom, "cc-pVDZ"; lmax = 2, uncontracted = true))
        @test length(gaussians.orbitals) == 9 + 3 * 4 + 6
    end
    # A line that does not fit stops the reader.
    set = "#BASIS SET: He test\nHe    S\n  2.0   0.5   0.1\n  1.0   0.5   0.2\n"
    mktempdir() do folder
        path = joinpath(folder, "sets")
        read_set(text) = (write(path, text); first(GaussletBases._legacy_basis_shells("He", "test"; basisfile = path)))
        @test read_set(set) == [(0, [2.0, 1.0], [0.5, 0.5]), (0, [2.0, 1.0], [0.1, 0.2])]
        # Uncontracted, a primitive counts once, also when one shell names it twice.
        read_set("#BASIS SET: He test\nHe    S\n  2.0   0.5\n  2.0   0.1\n  1.0   0.5\nHe    S\n  1.0   1.0\n")
        twice = legacy_atomic_gaussian_supplement("He", "test"; lmax = 0, uncontracted = true, basisfile = path)
        @test [orbital.exponents[findall(!iszero, orbital.coefficients)] for orbital in basis_representation(twice).orbitals] == [[2.0], [1.0]]
        for line in ("  0.5   0.5", "S   3   1.00", "  0.5   abc", "He    S", "  -0.5   0.5   0.5", "  0.5   0.5   NaN")
            @test_throws ArgumentError read_set(set * line * "\n")
        end
        # The next set of the same element ends this one, whatever its name, and can be read as well.
        for header in ("#BASIS SET: He 6-31G*", "#BASIS SET: He cc-pV(T+d)Z", "# basis set: He next", "#BASIS SET: (4s) -> [2s]")
            @test read_set(set * header * "\nHe    S\n  0.3   1.0\n") == read_set(set)
        end
        @test read_set("#BASIS SET: He 6-31G*\nHe    S\n  0.3   1.0\n" * set) == read_set(set)
        write(path, set * "#BASIS SET: He 6-31G*\n#BASIS SET: (4s) -> [1s]\nHe    S\n  0.3   1.0\n")
        @test first(GaussletBases._legacy_basis_shells("He", "6-31g*"; basisfile = path)) == [(0, [0.3], [1.0])]
    end
end

@testset "One Gaussian in place of each contracted s function" begin
    for (atom, name) in (("He", "cc-pVTZ"), ("Be", "cc-pVDZ"), ("H", "STO-6G"))
        set = legacy_atomic_gaussian_supplement(atom, name)
        shell = first(set.shells)
        # The function in space, with coefficients for normalized Gaussians, and its mean square width from the integrals over r.
        r = range(0.0, 15.0; length = 30_001)
        R = sum(c .* (2a / pi)^(3 / 4) .* exp.(-a .* r .^ 2) for (a, c) in zip(shell.exponents, shell.coefficients))
        @test first(set.widths) ≈ sqrt(2 / 3 * sum(r .^ 4 .* R .^ 2) / sum(r .^ 2 .* R .^ 2)) rtol = 1.0e-5
        along(x) = [(2a / pi)^(3 / 4) * exp(-a * x^2) for a in set.primitive_exponents]
        @test set.contraction_matrix[:, 1]' * along(0.7) / (set.contraction_matrix[:, 1]' * along(0.0)) ≈ R[1401] / R[1] rtol = 1.0e-12
    end
    single = legacy_atomic_gaussian_supplement("He", "cc-pVTZ"; uncontracted = true)
    shifted = legacy_atomic_gaussian_supplement("He", "cc-pVTZ"; center = 0.5)
    @test only(basis_metadata(shifted).nuclei) == first(basis_representation(shifted).orbitals).center == (0.5, 0.5, 0.5)
    @test single.widths ≈ single.primitive_widths rtol = 1.0e-12
end

@testset "Overlaps of bases with contracted Gaussians" begin
    mapping = fit_asinh_mapping_for_strength(s = 0.5, npoints = 7, xmax = 5.0)
    basis = build_basis(MappedUniformBasisSpec(:G10; count = 7, mapping, reference_spacing = 1.0))
    gausslets = GaussletBases._cartesian_direct_product_representation(basis)
    n = 7^3
    sets = [legacy_atomic_gaussian_supplement("H", name) for name in ("STO-3G", "cc-pVDZ")]
    bases = [basis_representation(ordinary_cartesian_qiu_white_operators(
        basis, set; expansion = coulomb_gaussian_expansion(), Z = 1.0)) for set in sets]
    # Each basis is the gausslets and functions that are orthogonal to all of them.
    for hybrid in bases
        X = cross_overlap(gausslets, hybrid)
        @test X[:, 1:n] ≈ I atol = 1.0e-12
        @test maximum(abs, X[:, n+1:end]) < 1.0e-12
    end
    # The added functions of the two bases, from the integrals of the normalized s Gaussians and their overlaps with the gausslets.
    overlap(a, b) = sum(ca * cb * (4 * x * y / pi^2)^0.75 * (pi / (x + y))^1.5
        for (x, ca) in zip(a.exponents, a.coefficients), (y, cb) in zip(b.exponents, b.coefficients))
    shells = [basis_representation(set).orbitals for set in sets]
    projected = [gto_overlap_matrix(basis, set) for set in sets]
    outside(i, j) = [overlap(a, b) for a in shells[i], b in shells[j]] - projected[i]' * projected[j]
    expected = inv(sqrt(Symmetric(outside(1, 1)))) * outside(1, 2) * inv(sqrt(Symmetric(outside(2, 2))))
    X = cross_overlap(bases...)
    @test X[1:n, 1:n] ≈ I atol = 1.0e-12
    @test maximum(abs, X[1:n, n+1:end]) < 1.0e-12 && maximum(abs, X[n+1:end, 1:n]) < 1.0e-12
    @test svdvals(X[n+1:end, n+1:end]) ≈ svdvals(expected) atol = 1.0e-9
    orbital = normalize(1:size(X, 1))
    for materialize_projector in (true, false)
        @test transfer_orbitals(orbital, bases...; materialize_projector).coefficients ≈ X' * orbital atol = 1.0e-12
    end
    # A basis that was changed by hand and contradicts itself: another sign, no number, or a list of rows that misses one.
    changed(object; new...) = Base.typename(typeof(object)).wrapper([get(new, name, getfield(object, name)) for name in fieldnames(typeof(object))]...)
    for (value, message) in ((-1.0, "without a change of sign"), (NaN, "without a change of sign"), (0.5, "without a change of sign"))
        coefficient_matrix = copy(bases[1].coefficient_matrix)
        coefficient_matrix[1, 1] = value
        @test_throws message cross_overlap(changed(bases[1]; coefficient_matrix), gausslets)
        @test_throws message transfer_orbitals(orbital, changed(bases[1]; coefficient_matrix), gausslets; materialize_projector = false)
    end
    coefficient_matrix = copy(bases[1].coefficient_matrix)
    coefficient_matrix[1, end] = Inf
    @test_throws "must be finite" cross_overlap(gausslets, changed(bases[1]; coefficient_matrix))
    few = changed(gausslets; contraction_kind = :dense, coefficient_matrix = Matrix(1.0I, n, n)[:, 1:2], metadata = changed(gausslets.metadata; final_dimension = 2))
    @test cross_overlap(few, gausslets) ≈ Matrix(1.0I, 2, n) atol = 1.0e-12
    states = GaussletBases._cartesian_product_states((7, 7, 7))
    @test cross_overlap(changed(few; support_indices = [1, 2], support_states = states[1:2]), gausslets) ≈ Matrix(1.0I, 2, n) atol = 1.0e-12
    @test_throws "do not fit" cross_overlap(changed(few; support_indices = [1, 3], support_states = states[[1, 3]]), gausslets)
    @test_throws "do not fit" cross_overlap(changed(few; support_indices = [1, 2], support_states = nothing), gausslets)
    @test_throws "do not fit" cross_overlap(changed(few; support_indices = [1, 2], support_states = states[2:3]), gausslets)
    @test_throws "do not fit" cross_overlap(changed(few; support_indices = [1, 1, 2], support_states = states[[1, 1, 2]]), gausslets)
    @test_throws "do not fit" cross_overlap(changed(bases[1]; coefficient_matrix = bases[1].coefficient_matrix[:, 1:(end - 1)]), gausslets)
    # Other gausslets and other Gaussians. Both bases are orthonormal, so no singular value is larger than 1. The first basis holds
    # the 1s function of STO-3G, so carrying it over gives its overlaps with the second.
    grid = build_basis(MappedUniformBasisSpec(:G10; count = 9, reference_spacing = 1.0,
        mapping = fit_asinh_mapping_for_strength(s = 0.4, npoints = 9, xmax = 6.0)))
    second = basis_representation(ordinary_cartesian_qiu_white_operators(grid, sets[2]; expansion = coulomb_gaussian_expansion(), Z = 1.0))
    # The overlap of two products is the product of the overlaps along the axes, here sums over evenly spaced points.
    lattices = [gausslets, GaussletBases._cartesian_direct_product_representation(grid)]
    values = map(lattices) do lattice
        (; primitive_set, coefficient_matrix) = lattice.axis_representations.x
        [f(x) for x in -40:0.05:40, f in GaussletBases.primitives(primitive_set)] * coefficient_matrix
    end
    along = 0.05 .* transpose(values[1]) * values[2]
    @test cross_overlap(lattices...) ≈ kron(along, along, along) atol = 1.0e-9
    Y = cross_overlap(second, bases[1])
    @test opnorm(Y) <= 1 + 1.0e-10
    @test Y * gto_overlap_matrix(bases[1], sets[1]) ≈ gto_overlap_matrix(second, sets[1]) atol = 1.0e-10

    @testset "Dense contraction of a product basis with and without explicit support" begin
        # Each column is a product. The overlap with the second grid factors it along the three axes.
        x = [0.0, 0.0, 0.6, 0.8, 0.0, 0.0, 0.0]
        y = reverse(x)
        z = [0.0, 0.0, 0.0, -0.8, 0.6, 0.0, 0.0]
        C = hcat(kron(x, y, y), kron(x, y, z), kron(y, z, x))
        states = [(i, j, k) for i in 1:7 for j in 1:7 for k in 1:7]
        support = findall(row -> !iszero(row), eachrow(C))
        places = hcat([diag(C' * A * C) for A in position_matrices(gausslets)]...)
        m = gausslets.metadata
        metadata = CartesianBasisMetadata3D(:contracted, m.axis_sharing, m.axis_metadata, m.parent_kind,
            m.parent_axis_counts, n, size(C, 2), nothing, ["a", "b", "c"], places, (;))
        points = [0.1 -0.3 0.2; -0.5 0.6 0.7; 0.4 0.2 -0.8]
        product_overlap = C' * cross_overlap(gausslets, gausslets)
        mixed_overlap = C' * cross_overlap(gausslets, second)
        u, v = normalize(1:size(mixed_overlap, 2)), normalize(1:size(C, 2))
        for (indices, rows) in ((nothing, nothing), (support, states[support]))
            contracted = CartesianBasisRepresentation3D(metadata, gausslets.axis_representations, :dense, C,
                gausslets.parent_labels, gausslets.parent_centers, indices, rows, (;))
            @test cross_overlap(contracted, gausslets) ≈ product_overlap atol = 1.0e-12
            @test cross_overlap(contracted, second) ≈ mixed_overlap atol = 1.0e-12
            @test cross_overlap(gausslets, contracted) ≈ product_overlap' atol = 1.0e-12
            @test cross_overlap(second, contracted) ≈ mixed_overlap' atol = 1.0e-12
            @test gto_overlap_matrix(contracted, sets[2]) ≈ C' * projected[2] atol = 1.0e-12
            for materialize_projector in (true, false)
                result = transfer_orbitals(u, second, contracted; materialize_projector)
                @test result.coefficients ≈ mixed_overlap * u atol = 1.0e-12
                @test transfer_orbitals(v, contracted, second; materialize_projector).coefficients ≈ mixed_overlap' * v atol = 1.0e-12
            end
            @test evaluate_basis(contracted, points) ≈ evaluate_basis(gausslets, points) * C atol = 1.0e-12
            @test centers(contracted) ≈ places atol = 1.0e-12
            @test integral_weights(contracted) ≈ C' * integral_weights(gausslets) atol = 1.0e-12
        end
    end

    # A molecule's gausslets without Gaussians.
    h2 = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
        atom_locations = [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)], nup = 1, ndn = 1)
    parent = cartesian_base_working_basis(h2; basis = (; q = 3, core_spacing = 0.7, xmax_parallel = 4.0,
        xmax_transverse = 3.0, tail_spacing = 10.0)).parent.parent_basis_object
    pure = GaussletBases._cartesian_direct_product_representation(map(GaussletBases._cartesian_axis_representation, parent.axes))
    @test cross_overlap(pure, pure) ≈ I atol = 1.0e-12
end

@testset "Older residual Gaussians: He and a corrected 1s orbital" begin
    basis = build_basis(MappedUniformBasisSpec(:G10; count = 9, mapping = fit_asinh_mapping_for_strength(s = 0.8, npoints = 9, xmax = 6.0)))
    supplement = legacy_atomic_gaussian_supplement("He", "cc-pVTZ"; lmax = 0)
    expansion = coulomb_gaussian_expansion()
    @test_throws UndefKeywordError ordinary_cartesian_qiu_white_operators(basis, supplement; expansion)
    he = ordinary_cartesian_qiu_white_operators(basis, supplement; expansion, Z = 2.0)
    check = GaussletBases.ordinary_cartesian_1s2_check(he)
    @test -2 <= check.orbital_energy <= -2 + 6.0e-4 # exact: -Z²/2
    @test check.vee_expectation ≈ 1.25 rtol = 0.03 # exact: 5Z/8
    @test GaussletBases.ordinary_cartesian_vee_expectation(he, 3 .* check.orbital) ≈ check.vee_expectation rtol = 1.0e-12

    # The 1s orbital of the Gaussians: V gets its exact self-repulsion, and with two electrons in it the Fock matrix of the corrected
    # Hamiltonian couples it to nothing else.
    probes = basis_representation(supplement)
    h_AA = GaussletBases.CartesianReferenceDensity._supplement_overlap_kinetic(probes)
    nuclear = GaussletBases.CartesianReferenceDensity._nuclear_matrix(probes, 2.0, (0.0, 0.0, 0.0), expansion)
    orbital = eigen(Symmetric(h_AA[2] + nuclear), Symmetric(h_AA[1])).vectors[:, 1:1]
    target = ordinary_cartesian_projected_gaussian_target(he, probes, orbital; expansion)
    @test target.occupations == [2.0]
    # The scale of the orbital does not matter, and the sum for 1/r is that of the operators.
    for factor in (3.0, 1.0e-160)
        scaled = ordinary_cartesian_projected_gaussian_target(he, probes, factor .* orbital)
        @test scaled.exact_target ≈ target.exact_target rtol = 1.0e-13
        @test scaled.projected_orbitals ≈ target.projected_orbitals rtol = 1.0e-13
    end
    @test_throws "is not an orbital" ordinary_cartesian_projected_gaussian_target(he, probes, 0 .* orbital)
    # The difference of two s functions with the exponents 1 and 1.001 would lose 4 mHa in rounding.
    s_function(exponents, coefficients) = GaussletBases.CartesianGaussianShellOrbitalRepresentation3D("s", (0, 0, 0), (0.0, 0.0, 0.0),
        exponents, coefficients, :axiswise_normalized_cartesian_gaussian)
    gaussians(functions...) = GaussletBases.CartesianGaussianShellSupplementRepresentation3D(:close_pair, collect(functions), (;))
    close_pair = gaussians(s_function([1.0], [1.0]), s_function([1.001], [1.0]))
    @test_throws "nearly equal Gaussians" ordinary_cartesian_projected_gaussian_target(he, close_pair, [1.0; -1.0;;])
    @test_throws "nearly equal Gaussians" ordinary_cartesian_projected_gaussian_target(he, gaussians(s_function([1.0, 1.001], [1.0, -1.0])), ones(1, 1))
    @test_throws "nearly equal Gaussians" ordinary_cartesian_projected_gaussian_target(he,
        gaussians(s_function([5592.0], [1.0]), s_function([5512.0], [1.0])), [1.0; -1.0;;])       # narrow functions have large integrals
    @test only(ordinary_cartesian_projected_gaussian_target(he, close_pair, [1.0; 1.0;;]).exact_target) ≈ 2 / sqrt(pi) rtol = 1.0e-3
    compact = ordinary_cartesian_qiu_white_operators(basis, supplement; expansion = coulomb_gaussian_expansion(doacc = false), Z = 2.0)
    @test_throws "sum for 1/r" ordinary_cartesian_projected_gaussian_target(compact, probes, orbital; expansion)
    short = deepcopy(expansion)
    pop!(short.coefficients)
    for interaction_treatment in (:mwg, :ggt_nearest)
        @test_throws ArgumentError ordinary_cartesian_qiu_white_operators(basis, supplement; expansion = short, Z = 2.0, interaction_treatment)
    end
    # The gausslet next to a function at the center of an even lattice: always the same one of the eight, whatever the rounding.
    corners = [(; x, y, z) for z in (-1.0, 1.0) for y in (-1.0, 1.0) for x in (-1.0, 1.0)]
    for signs in ([1 1 1], [-1 1 -1], [1 -1 1], [-1 -1 -1])
        @test GaussletBases._qwrg_nearest_gausslets(corners, [1.0e-12 .* signs; 0.3 .* signs]) == [1, findfirst(==(Tuple(Float64.(signs))) ∘ Tuple, corners)]
    end
    # Equal lengths are insufficient. The operator uses both arrays of the sum.
    for field in (:coefficients, :exponents)
        changed = deepcopy(expansion)
        terms = getproperty(changed, field)
        terms[1] = nextfloat(terms[1])
        @test_throws ArgumentError ordinary_cartesian_projected_gaussian_target(he, probes, orbital; expansion = changed)
    end
    @test 1.0e-10 < abs(only(ordinary_cartesian_projected_gaussian_target(compact, probes, orbital).exact_target) - only(target.exact_target)) < 1.0e-6
    @test norm(he.overlap - I, Inf) ≤ 1.0e-8
    corrected = egoi_stationary_hamiltonian_correction(he.one_body_hamiltonian, he.interaction_matrix,
        target.projected_orbitals, target.exact_target, target.occupations)
    q = target.projected_orbitals[:, 1]
    exact = only(target.exact_target)
    @test exact ≈ 1.25 rtol = 5.0e-3
    @test dot(q .^ 2, corrected.interaction_matrix, q .^ 2) ≈ exact atol = 1.0e-10
    fock = density_density_restricted_fock(corrected.one_body_hamiltonian, corrected.interaction_matrix, 2 .* q .* q')
    @test norm(fock * q - dot(q, fock, q) .* q) < 1.0e-10
    # An orbital of which the basis holds 99% has a norm below 1. With it V would become too large.
    for call in (Q -> egoi_density_density_correction(he.interaction_matrix, Q, target.exact_target),
            Q -> egoi_stationary_hamiltonian_correction(he.one_body_hamiltonian, he.interaction_matrix, Q, target.exact_target, [2.0]; include_egoi = false))
        @test_throws "must be normalized" call(0.99 .* target.projected_orbitals)
        @test_throws "must be normalized" call((1 + 2.0e-6) .* target.projected_orbitals ./ norm(target.projected_orbitals))
        @test all(isfinite, call((1 + 5.0e-7) .* target.projected_orbitals ./ norm(target.projected_orbitals)).interaction_matrix)
    end
    # With one electron in the orbital the averaged Fock matrix is not that of Hartree–Fock.
    # A rest of 1e-12 electrons in a second orbital is no reason to leave out the mixing of the two.
    two = Matrix(qr([target.projected_orbitals ones(size(he.one_body_hamiltonian, 1))]).Q)[:, 1:2]
    changes = map(rest -> egoi_stationary_hamiltonian_correction(he.one_body_hamiltonian, he.interaction_matrix, two, zeros(4, 4), [2.0, rest];
        include_egoi = false).one_body_hamiltonian, (0.0, 1.0e-12))
    @test changes[1] ≈ changes[2] atol = 1.0e-9
    @test_logs (:warn, r"closed shells") egoi_stationary_hamiltonian_correction(he.one_body_hamiltonian, he.interaction_matrix, target.projected_orbitals, target.exact_target, [1.0])
    @test_logs egoi_stationary_hamiltonian_correction(he.one_body_hamiltonian, he.interaction_matrix, target.projected_orbitals, target.exact_target, [1.0]; include_stationary = false)
    # A column of populations and a density with one filled triangle are no density matrix.
    h, V, D = [0.0 -1.0; -1.0 0.5], [1.0 0.25; 0.25 1.0], [1.0 1.0; 1.0 1.0]
    @test density_density_restricted_fock(h, V, Symmetric([1.0 1.0; 0.0 1.0])) == density_density_restricted_fock(h, V, D) ≈ [0.75 -1.125; -1.125 1.25]
    @test_throws DimensionMismatch density_density_restricted_fock(h, V, [2.0; 0.0;;])
    @test_throws "D must be symmetric" density_density_restricted_fock(h, V, [1.0 1.0; 0.0 1.0])
    @test_throws "h must be symmetric" density_density_restricted_fock([1.0e6 -1.0; 0.0 1.0e6], V, D)            # not hidden by a large diagonal
    # A product in single precision is symmetric only within its rounding. Here numbers of some 1000 Ha cancel, as in the projection of a Fock matrix.
    turn = Float32[cos(0.3) sin(0.3) 0; -sin(0.3) cos(0.3) 0; 0 0 1] * Float32[1 0 0; 0 cos(0.7) sin(0.7); 0 -sin(0.7) cos(0.7)]
    large = Float32.(1.0e3 .* (I - turn[:, 1:2] * turn[:, 1:2]') - 0.9 * turn[:, 1:2] * turn[:, 1:2]')
    turned = turn[:, 1:2]' * (large * turn[:, 1:2])
    @test 1.0e-6 < abs(turned[1, 2] - turned[2, 1]) && GaussletBases._hc_input("h", turned) ≈ turned
    @test_throws "must be symmetric" GaussletBases._hc_input("h", triu(turned + [0 1; 1 0]))
    @test_throws "must be symmetric" GaussletBases._hc_input("h", [1000.0 0.001 0.001; 0.001 -1.0 -0.09; 0.001 0.0 -1.0])   # one missing entry
    @test GaussletBases._hc_input("h", [1.0 0.0; 1.0e-17 1.0]) ≈ I
    @test GaussletBases._hc_input("h", Float32[6.0e5 -0.0107; 0 3.0e5]) ≈ Diagonal([6.0e5, 3.0e5])
    @test corrected.one_body_hamiltonian != he.one_body_hamiltonian
end

@testset "Older residual Gaussians: p functions along x, y and z, whatever the rounding" begin
    basis = build_basis(MappedUniformBasisSpec(:G10; count = 7, mapping = fit_asinh_mapping_for_strength(s = 0.8, npoints = 7, xmax = 5.0)))
    supplement = legacy_atomic_gaussian_supplement("He", "cc-pVTZ"; lmax = 1)
    first, second = [ordinary_cartesian_qiu_white_operators(basis, supplement; Z = 2.0, gausslet_backend) for gausslet_backend in (:auto, :numerical_reference)]
    # V does not see the sign of a function, but its mixture with others.
    @test first.interaction_matrix ≈ second.interaction_matrix atol = 1.0e-7
    # An s function has three equal widths. A p function has one width along its axis and another one across it, and there is one for each axis.
    added = collect(eachrow(round.(first.residual_widths; digits = 6)))
    @test count(allequal, added) == 3
    for axis in 1:3
        @test count(row -> allequal(row[[a for a in 1:3 if a != axis]]) && !allequal(row), added) == 2
    end

    # Equal eigenvalues of four functions, of which two go together. A turn among them changes nothing.
    separate! = GaussletBases.CartesianResidualGaussians.separate_equal_directions!
    exact = [1.0 0 0; 0 0.8 0; 0 0.6 0; 0 0 1]
    turn = Matrix(qr([0.3 1.0 -0.4; 0.7 0.2 0.5; -0.1 0.6 0.9]).Q)
    @test abs.(separate!(exact * turn, [0.5, 0.5, 0.5 + 1.0e-15])) ≈ exact[:, [3, 1, 2]] atol = 1.0e-14
    @test separate!(exact * turn, [0.5, 0.6, 0.7]) == exact * turn
    # x², y² and z² of an atom have two functions with equal eigenvalues. They become 2z² - x² - y² and x² - y², so x and y stay equivalent.
    exact = [-1 1; -1 -1; 2 0] ./ [sqrt(6) sqrt(2)]
    # A close third function makes the parts of x², y² and z² slightly different.
    for part in (1, 1 - 1.0e-5)
        @test abs.(separate!([1, 1, part] .* exact * [0.6 0.8; -0.8 0.6], [0.5, 0.5])) ≈ abs.(exact) atol = 2 * (1 - part) + 1.0e-14
    end
end

@testset "Residual Gaussians if a combination is dropped: p functions along x, y and z, whatever the rounding" begin
    # Two s functions and two p shells of an atom beside good gausslets, so that all λ are small. One combination of the s functions is below the
    # cutoff. Another order of the gausslets, or a turn among them, changes only the rounding of X'X, and so it changes nothing.
    CRG = GaussletBases.CartesianResidualGaussians
    s, p = [2.0e-7 1.9e-7; 1.9e-7 2.0e-7] .* 0.5, [8.0e-6 1.0e-6; 1.0e-6 3.0e-7]
    M = cat(s, kron(p, I(3)); dims = (1, 2))             # s1, s2, px1, py1, pz1, px2, py2, pz2
    overlaps = sqrt(Symmetric(I - M))
    (low, high), P = eigen(Symmetric(p))
    (_, kept), S = eigen(Symmetric(s))
    along(axis, k) = (T = zeros(8); T[[2 + axis, 5 + axis]] = abs.(P[:, k]) / sqrt((low, high)[k]); T)
    exact = [along(1, 2) along(2, 2) along(3, 2) [abs.(S[:, 2]) / sqrt(kept); zeros(6)] along(1, 1) along(2, 1) along(3, 1)]
    for seed in 1:5
        turn = Matrix(qr([sin(seed + 3i + 7j^2) for i in 1:40, j in 1:8]).Q)
        block = CRG.owner_residual_gaussian_block(turn * overlaps, Matrix(1.0I, 8, 8), ones(Int, 8), 1, 8, 1.0e-8, 1.0e-12, 1.0e-12)
        @test abs.(block.T_A) ≈ exact rtol = 1.0e-6
        # A cutoff at the λ of one p shell must not split it: all three functions stay or none.
        for cutoff in low .+ (-2:2) .* 1.0e-16
            T_A = CRG.owner_residual_gaussian_block(turn * overlaps, Matrix(1.0I, 8, 8), ones(Int, 8), 1, 8, cutoff, 1.0e-12, 1.0e-12).T_A
            @test size(T_A, 2) in (4, 7)
            @test abs.(T_A) ≈ exact[:, axes(T_A, 2)] rtol = 1.0e-6
        end
    end

    # So the three 2p levels of neon are equal in the field of its 1s electrons.
    system = (; atom_symbols = ["Ne"], nuclear_charges = [10.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 1)
    result = cartesian_residual_gto_mwg_system(system; basis = (; q = 3), supplement = (; basis_by_center = ["cc-pV5Z"], lmax = 1, cutoff = 1.0e-4, below_cutoff = :drop))
    @test result.residual.residual_dimension < result.residual.candidate_count
    h, V = one_body_hamiltonian(result.hamiltonian), result.hamiltonian.electron_electron_ida
    core = eigen(Symmetric(h), 1:1).vectors
    D = core * core'
    levels = eigvals(Symmetric(h + Diagonal(2 * (V * diag(D))) - V .* D), 3:5)
    @test maximum(levels) - minimum(levels) < 1.0e-9
end

@testset "Stop instead of raising or passing over" begin
    # One electron on the first of two sites. Its own field gives its self-repulsion. That of the other site is far from it.
    site, V = [1.0; 0.0;;], [1.0 0.2; 0.2 1.0]
    direct(J) = screened_hartree_correction(V, FittedReferenceHartreeField(Diagonal(J), 1.0; provenance = "one electron on the first site"), site, [1.0])
    @test screened_hartree_consistency_error(@test_logs direct([1.001, 0.2])) ≈ 0.001
    @test_logs (:warn, r"The field gives the reference density a self-repulsion that is far") direct([0.2, 1.0])
    @test_throws ArgumentError GaussletBases._symmetric_inverse_square_root([1.0 1.0; 1.0 1.0 + 1.0e-14])
    @test GaussletBases._symmetric_inverse_square_root([4.0 0.0; 0.0 0.25]) ≈ [0.5 0.0; 0.0 2.0]
    overlap = [1.0 0.0 0.0; 0.0 1.0 1.0; 0.0 1.0 1.0]
    @test_throws ArgumentError GaussletBases._qwrg_stabilize_residual_coefficients(overlap, [0.0 0.0; 1.0 0.0; 0.0 1.0])
    recipe = (; ns = 5, core_spacing = 0.3, radius = 4.0, nesting = :wl)
    @test GaussletBases._plb_basis_spec(recipe) == recipe
    @test_throws ArgumentError GaussletBases._plb_basis_spec(merge(recipe, (; tail_spcing = 2.8)))
    # A recipe may give `q` next to `ns`, as the recorded one of Cr2 does.
    @test GaussletBases._plb_basis_spec(merge(recipe, (; q = 3))).q == 3
    @test GaussletBases._plb_with_ns(merge(recipe, (; q = 3)), 7) == merge(recipe, (; ns = 7))
    # A sum that never settles.
    @test_throws ArgumentError GaussletBases._converged_integrals((x, w) -> ([Float64(length(x))],), [(0.0, 1.0, 0.1)], "count of points")
end

@testset "Numerical integrals with narrow Gaussians" begin
    set = primitive_set(build_basis(UniformBasisSpec(:G10; xmin = -1.0, xmax = 1.0, spacing = 1.0)))
    numerical, analytic = GaussletBases._NumericalPrimitiveMatrixBackend(), GaussletBases._AnalyticPrimitiveMatrixBackend()
    exact, summed = [GaussletBases._primitive_gaussian_factor_matrices(set, backend; exponents = [1.0, 1.0e4, 1.0e10], center = 0.123)
        for backend in (analytic, numerical)]
    @test all(maximum(abs, a - b) <= 1.0e-12 * maximum(abs, a) for (a, b) in zip(exact, summed))
end

@testset "Numerical integrals on the half line" begin
    # Two Gaussians cut off at 0 and one x-Gaussian, against the formulas. Integral of x^n exp(-p (x - c)^2) for x > 0.
    shapes = [(1.0, 0.0), (0.3, 0.4)]
    moment(p, c) = sqrt(pi / p) / 2 * GaussletBases._erfc(-sqrt(p) * c)
    set = PrimitiveSet1D([[HalfLineGaussian(center = c, width = w) for (w, c) in shapes]; XGaussian(alpha = 0.05)])
    exact = zeros(3, 3)
    for (i, (v, a)) in pairs(shapes), (j, (w, b)) in pairs(shapes)
        p = (1 / v^2 + 1 / w^2) / 2
        c = (a / v^2 + b / w^2) / 2p
        exact[i, j] = exp(-(a - b)^2 / (2 * (v^2 + w^2))) * moment(p, c)
    end
    for (i, (w, c)) in pairs(shapes)
        p = (1 / w^2 + 1 / 0.05^2) / 2
        q = c / w^2 / 2p
        exact[i, 3] = exact[3, i] = exp(-c^2 / (2 * w^2) + p * q^2) * (exp(-p * q^2) / 2p + q * moment(p, q))
    end
    exact[3, 3] = sqrt(pi) * 0.05^3 / 4
    @test overlap_matrix(set) ≈ exact atol = 1.0e-14
    # The kinetic matrix of a radial basis for a light and a heavy atom, against the one from the radial quadrature.
    for Z in (10, 92)
        radial = build_basis(RadialBasisSpec(:G10; rmax = 30.0, mapping = AsinhMapping(c = 0.1 / Z, s = 0.2),
            reference_spacing = 1.0, tails = 6, odd_even_kmax = 6, xgaussians = recommended_xgaussians(2)))
        kinetic = basis_representation(radial; operators = (:kinetic,)).basis_matrices.kinetic
        @test kinetic ≈ atomic_operators(radial, radial_quadrature(radial); Z, lmax = 0).kinetic rtol = 1.0e-12
    end
end

@testset "The REPL shows each object in one short line" begin
    uniform = UniformBasisSpec(:G10; xmin = -1.0, xmax = 1.0, spacing = 1.0)
    half = HalfLineBasisSpec(:G10; xmax = 2.0, mapping = AsinhMapping(c = 0.15, s = 0.15))
    radial, grid, operators, channels, atom, ida = _quick_radial_atomic_fixture()
    problem = last(_tiny_atomic_ida_two_electron_fixture())
    for object in (GaussletFamily(:G10), half.mapping_value, uniform, half, build_basis(uniform), build_basis(half), basis_representation(build_basis(uniform)),
            RadialBasisSpec(:G10; count = 4, mapping = half.mapping_value), radial, grid, operators, channels, atom, orbitals(ida)[1], ida,
            two_electron_states(problem)[1], problem)
        text = sprint(show, object)
        @test startswith(text, string(nameof(typeof(object)))) && !occursin('\n', text) && length(text) < 250
    end
end

@testset "A new program finds the library as if nothing had been called" begin
    # The calls that are compiled during the installation (src/precompile_workload.jl) must leave no tables behind.
    program = """
        using GaussletBases
        tables = filter(name -> endswith(string(name), "_CACHE"), names(GaussletBases; all = true))
        unused(table) = table isa Dict ? isempty(table) : table[] === nothing
        print(length(tables), " ", all(name -> unused(getfield(GaussletBases, name)), tables), " ", timing_enabled(), " ",
            timing_live_enabled())
        """
    @test readchomp(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $program`) == "5 true true true"
end
