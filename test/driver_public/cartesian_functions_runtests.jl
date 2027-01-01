using GaussletBases
using LinearAlgebra
using Test

# What a Cartesian basis says about its functions, and its matrix for any potential. Each kind of basis is checked against what the
# library computes in another way: overlaps with very narrow and very wide Gaussians, and the matrices of the Hamiltonian.
@testset "The functions of a Cartesian basis" begin
    orbital(powers, center, exponent) = CartesianGaussianShellOrbitalRepresentation3D("$powers $center $exponent", powers, center, [exponent], [1.0],
        :axiswise_normalized_cartesian_gaussian)
    gaussians(orbitals) = CartesianGaussianShellSupplementRepresentation3D(:test, orbitals, (;))
    points = [0.0 0.0 0.0; 0.3 -0.2 0.5; 1.1 0.4 -0.9; -0.05 0.02 1.35]

    # The overlap with a very narrow Gaussian is its integral times the value of the function at its center. A very wide one is constant
    # where the functions are, so its overlaps give their integrals.
    function values_from_overlaps(basis, exponent = 1.0e9)
        probes = gaussians([orbital((0, 0, 0), Tuple(points[p, :]), exponent) for p in axes(points, 1)])
        return transpose(gto_overlap_matrix(basis, probes)) / ((2exponent / pi)^0.75 * (pi / exponent)^1.5)
    end
    integrals_from_overlaps(basis, exponent = 1.0e-9) =
        vec(gto_overlap_matrix(basis, gaussians([orbital((0, 0, 0), (0.0, 0.0, 0.0), exponent)]))) / (2exponent / pi)^0.75

    function check(basis, count, gausslets)
        position = position_matrices(basis)
        @test size(position.x) == (count, count) && gausslet_range(basis) == 1:gausslets
        @test evaluate_basis(basis, points) ≈ values_from_overlaps(basis) rtol = 1.0e-6
        @test integral_weights(basis) ≈ integrals_from_overlaps(basis) rtol = 1.0e-6
        @test centers(basis) == [diag(position.x) diag(position.y) diag(position.z)]
        @test norm(potential_matrix(basis, (x, y, z) -> 1.0) - I) < 2.0e-7
        for (axis, matrix) in enumerate(position)
            @test norm(potential_matrix(basis, (r...) -> r[axis]) - matrix) < 2.0e-7
        end
    end

    # Is V divided by the integrals? Then it is about 1/R for two functions that are far apart. One of the two is the function with the
    # smallest integral, so without the division it would be far off.
    function check_division(V, basis, i = argmin(integral_weights(basis)))
        r, w = centers(basis), integral_weights(basis)
        far = argmax([norm(r[i, :] - r[j, :]) for j in axes(r, 1)])
        inverse = 1 / norm(r[i, :] - r[far, :])
        @test V[i, far] ≈ inverse rtol = 0.2
        @test !isapprox(w[i] * w[far] * V[i, far], inverse; rtol = 0.4)
    end

    hydrogen = (; atom_symbols = ["H"], nuclear_charges = [1.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 0)
    basis = (; core_spacing = 0.4, radius = 6.0, q = 3)
    atom = cartesian_base_working_basis(hydrogen; basis)
    check(atom, 157, 157)
    hamiltonian = cartesian_base_hamiltonian(hydrogen; basis)
    check_division(hamiltonian.electron_electron_ida, atom)
    attraction = hamiltonian.nuclear_attraction_unit_by_center[1]
    @test norm(potential_matrix(atom, (x, y, z) -> -1 / sqrt(x^2 + y^2 + z^2)) - attraction) < 1.0e-8
    # The same with another step of the lattice before the mapping.
    stretched = cartesian_base_working_basis(hydrogen; basis = (; core_spacing = 0.2, radius = 6.0, q = 3, reference_spacing = 2.0))
    check(stretched, size(centers(stretched), 1), size(centers(stretched), 1))

    # Two unlike atoms, without and with Gaussians of their own, one of them very narrow. The attraction is linear in the charges.
    z, Z, expansion = [-1.0, 2.0], [3.0, 1.0], coulomb_gaussian_expansion()
    molecule = cartesian_collinear_working_basis(z, Z; core_spacing = 0.4, transverse_spacing = 0.4, padding_parallel = 3.0,
        padding_transverse = 3.0, core_side = 3, angular_reference_count = 3, outer_face_count = 3, tail_spacing = 2.8,
        angular_resolution_scale = 1.4, expansion)
    supplement = gaussians([orbital((0, 0, 0), (0.0, 0.0, -1.0), 12000.0), orbital((0, 0, 1), (0.0, 0.0, -1.0), 2.0), orbital((0, 0, 0), (0.0, 0.0, 2.0), 6.0)])
    system, doubled = [cartesian_residual_gto_mwg_system(molecule, z, charges; supplement, expansion) for charges in (Z, 2Z)]
    n = molecule.terminal_basis.final_dimension
    check(molecule, n, n)
    check(system, n + 3, n)
    check_division(system.hamiltonian.electron_electron_ida, system)
    check_division(system.hamiltonian.electron_electron_ida, system, n + 1)
    attraction = doubled.hamiltonian.one_body - system.hamiltonian.one_body
    potential(x, y, z) = -3 / sqrt(x^2 + y^2 + (z + 1)^2) - 1 / sqrt(x^2 + y^2 + (z - 2)^2)
    @test norm(potential_matrix(system, potential) - attraction) < 2.0e-7
    # A Gaussian that is far narrower than the lattice, and one that reaches far beyond it.
    far_apart = gaussians([orbital((0, 0, 0), (0.0, 0.0, -1.0), 100000.0), orbital((0, 0, 0), (0.0, 0.0, 2.0), 0.01)])
    wide = cartesian_residual_gto_mwg_system(molecule, z, Z; supplement = far_apart, expansion)
    @test norm(potential_matrix(wide, (x, y, z) -> 1.0) - I) < 2.0e-7

    # A full lattice with residual Gaussians.
    lattice(map) = build_basis(MappedUniformBasisSpec(:G10; count = 9, mapping = map, reference_spacing = 1.0))
    older = ordinary_cartesian_qiu_white_operators(lattice(fit_asinh_mapping_for_strength(s = 0.4, npoints = 9, xmax = 6.0)),
        legacy_atomic_gaussian_supplement("He", "cc-pVDZ"; lmax = 1); expansion, Z = 2.0)
    check(older, size(older.interaction_matrix, 1), 729)
    check_division(older.interaction_matrix, older)       # a Gaussian
    check_division(older.interaction_matrix, older, 1)

    # The full H₂ lattice and the White–Lindsey shells of He.
    h2 = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
        atom_locations = [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)], nup = 1, ndn = 1)
    parent = cartesian_base_working_basis(h2; basis = (; q = 3, core_spacing = 0.7, xmax_parallel = 4.0,
        xmax_transverse = 3.0, tail_spacing = 10.0)).parent.parent_basis_object
    check(GaussletBases._cartesian_direct_product_representation(map(GaussletBases._cartesian_axis_representation, parent.axes)), 441, 441)
    he = (; atom_symbols = ["He"], nuclear_charges = [2.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 1)
    radius = xofu(white_lindsey_atomic_mapping(Z = 2.0, d = 0.2, tail_spacing = 10.0), 3.5)
    wl = (; ns = 5, nesting = :wl, core_spacing = 0.2, tail_spacing = 10.0, radius)
    block = cartesian_base_working_basis(he; basis = wl)
    check(block, 321, 321)
    check_division(cartesian_base_hamiltonian(he; basis = wl).electron_electron_ida, block)

    # A potential that grows outward counts far beyond the last centers. In a basis of products X_i(x) X_j(y) X_k(z), the matrix of
    # x⁴ + y⁴ + z⁴ follows from integrals over one line, here the x axis, where j and k are the function in the middle.
    stretch = AsinhMapping(c = 0.4, s = 0.6)
    products = build_basis(MappedUniformBasisSpec(:G10; count = 5, mapping = stretch, reference_spacing = 1.0))
    x = [xofu(stretch, u) for u in -20:0.02:20]
    widths = 0.02 ./ dudx.(Ref(stretch), x)
    values = evaluate_basis(products, [x zero(x) zero(x)])[:, 13:25:125]
    values ./= sqrt.(sum(widths .* values .^ 2; dims = 1))
    powers, one = transpose(values) * (widths .* x .^ 4 .* values), Matrix(1.0I, 5, 5)
    expected = kron(powers, one, one) + kron(one, powers, one) + kron(one, one, powers)
    @test norm(potential_matrix(products, (x, y, z) -> x^4 + y^4 + z^4) - expected) < 2.0e-7

    # What has no integral, or no meaning, stops.
    @test_throws ArgumentError potential_matrix(atom, (x, y, z) -> exp(sqrt(x^2 + y^2 + z^2)))
    @test_throws ArgumentError potential_matrix(atom, (x, y, z) -> NaN)
    @test_throws ArgumentError potential_matrix(atom, (x, y, z) -> 1 / (x^2 + y^2 + z^2)^2)
    @test_throws ArgumentError evaluate_basis(atom, [0.0 0.0])
    @test_throws "[x y z]" evaluate_basis(atom, [0.0, 0.0, 0.0])
    @test_throws ArgumentError position_matrices((; a = 1))
end

@testset "Orbitals carried from one Cartesian basis to another" begin
    hydrogen(z; basis, sets) = cartesian_residual_gto_mwg_system((; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
        atom_locations = [(0.0, 0.0, place) for place in z], nup = 1, ndn = 1); basis = (; core_spacing = 0.5, xmax_parallel = 6.0,
        xmax_transverse = 5.0, basis...), supplement = (; basis_by_center = sets, lmax = 1))
    small = hydrogen([-0.7, 0.7]; basis = (; q = 3), sets = ["cc-pVTZ", "cc-pVDZ"])
    large = hydrogen([-0.6, 1.0]; basis = (; ns = 5, nesting = :wl), sets = ["cc-pVDZ", "cc-pVTZ"])
    row = cartesian_collinear_working_basis([-0.8, 0.8], [1.0, 1.0]; q = 3, padding_parallel = 4.0, padding_transverse = 4.0,
        expansion = coulomb_gaussian_expansion())
    bases = (small, large, row)
    # A basis holds its own Gaussians exactly. So its overlaps with them, carried to another basis, are the overlaps there.
    for source in (small, large), target in bases
        S, own = cross_overlap(target, source), source.supplement
        @test S * gto_overlap_matrix(source, own) ≈ gto_overlap_matrix(target, own) atol = 1.0e-9
        @test opnorm(S) <= 1 + 1.0e-9
        source === target && @test S ≈ I atol = 1.0e-9
    end
    @test cross_overlap(small, row) ≈ transpose(cross_overlap(row, small)) atol = 1.0e-9

    # The lowest two orbitals of the small basis. The large one holds them nearly completely, so their values in space stay the same.
    orbitals = eigvecs(Symmetric(one_body_hamiltonian(small.hamiltonian)))[:, 1:2]
    points = [0.0 0.0 0.0; 0.3 -0.2 0.9; 0.1 0.4 -1.2; -1.0 0.5 2.0]
    for materialize_projector in (true, false)
        result = transfer_orbitals(orbitals, small, large; materialize_projector)
        @test isnothing(result.projector) == !materialize_projector
        @test 0.999 < result.diagnostics.kept_norm < 1
        @test result.coefficients' * result.coefficients ≈ I atol = 1.0e-12
        @test evaluate_basis(large, points) * result.coefficients ≈ evaluate_basis(small, points) * orbitals atol = 0.02
        one = transfer_orbitals(orbitals[:, 1], small, large; materialize_projector)
        @test one.coefficients ≈ cross_overlap(large, small) * orbitals[:, 1] atol = 1.0e-12
        @test_throws DimensionMismatch transfer_orbitals(orbitals, large, small; materialize_projector)
        @test size(transfer_orbitals(orbitals[:, 1:0], small, large; materialize_projector).coefficients) == (size(result.coefficients, 1), 0)
        @test_throws "must be finite numbers" transfer_orbitals(1.7e308 .* ones(size(orbitals, 1)), small, large; materialize_projector)
    end
    @test_throws "Pass the basis" cross_overlap(small.hamiltonian, large)
end

@testset "Two unlike nuclei, and the settings of a molecule" begin
    molecule(symbols, charges, places) = (; atom_symbols = symbols, nuclear_charges = charges, nup = 1, ndn = 1,
        atom_locations = [(0.0, 0.0, z) for z in places])
    hydride = molecule(["He", "H"], [2.0, 1.0], [-0.7, 0.8])
    basis, supplement = (; q = 3, padding = 5.0), (; basis_by_center = ["cc-pVTZ", "cc-pVDZ"], lmax = 1)
    build(system, basis, supplement) = cartesian_residual_gto_mwg_system(system; basis, supplement)
    matrices(H) = (H.kinetic, H.nuclear_attraction_unit_by_center..., H.electron_electron_ida)
    whole = build(hydride, basis, supplement)
    n = length(gausslet_range(whole))

    # What is left out has a value that can also be given: the spacing 1.2/(Z(q - 1)), one number for equal spacings, 10 bohr for the box.
    # The older names of the box count from the middle.
    explicit = build(hydride, (; q = 3, core_spacing = [0.3, 0.6], xmax_parallel = 5.75, xmax_transverse = 5.0), supplement)
    @test matrices(explicit.hamiltonian) == matrices(whole.hamiltonian)
    hydrogen = molecule(["H", "H"], [1.0, 1.0], [-0.7, 0.7])
    gausslets(system; settings...) = matrices(cartesian_base_hamiltonian(system; basis = (; q = 3, settings...)))
    @test gausslets(hydrogen) == gausslets(hydrogen; core_spacing = 0.6, padding = 10.0) == gausslets(hydrogen; core_spacing = [0.6, 0.6])
    atom = (; atom_symbols = ["He"], nuclear_charges = [2.0], atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 1)
    @test gausslets(atom) == gausslets(atom; core_spacing = 0.3, radius = 10.0)

    # The molecule the other way around has the same energies, and one electron does not get below its exact level.
    turned = build(molecule(["H", "He"], [1.0, 2.0], [-0.8, 0.7]), basis, merge(supplement, (; basis_by_center = ["cc-pVDZ", "cc-pVTZ"])))
    level(H; keep...) = eigmin(Symmetric(one_body_hamiltonian(H; keep...)))
    @test level(turned.hamiltonian) ≈ level(whole.hamiltonian) atol = 1.0e-10
    @test sum(turned.hamiltonian.electron_electron_ida) ≈ sum(whole.hamiltonian.electron_electron_ida) rtol = 1.0e-10
    # The level of one electron at both nuclei, 1.5 bohr apart, is from a calculation in elliptic coordinates.
    @test 0 < level(whole.hamiltonian) - (-2.695457797100) < 2.0e-3
    @test 0 < level(whole.hamiltonian; center_weights = [1, 0]) + 2 < 2.0e-3
    @test 0 < level(whole.hamiltonian; center_weights = [0, 1]) + 0.5 < 2.0e-3

    # Beyond the light atom the lattice has fewer layers, so the shells stop there first. At the other sides the box goes on layer by layer.
    # One thick slab there would describe electrons far out worse: the n = 2 levels of a charge of 1 at neon would be up to 30 mHa too high.
    # The older names of the box give the same.
    neon_hydride = molecule(["Ne", "H"], [10.0, 1.0], [0.0, 1.9])
    by_layer = cartesian_base_hamiltonian(neon_hydride; basis = (; q = 3))
    @test matrices(by_layer) == gausslets(neon_hydride; xmax_parallel = 10.95, xmax_transverse = 10.0)
    far(H) = eigen(Symmetric(H.kinetic + H.nuclear_attraction_unit_by_center[1]), 2:5).values .+ 0.125
    @test all(0 .< far(by_layer) .< 0.017)
    # The lattice across the bond is as fine as neon needs it. So the shells around hydrogen are long and thin, and get more functions along
    # the bond. With 3 there, as across it, the 1s level of hydrogen would be 44 mHa too high.
    @test 0 < level(by_layer; center_weights = [0, 1]) + 0.5 < 0.025
    # The number of functions is from this library, so it only shows a change.
    chromium_hydride = molecule(["Cr", "H"], [24.0, 1.0], [0.0, 3.13])
    @test cartesian_base_working_basis(chromium_hydride; basis = (; q = 3)).terminal_basis.final_dimension == 787
    @test_throws "a slab can have at most" cartesian_base_working_basis(hydrogen; basis = (; q = 3, xmax_parallel = 30.0, xmax_transverse = 10.0))
    for distance in (0.0, 5.0e-13)
        @test_throws "both atoms are at the same place" cartesian_base_working_basis(molecule(["H", "H"], [1.0, 1.0], [0.0, distance]);
            basis = (; q = 3, core_spacing = 0.3, s_factor = 1.0e4))
    end

    # The cut takes functions out at the end. So the others, and all that the basis says about them, stay the same.
    distance(r) = minimum(norm(r .- nucleus) for nucleus in hydride.atom_locations)
    cut = build(hydride, merge(basis, (; keep_within = 4.0)), supplement)
    kept = [findall(r -> distance(r) <= 4, eachrow(centers(whole)[1:n, :])); (n + 1):size(centers(whole), 1)]
    @test length(gausslet_range(cut)) < n && size(centers(cut), 1) == length(kept)
    @test all(A[kept, kept] == B for (A, B) in zip(matrices(whole.hamiltonian), matrices(cut.hamiltonian)))
    points = [0.1 0.2 -0.6; 0.0 0.0 1.6]
    hill(x, y, z) = exp(-(x^2 + y^2 + z^2))
    probes = basis_representation(legacy_atomic_gaussian_supplement("H", "cc-pVDZ"; lmax = 1))
    @test evaluate_basis(cut, points) == evaluate_basis(whole, points)[:, kept]
    @test centers(cut) ≈ centers(whole)[kept, :] atol = 1.0e-12
    @test integral_weights(cut) ≈ integral_weights(whole)[kept] atol = 1.0e-12
    @test potential_matrix(cut, hill) ≈ potential_matrix(whole, hill)[kept, kept] atol = 1.0e-10
    @test gto_overlap_matrix(cut, probes) == gto_overlap_matrix(whole, probes)[kept, :]
    bare = cartesian_base_working_basis(hydride; basis = merge(basis, (; keep_within = 4.0)))
    @test evaluate_basis(bare, points) == evaluate_basis(cut, points)[:, gausslet_range(cut)]
    @test gto_overlap_matrix(bare, probes) == gto_overlap_matrix(cut, probes)[gausslet_range(cut), :]
    @test cartesian_base_hamiltonian(hydride; basis = merge(basis, (; keep_within = 4.0))).kinetic ≈
        cut.hamiltonian.kinetic[gausslet_range(cut), gausslet_range(cut)] atol = 1.0e-12

    # Without a shell of a set the basis is the same as with a set that never had it.
    path = joinpath(mktempdir(), "sets")
    shell(kind, exponent) = "He    $kind\n    $exponent    1.0\n"
    write(path, "#BASIS SET: He full\n", shell("S", 9.0), shell("S", 2.2), shell("P", 3.0), shell("P", 0.8),
        "\n#BASIS SET: He less\n", shell("S", 9.0), shell("P", 0.8),
        "\n#BASIS SET: He twins\n", shell("S", 9.0), shell("S", 2.2), shell("S", 2.21),
        "\n#BASIS SET: He wide\n", shell("S", 0.1), shell("S", 9.0), shell("S", 2.2),
        "\n#BASIS SET: He ties\nHe    S\n    2.2    0.8\n    2.9    0.3\n", shell("S", 2.2), shell("S", 2.9), shell("P", 1.0), shell("P", 1.02),
        "\n#BASIS SET: He doubles\n", shell.("S", (9.0, 2.2, 2.2, 1.0, 1.0))...,
        "\n#BASIS SET: He columns\nHe    S\n    9.0    1.0    0.0    0.0\n    2.2    0.0    0.0    1.0\n    0.1    0.0    1.0    0.0\n")
    helium(set; settings...) = build(atom, basis, (; basis_by_center = [set], lmax = 1, basisfile = path, settings...))
    @test matrices(helium("full"; leave_out = [["s2", "p1"]]).hamiltonian) == matrices(helium("less").hamiltonian)
    @test_throws "names s3 at nucleus 1, but the set there has s1, s2, p1, p2" helium("full"; leave_out = [["s3", "p1"]])
    @test_throws "leaves nothing" helium("less"; leave_out = [["s1", "p1"]])

    # With a limit for the width the numbers count the shells that are left.
    @test matrices(helium("wide"; width_filtering = (; max_width = 1.0), leave_out = [["s1", ]]).hamiltonian) ==
        matrices(helium("wide"; leave_out = [["s1", "s2"]]).hamiltonian)
    # A file may list all exponents for each function, with zeros. The limit then leaves out the whole function that has only zeros left.
    @test matrices(helium("columns"; width_filtering = (; max_width = 1.0)).hamiltonian) ==
        matrices(helium("wide"; leave_out = [["s1"]]).hamiltonian)

    # Two almost equal functions. With a higher cutoff the call stops, and its advice can be used as it is. Or it leaves out one combination.
    @test helium("twins").residual.residual_dimension == 3
    message = try helium("twins"; cutoff = 1.0e-4) catch err; sprint(showerror, err) end
    advice = eval(Meta.parse(match(r"leave_out = (.*?)\. On a curve", message)[1]))
    @test advice in ([["s2"]], [["s3"]])
    for settings in ((; leave_out = advice), (; below_cutoff = :drop))
        @test helium("twins"; cutoff = 1.0e-4, settings...).residual.residual_dimension == 2
    end
    # Here s1 is a combination of s2 and s3, with more of s2, and p1 and p2 are almost equal. Without any one of the three s functions the smallest eigenvalue is that
    # of the p functions, above the cutoff. The advice is not s1, the contracted one, but s2, because s1 and s3 differ more than s1 and s2.
    @test_throws "leave_out = [[\"s2\"]]" helium("ties"; cutoff = 1.0e-7)
    # Two functions stand twice. Without one of them an eigenvalue still is zero up to rounding, and its size must not decide.
    @test_throws "leave_out = [[\"s2\", \"s4\"]]" helium("doubles")
    @test_throws "a basis without Gaussians" helium("twins"; cutoff = 1.0)
    # The advice repeats what is left out already.
    message = try helium("twins"; cutoff = 1.0e-4, leave_out = [["s1"]]) catch err; sprint(showerror, err) end
    @test occursin("leave_out = [[\"s1\", \"s", message)
    # -0.0 and 0.0 are the same place.
    signed = merge(hydride, (; atom_locations = [(-0.0, 0.0, -0.7), (0.0, -0.0, 0.8)]))
    @test matrices(cartesian_base_hamiltonian(signed; basis)) == matrices(cartesian_base_hamiltonian(hydride; basis))

    # The call for any number of nuclei on a line also needs q alone, and gives each nucleus its own spacing.
    expansion = coulomb_gaussian_expansion()
    row(charges; settings...) = cartesian_collinear_working_basis([-0.7, 0.8], charges; q = 3, padding_parallel = 5.0, padding_transverse = 5.0,
        expansion, settings...)
    gaussians = basis_representation(legacy_bond_aligned_heteronuclear_gaussian_supplement("He", "cc-pVTZ", "H", "cc-pVDZ",
        hydride.atom_locations; lmax = 1))
    lowest(working, charges) = eigmin(Symmetric(cartesian_residual_gto_mwg_system(working, [-0.7, 0.8], charges;
        supplement = gaussians, expansion).hamiltonian.one_body))
    @test 0 < lowest(row([2.0, 1.0]), [2.0, 1.0]) - (-2.695457797100) < 2.0e-3
    @test centers(row([2.0, 1.0])) == centers(row([2.0, 1.0]; core_spacing = [0.3, 0.6], transverse_spacing = [0.3, 0.6]))

    # This call takes the Gaussians themselves, so its advice does not speak of leave_out.
    twice = GaussletBases.CartesianGaussianShellSupplementRepresentation3D(gaussians.supplement_kind, [gaussians.orbitals; gaussians.orbitals[1]], gaussians.metadata)
    message = try cartesian_residual_gto_mwg_system(row([2.0, 1.0]), [-0.7, 0.8], [2.0, 1.0]; supplement = twice, expansion) catch err; sprint(showerror, err) end
    @test occursin("s1 at nucleus 1, of the Gaussians in `supplement`", message)

    # What does not fit together stops.
    @test_throws "padding and radius" cartesian_base_hamiltonian(atom; basis = (; q = 3, padding = 5.0, radius = 5.0))
    @test_throws "only one of" cartesian_base_hamiltonian(hydride; basis = (; q = 3, xmax_parallel = 6.0))
    @test_throws "He has the nuclear charge 2, not 1.0" cartesian_base_hamiltonian(merge(hydride, (; nuclear_charges = [1.0, 2.0])); basis)
    @test_throws "he has the nuclear charge 2, not 1.0" cartesian_base_hamiltonian(merge(hydride, (; nuclear_charges = [1.0, 2.0], atom_symbols = ["he", "h"])); basis)
    @test_throws "it can have" cartesian_base_hamiltonian(hydride; basis = (; order = 3))
    @test_throws "one number for each nucleus" cartesian_base_hamiltonian(hydride; basis = (; q = 3, core_spacing = [0.3]))
    @test_throws "one name for each nucleus" build(hydride, basis, (; basis_by_center = ["cc-pVTZ"], lmax = 1))
    @test_throws "list of names for each nucleus" build(hydride, basis, merge(supplement, (; leave_out = ["s3"])))
    @test_throws "keep_within" cartesian_base_hamiltonian(hydride; basis = merge(basis, (; keep_within = 4.0)), hamfile = path)
end

@testset "The Hamiltonian of nuclei on a line, with Gaussians from the library's sets" begin
    z, Z, expansion = [-0.7, 0.7], [2.0, 1.0], coulomb_gaussian_expansion()
    row = cartesian_collinear_working_basis(z, Z; core_spacing = 0.4, transverse_spacing = 0.4, padding_parallel = 3.0,
        padding_transverse = 3.0, core_side = 3, angular_reference_count = 3, outer_face_count = 3, tail_spacing = 2.8,
        angular_resolution_scale = 1.4, expansion)
    gaussians = legacy_bond_aligned_heteronuclear_gaussian_supplement("He", "cc-pVDZ", "H", "cc-pVDZ", [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)])
    direct, wrapped = (cartesian_residual_gto_mwg_system(row, z, Z; supplement, expansion).hamiltonian
        for supplement in (gaussians, basis_representation(gaussians)))
    @test direct == wrapped
    for ham in (direct, cartesian_collinear_operators(row, z, Z; expansion))
        @test one_body_hamiltonian(ham) == ham.one_body !== one_body_hamiltonian(ham)
        @test nuclear_repulsion(ham) == ham.nuclear_repulsion ≈ 2 / 1.4
    end
    # Also the set for two equal atoms.
    gaussians = legacy_bond_aligned_diatomic_gaussian_supplement("H", "cc-pVDZ", [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)])
    direct, wrapped = (cartesian_residual_gto_mwg_system(row, z, [1.0, 1.0]; supplement, expansion).hamiltonian
        for supplement in (gaussians, basis_representation(gaussians)))
    @test direct == wrapped
    @test gaussian_coulomb_pair_matrix(gaussians; expansion) == gaussian_coulomb_pair_matrix(basis_representation(gaussians); expansion)
    @test_throws "must be a named set" cartesian_residual_gto_mwg_system(row, z, [1.0, 1.0]; supplement = nothing, expansion)
end

@testset "A call that cannot serve a molecule names the one that can" begin
    molecule(symbols, charges, places) = (; atom_symbols = symbols, nuclear_charges = charges, atom_locations = places, nup = 2, ndn = 2)
    row = molecule(["Be", "H", "H"], [4.0, 1.0, 1.0], [(0.0, 0.0, 0.0), (0.0, 0.0, -2.5), (0.0, 0.0, 2.5)])
    water = molecule(["O", "H", "H"], [8.0, 1.0, 1.0], [(0.0, 0.0, 0.0), (0.0, 1.4, 1.1), (0.0, -1.4, 1.1)])
    basis = (; q = 3, core_spacing = 0.6, xmax_parallel = 5.0, xmax_transverse = 4.0)
    supplement(names...) = (; basis_by_center = collect(names), lmax = 0)
    for system in (row, water)
        @test_throws "cartesian_collinear_working_basis" cartesian_base_hamiltonian(system; basis)
        @test_throws "cartesian_collinear_working_basis" cartesian_residual_gto_mwg_system(system; basis,
            supplement = supplement(fill("cc-pVDZ", length(system.atom_symbols))...))
    end
    pair(; settings...) = cartesian_collinear_working_basis([-1.5, 1.5], [1.0, 1.0]; settings...)
    expansion = coulomb_gaussian_expansion()
    @test_throws "both core_spacing and transverse_spacing" pair(; q = 3, core_spacing = 0.6, expansion)
    @test_throws "one number for each nucleus" pair(; q = 3, core_spacing = [0.6, 0.6, 0.6], transverse_spacing = 0.6, expansion)
    @test_throws "needs core_spacing, transverse_spacing, padding_transverse" pair(; padding_parallel = 4.0, core_side = 3,
        angular_reference_count = 3, outer_face_count = 3, tail_spacing = 2.8, angular_resolution_scale = 1.4, expansion)
    small = pair(; q = 3, padding_parallel = 4.0, padding_transverse = 4.0, expansion)
    @test_throws "that the basis was made with" cartesian_collinear_operators(small, [-1.5, 1.5], [1.0, 1.0];
        expansion = coulomb_gaussian_expansion(doacc = false))
    @test_throws "cc-pVDZ, cc-pVTZ, cc-pVQZ" legacy_atomic_gaussian_supplement("H", "cc-pVXZ")

    hamiltonian = CartesianIDAHamiltonian(ones(1, 1), [-ones(1, 1)], ones(1, 1), 1, 1; nuclear_charges = [2.0],
        nuclear_positions = [(0.0, 0.0, 0.0)])
    for call in (centers, integral_weights, gausslet_range, position_matrices, x -> evaluate_basis(x, [0.0 0.0 0.0]),
            x -> potential_matrix(x, (x, y, z) -> 1.0))
        @test_throws "Pass the basis" call(hamiltonian)
    end
end
