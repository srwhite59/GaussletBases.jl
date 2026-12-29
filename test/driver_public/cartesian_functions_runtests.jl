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

    # The older bases: lattice functions with residual Gaussians, a molecule, and a nested atom.
    lattice(map) = build_basis(MappedUniformBasisSpec(:G10; count = 9, mapping = map, reference_spacing = 1.0))
    older = ordinary_cartesian_qiu_white_operators(lattice(fit_asinh_mapping_for_strength(s = 0.4, npoints = 9, xmax = 6.0)),
        legacy_atomic_gaussian_supplement("He", "cc-pVDZ"; lmax = 1); expansion, Z = 2.0)
    check(older, size(older.interaction_matrix, 1), 729)
    check_division(older.interaction_matrix, older)       # a Gaussian
    check_division(older.interaction_matrix, older, 1)
    check(bond_aligned_homonuclear_qw_basis(bond_length = 1.4, core_spacing = 0.7, xmax_parallel = 4.0, xmax_transverse = 3.0, bond_axis = :z), 441, 441)
    nested = lattice(white_lindsey_atomic_mapping(Z = 2.0, d = 0.2, tail_spacing = 10.0))
    block = one_center_atomic_full_parent_fixed_block(nested; nside = 5)
    check(block, 321, 321)
    check_division(block.pair_sum, block)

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

@testset "The Hamiltonian of nuclei on a line, with Gaussians from the library's sets" begin
    z, Z, expansion = [-0.7, 0.7], [2.0, 1.0], coulomb_gaussian_expansion()
    row = cartesian_collinear_working_basis(z, Z; core_spacing = [0.4, 0.8], transverse_spacing = [0.4, 0.8], padding_parallel = 3.0,
        padding_transverse = 3.0, core_side = 3, angular_reference_count = 3, outer_face_count = 3, tail_spacing = 2.8,
        angular_resolution_scale = 1.4, expansion)
    gaussians = legacy_bond_aligned_heteronuclear_gaussian_supplement("He", "cc-pVDZ", "H", "cc-pVDZ", [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)])
    direct, wrapped = (cartesian_residual_gto_mwg_system(row, z, Z; supplement, expansion).hamiltonian
        for supplement in (gaussians, basis_representation(gaussians)))
    @test direct == wrapped
    for ham in (direct, cartesian_collinear_operators(row, z, Z; expansion))
        @test one_body_hamiltonian(ham) === ham.one_body
        @test nuclear_repulsion(ham) == ham.nuclear_repulsion ≈ 2 / 1.4
    end
end

@testset "A call that cannot serve a molecule names the one that can" begin
    molecule(symbols, charges, places) = (; atom_symbols = symbols, nuclear_charges = charges, atom_locations = places, nup = 2, ndn = 2)
    lithium_hydride = molecule(["Li", "H"], [3.0, 1.0], [(0.0, 0.0, -1.5), (0.0, 0.0, 1.5)])
    water = molecule(["O", "H", "H"], [8.0, 1.0, 1.0], [(0.0, 0.0, 0.0), (0.0, 1.4, 1.1), (0.0, -1.4, 1.1)])
    basis = (; q = 3, core_spacing = 0.6, xmax_parallel = 5.0, xmax_transverse = 4.0)
    supplement(names...) = (; basis_by_center = collect(names), lmax = 0)
    for system in (lithium_hydride, water)
        @test_throws "cartesian_collinear_working_basis" cartesian_base_hamiltonian(system; basis)
        @test_throws "cartesian_collinear_working_basis" cartesian_residual_gto_mwg_system(system; basis,
            supplement = supplement(fill("cc-pVDZ", length(system.atom_symbols))...))
    end
    atom_settings = (; q = 3, core_spacing = 0.6, radius = 5.0)
    @test_throws "cartesian_collinear_working_basis" cartesian_base_hamiltonian(lithium_hydride; basis = atom_settings)
    hydrogen = molecule(["H", "H"], [1.0, 1.0], [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)])
    @test_throws "same Gaussian set" cartesian_residual_gto_mwg_system(hydrogen; basis, supplement = supplement("cc-pVDZ", "cc-pVTZ"))
    row(; settings...) = cartesian_collinear_working_basis([-1.5, 1.5], [1.0, 1.0]; settings...)
    expansion = coulomb_gaussian_expansion()
    @test_throws "leave q out" cartesian_collinear_working_basis([-1.5, 1.5], [3.0, 1.0]; q = 3, expansion)
    @test_throws "needs core_spacing, transverse_spacing, padding_transverse" row(; padding_parallel = 4.0, core_side = 3,
        angular_reference_count = 3, outer_face_count = 3, tail_spacing = 2.8, angular_resolution_scale = 1.4, expansion)
    small = row(; q = 3, padding_parallel = 4.0, padding_transverse = 4.0, expansion)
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
