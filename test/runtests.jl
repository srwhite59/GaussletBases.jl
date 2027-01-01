using Test
using Logging
using LinearAlgebra
using JLD2
using SparseArrays

using GaussletBases

const _PROJECT_ROOT = dirname(@__DIR__)
const _RUN_SLOW_TESTS = get(ENV, "GAUSSLETBASES_SLOW_TESTS", "0") == "1"
const _FIXTURE_CACHE = Dict{Any,Any}()
const _TEST_GROUP_ENV = strip(get(ENV, "GAUSSLETBASES_TEST_GROUPS", "all"))
const _AVAILABLE_TEST_GROUPS = (
    :radial,
    :core,
    :angular,
    :angular_public,
    :ida,
    :cartesian,
    :docs,
    :examples,
    :pqs_release,
    :screening_release,
    :published_atoms,
    :published_molecules,
    :misc,
)
const _FAST_TEST_GROUPS = Set((
    :radial,
    :core,
    :ida,
))

function _parse_selected_test_groups(spec::AbstractString)
    spec_clean = strip(spec)
    isempty(spec_clean) && return Set(_AVAILABLE_TEST_GROUPS)
    lowercase(spec_clean) == "all" && return Set(_AVAILABLE_TEST_GROUPS)

    selected = Set{Symbol}()
    tokens = filter(!isempty, strip.(split(spec_clean, ',')))
    for token in tokens
        lowered = lowercase(token)
        if lowered == "all"
            union!(selected, _AVAILABLE_TEST_GROUPS)
        elseif lowered == "fast"
            union!(selected, _FAST_TEST_GROUPS)
        else
            group = Symbol(lowered)
            group in _AVAILABLE_TEST_GROUPS ||
                throw(
                    ArgumentError(
                        "unknown GAUSSLETBASES_TEST_GROUPS token $(repr(token)); available groups are $(join(string.(_AVAILABLE_TEST_GROUPS), ", ")) plus aliases all, fast",
                    ),
                )
            push!(selected, group)
        end
    end
    return selected
end

const _SELECTED_TEST_GROUPS = _parse_selected_test_groups(_TEST_GROUP_ENV)
_test_group_enabled(group::Symbol) = group in _SELECTED_TEST_GROUPS

if _TEST_GROUP_ENV != "all"
    @info(
        "GaussletBases test selection active",
        groups = sort!(collect(_SELECTED_TEST_GROUPS)),
        slow_tests = _RUN_SLOW_TESTS,
    )
end

module _HighPrecFamilyReference
include(joinpath(dirname(@__DIR__), "src", "foundation", "internal", "families_high_prec.jl"))
end

const _HIGH_PREC_FAMILY_REFERENCE = _HighPrecFamilyReference._HIGH_PREC_POSITIVE_COEFFICIENTS

# What several test sets use. It is made once for each `key`.
_cached_fixture(make::Function, key...) = get!(make, _FIXTURE_CACHE, key)

function _high_prec_gausslet_value(
    family_name::Symbol,
    x::Real;
    center::Real = 0.0,
    spacing::Real = 1.0,
)
    positive_coefficients = _HIGH_PREC_FAMILY_REFERENCE[family_name]
    coefficients_full = GaussletBases._full_family_coefficients(positive_coefficients)
    radius = length(positive_coefficients) - 1
    primitive_spacing = Float64(spacing) / 3.0
    scale = 1.0 / sqrt(2.0 * pi * Float64(spacing))

    total = 0.0
    for (offset, coefficient) in zip((-radius):radius, coefficients_full)
        primitive_center = Float64(center) + primitive_spacing * offset
        total += coefficient * exp(-0.5 * ((Float64(x) - primitive_center) / primitive_spacing)^2)
    end
    return scale * total
end

function _high_prec_radial_tail_bound(basis::RadialBasis)
    positive_coefficients = _HIGH_PREC_FAMILY_REFERENCE[basis.spec.family_value.name]
    raw_radius = length(positive_coefficients) - 1
    primitive_spacing = basis.spec.reference_spacing / 3.0
    reference_upper =
        maximum(reference_centers(basis)) +
        primitive_spacing * (raw_radius + 12.0)
    mapped_upper = xofu(mapping(basis), reference_upper)

    xgaussian_upper = -Inf
    for primitive in primitives(basis)
        if primitive isa XGaussian || (primitive isa Distorted && primitive.primitive isa XGaussian)
            _, xhi = GaussletBases._primitive_physical_bounds(primitive)
            xgaussian_upper = max(xgaussian_upper, xhi)
        end
    end

    return max(mapped_upper, xgaussian_upper)
end

const _basis_sample_matrix = GaussletBases._basis_sample_matrix

function _projection_error(basis_like, target::Function; xmin = -10.0, xmax = 10.0, h = 0.05)
    points = collect((xmin + 0.5 * h):h:(xmax - 0.5 * h))
    weights = fill(h, length(points))
    values = _basis_sample_matrix(basis_like, points)
    target_values = Float64[target(point) for point in points]
    gram = transpose(values) * (weights .* values)
    rhs = transpose(values) * (weights .* target_values)
    coefficients = gram \ rhs
    residual = target_values - values * coefficients
    residual_norm = sqrt(sum(weights .* (residual .^ 2)))
    target_norm = sqrt(sum(weights .* (target_values .^ 2)))
    return residual_norm / target_norm
end

function _subspace_overlap_metric(basis_a, basis_b; xmin = -10.0, xmax = 10.0, h = 0.05)
    points = collect((xmin + 0.5 * h):h:(xmax - 0.5 * h))
    weights_sqrt = sqrt.(fill(h, length(points)))
    values_a = _basis_sample_matrix(basis_a, points) .* weights_sqrt
    values_b = _basis_sample_matrix(basis_b, points) .* weights_sqrt
    qa = Matrix(qr(values_a).Q[:, 1:size(values_a, 2)])
    qb = Matrix(qr(values_b).Q[:, 1:size(values_b, 2)])
    singular_values = svdvals(transpose(qa) * qb)
    min_sv = minimum(singular_values)
    return (min_sv = min_sv, max_angle = acos(clamp(min_sv, -1.0, 1.0)))
end

function _projector_difference_metric(basis_a, basis_b; xmin = -10.0, xmax = 10.0, h = 0.05)
    points = collect((xmin + 0.5 * h):h:(xmax - 0.5 * h))
    weights_sqrt = sqrt.(fill(h, length(points)))
    values_a = _basis_sample_matrix(basis_a, points) .* weights_sqrt
    values_b = _basis_sample_matrix(basis_b, points) .* weights_sqrt
    qa = Matrix(qr(values_a).Q[:, 1:size(values_a, 2)])
    qb = Matrix(qr(values_b).Q[:, 1:size(values_b, 2)])
    pa = qa * transpose(qa)
    pb = qb * transpose(qb)
    return (frob = norm(pa - pb), op = opnorm(pa - pb))
end

# A small radial basis, and helium with all harmonics up to l = 2 in it
_quick_radial_operator_fixture() = _cached_fixture(:quick_radial_operator) do
    rb = build_basis(RadialBasisSpec(:G10; count = 6, mapping = AsinhMapping(c = 0.15, s = 0.15), reference_spacing = 1.0, tails = 3,
        odd_even_kmax = 2, xgaussians = [XGaussian(alpha = 0.2)]))
    return rb, radial_quadrature(rb; accuracy = :medium, quadrature_rmax = 12.0)
end

_quick_radial_atomic_fixture() = _cached_fixture(:quick_radial_atomic) do
    rb, grid = _quick_radial_operator_fixture()
    radial_ops = atomic_operators(rb, grid; Z = 2.0, lmax = 2)
    channels = ylm_channels(2)
    return rb, grid, radial_ops, channels, atomic_one_body_operators(radial_ops, channels), atomic_ida_operators(radial_ops, channels)
end

if _test_group_enabled(:radial)
    include(joinpath(@__DIR__, "radial", "runtests.jl"))
end

# The basis, its grid, and the matrices of an atom
function _radial_atom(Z, lmax; rmax, s, accuracy = :high, options...)
    rb = build_basis(RadialBasisSpec(:G10; rmax, mapping = AsinhMapping(c = s / (2Z), s = s), reference_spacing = 1.0, tails = 6, odd_even_kmax = 6, options...))
    grid = radial_quadrature(rb; accuracy)
    return rb, grid, atomic_operators(rb, grid; Z, lmax)
end

_quick_hydrogen_ylm_fixture() = _cached_fixture(:quick_hydrogen_ylm) do
    rb, grid, radial_ops = _radial_atom(1.0, 2; rmax = 30.0, s = 0.2, xgaussian_count = 0)
    return rb, grid, radial_ops, atomic_one_body_operators(radial_ops; lmax = 2)
end

_shell_local_injected_angular_fixture(order) = _cached_fixture(() -> build_shell_local_injected_angular_basis(order), :shell_local_injected_angular, order)

_atomic_injected_angular_one_body_benchmark_fixture() = _cached_fixture(:atomic_injected_angular_one_body_benchmark) do
    build_atomic_injected_angular_one_body_benchmark(_quick_radial_atomic_fixture()[3])
end

_atomic_injected_angular_hf_style_benchmark_fixture() = _cached_fixture(:atomic_injected_angular_hf_style_benchmark) do
    one_body = _atomic_injected_angular_one_body_benchmark_fixture()
    build_atomic_injected_angular_hf_style_benchmark(one_body.radial_operators, one_body)
end

# The interaction stops at L = 4, as in the separate calculation that the test compares with. With all terms up to L = 8 the
# energy is 12.976151032, 0.29 mHa lower.
_atomic_injected_angular_small_ed_benchmark_fixture() = _cached_fixture(:atomic_injected_angular_small_ed_benchmark) do
    build_atomic_injected_angular_small_ed_benchmark(_quick_radial_atomic_fixture()[3]; interaction_lmax = :stored)
end

# The radial basis of the papers on angular gausslets
_paper_style_angular_anchor_radial_fixture(; Z = 2.0, lmax = 2) = _cached_fixture(:paper_style_angular_anchor_radial, Z, lmax) do
    _radial_atom(Z, lmax; rmax = 30.0, s = 0.2, xgaussian_count = 2, rmax_count_policy = :legacy_strict_trim)
end

_paper_style_angular_one_body_benchmark_fixture(order; Z, lmax = 2) = _cached_fixture(:paper_style_angular_one_body_benchmark, order, Z, lmax) do
    radial_ops = _paper_style_angular_anchor_radial_fixture(; Z, lmax)[3]
    build_atomic_injected_angular_one_body_benchmark(radial_ops; shell_orders = fill(order, length(radial_ops.shell_centers_r)))
end

function _local_hfdmrg_module()
    return _cached_fixture(:local_hfdmrg_module) do
        path = strip(get(ENV, "GAUSSLETBASES_HFDMRG_SRC", ""))
        isempty(path) && return nothing
        isdir(path) || throw(ArgumentError(
            "GAUSSLETBASES_HFDMRG_SRC is not a directory: $(repr(path))"))
        path in LOAD_PATH || push!(LOAD_PATH, path)
        @eval Main using HFDMRG
        return Base.invokelatest(getfield, Main, :HFDMRG)
    end
end

# Helium with two electrons: in s and p functions of a coarse basis, and in the s functions of a finer one
_tiny_atomic_ida_two_electron_fixture() = _cached_fixture(:tiny_atomic_ida_two_electron) do
    rb, grid, radial_ops = _radial_atom(2.0, 1; rmax = 5.0, s = 2.0, accuracy = :medium, xgaussian_count = 0)
    ida = atomic_ida_operators(radial_ops; lmax = 1)
    return rb, grid, radial_ops, ida, atomic_ida_two_electron_problem(ida)
end

_tiny_atomic_ida_lanczos_fixture() = _cached_fixture(:tiny_atomic_ida_lanczos) do
    rb, grid, radial_ops = _radial_atom(2.0, 0; rmax = 8.0, s = 0.5, xgaussian_count = 0)
    ida = atomic_ida_operators(radial_ops; lmax = 0)
    return rb, grid, radial_ops, ida, atomic_ida_two_electron_problem(ida)
end

function _direct_dense_angular_kernel(table, channels, L)
    nchannels = length(channels)
    prefactor = 4 * pi / (2 * L + 1)
    kernel = zeros(Float64, nchannels, nchannels, nchannels, nchannels)

    for alpha in 1:nchannels, alphap in 1:nchannels, beta in 1:nchannels, betap in 1:nchannels
        total = 0.0
        for M in -L:L
            total += prefactor *
                     (isodd(M) ? -1.0 : 1.0) *
                     GaussletBases.gaunt_value(
                        table,
                        L,
                        channels[alpha].l,
                        channels[alpha].m,
                        channels[alphap].l,
                        channels[alphap].m,
                        M,
                    ) *
                     GaussletBases.gaunt_value(
                        table,
                        L,
                        channels[beta].l,
                        channels[beta].m,
                        channels[betap].l,
                        channels[betap].m,
                        -M,
                    )
        end
        kernel[alpha, alphap, beta, betap] = total
    end

    return kernel
end

function _dense_direct_reference(ops::AtomicIDAOperators, density::AbstractMatrix{<:Real})
    radial_dim = size(radial_multipole(ops, 0), 1)
    nchannels = length(ops.one_body.channels)
    norbitals = length(orbitals(ops))
    size(density) == (norbitals, norbitals) || throw(DimensionMismatch("density matrix has the wrong size"))

    orbital_index(channel_index, radial_index) = (channel_index - 1) * radial_dim + radial_index
    reference = zeros(Float64, norbitals, norbitals)
    radial_multipoles = [radial_multipole(ops, L) for L in 0:GaussletBases.gaunt_Lmax(ops.gaunt_table)]
    angular_kernels = [angular_kernel(ops, L) for L in 0:GaussletBases.gaunt_Lmax(ops.gaunt_table)]

    for left_radial in 1:radial_dim, left_channel in 1:nchannels, right_channel in 1:nchannels
        total = 0.0
        for right_radial in 1:radial_dim, (level_index, multipole) in enumerate(radial_multipoles), beta in 1:nchannels, betap in 1:nchannels
            total += multipole[left_radial, right_radial] *
                     angular_kernels[level_index][left_channel, right_channel, beta, betap] *
                     density[orbital_index(beta, right_radial), orbital_index(betap, right_radial)]
        end
        reference[orbital_index(left_channel, left_radial), orbital_index(right_channel, left_radial)] = total
    end

    return 0.5 .* (reference .+ transpose(reference))
end

function _dense_exchange_reference(ops::AtomicIDAOperators, density::AbstractMatrix{<:Real})
    radial_dim = size(radial_multipole(ops, 0), 1)
    nchannels = length(ops.one_body.channels)
    norbitals = length(orbitals(ops))
    size(density) == (norbitals, norbitals) || throw(DimensionMismatch("density matrix has the wrong size"))

    orbital_index(channel_index, radial_index) = (channel_index - 1) * radial_dim + radial_index
    reference = zeros(Float64, norbitals, norbitals)
    radial_multipoles = [radial_multipole(ops, L) for L in 0:GaussletBases.gaunt_Lmax(ops.gaunt_table)]
    angular_kernels = [angular_kernel(ops, L) for L in 0:GaussletBases.gaunt_Lmax(ops.gaunt_table)]

    for left_radial in 1:radial_dim, right_radial in 1:radial_dim, left_channel in 1:nchannels, right_channel in 1:nchannels
        total = 0.0
        for (level_index, multipole) in enumerate(radial_multipoles), left_source in 1:nchannels, right_source in 1:nchannels
            total += multipole[left_radial, right_radial] *
                     angular_kernels[level_index][left_channel, left_source, right_source, right_channel] *
                     density[orbital_index(left_source, left_radial), orbital_index(right_source, right_radial)]
        end
        reference[orbital_index(left_channel, left_radial), orbital_index(right_channel, right_radial)] = total
    end

    return 0.5 .* (reference .+ transpose(reference))
end

# Each program runs in a module of its own, as if it were started alone.
function _run_example_script(name::AbstractString)
    redirect_stdout(devnull) do
        Base.include(Module(:Example), joinpath(_PROJECT_ROOT, "examples", name))
    end
    return true
end

if _test_group_enabled(:pqs_release)
    include(joinpath(@__DIR__, "pqs_h2plus_table1_release_runtests.jl"))
end

if _test_group_enabled(:screening_release)
    include(joinpath(@__DIR__, "driver_public", "screened_hartree_runtests.jl"))
    @testset "Screening paper example" begin
        @test _run_example_script("40_screened_hartree_fixed_density.jl")
    end
end

function _midpoint_reference_matrices(basis; xmin = -20.0, xmax = 20.0, h = 0.02)
    points = collect((xmin + 0.5 * h):h:(xmax - 0.5 * h))
    weights = fill(h, length(points))
    values = [basis[j](x) for x in points, j in 1:length(basis)]
    derivatives = [derivative(basis[j], x) for x in points, j in 1:length(basis)]
    overlap = transpose(values) * (weights .* values)
    kinetic = 0.5 .* (transpose(derivatives) * (weights .* derivatives))
    return overlap, kinetic
end

function _midpoint_reference_position_matrix(basis; xmin = -20.0, xmax = 20.0, h = 0.02)
    points = collect((xmin + 0.5 * h):h:(xmax - 0.5 * h))
    weights = fill(h, length(points))
    values = [basis[j](x) for x in points, j in 1:length(basis)]
    return transpose(values) * (((weights .* points)) .* values)
end

function _midpoint_reference_gaussian_factor_matrix(
    basis;
    exponent::Real,
    center::Real = 0.0,
    xmin = -20.0,
    xmax = 20.0,
    h = 0.02,
)
    points = collect((xmin + 0.5 * h):h:(xmax - 0.5 * h))
    weights = fill(h, length(points))
    values = [basis[j](x) for x in points, j in 1:length(basis)]
    factor = exp.(-Float64(exponent) .* ((points .- Float64(center)) .^ 2))
    return transpose(values) * ((weights .* factor) .* values)
end

if _test_group_enabled(:core)
    include(joinpath(@__DIR__, "core", "runtests.jl"))
end

if _test_group_enabled(:angular)
    include(joinpath(@__DIR__, "angular", "runtests.jl"))
end

if _test_group_enabled(:angular_public)
    include(joinpath(@__DIR__, "driver_public", "angular_fixed_radial_sequence_runtests.jl"))
end

if _test_group_enabled(:ida)
    include(joinpath(@__DIR__, "ida", "runtests.jl"))
end

if _test_group_enabled(:cartesian)
    include(joinpath(@__DIR__, "driver_public", "cartesian_base_hamiltonian_runtests.jl"))
    include(joinpath(@__DIR__, "driver_public", "cartesian_residual_gto_mwg_system_runtests.jl"))
    include(joinpath(@__DIR__, "driver_public", "cartesian_functions_runtests.jl"))
end

# Each of these longer files has names of its own, so each gets a module of its own.
if _test_group_enabled(:cartesian) && _RUN_SLOW_TESTS
    for file in (
        "cartesian_atomic_hf_reference_packet",
        "cartesian_external_gto_import",
        "cartesian_reference_packet_overlap",
        "cartesian_r3a_h2_augmented_one_body",
        "cartesian_represented_molecular_hartree",
        "cartesian_screened_hartree_correction",
    )
        Base.include(Module(Symbol(file)), joinpath(@__DIR__, "nested", file * "_runtests.jl"))
    end
end

# The numbers of the published papers, one file for each paper.
if _test_group_enabled(:published_atoms) || _test_group_enabled(:published_molecules)
    include(joinpath(@__DIR__, "published", "hartree_fock.jl"))
end
if _test_group_enabled(:published_atoms)
    for paper in ("radial_gausslets", "angular_gausslets", "angular_gausslets_revisited", "beyond_ccsdt", "atoms_of_the_pair_correction")
        include(joinpath(@__DIR__, "published", paper * ".jl"))
    end
end
if _test_group_enabled(:published_molecules)
    for paper in ("projected_q_shells", "hartree_screening", "hfdmrg_chains", "lithium_hydride_and_beryllium_bases")
        include(joinpath(@__DIR__, "published", paper * ".jl"))
    end
end

if _test_group_enabled(:misc)
    include(joinpath(@__DIR__, "misc", "runtests.jl"))
    include(joinpath(@__DIR__, "pairs", "runtests.jl"))
end

if _test_group_enabled(:docs)
    include(joinpath(@__DIR__, "docs", "runtests.jl"))
end

if _test_group_enabled(:examples)
# Example 40 runs in the group screening_release.
@testset "The program $name" for name in ("01_first_gausslet", "02_radial_basis", "03_radial_operators", "04_hydrogen_ground_state",
        "15_atomic_hydrogen_ylm", "39_pqs_h2plus", "42_your_own_potential")
    @test _run_example_script(name * ".jl")
end
include(joinpath(@__DIR__, "lithium_hydride_mp2_runtests.jl"))

if _RUN_SLOW_TESTS
    @testset "The program $name" for name in ("05_primitive_sets", "06_basis_contraction", "07_position_contraction", "08_basis_representation",
            "14_radial_primitive_operators", "16_atomic_ida_ingredients", "17_atomic_ida_two_electron", "18_atomic_ida_two_electron_lanczos",
            "19_atomic_ida_direct", "20_atomic_ida_exchange", "21_atomic_ida_fock", "22_atomic_ida_uhf", "23_cartesian_hydrogen_coulomb_expansion",
            "24_mapped_cartesian_hydrogen", "25_mapped_cartesian_hydrogen_backends", "31_atomic_fullida_dense_export", "32_atomic_sliced_export",
            "38_qiu_white_reference_vee")
        @test _run_example_script(name * ".jl")
    end
end

end

if !_RUN_SLOW_TESTS && any(_test_group_enabled, (:core, :radial, :ida, :cartesian, :misc, :examples, :published_atoms, :published_molecules))
    @info "The longer tests of these groups were left out. GAUSSLETBASES_SLOW_TESTS=1 runs them too."
end
