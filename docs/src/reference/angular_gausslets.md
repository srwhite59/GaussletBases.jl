# Angular gausslets

The manual page [Angular gausslets](../manual/angular_gausslets.md) shows how these functions work together.
Lengths are in bohr, energies in hartree (Ha), and Gaussian exponents in bohr⁻². The examples on this page continue one another.

## Functions on the sphere

The functions are orthonormal, and they describe the lowest harmonics exactly. So a harmonic is the sum of the functions times its integrals with them:

```jldoctest angular
julia> using GaussletBases, LinearAlgebra

julia> sphere = coiflet_angular_profile("Ih_12");                 # 12 localized functions

julia> moments = angular_moments(sphere, 1);                      # ∫ Y_1m φ_i dΩ, a row for each m = -1, 0, 1

julia> values = evaluate_angular_basis(sphere, [0.0 0.6 0.8]);    # a row for each direction

julia> vec(moments * values') ≈ [real_spherical_harmonic(1, m, (0.0, 0.6, 0.8)) for m in -1:1]
true

julia> finer = shell_local_angular_profile(32);

julia> S = adjacent_shell_local_angular_profile_overlap(sphere, finer).overlap;

julia> S' * moments' ≈ angular_moments(finer, 1)'                 # p orbitals go from 12 functions to 32 without loss
true

julia> basis = build_shell_local_injected_angular_basis(32);      # finer.basis

julia> shell_local_injected_angular_diagnostics(basis).injected_exactness_error < 1e-10
true
```

```@docs
coiflet_angular_profile
shell_local_angular_profile
ShellLocalAngularProfile
evaluate_angular_basis
angular_moments
real_spherical_harmonic
adjacent_shell_local_angular_profile_overlap
build_shell_local_injected_angular_basis
ShellLocalInjectedAngularBasis
shell_local_injected_angular_diagnostics
```

## Points on the sphere

Use `sphere_point_set(n)` for a stored set, including 15, 32 and 51 points.
To choose the points yourself, pass a matrix of coordinates to `SpherePointSet`.

The sets with a name have weights for integrals over the sphere:

```jldoctest angular
julia> "Ih_12" in cubature_sphere_point_set_names() && 32 in sphere_point_set_orders()
true

julia> rule = cubature_sphere_point_set("Ih_12");                 # exact up to l = rule.cubature_degree, here 5

julia> Y = real_spherical_harmonic(2, 1, rule.point_set.coordinates);

julia> dot(rule.cubature_weights, Y .^ 2) ≈ 1                     # ∫ Y² dΩ
true

julia> size(sphere_point_set(32).coordinates)                     # a point in each row
(32, 3)
```

```@docs
cubature_sphere_point_set_names
cubature_sphere_point_set
CubatureSpherePointSet
sphere_point_set
sphere_point_set_orders
SpherePointSet
SpherePointSetProvenance
```

## An atom

h and V of He⁺, with 12 functions on the sphere for each radial function. Its 1s orbital has the energy −2 Ha, two electrons in it repel each other
with 5/4 Ha, and the mean of r² is 3/4 bohr²:

```jldoctest angular
julia> radial = build_basis(RadialBasisSpec(:G10; rmax = 10.0, mapping = AsinhMapping(c = 0.1, s = 0.3)));

julia> grid = radial_quadrature(radial);

julia> matrices = atomic_operators(radial, grid; Z = 2.0, lmax = 1);

julia> shells = build_atomic_shell_local_angular_assembly(centers(radial), fill(sphere, length(radial)));

julia> ion = build_atomic_injected_angular_one_body_benchmark(matrices, shells);

julia> h, V = ion.hamiltonian, atomic_interaction(ion);

julia> c = eigvecs(Symmetric(h))[:, 1];

julia> r2 = build_atomic_injected_angular_cartesian_moments(ion).R2;

julia> round.((dot(c, h, c), dot(c .^ 2, V, c .^ 2), dot(c, r2, c)); digits = 5)
(-2.0, 1.25, 0.75)
```

Few points are enough close to the nucleus and far away. A number of points means one of the evenly spread sets of [`sphere_point_set`](@ref).
Its 12 points are not the aligned set `Ih_12` from above:

```jldoctest angular
julia> orders = assign_atomic_angular_shell_orders(centers(radial); ord_min = 12, ord_max = 32);

julia> orders[1], maximum(orders), orders[end]
(12, 32, 12)

julia> sum(orders), 32 * length(orders)                          # functions here, and with 32 points everywhere
(473, 736)

julia> smaller = build_atomic_injected_angular_one_body_benchmark(matrices; shell_orders = orders);

julia> atomic_injected_angular_one_body_diagnostics(smaller).benchmark_ground_state_error < 1e-8
true
```

The error is the difference from the same radial functions with exact spherical harmonics. So it tests the functions on the sphere, not the radial ones.

```@docs
build_atomic_shell_local_angular_assembly
AtomicShellLocalInjectedAngularAssembly
assign_atomic_angular_shell_orders
build_atomic_injected_angular_one_body_benchmark
AtomicInjectedAngularOneBodyBenchmark
atomic_interaction
build_atomic_injected_angular_cartesian_moments
AtomicInjectedAngularCartesianMomentBundle
atomic_injected_angular_one_body_diagnostics
```

## An atom with its Hartree–Fock orbitals

The bases of *Beyond CCSD(T)* and of the pair correction, for atoms up to neon. A finer Hartree–Fock calculation gives a few orbitals that are added to the gausslets.
The results go to [`match_hartree_fock`](@ref), [`integral_weights`](@ref) and [`gausslet_range`](@ref), and from there to
[the pair correction](../manual/pair_correction.md).

```@docs
atomic_hartree_fock
AtomicHartreeFock
atomic_gausslet_system
AtomicGaussletSystem
```

## For HFDMRG.jl

The payload holds h, V and starting orbitals, by default the lowest ones of h. Two electrons in the 1s orbital of He⁺ have the energy −11/4 Ha.
`using HFDMRG; run_atomic_injected_angular_hfdmrg_hf(payload)` goes on from there.

```jldoctest angular
julia> payload = build_atomic_injected_angular_hfdmrg_payload(ion; nup = 1, ndn = 1);

julia> u = payload.psiup0[:, 1];

julia> round(2dot(u, payload.hamiltonian, u) + dot(u .^ 2, payload.interaction, u .^ 2); digits = 5)
-2.75

julia> atomic_injected_angular_hfdmrg_hf_adapter_diagnostics(payload).overlap_identity_error < 1e-7
true
```

```@docs
build_atomic_injected_angular_hfdmrg_payload
build_atomic_injected_angular_hfdmrg_hf_adapter
AtomicInjectedAngularHFDMRGHFAdapter
run_atomic_injected_angular_hfdmrg_hf
atomic_injected_angular_hfdmrg_hf_adapter_diagnostics
```

## From N points to more

An orbital of the atom with 12 points starts the calculation with 18, both from the evenly spread sets:

```jldoctest angular
julia> series = build_atomic_fixed_radial_angular_sequence(matrices, [12, 18]);

julia> coarse, fine = series.levels;

julia> S = series.adjacent_overlaps[1].overlap;                   # a row for each of the 12 functions

julia> u = reshape(coarse.payload.psiup0[:, 1], 12, :);           # a column for each radial function

julia> v = vec(S' * u);

julia> round.((norm(v), dot(v, fine.payload.hamiltonian, v)); digits = 5)
(1.0, -2.0)
```

```@docs
build_atomic_fixed_radial_angular_sequence
AtomicFixedRadialAngularSequence
AtomicFixedRadialAngularSequenceLevel
AtomicFixedRadialAngularSequenceOverlapSidecar
```

## Two electrons at the same place

Integrals over products of four functions need more points on the sphere than overlaps do. Here the points are on n circles, 2n on each. Take more of them
until the integrals no longer change:

```jldoctest angular
julia> function contact(n)
           z, vectors = eigen(SymTridiagonal(zeros(n), [k / sqrt(4k^2 - 1) for k in 1:n-1]))      # Gauss–Legendre points
           directions = reduce(vcat, [sqrt(1 - x^2) * cospi(j / n) sqrt(1 - x^2) * sinpi(j / n) x] for x in z for j in 1:2n)
           weights = [2pi / n * v^2 for v in vectors[1, :] for j in 1:2n]
           result = atomic_contact_integrals(radial, shells; radial_grid = grid, angular_quadrature = (; directions, weights))
           return materialize_atomic_contact_integrals(result)
       end;

julia> U, T, w = contact(20);

julia> [norm(contact(n).U - U) < 1e-8 * norm(U) for n in (8, 12)] == [false, true]      # 8 circles are too few
true
```

For smooth orbitals `w` alone gives a good estimate. The density at the point of gausslet i is about `c[i]^2 / w[i]`, and ∫ φ⁴ d³r is about the sum of
`c[i]^4 / w[i]`. For the 1s orbital of He⁺ the exact value is Z³/8π = 1/π bohr⁻³. A single gausslet varies too rapidly for it, and the estimate is poor:

```jldoctest angular
julia> isapprox(sum(c .^ 4 ./ w), 1 / pi; atol = 1e-6)
true

julia> round(1 / w[1] / U[1, 1]; digits = 1)                      # the first function: estimate over integral
0.8
```

```@docs
atomic_contact_integrals
materialize_atomic_contact_integrals
write_atomic_contact_integrals_jld2
```

## Small solvers for tests

Here again 12 means the evenly spread set:

```jldoctest angular
julia> helium = build_atomic_injected_angular_hf_style_benchmark(matrices; shell_orders = fill(12, length(radial)));

julia> helium.scf_result.converged, round(helium.scf_result.energy; digits = 5)         # the Hartree–Fock limit
(true, -2.86168)
```

```@docs
build_atomic_injected_angular_hf_style_benchmark
build_atomic_injected_angular_small_ed_benchmark
atomic_injected_angular_small_ed_diagnostics
```
