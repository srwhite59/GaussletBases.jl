# Angular gausslets

The manual page [Angular gausslets](../manual/angular_gausslets.md) shows how these functions work together.

## Functions on the sphere

```@docs
coiflet_angular_profile
shell_local_angular_profile
ShellLocalAngularProfile
evaluate_angular_basis
angular_moments
real_spherical_harmonic
adjacent_shell_local_angular_profile_overlap
ShellLocalAngularProfileOverlap
build_shell_local_injected_angular_basis
ShellLocalInjectedAngularBasis
shell_local_injected_angular_diagnostics
```

## Points on the sphere

```@docs
cubature_sphere_point_set_names
cubature_sphere_point_set
CubatureSpherePointSet
sphere_point_set
sphere_point_set_orders
SpherePointSet
SpherePointSetProvenance
curated_sphere_point_set
curated_sphere_point_set_orders
CuratedSpherePointSet
fibonacci_sphere_point_set
optimize_sphere_point_set
```

## An atom

```@docs
build_atomic_shell_local_angular_assembly
AtomicShellLocalInjectedAngularAssembly
assign_atomic_angular_shell_orders
build_atomic_injected_angular_one_body_benchmark
AtomicInjectedAngularOneBodyBenchmark
atomic_interaction
build_atomic_injected_angular_cartesian_moments
AtomicInjectedAngularCartesianMomentBundle
atomic_shell_local_angular_diagnostics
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

```@docs
build_atomic_injected_angular_hfdmrg_payload
build_atomic_injected_angular_hfdmrg_hf_adapter
AtomicInjectedAngularHFDMRGHFAdapter
build_atomic_injected_angular_hfdmrg_hf_seeds
run_atomic_injected_angular_hfdmrg_hf
atomic_injected_angular_hfdmrg_hf_adapter_diagnostics
```

## From N points to more

```@docs
build_atomic_fixed_radial_angular_sequence
AtomicFixedRadialAngularSequence
AtomicFixedRadialAngularSequenceLevel
AtomicFixedRadialAngularSequenceOverlapSidecar
```

## Two electrons at the same place

```@docs
atomic_contact_integrals
materialize_atomic_contact_integrals
write_atomic_contact_integrals_jld2
```

## Small solvers for tests

```@docs
build_atomic_injected_angular_hf_style_benchmark
AtomicInjectedAngularHFStyleBenchmark
atomic_injected_angular_hf_style_diagnostics
build_atomic_injected_angular_small_ed_benchmark
AtomicInjectedAngularSmallEDBenchmark
atomic_injected_angular_small_ed_diagnostics
```
