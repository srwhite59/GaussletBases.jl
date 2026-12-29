# Files and timing

The note [Files](../developer/notes/file_formats.md) lists what each file contains. A `…_payload` is the content of a file as an object in memory.

## Cartesian Hamiltonians

```@docs
write_cartesian_ida_hamiltonian
read_cartesian_ida_hamiltonian
```

## Atoms in spherical harmonics

V has two indices in these files. For p and d functions this is not the complete repulsion, and the calls print a warning.

```@docs
write_fullida_dense_jld2
fullida_dense_payload
write_sliced_ham_jld2
sliced_ham_payload
write_atomic_hamv6_jld2
atomic_hamv6_payload
```

## Atoms in angular gausslets

```@docs
write_atomic_fixed_radial_angular_level_jld2
atomic_fixed_radial_angular_level_dense_payload
write_atomic_fixed_radial_angular_overlap_sidecar_jld2
atomic_fixed_radial_angular_overlap_sidecar_payload
write_angular_benchmark_exact_hamv6_jld2
angular_benchmark_exact_hamv6_payload
```

## How long a step takes

`@timeg "name" expression` measures a step. The library uses it for its own steps too.

```@docs
@timeg
timing_report
current_timing_report
reset_timing_report!
timing_enabled
set_timing!
timing_live_enabled
set_timing_live!
set_timing_thresholds!
```
