# Files and timing

The note [Files](../developer/notes/file_formats.md) lists what each file contains. A `…_payload` is the content of a file as an object in memory.
The files are in the format JLD2, which is a kind of HDF5.
Lengths are in bohr, energies in hartree (Ha), and Gaussian exponents in bohr⁻². The examples on this page continue one another.

## Cartesian Hamiltonians

```jldoctest files
julia> using GaussletBases, LinearAlgebra

julia> nuclei = (; atom_symbols = ["He"], nuclear_charges = [2.0], atom_locations = [(0.0, 0.0, 0.0)],
                   nup = 1, ndn = 1);

julia> ham = cartesian_base_hamiltonian(nuclei; basis = (; q = 3, core_spacing = 0.3, radius = 6.0));

julia> path = joinpath(mktempdir(), "helium.jld2");

julia> write_cartesian_ida_hamiltonian(path, ham);

julia> again = read_cartesian_ida_hamiltonian(path);

julia> one_body_hamiltonian(again) == one_body_hamiltonian(ham) && again.electron_electron_ida == ham.electron_electron_ida
true
```

```@docs
write_cartesian_ida_hamiltonian
read_cartesian_ida_hamiltonian
```

## Atoms in spherical harmonics

V has two indices in these files. For p and d functions this is not the complete repulsion, and the calls print a warning.

Another program reads h and V with the package JLD2 (`import Pkg; Pkg.add("JLD2")`). The check is the energy of two electrons in the 1s orbital of He⁺, which is −11/4 Ha:

```jldoctest files
julia> radial = build_basis(RadialBasisSpec(:G10; rmax = 10.0, mapping = AsinhMapping(c = 0.1, s = 0.3)));

julia> matrices = atomic_operators(radial, radial_quadrature(radial); Z = 2.0, lmax = 1);

julia> helium = atomic_ida_operators(matrices; lmax = 0);         # s functions alone

julia> write_fullida_dense_jld2(path, helium; nelec = 2);

julia> using JLD2

julia> file = load(path);

julia> h, V = file["H1"], file["Vee"];

julia> c = eigvecs(Symmetric(h))[:, 1];

julia> round(2dot(c, h, c) + dot(c .^ 2, V, c .^ 2); digits = 5)
-2.75

julia> fullida_dense_payload(helium; nelec = 2).payload["Vee"] ≈ V      # the same without a file
true
```

The other two calls cut the matrices into blocks. Block `[a][b]` lists the elements between the radial functions a and b. With p, d, … functions the
harmonics within a block have another order than in `H1`. `l_flat` and `m_flat` in `sliced.basis_values` say which one.

```jldoctest files
julia> sliced = sliced_ham_payload(helium; nelec = 2);

julia> first_row, blocks = sliced.layout_values["offs"], sliced.onebody_values["H1blocks"];

julia> full = zero(h);

julia> for a in eachindex(blocks), b in eachindex(blocks)
           rows, cols, vals = blocks[a][b]
           for (i, j, x) in zip(rows, cols, vals)
               full[first_row[a] + i - 1, first_row[b] + j - 1] = x
           end
       end

julia> full ≈ h
true
```

```@docs
write_fullida_dense_jld2
fullida_dense_payload
write_sliced_ham_jld2
sliced_ham_payload
write_atomic_hamv6_jld2
atomic_hamv6_payload
```

## Atoms in angular gausslets

```jldoctest files
julia> series = build_atomic_fixed_radial_angular_sequence(matrices, [12, 18]);        # points on the sphere

julia> write_atomic_fixed_radial_angular_level_jld2(path, series.levels[1]);

julia> file = load(path);

julia> h, V, c = file["H1"], file["Vee"], file["psiup0"][:, 1];

julia> round(2dot(c, h, c) + dot(c .^ 2, V, c .^ 2); digits = 5)
-2.75

julia> sidecar = atomic_fixed_radial_angular_overlap_sidecar_payload(series.adjacent_overlaps[1]).payload;

julia> size(sidecar["overlap"])                                   # a row for each of the 12 functions
(12, 18)
```

```@docs
write_atomic_fixed_radial_angular_level_jld2
atomic_fixed_radial_angular_level_dense_payload
write_atomic_fixed_radial_angular_overlap_sidecar_jld2
atomic_fixed_radial_angular_overlap_sidecar_payload
```

## How long a step takes

`@timeg "name" expression` measures a step. The library uses it for its own steps too.

```jldoctest files
julia> set_timing_live!(false);                                   # do not print each time at once

julia> reset_timing_report!()

julia> @timeg "whole" begin
           sleep(0.05)
           @timeg "part" sleep(0.05)
       end

julia> whole = only(current_timing_report().roots);

julia> whole.label, whole.call_count, whole.elapsed_seconds > 0.09
("whole", 1, true)

julia> whole.self_seconds ≈ whole.elapsed_seconds - only(whole.children).elapsed_seconds
true

julia> set_timing_thresholds!(; expand = 0.0, drop = 0.0);        # show short times too

julia> occursin("part", timing_report())                          # print(timing_report()) shows the table
true

julia> set_timing!(false); timing_enabled(), timing_live_enabled()
(false, false)

julia> @timeg "not measured" 1 + 1
2

julia> length(current_timing_report().roots)
1

julia> set_timing!(true); set_timing_thresholds!(; expand = 10.0, drop = 0.1);         # the usual values
```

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
