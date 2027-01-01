# Atoms

The functions of an atom are radial gausslets times functions of the direction. On this page the functions of the direction are
spherical harmonics. They are the best choice for Hartree–Fock and for a single electron. For electron correlation, functions that are
localized on the sphere are better. They have [a page of their own](angular_gausslets.md).

The method is the one of *Radial Gausslets* ([paper](https://doi.org/10.1063/5.0337425)).

## The radial functions

```julia
using GaussletBases, LinearAlgebra

Z = 10.0
s = 0.2
stretch = AsinhMapping(c = s / (2Z), s = s)
radial = build_basis(RadialBasisSpec(:G10; rmax = 20.0, mapping = stretch))
```

An orbital is R(r) times a harmonic. The basis describes χ(r) = r·R(r), which is zero at the nucleus. Its functions are orthogonal, and
each one is localized around its center.

**`s` and `c` set the spacing.** It is `c` at the nucleus and about s·r at a distance r. Only the first eleven functions sit closer
together than `c`, because they are combinations. With `c = s / (2Z)` one value of s serves all atoms. This is the error of the
Hartree–Fock energy in millionths of a hartree (µHa), with the number of radial functions in parentheses:

| s | He | Be | Ne |
| :--- | :--- | :--- | :--- |
| 0.4 | 1.2 (23) | 20 (25) | 240 (27) |
| 0.3 | 0.04 (27) | 0.6 (30) | 7 (33) |
| 0.25 | 0.003 (31) | 0.05 (34) | 0.5 (37) |
| 0.2 | below 0.001 (36) | 0.002 (39) | 0.03 (44) |

**`rmax` is where the basis ends.** It must reach beyond the outermost electrons. With s = 0.2 the errors in µHa are:

| `rmax` in bohr | 6 | 8 | 10 | 15 | 20 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| He | 1.9 | 0.001 | below 0.001 | below 0.001 | below 0.001 |
| Be | 2,480 | 47 | 4 | 0.008 | 0.002 |

A negative ion or an excited state needs more. The last center lies at `rmax` or up to one spacing beyond it. With `count = 40`
instead of `rmax` you set the number of functions.

**Two Gaussians help at the nucleus.** They are added by default. With `xgaussian_count = 0` they are left out, and the
energy of He changes by 0.4 µHa.

`centers(radial)` gives the positions, `integral_weights(radial)` the integrals, and `evaluate_basis(radial, r)` the values of all
functions at the points r. To check a basis, look at `basis_diagnostics(radial)`. `overlap_error` says how far the functions are from
orthonormal, and `D` how well each one acts like a point. For the bases of this page both are about 1e-7 or less.

## The matrices

```julia
grid = radial_quadrature(radial)
matrices = atomic_operators(radial, grid; Z = Z, lmax = 1)
```

The grid serves only to do the integrals. It is much finer than the basis, and the library chooses it. `lmax` is the largest angular
momentum of an electron.

| Matrix | Together | One at a time |
| :--- | :--- | :--- |
| kinetic energy −½ d²/dr² | `matrices.kinetic` | `kinetic_matrix(radial, grid)` |
| nucleus −Z/r | `matrices.nuclear` | `nuclear_matrix(radial, grid; Z)` |
| angular momentum l(l+1)/(2r²) | `centrifugal(matrices, l)` | `centrifugal_matrix(radial, grid; l)` |
| repulsion, for each multipole L | `multipole(matrices, L)` | `multipole_matrix(radial, grid; L)` |

## One electron in a potential of your own

Any potential U(r) takes one line, because the grid is there:

```julia
r, weights = quadrature_points(grid), quadrature_weights(grid)
χ = evaluate_basis(radial, r)
potential(U) = χ' * (weights .* U.(r) .* χ)

trap = kinetic_matrix(radial, grid) + potential(r -> r^2 / 2)
println("l = 0: ", eigmin(Symmetric(trap)))
println("l = 1: ", eigmin(Symmetric(trap + centrifugal_matrix(radial, grid; l = 1))))
```

These are the lowest levels of a harmonic trap. This prints 1.5000004 and 2.5000026 Ha. The exact values are 1.5 and 2.5 Ha.

## Hartree–Fock

```julia
neon = uhf_scf(atomic_ida_operators(matrices; lmax = 1); nalpha = 5, nbeta = 5)
println(neon.energy, " Ha, converged: ", neon.converged)
```

This gives −128.5470981 Ha. `nalpha` and `nbeta` are the numbers of electrons with spin up and down. They may differ, and then
each spin gets orbitals of its own (unrestricted Hartree–Fock). The result also holds the orbitals and their energies, in
`occupied_coefficients_alpha`, `orbital_energies_alpha` and the same with `beta`. Always look at `converged`. If it is `false`, allow more
steps with `maxiter`.

| Atom | `nalpha`, `nbeta` | `lmax` | Energy in Ha |
| :--- | :--- | :--- | :--- |
| He | 1, 1 | 0 | −2.86167999564 |
| Li | 2, 1 | 0 | −7.43275092 |
| Be | 2, 2 | 0 | −14.57302317 |
| B | 3, 2 | 3 | −24.53315766 |
| C | 4, 2 | 3 | −37.69373985 |
| N | 5, 2 | 1 | −54.40454829 |
| O | 5, 3 | 3 | −74.81897993 |
| F | 5, 4 | 3 | −99.41630582 |
| Ne | 5, 5 | 1 | −128.54709808 |

The paper has the atoms from Li to Ne in its Table I. All these energies agree with it to 0.001 mHa.

**A partly filled p shell needs `lmax = 3`,** unless it is half filled, as in N. In B, C, O and F the density is not round. With `lmax = 1`
their energies are 4 to 5 mHa too high, and with `lmax = 2` those of O and F still 1.4 mHa.

**The call can miss the lowest state.** It starts from a round atom, and the energy never rises from one step to the next. For the atoms up
to Ca this leads to the known ground state. With a partly filled d shell, as in Ti, the call can end in an excited state, and it prints a
warning. For Be and Ca there are states 0.3 and 0.1 mHa lower, in which the two spins have different densities. The call keeps the closed
shells, as the paper does for Be.

## Two electrons exactly

For two electrons in functions of the radius alone there is a ready solver:

```julia
stretch = AsinhMapping(c = 0.05, s = 0.2)
helium = build_basis(RadialBasisSpec(:G10; rmax = 20.0, mapping = stretch))
matrices = atomic_operators(helium, radial_quadrature(helium); Z = 2.0, lmax = 0)
s_functions = atomic_ida_operators(matrices; lmax = 0)
println(ground_state_energy(atomic_ida_two_electron_problem(s_functions)), " Ha")
```

This gives −2.8790287 Ha, the lowest energy that helium can have when both electrons are in s functions. The exact energy is −2.9037244 Ha.
The difference needs functions of the direction, see [Angular gausslets](angular_gausslets.md).

## The repulsion between the electrons

In a radial gausslet an electron acts as if it sat at the center. So the radial part of the repulsion needs only two indices, a matrix `R_L`
for each multipole L. The angular part keeps its four:

    ⟨aα, bβ| 1/r₁₂ |aα′, bβ′⟩ = Σ_L R_L[a, b] Q_L(α, α′, β, β′)

Here a and b are radial functions, and α, α′, β and β′ are harmonics. `multipole` gives `R_L` and `angular_kernel` gives `Q_L`. For
Hartree–Fock and small calculations this is no burden. For a method that wants a repulsion `V_ij` with two indices it is, and that is
what the angular gausslets are for.

**The files with a two-index V are not complete for p and d functions.** `write_fullida_dense_jld2`, `write_sliced_ham_jld2` and
`write_atomic_hamv6_jld2` keep only the terms in which each electron stays in its harmonic. With s functions alone these are all terms.
With p and d functions, part of the exchange and all correlation in the angles are missing. The calls then print a warning.

## To repeat the paper

*Radial Gausslets* uses a basis that was made once with 77 digits and is stored in the library. It differs from the one of this page only
at the nucleus and at the outer end:

```julia
stretch = AsinhMapping(c = 0.01, s = 0.2)
paper = build_paper_parity_radial_basis(; rmax = 20.0, mapping = stretch)
```

In the paper all centers lie below `rmax`. This call does the same, so it gives one function fewer than the one at the top of the page.
The two energies of neon agree to 1e-10 Ha.
