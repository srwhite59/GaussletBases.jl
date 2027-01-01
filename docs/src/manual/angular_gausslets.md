# Angular gausslets

In spherical harmonics the repulsion between the electrons of an atom has four angular indices. Angular gausslets reduce them to two.
On the sphere around the nucleus N points are chosen, and one function sits at each. Like a gausslet it is orthogonal to its neighbors,
and acts as if it were a point. So all methods that take a one-electron matrix h and a repulsion `V_ij` work for atoms too.

The papers are *Angular Gausslets* ([paper](https://doi.org/10.1063/5.0352621)) and *Angular Gausslets Revisited: Exact Moments and
Quadrature* ([arXiv](https://arxiv.org/abs/2611.36981)).

## An atom with both electrons exact

```julia
using GaussletBases, LinearAlgebra

stretch = AsinhMapping(c = 0.075, s = 0.3)
radial = build_basis(RadialBasisSpec(:G10; rmax = 10.0, mapping = stretch))
operators = atomic_operators(radial, radial_quadrature(radial); Z = 2.0, lmax = 1)

sphere = coiflet_angular_profile("Ih_32")                       # 32 functions on the sphere
shells = build_atomic_shell_local_angular_assembly(centers(radial),
                                                   fill(sphere, length(radial)))
atom = build_atomic_injected_angular_one_body_benchmark(operators, shells)
h = atom.hamiltonian
V = atomic_interaction(atom)
println(size(h, 1), " functions")
```

`atomic_operators` needs `lmax = 1` here only for the matrix of 1/r². More changes nothing, and with 0 the program stops.

These are 24 radial functions with 32 functions on the sphere for each, 768 in all. All functions of the first radial function come
first, then those of the next. With `lowest`, `hartree_fock` and `two_electrons` from [First steps](../first_steps.md):

```julia
hf = hartree_fock(h, V)
exact = two_electrons(h, V, hf)
println("Hartree-Fock ", hf.energy, " Ha, both electrons exactly ", exact.energy, " Ha")
```

This gives −2.86168 Ha, the Hartree–Fock limit, and −2.90351 Ha. The exact energy of helium is −2.90372 Ha.

## How many functions on the sphere

The Hartree–Fock energy needs few of them, the correlation of the electrons many. These are the errors for helium, with the radial basis
from above:

| Points | Name | Functions | Two-electron error in mHa |
| :--- | :--- | :--- | :--- |
| 12 | `Ih_12` | 288 | 0.83 |
| 26 | `Oh_26` | 624 | 0.30 |
| 32 | `Ih_32` | 768 | 0.21 |
| 42 | `Ih_42` | 1,008 | 0.14 |
| 50 | `Oh_50_Unif` | 1,200 | 0.12 |
| 72 | `McLaren_72` | 1,728 | 0.06 |

The error falls about as N to the power −1.5.

**Take many points only where the electrons are.** Close to the nucleus and far away 12 are enough. This makes the basis much smaller:

```julia
names = [0.2 < r < 3.0 ? "McLaren_72" : "Ih_12" for r in centers(radial)]
shells = build_atomic_shell_local_angular_assembly(centers(radial),
                                                   coiflet_angular_profile.(names))
```

It has 828 functions instead of 1,728, and the error is 0.07 mHa.

**The orbitals of Hartree–Fock can be added.** For an atom up to neon, [`atomic_gausslet_system`](@ref) makes h and V in 16 to 18 radial functions with 12 to 72 points, and
adds the 1s, 2s and 2p orbitals of a much finer calculation. With them a coarse radial basis is enough. [The pair correction](pair_correction.md) shows an example.

## Two kinds of point sets

**Aligned sets,** from the second paper. `coiflet_angular_profile(name)` makes them for the names that `cubature_sphere_point_set_names()`
lists. The functions are rotated among each other so that each one acts exactly like a point of an integration rule, for all harmonics
up to a degree `L_m`. **Use these.** For Hartree–Fock of an atom with full or half-filled shells up to Ne, `L_m = 2` is all that is
needed. So already 12 points give the energy of the spherical harmonics:

| Neon, 32 radial functions | 12 points | 18 | 24 | 32 | 50 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| not aligned, error in mHa | 10.5 | 0.10 | 0.14 | −0.005 | 0.008 |
| aligned | 0.000 | | 0.000 | 0.000 | 0.000 |

B, C, O and F have a partly filled p shell. They need 24 points (`McLaren_24`). Then the unrestricted Hartree–Fock energies agree with the
limits in *Radial Gausslets* to 0.002 mHa.

**Sets for any number of points,** from the first paper. `shell_local_angular_profile(N)` makes N functions for N = 10 to 100 and some larger
N (`sphere_point_set_orders()`). Their points are spread as evenly as possible.

With `SpherePointSet(points)` you can use points of your own.

| In the papers | In the library |
| :--- | :--- |
| quadrature alignment | `coiflet_angular_profile` |
| `L_m`, the degree up to which the moments are exact | `l_flat` |
| `L_inj`, the harmonics that the functions contain exactly | `l_inject` |
| β, the narrowness of the Gaussians on the sphere | `beta` |
| the point set Ω₃₂ | `cubature_sphere_point_set("Ih_32")` |

`set = cubature_sphere_point_set(name)` holds the points in the rows of `set.point_set.coordinates`, their weights in `set.cubature_weights`, and the
default values of `L_m`, `L_inj` and β in `set.default_l_flat`, `set.default_l_inject` and `set.default_beta`.

## An atom in an electric field

`build_atomic_injected_angular_cartesian_moments(atom)` gives the matrices of x, y, z, x², y², z² and r² as `X`, `Y`, `Z`, `X2`, `Y2`, `Z2` and
`R2`. So an atom in an electric field, with both electrons exact, is as short as the molecule of the first page:

```julia
z = build_atomic_injected_angular_cartesian_moments(atom).Z
F = 0.005
field(F) = two_electrons(h + F * z, V, hartree_fock(h + F * z, V)).energy
println("Polarizability: ", -(field(F) + field(-F) - 2 * exact.energy) / F^2, " bohr³")
```

This gives 1.384 bohr³, and the exact value is 1.383.

- The function with the radial part a and the angular part α is `χ_a(r)/r · φ_α(Ω)`. Its number in h and V is `atom.shell_ranges[a][α]`.
- `evaluate_angular_basis(sphere, directions)` gives the values of the angular functions in any directions, `angular_moments(sphere, l)`
  their integrals with the harmonics, and `real_spherical_harmonic(l, m, directions)` the harmonics themselves.
- `atomic_contact_integrals(radial, shells; radial_grid, angular_quadrature)` gives the integrals over products of densities, `∫ φ_i² φ_j²`.
  They say how likely two electrons are at the same place.

## For other programs

`build_atomic_injected_angular_hfdmrg_payload(atom; nup = 1, ndn = 1)` returns h, V and starting orbitals in the form that
[HFDMRG.jl](https://github.com/srwhite59/HFDMRG.jl) takes. V is complete for all angular momenta that the functions contain. To go from
N points to more with the state you have, `adjacent_shell_local_angular_profile_overlap(first, second)` gives the overlaps between the
functions of the two sets.
