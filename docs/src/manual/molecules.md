# Molecules and chains

This page says what the settings of a molecular basis mean, and how to treat unlike nuclei and chains of atoms. The hydrogen molecule from
beginning to end, with errors for many settings, is on the page [First steps](../first_steps.md).

Today the nuclei must lie on a line, the z axis:

| System | Call |
| :--- | :--- |
| one atom, or two equal atoms | [`cartesian_residual_gto_mwg_system`](@ref) with Gaussians, [`cartesian_base_hamiltonian`](@ref) without |
| any nuclei on a line | [`cartesian_collinear_working_basis`](@ref) for the basis, then [`cartesian_residual_gto_mwg_system`](@ref) or [`cartesian_collinear_operators`](@ref) |
| long chains of hydrogen atoms, one function per plane | [`sliced_hydrogen_chain`](@ref) |

## How the basis is made

1. **A lattice.** Rows of gausslets along x, y and z are stretched so that the functions are close together near the nuclei and far
   apart elsewhere. Their products φ(x)φ(y)φ(z) form a lattice in space.
2. **Shells.** A lattice has far too many functions in the outer regions. So only a small cube around each nucleus is kept as it is. The
   space around it is divided into shells, one around the other, and in each shell the many lattice functions are combined into a few.
   Each edge of a shell keeps q functions. The new functions are orthogonal and localized again.
3. **Gaussians.** The density has a sharp peak at a nucleus, and the lattice does not resolve it completely. A few Gaussians from an
   ordinary basis set are added. From each one the part that the gausslets already describe is taken away, and what remains is called a
   residual Gaussian.
4. **The repulsion V.** Between two gausslets it is the integral over both functions, divided by their integrals. A residual Gaussian
   takes part in V as a simple Gaussian. The squares of the two have the same center and the same widths.

Step 2 is the method of *Projected q-Shells for Nested Gausslet Bases* ([arXiv](https://arxiv.org/abs/2608.28005)). Step 3 goes back to
*Hybrid gausslet/Gaussian basis sets* ([paper](https://doi.org/10.1063/5.0068887)). The page
[How a Cartesian basis is built](../algorithms/cartesian_ida_overview.md) has the details.

In the names of the functions `gto` means Gaussian orbitals, `mwg` the simple Gaussians of matched width that stand for them in V, and `ida`
the integral diagonal approximation, which is the name of this V.

## The settings

```julia
using GaussletBases, LinearAlgebra

nuclei = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
            atom_locations = [(0.0, 0.0, -0.7), (0.0, 0.0, 0.7)], nup = 1, ndn = 1)
basis = (; q = 4, core_spacing = 0.3, xmax_parallel = 6.7, xmax_transverse = 6.0)
gaussians = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1)
molecule = cartesian_residual_gto_mwg_system(nuclei; basis, supplement = gaussians)
```

A single atom sits at (0, 0, 0). For an atom, `radius` takes the place of the two lengths `xmax_parallel` and `xmax_transverse`.

| Setting | Meaning | Advice |
| :--- | :--- | :--- |
| `q` | functions along each edge of a shell, and across the cube at a nucleus (one more for even q) | 4 or 5 to start with. Then compare with q + 1. |
| `core_spacing` | distance between neighbors at a nucleus, in bohr | 1.2/(Z(q − 1)) for odd q, 1.2/(Zq) for even q |
| `xmax_parallel` | from the middle of the molecule to the end of the lattice, along the axis | half the bond length plus 6 to 10 bohr |
| `xmax_transverse`, `radius` | the same across the axis, or for an atom | 6 to 10 bohr |
| `tail_spacing` | limit of the distance between neighbors very far out, 10 bohr if not given | leave it. The papers use 2.8. For H₂ at q = 5 that takes 30 percent more functions and lowers the exact error from 0.65 to 0.51 mHa. |
| `nesting` | the kind of shells: `:pqs` (not given), or `:wl` for White–Lindsey shells | leave it |

For the Gaussians, `basis_by_center` names a basis set for each nucleus, and `lmax` is the largest angular momentum that is taken from
it. With `lmax = 1` these are the s and p functions. s and p are enough for the peak at a nucleus. d functions lower the correlation
error a little more. `uncontracted = true` takes every Gaussian of the set as a function of its own. `basisfile` names a file with sets
of your own, in the form that [`legacy_atomic_gaussian_supplement`](@ref) shows. The library has these sets, among others:

| Atom | Sets |
| :--- | :--- |
| H | cc-pVDZ, cc-pVTZ, cc-pVQZ, cc-pV5Z, cc-pV6Z, cc-pV8Z, aug-cc-pVDZ, aug-cc-pVTZ, d-aug-cc-pVDZ, STO-3G, STO-6G |
| He | cc-pVDZ, cc-pVTZ, cc-pVQZ, cc-pV5Z, cc-pV6Z, STO-3G |
| Li | cc-pVDZ, cc-pVTZ, cc-pV5Z |
| Be | cc-pVDZ, cc-pVTZ, cc-pVQZ, cc-pV5Z, cc-pV6Z, 3-21G |
| B, F | cc-pVDZ, cc-pV5Z |
| C, N, O, Ne | cc-pVDZ, cc-pV5Z, cc-pV6Z |
| Cr | cc-pV5Z |

**White–Lindsey shells** are the older kind ([paper](https://doi.org/10.1063/5.0180092)). There each face, edge and corner of a shell is
contracted by itself. For the same number of functions take q smaller by 2, or name the size `ns` for both: `ns = 5` is q = 5 for
projected q-shells and q = 3 for White–Lindsey shells. For H₂ with 927 functions the Hartree–Fock error is 1.4 mHa with projected
q-shells and 2.3 with White–Lindsey shells.

## What you get

`molecule.hamiltonian` is a [`CartesianIDAHamiltonian`](@ref):

| Field or function | Content |
| :--- | :--- |
| `kinetic` | kinetic energy |
| `nuclear_attraction_unit_by_center` | for each nucleus the matrix of −1/r, without its charge |
| `electron_electron_ida` | V, [already divided by the integrals](@ref "Is V divided by the integrals?") |
| `one_body_hamiltonian(ham)` | kinetic energy plus the attraction to all nuclei |
| `nuclear_repulsion(ham)` | repulsion between the nuclei |

The nuclei are separate, so that one atom can be computed in the basis of the whole molecule. This is the counterpoise correction of
quantum chemistry: `one_body_hamiltonian(ham; center_weights = [1, 0])` keeps the first nucleus and removes the second.

`write_cartesian_ida_hamiltonian(path, ham)` saves all of this, and `read_cartesian_ida_hamiltonian(path)` reads it again.

What you can ask about the functions themselves is in the table under [Something of your own](@ref).

## Unlike nuclei: lithium hydride

For unlike nuclei there is no single call yet. You choose the settings of the lattice yourself, place the Gaussians on the nuclei, and
then call the same function as above. `spacing` is the usual one for the larger charge, and the box ends 10 bohr beyond the nuclei.
`tail_spacing` is the limit of the distance between neighbors very far out. At the end of this box they are 3 to 4 bohr apart. The
description of [`cartesian_collinear_working_basis`](@ref) explains the other settings:

```julia
z, Z = [-1.5075, 1.5075], [3.0, 1.0]              # Li and H, 3.015 bohr apart
q = 3
spacing = 1.2 / (maximum(Z) * (q - 1))            # for even q: 1.2 / (maximum(Z) * q)
expansion = coulomb_gaussian_expansion()          # 1/r as a sum of Gaussians

working = cartesian_collinear_working_basis(z, Z; expansion,
    core_spacing = spacing, transverse_spacing = spacing,
    padding_parallel = 10.0, padding_transverse = 10.0,
    core_side = isodd(q) ? q : q + 1, angular_reference_count = q, outer_face_count = q,
    tail_spacing = 10.0, angular_resolution_scale = 1.4)
```

This function puts Gaussians from the library's sets on any number of nuclei on the z axis:

```julia
function gaussians_at(sets, z; lmax = 1)
    moved = CartesianGaussianShellOrbitalRepresentation3D[]
    for ((atom, set), a) in zip(sets, z)
        gaussians = legacy_atomic_gaussian_supplement(atom, set; lmax)
        for f in basis_representation(gaussians).orbitals
            push!(moved, CartesianGaussianShellOrbitalRepresentation3D("$atom $a $(f.label)",
                f.angular_powers, (0.0, 0.0, a), f.exponents, f.coefficients,
                f.primitive_normalization))
        end
    end
    return CartesianGaussianShellSupplementRepresentation3D(:nuclei_on_a_line, moved, (;))
end
supplement = gaussians_at([("Li", "cc-pVTZ"), ("H", "cc-pVTZ")], z)
```

With more than one orbital for each spin, Hartree–Fock also has exchange. The density matrix of each spin replaces the orbital of the page
[First steps](../first_steps.md):

```julia
function hartree_fock(h, V, up, down)             # electrons with spin up and down
    occupy(F, k) = k == 0 ? zero(F) : (C = eigen(Symmetric(F), 1:k).vectors; C * C')
    A, B, before = occupy(h, up), occupy(h, down), Inf
    for step in 1:500
        n = diag(A) + diag(B)
        J = Diagonal(V * n)
        energy = dot(h, A + B) + (dot(n, V, n) - dot(A, V .* A) - dot(B, V .* B)) / 2
        abs(energy - before) < 1e-9 && return energy
        before = energy
        A = (A + occupy(h + J - V .* A, up)) / 2  # half of the old matrix keeps it steady
        B = (B + occupy(h + J - V .* B, down)) / 2
    end
    error("Hartree-Fock did not converge")
end
```

Now the molecule, and each atom in the basis of the molecule. A charge of almost zero removes a nucleus and keeps its functions:

```julia
function energy(Z, up, down)
    m = cartesian_residual_gto_mwg_system(working, z, Z; supplement, expansion).hamiltonian
    return hartree_fock(m.one_body, m.electron_electron_ida, up, down) + m.nuclear_repulsion
end
hydride = energy([3.0, 1.0], 2, 2)
lithium = energy([3.0, 1e-12], 2, 1)
hydrogen = energy([1e-12, 1.0], 1, 0)
println("LiH ", hydride, " Ha, binding energy ", lithium + hydrogen - hydride, " Ha")
```

This gives −8.01678 Ha and 0.05760 Ha. The exact Hartree–Fock values are −7.98735 Ha and 0.05460 Ha. These are the errors in mHa for
other q:

| q | Spacing | Functions | LiH without Gaussians | LiH | Li | H | Binding energy |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 3 | 0.2 | 643 | 211.7 | −29.4 | −26.6 | 0.2 | 3.0 |
| 4 | 0.1 | 1,404 | 118.0 | −7.1 | −4.4 | 0.1 | 2.7 |
| 5 | 0.1 | 1,805 | 32.9 | −2.2 | 0.6 | 0.1 | 2.8 |

**With Gaussians the energies are too low.** V is an approximation, so an energy can lie below the exact one. A large part of the error
is the same in the molecule and in its atoms and cancels in their difference. About 3 mHa of the binding energy remain at all three q.
More functions far from the nuclei help a little: with `tail_spacing = 2.8` and q = 5, 2,153 functions give an error of −1.1 mHa for
LiH.

The spacing at the hydrogen nucleus is here as fine as at lithium. This takes more functions than hydrogen needs.

## Chains of atoms

For hydrogen atoms on a line q alone is enough. It sets the spacing, the box reaches 10 bohr beyond the outermost atoms, and `tail_spacing`
is 2.8:

```julia
z, Z = [-2.7, -0.9, 0.9, 2.7], ones(4)
working = cartesian_collinear_working_basis(z, Z; q = 4, expansion)
supplement = gaussians_at(fill(("H", "cc-pVTZ"), 4), z)
chain = cartesian_residual_gto_mwg_system(working, z, Z; supplement, expansion).hamiltonian
h, V = chain.one_body, chain.electron_electron_ida
println(size(h, 1), " functions, ",
        hartree_fock(h, V, 2, 2) + chain.nuclear_repulsion, " Ha")
```

This gives 1,205 functions and −2.18305 Ha. `cartesian_collinear_operators(working, z, Z; expansion)` leaves the Gaussians out. These
are the errors of the Hartree–Fock energy in mHa, compared with large Gaussian basis sets (−2.17993 Ha for four atoms, −5.39746 Ha for
ten):

| Atoms, 1.8 bohr apart | q | Functions | Error | Functions with cc-pVTZ | Error |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 4 | 4 | 1,169 | 23.2 | 1,205 | −3.1 |
| 4 | 5 | 1,585 | 3.1 | 1,621 | 0.6 |
| 4 | 6 | 3,463 | 1.0 | | |
| 10 | 5 | 3,191 | 8.3 | 3,281 | 1.3 |

For chains of hundreds of atoms there is `sliced_hydrogen_chain`, with one function for each plane across the chain. Its functions are
gausslets along the chain times one function across it, taken from the STO-6G orbitals of the atoms. *Hartree-Fock Density-Matrix
Renormalization Group for Very Long Chains* ([arXiv](https://arxiv.org/abs/2609.16587)) uses it:

```julia
long = sliced_hydrogen_chain(100; R = 3.6, spacing = 0.2, left_padding = 2.0,
                             transverse_mode = :periodic_template)
H, V = sliced_h1(long), sliced_vee(long)
println(size(H, 1), " functions")
```

This gives 1,803 functions for 100 atoms. With `:periodic_template` all atoms have the functions of an atom deep inside a long chain. V
times a vector then takes 0.05 seconds instead of a minute. H and V are not stored as full matrices. `H[i, j]`, `mul!` and
`sliced_row!(row, V, i)` compute what is asked for, and `Matrix(H)` gives the matrix if it is small enough.

## Which methods can use h and V

Every method for a Hamiltonian with hopping `h_ij` and a repulsion `V_ij` between two electrons that sit in the functions i and j.
[One electron does not repel itself](../algorithms/ida_hamiltonian_and_counterpoise.md). Many programs for the density-matrix
renormalization group take it directly. [HFDMRG.jl](https://github.com/srwhite59/HFDMRG.jl) does Hartree–Fock for large bases:
`solve_hfdmrg(h, V, start)`, where `start` holds one starting orbital in each column. It returns the orbitals with spin up, those with spin
down, and the energy.

## Better energies from the same basis

- [Hartree screening](reference_density_hartree_screening.md) removes a large part of the error that V makes for the core electrons of
  heavier atoms.
- [Orbitals from PySCF](external_cartesian_gto_transfer.md) can be read into the basis, as a start for another method.
