# Molecules and chains

This page says what the settings of a molecular basis mean, and treats lithium hydride and chains of atoms. The hydrogen molecule from
beginning to end, with errors for many settings, is on the page [First steps](../first_steps.md).

Today the nuclei must lie on a line, the z axis:

| System | Call |
| :--- | :--- |
| one atom, or two atoms | [`cartesian_residual_gto_mwg_system`](@ref) with Gaussians, [`cartesian_base_hamiltonian`](@ref) without |
| any number of nuclei on a line | [`cartesian_collinear_working_basis`](@ref) for the basis, then [`cartesian_residual_gto_mwg_system`](@ref) or [`cartesian_collinear_operators`](@ref) |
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

`q` is the only setting that you must choose:

```julia
using GaussletBases, LinearAlgebra

nuclei = (; atom_symbols = ["Li", "H"], nuclear_charges = [3.0, 1.0],
            atom_locations = [(0.0, 0.0, 0.0), (0.0, 0.0, 3.015)], nup = 2, ndn = 2)
gaussians = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1)
molecule = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 3), supplement = gaussians)
```

A single atom sits at (0, 0, 0). These are the settings of the gausslets. All lengths are in bohr:

| Setting | Meaning | If not given | Advice |
| :--- | :--- | :--- | :--- |
| `q` | functions along each edge of a shell, and across the cube at a nucleus (one more for even q) | | 5 to start with, then compare with q + 1. Smaller q is for hydrogen, or for use with [a matched Hartree–Fock state](pair_correction.md): at q = 3 and 4 the Hartree–Fock error is already 3 to 4 mHa in He and 13 to 15 mHa in Be, see [Atoms with p electrons](@ref). |
| `core_spacing` | distance between neighbors at a nucleus: a number, or a list with one for each nucleus | 1.2/(Z(q − 1)) for odd q, 1.2/(Zq) for even q | leave it. White–Lindsey shells take `ns` in place of q |
| `padding` | how far the lattice reaches beyond the nuclei | 10 | 6 is enough for small atoms. Take more for negative ions and excited states. |
| `keep_within` | gausslets farther than this from all nuclei are left out | all are kept | only to save functions in a large box |
| `tail_spacing` | limit of the distance between neighbors very far out | 10 | leave it. The papers use 2.8. For H₂ at q = 5 that takes 30 percent more functions and lowers the exact error from 0.65 to 0.51 mHa. |
| `angular_resolution_scale` | for two atoms: how far apart the functions stand along a long shell around both, compared with those around one atom | 1.4 | 1.0 for molecules with p electrons, and for H₂ at q = 3 away from 1.4 bohr |
| `nesting` | the kind of shells: `:pqs`, or `:wl` for White–Lindsey shells | `:pqs` | leave it |

Across the bond the lattice has one spacing for all nuclei, the smallest. So a shell around a light atom beside a heavy one can be long and thin. If it is
more than three times as long along the bond as across it, it can get more functions along the bond.

In some molecules flat layers of the lattice are left over at the sides of the last shell, for example in LiH, BeH, BH and FH, but not in H₂, N₂ or LiF near their usual distances, with the standard
settings and q = 3 to 5. These layers are divided in another way along x than along y. So two pi orbitals that should have the same energy differ a little there. In LiH at 3.015 bohr the lowest two for
one electron alone (`h`) differ by 0.04 mHa at q = 3 and by less than 0.0001 mHa at q = 5. The lowest empty ones of Hartree–Fock reach to the edge of the box and differ by 0.2 and 0.1 mHa.

For the Gaussians, `basis_by_center` names a basis set for each nucleus, and `lmax` is the largest angular momentum that is taken from
it. With `lmax = 1` these are the s and p functions. s and p are enough for the peak at a nucleus. d functions lower the correlation
error a little more. `uncontracted = true` takes every Gaussian of the set as a function of its own. `basisfile` names a file with sets
of your own, in the form that [`legacy_atomic_gaussian_supplement`](@ref) shows. With large q and a large set the gausslets may already
describe a combination of the Gaussians. Then the call stops and says what to write for `leave_out`. The library has these sets, among others:

| Atom | Sets |
| :--- | :--- |
| H | cc-pVDZ, cc-pVTZ, cc-pVQZ, cc-pV5Z, cc-pV6Z, cc-pV8Z, aug-cc-pVDZ, aug-cc-pVTZ, d-aug-cc-pVDZ, STO-3G, STO-6G |
| He | cc-pVDZ, cc-pVTZ, cc-pVQZ, cc-pV5Z, cc-pV6Z, STO-3G |
| Li | cc-pVDZ, cc-pVTZ, cc-pV5Z |
| Be | cc-pVDZ, cc-pVTZ, cc-pVQZ, cc-pV5Z, cc-pV6Z, 3-21G |
| B, F | cc-pVDZ, cc-pV5Z |
| C, N, O, Ne | cc-pVDZ, cc-pV5Z, cc-pV6Z |
| Cr | cc-pV5Z |

Of some sets there are two versions. Here cc-pVDZ for Li is the older one, cc-pVTZ and cc-pV5Z for Li are those of today's
[Basis Set Exchange](https://www.basissetexchange.org). PySCF has the older ones of all three, and its sets for Be differ slightly too. The difference lies mostly
in the d and higher functions and the contraction, for cc-pV5Z of Li also in the p functions. It matters only if you compare total energies in the same set, or bring orbitals in from another program. With all functions of the set
(`lmax = 3`) and q = 3 cc-pVTZ orbitals of LiH then lose 4e-6 of the four electrons. Without the d and f functions they lose ten times as much, whatever the version.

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

## Lithium hydride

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
        abs(energy - before) < 1e-9 && return (; energy, density = n)
        before = energy
        A = (A + occupy(h + J - V .* A, up)) / 2  # half of the old matrix keeps it steady
        B = (B + occupy(h + J - V .* B, down)) / 2
    end
    error("Hartree-Fock did not converge")
end
```

Now the molecule, and each atom in the basis of the molecule:

```julia
ham = molecule.hamiltonian
V = ham.electron_electron_ida
result = hartree_fock(one_body_hamiltonian(ham), V, 2, 2)
hydride = result.energy + nuclear_repulsion(ham)
lithium = hartree_fock(one_body_hamiltonian(ham; center_weights = [1, 0]), V, 2, 1).energy
hydrogen = hartree_fock(one_body_hamiltonian(ham; center_weights = [0, 1]), V, 1, 0).energy
println("LiH ", hydride, " Ha, binding energy ", lithium + hydrogen - hydride, " Ha")
```

This gives −7.98535 Ha and 0.04928 Ha. The exact Hartree–Fock values are −7.98735 Ha and 0.05460 Ha. These are the errors in mHa for
other q:

| q | Functions without Gaussians | Error for LiH | Functions with Gaussians | LiH | Li | H | Binding energy |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 3 | 441 | 124.7 | 463 | 2.0 | −3.5 | 0.2 | −5.3 |
| 4 | 962 | 132.0 | 984 | −9.9 | −9.1 | 0.1 | 1.0 |
| 5 | 1,499 | 11.6 | 1,521 | 0.3 | 0.0 | 0.1 | −0.2 |

**With Gaussians the energies can be too low.** V is an approximation, so an energy can lie below the exact one. A part of the error is the
same in the molecule and in its atoms and cancels in their difference.

This loop settles for closed shells. For an atom with a partly filled p shell, such as boron, it may go in circles. For a single atom
[`uhf_scf`](@ref) finds the ground state, see [Atoms](atoms.md).

## Atoms with p electrons

At q = 3 and 4 the gausslets miss a part of the p orbitals of a heavier atom, and the added Gaussians take it. There the simple Gaussian that
stands for the function makes the repulsion too weak, and the energy falls far below the exact one. The number of electrons in the added
Gaussians shows it:

```julia
n = result.density
println(sum(n) - sum(n[gausslet_range(molecule)]), " electrons in the added Gaussians")
```

For LiH at q = 3 it is 0.0148 of four electrons. These are errors of the Hartree–Fock energy in mHa, with the s and p functions of cc-pV5Z
(cc-pVTZ for H), and behind each one the electrons in the added Gaussians:

| System | q = 3 | q = 4 | q = 5 |
| :--- | :--- | :--- | :--- |
| Be | 14.5 (0.007) | −12.8 (0.011) | 0.4 (0.0001) |
| FH, 1.733 bohr | −402 (0.194) | −150 (0.048) | −11.0 (0.006) |
| C₂, 2.348 bohr | −88 (0.081) | −94 (0.046) | −3.4 (0.004) |
| N₂, 2.074 bohr | −773 (0.433) | −225 (0.075) | −4.7 (0.006) |
| CO, 2.132 bohr | −485 (0.280) | −172 (0.061) | −9.8 (0.008) |
| Ne | −363 (0.224) | −170 (0.044) | −4.7 (0.003) |

So take q = 5 or more as soon as p orbitals are occupied, unless you
[match the Hartree–Fock state](pair_correction.md), which takes this error away. In a molecule a part of what is left at
q = 5 comes from the long shells around both atoms, where the functions stand too far apart along the bond. The setting
`angular_resolution_scale = 1.0`, in place of 1.4, puts them closer. The error is then −1.4 mHa for N₂, with 2,223 functions instead of
1,853, and −3.1 mHa for CO, with 2,221 instead of 1,869. C₂ gains nothing. q = 6 costs more and does less for N₂: −5.9 mHa with 3,604
functions.

For two unlike atoms the outermost layers of functions, 12 bohr from the bond in LiH, are not the same along x and along y. So two π levels that must be equal
can differ a little: the lowest pair of one electron in LiH by 0.04 mHa at q = 3, and by less than 0.002 mHa at q = 5.

## Energies at several distances

When the distance of two atoms changes, so does the arrangement of the gausslets, and often their number, and with them the error that V makes. So a Hartree–Fock energy from h and V alone can jump
from one distance to the next. In H₂ at q = 3 its error goes from −1.1 to −6.8 mHa between 1.86 and 1.88 bohr. The gausslets alone fit the molecule worse in the new arrangement. The added
Gaussians make up for that in h: for a single electron, in H₂⁺, the error changes by only 0.004 mHa. But in H₂ they then hold 0.013 electrons in place of 0.004, and V is less exact for them than for
gausslets.

These are the errors in mHa of the restricted Hartree–Fock energy, with the s and p functions of cc-pVTZ on the nuclei (`lmax = 1`) and in comparison with PySCF (cc-pV5Z):

| H₂, distance in bohr | 1.4 | 1.6 | 1.8 | 1.9 | 2.0 | 2.2 | 2.4 | 3.0 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| q = 3 | −0.7 | −1.3 | −1.1 | −6.6 | −5.3 | −3.3 | −1.9 | 0.2 |
| q = 3, `angular_resolution_scale = 1.0` | −0.7 | −0.6 | −0.5 | 0.3 | 0.2 | 0.0 | −0.1 | 0.0 |
| q = 4 | −0.2 | −0.6 | −0.1 | −0.2 | −0.4 | −0.1 | −0.2 | −0.4 |

| LiH, distance in bohr | 2.4 | 2.7 | 3.0 | 3.2 | 3.6 | 4.0 | 4.5 | 5.0 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| q = 3 | −22.9 | −4.1 | 1.8 | 1.9 | 1.5 | −2.3 | −18.4 | −11.9 |
| q = 4 | −9.3 | −10.2 | −10.0 | −9.0 | −6.4 | −8.1 | −9.8 | −9.6 |
| q = 5 | −1.2 | −0.3 | 0.3 | 0.4 | −0.7 | −0.4 | 0.1 | 0.4 |

So for a curve of Hartree–Fock energies take q = 5. If you go on to the correlation energy, a smaller q can do: [match the Hartree–Fock state](@ref "Start from the right Hartree–Fock state") at
every distance. With the h, V and constant of the matching, Hartree–Fock gives the reference energy, and what is left is the error of the correlation energy. It changes with the distance too, as
[LiH along the bond](@ref) shows. Take the same Gaussians at every distance. If the call stops at one distance and names a function for `leave_out`, use this `leave_out` at all of them. With
`below_cutoff = :drop` it does not stop, but the energy can jump. And remember that restricted Hartree–Fock describes a bond badly when it is pulled far apart.

## Three and more nuclei on a line

[`cartesian_collinear_working_basis`](@ref) makes the basis, and [`cartesian_residual_gto_mwg_system`](@ref) then takes it in place of the
system. Here you place the Gaussians on the nuclei yourself, with this function:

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
```

Again q alone is enough. The spacing at each nucleus is the usual one, the box reaches 10 bohr beyond the outermost nuclei, and
`tail_spacing` is 2.8. This is a row of four hydrogen atoms:

```julia
z, Z = [-2.7, -0.9, 0.9, 2.7], ones(4)
expansion = coulomb_gaussian_expansion()          # 1/r as a sum of Gaussians
working = cartesian_collinear_working_basis(z, Z; q = 4, expansion)
supplement = gaussians_at(fill(("H", "cc-pVTZ"), 4), z)
row = cartesian_residual_gto_mwg_system(working, z, Z; supplement, expansion).hamiltonian
h, V = row.one_body, row.electron_electron_ida
println(size(h, 1), " functions, ",
        hartree_fock(h, V, 2, 2).energy + row.nuclear_repulsion, " Ha")
```

This gives 1,205 functions and −2.18305 Ha. `cartesian_collinear_operators(working, z, Z; expansion)` leaves the Gaussians out. The calls
for rows print how long each step takes, and `set_timing_live!(false)` turns this off. These are the errors of the Hartree–Fock energy in
mHa, compared with large Gaussian basis sets (−2.17993 Ha for four atoms, −5.39746 Ha for ten):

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

## Orbitals from another basis

[`transfer_orbitals`](@ref) carries orbitals from one basis to another. The two may differ in q, in the kind of shells, in the places of the
nuclei and in the Gaussians. So a small basis can give the start for a large one, or one distance for the next. This is LiH, with `nuclei` and
`gaussians` from the top of the page:

```julia
small = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 3), supplement = gaussians)
large = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 4), supplement = gaussians)
orbitals = eigvecs(Symmetric(one_body_hamiltonian(small.hamiltonian)))[:, 1:2]
result = transfer_orbitals(orbitals, small, large)
start = result.coefficients                    # the orbitals in the large basis, orthonormal
println(result.diagnostics.kept_norm)          # how much of them the large basis holds: 1 is everything
```

This prints 0.9997. `cross_overlap(large, small)` is the matrix of the overlaps between the two bases.

## Which methods can use h and V

Every method for a Hamiltonian with hopping `h_ij` and a repulsion `V_ij` between two electrons that sit in the functions i and j.
[One electron does not repel itself](../algorithms/ida_hamiltonian_and_counterpoise.md). Many programs for the density-matrix
renormalization group take it directly. [HFDMRG.jl](https://github.com/srwhite59/HFDMRG.jl) does Hartree–Fock for large bases:
`solve_hfdmrg(h, V, start)`, where `start` holds one starting orbital in each column. It returns the orbitals with spin up, those with spin
down, and the energy.

## Better energies from the same basis

- [Hartree screening](reference_density_hartree_screening.md) removes a large part of the error that V makes for the core electrons of
  heavier atoms.
- [The pair correction](pair_correction.md) removes most of the error that a coarse basis makes in the correlation energy.
- [Orbitals from PySCF](external_cartesian_gto_transfer.md) can be read into the basis, as a start for another method.
