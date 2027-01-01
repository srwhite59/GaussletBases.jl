# The pair correction

Two electrons avoid each other. Where they meet, their wave function has a sharp dent, the cusp. Within one gausslet they cannot avoid each other, so in a
coarse basis the energy of each pair of electrons comes out too high. The error falls slowly as the gausslets get closer.
The correction on this page is that of S. R. White, *On-site pair corrections for atoms and molecules in gausslet bases*, [arXiv:2612.47018](https://arxiv.org/abs/2612.47018) (2026).

The on-site pair correction lowers `V_ii`, the repulsion of two electrons on the same gausslet, by the small amount that makes up for this. The other
`V_ij` stay as they are. So every program that takes h and V can use it.

## The formulas

    V_ii → V_ii + λ_i b_i,        b_i = −κ / (w_i² V_ii³),        κ = 32 (√2 − 1) / (3π) ≈ 1.406

`w_i` is the integral of gausslet i. The shape `b_i` is a largely empirical rule for what the cusp costs on gausslets of different shapes and sizes.
It needs no fit ([`onsite_shift`](@ref)). Only the strengths λ are fitted: one for each group of electrons, such as a core or a bond. On a gausslet that several
groups share, `λ_i` is the average of their strengths, weighted by the electrons that each group has there ([`group_fractions`](@ref)). The functions that
were added from Gaussians get no correction.

## Pair energies fix the strengths

The energy of a pair is what two electrons gain when they may move freely, while all others stay in their Hartree–Fock orbitals. For two electrons
the answer can be computed to all digits, in this basis and in a much larger one. The strengths are chosen so that the pairs of opposite spin within each
group get the energy that they have in the larger basis.

In a pair energy the correction acts only between the two electrons of the pair. In the final calculation of the whole molecule it acts between all electrons with opposite spins. It lowers the energy even if they stay in their Hartree–Fock orbitals. This is a part of the missing
pair energy too, so the Hartree–Fock energy itself is counted with the original V.

## An example: H₂

H₂ has a single pair, and its energy is known: −40.846 mHa at 1.4 bohr. That fixes the strength for q = 4:

```julia
using GaussletBases, LinearAlgebra
set_timing_live!(false)

function hydrogen_molecule(R; q = 4)
    nuclei = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
              atom_locations = [(0.0, 0.0, -R/2), (0.0, 0.0, R/2)], nup = 1, ndn = 1)
    system = cartesian_residual_gto_mwg_system(nuclei; basis = (; q),
        supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1))
    h, V = one_body_hamiltonian(system.hamiltonian), system.hamiltonian.electron_electron_ida
    return (; h, V, weights = integral_weights(system), gausslets = gausslet_range(system))
end

function lowest_orbital(h, V)
    c = eigen(Symmetric(h), 1:1).vectors
    for _ in 1:80
        c = eigen(Symmetric(h + Diagonal(vec(V * c .^ 2))), 1:1).vectors
    end
    return c                                  # one column: the occupied orbital
end

m = hydrogen_molecule(1.4)
c = lowest_orbital(m.h, m.V)
fit = fit_onsite_pair_correction(m.h, m.V, c, c, m.weights; gausslets = m.gausslets,
    groups = [(up = [1], down = [1])], references = [-0.040846])
println(round(only(fit.lambdas); digits = 3))
```

It prints 3.544. With this strength the pair energy at another distance is much better too:

```julia
m = hydrogen_molecule(2.0)
c = lowest_orbital(m.h, m.V)
shifts = only(fit.lambdas) .* onsite_shift(m.V, m.weights; gausslets = m.gausslets)
corrected = onsite_pair_correction(m.V, shifts).interaction

for V in (m.V, corrected)
    pair = only(pair_energies(m.h, m.V, c, c; corrected = V).opposite)
    println(round(1000 * pair; digits = 2), " mHa")
end
```

This prints −45.74 and −46.30 mHa. The exact value is −46.51, and at 1.0 bohr it is −39.40. These are the errors of the pair energy in mHa, with the strength of each q taken from
1.4 bohr:

| q | Strength | 1.0 bohr | corrected | 2.0 bohr | corrected |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 3 | 0.975 | 0.68 | −0.21 | 1.44 | 1.00 |
| 4 | 3.544 | 0.60 | −0.17 | 0.77 | 0.21 |
| 5 | 1.981 | 0.21 | −0.12 | 0.19 | 0.00 |

## Start from the right Hartree–Fock state

The pairs are counted on top of a Hartree–Fock state. In a coarse basis h and V give a wrong one: at q = 3 the energy of LiH is off by some millihartree.
[`match_hartree_fock`](@ref) repairs h, so that the orbitals of an accurate calculation with Gaussians are also the solution here, with the same energy. In an open
shell only the energy is exact, and the orbitals differ a little. It takes two steps. The repulsion of the neutral atoms, whose densities are known, comes from their Gaussians ([Hartree screening](@ref)). For what is left, h gets a small matrix X,
and the energy a constant.

The accurate calculation comes from PySCF, and so do the atoms. An atom sits at the origin, with the Gaussian set that you add to the gausslets, and its density must be a sphere.
The programs on this page need the Python packages `pyscf`, `h5py` and `basis-set-exchange`; the last one supplies large sets such as cc-pV6Z.
Write in place of SCRIPT the path of `bin/export_pyscf_cartesian_gto.py`, as the page [Orbitals from PySCF](@ref) says:

```python
import subprocess, sys
from pyscf import gto, scf

def save(name, method, occupied=None, **molecule):
    field = method(gto.M(**({"unit": "Bohr", "basis": "cc-pvtz"} | molecule)))
    if occupied:
        field.irrep_nelec = occupied
    field.chkfile = name + ".chk"
    field.kernel()
    if not field.converged:
        sys.exit(name + " did not converge")
    subprocess.run([sys.executable, SCRIPT, "--checkpoint", name + ".chk", "--output", name + ".toml"], check=True)

save("lih", scf.RHF, atom="Li 0 0 -1.5075; H 0 0 1.5075")
save("li", scf.ROHF, atom="Li 0 0 0", spin=1)
save("h", scf.UHF, atom="H 0 0 0", spin=1)
```

```julia-repl
julia> nuclei = (; atom_symbols = ["Li", "H"], nuclear_charges = [3.0, 1.0],
                   atom_locations = [(0.0, 0.0, -1.5075), (0.0, 0.0, 1.5075)], nup = 2, ndn = 2);

julia> system = cartesian_residual_gto_mwg_system(nuclei; basis = (; q = 3),
                    supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1));

julia> molecule, lithium, hydrogen = read_external_cartesian_gto_packet.(["lih.toml", "li.toml", "h.toml"]);

julia> matched = match_hartree_fock(system, molecule; atoms = [lithium, hydrogen])
MatchedHamiltonian(463 functions, 2 + 2 electrons, Hartree-Fock energy -7.986634146723986 Ha)
```

`matched.one_body` and `matched.interaction` are the h and V to go on with, `matched.up` and `matched.down` the occupied orbitals, and `matched.constant` belongs to
every energy. A larger Gaussian set for the molecule gives a better reference. The paper takes the uncontracted cc-pV5Z and cc-pV6Z sets with one more
diffuse function of each kind.

If a neutral atom has a partly filled p shell, as carbon has, take the average over its directions, for example with `get_atm_nrhf` from
`pyscf.scf.atom_hf`. For the others take a restricted calculation, as above. The choice matters a little: with half a 2s electron of each spin instead of a whole one in
lithium, the bond pair of LiH at q = 3 changes by 0.05 mHa after the correction.

## Several groups

Localize the occupied orbitals first, with the core apart from the rest ([`localize_orbitals`](@ref)), and give each group its columns. For LiH with the Li core in the first column and
the bond in the second, for both spins:

    groups = [(up = [1], down = [1]), (up = [2], down = [2])]

`references` holds one number for each group. Two groups that symmetry makes equal, such as the cores of Be₂, get one strength: put them in a list of
their own and give the sum of their reference energies. For a molecule of two equal atoms with its center at zero,
`sites = symmetric_sites(centers(system); mirror = true)` makes the weights symmetric ([`symmetric_sites`](@ref)).

An electron without a partner of the other spin, such as the 2s electron of the lithium atom, gives no pair to fit. It takes the strength of another group:
`(up = [1], down = [1], others = (up = [2], down = Int[]))`.

In a triple bond the three localized orbitals can be turned together about the axis, but the lattice has x and y axes of its own. So their single pair energies can differ:
in N₂ at q = 3, without the correction, each is between −24.0 and −25.4 mHa, depending on the angle. Their sum is the same to 0.001 mHa at every angle.

Pairs of electrons in different groups, and pairs with parallel spins, are not fitted. What they still lack is one number, the same for every state that you compute
in this basis with the same h and corrected V:

    C = sum over all pairs of (reference − corrected energy)

[`missing_pair_energy`](@ref) computes it from two sets of [`pair_energies`](@ref). Add it to the total energy.

## An atom

For an atom up to neon the library makes everything itself. [`atomic_hartree_fock`](@ref) computes the Hartree–Fock state in a fine basis of radial functions and spherical
harmonics. [`atomic_gausslet_system`](@ref) makes h and V in a much smaller basis of radial and [angular gausslets](angular_gausslets.md), together with the
orbitals of that state. This is beryllium with 12 angular functions for each radial one:

```julia
beryllium = atomic_hartree_fock(4; nup = 2, ndn = 2)
atom = atomic_gausslet_system(beryllium; spheres = "Ih_12")
matched = match_hartree_fock(atom)                              # with the Hartree-Fock energy of the fine basis
println(length(atom.shells), " functions, Hartree-Fock ", round(matched.energy; digits = 6), " Ha")

h, V, up, down = matched.one_body, matched.interaction, matched.up, matched.down
exact = atomic_pair_energies("Be")                               # in a complete basis
mixed = only(pair.energy for pair in exact.pairs if pair.orbitals == ("1s", "2s") && pair.spins == :opposite)
fit = fit_onsite_pair_correction(h, V, up, down, integral_weights(atom);
    gausslets = gausslet_range(atom), sites = atom.shells,
    groups = [(up = [1], down = [1]), (up = [2], down = [2])], references = [exact.core, exact.valence])
println("strengths ", round.(fit.lambdas; digits = 3))

for V2 in (V, fit.correction.interaction)
    errors = pair_energies(h, V, up, down; corrected = V2).opposite - [exact.core mixed; mixed exact.valence]
    println("errors in mHa: ", round.(1000 .* (errors[1, 1], errors[1, 2], errors[2, 2]); digits = 3))
end
```

It has 194 functions. The Hartree–Fock energy is -14.573023 Ha, that of the fine basis, because the matching gives the small basis this energy. The strengths are 0.817 for the core and 0.635 for the valence electrons. Without the
correction the pairs 1s1s, 1s2s and 2s2s miss their values in a complete basis by 1.144, 0.046 and 0.239 mHa. With it they miss them by 0.000, 0.007 and 0.000 mHa. The pair 1s2s
was not fitted.

`sites = atom.shells` gives all functions of one shell the same strength. Without it each function has its own share of the core and of the valence electrons.

Leave out `spheres` for a larger basis, with 834 functions for beryllium and 12, 32 or 72 points on a shell.

**From B to Ne the reference energies belong to hybrids of the valence orbitals** ([`atomic_hybrids`](@ref)). Make them before the fit. In carbon the three valence orbitals of
spin up become hybrids. The only one of spin down stays as it is:

```julia-repl
julia> carbon = atomic_gausslet_system(atomic_hartree_fock(6; nup = 4, ndn = 2); spheres = "Ih_12");

julia> state = match_hartree_fock(carbon);

julia> hybrids = atomic_hybrids(Diagonal.(eachcol(centers(carbon))), state.up[:, 2:4]);

julia> exact = atomic_pair_energies("C");

julia> fit = fit_onsite_pair_correction(state.one_body, state.interaction, hcat(state.up[:, 1], hybrids), state.down, integral_weights(carbon);
           gausslets = gausslet_range(carbon), sites = carbon.shells, references = [exact.core, exact.valence],
           groups = [(up = [1], down = [1]), (up = [2, 3, 4], down = [2])]);
```

The strengths are 0.804 and 0.778. Without the hybrids the same call gives 0.609 and 3.772, and nothing warns.

## The atomic approximation

For a new molecule the pair energies are not known. Those of its atoms are. So each atom is computed alone in the basis of the molecule, and its strengths are fitted
there. A gausslet then gets the average of all strengths, weighted by the electrons of the neutral atoms. [`atomic_pair_correction`](@ref) does this in one call. For
the molecule `system` of the section on the starting state this needs two more PySCF calculations. A hydrogen atom has no pair, so its strength comes from the ion H⁻. Its electrons
reach far out. So use many s functions for it, down to very small exponents. The box of the gausslets should be large too, with `padding = 20` in `basis` when you make `system` and then `matched`.
Here the usual box is good enough, because it changes the strength of hydrogen by less than 1%. In FH at 1.5 bohr (q = 3) the strength would be 9% too large, and 31% with `angular_resolution_scale = 1.0`. Lithium needs full orbitals for each spin:

```python
save("li_uhf", scf.UHF, atom="Li 0 0 0", spin=1)
save("h_minus", scf.RHF, atom="H 0 0 0", charge=-1, basis={"H": [[0, [0.00012 * 1.75**k, 1.0]] for k in range(43)]})
```

```julia-repl
julia> packet(name) = read_external_cartesian_gto_packet(name * ".toml");

julia> li = (; neutral = packet("li"), reference = packet("li_uhf"), references = [atomic_pair_energies("Li").core],
              groups = [(up = [1], down = [1], others = (up = [2], down = Int[]))]);

julia> hydride = (; neutral = packet("h"), reference = packet("h_minus"), references = [atomic_pair_energies("H-").core],
                   groups = [(up = [1], down = [1])]);

julia> result = atomic_pair_correction(system, [li, hydride]);
```

`result.correction.interaction` is the corrected V. It belongs to `matched.one_body` and `matched.constant`. There is no C here, because that needs the pair energies of the molecule. [`atomic_pair_energies`](@ref) holds the energies of all pairs of electrons in the atoms from He to Ne.

From B to F the valence electrons fill a part of the 2p orbitals. The strengths then depend on their directions, and in B, C, O and F the 2p orbitals of `reference` must lie along x, y and z.
The neutral atom is a sphere. Its 2p electrons are spread over all three 2p orbitals, so name these in one more field, `shells = [[1], 2:5]`.
PySCF chooses other directions if it is not told. Then [`match_hartree_fock`](@ref) may not converge, or the hybrids are not those to which the pair energies belong. So give the symmetry and the electrons of each direction, spin up first, here
for oxygen:

```python
save("o_uhf", scf.UHF, atom="O 0 0 0", spin=2, symmetry="D2h",
     occupied={"B3u": (1, 0), "B2u": (1, 0), "B1u": (1, 1)})      # 2p along x, y and z
```

With the bases of the paper the errors of the pairs in LiH are as follows, in µHa. They agree with the table of the paper to about 1 µHa:

| q | | Core | Core–bond | Bond |
| :--- | :--- | :--- | :--- | :--- |
| 3 | without | 3,630 | 60 | 2,845 |
| 3 | from the atoms | −1 | −4 | 158 |
| 4 | without | 1,204 | 31 | 1,335 |
| 4 | from the atoms | 5 | 2 | 29 |
| 5 | without | 404 | 6 | 311 |
| 5 | from the atoms | −1 | −1 | 86 |

The bond is the weakest point, because neither atom has a pair like it. How well the approximation works depends on the molecule. In LiH the hydrogen is almost an ion H⁻.
In H₂ it is not, and the strength from H⁻ is too large there. The pair energy of H₂ at 1.4 bohr has these errors, in mHa:

| q | without | from H⁻ |
| :--- | :--- | :--- |
| 3 | 0.44 | −1.01 |
| 4 | 0.45 | −0.36 |
| 5 | 0.27 | −0.06 |

So compare two values of q before you trust it for a new molecule. These numbers come from the program `diatomic.py` of the next section, for example with `H H 1.4 --q 3 --only-pairs`, minus −40.846 mHa.

## Two programs

The folder [`examples/pair_correction`](https://github.com/srwhite59/GaussletBases.jl/tree/main/examples/pair_correction) has two programs that need PySCF.

`lih_references.py` and `lih.jl` compute the table above, with the strengths, the constant C, and a second fit to the pairs of LiH itself:

```bash
python examples/pair_correction/lih_references.py lih
julia --project examples/pair_correction/lih.jl lih 3 4 5
```

`diatomic.py` goes from the two atoms and their distance all the way to coupled cluster. It makes the Hartree–Fock calculations, calls Julia for h, V and the corrected V,
and solves for the correlation energy with PySCF:

```bash
python examples/pair_correction/diatomic.py Li H 3.015 --q 3 --pairs
```

For LiH in 498 functions it takes about two minutes. The energies are −8.06392 Ha without and −8.07034 Ha with the correction. The exact one is −8.07055 Ha (W.-C. Tung,
M. Pavanello and L. Adamowicz, J. Chem. Phys. 134, 064117 (2011)). Compare only these totals. The program repeats Hartree–Fock with the corrected V, and that energy alone is
11.8 mHa lower, because the correction also acts between two electrons that stay in their Hartree–Fock orbitals.

The program accepts every closed-shell molecule of two atoms from H to Ne. H₂, LiH, N₂ and FH have been compared with accurate energies, see below. With `--only-pairs` it stops before
coupled cluster. For N₂ at 2.074 bohr and q = 3, in 577 functions, the pairs with opposite spins have −381.2 mHa in all without the correction and −495.0 mHa with it.

The interaction in gausslets is a matrix, `V_ik` for (ij|kl) with i = j and k = l. `diatomic.py` shows how to give it to a program that wants all four indices: first find
the most important orbitals, then transform V to them. CCSD(T) sees 160 orbitals (`--orbitals`), and MP2 supplies the small rest.

## LiH along the bond

`diatomic.py` with q = 3 gives these errors of the CCSD(T) energy, in mHa, with 486 to 502 functions. The program uses `below_cutoff = :drop` as the paper does, but at these distances no Gaussian is left
out. For a curve with a larger q or other atoms take this setting out of `diatomic.jl`, so that the program stops if it would leave something out, and
[use the same Gaussians everywhere](@ref "Energies at several distances").

| LiH, distance in bohr | 2.4 | 2.7 | 3.015 | 3.4 | 4.0 | 4.5 | 5.0 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| without the correction | 9.0 | 7.9 | 6.7 | 6.4 | 7.9 | 12.3 | 9.9 |
| with the strengths from the atoms | −1.7 | −0.3 | 0.3 | 0.6 | 0.4 | −0.5 | 0.8 |

The program matches the Hartree–Fock state at every distance, so none of this is an error of the Hartree–Fock energy from h and V. The corrected V also changes the energy of electrons that stay in their
Hartree–Fock orbitals, and the totals include this change. The reference is the Hartree–Fock energy of the program plus the CCSD(T)
correlation energy of all electrons in Gaussians. It is computed with cc-pCVTZ and cc-pCVQZ on Li and cc-pVTZ and cc-pVQZ on H, and extrapolated as `(64 E_QZ − 27 E_TZ) / 37`. At 3.015 bohr the
reference is 0.07 mHa below the exact energy.

Do not trust the point at 4.5 bohr. The strength of hydrogen is 14 there, against 12 at 2.4 bohr and 4 to 8 at the other distances, and the correction sets `V_ii` to zero on functions that hold 0.6 of the 4 electrons.
The small error is luck, and the call gives a warning. At 2.4 and 4.5 bohr the gausslets fit the molecule badly: [Hartree–Fock from h and V alone](@ref "Energies at several distances") is wrong
by about 20 mHa there, with these Gaussians and with those of the linked table. So for a curve look at three numbers at every distance: the strengths, the electrons on the functions of `set_to_zero`, and `kept`. Compute some of the points with a larger q as well.

## Molecules with p electrons

These are errors of the CCSD(T) energy in mHa for N₂ at 2.074 bohr, FH at 1.733 bohr and their atoms, with and without the strengths from the atoms. The molecules come from `diatomic.py`. The atoms were
computed separately, each in its own gausslets with the same settings, from unrestricted Hartree–Fock and with 170 to 180 orbitals in CCSD(T):

| | q | functions | without | with |
| :--- | :--- | :--- | :--- | :--- |
| N₂ | 3 | 577 | 115.9 | 2.7 |
| | 4 | 1,360 | 27.0 | 0.5 |
| N | 3 | 236 | 44.6 | 10.6 |
| | 4 | 618 | 12.2 | 2.8 |
| FH | 3 | 804 | 37.6 | 6.4 |
| | 4 | 1,468 | 20.6 | 3.3 |
| F | 3 | 248 | 90.1 | 15.6 |
| | 4 | 618 | 25.9 | 3.8 |

The reference is again the Hartree–Fock energy of the program plus the CCSD(T) correlation energy of all electrons, now with cc-pCVQZ and cc-pCV5Z on N and F and cc-pVQZ and cc-pV5Z on H, extrapolated as
`(125 E_5Z − 64 E_QZ) / 61`. With the sets one size smaller it would be 0.8 to 1.5 mHa lower. So do not read anything into differences below 1 or 2 mHa.

The energy of N₂ at q = 3 is right within 3 mHa, but that of the atom is not. So the binding energy is wrong. This reference gives 363.7 mHa for N₂ and, with the exact −0.5 Ha of the H atom, 227.7 mHa for FH. These are the errors
(a positive one means too much binding):

| | q | without | with |
| :--- | :--- | :--- | :--- |
| N₂ | 3 | −26.6 | 18.5 |
| | 4 | −2.6 | 5.0 |
| FH | 3 | 52.4 | 9.2 |
| | 4 | 5.3 | 0.6 |

Accurate values from other work are about 364 mHa for N₂ and 226 mHa for FH. The 227.7 mHa above are 1.6 mHa too large, because the Gaussians for the energy of the F atom end at d functions.
So with the correction FH at q = 4 has too much binding by about 2 mHa.

The correction changes nothing between electrons with parallel spins, and their pairs recover too little energy in a small basis: the sum for the N atom is −33.8 mHa at q = 3 and should be −45.2 mHa. In
N₂ the corrected sum for opposite spins is 9.0 mHa lower at q = 3 than at q = 4. This suggests that two errors cancel in the total energy of N₂, but the pairs alone cannot prove it. For binding energies
of such molecules start with q = 4, and compare with q = 5.

Along the bond the error at q = 3 changes by several mHa, also with the correction. These are errors of the CCSD(T) energy in mHa:

| | bohr | without | with |
| :--- | :--- | :--- | :--- |
| N₂ | 1.9 | 75.7 | 5.4 |
| | 2.074 | 115.9 | 2.7 |
| | 2.4 | 110.2 | 11.8 |
| FH | 1.5 | 31.2 | 3.8 |
| | 1.733 | 37.6 | 6.4 |
| | 1.9 | 38.6 | 5.5 |
| | 2.3 | 58.6 | 10.2 |

For a nucleus beyond beryllium the program takes `angular_resolution_scale = 1.0`, as [the table of settings](molecules.md) says. With the usual 1.4 it would need 7 to 20% fewer functions here. In FH the
error with the correction would then grow to 13.1 mHa at 1.9 bohr and 15.5 mHa at 2.3 bohr. In N₂ it would be 1.4 to 3.2 mHa smaller, although the
error without the correction would be 1.4 to 9 mHa larger.

## What to know before you use it

- **The sum of the pair energies is not the correlation energy.** In each pair two electrons move while all others stay at rest. In a molecule with many electrons the sum is
  usually too large. Take it to compare two calculations, and coupled cluster for the energy.
- **With p electrons compare two values of q.** [The table of Hartree–Fock errors](molecules.md) asks for q = 5 or more there. The matching takes this error away, so a smaller q can work. But a good
  energy at one q can be luck, as [N₂ shows](@ref "Molecules with p electrons"). Compute q = 3 and 4, or 4 and 5.
- **A strength belongs to one kind of basis.** Another q, another spacing or another set of Gaussians needs its own fit. In the table above the strength does not
  grow or fall steadily with q.
- **It does not repair Hartree–Fock.** The error of h and V in the Hartree–Fock energy stays. In H₂ at q = 3 it happens to cancel the error of the pair, so the
  total energy is better without the correction.
- **Two electrons must not stick together.** If the correction `λ_i b_i`, which is negative, is larger in size than `V_ii`, the repulsion would become an attraction. The library sets `V_ii` to zero there, and
  `set_to_zero` lists these gausslets. For LiH near its usual distance they lie far from the nuclei, where there are almost no electrons. In N₂ at q = 3 they are 110 of 577 functions, but
  hold only 0.00005 of the 14 electrons. In Be₂ at q = 3 they hold 0.5 of the 8 electrons, so q = 3 is too small there. `diatomic.py` prints both numbers, and
  [`atomic_pair_correction`](@ref) warns if the neutral atoms have 0.02 electrons or more on these functions. No warning does not mean that the energy is right.
- **A right energy is not enough.** `kept` is the squared overlap of the uncorrected and the corrected pair, for the worst of the fitted pairs. A value close to 1 means that the
  correction changed the state of this pair very little. For LiH at 3.015 bohr it is above 0.999, and at 4.5 bohr 0.995. In the atomic approximation the pairs are those of the atoms, so `kept` says
  nothing about the molecule: in Be₂ at q = 3 it is 0.999, although the correction is too strong there.
- **The pair starts from Hartree–Fock.** [`pair_energies`](@ref) follows the two electrons from their Hartree–Fock orbitals to the lowest state that they reach from there. If some other
  state of the two is lower and has nothing in common with this one, for example because of another symmetry, the call does not look for it.
