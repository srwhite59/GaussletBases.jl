# The pair correction

Two electrons avoid each other. Where they meet, their wave function has a sharp dent, the cusp. Within one gausslet they cannot avoid each other, so in a
coarse basis the energy of each pair of electrons comes out too high. The error falls slowly as the gausslets get closer.

The on-site pair correction lowers V_ii, the repulsion of two electrons on the same gausslet, by the small amount that makes up for this. The other
V_ij stay as they are. So every program that takes h and V can use it, at no extra cost.

## The formulas

    V_ii → V_ii + λ_i b_i,        b_i = −κ / (w_i² V_ii³),        κ = 32 (√2 − 1) / (3π) ≈ 1.406

w_i is the integral of gausslet i. The shape b_i follows from what the cusp costs on gausslets of different sizes, so it needs no fit
([`onsite_shift`](@ref)). Only the strengths λ are fitted: one for each group of electrons, such as a core or a bond. On a gausslet that several
groups share, λ_i is the average of their strengths, weighted by the electrons that each group has there ([`group_fractions`](@ref)). The functions that
were added from Gaussians get no correction.

## Pair energies fix the strengths

The energy of a pair is what two electrons gain when they may move freely, while all others stay in their Hartree–Fock orbitals. For two electrons
the answer can be computed to all digits, in this basis and in a much larger one. The strengths are chosen so that the pairs of opposite spin within each
group get the energy that they have in the larger basis.

The correction acts only between the two electrons of the pair. The Hartree–Fock energy is counted with the original V, because two electrons in one
orbital also meet on a gausslet, and lowering that energy is not wanted.

## An example: H₂

H₂ has a single pair, and its energy is known: −40.846 mHa at 1.4 bohr. That fixes the strength for q = 4:

```julia
using GaussletBases, LinearAlgebra
set_timing_live!(false)

function molecule(R; q = 4)
    nuclei = (; atom_symbols = ["H", "H"], nuclear_charges = [1.0, 1.0],
              atom_locations = [(0.0, 0.0, -R/2), (0.0, 0.0, R/2)], nup = 1, ndn = 1)
    system = cartesian_residual_gto_mwg_system(nuclei; basis = (; q),
        supplement = (; basis_by_center = ["cc-pVTZ", "cc-pVTZ"], lmax = 1))
    h, V = one_body_hamiltonian(system.hamiltonian), system.hamiltonian.electron_electron_ida
    return (; h, V, weights = integral_weights(system), gausslets = gausslet_range(system))
end

function hartree_fock(h, V)
    c = eigen(Symmetric(h), 1:1).vectors
    for _ in 1:80
        c = eigen(Symmetric(h + Diagonal(vec(V * c .^ 2))), 1:1).vectors
    end
    return c                                  # one column: the occupied orbital
end

m = molecule(1.4)
c = hartree_fock(m.h, m.V)
fit = fit_onsite_pair_correction(m.h, m.V, c, c, m.weights; gausslets = m.gausslets,
    groups = [(up = [1], down = [1])], references = [-0.040846])
println("strength ", round(only(fit.lambdas); digits = 3))
```

It prints 3.544. With this strength the pair energy at another distance is much better too:

```julia
m = molecule(2.0)
c = hartree_fock(m.h, m.V)
shifts = only(fit.lambdas) .* onsite_shift(m.V, m.weights; gausslets = m.gausslets)
corrected = onsite_pair_correction(m.V, shifts).interaction

for V in (m.V, corrected)
    pair = only(pair_energies(m.h, m.V, c, c; corrected = V).opposite)
    println(round(1000 * pair; digits = 2), " mHa")
end
```

This prints −45.74 and −46.30 mHa. The exact value is −46.52. These are the errors of the pair energy in mHa, with the strength of each q taken from
1.4 bohr:

| q | Strength | 1.0 bohr | corrected | 2.0 bohr | corrected |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 3 | 0.975 | 0.68 | −0.21 | 1.44 | 1.01 |
| 4 | 3.544 | 0.60 | −0.17 | 0.78 | 0.21 |
| 5 | 1.982 | 0.21 | −0.12 | 0.20 | 0.00 |

## Several groups

Localize the occupied orbitals first, with the core apart from the rest, and give each group its columns. For LiH with the Li core in the first column and
the bond in the second, for both spins:

    groups = [(up = [1], down = [1]), (up = [2], down = [2])]

`references` holds one number for each group. Two groups that symmetry makes equal, such as the cores of Be₂, get one strength: put them in a list of
their own and give the sum of their reference energies. [`symmetric_sites`](@ref) makes the weights symmetric.

An electron without a partner of the other spin in its group, such as the 2s electron of lithium, gives no pair to fit. Put it in a group with others, or leave the
correction to the constant below.

Pairs of electrons in different groups, and pairs with parallel spins, are not fitted. What they still lack is one number, the same for every state that you compute
in this basis:

    C = sum over all pairs of (reference − corrected energy)

[`missing_pair_energy`](@ref) computes it from two sets of [`pair_energies`](@ref). Add it to the total energy.

## What to know before you use it

- **A strength belongs to one kind of basis.** Another q, another spacing or another set of Gaussians needs its own fit. In the table above the strength does not
  grow or fall steadily with q.
- **It does not repair Hartree–Fock.** The error of h and V in the Hartree–Fock energy stays. In H₂ at q = 3 it happens to cancel the error of the pair, so the
  total energy is better without the correction.
- **Two electrons must not stick together.** If λ_i b_i is larger than V_ii, the repulsion would become an attraction. The library sets V_ii to zero there, and
  `set_to_zero` lists these gausslets. For LiH and Be₂ they lie far from the nuclei, where there are almost no electrons.
- **A right energy is not enough.** `kept` says how much of the uncorrected pair is still in the corrected one. A value close to 1 means that the
  correction only shifted the energy. For LiH it is above 0.999.
