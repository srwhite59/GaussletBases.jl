# Hartree screening

V is an approximation. Its error is largest where the density changes most from one function to the next, and that is in the inner
shells of an atom. But the density there is known in advance: it is nearly that of the free atom. *Reference-Density Hartree Screening
for Gausslet Hamiltonians* ([arXiv](https://arxiv.org/abs/2609.01459)) uses this. The repulsion of a known density ρ₀ with itself and
with everything else is computed exactly, and V has to describe only the difference to ρ₀.

## The formulas

Write the density as ρ = ρ₀ + δρ. The direct repulsion is then

    ½ (ρ|ρ) = ½ (ρ₀|ρ₀) + (ρ₀|δρ) + ½ (δρ|δρ),        (ρ|ρ′) = ∫∫ ρ(r) ρ′(r′) / |r − r′| d³r d³r′

The first term is a number, and the second one is the energy of the electrons in the potential of ρ₀. Both can be computed without V. V is
used only for the last term. If you collect everything, h gets an addition and the energy a constant, and V stays as it is:

    ΔJ = J − Diag(V n),        constant = ½ nᵀ V n − ½ (ρ₀|ρ₀)

J is the matrix of the potential of ρ₀, and `n[i]` is the number of its electrons in function i. So every program that takes h and V can
use the method.

## When it helps

These are errors of the Hartree–Fock energy in mHa. ρ₀ is the density of the free atom. The bases of He and Be reach 10 bohr, have the
usual spacing 1.2/(Z(q − 1)) or, for even q, 1.2/(Zq), and all s and p Gaussians of cc-pVQZ as in the example below:

| | q | Functions | Without | With screening |
| :--- | :--- | :--- | :--- | :--- |
| He | 3 | 199 | 4.0 | −3.8 |
| He | 4 | 533 | −2.7 | 2.8 |
| He | 5 | 827 | 0.22 | 0.04 |
| Be | 3 | 213 | 14.6 | −10.6 |
| Be | 4 | 659 | −13.2 | 7.7 |
| Be | 5 | 1,037 | 0.47 | −0.21 |
| Ne | 5 | 1,326 | −5.1 | 2.4 |
| Ne | 7 | 3,420 | −0.11 | 0.03 |
| F₂ | 5 | 2,553 | −46.5 | 15.8 |

The numbers for Ne and F₂ are from the paper.

**The method corrects only the direct repulsion.** The error of the exchange stays. In helium the exchange is minus one half of the
direct term, and so is its error. Without screening it cancels half of the direct error. With screening it is left alone, so the total often
only changes its sign. With more electrons the direct term is the larger one. In the table the errors of Be, Ne and F₂ become smaller by
factors of 1.4 to 4.

In heavy atoms it does more than that. Without it, Hartree–Fock for Cr₂ at q = 5 and q = 7 falls into false states far below the true
energy. With it the right state is stable.

## An example: beryllium

You need three things: the orbitals of the reference density as columns in your basis, the matrix J of its potential, and its
self-repulsion (ρ₀|ρ₀). All three are simple if the orbitals are sums of Gaussians.

The basis contains every Gaussian of the set as a function of its own, so that the reference orbitals lie in it exactly:

```julia
using GaussletBases, LinearAlgebra, SpecialFunctions      # the last one has erf

beryllium = (; atom_symbols = ["Be"], nuclear_charges = [4.0],
             atom_locations = [(0.0, 0.0, 0.0)], nup = 2, ndn = 2)
basis = (; q = 4)
gaussians = (; basis_by_center = ["cc-pVQZ"], lmax = 1, uncontracted = true)
system = cartesian_residual_gto_mwg_system(beryllium; basis, supplement = gaussians)
h, V = one_body_hamiltonian(system.hamiltonian), system.hamiltonian.electron_electron_ida
```

**1. The orbitals.** Hartree–Fock for the free atom, as on the page [Atoms](atoms.md). Its 1s and 2s orbitals are then fitted with the s
Gaussians of the set:

```julia
stretch = AsinhMapping(c = 0.025, s = 0.2)
radial = build_basis(RadialBasisSpec(:G10; rmax = 20.0, mapping = stretch))
matrices = atomic_operators(radial, radial_quadrature(radial); Z = 4.0, lmax = 0)
atom = uhf_scf(atomic_ida_operators(matrices; lmax = 0); nalpha = 2, nbeta = 2)

set = legacy_atomic_gaussian_supplement("Be", "cc-pVQZ"; lmax = 0, uncontracted = true)
exponents = [dot(f.exponents, f.coefficients) for f in basis_representation(set).orbitals]
fit = fit_radial_ylm_to_solid_harmonic_gto(radial, atom.occupied_coefficients_alpha,
                                           exponents; l = 0)
own = radial_ylm_fit_cartesian_gto_adapter(fit; center = (0.0, 0.0, 0.0))

# The orbitals in the basis. T makes them orthonormal and changes them by 1e-6.
C = gto_overlap_matrix(system, own.supplement) * own.coefficient_map
T = inv(sqrt(Symmetric(C' * C)))
C, c = C * T, fit.coefficients * T
```

**2. The potential.** The product of two s Gaussians is again one. So the density is a sum of round charges Q of the shape exp(−p r²),
and the potential of each is Q erf(√p r)/r:

```julia
D = 2c * c'                                               # two electrons in each orbital
charges = [((i == j ? 1 : 2) * D[i, j] * (π / (a + b))^1.5 / 4π, a + b)
           for (i, a) in enumerate(exponents) for (j, b) in enumerate(exponents) if i <= j]

function potential_of(charges)
    amounts, widths = [Q for (Q, p) in charges], [sqrt(p) for (Q, p) in charges]
    return function (x, y, z)
        r = max(sqrt(x^2 + y^2 + z^2), 1e-9)
        return sum(amounts[k] * erf(widths[k] * r) for k in eachindex(widths)) / r
    end
end
J = potential_matrix(system, potential_of(charges))
self_repulsion = sum(P * Q * 2sqrt(p * q / (π * (p + q)))
                     for (P, p) in charges, (Q, q) in charges)
```

**3. The correction.**

```julia
reference = ExactRepresentedHartreeField(J, self_repulsion;
                                         provenance = "Hartree-Fock density of the free atom")
correction = screened_hartree_correction(V, reference, C, [2.0, 2.0])
h_screened = h + screened_hartree_delta_one_body(correction)
constant = screened_hartree_energy_constant(correction)
```

With `hartree_fock` from the page [Molecules and chains](molecules.md):

```julia
println("without: ", hartree_fock(h, V, 2, 2).energy, " Ha")
println("with screening: ", hartree_fock(h_screened, V, 2, 2).energy + constant, " Ha")
```

This gives −14.58618 and −14.56530 Ha. The exact value is −14.57302 Ha. J takes about half a minute, because the potential is evaluated
at tens of millions of points, with 78 terms at each.

## What the call checks

`screened_hartree_correction` stops if the orbitals are not orthonormal in your basis (`representation_atol`, 1e-8), if V or J is not
symmetric (`symmetry_atol`, 1e-10), or, for a computed potential, if Tr(P₀ J) is not equal to (ρ₀|ρ₀) (`closure_atol`, 1e-8). The last
check fails if J and the orbitals belong to different densities.

It warns if the self-repulsion that V gives to ρ₀ differs from the exact one by more than 10 percent. At the usual spacing the two agree
to about half a percent. A larger difference mostly means that V has its functions in another order, or is [not divided by their
integrals](@ref "Is V divided by the integrals?"). A mistake in a few functions alone usually stays below 10 percent and is not seen.

If you fit the potential instead of computing it, use [`FittedReferenceHartreeField`](@ref). Then Tr(P₀ J) and (ρ₀|ρ₀) differ a little,
and `screened_hartree_consistency_error` tells you by how much. This is not the error of the energy: for Be₂ it was −1.5 mHa, while the
energy was wrong by 0.011 mHa. The call warns if the two differ by more than 10 percent.

## What is missing

The exchange stays as it is. Its error can be removed for one Hartree–Fock state with [`match_hartree_fock`](@ref), see
[The pair correction](pair_correction.md).

`screened_hartree_correction` wants one set of orthonormal orbitals, and those of two neighboring atoms are not orthogonal. For the neutral atoms of a molecule
use [`neutral_atom_screening`](@ref). For other sums use the two formulas directly. The orbitals of all atoms may simply stand side by side in C. With their occupations,
`n = vec(sum(abs2, C * Diagonal(sqrt.(occupations)); dims = 2))`.
