This note explains code that has no comments yet. It goes when the comments are written.

# Reference densities for Hartree screening

A reference density ρ0 is a fixed density close to the true one. Here it is a sum of Hartree–Fock densities of single
atoms or of their cores. The screening paper explains why it helps. This note says how the code stores, fits and uses it.

The code is in `src/cartesian/cartesian_reference_density/`: `atomic_hf_reference_packets.jl` (atoms and fits),
`screened_hartree_correction.jl` (the correction) and `represented_molecular_hartree.jl` (a field without fits). Call
the private functions as `GaussletBases.CartesianReferenceDensity.name`.

## What the correction adds

With (a|b) = ∫∫ a(r) b(r') / |r − r'|, the Hartree energy of ρ is

    ½(ρ|ρ) = (ρ|ρ0) − ½(ρ0|ρ0) + ½(ρ−ρ0|ρ−ρ0).

Only the last term uses the two-index interaction V. The code adds a matrix ΔJ0 and a constant C:

    ΔJ0 = J0 − Diag(V q0),    C = ½ q0'V q0 − ½ E0.

| Quantity | Meaning | Source |
| :--- | :--- | :--- |
| P0 | density matrix of ρ0 in the final basis | occupied orbitals of the atoms |
| q0 | the diagonal of P0 | P0 |
| J0 | matrix of the potential of ρ0 in the final basis | fit of the potential |
| E0 | (ρ0\|ρ0), **without the factor ½**; the paper's E\_H⁰ is half of it | fit of the density |

Both terms belong to the electron–electron energy. Report them there, not with the kinetic and nuclear energy, which
stay as they are. V must be the V of the Hamiltonian that receives the correction, because the correction takes out the
part V q0 of that V. The diagonal of J0 is a different vector and cannot replace V q0.

## Three descriptions of one atom

`build_atomic_hf_reference_packet` solves the closed-shell Hartree–Fock equations of one atom in a Gaussian basis, with
135 Gaussians for 1/r, and stops with an error if they do not converge. `atomic_hf_reference_packet_spec` makes its
input. The default is cc-pV5Z with s and p functions only, so an atom with d electrons needs `lmax = 2`. Two inputs are
ready: the 1s² core of Be and the whole Ne atom. The result is a *packet*. It describes the same density three times:

1. The occupied orbitals and their occupations. They define the density: P0, q0 and the number of electrons.
2. `density_fit`, a sum of Gaussians for ρ(r). It defines E0, and the charge that the potential shows far away.
3. `potential_fit`, a sum of Gaussians for the potential of the density *fit*. It gives J0 and nothing else.

The Gaussians in the two fits are neither orbitals nor basis functions. Their coefficients may be negative.

*Why E0 must come from the density fit.* Let d be the density of the orbitals minus the density fit. If J0 and E0 both
belong to the density fit, the Hartree energy at P = P0 is wrong by −½(d|d), which is second order in d. The error of the
potential fit comes on top. If E0 came from the orbitals and J0 from the fit, the error would be −(d|ρ0), which is first
order. So never combine J0 and E0 of two densities: not of orbitals and fit, not of two atoms, two Gaussian basis sets
or two fits. The packet stores the value from the orbitals too (`exact_self_energy`), but only for comparison.

## The fit of the density

`fit_atomic_reference_density` writes ρ(r) = Σ\_k c\_k (β\_k/π)^{3/2} exp(−β\_k r²).

- The widths 1/√β\_k are fixed: 56 values from 0.002 to 2.7 bohr, each 1.14 times the one before.
- The code takes ρ from the orbitals **on the x axis only**, from 0 to 30 bohr. It first compares 86 directions and
  stops if the density is not spherical.
- It finds the c\_k by least squares. One extra equation with a large weight keeps Σ c\_k at the number of electrons.
- The full list has 63 widths, up to 6 bohr. The default drops the 7 largest (`drop_high = 7`).
- E0 is (ρ|ρ) of this fit, with 45 Gaussians for 1/r. With 135 it would be 4.4 µHa larger for Ne. The potential
  below has an error of the same size and sign, so change both or neither.

## The fit of the potential

The potential of the density fit is Σ\_k c\_k erf(√β\_k r)/r. `fit_atomic_reference_potential` replaces it by 33 Gaussians.
This makes J0 much cheaper: 1.4 s instead of 116 s in a test for Ne.

1. Start with the 45 Gaussians for 1/r, times the charge of the density fit. Far from the atom this is already right.
2. Freeze the 5 broadest (18 bohr and wider). They carry the charge that is seen from far away.
3. Fit the coefficients of the other 40 to the potential on a radial grid up to 100 bohr. The fit minimizes the relative
   error, with more weight within 0.05 bohr and beyond 20 bohr. The exponents stay.
4. Drop the 12 tightest, 0.003 bohr and less. They describe the singularity of 1/r, which a smooth density does not have.

*What may be frozen.* Only Gaussians that are much broader than the density. In the test for Ne, 3 to 10 frozen terms
(down to 3.9 bohr) worked. With 15 (down to 0.86 bohr) the energy was wrong by 0.12 Ha: the terms as wide as the atom
must move.

*What may be dropped.* In the same test the largest error of an element of J0 was 1.1e-5 Ha with 12 dropped terms, as
with none. It was 4.5e-5 Ha with 14 and 7.8e-4 Ha with 16. Test this again for a heavier atom.

## Several atoms

The atom is computed at the origin and then placed at each nucleus.

- P0 = Σ\_a P\_a. The orbitals of two atoms overlap, and the code does not make them orthogonal, because ρ0 is the sum of
  the atomic densities. So P0 is not the density matrix of one determinant.
- J0 = Σ\_a J\_a, and E0 = Σ\_ab (ρ\_a|ρ\_b) with all pairs, from the density fits.
- The final basis must contain the occupied orbitals of every atom exactly. The code refuses a loss of charge above 1e-8.
  This is why the basis for screening keeps all Gaussians that those orbitals need.
- `atomic_reference_packet_occupied_embedding` puts the orbitals into the rows of the molecule's Gaussians. It refuses
  another element, basis set or order of functions, and overlaps that differ by more than 1e-10.

Three private functions in `cartesian_protected_ladder_bundle.jl` make a molecule's Hamiltonian and its correction. They
differ in the basis: `_plb_build_numerical_complete_additive_reference_member` keeps every independent residual Gaussian,
`_plb_build_additive_reference_member` keeps chosen Gaussians exactly, and
`_plb_parent_backed_injected_additive_reference` puts given combinations of parent gausslets into chosen shells.
`_collinear_atomic_fit_screening` in `cartesian_base_hamiltonian.jl` makes the correction for a chain of H atoms with one
electron each. Nothing else in `src` calls these four. Programs outside the library use all but the one for given
combinations of parent gausslets, which nothing uses.

## What the checks tell

- `screened_hartree_consistency_error` returns Tr(P0 J0) − E0. It is first order in d, so it is not the energy error. For
  Be₂ it was −1.5 mHa while the energy was wrong by 0.01 mHa. The 7 dropped widths cause most of it.
- With an `ExactRepresentedHartreeField` this number must be below 1e-8. This is a real test: it fails if the functions
  of J0 and of the orbitals have different orders.
- With a `FittedReferenceHartreeField` nothing tests the field; the number is only reported. For one atom, compare it
  yourself with `potential_fit.row.consistency_error`.
- For stored packets the code also computes the number from the Gaussians, atom by atom and pair by pair, and requires
  agreement to 1e-8. This is a real test of order and placement.
- V cancels in this number. So the code also compares q0ᵀ V q0 with E0 and prints a warning if they differ by more than
  10 percent. In a row of three H atoms they differ by 0.2 percent, and by 78 percent if V has its functions in reversed
  order. In 86 bases with a core spacing up to twice the default the right V was at most 4.8 percent off. A V in which only
  the residual Gaussians stand at another place is often off by less than 10 percent and passes.
- Rows longer than 100 bohr are refused, because the 45 Gaussians for 1/r die out there while V does not.
- `atomic_reference_packet_matrix_check` compares J0 of the two fits, but nothing calls it.

## Atoms with an open shell

- The packet builder fills the lowest orbitals with 2 electrons each. For C or O that puts pairs into some of the p
  orbitals, so it stops with a message. Until December 2026 it went on. The x axis then saw a full lobe, a part of one,
  or none, and C got a (ρ|ρ) between 26 and 60 Ha instead of 36 Ha, although the charge came out right.
- It also refuses an `lmax` that is too small for the number of electrons. With `lmax = 0` C would fill 1s, 2s and 3s.
- `_fit_atomic_reference_density` accepts any occupations. Give the orbitals of a partly filled shell equal, fractional
  occupations, as the screening paper does. Then the density is spherical. The library has no solver for such an atom yet.
- Only the total density enters, so the spins do not matter here.

## A field without fits

`represented_mixed_density`, `direct_represented_hartree_potential` and `represented_hartree_field`, called in this
order, compute J0 and E0 of any orbitals of the final basis, with any spins and any shape. "Exact" means exact for the
chosen sum of Gaussians for 1/r. The cost grows with the square of the number of functions, times the number of
Gaussians, times the size of the matrix. Use it to test the fits on very small systems; only tests call it. It refuses
residual Gaussians whose overlap matrix is wrong by more than 1e-10. The function that builds them accepts 1e-7.

## What is public

Only the last step is public: `screened_hartree_correction`, its two input types `ExactRepresentedHartreeField` and
`FittedReferenceHartreeField`, and the four functions that read the result. The user must bring J0, E0 and the orbitals.
`docs/src/manual/reference_density_hartree_screening.md` explains these. All that computes, fits, stores or places atoms
is private. The exchange correction of the screening paper is not in the library.
