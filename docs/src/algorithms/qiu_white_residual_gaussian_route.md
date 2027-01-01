# The construction of Qiu and White

**This page describes the first construction with residual Gaussians, on a full lattice without shells.** Its public function is
`ordinary_cartesian_qiu_white_operators`. For new work use the [present construction](cartesian_ida_overview.md). The steps are numbered
because comments in the code name the numbers.

## Pseudocode

1. Build the one-dimensional distorted gausslet bases on the three Cartesian
   axes: `Gx`, `Gy`, `Gz`.
   Code: `src/foundation/bases.jl` via `build_basis(...)`

2. Form the full three-dimensional gausslet product basis
   `G = {g_i^x(x) g_j^y(y) g_k^z(z)}`.
   Code: `src/ordinary/ordinary_qw_raw_blocks.jl`

3. Form the added three-dimensional Gaussian orbitals `A = {a_I}`, typically
   from a standard basis set.
   `legacy_atomic_gaussian_supplement` reads such a set for one atom, up to
   `lmax = 6`.
   Code: `src/ordinary/legacy_basis_adapter.jl`, `src/ordinary/ordinary_qw_raw_blocks.jl`

4. Define the residual Gaussians by orthogonalizing the added 3D Gaussian
   orbitals to the full 3D gausslet space:
   `a'_I = (1 - P_G) a_I`,
   then orthonormalize the surviving `{a'_I}` among themselves to obtain the
   residual-Gaussian set `R = {r_A}`.
   Functions with the same eigenvalue, such as px, py and pz, could be mixed at
   will, and V depends on the mixture. So the first function gets all of the
   largest Gaussian among them, the second all of the largest that is left, and
   so on. For an atom at the center of its lattice these are px, py and pz.
   Code: `src/ordinary/ordinary_qw_residuals.jl`

5. Define the final orthonormal hybrid basis as `B = G ∪ R`.
   Code: `src/ordinary/ordinary_qw_residuals.jl`,
   `src/ordinary/ordinary_qw_operator_assembly.jl`

6. Construct the one-particle matrices exactly by Galerkin matrix elements in
   the raw gausslet-plus-GTO space:
   `S_raw`, `T_raw`, `Vnuc_raw`, ...
   Then transform them into the final basis `B` using the linear
   transformation from the raw basis to the orthonormal basis `{G, R}`.
   Code: `src/ordinary/ordinary_qw_raw_blocks.jl`,
   `src/ordinary/ordinary_qw_operator_assembly.jl`

7. Construct the gausslet-gausslet part of the two-electron interaction using
   the integral-diagonal approximation (IDA).
   Code: `src/ordinary/ordinary_qw_operator_assembly.jl`

8. For all interaction terms involving one or more residual Gaussians, use a
   residual-Gaussian approximation.
   Code: `src/ordinary/ordinary_qw_operator_assembly.jl`

   8a. In the nearest-center / GGT version, assign each residual Gaussian to
   the nearest/core gausslet and use the corresponding diagonal interaction
   data.

   8b. In the matched-width-Gaussian (MWG) version, compute the exact first and
   second moments of each residual Gaussian:
   `<x>`, `<x^2>`, `<y>`, `<y^2>`, `<z>`, `<z^2>`.

   8c. From those moments, define an effective separable 3D Gaussian for each
   residual Gaussian, with matched centers and widths along `x`, `y`, `z`.

   8d. Use those effective Gaussian orbitals to evaluate the diagonal
   RG-gausslet and RG-RG two-electron terms, keeping the interaction in the
   same two-index integral-diagonal-approximation (IDA) form used for the
   gausslet channel. This is the form used in the work of Qiu and White.

9. Return the final hybrid Hamiltonian in the basis `B`.
   Code: `src/ordinary/ordinary_qw_operator_assembly.jl`

## References

- Y. Qiu and S. R. White, "Hybrid gausslet/Gaussian basis sets"
- Residual-Gaussian definition and raw-space one-body transformation:
  Sec. III
- Residual-Gaussian GGT and MWG interaction approximations: Sec. IV

## What This Builds

This algorithm builds the paper-faithful Qiu-White hybrid basis and Hamiltonian
route:

- a fixed 3D Cartesian gausslet product basis
- plus orthonormalized 3D residual Gaussians
- with exact one-particle matrices in that final basis
- and a diagonal / two-index interaction representation in which the
  residual-Gaussian terms are approximated by GGT or MWG

The key object is the final basis `B = G ∪ R`, where `R` is defined in the
orthogonal complement of the full 3D gausslet space.

## Where the diagonal approximation enters

The diagonal approximation enters only in the two-electron terms involving
residual Gaussians.

- The gausslet-gausslet two-electron part uses the ordinary gausslet IDA.
- Terms involving residual Gaussians are approximated into the same two-index
  diagonal / IDA form by GGT or MWG.
- The one-particle matrices are not approximated by GGT or MWG.

The very approximate residual-Gaussian treatment is justified by the very low
occupancies of the RGs.

## Where the code is

Comments such as `# Alg QW-RG step 4: …` mark the steps.

- `src/ordinary/ordinary_qw_operator_assembly.jl`
  - `ordinary_cartesian_qiu_white_operators(...)`
    one atom on a full product grid with Gaussians
  - `_qwrg_final_one_body(...)`
    step `6`, the one-particle matrix in the final basis
  - `_qwrg_centers_and_widths(...)`
    step `8b`, the moments of the residual Gaussians
  - `_qwrg_interaction_matrix(...)`
    steps `7`, `8a`, `8c` and `8d`, the interaction by GGT or MWG
- `src/ordinary/ordinary_qw_residuals.jl`
  - `_qwrg_residual_space(...)`
    steps `4`-`5`, residual-space construction and final-basis map
- `src/ordinary/ordinary_qw_raw_blocks.jl`
  - `_qwrg_atomic_blocks(...)`
    step `6`, the matrices between gausslets and Gaussians
- `src/ordinary/legacy_basis_adapter.jl`
  - `legacy_atomic_gaussian_supplement` reads the Gaussian set for step 3
