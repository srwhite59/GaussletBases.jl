# Residual-Gaussian Extension

This page defines the residual-Gaussian extension for a fixed localized
gausslet/PQS basis. It is the normative rule for adding Gaussian supplement
orbitals without changing the already-built gausslet/PQS functions.

## Spaces and Dimensions

Let `G` be the fixed localized gausslet/PQS basis, orthonormal in metric `S`.
Let `A` be the matrix of Gaussian supplement candidates. If `k` residual
directions survive the cutoff, the residual block `R` has `k` columns.

## Inputs

- fixed localized basis `G`;
- overlap metric `S`;
- Gaussian supplement candidates `A`;
- supplement self-overlap `A^T S A`;
- cross overlap `G^T S A`;
- residual eigenvalue cutoff.

## Outputs

- residual Gaussian basis block `R`;
- residual transform `L_R`;
- retained residual eigenvalues and rank;
- overlap diagnostics for `G`, `R`, and their cross block.

## Pseudocode

1. Keep the localized gausslet/PQS basis fixed.

2. Project Gaussian candidates out of the fixed basis. If `G^T S G = I`:

   ```math
   A_\perp = A - G (G^T S A).
   ```

   In the general form:

   ```math
   A_\perp =
   \left[I - G(G^T S G)^{-1}G^T S\right]A.
   ```

3. Form only the small residual overlap:

   ```math
   S_R = A_\perp^T S A_\perp.
   ```

   Equivalently, in the orthonormal fixed-basis case:

   ```math
   S_R = A^T S A - (G^T S A)^T(G^T S A).
   ```

4. Diagonalize the residual overlap:

   ```math
   S_R = U \Lambda U^T.
   ```

5. Keep eigenvectors with eigenvalues above cutoff and define:

   ```math
   L_R = U_{\rm keep}\Lambda_{\rm keep}^{-1/2},
   \qquad
   R = A_\perp L_R.
   ```

   Use a fixed threshold for these eigenvalues, not a fraction of the largest one. Beside a good
   gausslet basis all of them are small. In a test of 2026 for Ne, with 25 s and p functions beside 2,523 gausslets the
   largest was 0.0019. A threshold at a tenth of it removed 17 of the 25, and none of the 17 was a
   rounding error.

   Take all blocks of a matrix from the same one-dimensional tables. A residual Gaussian with a small
   eigenvalue λ multiplies the errors of the integrals by up to 1/λ. In one test the blocks between
   gausslets and Gaussians came from a grid and the other blocks from sums of plain Gaussians. One
   electron in He had an energy of −2.53 Ha, far below the exact −2 Ha. This mismatch was the most
   likely cause.

6. Append `R` to the fixed basis without reorthogonalizing `[G, R]`.

## Linear Algebra

Residualization is one-sided. The fixed gausslet/PQS basis is not changed. The
only Lowdin transform is the small residual-block transform `L_R`.

For an implementation that carries residual coefficients in the raw carrier
`[G, A]`, the residual carrier is:

```math
\begin{bmatrix}
-X \\
I
\end{bmatrix}
L_R,
\qquad
X = G^T S A.
```

There is no multiplication by a global PQS cleanup matrix.

## Allowed Orthogonalizations

- Lowdin of the residual overlap `S_R` after projection out of the fixed
  gausslet/PQS basis.
- Eigenvalue truncation inside the residual Gaussian block.

## Forbidden Operations

- No Lowdin of `[G, R]`.
- No rotation of the fixed gausslet/PQS basis.
- No use of a residual Gaussian as if it were an unprojected supplement
  Gaussian.
- No construction of residual two-electron data by blindly applying the
  one-body residual transform to unrelated pair data.

## Numerical Invariants

The completed residual extension must satisfy:

```math
G^T S G \approx I,
\qquad
G^T S R \approx 0,
\qquad
R^T S R \approx I.
```

The retained residual eigenvalues should be positive and above the selected
cutoff.

## Operator and Gauge Conventions

One-body matrices involving residual Gaussians can be built exactly from raw
Gaussian/PQS blocks and then transformed with `L_R`.

Two-electron terms involving residual Gaussians remain in the IDA model. The
current route uses matched-width-Gaussian (MWG) residual descriptors for
residual-containing IDA interaction terms; the Qiu-White reference route also
documents GGT and MWG variants.

## Code Map

- `src/cartesian/cartesian_residual_gaussians/` chooses the residual Gaussians,
  makes them orthonormal and adds their operators. The public function is
  `cartesian_residual_gto_mwg_system`. The note
  [Residual Gaussians](../developer/notes/residual_gaussians.md) follows the
  code step by step.
- `src/ordinary/ordinary_qw_residuals.jl` and
  `src/ordinary/ordinary_qw_operator_assembly.jl` contain the older Qiu-White
  construction. See [Qiu-White residual-Gaussian route](qiu_white_residual_gaussian_route.md).

## Where the Code Differs

The code carries out steps 3 to 5 for the Gaussians of each atom separately. Then
it makes the functions that were kept on all atoms orthonormal together. The
functions of one atom can therefore depend a little on the other atoms.
