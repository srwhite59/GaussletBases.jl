# Residual Gaussians

The density has a sharp peak at a nucleus, which gausslets describe only slowly. A few Gaussians from an ordinary basis set help. This page says
how they are added. The idea is from *Hybrid gausslet/Gaussian basis sets* ([paper](https://doi.org/10.1063/5.0068887)).

G are the gausslets, already orthonormal, and A the Gaussians to be added. S is the overlap matrix in all formulas.

## The functions

1. **The gausslets stay as they are.** Everything below changes only the Gaussians.
2. **Take away what the gausslets describe already:**

   ```math
   A_\perp = A - G\,X, \qquad X = \langle G | A\rangle .
   ```

3. **The overlap of what is left,** a small matrix:

   ```math
   M = \langle A | A\rangle - X^T X = U \lambda U^T .
   ```

4. **Every λ must be above 1e-8.** Below it, the gausslets contain the combination already, or the Gaussians depend on each other. The call then stops
   and names a Gaussian to leave out. With `below_cutoff = :drop` it leaves out only the combination.
5. **Make the rest orthonormal:** ``R = A_\perp M^{-1/2}``. If a combination was left out, the library takes ``R = A_\perp U \lambda^{-1/2}`` with the
   others. For equal λ, such as those of px, py and pz of an atom, the columns of U are px, py and pz, not a mixture.

Steps 3 to 5 are done for the Gaussians of each atom separately. Then the functions of all atoms are made orthonormal together, so those of one atom
can depend a little on the others.

The two forms in step 5 describe the same space, but the functions differ, and so does their V. An energy can therefore jump by a small amount when
one λ passes the threshold, for example along a bond with `below_cutoff = :drop`. For LiH at q = 3 the jump is about 2 mHa, at q = 5 it is 0.02 mHa.

## Two lessons about the threshold

- **Use a fixed threshold, not a fraction of the largest λ.** Beside good gausslets all λ are small. In a test for Ne, with 25 s and p functions beside
  2,523 gausslets, the largest was 0.0019. A threshold at a tenth of it removed 17 of the 25, and none of the 17 was a rounding error.
- **Take all integrals from the same one-dimensional tables.** A residual Gaussian with a small λ multiplies the errors of the integrals by up to 1/λ. In
  one test the integrals between gausslets and Gaussians came from a grid, and the others from sums of plain Gaussians. One electron in He then had an
  energy of −2.53 Ha, far below the exact −2 Ha. This mismatch was the most likely cause.

## Their matrices

A one-electron matrix is exact. It follows from the integrals between G and A by the formulas above.

V is an approximation. A residual Gaussian is not localized like a gausslet, and its integral can be near zero. So a simple Gaussian takes its place in V.
Its square has the same center and the same widths along x, y and z as the density of the residual Gaussian. It is called the *matched-width Gaussian*, and it is divided
by its own integral. For a round Gaussian this gives only 0.71 of its true repulsion with itself. That matters little as long as residual Gaussians hold few
electrons: 0.015 in LiH at q = 3 and 0.0003 at q = 5.

## What must hold at the end

``\langle G|G\rangle = 1``, ``\langle G|R\rangle = 0`` and ``\langle R|R\rangle = 1``. Never make G and R orthonormal together, because that would
change the gausslets, and V no longer belongs to them.

## Where it is in the code

`src/cartesian/cartesian_residual_gaussians/` chooses the functions and makes their matrices, and the public function is
[`cartesian_residual_gto_mwg_system`](@ref). The note [Residual Gaussians](../developer/notes/residual_gaussians.md) follows the code step by step. An older
code for a full lattice is on the page [The construction of Qiu and White](qiu_white_residual_gaussian_route.md).
