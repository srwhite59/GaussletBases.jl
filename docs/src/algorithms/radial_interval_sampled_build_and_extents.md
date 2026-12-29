# Radial functions and their integrals

This page says how [`build_basis`](@ref) makes the radial functions of an atom, and how their integrals are done. The method is from *Radial
gausslets* ([paper](https://doi.org/10.1063/5.0337425)).

An orbital is χ(r)/r times a harmonic. χ is zero at the nucleus, and all functions below describe χ.

## The functions

Everything is done first in a variable u in which the functions stand one step apart. The map u(r) comes last.

1. **Start with a row of gausslets** ``G_j(u)`` for j from −L to L, and use only u > 0. The row reaches six steps
   (`tails`) beyond the last function that is kept.
2. **Odd combinations** ``G_k(u) - G_{-k}(u)`` for k = 1 to L. They are zero at u = 0. Make them orthonormal and localized.
3. **Even combinations** ``G_k(u) + G_{-k}(u)`` for k = 0 to K, with K = 6 (`odd_even_kmax`). Take away what the odd ones describe already. One combination of
   what is left is not zero at u = 0. It is left out, so K functions remain.
4. **Two narrow functions at the nucleus,** ``u\,e^{-u^2/(2\alpha^2)}`` with α = 0.0936 and 0.0236. They describe the part that falls between the nucleus and the first
   function.
5. **Make all of them orthonormal and localized:** the matrix of u becomes diagonal, and each function gets a positive integral. The last six functions (`tails`)
   belong to the cut end of the row and are left out.
6. **Stretch them:** ``\chi_a(r) = \sqrt{u'(r)}\; g_a(u(r))``.

Steps 1 to 5 use a grid in u. Its spacing is halved up to four times, until the functions are orthonormal to 1e-6. If that fails, the call warns.

## Three ends

- `rmax`, which you set: the center of the last function lies there, or up to one spacing beyond.
- The end of the row in step 1. It lies further out, and the library chooses it.
- The end of the grid for the integrals. It lies where the last function has died out, and `radial_quadrature` chooses it.

## The integrals

`radial_quadrature` divides the axis into intervals and puts 16 Gauss–Legendre points into each. The first interval begins at the nucleus. The others are
short enough for the functions and for powers of r. The grid is refined until the overlaps and a few other integrals no longer change. With
`accuracy = :high`, the usual setting, the call warns if that does not happen.

The repulsion of two charges at r and r′ contains the smaller radius to the power L and the larger one to the power −L − 1:

```math
R^L_{ab} = \frac{1}{w_a w_b} \iint \chi_a(r)\, \frac{r_<^L}{r_>^{L+1}}\, \chi_b(r')\, dr\, dr' .
```

It has a kink at r = r′. Inside each interval the integral up to r is done with the polynomial through the 16 points, so the kink does no
harm. From one interval to the next only ratios of radii are passed on, so no power overflows, even at large L.

A grid that you make yourself is used as a plain sum over its points. Near the diagonal, that is less exact.

## Where it is in the code

`src/foundation/bases.jl` has the functions (`_build_radial_coefficients`), `src/foundation/quadrature.jl` the grid, and `src/radial/` the matrices.
