# Matrices from one-dimensional tables

The functions of the lattice are products, ``G_{abc} = g_a(x)\,g_b(y)\,g_c(z)``. So their matrices are products of small tables, one for each
direction. No integral over three dimensions is ever done.

## One electron

With the overlap S and the kinetic energy K of each direction:

```math
K_{3D} = K_x \otimes S_y \otimes S_z + S_x \otimes K_y \otimes S_z + S_x \otimes S_y \otimes K_z .
```

For the attraction to a nucleus, 1/r is written as a sum of Gaussians:

```math
\frac1r \approx \sum_\mu c_\mu\, e^{-\zeta_\mu r^2}, \qquad
U_A = -\sum_\mu c_\mu\; F^x_\mu \otimes F^y_\mu \otimes F^z_\mu, \qquad
(F^x_\mu)_{ab} = \int g_a(x)\, e^{-\zeta_\mu (x-x_A)^2}\, g_b(x)\, dx .
```

`coulomb_gaussian_expansion()` gives the 135 terms that the library uses. Its relative error is below 1e-12 between 1e-6 and 200 bohr. With `doacc = false` it gives
45 terms, which are faster and less exact. `U_A` is always for a charge of 1.

## Two electrons

The same sum of Gaussians gives the repulsion of two densities. For V the densities are the functions themselves, divided by their integrals:

```math
V_{abc,a'b'c'} = \sum_\mu c_\mu\; P^x_{\mu,aa'}\, P^y_{\mu,bb'}\, P^z_{\mu,cc'}, \qquad
P^x_{\mu,aa'} = \frac{1}{w_a w_{a'}} \iint g_a(x)\, e^{-\zeta_\mu (x-x')^2}\, g_{a'}(x')\, dx\, dx' .
```

## From the lattice to the basis

A function of the basis is ``\chi_f = \sum_i C_{if}\, G_i``, and its integral is ``w_f = \sum_i C_{if}\, w_i``. A one-electron matrix changes to
``C^T K C``. In V the integrals appear once more, because V is already divided by them:

```math
V_{fg} = \sum_{ij} \frac{C_{if}\, w_i}{w_f}\; V_{ij}\; \frac{w_j\, C_{jg}}{w_g} .
```

**Do not mix the two forms.** A V without the division contracts with C alone, a divided V with the factors ``w_i/w_f``. A wrong factor gives numbers
that look reasonable. See [Is V divided by the integrals?](@ref)

The sums run over one term μ and one direction at a time, so even a large lattice needs no large table.

## Where it is in the code

`pqs_terminal_one_body.jl` and `pqs_terminal_ida.jl` in `src/cartesian/cartesian_final_basis_realization/` make the matrices of the basis.
`src/cartesian/cartesian_gaussian_axis_integrals.jl` has the integrals of products of Gaussians.
