# How a Cartesian basis is built

This page gives the whole construction in short. The pages behind the links have the details, and the
[notes for developers](../developer/index.md) follow the code.

## 1. A row of gausslets

A gausslet G is a fixed sum of Gaussians of equal width, a third of a step apart:

```math
G(x) = \frac{1}{\sqrt{2\pi}} \sum_k c_k \, e^{-(3x-k)^2/2}, \qquad c_{-k} = c_k .
```

The numbers ``c_k`` are chosen so that the functions ``G(x - i)`` of a row are orthonormal, and so that each one integrates smooth
functions like a point. `:G10`, the usual kind, does this for polynomials of high degree.

Near a nucleus the functions must be closer together. A map u(x) says at which place of the even row the point x lies. The stretched
functions are orthonormal again:

```math
g_i(x) = \sqrt{u'(x)}\; G(u(x) - i), \qquad \text{distance between neighbors at } x: \; 1/u'(x) .
```

For one atom with charge Z the map is ``u(x) = \sinh^{-1}(x/a)/s + x/T`` with ``a = d/s`` and ``s = \sqrt{Zd}``. Here d is `core_spacing` and T is
`tail_spacing`. For several nuclei the map has one such term for each.

A stretched Gaussian is no longer a Gaussian. The library takes a plain Gaussian of the local width in its place and makes the row
orthonormal again. Then every integral is one between Gaussians, and is done exactly.

## 2. The lattice

The products ``g_i(x)\,g_j(y)\,g_k(z)`` form a lattice in space. Their matrices are products of
[one-dimensional tables](cartesian_low_dimensional_operator_assembly.md). For the potential of a nucleus and for V, 1/r is written as a sum of 135
Gaussians, because a Gaussian of r is a product of three factors.

## 3. The shells

A lattice for H₂ easily has 13,000 functions. A cube around each nucleus is kept. Everything around it is divided into shells, and in each
shell the functions of the lattice are combined into fewer. [The shells](pqs_shell_construction.md) has the rules.

After this step a function ``\chi_f = \sum_i C_{if}\, G_i`` is a sum of lattice functions ``G_i``, all in one shell. It is still localized,
and ``w_f = \sum_i C_{if}\, w_i`` is its integral.

## 4. The residual Gaussians

Gaussians of an ordinary basis set are added at the nuclei. The gausslets are projected out of them, and what is left is made
orthonormal. See [Residual Gaussians](residual_gaussian_extension.md).

## 5. The repulsion between the electrons

```math
V_{fg} = \frac{1}{w_f\,w_g} \iint \frac{\chi_f(\mathbf r)\,\chi_g(\mathbf r')}{|\mathbf r-\mathbf r'|}\, d^3r\, d^3r' .
```

This is the *integral diagonal approximation*. It uses that ``\chi_f`` acts like a point: the density ``\chi_f\chi_g`` counts as ``\delta_{fg}\,\chi_f/w_f``.
[The Hamiltonian](ida_hamiltonian_and_counterpoise.md) shows how V is used.

## Rules for new constructions

**V belongs to the functions it was made for.** A one-electron matrix h changes with every change of the basis: ``C^T h C``. V does not. So the
construction mixes functions in three places only, and V is made afterwards:

- along a row, when it is made orthonormal again;
- inside one shell;
- among the residual Gaussians.

Never make all functions together orthonormal at the end. That would mix gausslets with each other and with Gaussians, and they would no longer
act like points.

**Two shells never overlap,** because each function of the lattice belongs to one shell only, and these functions are orthonormal. If two shells do
overlap, a list of functions is wrong. An orthogonalization would only hide it.

At the end all functions together are orthonormal, to better than 1e-7. The code checks this and stops if it is not so.

## Where it is in the code

| Step | File in `src` |
| :--- | :--- |
| rows and maps | `foundation/bases.jl`, `foundation/mappings.jl`, `ordinary/ordinary_pgdg.jl` |
| cubes, shells and slabs | `cartesian/cartesian_shellification/terminal_geometry.jl` |
| the functions of the shells | `cartesian/cartesian_final_basis_realization/` |
| residual Gaussians | `cartesian/cartesian_residual_gaussians/` |
| the public functions | `cartesian/cartesian_base_hamiltonian.jl` |
