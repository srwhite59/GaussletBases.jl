# The exchange matrix of an atom

This page is about [`exchange_matrix`](@ref) for atoms in spherical harmonics. An orbital is a radial function a times a harmonic α = (l, m).

The radial functions act like points, so the repulsion has a radial matrix ``R^L_{ab}`` for each multipole L. The harmonics keep all four indices,
in ``Q_L(\alpha,\alpha',\beta,\beta')``. For the density matrix D of one spin the exchange matrix is

```math
K_{a\alpha,\,b\beta} = \sum_{L\alpha'\beta'} R^L_{ab}\; Q_L(\alpha,\alpha',\beta',\beta)\; D_{a\alpha',\,b\beta'} .
```

Unlike the Coulomb matrix J, which needs only the parts of D with a = b, K needs D for all pairs a, b.

**Which terms are not zero.** In this sum β′ stands before β. So a term is zero unless

```math
m_\alpha - m_{\alpha'} = m_\beta - m_{\beta'} , \qquad\text{that is}\qquad m_\alpha - m_\beta = m_{\alpha'} - m_{\beta'} .
```

So the pairs (α, β) fall into groups with the same difference of m, and the code sums over one group at a time. The Coulomb matrix has other
groups. With those, the exchange would keep only one partner for a p or d orbital.

**A test for new code:** the exchange energy of a filled shell must be the same for all its orbitals. A p orbital has 3 partners and a d orbital 5.

The Fock matrix is ``F = h + J - K``.

## Where it is in the code

`src/atomic/atomic_ida_exchange.jl` has the sum, and `src/atomic/atomic_angular_sectors.jl` makes the groups. The program
[`examples/20_atomic_ida_exchange.jl`](https://github.com/srwhite59/GaussletBases.jl/blob/main/examples/20_atomic_ida_exchange.jl) compares the result with the plain
sum over all terms.
