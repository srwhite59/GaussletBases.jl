# The Hamiltonian

```math
H = \sum_{ij\sigma} h_{ij}\, c^\dagger_{i\sigma} c_{j\sigma}
  + \tfrac12 \sum_{ij\sigma\sigma'} V_{ij}\, n_{i\sigma} \left(n_{j\sigma'} - \delta_{ij}\delta_{\sigma\sigma'}\right) + E_{\rm nuc} .
```

Two electrons of opposite spin in the same function i have the repulsion `V_ii`. One electron does not repel itself.

## One electron

```math
h = K + \sum_A Z_A U_A, \qquad
K_{ij} = \langle\chi_i|-\tfrac12\nabla^2|\chi_j\rangle, \qquad
(U_A)_{ij} = \langle\chi_i|-1/r_A|\chi_j\rangle .
```

The library keeps K and the matrix `U_A` of each nucleus apart, `U_A` for a charge of 1. `one_body_hamiltonian(ham)` puts them together.

## Two electrons

An integral over four basis functions is replaced by

```math
(ij|kl) \approx \delta_{ij}\,\delta_{kl}\,V_{ik} .
```

So for orbitals p, q, r, s with the coefficients C it is

```math
(pq|rs) = \sum_{ik} C_{ip} C_{iq}\, V_{ik}\, C_{kr} C_{ks} .
```

No table with four indices is ever stored. For Hartree–Fock with the density matrix D of each spin σ and the density n of both spins:

```math
F_\sigma = h + \mathrm{diag}(V n) - V \circ D_\sigma ,
```

where ∘ multiplies element by element.

**V does not change like h if you change the functions.** The formula above is right for orbitals. For *new basis functions* made from the old
ones see [V between new functions](@ref).

## Counterpoise

Two atoms in one basis help each other: each uses the functions at the other. A binding energy is less wrong if the atoms are
computed in the basis of the molecule too. For that, only the weight w of each nucleus changes:

```math
h(w) = K + \sum_A w_A Z_A U_A, \qquad E_{\rm nuc}(w) = \sum_{A<B} \frac{w_A Z_A\, w_B Z_B}{|R_A - R_B|} .
```

```julia
one_body_hamiltonian(ham; center_weights = [1, 0])   # the first atom, in the basis of both
nuclear_repulsion(ham; center_weights = [1, 0])
```

K and V stay the same. The number of electrons is your choice. The weights do not change it.

## In a file

`write_cartesian_ida_hamiltonian(path, ham)` stores K, all `U_A`, V, the charges, the positions and the numbers of electrons. The nuclear
repulsion is not in the file, because it follows from these. With the setting `hamfile = path`, `cartesian_base_hamiltonian` also writes how
the basis was made. The note [Files](../developer/notes/file_formats.md) lists all entries.

## Where it is in the code

`src/cartesian/cartesian_ida_hamiltonian.jl` has the object and its files. In `src/cartesian/cartesian_final_basis_realization/`,
`pqs_terminal_one_body.jl` makes K and `U_A`, and `pqs_terminal_ida.jl` makes V.
