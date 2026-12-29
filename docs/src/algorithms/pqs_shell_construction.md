# The shells

This page says how the lattice around the nuclei is divided, and how each part is contracted. It follows *Nested gausslet basis sets*
([paper](https://doi.org/10.1063/5.0180092)) and *Projected q-Shells for Nested Gausslet Bases* ([arXiv](https://arxiv.org/abs/2608.28005)).

Three words: a *site* is one function of the lattice. A shell is one site thick. n is the number of functions along the edge of a shell, the setting
`ns`.

## Dividing the lattice

1. **A cube around each nucleus,** with n sites along each edge, or n + 1 if n is even. Its functions are kept as they are.
2. **Two nuclei.** If fewer than n sites lie between the two cubes, the smallest box around both is kept as a whole. Otherwise each nucleus gets
   shells of its own, until they meet. If a layer of sites is left between them, it becomes a slab.
3. **Shells around everything,** one after the other, up to the end of the lattice.
4. **Slabs** fill what is left at the ends of the lattice.

Every site belongs to exactly one of these parts, and the code checks this.

For two nuclei a shell must also grow along the bond. Seen from a nucleus, the edge of the end face should lie at most 45 degrees off
the axis. Slabs are added at the ends until this holds.

## The functions of an interval

The functions of an interval of a row are combined into q new ones, which can still represent every polynomial up to degree q − 1 there. Then
these q are turned among each other until the matrix of x is diagonal. So each one is localized at a point again. Shells and slabs are made of
products of such functions.

## Projected q-shells

1. Contract the whole box that the shell encloses, not only the shell, to q functions along each edge, with q = n. This gives q × q × q
   products.
2. Keep the products with a first or last function in at least one direction. These are the outer ones.
3. Cut each one off to the sites of the shell. Call the result Y.
4. Make them orthonormal inside the shell: ``B = Y\,(Y^T Y)^{-1/2}``.

This gives n³ − (n − 2)³ functions, for example 98 for n = 5. A shell around two nuclei takes L functions along the bond instead of q.
L is chosen so that seen from the nearest nucleus neighbors are about as far apart in angle as in a cube.

## White–Lindsey shells

The shell is cut into 6 faces, 12 edges and 8 corners. With q = n − 2, a face gets the q × q products of two contracted intervals, an edge q
functions, and a corner stays as it is. This gives 6q² + 12q + 8 functions, the same number as above.

The two kinds have the same shells and the same number of functions. For equal n the projected shells give smaller errors.

## Two things to know

- **Do not contract the cube at the nucleus.** In a test for one electron in He, with 589 contracted gausslets and the s Gaussians of cc-pVTZ, the
  5 × 5 × 5 functions at the nucleus were replaced by 4 × 4 × 4 or 3 × 3 × 3 contracted ones. The energy rose by 27 mHa, and only 61 or 98 functions
  were saved. Both gave the same energy, because the fourth function on each axis is odd about the nucleus and a 1s orbital does not use it.
- **The nuclei can be too far apart for the box.** If the box is narrow across the bond, the shells around each nucleus reach its sides before they
  meet. The middle would then need a contracted box, which the code cannot build. The call stops and says so.

## Where it is in the code

`src/cartesian/cartesian_shellification/terminal_geometry.jl` divides the lattice. `pqs_terminal_basis_realization.jl` and
`white_lindsey_terminal_basis_realization.jl` in `src/cartesian/cartesian_final_basis_realization/` make the functions. The note
[Shells and the final basis](../developer/notes/shells_and_final_basis.md) follows them step by step.
