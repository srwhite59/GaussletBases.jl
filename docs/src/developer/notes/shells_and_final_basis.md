This note explains code that has no comments yet. It goes when the comments are written.

# Shells and the final basis

The code starts from all products of mapped gausslets in x, y and z, the *parent lattice*. It contracts them into a much
smaller basis. A small box of parent functions around each nucleus stays as it is. Shells surround the boxes. This note
follows the code for one atom, two atoms and a row of atoms. For the method, read
[The shells](../../algorithms/pqs_shell_construction.md) and
[Molecules and chains](../../manual/molecules.md).

`terminal_geometry.jl` is in `src/cartesian/cartesian_shellification/`. The files `pqs_terminal_*.jl`,
`terminal_face_product_blocks.jl` and `white_lindsey_terminal_basis_realization.jl` are in
`src/cartesian/cartesian_final_basis_realization/`. Other paths start at `src/cartesian/` unless they begin with `src/`.

## Words

- *Site*: one function G\_i of the parent lattice, or its place.
- *Region*: a set of sites. It is a core box, a shell one site thick, or a *slab*, a stack of flat layers.
- *Block*: the final functions of a region or of a part of it. A *direct* block keeps the parent functions as they are.
- n\_s (`ns`): the number of functions along a shell edge. PQS contracts with q = n\_s, White–Lindsey with q = n\_s − 2.
- *Contraction*: the COMX functions of the paper on an interval of one axis.

In the code, *terminal* means final, *support* the sites of a block, *doside* a contraction, *source modes* the products
in the full box of a shell, and *retained* kept. *Lowering* chooses a contraction for a region, and *realization* makes
its matrix. A *stratum* is a face, an edge or a corner.

## Order of the steps

`cartesian_base_working_basis` (`cartesian_base_hamiltonian.jl`) runs these steps for one atom or two atoms:

1. `cartesian_parent` (`pqs_source_box_route_driver_helpers.jl`) makes the three axes.
2. `raw_terminal_geometry` (`terminal_geometry.jl`) divides the sites into regions (Sections 3 to 5).
3. `_shell_shapes` (`pqs_source_box_route_driver_helpers.jl`) chooses the three orders for each shell. A core keeps
   every site. A slab has two orders, both n\_s, and keeps every layer.
4. `_terminal_basis` (`pqs_terminal_basis_realization.jl`) builds the blocks in that order. It records which region
   each block came from. The region table and the labels in the file follow this same order.

`cartesian_base_hamiltonian` then adds the operators.

## 1. The parent lattice

Each axis carries the gausslets of the papers, G̃\_i(x) = √u′(x) G(u(x) − i). For one atom at the origin the map is

    u(x) = (1/s) sinh⁻¹(x/a) + x/T,    s = √(Z d),    a = d/s.

d is `core_spacing`, and T is `tail_spacing` (default 10 bohr). `s_factor` multiplies s, and for a molecule it also divides
each a\_A. The spacing at the nucleus is (1/d + 1/T)⁻¹, slightly below d (`white_lindsey_atomic_mapping`,
`src/foundation/mappings.jl`). For a molecule,

    u(x) = x/T + Σ_A β_A sinh⁻¹((x − x_A)/a_A),    a_A = √(d/Z_A),    u′(x_A) = 1/d.

Unlike nuclei can have different d. The last condition fixes the β\_A of each axis, so here the spacing at a nucleus is exactly d
(`fit_combined_invsqrt_mapping`, same file). Nuclei with the same coordinate share one term, with the smallest a.

The axis has 2⌈u/h⌉ + 1 sites. Here u is the larger of |u(x\_max)| and |u(−x\_max)|, which differ along the bond of unlike nuclei, and h is
`reference_spacing`, usually 1. An atom has at least n\_s sites, or n\_s + 1 if n\_s is even. x\_max is `radius` for an atom. For two atoms it is `xmax_parallel` along the bond
and `xmax_transverse` across it, both measured from the middle of the molecule. So let `xmax_parallel` include half the
bond. The term x/T is measured from there too, so the lattice moves along with the molecule.

The code replaces each distorted Gaussian by a plain one with the local width and makes the axis orthonormal again
(`GaussletBases.mapped_pgdg_localized`, `src/ordinary/ordinary_pgdg.jl`; see
[How a Cartesian basis is built](../../algorithms/cartesian_ida_overview.md)). So all 1D integrals are analytic. The nearest
site stands for a nucleus when the code lays out the boxes. The potential uses the true position.

## 2. The contraction of one axis

On an interval the code takes the q combinations that span

    w, x w, …, x^(q−1) w,

where w is the vector of the integrals w\_i = ∫ G\_i and x the position matrix on the interval. These are the polynomials
up to degree q − 1. The code makes them orthonormal, diagonalizes x, orders them by their centers, and gives each a
positive integral (`_nested_doside_1d`, `cartesian_nested_faces.jl`).

## 3. One atom

The core box is a cube of n\_s sites per side around the nucleus, or n\_s + 1 if n\_s is even. It is direct. Shells one
site thick surround it, up to the end of the lattice, which is a cube too (`grow_single_atom!`). This function and those
named in Sections 4 and 5 are inside `raw_terminal_geometry`.

## 4. Two atoms

Both atoms get the same core box. The *gap* is the number of sites on the bond between the two boxes (`grow_diatomic!`).

- *Gap smaller than n\_s:* the smallest box around both becomes one direct *contact core*.
- *Otherwise* each atom gets its own shells, in step, until the gap is 0 or 1. Layers that are left between them become
  *midpoint slabs*, each one layer thick (`push_central_gap_regions!`).

Then *shared shells* grow around both atoms until one would leave the lattice (`grow_shared_molecular_shells!`). After
each shell the 45-degree rule may lengthen the box. The rest of the lattice becomes *outer slabs*
(`push_diatomic_outer_remainder!`). Every site belongs to exactly one region, and the code checks this.

Beyond a light atom the spacing of the lattice is wider than beyond a heavy one. So for two unlike atoms the shells reach the
side of the light atom first, and several layers are left over at the other sides. The box then goes on by one layer at a time on
the sides that have room, and each new layer on a side is an outer slab (`outer_by_layer`). One slab for everything left over at a side
would be worse: all its layers would cover the whole width of the lattice with n\_s × n\_s functions, also the ones close to the nuclei. In NeH with n\_s = 5,
2s and 2p levels of a charge of 1 at one of the nuclei would then be 1 to 12 mHa too high, and they are 0.6 to 5 mHa too high with single layers. For two
equal atoms with the same `padding` on all sides and the usual settings there is at most one layer, so both ways give the same. With `xmax_parallel` and `xmax_transverse` two equal atoms
still get one slab, as in the earlier releases.

One case fails. In a narrow lattice with a long bond, the side of the lattice stops the atoms' shells while the gap is
still n\_s or more. Then the run stops with the message that the nuclei are too far apart for this box.
With n\_s = 5, d = 0.3, T = 2.8 and 10 bohr sideways, this starts at a bond of about 28 bohr.

## 5. The 45-degree rule

t is the smallest distance from the bond axis to a side face of the new box. A face lies half a local spacing outside
the last site. The code moves each end of the box outward until its end face is at least t beyond the nucleus at that
end (`angular_target_box`). Seen from that nucleus, the middle of an edge of the end face is then at most 45 degrees off
the bond axis. The rule leaves the layers that later shells need, and it works only along z. The added layers become
*extension slabs* of at most n\_s layers (`push_angular_z_extension_slabs!`). The next shell starts from the longer box.

## 6. Slabs

Each layer gets n\_s × n\_s functions: products of two contractions in its plane. Nothing is contracted across the layers.
PQS and White–Lindsey bases use the same slabs (`_terminal_compact_thin_slab_block`, `terminal_face_product_blocks.jl`).

## 7. A PQS shell

    Y = Q C P,    B = Y (YᵀY)^(−1/2).

C holds the products of three contractions over the full outer box of the shell, not over the shell alone. P picks the
products with at least one edge function, the first or last function on some axis. Q keeps only their values on the
sites of the shell. The inverse square root makes the block orthonormal. Each function then gets a positive integral
(`_shell_seed`, `_realize_shell`, `pqs_terminal_basis_realization.jl`).

A shell around one atom has n\_s × n\_s × n\_s products in its box. A shared shell has n\_s × n\_s × L. So has a shell around one of
two atoms if its box is more than three times as long as wide (`long_and_thin`). That happens around a light atom next to a much
heavier one, because the lattice across the bond is as fine as the heavy atom needs it. In BH with n\_s = 5 the 1s level of
hydrogen, alone in the gausslets of the molecule, is 0.8 mHa too high with this rule and 10.8 mHa without it. In LiH the boxes stay
below three times, so its shells have n\_s functions along each edge. The code chooses L by equal angles
(`_shell_source_dimensions`, `cartesian_nested_diatomic.jl`):

- The *angle step* of two neighboring centers is their distance divided by the distance from their midpoint to the
  nearest nucleus. The code takes it along the four edges of the outer box that are parallel to the bond.
- The reference is a centered cube. Its side is the smallest width of the box, with n\_s equally spaced points.
- L − 2 is the smallest number, from n\_s − 2 up, whose steps all lie between 1.4 times the smallest and 1.4 times the
  largest step of the reference. The setting `angular_resolution_scale` takes the place of 1.4. The centers are those
  of a contraction of the interval without its two end layers.
- If no number fits, only the upper limit counts. If that fails too, the code takes every site.

The same rule sets the numbers for x and y. They are normally n\_s, but the outermost shells can get n\_s + 1. The field
`source_mode_shape` of `terminal_due_diligence` shows them.

## 8. A White–Lindsey shell

White and Lindsey cut the same shell into 6 faces, 12 edges and 8 corners that share no sites. Each is its own block.
The code lists them in this order (`_wl_shell_boxes`). A face gets (n\_s − 2)² products of two contractions, an edge
n\_s − 2 functions, and a corner one. Along the bond of a shared shell, L − 2 replaces n\_s − 2. The pieces are
orthonormal from the start. The regions, L and the numbers of
functions are the same as for PQS (`_wl_boundary_stratum_block`, `white_lindsey_terminal_basis_realization.jl`).

## 9. The counts

| Region | Functions |
| :--- | :--- |
| core box | its number of sites |
| shell of n\_s × n\_s × n\_s products | n\_s³ − (n\_s − 2)³ |
| shell of n\_s × n\_s × L products | n\_s² L − (n\_s − 2)² (L − 2) |
| slab | n\_s² for each layer |

Example: H₂⁺ at R = 2 bohr with d = 0.3, T = 2.8, n\_s = 5 and a lattice that reaches 10 bohr beyond the nuclei (Table I
of the PQS paper). The lattice has 21 × 21 × 29 = 12,789 sites. The basis has 1,285 functions: 275 in the contact core
of 5 × 5 × 11 sites, 960 in eight shared shells, and 50 in two extension slabs of one layer (Section 5), which are added
after the first shell. The table also has 923 functions for n\_s = 4 and 1,999 for n\_s = 6. There the outermost shells start
from (n\_s + 1)³ products, so the formulas with n\_s do not give these numbers.

## 10. Why blocks do not overlap

Every site belongs to exactly one block, and the parent functions are orthonormal. So functions of different blocks are
orthogonal from the start. Only the functions inside a PQS shell need the inverse square root. An overlap between blocks
would mean a wrong list of sites, and a repair would hide the error. For one or two atoms the code counts the sites in each region
and stops if a site appears twice or is missing. For rows and rectangles it does not check this. It never computes overlaps between blocks. `max_cross_overlap` in the result is always 0.

## 11. The final functions and the operators

    χ_f = Σ_i C_if G_i,    w_f = Σ_i C_if w_i.

The result, a `CartesianTerminalBasisRealization`, holds for each block its sites, the matrix C on them, and its range
of columns. No matrix covers the whole lattice. One-electron operators are products of three 1D matrices, or sums of
them for 1/r. `assemble_terminal_product_operator!` and `_accumulate_terminal_gaussian_sum!`
(`pqs_terminal_one_body.jl`) contract these for each pair of blocks, so operators do connect blocks. The interaction is

    V_ff' = Σ_ij C_if C_jf' ∬ G_i(r) G_j(r') / |r − r'| / (w_f w_f')

(`assemble_terminal_ida_interaction!`, `pqs_terminal_ida.jl`). See
[How a Cartesian basis is built](../../algorithms/cartesian_ida_overview.md) and
[Matrices from one-dimensional tables](../../algorithms/cartesian_low_dimensional_operator_assembly.md).

## 12. A row of atoms

`cartesian_collinear_working_basis` (`cartesian_base_hamiltonian.jl`) takes any number of nuclei on the z axis, with any
positive charges. It makes only PQS shells (`_collinear_terminal_geometry`, `terminal_geometry.jl`;
`_collinear_terminal_basis`, `pqs_source_box_route_driver_helpers.jl`). Its rules differ from those for two atoms:

- Core boxes that share sites become one direct box. All others stay separate, however small the gap.
- All boxes grow together. Boxes that would share sites after a step merge, and the sites between them stay direct.
- Growth stops when any box would leave the lattice. The sites between the final boxes stay direct.
- There is no 45-degree rule, and outer slabs may have any thickness.
- The angle rule sets L for every shell, also around a single atom.

Each nucleus can have its own spacing along the row (`core_spacing`) and across it (`transverse_spacing`), where the smallest
one counts for all. With the option `q` the code sets the usual spacing for each charge, core boxes of q or q + 1 sites per side,
q × q × L products for a shell, T = 2.8, and a lattice that reaches 10 bohr beyond the outer nuclei. For the nuclei and settings of
the example above, a row has 1,157 functions, not 1,285. `cartesian_collinear_operators` returns the matrices. Rows have no file
format.

## 13. What the saved file says

[Files](file_formats.md) lists all groups of a saved Hamiltonian. About the basis it holds for each function its region
and its center. It names the atom only for one-atom bases and residual Gaussians. For PQS cores and shells it also holds
the outer box and the products of Section 7 that the functions come from. Slabs and White–Lindsey bases have no such
list. The file does not hold C, but it names everything that the basis is made from. Files of version 0.2.1 with residual
Gaussians lack two of these numbers, see [Files](file_formats.md).
(`_cartesian_write_hamiltonian_manifest`, `cartesian_base_hamiltonian.jl`.)

## 14. Checks that stop a run

- The box does not suit the shells. A core box does not fit into the lattice ("the box is too small"), the nuclei are too
  far apart for this box (Section 4), or, with `xmax_parallel` and `xmax_transverse`, an outer slab would be thicker than n\_s,
  because the lattice is much longer in one direction than in the others. The message says which, and what to change.
- d is not smaller than T, or a β\_A is not positive.
- A site is covered twice or not at all (checked for one or two atoms only), or a block is not orthonormal to 1e-8 (1e-10 for a row).
- An interval has fewer sites than functions, or an integral w\_f is 1e-12 or smaller.

The code does not look at the eigenvalues of YᵀY themselves. A tiny one shows up as a block that is not orthonormal.

## 15. Rarely used parts

`source_mode_overrides`, an option of `cartesian_base_working_basis`, sets another n\_s for chosen shells of two atoms
(PQS only). The field `terminal_due_diligence` of its result is a table of the regions with their sizes. The private
`_matched_h4_terminal_bases` (`pqs_source_box_route_driver_helpers.jl`) builds four hydrogens in a rectangle, as PQS and
as White–Lindsey basis on one lattice. `src/ordinary/sliced_hydrogen_chain.jl` is separate code without shells. Its
functions are g\_i(z) φ\_i(x, y), a gausslet along the chain times one transverse function. φ\_i is the leading eigenvector
of the density of the atoms' Gaussians in the plane z = z\_i.
