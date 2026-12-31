# Faces of a shell

**This page describes how older nested bases contract the faces of a shell.** For new work use the [present
construction](cartesian_ida_overview.md). The steps are numbered because comments in the code name the numbers.

## Pseudocode

1. Start from one finalized Cartesian fixed line.
   In the current repo this means the finalized QW-PGDG fixed line used as the
   parent line for later atomic nesting work.
   Code: `src/ordinary/ordinary_mapped_backends.jl`,
   `src/ordinary/ordinary_qw_operator_assembly.jl`

2. Choose one one-dimensional interval on that fixed line.
   The first primitive is local, not global: one interval of finalized parent
   functions that will be compressed into a smaller side space.
   Code: `src/cartesian/cartesian_nested_faces.jl`

3. Build one local `doside` contraction on that interval.
   The retained span is not an arbitrary truncation. It is the low-order local
   coordinate content of the interval.
   Code: `src/cartesian/cartesian_nested_faces.jl`
   Legacy model:
   `GaussletModules/PureGaussianGausslet.jl` `getsideu(...)`, `getside(...)`

4. Form the retained side space by the legacy local moment/coordinate rule.
   In the current pattern:
   - start from local weights
   - build directions by repeated multiplication by the local coordinate
   - orthogonalize in the local metric
   - diagonalize the projected local coordinate operator
   - sign-fix with the local weights
   Code: `src/cartesian/cartesian_nested_faces.jl`

5. Build one tangential face product from those side spaces.
   For one rectangular face:
   - contract the first tangential interval with `doside`
   - contract the second tangential interval with `doside`
   - take the product of the two retained side spaces
   Code: `src/cartesian/cartesian_nested_faces.jl`

6. Restrict to face interiors so different faces remain disjoint.
   The first primitive shell language already depends on disjoint support
   between opposite or neighboring faces.
   Code: `src/cartesian/cartesian_nested_faces.jl`

7. Assemble the first shell packet from those face pieces.
   The shell packet carries:
   - one shell coefficient map
   - shell overlap
   - one-body packet pieces
   - retained Gaussian-factor and pair-factor sums
   Code: `src/cartesian/cartesian_nested_faces.jl`

8. Stop at the first shell packet.
   This page is only the primitive page:
   - `doside`
   - tangential face products
   - first shell packet

## References

`GaussletModules/PureGaussianGausslet.jl` and its `getsideu`/`getside` family
identify private historical implementations, not shipped dependencies or
prerequisites to package use. Use the current-repository code pointers in the
pseudocode above for implementation details; the legacy references retain
scientific provenance only.

- Legacy primitive model: `GaussletModules/PureGaussianGausslet.jl`
  - `getsideu(...)`
  - `getside(...)`
  - `getsidexyznew(...)`
  - face branches around the `x-y face`, `x-z face`, and `y-z face` code

## Implementation Notes

Recommended code-comment style:

```julia
# Alg Nested-Face step 3: Build a local 1D doside contraction on one interval.
# See docs/src/algorithms/cartesian_nested_face_construction.md.
```
