# Maps for two atoms

The older function `bond_aligned_homonuclear_qw_basis` implements the case of two like atoms.
For unlike atoms and chains, see the [present construction](cartesian_ida_overview.md).
The numbers below identify steps in the source.

## Pseudocode

1. Put two like atoms on one axis. See also
   [the choice of boxes](cartesian_nested_diatomic_box_policy.md).

2. Keep the coordinate-slicing assumption.
   The molecular 3D basis still comes from three one-dimensional mappings:
   - one mapping on the distinguished molecular axis
   - one mapping on the first transverse axis
   - one mapping on the second transverse axis
   The rectangular tensor-product grid is retained; this is the point of
   contact with later box shrinkage and splitting.
   Historical support:
   - `QiuWhite_source.tex`
   - `PureGaussianGausslet.PGGbackbone3D(...)`

3. Define the target local core spacing as the primary physical constraint.
   The mapping policy should be written in terms of the desired local physical
   spacing at each nucleus, not only in terms of internal map parameters.
   For the first homonuclear diatomic pass:
   - use one common target local spacing `d_core`
   Historical support:
   - the paper states that the spacing at each nucleus should stay at the
     intended local core spacing
   - the legacy `PGGbackbone3D(...)` path uses `coresp` as that target spacing

4. On the bond axis, use a combined multi-center one-dimensional mapping.
   The bond-axis mapping density is the sum of atomic contributions, with one
   contribution per nucleus on that axis, plus an asymptotic constant tail
   density.
   The mapping must satisfy:
   - monotone increasing `u(z)`
   - asymptotic tail spacing set by the chosen far-field density / width
   - local spacing at each nucleus equal to the requested `d_core`
   - for the first homonuclear diatomic case, symmetry about the bond midpoint
     with the same target local spacing at both nuclei
   Historical support:
   - the paper explicitly says the molecular mapping density is the sum of the
     atomic ones, with a slight modification
   - `CoordinateMapping.getmapping(...)` builds exactly such a combined
     multi-center mapping from per-center contributions

5. Record the legacy implementation-facing rule on the bond axis.
   In the old PGDG line:
   - `getNGgaussletonly(...)` gathers the unique nuclear coordinates on each
     Cartesian axis
   - `PGGbackbone3D(...)` builds one backbone per axis
   - on a multi-center axis it calls `getmapping(...)`
   - `getmapping(...)` solves for a combined inverse-sqrt-density mapping whose
     local density at each nucleus matches the requested local spacing
   - `alignAtoms!(...)` then rescales the mapping so the nuclei sit close to
     integer `u`-grid locations
   Historical support:
   - `CoordinateMapping.jl`
   - `PureGaussianGausslet.jl`

6. On the transverse axes of a bond-aligned diatomic, use a single-center
   atomic-style mapping at the shared transverse coordinate.
   For a bond aligned with `z`, both nuclei share the same `x = 0` and `y = 0`
   projection. This shared projection is exactly why the first repo policy does
   **not** build a separate multi-center transverse mapping.
   Instead:
   - use one atomic-style transverse map centered at the shared transverse
     coordinate
   - choose its local target spacing from the same atomic core-spacing policy
   - if the nuclei do not share the same transverse projection, that geometry
     is out of scope for this first page and should not be forced into this
     policy
   Historical support:
   - the paper says that for a linear chain only the chain direction needs the
     multi-center adjustment

7. For chains use `cartesian_collinear_working_basis`.

8. Keep the first repo implementation close to the legacy combined
   inverse-sqrt-density style on the bond axis.
   The first modern implementation should not invent a qualitatively different
   multi-center family if the goal is to reproduce the old policy faithfully.
   The preferred first target is therefore:
   - a combined smooth one-dimensional molecular mapping on the bond axis
   - with the same conceptual ingredients as the old `getmapping(...)`
     inverse-sqrt construction
   A fitted surrogate family is acceptable only if it preserves the same
   implementation-facing constraints:
   - local spacing at each nucleus
   - monotonicity
   - asymptotic tail spacing
   - smoothness good enough for the current mapped Cartesian basis machinery

9. Treat `alignAtoms!` as historical guidance, not a mandatory public API.
   The old line used `alignAtoms!(...)` as a further normalization/alignment
   step after building the combined bond-axis map. For the new repo, the key
   requirement is the resulting grid geometry:
   - nuclei should land close to stable parent-grid locations
   - the mapping should be reproducible and explicit
   The new code may realize that through a direct construction or a later
   alignment pass, but it should preserve the same practical effect.

10. Stop before arbitrary non-linear molecular distortion policies.
    This page does not settle:
    - bent molecules
    - axis-dependent splits without one distinguished molecular axis
    - general multi-center 3D distortion beyond coordinate-slicing
    Those need a different geometry language and should not be folded into this
    first diatomic policy.

## References

The GaussletModules/PureGaussianGausslet mapping code, `PGGbackbone3D`, and
`alignAtoms!` identify private historical implementations, not shipped
dependencies or prerequisites to package use. For current-repository entry
points, use the Code Pointers in the companion box-policy page below; the
historical references preserve the origin of the mapping policy.

- Companion geometry page:
  [Cartesian nested diatomic box policy](cartesian_nested_diatomic_box_policy.md)
- Historical provenance:
  - canonical Qiu-White source manuscript
  - legacy GaussletModules coordinate-mapping implementation
  - legacy GaussletModules pure-Gaussian-gausslet implementation
  - nested PGDG 3D family-map review
  - White-Lindsey run-provenance review
