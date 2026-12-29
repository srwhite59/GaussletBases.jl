# Bases and mappings

If you want the workflow first, start with:

- [First radial workflow](../tutorials/first_radial_workflow.md)
- [Recommended atomic setup](../howto/recommended_atomic_setup.md)
- [Example guide](../howto/example_guide.md)

## Small doctest

```jldoctest bases_and_mappings
julia> using GaussletBases

julia> basis = build_basis(MappedUniformBasisSpec(:G10; count = 5, mapping = AsinhMapping(c = 0.1, s = 0.2)));

julia> length(basis)
5
```

## Function and basis types

These types describe the primitive functions, stencils, and constructed bases
used by the tutorials. Use the recipes below for normal basis construction.

```@docs
AbstractFunction1D
AbstractPrimitiveFunction1D
AbstractBasisFunction1D
AbstractCoordinateMapping
AbstractBasisSpec
Gaussian
HalfLineGaussian
XGaussian
Distorted
GaussletFamily
Gausslet
MappedGausslet
BoundaryGausslet
RadialGausslet
StencilTerm
FunctionStencil
UniformBasis
MappedUniformBasis
HalfLineBasis
RadialBasis
RadialQuadratureGrid
```

## Expert representation inspection

Representation access follows the supported basis families documented by each
method; it is not a promise of a universal representation or metadata schema.

```@docs
PrimitiveSet1D
BasisMetadata1D
BasisRepresentation1D
basis_representation
primitive_set
primitives
stencil_matrix
moment_center
```

## Basis recipes and construction

```@docs
UniformBasisSpec
MappedUniformBasisSpec
HalfLineBasisSpec
RadialBasisSpec
recommended_xgaussians
build_basis
```

## Expert radial paper-parity prototype

`:paper_parity_g10_k6_x2` is the radial basis of *Radial Gausslets*, stored in
`data/radial/paper_parity_g10_k6_x2.jld2`. It is made from G10 gausslets at spacing 1: the odd
combinations for k = 1 to 24, the even ones for k = 0 to 6 and two x-Gaussians. One combination of the
even functions does not vanish at r = 0 and is taken out. That leaves 24 + 6 + 2 = 32 functions. They
were made orthonormal and localized with 77 digits, and none was left out.

With `rmax`, the plain gausslets for k = 25, 26, … follow, as in the paper. They do not reach r = 0, so
nothing is made orthogonal again. If `rmax` is small, the outermost of the 32 functions are left out.

The artifact-backed `RadialBoundaryPrototype` preserves one frozen boundary
construction for controlled comparisons. Its sole supported name is
`:paper_parity_g10_k6_x2`; `radial_boundary_prototype(name)` rejects any other
name, and `radial_boundary_prototype_names()` is not a registry/plugin
mechanism. Returned records and contained arrays are shared cached inspection
data and must be treated as read-only. The exact prototype widths
`0.09358986806` and `0.02357750369` differ from the rounded normal-route presets
`0.0936` and `0.0236`.

`build_basis(prototype; mapping=...)` realizes the frozen mapped prototype.
Supplying `rmax` uses the same extension as
`build_paper_parity_radial_basis`, whose default is
`rmax_count_policy=:legacy_strict_trim`. This is not a plugin registry, the
ordinary radial front door, or a complete paper-calculation reproduction.

```@docs
RadialBoundaryPrototype
radial_boundary_prototype
radial_boundary_prototype_names
build_paper_parity_radial_basis
```

## Coordinate mappings

```@docs
IdentityMapping
AsinhMapping
white_lindsey_atomic_mapping
fit_asinh_mapping_for_extent
fit_asinh_mapping_for_strength
```

## Evaluation and introspection

Mapping functions distinguish physical `x` from reference `u`; basis
introspection likewise separates physical and reference centers.
`integral_weights` returns basis-function integrals, not quadrature weights.
For Cartesian bases in three dimensions see also
[The functions of a Cartesian basis](atomic_and_ordinary.md#The-functions-of-a-Cartesian-basis,-and-your-own-potential).
`basis_metadata` is owner-specific; it promises no universal field schema,
concrete type, ownership, or copy behavior.

```@docs
uofx
xofu
dudx
du2dx2
basis_spec
family
mapping
centers
reference_centers
integral_weights
basis_metadata
```

## Function evaluation and stencils

Normal evaluation may use a specialized function method, while
`direct_value` evaluates the stored stencil representation. Derivatives and
centers use physical coordinates unless explicitly identified as reference.

```@docs
evaluate_basis
value
direct_value
derivative
center
reference_center
integral_weight
stencil
coefficients
terms
```

## Partitions and leaf-local layers

Treat returned vectors and records as read-only; block accessors instead return fresh `Float64` matrices.

```@docs
BasisBox1D
BasisPartition1D
basis_partition
boxes
box_indices
box_block
box_coupling
HierarchicalBasisBox1D
HierarchicalBasisPartition1D
hierarchical_partition
refine_partition
leaf_boxes
box_level
box_parent
box_children
LeafGaussianSpec1D
LeafLocalPGDG1D
build_leaf_pgdg
augment_leaf_pgdg
leaf_primitive_indices
primitive_origins
primitive_leaf_boxes
GlobalMappedPrimitiveLayer1D
build_global_mapped_primitive_layer
LeafBoxContraction1D
LeafBoxContractionLayer1D
contract_leaf_boxes
leaf_contractions
```

For the one-center atomic White-Lindsey-style path, the repo now exposes
`white_lindsey_atomic_mapping(Z=..., d=..., tail_spacing=...)` directly. This
route is `d`-driven: choose the physical core spacing `d` first, then resolve
any later `count` choice against that already-chosen map. Do not treat
`count -> s` as the front-door contract for this one-center atomic family.

The separate multi-center legacy `getmapping(...)` line remains a different
combined inverse-sqrt-density construction. In the repo that path corresponds
to `CombinedInvsqrtMapping`, not to the one-center atomic helper above.

The old one-dimensional COMX-cleaned hybrid constructor is intentionally
omitted from the public reference. It remains only as internal experimental
code for examples 29 and 30.

## Expert/experimental bond-aligned geometry inspection

This family provides inspection and visualization data for current bond-aligned
QW/nested geometry and provenance conventions. It does not construct or mutate
a basis or Hamiltonian. Nested payloads show compressed fixed centers; source
payloads show raw source-region points separately. Multi-object methods require
the same basis geometry where enforced. Treat returned records and vectors as
read-only inspection data, not as a general molecular-geometry API. It is not a
plotting framework or stable serialization format.

```@docs
bond_aligned_diatomic_geometry_payload
BondAlignedDiatomicGeometryPoint3D
BondAlignedDiatomicGeometryNucleus3D
BondAlignedDiatomicGeometryBox3D
BondAlignedDiatomicGeometryPayload3D
BondAlignedDiatomicGeometryPlaneSlice3D
bond_aligned_diatomic_source_geometry_payload
bond_aligned_diatomic_plane_slice
```

## Expert mapped and experimental PGDG construction

Mapped construction and PGDG prototypes have distinct method-specific
contracts; exposing their documentation does not promote experimental backends.

```@docs
CombinedInvsqrtMapping
fit_combined_invsqrt_mapping
MappedPGDGPrototype1D
MappedPGDGLocalized1D
mapped_pgdg_prototype
mapped_pgdg_localized
```

## Experimental positive-cubature sphere catalog

These opt-in weighted rules do not replace the default sphere-point collection.
Cached coordinates and weights must be treated as read-only.

```@docs
CubatureSpherePointSet
cubature_sphere_point_set_names
cubature_sphere_point_set
```
