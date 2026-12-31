"""
    CartesianRouteCore

Internal typed contract layer for Cartesian shellification, CPB lowering, and
retained-unit planning.

This module is intentionally not a public user API. It exists to keep the
Cartesian route code from becoming a flat collection of named-tuple fields. The
module defines small typed objects and constructors for the route concepts that
must remain distinct:

    parent geometry
        -> ShellificationRegion / OwnedSupport
        -> LoweringSource / CoordinateProductBox
        -> IntermediateRetainedSpace
        -> ShellRealization
        -> FinalRetainedUnit

Responsibilities:
- re-export Coordinate Product Box (CPB) primitives from `CartesianCPB` for
  compatibility with existing route code;
- represent shellification-owned support without confusing shells with CPBs;
- represent lowering sources for White--Lindsey and PQS routes;
- represent intermediate retained spaces and shell-realization plans;
- represent final retained units consumed by terminal realization.

Non-responsibilities:
- do not build numerical coefficient matrices;
- do not build Hamiltonian matrices;
- do not write artifacts;
- do not perform dense parent-space operator construction;
- do not encode route-driver report plumbing.

Important invariants:
- `B_outer \\ B_inner` is shell/owned support, not a CPB.
- White--Lindsey shell lowering may use facet/edge/corner CPBs.
- PQS shell lowering uses a filled source CPB plus boundary-mode selection and
  later shell realization.

Metadata policy:
- `metadata` fields are for diagnostics, provenance, labels, and transitional
  adapter notes.
- Required route semantics should be typed fields or constructor arguments, not
  hidden in metadata.
"""
module CartesianRouteCore

using ..CartesianCPB

const CoordinateProductBox = CartesianCPB.CoordinateProductBox
const cpb = CartesianCPB.cpb
# Export policy:
# These exports are internal-to-GaussletBases conveniences, not public package
# API. External package users should not rely on this module. Route-driver code
# may either import these names or call them as `CartesianRouteCore.name`.
#
export CoordinateProductBox,
       OwnedSupport,
       ShellificationRegion,
       LoweringSource,
       IntermediateRetainedSpace,
       ShellRealization,
       FinalRetainedUnit,
       cpb,
       complete_shell_support,
       shellification_region,
       lowering_source,
       pqs_filled_source_lowering,
       intermediate_retained_space,
       boundary_product_mode_count,
       shell_realization,
       trivial_shell_realization,
       pqs_shell_realization,
       final_retained_unit

# File organization:
#
# shellification_regions.jl
#     OwnedSupport and ShellificationRegion. Shells live here as owned support,
#     not as CPBs.
#
# lowering_sources.jl
#     Recipe-specific source CPBs for LW, PQS, direct, or future lowerings.
#
# retained_spaces.jl
#     IntermediateRetainedSpace, ShellRealization, FinalRetainedUnit.
include("shellification_regions.jl")
include("lowering_sources.jl")
include("retained_spaces.jl")

end # module CartesianRouteCore
