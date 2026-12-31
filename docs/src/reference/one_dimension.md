# Gausslets and rows of gausslets

The functions of one variable, from which all bases are made. The page [How a Cartesian basis is built](../algorithms/cartesian_ida_overview.md) explains them.

```jldoctest one_dimension
julia> using GaussletBases

julia> stretch = AsinhMapping(c = 0.1, s = 0.2);

julia> row = build_basis(MappedUniformBasisSpec(:G10; count = 5, mapping = stretch));

julia> length(row)
5
```

## One gausslet

Use `basis[i]` for one function and `stencil(basis[i])` for its expansion.
`terms` gives the individual terms, each with a `coefficient` and a `primitive`.

```@docs
Gausslet
GaussletFamily
value
derivative
center
integral_weight
stencil
coefficients
terms
primitives
direct_value
reference_center
moment_center
```

## A row of gausslets

A `…Spec` is the recipe, and `build_basis` makes the functions. `centers`, `integral_weights` and `evaluate_basis` also work for the
[Cartesian bases](molecules.md) in three dimensions.

```@docs
build_basis
UniformBasisSpec
MappedUniformBasisSpec
HalfLineBasisSpec
UniformBasis
MappedUniformBasis
HalfLineBasis
evaluate_basis
centers
reference_centers
integral_weights
basis_spec
family
mapping
basis_diagnostics
```

## Maps

A map u(x) stretches a row: neighbors at x are 1/u′(x) apart.

```@docs
AsinhMapping
IdentityMapping
CombinedInvsqrtMapping
white_lindsey_atomic_mapping
fit_asinh_mapping_for_extent
fit_asinh_mapping_for_strength
fit_combined_invsqrt_mapping
uofx
xofu
dudx
du2dx2
```

## The Gaussians inside

Every function here is a sum of simple ones, mostly Gaussians. These calls show them, and make matrices of the basis from matrices of the
simple functions.

```@docs
basis_representation
BasisRepresentation1D
BasisMetadata1D
basis_metadata
primitive_set
PrimitiveSet1D
stencil_matrix
contract_primitive_matrix
position_matrix
gaussian_factor_matrix
gaussian_factor_matrices
Gaussian
HalfLineGaussian
XGaussian
Distorted
RadialGausslet
```

## General types

```@docs
AbstractFunction1D
AbstractPrimitiveFunction1D
AbstractBasisFunction1D
AbstractCoordinateMapping
AbstractBasisSpec
```
