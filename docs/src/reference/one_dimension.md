# Gausslets and rows of gausslets

The functions of one variable, from which all bases are made. The page [How a Cartesian basis is built](../algorithms/cartesian_ida_overview.md) explains them.
Lengths are in bohr, energies in hartree (Ha), and Gaussian exponents in bohr⁻². The examples on this page continue one another.

```jldoctest one_dimension
julia> using GaussletBases, LinearAlgebra

julia> stretch = AsinhMapping(c = 0.1, s = 0.2);

julia> row = build_basis(MappedUniformBasisSpec(:G10; count = 5, mapping = stretch));

julia> length(row)
5
```

## One gausslet

Use `basis[i]` for one function and `stencil(basis[i])` for its expansion.
`terms` gives the individual terms, each with a `coefficient` and a `primitive`.

```jldoctest one_dimension
julia> g = Gausslet(:G10; center = 1.0, spacing = 0.5);

julia> integral_weight(g) ≈ sqrt(0.5)                            # the root of the spacing
true

julia> sum(term.coefficient * term.primitive(1.2) for term in terms(stencil(g))) ≈ g(1.2)
true

julia> direct_value(g, 1.2) ≈ value(g, 1.2)                      # the same in one call
true
```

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

With a smooth function a gausslet integrates like a delta function at its center. So the method takes a potential only at the centers, as a
diagonal matrix, and an integral as a sum over the centers. Both are approximations. The exact matrix of x²/2 also has elements between
neighbors, here −0.018 Ha, but for smooth orbitals the energies are equally good. This is an oscillator with the exact energies 0.5, 1.5 and 2.5 Ha:

```jldoctest one_dimension
julia> even = build_basis(UniformBasisSpec(:G10; xmin = -8.0, xmax = 8.0, spacing = 0.5));

julia> kinetic = basis_representation(even).basis_matrices.kinetic;

julia> h = kinetic + Diagonal(centers(even) .^ 2 ./ 2);

julia> round.(eigvals(Symmetric(h))[1:3]; digits = 3) == [0.5, 1.5, 2.5]
true

julia> sum(integral_weights(even) .^ 2 .* exp.(-centers(even) .^ 2)) ≈ sqrt(pi)      # ∫ exp(-x²) dx
true

julia> centers(build_basis(basis_spec(even))) == centers(even)                       # a basis keeps its recipe
true
```

The functions on a half line vanish at 0. So only the odd states of the oscillator remain, and the lowest has 1.5 Ha:

```jldoctest one_dimension
julia> half = build_basis(HalfLineBasisSpec(:G10; xmax = 8.0));

julia> maximum(abs, evaluate_basis(half, [0.0])) < 1e-10
true

julia> h = basis_representation(half).basis_matrices.kinetic + Diagonal(centers(half) .^ 2 ./ 2);

julia> round(eigmin(Symmetric(h)); digits = 2)
1.5
```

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

A map u(x) stretches a row: neighbors at x are about 1/u′(x) apart.

```jldoctest one_dimension
julia> [uofx(stretch, x) for x in centers(row)] ≈ reference_centers(row) ≈ [-2, -1, 0, 1, 2]
true

julia> xofu(stretch, 1.0) ≈ centers(row)[4]
true

julia> molecule = fit_combined_invsqrt_mapping(centers = [-1.0, 1.0], core_ranges = [0.5, 0.3],
                                               target_spacings = [0.2, 0.1]);

julia> [1 / dudx(molecule, x) for x in (-1.0, 1.0)] ≈ [0.2, 0.1]      # the spacing at the two nuclei
true

julia> slope = (dudx(molecule, 0.5001) - dudx(molecule, 0.4999)) / 0.0002;

julia> isapprox(du2dx2(molecule, 0.5), slope; rtol = 1e-5)
true

julia> helium = white_lindsey_atomic_mapping(Z = 2.0, d = 0.15);

julia> round(1 / dudx(helium, 0.0); digits = 2)
0.15
```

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

```jldoctest one_dimension
julia> simple = PrimitiveSet1D([Gaussian(width = 1.0), Gaussian(center = 1.0, width = 1.0)]);

julia> factors = gaussian_factor_matrices(simple; exponents = [0.5, 2.0]);

julia> [A[1, 1] for A in factors] ≈ [sqrt(pi / (1 + ζ)) for ζ in [0.5, 2.0]]      # ∫ exp(-x²) exp(-ζx²) dx
true

julia> A = gaussian_factor_matrix(primitive_set(even); exponent = 0.5);           # exact, between Gaussians

julia> S = stencil_matrix(even);                                                  # φ_i = Σ_μ S[μ, i] p_μ

julia> S' * A * S ≈ contract_primitive_matrix(even, A) ≈ gaussian_factor_matrix(even; exponent = 0.5)
true
```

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
