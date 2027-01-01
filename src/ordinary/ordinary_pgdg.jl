"""
    MappedPGDGPrototype1D

Prototype one-dimensional pure-Gaussian approximation to a
`MappedUniformBasis`.

The idea is the same as in the older PGDG work: replace each explicitly
distorted primitive

```text
g(u(x)) * sqrt(du/dx)
```

by a locally matched plain Gaussian in physical space. The local amplitude
`sqrt(du/dx)` is folded into the contraction matrix, so the resulting primitive
layer can reuse the analytic Gaussian matrix builders already present in the
package.
"""
struct MappedPGDGPrototype1D
    source_basis::MappedUniformBasis
    primitive_layer::PrimitiveSet1D
    coefficient_matrix::Matrix{Float64}
end

"""
    MappedPGDGLocalized1D

Experimental post-cleanup / COMX-localized follow-on to
`MappedPGDGPrototype1D`.

This is still not the full historical PGDG path, but it adds the first
basis-cleanup and localization stage after the analytic primitive proxy has
been built.
"""
struct MappedPGDGLocalized1D
    source_prototype::MappedPGDGPrototype1D
    coefficient_matrix::Matrix{Float64}
    center_data::Vector{Float64}
    integral_weight_data::Vector{Float64}
end

const _PlainGaussianRow = Union{MappedPGDGPrototype1D,MappedPGDGLocalized1D}

Base.show(io::IO, row::_PlainGaussianRow) = print(io, nameof(typeof(row)), "(experimental, nbasis=", length(row),
    ", nprimitive=", length(primitive_set(row)), ", family=:", family(row).name, ")")

primitive_set(row::_PlainGaussianRow) = row.primitive_layer
primitive_set(localized::MappedPGDGLocalized1D) = localized.source_prototype.primitive_layer
primitives(row::_PlainGaussianRow) = primitives(primitive_set(row))
stencil_matrix(row::_PlainGaussianRow) = row.coefficient_matrix
Base.length(row::_PlainGaussianRow) = size(row.coefficient_matrix, 2)

_source_basis(row::_PlainGaussianRow) = row.source_basis
_source_basis(localized::MappedPGDGLocalized1D) = localized.source_prototype.source_basis
basis_spec(row::_PlainGaussianRow) = basis_spec(_source_basis(row))
family(row::_PlainGaussianRow) = family(_source_basis(row))
mapping(row::_PlainGaussianRow) = mapping(_source_basis(row))
centers(row::_PlainGaussianRow) = centers(row.source_basis)
centers(localized::MappedPGDGLocalized1D) = localized.center_data
reference_centers(row::_PlainGaussianRow) = reference_centers(row.source_basis)
reference_centers(localized::MappedPGDGLocalized1D) = localized.center_data

_pgdg_integral_weights(primitives, coefficient_matrix) = vec(transpose(coefficient_matrix) * Float64[integral_weight(primitive) for primitive in primitives])
integral_weights(row::_PlainGaussianRow) = _pgdg_integral_weights(primitives(row), stencil_matrix(row))
integral_weights(localized::MappedPGDGLocalized1D) = localized.integral_weight_data

# The plain Gaussian that takes the place of a simple function, and its factor. The map stretches a Gaussian as it does at its center.
_plain_gaussian(primitive::Gaussian) = primitive, 1.0
function _plain_gaussian(primitive::Distorted{<:Gaussian})
    x = center(primitive)
    density = dudx(primitive.mapping, x)
    density > 0.0 || throw(ArgumentError("the derivative of the map must be positive at the center of every Gaussian"))
    return Gaussian(center = x, width = primitive.primitive.width / density), sqrt(density)
end
_plain_gaussian(primitive) = throw(ArgumentError("the functions of this basis must be sums of Gaussians on the whole line"))

"""
    mapped_pgdg_prototype(basis::MappedUniformBasis)

Build the narrow PGDG-style analytic prototype associated with `basis`.

This is not a new production basis family. It is a locally linearized
plain-Gaussian proxy used to test whether the mapped ordinary one-body path can
be rebuilt on analytic primitive integrals and the existing contraction layer.
"""
function mapped_pgdg_prototype(basis::MappedUniformBasis)
    gaussians = _plain_gaussian.(primitives(basis))
    primitive_layer = PrimitiveSet1D(AbstractPrimitiveFunction1D[gaussian for (gaussian, _) in gaussians]; name = :mapped_pgdg_primitives)
    return MappedPGDGPrototype1D(basis, primitive_layer, Diagonal(last.(gaussians)) * stencil_matrix(basis))
end

function _sign_fix_transform_columns!(transform::Matrix{Float64}, sign_vector::AbstractVector{<:Real})
    sign_values = Float64[Float64(value) for value in sign_vector]
    for column in 1:size(transform, 2)
        sign_probe = dot(sign_values, view(transform, :, column))
        if abs(sign_probe) <= 1.0e-12
            pivot = argmax(abs.(view(transform, :, column)))
            sign_probe = transform[pivot, column]
        end
        if sign_probe < 0.0
            transform[:, column] .*= -1.0
        end
    end
    return transform
end

function _cleanup_comx_transform(
    overlap::AbstractMatrix{<:Real},
    position::AbstractMatrix{<:Real},
    sign_vector::AbstractVector{<:Real},
)
    vectors, invhalf = _s_invsqrt_reduced(overlap)
    localizer, center_values = _comx_reduced(vectors, invhalf, position)
    transform = Matrix{Float64}(vectors * (invhalf * localizer))
    ordering = sortperm(center_values)
    transform = transform[:, ordering]
    centers_ordered = Float64[Float64(center_values[index]) for index in ordering]
    _sign_fix_transform_columns!(transform, sign_vector)
    return transform, centers_ordered
end

# The combinations of the functions that are orthonormal and have definite places, and these places.
_pgdg_localizing_transform(prototype) = _cleanup_comx_transform(overlap_matrix(prototype), position_matrix(prototype), integral_weights(prototype))

"""
    mapped_pgdg_localized(basis::MappedUniformBasis)
    mapped_pgdg_localized(prototype::MappedPGDGPrototype1D)

Experimental post-cleanup / COMX-localized follow-on to the pre-COMX analytic
PGDG-style prototype.

This adds the first overlap cleanup and position-localization step on top of
the analytic primitive proxy, while still stopping well short of the larger
historical PGDG driver logic.
"""
function mapped_pgdg_localized(prototype::MappedPGDGPrototype1D)
    transform, center_values = _pgdg_localizing_transform(prototype)
    coefficient_matrix = stencil_matrix(prototype) * transform
    return MappedPGDGLocalized1D(prototype, coefficient_matrix, center_values, _pgdg_integral_weights(primitives(prototype), coefficient_matrix))
end

mapped_pgdg_localized(basis::MappedUniformBasis) = mapped_pgdg_localized(mapped_pgdg_prototype(basis))

# The other integrals come from the methods for any one-dimensional basis.
overlap_matrix(row::_PlainGaussianRow) = contract_primitive_matrix(row, overlap_matrix(primitive_set(row)))
position_matrix(row::_PlainGaussianRow) = contract_primitive_matrix(row, position_matrix(primitive_set(row)))
kinetic_matrix(row::_PlainGaussianRow) = contract_primitive_matrix(row, kinetic_matrix(primitive_set(row)))
