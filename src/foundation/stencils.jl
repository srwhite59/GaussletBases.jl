"""
    StencilTerm

One term of a `FunctionStencil`: a coefficient and a simple function.
"""
struct StencilTerm
    coefficient::Float64
    primitive::AbstractPrimitiveFunction1D
end

"""
    FunctionStencil

A function as a sum of simple ones, mostly Gaussians. See [`stencil`](@ref).
"""
struct FunctionStencil{C <: AbstractVector{Float64}, P <: AbstractVector{AbstractPrimitiveFunction1D}}
    coefficient_data::C
    primitive_data::P

    function FunctionStencil(coefficients::C, primitives::P) where {C <: AbstractVector{Float64}, P <: AbstractVector{AbstractPrimitiveFunction1D}}
        length(coefficients) == length(primitives) || throw(ArgumentError("coefficient and primitive counts must match"))
        return new{C, P}(coefficients, primitives)
    end
end

Base.length(st::FunctionStencil) = length(st.coefficient_data)
Base.getindex(st::FunctionStencil, index::Integer) = StencilTerm(st.coefficient_data[index], st.primitive_data[index])

coefficients(st::FunctionStencil) = st.coefficient_data
primitives(st::FunctionStencil) = st.primitive_data
terms(st::FunctionStencil) = [st[i] for i in eachindex(st.coefficient_data)]

function (st::FunctionStencil)(x::Real)
    total = 0.0
    for i in eachindex(st.coefficient_data)
        total += st.coefficient_data[i] * value(st.primitive_data[i], x)
    end
    return total
end
