module CartesianResidualGaussians

using LinearAlgebra
import ..GaussletBases: _check_coulomb_exponents

include("residual_basis.jl")
include("augmented_operators.jl")
include("mwg_interaction.jl")

end
