module CartesianShellification

import ..GaussletBases: _site_edge

struct TerminalRegion
    role::Symbol
    region_kind::Symbol
    outer_box::NTuple{3,UnitRange{Int}}
    inner_box::Union{Nothing,NTuple{3,UnitRange{Int}}}
    atom_index::Int
    shell_index::Int
    bond_axis::Union{Nothing,Symbol}
    slab_normal_axis::Symbol
    slab_side::Symbol
    slab_thickness::Int
    slab_stack_index::Int
    slab_stack_count::Int
end

include("terminal_geometry.jl")

end # module CartesianShellification
