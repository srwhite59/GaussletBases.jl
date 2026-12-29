# Shellification-owned support records.
#
# ShellificationRegion owns disjoint parent support. It does not own the CPBs
# chosen later by LW/PQS lowering, and it does not own COMX/product/doside
# transforms.

"""
    OwnedSupport

Shellification-owned parent support. It may be one CPB, a union of CPBs, or a
shell difference `outer_box \\ inner_exclusion_box`, but the owned shell itself
is not a CPB.
"""
struct OwnedSupport
    support_kind::Symbol
    cpbs::Tuple{Vararg{CoordinateProductBox}}
    outer_box::Union{CoordinateProductBox,Nothing}
    inner_exclusion_box::Union{CoordinateProductBox,Nothing}
    metadata::NamedTuple
end

function owned_cpb(cpb::CoordinateProductBox; support_kind::Symbol = :single_cpb_support, metadata = (;))
    return OwnedSupport(support_kind, (cpb,), nothing, nothing, NamedTuple(metadata))
end

"""
    complete_shell_support(outer_box, inner_exclusion_box;
                           support_kind = :complete_shell_support,
                           metadata = (;))

Represent shell-owned support `outer_box \\ inner_exclusion_box`.

Both boxes must be filled CPBs, and the inner box must be the one-layer
interior of the outer box. The returned object is `OwnedSupport`, not a CPB.
"""
function complete_shell_support(
    outer_box::CoordinateProductBox,
    inner_exclusion_box::CoordinateProductBox;
    support_kind::Symbol = :complete_shell_support,
    metadata = (;),
)
    CartesianCPB._assert_complete_shell_boxes(outer_box, inner_exclusion_box)
    return OwnedSupport(
        support_kind,
        (),
        outer_box,
        inner_exclusion_box,
        NamedTuple(metadata),
    )
end

"""
    ShellificationRegion

Route region that owns parent support before any lowering recipe chooses source
CPBs, retained modes, or realization transforms.
"""
struct ShellificationRegion
    role::Symbol
    owned_support::OwnedSupport
    metadata::NamedTuple
end

"""
    shellification_region(role, owned_support; metadata = (;))

Construct a shellification-owned region.

A `ShellificationRegion` says which parent rows/sites are owned by a route
region. It does not choose source CPBs, COMX transforms, product/doside maps, or
operator blocks. Those belong to lowering and construction.
"""
function shellification_region(role::Symbol, owned_support::OwnedSupport; metadata = (;))
    return ShellificationRegion(role, owned_support, NamedTuple(metadata))
end
