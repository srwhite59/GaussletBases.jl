"""
    SpherePointSetProvenance

Says where a [`SpherePointSet`](@ref) comes from.
"""
struct SpherePointSetProvenance
    source_tag::String
    source_project::String
    source_artifact::String
    source_note::String
end

function Base.show(io::IO, provenance::SpherePointSetProvenance)
    print(
        io,
        "SpherePointSetProvenance(source_tag=",
        repr(provenance.source_tag),
        ", source_artifact=",
        repr(provenance.source_artifact),
        ")",
    )
end

"""
    SpherePointSet(points; note = "")

Points on the unit sphere, from which `shell_local_angular_profile` makes one localized function at each. The library has sets
of its own, see `sphere_point_set`. For your own set, `points` has a direction (x, y, z) of any length in each row, and `note`
says where it comes from. Spread the points evenly, so that every function has an integral ∫φ dΩ near √(4π/n) for n points. The
interaction is divided by these integrals, and with a small one it becomes useless.

```julia
corners = reduce(vcat, [[x y z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)])
points = SpherePointSet(corners; note = "a cube")
cube = shell_local_angular_profile(points)        # eight functions
```
"""
struct SpherePointSet
    order::Int
    cardinality::Int
    coordinates::Matrix{Float64}
    nn_ratio::Float64
    provenance::SpherePointSetProvenance

    function SpherePointSet(
        order::Int,
        cardinality::Int,
        coordinates::AbstractMatrix{<:Real},
        nn_ratio::Real,
        provenance::SpherePointSetProvenance,
    )
        order >= 1 || throw(ArgumentError("SpherePointSet requires order >= 1"))
        cardinality >= 1 || throw(ArgumentError("SpherePointSet requires cardinality >= 1"))
        size(coordinates, 1) == cardinality ||
            throw(ArgumentError("coordinate row count must match the recorded cardinality"))
        size(coordinates, 2) == 3 ||
            throw(ArgumentError("sphere-point coordinates must be stored as an N x 3 matrix"))
        return new(
            order,
            cardinality,
            Matrix{Float64}(coordinates),
            Float64(nn_ratio),
            provenance,
        )
    end
end

function SpherePointSet(points::AbstractMatrix{<:Real}; note::AbstractString = "")
    size(points, 2) == 3 || throw(ArgumentError("points needs three columns, x, y and z"))
    points = Float64.(points)
    lengths = [norm(point) for point in eachrow(points)]
    all(length -> 0 < length < Inf, lengths) || throw(ArgumentError("a direction must be finite and not zero"))
    coordinates, count = points ./ lengths, length(lengths)
    provenance = SpherePointSetProvenance("points_of_the_user", "", "", String(note))
    return SpherePointSet(count, count, coordinates, _sphere_point_set_nn_ratio(coordinates), provenance)
end

function Base.show(io::IO, set::SpherePointSet)
    print(
        io,
        "SpherePointSet(order=",
        set.order,
        ", cardinality=",
        set.cardinality,
        ", source_tag=",
        repr(set.provenance.source_tag),
        ")",
    )
end

function _sphere_point_set_nn_ratio(coordinates::AbstractMatrix{<:Real})
    npoints = size(coordinates, 1)
    npoints >= 2 || return 1.0
    min_nn = Inf
    max_nn = 0.0
    for i in 1:npoints
        best = Inf
        xi = view(coordinates, i, :)
        for j in 1:npoints
            i == j && continue
            best = min(best, norm(xi .- view(coordinates, j, :)))
        end
        min_nn = min(min_nn, best)
        max_nn = max(max_nn, best)
    end
    return max_nn / min_nn
end

_sphere_point_sets_path() =
    _package_data_path("angular", "SpherePoints.jld2")
_sphere_point_sets_manifest_path() =
    _package_data_path("angular", "SpherePoints_manifest.toml")

const _ANGULAR_POINT_LOAD_LOCK = ReentrantLock()
const _SPHERE_POINT_SET_CACHE =
    Ref{Union{Nothing,NamedTuple{(:orders, :sets),Tuple{Vector{Int},Dict{Int,SpherePointSet}}}}}(nothing)

function _point_set_provenance(meta)
    return SpherePointSetProvenance(
        String(meta["source_tag"]),
        String(meta["source_project"]),
        String(meta["source_artifact"]),
        String(meta["source_note"]),
    )
end

function _load_sphere_point_sets()
    manifest = TOML.parsefile(_sphere_point_sets_manifest_path())
    meta = manifest["meta"]
    provenance = _point_set_provenance(meta)
    raw_sets = JLD2.load(_sphere_point_sets_path(), "xyzsets")

    sets = Dict{Int,SpherePointSet}()
    for order in eachindex(raw_sets)
        entry = raw_sets[order]
        entry === nothing && continue
        coordinates = entry[1]
        nn_ratio = entry[2]
        sets[order] = SpherePointSet(
            order,
            size(coordinates, 1),
            coordinates,
            nn_ratio,
            provenance,
        )
    end

    orders = sort!(collect(keys(sets)))
    manifest_orders = sort!(Int[Int(value) for value in meta["orders"]])
    Set(orders) == Set(manifest_orders) ||
        throw(ArgumentError("vendored sphere-point-set manifest orders do not match the JLD2 contents"))
    length(orders) == Int(meta["order_count"]) ||
        throw(ArgumentError("vendored sphere-point-set manifest order_count does not match the JLD2 contents"))
    first(orders) == Int(meta["min_order"]) ||
        throw(ArgumentError("vendored sphere-point-set manifest min_order does not match the JLD2 contents"))
    last(orders) == Int(meta["max_order"]) ||
        throw(ArgumentError("vendored sphere-point-set manifest max_order does not match the JLD2 contents"))
    return (orders = orders, sets = sets)
end

function _sphere_point_set_cache()
    return lock(_ANGULAR_POINT_LOAD_LOCK) do
        _SPHERE_POINT_SET_CACHE[] === nothing && (_SPHERE_POINT_SET_CACHE[] = _load_sphere_point_sets())
        _SPHERE_POINT_SET_CACHE[]
    end
end

"""
    sphere_point_set_orders()

The numbers of points for which the library has a set.
"""
function sphere_point_set_orders()
    return copy(_sphere_point_set_cache().orders)
end

"""
    sphere_point_set(n)

The library's set of n points, spread evenly over the sphere. [`sphere_point_set_orders`](@ref) lists the n that exist. `coordinates` has a
point in each row.
"""
function sphere_point_set(order::Int)
    cache = _sphere_point_set_cache()
    set = get(cache.sets, order, nothing)
    set === nothing && throw(
        ArgumentError(
            "no vendored sphere-point set is available for order $order; the populated order pool runs from $(first(cache.orders)) to $(last(cache.orders)) with $(length(cache.orders)) entries",
        ),
    )
    return set
end
