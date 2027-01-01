"""
    TimeG

Measures how long named parts of the library take. [`@timeg`](@ref) marks a part. The measurement is on at the start, and
[`timing_report`](@ref) shows a table in which the parts inside others are indented:

```julia
reset_timing_report!()
set_timing_thresholds!(expand = 0.0)
hydrogen = (; atom_symbols = ["H"], nuclear_charges = [1.0],
            atom_locations = [(0.0, 0.0, 0.0)], nup = 1, ndn = 0)
cartesian_base_hamiltonian(hydrogen; basis = (; q = 3, core_spacing = 0.6, radius = 8.0))
println(timing_report())
```

The first call of a function includes the time in which Julia compiles it.
"""
module TimeG

export @timeg,
       timing_enabled,
       timing_live_enabled,
       set_timing!,
       set_timing_live!,
       set_timing_thresholds!,
       reset_timing_report!,
       current_timing_report,
       timing_report

"""
    TimingConfig

The settings of the measurement: `enabled`, `live_print`, and the shortest times that a report shows (`expand_threshold_seconds`,
`drop_threshold_seconds`).
"""
struct TimingConfig
    enabled::Bool
    live_print::Bool
    expand_threshold_seconds::Float64
    drop_threshold_seconds::Float64
end

"""
    TimingNode

One part in a `TimingReport`: its name (`label`), its time (`elapsed_seconds`), the time that no part inside it accounts for
(`self_seconds`), how often it ran (`call_count`), and the parts inside it (`children`).
"""
mutable struct TimingNode
    label::String
    elapsed_seconds::Float64
    self_seconds::Float64
    call_count::Int
    children::Vector{TimingNode}
end

"""
    _TimingFrame

Internal active-scope frame held on the task-local timing stack while a timed
scope is executing.
"""
mutable struct _TimingFrame
    label::String
    start_ns::UInt64
    children::Vector{TimingNode}
    child_elapsed_seconds::Float64
end

"""
    _TimingState

Internal task-local timing state.

Each Julia task gets an independent timing stack and root-node collection so
timed scopes do not leak across unrelated task execution.
"""
mutable struct _TimingState
    stack::Vector{_TimingFrame}
    roots::Vector{TimingNode}
end

"""
    TimingReport

The measured times, from [`current_timing_report`](@ref). `roots` has a `TimingNode` for each part that is not inside another.
"""
struct TimingReport
    roots::Vector{TimingNode}
end

function Base.show(io::IO, report::TimingReport)
    print(io, "TimingReport(nroots=", length(report.roots), ")")
end

# Internal process-global timing configuration.
const _TIMING_CONFIG = Ref(TimingConfig(true, true, 10.0, 0.1))

function _timing_state()
    storage = task_local_storage()
    if !haskey(storage, :gaussletbases_timing_state)
        state = _TimingState(_TimingFrame[], TimingNode[])
        task_local_storage(:gaussletbases_timing_state, state)
        return state
    end
    return storage[:gaussletbases_timing_state]
end

"""
    timing_enabled()

Whether [`@timeg`](@ref) measures at present.
"""
timing_enabled() = _TIMING_CONFIG[].enabled

"""
    timing_live_enabled()

Whether each time is printed as soon as its part ends.
"""
timing_live_enabled() = _TIMING_CONFIG[].live_print

"""
    set_timing!(enabled)

Turns the measurement of [`@timeg`](@ref) on (`true`) or off (`false`). It is on at the start.
"""
function set_timing!(enabled::Bool)
    config = _TIMING_CONFIG[]
    _TIMING_CONFIG[] = TimingConfig(
        enabled,
        config.live_print,
        config.expand_threshold_seconds,
        config.drop_threshold_seconds,
    )
    return enabled
end

"""
    set_timing_live!(enabled)

Prints how long each part of the library took as soon as it ends (`true`), or only collects the times (`false`). At the start the times of
all parts that take 0.1 seconds or more are printed. `set_timing_live!(false)` turns this off.
"""
function set_timing_live!(enabled::Bool)
    config = _TIMING_CONFIG[]
    _TIMING_CONFIG[] = TimingConfig(
        config.enabled,
        enabled,
        config.expand_threshold_seconds,
        config.drop_threshold_seconds,
    )
    return enabled
end

"""
    set_timing_thresholds!(; expand, drop)

The shortest times, in seconds, that are shown: parts below `drop` (at the start 0.1) are left out, and a report lists the parts inside
another part only if that takes at least `expand` (at the start 10).
"""
function set_timing_thresholds!(;
    expand::Real = _TIMING_CONFIG[].expand_threshold_seconds,
    drop::Real = _TIMING_CONFIG[].drop_threshold_seconds,
)
    expand_value = Float64(expand)
    drop_value = Float64(drop)
    expand_value >= 0.0 || throw(ArgumentError("timing expand threshold must be nonnegative"))
    drop_value >= 0.0 || throw(ArgumentError("timing drop threshold must be nonnegative"))
    _TIMING_CONFIG[] = TimingConfig(
        _TIMING_CONFIG[].enabled,
        _TIMING_CONFIG[].live_print,
        expand_value,
        drop_value,
    )
    return _TIMING_CONFIG[]
end

"""
    reset_timing_report!()

Forgets all times measured so far.
"""
function reset_timing_report!()
    state = _timing_state()
    empty!(state.stack)
    empty!(state.roots)
    return nothing
end

"""
    current_timing_report()

The times measured so far, for [`timing_report`](@ref). `roots` lists the parts with `label`, `elapsed_seconds`, `self_seconds`,
`call_count` and `children`. A part that ran several times stands there once for each time, and only the table adds them up. All measured
parts must have ended.
"""
function current_timing_report()
    state = _timing_state()
    isempty(state.stack) || throw(
        ArgumentError("cannot snapshot timing report while timed scopes are still active"),
    )
    return TimingReport(deepcopy(state.roots))
end

function _timing_attach_node!(node::TimingNode)
    state = _timing_state()
    if isempty(state.stack)
        push!(state.roots, node)
    else
        parent = state.stack[end]
        push!(parent.children, node)
        parent.child_elapsed_seconds += node.elapsed_seconds
    end
    return nothing
end

function _time_scope(f, label)
    !timing_enabled() && return f()

    state = _timing_state()
    frame = _TimingFrame(String(label), time_ns(), TimingNode[], 0.0)
    push!(state.stack, frame)
    try
        return f()
    finally
        finished = pop!(state.stack)
        elapsed_seconds = (time_ns() - finished.start_ns) / 1.0e9
        node = TimingNode(
            finished.label,
            elapsed_seconds,
            max(0.0, elapsed_seconds - finished.child_elapsed_seconds),
            1,
            finished.children,
        )
        _timing_attach_node!(node)
        config = _TIMING_CONFIG[]
        if config.live_print && elapsed_seconds >= config.drop_threshold_seconds
            depth = length(state.stack)
            println(
                "  "^depth,
                finished.label,
                ": ",
                round(elapsed_seconds; sigdigits = 4),
                " seconds",
            )
        end
    end
end

"""
    @timeg name expression

Runs the expression and measures its time under this name, if the measurement is on ([`set_timing!`](@ref)). The value of the expression is
returned.
"""
macro timeg(label, expr)
    time_scope = GlobalRef(@__MODULE__, :_time_scope)
    return esc(:($time_scope(() -> $(expr), $(label))))
end

function _timing_merge_nodes(nodes::AbstractVector{TimingNode})
    grouped = Dict{String,TimingNode}()
    order = String[]
    for node in nodes
        if !haskey(grouped, node.label)
            grouped[node.label] = TimingNode(node.label, 0.0, 0.0, 0, TimingNode[])
            push!(order, node.label)
        end
        merged = grouped[node.label]
        merged.elapsed_seconds += node.elapsed_seconds
        merged.self_seconds += node.self_seconds
        merged.call_count += node.call_count
        append!(merged.children, node.children)
    end
    return [grouped[label] for label in order]
end

function _timing_report_lines!(
    lines::Vector{String},
    nodes::AbstractVector{TimingNode},
    config::TimingConfig,
    indent::Int,
)
    merged_nodes = _timing_merge_nodes(nodes)
    for node in merged_nodes
        node.elapsed_seconds >= config.drop_threshold_seconds || continue
        push!(
            lines,
            string(
                "  "^indent,
                node.label,
                ": elapsed=",
                node.elapsed_seconds,
                " s, self=",
                node.self_seconds,
                " s, calls=",
                node.call_count,
            ),
        )
        if node.elapsed_seconds >= config.expand_threshold_seconds
            _timing_report_lines!(lines, node.children, config, indent + 1)
        end
    end
    return lines
end

"""
    timing_report()
    timing_report(io, report = current_timing_report())

A table of the measured times, as a text or written to `io`.
"""
function timing_report(io::IO, report::TimingReport = current_timing_report())
    config = _TIMING_CONFIG[]
    println(io, "GaussletBases timing report")
    _timing_report_lines!(String[], report.roots, config, 0) |> lines -> begin
        for line in lines
            println(io, line)
        end
    end
    return report
end

function timing_report(report::TimingReport = current_timing_report())
    return sprint(io -> timing_report(io, report))
end

end
