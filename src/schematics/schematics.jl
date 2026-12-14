import Graphs
import Graphs: edges, neighbors, src, dst, vertices
import MetaGraphs
import MetaGraphs:
    AbstractMetaGraph,
    MetaGraph,
    get_prop,
    has_prop,
    props,
    set_prop!,
    add_vertex!,
    add_edge!,
    rem_vertex!,
    set_props!

# If an edge has the property :plan_skips_edge => true, skip it in the plan! function
PLAN_SKIPS_EDGE = :plan_skips_edge

"""
    mutable struct ComponentNode
        id::String
        component::AbstractComponent
    end

Represents an instance of a component in the context of a schematic graph.
"""
mutable struct ComponentNode
    id::String
    component::AbstractComponent
end
component(c::ComponentNode) = c.component
component(c::AbstractComponent) = c

function Base.getproperty(n::ComponentNode, s::Symbol)
    if s in (:id, :component)
        return getfield(n, s)
    else
        return getproperty(getfield(n, :component), s)
    end
end

Base.getindex(n::ComponentNode, idx) = component(n)[idx]

_component_type_string(c::AbstractComponent{S}) where {S} =
    DeviceLayout.type_with_coordinate_string(typeof(c), S)

function Base.show(io::IO, n::ComponentNode)
    print(io, "ComponentNode ")
    show(io, n.id)
    return print(io, " (", _component_type_string(component(n)), ")")
end

"""
    SchematicGraph <: AbstractMetaGraph{Int}

Graph describing the components and connectivity of a device schematic.
"""
struct SchematicGraph <: AbstractMetaGraph{Int}
    name::String
    graph::MetaGraph{Int}
    namecounter::Dict{String, Int}
    node_dict::Dict{Symbol, ComponentNode}
    nodes::Vector{ComponentNode}
    parameter_set::Union{Nothing, ParameterSet}
end
SchematicGraph(name::String, ps::Union{Nothing, ParameterSet}=nothing) = SchematicGraph(
    name,
    MetaGraph(),
    Dict{String, Int}(),
    Dict{Symbol, ComponentNode}(),
    ComponentNode[],
    ps
)

function Base.getproperty(g::SchematicGraph, s::Symbol)
    if s in (:name, :graph, :namecounter, :node_dict, :nodes, :parameter_set)
        return getfield(g, s)
    elseif s in keys(getfield(g, :node_dict))
        return getfield(g, :node_dict)[s]
    else
        return getfield(g.graph, s)
    end
end

MetaGraphs.is_directed(g::SchematicGraph) = false
MetaGraphs.weighttype(g::SchematicGraph) = MetaGraphs.weighttype(g.graph)

nodes(g::SchematicGraph) = g.nodes
components(g::SchematicGraph) = component.(nodes(g))
name(g::SchematicGraph) = g.name
parameter_set(g::SchematicGraph) = g.parameter_set

_count_str(n, noun) = string(n, " ", noun, n == 1 ? "" : "s")

_shown_indices(n, maxitems) =
    n <= maxitems ? (1:n) : Iterators.flatten((1:(maxitems ÷ 2), (n - maxitems ÷ 2 + 1):n))

# Print an indented, indexed list of component nodes, truncated if `io` is limited
function _show_node_list(io::IO, nodevec)
    isempty(nodevec) && return print(io, " none")
    maxnodes = get(io, :limit, false)::Bool ? 20 : length(nodevec)
    lastidx = 0
    for i in _shown_indices(length(nodevec), maxnodes)
        i > lastidx + 1 && print(io, "\n   ⋮")
        node = nodevec[i]
        print(io, "\n   [", i, "] ")
        show(io, node.id)
        print(io, " (", _component_type_string(component(node)), ")")
        lastidx = i
    end
    return nothing
end

function _show_edge_list(io::IO, g::SchematicGraph)
    edgevec = collect(edges(g.graph))
    isempty(edgevec) && return print(io, " none")
    maxedges = get(io, :limit, false)::Bool ? 20 : length(edgevec)
    lastidx = 0
    for i in _shown_indices(length(edgevec), maxedges)
        i > lastidx + 1 && print(io, "\n   ⋮")
        edge = edgevec[i]
        print(io, "\n   [", i, "] ")
        show(io, nodes(g)[src(edge)].id)
        print(io, " — ")
        show(io, nodes(g)[dst(edge)].id)
        lastidx = i
    end
    return nothing
end

function Base.show(io::IO, g::SchematicGraph)
    print(io, "SchematicGraph ")
    show(io, g.name)
    return print(
        io,
        " with ",
        _count_str(length(nodes(g)), "node"),
        " and ",
        _count_str(Graphs.ne(g.graph), "edge")
    )
end

function Base.show(io::IO, ::MIME"text/plain", g::SchematicGraph)
    show(io, g)
    print(io, "\n  nodes:")
    _show_node_list(io, nodes(g))
    print(io, "\n  edges:")
    return _show_edge_list(io, g)
end

"""
    indexof(n::ComponentNode, g::SchematicGraph)

Finds the index of the node `n` in `g`.
"""
indexof(n::ComponentNode, g::SchematicGraph) = findfirst((x) -> x == n, nodes(g))

Graphs.neighbors(g::SchematicGraph, n::ComponentNode) = neighbors(g, indexof(n, g))

MetaGraphs.has_prop(g::SchematicGraph, n::ComponentNode, prop::Symbol) =
    has_prop(g.graph, indexof(n, g), prop)
MetaGraphs.get_prop(g::SchematicGraph, n::ComponentNode, prop::Symbol) =
    get_prop(g.graph, indexof(n, g), prop)
MetaGraphs.set_prop!(g::SchematicGraph, n::ComponentNode, prop::Symbol, val) =
    MetaGraphs.set_prop!(g.graph, indexof(n, g), prop, val)

MetaGraphs.has_prop(g::SchematicGraph, n1::ComponentNode, n2::ComponentNode, prop::Symbol) =
    has_prop(g.graph, indexof(n1, g), indexof(n2, g), prop)

MetaGraphs.get_prop(g::SchematicGraph, n1::ComponentNode, n2::ComponentNode, prop::Symbol) =
    get_prop(g.graph, indexof(n1, g), indexof(n2, g), prop)
MetaGraphs.get_prop(
    g::SchematicGraph,
    n1::ComponentNode,
    n2::ComponentNode,
    n::ComponentNode
) = get_prop(g.graph, indexof(n1, g), indexof(n2, g), :nodehooks)[n]
MetaGraphs.get_prop(
    g::SchematicGraph,
    e::Graphs.SimpleGraphs.SimpleEdge{Int64},
    node::ComponentNode
) = get_prop(g.graph, e, :nodehooks)[node]
MetaGraphs.get_prop(g::SchematicGraph, e::Graphs.SimpleGraphs.SimpleEdge{Int64}, n::Int) =
    get_prop(g.graph, e, :nodehooks)[nodes(g)[n]]

Base.getindex(g::SchematicGraph, idx::Int) = nodes(g)[idx]
Base.getindex(g::SchematicGraph, I) = [g[idx] for idx in I]
# Define to remove ambiguity with the above
Base.getindex(g::SchematicGraph, prop::Symbol) = g.graph[prop] # MetaGraphs indexing prop
function Base.getindex(g::SchematicGraph, I::NTuple{N, Int}) where {N}
    gi = g
    for i in I[1:(N - 1)]
        gi = graph(component(gi[i]))
    end
    return gi[I[N]]
end
Base.broadcastable(g::SchematicGraph) = Ref(g)

function additional_hooks(g::SchematicGraph, node::ComponentNode)
    if has_prop(g, node, :additional_hooks)
        return get_prop(g, node, :additional_hooks)
    else
        return Dict{Symbol, Hook}()
    end
end

"""
    add_node!(g::SchematicGraph, comp::AbstractComponent; base_id=name(comp), kwargs...)

Create and return a new node for `comp`.

The `base_id` will be used as the node's `id` if it is not already in use by the `SchematicGraph`.
If it is, then a uniquename will be generated by appending `_n`, where `n` is the number of
occurrences of `base_id` so far (including this one).

Additional keyword arguments will become vertex properties.
"""
function add_node!(
    g::SchematicGraph,
    comp::AbstractComponent;
    base_id=name(comp),
    kwargs...
)
    props = Dict{Symbol, Any}(kwargs...)
    # `base_id` is taken literally: names ending in `_<n>` (e.g. `x_3_1`) are not read as counters
    id = uniquename(base_id, '_'; parse_suffix=false, counter=g.namecounter)
    while haskey(g.node_dict, Symbol(id))
        id = uniquename(
            base_id,
            '_';
            parse_suffix=false,
            modify_first=true,
            counter=g.namecounter
        )
    end
    node = ComponentNode(id, comp)
    g.node_dict[Symbol(id)] = node
    push!(g.nodes, node)
    add_vertex!(g, props)
    return node
end
add_node!(g::SchematicGraph, n::ComponentNode; base_id=n.id, kwargs...) =
    add_node!(g, component(n); base_id=base_id, kwargs...)

function rem_node!(g::SchematicGraph, n::ComponentNode)
    idx = indexof(n, g)
    rem_vertex!(g.graph, idx)
    delete!(g.node_dict, Symbol(n.id))
    # Tricky indexing external data structure with vertices
    g.nodes[idx] = last(g.nodes) # Internally rem_vertex swaps with last vertex and pops
    pop!(g.nodes)
    return n
end

"""
    fuse!(g::SchematicGraph,
        nodehook1::Pair{Int, Symbol},
        nodehook2::Pair{Int, Symbol}; kwargs...)
    fuse!(g::SchematicGraph,
        nodehook1::Pair{ComponentNode, <:Union{Symbol, Hook}},
        nodehook2::Pair{<:Union{ComponentNode, AbstractComponent}, <:Union{Symbol, Hook}}; kwargs...)

Usage:

  - `fuse!(g, node1=>:hook1, node2=>:hook2)`
  - `fuse!(g, idx1=>:hook1, idx2=>:hook2)`
  - `fuse!(g, node1=>:hook1, comp2=>:hook2)`
  - `fuse!(g, node1=>:hook1, comp2=>:hook2; plan_skips_edge=true)`

Add an edge `(node1, node2)` connecting their hooks `(:hook1, :hook2)` to `g`.

Returns the second `ComponentNode`.

If `fuse!` is passed a bare component `comp2`, it makes a new node, even if that component
is referenced in another node.

If no hook or only one hook is specified, `fuse!` will try to
determine the correct hook using `matching_hooks` or `matching_hook`.

You can make an attachment anywhere, not just to an existing named hook, by providing a
`Hook` object with the desired point and orientation rather than a `Symbol` (example:
`fuse!(g, node1=>PointHook(1mm, 1mm, 90°), comp2=>:hook2)`). This option is provided for convenience in
situations that call for ad-hoc or case-by-case relative positioning; one example use case
might be placing labels near components. On the other hand, if you find yourself
needing a consistent hook that doesn't already exist for `MyComponent`, then it's generally
better to update the component definition so that the hook is available through
`hooks(::MyComponent)`. Alternatively, if you want to use an existing hook with an
additional offset, consider using the [`Spacer`](@ref) component.

Cycles:
Sometimes we need to avoid adding edges in the graph to avoid cycles that'd force the
`plan` function to throw an error. Solution: Pass a keyword argument `plan_skips_edge=true`.
This allows us to encode all the edges in the graph, while informing the `plan` function
that the edge should be skipped for rendering purposes.
"""
function fuse!(
    g::SchematicGraph,
    nodehook1::Pair{Int, Symbol},
    nodehook2::Pair{Int, Symbol};
    kwargs...
)
    idx1, hook1 = nodehook1
    idx2, hook2 = nodehook2
    props = Dict{Symbol, Any}(
        :nodehooks => Dict{ComponentNode, Symbol}(g[idx1] => hook1, g[idx2] => hook2),
        kwargs...
    )
    add_edge!(g.graph, idx1, idx2, props)
    return nodes(g)[idx2]
end

function fuse!(
    g::SchematicGraph,
    nodehook1::Pair{ComponentNode, Symbol},
    nodehook2::Pair{ComponentNode, Symbol};
    kwargs...
)
    fuse!(
        g,
        indexof(nodehook1.first, g) => nodehook1.second,
        indexof(nodehook2.first, g) => nodehook2.second;
        kwargs...
    )
    return nodehook2.first
end

function fuse!(
    g::SchematicGraph,
    nodehook1::Pair{ComponentNode, <:Union{Symbol, Hook}},
    comphook2::Pair{<:AbstractComponent, <:Union{Symbol, Hook}};
    nodeprops=Dict{Symbol, Any}(),
    kwargs...
)
    node2 = add_node!(g, comphook2.first; pairs(nodeprops)...)

    fuse!(g, nodehook1.first => nodehook1.second, node2 => comphook2.second; kwargs...)
    return node2
end

### Additional hooks
function fuse!(
    g::SchematicGraph,
    nodehook1::Pair{<:ComponentNode, <:Hook},
    nodehook2::Pair{<:ComponentNode, Symbol};
    kwargs...
)
    node1 = first(nodehook1)
    hook1 = last(nodehook1)
    h1sym = Symbol(uniquename("attach_" * first(nodehook2).id, counter=g.namecounter))

    add_hooks = additional_hooks(g, node1)
    # `set_props!` rather than `set_prop!`: `:additional_hooks` is never an indexing
    # property, and inferring the indexing branch (Dict{Symbol,Hook} equality) is slow.
    isempty(add_hooks) &&
        set_props!(g.graph, indexof(node1, g), Dict(:additional_hooks => add_hooks))
    add_hooks[h1sym] = hook1

    return fuse!(g, node1 => h1sym, nodehook2; kwargs...)
end

function fuse!(
    g::SchematicGraph,
    nodehook1::Pair{<:ComponentNode, <:Union{Symbol, Hook}},
    nodehook2::Pair{<:ComponentNode, <:Hook};
    kwargs...
)
    node2 = first(nodehook2)
    hook2 = last(nodehook2)
    h2sym = Symbol(uniquename("attach_" * first(nodehook1).id, counter=g.namecounter))

    add_hooks = additional_hooks(g, node2)
    isempty(add_hooks) &&
        set_props!(g.graph, indexof(node2, g), Dict(:additional_hooks => add_hooks))
    add_hooks[h2sym] = hook2

    return fuse!(g, nodehook1, node2 => h2sym; kwargs...)
end

### Matching hooks
function fuse!(
    g::SchematicGraph,
    nodehook1::Pair{ComponentNode, Symbol},
    node2::Union{AbstractComponent, ComponentNode},
    kwargs...
)
    h2 = matching_hook(component(nodehook1.first), nodehook1.second, component(node2))
    return fuse!(g, nodehook1, node2 => h2, kwargs...)
end

function fuse!(
    g::SchematicGraph,
    node1::ComponentNode,
    nodehook2::Pair{<:Union{AbstractComponent, ComponentNode}, Symbol},
    kwargs...
)
    h1 = matching_hook(component(nodehook2.first), nodehook2.second, component(node1))
    return fuse!(g, node1 => h1, nodehook2, kwargs...)
end

function fuse!(
    g::SchematicGraph,
    node1::ComponentNode,
    node2::Union{ComponentNode, AbstractComponent},
    kwargs...
)
    h1, h2 = matching_hooks(component(node1), component(node2))
    return fuse!(g, node1 => h1, node2 => h2, kwargs...)
end

"""
    terminate!(g::SchematicGraph, node::ComponentNode, hook_name::Symbol;
               style=nothing, metadata=nothing, kwargs...)
    terminate!(g::SchematicGraph, p::Pair{<:ComponentNode, Symbol}; kwargs...)

Attach a termination component to `node`'s `hook_name` hook in the schematic
graph `g`. The termination is realized as a short `Paths.Path` ending in a
rendered termination cap (open gap, short, rounded, ...) — see
[`Paths.terminate!`](@ref).

# Style resolution

 1. If the hook is a [`StyledHook`](@ref), use its carried style.
 2. Otherwise, the user MUST supply `style=...` explicitly.

A bare `PointHook` or `HandedPointHook` without an explicit `style=` kwarg
errors with an actionable message.

The termination path's metadata is `metadata` if supplied, otherwise the hook's
[`hook_metadata`](@ref), or `UNDEF_META` for a bare hook.

# Keyword arguments

Other than `style` and `metadata`, all kwargs are forwarded to [`Paths.terminate!`](@ref):

  - `rounding` — corner rounding radius (default `zero(T)`)
  - `initial::Bool` — direction flag (unused here; `terminate!` always caps the
    end of the termination stub we build, so `initial=false` is what you want)
  - `overlay_index` — apply to an overlay style
  - `gap` — termination gap (default `terminationlength(pa, false; overlay_index)`); nonzero = open, `0` = short
  - `margin` — extra backtracking length

# Returns

The newly added termination `ComponentNode`.

# Examples

```julia
# terminate the `:xy` hook of a transmon (assumed to carry a CPW StyledHook)
terminate!(g, qubit, :xy; rounding=5μm)

# short instead of open
terminate!(g, qubit, :xy; gap=0μm)

# bare hook: pass style and metadata explicitly
terminate!(
    g,
    some_node,
    :p1;
    style=Paths.CPW(10μm, 6μm),
    metadata=SemanticMeta(:metal_negative)
)
```

See also: [`StyledHook`](@ref), [`hook_style`](@ref), [`hook_metadata`](@ref), [`Paths.terminate!`](@ref).
"""
function DeviceLayout.terminate!(
    g::SchematicGraph,
    node::ComponentNode,
    hook_name::Symbol;
    style=nothing,
    metadata=nothing,
    kwargs...
)
    # Fusion to RouteComponent hooks is not allowed (route nodes are planned last), so RC termination fails
    component(node) isa RouteComponent &&
        throw(ArgumentError("RouteComponents cannot be terminated"))
    h = hooks(component(node), hook_name)
    sty = _resolve_termination_style(h, style, node, hook_name)
    meta = something(metadata, hook_metadata(h), DeviceLayout.UNDEF_META)
    termpath = _build_termination_path(h, sty, meta; kwargs...)
    return fuse!(g, node => hook_name, termpath => :p0)
end

DeviceLayout.terminate!(g::SchematicGraph, p::Pair{<:ComponentNode, Symbol}; kwargs...) =
    terminate!(g, first(p), last(p); kwargs...)

function _resolve_termination_style(h::Hook, user_style, node, hook_name)
    !isnothing(user_style) && return user_style
    hs = hook_style(h)
    !isnothing(hs) && return hs
    return error(
        "terminate!(g, $(repr(node.id)), $(repr(hook_name))): hook carries no style " *
        "(it is a bare $(typeof(h).name.name), not a StyledHook). " *
        "Pass style=<Paths.Style> explicitly, or wrap the hook as " *
        "StyledHook(h, style, metadata) in the component's hooks() method."
    )
end

"""
    _build_termination_path(h::Hook, sty, meta; rounding, margin, kwargs...) -> Path

Build a minimal termination `Path` with metadata `meta` that attaches at `h` and ends in a
[`Paths.terminate!`](@ref) cap in the given style `sty`. The initial straight
segment length equals `backtracking = rounding + margin` so that
`Paths.terminate!`'s `splice!` backtrack consumes exactly this stub rather
than eating into the fused parent component.
"""
function _build_termination_path(
    h::Hook,
    sty,
    meta;
    rounding=nothing,
    margin=nothing,
    kwargs...
)
    T = eltype(h.p)
    z = zero(T)
    rnd = isnothing(rounding) ? z : rounding
    mrg = isnothing(margin) ? z : margin
    backtracking = rnd + mrg
    pa = Path(h.p; α0=out_direction(h), name=uniquename("term"), metadata=meta)
    # Invariant: initial straight must be at least `backtracking` long so that
    # Paths.terminate! eats into this stub and not into the parent component via
    # the fused hook.
    straight!(pa, backtracking, sty)
    terminate!(pa; rounding=rnd, margin=mrg, kwargs...)
    return pa
end

"""
    add_graph!(g0::SchematicGraph, g1::SchematicGraph; id_prefix=name(g1) * ".", kwargs...)

Add the graph `g1` to `g0`, creating new nodes by prefixing IDs with `id_prefix`.

Does not preserve edge properties.
"""
function add_graph!(
    g0::SchematicGraph,
    g1::SchematicGraph;
    id_prefix=name(g1) * ".",
    kwargs...
)
    num_nodes = length(nodes(g0))
    ns = nodes(g1)
    for (idx, n) in enumerate(ns)
        nodeprops = props(g1, idx)
        add_node!(g0, n; base_id=id_prefix * n.id, nodeprops...)
    end
    for n in ns
        n_idx = indexof(n, g1)
        nbrs = g1[neighbors(g1, n)]
        for n1 in nbrs
            n1_idx = indexof(n1, g1)
            h = get_prop(g1, n, n1, n)
            h1 = get_prop(g1, n, n1, n1)
            fuse!(g0, (n_idx + num_nodes) => h, (n1_idx + num_nodes) => h1; kwargs...)
        end
    end
end

"""
    matching_hook(c1::S, h1::Symbol, c2::T) where {S <: AbstractComponent, T <: AbstractComponent}

Return the hook on `c2` that goes with `h1` on `c1` (as a `Symbol`).
"""
matching_hook(
    c1::S,
    h1::Symbol,
    c2::T
) where {S <: AbstractComponent, T <: AbstractComponent} =
    error("No matching hook on $c2 found for $c1=>$h1")

"""
    matching_hooks(c1::S, c2::T) where {S <: AbstractComponent, T <: AbstractComponent}

Return the hooks on `c1` and `c2` that should be fused together (as a `Tuple{Symbol,Symbol}`).
"""
matching_hooks(c1::S, c2::T) where {S <: AbstractComponent, T <: AbstractComponent} =
    error("No matching hook on $c2 found for $c1")

"""
    attach!(g::SchematicGraph,
        pathnode::S,
        nodehook2::Pair{T, Symbol},
        position;
        i=lastindex(component(pathnode)),
        location=:center) where {S <: ComponentNode, T <: ComponentNode}
    Usage: attach!(g, pathnode, node2=>:hook2, position; i=segment_idx, location=:center)

Adds an edge to `g` between `pathnode` and `node2`, attaching `:hook2` to a specified point along `pathnode`.

A new `HandedPointHook` is generated a distance `position` along the segment specified by `i`.
If `location` is `:right` or `:left`, the generated hook is offset to the right or left of the
segment by the extent defined by the path's style, with the hook's inward direction pointing back
to the segment.

Integer `location` values `1`, `0`, and `-1` (for `:right`, `:center`, and `:left`) are
deprecated and will be removed in DeviceLayout.jl 2.0.
"""
function DeviceLayout.attach!(
    g::SchematicGraph,
    pathnode::S,
    nodehook2::Pair{T, Symbol},
    position::Coordinate;
    i=lastindex(component(pathnode)),
    location=:center
) where {S <: ComponentNode, T <: ComponentNode}
    pathcomp = component(pathnode)
    location = Paths.attach_location(location)

    segment = pathcomp[i].seg
    dir = direction(segment, position)
    p_hook = segment(position)
    if location != 0
        offset = Paths.extent(pathcomp[i].sty, position)
        off_x = offset * cos(dir - location * π / 2)
        off_y = offset * sin(dir - location * π / 2)
        p_hook += Point(off_x, off_y)

        dir = dir + location * π / 2 # points back to path
    end

    newhook = HandedPointHook(p_hook, dir)
    return fuse!(g, pathnode => newhook, nodehook2)
end

function DeviceLayout.attach!(
    g::SchematicGraph,
    pathnode::S,
    comphook2::Pair{T, Symbol},
    position::Coordinate;
    i=lastindex(component(pathnode)),
    location=:center
) where {S <: ComponentNode, T <: AbstractComponent}
    n = add_node!(g, first(comphook2))
    return attach!(g, pathnode, n => last(comphook2), position; i=i, location=location)
end

function _format_log(io::IOContext, args::NamedTuple)
    kwargs = (; args.kwargs...)
    stage = kwargs.stage
    println(io, stage, " | ", "[", args.level, "] ", args.message)
    if haskey(kwargs, :exception)
        if kwargs.exception isa Tuple
            # should have been logged in try/catch with exception=(ex, catch_backtrace())
            ex, bt = kwargs.exception
            error_msg = sprint(showerror, ex)
            st = sprint((io, v) -> show(io, "text/plain", v), stacktrace(bt))
            println(io, error_msg, "\n", st)
        else
            error_msg = sprint(showerror, kwargs.exception)
            println(io, error_msg)
        end
    end
end

"""
    mutable struct SchematicLogger <: AbstractLogger
    SchematicLogger(name; path="build", level=Logging.Info)

Used within a `Schematic` for logging messages generated throughout the workflow.

Creates a `TeeLogger` that sends all messages both to the `current_logger()` and to a log
file at `joinpath(path, name * ".log")`. Only messages with log level of at least `level`
will be written to the log file. If `isnothing(path)`, then no log file will be written.

Keeps track of the maximum level of messages logged during each "stage" of the schematic
workflow (usually `:plan`, `:build`, and `:render` or `:render_solidmodel`).
"""
mutable struct SchematicLogger <: AbstractLogger
    max_level_logged::Dict{Symbol, LogLevel}
    stage::Symbol
    logname::String
    logger::TeeLogger
end

function SchematicLogger(name; path="build", level=Logging.Info)
    logname, logger = if isnothing(path)
        "output", Base.NullLogger()
    else
        mkpath(path)
        filename = joinpath(path, name * ".log")
        filename, MinLevelLogger(FormatLogger(_format_log, filename), level)
    end
    return SchematicLogger(
        Dict{Symbol, LogLevel}(),
        :plan,
        logname,
        TeeLogger(current_logger(), logger)
    )
end

Base.copy(x::SchematicLogger) = SchematicLogger(
    copy(x.max_level_logged),
    x.stage,
    x.logname,
    TeeLogger(x.logger.loggers...)
)
# Needed for an edge case where a `current_logger` was not copyable
function Base.deepcopy_internal(x::SchematicLogger, stackdict::IdDict)
    haskey(stackdict, x) && return stackdict[x]
    y = copy(x)
    stackdict[x] = y
    return y
end

# Overrides required for custom logger
# Update max level and add stage to kwargs for the log file
function Logging.handle_message(
    logger::SchematicLogger,
    level,
    message,
    _module,
    group,
    id,
    file,
    line;
    kwargs...
)
    logger.max_level_logged[logger.stage] =
        max(level, get(logger.max_level_logged, logger.stage, Logging.Debug))
    # Only the log file uses the stage (as a line prefix). Passing it to the console logger
    # too would print `stage = ...` beneath every message.
    console, logfile = logger.logger.loggers
    _sink_takes(console, level, _module, group, id) &&
        handle_message(console, level, message, _module, group, id, file, line; kwargs...)
    _sink_takes(logfile, level, _module, group, id) && handle_message(
        logfile,
        level,
        message,
        _module,
        group,
        id,
        file,
        line;
        stage=logger.stage,
        kwargs...
    )
    return nothing
end
# The per-sink check `TeeLogger` applies: the sink's own `shouldlog` does not check its
# minimum level (e.g. `ConsoleLogger` only checks `maxlog`), so a sink with a higher minimum
# than the other would otherwise receive messages below it. `env_override_minlevel` is what
# lets `JULIA_DEBUG` surface messages below a sink's minimum level.
_sink_takes(sink, level, _module, group, id) =
    (min_enabled_level(sink) <= level && shouldlog(sink, level, _module, group, id)) ||
    Base.CoreLogging.env_override_minlevel(group, _module)
# Otherwise just pass to internal TeeLogger
Logging.shouldlog(logger::SchematicLogger, level, _module, group, id) =
    shouldlog(logger.logger, level, _module, group, id)
Logging.min_enabled_level(logger::SchematicLogger) = min_enabled_level(logger.logger)

"""
    struct Schematic{S} <: AbstractCoordinateSystem{S}

Spatial representation of a layout in terms of `AbstractComponent`s rather than polygons.

Can be constructed from a `SchematicGraph` `g` using `plan(g)`.
"""
struct Schematic{S} <: AbstractCoordinateSystem{S}
    name::String
    graph::SchematicGraph
    coordinate_system::CoordinateSystem{S}
    ref_dict::Dict{ComponentNode, StructureReference}
    index_dict::Dict{Symbol, Vector{ComponentNode}}
    checked::Ref{Bool}
    logger::SchematicLogger

    Schematic{S}(g::SchematicGraph; log_dir="build", log_level=Logging.Info) where {S} =
        new{S}(
            g.name,
            g,
            CoordinateSystem{S}(g.name),
            Dict{ComponentNode, StructureReference}(),
            Dict{Symbol, Vector{ComponentNode}}(),
            Ref(false),
            SchematicLogger(g.name, path=log_dir, level=log_level)
        )
end
Base.broadcastable(x::Schematic) = Ref(x)
DeviceLayout.elements(s::Schematic) = elements(s.coordinate_system)
DeviceLayout.refs(s::Schematic) = refs(s.coordinate_system)
DeviceLayout.element_metadata(s::Schematic) = element_metadata(s.coordinate_system)
DeviceLayout.bounds(s::Schematic) = bounds(s.coordinate_system)
DeviceLayout.place!(s::Schematic, args...) = place!(s.coordinate_system, args...)

function Base.getproperty(sch::Schematic, s::Symbol)
    if s in (:name, :graph, :coordinate_system, :ref_dict, :index_dict, :checked, :logger)
        return getfield(sch, s)
    elseif s in keys(getfield(sch, :graph).node_dict)
        return getfield(sch, :ref_dict)[getfield(sch, :graph).node_dict[s]]
    else
        return getproperty(getfield(sch, :coordinate_system), s)
    end
end

Base.getindex(sch::Schematic, node::ComponentNode) = sch.ref_dict[node]

function Base.show(io::IO, sch::Schematic{S}) where {S}
    print(io, "Schematic{", DeviceLayout.coordinate_type_string(S), "} ")
    show(io, sch.name)
    return print(
        io,
        " with ",
        _count_str(length(nodes(sch.graph)), "node"),
        " and ",
        _count_str(Graphs.ne(sch.graph.graph), "edge")
    )
end

function Base.show(io::IO, ::MIME"text/plain", sch::Schematic)
    show(io, sch)
    print(io, "\n  coordinate system: ", sch.coordinate_system)
    print(io, "\n  checked: ", sch.checked[])
    print(io, "\n  nodes:")
    _show_node_list(io, nodes(sch.graph))
    print(io, "\n  edges:")
    return _show_edge_list(io, sch.graph)
end

function max_level_logged(sch::Schematic, stage)
    return get(sch.logger.max_level_logged, stage, Logging.Debug)
end

function close_logfile(sch::Schematic)
    tee = sch.logger.logger
    l = tee.loggers[2]
    # Cleanup may run after another stage has already closed the stream. Treat that case
    # as success so an InvalidStateException does not mask an earlier workflow failure.
    try
        return !(l isa Base.NullLogger) && close(l.logger.stream) # MinLevelLogger->FormatLogger
    catch e
        e isa InvalidStateException || rethrow()
        return nothing
    end
end

function reopen_logfile(sch::Schematic, stage)
    sch.logger.stage = stage
    tee = sch.logger.logger
    l = tee.loggers[2]
    if !(l isa Base.NullLogger) # MinLevelLogger->FormatLogger
        sch.logger.logger = TeeLogger(
            tee.loggers[1],
            MinLevelLogger(
                FormatLogger(_format_log, sch.logger.logname, append=true),
                l.min_level
            )
        )
    end
end

"""
    transformation(sch::Schematic, node::ComponentNode)

Given a Schematic `sch` containing [`ComponentNode`](@ref)
`node` in its `SchematicGraph`, this function returns a
`CoordinateTransformations.Transformation` object that lets you translate from the
coordinate system of the node to the global coordinate system of `sch`.

Effectively a wrapper around `DeviceLayout.transformation(::CoordinateSystem, ::CoordSysRef)`.
"""
function transformation(sch::Schematic, node::ComponentNode)
    if haskey(sch.ref_dict, node)
        # We could do `transformation(sch.coordinate_system, sch.ref_dict[node])`
        # But that would search for references inside component geometries
        # Which can be quite expensive
        # Instead we'll work upwards from node and only check its neighbors
        return _transformation(sch, node)
    else
        idx = find_nodes(x -> x === node, sch.graph)
        return transformation(sch, only(idx))
    end
end

function _transformation(sch::Schematic, n0::ComponentNode)
    a = transformation(sch.ref_dict[n0])
    current_node = n0
    current_ref = sch.ref_dict[n0]
    toplevel = false
    while !toplevel
        found_parent = false
        # Check neighbors to find parent, then compose its transformation
        for node_idx in neighbors(sch.graph, current_node)
            node = sch.graph[node_idx]
            if !haskey(sch.ref_dict, node)
                continue # hasn't been placed so can't be parent
            end
            # Is this `n0`'s parent?
            if current_ref in refs(structure(sch.ref_dict[node]))
                a = transformation(sch.ref_dict[node]) ∘ a
                current_node = node
                current_ref = sch.ref_dict[node]
                found_parent = true
                break # Restart with parent as current node
            end
        end
        toplevel = !found_parent
    end

    return a
end

function transformation(
    c::Schematic,
    d::ComponentNode,
    e::ComponentNode,
    f::ComponentNode...
)
    t = transformation(c, d) ∘ transformation(component(d), e)
    if length(f) == 0
        return t
    elseif length(f) == 1
        return t ∘ transformation(component(e), f[1])
    else
        t = t ∘ transformation(component(e), f[1])
        for i = 1:(length(f) - 1)
            t = t ∘ transformation(component(f[i]), f[i + 1])
        end
        return t
    end
end

function transformation(c::Schematic, index::Int, indices::Int...)
    nodes = getpath(c.graph, index, indices...)
    return transformation(c, nodes...)
end

function transformation(c::Schematic, index::NTuple{N, Int}) where {N}
    return transformation(c, index...)
end

function getpath(g::SchematicGraph, index::Int, indices::Int...)
    nodes = Vector{ComponentNode}(undef, 1 + length(indices))
    gi = g
    nodes[1] = gi[index]
    for (i, idx) in pairs(indices)
        gi = graph(component(nodes[i]))
        nodes[i + 1] = gi[idx]
    end
    return nodes
end

"""
    hooks(sch::Schematic, node::ComponentNode)

The hooks belonging to the component in `node` in the global coordinate system of `sch`.
"""
function hooks(sch::Schematic, node::ComponentNode)
    trans = transformation(sch, node)
    hs = hooks(component(node))
    if has_prop(sch.graph, node, :additional_hooks)
        hs = merge(hs, (; pairs(get_prop(sch.graph, node, :additional_hooks))...))
    end
    return NamedTuple{keys(hs)}(trans.(values(hs)))
end
hooks(sch::Schematic, i::Int) = hooks(sch, sch.graph[i])

function hooks(sch::Schematic, node::ComponentNode, hsym::Symbol)
    trans = transformation(sch, node)
    h = _hook(sch.graph, node, hsym)
    return trans(h)
end

"""
    origin(sch::Schematic, node::ComponentNode)
    origin(sch::Schematic, node_idx::Int)

The origin of `node` in the global coordinate system of `sch`.
"""
function origin(sch::Schematic{S}, node::ComponentNode, nodes::ComponentNode...) where {S}
    trans = transformation(sch, node, nodes...)
    return trans(zero(Point{S}))
end
origin(sch::Schematic, n::Int, ns::Int...) = origin(sch, getpath(sch.graph, n, ns...)...)

"""
    center(sch::Schematic, node::ComponentNode)
    center(sch::Schematic, node_idx::Int)

The center of the `bounds` of `node`'s component in the global coordinate system of `sch`.
"""
function center(sch::Schematic, node::ComponentNode, nodes::ComponentNode...)
    trans = transformation(sch, node, nodes...)
    n = isempty(nodes) ? node : last(nodes)
    return trans(center(component(n)))
end
center(sch::Schematic, n::Int, ns::Int...) = center(sch, getpath(sch.graph, n, ns...)...)

"""
    bounds(sch::Schematic, node::ComponentNode)
    bounds(sch::Schematic, node_idx::Int)

The `Rectangle` bounding the component in `node` in the global coordinate system of `sch`.
"""
function bounds(sch::Schematic, node::ComponentNode, nodes::ComponentNode...)
    trans = transformation(sch, node, nodes...)
    n = isempty(nodes) ? node : last(nodes)
    return bounds(trans(bounds(component(n))))
end
bounds(sch::Schematic, n::Int, ns::Int...) = bounds(sch, getpath(sch.graph, n, ns...)...)

"""
    find_components(f::Function, g::SchematicGraph; depth=-1)

Return the indices of the nodes in `sch` or `g` for which `f(component(node))` is `true`.

Keyword `depth` is the number of layers of the graph to search within, where the subgraph
of each `CompositeComponent` is a layer beyond the layer holding the `ComponentNode` for
that `CompositeComponent`. To search only top-level components, use `depth=1`. To search all
subgraphs recursively, use a negative depth (the default).

Indices for nodes in subgraphs are integers or `Tuple`s of integer indices, one for each
additional layer. For example, if a node containing a `CompositeComponent` has index `2`
in the top layer, then the third subcomponent in the `CompositeComponent`'s graph has
index `(2,3)`.
"""
function find_components(f::Function, g::SchematicGraph; depth=-1)
    return find_nodes(node -> f(component(node)), g; depth=depth)
end

"""
    find_components(comptype::Type{T}, sch::Schematic; depth=-1) where {T <: AbstractComponent}
    find_components(comptype::Type{T}, g::SchematicGraph; depth=-1) where {T <: AbstractComponent}

Return the indices of nodes containing components of type `T`.

See [`find_components(::Function, ::SchematicGraph)`](@ref).
"""
function find_components(
    comptype::Type{T},
    sch::Schematic;
    depth=-1
) where {T <: AbstractComponent}
    return find_components(comptype, sch.graph, depth=depth)
end
function find_components(
    comptype::Type{T},
    g::SchematicGraph;
    depth=-1
) where {T <: AbstractComponent}
    return find_components(x -> isa(x, T), g, depth=depth)
end

"""
    find_nodes(f::Function, g::SchematicGraph; depth=-1)

Return the indices of the nodes in `sch` or `g` for which `f(node)` is `true`.

Keyword `depth` is the number of layers of the graph to search within, where the subgraph
of each `CompositeComponent` is a layer beyond the layer holding the `ComponentNode` for
that `CompositeComponent`. To search only top-level components, use `depth=1`. To search all
subgraphs recursively, use a negative depth (the default).

Indices for nodes in subgraphs are integers or `Tuple`s of integer indices, one for each
additional layer. For example, if a node containing a `CompositeComponent` has index `2`
in the top layer, then the third subcomponent in the `CompositeComponent`'s graph has
index `(2,3)`.

See also [`find_components`](@ref), which checks `f(component(node))`.
"""
function find_nodes(f::Function, g::SchematicGraph; depth=-1)
    depth == 0 && return []
    all_idx = Union{Int, Tuple}[]
    push!(all_idx, findall(f, nodes(g))...)
    cc_idx = findall(x -> isa(x, AbstractCompositeComponent), components(g))
    for i in cc_idx
        sub_idx = find_nodes(f, graph(component(g[i])), depth=depth - 1)
        push!(all_idx, [(i, sub_i...) for sub_i in sub_idx]...)
    end
    return all_idx
end

"""
    replace_component!(sch::Schematic, node_index::Int, replacement::Function)

Replaces the component `c` at `node_index` in `sch` with `replacement(c)`.

`replacement` should return a new AbstractComponent with a unique name.
"""
function replace_component!(sch::Schematic, node_index::Int, replacement::Function)
    node = nodes(sch.graph)[node_index]
    newcomp = replacement(component(node))
    return replace_component!(sch, node, newcomp)
end

function replace_component!(
    sch::Schematic,
    node::ComponentNode,
    replacement::AbstractComponent
)
    node_cs = structure(sch.ref_dict[node])
    for (i, ref) in pairs(refs(node_cs))
        # Check name so we can replace a CoordinateSystem if sch was already built
        if name(structure(ref)) == name(node.component)
            refs(node_cs)[i] = sref(replacement, transformation(ref))
        end
    end
    return node.component = replacement
end

"""
    position_dependent_replace!(sch::Schematic{S}, node_index::Int, replacement::Function;
        schematic_origin_globalcoords=zero(Point{S})) where {S}

Replaces the component `c` at `node_index` in `sch` with `replacement`.

The replacement function should have a signature matching
`replacement(c<:AbstractComponent, c_origin_globalcoords::Point)`
where `c` is the component to be replaced and `c_origin_globalcoords` is the component's
origin in global coordinates. Here "global" coordinates are defined as those in which the
schematic's origin is the keyword argument `schematic_origin_globalcoords` in
`position_dependent_replace!`.

`replacement` should return a new AbstractComponent with a unique name.
"""
function position_dependent_replace!(
    sch::Schematic{S},
    node_index::Int,
    replacement::Function;
    schematic_origin_globalcoords=zero(Point{S})
) where {S}
    node = nodes(sch.graph)[node_index]
    orig = origin(sch, node)
    return replace_component!(
        sch,
        node_index,
        (c) -> replacement(c, orig + schematic_origin_globalcoords)
    )
end

"""
    position_dependent_replace!(sch::Schematic{S}, comptype::Type{<:AbstractComponent},
        replacement::Function;
        schematic_origin_globalcoords=zero(Point{S})) where {S}

Replaces each component instance of type `comptype` in `sch` using `position_dependent_replace!`
with the replacement function `replacement(c<:AbstractComponent, c_origin_globalcoords::Point)`.
"""
function position_dependent_replace!(
    sch::Schematic{S},
    comptype::Type{<:AbstractComponent},
    replacement::Function;
    schematic_origin_globalcoords=zero(Point{S})
) where {S}
    idx = find_components(comptype, sch)
    return position_dependent_replace!.(
        sch,
        idx,
        replacement;
        schematic_origin_globalcoords=schematic_origin_globalcoords
    )
end

"""
    plan(g::SchematicGraph, hooks_fn=hooks; strict=:error, log_dir="build", log_level=Logging.Info, id_prefix="")
    plan(g::SchematicGraph, t::Target; strict=:error, log_dir="build", log_level=Logging.Info, id_prefix="")

Constructs a `Schematic` floorplan from `g` without rendering Components.

Iterates through the nodes in `g` depth-first to build a tree (or more than one, if the
graph is disconnected) of `CoordinateSystem`s satisfying the translations, reflections,
and rotations required by the hooks corresponding to each edge. Each `CoordinateSystem` holds
a `StructureReference` to the `Component` in the corresponding node. A new `Schematic` is created
containing references to the roots of these trees (sometimes called "rendering trees") as
well as a dictionary mapping each `ComponentNode` in `g` to the reference to that node's
`CoordinateSystem` in its rendering tree. (This is the reference stored by its parent.)

`plan` will ignore edges with the property `SchematicDrivenLayout.PLAN_SKIPS_EDGE=>true`.

The `strict` keyword should be `:error`, `:warn`, or `:no`.

The `strict=:error` keyword option causes `plan` to throw an error if any errors were logged during planning.
This is enabled by default, but can be disabled with `strict=:no`, in which case any node that was not
successfully placed relative to an existing node will simply appear at the origin.
Using `strict=:no` is recommended only for debugging purposes.

The `strict=:warn` keyword option causes `plan` to throw an error if any warnings were logged during planning.
This is disabled by default. Using `strict=:warn` is suggested for use in automated
pipelines, where warnings may require human review.

Log messages with level of at least `log_level` will be written to
`joinpath(log_dir, name(g) * ".log")`. If `log_dir` is `nothing`, then no file will be written.
The same log file will be used for `build!` and `render!` stages of the schematic workflow.
"""
function plan(
    g::SchematicGraph,
    hooks_fn=hooks;
    strict=:error,
    log_dir="build",
    log_level=Logging.Info,
    id_prefix=""
)
    S = typeof(1.0DeviceLayout.UPREFERRED)
    !isempty(nodes(g)) && (S = coordinatetype(component(g[1])))
    floorplan = Schematic{S}(g; log_dir=log_dir, log_level=log_level)
    # Cache hooks(comp) results during planning to avoid redundant recomputation.
    # Key: comp, Value: NamedTuple from hooks(comp).
    hooks_cache = Dict{AbstractComponent, Any}()
    with_logger(floorplan.logger) do
        # Place constrained element
        for node in filter(n -> !(component(n) isa RouteComponent), nodes(g))
            if !haskey(floorplan.ref_dict, node)
                node_cs = CoordinateSystem{S}(id_prefix * node.id * "_node")
                node_ref = sref(node_cs)
                addref!(floorplan, node_ref)
                floorplan.ref_dict[node] = node_ref
                try
                    _plan!(floorplan, node_cs, node, hooks_fn, id_prefix, hooks_cache)
                catch e
                    @error "Failed to plan top-level node $(node.id)" exception =
                        (e, catch_backtrace()) _group = :plan
                end
            end
        end
        # Resolve routes
        for node in filter(n -> (component(n) isa RouteComponent), nodes(g))
            node_cs = CoordinateSystem{S}(id_prefix * node.id * "_node")
            node_ref = sref(node_cs)
            addref!(floorplan, node_ref)
            floorplan.ref_dict[node] = node_ref
            try
                _plan_route!(floorplan, node_cs, node, hooks_fn, hooks_cache)
            catch e
                @error "Failed to plan route $(node.id)" exception = (e, catch_backtrace()) _group =
                    :plan
            end
        end
    end # with_logger
    close_logfile(floorplan)
    if strict == :error
        max_level_logged(floorplan, :plan) >= Logging.Error && error(
            "Encountered errors during planning (place-and-route). See $(floorplan.logger.logname) for details. Plan with `strict=:no` to continue anyway (not recommended except for debugging)."
        )
    elseif strict == :warn
        max_level_logged(floorplan, :plan) >= Logging.Warn && error(
            "Encountered warnings during planning (place-and-route). See $(floorplan.logger.logname) for details. Plan with `strict=:error` to continue anyway."
        )
    elseif strict != :no
        @warn "Keyword `strict` in `plan` should be `:error`, `:warn`, or `:no` (got :$strict). Proceeding as though `strict=:no` were used."
    end
    return floorplan
end

plan(
    g::SchematicGraph,
    t::Target;
    strict=:error,
    log_dir="build",
    log_level=Logging.Info,
    id_prefix=""
) = plan(g; strict=strict, log_dir=log_dir, log_level=log_level, id_prefix=id_prefix)

function transformation(
    graph::SchematicGraph,
    parent_node::ComponentNode,
    node::ComponentNode,
    hooks_fn=hooks,
    hooks_cache::Union{Dict{AbstractComponent, Any}, Nothing}=nothing
)
    h1sym = get_prop(graph, node, parent_node, node)
    h2sym = get_prop(graph, node, parent_node, parent_node)
    hook1 = _hook(graph, node, h1sym, hooks_fn, hooks_cache)
    hook2 = _hook(graph, parent_node, h2sym, hooks_fn, hooks_cache)
    return transformation(hook2, hook1)
end

function _hook(
    g::SchematicGraph,
    node::ComponentNode,
    hsym::Symbol,
    hooks_fn=hooks,
    hooks_cache::Union{Dict{AbstractComponent, Any}, Nothing}=nothing
)
    comp = component(node)
    # Compute hooks once per component, using cache if available
    nt = if !isnothing(hooks_cache)
        get!(hooks_cache, comp) do
            return hooks_fn(comp)
        end
    else
        hooks_fn(comp)
    end

    # Look up the specific hook directly on the cached NamedTuple
    hasproperty(nt, hsym) && return getproperty(nt, hsym)

    # Array index fallback: hookname_i → hookname[i]
    s = rsplit(string(hsym), "_", limit=2)
    if length(s) == 2
        idx = tryparse(Int, s[2])
        if !isnothing(idx) && hasproperty(nt, Symbol(s[1]))
            h_arr = getproperty(nt, Symbol(s[1]))
            try
                return h_arr[idx]
            catch
                error("$(typeof(comp)) $(name(comp)): No hook $hsym[$idx] or $(hsym)_$idx")
            end
        end
    end

    # Additional hooks fallback
    if has_prop(g, node, :additional_hooks)
        add_hooks = get_prop(g, node, :additional_hooks)
        haskey(add_hooks, hsym) && return add_hooks[hsym]
        error(
            "Node $(node.id) does not have hook $hsym. Component hooks are $(keys(nt)); the node was also given additional hooks $(keys(add_hooks))"
        )
    end

    return error(
        "Node $(node.id) does not have hook $hsym. Component hooks are $(keys(nt))."
    )
end

function skips_edge(graph::SchematicGraph, parent::ComponentNode, child::ComponentNode)
    return has_prop(graph, parent, child, PLAN_SKIPS_EDGE) &&
           get_prop(graph, parent, child, PLAN_SKIPS_EDGE)
end

function _plan_route!(
    sch::Schematic,
    node_cs,
    node,
    hooks_fn=hooks,
    hooks_cache::Union{Dict{AbstractComponent, Any}, Nothing}=nothing
)
    graph = sch.graph
    comp1 = component(node)
    nbrs = graph[neighbors(graph, node)]
    filter!(n -> !(skips_edge(graph, node, n)), nbrs) # Filter out from nbrs any nodes that have PLAN_SKIPS_EDGE=>true
    n0, n1 = (get_prop(graph, node, nbrs[1], node) == :p0) ? nbrs : reverse(nbrs)
    # Get hooks in global coordinates, using cache for hook lookup
    hsym0 = get_prop(graph, n0, node, n0)
    hsym1 = get_prop(graph, node, n1, n1)
    h0 = transformation(sch, n0)(_hook(graph, n0, hsym0, hooks_fn, hooks_cache))
    h1 = transformation(sch, n1)(_hook(graph, n1, hsym1, hooks_fn, hooks_cache))
    _resolve_taper!(comp1, h0, h1, n0 => hsym0, n1 => hsym1)
    comp1.r.p0 = h0.p
    comp1.r.p1 = h1.p
    comp1.r.α0 = out_direction(h0)
    comp1.r.α1 = in_direction(h1)
    rot = Rotation(comp1.r.α0)
    if !comp1.global_waypoints
        # Waypoints or waydirs assigned to the route since the last plan are route-local
        waypoints, waydirs = something(comp1._local_waypoints, (nothing, nothing))
        planned_waypoints, planned_waydirs =
            something(comp1._planned_waypoints, (nothing, nothing))
        comp1.r.waypoints === planned_waypoints || (waypoints = copy(comp1.r.waypoints))
        comp1.r.waydirs === planned_waydirs || (waydirs = copy(comp1.r.waydirs))
        comp1._local_waypoints = (waypoints, waydirs)
        comp1.r.waypoints = rot.(waypoints) .+ Ref(comp1.r.p0)
        comp1.r.waydirs = waydirs .+ comp1.r.α0
        comp1._planned_waypoints = (comp1.r.waypoints, comp1.r.waydirs)
    end
    # The endpoints are set, so rules can read the route's hooks in `_update_with_plan!`
    comp1._planned = true
    _update_with_plan!(comp1.r.rule, node, sch)
    return addref!(node_cs, comp1)
end

function _plan!(
    sch::Schematic{S},
    node_cs,
    node,
    hooks_fn=hooks,
    id_prefix="",
    hooks_cache::Union{Dict{AbstractComponent, Any}, Nothing}=nothing
) where {S}
    addref!(node_cs, component(node))
    for idx in neighbors(sch.graph, node)
        child_node = nodes(sch.graph)[idx]
        if (component(child_node) isa RouteComponent) ||
           skips_edge(sch.graph, node, child_node)
            continue
        end

        # If neighbor is already in the graph, it's either the parent or a cycle
        if haskey(sch.ref_dict, child_node)
            # Is it the parent?
            nbr_cs = structure(sch.ref_dict[child_node])
            if node_cs in structure.(refs(nbr_cs))
                continue
            else # A cycle
                # Is it consistent?
                existing_trans = transformation(sch, child_node)
                new_trans =
                    transformation(sch, node) ∘
                    transformation(sch.graph, node, child_node, hooks_fn, hooks_cache)
                isapprox(
                    existing_trans,
                    new_trans,
                    atol=1e-6 * DeviceLayout.onenanometer(S)
                ) && continue
                error(
                    """Node $(id_prefix * child_node.id) is overconstrained (part of an inconsistent cycle in the schematic graph).
                    Initially planned with global transformation $existing_trans
                    Attempted to plan under $(id_prefix * node.id) with global transformation $new_trans
                    Perhaps $(id_prefix * child_node.id) should be fused to $(id_prefix * node.id) with plan_skips_edge=true?
                    """
                )
            end
        end

        try
            child_node_cs = CoordinateSystem{S}(id_prefix * child_node.id * "_node")
            child_ref = sref(
                child_node_cs,
                convert(
                    ScaledIsometry{Point{S}},
                    transformation(sch.graph, node, child_node, hooks_fn, hooks_cache)
                )
            )
            addref!(node_cs, child_ref)
            sch.ref_dict[child_node] = child_ref
            _plan!(sch, child_node_cs, child_node, hooks_fn, id_prefix, hooks_cache)
        catch e
            @error "Failed to plan node $(id_prefix * child_node.id) under parent $(id_prefix * node.id)" exception =
                (e, catch_backtrace()) _group = :plan
        end
    end
end

function index_layer!(sch::Schematic, ly, nextindex=1)
    index_components = ComponentNode[]
    # Index top-level schematic elements
    for (idx, m) in pairs(element_metadata(sch.coordinate_system))
        if layer(m) == ly && !is_experimental_meta(m)
            element_metadata(sch.coordinate_system)[idx] = SemanticMeta(m, index=nextindex)
            nextindex = nextindex + 1
        end
    end
    # Index component-level elements
    for node in nodes(sch.graph)
        startindex = nextindex
        nextindex = index_layer!(coordsys(sch[node]), component(node), ly, nextindex)
        for _ = startindex:(nextindex - 1)
            push!(index_components, node)
        end
    end
    sch.index_dict[ly] = index_components
    return index_components
end

# Add indexed entity to parent node, so identical components are still reused
# Set index to zero within component
function index_layer!(
    parent_cs::CoordinateSystem,
    comp_cs::GeometryStructure,
    ly,
    nextindex=1
)
    for (cs, trans) in DeviceLayout.traversal(comp_cs)
        for (idx, el, m) in zip(1:length(elements(cs)), elements(cs), element_metadata(cs))
            if layer(m) == ly && !is_experimental_meta(m)
                place!(parent_cs, trans(el), SemanticMeta(m, index=nextindex))
                element_metadata(cs)[idx] = SemanticMeta(m, index=0)
                nextindex = nextindex + 1
            end
        end
    end
    return nextindex
end

"""
    crossovers!(sch::Schematic, xsty::DeviceLayout.Paths.Intersect.IntersectStyle)

Splice crossovers into intersecting `Path`s and `RouteComponent`s.

`RouteComponents` will cross over `Path`s, and otherwise components added to the
schematic graph later will cross over those added earlier.

# Example

```
    g = SchematicGraph("crossover_example")
    # ...
    floorplan = plan(g)
    xsty = Intersect.AirBridge(
        crossing_gap=5μm,
        foot_gap=2μm,
        foot_length=4μm,
        extent_gap=2μm,
        scaffold_gap=5μm,
        scaffold_meta=GDSMeta(5),
        air_bridge_meta=GDSMeta(3)
        )
    SchematicDrivenLayout.crossovers!(floorplan, xsty)
```
"""
function crossovers!(sch::Schematic, xsty::Intersect.IntersectStyle)
    paths_idx = find_components(Path, sch)
    routes_idx = find_components(RouteComponent, sch)
    return crossovers!(sch, xsty, sch.graph[paths_idx], sch.graph[routes_idx])
end

"""
    crossovers!(sch::Schematic, xsty::DeviceLayout.Paths.Intersect.IntersectStyle,
        nodes_1, nodes_2)

Splice crossovers into intersecting `Path`s and `RouteComponent`s.

Components in `nodes_2` will cross over any components in `nodes_1`, and otherwise
components added to the schematic graph later will cross over those added earlier.
"""
function crossovers!(
    sch::Schematic,
    xsty::Intersect.IntersectStyle,
    path_nodes,
    route_nodes
)
    sch_nodes = [path_nodes..., route_nodes...]

    path_comps = component.(path_nodes)
    route_comps = component.(route_nodes)

    paths = [path_comps..., (path.(route_comps))...]

    to_global = transformation.(sch, sch_nodes)
    global_paths = deepcopy.(paths)
    new_p0 = [a(p0(gp)) for (a, gp) in zip(to_global, global_paths)]
    new_α0 = rotated_direction.(α0.(global_paths), to_global)
    for (pa, α, pt) in zip(global_paths, new_α0, new_p0)
        pa.α0 = α
        pa.p0 = pt
        reconcile!(pa)
    end

    for (idx1, idx2, pt) in Intersect.prepared_intersections(global_paths)
        pathidx_1, pathnode_idx_1, s1 = idx1
        pathidx_2, pathnode_idx_2, s2 = idx2

        node_int_1 = (
            compnode=sch_nodes[pathidx_1],
            path=paths[pathidx_1],
            pathnode_idx=pathnode_idx_1,
            s=s1,
            a=to_global[pathidx_1]
        )
        node_int_2 = (
            compnode=sch_nodes[pathidx_2],
            path=paths[pathidx_2],
            pathnode_idx=pathnode_idx_2,
            s=s2,
            a=to_global[pathidx_2]
        )
        path_1, path_2 = crossover!(xsty, node_int_1, node_int_2, pt)
        # If a node had a RouteComponent, replace it with the path
        node_1 = node_int_1.compnode
        node_2 = node_int_2.compnode
        component(node_1) isa RouteComponent && replace_component!(sch, node_1, path_1)
        component(node_2) isa RouteComponent && replace_component!(sch, node_2, path_2)
    end
end

function crossover!(xsty, int1, int2, pt)
    (node_1, path_1, pathnode_idx_1, s1, a1) = int1
    (node_2, path_2, pathnode_idx_2, s2, a2) = int2

    try
        Intersect.intersect_pairwise!(
            xsty,
            path_1,
            pathnode_idx_1,
            s1,
            path_2,
            pathnode_idx_2,
            s2,
            a1=a1,
            a2=a2
        )
    catch e
        if e isa ErrorException
            error("""Intersection failed at $pt:
                $(e.msg)""")
        else
            throw(e)
        end
    end
    return path_1, path_2
end

"""
    build!(sch::Schematic, geometry_fn=geometry; strict=:error)
    build!(sch::Schematic, t::Target; strict=:error)

Replace the `AbstractComponent`s in `sch` with their `geometry`. Usually there's no reason to
do this, since `render!` will still render the geometry but won't modify `sch`.

Users must run `check!(sch)` before calling this method; otherwise, it will throw an error.

The `strict` keyword should be `:error`, `:warn`, or `:no`.

The `strict=:error` keyword option causes `build!` to throw an error if any errors were logged while
building component geometries.
This is enabled by default, but can be disabled with `strict=:no`, in which case any component which was not
successfully built will have an empty geometry.
Using `strict=:no` is recommended only for debugging purposes.

The `strict=:warn` keyword option causes `build!` to throw an error if any warnings were logged.
This is disabled by default. Using `strict=:warn` is suggested for use in automated
pipelines, where warnings may require human review.
"""
function build!(sch::Schematic, geometry_fn=geometry; strict=:error)
    sch.checked[] || error(
        "Cannot build an unchecked Schematic. Run check!(sch::Schematic), or override by setting sch.checked[] = true (not recommended!)"
    )
    reopen_logfile(sch, :build)
    with_logger(sch.logger) do
        for ref in values(sch.ref_dict)
            node_cs = structure(ref)
            # One of the node cs's references will be its Component
            for (i, subref) in pairs(refs(node_cs)) # Just check all of them
                if structure(subref) isa AbstractCompositeComponent
                    build!(schematic(structure(subref)); strict=strict)
                end
                if structure(subref) isa AbstractComponent
                    try
                        refs(node_cs)[i] =
                            sref(geometry_fn(structure(subref)), transformation(subref))
                    catch e
                        @error "Failed to build $(structure(subref)) in $(node_cs.name)" exception =
                            (e, catch_backtrace()) _group = :build
                        refs(node_cs)[i] = sref(
                            CoordinateSystem{coordinatetype(structure(subref))}(
                                name(structure(subref))
                            ),
                            transformation(subref)
                        )
                    end
                end
            end
        end
    end
    close_logfile(sch)
    if strict == :error
        max_level_logged(sch, :build) >= Logging.Error && error(
            "Encountered errors while building component geometry. See $(sch.logger.logname) for details. Build with `strict=:no` to continue anyway (not recommended except for debugging)."
        )
    elseif strict == :warn
        max_level_logged(sch, :build) >= Logging.Warn && error(
            "Encountered warnings while building component geometry. See $(sch.logger.logname) for details. Build with `strict=:error` to continue anyway."
        )
    elseif strict != :no
        @warn "Keyword `strict` in `build!` should be `:error`, `:warn`, or `:no` (got :$strict). Proceeding as though `strict=:no` were used."
    end
end
build!(sch::Schematic, t::Target; strict=:error) = build!(sch; strict=strict)

# A predicate on the top-level nodes of `sch`, from the `only_nodes` and `ignore_nodes`
# keywords of the schematic `render!` methods. It compares node ids, so it also holds for
# the nodes of a `deepcopy` of `sch`.
function node_inclusion(sch::Schematic, only_nodes, ignore_nodes)
    only_ids = _schematic_node_ids(sch, only_nodes, :only_nodes)
    ignore_ids = _schematic_node_ids(sch, ignore_nodes, :ignore_nodes)
    return node -> (isempty(only_ids) || node.id in only_ids) && !(node.id in ignore_ids)
end

function _schematic_node_ids(sch::Schematic, entries, keyword::Symbol)
    entries isa Union{AbstractString, Symbol, ComponentNode} && (entries = (entries,))
    return Set{String}(_schematic_node(sch, entry, keyword).id for entry in entries)
end

function _schematic_node(sch::Schematic, id::Union{AbstractString, Symbol}, keyword::Symbol)
    node = get(sch.graph.node_dict, Symbol(id), nothing)
    isnothing(node) && throw(
        ArgumentError(
            "`$keyword` entry $(repr(string(id))) is not a top-level node of schematic " *
            "$(repr(sch.name)). Pass nodes of `sch.graph` or their ids; for a part of " *
            "a composite component, pass the composite's node."
        )
    )
    return node
end

function _schematic_node(sch::Schematic, entry::ComponentNode, keyword::Symbol)
    node = _schematic_node(sch, entry.id, keyword)
    node === entry || throw(
        ArgumentError(
            "`$keyword` entry $(repr(entry.id)) is a node of a different graph than " *
            "that of schematic $(repr(sch.name)). Pass nodes of `sch.graph` or their ids."
        )
    )
    return node
end

function _schematic_node(sch::Schematic, index::Int, keyword::Symbol)
    graph_nodes = nodes(sch.graph)
    checkbounds(Bool, graph_nodes, index) || throw(
        ArgumentError(
            "`$keyword` entry $index is not the index of a node of schematic " *
            "$(repr(sch.name)), which has $(length(graph_nodes)) top-level nodes."
        )
    )
    return graph_nodes[index]
end

# The index of a part of a composite component, as `find_nodes` returns it
function _schematic_node(
    sch::Schematic,
    path::Tuple{Int, Int, Vararg{Int}},
    keyword::Symbol
)
    composite = _schematic_node(sch, first(path), keyword)
    throw(
        ArgumentError(
            "`$keyword` entry $path is the index of a part of the composite component in " *
            "node $(repr(composite.id)); pass that node to select the composite."
        )
    )
end

function _schematic_node(sch::Schematic, entry, keyword::Symbol)
    throw(
        ArgumentError(
            "`$keyword` entry $(repr(entry)) is a `$(typeof(entry))`. Pass nodes of " *
            "`sch.graph`, their ids, or their indices in `nodes(sch.graph)`."
        )
    )
end

# The keywords of the schematic `render!` methods that select nodes, which a target's
# `rendering_options` can also give; they aren't passed on to the lower-level `render!`
const NODE_SELECTION_KEYWORDS = (:only_nodes, :ignore_nodes)

_without_node_selection(kw) =
    (; (k => v for (k, v) in pairs(kw) if !(k in NODE_SELECTION_KEYWORDS))...)

# The schematic's coordinate system, with only the nodes for which `include_node` is true.
# `plan` puts a node's coordinate system inside that of the node it was planned from, so
# a node that isn't included keeps its references to other nodes and loses only its own
# geometry: its component, and the entities `index_layer!` placed in it.
function selected_coordinate_system(sch::Schematic, include_node)
    nodes_by_cs = IdDict{GeometryStructure, ComponentNode}(
        structure(ref) => node for (node, ref) in sch.ref_dict
    )
    all(include_node, values(nodes_by_cs)) && return sch.coordinate_system
    return _select_nodes(sch.coordinate_system, nodes_by_cs, include_node, true)
end

function _select_nodes(
    cs::CoordinateSystem{S},
    nodes_by_cs,
    include_node,
    keep_own::Bool
) where {S}
    selected = CoordinateSystem{S}(name(cs))
    if keep_own
        append!(selected.elements, elements(cs))
        append!(selected.element_metadata, element_metadata(cs))
    end
    for ref in refs(cs)
        node = get(nodes_by_cs, structure(ref), nothing)
        if isnothing(node)
            keep_own && push!(selected.refs, ref)
            continue
        end
        child = _select_nodes(structure(ref), nodes_by_cs, include_node, include_node(node))
        # Leave out a node whose subtree has nothing to render, rather than an empty cell
        isempty(elements(child)) && isempty(refs(child)) && continue
        child_ref = copy(ref)
        child_ref.structure = child
        push!(selected.refs, child_ref)
    end
    return selected
end

function DeviceLayout.halo(
    sch::Schematic,
    outer_delta,
    inner_delta=nothing;
    only_layers=[],
    ignore_layers=[]
)
    return halo(
        sch.coordinate_system,
        outer_delta,
        inner_delta;
        only_layers=only_layers,
        ignore_layers=ignore_layers
    )
end

"""
    render!(
        cs::AbstractCoordinateSystem,
        sch::Schematic,
        target::LayoutTarget;
        strict=:error,
        only_nodes=get(target.rendering_options, :only_nodes, []),
        ignore_nodes=get(target.rendering_options, :ignore_nodes, []),
        kwargs...
    )

Render the schematic `sch` to `cs` using `target`'s rendering options, without modifying `sch`.

Users must run `check!(sch)` before calling this method; otherwise, it will throw an error.

`only_nodes` and `ignore_nodes` select which nodes of `sch.graph` are rendered, for example
to simulate part of a device:

  - If `only_nodes` is not empty, only the nodes in it are rendered.
  - Nodes in `ignore_nodes` are not rendered.
  - Entries are `ComponentNode`s, node ids (`String` or `Symbol`), or indices in
    `nodes(sch.graph)`, such as those [`find_nodes`](@ref) returns with `depth=1`. A single
    node, id or index can also be passed on its own.
  - Each rendered node is at its position in the full schematic.
  - A route is rendered only if it is selected itself, even when both of its ends are.
  - Only top-level nodes can be selected: a composite component's node is rendered whole or
    not at all.
  - Geometry placed directly in `sch`, rather than in a node, is always rendered: for
    example a chip outline, a simulation area, wave ports or `autofill!` output.
  - The target's `rendering_options` can give either keyword; a keyword passed to `render!`
    takes precedence.

The `strict` keyword should be `:error`, `:warn`, or `:no`.

The `strict=:error` keyword option causes `render!` to throw an error if any errors were logged while
building component geometries or while rendering geometries to `cs`.
This is enabled by default, but can be disabled with `strict=:no`, in which case any component which was not
successfully built will have an empty geometry, and any non-fatal rendering errors will be
ignored as usual.
Using `strict=:no` is recommended only for debugging purposes.

The `strict=:warn` keyword option causes `render!` to throw an error if any warnings were logged.
This is disabled by default. Using `strict=:warn` is suggested for use in automated
pipelines, where warnings may require human review.
"""
function render!(
    cs::AbstractCoordinateSystem,
    sch::Schematic,
    target::LayoutTarget;
    strict=:error,
    only_nodes=get(target.rendering_options, :only_nodes, []),
    ignore_nodes=get(target.rendering_options, :ignore_nodes, []),
    kwargs...
)
    sch.checked[] || error(
        "Cannot render an unchecked Schematic. Run check!(sch::Schematic), or override by setting sch.checked[] = true (not recommended!)"
    )
    include_node = node_inclusion(sch, only_nodes, ignore_nodes)
    DeviceLayout.reset_render_kwarg_warnings!()
    reopen_logfile(sch, :render)
    # Reset so that `strict` judges only this render, not an earlier one of `sch`
    delete!(sch.logger.max_level_logged, :render)
    try
        with_logger(sch.logger) do
            with_geometry_resolution_context() do
                return render!(
                    cs,
                    selected_coordinate_system(sch, include_node);
                    _without_node_selection(_maps(target))...,
                    kwargs...
                )
            end
        end
    finally
        close_logfile(sch)
    end
    check_render_strict(sch, strict, :render)
    return cs
end

DeviceLayout.save_render(
    image_path::AbstractString,
    sch::Schematic,
    target::LayoutTarget;
    kwargs...
) = _save_render_through_target(image_path, sch, target; kwargs...)

function check_render_strict(sch::Schematic, strict, stage::Symbol)
    if strict == :error
        max_level_logged(sch, stage) >= Logging.Error && error(
            "encountered errors while rendering. See $(sch.logger.logname) for details. " *
            "Render with `strict=:no` to continue anyway (not recommended except for debugging)."
        )
    elseif strict == :warn
        max_level_logged(sch, stage) >= Logging.Warn && error(
            "encountered warnings while rendering. See $(sch.logger.logname) for details. " *
            "Render with `strict=:error` to allow warnings while still failing on errors."
        )
    elseif strict != :no
        @warn "keyword `strict` in `render!` should be `:error`, `:warn`, or `:no` " *
              "(got `:$strict`). Proceeding as though `strict=:no` were used."
    end
    return nothing
end
