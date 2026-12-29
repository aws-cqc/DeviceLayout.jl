"""
    abstract type AbstractCompositeComponent{T} <: AbstractComponent{T}

An `AbstractComponent` with geometry derived from that of a `SchematicGraph` of subcomponents.

The alias `CompositeComponent = AbstractCompositeComponent{typeof(1.0UPREFERRED)}` is provided for convenience.

A standard `Component` `c` is described by its [`geometry(c)`](@ref), [`parameters(c)`](@ref), and
[`hooks(c)`](@ref). In contrast, a `CompositeComponent` `cc` also has `parameters`, but
is otherwise described at the level of [`graph(cc)`](@ref) and [`map_hooks(cc)`](@ref),
which define a relationship between the `CompositeComponent` and the geometry and hooks of its
subcomponents.

If a `SchematicGraph` `g` contains a node with a `CompositeComponent`, then the subgraph
`graph(cc)` will be accessible to inspection tools for `g`. For example, `find_components`
can return nodes in the subgraph. You can also `flatten(g)` to simply replace
`cc`'s node with `graph(cc)`.

The list of subcomponents in the graph can be obtained with `components(cc)` (equivalent to
`components(graph(cc))`).

# Implementing subtypes

Components must have a `name` field. Defining components with [`@compdef`](@ref) is
recommended, since it creates a `name` field if not specified, allows specification
of default parameters, creates fields for storing the schematic, graph, and
hooks after they are first calculated, and defines a `default_parameters` method.

A `CompositeComponent` must implement the following specializations:

  - `_build_subcomponents`: Returns a `Tuple` of subcomponents
  - `_graph!(g::SchematicGraph, cc::MyComponent, subcomps::NamedTuple)`: Populates and connects the schematic graph corresponding to `cc`,
    where `subcomps` contains the results of `_build_subcomponents` keyed by name
  - `map_hooks(::Type{MyComponent})`: A `Dict{Pair{Int, Symbol}, Symbol}` mapping subcomponent hooks
    to hooks presented by the composite component.

If you define your own abstract composite component subtype, you should define
`SchematicDrivenLayout.iscomposite(::Val{:MyAbstractCompositeComponent}) = true` to allow
the `@compdef` macro to recognize that the component is composite.
"""
abstract type AbstractCompositeComponent{T} <: AbstractComponent{T} end

"""
    const CompositeComponent = AbstractCompositeComponent{typeof(1.0UPREFERRED)}

`CompositeComponent` is an alias for `AbstractCompositeComponent` with the coordinate type `typeof(1.0UPREFERRED)`.

[`DeviceLayout.UPREFERRED`](@ref) is a constant set according to the `unit` preference in `Project.toml` or `LocalPreferences.toml`.
The default (`"PreferNanometers"`) gives `const UPREFERRED = DeviceLayout.nm`, with mixed-unit operations
preferring conversion to `nm`.
"""
const CompositeComponent = AbstractCompositeComponent{typeof(1.0UPREFERRED)}
iscomposite(::T) where {T <: AbstractComponent} = (T <: AbstractCompositeComponent)
iscomposite(::Val{:AbstractCompositeComponent}) = true # For @compdef, since we can't eval
iscomposite(::Val{:CompositeComponent}) = true
# Define your own iscomposite if you want to use `@compdef` with your own abstract supertype
iscomposite(::Any) = false

function Base.getproperty(cc::T, s::Symbol) where {T <: AbstractCompositeComponent}
    if hasfield(T, s)
        return getfield(cc, s)
    else
        return getproperty(graph(cc), s)
    end
end

"""
    graph(cc::AbstractCompositeComponent)

The `SchematicGraph` represented by `cc`.
"""
function graph(c::AbstractCompositeComponent)
    !isempty(c._graph.nodes) && return c._graph
    comps = _build_subcomponents(c)
    _graph!(c._graph, c, subcomp_namedtuple(comps))
    return c._graph
end

function subcomp_namedtuple(comp_tuple)
    u_comps = unique(comp_tuple)
    keys = Symbol.(name.(u_comps))
    # Will throw "duplicate field name" error if different components share a name
    return NamedTuple{(keys...,)}(u_comps)
end

# If a named tuple is provided, the tuple element names are used for sub-componenet fields
subcomp_namedtuple(comp_tuple::NamedTuple) = comp_tuple

# Subtypes must implement _build_subcomponents(c::MyCompositeComponent)
function _build_subcomponents end

# Subtypes must implement _graph!(::SchematicGraph, ::MyCompositeComponent, ::NamedTuple)
function _graph! end

"""
    geometry(cc::AbstractCompositeComponent)

Return the `CoordinateSystem` resulting from `plan(graph(cc)).coordinate_system`.
"""
function geometry(cc::AbstractCompositeComponent)
    return geometry_from_graph(cc)
end

function schematic(cc::AbstractCompositeComponent)
    !isempty(cc._schematic.ref_dict) && return cc._schematic
    floorplan = plan(
        graph(cc);
        strict=current_logger() isa SchematicLogger ? :no : :error,
        log_dir=nothing,
        id_prefix=(cc._schematic.coordinate_system.name * COMPOSITE_NODE_ID_SEPARATOR)
    )
    append_coordsys!(cc._schematic.coordinate_system, floorplan.coordinate_system)
    for (k, v) in pairs(floorplan.ref_dict)
        cc._schematic.ref_dict[k] = v
    end
    cc._schematic.checked[] = true # Skip check
    return cc._schematic
end

const COMPOSITE_NODE_ID_SEPARATOR = "__"

function geometry_from_graph(cc::AbstractCompositeComponent)
    return schematic(cc).coordinate_system
end

compose_hookname(cc::AbstractCompositeComponent, i::Int, h::Symbol) =
    get(map_hooks(cc), (i => h), Symbol("_$(i)_$h"))

function decompose_hookname(cc::AbstractCompositeComponent, comp_h::Symbol)
    g = graph(cc)
    array_element = split_array_index(comp_h)
    element_hook = nothing
    for (i, node) in enumerate(nodes(g))
        c = component(node)
        # Only names are needed, and `hooks` of an unplanned route warns
        hooknames = c isa RouteComponent ? (:p0, :p1) : keys(hooks(c))
        for h in Iterators.flatten((hooknames, keys(additional_hooks(g, node))))
            composed = compose_hookname(cc, i, h)
            composed == comp_h && return i => h
            # A hook's own name comes before an element of a hook array with that name
            if isnothing(element_hook) && !isnothing(array_element)
                (stem, k) = array_element
                composed == stem && (element_hook = i => Symbol(h, "_", k))
            end
        end
    end
    !isnothing(element_hook) && return element_hook
    return error("No hook $comp_h found in composite component $(name(cc)). \
               Available hooks: $(keys(hooks(cc))).")
end

# `name => k` for a name `name_k`, element `k` of a hook array `name`, otherwise `nothing`
function split_array_index(s::Symbol)
    stem_k = rsplit(String(s), "_"; limit=2)
    length(stem_k) == 2 || return nothing
    k = tryparse(Int, stem_k[2])
    return isnothing(k) ? nothing : Symbol(stem_k[1]) => k
end

"""
    map_hooks(cc::AbstractCompositeComponent)
    map_hooks(cc::Type{<:AbstractCompositeComponent})

A `Dict{Pair{Int, Symbol}, Symbol}` mapping subcomponent hooks to composite hooks.

For example, the entry `(2 => :readout) => :readout_2` means the `readout` hook for
the subcomponent in `graph(cc)`'s node 2 will be available as `hooks(cc).readout_2`
in the composite geometry.

Subcomponent `Hook`s that are not mapped will still be available as `:_\$(i)_\$h`,
where `i` is the subcomponent's node index in `graph(cc)` and `h` is the hook name.
In other words, the above example would have the fallback default `:_2_readout`.
"""
function map_hooks(::Type{T}) where {T <: AbstractCompositeComponent}
    return Dict{Pair{Int, Symbol}, Symbol}()
end
map_hooks(::T) where {T <: AbstractCompositeComponent} = map_hooks(T)
# Subtypes should implement map_hooks(::Type{MyCompositeComponent})
# returning type Dict{Pair{Int, Symbol}, Symbol}

"""
    hooks(cc::AbstractCompositeComponent)

`Hook`s for the composite geometry, placed at corresponding hooks of the subcomponents.

# Hooks

A hook `hcc` is returned for each hook (name `h`) of every subcomponent node (index `i`). If
`keys(map_hooks(cc))` contains `i => h`, then the corresponding composite hook is
`map_hooks(cc)[h]`. Otherwise, it is `_\$(i)_\$h`.
"""
hooks(cc::AbstractCompositeComponent) =
    map_hook_metadata(composite_hooks(cc), composite_map_meta(cc))

# Hooks before any `map_meta`, cached in `cc._hooks` if `cc` has that field
function composite_hooks(cc::T) where {T <: AbstractCompositeComponent}
    if hasfield(T, :_hooks)
        !isempty(cc._hooks) && return (; pairs(cc._hooks)...)
    end
    floorplan = schematic(cc)
    hooknames_cc_hooks_pairs = [pairs(hooks(floorplan, node)) for node in nodes(graph(cc))]
    cc_hook_pairs = [
        compose_hookname(cc, i, hookname) => h for
        (i, hpairs) in enumerate(hooknames_cc_hooks_pairs) for (hookname, h) in hpairs
    ]
    if hasfield(T, :_hooks)
        for (name, hook) in cc_hook_pairs
            cc._hooks[name] = hook
        end
    end
    cc_names = first.(cc_hook_pairs)
    cc_hooks = last.(cc_hook_pairs)
    return NamedTuple{(cc_names...,)}(cc_hooks)
end

"""
    hooks(cc::AbstractCompositeComponent, subcompname::String, h::Symbol)

Attempts to retrieve the composite hook corresponding to hook `h` of a `Component`
with name `subcompname` (either its unique name or its name parameters). Will emit an error if the
name is ambiguous.
"""
function hooks(cc::AbstractCompositeComponent, subcompname::String, h::Symbol)
    idx = findall(
        (c) -> (parameters(c).name == subcompname || name(c) == subcompname),
        components(cc)
    )
    length(idx) > 1 && error(
        "Composite component $(name(cc)) has components $(name.(components(cc))...) at indices \
  $(idx...). Use `hooks(cc::AbstractCompositeComponent, idx::Int, $h` to
  specify hook unambiguously."
    )
    return hooks(cc, compose_hookname(cc, first(idx), h))
end

"""
    hooks(cc::AbstractCompositeComponent, i::Int, h::Symbol)
    hooks(cc::AbstractCompositeComponent, (i=>h)::Pair{Int, Symbol})

The composite hook corresponding to hook `h` of `components(cc)[i]`.
"""
hooks(cc::AbstractCompositeComponent, i::Int, h::Symbol) =
    hooks(cc, compose_hookname(cc, i, h))
hooks(cc::AbstractCompositeComponent, p::Pair{Int, Symbol}) = hooks(cc, first(p), last(p))

"""
    subcomponents(cc::AbstractCompositeComponent)

The unique `Component`s in the `SchematicGraph` represented by `cc`, as a `NamedTuple`.

The components are `unique(components(graph(cc)))`, and the `NamedTuple` keys are the subcomponent
names.
"""
subcomponents(cc::AbstractCompositeComponent) = subcomp_namedtuple(components(graph(cc)))
Base.getindex(cc::AbstractCompositeComponent, I) = graph(cc)[I]
function Base.getindex(c::AbstractCompositeComponent, nom::AbstractString, index::Integer=1)
    inds = findall(x -> name(x) == nom, components(c))
    return components(c)[inds[index]]
end

"""
    components(cc::AbstractCompositeComponent)

A list of the components in the subgraph of `cc`. Equivalent to `components(graph(cc))`

Unlike `subcomponents`, `components` will return a component for every node, even if multiple
nodes use the same component.
"""
components(cc::AbstractCompositeComponent) = components(graph(cc))

transformation(d::AbstractCompositeComponent, e::ComponentNode) =
    transformation(schematic(d), e)

"""
    flatten(g::SchematicGraph; depth=-1)

Create a copy of `g` with all `AbstractCompositeComponent`s replaced by their graphs.

For non-composite components, the identical `ComponentNode`s will be preserved.

# Keywords

  - `depth`: How many times to iteratively flatten top-level `AbstractCompositeComponent`s.
    If negative, will repeat until no `AbstractCompositeComponent`s remain.
"""
function DeviceLayout.flatten(g::SchematicGraph; depth=-1)
    g2 = _flatten(g, depth)
    depth = depth - 1
    composite_indices = find_components(AbstractCompositeComponent, g2, depth=1)
    while depth != 0 && !isempty(composite_indices)
        g2 = _flatten(g2, depth)
        depth = depth - 1
        composite_indices = find_components(AbstractCompositeComponent, g2, depth=1)
    end
    return g2
end

function _flatten(g::SchematicGraph, depth)
    g2 = SchematicGraph(g.name, g.parameter_set)
    for (k, v) in g.namecounter
        g2.namecounter[k] = v
    end
    # For each original node, add the node or subgraph
    nodemap = Dict{Int, UnitRange{Int}}() # Map original index to new index range
    replaced = Set{Int}() # Original indices of composite nodes replaced by their graphs
    for (idx, node) in enumerate(nodes(g))
        comp = component(node)
        if depth != 0 && comp isa AbstractCompositeComponent
            nv0 = length(nodes(g2))
            # Note that flatten(graph(comp), depth=depth-1) doesn't work
            # Because composite component hook mapping only allows us to identify subcomponent indices at the top level
            # So we get the raw subgraph and flatten iteratively outside this loop
            subg = graph(comp)
            nodemap[idx] = (nv0 + 1):(nv0 + length(nodes(subg)))
            push!(replaced, idx)
            add_graph!(g2, subg; id_prefix=(node.id * "."))
            # vertex properties are lost, except for additional_hooks, which get assigned to root
            # alongside the root's own
            add_hooks = additional_hooks(g, node)
            !isempty(add_hooks) && set_props!(
                g2.graph,
                nv0 + 1,
                Dict(
                    :additional_hooks =>
                        merge(additional_hooks(g2, g2[nv0 + 1]), add_hooks)
                )
            )
        else
            g2.node_dict[Symbol(node.id)] = node
            push!(g2.nodes, node)
            add_vertex!(g2, copy(MetaGraphs.props(g.graph, idx)))
            nodemap[idx] = length(nodes(g2)):length(nodes(g2))
        end
    end
    # For each edge, add that edge between 
    for edge in edges(g.graph)
        eprops = copy(MetaGraphs.props(g.graph, edge))
        # Indices and hook symbols in original graph
        s, d = Tuple(edge)
        hsym_s = get_prop(g, g[s], g[d], g[s])
        hsym_d = get_prop(g, g[s], g[d], g[d])
        # Indices and hook symbols in flattened graph. An additional hook of a replaced node
        # stays on the root of its graph, where it was moved above.
        s2, hsym_s2 = if s in replaced && !haskey(additional_hooks(g, g[s]), hsym_s)
            n_idx, h_c = decompose_hookname(component(g[s]), hsym_s)
            nodemap[s][n_idx], h_c
        else
            first(nodemap[s]), hsym_s
        end
        d2, hsym_d2 = if d in replaced && !haskey(additional_hooks(g, g[d]), hsym_d)
            n_idx, h_c = decompose_hookname(component(g[d]), hsym_d)
            nodemap[d][n_idx], h_c
        else
            first(nodemap[d]), hsym_d
        end
        eprops[:nodehooks] =
            Dict{ComponentNode, Symbol}(g2[s2] => hsym_s2, g2[d2] => hsym_d2)
        add_edge!(g2.graph, s2, d2, eprops)
    end
    return g2
end

"""
    filter_parameters(subcomp::AbstractComponent, comp::AbstractComponent; prefix=name(subcomp) * "_", except=Symbol[])
    filter_parameters(subcomp::Type{<:AbstractComponent}, comp::AbstractComponent; prefix="", except=Symbol[])

Return the parameters of `comp` that match `prefix * param` where `param` is the name of a parameter of `subcomp`, as a collection of `param => value` pairs.

Ignores any parameters of `comp` whose name matches a `Symbol` in `except`. Also ignores the `name` parameter if `prefix` is empty.

Intended as a utility for passing parameters down to subcomponents.

`subcomp` can be an `AbstractComponent` instance or subtype. If it is an instance, the prefix defaults to
the subcomponent name followed by an underscore. If it is a type, the default prefix is empty.

```julia
@compdef struct MyCompositeComponent <: CompositeComponent
    templates = (;
        subcomp1=MySubComponent(; name="subcomp1"),
        subcomp2=MySubComponent(; name="subcomp2")
    )
    subcomp1_width = 2mm
    length = 2mm
end

@compdef struct MySubComponent <: Component
    width = 1mm
    length = 1mm
end

function SchematicDrivenLayout._build_subcomponents(cc::MyCompositeComponent)
    # Matching with no prefix: (; length=...)
    shared_params = filter_parameters(MySubComponent, cc)
    # Matching with prefix: (; width=...)
    subcomp1_overrides = filter_parameters(cc.templates.subcomp1, cc)
    @component subcomp1 = cc.templates.subcomp1(; subcomp1_overrides..., shared_params...)
    @component subcomp2 = cc.templates.subcomp2(; shared_params...)
    return (subcomp1, subcomp2)
end
```
"""
function filter_parameters(
    subcomp::AbstractComponent,
    comp;
    prefix=name(subcomp) * "_",
    except=Symbol[]
)
    return _filter_parameters(subcomp, comp, prefix, except)
end

function filter_parameters(
    subcomp::Type{<:AbstractComponent},
    comp;
    prefix="",
    except=Symbol[]
)
    return _filter_parameters(subcomp, comp, prefix, except)
end

function _filter_parameters(subcomp, comp, prefix, except)
    if isempty(prefix)
        result = filter(
            kv ->
                first(kv) in parameter_names(subcomp) &&
                    !(first(kv) in except) &&
                    !(first(kv) == :name),
            pairs(parameters(comp))
        )
        isempty(result) &&
            @warn "No shared parameters found in $(typeof(subcomp)) and $(typeof(comp))"
        return result
    end

    prefixed_params = filter(
        kv -> startswith(string(first(kv)), prefix) && !(first(kv) in except),
        pairs(parameters(comp))
    )
    isempty(prefixed_params) &&
        @warn "No parameters of $(typeof(subcomp)) found with prefix '$prefix' in $(typeof(comp))"

    unprefixed_params = map(collect(pairs(prefixed_params))) do (prefixed_name, value)
        unprefixed_name =
            Symbol(only(split(string(prefixed_name), prefix; limit=2, keepempty=false)))
        return unprefixed_name => value
    end
    return filter(kv -> first(kv) in parameter_names(subcomp), Dict(unprefixed_params))
end

function create_component(
    ::Type{T},
    ps::ParameterSet,
    address::String
) where {T <: AbstractCompositeComponent}
    sub = _resolve_namespace(ps, address)
    # Build the private `_graph` with the ROOT `ps` attached so that, inside
    # `_build_subcomponents`, `parameter_set(cc._graph) === ps`. The non-
    # composite scoped form handles leaf extraction + access tracking; we
    # bypass the composite-specific rejection method below via `invoke`.
    nm = get(leaf_params(sub), :name, default_parameters(T).name)
    _graph = SchematicGraph(uniquename(nm), ps)
    return invoke(
        create_component,
        Tuple{Type{<:AbstractComponent}, ParameterSet},
        T,
        sub;
        _graph=_graph
    )
end

# A composite rebuilt with new parameters keeps the `ParameterSet` attached to its graph
# (by `create_component(T, ps, address)`), so that its `_build_subcomponents` still sees it.
# Without one, the constructor's own fresh graph is used as before.
function set_parameters(
    c::AbstractCompositeComponent,
    name::String=name(c),
    params::NamedTuple=parameters(c);
    kwargs...
)
    # Not every composite has a private `_graph` (`BasicCompositeComponent` has `graph`)
    ps = hasfield(typeof(c), :_graph) ? parameter_set(c._graph) : nothing
    isnothing(ps) && return create_component(typeof(c), name, params; kwargs...)
    nm = get(kwargs, :name, name) # `kwargs` win over `name`, as in `create_component`
    return create_component(
        typeof(c),
        name,
        params;
        _graph=SchematicGraph(uniquename(nm), ps),
        kwargs...
    )
end

# Attach `ps` itself (replacing any `ParameterSet` `c` carries) before applying it, so that
# `_build_subcomponents` of the result reads the set its parameters came from. The rebuilds
# in the generic method keep it attached.
function set_parameters(
    c::AbstractCompositeComponent,
    ps::ParameterSet,
    address::String;
    kwargs...
)
    # Composites without a private `_graph` have nowhere to attach `ps`
    if hasfield(typeof(c), :_graph)
        c = create_component(
            typeof(c),
            name(c),
            parameters(c);
            _graph=SchematicGraph(uniquename(name(c)), ps)
        )
    end
    return invoke(
        set_parameters,
        Tuple{AbstractComponent, ParameterSet, String},
        c,
        ps,
        address;
        kwargs...
    )
end

# Chained-dot form `create_component(T, ps.components.x)` on a composite has
# no reference to the root PS, so it can't produce a PS-ready `_graph`.
# Redirect the user to the address-string form with a clear error.
function create_component(::Type{T}, ::ParameterSet) where {T <: AbstractCompositeComponent}
    throw(
        ArgumentError(
            "create_component(T <: AbstractCompositeComponent, ::ParameterSet) " *
            "requires the address form: `create_component(T, ps, address)`. " *
            "Composite components need a reference to the root ParameterSet."
        )
    )
end
