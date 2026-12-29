"""
    WeatherVane{T} <: AbstractComponent{T}

A component with empty geometry and an 8-point compass of hooks at the origin.
"""
@compdef struct WeatherVane{T} <: AbstractComponent{T}
    name::String = "vane"
end
WeatherVane(; kwargs...) = WeatherVane{typeof(1.0UPREFERRED)}(; kwargs...)
hooks(::WeatherVane{T}) where {T} = compass(p0=zero(Point{T}))

"""
    Spacer{T} <: AbstractComponent{T}

A component with empty geometry and an 8-point [compass](@ref SchematicDrivenLayout.compass) of hooks at each of two points separated by `p1`.

# Parameters

  - `name`: The name of the spacer
  - `p1`: The endpoint of the spacer

# Hooks

  - `p0_east`: Hook at the origin, with `in_direction` pointing "east" (positive x direction)
  - `p0_northeast`
  - `p0_north`
  - ...
  - `p0_southeast`
  - `p1_east`: Hook at `p1`, with `in_direction` pointing "east" (positive x direction)
  - `p1_northeast`
  - ...
  - `p1_southeast`
"""
@compdef struct Spacer{T} <: AbstractComponent{T}
    name::String = "spacer"
    p1::Point{T} = zero(Point{T})
end
Spacer(; kwargs...) = Spacer{typeof(1.0UPREFERRED)}(; kwargs...)
Spacer(dx, dy; kwargs...) = Spacer(; p1=Point(dx, dy), kwargs...)
function hooks(s::Spacer{T}) where {T}
    return merge(compass("p0_", p0=zero(Point{T})), compass("p1_", p0=s.p1))
end

"""
    struct ArrowAnnotation{T} <: AbstractComponent{T}
        name::String = "arrow"
        length = 0.032mm
        width = 0.005mm
        text::String = ""
        textsize = 0.025mm
        meta = SemanticMeta(:annotation)
    end

An arrow with a given length and width along with a text annotation in the layer given by `meta`.

# Hooks

  - `nock`: The base of the arrow, with inward direction along the arrow
  - `tip`: The tip of the arrow, with inward direction opposite the arrow
"""
@compdef struct ArrowAnnotation{T} <: AbstractComponent{T}
    name::String = "arrow"
    length::T = 32 * DeviceLayout.onemicron(T)
    width::T = 5 * DeviceLayout.onemicron(T)
    text::String = ""
    textsize::T = 25 * DeviceLayout.onemicron(T)
    meta = SemanticMeta(:annotation)
end
ArrowAnnotation(; kwargs...) = ArrowAnnotation{typeof(1.0UPREFERRED)}(; kwargs...)

# Draw an arrow from left to right
function _geometry!(cs::CoordinateSystem, ac::ArrowAnnotation)
    (; length, width, text, textsize) = ac
    rect = centered(Rectangle(length, width))
    zer = zero(width)
    tip_edge = [Point(zer, zer), Point(3 * width, 3 * width), Point(zer, 6 * width)]
    tip = Polygon(vcat(tip_edge, reverse(tip_edge) .- Point(width, zer)))
    tip = Align.flushright(tip, rect, offset=width, centered=true)
    arrow = union2d(rect, tip)

    text_cs = polytext(text, PolyTextSansMono(textsize, ac.meta))

    text_dummy = Cell("temp", nm)
    render!(text_dummy, text_cs; map_meta=(meta) -> GDSMeta())
    lx = bounds(text_dummy).ur.x - bounds(text_dummy).ll.x

    render!(cs, arrow, ac.meta)
    return push!(cs.refs, sref(text_cs, Point(-lx + length / 2, zero(width))))
end

# Define a hook at the base of the arrow, pointing in the same direction
# Plus a hook at the tip of the arrow, pointing in the opposite direction
function hooks(ac::ArrowAnnotation)
    zer = zero(ac.length)
    nockhook = PointHook(Point(-ac.length / 2, zer), pi)
    tiphook = PointHook(ac.length / 2, zer, 0)
    return (nock=nockhook, tip=tiphook)
end

"""
    struct GDSComponent{T} <: AbstractComponent{T}
    GDSComponent(cell:Cell, hooks=compass(), parameters=(;))
    GDSComponent([name::String=uniquename(cellname),]
        filename::String,
        cellname::String,
        hooks=compass(),
        parameters=(;))

A component with geometry corresponding to an explicit `Cell`.

The `Cell` can be provided to the constructor directly, or as the path to a `.gds` file
together with the name of a top-level cell in that file.

Hooks are supplied by the user, with a default of [`compass()`](@ref).

Users can specify their own `NamedTuple` of `parameters`. These parameters have no
effect on geometry or hooks.
"""
struct GDSComponent{T} <: AbstractComponent{T}
    name::String
    cell::Cell{T}
    hooks::NamedTuple
    parameters::NamedTuple
    _geometry::CoordinateSystem{T} # For consistency with @compdef-ed components
    function GDSComponent{T}(n, c, h, p) where {T}
        return new{T}(n, c, h, p, CoordinateSystem{T}(n))
    end
end

GDSComponent(
    filename::String,
    cellname::String,
    hooks::NamedTuple=compass(),
    parameters::NamedTuple=DEFAULT_GDSCOMPONENT_PARAMS
) = GDSComponent(uniquename(cellname), filename, cellname, hooks, parameters)

GDSComponent(
    cell::Cell{T},
    hooks::NamedTuple=compass(),
    parameters::NamedTuple=DEFAULT_GDSCOMPONENT_PARAMS
) where {T} = GDSComponent{T}(uniquename(cell.name), cell, hooks, parameters)

function GDSComponent(
    name::String,
    filename::String,
    cellname::String,
    hooks::NamedTuple,
    parameters::NamedTuple=DEFAULT_GDSCOMPONENT_PARAMS
)
    cell_dict = load(filename)
    l_cell = cell_dict[cellname]
    l_cell.name = name
    return GDSComponent{coordinatetype(l_cell)}(name, l_cell, hooks, parameters)
end

const DEFAULT_GDSCOMPONENT_PARAMS = (;)
default_parameters(::Type{<:GDSComponent}) = DEFAULT_GDSCOMPONENT_PARAMS

function _geometry!(cs::CoordinateSystem, l::GDSComponent)
    return place!(cs, l.cell)
end

hooks(c::GDSComponent) = c.hooks

"""
    struct BasicComponent{T} <: AbstractComponent{T}
    BasicComponent(cs::CoordinateSystem{T}, hooks=(;))

A simple `AbstractComponent` that acts as a lightweight wrapper for a `CoordinateSystem`.

The component `geometry` is a fixed `CoordinateSystem`, provided to the constructor along with `hooks`.
"""
struct BasicComponent{T} <: AbstractComponent{T}
    name::String
    geometry::CoordinateSystem{T}
    hooks
    function BasicComponent(cs::CoordinateSystem{T}, hooks=compass()) where {T}
        newcs = copy(cs)
        newcs.name = uniquename(name(cs))
        return new{T}(name(cs), newcs, hooks)
    end
end
hooks(c::BasicComponent) = c.hooks
geometry(c::BasicComponent) = c.geometry

"""
    struct BasicCompositeComponent{T} <: AbstractCompositeComponent{T}
    BasicCompositeComponent(g::SchematicGraph; coordtype=typeof(1.0UPREFERRED),
        hook_map=Dict{Pair{Int, Symbol}, Symbol}())

A simple `AbstractCompositeComponent` that acts as a lightweight wrapper for a `SchematicGraph`.

The component `scc = BasicCompositeComponent(g)` copies `g` and generates
its geometry as `plan(g).coordinate_system`.

`hooks(scc)` returns a `NamedTuple` with the hook `h` of the `i`th subcomponent as `_i_h`.
An entry `(i => h) => name` in `hook_map` makes that hook available as `name` instead,
as in [`map_hooks`](@ref). For example,
`BasicCompositeComponent(g; hook_map=Dict((2 => :readout) => :readout))` exposes the
`readout` hook of node 2 as `:readout` rather than `:_2_readout`. Names in `hook_map` must
be unique and must not have the form `_i_h`, other than the hook's own `_i_h` name.

Parameters are set indirectly by the internal `SchematicGraph`:

  - `name`: `g.name`, from which the component's unique name is generated
  - `sub_parameters`: A tuple of `NamedTuple`s containing the subcomponent parameters in order

A `BasicCompositeComponent` instance can also be used as a constructor, taking the argument
`param_sets` (a tuple of parameters for each subcomponent, in order), along with keyword
arguments `_i_param` for a parameter named `param` in subcomponent `i`.
Default values are provided by the components in `g`.

````
    (cc::BasicCompositeComponent)(
        param_sets::Tuple = ();
        kwargs...)
````

Create a version of `cc` with different subcomponent parameters.

Argument `param_sets` is a tuple of `NamedTuple`s containing each subcomponent's parameters.
If it is not empty, it must have a `NamedTuple`s for each subcomponent, even an empty one.

Keyword arguments are `_i_param` for a parameter named `param` in subcomponent `i`.
Default values are provided by the components in `g`. The new component keeps the `hook_map`
of `cc`.
"""
struct BasicCompositeComponent{T} <: AbstractCompositeComponent{T}
    graph::SchematicGraph
    _schematic::Schematic{T}
    _hooks::Dict{Symbol, Union{Hook, Vector{<:Hook}}}
    hook_map::Dict{Pair{Int, Symbol}, Symbol}
    function BasicCompositeComponent(
        g::SchematicGraph;
        coordtype=typeof(1.0UPREFERRED),
        hook_map=Dict{Pair{Int, Symbol}, Symbol}()
    )
        hook_map = Dict{Pair{Int, Symbol}, Symbol}(hook_map)
        _check_unique_hook_names(hook_map)
        _check_unreserved_hook_names(hook_map)
        newg = SchematicGraph(g.name, g.parameter_set)
        add_graph!(newg, g; id_prefix="")
        sch = Schematic{coordtype}(newg; log_dir=nothing)
        sch.coordinate_system.name = uniquename(name(g))
        return new{coordtype}(
            newg,
            sch,
            Dict{Symbol, Union{Hook, Vector{<:Hook}}}(),
            hook_map
        )
    end
end

function _check_unique_hook_names(hook_map::Dict{Pair{Int, Symbol}, Symbol})
    mapped_names = collect(values(hook_map))
    repeated = unique(n for n in mapped_names if count(==(n), mapped_names) > 1)
    isempty(repeated) || throw(
        ArgumentError(
            "`hook_map` gives more than one hook the name $(join(repeated, ", "))"
        )
    )
    return nothing
end

# A mapped name of the form `_i_h` could be read as another subcomponent's hook in `flatten`
function _check_unreserved_hook_names(hook_map::Dict{Pair{Int, Symbol}, Symbol})
    reserved = [
        mapped for (subcomponent_hook, mapped) in hook_map if
        something(_tryparse_generated_hookname(mapped), subcomponent_hook) !=
        subcomponent_hook
    ]
    isempty(reserved) || throw(
        ArgumentError(
            "`hook_map` gives hooks the names $(join(reserved, ", ")) of the form `_i_h`, \
             which are kept for the hooks' own `_i_h` names; choose other names"
        )
    )
    return nothing
end

name(c::BasicCompositeComponent) = c.graph.name
coordsys_name(c::BasicCompositeComponent) = c._schematic.coordinate_system.name

function (cc::BasicCompositeComponent)(
    compname::String=name(cc),
    param_sets::Tuple=();
    kwargs...
)
    length(param_sets) == 0 && (param_sets = Tuple(repeat([(;)], length(components(cc)))))
    idx_param_values = [(decompose_basic_composite(k)..., v) for (k, v) in kwargs]
    new_g = SchematicGraph(compname, cc.graph.parameter_set)
    cc2 = BasicCompositeComponent(new_g; coordtype=coordinatetype(cc), hook_map=cc.hook_map)
    g2 = graph(cc2)
    add_graph!(g2, cc.graph; id_prefix="")
    for (idx, p) in enumerate(param_sets)
        ipv_idx = filter(ipv -> ipv[1] == idx, idx_param_values)
        p_kw = map(ipv_idx) do tup
            return tup[2] => tup[3]
        end
        p = merge(p, (; p_kw...))
        length(p) == 0 && continue
        comp = component(nodes(g2)[idx])
        newcomp = set_parameters(comp; p...)
        nodes(g2)[idx].component = newcomp
    end
    return cc2
end

function decompose_basic_composite(s::Symbol)
    (_, idx, sym) = split(String(s), "_", limit=3)
    n_idx = parse(Int, idx)
    return n_idx => Symbol(sym)
end

"""
    parameters(cc::BasicCompositeComponent)

Retrieve the parameters set indirectly by `cc`'s internal `SchematicGraph`:

  - `name`: `g.name`, from which the component's unique name is generated
  - `sub_parameters`: A tuple of `NamedTuple`s containing the subcomponent parameters in order
"""
parameters(cc::BasicCompositeComponent) =
    (; name=name(cc), sub_parameters=(parameters.(components(cc.graph))...,))

default_parameters(cc::BasicCompositeComponent) = parameters(cc)

map_hooks(cc::BasicCompositeComponent) = cc.hook_map

# Hooks are resolved from their names alone. Looking through the hooks of each subcomponent
# would plan nested composites and take milliseconds per lookup in `flatten`.
function decompose_hookname(cc::BasicCompositeComponent, s::Symbol)
    hook_map = map_hooks(cc)
    for (subcomponent_hook, mapped) in hook_map
        mapped == s && return subcomponent_hook
    end
    array_element = split_array_index(s)
    if !isnothing(array_element)
        (stem, k) = array_element
        for ((i, h), mapped) in hook_map
            mapped == stem && return i => Symbol(h, "_", k)
        end
    end
    subcomponent_hook = _tryparse_generated_hookname(s)
    # `_1_foo_2` is element 2 of a mapped hook array `foo`, or a scalar hook `foo_2`. Only
    # `hooks(cc)`, which plans, can tell, so it's checked last.
    if isnothing(subcomponent_hook) ||
       (_is_mapped_hook(hook_map, subcomponent_hook) && !haskey(hooks(cc), s))
        error("No hook $s found in composite component $(name(cc)). \
               Available hooks: $(keys(hooks(cc))).")
    end
    return subcomponent_hook
end

# `i => h` for a name `_i_h`, otherwise `nothing`
function _tryparse_generated_hookname(s::Symbol)
    parts = split(String(s), "_"; limit=3)
    (length(parts) == 3 && isempty(parts[1]) && !isempty(parts[3])) || return nothing
    i = tryparse(Int, parts[2])
    return isnothing(i) ? nothing : i => Symbol(parts[3])
end

# Whether `h` of subcomponent `i` is mapped, alone or as an element of a mapped hook array
function _is_mapped_hook(
    hook_map::Dict{Pair{Int, Symbol}, Symbol},
    (i, h)::Pair{Int, Symbol}
)
    haskey(hook_map, i => h) && return true
    array_element = split_array_index(h)
    isnothing(array_element) && return false
    (stem, _) = array_element
    return haskey(hook_map, i => stem)
end
graph(c::BasicCompositeComponent) = c.graph
