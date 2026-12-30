"""
    struct SolidModelTarget <: Target
        technology::ProcessTechnology
        bounding_layers::Vector{Symbol}
        levelwise_layers::Vector{Symbol}
        indexed_layers::Vector{Symbol}
        substrate_layers::Vector{Symbol}
        wave_port_layers::Vector{Symbol}
        ignored_layers::Vector{Symbol}
        retained_physical_groups::Vector{Tuple{String, Int}}
        rendering_options
        postrenderer
        prerenderer
    end

Contains information about how to render a `Schematic` to a 3D `SolidModel`.

The `technology` contains parameters like layer heights and thicknesses that are used
to position and extrude 2D geometry elements.

# Metadata Mapping

When rendering entities, metadata is mapped to physical group names as follows:

 1. If `m` is experimental solid model metadata (`SolidModelsExperimental.LayerRef` or `SolidModelsExperimental.LocatorMeta`), or if `layer(m) == layer(DeviceLayout.NORENDER_META)` (i.e., `:norender`), the entity is skipped and not rendered to the solid model.
 2. If `layer(m)` is in `ignored_layers`, the entity is skipped and not rendered to the solid model.
 3. The base name is taken from `layername(m)`.
 4. If `layer(m)` is in `levelwise_layers`, `"_L\$(level(m))"` is appended.
 5. If `layer(m)` is in `indexed_layers` and `layerindex(m) != 0`, `"_\$(layerindex(m))"` is appended.

# Rendering Options

The `rendering_options` include any keyword arguments to be passed down to the lower-level
`render!(::SolidModel, ::CoordinateSystem; kwargs...)`. The target also includes some
3D-specific options:

  - `bounding_layers`: A list of layer `Symbol`s. These layers are extruded according to `technology` to
    define the rendered volume, and then all other layers and `technology`-based extrusions are replaced with their
    intersection with the rendered volume.
  - `levelwise_layers`: A list of layer `Symbol`s to be turned into `PhysicalGroup`s "levelwise".
    That is, rather than create a single `PhysicalGroup` for all entities with the given layer symbol,
    a group is created for each `level` value `l` with `"_L\$l"` appended.
  - `indexed_layers`: A list of layer `Symbol`s to be turned into separate `PhysicalGroup`s with `"_\$i"` appended for each index `i`. These layers will be automatically indexed if not already present in a `Schematic`'s `index_dict`.
  - `substrate_layers`: A list of layer `Symbol`s for layers that are extruded by their
    `technology` into the substrate, rather than away from it.
  - `wave_port_layers`: A list of layer `Symbol`s for layers that are 1D line segments extruded to define wave port boundary conditions.
  - `ignored_layers`: A list of layer `Symbol`s for layers that should be ignored during rendering (mapped to `nothing`). This provides an alternative to using `NORENDER_META` for layers that should be conditionally ignored in solid model rendering but may be needed for other rendering targets.
  - `retained_physical_groups`: Vector of `(name, dimension)` tuples specifying which physical groups to keep after rendering. All other groups are removed.

The `postrenderer` is a list of geometry kernel commands that create new named groups of
entities from other groups, for example by geometric Boolean operations like intersection.
These follow the extrusions and `bounding_layers` intersections generated according to
the `technology` and `rendering_options`.

The `prerenderer`, given by the `prerender_ops` keyword, is a list of operations that
[`render_conformal!`](@ref)`(sm, sch, target)` uses instead of the `postrenderer` to form
groups, such as the metal, the substrate and the vacuum, from other groups before anything
is emitted. It is authored like the `postrenderer`, with the operations
[`union_geom2d!`](@ref) and [`difference_geom2d!`](@ref), which act on 2D groups of regions,
and `combine_groups` and `SolidModels.exclude_groups`, which act on 3D groups, such as the
technology's extrusions, by choosing the pieces into which `render_conformal!` cuts the
model, rather than on entities in the solid model. `SolidModels.extrude_z!` extrudes a 2D
group, such as one the operations form, to a 3D group, and `SolidModels.get_boundary` gives
the boundary of a 3D group, such as the surface of the bumps, as a 2D group. `render!`
doesn't use the `prerenderer`.

!!! warning "Experimental API"

    `prerender_ops`, its operations and `render_conformal!(sm, sch, target)` are experimental
    and may change in minor versions.
"""
struct SolidModelTarget <: Target
    technology::ProcessTechnology
    bounding_layers::Vector{Symbol}
    levelwise_layers::Vector{Symbol}
    indexed_layers::Vector{Symbol}
    substrate_layers::Vector{Symbol}
    wave_port_layers::Vector{Symbol}
    ignored_layers::Vector{Symbol}
    retained_physical_groups::Vector{Tuple{String, Int}}
    rendering_options
    postrenderer
    prerenderer
end
# The positional form without a `prerenderer`
SolidModelTarget(
    technology,
    bounding_layers,
    levelwise_layers,
    indexed_layers,
    substrate_layers,
    wave_port_layers,
    ignored_layers,
    retained_physical_groups,
    rendering_options,
    postrenderer
) = SolidModelTarget(
    technology,
    bounding_layers,
    levelwise_layers,
    indexed_layers,
    substrate_layers,
    wave_port_layers,
    ignored_layers,
    retained_physical_groups,
    rendering_options,
    postrenderer,
    []
)

SolidModelTarget(
    tech;
    bounding_layers=[],
    levelwise_layers=[],
    indexed_layers=[],
    substrate_layers=[],
    wave_port_layers=[],
    ignored_layers=[],
    prerender_ops=[],
    postrender_ops=[],
    retained_physical_groups=[],
    kwargs...
) = SolidModelTarget(
    tech,
    bounding_layers,
    levelwise_layers,
    indexed_layers,
    substrate_layers,
    wave_port_layers,
    ignored_layers,
    retained_physical_groups,
    (; solidmodel=true, retained_physical_groups=retained_physical_groups, kwargs...),
    postrender_ops,
    collect(Any, prerender_ops) # so that helpers can add any operation
)

function extrusion_ops(t::SolidModelTarget, sch::Schematic)
    ops = []
    for (layer, (thickness, dim)) in pairs(layer_extrusions_dz(t, sch))
        ext = dim == 1 ? "" : "_extrusion"
        push!(ops, (string(layer) * ext, SolidModels.extrude_z!, (layer, thickness, dim)))
    end
    return ops
end

function intersection_ops(t::SolidModelTarget, sch::Schematic)
    bv = string.(bounding_layers(t)) .* "_extrusion"
    wave_ports = []
    for m in element_metadata(sch.coordinate_system)
        if iswaveportlayer(t, layer(m))
            layer_name = _map_meta_fn(t)(m)
            !isnothing(layer_name) && push!(wave_ports, layer_name)
        end
    end
    isempty(bv) && return []
    if length(bv) == 1
        return [
            ("rendered_volume", SolidModels.restrict_to_volume!, (bv[1],)),
            ("exterior_boundary", SolidModels.get_boundary, ("rendered_volume", 3)),
            [
                (
                    "exterior_boundary",
                    SolidModels.difference_geom!,
                    ("exterior_boundary", wave_ports[i], 2, 2),
                    :remove_object => true
                ) for i = 1:length(wave_ports)
            ]...
        ]
    end
    return [
        ("rendered_volume", SolidModels.union_geom!, bv, 3),
        ("rendered_volume", SolidModels.restrict_to_volume!, ("rendered_volume",)),
        ("exterior_boundary", SolidModels.get_boundary, ("rendered_volume", 3)),
        [
            (
                "exterior_boundary",
                SolidModels.difference_geom!,
                ("exterior_boundary", wave_ports[i], 2, 2),
                :remove_object => true
            ) for i = 1:length(wave_ports)
        ]...
    ]
end

"""
    SolidModelComponent{T} <: AbstractComponent{T}
    SolidModelComponent(filename, meta; name=uniquename("solid"), scale=1.0, hooks=compass(),
                        parameters=(;))

An external CAD solid imported into a `SolidModel` at its solved schematic transform and
the z of layer `meta`.

!!! warning "Experimental API"

    `SolidModelComponent` and [`SolidModels.import_solid!`](@ref) are experimental and may
    change in minor versions as they are stress tested and harmonized with the experimental
    solid-model pipeline. The names of the generated physical groups are the most likely to
    change. `SolidModelComponent` is not exported.

The level of `meta` only enters the z-height calculation. Unlike rendered layers, a part on
an even level is not mirrored to face the other way.

Like rendered geometry, the part is skipped if its layer is in the target's
`ignored_layers` or is the `NORENDER_META` layer.

It emits no 2D geometry and instead contributes an [`SolidModels.import_solid!`](@ref)
operation during solid-model rendering. `scale` applies a uniform scale, such as for unit
conversion.

`hooks` supplies named mate points and defaults to a [`compass`](@ref) at the CAD origin.

The imported solid lands in a physical group named after its node `id`. Physical groups
carried by the file (a `.xao`) are registered as `"<id>_<name>"`, so the same component
placed in several nodes gives distinct group names that trace back to the schematic.
Instances that share a file and `scale` are imported together: the file is read once and each
instance is a copy.

The `component_fragment` option of `render!(sm, sch, target)` selects when the parts are
imported and made conformal with the rest of the model.

Requires a `SolidModelTarget` using the OpenCascade kernel.

# Example

```julia
using DeviceLayout, DeviceLayout.SchematicDrivenLayout
using Unitful: μm, °

chip = SchematicDrivenLayout.SolidModelComponent(
    "chip.step",
    SemanticMeta(:chip);
    hooks=(; mount=PointHook(10μm, 0μm, 180°))
)

g = SchematicGraph("demo")
anchor = add_node!(g, Spacer(; p1=Point(100μm, 0μm)))
fuse!(g, anchor => :p1_east, chip => :mount)

sch = plan(g)
check!(sch)
```

Rendering `sch` with a `SolidModelTarget` imports `chip.step` at the solved pose and layer
height.
"""
@compdef struct SolidModelComponent{T} <: AbstractComponent{T}
    name::String = "solid"
    filename::String
    meta::SemanticMeta = SemanticMeta(:solid)
    scale::Float64 = 1.0
    hooks::NamedTuple = compass(p0=zero(Point{T}))
    parameters::NamedTuple = (;)
end

function SolidModelComponent(
    filename::String,
    meta::SemanticMeta;
    name::String=uniquename("solid"),
    scale=1.0,
    hooks::Union{Nothing, NamedTuple}=nothing,
    parameters::NamedTuple=(;)
)
    T = typeof(1.0UPREFERRED)
    hks = isnothing(hooks) ? compass(p0=zero(Point{T})) : hooks
    return SolidModelComponent{T}(;
        name,
        filename,
        meta,
        scale=Float64(scale),
        hooks=hks,
        parameters
    )
end

hooks(c::SolidModelComponent) = c.hooks

# Import every instance of one file at one scale, reading the file once. Each instance
# `ids[i]` is placed at `transforms[i]` and gets its own group `ids[i]`, and the file's groups
# are registered as `"<id>_<name>"`. Returns no entities, which leaves the operation's
# destination group untouched: the instance groups are already registered.
function _import_components!(
    sm::SolidModels.SolidModel,
    filename,
    transforms;
    ids,
    kwargs...
)
    SolidModels.import_solid!(
        sm,
        filename,
        transforms;
        groupname=ids,
        group_map=[nm -> string(id, "_", nm) for id in ids],
        kwargs...
    )
    return []
end

# The operation importing `instances`, which share `filename` and `scale`. The destination is
# the first instance's group, named only for reporting.
function _import_op(filename, scale, instances, target::Target)
    ids = [inst.id for inst in instances]
    return (
        first(ids),
        _import_components!,
        (filename, [inst.transform for inst in instances]),
        :ids => ids,
        :z => [layer_z(target.technology, inst.meta) for inst in instances],
        :scale => scale
    )
end

# `fragment_near!` over every imported part at once. Fragmentation updates the parts' own
# groups, and returning no entities leaves the destination group untouched, so one call
# does not merge the parts into a single group.
function _fragment_components!(sm::SolidModels.SolidModel, ids)
    SolidModels.fragment_near!(sm, ids)
    return []
end

const _COMPONENT_FRAGMENT_MODES = (:global, :near)

"""
    component_solidmodel_ops(sch::Schematic, target::Target; fragment=:global,
        include_node=Returns(true))
        -> (; postrender, post_fragment)

Collect the import operations of the `SolidModelComponent`s in `sch` at their solved global
transforms, split by when they run. Instances that share a file and `scale` are imported by one
operation, which reads the file once and places a copy per instance. With `fragment=:global`
they all go in `postrender`.
With `fragment=:near` they go in `post_fragment`, followed by one
[`SolidModels.fragment_near!`](@ref) over all of them, so every part is in place before any
is fragmented. A component is left out if `include_node` is false for its top-level node.
"""
function component_solidmodel_ops(
    sch::Schematic,
    target::Target;
    fragment=:global,
    include_node=Returns(true)
)
    fragment in _COMPONENT_FRAGMENT_MODES || throw(
        ArgumentError(
            "component_fragment must be one of $(_COMPONENT_FRAGMENT_MODES), got $(repr(fragment))"
        )
    )
    instances = map(find_components(SolidModelComponent, sch)) do idx
        # A component inside a composite is found by its path of node indices; its id is
        # the node ids along that path joined by "." as in `add_graph!`.
        path = idx isa Tuple ? idx : (idx,)
        nodes = getpath(sch.graph, path...)
        include_node(first(nodes)) || return nothing
        c = component(nodes[end])
        _isignored(target, c.meta) && return nothing
        id = join((n.id for n in nodes), ".")
        return (; id, c.filename, c.scale, c.meta, transform=transformation(sch, path))
    end
    filter!(!isnothing, instances)
    # Batch by file and scale. Batches are ordered by each file's first appearance in the
    # schematic, so instances of different files may be imported in a different order than
    # they appear (A, B, A imports as A, A, B); only internal group tags depend on it. The path
    # is made absolute so different spellings of one file share a read. `scale` is part of the
    # key because STEP and BREP files are scaled while reading, so differently scaled
    # instances need their own read. The batches hold `Any` because instances' transform and
    # meta types can differ.
    batches = Dict{Tuple{String, Float64}, Vector{Any}}()
    keys_in_order = Tuple{String, Float64}[]
    for inst in instances
        key = (abspath(inst.filename), inst.scale)
        haskey(batches, key) || (push!(keys_in_order, key); batches[key] = [])
        push!(batches[key], inst)
    end
    ops = [
        _import_op(filename, scale, batches[(filename, scale)], target) for
        (filename, scale) in keys_in_order
    ]
    (fragment == :global || isempty(ops)) && return (; postrender=ops, post_fragment=[])
    ids = [inst.id for inst in instances]
    near = (first(ids), _fragment_components!, (ids,))
    return (; postrender=[], post_fragment=vcat(ops, [near]))
end

# Keyword arguments that `render!(sm, sch, target)` consumes itself rather than passing on.
_without_schematic_options(kw) = (;
    (
        k => v for (k, v) in pairs(kw) if
        !(k in (:post_fragment_ops, :component_fragment, NODE_SELECTION_KEYWORDS...))
    )...
)

bounding_layers(t::SolidModelTarget) = t.bounding_layers

wave_port_layers(t::SolidModelTarget) = t.wave_port_layers

function issublayer(t::SolidModelTarget, ly::Symbol)
    sublayers = t.substrate_layers
    isempty(sublayers) && return false
    return ly in sublayers
end

function iswaveportlayer(t::SolidModelTarget, ly::Symbol)
    wavelayers = wave_port_layers(t)
    isempty(wavelayers) && return false
    return ly in wavelayers
end

function layer_extrusions_dz(target, sch)
    thickness = get(target.technology.parameters, :thickness, (;))
    t_dict = Dict{String, Any}()
    for (ly, t) in pairs(thickness)
        dim = iswaveportlayer(target, ly) ? 1 : 2
        sgn = issublayer(target, ly) ? -1 : 1
        if isempty(size(t))
            if ly in indexed_layers(target)
                for m in element_metadata(sch.coordinate_system)
                    if layer(m) == ly && !is_experimental_meta(m)
                        t_dict[_map_meta_fn(target)(m)] = (sgn * t, dim)
                    end
                end
            else
                t_dict[string(ly)] = (sgn * t, dim)
            end
        else
            for (lev, t_level) in pairs(t)
                # Levelwise thickness is measured away from the substrate surface, using the
                # same level convention as `layer_z`: odd levels are substrate tops (outward
                # is +z), even levels are substrate bottoms (outward is -z).
                lev_sgn = isodd(lev) ? sgn : -sgn
                if ly in indexed_layers(target)
                    for m in element_metadata(sch.coordinate_system)
                        if layer(m) == ly && level(m) == lev && !is_experimental_meta(m)
                            t_dict[_map_meta_fn(target)(m)] = (lev_sgn * t_level, dim)
                        end
                    end
                else
                    t_dict[string(ly) * "_L$lev"] = (lev_sgn * t_level, dim)
                end
            end
        end
    end
    return t_dict
end
layer_height(t::Target, m::DeviceLayout.Meta) = layer_height(t.technology, m)
chip_thicknesses(t::Target) = chip_thicknesses(t.technology)
flipchip_gaps(t::Target) = flipchip_gaps(t.technology)

levelwise_layers(target) = target.levelwise_layers
indexed_layers(target) = target.indexed_layers

layer_z(t::Target, m::DeviceLayout.Meta) = layer_z(t.technology, m)

# Whether geometry on `m`'s layer is left out of a `SolidModel` rendered with `target`.
_isignored(target::SolidModelTarget, m::DeviceLayout.Meta) =
    is_experimental_meta(m) ||
    layer(m) == layer(DeviceLayout.NORENDER_META) ||
    layer(m) in target.ignored_layers

function _map_meta_fn(target::SolidModelTarget)
    # By default, target maps a layer to layername (string)
    # Append -L$(level) and/or _$(index) if appropriate
    return m -> begin
        # Skip rendering if this is the NORENDER_META layer or in ignored_layers
        _isignored(target, m) && return nothing

        name = layername(m)
        if layer(m) in levelwise_layers(target)
            name = name * "_L$(level(m))"
        end
        if layer(m) in indexed_layers(target) && layerindex(m) != 0
            name = name * "_$(layerindex(m))"
        end
        return name
    end
end

"""
    SolidModels.design_velocities(f, p0::NamedTuple, target::SolidModelTarget;
        only_nodes=get(target.rendering_options, :only_nodes, []),
        ignore_nodes=get(target.rendering_options, :ignore_nodes, []), kwargs...)
    SolidModels.design_velocities(f, p0::NamedTuple, target::Function; kwargs...)

Return the design velocities of the solid model that `render!(sm, f(p), target)` renders,
with respect to the parameters in `p0`. `f(p::NamedTuple)` returns a planned and checked
`Schematic`.

The metadata mapping, z coordinates, extrusions and rendering options are those of
`target`, as in [`render!(::SolidModel, ::Schematic, ::Target)`](@ref), so that the
velocities are those of the rendered geometry, and `only_nodes` and `ignore_nodes` select
nodes as there. Nodes are matched by id, since `f` builds a new schematic for each `p`. For
parameters of the technology, such as a layer's thickness or a chip's, `target(p)` may
instead return the target for parameters `p`: its z coordinates and extrusions then move
with them, and the velocities have a vertical part. A function may return any solid-model
target, such as a
[`SolidModelsExperimental.SolidModelTarget`](@ref DeviceLayout.SolidModelsExperimental.SolidModelTarget).
Other keyword arguments are as in [`SolidModels.design_velocities`](@ref).
"""
SolidModels.design_velocities(f, p0::NamedTuple, target::SolidModelTarget; kwargs...) =
    _target_design_velocities(f, p0, _ -> target; kwargs...)
SolidModels.design_velocities(f, p0::NamedTuple, target::Function; kwargs...) =
    _target_design_velocities(f, p0, target; kwargs...)

# The rendering that design velocities take from a solid-model target, by methods for each
# type of target: `_rendered_nodes(target)`, its default `only_nodes` and `ignore_nodes`;
# `_entity_rendering(target, sch)`, a `NamedTuple` of `group(m)` (the group of entities with
# metadata `m`, or nothing if they aren't rendered), `z(m)`, `thickness(m)`, `raised` (the
# heights to which its operations raise geometry, by group) and `options` (of `to_polygons`);
# and `_check_rendering(target, cs)`, which throws if `render!` would refuse the layout `cs`.
_rendered_nodes(target) = throw(
    ArgumentError("design velocities need a solid-model target, got $(typeof(target))")
)
_rendered_nodes(target::SolidModelTarget) = (
    get(target.rendering_options, :only_nodes, []),
    get(target.rendering_options, :ignore_nodes, [])
)
function _entity_rendering(target::SolidModelTarget, sch)
    group, extrusions = _map_meta_fn(target), layer_extrusions_dz(target, sch)
    function thickness(m)
        name = group(m)
        isnothing(name) && return 0.0μm
        t, dim = get(extrusions, string(name), (0.0μm, 2))
        # Wave port layers are extruded line segments, not sheets.
        return dim == 2 ? t : 0.0μm
    end
    return (;
        group,
        z=Base.Fix1(layer_z, target),
        thickness,
        raised=_raised_heights(target.postrenderer),
        options=_without_schematic_options(target.rendering_options)
    )
end
_check_rendering(::SolidModelTarget, cs) = nothing

# Nodes by id: a node of one schematic does not select in another.
_node_ids(entries::Union{AbstractString, Symbol, ComponentNode}) = _node_ids((entries,))
_node_ids(entries) = [e isa ComponentNode ? e.id : e for e in entries]

function _target_design_velocities(
    f,
    p0,
    target_at;
    only_nodes=nothing,
    ignore_nodes=nothing,
    kwargs...
)
    target0 = target_at(p0)
    default_only, default_ignore = _rendered_nodes(target0)
    sch0 = f(p0)
    sch0 isa Schematic || throw(
        ArgumentError("the layout function must return a Schematic, got $(typeof(sch0))")
    )
    only = _node_ids(something(only_nodes, default_only))
    ignore = _node_ids(something(ignore_nodes, default_ignore))
    selected(sch) = selected_coordinate_system(sch, node_inclusion(sch, only, ignore))
    cs0, r0 = selected(sch0), _entity_rendering(target0, sch0)
    # Once: the steps don't change which layers and operations there are.
    _check_rendering(target0, cs0)
    # The layout and its rendering for the parameters of the layout being prepared: each is
    # asked for one layout at a time, by every entity of it.
    last = Ref{Any}(p0 => (cs0, r0))
    function at(p)
        first(last[]) == p && return last[].second
        if p == p0
            last[] = p0 => (cs0, r0)
        else
            sch, target = f(p), target_at(p)
            r = _entity_rendering(target, sch)
            target === target0 ||
                r.raised == r0.raised ||
                error(
                    "The heights to which the target's postrendering raises geometry, such as air bridges, change with the parameters; design velocities need them fixed"
                )
            last[] = p => (selected(sch), r)
        end
        return last[].second
    end
    function raised(m)
        name = r0.group(m)
        return isnothing(name) ? 0.0μm : get(r0.raised, string(name), 0.0μm)
    end
    return SolidModels.design_velocities(
        p -> at(p)[1],
        p0;
        map_meta=r0.group,
        zmap=(m, p) -> at(p)[2].z(m),
        thickness=(m, p) -> at(p)[2].thickness(m),
        raised=raised,
        r0.options...,
        kwargs...
    )
end

# The height to which the postrendering operations `ops` raise geometry made from each
# rendered layer, by translating it in z or extruding it. Each group holds, for each layer
# that its geometry is made from, the lowest and highest offsets in z of that geometry from
# the layer's plane: an operation's output takes those of its inputs, shifted by a
# translation or spread by an extrusion, so that a platform translated and then extruded is
# raised to its top. Groups that no operation makes are the rendered layers, at offset 0.
# The height of a layer is the offset farthest from its plane. A translation in the plane, or
# a revolution, is refused.
function _raised_heights(ops)
    z0 = 0.0 * SolidModels.STP_UNIT
    offsets = Dict{String, Dict{String, NTuple{2, Any}}}()
    of(name) = get(offsets, name, Dict(name => (z0, z0)))
    heights = Dict{String, Any}()
    for op in ops
        out, f, args = op[1], op[2], op[3]
        names = String[]
        for a in args
            a isa AbstractString && push!(names, a)
            a isa AbstractVector && append!(names, (x for x in a if x isa AbstractString))
        end
        f === SolidModels.revolve! && throw(
            ArgumentError(
                "design velocities cannot follow the revolution of $(join(names, ", ")) by postrendering"
            )
        )
        f === SolidModels.translate! &&
            !(iszero(args[2]) && iszero(args[3])) &&
            throw(
                ArgumentError(
                    "design velocities cannot follow the translation of $(join(names, ", ")) in the plane by postrendering"
                )
            )
        made = Dict{String, NTuple{2, Any}}()
        for a in names, (l, (lo, hi)) in of(a)
            if f === SolidModels.translate!
                lo, hi = lo + args[4], hi + args[4]
            elseif f === SolidModels.extrude_z!
                lo, hi = min(lo, lo + args[2]), max(hi, hi + args[2])
            end
            old = get(made, l, (lo, hi))
            made[l] = (min(first(old), lo), max(last(old), hi))
        end
        # An operation may add to a group that it does not take as input.
        merged =
            out in names ? Dict{String, NTuple{2, Any}}() : copy(get(offsets, out, made))
        for (l, (lo, hi)) in made
            old = get(merged, l, (lo, hi))
            merged[l] = (min(first(old), lo), max(last(old), hi))
        end
        offsets[out] = merged
        for (l, (lo, hi)) in made, w in (lo, hi)
            abs(w) > abs(get(heights, l, z0)) && (heights[l] = w)
        end
    end
    return heights
end

"""
    render!(sm::SolidModel, sch::Schematic, target::Target; strict=:error,
        only_nodes=get(target.rendering_options, :only_nodes, []),
        ignore_nodes=get(target.rendering_options, :ignore_nodes, []), kwargs...)

Render `sch` to `sm`, using rendering settings from `target`.

`only_nodes` and `ignore_nodes` select which nodes of `sch.graph` are rendered, as in
[`render!(cs, sch, target::LayoutTarget)`](@ref render!(::SchematicDrivenLayout.AbstractCoordinateSystem, ::SchematicDrivenLayout.Schematic, ::SchematicDrivenLayout.LayoutTarget)).
In addition:

  - The `SolidModelComponent`s of nodes that aren't selected are not imported.
  - Indexed layers are numbered over the whole schematic, so a selected node's entities
    have the same indices as in a full render.
  - The first render that indexes a layer builds the geometry of every node, selected or
    not, so an error in an unselected node's geometry fails that render unless `strict=:no`.
  - The target's operations, retained groups and bounding layers are applied as in a full
    render. An operation on a group that the selection leaves out logs as it would for a
    schematic without that geometry, and an error it logs fails the render unless
    `strict=:no`.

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

After rendering, `render!` warns for each pair of retained physical groups of dimension 1, 2
or 3 that overlap, meaning they share an entity of that dimension. Not checked:

  - A render without a retained list, which keeps every group.
  - Overlaps with geometry that `post_fragment_ops` add without fragmenting it against the
    model.
  - Renders with `skip_postrender=true`, and models using the `GmshNative` kernel, which
    does not fragment.

Additional keyword arguments may be used for certain entity types for controlling
how geometry entities are converted to primitives and added to `sm`.

`component_fragment` and `post_fragment_ops` may be given as keywords or in the target's
rendering options.

`component_fragment` selects how
[`SolidModelComponent`](@ref SchematicDrivenLayout.SolidModelComponent) parts are made
conformal with the rest of the model:

  - `:global` (default) imports them before the global fragmentation pass, which fragments
    everything with everything. Like other postrender geometry, they are clipped to the
    target's `bounding_layers`.
  - `:near` imports them after that pass and runs one [`SolidModels.fragment_near!`](@ref)
    over all of them, which fragments only the entities near the parts. This is faster for
    a large model, at the cost of the caveats listed for `fragment_near!`. The parts are not
    clipped to `bounding_layers`, so faces of a part extending past the bounding volume are
    not in the `"exterior_boundary"` group.

`post_fragment_ops` run after the components' operations, so that for example
[`SolidModels.apply_precedence`](@ref) sees the imported parts already conformal.

A large part that is already conformal inside can be imported faster by hand: an [`SolidModels.import_solid!`](@ref) in `post_fragment_ops`, followed by a
`fragment_near!` of the parts that touch it rather than of the large part itself.
"""
function render!(
    sm::SolidModel,
    sch::Schematic,
    target::Target;
    strict=:error,
    only_nodes=get(target.rendering_options, :only_nodes, []),
    ignore_nodes=get(target.rendering_options, :ignore_nodes, []),
    kwargs...
)
    sch.checked[] || error(
        "cannot render an unchecked Schematic. Run check!(sch::Schematic), or override by setting sch.checked[] = true (not recommended!)"
    )
    include_node = node_inclusion(sch, only_nodes, ignore_nodes)
    DeviceLayout.reset_render_kwarg_warnings!()
    # The target's rendering options carry their own `retained_physical_groups`, which win
    # over the field, so the overlap check reads the list from the options the render gets.
    options = merge(
        (; retained_physical_groups=target.retained_physical_groups),
        _without_schematic_options(kwargs),
        _without_schematic_options(target.rendering_options)
    )
    reopen_logfile(sch, :render_solidmodel)
    # Reset so that `strict` judges only this render, not an earlier one of `sch`
    delete!(sch.logger.max_level_logged, :render_solidmodel)
    try
        with_logger(sch.logger) do
            with_geometry_resolution_context() do
                # Index layers
                for ly in indexed_layers(target)
                    !haskey(sch.index_dict, ly) && index_layer!(sch::Schematic, ly)
                end
                # Import component solids before target operations that may reference or
                # intersect them.
                component_ops = component_solidmodel_ops(
                    sch,
                    target;
                    fragment=get(
                        kwargs,
                        :component_fragment,
                        get(target.rendering_options, :component_fragment, :global)
                    ),
                    include_node
                )
                # Finish assembling postrender operations: extrusions, imported component
                # solids, target-specific actions, and intersections with the rendered volume.
                postrender_ops = vcat(
                    extrusion_ops(target, sch),
                    component_ops.postrender,
                    target.postrenderer,
                    intersection_ops(target, sch)
                )
                # Components' operations come first, so that user operations (e.g.
                # `apply_precedence`) see the imported parts already fragmented with the model.
                post_fragment_ops = vcat(
                    component_ops.post_fragment,
                    get(target.rendering_options, :post_fragment_ops, []),
                    get(kwargs, :post_fragment_ops, [])
                )
                return render!(
                    sm,
                    selected_coordinate_system(sch, include_node);
                    zmap=Base.Fix1(layer_z, target),
                    postrender_ops=postrender_ops,
                    post_fragment_ops=post_fragment_ops,
                    map_meta=_map_meta_fn(target),
                    options...
                )
            end
            # Without a retained list, every intermediate group is kept, and groups such as
            # the operands of a Boolean operation overlap by construction. Without
            # postrendering, nothing is fragmented, so no groups share entities.
            if !isempty(options.retained_physical_groups) &&
               !get(options, :skip_postrender, false)
                for (name1, name2, dim) in SolidModels.shared_entity_overlaps(sm)
                    @warn "Retained physical groups \"$name1\" and \"$name2\" of " *
                          "dimension $dim overlap, so the mesh elements they share will " *
                          "belong to both. If one should contain the other, retain only " *
                          "one of them; otherwise subtract one from the other in the " *
                          "target's postrender operations."
                end
            end
        end
    finally
        close_logfile(sch)
    end
    return check_render_strict(sch, strict, :render_solidmodel)
end

# ─── Conformal schematic render ──────────────────────────────────────────────

# 1D elements, such as wave ports, which `render!` extrudes to faces and the conformal render
# skips
_is_1d(e) = e isa LineSegment || (e isa DeviceLayout.StyledEntity && _is_1d(e.ent))

# ── Prerender operations ─────────────────────────────────────────────────────
#
# A prerender op is a tuple `(dest, op_fn, args, op_kwargs...)`, as in `postrender_ops`.
# `op_fn(groups, args...; op_kwargs...)` is called with `groups`, a `Dict` from
# `(name, dimension)` to geometry, and returns the new geometry for `dest`. A name may have
# a 2D and a 3D group, as it may have a physical group of each dimension in a `SolidModel`.
# A 2D group holds the primitives of its layer's elements, as `to_primitives` gives them
# with their curves, until an op replaces it with a `Vector{CurvilinearRegion}`. A 3D group,
# such as the extrusion of a layer by the target's technology, is a `_Group3D`: a set
# expression over the extrusions, which the slab construction evaluates on each piece it
# cuts the model into. Ops on 3D groups only build these expressions, so they form no
# geometry.

# A 3D group: the pieces in any of `included` and in none of `excluded`, each the name of an
# extrusion or another 3D group. Each piece lies in some set of the extrusions, so whether a
# 3D group contains it follows from the names of those extrusions alone. The terms nest,
# since a difference of differences, such as the simulated area less a substrate that is
# the chip area less its conductors, is not a difference of extrusions.
struct _Group3D
    included::Vector{Union{String, _Group3D}}
    excluded::Vector{Union{String, _Group3D}}
end
_Group3D(extrusion::String) = _Group3D([extrusion], [])
Base.isempty(g::_Group3D) = isempty(g.included)
# Whether `x` contains the piece in the extrusions named `extrusions`
_contains(x::String, extrusions) = x in extrusions
_contains(g::_Group3D, extrusions) =
    any(x -> _contains(x, extrusions), g.included) &&
    !any(x -> _contains(x, extrusions), g.excluded)
# The extrusions that decide which pieces are in `x`
_extrusions(x::String) = [x]
_extrusions(g::_Group3D) = _extrusions([g.included; g.excluded])
_extrusions(xs::AbstractVector) = unique!(reduce(vcat, _extrusions.(xs); init=String[]))
# The extrusions that the pieces of `x` lie in
_support(x::String) = [x]
_support(g::_Group3D) = _support(g.included)
_support(xs::AbstractVector) = unique!(reduce(vcat, _support.(xs); init=String[]))

# A 2D group that is the boundary of the 3D group `group`, as the prerender operation
# `get_boundary` returns it. It is a set of faces and walls of the model rather than regions
# in a plane, so the slab construction forms it, and 2D operations don't act on it.
struct _Boundary
    group::_Group3D
end
_boundary_operand_error(name) = ArgumentError(
    "render_conformal!: the 2D group $name is the boundary of a 3D group, made of faces in " *
    "several planes, and the prerender operations on 2D groups and `extrude_z!` act on " *
    "regions in one plane; retain it as a group of its own, and remove the faces it " *
    "shares with other groups with `SolidModels.exclude_groups` in `post_fragment_ops`"
)

_names(x) = x isa AbstractVector ? string.(x) : [string(x)]
# The names among `x` that have no group of dimension `d`
_missing_groups(groups, x, d) = filter(n -> !haskey(groups, (n, d)), _names(x))
_not_groups(names, d) =
    length(names) == 1 ? "($(only(names)), $d) is not a group" :
    "$(join(["($n, $d)" for n in names], ", ")) are not groups"

# The primitives and regions of the 2D groups `names`
function _geom2d(groups, names)
    geom = []
    for n in _names(names)
        g = get(groups, (n, 2), [])
        g isa _Boundary && throw(_boundary_operand_error(n))
        append!(geom, g)
    end
    return geom
end

# The non-empty 3D groups among `names`
function _groups3d(groups, names)
    out = _Group3D[]
    for n in _names(names)
        g = get(groups, (n, 3), nothing)
        isnothing(g) || isempty(g) || push!(out, g)
    end
    return out
end

function _check_2d(op, d1, d2)
    return d1 == d2 == 2 || throw(
        ArgumentError(
            "$op: prerender operations act on 2D groups, got dimensions $d1, $d2"
        )
    )
end

"""
    union_geom2d!(groups, object, tool=object, d1=2, d2=2;
        remove_object=false, remove_tool=false)
    union_geom2d!(groups, object, d; remove_object=true)

Prerender operation: the union of the 2D groups `object` and `tool`, or of `object` with
itself, each a group name or a vector of names. Returns the merged
`Vector{CurvilinearRegion}` from [`union2d_curved`](@ref), which keeps the curves, and the
pieces of those it cuts. As in `SolidModels.union_geom!`, missing groups are logged and the
others are used, `remove_object` / `remove_tool` remove the inputs, and the form with a
single dimension `d` is a self-union that removes `object`. The dimensions must be 2; for 3D
groups, use `combine_groups`. See `prerender_ops` in [`SolidModelTarget`](@ref).

!!! warning "Experimental API"

    Prerender operations are experimental; see [`render_conformal!`](@ref).
"""
function union_geom2d!(groups::AbstractDict, object, tool=object, d1=2, d2=2; kwargs...)
    _check_2d(:union_geom2d!, d1, d2)
    missingnames =
        unique([_missing_groups(groups, object, 2); _missing_groups(groups, tool, 2)])
    if length(missingnames) == length(unique([_names(object); _names(tool)]))
        @error "union_geom2d!(groups, $object, $tool): $(_not_groups(missingnames, 2))."
    elseif !isempty(missingnames)
        @info "union_geom2d!(groups, $object, $tool): $(_not_groups(missingnames, 2)), using the rest."
    end
    operand = _geom2d(groups, object)
    _names(tool) == _names(object) || append!(operand, _geom2d(groups, tool))
    _consume!(groups, object, tool; kwargs...)
    return isempty(operand) ? CurvilinearRegion[] : union2d_curved(operand)
end
union_geom2d!(groups::AbstractDict, object, d::Integer; remove_object=true, kwargs...) =
    union_geom2d!(groups, object, object, d, d; remove_object, kwargs...)

"""
    difference_geom2d!(groups, object, tool, d1=2, d2=2;
        remove_object=false, remove_tool=false)

Prerender operation: the difference of the 2D groups `object` and `tool`, each a group name
or a vector of names. Returns the resulting `Vector{CurvilinearRegion}` from
[`difference2d_curved`](@ref), which keeps the curves, and the pieces of those it cuts. As in
`SolidModels.difference_geom!`, a missing `object` is an error, other missing groups are
logged and the rest are used, and `remove_object` / `remove_tool` remove the inputs. The
dimensions `d1` and `d2` must be 2; for 3D groups, use `SolidModels.exclude_groups`. See
`prerender_ops` in [`SolidModelTarget`](@ref).

!!! warning "Experimental API"

    Prerender operations are experimental; see [`render_conformal!`](@ref).
"""
function difference_geom2d!(groups::AbstractDict, object, tool, d1=2, d2=2; kwargs...)
    _check_2d(:difference_geom2d!, d1, d2)
    missing_object = _missing_groups(groups, object, 2)
    missingnames = unique([missing_object; _missing_groups(groups, tool, 2)])
    if length(missing_object) == length(_names(object))
        @error "difference_geom2d!(groups, $object, $tool): $(_not_groups(missing_object, 2))."
    elseif !isempty(missingnames)
        @info "difference_geom2d!(groups, $object, $tool): $(_not_groups(missingnames, 2)), using the rest."
    end
    obj = _geom2d(groups, object)
    result =
        isempty(obj) ? CurvilinearRegion[] :
        collect(difference2d_curved(obj, _geom2d(groups, tool)))
    _consume!(groups, object, tool; kwargs...)
    return result
end

"""
    combine_groups(groups, names, d)

Prerender operation: the 3D group of the pieces in any of the 3D groups `names`, a group
name or a vector of names. A 3D group, such as an extrusion `"<layer>_extrusion"` that the
target's technology defines, is a set of the pieces into which [`render_conformal!`](@ref)
cuts the model, so the groups are combined without forming geometry. Missing groups are
logged and the others are used. The dimension `d` must be 3; for 2D groups, use
[`union_geom2d!`](@ref). To remove the pieces of other 3D groups, use
`SolidModels.exclude_groups`, as after the fragment pass of `render!`. See `prerender_ops`
in [`SolidModelTarget`](@ref).

!!! warning "Experimental API"

    Prerender operations are experimental; see [`render_conformal!`](@ref).
"""
function combine_groups(groups::AbstractDict, names, d)
    d == 3 || throw(
        ArgumentError(
            "combine_groups: prerender operations act on 3D groups, got dimension $d; " *
            "for 2D groups, use union_geom2d!"
        )
    )
    missingnames = _missing_groups(groups, names, 3)
    if length(missingnames) == length(unique(_names(names)))
        @error "combine_groups(groups, $names, $d): $(_not_groups(missingnames, 3))."
    elseif !isempty(missingnames)
        @info "combine_groups(groups, $names, $d): $(_not_groups(missingnames, 3)), using the rest."
    end
    return _Group3D(_groups3d(groups, names), [])
end

# `SolidModels.exclude_groups` as a prerender operation, on 3D groups: the pieces of `group`
# in none of `excluded`. As after the fragment pass of `render!`, this removes members of a
# group rather than clipping it, so `apply_precedence` gives prerender operations too.
function SolidModels.exclude_groups(
    groups::AbstractDict,
    group::Union{String, Symbol},
    excluded,
    d
)
    d == 3 || throw(
        ArgumentError(
            "exclude_groups: as a prerender operation, it acts on 3D groups, got " *
            "dimension $d; for 2D groups, use difference_geom2d!, or exclude_groups in " *
            "`post_fragment_ops`"
        )
    )
    if !haskey(groups, (string(group), 3))
        @error "exclude_groups(groups, $group, $excluded, $d): " *
               "$(_not_groups([string(group)], 3))."
        return _Group3D([], [])
    end
    missingnames = _missing_groups(groups, excluded, 3)
    isempty(missingnames) || @info "exclude_groups(groups, $group, $excluded, $d): " *
          "$(_not_groups(missingnames, 3)), skipping them."
    return _Group3D(_groups3d(groups, group), _groups3d(groups, excluded))
end

# `SolidModels.get_boundary` as a prerender operation: the 2D group of the boundary of the
# 3D group `group`, the faces and walls between its pieces and the rest of the model or the
# outside of the domain, where they bound a volume. So the surface of a group that is left
# empty, such as the bumps, can be a group, as `get_boundary` gives it in `postrender_ops`.
# The boundary is of the group's pieces combined, and has no orientation, since it is a
# physical group, so `oriented` has no effect.
function SolidModels.get_boundary(
    groups::AbstractDict,
    group::Union{String, Symbol},
    d=2;
    combined=true,
    oriented=true,
    recursive=false,
    direction="all",
    position="all"
)
    d == 3 || throw(
        ArgumentError(
            "get_boundary: as a prerender operation, it gives the boundary of 3D groups, " *
            "got dimension $d"
        )
    )
    unsupported = [
        string(k, "=", repr(v)) for (k, v, default) in (
            (:combined, combined, true),
            (:recursive, recursive, false),
            (:direction, direction, "all"),
            (:position, position, "all")
        ) if v != default
    ]
    isempty(unsupported) || throw(
        ArgumentError(
            "get_boundary(groups, $group, $d): as a prerender operation, it gives the " *
            "boundary of the whole group as a group of faces, so of its keyword arguments " *
            "it takes only `oriented`, got $(join(unsupported, ", "))"
        )
    )
    if !haskey(groups, (string(group), 3))
        @info "get_boundary(groups, $group, $d): $(_not_groups([string(group)], 3)), " *
              "thus has no boundary."
    end
    return _Boundary(_Group3D(_groups3d(groups, group), []))
end

# A 2D group to extrude, as the prerender operation `extrude_z!` returns it: the geometry of
# the 2D group `name`, which `_run_prerender_ops!` extrudes by `dz` from each plane the group
# lies in
struct _Extrusion{D}
    name::String
    geometry::Vector{Any}
    dz::D
end

# `SolidModels.extrude_z!` as a prerender operation: the 3D group of the 2D group `name`
# extruded by `dz` from the plane of each of its elements, as `extrude_z!` extrudes a physical
# group in `postrender_ops`. The extrusion is named after the operation's destination, so a
# group formed by other operations, such as the metal, can be extruded, and a group can be
# extruded more than once.
function SolidModels.extrude_z!(
    groups::AbstractDict,
    name::Union{String, Symbol},
    dz,
    d=2;
    kwargs...
)
    d == 2 || throw(
        ArgumentError(
            "extrude_z!: as a prerender operation, it extrudes 2D groups, got dimension $d"
        )
    )
    isempty(kwargs) || throw(
        ArgumentError(
            "extrude_z!(groups, $name, $dz, $d): as a prerender operation, it takes no " *
            "keyword arguments, got $(join(keys(kwargs), ", ")); the conformal render " *
            "doesn't mesh extrusions in layers, so remove them, or use `extrude_z!` in the " *
            "`postrender_ops` of `render!`"
        )
    )
    iszero(dz) && throw(
        ArgumentError(
            "extrude_z!(groups, $name, $dz, $d): the thickness is zero; give a nonzero " *
            "thickness, positive to extrude up"
        )
    )
    haskey(groups, (string(name), 2)) ||
        @info "extrude_z!(groups, $name, $dz, $d): $(_not_groups([string(name)], 2))."
    geometry = get(groups, (string(name), 2), [])
    geometry isa _Boundary && throw(_boundary_operand_error(name))
    return _Extrusion(string(name), collect(Any, geometry), dz)
end

# Honor `remove_object` / `remove_tool` on the 2D groups, after the op has read its inputs
function _consume!(groups, object, tool; remove_object=false, remove_tool=false)
    remove_object && foreach(n -> delete!(groups, (n, 2)), _names(object))
    remove_tool && foreach(n -> delete!(groups, (n, 2)), _names(tool))
    return nothing
end

# Run `ops` over `groups`, storing each op's result at its destination: a 3D group at
# `(dest, 3)`, and any other result, including the `_Boundary` of a 3D group, at `(dest, 2)`.
# An `_Extrusion` is extruded from each plane of its 2D group to the `Prisms`
# `extruded[dest]`, and its 3D group is the expression naming them; if it extrudes
# anything, its `(group, dz)` goes in `extrusions`, for the mesh sizes. `op_outputs`
# collects the keys of the groups the ops produced. `zs_by_group` holds the heights of each
# 2D group's elements, and `by_plane` the primitives of the elements at each height; a 2D
# destination of regions gets the heights of its inputs, which must agree, since each 2D
# group is rendered in one plane. Each op is reported to `reporter`, as `render!` reports
# its postrender ops.
function _run_prerender_ops!(
    groups::AbstractDict{Tuple{String, Int}},
    ops;
    zs_by_group,
    by_plane,
    extruded,
    op_outputs,
    extrusions=Tuple{String, Any}[],
    reporter=nothing
)
    for op in ops
        dest, op_fn, args, op_kwargs = string(op[1]), op[2], op[3], op[4:end]
        # The call alone, since the dimension of `dest` is known only from the result
        SolidModels._note(
            reporter,
            "Executing `$(_prerender_call_string(op_fn, args, op_kwargs))`"
        )
        t_op = time_ns()
        geom = op_fn(groups, args...; op_kwargs...)
        if geom isa _Extrusion
            extrusion = (geom.name, geom.dz)
            geom = _extrude!(extruded, dest, geom; zs_by_group, by_plane, op_outputs)
            isempty(geom) || push!(extrusions, extrusion)
        end
        dim = geom isa _Group3D ? 3 : 2
        SolidModels._step(
            reporter,
            :prerender,
            "groups[$(repr((dest, dim)))]",
            SolidModels._seconds_since(t_op),
            nothing
        )
        if dim == 3 || geom isa _Boundary
            groups[(dest, dim)] = geom
            push!(op_outputs, (dest, dim))
            continue
        end
        inputs = filter(a -> !(a isa Integer), collect(args[1:min(2, length(args))]))
        zs = eltype(valtype(zs_by_group))[]
        for name in reduce(vcat, _names.(inputs); init=String[]),
            z in get(zs_by_group, name, [])

            _push_z!(zs, z)
        end
        length(zs) > 1 && throw(
            ArgumentError(
                "render_conformal!: the prerender operation forming $dest reads groups at " *
                "z = $(join(zs, ", ")), but each group is rendered in one plane"
            )
        )
        isempty(zs) || (zs_by_group[dest] = zs)
        groups[(dest, 2)] = geom
        push!(op_outputs, (dest, 2))
    end
    return groups
end
_push_z!(zs, z) = any(==(z), zs) ? zs : push!(zs, z)

function _prerender_call_string(op_fn, args, op_kwargs)
    kwstr = isempty(op_kwargs) ? "" : "; " * join(op_kwargs, ", ")
    return "$op_fn(groups, $(join(repr.(args), ", "))$kwstr)"
end

# Extrude `x` to `extruded[dest]`, and return the 3D group naming the extrusion, which is
# empty if the 2D group is. A group that no op formed is extruded from the plane of each of
# its elements, as the technology's extrusions are; a group that an op formed is in one plane.
function _extrude!(
    extruded::Dict{String, Prisms{T}},
    dest,
    x::_Extrusion;
    zs_by_group,
    by_plane,
    op_outputs
) where {T}
    haskey(extruded, dest) && throw(
        ArgumentError(
            "render_conformal!: the prerender operation extruding $(x.name) to $dest " *
            "names an extrusion that already exists; give it another destination"
        )
    )
    isempty(x.geometry) && return _Group3D([], [])
    planes = if (x.name, 2) in op_outputs || !haskey(by_plane, x.name)
        zs = get(zs_by_group, x.name, T[])
        Dict{T, Vector{Any}}((isempty(zs) ? zero(T) : only(zs)) => x.geometry)
    else
        by_plane[x.name]
    end
    prisms = _extrude_planes(planes, x.dz)
    isnothing(prisms) && return _Group3D([], [])
    extruded[dest] = prisms
    return _Group3D(dest)
end

"""
    render_conformal!(sm::SolidModel, sch::Schematic, target::SolidModelTarget;
        strict=:error, context=SolidModels.ConformalRenderContext(),
        only_nodes=get(target.rendering_options, :only_nodes, []),
        ignore_nodes=get(target.rendering_options, :ignore_nodes, []), kwargs...)

Render `sch` to `sm` using `target`, as [`render!`](@ref)`(sm, sch, target)` does, but
conformal by construction: shared boundaries resolve to a single OpenCASCADE curve through an
edge cache, and volumes are bounded by the faces they share, rather than made conformal by a
fragment pass.

!!! warning "Experimental API"

    This method, the target's `prerender_ops` and the operations [`union_geom2d!`](@ref),
    [`difference_geom2d!`](@ref), `combine_groups`, and `SolidModels.exclude_groups`,
    `SolidModels.extrude_z!` and `SolidModels.get_boundary` on groups are experimental and
    may change in minor versions, for example as they are harmonized with the experimental
    solid-model pipeline. Current limitations:

      - Each emitted 2D group of regions, and the inputs of each prerender operation that
        forms one, lie in one plane, so groups at several heights throw. The boundary of a
        3D group lies in several planes, so it is a group of its own, which the operations
        on 2D groups don't take.
      - Extrusions are not meshed in layers, so `extrude_z!` as a prerender operation takes
        none of the keyword arguments it takes in `postrender_ops`.
      - `postrender_ops` and bridges are not run. The volumes are formed by prerender
        operations on the technology's extrusions.
      - 1D elements such as wave ports are skipped.
      - `SolidModelComponent` parts are not imported; a warning says so.
      - A curve that a prerender operation cuts, or that an overlapping element of its group
        crosses, comes out in pieces, each ending where it was cut. A piece that
        [`recover_curves`](@ref) can't recover, such as one with fewer than two surviving
        discretization points, comes out as a polyline, where `render!` keeps it a curve.
        Where two groups share a cut, such as a ground formed by a difference and the union
        of the shapes it was cut by, each can place the cut vertex differently, up to about
        one discretization chord apart (see [`recover_curves`](@ref)), which leaves a short
        edge between them.

The target's layers, levels, indices, technology, `rendering_options` and physical-group
names, and the keywords `only_nodes` and `ignore_nodes`, are used as in `render!`. Each
element is converted with `to_primitives` and the rendering options, as in `render!`, so
optional styles resolve the same way: with `simulation=true`, fabrication-only elements
(`not_simulated`) are dropped.

The geometry is formed from these primitives by the target's `prerender_ops` instead of its
`postrender_ops`. They are authored like `postrender_ops`, but run before anything is
emitted. The operations and the groups they act on:

  - [`union_geom2d!`](@ref) and [`difference_geom2d!`](@ref) act on 2D groups.
  - Each group that the technology gives a thickness is extruded from the plane of each of
    its elements to a 3D group `"<group>_extrusion"`, as `render!` names its extrusions.
  - `SolidModels.extrude_z!` as a prerender operation,
    `("metal_extrusion", SolidModels.extrude_z!, ("metal", dz))`, extrudes any 2D group,
    including one formed by other operations, by `dz` from the plane of each of its elements
    to a 3D group named after the destination, as `extrude_z!` does in `postrender_ops`.
  - A 3D group is a set of the pieces into which the model is cut, described below, so
    operations on 3D groups form no geometry: they choose pieces. `combine_groups` takes the
    pieces in any of its groups, and [`SolidModels.exclude_groups`](@ref) removes the pieces
    in other groups, as it removes entities after the fragment pass of `render!`. So
    [`SolidModels.apply_precedence`](@ref) gives prerender operations too.
  - `SolidModels.get_boundary` as a prerender operation,
    `("bump_surface", SolidModels.get_boundary, ("bump_extrusion", 3))`, gives the boundary
    of a 3D group as a 2D group: the faces and walls between the group's pieces and the
    other pieces or the outside of the domain, where they bound a volume, as
    `get_boundary` gives the boundary of the group's entities combined in `postrender_ops`.
    Of its keyword arguments it takes `oriented`, which has no effect on a group.

The groups emitted are the target's `retained_physical_groups`, or all groups if
`retained_physical_groups` is empty, and the 2D groups that the `post_fragment_ops` read.
Each 2D group no operation formed is unioned, so the rendering options `skip_unused_layers`
and `auto_union` have no effect. Mesh-size control points are sampled from all the
elements, as `render!` does without `skip_unused_layers`, repeated along the extrusions of
the technology and of `extrude_z!` as `render!` does, and the mesh-size callback is
installed.

The model is formed from the emitted groups as follows:

  - The domain is the union of the extrusions of the target's `bounding_layers`, or of the
    extrusions that the emitted 3D groups are made of if there are none. It is cut into
    slabs at the heights of the 2D groups and wherever the domain or an extrusion that an
    emitted 3D group or boundary refers to starts, ends or changes cross-section, and each
    slab into pieces by the cross-sections of those extrusions.
  - Each emitted 3D group consists of the volumes of the pieces its operations choose. The
    3D groups may overlap, and a 3D group may have the name of a 2D group, as physical
    groups of different dimensions may in `render!`.
  - A piece in no emitted 3D group is left empty, as for a perfect conductor, if it lies in
    an extrusion that an emitted 3D group refers to, other than those of the bounding
    layers, such as an extrusion excluded from the vacuum. Its boundary with the volumes is
    in a group only where a 2D group covers it or the boundary of a 3D group, such as the
    surface of the bumps, includes it. Any other piece, such as one of a vacuum that
    no operation forms, is an error, unless no 3D group is emitted.
  - Each emitted 2D group of regions is in the plane at its layer's height, and the 2D
    groups in one plane may overlap. With `bounding_layers`, the 2D groups are clipped to
    the domain, as `render!` restricts the model to the rendered volume, so a group outside
    it is not emitted. Without them, a 2D group may extend outside the domain.
  - With `bounding_layers`, the faces on the boundary of the domain form
    `"exterior_boundary"` and the domain forms `"rendered_volume"`, as in `render!`, if they
    are emitted.

The model is conformal as built, so the `post_fragment_ops`, given in the target's
`rendering_options` or as a keyword, run on it as `render!` runs them after its fragment
pass. Use them to make the retained groups disjoint before meshing, with
`SolidModels.exclude_groups` or `SolidModels.apply_precedence` on 2D groups, such as the
surface of the bumps and the metal it touches. Then the groups not retained are removed, and
retained groups that still share entities are reported with a warning, as in `render!`.

`context` is the edge cache for the faces, and its `vertex_merge_atol` is also the tolerance
for noding shared boundaries ([`split_t_junctions!`](@ref)) and for splitting self-touching
contours ([`split_pinches`](@ref)). Other keyword arguments are rendering options,
overridden by the target's `rendering_options` as in `render!`: those of `to_primitives`,
such as `atol`, and `gmsh_options`, `meshing_parameters`, `curvature_sizing` and `verbose`
as for `render!`. With `verbose=true`, each prerender operation and each step of the
construction is logged with its elapsed time.
"""
function SolidModels.render_conformal!(
    sm::SolidModel,
    sch::Schematic,
    target::SolidModelTarget;
    strict=:error,
    context::SolidModels.ConformalRenderContext=SolidModels.ConformalRenderContext(),
    only_nodes=get(target.rendering_options, :only_nodes, []),
    ignore_nodes=get(target.rendering_options, :ignore_nodes, []),
    kwargs...
)
    sch.checked[] || error(
        "cannot render an unchecked Schematic. Run check!(sch::Schematic), or override by setting sch.checked[] = true (not recommended!)"
    )
    include_node = node_inclusion(sch, only_nodes, ignore_nodes)
    DeviceLayout.reset_render_kwarg_warnings!()
    reopen_logfile(sch, :render_solidmodel)
    # Reset so that `strict` judges only this render, not an earlier one of `sch`
    delete!(sch.logger.max_level_logged, :render_solidmodel)
    try
        with_logger(sch.logger) do
            with_geometry_resolution_context() do
                for ly in indexed_layers(target)
                    !haskey(sch.index_dict, ly) && index_layer!(sch::Schematic, ly)
                end
                return _render_conformal!(sm, sch, target; context, include_node, kwargs...)
            end
        end
    finally
        close_logfile(sch)
    end
    return check_render_strict(sch, strict, :render_solidmodel)
end

# The keyword arguments of `render!(sm, cs)` that this method takes too, and the two it
# documents as having no effect. The target's rendering options carry its
# `retained_physical_groups`. Other options are passed to the entities.
const _CONFORMAL_RENDER_OPTIONS = (
    :retained_physical_groups,
    :gmsh_options,
    :meshing_parameters,
    :auto_union,
    :skip_unused_layers,
    :curvature_sizing,
    :verbose
)

function _render_conformal!(sm, sch, target; context, include_node, kwargs...)
    t_render = time_ns()
    ropts = merge(
        _without_schematic_options(kwargs),
        _without_schematic_options(target.rendering_options)
    )
    # Options are passed on to the entities, as `render!` passes those it doesn't declare, so
    # check those as `render!` does
    DeviceLayout.warn_unknown_render_kwargs(
        (; (k => v for (k, v) in pairs(ropts) if !(k in _CONFORMAL_RENDER_OPTIONS))...),
        :render_conformal!
    )
    reporter = SolidModels._step_reporter(get(ropts, :verbose, false))
    if isempty(target.prerenderer) && !isempty(target.postrenderer)
        @warn "render_conformal!: the target has `postrender_ops` but no `prerender_ops`, " *
              "so the groups its `postrender_ops` form (such as the metal) are not rendered."
    end
    component_ops = component_solidmodel_ops(sch, target; include_node)
    if !isempty(component_ops.postrender) || !isempty(component_ops.post_fragment)
        @warn "render_conformal!: the schematic has `SolidModelComponent` parts, which the " *
              "conformal render doesn't import."
    end
    mapf = _map_meta_fn(target)
    zmap = Base.Fix1(layer_z, target)
    flat = flatten(selected_coordinate_system(sch, include_node))
    T = coordinatetype(flat)
    # Elements that render to a group, for sampling mesh sizes as `render!` does
    mapped = CoordinateSystem{T}(uniquename("render_conformal"))
    by_group = Dict{Tuple{String, Int}, Any}()
    zs_by_group = Dict{String, Vector{T}}()
    dzs = layer_extrusions_dz(target, sch)
    # The primitives of each group's elements at each height, for extruding the groups
    by_plane = Dict{String, Dict{T, Vector{Any}}}()
    skipped_1d = Set{String}()
    for (e, m) in zip(elements(flat), element_metadata(flat))
        name = mapf(m)
        isnothing(name) && continue
        name = string(name)
        place!(mapped, e, m)
        _is_1d(e) && (push!(skipped_1d, name); continue)
        # The primitive form `render!` emits, with optional styles resolved, `NoRender` dropped
        # and curves kept
        prims = SolidModels.to_primitives(sm, e; ropts...)
        prims = prims isa AbstractVector ? prims : [prims]
        isempty(prims) && continue
        z = _coordinate(T, zmap(m))
        _push_z!(get!(zs_by_group, name, T[]), z)
        append!(get!(by_group, (name, 2), Any[]), prims)
        append!(get!(get!(by_plane, name, Dict{T, Vector{Any}}()), z, Any[]), prims)
    end
    for name in sort!(collect(skipped_1d))
        @info "render_conformal!: skipping the 1D elements of group $name, which the conformal render doesn't extrude."
    end

    # The `Prisms` of each extrusion, which the 3D groups' expressions refer to
    extruded = Dict{String, Prisms{T}}()
    extrusions = _add_extrusions!(by_group, extruded, by_plane, dzs)
    op_outputs = Set{Tuple{String, Int}}()
    SolidModels._note(
        reporter,
        "render_conformal!: running $(length(target.prerenderer)) prerender operations"
    )
    _run_prerender_ops!(
        by_group,
        target.prerenderer;
        zs_by_group,
        by_plane,
        extruded,
        op_outputs,
        extrusions,
        reporter
    )
    emit_all = isempty(target.retained_physical_groups)
    retained = Set((string(name), dim) for (name, dim) in target.retained_physical_groups)
    # As in `render!`, but after the construction, which is conformal without a fragment pass.
    # `SolidModelComponent` parts are not imported, so their operations are left out.
    post_fragment_ops = vcat(
        get(target.rendering_options, :post_fragment_ops, []),
        get(kwargs, :post_fragment_ops, [])
    )
    # The 2D groups the post-fragment operations read are emitted too, and removed after them
    # unless they are retained. A 3D group is not, since emitting it would build its pieces,
    # and a piece in no emitted 3D group is left empty.
    read_by_ops = SolidModels._used_group_names(post_fragment_ops, [])
    isemitted(name, dim) =
        emit_all || (name, dim) in retained || (dim == 2 && name in read_by_ops)
    # The emitted 2D groups, each with the height of its plane, and the emitted boundaries of
    # 3D groups
    sheets = Dict{String, Tuple{T, Vector{CurvilinearRegion{T}}}}()
    boundaries = Dict{String, _Group3D}()
    for ((name, dim), geom) in by_group
        (dim == 2 && isemitted(name, 2)) || continue
        if geom isa _Boundary
            boundaries[name] = geom.group
            continue
        end
        zs = get(zs_by_group, name, T[])
        length(zs) > 1 && throw(
            ArgumentError(
                "render_conformal!: group $name has elements at z = $(join(zs, ", ")), but " *
                "each group is rendered in one plane; make its layer levelwise in the target"
            )
        )
        # A group no op formed is unioned, which merges overlapping elements
        regions = (name, 2) in op_outputs ? geom : union2d_curved(geom)
        isempty(regions) && continue
        sheets[name] =
            (isempty(zs) ? zero(T) : only(zs), CurvilinearRegion{T}[r for r in regions])
    end
    solids = Dict{String, _Group3D}(
        name => geom for ((name, dim), geom) in by_group if
        dim == 3 && !isempty(geom) && isemitted(name, 3)
    )
    _render_slabs!(
        sm,
        sheets,
        solids,
        boundaries,
        extruded,
        target,
        T;
        context,
        ropts,
        isemitted,
        reporter
    )
    if !isempty(post_fragment_ops)
        SolidModels._note(
            reporter,
            "render_conformal!: running $(length(post_fragment_ops)) post-fragment operations"
        )
        SolidModels._postrender!(sm, post_fragment_ops; reporter, phase=:post_fragment)
        SolidModels._synchronize!(sm)
    end
    if !emit_all
        SolidModels._retain_groups!(sm, collect(retained))
        # As `render!` reports them. Without a retained list, groups such as the extrusions
        # that others are formed from overlap by construction.
        for (name1, name2, dim) in SolidModels.shared_entity_overlaps(sm)
            @warn "render_conformal!: retained physical groups \"$name1\" and \"$name2\" " *
                  "of dimension $dim overlap, so the mesh elements they share will belong " *
                  "to both. If one should contain the other, retain only one of them; " *
                  "otherwise exclude one from the other with `SolidModels.exclude_groups` " *
                  "in the target's `post_fragment_ops`."
        end
    end
    # The options first, so that they don't replace the target's heights
    SolidModels.populate_size_fields_unchecked!(
        mapped,
        extrusions;
        ropts...,
        group_of=mapf,
        primitives_of=(el; kw...) -> SolidModels.to_primitives(sm, el; kw...),
        zmap
    )
    SolidModels.set_mesh_size_callback!()
    SolidModels._step(
        reporter,
        :render,
        "render_conformal!: done",
        SolidModels._seconds_since(t_render),
        nothing
    )
    return nothing
end

# A height as a coordinate of type `T`; unitless heights and coordinates are in microns
_coordinate(::Type{T}, z) where {T} = convert(T, z)
_coordinate(::Type{T}, z::Unitful.Length) where {T <: Real} = T(ustrip(μm, z))
_coordinate(::Type{T}, z::Real) where {T <: Unitful.Length} = convert(T, z * μm)

# Extrude each group with a thickness `dz` in `dzs` to a 3D group `"<group>_extrusion"`, as
# `render!` does before its postrender operations, from the plane of each of its elements.
# `by_plane[group][z]` holds the primitives of the group's elements at height `z`. The
# extrusion's `Prisms` go in `extruded`, and the 3D group is the expression naming it.
# Returns the `(group, dz)` of each extrusion.
function _add_extrusions!(
    groups,
    extruded,
    by_plane::Dict{String, Dict{T, Vector{Any}}},
    dzs
) where {T}
    extrusions = Tuple{String, Any}[]
    for (name, (dz, dim)) in sort!(collect(pairs(dzs)))
        (dim == 2 && haskey(by_plane, name)) || continue
        prisms = _extrude_planes(by_plane[name], dz)
        isnothing(prisms) && continue
        extruded[name * "_extrusion"] = prisms
        groups[(name * "_extrusion", 3)] = _Group3D(name * "_extrusion")
        push!(extrusions, (name, dz))
    end
    return extrusions
end

# The union of the extrusions by `dz` of the primitives in each plane of `planes`, or
# `nothing` if there are none
function _extrude_planes(planes::Dict{T, Vector{Any}}, dz) where {T}
    prisms = Prisms{T}[]
    for z in sort!(collect(keys(planes)))
        # In the coordinates of the schematic, which the primitives needn't share
        regions = CurvilinearRegion{T}[r for r in union2d_curved(planes[z])]
        isempty(regions) && continue
        push!(prisms, Prisms(z, z + _coordinate(T, dz), regions))
    end
    return isempty(prisms) ? nothing : union_prisms(prisms)
end

# Build the model of the 2D groups `sheets`, the 3D groups `solids` and the boundaries of the
# 3D groups `boundaries`, whose expressions refer to the extrusions `extruded`, with
# `render_slabs!`. With bounding layers, the domain is the union of their extrusions and the
# sheets are clipped to it; without them, it is the union of the extrusions the 3D groups
# lie in. Only the pieces in an emitted 3D group are built, so without 3D groups, only the
# sheets are. The steps of `render_slabs!` are reported to `reporter`.
function _render_slabs!(
    sm,
    sheets::Dict{String, Tuple{T, Vector{CurvilinearRegion{T}}}},
    solids::Dict{String, _Group3D},
    boundaries::Dict{String, _Group3D},
    extruded::Dict{String, Prisms{T}},
    target,
    ::Type{T};
    context,
    ropts,
    isemitted,
    reporter
) where {T}
    bounding = filter(
        in(keys(extruded)),
        [string(ly, "_extrusion") for ly in bounding_layers(target)]
    )
    bounded = !isempty(bounding)
    if !bounded && !isempty(bounding_layers(target))
        throw(
            ArgumentError(
                "render_conformal!: the target's bounding layers " *
                "($(join(bounding_layers(target), ", "))) have nothing to extrude, so they " *
                "bound no volume"
            )
        )
    end
    domain = union_prisms(
        Prisms{T}[
            extruded[n] for n in (bounded ? bounding : _support(collect(values(solids))))
        ]
    )
    # Clip to the domain, as `render!` restricts the model to the rendered volume
    merge_atol = context.vertex_merge_atol * DeviceLayout.onemicron(T)
    planes = Dict{String, Tuple{T, Vector{CurvilinearRegion{T}}}}()
    for (name, (z, regions)) in sheets
        bounded && (regions = clip_to_section(regions, domain, z; atol=merge_atol))
        isempty(regions) || (planes[name] = (z, regions))
    end
    # The pieces are cut by the extrusions the 3D groups and their boundaries refer to, and by
    # those of the bounding layers, so that each piece is in an extrusion an error can name.
    # A group's pieces are those in the extrusions its expression chooses, and a piece in no
    # group is a void if it is in an extrusion that a 3D group refers to, other than those of
    # the bounding layers.
    cut_by3d = unique!([bounding; _extrusions(collect(values(solids)))])
    cut_by = unique!([cut_by3d; _extrusions(collect(values(boundaries)))])
    groups = Dict{String, Any}(n => (l -> _contains(g, l)) for (n, g) in solids)
    bounded && isemitted("rendered_volume", 3) && (groups["rendered_volume"] = _ -> true)
    SolidModels.gmsh.model.set_current(SolidModels.name(sm))
    SolidModels._set_meshing_options!(
        get(ropts, :gmsh_options, Dict{String, Any}()),
        get(ropts, :meshing_parameters, nothing),
        :render_conformal!
    )
    exterior = bounded && isemitted("exterior_boundary", 2) ? "exterior_boundary" : nothing
    SolidModels._note(
        reporter,
        "render_conformal!: building $(length(planes) + length(boundaries)) 2D and " *
        "$(length(groups)) 3D groups with render_slabs!"
    )
    stats = render_slabs!(
        sm,
        planes,
        Dict(n => extruded[n] for n in cut_by),
        domain;
        groups,
        boundaries=Dict{String, Any}(n => (l -> _contains(g, l)) for (n, g) in boundaries),
        # Without 3D groups, every piece is left empty
        voids=isempty(groups) ? nothing : setdiff(cut_by3d, bounding),
        context,
        exterior_boundary=exterior
    )
    SolidModels._note(
        reporter,
        "render_slabs!: $(stats.slabs) slabs, $(stats.pieces) pieces, " *
        "$(stats.volumes) volumes, $(stats.faces) faces, $(stats.walls) walls"
    )
    for (stage, label) in (
        :arrangement => "slabs, pieces and faces",
        :emit => "emitting faces",
        :walls => "walls and volumes",
        :groups => "physical groups"
    )
        SolidModels._step(reporter, :slabs, label, stats.times[stage], nothing)
    end
    return nothing
end
