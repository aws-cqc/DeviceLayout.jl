# Substructuring with a schematic: the region split off by the target, and the design record
# of the offline render, which redesigns of the region are checked against and keep the
# numbering of (see `SolidModels.SubstructuringRegion`).

const _DESIGN_RECORD_VERSION = 1

"""
    struct DesignRecord

The design record of an offline render of a schematic with a substructuring region split off,
which [`SchematicDrivenLayout.write_design_record`](@ref) writes and `DesignRecord(path)` reads.

Fields:

  - `region`: the [`SolidModels.SubstructuringRegion`](@ref);
  - `group_tags`: the tags of the offline model's physical groups, as
    [`SolidModels.physical_group_tags`](@ref) gives them;
  - `mesh_order`, `mesh_scale`, `mesh_grading`: the mesh settings of the offline render, for
    the record (the redesign's are its script's, and its geometric order is checked against the
    interface file's by [`SolidModels.mesh_against_interface!`](@ref));
  - `technology`: the parameters of the target's technology, as strings;
  - `layout_file`, `layout_layers`: the offline layout, a GDS file with a layer for each group
    of 2D entities the target renders (by number);
  - `devicelayout_version`: the version of DeviceLayout that wrote the record.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
struct DesignRecord
    region::SolidModels.SubstructuringRegion
    group_tags::Dict{Tuple{String, Int}, Int}
    mesh_order::Int
    mesh_scale::Float64
    mesh_grading::Float64
    technology::Dict{String, String}
    layout_file::String
    layout_layers::Dict{String, Int}
    devicelayout_version::String
end

function DesignRecord(path::AbstractString)
    record = JSON.parsefile(path)
    get(record, "devicelayout_substructuring_design", nothing) == _DESIGN_RECORD_VERSION ||
        error(
            "$path is not a substructuring design record of version " *
            "$_DESIGN_RECORD_VERSION (written by DeviceLayout's `write_design_record`)"
        )
    region = record["region"]
    mesh = record["mesh"]
    return DesignRecord(
        SolidModels.SubstructuringRegion(
            region["name"],
            Tuple(Float64.(region["box"])),
            Float64(region["interface_meshsize"])
        ),
        Dict{Tuple{String, Int}, Int}(
            (g["name"], Int(g["dim"])) => Int(g["tag"]) for g in record["group_tags"]
        ),
        Int(mesh["order"]),
        Float64(mesh["scale"]),
        Float64(mesh["grading"]),
        Dict{String, String}(record["technology"]),
        _record_layout(path, record["layout"]["file"]),
        Dict{String, Int}(record["layout"]["layers"]),
        record["devicelayout"]
    )
end

# The record's layout file, which `write_design_record` writes next to the record.
function _record_layout(path, file)
    layout = joinpath(dirname(abspath(path)), file)
    isfile(layout) || error(
        "the layout of the design record $path, $layout, is missing: keep the record's " *
        "layout file next to it"
    )
    return layout
end

"""
    with_region(target::SolidModelTarget, region::SolidModels.SubstructuringRegion)
    with_region(target::SolidModelTarget, record::DesignRecord)

A copy of `target` that splits `region` off the solid model, with the operations of
[`SolidModels.substructuring_ops`](@ref): rendered with it, the parts inside the region of the
groups of dimension 2 and 3 are the groups
[`SolidModels.region_group`](@ref)`(region, name)`, retained where `target` retains `name`.

The region's box is the last of the target's postrendering operations, before the
intersections with the rendered volume, and the split the last of its `post_fragment_ops`
(before those passed to `render!`).

With the [`SchematicDrivenLayout.DesignRecord`](@ref) of an offline render, the copy renders a
redesign of the record's region: the model is restricted to the region's box, so that its
groups are all the region's, and they keep the tags of the offline render. Groups the offline
render lacks are numbered above these tags, and
[`SolidModels.mesh_against_interface!`](@ref)`(sm, record, path)` numbers them above the tag of
Γ, which it gives the group of Γ's faces. Render it with `neighborhood=true` to render only the
elements whose bounds meet the region.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function with_region(target::SolidModelTarget, region::SolidModels.SubstructuringRegion)
    retained = _retained_groups(target)
    inside = [
        (SolidModels.region_group(region, groupname), dim) for
        (groupname, dim) in retained if dim in (2, 3)
    ]
    return _with_ops(
        target,
        SolidModels.substructuring_ops(region),
        Tuple{String, Int}[collect(retained); inside]
    )
end

function with_region(target::SolidModelTarget, record::DesignRecord)
    region = record.region
    inside = Tuple{String, Int}[
        (SolidModels.region_group(region, groupname), dim) for
        (groupname, dim) in _retained_groups(target) if dim in (2, 3)
    ]
    return _with_ops(
        target,
        SolidModels.substructuring_ops(region; redesign=true),
        inside;
        group_tags=record.group_tags,
        substructuring_region=region
    )
end

SolidModels.mesh_against_interface!(
    sm::SolidModel,
    record::DesignRecord,
    path::AbstractString
) = SolidModels.mesh_against_interface!(
    sm,
    record.region,
    path;
    group_tags=record.group_tags
)

_retained_groups(target::SolidModelTarget) = get(
    target.rendering_options,
    :retained_physical_groups,
    target.retained_physical_groups
)

# A copy of `target` with the operations `ops` and the retained groups `retained`, a new list
# that the field and the rendering options share, as `SolidModelTarget`'s constructor makes
# them, so that neither modifies `target`'s. `options` are further rendering options.
function _with_ops(target::SolidModelTarget, ops, retained; options...)
    rendering_options = merge(
        target.rendering_options,
        (;
            retained_physical_groups=retained,
            post_fragment_ops=[
                get(target.rendering_options, :post_fragment_ops, [])
                ops.post_fragment
            ],
            options...
        )
    )
    return SolidModelTarget(
        target.technology,
        target.bounding_layers,
        target.levelwise_layers,
        target.indexed_layers,
        target.substrate_layers,
        target.wave_port_layers,
        target.ignored_layers,
        retained,
        rendering_options,
        [target.postrenderer; ops.postrender],
        target.prerenderer
    )
end

"""
    write_design_record(path, sch::Schematic, sm::SolidModel, target::SolidModelTarget,
                        region::SolidModels.SubstructuringRegion)

Write the design record of `sm`, rendered from `sch` with `with_region(target, region)`: a
JSON file `path`, and the offline layout next to it, a GDS file named as `path` with
`_layout.gds` for its extension, which `DesignRecord` reads with it (keep the two together).
Write it after setting the mesh settings (`SolidModels.mesh_order`, `mesh_scale`,
`mesh_grading_default`).

The record holds what a redesign of the region keeps or is checked against (see
[`SchematicDrivenLayout.DesignRecord`](@ref)): the region, the tags of the model's groups, the
mesh settings, the layer stack, and the layout, each group of 2D entities the target renders on
a GDS layer of its own.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function write_design_record(
    path::AbstractString,
    sch::Schematic,
    sm::SolidModel,
    target::SolidModelTarget,
    region::SolidModels.SubstructuringRegion
)
    layout_path = string(splitext(path)[1], "_layout.gds")
    layers = _write_layout(layout_path, sch, target)
    x1, y1, z1, x2, y2, z2 = region.box
    record = Dict(
        "devicelayout_substructuring_design" => _DESIGN_RECORD_VERSION,
        "devicelayout" => string(pkgversion(DeviceLayout)),
        "region" => Dict(
            "name" => region.name,
            "box" => [x1, y1, z1, x2, y2, z2],
            "interface_meshsize" => region.interface_meshsize
        ),
        "group_tags" => [
            Dict("name" => groupname, "dim" => dim, "tag" => tag) for
            ((groupname, dim), tag) in sort!(collect(SolidModels.physical_group_tags(sm)))
        ],
        "mesh" => Dict(
            "order" => round(Int, SolidModels.mesh_order()),
            "scale" => SolidModels.mesh_scale(),
            "grading" => SolidModels.mesh_grading_default()
        ),
        "technology" => _technology_strings(target),
        "layout" => Dict("file" => basename(layout_path), "layers" => layers)
    )
    open(io -> JSON.json(io, record; pretty=true), path, "w")
    return path
end

_technology_strings(target::SolidModelTarget) = Dict{String, String}(
    string(k) => repr(v) for (k, v) in pairs(target.technology.parameters)
)

# Options of a solid-model render that select entity styles (such as `simulation=true`), which
# a 2D render of the layout must share to give the same geometry.
_entity_options(target::SolidModelTarget) = (;
    (
        k => v for (k, v) in pairs(target.rendering_options) if
        DeviceLayout.is_render_kwarg(k) && k != :map_meta
    )...
)

# Index the target's indexed layers of `sch`, as `render!` does, so that the layout has the
# group names (such as `port_1`) of the rendered model.
function _index_layers!(sch::Schematic, target::SolidModelTarget)
    for ly in indexed_layers(target)
        haskey(sch.index_dict, ly) || index_layer!(sch, ly)
    end
    return sch
end

# The flattened layout of `sch`, each group of 2D entities `target` renders (by the group name
# of the entity's metadata) on a GDS layer of its own, numbered in the order of the names.
function _layout_cell(sch::Schematic, target::SolidModelTarget, layers=nothing)
    _index_layers!(sch, target)
    flat = flatten(sch.coordinate_system)
    groupname = _map_meta_fn(target)
    names = String[]
    for (el, m) in zip(DeviceLayout.elements(flat), DeviceLayout.element_metadata(flat))
        _is_1d(el) && continue
        n = groupname(m)
        isnothing(n) || push!(names, n)
    end
    if isnothing(layers)
        layers = Dict(n => i for (i, n) in enumerate(sort!(unique(names))))
    end
    cell = Cell("layout", nm)
    options = _entity_options(target)
    for (el, m) in zip(DeviceLayout.elements(flat), DeviceLayout.element_metadata(flat))
        _is_1d(el) && continue
        n = groupname(m)
        (isnothing(n) || !haskey(layers, n)) && continue
        render!(cell, el, GDSMeta(layers[n], 0); options...)
    end
    return cell, layers
end

function _write_layout(path, sch::Schematic, target::SolidModelTarget)
    cell, layers = _layout_cell(sch, target)
    save(path, cell)
    return layers
end

"""
    check_design!(sch::Schematic, record::DesignRecord, target::SolidModelTarget; atol=1nm)

Check `sch`, a redesign of the region of `record`, against the offline design, before
rendering it, and throw an error listing each difference that the condensed environment does
not allow. On a mesh of the region alone, the solver sees only the environment's elements
next to the region, so it cannot check the rest of the environment's geometry: this does.

  - The layout outside the region, and in a band of width `10atol` along the region's
    boundary inside it, where features cross Γ: each layer is compared with the offline
    layout by an XOR, slivers narrower than `2atol` ignored. A layer whose elements are all
    above or below the region is compared everywhere. Each difference is reported by layer and
    position, with the ids of the schematic's nodes whose bounds hold it.
  - The target's layer stack, the parameters of its technology.

Anything else inside the region may change, new layers included. (The mesh order, Γ's geometric
order, is checked by [`SolidModels.mesh_against_interface!`](@ref).) Like `render!`, it indexes
the target's indexed layers of `sch` (`SchematicDrivenLayout.index_layer!`), so that the
layout's groups are the rendered model's (such as `port_1`). A record written by another
version of DeviceLayout can differ by changes of curve discretization or clipping, which the
error then notes.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function check_design!(
    sch::Schematic,
    record::DesignRecord,
    target::SolidModelTarget;
    atol=1nm
)
    messages = String[]
    technology = _technology_strings(target)
    differing = sort!([
        k for k in union(keys(technology), keys(record.technology)) if
        get(technology, k, nothing) != get(record.technology, k, nothing)
    ])
    isempty(differing) || push!(
        messages,
        "the layer stack differs from the offline design's in the target's technology " *
        "($(join(differing, ", ")))"
    )

    # The layout, on the offline layers, a new layer on a number of its own, through a GDS
    # file as the offline layout, so that coordinates are rounded the same way.
    flat = flatten(_index_layers!(sch, target).coordinate_system)
    groupname = _map_meta_fn(target)
    zs = Dict{String, Vector{Float64}}()
    for (el, m) in zip(DeviceLayout.elements(flat), DeviceLayout.element_metadata(flat))
        n = groupname(m)
        (_is_1d(el) || isnothing(n)) && continue
        push!(get!(zs, n, Float64[]), ustrip(μm, layer_z(target, m)))
    end
    layers = copy(record.layout_layers)
    for n in sort!(collect(setdiff(keys(zs), keys(layers))))
        layers[n] = maximum(values(layers); init=0) + 1
    end
    cell, _ = _layout_cell(sch, target, layers)
    current = mktempdir() do dir
        save(joinpath(dir, "layout.gds"), cell)
        return load(joinpath(dir, "layout.gds"))["layout"]
    end
    offline = load(record.layout_file)["layout"]

    x1, y1, z1, x2, y2, z2 = record.region.box
    band = ustrip(μm, 10atol)
    inner = Rectangle(Point(x1 + band, y1 + band)μm, Point(x2 - band, y2 - band)μm)
    names = Dict(v => k for (k, v) in layers)
    for (meta, xor) in
        sort!(collect(xor2d_layerwise(offline, current)); by=p -> gdslayer(p[1]))
        n = names[gdslayer(meta)]
        beside = all(z -> !(z1 <= z <= z2), get(zs, n, [0.0]))
        outside = beside ? xor : difference2d(xor, inner)
        for piece in to_polygons(outside)
            isempty(offset(piece, -atol)) && continue
            c = center(bounds(piece))
            x, y = round(ustrip(mm, c.x); digits=3), round(ustrip(mm, c.y); digits=3)
            push!(
                messages,
                "layer $n differs from the offline design near ($x mm, $y mm)" *
                _holding_nodes(sch, c)
            )
        end
    end
    isempty(messages) && return nothing
    version = string(pkgversion(DeviceLayout))
    note =
        version == record.devicelayout_version ? "" :
        "\n(The record was written by DeviceLayout $(record.devicelayout_version), and this " *
        "is $version: a difference can come from its curve discretization or clipping.)"
    return error(
        "The design differs from the offline design of the substructuring region " *
        "\"$(record.region.name)\", whose environment may not change (rerun the offline " *
        "run, or enlarge the region):\n  - " *
        join(messages, "\n  - ") *
        note
    )
end

# ", in <ids>" for the top-level nodes of `sch` whose bounds hold the point `p`, or "". Nodes
# without geometry, such as spacers, have empty bounds at their origin.
function _holding_nodes(sch::Schematic, p)
    ids = String[]
    for node in nodes(sch.graph)
        b = bounds(sch, node)
        isproper(b) || continue
        b.ll.x <= p.x <= b.ur.x && b.ll.y <= p.y <= b.ur.y && push!(ids, node.id)
    end
    return isempty(ids) ? "" : ", in " * join(ids, ", ")
end
