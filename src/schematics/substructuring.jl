# Substructuring with a schematic: the region split off by the target, and the design record
# of the offline render, which redesigns of the region are checked against and keep the
# numbering of (see `SolidModels.SubstructuringRegion`).

"""
    with_region(target::SolidModelTarget, region::SolidModels.SubstructuringRegion)

A copy of `target` that splits `region` off the solid model, with the operations of
[`SolidModels.substructuring_ops`](@ref): rendered with it, the parts inside the region of the
groups of dimension 2 and 3 are the groups
[`SolidModels.region_group`](@ref)`(region, name)`, retained where `target` retains `name`.

The region's box is the last of the target's postrendering operations, before the
intersections with the rendered volume, and the split the last of its `post_fragment_ops`
(before those passed to `render!`).

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function with_region(target::SolidModelTarget, region::SolidModels.SubstructuringRegion)
    ops = SolidModels.substructuring_ops(region)
    retained = get(
        target.rendering_options,
        :retained_physical_groups,
        target.retained_physical_groups
    )
    inside = [
        (SolidModels.region_group(region, groupname), dim) for
        (groupname, dim) in retained if dim in (2, 3)
    ]
    # A new list, which the field and the rendering options share as `SolidModelTarget`'s
    # constructor makes them, so that neither modifies `target`'s.
    retained = Tuple{String, Int}[collect(retained); inside]
    options = merge(
        target.rendering_options,
        (;
            retained_physical_groups=retained,
            post_fragment_ops=[
                get(target.rendering_options, :post_fragment_ops, [])
                ops.post_fragment
            ]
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
        options,
        [target.postrenderer; ops.postrender],
        target.prerenderer
    )
end

const _DESIGN_RECORD_VERSION = 1

"""
    struct DesignRecord

The design record of an offline render of a schematic with a substructuring region split off,
which [`SchematicDrivenLayout.write_design_record`](@ref) writes and `DesignRecord(path)` reads.

Fields:

  - `region`: the [`SolidModels.SubstructuringRegion`](@ref);
  - `group_tags`: the tags of the offline model's physical groups, as
    [`SolidModels.physical_group_tags`](@ref) gives them;
  - `mesh_order`, `mesh_scale`, `mesh_grading`: the mesh settings of the offline render;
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
        Dict((g["name"], Int(g["dim"])) => Int(g["tag"]) for g in record["group_tags"]),
        Int(mesh["order"]),
        Float64(mesh["scale"]),
        Float64(mesh["grading"]),
        Dict{String, String}(record["technology"]),
        joinpath(dirname(abspath(path)), record["layout"]["file"]),
        Dict{String, Int}(record["layout"]["layers"]),
        record["devicelayout"]
    )
end

"""
    write_design_record(path, sch::Schematic, sm::SolidModel, target::SolidModelTarget,
                        region::SolidModels.SubstructuringRegion)

Write the design record of `sm`, rendered from `sch` with `with_region(target, region)`: a
JSON file `path`, and the offline layout next to it, a GDS file named as `path` with
`_layout.gds` for its extension. Write it after setting the mesh settings
(`SolidModels.mesh_order`, `mesh_scale`, `mesh_grading_default`).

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
        k in DeviceLayout._RENDER_KWARG_NAMES.known && k != :map_meta
    )...
)

# The flattened layout of `sch`, each group of 2D entities `target` renders (by the group name
# of the entity's metadata) on a GDS layer of its own, numbered in the order of the names.
function _layout_cell(sch::Schematic, target::SolidModelTarget, layers=nothing)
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
    return cell, layers, unique(names)
end

function _write_layout(path, sch::Schematic, target::SolidModelTarget)
    cell, layers, _ = _layout_cell(sch, target)
    save(path, cell)
    return layers
end
