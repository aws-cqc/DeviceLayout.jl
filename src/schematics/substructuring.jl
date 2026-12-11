# Substructuring with a schematic: the region split off by the target, and the design record
# of the offline render, which redesigns of the region are checked against and keep the
# numbering of (see `SolidModels.SubstructuringRegion`).

const _DESIGN_RECORD_VERSION = 1

"""
    struct DesignRecord

The design record of an offline render of a schematic with a substructuring region split off,
which [`SchematicDrivenLayout.write_design_record`](@ref) writes and `DesignRecord(path)` reads.
It is one JSON file, the offline layout embedded, so that it travels as one file with the
condensed model, for example as an artifact of a workflow tool.

Fields:

  - `region`: the [`SolidModels.SubstructuringRegion`](@ref);
  - `group_tags`: the tags of the offline model's physical groups, as
    [`SolidModels.physical_group_tags`](@ref) gives them;
  - `mesh_order`, `mesh_scale`, `mesh_grading`: the mesh settings of the offline render (the
    redesign's are its script's: [`SolidModels.mesh_against_interface!`](@ref) meshes it at
    the interface file's geometric order, and with the record warns of other mesh sizes);
  - `technology`: the parameters of the target's technology, as strings;
  - `operations`: the target's operations and layer roles, which shape the 3D model beyond
    its layout and technology, as strings (see [`SchematicDrivenLayout.check_design!`](@ref));
  - `layout`, `layout_layers`: the offline layout, the bytes of a GDS file with a layer for
    each group of 2D entities the target renders (by number);
  - `layout_beside`: the groups of the layout whose elements are all above or below the
    region, which the environment holds everywhere, also inside the region's footprint;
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
    operations::Vector{String}
    layout::Vector{UInt8}
    layout_layers::Dict{String, Int}
    layout_beside::Vector{String}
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
    layout = record["layout"]
    haskey(layout, "gds") || error(
        "the design record $path holds no layout: write it again with `write_design_record`"
    )
    gds = Base64.base64decode(layout["gds"])
    bytes2hex(SHA.sha256(gds)) == layout["sha256"] ||
        error("the layout of the design record $path is corrupt: its checksum differs")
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
        String[op for op in record["operations"]],
        gds,
        Dict{String, Int}(layout["layers"]),
        String[n for n in layout["beside"]],
        record["devicelayout"]
    )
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

`render!(sm, sch, target)` with this copy first checks `sch` against the record
([`SchematicDrivenLayout.check_design!`](@ref)), before rendering: on a mesh of the region
alone, the solver cannot check the environment, so this check is not skipped unless asked
for with `check_design=false`.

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
        substructuring_region=region,
        substructuring_record=record
    )
end

function SolidModels.mesh_against_interface!(
    sm::SolidModel,
    record::DesignRecord,
    path::AbstractString
)
    # Other mesh sizes than the offline render's change the mesh of the region beyond the
    # redesign, and its result with it.
    scale, grading = SolidModels.mesh_scale(), SolidModels.mesh_grading_default()
    (isapprox(scale, record.mesh_scale) && isapprox(grading, record.mesh_grading)) ||
        @warn "mesh_against_interface!: the redesign is meshed at mesh scale $scale and " *
              "grading $grading, the offline model at $(record.mesh_scale) and " *
              "$(record.mesh_grading): the mesh of the region differs from the offline " *
              "run's beyond the redesign"
    return SolidModels.mesh_against_interface!(
        sm,
        record.region,
        path;
        group_tags=record.group_tags
    )
end

SolidModels.substructuring_attributes(sm::SolidModel, record::DesignRecord) =
    SolidModels.substructuring_attributes(sm, record.region; environment=record.group_tags)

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

Write the design record of `sm`, rendered from `sch` with `with_region(target, region)`, to
the JSON file `path`, which `DesignRecord` reads. Write it after setting the mesh settings
(`SolidModels.mesh_order`, `mesh_scale`, `mesh_grading_default`).

The record holds what a redesign of the region keeps or is checked against (see
[`SchematicDrivenLayout.DesignRecord`](@ref)): the region, the tags of the model's groups, the
mesh settings, the layer stack, the target's operations, and the layout, each group of 2D
entities the target renders on a GDS layer of its own. The layout is embedded (the GDS
file's bytes in Base64, with their SHA-256), so that the record is one file.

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
    tags = SolidModels.physical_group_tags(sm)
    any(((n, _),) -> SolidModels._isregion_group(region, n), keys(tags)) || throw(
        ArgumentError(
            "the model has no group of the substructuring region \"$(region.name)\": " *
            "render it with `with_region(target, region)`"
        )
    )
    flat = _flat_layout(sch, target)
    zs = _layer_zs(flat, target)
    layers = Dict(n => i for (i, n) in enumerate(sort!(collect(keys(zs)))))
    gds = _layout_gds(flat, target, layers)
    x1, y1, z1, x2, y2, z2 = region.box
    # Named tuples keep the fields in order, the layout's bytes last.
    record = (;
        devicelayout_substructuring_design=_DESIGN_RECORD_VERSION,
        devicelayout=string(pkgversion(DeviceLayout)),
        region=(;
            name=region.name,
            box=[x1, y1, z1, x2, y2, z2],
            interface_meshsize=region.interface_meshsize
        ),
        group_tags=[
            (; name=groupname, dim, tag) for ((groupname, dim), tag) in sort!(collect(tags))
        ],
        mesh=(;
            order=round(Int, SolidModels.mesh_order()),
            scale=SolidModels.mesh_scale(),
            grading=SolidModels.mesh_grading_default()
        ),
        technology=_technology_strings(target),
        operations=_target_operations(target),
        layout=(;
            layers,
            beside=sort!([n for (n, z) in zs if _beside(region, z)]),
            sha256=bytes2hex(SHA.sha256(gds)),
            gds=Base64.base64encode(gds)
        )
    )
    open(io -> JSON.json(io, record; pretty=true), path, "w")
    return path
end

_technology_strings(target::SolidModelTarget) = Dict{String, String}(
    string(k) => repr(v) for (k, v) in pairs(target.technology.parameters)
)

# The target's operations and layer roles, which shape the 3D model beyond its layout and
# technology, as strings: its postrendering operations and the post-fragment operations of
# its rendering options, but those of a substructuring region (see `with_region`), and the
# layers it bounds, extrudes into the substrate, renders by level or as wave ports, indexes
# or ignores. A function is told by its name, so that the strings compare across sessions of
# the same code.
function _target_operations(target::SolidModelTarget)
    postrender = collect(target.postrenderer)
    post_fragment = collect(get(target.rendering_options, :post_fragment_ops, []))
    # A region's operations all act on its box's group, which adds the box.
    boxes = Set(op[1] for op in postrender if op[2] === SolidModels._add_region_box!)
    describe(x) = x isa Function ? string(nameof(x)) : repr(x)
    operations = String[]
    for (phase, ops) in (("postrender", postrender), ("post_fragment", post_fragment))
        for op in ops
            op[1] in boxes && continue
            push!(operations, "$phase: " * join(map(describe, op), ", "))
        end
    end
    for field in (
        :bounding_layers,
        :substrate_layers,
        :levelwise_layers,
        :wave_port_layers,
        :indexed_layers,
        :ignored_layers
    )
        push!(operations, "$field: " * repr(getfield(target, field)))
    end
    return operations
end

# Options of a solid-model render that select entity styles (such as `simulation=true`), which
# a 2D render of the layout must share to give the same geometry.
_entity_options(target::SolidModelTarget) = (;
    (
        k => v for (k, v) in pairs(target.rendering_options) if
        DeviceLayout.is_render_kwarg(k) && k != :map_meta
    )...
)

# The flattened layout of `sch`, its target's indexed layers indexed as `render!` indexes them,
# so that the layout has the group names (such as `port_1`) of the rendered model.
function _flat_layout(sch::Schematic, target::SolidModelTarget)
    for ly in indexed_layers(target)
        haskey(sch.index_dict, ly) || index_layer!(sch, ly)
    end
    return flatten(sch.coordinate_system)
end

# The z of the elements of each group of 2D entities of the flattened layout `flat` that
# `target` renders (by the group name of the entity's metadata), in μm.
function _layer_zs(flat, target::SolidModelTarget)
    groupname = _map_meta_fn(target)
    zs = Dict{String, Vector{Float64}}()
    for (el, m) in zip(DeviceLayout.elements(flat), DeviceLayout.element_metadata(flat))
        n = groupname(m)
        (_is_1d(el) || isnothing(n)) && continue
        push!(get!(zs, n, Float64[]), ustrip(μm, layer_z(target, m)))
    end
    return zs
end

# Whether the elements at `zs` are all above or below the region's box.
function _beside(region::SolidModels.SubstructuringRegion, zs)
    z1, z2 = region.box[3], region.box[6]
    return all(z -> !(z1 <= z <= z2), zs)
end

# The bytes of a GDS file of the flattened layout `flat`, each group of 2D entities `target`
# renders on the GDS layer `layers` gives it (groups without one left out).
function _layout_gds(flat, target::SolidModelTarget, layers)
    groupname = _map_meta_fn(target)
    cell = Cell("layout", nm)
    options = _entity_options(target)
    for (el, m) in zip(DeviceLayout.elements(flat), DeviceLayout.element_metadata(flat))
        _is_1d(el) && continue
        n = groupname(m)
        (isnothing(n) || !haskey(layers, n)) && continue
        render!(cell, el, GDSMeta(layers[n], 0); options...)
    end
    return mktempdir() do dir
        file = joinpath(dir, "layout.gds")
        save(file, cell)
        return read(file)
    end
end

# The layout cell of the bytes of a GDS file of `_layout_gds`.
function _load_layout(gds::Vector{UInt8})
    return mktempdir() do dir
        file = joinpath(dir, "layout.gds")
        write(file, gds)
        return load(file)["layout"]
    end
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
  - The target's operations and layer roles (its `postrender_ops`, the `post_fragment_ops`
    of its rendering options, its bounding, substrate, levelwise, wave port, indexed and
    ignored layers), which shape the environment's 3D geometry beyond the layout, such as a
    bridge's height. A difference is a warning, not an error: the operations are compared as
    strings, which a function defined anew can change without changing the geometry, and
    which an argument read from elsewhere can leave unchanged when the geometry changes.

Anything else inside the region may change, new layers included. Parts of `SolidModelComponent`s
outside the region are not compared. (Γ's geometric order is the interface file's, at which
[`SolidModels.mesh_against_interface!`](@ref) meshes.) Like `render!`, it indexes the target's
indexed layers of `sch` (`SchematicDrivenLayout.index_layer!`), so that the layout's groups
are the rendered model's (such as `port_1`). A record written by another version of
DeviceLayout can differ by changes of curve discretization or clipping, which the error then
notes.

`render!(sm, sch, with_region(target, record))` runs this check before rendering, unless
`check_design=false`.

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
    flat = _flat_layout(sch, target)
    zs = _layer_zs(flat, target)
    layers = copy(record.layout_layers)
    for n in sort!(collect(setdiff(keys(zs), keys(layers))))
        layers[n] = maximum(values(layers); init=0) + 1
    end
    current = _load_layout(_layout_gds(flat, target, layers))
    offline = _load_layout(record.layout)

    x1, y1, _, x2, y2, _ = record.region.box
    band = ustrip(μm, 10atol)
    inner = Rectangle(Point(x1 + band, y1 + band)μm, Point(x2 - band, y2 - band)μm)
    names = Dict(v => k for (k, v) in layers)
    for (meta, xor) in
        sort!(collect(xor2d_layerwise(offline, current)); by=p -> gdslayer(p[1]))
        n = names[gdslayer(meta)]
        # A layer all above or below the region is the environment's everywhere: as the
        # redesign's elements tell, or the record for a layer the redesign no longer has.
        beside = haskey(zs, n) ? _beside(record.region, zs[n]) : n in record.layout_beside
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
    _warn_operations(record, target)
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

# Warn if the target's operations (see `_target_operations`) differ from the record's.
function _warn_operations(record::DesignRecord, target::SolidModelTarget)
    operations = _target_operations(target)
    operations == record.operations && return nothing
    lines = [
        ["  - offline only: $op" for op in setdiff(record.operations, operations)]
        ["  - redesign only: $op" for op in setdiff(operations, record.operations)]
    ]
    isempty(lines) && push!(lines, "  - the same operations, in another order")
    @warn "The target's operations differ from those of the offline design of the " *
          "substructuring region \"$(record.region.name)\". The layout does not show such " *
          "a change: if it changes the environment's geometry (such as the height of a " *
          "bridge outside the region), rerun the offline run.\n" *
          join(lines, "\n")
    return nothing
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
