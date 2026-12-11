# Substructuring splits a region off a solid model. A solver condenses the rest of the model,
# the environment, onto the interface Γ between them once, and then solves redesigns of the
# region alone, meshed against Γ as the solver discretized it.

"""
    SubstructuringRegion(r::Rectangle, z; margin=zero(r.ll.x), name="region",
                         interface_meshsize=0)

A box-shaped region of a solid model that a substructured simulation solves alone, against the
rest of the model (the environment) condensed onto the interface Γ between them.

The box is the rectangle `r`, enlarged by `margin` on each side, over `z = (zmin, zmax)`.
Lengths without units are in μm. The box's faces inside the rendered volume are Γ, and its faces
on the rendered volume's boundary are the region's part of that boundary. A box reaching past
the rendered volume is clipped to it, at the cost of an intersection of the whole model.

The box may not cut through a structured extrusion (`extrude_z!` with `num_elements` and
`recombine`), whose pieces gmsh cannot mesh, but may run along its sides, which make faces of Γ
of quadrilaterals.

`name` prefixes the groups of the region's entities (see [`SolidModels.region_group`](@ref)).
A positive `interface_meshsize` bounds the mesh size on the box's faces, which sets the number
of unknowns on Γ and so the size of the condensed model; otherwise, Γ's mesh follows the
model's mesh sizes there.

!!! warning "Experimental API"

    Substructuring, from `SubstructuringRegion` to the meshing of a redesigned region against
    Γ, is experimental and may change in minor versions.
"""
struct SubstructuringRegion
    name::String
    box::NTuple{6, Float64}
    interface_meshsize::Float64
end

function SubstructuringRegion(
    r::DeviceLayout.Rectangle,
    z;
    margin=zero(r.ll.x),
    name="region",
    interface_meshsize=0
)
    length(z) == 2 && z[1] < z[2] ||
        throw(ArgumentError("z = $z must be a range (zmin, zmax) with zmin < zmax"))
    m = _stp_float(margin)
    box = (
        _stp_float(r.ll.x) - m,
        _stp_float(r.ll.y) - m,
        _stp_float(z[1]),
        _stp_float(r.ur.x) + m,
        _stp_float(r.ur.y) + m,
        _stp_float(z[2])
    )
    box[1] < box[4] && box[2] < box[5] ||
        throw(ArgumentError("the region's rectangle with margin $margin is empty"))
    (isempty(name) || occursin('/', name)) &&
        throw(ArgumentError("the region's name \"$name\" must be nonempty, without '/'"))
    return SubstructuringRegion(name, box, _stp_float(interface_meshsize))
end

"""
    region_group(region::SubstructuringRegion, groupname)

The name of the group of the entities of group `groupname` inside `region`,
`"\$(region.name)/\$groupname"`.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
region_group(region::SubstructuringRegion, groupname) = string(region.name, "/", groupname)

_isregion_group(region::SubstructuringRegion, groupname) =
    startswith(groupname, region.name * "/")
_region_box_group(region::SubstructuringRegion) = string("_", region.name, "_box")

"""
    substructuring_ops(region::SubstructuringRegion; redesign=false)
        -> (; postrender, post_fragment)

The rendering operations that split `region` off a solid model. `postrender` adds the region's
box, to run after the operations whose results it splits and before the global fragmentation
(`render!`'s `postrender_ops`). `post_fragment` splits every group of dimension 2 and 3 into
its part outside the region, which keeps the group's name, and its part inside, the group
[`SolidModels.region_group`](@ref)`(region, name)`, and removes the box's group (`render!`'s
`post_fragment_ops`). A group with no part outside the region is removed.

With `redesign=true`, for a redesign of the region, `post_fragment` first removes the
entities outside the box, so that every group is the region's. The global fragmentation has
made the model conformal with the box, so its volumes, the entities on their boundaries and
those they embed (such as a bridge's deck) are the region's, and keep their tags and their
groups.

A volume is inside the region if it is a fragment of the box. A surface is inside if all the
volumes it bounds are, or, if it bounds none (a surface embedded in a volume, such as a
bridge's deck), if a volume inside embeds it. So Γ's faces, between a volume inside and one
outside, are outside, and a surface in two groups goes to the same side in both.

`SchematicDrivenLayout.with_region` adds these operations to a `SolidModelTarget`.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function substructuring_ops(region::SubstructuringRegion; redesign=false)
    box = _region_box_group(region)
    split = (box, _split_by_region!, (region,))
    post_fragment = redesign ? [(box, _remove_outside_region!, (region,)), split] : [split]
    return (; postrender=[(box, _add_region_box!, (region,))], post_fragment)
end

# Remove the entities outside the region's box, after the global fragmentation: those not in
# the closure of the box's volumes and of the entities they embed. No Boolean operation: the
# entities kept keep their tags, and so their groups, and groups left without entities are
# removed. Returns the box's volumes.
function _remove_outside_region!(sm::SolidModel, region::SubstructuringRegion)
    box = _region_box_group(region)
    hasgroup(sm, box, 3) || error(
        "the box of the substructuring region \"$(region.name)\" is not in the model: " *
        "add its postrender operation (see `SolidModels.substructuring_ops`)"
    )
    keep = Set{Tuple{Int32, Int32}}()
    stack = Tuple{Int32, Int32}[dimtags(sm[box, 3])...]
    while !isempty(stack)
        dt = pop!(stack)
        (dt in keep) && continue
        push!(keep, dt)
        dt[1] == 0 && continue
        append!(stack, _below(dt))
        append!(
            stack,
            Tuple{Int32, Int32}[(d, t) for (d, t) in gmsh.model.mesh.getEmbedded(dt...)]
        )
    end
    for dim = 3:-1:0
        outside = [dt for dt in kernel(sm).getEntities(dim) if !(dt in keep)]
        isempty(outside) || kernel(sm).remove(outside, false)
    end
    _synchronize!(sm)
    for dim = 0:3, pg in collect(values(dimgroupdict(sm, dim)))
        isempty(entitytags(pg)) && remove_group!(pg; remove_entities=false)
    end
    return dimtags(sm[box, 3])
end

function _add_region_box!(sm::SolidModel, region::SubstructuringRegion)
    x1, y1, z1, x2, y2, z2 = region.box
    tag = kernel(sm).addBox(x1, y1, z1, x2 - x1, y2 - y1, z2 - z1)
    h = region.interface_meshsize
    if h > 0
        # Control points on the box's faces, at most `h` apart, bound the mesh size there.
        n(a, b) = max(1, ceil(Int, (b - a) / h))
        grid(a, b) = range(a, b; length=n(a, b) + 1)
        points = SVector{3, Float64}[]
        for x in grid(x1, x2), y in grid(y1, y2), z in (z1, z2)
            push!(points, SVector(x, y, z))
        end
        for x in grid(x1, x2), z in grid(z1, z2), y in (y1, y2)
            push!(points, SVector(x, y, z))
        end
        for y in grid(y1, y2), z in grid(z1, z2), x in (x1, x2)
            push!(points, SVector(x, y, z))
        end
        add_mesh_size_point(points; h=h)
        finalize_size_fields!()
    end
    return [(3, tag)]
end

function _split_by_region!(sm::SolidModel, region::SubstructuringRegion)
    box = _region_box_group(region)
    hasgroup(sm, box, 3) || error(
        "the box of the substructuring region \"$(region.name)\" is not in the model: " *
        "add its postrender operation (see `SolidModels.substructuring_ops`)"
    )
    inside = Set(dimtags(sm[box, 3]))
    remove_group!(sm[box, 3]; remove_entities=false)
    embedded = Set{Tuple{Int32, Int32}}(
        (d, t) for v in inside for (d, t) in gmsh.model.mesh.getEmbedded(v...)
    )
    function isinside(dt)
        dt[1] == 3 && return dt in inside
        up = gmsh.model.getAdjacencies(dt...)[1]
        return isempty(up) ? dt in embedded : all(v -> (Int32(3), v) in inside, up)
    end
    for dim in (3, 2), groupname in collect(keys(dimgroupdict(sm, dim)))
        _isregion_group(region, groupname) && continue
        ents = dimtags(sm[groupname, dim])
        ins = filter(isinside, ents)
        isempty(ins) && continue
        outs = filter(!isinside, ents)
        sm[region_group(region, groupname)] = ins
        if isempty(outs)
            remove_group!(sm[groupname, dim]; remove_entities=false)
        else
            sm[groupname] = outs
        end
    end
    return Tuple{Int32, Int32}[]
end

"""
    interface_faces(sm::SolidModel, region::SubstructuringRegion)

The faces of Γ in `sm`, rendered with `region` split off: those between a volume in a group of
the region ([`SolidModels.region_group`](@ref)) and a volume outside the region.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function interface_faces(sm::SolidModel, region::SubstructuringRegion)
    gmsh.model.set_current(name(sm))
    inside = Set{Int32}(
        t for
        (groupname, pg) in dimgroupdict(sm, 3) if _isregion_group(region, groupname) for
        (_, t) in dimtags(pg)
    )
    isempty(inside) && error(
        "the model has no volume in a group of the substructuring region \"$(region.name)\""
    )
    faces = Tuple{Int32, Int32}[]
    for (_, s) in kernel(sm).getEntities(2)
        up = gmsh.model.getAdjacencies(2, s)[1]
        length(up) == 2 && count(in(inside), up) == 1 && push!(faces, (2, s))
    end
    return faces
end

"""
    substructuring_cost(sm::SolidModel, region::SubstructuringRegion; order=1, nodal=false,
                        uniform_levels=0)

The size of the interface Γ between `region` and the rest of `sm` once meshed, and of a
condensed model on it, as a `NamedTuple`:

  - `faces`, the number of Γ's CAD faces, and `area`, their area (in μm²);
  - `triangles`, `quadrilaterals`, `edges` and `vertices` of Γ's mesh;
  - `unknowns`, the unknowns of a finite element space on Γ: Nédélec elements of order
    `order` (as for electromagnetic and magnetostatic problems), or nodal elements with
    `nodal=true` (as for electrostatic problems), on the mesh refined uniformly
    `uniform_levels` times;
  - `bytes`, the size of a dense matrix on these unknowns (its lower triangle, in complex
    double precision), as a condensed model stores for each frequency;
  - `online_bytes`, the size of a full dense matrix on these unknowns (in complex double
    precision), of which a run on the region alone holds a few at each frequency (the
    condensed environment, the region's Schur complement, and the factors of their sum), to
    size its resources.

The unknowns are an upper bound: the solver eliminates those of Dirichlet boundaries on Γ. If
`sm`'s surfaces are not meshed yet, they are first (`gmsh.model.mesh.generate(2)`), which a
volume mesh generated afterwards reuses.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function substructuring_cost(
    sm::SolidModel,
    region::SubstructuringRegion;
    order=1,
    nodal=false,
    uniform_levels=0
)
    faces = interface_faces(sm, region)
    if any(f -> isempty(gmsh.model.mesh.getElements(f...)[1]), faces)
        gmsh.model.mesh.generate(2)
    end
    triangles, quadrilaterals = 0, 0
    edges = Set{Tuple{UInt, UInt}}()
    vertices = Set{UInt}()
    for f in faces
        types, _, conn = gmsh.model.mesh.getElements(f...)
        for (type, nodes) in zip(types, conn)
            properties = gmsh.model.mesh.getElementProperties(type)
            npe, nv = properties[4], properties[6]  # nodes, and corners, per element
            if nv == 3
                triangles += length(nodes) ÷ npe
            else
                quadrilaterals += length(nodes) ÷ npe
            end
            for i = 1:npe:length(nodes)
                corners = nodes[i:(i + nv - 1)]
                union!(vertices, corners)
                for j = 1:nv
                    a, b = corners[j], corners[mod1(j + 1, nv)]
                    push!(edges, minmax(a, b))
                end
            end
        end
    end
    nt, nq, ne, nv = triangles, quadrilaterals, length(edges), length(vertices)
    for _ = 1:uniform_levels
        nt, nq, ne, nv = 4nt, 4nq, 2ne + 3nt + 4nq, nv + ne + nq
    end
    p = order
    unknowns =
        nodal ? nv + (p - 1) * ne + (p - 1) * (p - 2) ÷ 2 * nt + (p - 1)^2 * nq :
        p * ne + p * (p - 1) * nt + 2p * (p - 1) * nq
    return (;
        faces=length(faces),
        area=sum(f -> kernel(sm).getMass(f...), faces; init=0.0),
        triangles,
        quadrilaterals,
        edges=length(edges),
        vertices=length(vertices),
        unknowns,
        bytes=16 * unknowns * (unknowns + 1) ÷ 2,
        online_bytes=16 * unknowns^2
    )
end

"""
    interface_group(region::SubstructuringRegion)

The name of the group of Γ's faces in a redesign of `region`, which
[`SolidModels.mesh_against_interface!`](@ref) creates: `region_group(region, "interface")`.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
interface_group(region::SubstructuringRegion) = region_group(region, "interface")

"""
    substructuring_attributes(sm::SolidModel, region::SubstructuringRegion;
                              environment=SolidModels.physical_group_tags(sm))
    substructuring_attributes(sm::SolidModel, record::SchematicDrivenLayout.DesignRecord)

The tags of `sm`'s groups on both sides of `region`'s interface Γ, to write a solver's
configuration for the offline model or a redesign with one function, as a `NamedTuple`:

  - `groups`: a `Dict` from each group's name, without the region's prefix, to its tags, the
    part outside the region first, then the part inside, either of them possibly absent
    (`"metal" => [5, 12]`, `"port_1" => [7]`). A configuration written for the model without
    a region with [`SolidModels.attributes`](@ref), `"Attributes" => [attributes(sm)["metal"]]`,
    takes `"Attributes" => groups["metal"]`. As in `attributes`, a name of groups of several
    dimensions takes the tags of the highest.
  - `region`, `environment`: the tags of the volumes inside the region and outside it
    (Palace's `"Region"` and `"Environment"` attributes), new volumes of a redesign included.
  - `interface`: the tag of Γ's faces ([`SolidModels.interface_group`](@ref)) in a redesign
    meshed against Γ, else `nothing`.

The offline model, rendered with `region` split off, holds both sides. A redesign holds the
region's groups only: the groups outside the region are those of `environment`, the offline
model's tags, which the method with a design record takes from the record. Call it after
[`SolidModels.mesh_against_interface!`](@ref), which numbers a redesign's new groups above
Γ's tag.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function substructuring_attributes(
    sm::SolidModel,
    region::SubstructuringRegion;
    environment=physical_group_tags(sm)
)
    gamma = interface_group(region)
    tags = physical_group_tags(sm)
    prefix = region.name * "/"
    by_dim = Dict{Tuple{String, Int}, Vector{Int}}()
    for ((name, dim), tag) in sort!(collect(environment))
        _isregion_group(region, name) || push!(get!(by_dim, (name, dim), Int[]), tag)
    end
    for ((name, dim), tag) in sort!(collect(tags))
        (_isregion_group(region, name) && name != gamma) || continue
        push!(get!(by_dim, (String(chopprefix(name, prefix)), dim), Int[]), tag)
    end
    groups = Dict{String, Vector{Int}}()
    for ((name, _), ts) in sort!(collect(by_dim); by=p -> p[1][2])
        groups[name] = ts
    end
    volumes(table, inside) = sort!([
        tag for ((name, dim), tag) in table if
        dim == 3 && _isregion_group(region, name) == inside
    ])
    return (;
        groups,
        region=volumes(tags, true),
        environment=volumes(environment, false),
        interface=get(tags, (gamma, 2), nothing)
    )
end

# Palace's interface file: a Gmsh 2.2 ASCII mesh of Γ's faces, all of one physical tag, with
# a `$PalaceInterface` section of `key value` lines (version, geometric_order, order,
# length_unit), in Palace's order: its nodes numbered by their coordinates, each face from
# its least corner and the faces by their corners, which the mesh against it follows.
function _read_interface(path::AbstractString)
    header = Dict{String, String}()
    nodes = Dict{Int, NTuple{3, Float64}}()
    elements = Tuple{Int, Vector{Int}}[]  # (Gmsh element type, node numbers)
    attributes = Set{Int}()
    open(path) do io
        while !eof(io)
            line = strip(readline(io))
            if line == "\$MeshFormat"
                format = split(readline(io))
                (format[1] == "2.2" && format[2] == "0") || error(
                    "the interface file $path is not an ASCII Gmsh 2.2 mesh, as Palace writes"
                )
            elseif line == "\$PalaceInterface"
                while (line = strip(readline(io))) != "\$EndPalaceInterface"
                    key, value = split(line; limit=2)
                    header[key] = strip(value)
                end
            elseif line == "\$Nodes"
                for _ = 1:parse(Int, readline(io))
                    n, x, y, z = split(readline(io))
                    nodes[parse(Int, n)] = parse.(Float64, (x, y, z))
                end
            elseif line == "\$Elements"
                for _ = 1:parse(Int, readline(io))
                    fields = parse.(Int, split(readline(io)))
                    ntags = fields[3]
                    push!(attributes, fields[4])
                    push!(elements, (fields[2], fields[(4 + ntags):end]))
                end
            end
        end
    end
    haskey(header, "version") ||
        error("the interface file $path has no \$PalaceInterface section, as Palace writes")
    length(attributes) == 1 ||
        error("the faces of the interface file $path are not of one physical tag")
    numbers = sort!(collect(keys(nodes)))
    index = Dict(t => i for (i, t) in enumerate(numbers))
    return (;
        version=parse(Int, header["version"]),
        geometric_order=parse(Int, header["geometric_order"]),
        length_unit=parse(Float64, header["length_unit"]),
        attribute=only(attributes),
        nodes=[nodes[t] for t in numbers],
        elements=[(type, [index[t] for t in conn]) for (type, conn) in elements]
    )
end

# The nodes of a face of `n` corners, oriented the other way from the same first corner.
function _reversed(nodes, n)
    corners = [nodes[1]; reverse(nodes[2:n])]
    length(nodes) == n && return corners
    mids = nodes[(n + 1):(2n)]  # of the edges (1, 2), (2, 3), ..., (n, 1)
    return [corners; mids[n]; reverse(mids[1:(n - 1)]); nodes[(2n + 1):end]]
end

# The tolerance (in μm) within which a node of the interface file is on an entity of the model,
# or is a node of the model's mesh.
const _INTERFACE_TOL = 1e-6

# A function giving the node of the interface file among `nodes` nearest to a point, within
# the tolerance, or `nothing`. Nodes are matched by their distance rather than by their
# coordinates rounded on a grid, on either side of whose lines two copies of a node that
# differ by rounding could fall.
function _node_finder(nodes, coords)
    isempty(nodes) && return _ -> nothing
    tree = KDTree(reduce(hcat, [collect(coords(t)) for t in nodes]))
    return x -> begin
        i, d = nn(tree, collect(Float64, x))
        return d <= _INTERFACE_TOL ? nodes[i] : nothing
    end
end

_below(dt) =
    [(dt[1] - 1, abs(t)) for (_, t) in gmsh.model.getBoundary([dt], false, false, false)]

# Whether the point `x` is on the entity `dt`, of bounding box `box`, within the tolerance: its
# closest point on the entity's (untrimmed) curve or surface is within it, and a face holds it.
function _on_entity(dt, box, x)
    tol = 10 * _INTERFACE_TOL
    all(box[i] - tol <= x[i] <= box[i + 3] + tol for i = 1:3) || return false
    dt[1] == 0 && return sum(abs2, gmsh.model.getValue(0, dt[2], Float64[]) .- x) <= tol^2
    c, _ = gmsh.model.getClosestPoint(dt..., collect(x))
    sum(abs2, c .- x) <= tol^2 || return false
    return dt[1] != 2 || gmsh.model.isInside(dt..., collect(x)) == 1
end

"""
    mesh_against_interface!(sm::SolidModel, region::SubstructuringRegion, path;
                            group_tags=SolidModels.physical_group_tags(sm))
    mesh_against_interface!(sm::SolidModel, record::SchematicDrivenLayout.DesignRecord, path)

Mesh `sm`, a redesign of `region` rendered with
`SchematicDrivenLayout.with_region(target, record)`, against Γ as Palace discretized it, from
its interface file `path` (`environment_interface.msh` among the offline run's outputs, in
μm, as the model is), and add the group of Γ's faces,
[`SolidModels.interface_group`](@ref)`(region)`, with the file's tag.

The groups of `group_tags` (with a record, the offline model's) keep their tags, and the
others, groups the offline model lacks, are numbered above Γ's tag: Palace gives the boundary
attributes it generates itself (at material interfaces, then Γ's) the numbers above the
offline mesh's, and a boundary condition on a new group must not apply to the collar's faces
of these attributes. So write the solver's configuration of a redesign after meshing it
against Γ, from [`SolidModels.substructuring_attributes`](@ref)`(sm, record)`, which also
gives the tags of the groups outside the region.

Γ's CAD faces are the faces of the model's boundary that the file's faces lie on. Γ's
points, curves and faces get the file's nodes, and each curve the edges of the file's faces
along it: the curves bounding Γ's faces, and those a face embeds, where a feature crosses Γ
away from its faces' edges (such as a bridge's deck). The model is meshed against them, at
the geometric order of the file, so that Γ comes out as in the file, its second-order nodes
included, in the file's order, and each face oriented as its CAD face. The order is the
file's whatever `SolidModels.mesh_order()`, which is left unchanged, with a message if it
differs: the online run needs the file's. Γ's mesh comes first, so a model that has a mesh
already is rejected. Γ's faces are triangles or quadrilaterals (the sides of a structured
extrusion, along which Γ may run), against which the volume mesh has pyramids.

Returns `(; faces, triangles, quadrilaterals)`: Γ's CAD faces, and its numbers of triangles
and quadrilaterals.

Errors name the position of a mismatch: a face of the file on no face of the model's
boundary, an edge of the file's faces on no curve of Γ (so a face of Γ the file's faces do
not cover), or a curve of Γ that the file's faces do not meet along (Γ's geometry, or a
feature crossing or touching Γ, differs from the offline run's).

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function mesh_against_interface!(
    sm::SolidModel,
    region::SubstructuringRegion,
    path::AbstractString;
    group_tags=physical_group_tags(sm)
)
    gmsh.model.set_current(name(sm))
    # Γ's curves are meshed first: a mesh cleared from the model would leave gmsh's state of
    # its curves, to which the imposed curve meshes do not conform.
    isempty(gmsh.model.mesh.getNodes(-1, -1, false, false)[1]) || error(
        "the model has a mesh already: `mesh_against_interface!` meshes a redesign that has " *
        "none, imposing Γ's mesh first (render the redesign again)"
    )
    iface = _read_interface(path)
    gamma = interface_group(region)
    order, ncorners = _check_interface(iface, path, group_tags, gamma)
    coords(t) = iface.nodes[t]
    elements = [nodes for (_, nodes) in iface.elements]
    face_of = _interface_cad_faces(sm, elements, ncorners, coords, path)
    _orient_as_cad_faces!(elements, ncorners, face_of, coords)
    faces = unique(face_of)
    curves, points = _interface_entities(faces)
    box = Dict(e => gmsh.model.getBoundingBox(e...) for e in [curves; points])
    owner = _interface_owners(elements, ncorners, face_of, [points; curves], box, coords)
    lines = _interface_lines(
        faces,
        curves,
        elements,
        ncorners,
        face_of,
        owner,
        order,
        box,
        coords,
        path
    )
    _mesh_against!(
        faces,
        curves,
        points,
        lines,
        owner,
        elements,
        ncorners,
        face_of,
        order,
        coords
    )
    sm[gamma] = faces
    pinned = Dict{Tuple{String, Int}, Int}(
        (String(n), Int(d)) => t for ((n, d), t) in group_tags
    )
    pinned[(gamma, 2)] = iface.attribute
    reindex_physical_groups!(sm; group_tags=pinned)
    return (;
        faces,
        triangles=count(==(3), ncorners),
        quadrilaterals=count(==(4), ncorners)
    )
end

_position(x) = round.(x, digits=3)

# Check the interface file for the model: its version, length unit, geometric order and
# faces, and Γ's tag against the groups. Returns the geometric order and the corners of each
# face.
function _check_interface(iface, path, group_tags, gamma)
    iface.version == 1 ||
        error("the interface file $path is of version $(iface.version), not 1")
    isapprox(iface.length_unit, 1e-6; rtol=1e-9) || error(
        "the interface file $path is in units of $(iface.length_unit) m, not of μm as the model"
    )
    order = iface.geometric_order
    order in (1, 2) ||
        error("Γ in the interface file $path is of geometric order $order, not 1 or 2")
    order == round(Int, mesh_order()) || @info "mesh_against_interface!: meshing at " *
          "geometric order $order, Γ's in the interface file $path, rather than at " *
          "`SolidModels.mesh_order()` = $(round(Int, mesh_order()))"
    # Gmsh's types of the file's triangles and quadrilaterals, by geometric order
    types = order == 1 ? Dict(2 => 3, 3 => 4) : Dict(9 => 3, 10 => 4)
    all(e -> haskey(types, e[1]), iface.elements) || error(
        "the faces of the interface file $path are not all triangles or quadrilaterals of " *
        "geometric order $order"
    )
    for ((groupname, dim), tag) in group_tags
        dim == 2 &&
            groupname != gamma &&
            tag == iface.attribute &&
            error(
                "the tag $(iface.attribute) of Γ's faces in $path is that of the group " *
                "$groupname: the interface file is not of the offline model of these groups"
            )
    end
    return order, [types[type] for (type, _) in iface.elements]
end

# Γ's CAD face of each of the file's faces: the face of the model's boundary its center lies
# on.
function _interface_cad_faces(sm, elements, ncorners, coords, path)
    boundary = [
        (Int32(2), s) for (_, s) in kernel(sm).getEntities(2) if
        length(gmsh.model.getAdjacencies(2, s)[1]) == 1
    ]
    box = Dict(e => gmsh.model.getBoundingBox(e...) for e in boundary)
    return map(eachindex(elements)) do i
        c = Tuple(
            sum(collect(coords(t)) for t in elements[i][1:ncorners[i]]) ./ ncorners[i]
        )
        k = findfirst(f -> _on_entity(f, box[f], c), boundary)
        isnothing(k) && error(
            "Γ's face at $(_position(c)) μm in $path is on no face of the region's " *
            "boundary: the region's geometry at Γ differs from that of the offline run"
        )
        return boundary[k]
    end
end

# Orient each of the file's faces as its CAD face, along its normal.
function _orient_as_cad_faces!(elements, ncorners, face_of, coords)
    for i in eachindex(elements)
        a, b, c = (collect(coords(t)) for t in elements[i][1:3])
        uv = gmsh.model.getParametrization(face_of[i]..., (a .+ b .+ c) ./ 3)
        normal = gmsh.model.getNormal(face_of[i][2], uv)
        dot(cross(b .- a, c .- a), normal) < 0 &&
            (elements[i] = _reversed(elements[i], ncorners[i]))
    end
end

# The curves embedded in a face (where a feature crosses it away from its edges).
_embedded_curves(f) =
    Tuple{Int32, Int32}[(d, t) for (d, t) in gmsh.model.mesh.getEmbedded(f...) if d == 1]

# The curves and points of Γ's faces: those bounding them and those they embed, with the
# points of these curves, and the points they embed.
function _interface_entities(faces)
    curves = unique(
        [
            [c for f in faces for c in _below(f)]
            [c for f in faces for c in _embedded_curves(f)]
        ]
    )
    embedded_points = Tuple{Int32, Int32}[
        (d, t) for f in faces for (d, t) in gmsh.model.mesh.getEmbedded(f...) if d == 0
    ]
    points = unique([[p for c in curves for p in _below(c)]; embedded_points])
    return curves, points
end

# The entity of each of the file's corners: the first of `entities` (points, then curves)
# that holds it, or else its CAD face.
function _interface_owners(elements, ncorners, face_of, entities, box, coords)
    owner = Dict{Int, Tuple{Int32, Int32}}()
    corners = unique(t for i in eachindex(elements) for t in elements[i][1:ncorners[i]])
    for e in entities, t in corners
        haskey(owner, t) || (_on_entity(e, box[e], coords(t)) && (owner[t] = e))
    end
    for i in eachindex(elements), t in elements[i][1:ncorners[i]]
        haskey(owner, t) || (owner[t] = face_of[i])
    end
    return owner
end

# Each curve's mesh: the edges of the file's faces along it. A curve bounding a CAD face
# holds edges of only one face of the file on it (the boundary of its patch of faces): of
# the curves of the CAD face that hold an edge's ends, the nearest to its middle. A curve
# the CAD face embeds holds edges of two of its faces, whose ends and middle are on it. An
# edge of one face on no curve, or a curve with none, is a face of Γ the file's faces do not
# cover exactly.
function _interface_lines(
    faces,
    curves,
    elements,
    ncorners,
    face_of,
    owner,
    order,
    box,
    coords,
    path
)
    lines = Dict{Tuple{Int32, Int32}, Set{Tuple{Int, Int}}}()
    for f in faces
        bounding, embedded = _below(f), _embedded_curves(f)
        closure = Dict(c => Set([c; _below(c)]) for c in [bounding; embedded])
        count = Dict{Tuple{Int, Int}, Int}()
        middle = Dict{Tuple{Int, Int}, NTuple{3, Float64}}()
        for i in eachindex(elements)
            face_of[i] == f || continue
            for (a, b, m) in _element_edges(ncorners[i])
                edge = minmax(elements[i][a], elements[i][b])
                count[edge] = get(count, edge, 0) + 1
                middle[edge] =
                    order == 2 ? coords(elements[i][m]) :
                    Tuple((collect(coords(elements[i][a])) .+ coords(elements[i][b])) ./ 2)
            end
        end
        for (edge, n) in count
            if n > 1
                k = findfirst(
                    c ->
                        all(t -> owner[t] in closure[c], edge) &&
                            _on_entity(c, box[c], middle[edge]),
                    embedded
                )
                isnothing(k) ||
                    push!(get!(lines, embedded[k], Set{Tuple{Int, Int}}()), edge)
                continue
            end
            holding = [c for c in bounding if all(t -> owner[t] in closure[c], edge)]
            isempty(holding) && error(
                "Γ's edge at $(_position(middle[edge])) μm in $path is on no curve of " *
                "Γ's face: the region's geometry at Γ differs from that of the offline run"
            )
            distance(c) = sum(
                abs2,
                gmsh.model.getClosestPoint(c..., collect(middle[edge]))[1] .- middle[edge]
            )
            push!(get!(lines, argmin(distance, holding), Set{Tuple{Int, Int}}()), edge)
        end
    end
    for c in curves
        haskey(lines, c) && continue
        x = gmsh.model.getValue(c..., [sum(gmsh.model.getParametrizationBounds(c...)) / 2])
        error(
            "Γ's curve at $(_position(x)) μm meets no face of the interface file $path " *
            "along it: a feature crossing Γ, or touching it, differs from the offline run's"
        )
    end
    return lines
end

# Mesh the model against Γ: its points and curves get the file's nodes and edges, its faces
# the file's faces, and the rest is meshed against them, at the file's geometric order.
function _mesh_against!(
    faces,
    curves,
    points,
    lines,
    owner,
    elements,
    ncorners,
    face_of,
    order,
    coords
)
    corners_of(i) = elements[i][1:ncorners[i]]
    options = Dict(
        k => get_gmsh_number(k) for
        k in ("Mesh.ElementOrder", "Mesh.MeshOnlyEmpty", "Mesh.SecondOrderIncomplete")
    )
    try
        set_gmsh_option("Mesh.ElementOrder", 1)
        set_gmsh_option("Mesh.MeshOnlyEmpty", 1)
        # Complete second-order elements, as Palace's (9 nodes on a quadrilateral)
        set_gmsh_option("Mesh.SecondOrderIncomplete", 0)
        tags = Dict{Int, Int}()
        _add_interface_nodes!(tags, owner, coords, (0, 1))
        for (c, edges) in lines
            gmsh.model.mesh.addElementsByType(
                c[2],
                1,
                Int[],
                [tags[t] for e in edges for t in e]
            )
        end
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.clear(faces)
        # Meshing can renumber the nodes of the curves: their tags as they are now.
        on_curves = _node_finder([t for (t, e) in owner if e[1] < 2], coords)
        empty!(tags)
        for e in [curves; points]
            nodetags, xyz, _ = gmsh.model.mesh.getNodes(e..., true)
            for i in eachindex(nodetags)
                t = on_curves(xyz[(3i - 2):(3i)])
                isnothing(t) || (tags[t] = Int(nodetags[i]))
            end
        end
        _add_interface_nodes!(tags, owner, coords, (2,))
        for f in faces, (type, nv) in ((2, 3), (3, 4))  # first-order triangles, quadrilaterals
            nodes = [
                tags[t] for
                i in eachindex(elements) if face_of[i] == f && ncorners[i] == nv for
                t in corners_of(i)
            ]
            isempty(nodes) || gmsh.model.mesh.addElementsByType(f[2], type, Int[], nodes)
        end
        gmsh.model.mesh.generate(3)
        order == 2 && _set_interface_order2!(faces, elements, ncorners, coords)
    finally
        for (k, v) in options
            set_gmsh_option(k, v)
        end
    end
    return nothing
end

# The edges of a face of `n` corners, as (corner, corner, second-order node) in Gmsh's order
_element_edges(n) =
    n == 3 ? ((1, 2, 4), (2, 3, 5), (3, 1, 6)) :
    ((1, 2, 5), (2, 3, 6), (3, 4, 7), (4, 1, 8))

# Raise the mesh to order 2, and set Γ's second-order nodes (the middles of the edges, and the
# centers of the quadrilaterals) to the file's: raising the order reproduces them to rounding
# only.
function _set_interface_order2!(faces, elements, ncorners, coords)
    gmsh.model.mesh.setOrder(2)
    # The file's second-order nodes, by the file's corners of their edge or quadrilateral.
    mid = Dict{Vector{Int}, NTuple{3, Float64}}()
    for (i, nodes) in enumerate(elements)
        for (a, b, m) in _element_edges(ncorners[i])
            mid[sort([nodes[a], nodes[b]])] = coords(nodes[m])
        end
        ncorners[i] == 4 && (mid[sort(nodes[1:4])] = coords(nodes[9]))
    end
    corner = _node_finder(
        unique(t for (i, nodes) in enumerate(elements) for t in nodes[1:ncorners[i]]),
        coords
    )
    file_corner(node) = begin
        x = gmsh.model.mesh.getNode(node)[1]
        t = corner(x)
        isnothing(t) && error(
            "Γ's mesh has a corner at $(round.(x, digits=3)) μm that is not a node of the " *
            "interface file"
        )
        return t
    end
    set!(node, x) = begin
        _, _, dim, tag = gmsh.model.mesh.getNode(node)
        uv = dim > 0 ? gmsh.model.getParametrization(dim, tag, collect(x)) : Float64[]
        return gmsh.model.mesh.setNode(node, collect(x), uv)
    end
    for f in faces
        types, _, conn = gmsh.model.mesh.getElements(f...)
        for (type, nodes) in zip(types, conn)
            npe, nv = gmsh.model.mesh.getElementProperties(type)[[4, 6]]
            for i = 1:npe:length(nodes)
                c = [file_corner(nodes[i + k - 1]) for k = 1:nv]
                for (a, b, m) in _element_edges(nv)
                    set!(nodes[i + m - 1], mid[sort([c[a], c[b]])])
                end
                nv == 4 && set!(nodes[i + 8], mid[sort(c)])
            end
        end
    end
    return nothing
end

# Add the file's nodes owned by entities of the given dimensions to the model, numbered after
# its nodes, with their parametric coordinates on their entities.
function _add_interface_nodes!(tags, owner, coords, dims)
    by_entity = Dict{Tuple{Int32, Int32}, Vector{Int}}()
    for (t, e) in owner
        e[1] in dims && !haskey(tags, t) && push!(get!(by_entity, e, Int[]), t)
    end
    next = Int(gmsh.model.mesh.getMaxNodeTag())
    for (e, ts) in sort!(collect(by_entity))
        xyz = Float64[x for t in ts for x in coords(t)]
        for t in ts
            tags[t] = (next += 1)
        end
        uv = e[1] > 0 ? gmsh.model.getParametrization(e..., xyz) : Float64[]
        gmsh.model.mesh.addNodes(e..., [tags[t] for t in ts], xyz, uv)
    end
    return tags
end
