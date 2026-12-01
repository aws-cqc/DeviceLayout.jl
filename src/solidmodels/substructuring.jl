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
    substructuring_ops(region::SubstructuringRegion) -> (; postrender, post_fragment)

The rendering operations that split `region` off a solid model. `postrender` adds the region's
box, to run after the operations whose results it splits and before the global fragmentation
(`render!`'s `postrender_ops`). `post_fragment` splits every group of dimension 2 and 3 into
its part outside the region, which keeps the group's name, and its part inside, the group
[`SolidModels.region_group`](@ref)`(region, name)`, and removes the box's group (`render!`'s
`post_fragment_ops`). A group with no part outside the region is removed.

A volume is inside the region if it is a fragment of the box. A surface is inside if all the
volumes it bounds are, or, if it bounds none (a surface embedded in a volume, such as a
bridge's deck), if a volume inside embeds it. So Γ's faces, between a volume inside and one
outside, are outside, and a surface in two groups goes to the same side in both.

`SchematicDrivenLayout.with_region` adds these operations to a `SolidModelTarget`.

!!! warning "Experimental API"

    See [`SolidModels.SubstructuringRegion`](@ref).
"""
function substructuring_ops(region::SubstructuringRegion)
    box = _region_box_group(region)
    return (;
        postrender=[(box, _add_region_box!, (region,))],
        post_fragment=[(box, _split_by_region!, (region,))]
    )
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
    for (_, s) in gmsh.model.getEntities(2)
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
    double precision), as a condensed model stores for each frequency.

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
        bytes=16 * unknowns * (unknowns + 1) ÷ 2
    )
end
