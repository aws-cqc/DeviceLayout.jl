# ─── Slab construction ───────────────────────────────────────────────────────
#
# `render_slabs!` builds a conformal 3D model from 2D groups ("sheets", regions in a plane)
# and solids (`Prisms`, regions extruded over intervals of z) without 3D Booleans or a
# fragment pass. The model is cut into slabs at every height where a solid starts, ends or
# changes cross-section, and where a sheet lies. In each slab, the cross-sections of the
# solids partition the domain into pieces, each in some set of solids. The 3D groups are
# sets of pieces, chosen by the solids each piece is in, so no 3D group is clipped; the
# pieces of a slab in the same groups are merged. In each interface plane between slabs, the
# pieces below and above and the sheets in that plane partition the plane into faces. The
# faces are emitted through the edge cache, so neighboring faces share their boundary
# curves. Each wall between two pieces of a slab is built on the curves that the faces at
# the bottom and top of the slab already have there, joined by vertical lines, and each
# piece's volume is sewn from its walls and faces. A piece in no group is a void: it is not
# built, and its walls and faces only bound its neighbors.
#
# A wall can only be built on one curve at the bottom and its translate at the top (a
# filling over a curved wall takes at most four curves, and the other constructions are
# approximate or make their own edges), so wherever a vertex lies on a wall in the bottom
# or top plane, both planes get a vertex there ("vertical noding").
#
# A 2D group can also be the boundary of a set of pieces chosen like a 3D group's, such as a
# void's: the faces and walls between a piece in the set and one outside it.
#
# The steps, and the types they pass on:
#
#  1. `_slab_arrangement` cuts the domain into slabs and pieces, and each plane into faces,
#     as 2D regions: an `_Arrangement`, whose pieces are `_Labelled` with a `_PieceLabel`,
#     and whose faces are `_Labelled` with a `_FaceLabel`.
#  2. `_build_slabs!` emits the faces, builds the walls and sews the volumes, and sets the
#     physical groups.

"""
    Prisms{T}(z, sections)
    Prisms(z0, z1, regions)

Regions extruded over consecutive intervals of z: `sections[i]` is the cross-section from
`z[i]` to `z[i + 1]`, with `z` increasing. The regions of each cross-section must not
overlap. `Prisms(z0, z1, regions)` extrudes the union of `regions` from `z0` to `z1`, in
either order. A solid for [`render_slabs!`](@ref).

!!! warning "Experimental API"

    `Prisms` and `render_slabs!` are experimental and may change in minor versions.
"""
struct Prisms{T}
    z::Vector{T}
    sections::Vector{Vector{CurvilinearRegion{T}}}
    function Prisms{T}(z, sections) where {T}
        (isempty(z) && isempty(sections)) ||
            length(z) == length(sections) + 1 ||
            throw(ArgumentError("Prisms: need one more height than cross-sections"))
        all(z[i] < z[i + 1] for i in eachindex(sections)) ||
            throw(ArgumentError("Prisms: heights must increase, got $z"))
        return new{T}(z, sections)
    end
end
function Prisms(z0, z1, regions::AbstractVector{<:CurvilinearRegion{T}}) where {T}
    z0 == z1 && throw(ArgumentError("Prisms: the extrusion from z = $z0 has no thickness"))
    section =
        isempty(regions) ? CurvilinearRegion{T}[] : renest_holes(union2d_curved(regions))
    return Prisms{T}(T[min(z0, z1), max(z0, z1)], [section])
end
Base.isempty(p::Prisms) = all(isempty, p.sections)

# The cross-sections of `p` on the intervals between the increasing heights `zs`, which
# include those of `p`
function _sections_on(p::Prisms{T}, zs) where {T}
    return map(1:(length(zs) - 1)) do i
        zm = (zs[i] + zs[i + 1]) / 2
        j = findfirst(j -> p.z[j] <= zm < p.z[j + 1], eachindex(p.sections))
        return isnothing(j) ? CurvilinearRegion{T}[] : p.sections[j]
    end
end

_union_sections(x, y) =
    isempty(x) ? y : isempty(y) || x === y ? x : renest_holes(union2d_curved(vcat(x, y)))

"""
    union_prisms(a::Prisms, b::Prisms)
    union_prisms(ps)

The union of `Prisms`, computed on each interval of z with [`union2d_curved`](@ref).
"""
function union_prisms(a::Prisms{T}, b::Prisms{T}) where {T}
    zs = sort!(unique!(vcat(a.z, b.z)))
    sections = Vector{CurvilinearRegion{T}}[
        _union_sections(x, y) for (x, y) in zip(_sections_on(a, zs), _sections_on(b, zs))
    ]
    # Without the empty intervals at either end
    first_full = findfirst(!isempty, sections)
    isnothing(first_full) && return Prisms{T}(T[], Vector{CurvilinearRegion{T}}[])
    last_full = findlast(!isempty, sections)
    return Prisms{T}(zs[first_full:(last_full + 1)], sections[first_full:last_full])
end
union_prisms(ps) = reduce(union_prisms, ps)
union_prisms(ps::AbstractVector{Prisms{T}}) where {T} =
    isempty(ps) ? Prisms{T}(T[], Vector{CurvilinearRegion{T}}[]) : reduce(union_prisms, ps)

"""
    section_at(p::Prisms, z; atol=zero(z))

The cross-section of `p` in the plane at `z`: the union of the cross-sections of the
intervals that contain `z`, including at their ends, to within `atol`.
"""
function section_at(p::Prisms{T}, z; atol=zero(z)) where {T}
    sections = [
        p.sections[i] for
        i in eachindex(p.sections) if p.z[i] - atol <= z <= p.z[i + 1] + atol
    ]
    return reduce(_union_sections, sections; init=CurvilinearRegion{T}[])
end

# ── Arrangements ─────────────────────────────────────────────────────────────

# A 2D group of `render_slabs!`: regions in the plane at `z`
struct _Sheet{T}
    z::T
    regions::Vector{CurvilinearRegion{T}}
end

# A region of a plane with a label: a piece of a slab or a face of a plane
struct _Labelled{T, L}
    region::CurvilinearRegion{T}
    label::L
end

# The label of a face of a plane: the pieces below and above it, as indices into the pieces
# of the slabs below and above (0 outside them), and the names of the sheets it lies in
struct _FaceLabel
    below::Int
    above::Int
    sheets::Vector{String}
end

# A piece of a slab, labelled with the names of the 3D groups containing it and of the
# boundaries (see `render_slabs!`) whose sets of pieces contain it. Before `_group_pieces`
# runs, a piece is labelled with the names of the solids containing it instead.
struct _PieceLabel
    groups::Vector{String}
    boundaries::Vector{String}
end
const _Piece{T} = _Labelled{T, _PieceLabel}
const _Face{T} = _Labelled{T, _FaceLabel}

# The model cut into slabs: the heights `z` of the planes between slabs, the pieces
# `pieces[s]` of the slab from `z[s]` to `z[s + 1]`, and the faces `faces[i]` of the plane
# at `z[i]`
struct _Arrangement{T}
    z::Vector{T}
    pieces::Vector{Vector{_Piece{T}}}
    faces::Vector{Vector{_Face{T}}}
end

_bounds_overlap(a, b) =
    a.ll.x <= b.ur.x && b.ll.x <= a.ur.x && a.ll.y <= b.ur.y && b.ll.y <= a.ur.y
_bounds_contain(a, b) =
    a.ll.x <= b.ll.x && a.ll.y <= b.ll.y && b.ur.x <= a.ur.x && b.ur.y <= a.ur.y

# Whether `r` is an axis-aligned rectangle without holes
function _is_rectangle(r::CurvilinearRegion)
    (isempty(r.holes) && isempty(r.exterior.curves)) || return false
    ps = points(r.exterior)
    length(ps) == 4 || return false
    return all(1:4) do i
        a, b = ps[i], ps[mod1(i + 1, 4)]
        return getx(a) == getx(b) || gety(a) == gety(b)
    end
end

_nvertices(r::CurvilinearRegion) =
    length(points(r.exterior)) + sum(h -> length(points(h)), r.holes; init=0)

# The parts of `regions` in the cross-section of `p` at `z`, to within `atol`. Where a
# rectangle of the cross-section contains `regions`, they are returned without clipping.
function clip_to_section(regions, p::Prisms, z; atol)
    section = section_at(p, z; atol)
    (isempty(section) || isempty(regions)) && return empty(regions)
    rb = bounds([r.exterior for r in regions])
    any(s -> _is_rectangle(s) && _bounds_contain(bounds(s), rb), section) && return regions
    return renest_holes(intersect2d_curved(regions, section); atol)
end

# A region with what the tests in `_refine` need, computed once: its bounds, and its
# exterior and holes discretized, the holes reversed so that each counts as material under
# Clipper's positive fill rule
struct _Outline{T}
    region::CurvilinearRegion{T}
    bounds::DeviceLayout.Rectangle{T}
    exterior::DeviceLayout.Polygon{T}
    holes::Vector{DeviceLayout.Polygon{T}}
    hole_bounds::Vector{DeviceLayout.Rectangle{T}}
end
function _Outline(r::CurvilinearRegion{T}, rb=bounds(r)) where {T}
    holes = [DeviceLayout.Polygon(reverse(points(to_polygons(h)))) for h in r.holes]
    return _Outline{T}(r, rb, to_polygons(r.exterior), holes, bounds.(r.holes))
end
# The outline as polygons for clipping, holes clockwise
_polygons(o::_Outline) =
    vcat([o.exterior], [DeviceLayout.Polygon(reverse(points(h))) for h in o.holes])
_empty_clip(c) = isempty(c.tree.children)

# Whether the interiors of `a` and `b` are disjoint, decided without clipping the larger of
# them where the smaller lies outside the larger's exterior or inside one of its holes.
# `false` where that doesn't decide it.
function _disjoint(a::_Outline, b::_Outline)
    _bounds_overlap(a.bounds, b.bounds) || return true
    smaller, larger =
        length(points(a.exterior)) <= length(points(b.exterior)) ? (a, b) : (b, a)
    _empty_clip(intersect2d(smaller.exterior, larger.exterior)) && return true
    return any(zip(larger.holes, larger.hole_bounds)) do (h, hb)
        return _bounds_contain(hb, smaller.bounds) &&
               _empty_clip(difference2d(smaller.exterior, h))
    end
end

# Whether `inner` lies in `outer`, decided on their discretized outlines; `false` where
# their boundaries are discretized differently along a shared curve
_covers(outer::_Outline, inner::_Outline) =
    _bounds_contain(outer.bounds, inner.bounds) &&
    _empty_clip(difference2d(_polygons(inner), _polygons(outer)))

# Split each of the disjoint labelled regions `parts` by `layers`, `key => regions` pairs
# whose regions are all disjoint, into the parts inside each layer, labelled
# `relabel(label, key)`, and the part outside, keeping its label. A part the layers don't
# cut keeps its contours exactly, and so does a region of a layer inside a part. The part
# outside the layers is formed by one difference with all of them, so that a large part
# cut by many small regions is clipped once.
function _refine(parts::Vector{_Labelled{T, L}}, layers, relabel; atol) where {T, L}
    tagged = [(_Outline(r), key) for (key, regions) in layers for r in regions]
    isempty(tagged) && return parts
    layers_bounds = bounds([o.bounds for (o, _) in tagged])
    out = _Labelled{T, L}[]
    for part in parts
        part_bounds = bounds(part.region)
        if !_bounds_overlap(part_bounds, layers_bounds)
            push!(out, part)
            continue
        end
        outline = _Outline(part.region, part_bounds)
        overlapping = [(o, key) for (o, key) in tagged if !_disjoint(outline, o)]
        if isempty(overlapping)
            push!(out, part)
            continue
        end
        inside = _Labelled{T, L}[]
        for (o, key) in overlapping
            regions = if _covers(outline, o)
                [o.region]
            elseif length(overlapping) == 1 && _covers(o, outline)
                [part.region]
            else
                renest_holes(intersect2d_curved([part.region], [o.region]); atol)
            end
            append!(inside, [_Labelled(r, relabel(part.label, key)) for r in regions])
        end
        outside = if length(inside) == 1 && inside[1].region === part.region
            CurvilinearRegion{T}[]
        else
            renest_holes(
                difference2d_curved([part.region], [o.region for (o, _) in overlapping]);
                atol
            )
        end
        append!(out, inside)
        append!(out, [_Labelled(r, part.label) for r in outside])
    end
    return out
end

# The `sheet_names` of `sheets` in batches whose regions are all disjoint, in order
function _disjoint_batches(sheet_names, sheets::Dict{String, _Sheet{T}}) where {T}
    batches = Tuple{Vector{String}, Vector{_Outline{T}}}[]
    for name in sheet_names
        outlines = _Outline.(sheets[name].regions)
        i = findfirst(batches) do (_, members)
            return all(o -> all(m -> _disjoint(o, m), members), outlines)
        end
        if isnothing(i)
            push!(batches, ([name], outlines))
        else
            push!(batches[i][1], name)
            append!(batches[i][2], outlines)
        end
    end
    return first.(batches)
end

# Insert into the regions of `targets` the vertices of the regions of `sources` that lie on
# their edges. Returns the number of vertices inserted.
function _node!(targets::Vector{<:_Labelled}, sources::Vector{<:_Labelled}...; atol)
    regions = [t.region for t in targets]
    n = split_t_junctions!(regions, map(s -> [x.region for x in s], sources)...; atol)
    n > 0 && for i in eachindex(targets)
        targets[i] = _Labelled(regions[i], targets[i].label)
    end
    return n
end

# ── Slab arrangement ─────────────────────────────────────────────────────────

# The distinct heights of `zs`, increasing. A height within `atol` of the one below it is
# merged into it, since the edge cache would merge the points of the two planes.
function _distinct_heights(zs; atol)
    out = eltype(zs)[]
    for z in sort(zs)
        (isempty(out) || z - last(out) > atol) && push!(out, z)
    end
    return out
end

# The slabs' heights, the pieces of each slab and the faces of each plane. A piece's label
# is the names of the 3D `groups` and of the `boundaries` containing it. Also returns the
# number of vertices vertical noding inserted.
function _slab_arrangement(
    sheets::Dict{String, _Sheet{T}},
    solids::Dict{String, Prisms{T}},
    domain::Prisms{T};
    groups,
    boundaries,
    voids,
    atol
) where {T}
    solid_names = sort!(collect(keys(solids)))
    # A solid's heights outside the domain cut no pieces
    inside(z) = !isempty(domain.z) && first(domain.z) < z < last(domain.z)
    zs = _distinct_heights(
        vcat(
            domain.z,
            (filter(inside, solids[name].z) for name in solid_names)...,
            T[sheet.z for sheet in values(sheets)]
        );
        atol
    )
    # The cross-sections of the domain and of each solid in each slab
    domain_sections = _sections_on(domain, zs)
    solid_sections = Dict(name => _sections_on(solids[name], zs) for name in solid_names)
    pieces = Vector{_Piece{T}}[
        _slab_pieces(
            domain_sections[s],
            [name => solid_sections[name][s] for name in solid_names],
            (zs[s], zs[s + 1]);
            groups,
            boundaries,
            voids,
            atol
        ) for s = 1:(length(zs) - 1)
    ]
    # Each sheet is in the plane its height was merged into
    sheets_in_plane = [String[] for _ in zs]
    for (name, sheet) in sheets
        push!(sheets_in_plane[searchsortedlast(zs, sheet.z)], name)
    end
    faces = Vector{_Face{T}}[
        _plane_faces(
            _union_sections(
                get(domain_sections, i - 1, CurvilinearRegion{T}[]),
                get(domain_sections, i, CurvilinearRegion{T}[])
            ),
            get(pieces, i - 1, _Piece{T}[]),
            get(pieces, i, _Piece{T}[]),
            sheets_in_plane[i],
            sheets;
            atol
        ) for i in eachindex(zs)
    ]
    noded = _node_vertically!(pieces, faces; atol)
    # Contours the noding made self-touching are split, as for the 2D conformal render
    faces = Vector{_Face{T}}[
        [_Labelled(r, f.label) for f in plane for r in split_pinches([f.region]; atol)]
        for plane in faces
    ]
    return _Arrangement{T}(zs, pieces, faces), noded
end

# The pieces of the slab between the heights `z0` and `z1`: its cross-section of the domain,
# `domain_section`, refined by the cross-section of each solid, `name => regions` in
# `solids_in_slab`, and labelled by `_group_pieces`
function _slab_pieces(
    domain_section::Vector{CurvilinearRegion{T}},
    solids_in_slab,
    (z0, z1);
    groups,
    boundaries,
    voids,
    atol
) where {T}
    pieces = _Labelled{T, Vector{String}}[_Labelled(r, String[]) for r in domain_section]
    for (name, regions) in solids_in_slab
        pieces = _refine(pieces, [name => regions], (solids, n) -> vcat(solids, n); atol)
    end
    pieces = _group_pieces(pieces, groups, boundaries, voids, (z0, z1); atol)
    _node!(pieces, pieces; atol)
    return pieces
end

# The `pieces`, each labelled with the solids containing it, labelled instead with the
# `groups` and `boundaries` containing them. The pieces in the same groups and boundaries
# but not the same solids are merged, so that the boundary of a solid inside a group is no
# wall. A piece in no group is a void, which must lie in one of the solids `voids`, unless
# `voids` is `nothing`.
function _group_pieces(
    pieces::Vector{_Labelled{T, Vector{String}}},
    groups,
    boundaries,
    voids,
    (z0, z1);
    atol
) where {T}
    containing(sets, solids) =
        sort!([name for (name, has_piece) in sets if has_piece(solids)])
    labels = map(pieces) do piece
        solids = piece.label
        group_names = containing(groups, solids)
        (isempty(group_names) && !isnothing(voids) && !any(in(voids), solids)) ||
            return _PieceLabel(group_names, containing(boundaries, solids))
        b = bounds(piece.region)
        where = isempty(solids) ? "in no solid" : "in $(join(solids, ", "))"
        allowed =
            isempty(voids) ? "no piece can be left empty" :
            "only pieces in $(join(sort!(collect(voids)), ", ")) can be left empty"
        throw(
            ArgumentError(
                "render_slabs!: the piece from z = $z0 to $z1 within $(b.ll)–$(b.ur), " *
                "$where, is in no group, and $allowed"
            )
        )
    end
    key(l::_PieceLabel) = (l.groups, l.boundaries)
    members = Dict{Tuple{Vector{String}, Vector{String}}, Vector{Int}}()
    for (i, l) in enumerate(labels)
        push!(get!(members, key(l), Int[]), i)
    end
    out = _Piece{T}[]
    for (i, piece) in enumerate(pieces)
        same = members[key(labels[i])]
        if all(j -> pieces[j].label == piece.label, same)
            push!(out, _Labelled(piece.region, labels[i]))
        elseif i == first(same)
            merged = renest_holes(union2d_curved([pieces[j].region for j in same]); atol)
            append!(out, [_Labelled(r, labels[i]) for r in merged])
        end
    end
    return out
end

# The faces of a plane: `domain_in_plane`, the domain in the plane, refined by the pieces
# `below` and `above` it and by the sheets `sheet_names` in it
function _plane_faces(
    domain_in_plane::Vector{CurvilinearRegion{T}},
    below::Vector{_Piece{T}},
    above::Vector{_Piece{T}},
    sheet_names,
    sheets::Dict{String, _Sheet{T}};
    atol
) where {T}
    # The largest sheets first, so that the others are mostly cut from the faces they make,
    # which are smaller than the faces before them
    nvertices(name) = sum(_nvertices, sheets[name].regions; init=0)
    sheet_names = sort(sheet_names; by=name -> (-nvertices(name), name))
    faces = _Face{T}[_Labelled(r, _FaceLabel(0, 0, String[])) for r in domain_in_plane]
    # Sheets outside the domain, except those in a rectangle of it
    loose = [
        r for name in sheet_names for r in sheets[name].regions if !any(
            d -> _is_rectangle(d) && _bounds_contain(bounds(d), bounds(r)),
            domain_in_plane
        )
    ]
    if !isempty(loose)
        outside =
            isempty(domain_in_plane) ? union2d_curved(loose) :
            difference2d_curved(loose, domain_in_plane)
        append!(
            faces,
            [_Labelled(r, _FaceLabel(0, 0, String[])) for r in renest_holes(outside; atol)]
        )
    end
    faces = _refine(
        faces,
        [j => [piece.region] for (j, piece) in enumerate(below)],
        (l, j) -> _FaceLabel(j, l.above, l.sheets);
        atol
    )
    faces = _refine(
        faces,
        [j => [piece.region] for (j, piece) in enumerate(above)],
        (l, j) -> _FaceLabel(l.below, j, l.sheets);
        atol
    )
    for batch in _disjoint_batches(sheet_names, sheets)
        layers = [name => sheets[name].regions for name in batch]
        faces = _refine(
            faces,
            layers,
            (l, name) -> _FaceLabel(l.below, l.above, vcat(l.sheets, name));
            atol
        )
    end
    _node!(faces, faces; atol)
    return faces
end

# Vertical noding: each slab's walls, the boundaries of its pieces, get every vertex that
# the planes below and above have on them, and both planes get them too. A vertex added to a
# plane can lie on a wall of the next slab, so repeat until nothing changes. Returns the
# number of vertices inserted.
function _node_vertically!(pieces, faces; atol)
    noded = 0
    for _ = 1:(2 * length(faces) + 2)
        n = 0
        for s in eachindex(pieces)
            isempty(pieces[s]) && continue
            n += _node!(pieces[s], faces[s], faces[s + 1]; atol)
            n += _node!(faces[s], pieces[s]; atol)
            n += _node!(faces[s + 1], pieces[s]; atol)
        end
        noded += n
        n == 0 && return noded
    end
    return error("render_slabs!: vertical noding did not converge")
end

# ── B-rep construction ───────────────────────────────────────────────────────

# Start and end points of curve `c`
function _curve_ends(c)
    pts = gmsh.model.getAdjacencies(1, c)[2]
    length(pts) == 2 || error("render_slabs!: curve $c is closed or has no end points")
    return pts[1], pts[2]
end

# For each curve of the faces with tags `face_tags`, the indices of the faces it bounds
function _curve_faces(face_tags)
    faces_of = Dict{Int32, Vector{Int}}()
    for (i, tag) in enumerate(face_tags)
        for (_, c) in gmsh.model.getBoundary([(2, tag)], false, false, false)
            push!(get!(faces_of, abs(c), Int[]), i)
        end
    end
    return faces_of
end

# The pieces on the two sides of each curve of a plane, where the piece of face `i` is
# `piece_of(i)` and a curve that bounds one face has the outside (0) on its other side; only
# the curves with different pieces on their sides
function _sides(faces_of, piece_of)
    sides = Dict{Int32, Tuple{Int, Int}}()
    for (curve, faces) in faces_of
        length(faces) <= 2 ||
            error("render_slabs!: curve $curve bounds $(length(faces)) faces of one plane")
        a = piece_of(faces[1])
        b = length(faces) == 2 ? piece_of(faces[2]) : 0
        a == b || (sides[curve] = (a, b))
    end
    return sides
end

# The volume bounded by the faces in `parts`, a tuple of vectors of face tags: walls, bottoms
# and tops. The shell is sewn with OpenCASCADE's shape fixing off, so that the volume is
# bounded by the given faces rather than by copies. Sewing orients the shell by its first
# face, and an inward shell has negative volume. The plane faces have normal +z, outward
# through a piece's tops, so the tops go first. Where that still gives an inward shell, the
# other orders are tried, and if each gives an inward shell, the solid is made with shape
# fixing on, which orients it outward and keeps the faces but is slow for a shell of many
# faces. Returns the volume and the number of failed attempts.
function _sewn_volume!(k, parts)
    autofix = gmsh.option.getNumber("Geometry.OCCAutoFix")
    try
        gmsh.option.setNumber("Geometry.OCCAutoFix", 0)
        orders = [circshift(collect(eachindex(parts)), i) for i in eachindex(parts)]
        for (attempt, order) in enumerate(orders)
            loop = k.add_surface_loop(reduce(vcat, parts[order]), -1, true)
            vol = k.add_volume([loop])
            k.get_mass(3, vol) > 0 && return vol, attempt - 1
            k.remove([(Int32(3), vol)], false)
        end
        loop = k.add_surface_loop(reduce(vcat, parts), -1, true)
        gmsh.option.setNumber("Geometry.OCCAutoFix", 1)
        vol = k.add_volume([loop])
        k.get_mass(3, vol) > 0 && return vol, length(orders)
    finally
        gmsh.option.setNumber("Geometry.OCCAutoFix", autofix)
    end
    return error(
        "render_slabs!: no outward shell found for a volume bounded by " *
        "$(sum(length, parts)) faces"
    )
end

"""
    render_slabs!(sm::SolidModel, sheets, solids, domain::Prisms;
        groups=nothing, boundaries=Dict(), voids=nothing,
        context=ConformalRenderContext(), exterior_boundary=nothing)

Render 2D and 3D groups to `sm` as a conformal model of slabs, without 3D Booleans or a
fragment pass.

`sheets` maps the names of 2D groups to `(z, regions)`, and `solids` maps names to
`Prisms`. The model is cut into slabs at the heights of the sheets and at each height where
`domain` or a solid starts, ends or changes cross-section in `domain`, and each slab into
pieces by the solids' cross-sections. Heights within `context`'s `vertex_merge_atol` of each
other are merged, as the edge cache merges points that close.

The 3D groups are sets of these pieces: `groups` maps the name of each 3D group to a
function of the names of the solids containing a piece, which says whether the group
contains the piece. By default, each solid is a 3D group. A group is thus formed from the
solids without clipping them, and the pieces of a slab in the same groups are merged. Each
group becomes a physical group of the faces or volumes it covers. The volumes fill the
pieces in at least one 3D group; the other pieces of `domain` are voids, left empty. If
`voids` is a collection of names of solids, each void must lie in one of them, or
`render_slabs!` throws. The 3D groups may overlap, and so may the sheets in one plane.
Sheets may extend outside `domain`.

`boundaries` maps the names of more 2D groups to functions like those of `groups`. Each
function chooses a set of pieces, and its 2D group is the boundary of that set: the faces
and walls between a piece in the set and a piece outside it or the outside of `domain`,
where they bound a volume. So the surface of a void, such as a perfect conductor's, can be a
group. The pieces of a slab are merged only if they are in the same sets too.

Faces sharing a boundary share its curves through `context`'s edge cache, a wall between
two pieces of a slab is a plane or ruled surface on the curves of the faces below and above
it, and each piece's volume is bounded by its walls and faces.

If `exterior_boundary` is a name, the faces on the boundary of `domain` that bound a volume
form a 2D group of that name.

Returns a `NamedTuple` of statistics.

!!! warning "Experimental API"

    `render_slabs!` and [`Prisms`](@ref SolidModels.ConformalRender.Prisms) are
    experimental and may change in minor versions.
"""
function render_slabs!(
    sm::SolidModel,
    sheets::AbstractDict,
    solids::AbstractDict,
    domain::Prisms{T};
    groups=nothing,
    boundaries=Dict(),
    voids=nothing,
    context::ConformalRenderContext=ConformalRenderContext(),
    exterior_boundary=nothing
) where {T}
    kernel(sm) isa OpenCascade ||
        error("render_slabs! is only implemented for the OpenCascade kernel")
    atol = context.vertex_merge_atol * onemicron(T)
    groups =
        something(groups, Dict(n => (in_solids -> n in in_solids) for n in keys(solids)))
    t_arrangement = time()
    # Clipper can attach a hole to a region that doesn't contain it, and a sheet's region
    # that nothing cuts becomes a face as it is
    arrangement, noded = _slab_arrangement(
        Dict{String, _Sheet{T}}(
            n => _Sheet{T}(z, renest_holes(regions; atol)) for (n, (z, regions)) in sheets
        ),
        Dict{String, Prisms{T}}(solids),
        domain;
        groups,
        boundaries,
        voids,
        atol
    )
    t_build = time()
    stats = _build_slabs!(
        sm,
        arrangement;
        context,
        names3d=sort!(collect(keys(groups))),
        names2d=sort!(collect(keys(sheets))),
        boundary_names=sort!(collect(keys(boundaries))),
        exterior_boundary
    )
    return (;
        stats...,
        noded,
        times=(;
            arrangement=t_build - t_arrangement,
            stats.times...,
            total=time() - t_arrangement
        )
    )
end

# Build the faces, walls and volumes of `arrangement` and their physical groups
function _build_slabs!(
    sm,
    arrangement::_Arrangement{T};
    context,
    names3d,
    names2d,
    boundary_names,
    exterior_boundary
) where {T}
    (; z, pieces, faces) = arrangement
    gmsh.model.set_current(SolidModels.name(sm))
    k = kernel(sm)
    # The pieces in a 3D group are built; the others are voids
    built = [[!isempty(piece.label.groups) for piece in slab] for slab in pieces]
    # Whether the face with label `l` in plane `i` bounds a built piece below or above it
    bounds_volume(i, l::_FaceLabel) =
        (i > 1 && l.below != 0 && built[i - 1][l.below]) ||
        (i <= length(pieces) && l.above != 0 && built[i][l.above])
    # Whether piece `j` of slab `s` is in the set of pieces of the boundary `name`; the
    # outside of the domain (0) is in none
    in_set(s, j, name) = j != 0 && name in pieces[s][j].label.boundaries

    t_emit = time()
    nfaces0 = length(gmsh.model.getEntities(2))
    # Emit every face, voids' included, so that the pieces on both sides of each curve are
    # known from the faces it bounds
    points_cache = PointsCache()
    # The BSplines first, as `render_conformal!` emits them (see `_add_conformal_splines!`)
    for i in eachindex(z), face in faces[i]
        _add_conformal_splines!(context, face.region, k, z[i], points_cache, nothing)
    end
    meta = DeviceLayout.SemanticMeta(:slab)
    face_tags = map(eachindex(z)) do i
        return Int32[
            last(
                _add_conformal!(
                    context,
                    face.region,
                    meta,
                    k;
                    zmap=_ -> z[i],
                    points_cache
                )
            ) for face in faces[i]
        ]
    end
    # Remove the scratch points that held the poles of BSpline curves (see `_add_bspline!`)
    _remove_scratch_points!(k, points_cache)
    SolidModels._synchronize!(sm)
    faces_of_curve = _curve_faces.(face_tags)

    t_walls = time()
    volumes = [zeros(Int32, length(slab)) for slab in pieces]
    exterior = Int32[]
    # The faces and walls of each boundary
    boundaries = Dict(name => Int32[] for name in boundary_names)
    nwalls = 0
    retries = 0
    for s in eachindex(pieces)
        isempty(pieces[s]) && continue
        # The walls, bottom faces and top faces of each piece
        shells = [(Int32[], Int32[], Int32[]) for _ in pieces[s]]
        walls = _build_walls!(
            shells,
            k,
            context,
            points_cache,
            arrangement,
            s,
            faces_of_curve,
            built[s]
        )
        nwalls += length(walls)
        for (wall, a, b) in walls
            (a == 0 || b == 0) && push!(exterior, wall)
            for name in boundary_names
                in_set(s, a, name) != in_set(s, b, name) && push!(boundaries[name], wall)
            end
        end
        for (i, f) in enumerate(faces[s])
            j = f.label.above
            j != 0 && built[s][j] && push!(shells[j][2], face_tags[s][i])
        end
        for (i, f) in enumerate(faces[s + 1])
            j = f.label.below
            j != 0 && built[s][j] && push!(shells[j][3], face_tags[s + 1][i])
        end
        for j in eachindex(pieces[s])
            built[s][j] || continue
            volumes[s][j], r = _sewn_volume!(k, shells[j])
            retries += r
        end
    end
    for i in eachindex(z), (tag, face) in zip(face_tags[i], faces[i])
        l = face.label
        bounds_volume(i, l) || continue
        (l.below == 0) != (l.above == 0) && push!(exterior, tag)
        for name in boundary_names
            in_set(i - 1, l.below, name) != in_set(i, l.above, name) &&
                push!(boundaries[name], tag)
        end
    end
    nunused = _remove_unused_faces!(sm, face_tags, faces, bounds_volume)

    # Each volume is bounded by the faces it was given, not by copies
    length(gmsh.model.getEntities(2)) ==
    nfaces0 + sum(length, face_tags; init=0) + nwalls - nunused ||
        error("render_slabs!: OpenCASCADE copied faces while making the volumes")

    t_groups = time()
    _set_slab_groups!(
        sm,
        arrangement,
        volumes,
        face_tags,
        exterior,
        boundaries;
        names3d,
        names2d,
        exterior_boundary
    )
    return (;
        slabs=length(pieces),
        pieces=sum(length, pieces; init=0),
        volumes=count(!iszero, reduce(vcat, volumes; init=Int32[])),
        faces=sum(length, face_tags; init=0) - nunused,
        walls=nwalls,
        orientation_retries=retries,
        times=(; emit=t_walls - t_emit, walls=t_groups - t_walls, groups=time() - t_groups)
    )
end

# Build the walls of slab `s` between its pieces, where at least one of the two pieces is
# built, adding each wall to the shells of those pieces. Returns `(wall, a, b)` for each
# wall, with the pieces `a` and `b` on its two sides (0 outside the domain).
function _build_walls!(
    shells,
    k,
    context,
    points_cache,
    arrangement::_Arrangement,
    s,
    faces_of_curve,
    built
)
    (; z, faces) = arrangement
    isbuilt(j) = j != 0 && built[j]
    # The pieces of the slab on the two sides of each curve of its bottom and top planes
    bottom = _sides(faces_of_curve[s], i -> faces[s][i].label.above)
    top = _sides(faces_of_curve[s + 1], i -> faces[s + 1][i].label.below)
    top_by_ends = Dict{Tuple{Int32, Int32}, Vector{Int32}}()
    for curve in keys(top)
        push!(get!(top_by_ends, minmax(_curve_ends(curve)...), Int32[]), curve)
    end
    z_top = SolidModels._stp_float(z[s + 1])
    # The point above vertex `p` of the bottom plane, which vertical noding put there
    function above(p)
        x, y, _ = context.point_coords[p]
        n0 = length(context.point_coords)
        q = _cached_point_relaxed!(k, context, x, y, z_top, points_cache)
        length(context.point_coords) > n0 && error(
            "render_slabs!: the wall at ($(x * STP_UNIT), $(y * STP_UNIT)) in the " *
            "slab from z = $(z[s]) to $(z[s + 1]) has a vertex at the bottom but " *
            "not at the top"
        )
        return q
    end
    walls = Tuple{Int32, Int, Int}[]
    for curve in sort!(collect(keys(bottom)))
        a, b = bottom[curve]
        (isbuilt(a) || isbuilt(b)) || continue
        p1, p2 = _curve_ends(curve)
        q1, q2 = above(p1), above(p2)
        candidates = get(top_by_ends, minmax(q1, q2), Int32[])
        isempty(candidates) && error(
            "render_slabs!: the wall from $(context.point_coords[p1][1:2] .* STP_UNIT) " *
            "to $(context.point_coords[p2][1:2] .* STP_UNIT) in the slab from z = " *
            "$(z[s]) to $(z[s + 1]) has no edge at its top"
        )
        wall = try
            _wall!(k, context, curve, (p1, p2), (q1, q2), candidates)
        catch e
            e isa ErrorException || rethrow()
            error(
                "render_slabs!: OpenCASCADE could not build the wall from " *
                "$(context.point_coords[p1][1:2] .* STP_UNIT) to " *
                "$(context.point_coords[p2][1:2] .* STP_UNIT) in the slab from z = " *
                "$(z[s]) to $(z[s + 1]): $(e.msg)"
            )
        end
        for j in (a, b)
            isbuilt(j) && push!(shells[j][1], wall)
        end
        push!(walls, (wall, a, b))
    end
    return walls
end

# The wall over the curve `bottom` of the bottom plane, from its ends `p1` and `p2` up to the
# points `q1` and `q2` above them, closed by the curve of `candidates` at the top that lies
# over `bottom`. A wall between two lines is a plane if `q1` and `q2` are exactly above `p1`
# and `p2`. Otherwise it is the BSpline filling of its four curves, which over a curve is the
# ruled surface over `bottom`, since its sides are lines joining `bottom` to its translate.
# Where polylines follow an exact curve of a piece, vertical noding gives a vertex of one
# plane's polyline to the other at the curve's nearest point, so the top of a wall between
# two lines can be up to `vertex_merge_atol` off vertical, and its corners needn't be
# coplanar.
function _wall!(k, context, bottom, (p1, p2), (q1, q2), candidates)
    # Curves with the same end points are told apart by their midpoints
    top = argmin(curve -> _midpoint_distance(bottom, curve), candidates)
    top_start, _ = _curve_ends(top)
    side1 = _cached_add_line!(k, context, p1, q1)
    side2 = _cached_add_line!(k, context, p2, q2)
    loop = k.add_curve_loop(Int32[bottom, side2, top_start == q2 ? top : -top, -side1])
    vertical(p, q) = context.point_coords[p][1:2] == context.point_coords[q][1:2]
    straight =
        gmsh.model.getType(1, bottom) == "Line" &&
        gmsh.model.getType(1, top) == "Line" &&
        vertical(p1, q1) &&
        vertical(p2, q2)
    return straight ? k.add_plane_surface([loop]) :
           k.add_bspline_filling(loop, -1, "Curved")
end

# Remove the faces that bound no volume and are in no sheet, with the curves and points on
# their boundaries that nothing else uses. These are the faces between two voids, or
# between a void and the outside of the domain, which were emitted so that the walls know
# the pieces on each side of a curve. Returns the number of faces removed.
function _remove_unused_faces!(sm, face_tags, faces, bounds_volume)
    k = kernel(sm)
    unused = Tuple{Int32, Int32}[
        (Int32(2), tag) for i in eachindex(face_tags) for
        (tag, face) in zip(face_tags[i], faces[i]) if
        !bounds_volume(i, face.label) && isempty(face.label.sheets)
    ]
    SolidModels._synchronize!(sm)
    isempty(unused) && return 0
    curves = gmsh.model.getBoundary(unused, false, false, false)
    boundary = unique(
        (d, abs(t)) for
        (d, t) in vcat(curves, gmsh.model.getBoundary(unused, false, false, true))
    )
    k.remove(unused, false)
    SolidModels._synchronize!(sm)
    for dim in (1, 0)
        dangling = [
            (d, t) for (d, t) in boundary if
            d == dim && isempty(gmsh.model.getAdjacencies(d, t)[1])
        ]
        isempty(dangling) || k.remove(dangling, false)
        SolidModels._synchronize!(sm)
    end
    return length(unused)
end

# The physical groups of the 3D groups' volumes, the sheets' faces, the faces and walls of
# each boundary in `boundaries` and, if `exterior_boundary` is a name, the faces in
# `exterior`, each added to a group of the same name and dimension that the model already
# has, as `render!` adds to one. They are set after one synchronization, which takes as long
# as the model is large, rather than one per group.
function _set_slab_groups!(
    sm,
    arrangement::_Arrangement,
    volumes,
    face_tags,
    exterior,
    boundaries;
    names3d,
    names2d,
    exterior_boundary
)
    (; pieces, faces) = arrangement
    SolidModels._synchronize!(sm)
    function add_group!(tags, name)
        isempty(tags) && return
        dim = first(first(tags))
        SolidModels.hasgroup(sm, name, dim) &&
            append!(tags, SolidModels.dimtags(sm[name, dim]))
        # A face can be in a sheet and a boundary of the same name
        return SolidModels.set_group!(sm, unique!(tags), name)
    end
    for name in names3d
        tags = [
            (Int32(3), volumes[s][j]) for s in eachindex(pieces) for
            (j, piece) in enumerate(pieces[s]) if name in piece.label.groups
        ]
        add_group!(tags, name)
    end
    for name in names2d
        tags = [
            (Int32(2), tag) for i in eachindex(faces) for
            (tag, face) in zip(face_tags[i], faces[i]) if name in face.label.sheets
        ]
        add_group!(tags, name)
    end
    for name in sort!(collect(keys(boundaries)))
        add_group!([(Int32(2), t) for t in boundaries[name]], name)
    end
    if !isnothing(exterior_boundary)
        add_group!([(Int32(2), t) for t in exterior], exterior_boundary)
    end
    return nothing
end

# Distance between the parametric midpoints of curves `a` and `b` in the xy plane
function _midpoint_distance(a, b)
    function midpoint(c)
        lo, hi = gmsh.model.getParametrizationBounds(1, c)
        return gmsh.model.getValue(1, c, [(lo[1] + hi[1]) / 2])
    end
    pa, pb = midpoint(a), midpoint(b)
    return hypot(pa[1] - pb[1], pa[2] - pb[2])
end
