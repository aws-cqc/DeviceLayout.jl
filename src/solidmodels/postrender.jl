######## Postrendering
function _postrender!(
    sm::SolidModel,
    operations;
    mesh_points_by_group=nothing,
    mesh_seen=nothing,
    reporter=nothing,
    phase=:postrender
)
    changed_meshsize = false
    # Operations
    for (destination, op, args, kwargs...) in operations
        # Report the call before running it, so that an operation that errors or hangs is the
        # last one reported and can be identified without stepping through by hand.
        _note(reporter, "Executing `$(_op_call_string(destination, op, args, kwargs))`")
        t_op = time_ns()
        result = op(sm, args...; kwargs...)
        sm[destination] = result
        _step(reporter, phase, string(destination), _seconds_since(t_op), result)
        if !isempty(result) && !isnothing(mesh_points_by_group) && !isnothing(mesh_seen)
            changed_meshsize |=
                _compose_meshsize!(mesh_points_by_group, op, args, kwargs, mesh_seen)
        end
    end
    return changed_meshsize
end

# Verbose rendering reports progress to a "step reporter" through two functions:
#
#   _note(reporter, text)                          progress text, e.g. the call about to run
#   _step(reporter, phase, name, seconds, result)  a finished, timed step and its `(dim, tag)`
#                                                  result (`nothing` when there is none)
#
# `phase` is `:groups`, `:auto_union`, `:postrender`, `:fragment`, `:post_fragment`, or
# `:render` for the call as a whole. `render!(...; verbose=true)` uses `LogStepReporter`, which
# writes `@info` messages. `render_conformal!(sm, sch, target; verbose=true)` reports the
# phases `:prerender` for its prerender operations, `:slabs` for the steps of
# `render_slabs!`, and `:render`.
# Tooling can pass an object implementing these two methods as `verbose` instead, to receive
# the same information as data rather than by parsing the log (the benchmarks in
# `benchmark/solidmodel/` do this).
struct LogStepReporter end
_step_reporter(verbose::Bool) = verbose ? LogStepReporter() : nothing
_step_reporter(reporter) = reporter

_note(::Nothing, text) = nothing
_step(::Nothing, phase, name, seconds, result) = nothing
_note(::LogStepReporter, text) = @info text
function _step(::LogStepReporter, phase, name, seconds, result)
    # Steps within a phase are indented under the phase's `render!:` messages.
    indent = phase == :render ? " " : "   "
    summary = isnothing(result) ? "" : ": " * _result_summary(result)
    @info "$(_elapsed_label(seconds))$indent$name$summary"
end

_seconds_since(t0) = (time_ns() - t0) / 1e9

"""
    _op_call_string(destination, op, args, kwargs)

Reconstruct the call `_postrender!` makes for an operation, as a string for verbose logging.

`kwargs` is joined rather than iterated as pairs so that a malformed operation tuple is
still reportable.
"""
function _op_call_string(destination, op, args, kwargs)
    argstr = join(repr.(args), ", ")
    kwstr = isempty(kwargs) ? "" : "; " * join(kwargs, ", ")
    return "sm[$(repr(string(destination)))] = $op(sm, $argstr$kwstr)"
end

"""
    _result_summary(dimtags)

Summarize the result of a rendering operation for verbose logging: entity count, dimensions,
and bounding box.

Bounds are queried per entity, so this is only computed when verbose logging is requested.
"""
function _result_summary(dimtags)
    isempty(dimtags) && return "0 entities"
    dims = join(sort(unique(first.(dimtags))), ", ")
    # Oriented results like `get_boundary`'s carry the boundary orientation in the sign of the
    # tag, and the kernel only knows the entity by its unsigned tag.
    b = round.(bounds3d((dim, abs(tag)) for (dim, tag) in dimtags), sigdigits=8)
    n = length(dimtags)
    return "$n entities (dim $dims) in bounds (x1, y1, z1, x2, y2, z2) = $b"
end

# Verbose log lines start with the elapsed time in a fixed-width label so that the slowest
# steps can be found by skimming down the left-hand side of the log.
_elapsed_label(seconds) = @sprintf("[%9.3f s]", seconds)

function _fuse!(k, object, tool; tag=-1, remove_object=true, remove_tool=true)
    return _boolean_op!(
        k.fuse,
        object,
        tool;
        tag=tag,
        remove_object=remove_object,
        remove_tool=remove_tool
    )
end

function _intersect!(k, object, tool; tag=-1, remove_object=true, remove_tool=true)
    return _boolean_op!(
        k.intersect,
        object,
        tool;
        tag=tag,
        remove_object=remove_object,
        remove_tool=remove_tool
    )
end

function _cut!(k, object, tool; tag=-1, remove_object=true, remove_tool=true)
    return _boolean_op!(
        k.cut,
        object,
        tool;
        tag=tag,
        remove_object=remove_object,
        remove_tool=remove_tool
    )
end

function _fragment!(k, object, tool; tag=-1, remove_object=true, remove_tool=true)
    return _boolean_op!(
        k.fragment,
        object,
        tool;
        tag=tag,
        remove_object=remove_object,
        remove_tool=remove_tool
    )
end

function _boolean_op!(op, object, tool; tag=-1, remove_object=true, remove_tool=true)
    model(object) === model(tool) || error(
        "Physical groups $(object.name) and $(tool.name) must belong to the same model to use $op"
    )
    out_dim_tags, _ = op(
        vcat(dimtags.(object)...),
        vcat(dimtags.(tool)...),
        tag,
        remove_object,
        remove_tool
    )
    _synchronize!(model(object))
    return out_dim_tags
end

"""
    box_selection(x1, y1, z1, x2, y2, z2; dim=-1, delta=zero(x1))
    box_selection(::SolidModel, x1, y1, z1, x2, y2, z2; dim=-1, delta=zero(x1))

Get the model entities in the bounding box defined by the two points (`xmin`,
`ymin`, `zmin`) and (`xmax`, `ymax`, `zmax`). If `dim` is >= 0, return only the
entities of the specified dimension (e.g. points if `dim` == 0).

Return the selected entities as a vector of `(dimension, entity_tag)` `Tuple`s.
"""
function box_selection(x1, y1, z1, x2, y2, z2; dim=-1, delta=zero(x1))
    xmin, ymin, zmin = ustrip.(STP_UNIT, (x1, y1, z1) .- delta)
    xmax, ymax, zmax = ustrip.(STP_UNIT, (x2, y2, z2) .+ delta)
    return gmsh.model.getEntitiesInBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax, dim)
end
box_selection(::SolidModel, x1, y1, z1, x2, y2, z2; dim=-1, delta=zero(x1)) =
    box_selection(x1, y1, z1, x2, y2, z2; dim=dim, delta=delta) # For use as postrender op

"""
    fragment_near!(sm::SolidModel, object_groups; dim=3, delta=1e-3 * STP_UNIT, warn=true)

Make the dim-`dim` physical groups `object_groups` (a name or a collection of names)
conformal with the geometry near them. Requires an `OpenCascade` kernel.

With the default `dim=3`, the groups are volumes, such as an imported part to be joined to
the model around it. With `dim=2` or `dim=1`, they are surfaces or curves to imprint into a
model that is already conformal, such as a port face on the boundary between two volumes:
the faces and curves they cross are split along them, and every group keeps its entities,
including the object groups themselves.

The region is the union of the bounding boxes of the groups' entities, each padded
by `delta`. Every entity of every dimension whose bounding box intersects the region
(volumes, but also free-standing surfaces and curves such as ports) is submitted to the
same three-pass fragmentation used by `render!`. An entity can only overlap entities whose
bounding boxes intersect its own, so this selects everything the fragmentation can change.
Entities outside the region are assumed to be conformal already and are not fragmented.

Fragmenting a volume can retag entities on its boundary outside the region; physical groups
that hold them follow the new tags. As in the global pass, dim-0/1 groups on modified
boundaries inside the region can be dropped.

To fragment around several new parts, list all of their groups in one call. Using one box
per entity keeps the region close to each part instead of spanning the space between them.
All the groups in one call have dimension `dim`; imprint parts of different dimensions with
one call each.

If nothing but the object entities and their own boundaries lies in the region, and no two
object entities have touching boxes, there is nothing to fragment and the call returns
early, with a warning if `warn=true`.

Returns the updated dimtags of all object groups. As a postrender operation, the result is
assigned to the destination group, so with several object groups that group receives the
entities of all of them. Give it a name of its own to keep the object groups separate:

```julia
post_fragment_ops = [
    ("conformal_parts", fragment_near!, (["die", "wirebond"],)),
    ("ports_imprinted", fragment_near!, ("port",), :dim => 2)
]
```

!!! note

    `render!` runs its global fragment after `postrender_ops`, so a `fragment_near!` placed
    there is redone by the global pass. To save work inside `render!`, put the import and
    the fragment in `post_fragment_ops` instead, or call `fragment_near!` directly on a
    finished model.
"""
function fragment_near!(
    sm::SolidModel{OpenCascade},
    object_groups;
    dim=3,
    delta=1e-3 * STP_UNIT,
    warn=true
)
    gmsh.model.set_current(name(sm))
    # The three-pass fragment pairs dimensions (0, 1), (1, 2) and (2, 3), so it can imprint
    # a curve into a surface or a surface into a volume. No pass embeds a point in a surface
    # or a volume, so dim 0 is not offered.
    dim in 1:3 || throw(ArgumentError("fragment_near!: dim must be 1, 2 or 3, got $dim"))
    # `d` is in STP_UNIT.
    d = _stp_float(delta)
    isfinite(d) && d >= 0 ||
        throw(ArgumentError("fragment_near!: delta must be finite and nonnegative"))
    groups = _group_names(object_groups)
    isempty(groups) && throw(ArgumentError("fragment_near!: no object groups given"))
    for g in groups
        hasgroup(sm, g, dim) ||
            throw(ArgumentError("fragment_near!: no dim-$dim physical group named \"$g\""))
        # The group dict can outlive its entities (e.g. consumed by a boolean op).
        isempty(dimtags(sm[g, dim])) && throw(
            ArgumentError("fragment_near!: dim-$dim physical group \"$g\" has no entities")
        )
    end
    obj = _object_dimtags(sm, groups, dim)

    # One box per entity rather than one around all of them, so that parts far apart do not
    # pull in everything between them. The box of a flat sheet has no extent along its
    # normal, but OCC pads every box (see `bounds3d`), so it still meets the boxes of the
    # volumes on either side.
    region = [bounds3d([dt]; delta=d) for dt in obj]
    # Anything in the region that is not an object or one of its own sub-entities. Any
    # dimension counts: a free-standing sheet is a valid fragment partner. The fragment
    # selects its own entities; this only decides whether there is work to do.
    others = setdiff(
        filter(dt -> _in_region(region, bounds3d([dt])), kernel(sm).get_entities()),
        _boundary_closure(obj)
    )
    # Object entities whose boxes touch may need fragmenting with each other even when
    # nothing else is nearby.
    if isempty(others) && !_any_boxes_touch(region)
        warn && @warn(
            "fragment_near!: nothing other than $(join(repr.(groups), ", ")) intersects " *
            "the region; nothing to fragment. Check `delta` if a neighbour was expected."
        )
        return obj
    end

    _fragment_three_pass!(sm; region=region)
    return _object_dimtags(sm, groups, dim)
end

_any_boxes_touch(boxes) = any(
    _boxes_touch(boxes[i], boxes[j]) for i in eachindex(boxes) for
    j = (i + 1):lastindex(boxes)
)

_object_dimtags(sm, groups, dim) =
    unique(reduce(vcat, (dimtags(sm[g, dim]) for g in groups)))

# `dimtags` plus every entity on their boundaries, down to points, each once. `getBoundary`
# with `recursive=true` returns points only, so the boundaries are walked one level at a time.
# `dimtags` may mix dimensions. The order is the order `getBoundary` reports, which
# `import_solid!` relies on to pair a copy's entities with its prototype's.
function _boundary_closure(dimtags)
    closure = unique!(Tuple{Int32, Int32}[(d, t) for (d, t) in dimtags])
    seen = Set(closure)
    layer = closure
    while true
        parents = filter(dt -> dt[1] > 0, layer)
        isempty(parents) && break
        layer = Tuple{Int32, Int32}[]
        for (d, t) in gmsh.model.getBoundary(parents, false, false, false)
            b = (Int32(d), Int32(abs(t)))
            b in seen || (push!(seen, b); push!(layer, b))
        end
        append!(closure, layer)
    end
    return closure
end

fragment_near!(::SolidModel, object_groups; kwargs...) =
    throw(ArgumentError("Only OpenCascade kernel supports fragment_near!"))

"""
    translate!(group, dx, dy, dz; copy=true)
    translate!(sm::SolidModel, groupname, dx, dy, dz, groupdim=2; copy=true)

Translate the entities in physical group `group` by `(dx, dy, dz)`.

If `copy=true`, then a copy of the entities in `group` are translated instead.
If `copy=false`, the entities themselves move, and every physical group that holds them or
entities on their boundaries is updated to the moved entities, whose boundaries get new tags.
A boundary entity shared with an entity that is not moved stays in place and in its groups;
the moved entity gets a copy of it, which is in no group. This warns, since the moved and
stationary entities are no longer joined there; fragment again if they should be. An entity
on the boundary of an entity that is not moved cannot itself be moved in place, and throws an
`ArgumentError`.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.
"""
function translate!(group, dx, dy, dz; copy=true)
    dt = dimtags(group)
    k = kernel(group)
    sm = group.model
    shift = ustrip.(STP_UNIT, (dx, dy, dz))
    if copy
        dt = k.copy(dt)
        _synchronize!(sm)
        k.translate(dt, shift...)
        _synchronize!(sm)
        return dt
    end
    # Moving entities in place: gmsh takes a moved entity out of every physical group and
    # renumbers its boundary, so the groups holding the entities or anything on their
    # boundaries are recorded first and re-registered on the moved entities afterwards.
    gmsh.model.set_current(name(sm))
    _check_movable(dt)
    # Nothing to move. Gmsh would still retag the boundaries, for no change in geometry.
    all(iszero, shift) && return dt
    before = _boundary_closure(dt)
    held = _groups_holding(sm, before)
    boxes = Dict(m => gmsh.model.getBoundingBox(m...) for (_, _, ms) in held for m in ms)
    # Found from the topology before the move, so that entities in no group count too.
    left = _shared_with_stationary(before)
    k.translate(dt, shift...)
    _synchronize!(sm)
    _follow_moved!(sm, held, before, _boundary_closure(dt), boxes, shift)
    isempty(left) || _warn_left_behind(left, held)
    return dt
end

# The entities of `closure` that also bound an entity outside it. Moving `closure` in place
# leaves these with the entity that stays, and gives the moved entities copies of them.
function _shared_with_stationary(closure)
    inside = Set(closure)
    stays = Set{Tuple{Int32, Int32}}()
    # An entity stays if a parent is outside `closure` or itself stays, as an edge of a face
    # shared with a stationary entity does. Higher dimensions first, so parents are decided
    # before their boundaries.
    for (d, t) in sort(closure; by=first, rev=true)
        parents, _ = gmsh.model.getAdjacencies(d, t)
        any(p -> !((d + 1, p) in inside) || (d + 1, p) in stays, parents) &&
            push!(stays, (d, t))
    end
    return filter(in(stays), closure)
end

# The moved and stationary entities no longer share `left`, so the model is no longer
# conformal where they touched. Name the groups that stayed behind with `left`.
function _warn_left_behind(left, held)
    leftset = Set(left)
    names = ["$(repr(nm)) (dim $d)" for (nm, d, ms) in held if any(in(leftset), ms)]
    @warn "translate!: $(length(left)) boundary entities of the moved entities are " *
          "shared with entities that are not moved. They stay in place, in their groups" *
          (isempty(names) ? "" : " ($(join(names, ", ")))") *
          ", and the moved entities get copies of them that are in no group. Fragment " *
          "again after the move if the entities should still be joined."
end

# Throw before anything moves if an entity of `dimtags` bounds an entity that would stay.
# Gmsh cannot move such an entity in place: the parent keeps it, and a detached copy appears.
function _check_movable(dimtags)
    moving = Set{Tuple{Int32, Int32}}(dimtags)
    for (d, t) in dimtags
        parents, _ = gmsh.model.getAdjacencies(d, t)
        stays = findfirst(p -> !((d + 1, p) in moving), parents)
        isnothing(stays) && continue
        throw(
            ArgumentError(
                "translate!: cannot move $((d, t)) in place, because it is on the " *
                "boundary of $((d + 1, parents[stays])), which is not being moved. Move " *
                "that entity instead, or pass `copy=true` to translate a copy."
            )
        )
    end
end

# The physical groups of `sm` with a member among `entities`, as `(name, dim, members)`.
# Asks gmsh for each entity's groups, which is cheaper than reading every group's members.
function _groups_holding(sm::SolidModel, entities)
    names = Dict((d, pg.grouptag) => nm for d = 0:3 for (nm, pg) in dimgroupdict(sm, d))
    found = Set{Tuple{Int, Int32}}()
    for (d, t) in entities, g in gmsh.model.getPhysicalGroupsForEntity(d, t)
        haskey(names, (d, g)) && push!(found, (d, g))
    end
    return [
        (names[(d, g)], d, dimtags(dimgroupdict(sm, d)[names[(d, g)]])) for
        (d, g) in sort!(collect(found))
    ]
end

# Whether gmsh still has the physical group that `sm` lists as `(nm, d)`.
_group_is_live(sm::SolidModel, nm, d) =
    (d, dimgroupdict(sm, d)[nm].grouptag) in gmsh.model.getPhysicalGroups(d)

# Re-register `groups` on the moved entities. A translation keeps the topology, so the
# boundary walks `before` and `after` the move pair up by position. `boxes` holds the
# bounding boxes of the groups' members before the move.
function _follow_moved!(sm::SolidModel, groups, before, after, boxes, shift)
    length(before) == length(after) && all(b[1] == a[1] for (b, a) in zip(before, after)) ||
        error(
            "translate!: the boundary of the moved entities changed, so their physical " *
            "groups cannot be updated. Re-register them with `sm[name] = dimtags`."
        )
    partner = Dict(zip(before, after))
    present = Set{Tuple{Int32, Int32}}(gmsh.model.getEntities())
    # Loose enough for OCC's box padding, relative to the box's position.
    at(box, was, by) =
        all(isapprox(box[i], was[i] + by[mod1(i, 3)]; atol=1e-5, rtol=1e-9) for i = 1:6)
    # A boundary entity shared with an entity that stays is not moved: gmsh leaves it under
    # its tag, where it was, and gives the moved entity a copy under a new tag. Such a member
    # keeps its tag. The box is compared as well, in case gmsh reused the tag.
    stayed(m) =
        partner[m] != m &&
        m in present &&
        at(gmsh.model.getBoundingBox(m...), boxes[m], (0, 0, 0))
    for (nm, d, members) in groups
        followed = [m for m in members if haskey(partner, m) && !stayed(m)]
        # Every member is shared with an entity that stays, so gmsh left the group alone.
        isempty(followed) && continue
        for m in followed
            at(gmsh.model.getBoundingBox(partner[m]...), boxes[m], shift) || error(
                "translate!: could not find where $m of group $(repr(nm)) (dim $d) " *
                "moved to. Re-register the group with `sm[name] = dimtags`."
            )
        end
        # A group whose members all moved is gone from gmsh; `set_group!` would otherwise
        # try to remove its old tag.
        _group_is_live(sm, nm, d) || delete!(dimgroupdict(sm, d), nm)
        moved = Set(followed)
        set_group!(sm, [m in moved ? partner[m] : m for m in members], nm)
    end
end
function translate!(sm::SolidModel, groupname, dx, dy, dz, groupdim=2; copy=true)
    if !hasgroup(sm, groupname, groupdim)
        @error "translate!(sm, $groupname, $dx, $dy, $dz, $groupdim; copy=$copy): ($groupname, $groupdim) is not a physical group."
        return Tuple{Int32, Int32}[]
    end
    return translate!(sm[groupname, groupdim], dx, dy, dz; copy=copy)
end

"""
    extrude_z!(g::PhysicalGroup, dz; num_elements=[], heights=[], recombine=false)
    extrude_z!(sm::SolidModel, groupname, dz, groupdim=2; num_elements=[], heights=[], recombine=false)

Extrude the entities in `g` in the `z` direction by `dz`.

If the `num_elements` vector is not
empty, also extrude the mesh: the entries in `num_elements` give the number of
elements in each layer. If the `heights` vector is not empty, it provides the
(cumulative) height of the different layers, normalized to 1. If `recombine` is
set, recombine the mesh in the layers.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.
"""
function extrude_z!(g::PhysicalGroup, dz; num_elements=[], heights=[], recombine=false)
    dzu = ustrip(STP_UNIT, dz)
    return kernel(g).extrude(
        dimtags(g),
        zero(dzu),
        zero(dzu),
        dzu,
        num_elements,
        heights,
        recombine
    )
end
function extrude_z!(sm::SolidModel, groupname, dz, groupdim=2; kwargs...)
    if !hasgroup(sm, groupname, groupdim)
        @info "extrude_z!(sm, $groupname, $dz, $groupdim): ($groupname, $groupdim) is not a physical group."
        return Tuple{Int32, Int32}[]
    end
    return extrude_z!(sm[groupname, groupdim], dz; kwargs...)
end
"""
    revolve!(g::AbstractPhysicalGroup, x, y, z, ax, ay, az, θ)
    revolve!(sm::SolidModel, groupname, groupdim, x, y, z, ax, ay, az, θ)

Extrude the entities in `g` using a rotation of `θ` radians around the axis of revolution
through `(x, y, z)` in the direction `(ax, ay, az)`. The point and direction may each
be unitful or unitless.

When the mesh is extruded the angle should be strictly smaller than 2π.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.
"""
function revolve!(g::AbstractPhysicalGroup, x, y, z, ax, ay, az, θ)
    point = x isa Length ? ustrip.(STP_UNIT, (x, y, z)) : (x, y, z)
    axis = ustrip.(unit(ax), (ax, ay, az))
    outdimtags = kernel(g).revolve(dimtags(g), point..., axis..., θ)
    return outdimtags
end
function revolve!(sm::SolidModel, groupname, groupdim, args...)
    if !hasgroup(sm, groupname, groupdim)
        @error "revolve!(sm, $groupname, $groupdim, $args): ($groupname, $groupdim) is not a physical group."
        return Tuple{Int32, Int32}[]
    end
    return revolve!(sm[groupname, groupdim], args...)
end

"""
    +(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup)

Equivalent to `union_geom!(object, tool)`. Can be used as an infix (`object + tool`).
"""
Base.:+(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup) =
    union_geom!(object, tool)

"""
    ∪(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup)

Equivalent to `union_geom!(object, tool)`. Can be used as an infix (`object ∪ tool`).
"""
Base.:∪(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup) =
    union_geom!(object, tool)

"""
    -(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup)

Equivalent to `difference_geom!(object, tool)`. Can be used as an infix (`object - tool`).
"""
Base.:-(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup) =
    difference_geom!(object, tool)

"""
    *(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup)

Equivalent to `intersect_geom!(object, tool)`. Can be used as an infix (`object * tool`).
"""
Base.:*(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup) =
    intersect_geom!(object, tool)

"""
    ∩(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup)

Equivalent to `intersect_geom!(object, tool)`. Can be used as an infix (`object ∩ tool`).
"""
Base.:∩(object::AbstractPhysicalGroup, tool::AbstractPhysicalGroup) =
    intersect_geom!(object, tool)

"""
    union_geom!(
        object::Union{PhysicalGroup, AbstractArray{<:AbstractPhysicalGroup}},
        tool::Union{PhysicalGroup, AbstractArray{<:AbstractPhysicalGroup}};
        tag=-1,
        remove_object=false,
        remove_tool=false
    )

Create the geometric union (the fusion) of the groups `object` and `tool`.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.

If `tag` is positive, try to set the tag explicitly (only valid if the boolean operation
results in a single entity). Remove the object if `remove_object` is set. Remove
the tool if `remove_tool` is set.

The operators `+` and `∪` can be used as synonymous infix operators.
"""
function union_geom!(
    object::Union{PhysicalGroup, AbstractArray{<:AbstractPhysicalGroup}},
    tool::Union{PhysicalGroup, AbstractArray{<:AbstractPhysicalGroup}};
    tag=-1,
    remove_object=false,
    remove_tool=false
)
    if !isa(kernel(object), OpenCascade)
        throw(ArgumentError("Only OpenCascade kernel supports union_geom!"))
    end
    return _fuse!(
        kernel(object),
        object,
        tool;
        tag=tag,
        remove_object=remove_object,
        remove_tool=remove_tool
    )
end

"""
    union_geom!(sm::SolidModel, object::Union{String, Symbol}, tool::Union{String, Symbol}, d1=2, d2=2;
        tag=-1,
        remove_object=false,
        remove_tool=false)

Create the geometric union of groups with `Symbol` or `String` names `object, tool` in `sm`.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.

The dimensions of the object and tool groups can be specified as `d1` and `d2`, respectively.
The dimension defaults to 2 (surfaces).

If `tag` is positive, try to set the tag explicitly (only valid if the boolean operation
results in a single entity). Remove the object if `remove_object` is set. Remove
the tool if `remove_tool` is set.

If only one of `object` or `tool` is a physical group in `sm`, will perform union of physical group with
itself, if neither are present will return an empty array.
"""
function union_geom!(
    sm::SolidModel,
    object::Union{String, Symbol},
    tool::Union{String, Symbol},
    d1=2,
    d2=2;
    kwargs...
)
    if !hasgroup(sm, object, d1) && hasgroup(sm, tool, d2)
        @info "union_geom!(sm, $object, $tool, $d1, $d2): ($object, $d1) is not a physical group, using only ($tool, $d2)."
        return union_geom!(sm[tool, d2], sm[tool, d2]; kwargs..., remove_object=false)
    elseif hasgroup(sm, object, d1) && !hasgroup(sm, tool, d2)
        @info "union_geom!(sm, $object, $tool, $d1, $d2): ($tool, $d2) is not a physical group, using only ($object, $d1)."
        return union_geom!(sm[object, d1], sm[object, d1]; kwargs..., remove_tool=false)
    elseif !hasgroup(sm, object, d1) && !hasgroup(sm, tool, d2)
        @error "union_geom!(sm, $object, $tool, $d1, $d2): ($object, $d1) and ($tool, $d2) are not physical groups."
        return Tuple{Int32, Int32}[]
    else
        return union_geom!(sm[object, d1], get(sm, tool, d2, sm[object, d1]); kwargs...)
    end
end

union_geom!(sm::SolidModel, object, d::Int=2; remove_object=true, kwargs...) =
    union_geom!(sm, object, object, d, d; remove_object, kwargs...)

function union_geom!(
    sm::SolidModel,
    object::Union{String, Symbol},
    d::Int=2;
    remove_object=true,
    kwargs...
)
    # Check if there's only one dimtag in this group -- if so can skip!
    if !hasgroup(sm, object, d)
        @error "union_geom!(sm, $object, $d): ($object, $d) is not a physical group."
    else
        dt = dimtags(sm[object, d])
        if length(dt) <= 1
            length(dt) == 1 &&
                @info "union_geom!(sm, $object, $d): ($object, $d) is a single entity, skipping union"
            length(dt) == 0 &&
                @info "union_geom!(sm, $object, $d): ($object, $d) is empty, skipping union"
            return dt
        end
    end
    return union_geom!(sm, object, object, d, d; remove_object, kwargs...)
end

function union_geom!(
    sm::SolidModel,
    object,
    tool,
    d1=2,
    d2=2;
    remove_object=false,
    remove_tool=false,
    kwargs...
)
    object = object isa Vector ? object : [object]
    tool = tool isa Vector ? tool : [tool]
    valid_object = filter(x -> SolidModels.hasgroup(sm, x, d1), object)
    valid_tool = filter(x -> SolidModels.hasgroup(sm, x, d2), tool)
    if valid_object != object
        invalid_object = setdiff(object, valid_object)
        @info "union_geom!(sm, $object, $tool, $d1, $d2): invalid arguments ($invalid_object, $d1)"
    end
    if valid_tool != tool
        invalid_tool = setdiff(tool, valid_tool)
        @info "union_geom!(sm, $object, $tool, $d1, $d2): invalid arguments ($invalid_tool, $d2)"
    end
    if isempty(valid_object) && isempty(valid_tool)
        @error "union_geom!(sm, $object, $tool, $d1, $d2): insufficient valid arguments"
        return Tuple{Int32, Int32}[]
    end

    dt = union_geom!(
        isempty(valid_object) ? getindex.(sm, valid_tool, d2) :
        getindex.(sm, valid_object, d1),
        isempty(valid_tool) ? getindex.(sm, valid_object, d1) :
        getindex.(sm, valid_tool, d2);
        remove_object,
        remove_tool,
        kwargs...
    )

    # Actual entities were deleted as part of the operation, just empty the groups.
    if remove_object
        remove_group!.(getindex.(sm, valid_object, d1), remove_entities=false)
    end
    if remove_tool
        remove_group!.(
            getindex.(
                sm,
                remove_object ? setdiff(valid_tool, valid_object) : valid_tool,
                d2
            ),
            remove_entities=false
        )
    end
    return dt
end

"""
    intersect_geom!(
        object::Union{PhysicalGroup, AbstractArray{PhysicalGroup}},
        tool::Union{PhysicalGroup, AbstractArray{PhysicalGroup}};
        tag=-1,
        remove_object=false,
        remove_tool=false
    )

Create the geometric intersection (the common parts) of the groups `object` and `tool`.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.

If `tag` is positive, try to set the tag explicitly (only valid if the boolean operation
results in a single entity). Remove the object if `remove_object` is set. Remove
the tool if `remove_tool` is set.

The operators `*` and `∩` can be used as synonymous infix operators.
"""
function intersect_geom!(
    object::Union{PhysicalGroup, AbstractArray{PhysicalGroup}},
    tool::Union{PhysicalGroup, AbstractArray{PhysicalGroup}};
    tag=-1,
    remove_object=false,
    remove_tool=false
)
    if !isa(kernel(object), OpenCascade)
        throw(ArgumentError("Only OpenCascade kernel supports intersect_geom!"))
    end
    return _intersect!(
        kernel(object),
        object,
        tool;
        tag=tag,
        remove_object=remove_object,
        remove_tool=remove_tool
    )
end

"""
    intersect_geom!(sm::SolidModel, object::Union{String, Symbol}, tool::Union{String, Symbol}, d1=2, d2=2;
        tag=-1,
        remove_object=false,
        remove_tool=false)

Create the geometric intersection (the common parts) of groups with `Symbol` or `String` names `object, tool` in `sm`.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.

The dimensions of the object and tool groups can be specified as `d1` and `d2`, respectively.
The dimension defaults to 2 (surfaces).

If the `tag` is positive, try to set the tag explicitly (only valid if the boolean operation
results in a single entity). Remove the object if `remove_object` is set. Remove
the tool if `remove_tool` is set.

If `tool` or `object` are not physical groups in `sm`, will error and return an empty dimtag array.
"""
function intersect_geom!(
    sm::SolidModel,
    object::Union{String, Symbol},
    tool::Union{String, Symbol},
    d1=2,
    d2=2;
    kwargs...
)
    if !hasgroup(sm, object, d1)
        @error "intersect_geom!(sm, $object, $tool, $d1, $d2): ($object, $d1) is not a physical group."
        return Tuple{Int32, Int32}[]
    elseif !hasgroup(sm, tool, d2)
        @error "intersect_geom!(sm, $object, $tool, $d1, $d2): ($tool, $d2) is not a physical group."
        return Tuple{Int32, Int32}[]
    end
    return intersect_geom!(sm[object, d1], sm[tool, d2]; kwargs...)
end

function intersect_geom!(
    sm::SolidModel,
    object,
    tool,
    d1=2,
    d2=2;
    remove_tool=false,
    remove_object=false,
    kwargs...
)
    object = object isa Vector ? object : [object]
    tool = tool isa Vector ? tool : [tool]
    valid_object = filter(x -> SolidModels.hasgroup(sm, x, d1), object)
    valid_tool = filter(x -> SolidModels.hasgroup(sm, x, d2), tool)
    if valid_object != object
        invalid_object = setdiff(object, valid_object)
        @info "intersect_geom!(sm, $object, $tool, $d1, $d2): invalid arguments ($invalid_object, $d1)"
    end
    if valid_tool != tool
        invalid_tool = setdiff(tool, valid_tool)
        @info "intersect_geom!(sm, $object, $tool, $d1, $d2): invalid arguments ($invalid_tool, $d2)"
    end

    if isempty(valid_object) || isempty(valid_tool)
        @error "intersect_geom!(sm, $object, $tool, $d1, $d2): insufficient valid arguments"
        return Tuple{Int32, Int32}[]
    end

    dt = intersect_geom!(
        getindex.(sm, valid_object, d1),
        getindex.(sm, valid_tool, d2);
        remove_object,
        remove_tool,
        kwargs...
    )

    # Actual entities were deleted as part of the operation, just empty the groups.
    if remove_object
        remove_group!.(getindex.(sm, valid_object, d1), remove_entities=false)
    end
    if remove_tool
        remove_group!.(
            getindex.(
                sm,
                remove_object ? setdiff(valid_tool, valid_object) : valid_tool,
                d2
            ),
            remove_entities=false
        )
    end
    return dt
end

"""
    restrict_to_volume!(sm::SolidModel, volume)

Checks if all surfaces and volumes are contained within `sm[volume, 3]`, and if not performs
an intersection operation replacing all entities and groups with their intersection with
`sm[volume, 3]`.

Preserves the meaning of existing groups by assigning to them the (possibly new) entities
corresponding to that group's intersection with the volume.
"""
function restrict_to_volume!(sm::SolidModel, volume)

    # Check if the subtraction of the bounding volume from all surfaces and volumes is the
    # empty set.
    dims = SVector(3, 2, 1)
    groups =
        [(name, dimtags(pg)) for dim in dims for (name, pg) in pairs(dimgroupdict(sm, dim))]
    allents = vcat([gmsh.model.get_entities(dim) for dim in dims]...)

    out_dim_tags, _ = kernel(sm).cut(allents, dimtags(sm[volume, 3]), -1, false, false)
    isempty(out_dim_tags) && return dimtags(sm[volume, 3])

    # There were entities found after cutting, the restricting volume is a subset of the
    # rendered geometry, will need to perform the intersection.
    kernel(sm).remove(out_dim_tags, true)
    _synchronize!(sm)

    dims = SVector(3, 2, 1, 0)
    groups =
        [(name, dimtags(pg)) for dim in dims for (name, pg) in pairs(dimgroupdict(sm, dim))]
    allents = vcat([gmsh.model.get_entities(dim) for dim in dims]...)
    out_dim_tags, out_dim_tags_map =
        kernel(sm).intersect(allents, dimtags(sm[volume, 3]), -1, true, true)
    _synchronize!(sm)
    for (name, dim_tags) in groups
        isempty(dim_tags) && continue
        sm[name] = vcat((out_dim_tags_map[indexin(dim_tags, allents)])...)
    end
    return dimtags(sm[volume, 3])
end

"""
    difference_geom!(
        object::Union{PhysicalGroup, AbstractArray{PhysicalGroup}},
        tool::Union{PhysicalGroup, AbstractArray{PhysicalGroup}};
        tag=-1,
        remove_object=false,
        remove_tool=false
    )

Create the geometric difference of the groups `object` and `tool`.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.

If `tag` is positive, try to set the tag explicitly (only valid if the boolean operation
results in a single entity). Remove the object if `remove_object` is set. Remove
the tool if `remove_tool` is set.

The operator `-` can be used as a synonymous infix operator.
"""
function difference_geom!(
    object::Union{PhysicalGroup, AbstractArray{PhysicalGroup}},
    tool::Union{PhysicalGroup, AbstractArray{PhysicalGroup}};
    tag=-1,
    remove_object=false,
    remove_tool=false
)
    if !isa(kernel(object), OpenCascade)
        throw(ArgumentError("Only OpenCascade kernel supports difference_geom!"))
    end
    return _cut!(
        kernel(object),
        object,
        tool;
        tag=tag,
        remove_object=remove_object,
        remove_tool=remove_tool
    )
end

"""
    difference_geom!(sm::SolidModel, object::Union{String, Symbol}, tool::Union{String, Symbol}, d1=2, d2=2;
        tag=-1,
        remove_object=false,
        remove_tool=false)

Create the geometric difference of groups with `Symbol` or `String` names `object, tool` in `sm`.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.

The dimensions of the object and tool groups can be specified as `d1` and `d2`, respectively.
The dimension defaults to 2 (surfaces).

If the `tag` is positive, try to set the tag explicitly (only valid if the boolean operation
results in a single entity). Remove the object if `remove_object` is set. Remove
the tool if `remove_tool` is set.

If `object` is not a physical group in `sm`, will error and return an empty dimtag array. If
`tool` is not a physical group in `sm`, will return dimtags of `object`.
"""
function difference_geom!(
    sm::SolidModel,
    object::Union{String, Symbol},
    tool::Union{String, Symbol},
    d1=2,
    d2=2;
    kwargs...
)
    if !hasgroup(sm, object, d1)
        @error "difference_geom!(sm, $object, $tool, $d1, $d2): ($object, $d1) is not a physical group."
        return Tuple{Int32, Int32}[]
    elseif !hasgroup(sm, tool, d2)
        @info "difference_geom!(sm, $object, $tool, $d1, $d2): ($tool, $d2) is not a physical group, using only ($object, $d1)."
        return dimtags(sm[object, d1])
    end
    return difference_geom!(sm[object, d1], sm[tool, d2]; kwargs...)
end

"""
    difference_geom!(sm::SolidModel, object, tool, d1=2, d2=2; remove_tool=false,
    remove_object=false, kwargs...)

Create the geometric difference of groups `object` and `tool` which can be collections of
`Union{String, Symbol}`.
"""
function difference_geom!(
    sm::SolidModel,
    object,
    tool,
    d1=2,
    d2=2;
    remove_object=false,
    remove_tool=false,
    kwargs...
)
    object = object isa Vector ? object : [object]
    tool = tool isa Vector ? tool : [tool]
    valid_object = filter(x -> SolidModels.hasgroup(sm, x, d1), object)
    valid_tool = filter(x -> SolidModels.hasgroup(sm, x, d2), tool)
    if valid_object != object
        invalid_object = setdiff(object, valid_object)
        @info "difference_geom!(sm, $object, $tool, $d1, $d2): invalid arguments ($invalid_object, $d1)"
    end
    if valid_tool != tool
        invalid_tool = setdiff(tool, valid_tool)
        @info "difference_geom!(sm, $object, $tool, $d1, $d2): invalid arguments ($invalid_tool, $d2)"
    end

    if isempty(valid_object)
        @error "difference_geom!(sm, $object, $tool, $d1, $d2): insufficient valid arguments"
        return Tuple{Int32, Int32}[]
    end
    if isempty(valid_tool)
        return vcat(dimtags.(getindex.(sm, valid_object, d1))...)
    end

    dt = difference_geom!(
        getindex.(sm, valid_object, d1),
        getindex.(sm, valid_tool, d2);
        remove_object,
        remove_tool,
        kwargs...
    )

    # Actual entities were deleted as part of the operation, just empty the groups.
    if remove_object
        remove_group!.(getindex.(sm, valid_object, d1), remove_entities=false)
    end
    if remove_tool
        remove_group!.(
            getindex.(
                sm,
                remove_object ? setdiff(valid_tool, valid_object) : valid_tool,
                d2
            ),
            remove_entities=false
        )
    end
    return dt
end

"""
    fragment_geom!(
        object::Union{PhysicalGroup, AbstractArray{PhysicalGroup}},
        tool::Union{PhysicalGroup, AbstractArray{PhysicalGroup}};
        tag=-1,
        remove_object=false,
        remove_tool=false
    )

Create the Boolean fragments (general fuse) of the groups `object` and `tool`, making all interfaces conformal.

When applied to entities of different dimensions,
the lower dimensional entities will be automatically embedded in the higher dimensional
entities if they are not on their boundary.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.

If `tag` is positive, try to set the tag explicitly (only valid if the boolean operation
results in a single entity). Remove the object if `remove_object` is set. Remove
the tool if `remove_tool` is set.
"""
function fragment_geom!(
    object::Union{PhysicalGroup, AbstractArray{PhysicalGroup}},
    tool::Union{PhysicalGroup, AbstractArray{PhysicalGroup}};
    tag=-1,
    remove_object=false,
    remove_tool=false
)
    if !isa(kernel(object), OpenCascade)
        throw(ArgumentError("Only OpenCascade kernel supports fragment_geom!"))
    end
    return _fragment!(
        kernel(object),
        object,
        tool;
        tag=tag,
        remove_object=remove_object,
        remove_tool=remove_tool
    )
end

"""
    fragment_geom!(sm::SolidModel, object::Union{String, Symbol}, tool::Union{String, Symbol}, d1=2, d2=2;
        tag=-1,
        remove_object=false,
        remove_tool=false)

Create the Boolean fragments (general fuse) of groups with `Symbol` or `String` names `object, tool` in `sm`, making all interfaces conformal.

When applied to entities of different dimensions,
the lower dimensional entities will be automatically embedded in the higher dimensional
entities if they are not on their boundary.

Return the resulting entities as a vector of `(dimension, entity_tag)` `Tuple`s.

The dimensions of the object and tool groups can be specified as `d1` and `d2`, respectively.
The dimension defaults to 2 (surfaces).

If the `tag` is positive, try to set the tag explicitly (only valid if the boolean operation
results in a single entity). Remove the object if `remove_object` is set. Remove
the tool if `remove_tool` is set.

If only one of `object` or `tool` is a physical group in `sm`, will perform union of physical group with
itself, if neither are present will return an empty array.
"""
function fragment_geom!(
    sm::SolidModel,
    object::Union{String, Symbol},
    tool::Union{String, Symbol},
    d1=2,
    d2=2;
    kwargs...
)
    if !hasgroup(sm, object, d1) && hasgroup(sm, tool, d2)
        @info "fragment_geom!(sm, $object, $tool, $d1, $d2): ($object, $d1) is not a physical group, using only ($tool, $d2)."
        return fragment_geom!(sm[tool, d2], sm[tool, d2]; kwargs..., remove_object=false)
    elseif hasgroup(sm, object, d1) && !hasgroup(sm, tool, d2)
        @info "fragment_geom!(sm, $object, $tool, $d1, $d2): ($tool, $d2) is not a physical group, using only ($object, $d1)."
        return fragment_geom!(sm[object, d1], sm[object, d1]; kwargs..., remove_tool=false)
    elseif !hasgroup(sm, object, d1) && !hasgroup(sm, tool, d2)
        @error "fragment_geom!(sm, $object, $tool, $d1, $d2): ($object, $d1) and ($tool, $d2) are not physical groups."
        return Tuple{Int32, Int32}[]
    else
        return fragment_geom!(sm[object, d1], get(sm, tool, d2, sm[object, d1]); kwargs...)
    end
end

fragment_geom!(sm::SolidModel, object, d::Int=2; kwargs...) =
    fragment_geom!(sm, object, object, d, d; kwargs...)

function fragment_geom!(
    sm::SolidModel,
    object,
    tool,
    d1=2,
    d2=2;
    remove_tool=false,
    remove_object=false,
    kwargs...
)
    object = object isa Vector ? object : [object]
    tool = tool isa Vector ? tool : [tool]
    valid_object = filter(x -> SolidModels.hasgroup(sm, x, d1), object)
    valid_tool = filter(x -> SolidModels.hasgroup(sm, x, d2), tool)
    if valid_object != object
        invalid_object = setdiff(object, valid_object)
        @info "fragment_geom!(sm, $object, $tool, $d1, $d2): invalid arguments ($invalid_object, $d1)"
    end
    if valid_tool != tool
        invalid_tool = setdiff(tool, valid_tool)
        @info "fragment_geom!(sm, $object, $tool, $d1, $d2): invalid arguments ($invalid_tool, $d2)"
    end

    if isempty(valid_object) && isempty(valid_tool)
        @error "fragment_geom!(sm, $object, $tool, $d1, $d2): insufficient valid arguments"
        return Tuple{Int32, Int32}[]
    end

    dt = fragment_geom!(
        isempty(valid_object) ? getindex.(sm, valid_tool, d2) :
        getindex.(sm, valid_object, d1),
        isempty(valid_tool) ? getindex.(sm, valid_object, d1) :
        getindex.(sm, valid_tool, d2);
        remove_object,
        remove_tool,
        kwargs...
    )

    # Actual entities were deleted as part of the operation, just empty the groups.
    if remove_object
        remove_group!.(getindex.(sm, valid_object, d1), remove_entities=false)
    end
    if remove_tool
        remove_group!.(
            getindex.(
                sm,
                remove_object ? setdiff(valid_tool, valid_object) : valid_tool,
                d2
            ),
            remove_entities=false
        )
    end
    return dt
end

"""
    get_boundary(group::AbstractPhysicalGroup; combined=true, oriented=true, recursive=false, direction="all", position="all")
    get_boundary(sm::SolidModel, groupname, dim=2; combined=true, oriented=true, recursive=false, direction="all", position="all")

Get the boundary of the model entities in `group`, given as a vector of (dim, tag) tuples.

Return the boundary of the individual entities (if `combined` is false) or the boundary of
the combined geometrical shape formed by all input entities (if `combined` is true).

Return tags multiplied by the sign of the boundary entity if `oriented` is true.

Apply the boundary operator recursively down to dimension 0 (i.e. to points) if `recursive`
is true.

If `direction` is specified, return only the boundaries perperdicular to the x, y, or z axis. If `position` is also specified,
return only the boundaries at the min or max position along the specified `direction`.
"""
function get_boundary(
    sm::SolidModel,
    group,
    dim=2;
    combined=true,
    oriented=true,
    recursive=false,
    direction="all",
    position="all"
)
    if !hasgroup(sm, group, dim)
        @info "get_boundary(sm, $group, $dim): ($group, $dim) is not a physical group, thus has no boundary."
        return Tuple{Int32, Int32}[]
    end
    return get_boundary(
        sm[group, dim];
        combined=combined,
        oriented=oriented,
        recursive=recursive,
        direction=direction,
        position=position
    )
end
function get_boundary(
    group::AbstractPhysicalGroup;
    combined=true,
    oriented=true,
    recursive=false,
    direction="all",
    position="all"
)
    all_bc_entities = gmsh.model.getBoundary(dimtags(group), combined, oriented, recursive)
    if direction == "all"
        return all_bc_entities
    else
        if lowercase(direction) ∉ ["all", "x", "y", "z"]
            @info "get_boundary(sm, $group): direction $direction is not all, X, Y, or Z, thus has no boundary."
            return Tuple{Int32, Int32}[]
        end
        if lowercase(position) ∉ ["all", "min", "max"]
            @info "get_boundary(sm, $group): position $position is not all, min, or max, thus has no boundary."
            return Tuple{Int32, Int32}[]
        end
        direction_map = Dict("x" => 1, "y" => 2, "z" => 3)
        direction_id = direction_map[lowercase(direction)]
        bboxes = Dict()
        for (dim, tag) in all_bc_entities
            bboxes[tag] = gmsh.model.getBoundingBox(dim, abs(tag))
        end
        target_min = minimum(bbox[direction_id] for bbox in values(bboxes))
        target_max = maximum(bbox[direction_id + 3] for bbox in values(bboxes))

        bc_entities = []
        for (dim, tag) in all_bc_entities
            bbox = bboxes[tag]
            min_val = bbox[direction_id]
            max_val = bbox[direction_id + 3]

            # Check if the boundary is perpendicular to the direction
            !isapprox(min_val, max_val, atol=1e-6) && continue

            # Check if at domain min/max position
            if lowercase(position) == "min" || lowercase(position) == "all"
                isapprox(min_val, target_min, atol=1e-6) && push!(bc_entities, (dim, tag))
            end
            if lowercase(position) == "max" || lowercase(position) == "all"
                isapprox(max_val, target_max, atol=1e-6) && push!(bc_entities, (dim, tag))
            end
        end
        return unique(bc_entities)
    end
end

"""
    set_periodic!(group1::AbstractPhysicalGroup, group2::AbstractPhysicalGroup; dim=2)
    set_periodic!(sm, group1, group2, d1=2, d2=2)

Set the model entities in `group1` and `group2` to be periodic. Only supports `d1` = `d2` = 2
and surfaces in both groups need to be parallel and axis-aligned.
"""
function set_periodic!(
    sm::SolidModel,
    group1::Union{String, Symbol},
    group2::Union{String, Symbol},
    d1=2,
    d2=2
)
    if (d1 != 2 || d2 != 2)
        @info "set_periodic!(sm, $group1, $group2, $d1, $d2) only supports d1 = d2 = 2."
        return Tuple{Int32, Int32}[]
    end
    return set_periodic!(sm[group1, d1], sm[group2, d2]; dim=d1)
end

function set_periodic!(group1::AbstractPhysicalGroup, group2::AbstractPhysicalGroup; dim=2)
    tags1 = [dt[2] for dt in dimtags(group1)]
    tags2 = [dt[2] for dt in dimtags(group2)]

    bbox1 = SolidModels.bounds3d(group1)
    bbox2 = SolidModels.bounds3d(group2)

    # Check if surfaces are aligned with x, y, or z axis
    plane1 = [isapprox(bbox1[i], bbox1[i + 3], atol=1e-6) for i = 1:3]
    plane2 = [isapprox(bbox2[i], bbox2[i + 3], atol=1e-6) for i = 1:3]

    # Set periodicity if both surfaces are perpendicular to the same axis
    dist = [0.0, 0.0, 0.0]
    for i = 1:3
        if plane1[i] && plane2[i]
            dist[i] = bbox1[i] - bbox2[i]
        end
    end
    if isapprox(sum(abs.(dist)), 0.0) || count(!iszero, dist) > 1
        @info "set_periodic! only supports distinct parallel axis-aligned surfaces."
        return Tuple{Int32, Int32}[]
    end

    gmsh.model.mesh.set_periodic(
        dim,
        tags1,
        tags2,
        [1, 0, 0, dist[1], 0, 1, 0, dist[2], 0, 0, 1, dist[3], 0, 0, 0, 1]
    )

    return vcat(dimtags(group1), dimtags(group2))
end

"""
    remove_group!(sm::SolidModel, group::Union{String, Symbol}, dim; recursive=true, remove_entities=true)
    remove_group!(group::PhysicalGroup; recursive=true, remove_entities=true)

Remove entities in `group` from the model, unless they are boundaries of higher-dimensional entities or part of another physical group.

If `recursive` is true, remove all entities on their boundaries, down to dimension zero (points).

Also removes the record of the (now-empty) physical group, and of any other physical group
left empty because its entities were removed with it.

If `remove_entities` is false, only removes the record of the group from the model.
"""
function remove_group!(
    sm::SolidModel,
    group::Union{String, Symbol},
    dim;
    recursive=true,
    remove_entities=true
)
    if !hasgroup(sm, group, dim)
        @info "remove_group!(sm, $group, $dim; recursive=$recursive, remove_entities=$remove_entities): ($group, $dim) is not a physical group."
        return Tuple{Int32, Int32}[]
    end
    return remove_group!(
        sm[group, dim],
        recursive=recursive,
        remove_entities=remove_entities
    )
end

remove_group!(sm::SolidModel, group, dim; kwargs...) =
    reduce(vcat, remove_group!.(sm, group, dim; kwargs...); init=Tuple{Int32, Int32}[])

function remove_group!(group::PhysicalGroup; recursive=true, remove_entities=true)
    sm = group.model
    others = Tuple{String, Int, Vector{Tuple{Int32, Int32}}}[]
    if remove_entities
        gmsh.model.set_current(name(sm))
        dts = dimtags(group)
        # Other groups holding an entity that may be removed along with this group's.
        others = _groups_holding(sm, recursive ? _boundary_closure(dts) : dts)
        kernel(group).remove(dts, recursive)
    end
    gmsh.model.removePhysicalGroups([group.dim, group.grouptag])
    delete!(dimgroupdict(sm, group.dim), group.name)
    # Gmsh drops a group once its last entity is removed. Drop the record of any group that
    # this emptied, so that `sm` lists only groups that exist.
    filter!(((nm, d, _),) -> haskey(dimgroupdict(sm, d), nm), others)
    if !isempty(others)
        _synchronize!(sm)
        for (nm, d, _) in others
            _group_is_live(sm, nm, d) || delete!(dimgroupdict(sm, d), nm)
        end
    end
    return Tuple{Int32, Int32}[]
end

"""
    exclude_groups(sm::SolidModel, group, excluded, d=2)

Return the dimtags of the dimension-`d` physical group `group` that belong to none of the
`excluded` groups (a name or a collection of names) in the same dimension.

This is a set difference on group membership, not a geometric Boolean: entities are kept or
dropped whole, and no geometry is created. Overlapping groups share entities only after
fragmentation, so run this on a fragmented model; before that it finds nothing in common and
returns `group` unchanged. Excluded groups that do not exist are skipped with an info message.
If `group` does not exist, an error is logged and an empty list is returned.

If every entity of `group` is excluded, the physical group `group` is removed from the model
(its entities stay), also when the result is assigned to a different name. Gmsh has no empty
physical groups, and assigning the empty result back to the same name would otherwise leave
the old members in place.

Has the postrender-operation signature, for use in a list of operations applied after
fragmentation, for example
`("vacuum", exclude_groups, ("vacuum", ["substrate", "bump_extrusion"], 3))`.
In `render!`, pass it in `post_fragment_ops`; `postrender_ops` run before fragmentation, where
this does nothing. See also [`apply_precedence`](@ref).
"""
function exclude_groups(sm::SolidModel, group::Union{String, Symbol}, excluded, d=2)
    if !hasgroup(sm, group, d)
        @error "exclude_groups(sm, $group, $excluded, $d): ($group, $d) is not a physical group."
        return Tuple{Int32, Int32}[]
    end
    claimed = Set{Tuple{Int32, Int32}}()
    for name in _group_names(excluded)
        if hasgroup(sm, name, d)
            union!(claimed, dimtags(sm[name, d]))
        else
            @info "exclude_groups(sm, $group, $excluded, $d): ($name, $d) is not a physical group, skipping it."
        end
    end
    keep = filter(dt -> !(dt in claimed), dimtags(sm[group, d]))
    isempty(keep) && remove_group!(sm[group, d]; remove_entities=false)
    return keep
end

# A single name or a collection of names, as Strings. A string is one name, not a sequence of
# characters, and `hasgroup` accepts any string type after conversion.
_group_names(name::Union{AbstractString, Symbol}) = [String(name)]
_group_names(names) = [String(name) for name in names]

"""
    apply_precedence(precedence)

Return postrender operations that make the physical groups in `precedence` mutually
exclusive by priority.

`precedence` contains `(name, dimension)` tuples, highest priority first. Each group loses the
entities it shares with any higher-priority group of the same dimension, so every entity ends
up in exactly one listed group; unlisted groups are unchanged. The result is a vector of
[`exclude_groups`](@ref) operations, which can be splatted into a list of operations alongside
others. They must run after fragmentation, such as in `render!`'s `post_fragment_ops`; before
it, overlapping groups share no entities and nothing changes. A group that loses all of its
entities is removed.
"""
function apply_precedence(precedence)
    entries = [(string(name), Int(d)) for (name, d) in precedence]
    all(0 <= d <= 3 for (_, d) in entries) ||
        throw(ArgumentError("precedence dimensions must be between 0 and 3"))
    allunique(entries) || throw(ArgumentError("precedence entries must be unique"))
    ops = Tuple{String, typeof(exclude_groups), Tuple{String, Vector{String}, Int}}[]
    for (i, (name, d)) in enumerate(entries)
        higher = [n for (n, dn) in entries[1:(i - 1)] if dn == d]
        # The top group of each dimension has nothing above it to exclude.
        isempty(higher) || push!(ops, (name, exclude_groups, (name, higher, d)))
    end
    return ops
end

"""
    connected_components(dim::Int, tags::Vector{Int32})
    connected_components(sm::SolidModel, group::Union{String, Symbol}, dim=2)
    connected_components(sm::SolidModel, groups, dim=2)

Find connected components among SolidModel entities at dimension `dim` with the given `tags` or physical group names.

Two entities are connected if they share any boundary entity (dimension `dim - 1`).
Uses union-find with path compression on the adjacency graph from `gmsh.model.getAdjacencies`.

For `dim == 2`, faces are also connected when a curve embedded in one face's interior bounds
another face in the group. A typical case is two ground planes connected by an airbridge
with 2D "feet": this function detects that they all form one connected component.

Returns a `Vector{Vector{Tuple{Int32, Int32}}}` where each inner vector contains the entity dimtags
of one connected component.

# Notes

  - Requires Gmsh model to be synchronized before calling
  - Requires groups to consist of non-overlapping Boolean fragments with shared edges
    (as guaranteed by `render!`)
  - Contacts through embedded curves require the faces and curves to have been fragmented
    together (as `render!` does); otherwise gmsh does not record the embedding and the contact
    is missed
  - Works for any dimension ≥ 1 (uses dim - 1 boundary adjacencies)
  - For dim=3 (volumes): shares boundary surfaces (dim=2)
  - For dim=2 (surfaces): shares boundary curves (dim=1)
"""
function connected_components(sm::SolidModel, groups, dim=2; kwargs...)
    tags = reduce(vcat, [entitytags(sm[name, dim]) for name in groups], init=Int32[])
    unique!(tags)
    return connected_components(dim, tags; kwargs...)
end
connected_components(sm::SolidModel, group::Union{String, Symbol}, dim=2; kwargs...) =
    connected_components(dim, entitytags(sm[group, dim]); kwargs...)

function connected_components(
    dim::Integer,
    tags::Vector{Int32};
    detect_non_boundary_contacts=false,
    non_boundary_contact_tol=0.0
)
    if detect_non_boundary_contacts != false || !iszero(non_boundary_contact_tol)
        Base.depwarn(
            "The `detect_non_boundary_contacts` and `non_boundary_contact_tol` keywords are " *
            "deprecated and have no effect: non-boundary contacts through embedded curves " *
            "are now always detected. Remove these keywords.",
            :connected_components
        )
    end
    n = length(tags)
    isempty(tags) && return Vector{Tuple{Int32, Int32}}[]
    n == 1 && return [[(Int32(dim), only(tags))]]

    # Build adjacency: map boundary entities to parent entity indices
    boundary_to_parents = Dict{Int32, Vector{Int}}()
    for (i, tag) in enumerate(tags)
        _, downward = gmsh.model.getAdjacencies(dim, tag)
        for btag in downward
            if haskey(boundary_to_parents, btag)
                push!(boundary_to_parents[btag], i)
            else
                boundary_to_parents[btag] = [i]
            end
        end
    end

    # Union-Find with path compression
    parent = collect(1:n)
    function find(x)
        while parent[x] != x
            parent[x] = parent[parent[x]]
            x = parent[x]
        end
        return x
    end
    function unite(a, b)
        ra = find(a)
        rb = find(b)
        return ra != rb && (parent[ra] = rb)
    end

    # Merge entities that share boundary elements
    for (_, parents) in boundary_to_parents
        for j = 2:length(parents)
            unite(parents[1], parents[j])
        end
    end

    # A curve embedded in a face's interior (e.g. an open bridge-leg foot) bounds other faces
    # without being a boundary of the face it lies in, so boundary sharing alone misses it.
    if dim == 2
        for (i, tag) in enumerate(tags)
            for (embedded_dim, embedded_tag) in gmsh.model.mesh.getEmbedded(dim, tag)
                embedded_dim == dim - 1 || continue
                for j in get(boundary_to_parents, embedded_tag, Int[])
                    unite(i, j)
                end
            end
        end
    end

    # Collect components
    components = Dict{Int, Vector{Tuple{Int32, Int32}}}()
    for (i, tag) in enumerate(tags)
        root = find(i)
        if haskey(components, root)
            push!(components[root], (dim, tag))
        else
            components[root] = [(dim, tag)]
        end
    end

    return collect(values(components))
end

"""
    check_port_connectivity(sm::SolidModel, port_names, metal_groups; dim=2) ->
        Dict{String, Symbol}

Classify each lumped port in `port_names` by whether its two terminals are connected through entities in `metal_groups`.

Ports are assumed to be rectangular, with exactly two opposite metal-touching sides.
Invalid ports may be misclassified.

Returns a `Dict` mapping each port name (as `String`) to one of:

  - `:short` — at least two of the port's boundary entities touch metal, and every
    metal-touching boundary lands on the same connected metal component. You can
    trace a path from one terminal of the port to another through entities in
    `metal_groups`, which would make a short circuit at DC.
  - `:open` — the port's metal-touching boundaries land on two or more disconnected
    metal components. There is no path through entities in `metal_groups` from one
    terminal of the port to the other, which would make an open circuit at DC.
  - `:floating` — fewer than two of the port's boundary entities touch metal. The
    port has at most one terminal connected to metal; if used as a Palace lumped
    port, this is generally a configuration error.
  - `:missing` — the named port group does not exist in `sm` or is empty.

Wave ports (2D exterior surface ports) are not handled specially; the `dim=2` path can still
classify them algorithmically but the results are generally not electrically meaningful.

# Arguments

  - `sm::SolidModel`: a rendered solid model. Gmsh must be synchronized (the function
    calls `SolidModels._synchronize!` defensively).
  - `port_names::AbstractVector{<:Union{AbstractString, Symbol}}`: names of port
    physical groups.
  - `metal_groups::AbstractVector{<:Union{AbstractString, Symbol}}`: names of metal
    physical groups. All listed groups are fed into a single "metal" connectivity
    question.

# Keyword arguments

  - `dim=2`: dimension of port and metal groups. `3` is appropriate for volumetric lumped
    ports in a 3D model; `2` would be used for surfaces.

Airbridge style contacts (curves embedded in the interior of a face, like the bridge feet
landing on a ground plane) are detected automatically.

# Algorithm

 1. Compute connected components of the metal groups once via
    [`connected_components`](@ref).
 2. Build a reverse map `entity tag → component index`.
 3. For each port, find its boundary entities (via `gmsh.model.getBoundary`) at
    dimension `dim - 1`, then look up adjacent entities at dimension `dim`
    (via `gmsh.model.getAdjacencies`). Count both the number of port boundary
    entities that touch metal and the number of distinct metal components reached.
    A port with fewer than two metal-touching boundaries is `:floating`; otherwise
    it is `:short` (one component) or `:open` (multiple).

See also [`connected_components`](@ref).
"""
function check_port_connectivity(
    sm::SolidModel,
    port_names,
    metal_groups;
    dim::Integer=2,
    detect_non_boundary_contacts=false,
    non_boundary_contact_tol=0.0
)
    if detect_non_boundary_contacts != false || !iszero(non_boundary_contact_tol)
        Base.depwarn(
            "The `detect_non_boundary_contacts` and `non_boundary_contact_tol` keywords are " *
            "deprecated and have no effect: non-boundary contacts through embedded curves " *
            "are now always detected. Remove these keywords.",
            :check_port_connectivity
        )
    end
    SolidModels._synchronize!(sm)

    # Build connected-components tag → component-index map.
    tag_to_comp = Dict{Int32, Int}()
    if !isempty(metal_groups)
        comps = connected_components(sm, metal_groups, dim)
        for (ci, comp_dimtags) in enumerate(comps)
            for (_, tag) in comp_dimtags
                tag_to_comp[tag] = ci
            end
        end
    end

    results = Dict{String, Symbol}()
    for pn in port_names
        pn_s = string(pn)
        if !SolidModels.hasgroup(sm, pn_s, dim)
            results[pn_s] = :missing
            continue
        end
        port_tags = SolidModels.entitytags(sm[pn_s, dim])
        if isempty(port_tags)
            results[pn_s] = :missing
            continue
        end
        # Boundary faces of the port volume(s).
        port_dimtags = Tuple{Int32, Int32}[(Int32(dim), t) for t in port_tags]
        # getBoundary(dimtags, combined, oriented, recursive)
        boundary = gmsh.model.getBoundary(port_dimtags, false, false, false)
        touched = Set{Int}()
        n_touching_boundaries = 0
        for (bd, bt) in boundary
            # `bt` may be signed (Gmsh convention); use absolute value as the tag.
            upward, _ = gmsh.model.getAdjacencies(bd, abs(bt))
            comps_here = Set{Int}()
            for neighbor in upward
                # Skip the port's own volumes.
                (neighbor in port_tags) && continue
                ci = get(tag_to_comp, neighbor, 0)
                ci == 0 && continue
                push!(comps_here, ci)
            end
            if !isempty(comps_here)
                n_touching_boundaries += 1
                union!(touched, comps_here)
            end
        end
        # A Palace lumped port needs two terminals on metal; a single metal-touching
        # boundary is treated as :floating regardless of how many components it reaches.
        results[pn_s] =
            n_touching_boundaries < 2 ? :floating : length(touched) == 1 ? :short : :open
    end
    return results
end

"""
    check_overlap(sm::SolidModel)

Check for overlap/intersections between SolidModel groups of the same dimension.
Intersections (if any) for entities of dimension dim should have dim-1. Otherwise it means there is overlap.

Return the overlapping groups as a vector of `(group1, group2, dimension)` `Tuple`s.
"""
function check_overlap(sm::SolidModel)
    overlapping_groups = Tuple{String, String, Int}[]
    for dim = 1:3
        for (name1, pg1) in SolidModels.dimgroupdict(sm, dim)
            for (name2, pg2) in SolidModels.dimgroupdict(sm, dim)
                name1 >= name2 && continue
                (
                    isempty(SolidModels.entitytags(pg1)) ||
                    isempty(SolidModels.entitytags(pg2))
                ) && continue
                intersections = intersect_geom!(sm, name1, name2, dim, dim)
                for intersection in intersections
                    if intersection[1] > dim - 1
                        @warn "Overlap of SolidModel groups $name1 and $name2 of dimension $dim."
                        push!(overlapping_groups, (name1, name2, dim))
                    end
                end
            end
        end
    end
    return overlapping_groups
end

# Pairs of groups of the same dimension that share an entity of that dimension, as
# `(group1, group2, dimension)`. After fragmentation, geometry two groups have in common is
# an entity of both, so this finds overlaps without Boolean operations. It misses overlaps
# between entities that were never fragmented against each other.
function shared_entity_overlaps(sm::SolidModel)
    overlaps = Tuple{String, String, Int}[]
    for dim = 1:3
        groups = sort!(
            [(name, Set(entitytags(pg))) for (name, pg) in dimgroupdict(sm, dim)],
            by=first
        )
        for i in eachindex(groups), j = (i + 1):lastindex(groups)
            (name1, tags1), (name2, tags2) = groups[i], groups[j]
            isdisjoint(tags1, tags2) || push!(overlaps, (name1, name2, dim))
        end
    end
    return overlaps
end

"""
    staple_bridge_postrendering(; levels=[], base, bridge, bridge_height=1μm, output="bridge_metal")

Returns a vector of postrendering operations for creating air bridges from a `base` and
`bridge` group. `levels` specifies the indices of levelwise layers to build bridges upon,
for examples `levels = [1,2]` will attempt to form airbridges on the L1 and L2 layers.
Representing air bridges as a metallic staple is a basic modeling simplification made for
purposes of simulation. The support and bridge shapes are intersected to form a bridge
platform which is then connected to the underlying surface with legs which run parallel to
the path.

```
           ______
         >|      |< support
     _____|      |_____
  > |                  |< bridge
  > |_____        _____|
        > |      |
        > |______|
           > /\
           > ||
           > ||< path
```

Outputs a 2D physical group named `output` ("bridge_metal" by default) containing the rectangular
bridge "legs" and "platform".
"""
function staple_bridge_postrendering(;
    levels=[],
    base,
    bridge,
    bridge_height=1μm,
    output="bridge_metal"
)
    steps = Vector{
        Tuple{
            String,
            Function,
            Tuple{String, Any, Vararg{Number}},
            Vararg{Pair{Symbol, Bool}}
        }
    }()

    if isempty(levels)
        append!(
            steps,
            [
                ("_shadow", SolidModels.intersect_geom!, (bridge, base)),
                ("_platform", SolidModels.translate!, ("_shadow", 0μm, 0μm, bridge_height)),
                (
                    "_foot",
                    SolidModels.difference_geom!,
                    (bridge, base),
                    :remove_object => true,
                    :remove_tool => true
                ),
                ("_shadow_bdy", SolidModels.get_boundary, ("_shadow", 2)),
                ("_foot_bdy", SolidModels.get_boundary, ("_foot", 2)),
                ("_leg", SolidModels.intersect_geom!, ("_shadow_bdy", "_foot_bdy", 1, 1)),
                ("_leg", SolidModels.extrude_z!, ("_leg", bridge_height, 1)),
                (
                    "_removed",
                    SolidModels.remove_group!,
                    ("_shadow", 2),
                    :remove_entities => true
                ),
                (
                    "_removed",
                    SolidModels.remove_group!,
                    ("_foot", 2),
                    :remove_entities => true
                ),
                # Combine into bridge metal
                (
                    output,
                    SolidModels.union_geom!,
                    ("_leg", "_platform", 2, 2),
                    :remove_tool => true,
                    :remove_object => true
                )
            ]
        )
        return steps
    end

    for l ∈ levels
        append!(
            steps,
            [
                (
                    "_shadow_L$l",
                    SolidModels.intersect_geom!,
                    (bridge * "_L$l", base * "_L$l")
                ),
                (
                    "_platform_L$l",
                    SolidModels.translate!,
                    # Even layers (0 and 2), are translated downwards.
                    ("_shadow_L$l", 0μm, 0μm, l % 2 == 1 ? bridge_height : -bridge_height)
                ),
                (
                    "_foot_L$l",
                    SolidModels.difference_geom!,
                    (bridge * "_L$l", base * "_L$l"),
                    :remove_object => true,
                    :remove_tool => true
                ),
                ("_shadow_bdy_L$l", SolidModels.get_boundary, ("_shadow_L$l", 2)),
                ("_foot_bdy_L$l", SolidModels.get_boundary, ("_foot_L$l", 2)),
                (
                    "_leg_L$l",
                    SolidModels.intersect_geom!,
                    ("_shadow_bdy_L$l", "_foot_bdy_L$l", 1, 1)
                ),
                # Even layers (0 and 2), are extruded downwards.
                (
                    "_leg_L$l",
                    SolidModels.extrude_z!,
                    ("_leg_L$l", l % 2 == 1 ? bridge_height : -bridge_height, 1)
                ),
                (
                    "_removed",
                    SolidModels.remove_group!,
                    ("_shadow_L$l", 2),
                    :remove_entities => true
                ),
                (
                    "_removed",
                    SolidModels.remove_group!,
                    ("_foot_L$l", 2),
                    :remove_entities => true
                ),
                (
                    "$(output)_L$l",
                    SolidModels.union_geom!,
                    ("_leg_L$l", "_platform_L$l", 2, 2),
                    :remove_tool => true,
                    :remove_object => true
                ),
                # Fold into bridge metal
                (
                    output,
                    SolidModels.union_geom!,
                    (output, "$(output)_L$l", 2, 2),
                    :remove_tool => true
                )
            ]
        )
    end
    return steps
end
