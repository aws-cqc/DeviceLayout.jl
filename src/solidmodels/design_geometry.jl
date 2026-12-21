######## Design velocities: geometry preparation
#
# The boundary loops of the entities that a layout renders, with their planes and
# extrusions, in STP_UNIT.

import DeviceLayout.Clipper
import DeviceLayout: clip
import DeviceLayout.Polygons: _all_contours

# An entity with adaptive curves and its options of `to_polygons`, to sample it again.
struct _AdaptiveEntity
    entity::Any
    options::NamedTuple
end

struct _LayoutEntity
    index::Int # position in the flattened coordinate system
    meta::Meta
    z::Float64
    thickness::Float64
    loops::Vector{Matrix{Float64}} # 2 × n vertices of each boundary loop, in STP_UNIT
    # The entity and its options if `to_polygons` places the vertices of its curves by their
    # shape (`has_adaptive_curves`), so that it may only move rigidly; then its type.
    adaptive::Union{Nothing, _AdaptiveEntity}
    type::Type
    # The exact pieces of the loops of a curvilinear entity, or nothing. Its loops are then
    # their samples at fixed parameters, which are added once its velocities are known.
    pieces::Union{Nothing, Vector{Vector{_Piece}}}
    # The declared velocities of each piece of each loop, as pairs of a parameter and the
    # velocities of the piece's control points (`WithVelocities`), or nothing.
    declared::Union{Nothing, Vector{Vector{Vector{Pair{Symbol, Vector{Point}}}}}}
    # The signed height above its plane to which postrendering raises geometry made from the
    # entity, such as the platform and legs of an air bridge, in STP_UNIT.
    raised::Float64
end

function _layout_entities(cs, map_meta, zmap, thickness, raised=(_) -> 0.0; kwargs...)
    cs isa AbstractCoordinateSystem || throw(
        ArgumentError(
            "the layout function must return an AbstractCoordinateSystem, got $(typeof(cs))"
        )
    )
    flat = flatten(cs)
    entities = _LayoutEntity[]
    for (i, (e, m)) in enumerate(zip(elements(flat), element_metadata(flat)))
        isnothing(map_meta(m)) && continue
        pieces = _curve_loops(e; kwargs...)
        loops = isnothing(pieces) ? _boundary_loops(e; kwargs...) : Matrix{Float64}[]
        isempty(loops) && isnothing(pieces) && continue
        adaptive =
            isnothing(pieces) && has_adaptive_curves(e; kwargs...) ?
            _AdaptiveEntity(e, values(kwargs)) : nothing
        push!(
            entities,
            _LayoutEntity(
                i,
                m,
                _stp_float(zmap(m)),
                _stp_float(thickness(m)),
                loops,
                adaptive,
                DeviceLayout.unstyled_type(e),
                pieces,
                _declared_pieces(e; kwargs...),
                _stp_float(raised(m))
            )
        )
    end
    return entities
end

# The declared velocities of the pieces of an entity's loops: its declared edges, as placed,
# matched to its edges by their ends and middles, and split as its curves are into spans.
function _declared_pieces(e; kwargs...)
    edges = _declared_edges(e; kwargs...)
    isnothing(edges) && return nothing
    exterior, holes =
        _curvilinear_loops(_declared_geometry(_with_declarations(e; kwargs...)))
    declared = [(_stp_point.(d.ends), d) for d in edges]
    # The declared edges by the cell of their first end, to find them in time that grows
    # with their number.
    cell(x) = (round(Int, x[1] / _END_CELL), round(Int, x[2] / _END_CELL))
    byend = Dict{NTuple{2, Int}, Vector{Int}}()
    for (m, (key, _)) in enumerate(declared)
        push!(get!(Vector{Int}, byend, cell(key[1])), m)
    end
    near(x) = (m for dx = -1:1, dy = -1:1 for m in get(byend, cell(x) .+ (dx, dy), Int[]))
    used = falses(length(declared))
    out = Vector{Vector{Pair{Symbol, Vector{Point}}}}[]
    for cp in (exterior, holes...)
        pieces, ranges = _polygon_pieces(cp)
        loop = [Pair{Symbol, Vector{Point}}[] for _ in pieces]
        curve_at = _curve_index(cp)
        for i in eachindex(cp.p)
            c = curve_at[i]
            ends = _stp_point.(_edge_ends(cp, i, c))
            for m in Iterators.flatten((near(ends[1]), near(ends[3])))
                key, d = declared[m]
                forward = all(_close.(key, ends))
                backward = all(_close.(key, reverse(ends)))
                (forward || backward) || continue
                used[m] = true
                for (k, vs) in d.velocities
                    spans = _declared_spans(cp, c, forward ? vs : reverse(vs))
                    for (q, span) in zip(ranges[i], spans)
                        push!(loop[q], k => span)
                    end
                end
                break
            end
        end
        push!(out, loop)
    end
    all(used) || error(
        "An edge with declared velocities is not among the edges of its entity once placed; is the entity's `transform` consistent with `WithVelocities`?"
    )
    return out
end

# The entity with `WithVelocities` among its styles: under the styles that keep its geometry.
_with_declarations(e; kwargs...) = e
function _with_declarations(e::StyledEntity; kwargs...)
    e.sty isa WithVelocities && return e.ent
    e.sty isa OptionalStyle && return _with_declarations(
        StyledEntity(e.ent, _optional_style(e.sty; kwargs...));
        kwargs...
    )
    return _with_declarations(e.ent; kwargs...)
end

_close(p, q) = hypot((p - q)...) <= VELOCITY_MERGE_ATOL
const _END_CELL = 1e-3 # μm, far above the merge tolerance

# The control-point velocities of the spans of edge `i` of `cp`, curve `c` (0 for a straight
# edge), from its declared velocities `vs`.
function _declared_spans(cp, c, vs)
    iszero(c) && return [vs]
    if length(vs) == 3 # a quadratic Bézier curve, raised to the cubic of its B-spline
        v0, v1, v2 = vs
        return [Point[v0, (v0 + 2v1) / 3, (2v1 + v2) / 3, v2]]
    end
    _, knots = Paths._clamped_bspline(cp.curves[c])
    return _span_points(vs, knots)
end

# The boundary loops of an entity as rendered to a solid model: the contours of a clipped
# polygon (not the keyholed polygons of `to_polygons`), or the vertex loops of its polygons.
_boundary_loops(e::ClippedPolygon; kwargs...) = _contour_loops(e)
_boundary_loops(
    e::StyledEntity{T, <:ClippedPolygon, <:Union{Plain, MeshSized}};
    kwargs...
) where {T} = _contour_loops(e.ent)
function _boundary_loops(e::GeometryEntity; kwargs...)
    polys = to_polygons(e; kwargs...)
    loops = Matrix{Float64}[]
    for p in (polys isa AbstractArray ? polys : [polys])
        if p isa ClippedPolygon
            append!(loops, _contour_loops(p))
        elseif _is_self_touching(points(p))
            # A keyholed polygon: its cuts are not edges of the rendered geometry.
            append!(
                loops,
                _contour_loops(
                    clip(
                        Clipper.ClipTypeUnion,
                        [p],
                        typeof(p)[];
                        pfs=Clipper.PolyFillTypeNonZero,
                        pfc=Clipper.PolyFillTypeNonZero
                    )
                )
            )
        else
            loop = _stp_loop(points(p))
            size(loop, 2) >= 3 && push!(loops, loop)
        end
    end
    return loops
end

"""
    has_adaptive_curves(entity; kwargs...)

Whether `to_polygons(entity; kwargs...)` places the vertices of the curves of `entity` by
their shape, so that a vertex is not the same point of a curve once a parameter changes the
curve's shape. [`SolidModels.design_velocities`](@ref) then lets parameters move the entity
only rigidly: the central difference of a vertex would slide along its curve, and the field,
which is linear between vertices, could miss how the curve bends between them. Since a
sampling hides changes of shape below its tolerance, the motion is also checked on a sampling
with `atol` a thousandth of the step's displacement, so `to_polygons` must honour `atol`:
bends of more than 10⁻³ of the parameter's change then fail.

It matters only for entities that are differenced at the vertices of `to_polygons`:
DeviceLayout's curvilinear entities, as the solid model renders them, are differenced at
the data of their curves instead. For the others, it is `false` for entities without curves,
such as polygons, and for curves of lines and arcs, and `true` for B-splines, tapered
offsets, ellipses that are not circles unless `Δθ` is given, and any other entity type. An
entity type that has no curves, or whose `to_polygons` samples them at values of their
parameters that do not depend on the design, such as a fixed number of steps per segment,
declares it with a method that returns `false`. The method may depend on the keyword
arguments that `design_velocities` passes on to `to_polygons`, such as a number of `pieces`
per curve that its `to_polygons` takes:

```julia
SolidModels.has_adaptive_curves(::MyEntity; pieces=nothing, kwargs...) = isnothing(pieces)
```

Between vertices the field is linear, so the error of such a fixed sampling falls as the square
of the number of steps.
"""
has_adaptive_curves(e; kwargs...) = true
has_adaptive_curves(
    ::Union{
        DeviceLayout.Polygon,
        DeviceLayout.Rectangle,
        ClippedPolygon,
        DeviceLayout.Texts.Text,
        DeviceLayout.Polygons.D1
    };
    kwargs...
) = false
has_adaptive_curves(e::StyledEntity; kwargs...) = has_adaptive_curves(e.ent; kwargs...)
has_adaptive_curves(e::AbstractVector; kwargs...) =
    any(x -> has_adaptive_curves(x; kwargs...), e)
# A path node's edges are the curves of `pathtopolys`: the offsets of a turn, for example, are
# arcs for a constant width but not for a taper.
has_adaptive_curves(e::Paths.Node; kwargs...) =
    has_adaptive_curves(DeviceLayout.pathtopolys(e); kwargs...)
has_adaptive_curves(e::CurvilinearPolygon; kwargs...) = any(_is_adaptive, e.curves)
has_adaptive_curves(e::CurvilinearRegion; kwargs...) =
    has_adaptive_curves(e.exterior; kwargs...) ||
    any(h -> has_adaptive_curves(h; kwargs...), e.holes)
has_adaptive_curves(e::Ellipse; Δθ=nothing, kwargs...) =
    isnothing(Δθ) && !DeviceLayout.Polygons.iscircle(e)

# Whether an entity type is DeviceLayout's own, whose discretization DeviceLayout knows.
_devicelayout_type(T::Type) = Base.moduleroot(parentmodule(T)) === DeviceLayout

_is_adaptive(::Paths.Segment) = true
_is_adaptive(::Paths.Straight) = false
_is_adaptive(::Paths.Turn) = false
_is_adaptive(s::Paths.ConstantOffset) = _is_adaptive(s.seg)
_is_adaptive(s::Paths.CompoundSegment) = any(_is_adaptive, s.segments)

_contour_loops(p::ClippedPolygon) =
    [l for l in (_stp_loop(c) for c in _all_contours(p.tree)) if size(l, 2) >= 3]

function _is_self_touching(pts)
    seen = Set{eltype(pts)}()
    for q in pts
        q in seen && return true
        push!(seen, q)
    end
    return false
end

# Vertices in STP_UNIT, without consecutive duplicates or a repeated first vertex.
function _stp_loop(pts)
    xs, ys = Float64[], Float64[]
    for q in pts
        x, y = _stp_float(getx(q)), _stp_float(gety(q))
        !isempty(xs) && xs[end] == x && ys[end] == y && continue
        push!(xs, x)
        push!(ys, y)
    end
    if length(xs) > 1 && xs[1] == xs[end] && ys[1] == ys[end]
        pop!(xs)
        pop!(ys)
    end
    return permutedims(hcat(xs, ys))
end
