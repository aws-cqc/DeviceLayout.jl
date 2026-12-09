######## Design velocities: geometry preparation
#
# The boundary loops of the entities that a layout renders, with their planes and
# extrusions, in STP_UNIT.

import DeviceLayout.Clipper
import DeviceLayout: clip
import DeviceLayout.Polygons: _all_contours

struct _LayoutEntity
    index::Int # position in the flattened coordinate system
    meta::Meta
    z::Float64
    thickness::Float64
    loops::Vector{Matrix{Float64}} # 2 × n vertices of each boundary loop, in STP_UNIT
    # Whether `to_polygons` places the vertices of the entity's curves by their shape, as for
    # B-splines, so that its vertices follow points of its curves only when it moves rigidly
    # (`has_adaptive_curves`), and the type of the entity.
    adaptive::Bool
    type::Type
    # The exact pieces of the loops of a curvilinear entity, or nothing. Its loops are then
    # their samples at fixed parameters, which are added once its velocities are known.
    pieces::Union{Nothing, Vector{Vector{_BezierPiece}}}
end

function _layout_entities(cs, map_meta, zmap, thickness; kwargs...)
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
        push!(
            entities,
            _LayoutEntity(
                i,
                m,
                _stp_float(zmap(m)),
                _stp_float(thickness(m)),
                loops,
                isnothing(pieces) && has_adaptive_curves(e; kwargs...),
                _entity_type(e),
                pieces
            )
        )
    end
    return entities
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
which is linear between vertices, could miss how the curve bends between them.

DeviceLayout answers for its own entity types: `true` for B-splines, tapered offsets, and
ellipses that are not circles unless `Δθ` is given, and `false` for polygons, lines and arcs.
Entity types from other packages are taken to place their vertices by shape. One that has no
curves, or whose `to_polygons` samples them at values of their parameters that do not depend
on the design, such as a fixed number of steps per segment, declares it with a method that
returns `false`. The method may depend on the keyword arguments that `design_velocities`
passes on to `to_polygons`:

```julia
SolidModels.has_adaptive_curves(::MyEntity; steps=nothing, kwargs...) = isnothing(steps)
```

Between vertices the field is linear, so the error of such a fixed sampling falls as the square
of the number of steps.
"""
has_adaptive_curves(e; kwargs...) = !_devicelayout_type(typeof(e))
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

# The type of an entity, inside its styles.
_entity_type(e) = typeof(e)
_entity_type(e::StyledEntity) = _entity_type(e.ent)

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
