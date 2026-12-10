######## Design velocities: declared velocities
#
# A style that declares how an entity's edges move with design parameters, so that
# `design_velocities` needs no layouts at p0 ± h for them. The velocities are those of the
# edges' control points, kept with the edges' ends, so that transformations of the entity
# carry them along whatever they do to the order of its vertices.

import DeviceLayout: GeometryEntityStyle, GeometryEntity, StyledEntity, Transformation
import Unitful

# The ends and middle of one declared edge, in the entity's coordinates, and its control-point
# velocities for each parameter, from the first end to the second.
struct _DeclaredEdge
    ends::NTuple{3, Point}
    velocities::Vector{Pair{Symbol, Vector{Point}}}
end

"""
    WithVelocities(velocities...)
    WithVelocities(entity, velocities...)

A style that declares how the edges of `entity` move with design parameters, so that
[`SolidModels.design_velocities`](@ref) needs no layouts at `p0 ± step` for those
parameters. It leaves the entity's rendering unchanged.

Each of `velocities` is a pair `parameter => edges`. `edges` pairs each edge that the
parameter moves with the velocities of its control points: `i => [v₁, v₂, ...]` for the
edge from vertex `i` to vertex `i + 1` of a polygon or `CurvilinearPolygon`, and
`(l, i) => [...]` for edge `i` of loop `l` of a `CurvilinearRegion`, where loop 1 is the
exterior and loop `1 + h` is hole `h`.

  - A straight edge has the two velocities of its ends.
  - A `Paths.BSpline` edge through n points has the n + 2 velocities of its clamped cubic
    poles. With n = 2 it may instead have the three velocities of the control points of a
    quadratic Bézier curve, which it is if its tangents are twice the differences of those.

A velocity `v` is a `Point` such that `v * δp` is the displacement for a change `δp` of the
parameter: dimensionless for a length parameter, a length for a unitless one. An edge that
a parameter does not list does not move with it, so every edge at a moving vertex must be
listed, with the same velocity there. A straight edge moves linearly, so an edge that a
parameter bends must be a curve.

`design_velocities` checks the declarations, unless `check=false`: it differences the layout
once in a random combination of the declared parameters, and requires that the declared
velocities give the change, and that no entity without declarations moves.

```julia
# A quadratic Bézier part from b0 to b2, whose middle control point b1 moves up with `h`.
part = Paths.BSpline([b0, b2], 2 * (b1 - b0), 2 * (b2 - b1))
side =
    CurvilinearPolygon([b0, b2, b2 + Point(0μm, 30μm), b0 + Point(0μm, 30μm)], [part], [1])
place!(cs, WithVelocities(:h => [1 => [Point(0, 0), Point(0, 1), Point(0, 0)]])(side), meta)
```
"""
struct WithVelocities <: GeometryEntityStyle
    given::Vector{Pair{Symbol, Vector}}
    edges::Union{Nothing, Vector{_DeclaredEdge}}
    # Typed, so that it is not taken for the styles' `Style(entity, args...)`.
    WithVelocities(given::Vector, edges::Union{Nothing, Vector{_DeclaredEdge}}) =
        new(given, edges)
end
WithVelocities(velocities::Pair...) =
    WithVelocities([Symbol(k) => collect(v) for (k, v) in velocities], nothing)
WithVelocities(ent::GeometryEntity, velocities::Pair...) =
    WithVelocities(velocities...)(ent)

# Applied to an entity, the style resolves its edges to their ends.
(s::WithVelocities)(ent::GeometryEntity) = StyledEntity(ent, _resolve(s, ent))

Base.show(io::IO, s::WithVelocities) =
    print(io, "WithVelocities(", join((repr(k) for (k, _) in s.given), ", "), ")")

DeviceLayout.to_polygons(ent::GeometryEntity, ::WithVelocities; kwargs...) =
    to_polygons(ent; kwargs...)
to_primitives(
    sm::SolidModel,
    ent::StyledEntity{T, U, WithVelocities};
    kwargs...
) where {T, U} = to_primitives(sm, ent.ent; kwargs...)

function DeviceLayout.transform(s::WithVelocities, f::Transformation)
    isnothing(s.edges) && throw(
        ArgumentError(
            "apply `WithVelocities` to its entity, as `WithVelocities(...)(entity)`, before transforming it"
        )
    )
    edges = map(s.edges) do e
        return _DeclaredEdge(
            map(f, e.ends),
            [k => [_linear_part(f, v) for v in vs] for (k, vs) in e.velocities]
        )
    end
    return WithVelocities(s.given, edges)
end

# The image of the vector `v` under the linear part of `f`.
function _linear_part(f, v::Point)
    q = 1.0μm / oneunit(v.x) # so that v * q is a length
    w = f(Point(v.x * q, v.y * q)) - f(Point(0.0μm, 0.0μm))
    return Point(w.x / q, w.y / q)
end

# The declared edges of `s` on the entity `ent`, with their ends and middles, checked.
function _resolve(s::WithVelocities, ent)
    exterior, holes = _curvilinear_loops(_declared_geometry(ent))
    cps = [exterior; holes]
    curve_at = map(_curve_index, cps)
    edges = Dict{NTuple{2, Int}, _DeclaredEdge}()
    for (k, list) in s.given, (key, vs) in list
        l, i = key isa Integer ? (1, Int(key)) : (Int(key[1]), Int(key[2]))
        (1 <= l <= length(cps) && 1 <= i <= length(cps[l].p)) || throw(
            ArgumentError(
                "parameter :$k declares the velocity of edge $key, which the entity does not have"
            )
        )
        cp, c = cps[l], curve_at[l][i]
        e = get!(edges, (l, i)) do
            return _DeclaredEdge(_edge_ends(cp, i, c), Pair{Symbol, Vector{Point}}[])
        end
        any(v -> first(v) == k, e.velocities) &&
            throw(ArgumentError("parameter :$k declares the velocity of edge $key twice"))
        push!(e.velocities, k => Point[_declared_point(v) for v in vs])
        _check_edge_velocities(cp, i, c, k, length(vs))
    end
    _check_shared_vertices(cps, edges)
    return WithVelocities(s.given, collect(values(edges)))
end

_declared_point(v::Point) = v
_declared_point(v) = Point(v[1], v[2])

function _check_edge_velocities(cp, i, c, k, n)
    if iszero(c)
        n == 2 || throw(
            ArgumentError(
                "parameter :$k gives $n velocities for the straight edge $i, which moves with its 2 ends; an edge that a parameter bends must be a curve"
            )
        )
    elseif cp.curves[c] isa Paths.BSpline
        m = length(cp.curves[c].p)
        (n == m + 2 || (m == 2 && n == 3)) || throw(
            ArgumentError(
                "parameter :$k gives $n velocities for edge $i, a B-spline through $m points, which has $(m + 2) poles" *
                (m == 2 ? ", or 3 control points as a quadratic Bézier curve" : "")
            )
        )
    else
        throw(
            ArgumentError(
                "parameter :$k declares the velocity of edge $i, a $(nameof(typeof(cp.curves[c]))); declared edges must be straight or B-splines"
            )
        )
    end
end

# At each vertex, the declared edges on either side must give it the same velocity, and an
# edge without a declaration requires that it does not move.
function _check_shared_vertices(cps, edges)
    for (l, cp) in enumerate(cps), i in eachindex(cp.p)
        before = get(edges, (l, mod1(i - 1, length(cp.p))), nothing)
        after = get(edges, (l, i), nothing)
        names = Symbol[]
        for e in (before, after)
            isnothing(e) || append!(names, first.(e.velocities))
        end
        for k in unique!(names)
            vb, va = _end_velocity(before, k, last), _end_velocity(after, k, first)
            scale = max(_norm(vb), _norm(va))
            iszero(scale) && continue
            d =
                isnothing(vb) ? _norm(va) :
                isnothing(va) ? _norm(vb) : _difference(vb, va, k)
            d <= 1e-9 * scale || throw(
                ArgumentError(
                    "parameter :$k moves vertex $i of loop $l with different velocities on its two edges" *
                    (
                        isnothing(vb) || isnothing(va) ?
                        ", one of which it does not list" : ""
                    )
                )
            )
        end
    end
end

# The velocity of edge `e` for parameter `k` at its first or last control point (`which`), or
# nothing if `e` does not declare `k`.
function _end_velocity(e, k, which)
    isnothing(e) && return nothing
    for (name, vs) in e.velocities
        name == k && return which(vs)
    end
    return nothing
end

# The size of a velocity, in the preferred units of its own, so that velocities given in
# different units compare.
_norm(::Nothing) = 0.0
_norm(v::Point) = hypot(_magnitude(v.x), _magnitude(v.y))
_magnitude(x::Unitful.Quantity) = Float64(ustrip(Unitful.upreferred(x)))
_magnitude(x::Real) = Float64(x)

function _difference(a::Point, b::Point, k)
    try
        return _norm(a - b)
    catch e
        e isa Unitful.DimensionError || rethrow()
        throw(ArgumentError("parameter :$k gives velocities of different dimensions"))
    end
end

# The declared edges of an entity, from the `WithVelocities` among its styles that keep its
# geometry, or nothing. Optional styles are chosen as the keyword arguments say.
_declared_edges(e; kwargs...) = nothing
function _declared_edges(e::StyledEntity; kwargs...)
    if e.sty isa WithVelocities
        s = isnothing(e.sty.edges) ? _resolve(e.sty, e.ent) : e.sty
        return s.edges
    end
    e.sty isa _KeepsGeometry && return _declared_edges(e.ent; kwargs...)
    e.sty isa OptionalStyle && return _declared_edges(
        StyledEntity(e.ent, _optional_style(e.sty; kwargs...));
        kwargs...
    )
    # A style that changes the geometry, such as `Rounded`, around declarations: they would
    # not be those of the rendered edges.
    isnothing(_declared_edges(e.ent; kwargs...)) || throw(
        ArgumentError(
            "velocities are declared under a style that changes the entity's geometry ($(e.sty)); apply the style first"
        )
    )
    return nothing
end
