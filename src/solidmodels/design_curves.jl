######## Design velocities: exact curves
#
# The boundary of a curvilinear entity as the solid model renders it: loops of pieces, each a
# line or a Bézier span of a B-spline, from the same data that `_add_loop!` renders. A
# piece's velocity is that of its control points, which are differenced at p0 ± h or
# declared, so that no vertex has to be matched; the pieces are then sampled at fixed
# parameters for the in-plane fields.

import DeviceLayout: Paths, CurvilinearPolygon, CurvilinearRegion, StyledEntity, Plain
import DeviceLayout: MeshSized, WithDirection

# A polynomial Bézier span in STP_UNIT: a line (degree 1) or a span of a B-spline (degree
# 3), with control points `points`.
struct _BezierPiece
    points::Vector{SVector{2, Float64}}
end

_degree(p::_BezierPiece) = length(p.points) - 1
# A piece's data, whose derivative is its velocity: its control points, x and y in turn.
_data(p::_BezierPiece) = reduce(vcat, p.points)
_ndata(p::_BezierPiece) = 2 * length(p.points)

# The Bernstein polynomials of degree `n` at `t`.
function _bernstein(n, t)
    b = zeros(n + 1)
    b[1] = 1.0
    for j = 1:n, i = (j + 1):-1:1
        b[i] = (1 - t) * b[i] + (i > 1 ? t * b[i - 1] : 0.0)
    end
    return b
end

# The point of the curve of control points `c` (2-vectors, or the data `d` of a piece) at
# `t`, and its derivative with respect to `t`.
function _bezier_point(c::AbstractVector{<:SVector{2}}, t)
    b = _bernstein(length(c) - 1, t)
    return sum(b[i] * c[i] for i in eachindex(c))
end
_bezier_point(d::AbstractVector{Float64}, t) =
    _bezier_point([SVector(d[2i - 1], d[2i]) for i = 1:(length(d) ÷ 2)], t)
function _bezier_tangent(c::AbstractVector{<:SVector{2}}, t)
    n = length(c) - 1
    n == 0 && return zero(SVector{2, Float64})
    b = _bernstein(n - 1, t)
    return n * sum(b[i] * (c[i + 1] - c[i]) for i = 1:n)
end

_position(p::_BezierPiece, t) = _bezier_point(p.points, t)
_tangent(p::_BezierPiece, t) = _bezier_tangent(p.points, t)
# The velocity at `t` of a piece whose data moves with the derivative `d`.
_velocity(::_BezierPiece, d::AbstractVector{Float64}, t) = _bezier_point(d, t)

# The largest deviation from the chord of a Bézier curve of degree n whose control points'
# second differences are at most `s`, per step of 1 / m of its parameter: n (n - 1) s / (8 m²).
function _bend(c::AbstractVector{<:SVector{2}})
    length(c) < 3 && return 0.0
    n = length(c) - 1
    s = maximum(hypot((c[i] - 2c[i + 1] + c[i + 2])...) for i = 1:(n - 1))
    return n * (n - 1) * s / 8
end
_bend(d::AbstractVector{Float64}) =
    _bend([SVector(d[2i - 1], d[2i]) for i = 1:(length(d) ÷ 2)])

# The number of equal steps of the parameter in which a piece is sampled, so that its chords
# stay within `atol` of the curve, and the velocities between samples, interpolated
# linearly, within `rtol` of each parameter's largest velocity `vmax[j]` (velocities `dv`
# are pairs `j => data derivative`).
function _sample_steps(p::_BezierPiece, dv, vmax, atol, rtol)
    m = sqrt(_bend(p.points) / atol)
    for (j, d) in dv
        iszero(vmax[j]) && continue
        m = max(m, sqrt(_bend(d) / (rtol * vmax[j])))
    end
    return max(1, ceil(Int, m))
end

######## The pieces of DeviceLayout's curvilinear entities

# The loops of pieces of the boundary of `e` as the solid model renders it, or nothing for
# entities whose curves are not all lines and B-splines, and for polygons without declared
# velocities: they are differentiated at their vertices.
_curve_loops(e; kwargs...) = nothing
_curve_loops(e::CurvilinearRegion; kwargs...) = _region_loops(e.exterior, e.holes)
_curve_loops(e::CurvilinearPolygon; kwargs...) = _region_loops(e, CurvilinearPolygon[])
# Styles that leave the geometry unchanged, as `to_primitives` passes them through.
_curve_loops(
    e::StyledEntity{T, U, <:Union{Plain, MeshSized, WithDirection}};
    kwargs...
) where {T, U} = _curve_loops(e.ent; kwargs...)
# An entity with declared velocities is differentiated at its pieces, lines included.
function _curve_loops(e::StyledEntity{T, U, <:WithVelocities}; kwargs...) where {T, U}
    loops = _region_loops(_curvilinear_loops(DeviceLayout.unstyled(e))...; polygons=true)
    isnothing(loops) && throw(
        ArgumentError(
            "an entity with declared velocities must have only lines and B-splines as edges"
        )
    )
    return loops
end

function _region_loops(exterior, holes; polygons=false)
    loops = Vector{_BezierPiece}[]
    for cp in (exterior, holes...)
        loop = _polygon_pieces(cp)
        isnothing(loop) && return nothing
        push!(loops, first(loop))
    end
    # Polygons are differenced at their vertices, as in D1, unless they declare velocities.
    !polygons && all(loop -> all(p -> _degree(p) == 1, loop), loops) && return nothing
    return loops
end

# The pieces of the loop of `cp`, and the range of pieces of each of its edges (from vertex i
# to vertex i + 1), or nothing if it has a curve other than a line or a B-spline.
function _polygon_pieces(cp::CurvilinearPolygon)
    pts = [SVector(_stp_float(getx(q)), _stp_float(gety(q))) for q in cp.p]
    n = length(pts)
    pieces = _BezierPiece[]
    edges = UnitRange{Int}[]
    for i = 1:n
        c = findfirst(==(i), cp.curve_start_idx)
        start = length(pieces) + 1
        if isnothing(c)
            push!(pieces, _BezierPiece([pts[i], pts[mod1(i + 1, n)]]))
        else
            spans = _curve_pieces(cp.curves[c])
            isnothing(spans) && return nothing
            # The curve's ends are the polygon's vertices, which its neighbors share.
            spans[1].points[1] = pts[i]
            spans[end].points[end] = pts[mod1(i + 1, n)]
            append!(pieces, spans)
        end
        push!(edges, start:length(pieces))
    end
    return pieces, edges
end

# The loops of an entity as `CurvilinearPolygon`s: its exterior and its holes.
_curvilinear_loops(e::CurvilinearRegion) = (e.exterior, e.holes)
_curvilinear_loops(e::CurvilinearPolygon) = (e, CurvilinearPolygon[])
_curvilinear_loops(e::DeviceLayout.AbstractPolygon) = (
    CurvilinearPolygon(DeviceLayout.points(convert(DeviceLayout.Polygon, e))),
    CurvilinearPolygon[]
)
_curvilinear_loops(e) = throw(
    ArgumentError(
        "velocities can be declared for polygons, rectangles, `CurvilinearPolygon`s and `CurvilinearRegion`s, not for $(typeof(e))"
    )
)

_curve_pieces(::Paths.Segment) = nothing
_curve_pieces(s::Paths.Straight) =
    [_BezierPiece([_stp_point(s(zero(s.l))), _stp_point(s(s.l))])]
_curve_pieces(s::Paths.BSpline) = _bezier_spans(s)

_stp_point(q) = SVector(_stp_float(getx(q)), _stp_float(gety(q)))

# The Bézier spans of a B-spline as the solid model renders it: its clamped cubic poles
# (`_clamped_bspline`), with each interior knot inserted until it has multiplicity 3.
function _bezier_spans(s::Paths.BSpline)
    poles, knots = Paths._clamped_bspline(s)
    return [_BezierPiece(c) for c in _span_points(_stp_point.(poles), knots)]
end

# The control points of the Bézier spans of the clamped cubic B-spline with poles `poles`
# (positions or velocities) and distinct knots `knots`.
function _span_points(poles, knots)
    U = [fill(first(knots), 4); knots[2:(end - 1)]; fill(last(knots), 4)]
    P = poles
    for u in knots[2:(end - 1)], _ = 1:2
        U, P = Paths._insert_knot(U, P, u)
    end
    return [P[(3k - 2):(3k + 1)] for k = 1:((length(P) - 1) ÷ 3)]
end

# Whether two lists of pieces have the same structure, so that their data can be differenced.
_same_structure(a, b) =
    length(a) == length(b) && all(
        length(la) == length(lb) && all(_ndata(p) == _ndata(q) for (p, q) in zip(la, lb))
        for (la, lb) in zip(a, b)
    )
