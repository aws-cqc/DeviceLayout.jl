######## Design velocities: exact curves
#
# The boundary of a curvilinear entity as the solid model renders it: loops of pieces, from
# the same data that `_add_loop!` and the ellipse renderer use. A piece is a line or a
# Bézier span of a B-spline (its data its control points), a circular arc (center, radius,
# start and sweep angles), an ellipse (center, radii, axis angle), or a curve sampled at
# fixed parameters (its samples), for curves that the solid model approximates, such as the
# offsets of B-splines. A piece's velocity is the derivative of its data, differenced at
# p0 ± h or declared, so that no vertex has to be matched; the pieces are then sampled at
# fixed parameters for the in-plane fields.

import DeviceLayout: Paths, CurvilinearPolygon, CurvilinearRegion, StyledEntity, Plain
import DeviceLayout: MeshSized, WithDirection, Ellipse, Rounded

abstract type _Piece end

# A polynomial Bézier span in STP_UNIT: a line (degree 1) or a span of a B-spline (degree
# 3), with control points `points`.
struct _BezierPiece <: _Piece
    points::Vector{SVector{2, Float64}}
end

# A circular arc: center, radius, and the angles (radians) of its start and of its sweep.
struct _ArcPiece <: _Piece
    center::SVector{2, Float64}
    radius::Float64
    start::Float64
    sweep::Float64
end

# An ellipse: center, major and minor radii, and the angle (radians) of the major axis, from
# the parameter 0 to 1 (angle 0 to 2π), as OpenCascade renders it.
struct _EllipsePiece <: _Piece
    center::SVector{2, Float64}
    radii::NTuple{2, Float64}
    angle::Float64
end

# A curve that the solid model renders approximately, sampled at fixed parameters: its
# velocity is interpolated linearly between the samples, and it is not exact at nodes.
struct _SampledPiece <: _Piece
    points::Vector{SVector{2, Float64}}
end

const SAMPLED_CURVE_STEPS = 32

_degree(p::_BezierPiece) = length(p.points) - 1
_is_line(p::_Piece) = p isa _BezierPiece && _degree(p) == 1
_exact(p::_Piece) = !(p isa _SampledPiece)
# The fewest steps a piece is sampled in: two for a curve, so that a loop of curves has
# vertices enough, three for a closed one.
_min_steps(p::_Piece) = _is_line(p) ? 1 : p isa _EllipsePiece ? 3 : 2

# A piece's data, whose derivative is its velocity.
_data(p::Union{_BezierPiece, _SampledPiece}) = reduce(vcat, p.points)
_data(p::_ArcPiece) = [p.center..., p.radius, p.start, p.sweep]
_data(p::_EllipsePiece) = [p.center..., p.radii..., p.angle]
_ndata(p::Union{_BezierPiece, _SampledPiece}) = 2 * length(p.points)
_ndata(::_ArcPiece) = 5
_ndata(::_EllipsePiece) = 5

# The difference of the data of two pieces of the same kind, with angles taken the short way.
_data_difference(a::_Piece, b::_Piece) = _data(a) .- _data(b)
function _data_difference(a::_ArcPiece, b::_ArcPiece)
    d = _data(a) .- _data(b)
    d[4] = rem2pi(d[4], RoundNearest)
    return d
end
function _data_difference(a::_EllipsePiece, b::_EllipsePiece)
    d = _data(a) .- _data(b)
    d[5] = rem(d[5], π, RoundNearest) # the axis of an ellipse is a direction modulo π
    return d
end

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
_bezier_point(d::AbstractVector{Float64}, t) = _bezier_point(_pairs(d), t)
function _bezier_tangent(c::AbstractVector{<:SVector{2}}, t)
    n = length(c) - 1
    n == 0 && return zero(SVector{2, Float64})
    b = _bernstein(n - 1, t)
    return n * sum(b[i] * (c[i + 1] - c[i]) for i = 1:n)
end

_pairs(d::AbstractVector{Float64}) = [SVector(d[2i - 1], d[2i]) for i = 1:(length(d) ÷ 2)]

# The point at parameter `t` of a polyline through `c`, in equal steps.
function _polyline_point(c, t)
    m = length(c) - 1
    s = clamp(t * m, 0, m)
    i = min(floor(Int, s), m - 1)
    return (1 - (s - i)) * c[i + 1] + (s - i) * c[i + 2]
end

_unit(θ) = SVector(cos(θ), sin(θ))
_normal(θ) = SVector(-sin(θ), cos(θ))

_position(p::_BezierPiece, t) = _bezier_point(p.points, t)
_position(p::_SampledPiece, t) = _polyline_point(p.points, t)
_position(p::_ArcPiece, t) = p.center + p.radius * _unit(p.start + t * p.sweep)
function _position(p::_EllipsePiece, t)
    θ = 2π * t
    return p.center +
           p.radii[1] * cos(θ) * _unit(p.angle) +
           p.radii[2] * sin(θ) * _normal(p.angle)
end

# The velocity at `t` of a piece whose data moves with the derivative `d`: the derivative of
# its point at a fixed parameter.
_velocity(::_BezierPiece, d::AbstractVector{Float64}, t) = _bezier_point(d, t)
_velocity(::_SampledPiece, d::AbstractVector{Float64}, t) = _polyline_point(_pairs(d), t)
function _velocity(p::_ArcPiece, d::AbstractVector{Float64}, t)
    θ = p.start + t * p.sweep
    return SVector(d[1], d[2]) + d[3] * _unit(θ) + p.radius * (d[4] + t * d[5]) * _normal(θ)
end
function _velocity(p::_EllipsePiece, d::AbstractVector{Float64}, t)
    θ = 2π * t
    u, w = _unit(p.angle), _normal(p.angle)
    return SVector(d[1], d[2]) +
           d[3] * cos(θ) * u +
           d[4] * sin(θ) * w +
           d[5] * (p.radii[1] * cos(θ) * w - p.radii[2] * sin(θ) * u)
end

# The largest deviation from the chord of a Bézier curve of degree n whose control points'
# second differences are at most `s`, per step of 1 / m of its parameter: n (n - 1) s / (8 m²).
function _bend(c::AbstractVector{<:SVector{2}})
    length(c) < 3 && return 0.0
    n = length(c) - 1
    s = maximum(hypot((c[i] - 2c[i + 1] + c[i + 2])...) for i = 1:(n - 1))
    return n * (n - 1) * s / 8
end
_bend(d::AbstractVector{Float64}) = _bend(_pairs(d))

# The number of equal steps of the parameter in which a piece is sampled, so that its chords
# stay within `atol` of the curve, and the velocities between samples, interpolated
# linearly, within `rtol` of each parameter's largest velocity `vmax[j]` (velocities `dv`
# are pairs `j => data derivative`). A velocity's second derivative is at most `8 b` for
# the bends `b` below, so that `m` steps keep its interpolation within `b / m²`.
function _sample_steps(p::_Piece, dv, vmax, atol, rtol)
    m = _position_steps(p, atol)
    for (j, d) in dv
        iszero(vmax[j]) && continue
        m = max(m, sqrt(_velocity_bend(p, d) / (rtol * vmax[j])))
    end
    return max(_min_steps(p), ceil(Int, m))
end
_sample_steps(p::_SampledPiece, dv, vmax, atol, rtol) = length(p.points) - 1

_position_steps(p::_BezierPiece, atol) = sqrt(_bend(p.points) / atol)
# An arc of radius r is within atol of its chords of angle 2 acos(1 - atol / r).
_position_steps(p::_ArcPiece, atol) =
    abs(p.sweep) / (2 * acos(clamp(1 - atol / p.radius, -1.0, 1.0)))
# An ellipse bends most at the ends of its major axis, as a circle of radius r1 there does
# per step of its angle.
_position_steps(p::_EllipsePiece, atol) = π * sqrt(p.radii[1] / (2 * atol))

_velocity_bend(::_BezierPiece, d) = _bend(d)
function _velocity_bend(p::_ArcPiece, d)
    Δ, r = abs(p.sweep), p.radius
    return (Δ^2 * (abs(d[3]) + r * (abs(d[4]) + abs(d[5]))) + 2 * Δ * r * abs(d[5])) / 8
end
_velocity_bend(p::_EllipsePiece, d) =
    (2π)^2 * (hypot(d[1], d[2]) + abs(d[3]) + abs(d[4]) + sum(p.radii) * abs(d[5])) / 8

######## The pieces of DeviceLayout's curvilinear entities

# The loops of pieces of the boundary of `e` as the solid model renders it (`to_primitives`
# with the OpenCascade kernel), or nothing for entities that it renders as polygons, and
# for polygons without declared velocities: they are differentiated at their vertices.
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
    (isnothing(loops) || !all(p -> p isa _BezierPiece, Iterators.flatten(loops))) && throw(
        ArgumentError(
            "an entity with declared velocities must have only lines and B-splines as edges"
        )
    )
    return loops
end
# A rounded polygon as its exact arcs (`to_curvilinear`), as `to_primitives` renders it.
_curve_loops(
    e::StyledEntity{T, <:DeviceLayout.AbstractPolygon{T}, <:Rounded};
    kwargs...
) where {T} = _curve_loops(DeviceLayout.to_curvilinear(e.ent, e.sty; kwargs...))
# A path node that `to_primitives` renders with curves, as `pathtopolys` gives them.
function _curve_loops(e::Paths.Node; kwargs...)
    DeviceLayout.Curvilinear.islinear(e.seg, e.sty) isa Val{true} && return nothing
    polys = DeviceLayout.pathtopolys(e; kwargs...)
    loops = Vector{_Piece}[]
    for p in (polys isa AbstractVector ? polys : [polys])
        exterior, holes = _curvilinear_loops(p)
        r = _region_loops(exterior, holes; polygons=true)
        isnothing(r) && return nothing
        append!(loops, r)
    end
    isempty(loops) && return nothing
    all(loop -> all(_is_line, loop), loops) && return nothing
    return loops
end
# An ellipse, unless it is discretized (`Δθ`), as `to_primitives` keeps it.
function _curve_loops(e::Ellipse; Δθ=nothing, rounded=nothing, kwargs...)
    (isnothing(Δθ) && something(rounded, true)) || return nothing
    c = _stp_point(e.center)
    r = (_stp_float(e.radii[1]), _stp_float(e.radii[2]))
    return [_Piece[_EllipsePiece(c, r, Float64(ustrip(Unitful.rad, e.angle)))]]
end

function _region_loops(exterior, holes; polygons=false)
    loops = Vector{_Piece}[]
    for cp in (exterior, holes...)
        loop = _polygon_pieces(cp)
        isnothing(loop) && return nothing
        push!(loops, first(loop))
    end
    # Polygons are differenced at their vertices, as in D1, unless they declare velocities.
    !polygons && all(loop -> all(_is_line, loop), loops) && return nothing
    return loops
end

# The pieces of the loop of `cp`, and the range of pieces of each of its edges (from vertex i
# to vertex i + 1), or nothing if it has a curve that cannot be a piece.
function _polygon_pieces(cp::CurvilinearPolygon)
    pts = [_stp_point(q) for q in cp.p]
    n = length(pts)
    pieces = _Piece[]
    edges = UnitRange{Int}[]
    for i = 1:n
        c = findfirst(==(i), cp.curve_start_idx)
        start = length(pieces) + 1
        if isnothing(c)
            push!(pieces, _BezierPiece([pts[i], pts[mod1(i + 1, n)]]))
        else
            curve = _curve_pieces(cp.curves[c])
            isnothing(curve) && return nothing
            # The curve's ends are the polygon's vertices, which its neighbors share.
            _snap_ends!(curve, pts[i], pts[mod1(i + 1, n)])
            append!(pieces, curve)
        end
        push!(edges, start:length(pieces))
    end
    return pieces, edges
end

function _snap_ends!(curve, a, b)
    first(curve) isa Union{_BezierPiece, _SampledPiece} && (first(curve).points[1] = a)
    last(curve) isa Union{_BezierPiece, _SampledPiece} && (last(curve).points[end] = b)
    return curve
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

# The pieces of a curve of a `CurvilinearPolygon`: exact for lines, B-splines and arcs (and
# the constant offsets of lines and arcs, which the solid model renders as such), sampled at
# fixed parameters for other continuous curves, and nothing for others.
_curve_pieces(::Paths.Segment) = nothing
_curve_pieces(s::Paths.ContinuousSegment) = _sampled_pieces(s)
_curve_pieces(s::Paths.Straight) =
    _Piece[_BezierPiece([_stp_point(s(zero(s.l))), _stp_point(s(s.l))])]
_curve_pieces(s::Paths.BSpline) = _Piece[_bezier_spans(s)...]
_curve_pieces(s::Paths.Turn) = _Piece[_arc_piece(s)]
function _curve_pieces(s::Paths.ConstantOffset)
    s.seg isa Paths.Straight && return _Piece[_BezierPiece([
        _stp_point(s(zero(s.offset))),
        _stp_point(s(pathlength(s)))
    ])]
    s.seg isa Paths.Turn || return _sampled_pieces(s)
    t = s.seg
    # As the solid model renders it: an arc of a radius changed by the offset.
    return _Piece[_arc_piece(
        Paths.Turn(
            t.α,
            t.r - sign(t.α) * s.offset,
            t.p0 + Point(-sin(t.α0), cos(t.α0)) * s.offset,
            t.α0
        )
    )]
end

function _arc_piece(s::Paths.Turn)
    σ = sign(s.α)
    α0 = Float64(ustrip(Unitful.rad, s.α0))
    r = _stp_float(s.r)
    center = _stp_point(s.p0) + r * σ * SVector(-sin(α0), cos(α0))
    return _ArcPiece(center, r, α0 - σ * π / 2, Float64(ustrip(Unitful.rad, s.α)))
end

function _sampled_pieces(s)
    L = pathlength(s)
    return _Piece[_SampledPiece([
        _stp_point(s(L * k / SAMPLED_CURVE_STEPS)) for k = 0:SAMPLED_CURVE_STEPS
    ])]
end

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
        length(la) == length(lb) &&
        all(typeof(p) == typeof(q) && _ndata(p) == _ndata(q) for (p, q) in zip(la, lb)) for
        (la, lb) in zip(a, b)
    )

# The largest velocity of a piece, about: of its control points or samples, or of its center,
# radius and angles times its radius.
_velocity_scale(::Union{_BezierPiece, _SampledPiece}, d) = maximum(abs, d)
_velocity_scale(p::_ArcPiece, d) =
    max(hypot(d[1], d[2]) + abs(d[3]), p.radius * (abs(d[4]) + abs(d[5])))
_velocity_scale(p::_EllipsePiece, d) =
    hypot(d[1], d[2]) + max(abs(d[3]), abs(d[4])) + p.radii[1] * abs(d[5])
