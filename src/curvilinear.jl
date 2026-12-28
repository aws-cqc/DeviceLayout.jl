module Curvilinear

using LinearAlgebra

import Base: convert

import CoordinateTransformations: Transformation

import DeviceLayout
import DeviceLayout:
    AbstractPolygon,
    GeometryEntity,
    GeometryEntityStyle,
    GeometryStructure,
    GeometryReference,
    Paths,
    Reflection,
    Rotation,
    ScaledIsometry,
    StyledEntity,
    Transformation,
    Translation
import DeviceLayout:
    compound_pinned_nodes,
    flat_elements,
    to_polygons,
    points,
    rotation,
    origin,
    mag,
    xrefl,
    transform,
    perimeter,
    isapprox_angle
import DeviceLayout: MeshSized, WithDirection, OptionalStyle, Plain, NoRender
using DeviceLayout.Paths
import DeviceLayout.Polygons: cornerindices, iscircle, StyleDict, Rounded
import DeviceLayout.Polygons.Clipper: PolyNode, contour
import Unitful: uconvert, °, Length, NoUnits, numtype, unit

using ..Points
using ..Polygons
using ..Paths

export CurvilinearPolygon,
    CurvilinearRegion,
    pathtopolys,
    line_arc_cornerindices,
    arc_arc_cornerindices,
    round_to_curvilinearpolygon,
    rounded_corner_segment,
    rounded_corner_segment_line_arc,
    rounded_corner_segment_arc_arc,
    to_curvilinear,
    styled_loop
export recover_curves, difference2d_curved, intersect2d_curved, union2d_curved, xor2d_curved

# The distance within which CurvilinearPolygon treats two vertices as duplicates, and within
# which each curve must end on its vertices.
_endpoint_atol(::Type{T}) where {T} = 1e-3 * DeviceLayout.onenanometer(T)

"""
    struct CurvilinearPolygon{T} <: GeometryEntity{T}
        p::Vector{Point{T}}
        curves::Vector{Paths.Segment{T}}
        curve_start_idx::Vector{Int}
    end

A curvilinear polygon defined by a list of coordinates and curves between them. Straight
sections are implicit, whereas any curve is specified by the start index. A `Polygon` can be
represented using a `CurvilinearPolygon` with an empty `curves` and `curve_start_idx`.

The constructor copies the vectors it's given, converting the points to `Point{T}` and the
curves to `Paths.Segment{T}`, so the caller's vectors are never modified.

The key distinction between `CurvilinearPolygon` and `Polygon` comes in their interaction
with boolean operations. A `Polygon` can be differenced using `Clipper` (see
`difference2d`), however a `CurvilinearPolygon` cannot directly. This is because `Clipper`
will discretize the curved sections of a `CurvilinearPolygon`. This is particularly
important for representing a geometry precisely for purposes of rendering to `SolidModel`.

See `CurvilinearRegion{T} <: GeometryEntity{T}` for the means of representing a difference
operation between `CurvilinearPolygon`.
"""
struct CurvilinearPolygon{T} <: GeometryEntity{T}
    p::Vector{Point{T}}
    curves::Vector{Paths.Segment{T}} # Only need to store non-line-segment curves
    curve_start_idx::Vector{Int} # And the indices at which they start
    # Backward-parameterized curves (negative start idx) are normalized in the constructor:
    # the segment is reversed and the index flipped positive.
    function CurvilinearPolygon{T}(p, c, csi) where {T} # Make sure you don't have zero-length curves
        # The normalization below edits all three vectors in place; copying first keeps
        # the caller's vectors untouched (and `Vector{S}(x)` always copies, even if `x`
        # is already a `Vector{S}`).
        p = Vector{Point{T}}(p)
        c = Vector{Paths.Segment{T}}(c)
        csi = Vector{Int}(csi)
        # Normalize backward-parameterized curves: reverse segment, flip index positive.
        for i in eachindex(csi)
            if csi[i] < 0
                c[i] = reverse(c[i])
                csi[i] = -csi[i]
            end
        end
        # Don't treat duplicates in any different fashion -> view as user error
        # Some endpoint pairs may be identical; delete the duplicates
        # Maybe inefficient but least confusing to iterate to find them and then delete
        dup_idx = Int[]
        for (idx, endpoints) in enumerate(zip(p, circshift(p, -1)))
            isapprox(endpoints[1], endpoints[2]; atol=_endpoint_atol(T)) &&
                push!(dup_idx, idx)
        end
        deleteat!(p, dup_idx)
        # Some curves may be between duplicated points; delete them
        dup_curve_idx = Int[] # Again, just iterate to find them, then delete
        for (curve_idx, start_idx) in enumerate(csi)
            (start_idx in dup_idx) && push!(dup_curve_idx, curve_idx)
        end
        deleteat!(c, dup_curve_idx)
        deleteat!(csi, dup_curve_idx)
        # Update remaining curve start indices to account for lost points
        for (curve_idx, start_idx) in enumerate(csi)
            csi[curve_idx] = start_idx - count(dup_idx .< start_idx)
        end
        # Consumers (`to_polygons`, `_collect_provenance!`) walk curves with a running
        # cursor and slice `p[i:csi]`, which requires `csi` ascending. Producers such as
        # `_reverse` and reflective `transform` can emit unsorted indices when a curve
        # wraps around to the last vertex, so sort curves and indices jointly here to
        # restore the invariant for every producer.
        if length(csi) > 1
            perm = sortperm(csi)
            c = c[perm]
            csi = csi[perm]
        end
        return new{T}(p, c, csi)
    end
end
CurvilinearPolygon(points::Vector{Point{T}}, curves, curve_start_idx) where {T} =
    CurvilinearPolygon{T}(points, curves, curve_start_idx)
function CurvilinearPolygon(points::Vector{Point{T}}) where {T}
    # Straight segments are implicit
    return CurvilinearPolygon{T}(points, Paths.Segment{T}[], Int[])
end
CurvilinearPolygon(p::Polygon{T}) where {T} = CurvilinearPolygon(points(p))

_curve_count_str(n) = string(n, n == 1 ? " curve" : " curves")

Base.show(io::IO, c::CurvilinearPolygon) = print(
    io,
    "CurvilinearPolygon with ",
    Polygons._point_count_str(length(c.p)),
    " and ",
    _curve_count_str(length(c.curves))
)

function Base.show(io::IO, ::MIME"text/plain", c::CurvilinearPolygon)
    show(io, c)
    print(io, "\n  points:")
    isempty(c.p) ? print(io, " none") : Polygons._show_point_list(io, c.p)
    print(io, "\n  curve start indices: ")
    show(io, c.curve_start_idx)
    print(io, "\n  curves:")
    isempty(c.curves) && return print(io, " none")
    maxitems = get(io, :limit, false)::Bool ? 20 : length(c.curves)
    shown =
        length(c.curves) <= maxitems ? eachindex(c.curves) :
        Iterators.flatten((
            1:(maxitems ÷ 2),
            (length(c.curves) - maxitems ÷ 2 + 1):length(c.curves)
        ))
    lastidx = 0
    for i in shown
        i > lastidx + 1 && print(io, "\n   ⋮")
        print(io, "\n   [", i, "] ")
        show(io, c.curves[i])
        lastidx = i
    end
    return nothing
end
# A circle as four 90° CCW arcs meeting at the axis-aligned extreme points. Four arcs
# rather than one or two: a single 360° curve collapses in the duplicate-endpoint dedup
# above (its lone vertex pairs with itself under `circshift`), and 180° arcs hit the OCC
# semicircle split path plus the collinear-endpoint guard in `add_circle_arc`.
function CurvilinearPolygon(e::Ellipse{T}) where {T}
    iscircle(e) || throw(
        ArgumentError(
            "an Ellipse with unequal radii is not exactly representable as arcs; " *
            "only circles (see `iscircle`) convert to CurvilinearPolygon"
        )
    )
    r = e.radii[1]
    p = [
        e.center + Point(r, zero(r)),
        e.center + Point(zero(r), r),
        e.center - Point(r, zero(r)),
        e.center - Point(zero(r), r)
    ]
    curves = [Paths.Turn(90.0°, r; p0=p[i], α0=i * 90.0°) for i = 1:4]
    return CurvilinearPolygon{T}(p, curves, [1, 2, 3, 4])
end

### Conversion methods
function to_polygons(
    e::CurvilinearPolygon{T};
    atol=DeviceLayout.onenanometer(T),
    rtol=nothing,
    kwargs...
) where {T}
    # An empty CurvilinearPolygon is the sentinel for a NoRender styled_loop()
    # but empty polygons are invalid for GDS export and operations like `bounds`
    isempty(e.p) && return Polygon{T}[]
    i = 1
    p = Point{T}[]

    for (idx, (csi, c)) ∈ enumerate(zip(e.curve_start_idx, e.curves))
        # Add the points from current to start of curve
        append!(p, e.p[i:csi])

        # Discretize segment using tolerance-based adaptive grid.
        wrapped_i = mod1(csi + 1, length(e.p))
        pp = DeviceLayout.discretize_curve(c, atol; rtol=rtol)

        # Remove the calculated points corresponding to start and end.
        term_p = pop!(pp)
        init_p = popfirst!(pp)

        # Add interior points and bump counter.
        append!(p, pp)
        i = csi + 1

        # Ensure that the calculated start and end points match the non-calculated points.
        @assert !isapprox(init_p, term_p; atol=_endpoint_atol(T)) "Curve $idx must have non-zero length!"
        @assert isapprox(term_p, e.p[wrapped_i]; atol=_endpoint_atol(T)) "Curve $idx must end at point $(wrapped_i)!"
        @assert isapprox(init_p, e.p[csi]; atol=_endpoint_atol(T)) "Curve $idx must start at point $(csi)!"
    end
    append!(p, e.p[i:end])

    return Polygon{T}(p)
end

function _reverse(e::CurvilinearPolygon)
    # Reversing the point list sends old index j → N + 1 - j and flips each curve's
    # traversal direction. A curve starting at old index i spans i → i + 1 (cyclic), so
    # its reversed start is the old i + 1, at new index N - i (or N when i == N). csi_rev
    # emits that as the negative index -(N - i) (-N for i == N), which the constructor
    # normalizes by reversing the segment and flipping the index positive.
    csi_rev = (i, N) -> mod1(i + 1, N) - N - 1
    return CurvilinearPolygon(
        reverse(e.p),
        reverse(e.curves),
        reverse(csi_rev.(e.curve_start_idx, length(e.p)))
    )
end

"""
    orientation(e::CurvilinearPolygon)

Return 1 if the contour of `e` goes counterclockwise, -1 if clockwise, judged by the sign of
its signed area including the area each curve encloses with its chord. As for `Polygon`, a
zero-area contour counts as counterclockwise.

`Turn` and `BSpline` curves, and constant offsets of either, contribute their exact area
without discretization; other curves are discretized as in `to_polygons`.
"""
function Polygons.orientation(e::CurvilinearPolygon)
    a = Polygons.signed_area(e)
    return a >= zero(a) ? 1 : -1
end

_cross(u::Point, v::Point) = getx(u) * gety(v) - gety(u) * getx(v)

# Shoelace over the vertices, plus each curve's signed area against its chord.
function Polygons.signed_area(e::CurvilinearPolygon)
    a2 = 2 * Polygons.signed_area(Polygon(e.p))
    for c in e.curves
        a2 += _chord_area2(c)
    end
    return a2 / 2
end

# Twice the signed area enclosed by curve `c` followed by its chord back to its start.
# Circular segment: r²(α - sin α) / 2 has the sign of α, which is positive for a left turn.
# A negative radius sweeps the other way (as in `discretize_curve`), so it flips the sign.
_chord_area2(c::Paths.Turn) = c.r * abs(c.r) * (uconvert(NoUnits, c.α) - sin(c.α))
# Regions of paths along arcs are bounded by constant offsets of the arcs, which are arcs
_chord_area2(c::Paths.ConstantOffset{T, Paths.Turn{T}}) where {T} =
    _chord_area2(Paths.Turn(c))

# The knot spans of `b` within its domain t ∈ [0, 1]. The knots need not span [0, 1] exactly
# (a split spline keeps its parent's knots).
_knot_spans(b::Paths.BSpline) = [0.0; filter(t -> 0 < t < 1, b.r.ranges[1]); 1.0]

# Green's theorem, ∫ (r(t) - r(0)) × r'(t) dt over t ∈ [0, 1]. The interpolant is cubic in
# `t` on each knot span, so the integrand has degree 5 there and 3-point Gauss–Legendre is
# exact.
function _chord_area2(b::Paths.BSpline{T}) where {T}
    ts = _knot_spans(b)
    r0 = b.r(0.0)
    a2 = zero(float(T))^2
    for k = 1:(length(ts) - 1)
        m = (ts[k] + ts[k + 1]) / 2
        h = (ts[k + 1] - ts[k]) / 2
        for (x, w) in ((-sqrt(3 / 5), 5 / 9), (0.0, 8 / 9), (sqrt(3 / 5), 5 / 9))
            t = m + h * x
            dr = Paths.Interpolations.gradient(b.r, t)[1]
            a2 += w * h * _cross(b.r(t) - r0, dr)
        end
    end
    return a2
end

# Regions of paths along splines are bounded by constant offsets q = r + d n̂ of a spline r,
# with n̂ its left unit normal. Since n̂ × dn̂ = dθ and n̂ × dr = -ds, Green's theorem gives
#   ∫ (q - q(0)) × dq = ∫ (r - r(0)) × dr + d (r(1) - r(0)) × (n̂(0) + n̂(1))
#                       - d² n̂(0) × n̂(1) - 2dL + d²Δθ,
# with L the length of r and Δθ the angle its tangent turns. Quadrature of the left side
# converges slowly where d approaches the radius of curvature, and the identity also holds
# past it, where q has cusps.
function _chord_area2(c::Paths.ConstantOffset{T, Paths.BSpline{T}}) where {T}
    b, d = c.seg, c.offset
    normal(t) =
        (g = Paths.Interpolations.gradient(b.r, t)[1]; Point(-gety(g), getx(g)) / norm(g))
    n0, n1 = normal(0.0), normal(1.0)
    return _chord_area2(b) + d * _cross(b.r(1.0) - b.r(0.0), n0 + n1) -
           d^2 * _cross(n0, n1) - 2 * d * pathlength(b) + d^2 * _turning_angle(b)
end

# The angle the tangent of `b` turns over t ∈ [0, 1]. Each knot span is followed in 8 steps,
# halved until the tangent turns by less than 90° in each so that the angles unwrap. A step
# could hide an extra full turn only if the tangent turned by over 270° within it, which
# takes a near-cusp in the spline.
function _turning_angle(b::Paths.BSpline)
    g(t) = Paths.Interpolations.gradient(b.r, t)[1]
    ts = _knot_spans(b)
    θ = 0.0
    for k = 1:(length(ts) - 1), j = 1:8
        t0 = ts[k] + (j - 1) * (ts[k + 1] - ts[k]) / 8
        t1 = ts[k] + j * (ts[k + 1] - ts[k]) / 8
        θ += _unwrapped_angle(g, t0, t1, g(t0), g(t1), 0)
    end
    return θ
end

function _unwrapped_angle(g, t0, t1, g0, g1, depth)
    c = getx(g0) * getx(g1) + gety(g0) * gety(g1)
    (c > zero(c) || depth == 16) && return atan(_cross(g0, g1), c)
    tm = (t0 + t1) / 2
    gm = g(tm)
    return _unwrapped_angle(g, t0, tm, g0, gm, depth + 1) +
           _unwrapped_angle(g, tm, t1, gm, g1, depth + 1)
end

# Closing the discretized curve into a polygon adds exactly its chord.
function _chord_area2(c::Paths.Segment{T}) where {T}
    pts = DeviceLayout.discretize_curve(c, DeviceLayout.onenanometer(T); rtol=nothing)
    return 2 * Polygons.signed_area(Polygon(pts))
end

function transform(e::CurvilinearPolygon, f::Transformation)
    # If the transformation is a reflection, have to fix the winding.
    # curve_start_idx are shifted forward 1, reversed, then negated.
    # Reverse ordering of curve_start_idx and curves to ensure consecutive.
    csi_rev = (i, N) -> mod1(i + 1, N) - N - 1
    return CurvilinearPolygon(
        f.(xrefl(f) ? reverse(e.p) : e.p),
        transform.(xrefl(f) ? reverse(e.curves) : e.curves, Ref(f)),
        xrefl(f) ? reverse(csi_rev.(e.curve_start_idx, length(e.p))) : e.curve_start_idx
    )
end

convert(::Type{GeometryEntity{T}}, e::CurvilinearPolygon) where {T} =
    convert(CurvilinearPolygon{T}, e)
convert(::Type{GeometryEntity{T}}, e::CurvilinearPolygon{T}) where {T} = e
convert(::Type{CurvilinearPolygon{T}}, e::CurvilinearPolygon{T}) where {T} = e
convert(::Type{CurvilinearPolygon{T}}, e::CurvilinearPolygon{S}) where {T, S} =
    CurvilinearPolygon{T}(e.p, e.curves, e.curve_start_idx)

### Utility methods -- accessing members or derived information
points(e::CurvilinearPolygon) = e.p

"""
    struct CurvilinearRegion{T} <: GeometryEntity{T}
        exterior::CurvilinearPolygon{T}
        holes::Vector{CurvilinearPolygon{T}}
    end

A curvilinear region made up of an exterior::CurvilinearPolygon{T} and optional interior
holes made up of CurvilinearPolygon{T}. These holes cannot intersect each other or the
exterior.

On construction, the exterior is normalized to counterclockwise (positive) winding and the
holes to clockwise (negative). This matches `ClippedPolygon` contours, so that `to_polygons`
can reconstitute the region with `union2d` under Clipper's positive fill rule. See issue #241.
"""
struct CurvilinearRegion{T} <: GeometryEntity{T}
    exterior::CurvilinearPolygon{T}
    holes::Vector{CurvilinearPolygon{T}}
    CurvilinearRegion{T}(ext::CurvilinearPolygon, holes=CurvilinearPolygon{T}[]) where {T} =
        new(_to_exterior_winding(ext), _to_hole_winding.(holes))
end

# Normalize a hole to clockwise (negative) winding, matching `ClippedPolygon` hole contours,
# so `to_polygons` subtracts it via positive-fill `union2d`. Winding is read from the signed
# area including curves, because vertices alone can't determine it (a two-vertex loop closed
# by two arcs has no vertex winding at all). Clipper-derived holes already arrive clockwise,
# making this a no-op. Zero-area loops have no winding and pass through.
function _to_hole_winding(h::CurvilinearPolygon)
    a = Polygons.signed_area(h)
    return a > zero(a) ? _reverse(h) : h
end

# Normalize the exterior to counterclockwise (positive) winding, opposite the holes. Winding
# is read as for holes; Clipper-derived exteriors already arrive counterclockwise.
function _to_exterior_winding(e::CurvilinearPolygon)
    a = Polygons.signed_area(e)
    return a < zero(a) ? _reverse(e) : e
end
CurvilinearRegion(x) = CurvilinearRegion(CurvilinearPolygon(x))

function Base.show(io::IO, r::CurvilinearRegion)
    nh = length(r.holes)
    return print(
        io,
        "CurvilinearRegion with ",
        length(r.exterior.p),
        "-point exterior (",
        _curve_count_str(length(r.exterior.curves)),
        ") and ",
        nh,
        nh == 1 ? " hole" : " holes"
    )
end

function _show_indented(io::IO, mime::MIME"text/plain", x, indent)
    rendered = sprint(show, mime, x; context=io)
    return print(io, replace(rendered, "\n" => "\n" * indent))
end

function Base.show(io::IO, mime::MIME"text/plain", r::CurvilinearRegion)
    show(io, r)
    print(io, "\n  exterior:\n   ")
    _show_indented(io, mime, r.exterior, "   ")
    print(io, "\n  holes:")
    isempty(r.holes) && return print(io, " none")
    maxitems = get(io, :limit, false)::Bool ? 20 : length(r.holes)
    shown =
        length(r.holes) <= maxitems ? eachindex(r.holes) :
        Iterators.flatten((
            1:(maxitems ÷ 2),
            (length(r.holes) - maxitems ÷ 2 + 1):length(r.holes)
        ))
    lastidx = 0
    for i in shown
        i > lastidx + 1 && print(io, "\n   ⋮")
        print(io, "\n   [", i, "] ")
        _show_indented(io, mime, r.holes[i], "       ")
        lastidx = i
    end
    return nothing
end
CurvilinearRegion(ext::CurvilinearPolygon{T}) where {T} = CurvilinearRegion{T}(ext)
CurvilinearRegion(
    exterior::CurvilinearPolygon{T},
    holes::Vector{CurvilinearPolygon{T}}
) where {T} = CurvilinearRegion{T}(exterior, holes)
CurvilinearRegion(exterior::Vector{Point{T}}, holes::Vector{Vector{Point{T}}}) where {T} =
    CurvilinearRegion{T}(CurvilinearPolygon(exterior), CurvilinearPolygon.(holes))
CurvilinearRegion(points::Vector{Point{T}}, segments) where {T} =
    CurvilinearRegion(CurvilinearPolygon(points, segments))
CurvilinearRegion(points::Vector{Point{T}}, curves, curve_start_idx) where {T} =
    CurvilinearRegion(CurvilinearPolygon(points, curves, curve_start_idx))

# Holes carry clockwise winding (normalized in the constructor), opposite the exterior, so a
# single `union2d` over [exterior, holes...] subtracts them under Clipper's positive fill rule.
# The exterior and holes must share one input: positive fill is applied per input before the
# union, which would drop a clockwise hole passed as a separate argument as a "hole in nothing".
# Using `union2d` rather than `difference2d` keeps hole winding consistent with `ClippedPolygon`
# and is robust to styles (e.g. composed `Rounded`) that round each loop independently and
# preserve winding. See #241.
function to_polygons(e::CurvilinearRegion{T}; kwargs...) where {T}
    # Empty loops are `NoRender` sentinels; drop them here
    isempty(points(e.exterior)) && return Polygon{T}[]
    holes = filter(h -> !isempty(points(h)), e.holes)
    isempty(holes) && return [to_polygons(e.exterior; kwargs...)]
    return to_polygons(
        union2d(vcat(to_polygons(e.exterior; kwargs...), hole_polygon.(holes; kwargs...)))
    ) # Single element for a valid CurvilinearRegion; returns a vector for backwards compatibility
end

# Discretize a hole through its reversed (counterclockwise) traversal, then flip the point
# list back to clockwise. The marching discretizer is direction-dependent for some curves,
# such as a `GeneralOffset` of a `Turn` (turns, `BSpline`s and their constant offsets get
# the same points either way), and holes store their curves reversed to match the clockwise
# loop. The reversed walk restores each curve's forward parameterization, so a hole produced
# by curve recovery re-discretizes to the exact footprint its whole curves had when first
# clipped (recover → re-discretize is xor2d-empty against the raw clip result where no curve
# was cut).
function hole_polygon(h::CurvilinearPolygon; kwargs...)
    return Polygon(reverse(points(to_polygons(_reverse(h); kwargs...))))
end
function to_polygons(e::CurvilinearRegion{T}, sty::Polygons.Rounded; kwargs...) where {T}
    # See the unstyled method above: empty loops are `NoRender` sentinels and drop out.
    isempty(points(e.exterior)) && return Polygon{T}[]
    holes = filter(h -> !isempty(points(h)), e.holes)
    isempty(holes) && return [to_polygons(e.exterior, sty; kwargs...)]
    return to_polygons(
        union2d(
            vcat(
                to_polygons(e.exterior, sty; kwargs...),
                [to_polygons(h, sty; kwargs...) for h in holes]
            )
        )
    )
end

function transform(e::CurvilinearRegion{T}, f::Transformation) where {T}
    return CurvilinearRegion{T}(transform(e.exterior, f), transform.(e.holes, Ref(f)))
end

convert(::Type{GeometryEntity{T}}, e::CurvilinearRegion) where {T} =
    convert(CurvilinearRegion{T}, e)
convert(::Type{GeometryEntity{T}}, e::CurvilinearRegion{T}) where {T} = e
convert(::Type{CurvilinearRegion{T}}, e::CurvilinearRegion{T}) where {T} = e
function convert(::Type{CurvilinearRegion{T}}, e::CurvilinearRegion{S}) where {T, S}
    return CurvilinearRegion{T}(
        convert(CurvilinearPolygon{T}, e.exterior),
        convert.(CurvilinearPolygon{T}, e.holes)
    )
end

points(e::CurvilinearRegion) = vcat(points(e.exterior), points.(e.holes))

### Construction from Paths

"""
    pathtopolys(f::Paths.Segment{T}, s::Paths.Style; kwargs...)

Given a path node represented with a segment and style, construct an equivalent set of
polygons. For some linear segments and styles, a set of `Polygon{T}` is sufficient, for others
such as curves then `CurvilinearRegion{T}` is necessary.

A node that lowers in pieces (a `CompoundSegment` or `CompoundStyle`, a `PeriodicStyle`, or a
turn through a multiple of 360°) returns one `CurvilinearRegion{T}` for each connected part of
its pieces, such as each side of a CPW. Where a node's pieces can't be joined edge to edge,
the regions are their union, and curves that the union cuts are recovered in pieces where
[`recover_curves`](@ref) can, and otherwise become polylines within 1 nm of the curve. A path
that overlaps or touches itself isn't supported.

This is particularly helpful if a Path is being used within the construction of a component
rather than as part of the SchematicGraph.
"""
function pathtopolys(f::Paths.Segment{T}, s::Paths.Style; kwargs...) where {T}
    # All supported segment/style combinations have specific methods; landing here means
    # nothing can render this pair
    throw(ArgumentError("no method converting path segment $f with style $s to polygons"))
end
pathtopolys(f::Paths.Corner{T}, s::Paths.SimpleTraceCorner; kwargs...) where {T} =
    to_polygons(f, s; kwargs...)

# Offset segments must be resolved before building curvilinear polygons: corner_points and
# Paths.offset use different parameter frames. After resolving, update any length-carrying style
# and re-dispatch through Node so the linearity check sees the concrete segment type.
# TODO: the BSpline fallback in resolve_offset is an atol approximation, not exact. See #237.
function _pathtopolys_resolved_offset(
    f::Paths.OffsetSegment{T},
    s::Paths.Style;
    kwargs...
) where {T}
    # Keep render-only kwargs away from bspline_approximation inside resolve_offset.
    kw = values(kwargs)
    resolved =
        Paths.resolve_offset(f; atol=get(kw, :atol, nothing), rtol=get(kw, :rtol, nothing))
    s = Paths._withlength!(s, pathlength(resolved))
    return pathtopolys(Paths.Node(resolved, s); kwargs...)
end
pathtopolys(f::Paths.OffsetSegment{T}, s::Paths.Style; kwargs...) where {T} =
    _pathtopolys_resolved_offset(f, s; kwargs...)
pathtopolys(f::Paths.OffsetSegment{T}, s::Paths.PeriodicStyle; kwargs...) where {T} =
    _pathtopolys_resolved_offset(f, s; kwargs...)
# CompoundStyle grids are expressed in the original segment's arclength frame, which
# offset resolution does not preserve — style transitions would land in the wrong
# places. Fail loudly rather than render subtly wrong geometry.
pathtopolys(f::Paths.OffsetSegment{T}, s::Paths.CompoundStyle; kwargs...) where {T} = throw(
    ArgumentError(
        "cannot render offset segment $f with a CompoundStyle: the style grid is in " *
        "the original segment's arclength frame, which offset resolution does not preserve"
    )
)
pathtopolys(::Paths.OffsetSegment{T}, ::Paths.NoRenderContinuous; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(::Paths.OffsetSegment{T}, ::Paths.NoRenderDiscrete; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(::Paths.OffsetSegment{T}, ::Paths.SimpleNoRender; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(::Paths.OffsetSegment{T}, ::Paths.NoRender; kwargs...) where {T} = Polygon{T}[]
# DecoratedStyles: strip the decoration and delegate to the underlying style.
# Attachments are handled by render!(Cell, Path), not here. (The per-wrapper methods
# below exist for dispatch specificity; they share this body.)
function _pathtopolys_ignoring_attachments(seg, sty; kwargs...)
    @warn "Ignoring attachments on path segment $seg with style $sty when converting to polygons. Did you write `render!.(cell, path, ...)` instead of `render!(cell, path, ...)`?"
    return pathtopolys(seg, Paths.undecorated(sty); kwargs...)
end

pathtopolys(
    f::Paths.OffsetSegment{T},
    sty::Paths.AbstractDecoratedStyle;
    kwargs...
) where {T} = _pathtopolys_ignoring_attachments(f, sty; kwargs...)

# NoRender and friends — effectively the same as above but without the warning
pathtopolys(seg::Paths.Segment{T}, s::Paths.NoRenderContinuous; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(seg::Paths.Segment{T}, s::Paths.NoRenderDiscrete; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(seg::Paths.Segment{T}, s::Paths.SimpleNoRender; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(seg::Paths.Segment{T}, s::Paths.NoRender; kwargs...) where {T} = Polygon{T}[]

function pathtopolys(p::Paths.Path{T}; kwargs...) where {T}
    nodes = filter(x -> !iszero(pathlength(x)), p.nodes)
    isempty(nodes) && return CurvilinearPolygon{T}[]
    # Normalize scalar and vector node outputs into one flat result.
    return reduce(vcat, vcat.(pathtopolys.(nodes; kwargs...)))
end

# A node that lowers piece by piece (a compound segment or style, a periodic style, a full
# turn) renders as one region per side of its style, with no seams between pieces for
# per-region operations such as `Rounded` to take for corners. Where each side can be
# stitched from the pieces' edges, it is, which keeps every curve and costs a small fraction
# of the union of the pieces. A path that overlaps itself is the user's error, so neither
# way checks for it.
# `nodes` are the node's pieces as nodes, in order along the path.
function _pieced_lowering(::Type{T}, nodes; kwargs...) where {T}
    stitched = _stitched_sides(T, nodes)
    isnothing(stitched) || return stitched
    pieces = reduce(
        vcat,
        (vcat(pathtopolys(n; kwargs...)) for n in nodes);
        init=GeometryEntity{T}[]
    )
    return _union_of_pieces(T, pieces)
end

function _union_of_pieces(::Type{T}, pieces) where {T}
    isempty(pieces) && return CurvilinearRegion{T}[]
    return union2d_curved(_insert_junction_vertices(T, pieces))
end

# The regions of consecutive nodes, one per side of their style, each bounded by the nodes'
# edges in order; or `nothing` where the edges don't bound one region per side. They do
# when every node is a straight, turn or B-spline in a trace or CPW style of constant or
# tapered width, and at each junction the nodes meet end to end with each side's edges
# overlapping, so that a step in width is a step in the side's outline. A turn no wider
# than its style, whose inner edge `pathtopolys` clips at the turn's center, a full turn,
# and a node that ends where it starts, closing a ring, take the union instead.
function _stitched_sides(::Type{T}, nodes) where {T}
    atol = DeviceLayout.onenanometer(T) / 1000
    # A piece no longer than the tolerance, such as the sliver that `resolve_periodic` can
    # leave at the end of a node, would put two points within the tolerance at each corner
    # it ends at, and both would be taken for vertices along a straight edge and dropped.
    nodes = filter(n -> pathlength(n.seg) > atol, nodes)
    isempty(nodes) && return nothing
    edges = [_side_edges(n.sty) for n in nodes]
    any(isnothing, edges) && return nothing
    nsides = length(first(edges))
    all(e -> length(e) == nsides, edges) || return nothing
    all(i -> _stitchable(nodes[i], edges[i], atol), eachindex(nodes)) || return nothing
    for i = 1:(length(nodes) - 1)
        _stitchable_junction(nodes[i], nodes[i + 1], edges[i], edges[i + 1], atol) ||
            return nothing
    end
    norm(Paths.p1(last(nodes).seg) - Paths.p0(first(nodes).seg)) <= atol && return nothing
    return [_stitched_side(T, nodes, [e[k] for e in edges], atol) for k = 1:nsides]
end

# The offsets of the right and left edges of each side of a style, right to left, as
# constants or functions of arc length.
_side_edges(::Paths.Style) = nothing
_side_edges(sty::Paths.SimpleTrace) = ((-Paths.extent(sty), Paths.extent(sty)),)
_side_edges(sty::Paths.TaperTrace) =
    ((t -> -Paths.extent(sty, t), t -> Paths.extent(sty, t)),)
_side_edges(sty::Paths.SimpleCPW) =
    ((-Paths.extent(sty), -Paths.trace(sty) / 2), (Paths.trace(sty) / 2, Paths.extent(sty)))
_side_edges(sty::Paths.TaperCPW) = (
    (t -> -Paths.extent(sty, t), t -> -Paths.trace(sty, t) / 2),
    (t -> Paths.trace(sty, t) / 2, t -> Paths.extent(sty, t))
)
_edge_offset(o::DeviceLayout.Coordinate, t) = o
_edge_offset(o, t) = o(t)
_edge_offsets(edges, t) = [_edge_offset(o, t) for side in edges for o in side]

_left_normal(α) = Point(-sin(α), cos(α))
_edge_start(seg, o) =
    Paths.p0(seg) + _edge_offset(o, zero(pathlength(seg))) * _left_normal(Paths.α0(seg))
_edge_end(seg, o) =
    Paths.p1(seg) + _edge_offset(o, pathlength(seg)) * _left_normal(Paths.α1(seg))

# Widths vary at most linearly, so edges in order at both ends stay in order between.
function _stitchable(n::Paths.Node, edges, atol)
    l = pathlength(n.seg)
    o0, o1 = _edge_offsets(edges, zero(l)), _edge_offsets(edges, l)
    (all(>(atol), diff(o0)) && all(>(atol), diff(o1))) || return false
    n.seg isa Union{Paths.Straight, Paths.BSpline} && return true
    n.seg isa Paths.Turn || return false
    extent = max(-first(o0), last(o0), -first(o1), last(o1))
    return !_is_full_turn(n.seg) && n.seg.r - extent > atol
end

# The nodes meet end to end, and each side's edges at the end of `a` overlap its edges at
# the start of `b`, so the side is one region across the junction.
function _stitchable_junction(a::Paths.Node, b::Paths.Node, edges_a, edges_b, atol)
    oa = _edge_offsets(edges_a, pathlength(a.seg))
    ob = _edge_offsets(edges_b, zero(pathlength(b.seg)))
    extent = maximum(abs, [oa; ob])
    norm(Paths.p1(a.seg) - Paths.p0(b.seg)) <= atol || return false
    Δα = rem2pi(uconvert(NoUnits, Paths.α0(b.seg) - Paths.α1(a.seg)), RoundNearest)
    abs(Δα) * extent <= atol || return false
    return all(1:2:length(oa)) do k
        return max(oa[k], ob[k]) < min(oa[k + 1], ob[k + 1]) - atol
    end
end

# One side's region: its right edges forward along the nodes, then its left edges back.
# Where the width steps at a junction, the outline steps along the junction's normal.
function _stitched_side(::Type{T}, nodes, edges, atol) where {T}
    pts = Point{T}[]
    curves = Paths.Segment[]
    starts = Int[]
    for (n, (right, _)) in zip(nodes, edges)
        _push_apart!(pts, _edge_start(n.seg, right), atol)
        if !(n.seg isa Paths.Straight)
            push!(curves, Paths.offset(n.seg, right))
            push!(starts, length(pts))
        end
        push!(pts, _edge_end(n.seg, right))
    end
    for k in reverse(eachindex(nodes))
        seg, left = nodes[k].seg, last(edges[k])
        _push_apart!(pts, _edge_end(seg, left), atol)
        if !(seg isa Paths.Straight)
            push!(curves, Paths.offset(seg, left))
            push!(starts, -length(pts))
        end
        push!(pts, _edge_start(seg, left))
    end
    keep = [!_straight_through(pts, abs.(starts), i, atol) for i in eachindex(pts)]
    starts = [sign(s) * count(view(keep, 1:abs(s))) for s in starts]
    return CurvilinearRegion(CurvilinearPolygon{T}(pts[keep], curves, starts))
end
_push_apart!(pts, p, atol) = (isempty(pts) || norm(p - last(pts)) > atol) && push!(pts, p)

# Whether the edges at vertex `i` of a loop are straight and continue each other in one
# line, as where two straights meet with the same width.
function _straight_through(pts, curve_starts, i, atol)
    n = length(pts)
    (i in curve_starts || mod1(i - 1, n) in curve_starts) && return false
    a, b, c = pts[mod1(i - 1, n)], pts[i], pts[mod1(i + 1, n)]
    len = norm(c - a)
    return len > 2atol &&
           abs(_cross(c - a, b - a)) <= atol * len &&
           zero(len^2) < (b - a) ⋅ (c - a) < len^2
end

# Where the width changes at a junction, a corner of one piece lies partway along the end of
# the other. Clipper rounds both to its grid, which moves the corner off a slanted end, and
# the pieces stay separate unless the end has a vertex there too. So each straight edge of a
# piece gets the corners of other pieces that lie on it. Pieces meet only at their straight
# ends, so curved edges are left alone, and only pieces whose bounds touch are compared.
# All pairs of bounds are still checked, but that is cheap next to the point-on-edge tests
# it saves. A 1 pm tolerance is far above the float error at a junction and far below any
# feature.
function _insert_junction_vertices(::Type{T}, pieces) where {T}
    atol = DeviceLayout.onenanometer(T) / 1000
    corners = [_piece_vertices(p) for p in pieces]
    boxes = [_padded_bounds(c, atol) for c in corners]
    return map(eachindex(pieces)) do i
        others = Point{T}[]
        for j in eachindex(pieces)
            (j == i || !_boxes_touch(boxes[i], boxes[j])) && continue
            append!(others, corners[j])
        end
        return _with_junction_vertices(pieces[i], others, atol)
    end
end
_piece_vertices(p::Union{Polygon, CurvilinearPolygon}) = points(p)
_piece_vertices(r::CurvilinearRegion) =
    reduce(vcat, points.(r.holes); init=points(r.exterior))
# Other entities, which a user's style may return, take no part in junction noding.
_piece_vertices(::GeometryEntity{T}) where {T} = Point{T}[]
# A piece's straight edges join its vertices, so the vertices' bounds contain them.
function _padded_bounds(pts::Vector{Point{T}}, pad) where {T}
    isempty(pts) && return nothing
    return (
        xmin=minimum(p -> p.x, pts) - pad,
        xmax=maximum(p -> p.x, pts) + pad,
        ymin=minimum(p -> p.y, pts) - pad,
        ymax=maximum(p -> p.y, pts) + pad
    )
end
_boxes_touch(a, b) =
    !isnothing(a) &&
    !isnothing(b) &&
    a.xmin <= b.xmax &&
    b.xmin <= a.xmax &&
    a.ymin <= b.ymax &&
    b.ymin <= a.ymax

_with_junction_vertices(p::Polygon, others, atol) =
    Polygon(first(_loop_with_junction_vertices(points(p), Int[], others, atol)))
function _with_junction_vertices(p::CurvilinearPolygon{T}, others, atol) where {T}
    pts, newidx = _loop_with_junction_vertices(points(p), p.curve_start_idx, others, atol)
    length(pts) == length(points(p)) && return p
    return CurvilinearPolygon{T}(pts, copy(p.curves), newidx[p.curve_start_idx])
end
_with_junction_vertices(r::CurvilinearRegion{T}, others, atol) where {T} =
    CurvilinearRegion{T}(
        _with_junction_vertices(r.exterior, others, atol),
        [_with_junction_vertices(h, others, atol) for h in r.holes]
    )
_with_junction_vertices(p::GeometryEntity, others, atol) = p

# The loop's points with `others` that lie strictly inside its straight edges inserted in
# order along each edge, and the new index of each original point.
function _loop_with_junction_vertices(
    pts::Vector{Point{T}},
    curve_starts,
    others,
    atol
) where {T}
    n = length(pts)
    out = Point{T}[]
    newidx = Vector{Int}(undef, n)
    for i = 1:n
        push!(out, pts[i])
        newidx[i] = length(out)
        i in curve_starts && continue
        a, b = pts[i], pts[mod1(i + 1, n)]
        len = norm(b - a)
        len > 2atol || continue
        u = (b - a) / len
        hits = [
            q for q in others if
            abs(_cross(u, q - a)) <= atol && atol < (q - a) ⋅ u < len - atol
        ]
        sort!(hits; by=q -> (q - a) ⋅ u)
        for q in hits
            norm(q - out[end]) > atol && push!(out, q)
        end
    end
    return out, newidx
end

# The two PeriodicStyle methods below exist for dispatch specificity (CompoundSegment
# has its own generic-Style method); they share this body.
function _pathtopolys_periodic(
    seg::Paths.Segment{T},
    sty::Paths.PeriodicStyle;
    kwargs...
) where {T}
    subsegs, substys = Paths.resolve_periodic(seg, sty)
    return _pieced_lowering(T, Paths.Node.(subsegs, substys); kwargs...)
end
pathtopolys(seg::Paths.Segment{T}, sty::Paths.PeriodicStyle; kwargs...) where {T} =
    _pathtopolys_periodic(seg, sty; kwargs...)
pathtopolys(seg::Paths.CompoundSegment{T}, sty::Paths.PeriodicStyle; kwargs...) where {T} =
    _pathtopolys_periodic(seg, sty; kwargs...)

function _compound_segment_slice(f::Paths.Segment{T}, start, stop) where {T}
    len = pathlength(f)
    iszero(start) && stop == len && return f

    if iszero(start)
        piece, _ = split(f, stop)
        return piece
    elseif stop == len
        _, piece = split(f, start)
        return piece
    end

    _, tail = split(f, start)
    piece, _ = split(tail, stop - start)
    return piece
end

function _compound_style_grid_render(
    f::Paths.Segment{T},
    s::Paths.CompoundStyle;
    kwargs...
) where {T}
    if length(s.styles) != length(s.grid) - 1
        throw(
            ArgumentError(
                "Number of grid points in compound style must equal the number of styles minus one."
            )
        )
    end

    len = pathlength(f)
    last_style = lastindex(s.styles)
    valid = filter(eachindex(s.styles)) do i
        start = max(s.grid[i], zero(T))
        stop = min(i == last_style ? len : s.grid[i + 1], len)
        return start < stop
    end
    isempty(valid) && return CurvilinearRegion{T}[]

    nodes = map(valid) do i
        grid_start = s.grid[i]
        start = max(grid_start, zero(T))
        stop = min(i == last_style ? len : s.grid[i + 1], len)
        piece = _compound_segment_slice(f, start, stop)
        sty = Paths.pin(s.styles[i]; start=start - grid_start, stop=stop - grid_start)
        return Paths.Node(piece, sty)
    end
    return _pieced_lowering(T, nodes; kwargs...)
end

function pathtopolys(
    f::Paths.CompoundSegment{T},
    s::Paths.CompoundStyle;
    kwargs...
) where {T}
    # Same simplification tag: segment/style boundaries align.
    if f.tag == s.tag
        return _pieced_lowering(T, Paths.Node.(f.segments, s.styles); kwargs...)
    end
    # Mismatched tags use the CompoundStyle grid over the whole path.
    return _compound_style_grid_render(f, s; kwargs...)
end

pathtopolys(f::Paths.CompoundSegment{T}, s::Paths.Style; kwargs...) where {T} =
    _pieced_lowering(T, compound_pinned_nodes(f, s); kwargs...)
# Wrapper segments route here; concrete-style methods only accept BaseContinuousSegment.
pathtopolys(
    f::Paths.CompoundSegment{T},
    sty::Paths.AbstractDecoratedStyle;
    kwargs...
) where {T} = _pathtopolys_ignoring_attachments(f, sty; kwargs...)
pathtopolys(::Paths.CompoundSegment{T}, ::Paths.NoRender; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(::Paths.CompoundSegment{T}, ::Paths.NoRenderContinuous; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(::Paths.CompoundSegment{T}, ::Paths.NoRenderDiscrete; kwargs...) where {T} =
    Polygon{T}[]
pathtopolys(::Paths.CompoundSegment{T}, ::Paths.SimpleNoRender; kwargs...) where {T} =
    Polygon{T}[]

# 4-----3
# trace->
# 1-----2
function corner_points(seg::Paths.Segment{T}, sty::Paths.Trace, clip::Bool) where {T}
    dir0 = Paths.α0(seg)
    dir1 = Paths.α1(seg)
    dp0, dm0 = dir0 + π / 2, dir0 - π / 2
    dp1, dm1 = dir1 + π / 2, dir1 - π / 2

    ext0 = Paths.Paths.extent(sty, zero(T))
    ext1 = Paths.Paths.extent(sty, pathlength(seg))
    if !clip
        tangents = [
            ext0 * Point(cos(dm0), sin(dm0)),
            ext1 * Point(cos(dm1), sin(dm1)),
            ext1 * Point(cos(dp1), sin(dp1)),
            ext0 * Point(cos(dp0), sin(dp0))
        ]
    else
        rad0 = Paths.curvatureradius(seg, zero(T))
        rad1 = Paths.curvatureradius(seg, pathlength(seg))
        ext0m = rad0 < zero(T) ? -max(-ext0, rad0) : ext0
        ext0p = rad0 > zero(T) ? min(ext0, rad0) : ext0
        ext1m = rad1 < zero(T) ? -max(-ext1, rad1) : ext1
        ext1p = rad1 > zero(T) ? min(ext1, rad1) : ext1
        tangents = [
            ext0m * Point(cos(dm0), sin(dm0)),
            ext1m * Point(cos(dm1), sin(dm1)),
            ext1p * Point(cos(dp1), sin(dp1)),
            ext0p * Point(cos(dp0), sin(dp0))
        ]
    end
    a, b = Paths.p0(seg), Paths.p1(seg)
    origins = [a, b, b, a]
    return origins .+ tangents
end

# 8-----7
# 5-----6
# trace->
# 4-----3
# 1-----2
function corner_points(seg::Paths.Segment{T}, sty::Paths.CPW, clip::Bool) where {T}
    dir0 = Paths.α0(seg)
    dir1 = Paths.α1(seg)
    dp0, dm0 = dir0 + π / 2, dir0 - π / 2
    dp1, dm1 = dir1 + π / 2, dir1 - π / 2

    ext00 = Paths.Paths.extent(sty, zero(T))
    ext01 = Paths.Paths.extent(sty, pathlength(seg))
    ext11 = Paths.trace(sty, pathlength(seg)) / 2
    ext10 = Paths.trace(sty, zero(T)) / 2

    if !clip
        tangents = [
            ext00 * Point(cos(dm0), sin(dm0)),
            ext01 * Point(cos(dm1), sin(dm1)),
            ext11 * Point(cos(dm1), sin(dm1)),
            ext10 * Point(cos(dm0), sin(dm0)),
            ext10 * Point(cos(dp0), sin(dp0)),
            ext11 * Point(cos(dp1), sin(dp1)),
            ext01 * Point(cos(dp1), sin(dp1)),
            ext00 * Point(cos(dp0), sin(dp0))
        ]
    else
        rad0 = Paths.curvatureradius(seg, zero(T))
        rad1 = Paths.curvatureradius(seg, pathlength(seg))
        # Ambiguous if inner points are identical

        ext00m = rad0 < zero(T) ? -max(-ext00, rad0) : ext00
        ext00p = rad0 > zero(T) ? min(ext00, rad0) : ext00
        ext10m = rad0 < zero(T) ? -max(-ext10, rad0) : ext10
        ext10p = rad0 > zero(T) ? min(ext10, rad0) : ext10

        ext01m = rad1 < zero(T) ? -max(-ext01, rad1) : ext01
        ext01p = rad1 > zero(T) ? min(ext01, rad1) : ext01
        ext11m = rad1 < zero(T) ? -max(-ext11, rad1) : ext11
        ext11p = rad1 > zero(T) ? min(ext11, rad1) : ext11

        tangents = [
            ext00m * Point(cos(dm0), sin(dm0)),
            ext01m * Point(cos(dm1), sin(dm1)),
            ext11m * Point(cos(dm1), sin(dm1)),
            ext10m * Point(cos(dm0), sin(dm0)),
            ext10p * Point(cos(dp0), sin(dp0)),
            ext11p * Point(cos(dp1), sin(dp1)),
            ext01p * Point(cos(dp1), sin(dp1)),
            ext00p * Point(cos(dp0), sin(dp0))
        ]
    end

    a, b = Paths.p0(seg), Paths.p1(seg)
    origins = [a, b, b, a, a, b, b, a]
    return origins .+ tangents
end

# The "base" continuous segment types a CurvilinearPolygon can be built from directly. The
# per-style methods below dispatch on this rather than Paths.Segment so the wrapper segments
# (CompoundSegment, OffsetSegment) route to their own generic-Style methods without a dispatch
# ambiguity (which otherwise forced one disambiguation method per wrapper/style pair).
const BaseContinuousSegment{T} = Union{Paths.Straight{T}, Paths.Turn{T}, Paths.BSpline{T}}

pathtopolys(f::BaseContinuousSegment{T}, s::Paths.CompoundStyle; kwargs...) where {T} =
    _compound_style_grid_render(f, s; kwargs...)

# A Turn sweeping a full multiple of 360° has coincident endpoints, which CurvilinearPolygon
# and the `pathtopolys` degenerate-point clipping logic would not handle correctly (issue #252)
_is_full_turn(seg::Paths.Segment) = false
function _is_full_turn(seg::Paths.Turn{T}) where {T}
    # Check endpoint coincidence with same tolerance as CurvilinearPolygon constructor deduplication
    return abs(seg.α) > 270° &&
           isapprox(Paths.p0(seg), Paths.p1(seg); atol=_endpoint_atol(T))
end

# A full turn lowers to one ring per side of its style: the union of its two halves, each of
# which is an ordinary turn. A ring is a `CurvilinearRegion` with a hole rather than a keyhole
# polygon, which OpenCASCADE rejects.
function _full_turn_rings(seg::Paths.Turn{T}, sty::Paths.Style; kwargs...) where {T}
    seg1, seg2, sty1, sty2 = split(seg, sty, pathlength(seg) / 2)
    halves = vcat(
        vcat(pathtopolys(Paths.Node(seg1, sty1); kwargs...)),
        vcat(pathtopolys(Paths.Node(seg2, sty2); kwargs...))
    )
    return _union_of_pieces(T, halves)
end

# Closed segments other than full turns (e.g. a closed BSpline) are not split but fail loudly
function _assert_open_segment(seg::Paths.Segment{T}) where {T}
    if isapprox(Paths.p0(seg), Paths.p1(seg); atol=_endpoint_atol(T))
        throw(
            ArgumentError(
                "cannot represent closed segment $seg as a single curvilinear polygon; " *
                "split it (e.g. with `Paths.split`) so each piece has distinct endpoints"
            )
        )
    end
end

# Traces generate one surface
# SimpleTrace can use constant offset
function pathtopolys(
    seg::BaseContinuousSegment{T},
    sty::Paths.SimpleTrace;
    kwargs...
) where {T}
    _is_full_turn(seg) && return _full_turn_rings(seg, sty; kwargs...)
    pts = corner_points(seg, sty, true)
    # Check if the points are degenerate (inner edge clipped to the curve origin when
    # radius ≤ extent). Coincident segment endpoints also make these checks fire — for
    # the wrong reason — so closed segments that are not split above fail loudly.
    if isapprox(pts[1], pts[2])
        _assert_open_segment(seg)
        return CurvilinearPolygon(pts[2:end], [Paths.offset(seg, Paths.extent(sty))], [-2])
    elseif isapprox(pts[3], pts[4])
        _assert_open_segment(seg)
        return CurvilinearPolygon(pts[1:3], [Paths.offset(seg, -Paths.extent(sty))], [1])
    end
    return CurvilinearPolygon(
        pts,
        [Paths.offset(seg, -Paths.extent(sty)), Paths.offset(seg, Paths.extent(sty))],
        [1, -3]
    )
end

function pathtopolys(seg::Paths.BSpline{T}, sty::Paths.SimpleTrace; kwargs...) where {T}
    pts = corner_points(seg, sty, false)
    return CurvilinearPolygon(
        pts,
        [Paths.offset(seg, -Paths.extent(sty)), Paths.offset(seg, Paths.extent(sty))],
        [1, -3]
    )
end

function pathtopolys(seg::BaseContinuousSegment{T}, sty::Paths.Trace; kwargs...) where {T}
    _is_full_turn(seg) && return _full_turn_rings(seg, sty; kwargs...)
    pts = corner_points(seg, sty, false)
    return CurvilinearPolygon(
        pts,
        [
            Paths.offset(seg, t -> -Paths.extent(sty, t)),
            Paths.offset(seg, t -> Paths.extent(sty, t))
        ],
        [1, -3]
    )
end

# CPWs generate two surfaces
function pathtopolys(
    seg::BaseContinuousSegment{T},
    sty::Paths.SimpleCPW;
    kwargs...
) where {T}
    _is_full_turn(seg) && return _full_turn_rings(seg, sty; kwargs...)
    pts = corner_points(seg, sty, true)
    # As for SimpleTrace above: the degenerate-point checks below are for the
    # radius ≤ extent clip, not for closed segments.
    (isapprox(pts[1], pts[2]) || isapprox(pts[7], pts[8])) && _assert_open_segment(seg)
    return [
        isapprox(pts[1], pts[2]) ?
        CurvilinearPolygon(pts[2:4], [Paths.offset(seg, -Paths.trace(sty) / 2)], [-2]) :
        CurvilinearPolygon(
            pts[1:4],
            [
                Paths.offset(seg, -Paths.extent(sty)),
                Paths.offset(seg, -Paths.trace(sty) / 2)
            ],
            [1, -3]
        ),
        isapprox(pts[7], pts[8]) ?
        CurvilinearPolygon(pts[5:7], [Paths.offset(seg, Paths.trace(sty) / 2)], [1]) :
        CurvilinearPolygon(
            pts[5:8],
            [Paths.offset(seg, Paths.trace(sty) / 2), Paths.offset(seg, Paths.extent(sty))],
            [1, -3]
        )
    ]
end

function pathtopolys(seg::Paths.BSpline{T}, sty::Paths.SimpleCPW; kwargs...) where {T}
    pts = corner_points(seg, sty, false)
    return [
        CurvilinearPolygon(
            pts[1:4],
            [
                Paths.offset(seg, -Paths.extent(sty)),
                Paths.offset(seg, -Paths.trace(sty) / 2)
            ],
            [1, -3]
        ),
        CurvilinearPolygon(
            pts[5:8],
            [Paths.offset(seg, Paths.trace(sty) / 2), Paths.offset(seg, Paths.extent(sty))],
            [1, -3]
        )
    ]
end

function pathtopolys(seg::BaseContinuousSegment{T}, sty::Paths.CPW; kwargs...) where {T}
    _is_full_turn(seg) && return _full_turn_rings(seg, sty; kwargs...)
    pts = corner_points(seg, sty, false)
    return [
        CurvilinearPolygon(
            pts[1:4],
            [
                Paths.offset(seg, t -> -Paths.extent(sty, t)),
                Paths.offset(seg, t -> -Paths.trace(sty, t) / 2)
            ],
            [1, -3]
        ),
        CurvilinearPolygon(
            pts[5:end],
            [
                Paths.offset(seg, t -> Paths.trace(sty, t) / 2),
                Paths.offset(seg, t -> Paths.extent(sty, t))
            ],
            [1, -3]
        )
    ]
end

# Strands generate 2*num polygons (plus and minus side for each strand).
# Each strand is a trace-like shape at a computed offset from center.
function pathtopolys(seg::BaseContinuousSegment{T}, sty::Paths.Strands; kwargs...) where {T}
    _is_full_turn(seg) && return _full_turn_rings(seg, sty; kwargs...)
    polys = Union{CurvilinearPolygon{T}, Polygon{T}}[]
    for i = 0:(Paths.num(sty) - 1)
        # Offset to center of strand i, plus half-width for edges
        strand_inner(t) =
            Paths.offset(sty, t) + i * (Paths.width(sty, t) + Paths.spacing(sty, t))
        strand_outer(t) = strand_inner(t) + Paths.width(sty, t)
        # Plus side (left of path)
        p_pts = _strand_corners(seg, strand_inner, strand_outer)
        push!(
            polys,
            CurvilinearPolygon(
                p_pts,
                [Paths.offset(seg, strand_inner), Paths.offset(seg, strand_outer)],
                [1, -3]
            )
        )
        # Minus side (right of path)
        m_pts = _strand_corners(seg, t -> -strand_outer(t), t -> -strand_inner(t))
        push!(
            polys,
            CurvilinearPolygon(
                m_pts,
                [
                    Paths.offset(seg, t -> -strand_outer(t)),
                    Paths.offset(seg, t -> -strand_inner(t))
                ],
                [1, -3]
            )
        )
    end
    return polys
end

function _strand_corners(seg::Paths.Segment{T}, inner_offset, outer_offset) where {T}
    l = pathlength(seg)
    dir0 = Paths.α0(seg)
    dir1 = Paths.α1(seg)
    a, b = Paths.p0(seg), Paths.p1(seg)
    return [
        a + inner_offset(zero(T)) * Point(-sin(dir0), cos(dir0)),
        b + inner_offset(l) * Point(-sin(dir1), cos(dir1)),
        b + outer_offset(l) * Point(-sin(dir1), cos(dir1)),
        a + outer_offset(zero(T)) * Point(-sin(dir0), cos(dir0))
    ]
end

# Rounded terminations use the shared symbolic rounding producer so GDS and SolidModel keep the
# same fillet geometry until the final renderer decides whether to discretize.
const TerminationStyle =
    Union{Paths.TraceTermination, Paths.CPWOpenTermination, Paths.CPWShortTermination}

_termination_curvilinear(e::Polygon) = e
function _termination_curvilinear(
    e::StyledEntity{T, Polygon{T}, <:Polygons.Rounded}
) where {T}
    return round_to_curvilinearpolygon(
        e.ent,
        Polygons.radius(e.sty);
        corner_indices=cornerindices(points(e.ent), e.sty),
        min_side_len=e.sty.min_side_len,
        min_angle=e.sty.min_angle
    )
end

function pathtopolys(
    seg::BaseContinuousSegment{T},
    sty::TerminationStyle;
    kwargs...
) where {T}
    # vcat normalizes the scalar-vs-vector shape of _poly (one or two polygons).
    return _termination_curvilinear.(vcat(DeviceLayout._poly(seg, sty)))
end
function pathtopolys(
    seg::Paths.CompoundSegment{T},
    sty::TerminationStyle;
    kwargs...
) where {T}
    return _termination_curvilinear.(vcat(DeviceLayout._poly(seg, sty)))
end

# Types that together can use straight lines only
const LinearSegment{T} =
    Union{Paths.Straight{T}, Paths.ConstantOffset{T, Paths.Straight{T}}}
const LinearStyle = Union{
    Paths.SimpleTrace,
    Paths.SimpleCPW,
    Paths.SimpleStrands,
    Paths.TaperTrace,
    Paths.TaperCPW
}
islinear(::LinearSegment{T}, ::LinearStyle) where {T} = Val(true)
islinear(::Paths.Segment{T}, ::Paths.Style) where {T} = Val(false)

to_polygons(
    seg::Paths.ConstantOffset{T, Paths.Straight{T}},
    sty::LinearStyle;
    kwargs...
) where {T} = to_polygons(Paths.resolve_offset(seg), sty; kwargs...)

pathtopolys(seg::Paths.Segment{T}, sty::Paths.AbstractDecoratedStyle; kwargs...) where {T} =
    _pathtopolys_ignoring_attachments(seg, sty; kwargs...)

# Segment-level calls bypass the Node linearity gate, so straight linear cases need explicit
# polygon-producing methods. Dispatch on Paths.Straight keeps these methods below the wrapper
# handlers and above the generic curvilinear segment methods.
# TODO: Could return CurvilinearPolygon(corner_points(...)) with empty curve list instead,
# keeping everything in the CurvilinearPolygon representation. Currently falls back to
# to_polygons because discretize_curve doesn't handle zero-curvature segments efficiently.
pathtopolys(seg::Paths.Straight{T}, sty::Paths.SimpleTrace; kwargs...) where {T} =
    to_polygons(seg, sty; kwargs...)
pathtopolys(seg::Paths.Straight{T}, sty::Paths.SimpleCPW; kwargs...) where {T} =
    to_polygons(seg, sty; kwargs...)
pathtopolys(seg::Paths.Straight{T}, sty::Paths.SimpleStrands; kwargs...) where {T} =
    to_polygons(seg, sty; kwargs...)
pathtopolys(seg::Paths.Straight{T}, sty::Paths.TaperTrace; kwargs...) where {T} =
    to_polygons(seg, sty; kwargs...)
pathtopolys(seg::Paths.Straight{T}, sty::Paths.TaperCPW; kwargs...) where {T} =
    to_polygons(seg, sty; kwargs...)

# Dispatch node->primitive based on kernel and requirements for representing node exactly
function pathtopolys(node::Paths.Node{T}; kwargs...) where {T}
    # Zero-length continuous-style nodes expand to nothing.
    # Their coincident endpoints would otherwise trip the closed-segment check meant for full turns
    iszero(pathlength(node.seg)) &&
        node.sty isa Paths.ContinuousStyle &&
        return CurvilinearPolygon{T}[]
    return pathtopolys(node, islinear(node.seg, node.sty); kwargs...)
end
# A linear path can be exactly represented using plain Polygons.
function pathtopolys(node::Paths.Node, ::Val{true}; kwargs...)
    return to_polygons(node.seg, node.sty; kwargs...)
end

function pathtopolys(node::Paths.Node, ::Val{false}; kwargs...)
    return pathtopolys(node.seg, node.sty; kwargs...)
end

## Helper methods
"""
    perimeter(p::CurvilinearRegion)

The perimeter of a `CurvilinearRegion`: the total length of its exterior and all of its holes,
measured along curves.
"""
function perimeter(p::CurvilinearRegion)
    return perimeter(p.exterior) + sum(perimeter, p.holes; init=zero(perimeter(p.exterior)))
end

"""
    perimeter(p::CurvilinearPolygon)

The perimeter of a `CurvilinearPolygon`, measured along curves.
"""
function perimeter(p::CurvilinearPolygon)
    edges = norm.(circshift(p.p, -1) .- p.p)
    for (c, i) in zip(p.curves, p.curve_start_idx)
        edges[i] = Paths.arclength(c)
    end
    return sum(edges)
end

# Only indices that don't start or end a curve are available for rounding.
# cornerindices(p::CurvilinearPolygon, s::GeometryEntityStyle) = cornerindices(p, p0(s))
function cornerindices(p::CurvilinearPolygon{T}) where {T}
    curve_bound_ind = vcat((x -> [x, (x % length(p.p)) + 1]).(p.curve_start_idx)...)
    valid_ind = setdiff(1:length(p.p), curve_bound_ind)
    return valid_ind
end
function cornerindices(p::CurvilinearPolygon, p0::Vector{<:Point}; tol)
    isempty(p0) && return Int[]
    valid_ind = cornerindices(p)
    return isempty(valid_ind) ? Int[] : valid_ind[cornerindices(p.p[valid_ind], p0; tol)]
end
function cornerindices(p::CurvilinearPolygon, r::Polygons.Rounded)
    ss = cornerindices(p)
    isempty(ss) && return Int[]
    if isempty(p0(r))
        selected = ss
    else
        # Match p0 against all roundable vertices (straight-straight + line-arc + arc-arc)
        # jointly, so a p0 point targeting a line-arc or arc-arc corner doesn't accidentally
        # claim a straight-straight corner for inverse_selection.
        la = line_arc_cornerindices(p)
        aa = arc_arc_cornerindices(p)
        all_roundable = vcat(ss, la, aa)
        roundable_pts = p.p[all_roundable]
        matched = Polygons.cornerindices(roundable_pts, p0(r); tol=r.selection_tolerance)
        matched_orig = isempty(matched) ? Int[] : all_roundable[matched]
        selected = filter(i -> i in ss, matched_orig)
    end
    return r.inverse_selection ? setdiff(ss, selected) : selected
end

"""
    line_arc_cornerindices(p::CurvilinearPolygon)

Return indices of vertices where one edge is straight and the other is a `Paths.Turn` arc (line-arc
corners). These are the vertices at curve boundaries that can be fillet-rounded.
"""
line_arc_cornerindices(::AbstractPolygon) = Int[]
line_arc_cornerindices(::AbstractPolygon, ::Polygons.Rounded) = Int[]

function line_arc_cornerindices(p::CurvilinearPolygon)
    indices = Int[]
    n = length(p.p)
    for i = 1:n
        edge = edge_type_at_vertex(p, i)
        # Only Turn-backed line-arc corners are roundable by the current circle solver.
        is_line_arc =
            (edge.incoming == :straight && edge.outgoing isa Paths.Turn) ||
            (edge.outgoing == :straight && edge.incoming isa Paths.Turn)
        if is_line_arc
            push!(indices, i)
        end
    end
    return indices
end
function line_arc_cornerindices(p::CurvilinearPolygon, sty::Polygons.Rounded)
    all_la = line_arc_cornerindices(p)
    isempty(all_la) && return Int[]
    if isempty(p0(sty))
        selected = all_la
    else
        # Match across all roundable corner types so p0 selection is mutually exclusive.
        straight = cornerindices(p)
        all_roundable = vcat(straight, all_la, arc_arc_cornerindices(p))
        roundable_pts = p.p[all_roundable]
        matched =
            Polygons.cornerindices(roundable_pts, p0(sty); tol=sty.selection_tolerance)
        matched_orig = isempty(matched) ? Int[] : all_roundable[matched]
        selected = filter(i -> i in all_la, matched_orig)
    end
    return sty.inverse_selection ? setdiff(all_la, selected) : selected
end

"""
    arc_arc_cornerindices(p::CurvilinearPolygon)

Return indices of vertices where both edges are `Paths.Turn` arcs (arc-arc corners), which can
be fillet-rounded against each other by `rounded_corner_segment_arc_arc`. Corners involving a
non-`Turn` curve (e.g. a `BSpline`) are excluded: the arc-arc fillet solver is circle-based
and only handles `Turn`s, so such corners are left un-rounded rather than mis-dispatched.
"""
arc_arc_cornerindices(::AbstractPolygon) = Int[]
arc_arc_cornerindices(::AbstractPolygon, ::Polygons.Rounded) = Int[]

function arc_arc_cornerindices(p::CurvilinearPolygon)
    indices = Int[]
    n = length(p.p)
    for i = 1:n
        edge = edge_type_at_vertex(p, i)
        # Only Turn-Turn corners are roundable by the current circle solver.
        is_arc_arc = (edge.incoming isa Paths.Turn) && (edge.outgoing isa Paths.Turn)
        if is_arc_arc
            push!(indices, i)
        end
    end
    return indices
end
function arc_arc_cornerindices(p::CurvilinearPolygon, sty::Polygons.Rounded)
    all_aa = arc_arc_cornerindices(p)
    isempty(all_aa) && return Int[]
    if isempty(p0(sty))
        selected = all_aa
    else
        # Match across all roundable corner types so p0 selection is mutually exclusive.
        straight = cornerindices(p)
        all_la = line_arc_cornerindices(p)
        all_roundable = vcat(straight, all_la, all_aa)
        roundable_pts = p.p[all_roundable]
        matched =
            Polygons.cornerindices(roundable_pts, p0(sty); tol=sty.selection_tolerance)
        matched_orig = isempty(matched) ? Int[] : all_roundable[matched]
        selected = filter(i -> i in all_aa, matched_orig)
    end
    return sty.inverse_selection ? setdiff(all_aa, selected) : selected
end

"""
    edge_type_at_vertex(p::CurvilinearPolygon, i::Int)

For vertex `i`, determine whether the incoming and outgoing edges are straight or curved.

Returns a NamedTuple `(incoming=..., outgoing=...)` where each field is either
`:straight` or the `Paths.Segment` (e.g., `Paths.Turn`) for that edge.

  - **Outgoing edge** (from `p[i]` to `p[i+1]`): curved if any
    `curve_start_idx[k] == i`
  - **Incoming edge** (from `p[i-1]` to `p[i]`): curved if any
    `curve_start_idx[k] == mod1(i-1, n)`
"""
function edge_type_at_vertex(p::CurvilinearPolygon, i::Int)
    n = length(p.p)
    prev_i = mod1(i - 1, n)

    incoming = :straight
    outgoing = :straight
    for (k, csi) in enumerate(p.curve_start_idx)
        if csi == prev_i
            incoming = p.curves[k]
        end
        if csi == i
            outgoing = p.curves[k]
        end
    end
    return (; incoming=incoming, outgoing=outgoing)
end

"""
    to_polygons(ent::CurvilinearPolygon{S}, sty::Polygons.Rounded{T}; kwargs...)

Apply rounding to a CurvilinearPolygon and discretize the result to a plain `Polygon`.

This routes through the single symbolic rounding producer `round_to_curvilinearpolygon`,
which rounds both straight-straight corners and line-arc corners and returns a
`CurvilinearPolygon` whose fillets (and trimmed original arcs) are kept as symbolic
`Paths.Turn`s. The resulting curves are then discretized by the shared
`to_polygons(::CurvilinearPolygon; atol, rtol)` so that *all* curve discretization in the
package — paths and rounding alike — goes through one tolerance-controlled code path.

This is the GDS-side consumer; the SolidModel side keeps the `CurvilinearPolygon` symbolic
as native arcs. Both call the same producer (see `round_to_curvilinearpolygon`).

Known limitation: routing GDS rounding through the shared marching discretizer can over-refine
small fillets. The geometry stays within tolerance; only the point density is excessive. The
root cause is the t_scale-dependent curvature guard in `discretization_grid`, so the fix belongs
there rather than in the rounding producer.
"""
function to_polygons(
    ent::CurvilinearPolygon{S},
    sty::Polygons.Rounded{T};
    atol=Polygons._round_atol(S, T),
    rtol=nothing,
    kwargs...
) where {S, T}
    iszero(Polygons.radius(sty)) && return to_polygons(ent; atol=atol, rtol=rtol, kwargs...)
    resolved = _resolve_roundable_offsets(ent)
    # Reuse Rounded's corner selection and radius semantics, but keep fillets symbolic until
    # the CurvilinearPolygon discretizer runs.
    rounded = round_to_curvilinearpolygon(
        resolved,
        Polygons.radius(sty);
        corner_indices=cornerindices(resolved, sty),
        line_arc_corner_indices=line_arc_cornerindices(resolved, sty),
        arc_arc_corner_indices=arc_arc_cornerindices(resolved, sty),
        min_angle=sty.min_angle,
        min_side_len=sty.min_side_len
    )
    return to_polygons(rounded; atol=atol, rtol=rtol, kwargs...)
end

"""
    round_to_curvilinearpolygon(pol, radius; kwargs...)

Round selected polygon corners and return a `CurvilinearPolygon` whose fillets remain symbolic
`Paths.Turn` arcs. GDS later discretizes those arcs through `to_polygons(::CurvilinearPolygon)`;
SolidModel/OpenCascade can keep them native.
"""
function round_to_curvilinearpolygon(
    pol::GeometryEntity{T},
    radius::S;
    corner_indices=eachindex(points(pol)),
    line_arc_corner_indices=nothing,
    arc_arc_corner_indices=nothing,
    min_angle=1e-3,
    relative::Bool=(T <: Length) && (S <: Real),
    min_side_len=relative ? zero(T) : radius
)::CurvilinearPolygon{T} where {T, S <: DeviceLayout.Coordinate}
    # A curve-free CurvilinearPolygon has no line-arc or arc-arc corners, so this reduces to
    # straight-straight rounding in the CurvilinearPolygon method below.
    return round_to_curvilinearpolygon(
        CurvilinearPolygon(points(pol)),
        radius;
        corner_indices,
        line_arc_corner_indices,
        arc_arc_corner_indices,
        min_angle,
        relative,
        min_side_len
    )
end

function round_to_curvilinearpolygon(
    pol::CurvilinearPolygon{T},
    radius::S;
    corner_indices=eachindex(points(pol)),
    line_arc_corner_indices=nothing,
    arc_arc_corner_indices=nothing,
    min_angle=1e-3,
    relative::Bool=(T <: Length) && (S <: Real),
    min_side_len=relative ? zero(T) : radius
)::CurvilinearPolygon{T} where {T, S <: DeviceLayout.Coordinate}
    # If radius is dimensional, non-relative rounding.
    V = float(T)
    # Tie break for Real, Real introduces a type instability for non-dimensional.
    relative = ((T <: Length) && (S <: Real)) || (relative && T <: Real && S <: Real)

    poly = points(pol)
    len = length(poly)
    new_points = Point{V}[]
    # Fillets are always Turns, but a surviving original curve pushed through untouched can be
    # any Segment (e.g. a BSpline on an un-roundable corner), so hold the general element type.
    new_curves = Paths.Segment{V}[]
    new_curve_start_idx = Int[]

    # Track trims for existing curves when rounding line-arc corners
    trim_start_pts = Dict{Int, Point{V}}()
    trim_end_pts = Dict{Int, Point{V}}()

    la_indices = if !isnothing(line_arc_corner_indices)
        line_arc_corner_indices
    else
        line_arc_cornerindices(pol)
    end

    aa_indices = if !isnothing(arc_arc_corner_indices)
        arc_arc_corner_indices
    else
        arc_arc_cornerindices(pol)
    end

    # Per-vertex membership checks below run once per polygon point; use Set/Dict to keep this O(n).
    la_set = Set(la_indices)
    aa_set = Set(aa_indices)
    corner_set = Set(corner_indices)
    curve_index_at_vertex = Dict{Int, Int}()
    for (k, v) in pairs(pol.curve_start_idx)
        curve_index_at_vertex[v] = k
    end

    for i in eachindex(poly)
        edge = edge_type_at_vertex(pol, i)
        is_line_arc = i in la_set

        if is_line_arc
            # A line-arc corner has a straight edge on one side and an arc on the other.
            # `arc_is_outgoing` records which: true means line→arc (line incoming, arc
            # outgoing), false means arc→line. This picks the arc curve to fillet against
            # and the far end of the straight edge (`p_line`) to fillet against.
            arc_is_outgoing = edge.outgoing != :straight
            arc_curve = arc_is_outgoing ? edge.outgoing : edge.incoming
            p_line = arc_is_outgoing ? poly[mod1(i - 1, len)] : poly[mod1(i + 1, len)]
            straight_len = norm(p_line - poly[i])
            arc_len = Paths.pathlength(arc_curve)
            radius_dim = relative ? radius * min(straight_len, arc_len) : radius
            result = rounded_corner_segment_line_arc(
                p_line,
                poly[i],
                arc_curve,
                arc_is_outgoing,
                radius_dim;
                min_side_len=min_side_len,
                min_angle=min_angle
            )
            if !isnothing(result)
                push!(new_points, Paths.p0(result.fillet))
                push!(new_curves, result.fillet)
                push!(new_curve_start_idx, length(new_points))
                push!(new_points, Paths.p1(result.fillet))
                # Record where this fillet meets the original arc (T_arc) so the arc can be
                # trimmed back to that tangent point in the second pass below. Which end of
                # the arc is trimmed depends on orientation: a line→arc corner (outgoing)
                # cuts the arc's START, an arc→line corner cuts its END.
                arc_start_vtx = arc_is_outgoing ? i : mod1(i - 1, len)
                curve_k = get(curve_index_at_vertex, arc_start_vtx, nothing)
                if !isnothing(curve_k)
                    if arc_is_outgoing
                        trim_start_pts[curve_k] = result.T_arc
                    else
                        trim_end_pts[curve_k] = result.T_arc
                    end
                end
            else
                push!(new_points, poly[i])
            end
        elseif i in aa_set
            # Arc-arc fillets trim the incoming arc's end and outgoing arc's start.
            in_curve_k = get(curve_index_at_vertex, mod1(i - 1, len), nothing)
            out_curve_k = get(curve_index_at_vertex, i, nothing)
            # Skip an arc meeting itself (single closed arc), where both edges are one curve,
            # "corner between an arc and itself" is ill-defined.
            if in_curve_k == out_curve_k
                push!(new_points, poly[i])
            else
                arc_in = edge.incoming
                arc_out = edge.outgoing
                radius_dim =
                    relative ?
                    radius * min(Paths.pathlength(arc_in), Paths.pathlength(arc_out)) :
                    radius
                result = rounded_corner_segment_arc_arc(
                    arc_in,
                    arc_out,
                    radius_dim;
                    min_side_len=min_side_len,
                    min_angle=min_angle
                )
                if !isnothing(result)
                    push!(new_points, Paths.p0(result.fillet))
                    push!(new_curves, result.fillet)
                    push!(new_curve_start_idx, length(new_points))
                    push!(new_points, Paths.p1(result.fillet))
                    !isnothing(in_curve_k) && (trim_end_pts[in_curve_k] = result.T_in)
                    !isnothing(out_curve_k) && (trim_start_pts[out_curve_k] = result.T_out)
                else
                    push!(new_points, poly[i])
                end
            end
        elseif !(i in corner_set)
            push!(new_points, poly[i])
        else
            p0 = poly[mod1(i - 1, len)]
            p1 = poly[i]
            p2 = poly[mod1(i + 1, len)]
            radius_dim = relative ? radius * min(norm(p0 - p1), norm(p1 - p2)) : radius
            seg_or_p1 = rounded_corner_segment(
                p0,
                p1,
                p2,
                radius_dim,
                min_side_len=min_side_len,
                min_angle=min_angle
            )
            if seg_or_p1 isa Paths.Turn
                push!(new_points, Paths.p0(seg_or_p1))
                push!(new_curves, seg_or_p1)
                push!(new_curve_start_idx, length(new_points))
                push!(new_points, Paths.p1(seg_or_p1))
            else
                push!(new_points, seg_or_p1)
            end
        end
    end

    # Need to shift start indices for all old curves if new points were introduced
    # behind them by the additional curves. Need to do this iteratively, in case the
    # shifted point overtakes added in points.
    old_curve_start_idx = deepcopy(pol.curve_start_idx)
    for nci ∈ new_curve_start_idx
        old_curve_start_idx[old_curve_start_idx .>= nci] .+= 1
    end

    for (k, csi) in enumerate(old_curve_start_idx)
        original = pol.curves[k]
        has_start = haskey(trim_start_pts, k)
        has_end = haskey(trim_end_pts, k)
        if has_start || has_end
            total_len = Paths.pathlength(original)
            t_s =
                has_start ? Paths.pathlength_nearest(original, trim_start_pts[k]) :
                zero(total_len)
            t_e = has_end ? Paths.pathlength_nearest(original, trim_end_pts[k]) : total_len
            # Keep the arc only if a positive-length segment remains between the trim
            # points. t_e <= t_s means the two fillets' tangent points crossed over — the
            # requested radius was too large for this arc, so both fillets overlap. In that
            # case we drop the original arc entirely and let the fillets meet directly
            # (building a Turn here would give a zero- or negative-length arc).
            if t_e > t_s
                # Rebuild the surviving span as a fresh Turn: start at the trim point,
                # inherit the original direction there, and scale the sweep by the fraction
                # of arc length that survives the trim.
                p0_new = original(t_s)
                α0_new = Paths.direction(original, t_s)
                α_new = original.α * (t_e - t_s) / total_len
                push!(new_curves, Paths.Turn(α_new, original.r; p0=p0_new, α0=α0_new))
                push!(new_curve_start_idx, csi)
            end
        else
            push!(new_curves, original)
            push!(new_curve_start_idx, csi)
        end
    end

    # Constructor will sort curves by start index
    return CurvilinearPolygon(new_points, new_curves, new_curve_start_idx)
end

# Straight-straight corner fillet, returning a symbolic `Paths.Turn` (or `p1` if the corner
# can't be rounded). The `k`-matrix solve intersects the two edge-parallel offset lines to
# locate the rounding circle — the same geometry as `Polygons.rounded_corner`, but that one
# discretizes to points while this keeps the arc symbolic.
function rounded_corner_segment(
    p0::Point{T},
    p1::Point{T},
    p2::Point{T},
    radius::S;
    min_side_len=radius,
    min_angle=1e-3
) where {T, S <: DeviceLayout.Coordinate}
    geom = Polygons._rounded_corner_geometry(
        p0,
        p1,
        p2,
        radius;
        atol=Polygons._round_atol(T, S),
        min_side_len=min_side_len,
        min_angle=min_angle
    )
    isnothing(geom) && return p1
    return Paths.Turn(uconvert(°, geom.dα), geom.radius, geom.start, uconvert(°, geom.α0))
end

"""
    rounded_corner_segment_line_arc(
        p_line, p_corner, arc_curve, arc_is_outgoing, radius;
        min_side_len, min_angle
    )

Compute a fillet arc at the corner where a straight edge meets a circular arc, returning a
`Paths.Turn` segment (the symbolic fillet kept un-discretized). Used by
`round_to_curvilinearpolygon` for line-arc corners.

  - `p_line`: far endpoint of the straight edge (not the corner)
  - `p_corner`: vertex where the straight edge meets the arc
  - `arc_curve`: `Paths.Turn` representing the circular arc
  - `arc_is_outgoing`: `true` if the arc leaves from `p_corner`, `false` if it arrives
  - `radius`: fillet radius

Returns `(; fillet::Paths.Turn, T_line::Point, T_arc::Point)` or `nothing`.
"""
function rounded_corner_segment_line_arc(
    p_line::Point{T},
    p_corner::Point{T},
    arc_curve::Paths.Turn,
    arc_is_outgoing::Bool,
    radius::S;
    min_side_len=radius,
    min_angle=1e-3
) where {T, S <: DeviceLayout.Coordinate}
    V = float(T)
    r = convert(V, radius)
    atol = DeviceLayout.Polygons._round_atol(T, S)

    # Validate straight edge length
    line_len = norm(p_corner - p_line)
    if line_len < min_side_len && !isapprox(line_len, min_side_len, atol=atol)
        return nothing
    end

    # Line direction: from p_line toward p_corner
    v_line = (p_corner - p_line) / line_len
    α_line = atan(v_line.y, v_line.x)

    # Arc tangent direction at the corner
    arc_len = Paths.pathlength(arc_curve)
    α_arc = if arc_is_outgoing
        Paths.direction(arc_curve, zero(arc_len))
    else
        Paths.direction(arc_curve, arc_len)
    end

    # Matching traversal headings are already smooth. Anti-parallel headings form a cusp
    # that may still be roundable.
    smooth = if arc_is_outgoing
        isapprox_angle(α_line, α_arc; atol=min_angle)
    else
        isapprox_angle(α_line + π, α_arc; atol=min_angle)
    end
    if smooth
        return nothing
    end

    # Arc geometry
    O = Paths.curvaturecenter(arc_curve)
    R = abs(arc_curve.r)

    # Fillet center C_f must satisfy:
    #   (1) distance to straight edge = r  (tangent to line)
    #   (2) distance to arc center O  = D  (tangent to arc)
    # Constraint (1): C_f lies on a line parallel to the edge, offset by r.
    # Constraint (2): C_f lies on a circle of radius D centered at O.
    n_line = Point(-v_line.y, v_line.x)

    function solve_for_D(p_offset, D_val)
        w = p_offset - O
        b = w.x * v_line.x + w.y * v_line.y
        c = w.x * w.x + w.y * w.y - D_val * D_val
        disc = b * b - c
        disc < zero(disc) && return Point{float(V)}[]
        sq = sqrt(disc)
        s1 = -b + sq
        s2 = -b - sq
        return [p_offset + s * v_line for s in (s1, s2)]
    end

    function validate_t_line(cf)
        t = (cf - p_line).x * v_line.x + (cf - p_line).y * v_line.y
        return -atol < t < line_len + atol
    end

    # In-sweep test: pathlength_nearest clamps out-of-sweep points, so arc(nearest(Tp)) == Tp
    # iff the point lies on the arc sweep.
    function on_arc(Tp)
        t = Paths.pathlength_nearest(arc_curve, Tp)
        return isapprox(arc_curve(t), Tp; atol=atol)
    end

    # Tangent point on the arc circle. Try both sides of the center line; internal tangency with
    # r > R flips to O - R*u.
    function tangent_points_on_arc(C_f)
        norm_cf_o = norm(C_f - O)
        norm_cf_o < atol && return Point{float(V)}[]
        cf_dir = (C_f - O) / norm_cf_o
        return (O + R * cf_dir, O - R * cf_dir)
    end

    function make_fillet(C_f, T_line, T_arc_pt)
        # Winding order determines start/end:
        #   arc_is_outgoing=true:  ...line → T_line → [fillet] → T_arc → arc...
        #   arc_is_outgoing=false: ...arc → T_arc → [fillet] → T_line → line...
        start_pt, end_pt = arc_is_outgoing ? (T_line, T_arc_pt) : (T_arc_pt, T_line)

        # When tangent points coincide with C_f (fillet_r < atol),
        # the direction vectors are undefined — skip rounding this corner.
        norm_start = norm(start_pt - C_f)
        norm_end = norm(end_pt - C_f)
        (norm_start < atol || norm_end < atol) && return nothing
        d_start = (start_pt - C_f) / norm_start
        d_end = (end_pt - C_f) / norm_end

        cross_val = d_start.x * d_end.y - d_start.y * d_end.x
        dot_val = d_start.x * d_end.x + d_start.y * d_end.y
        dα = atan(cross_val, dot_val)

        # When the fillet sweep angle is tiny, the arc sagitta
        # (r·(1 - cos(dα/2))) is sub-nanometer — GMSH can't distinguish it from
        # a line and rejects it. Skip rounding this corner.
        abs(dα) < min_angle && return nothing

        # Tangent direction at start: perpendicular to radius, rotated by sweep direction
        angle_start = atan(d_start.y, d_start.x)
        α0 = angle_start + sign(dα) * π / 2

        return Paths.Turn(uconvert(°, dα), r; p0=start_pt, α0=uconvert(°, α0))
    end

    function valid_candidate(C_f)
        validate_t_line(C_f) || return nothing

        # Tangent point on line: foot of perpendicular from C_f
        t_proj = (C_f - p_line).x * v_line.x + (C_f - p_line).y * v_line.y
        T_line = p_line + t_proj * v_line

        for T_arc_pt in tangent_points_on_arc(C_f)
            isapprox(norm(C_f - T_arc_pt), r; atol=atol) || continue
            on_arc(T_arc_pt) || continue

            fillet = make_fillet(C_f, T_line, T_arc_pt)
            isnothing(fillet) && continue

            t_arc = Paths.pathlength_nearest(arc_curve, T_arc_pt)
            line_direction = arc_is_outgoing ? α_line : α_line + π
            arc_direction = Paths.direction(arc_curve, t_arc)
            headings_match = if arc_is_outgoing
                isapprox_angle(Paths.α0(fillet), line_direction; atol=min_angle) &&
                    isapprox_angle(Paths.α1(fillet), arc_direction; atol=min_angle)
            else
                isapprox_angle(Paths.α0(fillet), arc_direction; atol=min_angle) &&
                    isapprox_angle(Paths.α1(fillet), line_direction; atol=min_angle)
            end
            headings_match || continue

            (
                isapprox(
                    Paths.p0(fillet),
                    arc_is_outgoing ? T_line : T_arc_pt;
                    atol=atol
                ) &&
                isapprox(Paths.p1(fillet), arc_is_outgoing ? T_arc_pt : T_line; atol=atol)
            ) || continue

            return (; fillet, T_line, T_arc=T_arc_pt)
        end
        return nothing
    end

    best = nothing
    best_dist = zero(V)
    D_vals = abs(R - r) > zero(R) ? (R + r, abs(R - r)) : (R + r,)
    for fillet_side in (-1, 1)
        p_offset = p_corner + (r * fillet_side) * n_line
        for D_val in D_vals
            for C_f in solve_for_D(p_offset, D_val)
                candidate = valid_candidate(C_f)
                isnothing(candidate) && continue
                d = norm(C_f - p_corner)
                if isnothing(best) || d < best_dist
                    best = candidate
                    best_dist = d
                end
            end
        end
    end

    return best
end

_arc_arc_coordtype(::Type{T1}, ::Type{T2}) where {T1, T2} = float(promote_type(T1, T2))
function _arc_arc_coordtype(::Type{T1}, ::Type{T2}) where {T1 <: Length, T2 <: Length}
    try
        V = float(promote_type(T1, T2))
        zero(V)
        return V
    catch # upstream bug guard: `zero(V)` errors for same unit, mixed context on Unitful.jl <1.29
        N = float(promote_type(numtype(T1), numtype(T2)))
        return typeof(one(N) * unit(DeviceLayout.onemicron(T1)))
    end
end

"""
    rounded_corner_segment_arc_arc(arc_in, arc_out, radius; min_side_len, min_angle)

Compute a fillet arc at the corner where two circular arcs meet, returning a `Paths.Turn`
segment (the symbolic fillet kept un-discretized). Used by `round_to_curvilinearpolygon`
for arc-arc corners.

  - `arc_in`: `Paths.Turn` arriving at the shared corner (its `p1` is the corner)
  - `arc_out`: `Paths.Turn` leaving the shared corner (its `p0` is the corner)
  - `radius`: fillet radius

Returns `(; fillet::Paths.Turn, T_in::Point, T_out::Point)` or `nothing`, where `T_in`/`T_out`
are the tangent points on the incoming/outgoing arcs (used by the caller to trim both arcs).
"""
function rounded_corner_segment_arc_arc(
    arc_in::Paths.Turn{T1},
    arc_out::Paths.Turn{T2},
    radius::S;
    min_side_len=radius,
    min_angle=1e-3
) where {T1, T2, S <: DeviceLayout.Coordinate}
    V = _arc_arc_coordtype(T1, T2)
    arc_in = convert(Paths.Turn{V}, arc_in)
    arc_out = convert(Paths.Turn{V}, arc_out)
    r = convert(V, radius)
    atol = DeviceLayout.Polygons._round_atol(V, S)

    R_in = abs(arc_in.r) # arc.r is signed by handedness; tangency needs the geometric radius
    R_out = abs(arc_out.r)
    O_in = Paths.curvaturecenter(arc_in)
    O_out = Paths.curvaturecenter(arc_out)
    p_corner = Paths.p1(arc_in) # == Paths.p0(arc_out)

    # Matching headings are already smooth; anti-parallel headings form a cusp that may round.
    α_in = Paths.direction(arc_in, Paths.pathlength(arc_in))
    α_out = Paths.direction(arc_out, zero(Paths.pathlength(arc_out)))
    if isapprox_angle(α_in, α_out; atol=min_angle)
        return nothing
    end
    # min_side_len: accepted for parity with the line-arc solver, unused (no straight stub here).

    # Tangent point on this arc's circle (O, R): on the line O–C_f at distance R from O. The
    # side is O + R*u except for internal tangency with r > R (fillet contains the arc), where
    # it flips to O − R*u — so pick whichever side is exactly `r` from C_f, else reject C_f.
    function tangent_point(O, R, C_f)
        d = C_f - O
        nd = norm(d)
        nd < atol && return nothing
        u = d / nd
        T_plus = O + R * u
        isapprox(norm(C_f - T_plus), r; atol=atol) && return T_plus
        T_minus = O - R * u
        isapprox(norm(C_f - T_minus), r; atol=atol) && return T_minus
        return nothing
    end

    # In-sweep test: pathlength_nearest clamps out-of-sweep points, so arc(nearest(Tp)) == Tp iff in.
    function on_arc(arc, Tp)
        t = Paths.pathlength_nearest(arc, Tp)
        return isapprox(arc(t), Tp; atol=atol)
    end

    # Intersect circle(O_in, D_in) with circle(O_out, D_out) (radical-line form). a = offset
    # along the center line to the chord foot; disc (length²) < 0 → no hit, ≈0 → tangent.
    function solve_cc(D_in, D_out)
        pts = Point{V}[]
        d = norm(O_out - O_in)
        d < atol && return pts # concentric
        e = (O_out - O_in) / d
        n = Point(-e.y, e.x)
        a = (D_in^2 - D_out^2 + d^2) / (2 * d)
        disc = D_in^2 - a^2
        disc < -atol^2 && return pts
        P_mid = O_in + a * e
        if disc <= atol^2
            push!(pts, P_mid)
        else
            h = sqrt(disc)
            push!(pts, P_mid + h * n)
            push!(pts, P_mid - h * n)
        end
        return pts
    end

    # Four tangency combinations: each arc tangent externally (R + r) or internally (|R - r|);
    # an S-curve fillet hugs one arc outside, the other inside. Internal dropped when |R-r|≈0.
    candidate_centers = Point{V}[]
    D_ins = abs(R_in - r) > atol ? (R_in + r, abs(R_in - r)) : (R_in + r,)
    D_outs = abs(R_out - r) > atol ? (R_out + r, abs(R_out - r)) : (R_out + r,)
    for D_in in D_ins, D_out in D_outs
        append!(candidate_centers, solve_cc(D_in, D_out))
    end

    # Keep in-sweep candidates; pick the center nearest the corner.
    best = nothing
    best_dist = zero(V)
    for C_f in candidate_centers
        T_in = tangent_point(O_in, R_in, C_f)
        isnothing(T_in) && continue
        T_out = tangent_point(O_out, R_out, C_f)
        isnothing(T_out) && continue
        (on_arc(arc_in, T_in) && on_arc(arc_out, T_out)) || continue
        d = norm(C_f - p_corner)
        if isnothing(best) || d < best_dist
            best = (C_f, T_in, T_out)
            best_dist = d
        end
    end
    isnothing(best) && return nothing
    C_f, T_in, T_out = best

    # Fillet runs T_in → T_out; sweep = signed angle between the radius directions.
    norm_start = norm(T_in - C_f)
    norm_end = norm(T_out - C_f)
    (norm_start < atol || norm_end < atol) && return nothing
    d_start = (T_in - C_f) / norm_start
    d_end = (T_out - C_f) / norm_end
    cross_val = d_start.x * d_end.y - d_start.y * d_end.x
    dot_val = d_start.x * d_end.x + d_start.y * d_end.y
    dα = atan(cross_val, dot_val)

    abs(dα) < min_angle && return nothing # tiny sweep → sub-nm sagitta GMSH rejects

    angle_start = atan(d_start.y, d_start.x)
    α0 = angle_start + sign(dα) * π / 2 # heading = radius direction rotated into travel

    fillet = Paths.Turn(uconvert(°, dα), r; p0=T_in, α0=uconvert(°, α0))
    t_in = Paths.pathlength_nearest(arc_in, T_in)
    t_out = Paths.pathlength_nearest(arc_out, T_out)

    # The fillet must span T_in → T_out and match the traversal direction of both arcs.
    # Endpoint-only checks can accept a tangent line whose direction is reversed.
    (
        isapprox(Paths.p0(fillet), T_in; atol=atol) &&
        isapprox(Paths.p1(fillet), T_out; atol=atol) &&
        isapprox_angle(Paths.α0(fillet), Paths.direction(arc_in, t_in); atol=min_angle) &&
        isapprox_angle(Paths.α1(fillet), Paths.direction(arc_out, t_out); atol=min_angle)
    ) || return nothing
    return (; fillet, T_in, T_out)
end

######## Styled entity → curvilinear geometry
#
# `to_curvilinear` expands a (possibly nested) styled entity into curve-bearing geometry —
# a `CurvilinearPolygon`, a `CurvilinearRegion`, or a `Vector` of those — preserving arcs
# instead of discretizing them. It is the single source of truth shared by the SolidModel
# render path, the GDS `Rounded` bridge (`to_polygons(::StyledEntity, ::Rounded)`), and
# curve recovery (`_normalize_curved_clip_arg`). `styled_loop` is the per-contour worker that applies one
# resolved style to one loop; `to_curvilinear` drives the recursion over nesting and trees.

# Given a loop (Polygon or CurvilinearPolygon) and one resolved style, produce a
# CurvilinearPolygon. Rounded produces exact fillet arcs; Plain/NoRender are pass-through.
styled_loop(p::Polygon, ::Plain; kwargs...) = CurvilinearPolygon(points(p))
styled_loop(::Polygon{T}, ::NoRender; kwargs...) where {T} = CurvilinearPolygon(Point{T}[])
function styled_loop(p::GeometryEntity, sty::OptionalStyle; kwargs...)
    return styled_loop(
        p,
        get(kwargs, sty.flag, sty.default) ? sty.true_style : sty.false_style;
        kwargs...
    )
end
function styled_loop(p::GeometryEntity, sty::Rounded; kwargs...)
    resolved = _resolve_roundable_offsets(p) # Rounding needs Turn, not ConstantOffset{T, Turn{T}}
    return round_to_curvilinearpolygon(
        resolved,
        radius(sty),
        min_side_len=sty.min_side_len,
        corner_indices=cornerindices(resolved, sty),
        line_arc_corner_indices=line_arc_cornerindices(resolved, sty),
        arc_arc_corner_indices=arc_arc_cornerindices(resolved, sty),
        min_angle=sty.min_angle
    )
end
# Styles that don't affect geometry (mesh sizing, direction annotation) leave the loop as-is.
styled_loop(p::Polygon, ::Union{MeshSized, WithDirection}; kwargs...) =
    CurvilinearPolygon(points(p))
styled_loop(l::CurvilinearPolygon, ::Union{MeshSized, WithDirection}; kwargs...) = l
# Clipper `PolyNode`s carry their loop in `contour`; convert then apply the style. Restricted
# to `PolyNode` so unrelated types fail at dispatch instead of hitting a missing `contour`.
styled_loop(n::PolyNode, sty; kwargs...) = styled_loop(Polygon(contour(n)), sty; kwargs...)

styled_loop(l::CurvilinearPolygon, sty::Plain; kwargs...) = l
styled_loop(::CurvilinearPolygon{T}, ::NoRender; kwargs...) where {T} =
    CurvilinearPolygon(Point{T}[])
# A lone loop is styled as a single contour, `[1]`, as in `to_polygons`.
styled_loop(l::Union{Polygon, CurvilinearPolygon}, sty::StyleDict; kwargs...) =
    styled_loop(l, Polygons._single_contour_style(sty); kwargs...)

# Whether `styled_loop` styles a loop of type `L` with `sty`. A style without a method, such
# as a user's bias, can depend on which side of a hole the material is on, so a region under
# it is styled as a whole, through `to_polygons`.
styles_each_loop(::Type{L}, sty) where {L} = hasmethod(styled_loop, Tuple{L, typeof(sty)})
styles_each_loop(::Type{L}, sty::OptionalStyle) where {L} =
    styles_each_loop(L, sty.true_style) && styles_each_loop(L, sty.false_style)
styles_each_loop(::Type{L}, sty::StyleDict) where {L} =
    styles_each_loop(L, sty.default) && all(s -> styles_each_loop(L, s), values(sty.styles))

# Expand a styled entity into curve-bearing geometry. Entry points accept a bare style
# (single style applied to the whole entity) and dispatch by entity type below.
# To AbstractPolygon, CurvilinearPolygon, CurvilinearRegion, or vector of those.
# If this produces an AbstractPolygon and the styled entity should be curve-bearing, warn for curve loss.
to_curvilinear(ent::GeometryEntity, sty; kwargs...) =
    _to_curvilinear_discretize(ent, sty; kwargs...)
function _to_curvilinear_discretize(ent, sty; kwargs...)
    expanded = to_polygons(ent, sty; kwargs...)
    discretized =
        expanded isa AbstractPolygon ||
        (expanded isa AbstractVector && any(x -> x isa AbstractPolygon, expanded))
    discretized && _maybe_warn_curve_loss(sty(ent))
    return expanded
end
# A circle is exactly representable as four arcs, so styled circles keep their curves
# (and participate in curve recovery) instead of falling to the discretizing fallback.
# Unequal-radii ellipses are not representable as arcs and discretize as before.
to_curvilinear(ent::Ellipse, sty; kwargs...) =
    iscircle(ent) ? to_curvilinear(CurvilinearPolygon(ent), sty; kwargs...) :
    _to_curvilinear_discretize(ent, sty; kwargs...)
# Nested styles: expand the inner style first (inner-out), then apply the outer style to the
# resulting curvilinear geometry so both rounding passes see exact arcs.
function to_curvilinear(ent::StyledEntity, sty; kwargs...)
    return to_curvilinear(to_curvilinear(ent.ent, ent.sty; kwargs...), sty; kwargs...)
end
to_curvilinear(ents::AbstractVector, sty; kwargs...) =
    vcat(to_curvilinear.(ents, Ref(sty); kwargs...)...)
to_curvilinear(ent::AbstractPolygon, sty; kwargs...) =
    styled_loop(convert(Polygon, ent), sty; kwargs...)
to_curvilinear(ent::CurvilinearPolygon, sty; kwargs...) = styled_loop(ent, sty; kwargs...)
# Path nodes expand through `pathtopolys`, which preserves curves; geometry-transparent
# styles pass through. Without this method a `MeshSized` path node falls to the generic
# `to_polygons` fallback and silently discretizes its arcs. Zero-length continuous-style
# nodes (as left around `attach!`/`launch!`) expand to nothing, matching `_normalize_curved_clip_arg`.
# Geometry-changing styles must specialize or fall back to `to_polygons`: `Rounded` applies rounding,
# `ToTolerance` applies tolerance control through the `to_polygons` fallback
function to_curvilinear(
    n::Paths.Node{T},
    ::Union{MeshSized, WithDirection, Plain};
    kwargs...
) where {T}
    iszero(pathlength(n.seg)) &&
        n.sty isa Paths.ContinuousStyle &&
        return CurvilinearPolygon{T}[]
    return pathtopolys(n; kwargs...)
end
# `OptionalStyle` selects one of its two branches, either of which may be geometry-transparent,
# so resolve the flag first rather than treating the wrapper itself as opaque.
to_curvilinear(n::Paths.Node, sty::OptionalStyle; kwargs...) = to_curvilinear(
    n,
    get(kwargs, sty.flag, sty.default) ? sty.true_style : sty.false_style;
    kwargs...
)
to_curvilinear(ent::StyledEntity, sty::OptionalStyle; kwargs...) = to_curvilinear(
    ent,
    get(kwargs, sty.flag, sty.default) ? sty.true_style : sty.false_style;
    kwargs...
)

# Rounding needs inner boundaries healed, so styled entities that lower to several polygons
# are unioned first. A path node needs no union: a node that lowers in pieces returns their
# union already.
to_curvilinear(ent::StyledEntity; kwargs...) = to_curvilinear(ent.ent, ent.sty; kwargs...)
to_curvilinear(ent::Paths.Node; kwargs...) = pathtopolys(ent; kwargs...)
function to_curvilinear(ent::Paths.Node, sty::Rounded; kwargs...)
    inner = to_curvilinear(ent; kwargs...)
    inner isa AbstractVector && return to_curvilinear.(inner, Ref(sty); kwargs...)
    return to_curvilinear(inner, sty; kwargs...)
end
function to_curvilinear(ent::StyledEntity, sty::Rounded; kwargs...)
    inner = to_curvilinear(ent; kwargs...)
    if inner isa AbstractVector
        regions = union2d_curved(inner)
        return to_curvilinear.(regions, Ref(sty); kwargs...)
    end
    return to_curvilinear(inner, sty; kwargs...)
end

_is_roundable_offset(::Paths.ConstantOffset{T, Paths.Turn{T}}) where {T} = true
_is_roundable_offset(seg) = false
_resolve_roundable_offset(seg::Paths.ConstantOffset{T, Paths.Turn{T}}) where {T} =
    Paths.resolve_offset(seg)
_resolve_roundable_offset(seg) = seg
_resolve_roundable_offsets(ent::GeometryEntity) = ent
function _resolve_roundable_offsets(poly::CurvilinearPolygon)
    !(any(_is_roundable_offset.(poly.curves))) && return poly
    return CurvilinearPolygon(
        poly.p,
        [_resolve_roundable_offset(k) for k in poly.curves],
        poly.curve_start_idx
    )
end
function _resolve_roundable_offsets(reg::CurvilinearRegion)
    return CurvilinearRegion(
        _resolve_roundable_offsets(reg.exterior),
        _resolve_roundable_offsets.(reg.holes)
    )
end

to_curvilinear(ent::ClippedPolygon, sty; kwargs...) =
    to_curvilinear(ent, StyleDict(sty); kwargs...)
to_curvilinear(ent::CurvilinearRegion, sty; kwargs...) =
    to_curvilinear(ent, StyleDict(sty); kwargs...)
function to_curvilinear(ent::ClippedPolygon{T}, sty::StyleDict; kwargs...) where {T}
    # Flatten the tree into a collection of CurvilinearRegion with style applied per contour.
    flat = CurvilinearRegion{T}[]
    function add_region(node)
        push!(
            flat,
            CurvilinearRegion{T}(
                styled_loop(node, sty[node]; kwargs...),
                styled_loop.(node.children, getindex.(Ref(sty), node.children); kwargs...)
            )
        )
        for n in node.children
            add_region.(n.children) # Add all grandchildren -- positives
        end
    end
    add_region.(ent.tree.children)
    return flat
end
function to_curvilinear(ent::CurvilinearRegion{T}, sty::StyleDict; kwargs...) where {T}
    return CurvilinearRegion{T}(
        styled_loop(ent.exterior, sty[1]; kwargs...),
        styled_loop.(ent.holes, getindex.(sty, 1, 1:length(ent.holes)); kwargs...)
    )
end

# Whether discretizing this entity to plain polygons loses curve geometry. Plain polygon
# types and linear path nodes are exactly representable as polygons; other entity types
# are assumed to carry curves unless they declare otherwise, so that unrecognized
# curve-bearing entities still trigger the loss warning below.
_carries_curves(e) = true
_carries_curves(::AbstractPolygon) = false
_carries_curves(e::CurvilinearPolygon) = !isempty(e.curves)
_carries_curves(e::CurvilinearRegion) =
    _carries_curves(e.exterior) || any(_carries_curves, e.holes)
_carries_curves(n::Paths.Node) = islinear(n.seg, n.sty) isa Val{false}
_carries_curves(e::StyledEntity{T, U, <:Rounded}) where {T, U} = true
function _carries_curves(e::StyledEntity{T, U, <:StyleDict}) where {T, U}
    return e.sty.default isa Rounded ||
           any(x -> x isa Rounded, values(e.sty.styles)) ||
           _carries_curves(e.ent)
end
_carries_curves(e::StyledEntity{T, U}) where {T, U} = _carries_curves(e.ent)

# Entities without a curve-preserving method are discretized.
# Warn once per entity type per context so the loss is observable.
const _curve_loss_warned = Set{Symbol}()
function _maybe_warn_curve_loss(e; context=:recover_curves)
    _carries_curves(e) || return nothing
    key = Symbol(context, " ", typeof(e))
    key in _curve_loss_warned && return nothing
    push!(_curve_loss_warned, key)
    if context === :solidmodel
        @warn "Rendering entities of type $(typeof(e)) to an OpenCascade SolidModel " *
              "discretizes their curves, because they have no OpenCascade " *
              "`SolidModels.to_primitives` method and are rendered via to_polygons. (This " *
              "warning is shown once per entity type.)"
        return nothing
    end
    @warn "recover_curves: entities of type $(typeof(e)) have no curve-recovery method " *
          "and are discretized via to_polygons — any curves they carry will not be " *
          "recovered. (This warning is shown once per entity type.)"
    return nothing
end

# Bridge for nested Rounded styles in the Cell/GDS rendering path. Without it, the inner
# style resolves to a plain Polygon (losing arc info), so the outer Rounded could only do
# line-line rounding. Routing the inner styles through `to_curvilinear` yields exact fillet
# arcs, so the outer Rounded can apply line-arc rounding via to_polygons(_, ::Rounded).
function to_polygons(ent::StyledEntity, sty::Rounded; kwargs...)
    inner = to_curvilinear(ent; kwargs...)
    if inner isa AbstractVector
        regions = union2d_curved(inner) # Heal internal boundaries
        rounded_regions = to_curvilinear.(regions, Ref(sty); kwargs...)
        return only.(to_polygons.(rounded_regions; kwargs...)) # to_polygons(region) is a one-element Vector
    end
    rounded_inner = to_curvilinear(inner, sty; kwargs...)
    return to_polygons(rounded_inner; kwargs...)
end
function to_polygons(ent::Paths.Node, sty::Rounded; kwargs...)
    rounded = to_curvilinear(ent, sty; kwargs...)
    rounded isa AbstractVector || return to_polygons(rounded; kwargs...)
    return [p for r in rounded for p in vcat(to_polygons(r; kwargs...))]
end

include("curve_recovery.jl")

end # module
