module Polygons

using LinearAlgebra

import Base: +, -, *, /, ==, isapprox
import Base: convert, getindex
import Base: copy, promote_rule

using ForwardDiff
import CoordinateTransformations: AffineMap, LinearMap, Translation, Transformation
import DeviceLayout.Clipper
import DeviceLayout.Clipper: children, contour
import StaticArrays
import SpatialIndexing
import SpatialIndexing: mbr

import DeviceLayout
import DeviceLayout:
    AbstractGeometry,
    AbstractPolygon,
    Coordinate,
    GeometryEntity,
    GeometryEntityStyle,
    GeometryReference,
    GeometryStructure,
    Reflection,
    Rotation,
    ScaledIsometry,
    Transformation,
    Translation,
    Meta,
    GDSMeta
import DeviceLayout:
    bounds,
    center,
    flat_elements,
    halo,
    isapprox_cardinal,
    lowerleft,
    mag,
    magnify,
    offset,
    orientation,
    origin,
    preserves_angles,
    reflect_across_xaxis,
    reflect_across_line,
    rotate,
    rotated_direction,
    rotate90,
    rotation,
    to_polygons,
    transform,
    translate,
    upperright,
    xrefl
import Unitful
import Unitful: Quantity, Length, dimension, unit, ustrip, uconvert, °
using ..Points
using ..Rectangles

import IntervalTrees
import IntervalTrees: IntervalTree, IntervalValue
import IntervalSets.(..)
import IntervalSets.endpoints

export Polygon, ClippedPolygon, Ellipse, Circle, LineSegment
export circle,
    circle_polygon,
    clip,
    cliptree,
    circularapprox,
    circularequality,
    difference2d,
    gridpoints_in_polygon,
    intersect2d,
    offset,
    perimeter,
    points,
    radius,
    rounded_corner,
    sweep_poly,
    unfold,
    union2d,
    xor2d

export difference2d_layerwise,
    intersect2d_layerwise, union2d_layerwise, xor2d_layerwise, clip_tiled

const USCALE = 1.0 * Unitful.fm
const SCALE  = 10.0^9

# One engine per task: it holds mutable C++ state, so tasks running concurrently can't share
# one. Reusing it within a task avoids an allocation and finalizer per call.
clipper() = get!(Clipper.Clip, task_local_storage(), :DeviceLayout_clip)::Clipper.Clip

@inline unsafe_round(x::Number) = round(ustrip(x)) * unit(x)
@inline unsafe_round(x::Point) = unsafe_round.(x)

"""
    struct Polygon{T} <: AbstractPolygon{T}
        p::Vector{Point{T}}
        Polygon{T}(x) where {T} = new{T}(x)
        Polygon{T}(x::AbstractPolygon) where {T} = convert(Polygon{T}, x)
    end

Polygon defined by list of coordinates. The first point should not be repeated
at the end (although this is true for the GDS format).

Polygons should be oriented counterclockwise, since clockwise polygons are treated
as holes in clipping operations like [`union2d`](@ref), although the GDS format does not
treat different orientations differently.
"""
struct Polygon{T} <: AbstractPolygon{T}
    p::Vector{Point{T}}
    Polygon{T}(x) where {T} = new{T}(x)
    Polygon{T}(x::AbstractPolygon) where {T} = convert(Polygon{T}, x)
end

"""
    Polygon(p0::Point, p1::Point, p2::Point, p3::Point...)

Convenience constructor for a `Polygon{T}` object.
"""
Polygon(p0::Point, p1::Point, p2::Point, p3::Point...) = Polygon([p0, p1, p2, p3...])

"""
    Polygon{T}(parr::AbstractVector{Point{T}})

Convenience constructor for a `Polygon{T}` object.
"""
Polygon(parr::AbstractVector{Point{T}}) where {T} = Polygon{T}(parr)

Polygon(parr::AbstractVector{Point}) =
    error("polygon creation failed. Perhaps you mixed units and unitless numbers?")

==(p1::Polygon, p2::Polygon) = (p1.p == p2.p)
isapprox(p1::Polygon, p2::Polygon; kwargs...) = isapprox(p1.p, p2.p; kwargs...)
copy(p::Polygon) = Polygon(copy(p.p))

_point_count_str(n) = string(n, n == 1 ? " point" : " points")

# Compact form: the constructor expression for small polygons, a summary for large ones
# when the output is limited (as in the REPL or inside a collection)
function Base.show(io::IO, p::Polygon)
    n = length(p.p)
    if get(io, :limit, false)::Bool && n > 8
        return print(io, "Polygon with ", _point_count_str(n))
    end
    print(io, "Polygon(")
    join(io, p.p, ", ")
    return print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", p::Polygon)
    print(io, "Polygon with ", _point_count_str(length(p.p)))
    return _show_point_list(io, p.p)
end

# Indented, indexed list of points, truncated with ⋮ if `io` is limited
function _show_point_list(io::IO, pts)
    n = length(pts)
    maxpts = get(io, :limit, false)::Bool ? 20 : n
    shown =
        n <= maxpts ? eachindex(pts) :
        Iterators.flatten((1:(maxpts ÷ 2), (n - maxpts ÷ 2 + 1):n))
    lastidx = 0
    for i in shown
        i > lastidx + 1 && print(io, "\n   ⋮")
        print(io, "\n   [", i, "] ", pts[i])
        lastidx = i
    end
end

"""
    struct Ellipse{T} <: GeometryEntity{T}
        center::Point{T}
        radii::NTuple{2, T}
        angle::typeof(1.0°)
        Ellipse{T}(c, r, a) where {T} = new{T}(c, r[1] < r[2] ? (r[2], r[1]) : r, a)
    end
    Ellipse(center::Point; r::Coordinate) = Ellipse(center, (r, r), 0.0°)
    Ellipse(center::Point, radii, angle)

Represent an ellipse with a centroid, radii and major axis angle. The major axis radius is
stored first within `radii`, and the axis angle is defined CCW from the positive x-axis.
"""
struct Ellipse{T} <: GeometryEntity{T}
    center::Point{T}
    radii::NTuple{2, T}
    angle::typeof(1.0°)
    Ellipse{T}(c, r, a) where {T} = new{T}(c, r[1] < r[2] ? (r[2], r[1]) : r, a)
end
Ellipse(center::Point{T}, radii::NTuple{2, T}, angle) where {T} =
    Ellipse{T}(center, radii, angle)
function Ellipse(center::Point{T}, radii, angle) where {T}
    V = float(promote_type(T, typeof(radii[1]), typeof(radii[2])))
    return Ellipse{V}(center, radii, angle)
end
Ellipse(center::Point; r::Coordinate) = Ellipse(center, (r, r), 0.0°)

copy(e::Ellipse) = Ellipse(e.center, e.radii, e.angle)

Base.show(io::IO, e::Ellipse) =
    print(io, "Ellipse(", e.center, ", ", e.radii, ", ", e.angle, ")")

"""
    Circle(center::Point, r::Coordinate)
    Circle(r::Coordinate)

Construct an Ellipse with major and minor radii equal to `r` at `center` (or origin if not provided).

The result satisfies [`iscircle`](@ref Polygons.iscircle), so it discretizes with the constant-curvature
fast path and participates in curve recovery (see [`recover_curves`](@ref DeviceLayout.Curvilinear.recover_curves)) as an exact
four-arc representation.
"""
Circle(center::Point{T}, r::T) where {T} = Ellipse(center, (r, r), 0.0°)
Circle(r::T) where {T <: Coordinate} = Circle(zero(Point{T}), r)
function Circle(center::Point{S}, r::T) where {S, T}
    V = float(promote_type(S, T))
    return Circle(convert(Point{V}, center), convert(V, r))
end

"""
    iscircle(e::Ellipse)

Whether `e` is a circle, meaning its radii are exactly (bitwise) equal.

Exact equality is guaranteed for ellipses constructed with `Circle` and is preserved by
angle-preserving transformations (translation, rotation, reflection, uniform scaling),
which apply identical operations to both radii. An ellipse whose radii were computed
independently and merely agree approximately is not treated as a circle: circles take
exact representations (four 90° arcs in curve recovery) and fast paths, which are only
valid when the radii are exactly equal.
"""
iscircle(e::Ellipse) = e.radii[1] == e.radii[2]

center(e::Ellipse) = e.center
r1(e::Ellipse) = e.radii[1]
r2(e::Ellipse) = e.radii[2]
angle(e::Ellipse) = e.angle

convert(::Type{GeometryEntity{T}}, e::Ellipse) where {T} = convert(Ellipse{T}, e)
convert(::Type{GeometryEntity{T}}, e::Ellipse{T}) where {T} = e
function convert(::Type{Ellipse{T}}, e::Ellipse{S}) where {T, S}
    return Ellipse{T}(convert(Point{T}, e.center), convert(NTuple{2, T}, e.radii), e.angle)
end

"""
    ellipse_curvature(e::Ellipse, θ)

Compute the curvature of an ellipse at parameter θ.
For an ellipse with semi-major axis `a` and semi-minor axis `b`,
the curvature is κ(φ) = ab / (a²sin²φ + b²cos²φ)^(3/2)
where φ is the angle measured from the major axis of the ellipse.

Since θ in the ellipse parameterization is measured from the global x-axis,
we need φ = θ - e.angle to get the angle relative to the ellipse's major axis.
"""
function ellipse_curvature(e::Ellipse, θ)
    a, b = e.radii[1], e.radii[2]  # a is major axis, b is minor axis
    φ = θ - e.angle  # Convert from global angle θ to ellipse-relative angle φ
    return (a * b) / (a^2 * sin(φ)^2 + b^2 * cos(φ)^2)^1.5
end

# Distance from centroid at θ from major axis
function _ellipse_r(φ, a, b)
    return (a * b) / sqrt((b * cos(φ))^2 + (a * sin(φ))^2)
end

# Point at θ from x axis with major axis at θ1
function _ellipse_p(θ, θ1, a, b)
    return _ellipse_r(θ - θ1, a, b) * Point(cos(θ), sin(θ))
end

function to_polygons(
    e::Ellipse;
    atol=DeviceLayout.onenanometer(eltype(e.center)),
    Δθ=nothing,
    rtol=nothing,
    kwargs...
)
    if !isnothing(Δθ) # Use Δθ-based discretization
        θs = ((0.0°):Δθ:(360° - Δθ))
    else # Use tolerance-based discretization
        if iscircle(e) # Constant curvature: sample uniformly at the sagitta-bounded step
            r = e.radii[1]
            if !isnothing(rtol)
                atol = max(atol, rtol * abs(r))
            end
            return Polygon(
                DeviceLayout.circular_arc(2pi, r, atol; center=e.center)[1:(end - 1)]
            )
        end
        # t_scale is used to approximately convert "t" (θ) to arclength, use the larger radius to be safe
        θs = (DeviceLayout.discretization_grid(
            Base.Fix1(ellipse_curvature, e),
            atol,
            (0.0, 2π);
            t_scale=e.radii[1],
            rtol=rtol
        )[1:(end - 1)])
    end
    return Polygon([e.center + _ellipse_p(θ, e.angle, e.radii[1], e.radii[2]) for θ in θs])
end

DeviceLayout.magnify(e::Ellipse, mag) = Ellipse(mag .* e.center, mag .* e.radii, e.angle)
function DeviceLayout.rotate(e::Ellipse, rot)
    Rot = Rotation(rot)
    return Ellipse(Rot(e.center), e.radii, rotated_direction(e.angle, Rot))
end
function DeviceLayout.reflect_across_xaxis(e::Ellipse)
    Refl = Reflection(0)
    return Ellipse(Refl(e.center), e.radii, rotated_direction(e.angle, Refl))
end
DeviceLayout.translate(e::Ellipse{T}, tra::Point{T}) where {T} =
    Ellipse(Translation(tra)(e.center), e.radii, e.angle)

function DeviceLayout.reflect_across_line(e::Ellipse, dir; through_pt=nothing)
    Refl = Reflection(dir; through_pt=through_pt)
    return Ellipse(Refl(e.center), e.radii, rotated_direction(e.angle, Refl))
end
function DeviceLayout.reflect_across_line(e::Ellipse, p0, p1)
    Refl = Reflection(p0, p1)
    return Ellipse(Refl(e.center), e.radii, rotated_direction(e.angle, Refl))
end

function transform(e::Ellipse{T}, f::ScaledIsometry) where {T}
    # `translate ∘ magnify ∘ rotate ∘ reflect_across_xaxis`
    Rot = Rotation(rotation(f))
    Tra = Translation(isnothing(origin(f)) ? zero(Point{T}) : origin(f))
    if xrefl(f)
        Refl = Reflection(0)
        return Ellipse(
            Tra(mag(f) .* (Rot ∘ Refl)(e.center)),
            mag(f) .* e.radii,
            rotated_direction(e.angle, Rot ∘ Refl)
        )
    else
        return Ellipse(
            Tra(mag(f) .* Rot(e.center)),
            mag(f) .* e.radii,
            rotated_direction(e.angle, Rot)
        )
    end
end

function transform(e::Ellipse, f::Transformation)
    preserves_angles(f) && return transform(e, ScaledIsometry(f))

    # Assemble the origin, major and minor end points, apply transforms to them.
    a, b = e.radii
    p1 = e.center + Rotation(e.angle)(Point(a, zero(a)))
    p2 = e.center + Rotation(e.angle + 90°)(Point(b, zero(b)))
    center, p1, p2 = f.([e.center, p1, p2])

    # center -> p1 and center -> p2 are no longer orthogonal (angles aren't preserved).
    new_major = p1 - center
    new_minor = p2 - center
    M = ustrip([new_major.x new_minor.x; new_major.y new_minor.y])
    cov = M * M'
    vals, vecs = eigen(cov) # real valued

    @assert vals[2] >= vals[1]
    θ = ((atand(vecs[2, 2], vecs[1, 2]) + 180) % 180)°
    return Ellipse(center, (sqrt(vals[2]), sqrt(vals[1])) .* oneunit(a), θ)
end

"""
    struct ClippedPolygon{T} <: AbstractPolygon{T}
        tree::Clipper.PolyNode{Point{T}}
    end

Collection of polygons defined by a call to Clipper.
"""
struct ClippedPolygon{T} <: AbstractPolygon{T}
    tree::Clipper.PolyNode{Point{T}}
end

# Count outer (positive-fill) contours and holes at any depth of the polygon tree
function _count_contours(node::Clipper.PolyNode, hole::Bool=false)
    outer = 0
    holes = 0
    for c in children(node)
        hole ? (holes += 1) : (outer += 1)
        o, h = _count_contours(c, !hole)
        outer += o
        holes += h
    end
    return outer, holes
end

function Base.show(io::IO, p::ClippedPolygon)
    outer, holes = _count_contours(p.tree)
    print(
        io,
        "ClippedPolygon with ",
        outer,
        outer == 1 ? " outer contour" : " outer contours"
    )
    return print(io, " and ", holes, holes == 1 ? " hole" : " holes")
end

"""
    circularequality(x, y)

Compare two arrays for equality, modulo circularshifts.
circularequality([1, 2, 3], [2, 3, 1]) == true
circularequality([1, 2, 3], [3, 2, 1]) == false
"""
function circularequality(x, y)
    if length(x) != length(y)
        return false
    end
    return circshift(x, 1 - findmin(x)[2]) == circshift(y, 1 - findmin(y)[2])
end

"""
    circularapprox(x, y)

Compare two arrays approximately, modulo circularshifts.
circularapprox([1, 2, 3], [2+1e-12, 3, 1]) == true
circularapprox([1, 2, 3], [3, 2, 1]) == false
"""
function circularapprox(x, y; kwargs...)
    if length(x) != length(y)
        return false
    end
    return isapprox(
        circshift(x, 1 - findmin(x)[2]),
        circshift(y, 1 - findmin(y)[2]);
        kwargs...
    )
end

ClippedPolygon{T}(x::Clipper.PolyNode{Point}) where {T} =
    ClippedPolygon{T}(recast(Clipper.PolyNode{Point{T}}, x))
function ==(p1::ClippedPolygon, p2::ClippedPolygon)
    function children_equal(l, r)
        # recursively check contours of all children in the tree
        length(Clipper.children(l)) == length(Clipper.children(r)) || return false
        for (x, y) in zip(Clipper.children(l), Clipper.children(r))
            (!circularequality(x.contour, y.contour) || !children_equal(x, y)) &&
                return false
        end
        return true
    end
    return children_equal(p1.tree, p2.tree)
end

function isapprox(p1::ClippedPolygon, p2::ClippedPolygon; kwargs...)
    function children_approx(l, r)
        # recursively check contours of all children in the tree
        length(Clipper.children(l)) == length(Clipper.children(r)) || return false
        for (x, y) in zip(Clipper.children(l), Clipper.children(r))
            (!circularapprox(x.contour, y.contour; kwargs...) || !children_approx(x, y)) &&
                return false
        end
        return true
    end
    return children_approx(p1.tree, p2.tree)
end

"""
    Base.getindex(p::ClippedPolygon, indices::Int...)

Return the `Clipper.PolyNode` corresponding to the indices location within `p.tree`.
"""
function Base.getindex(p::ClippedPolygon, indices::Int...)
    node = p.tree
    for i ∈ filter(x -> x != 0, indices)
        node = node.children[i]
    end
    return node
end

copy(p::ClippedPolygon) = ClippedPolygon(deepcopy(p.tree))

Base.broadcastable(x::Polygon) = Ref(x)
Base.broadcastable(x::ClippedPolygon) = Ref(x)

to_polygons(p::Polygon; kwargs...) = p
to_polygons(p::Rectangle; kwargs...) = convert(Polygon, p)
function to_polygons(p::ClippedPolygon{Int})
    return interiorcuts(p.tree, Polygon{Int}[])
end
function to_polygons(p::ClippedPolygon{T}; kwargs...) where {T}
    isempty(p.tree.children) && return Polygon{T}[]
    pc = clipperize(p)
    S = typeof(pc).parameters[1]
    pci = recast(Clipper.PolyNode{Point{Int64}}, pc.tree)
    userpoint(p) = unscale(only(reinterpret(Point{S}, [p])), T)
    o = interiorcuts(pci, Polygon{S}[], userpoint)
    return declipperize.(o, T)
end
# Broadcast equivalent
to_polygons(p::Vector{<:ClippedPolygon}; kwargs...) = [to_polygons.(p; kwargs...)...]

"""
    points(x::Polygon)

Return the array of `Point` objects defining the polygon.
"""
points(x::Polygon) = x.p

"""
    points{T}(x::Rectangle{T})

Return the array of `Point` objects defining the rectangle.
"""
points(x::Rectangle{T}) where {T} = points(convert(Polygon{T}, x))

"""
    points(x::ClippedPolygon)

Return the array of `Point` objects that define the keyhole polygon.
"""
points(x::ClippedPolygon) = vcat(points.(to_polygons(x))...)

"""
    points(x::Clipper.PolyNode)

Return the array of `Point` objects that make up the contour of the `PolyNode`
"""
points(x::Clipper.PolyNode) = x.contour

# Collect all contour point arrays from a PolyNode tree (no keyhole conversion)
function _all_contours(node::Clipper.PolyNode{S}) where {S}
    contours = Vector{S}[]
    _collect_contours!(contours, node)
    return contours
end

function _collect_contours!(contours, node::Clipper.PolyNode)
    c = contour(node)
    !isempty(c) && push!(contours, c)
    for child in children(node)
        _collect_contours!(contours, child)
    end
end

function DeviceLayout.transform(r::Rectangle, f::Transformation)
    preserves_angles(f) && return transform(r, ScaledIsometry(f))
    return f(convert(Polygon, r))
end

function DeviceLayout.transform(r::Rectangle, f::ScaledIsometry)
    rotd = uconvert(°, rotation(f))
    if isapprox_cardinal(rotd)
        return translate(
            magnify(
                rotate90(
                    xrefl(f) ? reflect_across_xaxis(r) : r,
                    Int(round(uconvert(Unitful.NoUnits, rotd / 90°)))
                ),
                mag(f)
            ),
            origin(f)
        )
    end
    return f(convert(Polygon, r)) # transformations may turn a rectangle into a polygon
end

DeviceLayout.transform(p::Polygon, f::Transformation) =
    xrefl(f) ? Polygon(reverse(f.(points(p)))) : Polygon(f.(points(p)))
DeviceLayout.translate(p::Polygon, dp::Point) = Polygon(points(p) .+ dp)
DeviceLayout.magnify(p::Polygon, mag) = Polygon(mag * points(p))

function DeviceLayout.transform(c::ClippedPolygon, f::Transformation)
    T = typeof(f.(c.tree.contour)).parameters[1]
    t = convert(Clipper.PolyNode{T}, c.tree)
    if t === c.tree
        # convert can return the original if the types match.
        # To avoid modifying c, perform a deep copy before mutation.
        t = deepcopy(t)
    end
    function apply!(x)
        x.contour .= f.(xrefl(f) ? reverse(x.contour) : x.contour)
        for y in x.children
            apply!(y)
        end
        return nothing
    end
    apply!(t)
    return ClippedPolygon(t)
end

DeviceLayout.lowerleft(x::Polygon) = lowerleft(x.p)
DeviceLayout.upperright(x::Polygon) = upperright(x.p)

# A circle's bounding box is center ± r with no discretization needed.
DeviceLayout.lowerleft(e::Ellipse) =
    iscircle(e) ? e.center - Point(e.radii[1], e.radii[1]) : lowerleft(to_polygons(e))
DeviceLayout.upperright(e::Ellipse) =
    iscircle(e) ? e.center + Point(e.radii[1], e.radii[1]) : upperright(to_polygons(e))
DeviceLayout.footprint(x::Polygon) = x

# ClippedPolygon footprint = outer contour if there's only one
function DeviceLayout.footprint(x::ClippedPolygon{T}) where {T}
    isempty(x.tree.children) && return Rectangle(zero(T), zero(T))
    if length(x.tree.children) == 1
        return Polygon(x.tree.children[1].contour)
    else
        return bounds(to_polygons(x))
    end
end

function convert(::Type{Polygon{T}}, s::Rectangle) where {T}
    ll = convert(Point{T}, s.ll)
    ur = convert(Point{T}, s.ur)
    lr = Point(T(getx(ur)), T(gety(ll)))
    ul = Point(T(getx(ll)), T(gety(ur)))
    return Polygon{T}(Point{T}[ll, lr, ur, ul])
end
convert(::Type{Polygon}, s::Rectangle{T}) where {T} = convert(Polygon{T}, s)
convert(::Type{AbstractPolygon{T}}, s::Rectangle) where {T} = convert(Rectangle{T}, s)
convert(::Type{Polygon{T}}, p::Polygon{T}) where {T} = p
function convert(::Type{Polygon{T}}, p::Polygon{S}) where {S, T}
    return Polygon{T}(convert(Array{Point{T}, 1}, p.p))
end
convert(::Type{AbstractPolygon{T}}, p::Polygon) where {T} = convert(Polygon{T}, p)
convert(::Type{GeometryEntity{T}}, p::Polygon) where {T} = convert(Polygon{T}, p)
convert(::Type{GeometryEntity{T}}, p::ClippedPolygon) where {T} =
    convert(ClippedPolygon{T}, p)
function convert(::Type{ClippedPolygon{T}}, p::ClippedPolygon{S}) where {T, S}
    return ClippedPolygon{T}(convert(Clipper.PolyNode{Point{T}}, p.tree))
end
convert(::Type{ClippedPolygon{T}}, p::ClippedPolygon{T}) where {T} = p

"""
    perimeter(poly::AbstractPolygon)

The (Euclidean) perimeter of an `AbstractPolygon`.
"""
function perimeter(p::AbstractPolygon)
    return sum(norm.(points(p) .- circshift(points(p), -1)))
end
"""
    perimeter(poly::ClippedPolygon)

The (Euclidean) perimeter of the outermost contours of a `ClippedPolygon`.
"""
function perimeter(p::ClippedPolygon{T}) where {T}
    isempty(p.tree.children) && return zero(T)
    return sum([sum(norm.(points(c) .- circshift(points(c), -1))) for c in p.tree.children])
end

"""
    perimeter(poly::Ellipse)

Approximate (Euclidean) perimeter of an `Ellipse` using Ramanujan's approximation formula
https://arxiv.org/pdf/math/0506384.pdf
"""
function perimeter(e::Ellipse)
    a = maximum(e.radii)
    b = minimum(e.radii)
    return π * ((a + b) + 3 * (a - b)^2 / (10 * (a + b) + sqrt(a^2 + 14 * a * b + b^2)))
end

# Can be negative. Cross products are taken relative to the first vertex for precision far
# from the origin.
function signed_area(p::Polygon{T}) where {T}
    a2 = zero(float(T))^2
    isempty(p.p) && return a2
    o = first(p.p)
    n = length(p.p)
    for i = 1:n
        u, v = p.p[i] - o, p.p[mod1(i + 1, n)] - o
        a2 += getx(u) * gety(v) - gety(u) * getx(v)
    end
    return a2 / 2
end

"""
    area(poly::Polygon)

Area of a non-self-intersecting polygon. Always positive.
"""
area(p::Polygon) = abs(signed_area(p))

"""
    circle_polygon(r, Δθ=10°)

Return a circular `Polygon` centered about the origin with radius `r` and angular step `Δθ`.
"""
circle_polygon(r, Δθ=10°) =
    Polygon([Point(r * cos(a), r * sin(a)) for a in ((0°):Δθ:(360° - Δθ))])
function circle(r, α=10°)
    @warn """
        `circle(r, α)` is deprecated. Use `Circle(r)` or `Circle(center, r)` to create an \
        exact circle that will be discretized at render time according to rendering keywords \
        `atol` and `rtol` (default absolute-only 1nm) or `Δθ` (if provided). To construct the \
        polygon directly, use `circle_polygon(r, α)`.
    """ maxlog = 1
    return circle_polygon(r, α)
end

"""
    struct Rounded{T <: Coordinate} <: GeometryEntityStyle
        abs_r::T = zero(T)
        rel_r::Float64 = 0.0
        min_side_len::T = r
        min_angle::Float64 = 1e-3
        p0::Vector{Point{T}} = []
        inverse_selection::Bool = false
    end

Rounded polygon style defined by either radius absolute radius `abs_r` or relative radius
`rel_r`. Only one of `abs_r` or `rel_r` can be non-zero at once.

A corner stays sharp where its fillet doesn't fit on its sides:

  - where the fillet would take more than the whole of one of its sides;
  - where the fillets at the two ends of a side would overlap: the corner whose fillet would
    take more of the side, or both corners if their fillets would take the same.

In deciding which corners stay sharp:

  - Fits are checked to within 1 nm (0.001 without units).
  - Sides given as curves other than circular arcs aren't checked.
  - For a corner between two straight sides, a side runs across vertices that aren't rounded
    because they're collinear within `min_angle`, repeated vertices included, and a fillet
    that runs past such a vertex replaces it. `min_side_len` is still compared with the
    distance to the adjacent vertex.
  - Fillets too long for one of their sides are left out first. The rest are judged as if
    every selected corner were rounded, so a corner can stay sharp because of a neighbor that
    itself stays sharp.
  - The result doesn't depend on the polygon's start vertex or orientation.

Only a fillet's own two sides are checked. A fillet that fits on them can still cross another
part of the polygon, as on a shape thinner than the radius.

Prefer to round last: apply `Rounded` after clipping operations (`union2d`, `difference2d`, etc.)
or `offset`, since these materialize the exact circular fillets specified by `Rounded` as large
numbers of vertices. Even the curve-preserving variants (`union2d_curved`, ...) do the same as an
intermediate step, so rounding last is still more efficient when possible. If you must round after
offsetting a curved entity, you may need to increase `min_angle` to avoid tiny fillets at the new
vertices (try `min_angle=π/8`).

Shapes with interior cuts (keyhole polygons) will be rounded incorrectly; instead, apply `Rounded`
to the equivalent `ClippedPolygon` or `CurvilinearRegion` directly without first converting it to a
keyhole polygon with `to_polygons`.

If `rel_r` is non-zero the radius of curvature at each vertex is calculated with
`rel_r * min(l₁, l₂)` where `l₁` and `l₂` denote the length of the two attached line segments.

Example usage:

```julia
r = Rectangle(10μm, 10μm)
rsty = Rounded(1μm)
# Create a rounded rectangle StyledEntity with different options for syntax
rounded_rect = rsty(r)
rounded_rect = styled(r, rsty)
rounded_rect = Rounded(r, 1μm)
# Turn the result into a plain Polygon
rounded_rect_discretized_poly = to_polygons(rounded_rect)
```

## Keyword arguments

  - `min_side_len`: The minimum side length that will get rounded (e.g. for 90-degree angles,
    it makes sense to have `min_side_len = 2 * rounding_radius`). This currently uses exact
    comparison, so it may result in very short straight edges or failure to round a corner
    due to floating point imprecision.
  - `min_angle`: If adjacent sides are collinear within the tolerance set by `min_angle`,
    rounding will not be performed.
  - `p0`: set of target points used to select vertices to attempt to round when
    applied to a polygon. Selected vertices where `min_side_len` and
    `min_angle` are satisfied will be rounded. If empty, all vertices will be selected.
    Otherwise, for each point in `p0`, the nearest point that satisfies
    `selection_tolerance` in the styled polygon will be selected. Note that for a
    `ClippedPolygon`, the same `p0` will be used for every contour; for different rounding
    styles on different contours, use `StyleDict`.
  - `inverse_selection`: If true, the selection from `p0` is inverted;
    that is, all corners will be rounded except those selected by `p0`.
  - `selection_tolerance`: Selections using `p0` will only be chosen if they are within
    `selection_tolerance` distance of `p0`. The current default of infinite reflects the
    legacy behaviour of always finding the closest point, and will be replaced with a small
    non-zero tolerance to capture floating point precision in future (approximately 1.0nm).
"""
Base.@kwdef struct Rounded{T <: Coordinate} <: GeometryEntityStyle
    abs_r::T = zero(T)
    rel_r::Float64 = 0.0
    min_side_len::T = abs_r
    min_angle::Float64 = 1e-3
    p0::Vector{Point{T}} = []
    inverse_selection::Bool = false
    selection_tolerance::T = T(Inf) # TODO: Set to floating point accurate in next major release
    function Rounded{T}(
        abs_r::Coordinate,
        rel_r,
        min_side_len,
        min_angle,
        p0,
        inverse_selection,
        selection_tolerance
    ) where {T}
        if !iszero(abs_r) && !iszero(rel_r)
            throw(ArgumentError("`abs_r` and `rel_r` cannot both be non-zero"))
        end
        if !isempty(p0) && !isfinite(selection_tolerance)
            @warn "Non-finite `selection_tolerance` is deprecated and will be replaced with `1.0nm`, after which `p0` will only select points within that distance. Pass `selection_tolerance=1.0nm` to `Rounded` to opt in to the future default now, or pass a tolerance covering the intended selections." maxlog =
                1
        end
        return new{T}(
            abs_r,
            rel_r,
            min_side_len,
            min_angle,
            p0,
            inverse_selection,
            selection_tolerance
        )
    end
end
Rounded(r::Coordinate; kwargs...) = Rounded{float(typeof(r))}(; abs_r=r, kwargs...)

# Constructor-like form listing only the settings that differ from the defaults
function Base.show(io::IO, s::Rounded{T}) where {T}
    typed = iszero(s.abs_r)
    if typed
        print(io, "Rounded{", DeviceLayout.coordinate_type_string(T), "}(")
    else
        print(io, "Rounded(", s.abs_r)
    end
    args = String[]
    iszero(s.rel_r) || push!(args, string("rel_r=", s.rel_r))
    s.min_side_len == s.abs_r || push!(args, string("min_side_len=", s.min_side_len))
    s.min_angle == 1e-3 || push!(args, string("min_angle=", s.min_angle))
    isempty(s.p0) || push!(
        args,
        string(length(s.p0), length(s.p0) == 1 ? " selected point" : " selected points")
    )
    s.inverse_selection && push!(args, "inverse_selection=true")
    default_tolerance = typeof(s.selection_tolerance)(Inf)
    isequal(s.selection_tolerance, default_tolerance) ||
        push!(args, string("selection_tolerance=", s.selection_tolerance))
    if isempty(args)
        return print(io, ")")
    end
    print(io, "; ", join(args, ", "))
    return print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", s::Rounded)
    show(io, s)
    print(io, "\n  absolute radius: ", s.abs_r)
    print(io, "\n  relative radius: ", s.rel_r)
    print(io, "\n  minimum side length: ", s.min_side_len)
    print(io, "\n  minimum angle: ", s.min_angle)
    print(io, "\n  selected points:")
    isempty(s.p0) ? print(io, " none") : _show_point_list(io, s.p0)
    print(io, "\n  inverse selection: ", s.inverse_selection)
    return print(io, "\n  selection tolerance: ", s.selection_tolerance)
end
p0(r::Rounded) = r.p0

function RelativeRounded(r::Float64; kwargs...)
    # Fall back to the preferred units so the promoted element type matches the
    # `ContextUnits` used by the coordinates rather than bare `Unitful` units.
    T =
        haskey(kwargs, :p0) ? eltype(eltype(kwargs[:p0])) :
        typeof(1.0DeviceLayout.UPREFERRED)
    S =
        haskey(kwargs, :min_side_len) ? eltype(eltype(kwargs[:min_side_len])) :
        typeof(1.0DeviceLayout.UPREFERRED)
    return Rounded{promote_type(T, S)}(; rel_r=r, kwargs...)
end

radius(s::Rounded) = iszero(s.abs_r) ? s.rel_r : s.abs_r

function transform(sty::Rounded{T}, f::Transformation) where {T}
    return Rounded{T}(
        abs_r=mag(f) * sty.abs_r,
        rel_r=sty.rel_r,
        min_side_len=mag(f) * sty.min_side_len,
        min_angle=sty.min_angle,
        p0=f.(sty.p0),
        inverse_selection=sty.inverse_selection,
        selection_tolerance=mag(f) * sty.selection_tolerance
    )
end

# Helper to compute corner_indices for a given AbstractPolygon
cornerindices(p, x) = cornerindices(points(p), x)
cornerindices(p::Point, x) = cornerindices([p], x)
cornerindices(p::Vector{<:Point}, p0::Point) = cornerindices(p, [p0])
function cornerindices(
    p::Vector{<:Point},
    p0::Vector{<:Point};
    tol=DeviceLayout.coordinatetype(p)(Inf)
)
    # Pick the closest to p0 satisfying tolerance.
    return filter!(x -> x > 0, map(p0) do px
        idx = findfirst(p_idx -> isapprox(px, p_idx), p)
        !isnothing(idx) && return idx
        d, idx = findmin(norm.(p .- px))
        return d < tol ? idx : -1
    end)
end

function cornerindices(p::Vector{<:Point}, r::Rounded)
    corner_indices =
        isempty(p0(r)) ? eachindex(p) : cornerindices(p, p0(r); tol=r.selection_tolerance)
    return r.inverse_selection ? setdiff(eachindex(p), corner_indices) : corner_indices
end

function to_polygons(
    ent::AbstractPolygon{S},
    sty::Rounded{T};
    atol=_round_atol(S, T),
    kwargs...
) where {S, T}
    return to_polygons(
        _round_poly(
            ent,
            radius(sty),
            min_side_len=sty.min_side_len,
            min_angle=sty.min_angle,
            corner_indices=cornerindices(ent, sty),
            atol=atol
        )
    )
end

function _round_atol(T, S)
    V = promote_type(T, S)
    r = oneunit(V)
    return r isa Unitful.Length ? 1.0Unitful.nm : 0.001
end

"""
    _round_poly(
        pol::AbstractPolygon{T},
        radius::S;
        atol           = _round_atol(T, (S <: Length) ? S : T),
        corner_indices = eachindex(points(pol)),
        min_angle      = 1e-3,
        relative::Bool = (T <: Length) && (S <: Real),
        min_side_len   = relative ? zero(T) : radius
    ) where {T, S <: Coordinate}

Return a `Polygon` created by rounding the corners of a polygon `p` with rounding `radius`.
Points corresponding to those not included in `corner_indices` will be present in the
returned polygon by construction. Used internally to produce a `Polygon` from an `AbstractPolygon`
styled with the [`Rounded`](@ref) style.

In the case of a ClippedPolygon, rounding is applied to all the component Polygons, with the
same `corner_indices` rounded on each contour if specified. Rounding may
cause clashes between "positive" and "negative" regions. If this occurs it is treated as a
user error and the rounding parameters should be adjusted.

Handles absolute and relative rounding; however, if `AbstractPolygon{T}` is not dimensional,
namely `T <: Real`, then the `relative` keyword argument must be used, and incurs a
performance penalty. For `T<:Length`, the `relative` keyword should not be set, as relative
vs absolute is inferred from the type of `radius`.

## Keyword arguments

  - `atol`: tolerance is approximately the maximum distance from any segment to the actual
    circle. Defaults to 1.0nm (or 0.001 when not using units).
  - `corner_indices`: indices of vertices in `p` to consider for rounding (default all)
  - `min_angle`: if adjacent sides are collinear within the tolerance set by `min_angle`,
    rounding will not be performed.
  - `relative`: whether or not the radius parameter is a relative or absolute length scale.
    Only necessary in the case where `T<:Real`, otherwise can be deduced from the types.
    Note: setting this in the case of `T<:Length` will result in performance degradation due
    to type instability.
  - `min_side_len`: the minimum side length that will get rounded (e.g. for 90-degree angles,
    it makes sense to have `min_side_len = 2 * rounding_radius`).

Applying the [`DeviceLayout.ToTolerance`](@ref) style on top of `Rounded` allows you to control the
tolerance of the polygon discretization when rendering to a `Cell`, overriding the global `atol`
option (default `1nm`).
"""
function _round_poly(
    pol::AbstractPolygon{T},
    radius::S;
    atol           = _round_atol(T, (S <: Length) ? S : T),
    corner_indices = eachindex(points(pol)),
    min_angle      = 1e-3,
    relative::Bool = (T <: Length) && (S <: Real),
    min_side_len   = relative ? zero(T) : radius
) where {T, S <: Coordinate}
    iszero(radius) && return pol
    # If radius is dimensional, non-relative rounding.
    V = float(T)
    # Tie break for Real, Real introduces a type instability for non-dimensional.
    relative = ((T <: Length) && (S <: Real)) || (relative && T <: Real && S <: Real)

    poly = points(pol)
    len = length(poly)
    # Vertices left unrounded because they're collinear with their nearest distinct
    # neighbors. `_rounded_corner_geometry` would find no fillet at them either.
    through = map(eachindex(poly)) do i
        neighbors = distinct_neighbors(poly, i)
        isnothing(neighbors) && return false
        h, j = neighbors
        return collinear_corner(poly[h], poly[i], poly[j], min_angle)
    end
    geoms = map(eachindex(poly)) do i
        (through[i] || !(i in corner_indices)) && return nothing
        p0 = poly[mod1(i - 1, len)] # handles the cyclic boundary condition
        p1 = poly[i]
        p2 = poly[mod1(i + 1, len)]
        radius_dim = relative ? radius * min(norm(p0 - p1), norm(p1 - p2)) : radius
        return _rounded_corner_geometry(
            p0,
            p1,
            p2,
            radius_dim;
            atol=atol,
            min_side_len=min_side_len,
            min_angle=min_angle
        )
    end
    # A fillet takes the same length of both its sides
    taken = map(i -> isnothing(geoms[i]) ? zero(V) : norm(poly[i] - geoms[i].start), 1:len)
    side_len = map(i -> norm(poly[mod1(i + 1, len)] - poly[i]), 1:len)
    # The fit tolerance is the default rounding tolerance, not the discretization `atol`, as
    # in `round_to_curvilinearpolygon`
    (; sharp, dropped) = sharp_corners(taken, taken, side_len, through, _round_atol(T, T))
    new_polygon = Point{V}[]
    for i in eachindex(poly)
        dropped[i] && continue
        geom = geoms[i]
        if isnothing(geom) || sharp[i]
            push!(new_polygon, poly[i])
        else
            # Includes endpoints -- may duplicate points
            append!(
                new_polygon,
                DeviceLayout.circular_arc(
                    geom.arc_angles,
                    geom.radius,
                    atol,
                    center=geom.center
                )
            )
        end
    end
    return Polygon(new_polygon)
end

# Which corners of a polygon stay sharp because their fillets don't fit, for `_round_poly` and
# `Curvilinear.round_to_curvilinearpolygon`, so that a plain polygon keeps the same fillets in
# both. `taken_in[i]` and `taken_out[i]` are the lengths the fillet at vertex `i` takes of the
# sides before and after it (zero for no fillet); `side_len[i]` is the length of the side from
# vertex `i` to the next. A fillet can overrun a vertex marked in `through` (collinear, so not
# rounded) and still lie on the polygon, so sides run across those vertices. No decision
# depends on the order the sides are visited, so the result doesn't depend on the start vertex
# or the direction of the list. A tie leaves both corners sharp: keeping either one wouldn't
# survive a reflection.
#
# Returns `sharp`, the corners that stay sharp, and `dropped`, the `through` vertices that a
# fillet still placed runs past. Those are left out, or the outline would double back over
# them.
function sharp_corners(
    taken_in::AbstractVector{T},
    taken_out::AbstractVector{T},
    side_len::AbstractVector{T},
    through::AbstractVector{Bool},
    atol::Coordinate
) where {T}
    len = length(side_len)
    sharp = falses(len)
    dropped = falses(len)
    corners = findall(!, through)
    n = length(corners)
    n == 0 && return (; sharp, dropped)
    # Number of sides, and their length, in the run from `corners[k]` to the next corner
    run_sides = map(k -> mod(corners[mod1(k + 1, n)] - corners[k] - 1, len) + 1, 1:n)
    run_len = map(1:n) do k
        return sum(m -> side_len[mod1(corners[k] + m, len)], 0:(run_sides[k] - 1))
    end
    # A fillet longer than one of its sides overruns it whatever its neighbors do
    too_long = map(1:n) do k
        i = corners[k]
        return taken_in[i] > run_len[mod1(k - 1, n)] + atol ||
               taken_out[i] > run_len[k] + atol
    end
    overlapping = falses(n)
    for k = 1:n
        l = mod1(k + 1, n)
        (too_long[k] || too_long[l]) && continue
        a, b = taken_out[corners[k]], taken_in[corners[l]]
        a + b > run_len[k] + atol || continue
        overlapping[k] |= a > b - atol
        overlapping[l] |= b > a - atol
    end
    sharp[corners] .= too_long .| overlapping
    for k = 1:n
        i, l = corners[k], corners[mod1(k + 1, n)]
        dist = zero(T) # from corner `i` along the run
        for m = 1:(run_sides[k] - 1)
            dist += side_len[mod1(i + m - 1, len)]
            dropped[mod1(i + m, len)] =
                (!sharp[i] && dist < taken_out[i]) ||
                (!sharp[l] && run_len[k] - dist < taken_in[l])
        end
    end
    return (; sharp, dropped)
end

# The nearest vertices before and after vertex `i` of `poly` that aren't repeats of it, or
# `nothing` if every vertex is
function distinct_neighbors(poly::AbstractVector{<:Point}, i::Integer)
    len = length(poly)
    h = mod1(i - 1, len)
    while poly[h] == poly[i]
        h == i && return nothing
        h = mod1(h - 1, len)
    end
    j = mod1(i + 1, len)
    while poly[j] == poly[i]
        j = mod1(j + 1, len)
    end
    return h, j
end

# Whether `Rounded` leaves the corner at `p1` unrounded because its sides are collinear within
# `min_angle`
function collinear_corner(p0::Point, p1::Point, p2::Point, min_angle)
    v1 = (p1 - p0) / norm(p1 - p0)
    v2 = (p2 - p1) / norm(p2 - p1)
    return isapprox(
        rem2pi(atan(v1.y, v1.x) - atan(v2.y, v2.x), RoundNearest),
        0,
        atol=min_angle
    )
end

# Perform rounding by creating Polygons of each contour, dispatching
# then reingesting the points.
function round_node!(n::Clipper.PolyNode, radius::S; kwargs...) where {S <: Coordinate}
    n.contour = points(_round_poly(Polygon(contour(n)), radius; kwargs...))
    round_node!.(n.children, Ref(radius); kwargs...)
    return nothing
end

function _round_poly(
    pol::ClippedPolygon{T},
    radius::S;
    kwargs...
) where {T, S <: Coordinate}
    V = float(T)
    new_pol = T == V ? deepcopy(pol) : convert(ClippedPolygon{V}, pol)
    round_node!.(new_pol.tree.children, Ref(radius); kwargs...)
    return new_pol
end

function _rounded_corner_geometry(
    p0::Point{T},
    p1::Point{T},
    p2::Point{T},
    radius::S;
    atol=_round_atol(T, S),
    min_side_len=radius,
    min_angle=1e-3
) where {T, S <: Coordinate}
    V = float(T)
    rad = convert(V, radius)

    # A repeated vertex has no direction to round
    (iszero(norm(p1 - p0)) || iszero(norm(p2 - p1))) && return nothing
    v1 = (p1 - p0) / norm(p1 - p0)
    v2 = (p2 - p1) / norm(p2 - p1)
    α1 = atan(v1.y, v1.x)
    α2 = atan(v2.y, v2.x)

    l1 = min_side_len - norm(p1 - p0)
    l2 = min_side_len - norm(p2 - p1)
    if (l1 > zero(l1) && !isapprox(l1, zero(l1), atol=atol)) ||
       (l2 > zero(l2) && !isapprox(l2, zero(l2), atol=atol))
        return nothing
    elseif collinear_corner(p0, p1, p2, min_angle)
        return nothing
    end

    dir = orientation(p0, p1, p2)
    k =
        inv([v1.x -v2.x; v1.y -v2.y]) *
        [p2.x - p0.x + dir * rad * (v1.y - v2.y), p2.y - p0.y + dir * rad * (v2.x - v1.x)]
    p0_seg = p0 + k[1] * v1
    pcircle = p0_seg + dir * rad * [-v1.y, v1.x]

    dα = α2 - α1
    if sign(dα) != dir
        dα = dα + dir * 2π
    end

    return (;
        radius=rad,
        start=p0_seg,
        center=pcircle,
        α0=α1,
        dα=dα,
        arc_angles=[α1 - dir * π / 2, α2 - dir * π / 2]
    )
end

"""
    rounded_corner(p0::Point{T}, p1::Point{T}, p2::Point{T}, radius::S;
        atol, min_side_len, min_angle)

A vector of points in a circular arc rounding the corner defined by `p0, p1, p2` with `radius`.

## Keyword arguments

  - `atol`: tolerance is approximately the maximum distance from any segment to the actual
    circle. Defaults to 1.0nm (or 0.001 when not using units).
  - `min_side_len`: the minimum side length that will get rounded (e.g. for 90-degree angles,
    it makes sense to have `min_side_len = 2 * rounding_radius`).
  - `min_angle`: if adjacent sides are collinear within the tolerance set by `min_angle`,
    rounding will not be performed.
"""
function rounded_corner(
    p0::Point{T},
    p1::Point{T},
    p2::Point{T},
    radius::S;
    atol=_round_atol(T, S),
    min_side_len=radius,
    min_angle=1e-3
) where {T, S <: Coordinate}
    geom = _rounded_corner_geometry(
        p0,
        p1,
        p2,
        radius;
        atol=atol,
        min_side_len=min_side_len,
        min_angle=min_angle
    )
    isnothing(geom) && return [p1]
    return DeviceLayout.circular_arc(geom.arc_angles, geom.radius, atol, center=geom.center)
end

"""
    sweep_poly(poly::Polygon, displacement::Point)

Return a `Polygon` corresponding to the boundary formed by `poly` swept by `displacement`.

This is the result you would get by painting with a brush shaped like `poly` and moving it
along a line by `displacement`.
"""
function sweep_poly(poly::Polygon{T}, displacement::Point) where {T}
    segments = [[poly.p[i], poly.p[mod1(i + 1, length(poly.p))]] for i in eachindex(poly.p)]
    swept_segments = [
        Polygon{T}([
            first(seg),
            last(seg),
            last(seg) + displacement,
            first(seg) + displacement
        ]) for seg in segments
    ]
    for sw in swept_segments
        orientation(sw) != orientation(poly) && reverse!(sw.p)
    end
    return union2d(swept_segments, poly)
end
function sweep_poly(p::ClippedPolygon, displacement::Point)
    return union2d(p, sweep_poly.(to_polygons(p), Ref(displacement)))
end

function halo(
    polys::AbstractArray{S},
    outer_delta,
    inner_delta=nothing
) where {T, S <: AbstractPolygon{T}}
    isnothing(inner_delta) && return offset(polys, convert(T, outer_delta))
    return difference2d(
        offset(polys, convert(T, outer_delta)),
        offset(polys, convert(T, inner_delta))
    )
end

function halo(polys::AbstractPolygon{T}, outer_delta, inner_delta=nothing) where {T}
    isnothing(inner_delta) && return offset(polys, convert(T, outer_delta))
    return difference2d(
        offset(polys, convert(T, outer_delta)),
        offset(polys, convert(T, inner_delta))
    )
end

# Polygon promotion.
for X in (:Real, :Length)
    @eval promote_rule(::Type{Polygon{S}}, ::Type{Polygon{T}}) where {S <: $X, T <: $X} =
        Polygon{promote_type(S, T)}
    @eval promote_rule(::Type{Rectangle{S}}, ::Type{Polygon{T}}) where {S <: $X, T <: $X} =
        Polygon{promote_type(S, T)}
    @eval promote_rule(
        ::Type{Rectangle{S}},
        ::Type{Rectangle{T}}
    ) where {S <: $X, T <: $X} = Rectangle{promote_type(S, T)}
end

### 1D entities, mainly for ClippedPolygon cutting
abstract type D1{T} <: GeometryEntity{T} end
Δy(d1::D1) = d1.p1.y - d1.p0.y
Δx(d1::D1) = d1.p1.x - d1.p0.x

ab(p0, p1) = Point(gety(p1) - gety(p0), getx(p0) - getx(p1))

to_polygons(::D1{T}; kwargs...) where {T} = Polygon{T}[]

"""
    LineSegment{T} <: D1{T}

Represents a line segment. By construction, `p0.x <= p1.x`.
"""
struct LineSegment{T} <: D1{T}
    p0::Point{T}
    p1::Point{T}
    function LineSegment(p0::Point{T}, p1::Point{T}) where {T}
        if p1.x < p0.x
            return new{T}(p1, p0)
        else
            return new{T}(p0, p1)
        end
    end
end
LineSegment(p0::Point{S}, p1::Point{T}) where {S, T} = LineSegment(promote(p0, p1)...)
transform(l::LineSegment, f::Transformation) = LineSegment(f(l.p0), f(l.p1))
convert(::Type{GeometryEntity{T}}, l::LineSegment) where {T} =
    LineSegment(convert(Point{T}, l.p0), convert(Point{T}, l.p1))

lowerleft(l::LineSegment) = Point(l.p0.x, min(l.p0.y, l.p1.y))
upperright(l::LineSegment) = Point(l.p1.x, max(l.p0.y, l.p1.y))

struct LineSegmentView{T} <: AbstractVector{T}
    v::Vector{Point{T}}
end
Base.size(v::LineSegmentView) = size(v.v)
Base.length(v::LineSegmentView) = length(v.v)
Base.firstindex(v::LineSegmentView) = firstindex(v.v)
Base.lastindex(v::LineSegmentView) = lastindex(v.v)
function Base.getindex(v::LineSegmentView, i)
    @boundscheck checkbounds(v.v, i)
    return LineSegment(v.v[i], v.v[ifelse(i == length(v), 1, i + 1)])
end

"""
    Ray{T} <: D1{T}

Represents a ray. The ray starts at `p0` and goes toward `p1`.
"""
struct Ray{T} <: D1{T}
    p0::Point{T}
    p1::Point{T}
end
Ray(p0::Point{S}, p1::Point{T}) where {S, T} = Ray(promote(p0, p1)...)
transform(r::Ray, f::Transformation) = Ray(f(r.p0), f(r.p1))
convert(::Type{GeometryEntity{T}}, r::Ray) where {T} =
    Ray(convert(Point{T}, r.p0), convert(Point{T}, r.p1))

struct Line{T} <: D1{T}
    p0::Point{T}
    p1::Point{T}
end
Line(p0::Point{S}, p1::Point{T}) where {S, T} = Line(promote(p0, p1)...)
Line(seg::LineSegment) = Line(seg.p0, seg.p1)
transform(l::Line, f::Transformation) = Line(f(l.p0), f(l.p1))
convert(::Type{GeometryEntity{T}}, l::Line) where {T} = convert(Line{T}, l)

Base.promote_rule(::Type{Line{S}}, ::Type{Line{T}}) where {S, T} = Line{promote_type(S, T)}
Base.convert(::Type{Line{S}}, L::Line) where {S} = Line{S}(L.p0, L.p1)

"""
    segmentize(vertices, closed=true)

Make an array of `LineSegment` out of an array of points. If `closed`, a segment should go
between the first and last point, otherwise nah.
"""
function segmentize(vertices, closed=true)
    l = length(vertices)
    if closed
        return [LineSegment(vertices[i], vertices[i == l ? 1 : i + 1]) for i = 1:l]
    else
        return [LineSegment(vertices[i], vertices[i + 1]) for i = 1:(l - 1)]
    end
end

"""
    orientation(p1::Point, p2::Point, p3::Point)

Return 1 if the path `p1`--`p2`--`p3` is going counter-clockwise (increasing angle),
-1 if the path is going clockwise (decreasing angle), 0 if `p1`, `p2`, `p3` are colinear.
"""
function orientation(p1::Point, p2::Point, p3::Point)
    return sign((p3.y - p2.y) * (p2.x - p1.x) - (p2.y - p1.y) * (p3.x - p2.x))
end
# Exact for integer coordinates: in their own type, the products overflow `Int64` for the
# femtometer-grid coordinates from `clipperize` once points are a few microns apart.
function orientation(p1::Point{T}, p2::Point{T}, p3::Point{T}) where {T <: Integer}
    x1, y1, x2, y2, x3, y3 = widen.((p1.x, p1.y, p2.x, p2.y, p3.x, p3.y))
    return T(sign((y3 - y2) * (x2 - x1) - (y2 - y1) * (x3 - x2)))
end

isparallel(A::D1, B::D1) = Δy(A) * Δx(B) == Δy(B) * Δx(A)
isdegenerate(A::D1, B::D1) =
    orientation(A.p0, A.p1, B.p0) == orientation(A.p0, A.p1, B.p1) == 0
iscolinear(A::D1, B::Point) = orientation(A.p0, A.p1, B) == orientation(B, A.p1, A.p0) == 0
iscolinear(A::Point, B::D1) = iscolinear(B, A)

"""
    intersects(A::LineSegment, B::LineSegment)

Return two `Bool`s:

 1. Does `A` intersect `B`?
 2. Did an intersection happen at a single point? (`false` if no intersection)
"""
function intersects(A::LineSegment, B::LineSegment)
    sb0 = orientation(A.p0, A.p1, B.p0)
    sb1 = orientation(A.p0, A.p1, B.p1)
    sb = sb0 == sb1

    sa0 = orientation(B.p0, B.p1, A.p0)
    sa1 = orientation(B.p0, B.p1, A.p1)
    sa = sa0 == sa1

    if sa == false && sb == false
        return true, true
    else
        # Test for special case of colinearity
        if sb0 == sb1 == sa0 == sa1 == 0
            y0, y1 = minmax(A.p0.y, A.p1.y)
            xinter = intersect(A.p0.x .. A.p1.x, B.p0.x .. B.p1.x)
            yinter = intersect(A.p0.y .. A.p1.y, B.p0.y .. B.p1.y)
            if !isempty(xinter) && !isempty(yinter)
                if reduce(==, endpoints(xinter)) && reduce(==, endpoints(yinter))
                    return true, true
                else
                    return true, false
                end
            else
                return false, false
            end
        else
            return false, false
        end
    end
end

"""
    intersects_at_endpoint(A::LineSegment, B::LineSegment)

Return three `Bool`s:

 1. Does `A` intersect `B`?
 2. Did an intersection happen at a single point? (`false` if no intersection)
 3. Did an endpoint of `A` intersect an endpoint of `B`?
"""
function intersects_at_endpoint(A::LineSegment, B::LineSegment)
    A_intersects_B, atapoint = intersects(A, B)
    if A_intersects_B
        if atapoint
            if (A.p1 == B.p0) || (A.p1 == B.p1) || (A.p0 == B.p0) || (A.p0 == B.p1)
                return A_intersects_B, atapoint, true
            else
                return A_intersects_B, atapoint, false
            end
        else
            return A_intersects_B, atapoint, false
        end
    else
        return A_intersects_B, atapoint, false
    end
end

"""
    intersects(p::Point, A::Ray)

Does `p` intersect `A`?
"""
function intersects(p::Point, A::Ray)
    correctdir = sign(dot(A.p1 - A.p0, p - A.p0)) >= 0
    return iscolinear(p, A) && correctdir
end

"""
    in_bounds(p::Point, A::Ray)

Is `p` in the halfspace defined by `A`?
"""
function in_bounds(p::Point, A::Ray)
    return sign(dot(A.p1 - A.p0, p - A.p0)) >= 0
end

"""
    intersects(p::Point, A::LineSegment)

Does `p` intersect `A`?
"""
function intersects(p::Point, A::LineSegment)
    if iscolinear(p, A)
        y0, y1 = minmax(A.p0.y, A.p1.y)
        xinter = intersect(A.p0.x .. A.p1.x, p.x .. p.x)
        yinter = intersect(y0 .. y1, p.y .. p.y)
        if !isempty(xinter) && !isempty(yinter)
            return true
        else
            return false
        end
    else
        return false
    end
end

"""
    in_bounds(p::Point, A::LineSegment)

Is `p` in the rectangle defined by the endpoints of `A`?
"""
function in_bounds(p::Point, A::LineSegment)
    y0, y1 = minmax(A.p0.y, A.p1.y)
    xinter = intersect(A.p0.x .. A.p1.x, p.x .. p.x)
    yinter = intersect(y0 .. y1, p.y .. p.y)
    return !isempty(xinter) && !isempty(yinter)
end

function intersection(A::Ray{T}, B::LineSegment{T}) where {T}
    fT = float(T)
    if isparallel(A, B)
        if isdegenerate(A, B)
            # correct direction?
            dist0 = dot(A.p1 - A.p0, B.p0 - A.p0)
            dist1 = dot(A.p1 - A.p0, B.p1 - A.p0)
            if sign(dist0) >= 0
                if sign(dist1) >= 0
                    # Both in correct direction
                    return true, Point{fT}(min(dist0, dist1) == dist0 ? B.p0 : B.p1)
                else
                    return true, Point{fT}(B.p0)
                end
            else
                if sign(dist1) >= 0
                    return true, Point{fT}(B.p1)
                else
                    # Neither in correct direction
                    return false, zero(Point{fT})
                end
            end
        else
            # no intersection
            return false, zero(Point{fT})
        end
    else
        tf, w = intersection(Line(A.p0, A.p1), Line(B.p0, B.p1), false)
        if tf && in_bounds(w, A) && in_bounds(w, B)
            return true, w
        else
            return false, zero(Point{fT})
        end
    end
end

function intersection(A::Line{T}, B::Line{T}, checkparallel=true) where {T}
    if checkparallel
        # parallel checking goes here!
    else
        u = A.p1 - A.p0
        v = B.p1 - B.p0
        w = A.p0 - B.p0
        if T <: Integer
            # Exact integer dot products, then one division. Normalizing `vp` in floating
            # point (as below) rounds the parameter, so a hit exactly at a segment endpoint
            # can fail the exact `in_bounds` check in `intersection(::Ray, ::LineSegment)`.
            # An integer quotient is computed exactly, at any coordinate scale.
            vx, vy = -Int128(v.y), Int128(v.x)
            num = -(vx * w.x + vy * w.y)
            den = vx * u.x + vy * u.y
            i = if iszero(den) || !iszero(rem(num, den))
                float(num) / float(den)
            else
                float(div(num, den))
            end
            return true, A.p0 + i * u
        end
        vp = Point{float(T)}(-v.y, v.x)     # need float or hit overflow

        vp = vp / max(abs(vp.x), abs(vp.y))   # scale this, since its magnitude cancels out
        # dot products will be smaller than maxintfloat(Float64) (assuming |w| and |u| are)
        i = dot(-vp, w) / dot(vp, u)
        return true, A.p0 + i * u
    end
end

### Additional utilities
"""
    unfold(v::Vector{Point{T}}, direction; through_pt=nothing) where {T}
    unfold(v::Vector{Point{T}}, p0, p1) where {T}

Return a vector of twice the length of `v`, where the first half is `v` and the second half
is `v` in reverse order and reflected about an axis.

This can be used to construct polygons that have a mirror symmetry. The symmetry axis
can be defined in either of two ways: as a line with a given `direction` passing through
point `through_pt` (defaults to origin), or by two points `p0`, `p1`. `direction` can
be passed either as an angle or as a `Point` representing a vector.

As a trivial example, to draw a centered square:

```julia
uy = Point(0μm, 1μm) # could also be passed as 90°
pts = [Point(-1μm, -1μm), Point(-1μm, 1μm)]
square = Polygon(unfold(pts, uy))
```
"""
function unfold(v::Vector{Point{T}}, direction; through_pt=nothing) where {T}
    N = length(v)
    _reflect = Reflection(direction; through_pt=through_pt)
    v_ref = [_reflect(v[N - i + 1]) for i in eachindex(v)]
    return vcat(v, v_ref)
end
function unfold(v::Vector{Point{T}}, p0, p1) where {T}
    return unfold(v, p1 - p0; through_pt=p0)
end

"""
    orientation(p::Polygon)

Return 1 if the points in the polygon contour are going counter-clockwise, -1 if clockwise.
Clipper considers clockwise-oriented polygons to be holes for some polygon fill types.
"""
function orientation(p::Polygon)
    return Clipper.is_positive(clipperize.(p.p)) ? 1 : -1
end

"""
    ishole(p::Polygon)

Return `true` if Clipper would consider this polygon to be a hole, for applicable
polygon fill rules.
"""
ishole(p::Polygon) = orientation(p) == -1

"""
    gridpoints_in_polygon(poly::AbstractArray{<:AbstractPolygon},
        dx::Coordinate, dy::Coordinate; b=nothing)

Return a `BitArray` for the gridpoints in `b` with `true` for gridpoints in `poly`.

Only grid points in the bounding box `b` will be considered; if `b` is `nothing`, then
bounds(poly) is used. `dx` and `dy` are the distances between adjacent points on the
rectangular grid. The grid points represented by the `BitArray` start from the lower left
point `p0 = (m*dx, n*dy)` with `m` and `n` integers and `p0` lying in `b`.

All polygons should have the same orientation (clockwise or counterclockwise).
A mix (for example to represent "holes") may not give the desired behavior on
polygon or hole edges.
"""
function gridpoints_in_polygon(
    poly::AbstractArray{<:AbstractPolygon},
    dx::Coordinate,
    dy::Coordinate;
    b=nothing
)
    isnothing(b) && (b = bounds(poly))
    # Prepare grid
    grid_x = (Int(ceil(b.ll.x / dx)):Int(floor(b.ur.x / dx))) * dx
    grid_y = (Int(ceil(b.ll.y / dy)):Int(floor(b.ur.y / dy))) * dy

    return gridpoints_in_polygon(poly, grid_x, grid_y)
end

"""
    gridpoints_in_polygon(poly::AbstractArray{<:AbstractPolygon},
        grid_x::AbstractArray, grid_y::AbstractArray)

Return a `BitArray` with `true` for points lying in some polygon in `poly`.

The `BitArray` values correspond to points `(x, y)` with `x ∈ grid_x`, `y ∈ grid_y`,
starting from the lower left.

All polygons should have the same orientation (clockwise or counterclockwise).
A mix (for example to represent "holes") may not give the desired behavior on
polygon or hole edges.

For large inputs, the result is computed on several threads when Julia has more than one.
The result doesn't depend on the number of threads.
"""
function gridpoints_in_polygon(
    poly::AbstractArray{<:AbstractPolygon{T}},
    grid_x::AbstractArray,
    grid_y::AbstractArray
) where {T}
    return _gridpoints_in_polygon(poly, grid_x, grid_y, nothing)
end

# Grid points in one block's buffers, or one row if a row has more. Blocks bound the
# working memory.
const _GRIDPOINT_BLOCK_SIZE = 2^18
# Blocks per task, so that a task that finishes early takes another block, and buffers
# are smaller than the grid
const _GRIDPOINT_BLOCKS_PER_TASK = 4
# Least work per task, in grid points (see `_gridpoint_tasks`), worth spawning a task for
const _GRIDPOINT_TASK_WORK = 2^16

# A polygon edge, with the rows of the sorted grid that it counts for
struct _GridEdge{T}
    rows::UnitRange{Int}
    p0::Point{T}
    p1::Point{T}
end

# `ntasks === nothing` chooses the number of tasks from the work and `Threads.nthreads()`.
# Tests pass a number to run several tasks on one thread.
function _gridpoints_in_polygon(
    poly::AbstractArray{<:AbstractPolygon{T}},
    grid_x::AbstractArray,
    grid_y::AbstractArray,
    ntasks::Union{Int, Nothing}
) where {T}
    # Before converting: an empty grid's converted element type comes from inference
    (isempty(poly) || isempty(grid_x) || isempty(grid_y)) &&
        return falses(length(grid_x), length(grid_y))

    fT = float(T)
    grid_x = convert.(fT, sort(grid_x))
    grid_y = convert.(fT, sort(grid_y))
    issorted(grid_y) && return _gridpoints_in_sorted_grid(poly, grid_x, grid_y, ntasks)
    # Mixed units that compare equal can be out of order after conversion
    perm = sortperm(grid_y)
    in_poly = falses(length(grid_x), length(grid_y))
    in_poly[:, perm] = _gridpoints_in_sorted_grid(poly, grid_x, grid_y[perm], ntasks)
    return in_poly
end

# `grid_x` and `grid_y` are nonempty and converted to `float(T)`, and `grid_y` is sorted.
# `grid_x` was sorted before conversion; the result's rows are in its order.
function _gridpoints_in_sorted_grid(
    poly::AbstractArray{<:AbstractPolygon{T}},
    grid_x::AbstractVector{fT},
    grid_y::AbstractVector{fT},
    ntasks::Union{Int, Nothing}
) where {T, fT}
    in_poly = falses(length(grid_x), length(grid_y))
    nx, ny = length(grid_x), length(grid_y)

    # Pre-strip units once for horizontal edge lookups (avoids per-edge allocation)
    grid_x_stripped = ustrip.(grid_x)

    edges = _GridEdge{T}[]
    for p in poly
        # An empty `ClippedPolygon` has untyped `points`
        pts = points(p)
        isempty(pts) || _push_grid_edges!(edges, pts, grid_y)
    end

    isnothing(ntasks) && (ntasks = _gridpoint_tasks(edges, nx, ny))
    rows_per_block = clamp(
        min(cld(ny, _GRIDPOINT_BLOCKS_PER_TASK * ntasks), _GRIDPOINT_BLOCK_SIZE ÷ (nx + 1)),
        1,
        ny
    )
    nblocks = cld(ny, rows_per_block)
    block_offsets, block_edges = _edges_by_block(edges, rows_per_block, nblocks)

    next_block = Threads.Atomic{Int}(1)
    copy_lock = ReentrantLock()
    function fill_blocks!()
        # Difference arrays for winding number accumulation (extra element as sentinel)
        delta = Matrix{Int32}(undef, nx + 1, rows_per_block)
        inside = Matrix{Bool}(undef, nx, rows_per_block)
        while (b = Threads.atomic_add!(next_block, 1)) <= nblocks
            rows = ((b - 1) * rows_per_block + 1):min(b * rows_per_block, ny)
            _fill_gridpoint_rows!(
                inside,
                delta,
                edges,
                view(block_edges, (block_offsets[b] + 1):block_offsets[b + 1]),
                grid_x,
                grid_x_stripped,
                grid_y,
                rows
            )
            # Neighboring blocks can share a 64-bit word of `in_poly`'s bits
            lock(copy_lock) do
                return copyto!(
                    in_poly,
                    (first(rows) - 1) * nx + 1,
                    inside,
                    1,
                    length(rows) * nx
                )
            end
        end
    end
    ntasks = min(nblocks, ntasks)
    if ntasks == 1
        fill_blocks!()
    else
        foreach(wait, [Threads.@spawn(fill_blocks!()) for _ = 1:ntasks])
    end
    return in_poly
end

# Append the edges of the nonempty polygon `pts` that count for some row of sorted `grid_y`,
# with those rows: the rows on it if it is horizontal, otherwise those with
# `y_lo < y <= y_hi`, so that this counts as one edge to the right:
# .     |_
#         |
# Rows are compared as IEEE floats of the grid's type, so `-0.0 == 0.0`.
function _push_grid_edges!(
    edges::Vector{_GridEdge{T}},
    pts::AbstractVector{Point{T}},
    grid_y::AbstractVector{fT}
) where {T, fT}
    n = length(pts)
    # The number of rows at or below each vertex is walked from the previous vertex's, so
    # an edge costs the rows it crosses plus O(1)
    first_count = _count_not_above(grid_y, convert(fT, first(pts).y))
    count0 = first_count
    for i = 1:n
        p0, p1 = pts[i], pts[i % n + 1]
        count1 =
            i == n ? first_count : _walk_count_not_above(grid_y, convert(fT, p1.y), count0)
        if p0.y == p1.y
            y = convert(fT, p0.y)
            first_row = count0 + 1
            while first_row > 1 && grid_y[first_row - 1] == y
                first_row -= 1
            end
            first_row <= count0 && push!(edges, _GridEdge(first_row:count0, p0, p1))
        elseif count0 != count1
            push!(edges, _GridEdge((min(count0, count1) + 1):max(count0, count1), p0, p1))
        end
        count0 = count1
    end
    return edges
end

# Number of elements of sorted `v` not greater than `x`
function _count_not_above(v::AbstractVector, x)
    lo, hi = 0, length(v) + 1
    while hi - lo > 1
        m = (lo + hi) >>> 1
        v[m] <= x ? (lo = m) : (hi = m)
    end
    return lo
end

# `_count_not_above(v, x)`, walking from `k`, the value for a nearby `x`
function _walk_count_not_above(v::AbstractVector, x, k::Int)
    while k < length(v) && v[k + 1] <= x
        k += 1
    end
    while k > 0 && x < v[k]
        k -= 1
    end
    return k
end

# Number of tasks for filling the grid, from an estimate of the work in grid points of the
# per-row prefix sum. An edge crossing a row costs about 100 of those.
function _gridpoint_tasks(edges::Vector{<:_GridEdge}, nx::Int, ny::Int)
    Threads.nthreads() == 1 && return 1
    work = nx * ny + 100 * sum(edge -> length(edge.rows), edges; init=0)
    return clamp(work ÷ _GRIDPOINT_TASK_WORK, 1, Threads.nthreads())
end

# Indices of the edges with rows in each block, in compressed sparse form: block `b` has
# `block_edges[(block_offsets[b] + 1):block_offsets[b + 1]]`. That is one index per edge
# and block, at most one per row the edge counts for.
function _edges_by_block(edges::Vector{<:_GridEdge}, rows_per_block::Int, nblocks::Int)
    block_of(row) = (row - 1) ÷ rows_per_block + 1
    blocks(edge) = block_of(first(edge.rows)):block_of(last(edge.rows))
    block_offsets = zeros(Int, nblocks + 1)
    for edge in edges, b in blocks(edge)
        block_offsets[b + 1] += 1
    end
    cumsum!(block_offsets, block_offsets)
    block_edges = Vector{Int}(undef, last(block_offsets))
    next_slot = block_offsets[1:nblocks]
    for (i, edge) in enumerate(edges), b in blocks(edge)
        next_slot[b] += 1
        block_edges[next_slot[b]] = i
    end
    return block_offsets, block_edges
end

# Mark `inside[:, 1:length(rows)]` for grid points in `rows` that lie in or on a polygon,
# given the edges with rows in that range
function _fill_gridpoint_rows!(
    inside::Matrix{Bool},
    delta::Matrix{Int32},
    edges::Vector{<:_GridEdge},
    block_edges::AbstractVector{Int},
    grid_x::AbstractVector,
    grid_x_stripped::AbstractVector,
    grid_y::AbstractVector,
    rows::UnitRange{Int}
)
    nx = length(grid_x)
    offset = first(rows) - 1
    fill!(view(delta, :, 1:length(rows)), 0)
    fill!(view(inside, :, 1:length(rows)), false)
    for i in block_edges
        (; p0, p1) = edges[i]
        edge_rows = intersect(edges[i].rows, rows)
        # Count horizontal edges only if grid point lies on them
        if p0.y == p1.y
            x_lo = ustrip(min(p0.x, p1.x))
            x_hi = ustrip(max(p0.x, p1.x))
            i_lo = searchsortedfirst(grid_x_stripped, x_lo)
            i_hi = searchsortedlast(grid_x_stripped, x_hi)
            for iy in edge_rows
                p0.y == grid_y[iy] || continue
                for ix = i_lo:i_hi
                    inside[ix, iy - offset] = true
                end
            end
            continue
        end
        s = Int32(sign(p1.y - p0.y))
        for iy in edge_rows
            y = grid_y[iy]
            # Find x of edge at y
            x = p0.x + (p1.x - p0.x) * (y - p0.y) / (p1.y - p0.y)
            x_right_minidx = searchsortedfirst(grid_x, x) # Can be nx + 1 if x > last(grid_x)
            # If a grid point lies on the edge, it's in the polygon. The computed
            # crossing x may round to either side of an on-edge grid point, so we
            # check both grid points bracketing the insertion point: grid_x[k-1] < x
            # <= grid_x[k]. Checking only grid_x[k] would miss points where x rounds
            # just above the grid point.
            x_right_minidx <= nx &&
                isapprox(x, grid_x[x_right_minidx]) &&
                (inside[x_right_minidx, iy - offset] = true)
            x_right_minidx > 1 &&
                isapprox(x, grid_x[x_right_minidx - 1]) &&
                (inside[x_right_minidx - 1, iy - offset] = true)
            # Record edge crossing in difference array (O(1) instead of O(grid_x))
            delta[1, iy - offset] += s
            delta[x_right_minidx, iy - offset] -= s # In bounds thanks to sentinel
        end
    end
    # Prefix sum over delta to recover winding counts, then mark inside
    for j in eachindex(rows)
        acc = zero(Int32)
        for ix = 1:nx
            acc += delta[ix, j]
            acc != 0 && (inside[ix, j] = true)
        end
    end
    return inside
end

### ClippedPolygon StyleDict and helpers
"""
    getkey(n::Clipper.PolyNode)

Given a `Clipper.PolyNode` compute the key that maps to its location within its
corresponding tree.
"""
function getkey(n::Clipper.PolyNode)
    node = n
    parent = n.parent
    key = Int[]
    # discover indices from leaf to root
    while parent != node
        push!(key, findfirst(x -> x == node, children(parent)))
        node = parent
        parent = parent.parent
    end
    reverse!(key) # store indices from root to leaf
    return key
end

"""
    struct StyleDict{S} <: GeometryEntityStyle where {S}
        styles::Dict{Vector{Int}, GeometryEntityStyle},
        default::S
    end

Style used for applying differing styles to different Polygons at different levels within a
`ClippedPolygon` or `CurvilinearRegion`. Styles are stored by the sequence of child indices
required to find the corresponding `Clipper.PolyNode` within the `ClippedPolygon`. For a
`CurvilinearRegion` only dictionaries of depth 2 (a single parent and one set of holes) are valid.

Any other entity, such as a `Rectangle` or a path node, is styled as a single contour with the
style at `[1]` (the default unless set), and styles at other indices throw an `ArgumentError`.
"""
struct StyleDict{S} <: GeometryEntityStyle where {S}
    styles::Dict{Vector{Int}, GeometryEntityStyle}
    default::S
    StyleDict{S}(s::Dict{Vector{Int}, GeometryEntityStyle}, d) where {S} = new(s, d)
end
StyleDict() = StyleDict{DeviceLayout.Plain}(
    Dict{Vector{Int}, GeometryEntityStyle}(),
    DeviceLayout.Plain()
)
StyleDict(d::S) where {S <: GeometryEntityStyle} =
    StyleDict{S}(Dict{Vector{Int}, GeometryEntityStyle}(), d)
DeviceLayout.Polygons.StyleDict(e::DeviceLayout.GeometryEntity, a::Any) =
    MethodError(DeviceLayout.Polygons.StyleDict, e, a)

function Base.show(io::IO, s::StyleDict)
    n = length(s.styles)
    print(io, "StyleDict with default ", s.default, " and ", n)
    return print(io, n == 1 ? " override" : " overrides")
end

function Base.show(io::IO, ::MIME"text/plain", s::StyleDict)
    show(io, s)
    print(io, "\n  overrides:")
    isempty(s.styles) && return print(io, " none")
    indices = sort!(collect(keys(s.styles)); by=repr)
    maxitems = get(io, :limit, false)::Bool ? 20 : length(indices)
    shown =
        length(indices) <= maxitems ? eachindex(indices) :
        Iterators.flatten((
            1:(maxitems ÷ 2),
            (length(indices) - maxitems ÷ 2 + 1):length(indices)
        ))
    lastidx = 0
    for i in shown
        i > lastidx + 1 && print(io, "\n   ⋮")
        key = indices[i]
        print(io, "\n   ")
        show(io, key)
        print(io, " => ")
        show(io, s.styles[key])
        lastidx = i
    end
    return nothing
end

"""
    addstyle!(d::StyleDict, s::GeometryEntityStyle, indices::Vector{Int})
    addstyle!(d::StyleDict, s::GeometryEntityStyle, indices::Int...)
    addstyle!(d::StyleDict, s::GeometryEntityStyle, node::Clipper.PolyNode)

Insert a `GeometryEntityStyle` into a `StyleDict` at location specified by `indices` or by a
particular `node` in the tree defined by a `ClippedPolygon`.
"""
function addstyle!(d::StyleDict, s::GeometryEntityStyle, indices::Vector{Int})
    return d.styles[indices] = s
end
addstyle!(d::StyleDict, s::GeometryEntityStyle, indices::Int...) =
    addstyle!(d, s, [indices...])
addstyle!(d::StyleDict, s::GeometryEntityStyle, node::Clipper.PolyNode) =
    addstyle!(d, s, getkey(node))

# Accessors for a StyleDict
Base.getindex(d::StyleDict, indices::Vector{Int}) = get(d.styles, indices, d.default)
Base.getindex(d::StyleDict, indices::Int...) = d[collect(indices)]
Base.getindex(d::StyleDict, n::Clipper.PolyNode) = d[getkey(n)]
Base.setindex!(d::StyleDict, s::GeometryEntityStyle, indices::Vector{Int}) =
    addstyle!(d, s, indices)
Base.setindex!(d::StyleDict, s::GeometryEntityStyle, indices::Int...) =
    addstyle!(d, s, indices...)
Base.setindex!(d::StyleDict, s::GeometryEntityStyle, n::Clipper.PolyNode) =
    addstyle!(d, s, getkey(n))

function _single_contour_style(s::StyleDict)
    others = sort!([k for k in keys(s.styles) if k != [1]])
    isempty(others) || throw(
        ArgumentError(
            "this `StyleDict` has styles at $(join(others, ", ")), but only a " *
            "`ClippedPolygon` or `CurvilinearRegion` has contours to index. Other entities " *
            "are styled as a single contour, `[1]`. To style contours separately, convert " *
            "the entity to a `ClippedPolygon` first, for example with `union2d`."
        )
    )
    return s[1]
end

# Without this, the generic fallback hands the polygon straight back to itself.
to_polygons(p::Polygon, s::StyleDict; kwargs...) =
    to_polygons(p, _single_contour_style(s); kwargs...)

function to_polygons(p::ClippedPolygon, s::StyleDict; kwargs...)
    p = deepcopy(p) # deepcopy so as not to modify
    function stylenode!(n::Clipper.PolyNode)
        n.contour = points.(to_polygons(Polygon(n.contour), s[n]))
        return stylenode!.(n.children)
    end
    stylenode!.(p.tree.children)
    return to_polygons(p; kwargs...)
end

function to_polygons(p::ClippedPolygon, s::Rounded; kwargs...)
    p = deepcopy(p) # deepcopy so as not to modify
    function stylenode!(n::Clipper.PolyNode)
        n.contour = points.(to_polygons(Polygon(n.contour), s))
        return stylenode!.(n.children)
    end
    stylenode!.(p.tree.children)
    return to_polygons(p; kwargs...)
end

function transform(d::StyleDict, f::Transformation)
    newdict = StyleDict(transform(d.default, f))
    for (idx, s) in pairs(d.styles)
        newdict[idx] = transform(s, f)
    end
    return newdict
end

include("clipping.jl")

end # module
