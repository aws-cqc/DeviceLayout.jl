module Paths
using ..Points
using Unitful
using Unitful: Length, DimensionError, °, ustrip, NoUnits
import DeviceLayout: nm, μm
import CoordinateTransformations
import CoordinateTransformations: ∘, LinearMap, AffineMap, Translation, Transformation
import StaticArrays

import Base:
    convert,
    copy,
    deepcopy_internal,
    enumerate,
    isempty,
    empty!,
    deleteat!,
    push!,
    pop!,
    pushfirst!,
    popfirst!,
    insert!,
    append!,
    splice!,
    split,
    intersect!,
    show,
    summary,
    dims2string,
    reverse

import Base.Iterators

using ForwardDiff
using Optim
import IntervalSets.(..)
import DeviceLayout
import DeviceLayout:
    AbstractComponent,
    ArrayReference,
    Coordinate,
    CoordinateSystem,
    CoordinateUnits,
    FloatCoordinate,
    GDSMeta,
    GeometryEntity,
    GeometryReference,
    GeometryStructure,
    HandedPointHook,
    Hook,
    Meta,
    PointHook,
    Polygon,
    Polygons,
    Reflection,
    Rotation,
    RotationPi,
    ScaledIsometry,
    StructureReference,
    XReflection,
    UNDEF_META,
    UPREFERRED,
    addref!,
    coordinatetype,
    elements,
    element_metadata,
    flatten,
    flatten!,
    in_direction,
    isapprox_angle,
    layer,
    mag,
    map_metadata!,
    name,
    origin,
    out_direction,
    place!,
    refs,
    rotated_direction,
    rotation,
    sref,
    structure,
    style,
    transform,
    transformation,
    uniquename,
    xrefl
import DeviceLayout.Polygons: segmentize, intersects
import DeviceLayout.Rectangles: Rectangle
import DeviceLayout: bounds, halo

export Path, Route, StraightAnd90, StraightAnd45, BSplineRouting, CompoundRouteRule

export α0, α1, p0, p1, style0, style1, discretestyle1, contstyle1
export reconcile!,
    attach!,
    bspline!,
    corner!,
    direction,
    laststyle,
    launch!,
    meander!,
    next,
    nextstyle,
    nodes,
    overlay!,
    pathf,
    pathlength,
    pathlength_nearest,
    previous,
    rotated_direction,
    route!,
    segment,
    setsegment!,
    setstyle!,
    simplify,
    simplify!,
    straight!,
    style,
    terminate!,
    transform,
    turn!,
    undecorated

"""
    abstract type Style end

How to render a given path segment.
"""
abstract type Style end

"""
    abstract type ContinuousStyle{CanStretch} <: Style end

Any style that applies to segments which have non-zero path length. For most styles,
`CanStretch == false`. An example of an exception is a linear taper, e.g.
[`Paths.TaperTrace`](@ref), where you fix the starting and ending trace widths and let the
segment length dictate the abruptness of the transition (hence, stretching the style).
Concrete types inheriting from `ContinuousStyle{true}` should have a length field as the
last field of their structure.

A `ContinuousStyle` must implement

```julia
extent
width
translate
reverse
pin
Curvilinear.pathtopolys(::BaseContinuousSegment, ::MyStyle)
```

If it only produces straight edges on a `Straight` segment, add it to `Curvilinear.LinearStyle`
and implement a fast `to_polygons(::Straight, ::MyStyle)`.

If the style should carry mesh sizing information, implement `SolidModels.meshsize`.
"""
abstract type ContinuousStyle{CanStretch} <: Style end

"""
    abstract type DiscreteStyle <: Style end

Any style that applies to segments which have zero path length.
"""
abstract type DiscreteStyle <: Style end

include("contstyles/interface.jl")

"""
    abstract type Segment{T<:Coordinate} end

Path segment in the plane.

All Segment objects must implement `pathlength`, `setp0!`, and `setα0!`.

A `ContinuousSegment` must implement `Curvilinear.pathtopolys(::MySegment, ::Style)`
for any style it should work with, either by working as a `Curvilinear.BaseContinuousSegment`
with `Paths.offset` or by resolving to a `BaseContinuousSegment`.

A `ContinuousSegment` must also implement a callable `(seg::MySegment)(t)`
for `t ∈ [0, pathlength]`; methods may use `ForwardDiff` on `seg(t)` so it should
be differentiable.

For performance, it should also implement any of

```julia
p0
p1
α0
α1
direction
curvatureradius
```

when they can be calculated more efficiently than using `seg(t)` and `ForwardDiff`.

A `DiscreteSegment` must implement `p0`, `p1`, `α0`, `α1`, `line_segments`, and `to_polygons`.
"""
abstract type Segment{T <: Coordinate} end
@inline Base.eltype(::Segment{T}) where {T} = T
@inline Base.eltype(::Type{Segment{T}}) where {T} = T

# Deprecated because it returns a length rather than a segment.
function Base.zero(::Segment{T}) where {T}
    Base.depwarn(
        "`zero(::Segment)` is deprecated and will be removed in DeviceLayout.jl 2.0. " *
        "Use `zero(eltype(seg))` for a zero length.",
        :zero
    )
    return zero(T)
end

# Used only to get dispatch to work right with ForwardDiff.jl.
struct Curv{T}
    s::T
end
(s::Curv)(t) = ForwardDiff.derivative(s.s, t)

"""
    curvature(s, t)

Return the curvature of a function `t->Point(x(t),y(t))` at `t`. The result will have units
of inverse length if units were used for the segment. The result can be interpreted as the
inverse radius of a circle with the same curvature.
"""
curvature(s, t) = ForwardDiff.derivative(Curv(s), t)

abstract type DiscreteSegment{T} <: Segment{T} end
abstract type ContinuousSegment{T} <: Segment{T} end

function Base.zero(::Union{Type{Segment{T}}, Type{ContinuousSegment{T}}}) where {T}
    Base.depwarn(
        "`zero(::Type{Segment{T}})` is deprecated and will be removed in DeviceLayout.jl " *
        "2.0. Use `zero(T)` for a zero length.",
        :zero
    )
    return zero(T)
end

# doubly linked-list behavior
mutable struct Node{T} <: GeometryEntity{T}
    seg::Segment{T}
    sty::Style
    prev::Node{T}
    next::Node{T}

    Node{T}(a, b) where {T} = begin
        n = new{T}(a, b)
        n.prev = n
        n.next = n
    end
    Node{T}(a, b, c, d) where {T} = new{T}(a, b, c, d)
end
convert(::Type{Node{T}}, n::Node{T}) where {T} = n
function convert(::Type{Node{T}}, n::Node{S}) where {S, T}
    # Breaks linked list but can at least have dummies on either side
    # to preserve info about whether the node started/ended a path
    cur = Node{T}(convert(Segment{T}, n.seg), n.sty)
    if n.prev !== n
        cur.prev = Node{T}(convert(Segment{T}, n.prev.seg), n.prev.sty)
        cur.prev.next = cur
    end
    if n.next !== n
        cur.next = Node{T}(convert(Segment{T}, n.next.seg), n.next.sty)
        cur.next.prev = cur
    end
    return cur
end
convert(::Type{GeometryEntity{T}}, n::Node) where {T} = convert(Node{T}, n)

"""
    Node(a::Segment{T}, b::Style) where {T}

Create a node with segment `a` and style `b`.
"""
Node(a::Segment{T}, b::Style) where {T} = Node{T}(a, b)

@inline Base.eltype(::Node{T}) where {T} = T
@inline Base.eltype(::Type{Node{T}}) where {T} = T

"""
    previous(x::Node)

Return the node before `x` in a doubly linked list.
"""
previous(x::Node) = x.prev

"""
    next(x::Node)

Return the node after `x` in a doubly linked list.
"""
next(x::Node) = x.next

"""
    segment(x::Node)

Return the segment associated with node `x`.
"""
segment(x::Node) = x.seg

"""
    style(x::Node)

Return the style associated with node `x`.
"""
style(x::Node) = x.sty

"""
    setsegment!(n::Node, s::Segment)

Set the segment associated with node `n` to `s`. If `reconcile`, then modify fields as
appropriate for internal consistency (possibly including other linked nodes).
"""
function setsegment!(n::Node, s::Segment; reconcile=true)
    n.seg = s
    if reconcile
        reconcilefields!(n)
        reconcilestart!(n, α0(s), p0(s))
        n′ = n
        while next(n′) !== n′
            n′ = next(n′)
            reconcilefields!(n′)
            reconcilestart!(n′)
        end
    end
    return n
end

"""
    setstyle!(n::Node, s::Style; reconcile=true)

Set the style associated with node `n` to `s`. If `reconcile`, then modify fields as
appropriate for internal consistency.
"""
function setstyle!(n::Node, s::Style; reconcile=true)
    n.sty = s
    reconcile && reconcilefields!(n)
    return n
end

function deepcopy_internal(x::Style, stackdict::IdDict)
    if haskey(stackdict, x)
        return stackdict[x]
    end
    y = copy(x)
    stackdict[x] = y
    return y
end

"""
    direction(s, t)

Return the angle at which some function `t->Point(x(t),y(t))` is pointing.
"""
function direction(s, t)
    f′ = ForwardDiff.derivative(s, t)
    fx′, fy′ = getx(f′), gety(f′)
    return uconvert(°, angle(Complex(fx′, fy′)))
end

"""
    p0(s::Segment{T}) where {T}

Return the first point in a segment (calculated).
"""
p0(s::Segment{T}) where {T} = s(zero(T))::Point{T}

"""
    p1(s::Segment{T}) where {T}

Return the last point in a segment (calculated).
"""
p1(s::Segment{T}) where {T} = s(pathlength(s))::Point{T}

"""
    α0(s::Segment)

Return the first angle in a segment (calculated).
"""
α0(s::Segment{T}) where {T} = direction(s, zero(T))

"""
    α1(s::Segment)

Return the last angle in a segment (calculated).
"""
α1(s::Segment) = direction(s, pathlength(s))

function setα0p0!(s::Segment, angle, p::Point)
    setα0!(s, angle)
    return setp0!(s, p)
end

show(io::IO, s::Segment) = print(io, summary(s))
show(io::IO, s::Style) = print(io, summary(s))

function deepcopy_internal(x::Segment, stackdict::IdDict)
    if haskey(stackdict, x)
        return stackdict[x]
    end
    y = copy(x)
    stackdict[x] = y
    return y
end

"""
    pathlength_nearest(seg::Paths.Segment, pt::Point)

Return `s` on `seg` that minimizes `norm(seg(s) - pt)`.

`s` will be between `zero(s)` and `pathlength(seg)`.
"""
function pathlength_nearest(seg::Paths.Segment{T}, pt::Point) where {T}
    errfunc(s) = ustrip(unit(T), norm(seg(s * pathlength(seg)) - pt))
    return Optim.minimizer(optimize(errfunc, 0.0, 1.0))[1] * pathlength(seg)
end

### StyledHook definition for Paths
"""
    StyledHook{T, H<:Hook{T}, S<:Paths.Style} <: Hook{T}
        h::H
        style::S
        metadata::DeviceLayout.Meta
    StyledHook(h::Hook, style, metadata=UNDEF_META)

A `Hook` augmented with the path cross section at the hook: a path-style object and the
metadata of the path that would be drawn with it. (Overlays in an `OverlayStyle` carry their own
metadata.) Used by graph-level `terminate!`, [`SchematicDrivenLayout.hook_styles_match`](@ref DeviceLayout.SchematicDrivenLayout.hook_styles_match),
and other style-aware operations to read the cross section that terminates at the hook without
consulting the owning component's internals. Wraps any underlying `Hook` so `style` composes
orthogonally with handedness.

The `metadata` should be supplied: the default `UNDEF_META` means the hook's layer is unknown,
so `hook_styles_match` reports it as a violation. A `style` of `nothing` is stored as
`Paths.NoRenderContinuous()`.
"""
struct StyledHook{T, H <: Hook{T}, S <: Paths.Style} <: Hook{T}
    h::H
    style::S
    metadata::Meta
end
StyledHook{T, H, S}(h, sty) where {T, H, S} = StyledHook{T, H, S}(h, sty, UNDEF_META)
StyledHook(h::Hook, sty::Paths.Style) = StyledHook(h, sty, UNDEF_META)
StyledHook(h::Hook, ::Nothing, m::Meta=UNDEF_META) =
    StyledHook(h, Paths.NoRenderContinuous(), m)

show(io::IO, h::StyledHook) = print(io, getfield(h, :h), " styled as ", getfield(h, :style))

function DeviceLayout.transformation(h1::StyledHook, h2::StyledHook)
    return transformation(getfield(h1, :h), getfield(h2, :h))
end
DeviceLayout.transformation(h1::StyledHook, h2::Hook) = transformation(getfield(h1, :h), h2)
DeviceLayout.transformation(h1::Hook, h2::StyledHook) = transformation(h1, getfield(h2, :h))

function Base.getproperty(h::StyledHook, s::Symbol)
    s in (:h, :style, :metadata) && return getfield(h, s)
    return getproperty(getfield(h, :h), s)
end

function Base.propertynames(h::StyledHook)
    return (:h, :style, :metadata, propertynames(getfield(h, :h))...)
end

DeviceLayout.in_direction(h::StyledHook) = in_direction(getfield(h, :h))

DeviceLayout.transform(x::StyledHook, f::Transformation) =
    StyledHook(transform(getfield(x, :h), f), getfield(x, :style), getfield(x, :metadata))

DeviceLayout.hook_style(h::StyledHook) = getfield(h, :style)
DeviceLayout.hook_metadata(h::StyledHook) = h.metadata

"""
    mutable struct Path{T<:Coordinate} <: AbstractComponent{T}

Type for abstracting an arbitrary styled path in the plane. Iterating returns
[`Paths.Node`](@ref) objects.

The most common convenience constructors:

    Path(p0::Point=zero(Point{typeof(1.0UPREFERRED)}); α0=0.0°, name=uniquename("path"), metadata=UNDEF_META)
    Path(p0x::Coordinate, p0y::Coordinate; α0=0.0°, name=uniquename("path"), metadata=UNDEF_META)

Paths constructed via those constructors with `p0` in `Length` units will have coordinate type
`typeof(1.0UPREFERRED)`.
For explicit control over the coordinate type, use one of the other constructors:

    Path{T}(p0::Point=zero(Point{T}), α0=0.0°, metadata::Meta=UNDEF_META)
    Path{T}(name::String, p0::Point=zero(Point{T}), α0=0.0°, metadata::Meta=UNDEF_META, nodes::Vector{Node{T}}=Node{T}[])
    Path(v::Vector{Node{T}}; name=uniquename("path"), metadata=UNDEF_META) where {T}
    Path(u::CoordinateUnits, p0=zero(Point{typeof(1.0u)}); α0=0.0°, name=uniquename("path"), metadata=UNDEF_META)
"""
mutable struct Path{T} <: AbstractComponent{T}
    name::String
    p0::Point{T}
    α0::typeof(1.0°)
    metadata::Meta
    nodes::Vector{Node{T}}
    _geometry::CoordinateSystem{T}

    Path{T}(
        name::String,
        p0::Point=zero(Point{T}),
        α0=0.0°,
        meta::Meta=UNDEF_META,
        nodes::Vector{Node{T}}=Node{T}[]
    ) where {T} =
        new{T}(name, p0, α0, meta, nodes, CoordinateSystem{T}(uniquename("cs_" * name)))
end
@inline Base.eltype(::Path{T}) where {T} = Node{T}
@inline Base.eltype(::Type{Path{T}}) where {T} = Node{T}
nodes(p::Path) = p.nodes
name(p::Path) = p.name
laststyle(p::Path) = isempty(nodes(p)) ? nothing : style1(p, ContinuousStyle)

"""
    nextstyle(p::Path)

Return the style to be used if the path is extended without specifying a new style.

In most cases this is the last continuous, non-virtual style, but there are some special cases:

  - Attachments (from `attach!`) are not part of the next style
  - A `TaperTrace` is followed by a `SimpleTrace` with its final width
  - A `TaperCPW` is followed by a `SimpleCPW` with its final trace and gap
  - A `CompoundStyle` (from `simplify!`) is followed by its last style
  - An `OverlayStyle` (from `overlay!`) is followed by an `OverlayStyle` using the `nextstyle` for each overlay and base style
  - A termination is followed by `NoRenderContinuous`

For a path ending in a `PeriodicStyle`, `nextstyle` will return that same style, but when
the path is actually extended, it will continue its periodicity from where it ended in the last segment.
"""
nextstyle(p::Path) = isempty(nodes(p)) ? nothing : nextstyle(laststyle(p))
nextstyle(laststy::Style) = laststy

function DeviceLayout._geometry!(cs::CoordinateSystem, p::Path)
    return addref!(cs, p)
end

function DeviceLayout.coordsys_name(p::Path)
    # If empty, rendering path directly
    isempty(p._geometry) && return name(p._geometry)
    # If not empty, p._geometry holds `p` (e.g. `build!` was called)
    # and the path coordsys needs its own uniquename
    return uniquename(name(p))
end

"""
    path_in(h::Hook)

A `Path` starting at h, pointing along its inward direction.
"""
path_in(h::Hook) = Path(h.p, α0=in_direction(h))

"""
    path_out(h::Hook)

A `Path` starting at h, pointing along its outward direction.
"""
path_out(h::Hook) = Path(h.p, α0=out_direction(h))

"""
    p0_hook(pa::Path, right_handed=true)

A `StyledHook` wrapping a `HandedPointHook` looking into the start of path `pa`.

The hook's style is the cross section where `pa` starts: the style of the first non-virtual
continuous segment, evaluated at its start, without attachments. (The capped end of a
termination gives `NoRenderContinuous`, as does a path with no such segment.) The hook's
metadata is `pa.metadata`.
"""
p0_hook(pa::Path, right_handed=true) = StyledHook(
    HandedPointHook(p0(pa), α0(pa), right_handed),
    _end_cross_section(pa, true),
    pa.metadata
)

"""
    p1_hook(pa::Path, right_handed=true)

A `StyledHook` wrapping a `HandedPointHook` looking into the end of path `pa`.

The hook's style is the cross section where `pa` ends: the style of the last non-virtual
continuous segment, evaluated at its end, without attachments. (The capped end of a
termination gives `NoRenderContinuous`, as does a path with no such segment.) The hook's
metadata is `pa.metadata`.
"""
p1_hook(pa::Path, right_handed=true) = StyledHook(
    HandedPointHook(p1(pa), α1(pa) + π, right_handed),
    _end_cross_section(pa, false),
    pa.metadata
)

# Cross section at the start (`initial`) or end of `pa`, or `nothing` if it has none.
# Virtual segments (from corners or `tap!`, for example) aren't drawn, so they're skipped.
function _end_cross_section(pa::Path, initial::Bool)
    isdrawn(n) = style(n) isa ContinuousStyle && !isvirtual(style(n))
    idx = initial ? findfirst(isdrawn, nodes(pa)) : findlast(isdrawn, nodes(pa))
    isnothing(idx) && return nothing
    n = nodes(pa)[idx]
    t = initial ? zero(pathlength(n)) : pathlength(n)
    # `nextstyle` turns a termination into `NoRenderContinuous`
    return nextstyle(cross_section_at(style(n), t, initial))
end
# Constant style drawn just after (`initial`) or just before pathlength `t` along `sty`, without
# attachments
cross_section_at(sty::Style, t, initial) = cross_section_style(sty, t)

"""
    hooks(pa::Path)

Hooks at the start and endpoints of `pa`, along with left-handed variants.

Hooks look into the path: `:p0` hooks have inward direction `α0(pa)`, and `:p1` hooks have inward direction
opposite `α1(pa)`.

  - `:p0`: A right-handed `StyledHook` looking into the start of path `pa` (see [`p0_hook`](@ref)).
  - `:p1`: A right-handed `StyledHook` looking into the end of path `pa` (see [`p1_hook`](@ref)).
  - `:p0_lh`: A left-handed `StyledHook` looking into the start of path `pa`.
  - `:p1_lh`: A left-handed `StyledHook` looking into the end of path `pa`.
"""
DeviceLayout.hooks(pa::Path) =
    (p0=p0_hook(pa), p1=p1_hook(pa), p0_lh=p0_hook(pa, false), p1_lh=p1_hook(pa, false))

DeviceLayout.parameters(p::Path) =
    (; name=p.name, p0=p.p0, α0=p.α0, metadata=p.metadata, nodes=p.nodes)

summary(p::Path) =
    string(dims2string(size(p)), " ", typeof(p)) * " from $(p.p0) with ∠$(p.α0)"

pathf(p) = segment(p[1]).f

function show(io::IO, x::Node)
    return print(io, "$(segment(x)) styled as $(style(x))")
end

_node_count_str(n) = string(n, n == 1 ? " node" : " nodes")

function _show_path_header(io::IO, p::Path{T}) where {T}
    print(io, "Path{", DeviceLayout.coordinate_type_string(T), "} ")
    show(io, p.name)
    return print(io, " with ", _node_count_str(length(p)))
end

show(io::IO, p::Path) = _show_path_header(io, p)

function show(io::IO, ::MIME"text/plain", p::Path)
    _show_path_header(io, p)
    print(io, " and metadata ", p.metadata)
    print(io, "\n  from ", p.p0, " with ∠", p.α0)
    isempty(p) && return nothing
    print(io, "\n  to ", p1(p), " with ∠", α1(p))
    # List nodes, truncated if the output is limited (as in the REPL)
    n = length(p)
    maxnodes = get(io, :limit, false)::Bool ? 20 : n
    if n <= maxnodes
        for (i, node) in enumerate(nodes(p))
            print(io, "\n   [", i, "] ", node)
        end
    else
        half = maxnodes ÷ 2
        for i = 1:half
            print(io, "\n   [", i, "] ", nodes(p)[i])
        end
        print(io, "\n   ⋮")
        for i = (n - half + 1):n
            print(io, "\n   [", i, "] ", nodes(p)[i])
        end
    end
    return nothing
end

Path{T}(p0::Point=zero(Point{T}), α0=0.0°, meta::Meta=UNDEF_META) where {T} =
    Path{T}(uniquename("path"), p0, α0, meta, Node{T}[])

# Return "preferred" path length coordinate type
# for consistency with non-explicit unit choice
_preferred_coordinatetype(x::Length) =
    1.0UPREFERRED isa Length ? typeof(1.0UPREFERRED) : typeof(x)
_preferred_coordinatetype(::Coordinate) = Float64

function Path(
    p0::Point{T}=zero(Point{typeof(1.0UPREFERRED)});
    α0=0.0°,
    name=uniquename("path"),
    metadata=UNDEF_META
) where {T}
    S = _preferred_coordinatetype(oneunit(T))
    return Path{S}(name, p0, α0, metadata)
end

Path(p0x::Coordinate, p0y::Coordinate; kwargs...) = Path(Point(p0x, p0y); kwargs...)

function Path(
    u::DeviceLayout.CoordinateUnits,
    p0=zero(Point{typeof(1.0u)});
    α0=0.0°,
    name=uniquename("path"),
    metadata=UNDEF_META
)
    T = typeof(1.0u)
    return Path{T}(name, p0, α0, metadata)
end
function Path(v::Vector{Node{T}}; name=uniquename("path"), metadata=UNDEF_META) where {T}
    isempty(v) && return Path{T}(zero(Point{T}), 0.0°, v)
    return Path{T}(name, p0(segment(v[1])), α0(segment(v[1])), metadata, v)
end

Path(x::Real, y::Length; kwargs...) = throw(DimensionError(x, y))
Path(x::Length, y::Real; kwargs...) = throw(DimensionError(x, y))

convert(::Type{Path{T}}, p::Path{T}) where {T} = p
function convert(::Type{Path{T}}, p::Path{S}) where {T, S}
    conv_nodes =
        Node{
            T
        }.(convert.(Segment{T}, getproperty.(p.nodes, :seg)), getproperty.(p.nodes, :sty))
    p2 = Path{T}(p.name, convert(Point{T}, p.p0), p.α0, p.metadata, conv_nodes)
    reconcile!(p2)
    return p2
end

transform(x::Path, f::Transformation) = transform(x, ScaledIsometry(f))
function transform(x::Path, f::ScaledIsometry)
    y = deepcopy(x)
    xrefl(f) && change_handedness!.(nodes(y))
    y.p0 = f(y.p0)
    y.α0 = rotated_direction(y.α0, f)
    reconcile!(y)
    return y
end

transform(x::Node, f::Transformation) = transform(x, ScaledIsometry(f))
function transform(x::Node, f::ScaledIsometry)
    y = deepcopy(x)
    new_p0 = f(p0(y.seg)) # Handedness change can change p0, α0 for offset segment
    new_α0 = rotated_direction(α0(y.seg), f) # So calculate them in advance
    # But handedness matters for offset setα0p0! calculation so we still do it first 
    xrefl(f) && change_handedness!(y)
    setα0p0!(y.seg, new_α0, new_p0)
    return y
end

function transform(x::Segment, f::Transformation)
    y = deepcopy(x)
    new_p0 = f(p0(y)) # Handedness change can change p0, α0 for offset segment
    new_α0 = rotated_direction(α0(y), f) # So calculate them in advance
    # But handedness matters for offset setα0p0! calculation so we still do it first 
    xrefl(f) && change_handedness!(y)
    setα0p0!(y, new_α0, new_p0)
    return y
end

function change_handedness!(x::Node)
    change_handedness!(x.seg)
    return change_handedness!(x.sty)
end
function change_handedness!(::Segment) end
function change_handedness!(::Style) end

function elements(p::Path)
    taper_inds = handle_generic_tapers!(p)
    n = undecorated.(nodes(p)) # breaks linked list (no longer needed)
    restore_generic_tapers!(p, taper_inds)
    return n
end
element_metadata(p::Path) = fill(p.metadata, length(p))

function refs(p::Path{T}) where {T}
    taper_inds = handle_generic_tapers!(p)
    r = GeometryReference{T}[]
    for node in p
        append!(r, _refs(segment(node), style(node)))
    end
    restore_generic_tapers!(p, taper_inds)
    return r
end

_refs(::Segment{T}, ::Style) where {T} = GeometryReference{T}[]

"""
    pathlength(p::Path)
    pathlength(array::AbstractArray{Node{T}}) where {T}
    pathlength(array::AbstractArray{T}) where {T<:Segment}
    pathlength(node::Node)

Physical length of a path. Note that `length` will return the number of
segments in a path, not the physical length of the path.
"""
function pathlength end

pathlength(p::Path) = pathlength(nodes(p))
pathlength(array::AbstractArray{Node{T}}) where {T} =
    mapreduce(pathlength, +, array; init=zero(T))
pathlength(array::AbstractArray{<:Segment{T}}) where {T} =
    mapreduce(pathlength, +, array; init=zero(T))
pathlength(node::Node) = pathlength(segment(node))

"""
    α0(p::Path)

First angle of a path, returns `p.α0`.
"""
α0(p::Path) = p.α0

"""
    α1(p::Path)

Last angle of a path.
"""
function α1(p::Path)
    isempty(p) && return p.α0
    return α1(segment(nodes(p)[end]))::typeof(1.0°)
end

"""
    p0(p::Path)

First point of a path, returns `p.p0`.
"""
p0(p::Path) = p.p0

"""
    p1(p::Path)

Last point of a path.
"""
function p1(p::Path)
    isempty(p) && return p.p0
    return p1(segment(nodes(p)[end]))
end

"""
    style0(p::Path)

Style of the first segment of a path.
"""
function style0(p::Path)
    isempty(p) && error("path is empty, provide a style.")
    return style(nodes(p)[1])
end

"""
    style1(p::Path)

Undecorated style of the last user-provided (non-virtual) segment of a path.

Throws an error if the path is empty.
"""
style1(p::Path) = style1(p, Style)

function style1(p::Path, T)
    isempty(p) && error("path is empty, provide a style.")
    A = view(nodes(p), reverse(1:length(nodes(p))))
    i = findfirst(x -> isa(style(x), T) && !isvirtual(style(x)), A)
    if isnothing(i)
        error("No $T found in the path.")
    else
        s = without_attachments(style(A[i]))
        return _style1(s, T) # could be compound style
    end
end
_style1(s::Paths.Style, _) = s

"""
    line_segments(path::Paths.Path)

Turns a [`Paths.Path`](@ref) into an array of [`Polygons.LineSegment`](@ref) approximating
the path. Returns indices to mark which `LineSegment`s came from which [`Paths.Segment`](@ref).
"""
function line_segments(path::Path{T}) where {T}
    segs0 = Polygons.LineSegment{T}[]
    inds0 = Int[]
    for (i, n) in enumerate(nodes(path))
        segs = line_segments(segment(n))
        inds = repeat([i], length(segs))
        append!(segs0, segs)
        append!(inds0, inds)
    end
    return inds0, segs0
end

"""
    line_segments(seg::Paths.Segment)

Generic fallback, approximating a [`Paths.Segment`](@ref) using many
[`Polygons.LineSegment`](@ref) objects. Returns a vector of `LineSegment`s.
"""
function line_segments(seg::Paths.Segment{T}) where {T}
    return Polygons.segmentize(
        DeviceLayout.discretize_curve(seg, DeviceLayout.onenanometer(T)),
        false
    )
end

"""
    discretization(seg)

Return a set of coordinates `s` sufficient to approximate `seg` with the points `seg.(s)`.
"""
function discretization(
    seg::Paths.Segment{T};
    atol=DeviceLayout.onenanometer(T),
    rtol=nothing,
    kwargs...
) where {T}
    return DeviceLayout.discretization_grid(seg, atol; rtol=rtol) * pathlength(seg)
end

function DeviceLayout.map_metadata!(path::Path, map_meta, visited::Set{Any}=Set{Any}())
    path in visited && return nothing
    push!(visited, path)
    path.metadata = map_meta(path.metadata)
    for s in structure.(refs(path))
        map_metadata!(s, map_meta, visited)
    end
    # Overlay styles store their own metadata. A node's style can be shared with other nodes,
    # hooks, or component parameters, so give the node a new style instead of mapping in place.
    for node in path.nodes
        node.sty = map_overlay_metadata(style(node), map_meta)
    end
    return nothing
end

include("contstyles/trace.jl")
include("contstyles/cpw.jl")
include("contstyles/compound.jl")
include("contstyles/decorated.jl")
include("contstyles/tapers.jl")
include("contstyles/strands.jl")
include("contstyles/termination.jl")
include("discretestyles/simple.jl")
include("norender.jl")
include("contstyles/periodic.jl")

include("segments/straight.jl")
include("segments/turn.jl")
include("segments/corner.jl")
include("segments/compound.jl")
include("segments/bspline.jl")
include("segments/offset.jl")
include("segments/bspline_approximation.jl")
include("segments/bspline_optimization.jl")
include("meanders.jl")

include("routes.jl")

include("channel_routing_core.jl")
include("channels.jl")
include("channel_autorouter.jl")

function change_handedness!(seg::Union{Turn, Corner})
    return seg.α = -seg.α
end

"""
    discretestyle1(p::Path)

Return the last-used discrete style in the path.
"""
discretestyle1(p::Path) = style1(p, DiscreteStyle)

"""
    contstyle1(p::Path)

Return the undecorated last user-provided (non-virtual) continuous style in the path.

Throws an error if the path is empty.
"""
function contstyle1(p::Path)
    sty = laststyle(p)
    isnothing(sty) && error("path is empty, provide a style.")
    return sty
end

"""
    reconcilelinkedlist!(p::Path, m::Integer)

Paths have both array-like access and linked-list-like access (most often you use array
access, but segments/styles need to know about their neighbors sometimes). When doing array
operations on the path, the linked list can become inconsistent. This function restores
consistency for the node at index `m`, with previous node `m-1` and next node `m+1`.
First and last node are treated specially.
"""
function reconcilelinkedlist!(p::Path, m::Integer)
    if m == 1
        seg = segment(nodes(p)[1])
        nodes(p)[1].prev = nodes(p)[1]
        if length(p) == 1
            nodes(p)[1].next = nodes(p)[1]
        end
    else
        nodes(p)[m - 1].next = nodes(p)[m]
        nodes(p)[m].prev = nodes(p)[m - 1]
        if m == length(p)
            nodes(p)[m].next = nodes(p)[m]
        end
    end
end

"""
    reconcilefields!(n::Node)

Segments or styles can have fields that depend on the properties of neighbors. Examples:

  - Corners need to know their extents based on previous/next styles.
  - Tapers need to know their length for `extent(s, t)` to work.
  - Periodic styles need to know if they are continuing the same style, and if so, from where in the period
  - Decorated and overlay styles need to reconcile inner styles

This function reconciles node `n` for consistency with neighbors in this regard.
"""
function reconcilefields!(n::Node)
    seg, sty = segment(n), style(n)
    if isa(seg, Corner)
        seg.extent = extent(style(previous(n)), pathlength(segment(previous(n))))
    end
    return n.sty = reconcilestyle!(sty, n)
end

# May mutate sty or create new sty; does not mutate n
reconcilestyle!(s::Style, n::Node) = s

function reconcilestyle!(s::ContinuousStyle{true}, n::Node)
    return _withlength!(s, pathlength(n))
end

function reconcilestyle!(s::DecoratedStyle, n::Node)
    s.s = reconcilestyle!(s.s, n)
    return s
end

function reconcilestyle!(s::OverlayStyle, n::Node)
    prevsty = without_attachments(previous(n).sty)
    if previous(n) == n || !(prevsty isa OverlayStyle)
        s.s = reconcilestyle!(s.s, n)
        for i in eachindex(s.overlay)
            s.overlay[i] = reconcilestyle!(s.overlay[i], n)
        end
        return s
    end
    # Reconcile base style with previous overlay base style
    base_dummy = Node(n.seg, s.s)
    base_dummy.prev = Node(previous(n).seg, prevsty.s)
    s.s = reconcilestyle!(s.s, base_dummy)
    for i in eachindex(s.overlay)
        overlay_dummy = Node(n.seg, s.overlay[i])
        # If previous has an overlay with the same index and metadata, use it to reconcile
        if i <= length(prevsty.overlay) &&
           prevsty.overlay_metadata[i] == s.overlay_metadata[i]
            overlay_dummy.prev = Node(n.prev.seg, prevsty.overlay[i])
        end
        s.overlay[i] = reconcilestyle!(s.overlay[i], overlay_dummy)
    end
    return s
end

function reconcilestyle!(s::PeriodicStyle, n::Node)
    previous(n) == n && return s
    prevsty = without_attachments(previous(n).sty)
    # No match => don't modify
    !same_cycle(s, prevsty) && return s
    new_cycle_start = prevsty.l0 + pathlength(previous(n))
    # Don't modify if l0 already matches
    if s.l0 == new_cycle_start
        return s
    end
    # Update start
    return PeriodicStyle(s.styles, s.lengths, new_cycle_start)
end

_withlength!(sty::Style, l) = sty
function _withlength!(sty::ContinuousStyle{true}, l)
    return typeof(sty)((getfield(sty, i) for i = 1:(nfields(sty) - 1))..., l)
end
function _withlength!(sty::DecoratedStyle, l)
    sty.s = _withlength!(sty.s, l)
    return sty
end
function _withlength!(sty::OverlayStyle, l)
    sty.s = _withlength!(sty.s, l)
    sty.overlay .= _withlength!.(sty.overlay, l)
    return sty
end

"""
    reconcilestart!(n::Node{T}, α0=0, p0=Point(zero(T), zero(T))) where {T}

This function reconciles the starting position and angle of the segment at path node `n`
to match the ending position and angle of the previous node.
"""
function reconcilestart!(n::Node{T}, α0=0, p0=Point(zero(T), zero(T))) where {T}
    if previous(n) == n # first node
        setα0p0!(segment(n), α0, p0)
    else
        seg = segment(n)
        seg0 = segment(previous(n))
        setα0p0!(seg, α1(seg0), p1(seg0))
    end
end

"""
    reconcile!(p::Path, n::Integer=1)

Reconcile all inconsistencies in a path starting from index `n`. Used internally whenever
segments are inserted into the path, but can be safely used by the user as well.
"""
function reconcile!(p::Path, n::Integer=1)
    isempty(p) && return
    for j = n:lastindex(p)
        reconcilelinkedlist!(p, j)
        reconcilefields!(p[j])
        reconcilestart!(p[j], α0(p), p0(p))
    end
end

# Methods for Path as AbstractArray

function splice!(p::Path, inds; reconcile=true)
    n = splice!(nodes(p), inds)
    reconcile && reconcile!(p, first(inds))
    return n
end
function splice!(p::Path, inds, p2::Path; reconcile=true)
    n = splice!(nodes(p), inds, nodes(p2))
    reconcile && reconcile!(p, first(inds))
    return n
end

#### Interface methods for Path
# Iteration
Base.iterate(p::Path) = iterate(nodes(p))
Base.iterate(p::Path, state) = iterate(nodes(p), state)
Base.length(p::Path) = length(nodes(p))
Base.size(p::Path) = size(nodes(p))
Base.size(p::Path, dim) = size(nodes(p), dim)
Base.isdone(p::Path) = Base.isdone(nodes(p))
Base.isdone(p::Path, state) = Base.isdone(nodes(p), state)
# Indexing
Base.firstindex(p::Path) = 1
Base.lastindex(p::Path) = length(nodes(p))
Base.getindex(p::Path, i) = nodes(p)[i]
function Base.getindex(c::Path, nom::AbstractString, index::Integer=1)
    inds = findall(x -> name(x) == nom, refs(c))
    return refs(c)[inds[index]]
end
function Base.setindex!(p::Path, v::Node, i::Integer; reconcile=true)
    nodes(p)[i] = v
    return reconcile && reconcile!(p, i)
end
function Base.setindex!(p::Path, v::Segment, i::Integer; reconcile=true)
    return setsegment!(nodes(p)[i], v; reconcile=reconcile)
end
function Base.setindex!(p::Path, v::Style, i::Integer; reconcile=true)
    return setstyle!(nodes(p)[i], v; reconcile=reconcile)
end

isempty(p::Path) = isempty(nodes(p))
empty!(p::Path) = empty!(nodes(p))
function deleteat!(p::Path, inds; reconcile=true)
    deleteat!(nodes(p), inds)
    return reconcile && reconcile!(p, first(inds))
end

function push!(p::Path, node::Node; reconcile=true)
    push!(nodes(p), node)
    return reconcile && reconcile!(p, length(p))
end
function pushfirst!(p::Path, node::Node; reconcile=true)
    pushfirst!(nodes(p), node)
    return reconcile && reconcile!(p)
end

for x in (:push!, :pushfirst!)
    @eval function ($x)(p::Path, seg::Segment, sty::Style; reconcile=true)
        return ($x)(p, Node(seg, sty); reconcile=reconcile)
    end
    @eval function ($x)(p::Path, segsty0::Node, segsty::Node...; reconcile=true)
        ($x)(p, segsty0; reconcile=reconcile)
        for x in segsty
            ($x)(p, x; reconcile=reconcile)
        end
    end
end

function pop!(p::Path; reconcile=true)
    x = pop!(nodes(p))
    reconcile && reconcile!(p, length(p))
    return x
end

function popfirst!(p::Path; reconcile=true)
    x = popfirst!(nodes(p))
    reconcile && reconcile!(p)
    return x
end

function insert!(p::Path, i::Integer, segsty::Node; reconcile=true)
    insert!(nodes(p), i, segsty)
    return reconcile && reconcile!(p, i)
end

insert!(p::Path, i::Integer, seg::Segment, sty::Style; reconcile=true) =
    insert!(p, i, Node(seg, sty); reconcile=reconcile)

function insert!(p::Path, i::Integer, seg::Segment; reconcile=true)
    if i == 1
        sty = style0(p)
    else
        sty = style(nodes(p)[i - 1])
    end
    return insert!(p, i, Node(seg, sty); reconcile=reconcile)
end

function insert!(p::Path, i::Integer, segsty0::Node, segsty::Node...; reconcile=true)
    insert!(p, i, segsty0; reconcile=reconcile)
    for x in segsty
        insert!(p, i, x; reconcile=reconcile)
    end
end

"""
    append!(p::Path, p′::Path; reconcile=true)

Given paths `p` and `p′`, path `p′` is appended to path `p`.
The p0 and initial angle of the first segment from path `p′` is
modified to match the last point and last angle of path `p`.
"""
function append!(p::Path, p′::Path; reconcile=true)
    isempty(p′) && return
    i = length(p)
    lp, la = p1(p), α1(p)
    append!(nodes(p), nodes(p′))
    reconcile && reconcile!(p, i + 1)
    return nothing
end

"""
    simplify(p::Path, inds::UnitRange=firstindex(p):lastindex(p))

At `inds`, segments of a path are turned into a `CompoundSegment` and
styles of a path are turned into a `CompoundStyle`. The method returns a `Paths.Node`,
`(segment, style)`.

  - Indexing the path becomes more sane when you can combine several path segments into one
    logical element. A launcher would have several indices in a path unless you could simplify
    it.
  - You don't need to think hard about boundaries between straights and turns when you want a
    continuous styling of a very long path.
"""
function simplify(p::Path, inds::UnitRange=firstindex(p):lastindex(p))
    tag = gensym()
    taper_inds = handle_generic_tapers!(p, inds)
    cseg = CompoundSegment(nodes(p)[inds], tag)
    csty = CompoundStyle(cseg.segments, map(style, nodes(p)[inds]), tag)
    restore_generic_tapers!(p, taper_inds)
    return Node(cseg, csty)
end

"""
    simplify!(p::Path, inds::UnitRange=firstindex(p):lastindex(p))

In-place version of [`simplify`](@ref).
"""
function simplify!(p::Path, inds::UnitRange=firstindex(p):lastindex(p))
    x = simplify(p, inds)
    # Replace inds with x
    deleteat!(p, inds)
    insert!(p, inds[1], x)
    return p
end

"""
    meander!(p::Path, len, straightlen, r, α)

Alternate between going straight with length `straightlen` and turning with radius `r` and
angle `α`. Each turn goes the opposite direction of the previous. The total length is `len`.
Useful for making resonators.

The straight and turn segments are appended directly to the path `p`.
"""
function meander!(p::Path, len, straightlen, r, α)
    unit = straightlen + r * abs(α)
    ratio = len / unit
    fl = floor(ratio)
    nsegs = Int(fl)
    rem = (ratio - fl) * unit

    for pm in Iterators.take(Iterators.cycle((1, -1)), nsegs)
        straight!(p, straightlen, style1(p))
        turn!(p, pm * α, r, style1(p))           # alternates left and right
    end
    straight!(p, rem)
    return p
end

"""
    transformappend(path::Path, point::Point)

Coordinates of `point` relative to the reference frame of the end-point of `path`,
i.e. with origin at `p1(path)` and with x-axis pointing along `α1(path)`.
"""
function transformappend(path::Path, point::Point)
    dr = point - p1(path)
    ux = cos(α1(path))
    uy = sin(α1(path))
    return Point{typeof(p1(path).x)}(dr.x * ux + dr.y * uy, -dr.x * uy + dr.y * ux)
end

"""
    function radiator(endp::Point, len, nseg::Int, r, sty::Paths.Style; offset = zero(r))

Path from origin to `endp` of length `len`.
The path extends in the +x direction, makes a first 90° turn,
then `2*nseg` U-turns in alternate rotations, then a last 90° turn
(with straight segments in between all these turns),
then finally extend in +x direction then go straight to `endp`.
Note that if you specify arguments which are impossible constraints
to satisfy, i.e. `endp.x` is too small to fit in the pattern,
or `len` is too short to actually make so many turns,
then the method tries to path-extend by a negative amount, which throws an error.

  - `r`: the turn radius
  - `offset`: shifts the bulk of the pattern in y-direction
"""
function radiator(endp::Point, len, nseg::Int, r, sty::Paths.Style; offset=zero(r))
    x, y = endp
    len1 = len - (x - 2 * nseg * 2 * r) + (4 - π) * r - abs(y)
    z = (len1 / (2 * nseg) + abs(y) - π * r) / 2
    p = Path(zero(endp))
    straight!(p, x / 2 - 2 * nseg * r - r, sty)
    t = y < zero(y) ? -90° : 90°
    isapprox(y, zero(y); atol=1e-8 * oneunit(y)) && (t = 90°)
    turn!(p, t, r)
    straight!(p, (z - r) * (1 + offset))
    t *= -2
    for _ = 2:(2 * nseg)
        turn!(p, t, r)
        straight!(p, 2 * z - abs(y))
        t = -t
    end
    turn!(p, t, r)
    straight!(p, (z - r) * (1 - offset))
    turn!(p, -t / 2, r)
    straight!(p, x / 2 - 2 * nseg * r - r, sty)
    return p
end
"""
    meander!(p::Path, endpoint::Point, len, nseg::Int, r, sty::Paths.Style = style1(p); offset = 0)

Another meander method, this one extends Path `p` from its current end-point
to meet `endpoint`, such that the resulting final total path length will be `len`.

  - `nseg`: the number of U-turns in the meander will be 2*nseg
"""
meander!(
    p::Path,
    endpoint::Point,
    len,
    nseg::Int,
    r,
    sty::Paths.Style=style1(p);
    offset=0
) = append!(
    p,
    radiator(
        transformappend(p, endpoint),
        len - pathlength(p),
        nseg::Int,
        r,
        sty::Paths.Style;
        offset=offset
    )
)

"""
    bellow(endp::Point, l, r, sty::Paths.Style)

Path from origin to `endp` of length `l`.
The path extends in the +x direction, makes a 90° turn with radius `r`, extends vertically
(by the distance needed to obtain total length `l`), makes a 180° U-turn, returns, makes a
90° turn back to horizontal, and extends to meet `endp`.
End point should have sufficiently positive x-coordinate
so that we don't try to path-extend by a negative amount.
"""
function bellow(endp::Point, l, r, sty::Paths.Style)
    x, y = endp
    p = Path(zero(endp))
    xsl = l - 2 * π * abs(r) - (x - 4 * abs(r)) # extra straights length
    straight!(p, x / 2 - 2 * abs(r), sty)
    turn!(p, sign(r) * 90°, abs(r))
    straight!(p, xsl / 2 + sign(r) * y / 2)
    turn!(p, -sign(r) * 180°, abs(r))
    straight!(p, xsl / 2 - sign(r) * y / 2)
    turn!(p, sign(r) * 90°, abs(r))
    straight!(p, x / 2 - 2 * abs(r))
    return p
end
"""
    bellow!(p::Path, endpoint::Point, l, r)

Extend Path `p` to `endpoint` using a bellow of bend radius `r`
such that the final total path length will equal `l`.
"""
bellow!(p::Path, endpoint::Point, l, r) =
    append!(p, bellow(transformappend(p, endpoint), l - pathlength(p), r, style1(p)))

const launchdefaults = Dict([
    (:extround, 5.0),
    (:trace0, 300.0),
    (:trace1, 10.0),
    (:gap0, 150.0),
    (:gap1, 6.0),
    (:flatlen, 250.0),
    (:taperlen, 250.0)
])

"""
    launch!(p::Path; kwargs...)

Add a coplanar-waveguide "launcher" structure to `p`, with a taper, pad, and open termination.

If `p` is empty, start the path with a launcher. This moves `p0(p)` backward by the pad gap
`gap0` to make room for the open termination, so that the pad metal starts at the original `p0(p)`.

If `p` is not empty, terminate with a launcher. This extends the path by `taperlen + flatlen + gap0`,
with the last `gap0` being the open termination past the pad metal.

This method exists mainly for use in demonstrations. The launcher design is not optimized
for microwave properties.

Keywords:

  - `extround = 5.0μm`: Rounding of the "back" of the pad and external ground plane "behind" the launcher
  - `trace0 = 300.0μm`: Trace width of the pad
  - `trace1 = 10.0μm`: Trace width of the launched CPW
  - `gap0 = 150.0μm`: Gap width of the pad
  - `gap1 = 6.0μm`: Gap width of the final CPW
  - `flatlen = 250.0μm`: Length of the pad
  - `taperlen = 250.0μm`: Length of the taper between pad and launched CPW

Returns the launched CPW style `SimpleCPW(trace1, gap1)`.
"""
launch!(p::Path{<:Real}; kwargs...) = _launch!(p; launchdefaults..., kwargs...)

function launch!(p::Path{T}; kwargs...) where {T <: Length}
    u = DeviceLayout.onemicron(T)
    return _launch!(
        p;
        Dict(zip(keys(launchdefaults), collect(values(launchdefaults)) * u))...,
        kwargs...
    )
end

function _launch!(p::Path{T}; kwargs...) where {T <: Coordinate}
    d = Dict{Symbol, T}(kwargs)
    extround = d[:extround]
    trace0, trace1 = d[:trace0], d[:trace1]
    gap0, gap1 = d[:gap0], d[:gap1]
    flatlen, taperlen = d[:flatlen], d[:taperlen]

    y = isempty(p)
    s2 = CPW(trace0, gap0)

    u, v = ifelse(y, (trace0, trace1), (trace1, trace0))
    w, x = ifelse(y, (gap0, gap1), (gap1, gap0))
    s3 = TaperCPW(u, w, v, x)

    if y
        args = (flatlen, taperlen)
        styles = (s2, s3)
    else
        args = (taperlen, flatlen)
        styles = (s3, s2)
    end

    for (a, b) in zip(args, styles)
        !iszero(a) && straight!(p, a, b)
    end

    terminate!(p; rounding=extround, initial=y)

    return CPW(trace1, gap1)
end

"""
    split(n::Node, x::Coordinate)
    split(n::Node, x::AbstractVector{<:Coordinate}; issorted=false)

Splits a path node at position(s) `x` along the segment, returning a path.
If `issorted`, don't sort `x` first (otherwise required for this to work).

A useful idiom, splitting and splicing back into a path:
splice!(path, i, split(path[i], x))
"""
function split(n::Node, x::Coordinate)
    seg1, seg2, sty1, sty2 = split(segment(n), style(n), x)

    n1 = Node(seg1, sty1)
    n2 = Node(seg2, sty2)
    n1.prev = n.prev
    n1.next = n2
    n2.prev = n1
    n2.next = n.next

    return Path([n1, n2])
end

function split(n::Node, x::AbstractVector{<:Coordinate}; issorted=false)
    isempty(x) && return Path([n])
    sortedx = issorted ? x : sort(x)

    i = 2
    L = first(sortedx)
    path = split(n, L)
    for pos in view(sortedx, (firstindex(sortedx) + 1):lastindex(sortedx))
        splice!(path, i, split(path[i], pos - L); reconcile=false)
        L = pos
        i += 1
    end
    reconcile!(path)
    return path
end

function split(seg::Segment, sty::Style, x)
    return (split(seg, x)..., split(sty, x)...)
end

function split(seg::ContinuousSegment, x)
    if !(zero(x) <= x <= pathlength(seg))
        throw(ArgumentError("x must be between 0 and pathlength(seg)"))
    end
    return _split(seg, x)
end

function split(sty::ContinuousStyle, x)
    return _split(sty, x)
end

function _split(sty::Style, x)
    s1, s2 = pin(sty; stop=x), pin(sty; start=x)
    undecorate!(s1, x)  # don't duplicate attachments at the split point!
    return s1, s2
end

function _split(sty::CompoundStyle, x, tag1, tag2)
    return pin(sty; stop=x, tag=tag1), pin(sty; start=x, tag=tag2)
end

"""
    place!(cs::CoordinateSystem, p::Path, metadata=p.metadata)

Place a reference to `p` in `cs` and set metadata to `metadata`.
"""
function DeviceLayout.place!(cs::CoordinateSystem, p::Path, metadata::Meta=p.metadata)
    p.metadata = metadata
    return addref!(cs, p)
end

"""
    halo(pa::Path, outer_delta, inner_delta; only_layers=[], ignore_layers=[])

Return a `Path` forming the halo of `pa`, equivalent to offsetting the geometry by `outer_delta`, then subtracting the offset by `inner_delta` if it is not `nothing`.

Extends the start and/or end by `outer_delta` when the halo has nonzero extent at the endpoints.
The halos of overlays at the start and end, including those inside the compound style of a
simplified segment, are extended in the same way, with the overlays' metadata.
Each segment's style is the halo style of the original segment. `inner_delta` is not supported
for paths with sharp corners (`corner!` with `Paths.SimpleTraceCorner`). If `pa` ends in a
corner turning by more than 90°, the halo reaches `outer_delta * (tan(|α|/2) - 1)` past the
offset of the end.

For the segments of the `Path` and any attached references,
any entities in layers in `ignore_layers` will be skipped. Note that even if the segments
are ignored, attachments may not be.
If `only_layers` is not empty, only those layers will be used to generate the halo.
Layers for inclusion and exclusion can be provided as layer name `Symbol`s, in which case
only the layer name needs to be matched, or as full `DeviceLayout.Meta` objects, in which case all
metadata fields (e.g., index and level for `SemanticMeta`) must match.

Returns a Path.
"""
function halo(
    pa::Path{T},
    outer_delta,
    inner_delta;
    only_layers=[],
    ignore_layers=[],
    memoized_halos=Dict{GeometryStructure, GeometryStructure}()
) where {T}
    haskey(memoized_halos, pa) && return memoized_halos[pa]
    if isempty(pa)
        halopath = deepcopy(pa)
        halopath.name = uniquename("halo" * name(pa))
        memoized_halos[pa] = halopath
        return halopath
    end
    # check if path's halo should be excluded
    inclusion = DeviceLayout.layer_inclusion(only_layers, ignore_layers)
    exclude = !inclusion(pa.metadata)
    # Throw before `handle_generic_tapers!` modifies `pa`
    !exclude &&
        !isnothing(inner_delta) &&
        any(node -> undecorated(node.sty) isa SimpleTraceCorner, pa) &&
        throw(corner_ring_error())
    taper_inds = handle_generic_tapers!(pa)

    # If the halo has nonzero extent at the start, extend it before the start
    cap0 = halo_cap(pa[1], zero(outer_delta), outer_delta, inner_delta)
    overlay_caps0 = overlay_halo_caps(
        pa[1],
        zero(outer_delta),
        true,
        outer_delta,
        inner_delta,
        inclusion
    )
    overlay_caps1 = overlay_halo_caps(
        pa[end],
        pathlength(pa[end]),
        false,
        outer_delta,
        inner_delta,
        inclusion
    )
    p0 = (
        (exclude || isnothing(cap0)) && isempty(overlay_caps0) ? pa.p0 :
        pa.p0 - Point{T}(outer_delta * cos(pa.α0), outer_delta * sin(pa.α0))
    )

    halopath = Path(p0, α0=pa.α0, metadata=pa.metadata, name=uniquename("halo" * name(pa)))

    if exclude # path metadata is excluded, but still compute halos of path's decorations
        # compute halos of decorations
        cs = DeviceLayout.CoordinateSystem{T}(uniquename("halo" * name(pa)))
        cs.refs =
            halo.(
                refs(pa),
                outer_delta,
                inner_delta,
                only_layers=only_layers,
                ignore_layers=ignore_layers,
                memoized_halos=memoized_halos
            )
        for (len, sty, meta) in overlay_caps0
            cap_path = Path(p0, α0=pa.α0)
            straight!(cap_path, len, sty)
            place!(cs, cap_path, meta)
        end
        for (len, sty, meta) in overlay_caps1
            cap_path = Path(p1(pa[end].seg), α0=α1(pa[end].seg))
            straight!(cap_path, len, sty)
            place!(cs, cap_path, meta)
        end

        # return a path, to preserve type
        halopath = Path(zero(pa.p0), metadata=pa.metadata)
        straight!(halopath, zero(outer_delta), Paths.NoRender())
        attach!(halopath, sref(cs), zero(pa.p0[1]))

        restore_generic_tapers!(pa, taper_inds)
        return halopath
    end

    halo_cap!(halopath, cap0, overlay_caps0)

    # Create the halo of each original path segment
    dup_path = deepcopy(pa)
    reconcile!(dup_path)
    for node in dup_path
        # Set the style to the halo style
        # Convert any NoRender halo to ContinuousStyle or DiscreteStyle as appropriate
        node.sty = if before_terminal_corner(node)
            SimpleNoRender(2 * (extent(node.sty) + outer_delta), virtual=true)
        elseif node.sty isa DiscreteStyle
            convert(
                DiscreteStyle,
                halo(
                    node.sty,
                    outer_delta,
                    inner_delta,
                    only_layers=only_layers,
                    ignore_layers=ignore_layers,
                    memoized_halos=memoized_halos
                )
            )
        else
            convert(
                ContinuousStyle,
                halo(
                    node.sty,
                    outer_delta,
                    inner_delta,
                    only_layers=only_layers,
                    ignore_layers=ignore_layers,
                    memoized_halos=memoized_halos
                )
            )
        end
    end
    append!(halopath, dup_path)

    # If the halo has nonzero extent at the end, add termination to halo
    cap1 = halo_cap(pa[end], pathlength(pa[end]), outer_delta, inner_delta)

    restore_generic_tapers!(pa, taper_inds)

    halo_cap!(halopath, cap1, overlay_caps1)
    memoized_halos[pa] = halopath
    return halopath
end

# Extend `halopath` by `cap`, the extension `halo_cap` gives for its own style, overlaid with
# the extensions `overlay_caps` of its overlays. All of these have the same length.
function halo_cap!(halopath::Path, cap, overlay_caps)
    isnothing(cap) && isempty(overlay_caps) && return halopath
    len, sty = isnothing(cap) ? (first(first(overlay_caps)), Paths.NoRender()) : cap
    straight!(halopath, len, sty)
    for (_, oversty, meta) in overlay_caps
        overlay!(halopath, oversty, meta)
    end
    return halopath
end

# Extensions of the halo past `node` at `t`, its start (`initial`) or end, for each overlay drawn
# there whose metadata `inclusion` accepts, as `(length, style, metadata)`. Overlays render
# without neighbors, so their halos get these extensions only from the path's halo.
function overlay_halo_caps(
    node::Paths.Node{T},
    t,
    initial,
    outer_delta,
    inner_delta,
    inclusion
) where {T}
    caps = Tuple{T, Style, DeviceLayout.Meta}[]
    _overlay_halo_caps!(
        caps,
        node.seg,
        node.sty,
        t,
        initial,
        outer_delta,
        inner_delta,
        inclusion
    )
    return caps
end

# Overlays can be nested in the base style or the overlays of an `OverlayStyle`, or in the
# substyle of a compound style at `t`
function _overlay_halo_caps!(
    caps,
    seg::Segment{T},
    sty,
    t,
    initial,
    outer_delta,
    inner_delta,
    inclusion
) where {T}
    sty = without_attachments(sty)
    if sty isa AbstractCompoundStyle
        substy, t_into = substyle_at(sty, t, initial)
        # `seg` stays whole: `halo_cap` uses the segment only for corners, which aren't compound
        return _overlay_halo_caps!(
            caps,
            seg,
            substy,
            t_into,
            initial,
            outer_delta,
            inner_delta,
            inclusion
        )
    end
    sty isa OverlayStyle || return caps
    _overlay_halo_caps!(caps, seg, sty.s, t, initial, outer_delta, inner_delta, inclusion)
    for (oversty, meta) in zip(sty.overlay, sty.overlay_metadata)
        if inclusion(meta)
            cap = halo_cap(Node{T}(seg, oversty), t, outer_delta, inner_delta)
            isnothing(cap) || push!(caps, (cap..., meta))
        end
        _overlay_halo_caps!(
            caps,
            seg,
            oversty,
            t,
            initial,
            outer_delta,
            inner_delta,
            inclusion
        )
    end
    return caps
end

function halo(node::Paths.Node{T}, outer_delta, inner_delta=nothing; kwargs...) where {T}
    if node.seg isa Corner
        # Without neighbors to reconcile against, the corner's extent comes from the original
        seg = copy(node.seg)
        seg.extent += outer_delta
        halonode = Node{T}(seg, halo(node.sty, outer_delta, inner_delta; kwargs...))
        node.next === node || return [halonode]
        cap1 = halo_cap(node, pathlength(node.seg), outer_delta, inner_delta)
        isnothing(cap1) && return [halonode]
        # Start where the halo's corner ends
        w = seg.extent * tan(abs(seg.α) / 2)
        post_halo = Path(p1(seg) + Point{T}(w * cos(α1(seg)), w * sin(α1(seg))), α0=α1(seg))
        straight!(post_halo, cap1[1] - w, cap1[2])
        return [halonode, elements(post_halo)...]
    end
    halosty = if before_terminal_corner(node)
        SimpleNoRender(2 * (extent(node.sty) + outer_delta), virtual=true)
    elseif node.sty isa DiscreteStyle
        convert(DiscreteStyle, halo(node.sty, outer_delta, inner_delta; kwargs...))
    else
        convert(ContinuousStyle, halo(node.sty, outer_delta, inner_delta; kwargs...))
    end
    # Add front/back halos if necessary
    cap0 = halo_cap(node, zero(outer_delta), outer_delta, inner_delta)
    pre_halo_start = (
        isnothing(cap0) ? p0(node.seg) :
        p0(node.seg) -
        Point{T}(outer_delta * cos(α0(node.seg)), outer_delta * sin(α0(node.seg)))
    )
    pre_halo = Path(pre_halo_start, α0=α0(node.seg))
    post_halo = Path(p1(node.seg), α0=α1(node.seg))
    if node.prev === node && !isnothing(cap0)
        straight!(pre_halo, cap0...)
    end
    if node.next === node
        cap1 = halo_cap(node, pathlength(node.seg), outer_delta, inner_delta)
        isnothing(cap1) || straight!(post_halo, cap1...)
    end
    halonode = Node{T}(node.seg, halosty)
    reconcilefields!(halonode)
    return [elements(pre_halo)..., halonode, elements(post_halo)...]
end

# Length and style of the halo's extension past `node` at `t` (its start or end), or
# `nothing` if the halo needs none. A taper from zero width still gets an extension.
function halo_cap(node::Paths.Node, t, outer_delta, inner_delta)
    if node.seg isa Corner
        # With no offset, the halo's corner already reaches the end
        (corner_has_cap(node) && outer_delta > zero(outer_delta)) || return nothing
        ext = node.seg.extent
        return (
            ext * tan(abs(node.seg.α) / 2) + outer_delta,
            Paths.SimpleTrace(2 * (ext + outer_delta))
        )
    end
    ext = extent(node.sty, t)
    if iszero(ext)
        halosty = halo(undecorated(node.sty), outer_delta, inner_delta)
        iszero(extent(halosty, t)) && return nothing
    end
    isnothing(inner_delta) && return outer_delta, Paths.SimpleTrace(2 * (ext + outer_delta))
    return outer_delta, Paths.SimpleCPW(2 * (ext + inner_delta), outer_delta - inner_delta)
end

# Whether the halo of a path ending in the corner `node` needs an extension. The path ends
# `ext * tan(|α|/2)` past the corner point. The halo's corner reaches
# `(ext + outer_delta) * tan(|α|/2)`, far enough when |α| ≥ 90°. For |α| > 90° that is
# `outer_delta * (tan(|α|/2) - 1)` too far, but no `Path` style gives the exact end.
corner_has_cap(node::Paths.Node) =
    undecorated(node.sty) isa SimpleTraceCorner && abs(node.seg.α) < 90°

# Whether `node` is the piece `corner!` leaves before a path's final corner, when that corner
# gets an extension. On the inside of the turn, a halo for the piece would reach past the
# extension's end; the corner's halo covers the piece without it.
function before_terminal_corner(node::Paths.Node)
    corner = node.next
    return corner !== node &&
           corner.next === corner &&
           corner.seg isa Corner &&
           node.sty isa SimpleNoRender &&
           corner_has_cap(corner)
end

corner_ring_error() = ArgumentError(
    "`halo` with an `inner_delta` is not supported for paths with sharp corners (`Paths.SimpleTraceCorner`). Use `turn!` instead of `corner!`, or take the difference of the halos for `outer_delta` and `inner_delta`."
)

"""
    halo(sty::Paths.Style, outer_delta, inner_delta=nothing; kwargs...)

Return a `Trace` or `CPW` style covering the extent of `sty` from an offset of `inner_delta` to `outer_delta`.

A `SimpleTraceCorner` is its own halo: its extent comes from the previous segment's halo style.
"""
function halo(sty::Union{TaperTrace, TaperCPW}, outer_delta, inner_delta=nothing; kwargs...)
    iszero(extent(sty, zero(outer_delta))) &&
        iszero(extent(sty, sty.length)) &&
        return Paths.NoRender()
    if isnothing(inner_delta)
        return _withlength!(
            Paths.TaperTrace(
                2 * (extent(sty, zero(outer_delta)) + outer_delta),
                2 * (extent(sty, sty.length) + outer_delta)
            ),
            sty.length
        )
    end
    return _withlength!(
        Paths.TaperCPW(
            2 * (extent(sty, zero(outer_delta)) + inner_delta),
            outer_delta - inner_delta,
            2 * (extent(sty, sty.length) + inner_delta),
            outer_delta - inner_delta
        ),
        sty.length
    )
end

function halo(
    sty::Union{
        SimpleTrace,
        SimpleCPW,
        TraceTermination,
        CPWOpenTermination,
        CPWShortTermination,
        SimpleNoRender
    },
    outer_delta,
    inner_delta=nothing;
    kwargs...
)
    iszero(extent(sty, zero(outer_delta))) && return Paths.NoRender()
    isnothing(inner_delta) && return Paths.SimpleTrace(2 * (extent(sty) + outer_delta))
    return Paths.SimpleCPW(2 * (extent(sty) + inner_delta), outer_delta - inner_delta)
end

function halo(sty::Style, outer_delta, inner_delta=nothing; kwargs...)
    isnothing(inner_delta) && return Paths.Trace(t -> 2 * (extent(sty, t) + outer_delta))
    return Paths.CPW(
        t -> 2 * (extent(sty, t) + inner_delta),
        t -> outer_delta - inner_delta
    )
end

# The corner's extent is reconciled from the previous node's halo style
function halo(sty::SimpleTraceCorner, outer_delta, inner_delta=nothing; kwargs...)
    isnothing(inner_delta) || throw(corner_ring_error())
    return sty
end

halo(
    sty::Union{NoRender, NoRenderContinuous, NoRenderDiscrete},
    outer_delta,
    inner_delta=nothing;
    kwargs...
) = sty

# All compound styles should be taken style-by-style rather than falling back to generic
function halo(sty::AbstractCompoundStyle, outer_delta, inner_delta=nothing; kwargs...)
    newsty = copy(sty)
    newsty.styles .= halo.(newsty.styles, Ref(outer_delta), Ref(inner_delta); kwargs...)
    return newsty
end

function halo(sty::DecoratedStyle, outer_delta, inner_delta=nothing; kwargs...)
    undec = halo(sty.s, outer_delta, inner_delta; kwargs...)
    return DecoratedStyle(
        undec,
        sty.ts,
        sty.dirs,
        Vector{GeometryReference}(halo.(sty.refs, outer_delta, inner_delta; kwargs...))
    )
end

function halo(
    sty::OverlayStyle,
    outer_delta,
    inner_delta=nothing;
    only_layers=[],
    ignore_layers=[],
    kwargs...
)
    idx =
        DeviceLayout.layer_included.(
            sty.overlay_metadata,
            Ref(only_layers),
            Ref(ignore_layers)
        ) # Attachments to ignored layers will be lost
    # (e.g., overlay is AbstractCompoundStyle with attachment)
    return OverlayStyle(
        halo(sty.s, outer_delta, inner_delta; only_layers, ignore_layers, kwargs...),
        halo.(
            sty.overlay[idx],
            Ref(outer_delta),
            Ref(inner_delta);
            only_layers,
            ignore_layers,
            kwargs...
        ),
        sty.overlay_metadata[idx]
    )
end

end
