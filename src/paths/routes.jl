"""
    abstract type RouteRule

Controls how a `Route` is turned into a `Path`.

A `RouteRule` may contain parameters or be used only for dispatch. It should implement one
of the following two methods:

```
_route!(p::Path, p1::Point, α1, rule::MyRouteRule, sty, waypoints, waydirs)
_route_leg!(p::Path, next::Point, nextdir, rule::MyRouteRule,
    sty::Paths.Style=Paths.nextstyle(p))
```

It may also implement

```
reconcile!(path::Path, endpoint::Point,
    end_direction, rule::RouteRule, waypoints, waydirs; initialize_waydirs)
```

If only `_route_leg!` is implemented, then a `Path` drawn from `r::Route` with `MyRouteRule`
will first call `reconcile!` to validate constraints and insert waypoints if necessary. (The
default implementation of `reconcile!` does nothing.) The `Path` will then be routed
waypoint-to-waypoint such that the path starts at `r.p0`, passes through each
point in `r.waypoints` in order, and then ends at `r.p1`. Alternatively,
`_route!` can be implemented to use `r.waypoints` and/or `r.waydirs` all at once as desired.
"""
abstract type RouteRule end

"""
    Base.@kwdef struct StraightAnd90 <: RouteRule
        min_bend_radius = 200μm
        max_bend_radius = Inf*μm
    end
    StraightAnd90(r) = StraightAnd90(min_bend_radius=r, max_bend_radius=r)

Specifies rules for routing from one point to another using straight segments and 90° bends.

Each bend uses the largest feasible radius consistent with `min_bend_radius` and `max_bend_radius`.

If used in a route with waypoints, the route's straight segments pass through the waypoints
(or a turn begins or ends at a waypoint). In particular, waypoints do not specify
"corners" where straight segments would intersect given zero turn radius. They only constrain
where a straight segment would pass through, which then determines the placement and
direction of bends.

Can be used with no `waydirs` if each waypoint is reachable from the previous with at most a single
turn (with straight segments on either side as needed), since the current direction and next
waypoint uniquely determine the bend position and direction of a single-bend route. If `waydirs`
are provided, then each must either

  - match the feasible single-bend leg's direction at the corresponding waypoint, or
  - match the direction at the previous waypoint, in which case two opposite turns will be used
    such that the route passes through the midpoint between waypoints.

If `waydirs` or the final direction do not support a feasible route, an error will be thrown with
a message containing `Could not automatically route to destination with the correct arrival angle`.

The endpoint is treated as another waypoint that always has a direction, so it can be reached in
one turn or two opposite turns from the last waypoint.
"""
Base.@kwdef struct StraightAnd90 <: RouteRule
    min_bend_radius = 200μm
    max_bend_radius = Inf * μm
end
StraightAnd90(r) = StraightAnd90(min_bend_radius=r, max_bend_radius=r)

"""
    Base.@kwdef struct StraightAnd45 <: RouteRule
        min_bend_radius = 200μm
        max_bend_radius = Inf*μm
    end
    StraightAnd45(r) = StraightAnd45(min_bend_radius=r, max_bend_radius=r)

Specifies rules for routing from one point to another using using straight segments and 45° bends.

Each bend uses the largest feasible radius consistent with `min_bend_radius` and `max_bend_radius`.

If used in a route with waypoints, the route's straight segments pass through the waypoints
(or a turn begins or ends at a waypoint). In particular, waypoints do not specify
"corners" where straight segments would intersect given zero turn radius. They only constrain
where a straight segment would pass through, which then determines the placement and
direction of bends.

Can be used with no `waydirs` if each waypoint is reachable from the previous with at most a single
turn (with straight segments on either side as needed), since the current direction and next
waypoint uniquely determine the bend position and direction of a single-bend route. If `waydirs`
are provided, then each must either

  - match the feasible single-bend leg's direction at the corresponding waypoint,
  - differ from the current direction by ±90°, in which case two turns are used, such that the
    route takes the shortest path consistent with radius constraints,
  - match the direction at the previous waypoint, in which case two opposite turns will be used
    such that the route passes through the midpoint between waypoints.

If `waydirs` or the final direction do not support a feasible route, an error will be thrown with
a message containing `Could not automatically route to destination with the correct arrival angle`.

The endpoint is treated as another waypoint that always has a direction, so it can be reached in
one or two turns from the last waypoint.
"""
Base.@kwdef struct StraightAnd45 <: RouteRule
    min_bend_radius = 200μm
    max_bend_radius = Inf * μm
end
StraightAnd45(r) = StraightAnd45(min_bend_radius=r, max_bend_radius=r)

"""
    struct DubinsRouting{T <: Coordinate} <: RouteRule
        bend_radius::T
    end
    DubinsRouting(bend_radius)

Specifies rules for routing from one point to another along the shortest forward path made of
straight segments and circular turns of radius `bend_radius`.

Any start and end positions and directions can be connected. Each leg is the shortest of the
six classical Dubins paths (Dubins, 1957): `LSL`, `RSR`, `LSR`, `RSL`, `RLR`, or `LRL`, where
`L` and `R` are left and right turns with radius `bend_radius` and `S` is a straight segment.
Zero-length segments are omitted. Since every turn uses exactly `bend_radius`, this is the
shortest path that never reverses and never turns more sharply than `bend_radius`.

The path has a continuous direction, but its curvature jumps between straight segments and
turns. Routing ignores obstacles. Endpoints that are close together or behind one another can
produce loops of up to a full circle, and a route may cross itself.

Waypoints require `waydirs`, since there is no unique shortest direction through a waypoint.
If `waydirs` are missing, an error is logged and a best-effort route is drawn.
"""
struct DubinsRouting{T <: Coordinate} <: RouteRule
    bend_radius::T
    function DubinsRouting{T}(bend_radius) where {T <: Coordinate}
        (isfinite(bend_radius) && bend_radius > zero(bend_radius)) ||
            throw(ArgumentError("DubinsRouting bend radius must be finite and positive."))
        return new{T}(bend_radius)
    end
end
DubinsRouting(bend_radius::T) where {T <: Coordinate} = DubinsRouting{T}(bend_radius)

"""
    Base.@kwdef struct BSplineRouting <: RouteRule
        endpoints_speed = 2500μm
        auto_speed = false
        endpoints_curvature = nothing
        auto_curvature = false
    end

Specifies rules for routing from one point to another using BSplines. Ignores `waydirs`.

Routes using this rule create a BSpline interpolation, similar to calling [`Paths.bspline!`](@ref) with
the supplied keyword arguments.

The `endpoints_speed` is "how fast" the interpolation leaves and enters its endpoints. Higher
speed means that the start and end directions are maintained over a longer distance.

If `auto_speed` is `true`, then `endpoints_speed` is ignored. Instead, the
endpoint speeds are optimized to make curvature changes gradual as possible
(minimizing the integrated square of the curvature derivative with respect
to arclength).

If `endpoints_curvature` (dimensions of inverse length) is specified, then
additional waypoints are placed so that the curvature at the endpoints is equal to
`endpoints_curvature`.

If `auto_curvature` is specified, then `endpoints_curvature` is ignored.
Instead, zero curvature is used. Note that `bspline!` in this case uses
the ending curvature of the previous segment if it exists, but a `Route`
does not have any previous segments.

`endpoints_speed` and `endpoints_curvature` can also be provided as 2-element
iterables to specify initial and final boundary conditions separately.
"""
Base.@kwdef struct BSplineRouting <: RouteRule
    endpoints_speed = 2500μm
    auto_speed = false
    endpoints_curvature = nothing
    auto_curvature = false
end

"""
    CompoundRouteRule <: RouteRule
    CompoundRouteRule(rules::Vector{RouteRule}, leg_lengths::Vector{Int}=ones(Int, length(rules)))

Specifies a sequence of rules for routing from one point to another, where `rules[i]` is used
to route through the next `leg_lengths[i]` waypoints and/or endpoint.

!!! warning "Deprecated"

    `CompoundRouteRule` is deprecated and will be removed in DeviceLayout.jl 2.0. Call
    `route!` once per leg with that leg's rule and style, or use
    [`Paths.SingleChannelRouting`](@ref) for different behavior on different legs.
"""
struct CompoundRouteRule <: RouteRule
    rules::Vector{RouteRule}
    leg_lengths::Vector{Int}
    function CompoundRouteRule(rules, leg_lengths)
        Base.depwarn(
            "`CompoundRouteRule` is deprecated and will be removed in DeviceLayout.jl 2.0. " *
            "Call `route!` once per leg with that leg's rule and style, or use " *
            "`SingleChannelRouting` for different behavior on different legs.",
            :CompoundRouteRule
        )
        return new(rules, leg_lengths)
    end
end
CompoundRouteRule(rules::Vector{RouteRule}) =
    CompoundRouteRule(rules, ones(Int, length(rules)))

"""
    mutable struct Route{S<:Coordinate, R <: RouteRule}
    Route(rule, startpoint::Point{S}, endpoint::Point, start_direction, end_direction; waypoints=Point{S}[], waydirs=[])
    Route(rule, path0::Path, endpoint::Point, end_direction)

A `Route` implicitly defines a `Path` between two points with given start and end directions.

Use `Path(r::Route, sty::Paths.Style)` to create the explicit path.

Contains a `RouteRule` to determine how the `Path` should be drawn.

May contain `waypoints` and `waydirs` that additionally constrain the route. The `RouteRule`
determines how these are handled, by default routing waypoint-to-waypoint such that the path
starts at `p0`, passes through each point in `waypoints` in order, and then ends at `p1`.

If `waydirs` is not `nothing`, it should have the same length as `waypoints`. If `waydirs`
is provided and is not ignored by the `RouteRule` (check the specific rule documentation),
then `waypoints[i]` will be reached with the path pointing along `waydirs[i]`.
"""
mutable struct Route{S <: Coordinate, R <: RouteRule}
    rule::R
    p0::Point{S}
    p1::Point{S}
    α0::typeof(1.0°)
    α1::typeof(1.0°)
    waypoints::Vector{Point{S}}
    waydirs::Vector{typeof(1.0°)}
end
Route(
    rule,
    startpoint::Point{S},
    endpoint::Point,
    start_direction,
    end_direction;
    waypoints=Point{S}[],
    waydirs=[]
) where {S} = Route{float(S), typeof(rule)}(
    rule,
    startpoint,
    endpoint,
    start_direction,
    end_direction,
    waypoints,
    waydirs
)

Route(rule, path0::Path, endpoint::Point, end_direction; kwargs...) =
    Route(rule, p1(path0), endpoint, α1(path0), end_direction; kwargs...)

@inline Base.eltype(::Route{T}) where {T} = T
@inline Base.eltype(::Type{<:Route{T}}) where {T} = T

function show(io::IO, r::Route)
    print(io, "Route from ", r.p0, " @ ", r.α0, " to ", r.p1, " @ ", r.α1)
    print(io, " with rule ", nameof(typeof(r.rule)))
    nwp = length(r.waypoints)
    nwp > 0 && print(io, " via ", nwp, nwp == 1 ? " waypoint" : " waypoints")
    return nothing
end

function _show_route_rule(io::IO, rule::RouteRule)
    print(io, nameof(typeof(rule)), "(")
    for (i, field) in enumerate(fieldnames(typeof(rule)))
        i > 1 && print(io, ", ")
        print(io, field, "=")
        show(io, getfield(rule, field))
    end
    return print(io, ")")
end

function _show_route_values(io::IO, values)
    print(io, "[")
    maxitems = get(io, :limit, false)::Bool ? 20 : length(values)
    shown =
        length(values) <= maxitems ? eachindex(values) :
        Iterators.flatten((
            1:(maxitems ÷ 2),
            (length(values) - maxitems ÷ 2 + 1):length(values)
        ))
    lastidx = 0
    for i in shown
        i > firstindex(values) && print(io, ", ")
        i > lastidx + 1 && print(io, "…, ")
        show(io, values[i])
        lastidx = i
    end
    return print(io, "]")
end

function show(io::IO, ::MIME"text/plain", r::Route)
    show(io, r)
    print(io, "\n  rule: ")
    _show_route_rule(io, r.rule)
    print(io, "\n  waypoints: ")
    _show_route_values(io, r.waypoints)
    print(io, "\n  waydirs: ")
    return _show_route_values(io, r.waydirs)
end

"""
    p0(r::Route)

First point of a route, returns `r.p0`.
"""
p0(r) = r.p0
"""
    p1(r::Route)

Last point of a route, returns `r.p1`.
"""
p1(r) = r.p1
"""
    α0(r::Route)

First angle of a route, returns `r.α0`.
"""
α0(r) = r.α0
"""
    α1(r::Route)

Last angle of a route, returns `r.α1`.
"""
α1(r) = r.α1

"""
    reconcile!(path::Path, endpoint::Point, end_direction, rule::RouteRule, waypoints, waydirs;
        initialize_waydirs = false)

Ensure that `path` can be routed to `endpoint` at `end_direction` using `rule, waypoints, waydirs`, or log an error.

Does nothing for a generic `RouteRule`. Subtypes of `RouteRule` may implement specialized methods
to do their own validation when `route!` is called.

May insert inferred constraints to `waypoints` and `waydirs` to allow the path to be drawn
leg-by-leg. For example, `reconcile!` with `rule::StraightAnd90`, no waypoints, and
`α1(path) == end_direction` will insert a waypoint halfway between `p1(path)` and `endpoint`,
allowing two successive `StraightAnd90` legs with opposite bends.
"""
function reconcile!(
    path::Path,
    endpoint::Point,
    end_direction,
    rule::RouteRule,
    waypoints,
    waydirs;
    initialize_waydirs=false
) end

function reconcile!(
    path::Path,
    endpoint::Point,
    end_direction,
    rule::StraightAnd90,
    waypoints,
    waydirs;
    initialize_waydirs=false
)
    α_bend = 90°
    startpoint = p1(path)
    startdir = α1(path)
    dα = uconvert(°, rem(end_direction - startdir, 360°, RoundNearest))

    isapprox((dα / α_bend), round(dα / α_bend), atol=1e-9) ||
        @error "StraightAnd90 routing can only be used with start and end vectors on the same 4-point compass" _group =
            :route

    i = 0
    while i < length(waypoints) + 1 # Waypoints may be added
        # otherwise this would be for (i, nextpoint) in enumerate([waypoints..., endpoint])
        i = i + 1
        nextpoint = (i > length(waypoints) ? endpoint : waypoints[i])
        dx = nextpoint.x - startpoint.x
        dy = nextpoint.y - startpoint.y

        # decompose into parallel and perpendicular shifts
        # use sincosd (or sincospi) to make sure (e.g.) cos(pi/2) is exactly 0
        dir_y, dir_x = sincosd(uconvert(°, startdir))
        par = dx * dir_x + dy * dir_y
        perp = -dx * dir_y + dy * dir_x # perp > 0 requires +90° turn

        par >= zero(par) ||
            @error "StraightAnd90 routing cannot go backwards from $startpoint to $nextpoint. Try adding intermediate points." _group =
                :route

        sgn = isapprox(perp, zero(dx), atol=1e-6 * oneunit(dx)) ? 0 : sign(perp)

        sgn == 0 ||
            (
                (abs(perp) >= rule.min_bend_radius || (abs(perp) ≈ rule.min_bend_radius)) &&
                (par >= rule.min_bend_radius || par ≈ rule.min_bend_radius)
            ) ||
            @error "Required bend between $startpoint and $nextpoint is too sharp for single segment of StraightAnd90 routing" _group =
                :route

        dα_01 = sgn * α_bend
        nextdir = startdir + dα_01 # direction after next turn
        nextdir_target = (i > length(waydirs) ? end_direction : waydirs[i])
        # If waydirs are uninitialized, we need to assume a single turn (except to endpoint)
        if i <= length(waydirs) && initialize_waydirs
            waydirs[i] = nextdir
            # Otherwise, this is the endpoint or waydirs are initialized
            # If this is a snake, try to insert a waypoint
            # Except if we're also already inline (sgn == 0)
        elseif isapprox_angle(nextdir_target, startdir) && sgn != 0
            # Add an intermediate waypoint to snake to endpoint
            abs(perp) >= 2 * rule.min_bend_radius && par >= 2 * rule.min_bend_radius ||
                @error "Required bend between $startpoint and $((startpoint + nextpoint)/2) is too sharp for single segment of StraightAnd90 routing" _group =
                    :route
            nextpoint = (startpoint + nextpoint) / 2
            insert!(waypoints, i, nextpoint)
            insert!(waydirs, i, nextdir)
        end

        startpoint = nextpoint
        startdir = nextdir
    end
end

function reconcile!(
    path::Path,
    endpoint::Point,
    end_direction,
    rule::StraightAnd45,
    waypoints,
    waydirs;
    initialize_waydirs=false
)
    α_bend = 45°
    startpoint = p1(path)
    startdir = α1(path)
    dα = uconvert(°, rem(end_direction - startdir, 360°, RoundNearest))

    isapprox((dα / α_bend), round(dα / α_bend), atol=1e-9) ||
        @error "StraightAnd45 routing can only be used with start and end vectors on the same 8-point compass" _group =
            :route

    i = 0
    while i < length(waypoints) + 1 # Waypoints may be added
        # otherwise this would be for (i, nextpoint) in enumerate([waypoints..., endpoint])
        i = i + 1
        nextpoint = (i > length(waypoints) ? endpoint : waypoints[i])
        dx = nextpoint.x - startpoint.x
        dy = nextpoint.y - startpoint.y

        # decompose into parallel and perpendicular shifts
        # use sincosd (or sincospi) to make sure (e.g.) cos(pi/2) is exactly 0
        dir_y, dir_x = sincosd(uconvert(°, startdir))
        par = dx * dir_x + dy * dir_y
        perp = -dx * dir_y + dy * dir_x # perp > 0 requires +90° turn

        par >= zero(par) ||
            @error "StraightAnd45 routing cannot go backwards from $startpoint to $nextpoint. Try adding intermediate points." _group =
                :route

        sgn = isapprox(perp, zero(dx), atol=1e-6 * oneunit(dx)) ? 0 : sign(perp)
        dα_01 = sgn * α_bend
        nextdir = startdir + dα_01 # direction after next turn
        nextdir_target = (i > length(waydirs) ? end_direction : waydirs[i])
        # If waydirs are uninitialized, we need to assume a single turn (except to endpoint)
        if i <= length(waydirs) && initialize_waydirs
            waydirs[i] = nextdir
            if sgn != 0 # Check
                bend_r = max(
                    rule.min_bend_radius,
                    min(
                        rule.max_bend_radius,
                        abs(perp) / (1 - cos(α_bend)),
                        (abs(par) - abs(perp)) / tan(α_bend / 2)
                    )
                )
                d = bend_r * tan(α_bend / 2)

                d_diag = sqrt(2) * abs(perp) - d
                d_straight = abs(par) - abs(perp) - d
                d_diag > -1e-9 * oneunit(d) && d_straight > -1e-9 * oneunit(d) ||
                    @error "$nextpoint can't be reached from $startpoint with a 45° turn" _group =
                        :route
            end
            # Otherwise, this is the endpoint or waydirs are initialized
            # If this is a snake, try to insert a waypoint
            # Except if we're also already inline (sgn == 0)
        elseif isapprox_angle(nextdir_target, startdir) && sgn != 0
            # Check if snake is possible
            bend_r = max(
                rule.min_bend_radius,
                min(
                    rule.max_bend_radius,
                    abs(perp / 2) / (1 - cos(α_bend)),
                    (abs(par) - abs(perp)) / 2 / tan(α_bend / 2)
                )
            )
            d = bend_r * tan(α_bend / 2)

            d_diag = sqrt(2) * abs(perp / 2) - d
            d_straight = abs(par / 2) - abs(perp / 2) - d
            d_diag > -1e-9 * oneunit(d) && d_straight > -1e-9 * oneunit(d) ||
                @error "Next point can't be reached with a pair of opposite 45° turns" _group =
                    :route
            # Add an intermediate waypoint to snake to endpoint
            # Pushing to waypoints won't cause confusion because this is the last iteration
            nextpoint = (startpoint + nextpoint) / 2
            insert!(waypoints, i, nextpoint)
            insert!(waydirs, i, nextdir)
        elseif ( # If this is a double turn
            isapprox_angle(nextdir_target, startdir + 90°) ||
            isapprox_angle(nextdir_target, startdir - 90°)
        )
            # Check if double turn is possible
            (abs(perp) < rule.min_bend_radius || abs(par) < rule.min_bend_radius) &&
                @error "Next point can't be reached with a pair of 45° turns" _group =
                    :route
            bend_r =
                max(rule.min_bend_radius, min(abs(perp), abs(par), rule.max_bend_radius))

            d = bend_r / sqrt(2)

            p_45 = if abs(par) < abs(perp)
                startpoint + bend_r * Point(cos(nextdir_target), sin(nextdir_target))
            else
                nextpoint - bend_r * Point(cos(startdir), sin(startdir))
            end
            nextpoint = p_45 - sgn * bend_r * Point(-sin(nextdir), cos(nextdir))

            # Add an intermediate waypoint
            insert!(waypoints, i, nextpoint)
            insert!(waydirs, i, nextdir)
        end

        startpoint = nextpoint
        startdir = nextdir
    end
end

function reconcile!(
    path::Path,
    endpoint::Point,
    end_direction,
    rule::DubinsRouting,
    waypoints,
    waydirs;
    initialize_waydirs=false
)
    isempty(waypoints) && return
    if initialize_waydirs
        @error "DubinsRouting requires `waydirs` for waypoints. Using the direction between neighboring points instead." _group =
            :route
        # `waydirs` was allocated by `route!`, so filling it does not modify caller data
        pts = vcat([p1(path)], waypoints, [endpoint])
        for i in eachindex(waypoints)
            dp = pts[i + 2] - pts[i]
            waydirs[i] = atan(dp.y, dp.x)
        end
    elseif length(waydirs) != length(waypoints)
        @error "DubinsRouting requires one direction in `waydirs` for each waypoint." _group =
            :route
    end
end

"""
    Path(r::Route, sty)

The explicit `Path` defined by `r`, with style `sty`.
"""
function Path(r::Route, sty)
    path = Path(r.p0, α0=r.α0)
    route!(path, r.p1, r.α1, r.rule, sty; waypoints=r.waypoints, waydirs=r.waydirs)
    return path
end

"""
    function route!(path::Path{S}, p_end::Point, α_end, rule::RouteRule, sty=Paths.nextstyle(path);
                    waypoints=Point{S}[], waydirs=nothing, atol=1e-9 * DeviceLayout.onemicron(S)) where {S}

Extend `path` to `p_end` with arrival angle `α_end` according to `RouteRule`.

`waypoints` and `waydirs` can additionally constrain the route. The `RouteRule`
determines how these are handled, by default routing waypoint-to-waypoint such that the path
starts at `p0`, passes through each point in `waypoints` in order, and then ends at `p1`.

If `waydirs` is not `nothing`, it should have the same length as `waypoints`. If `waydirs`
is provided and is not ignored by the `RouteRule` (check the specific rule documentation),
then `waypoints[i]` will be reached with the path pointing along `waydirs[i]`.

The default implementation is

```
reconcile!(path, p_end, α_end, rule, waypoints, waydirs)
_route!(path, p_end, α_end, rule, sty, waypoints, waydirs)
```

followed by checking that the endpoint was successfully reached.
"""
function route!(
    path::Path{S},
    p_end::Point,
    α_end,
    rule::RouteRule,
    sty=Paths.nextstyle(path);
    waypoints=Point{S}[],
    waydirs=nothing,
    atol=1e-9 * DeviceLayout.onemicron(S)
) where {S}
    initialize_waydirs = (isnothing(waydirs) || isempty(waydirs))
    if initialize_waydirs
        waydirs = Vector{typeof(1.0°)}(undef, length(waypoints))
    end
    reconcile!(
        path,
        p_end,
        α_end,
        rule,
        waypoints,
        waydirs,
        initialize_waydirs=initialize_waydirs
    )
    _route!(path, p_end, α_end, rule, sty, waypoints, waydirs)
    isapprox_angle(α1(path), α_end) || @error """
                                                        Could not automatically route to destination with the correct arrival angle \
                                                        (got $(α1(path)) instead of $α_end). Try adding or adjusting waypoints.\
                                                        """ _group = :route
    pts = promote(p1(path), p_end)
    return isapprox(pts...; atol=atol) || @error """
                 Could not automatically route to destination with the correct arrival point \
                 (got $(p1(path)) instead of $p_end). Try adding or adjusting waypoints.\
                 """ _group = :route
end

"""
    function _route!(path::Path, p_end::Point, α_end, rule::RouteRule, sty, waypoints, waydirs)
        for (wp, wd) in zip(waypoints, waydirs)
            _route_leg!(path, wp, wd, rule, sty)
        end
        _route_leg!(path, p_end, α_end, rule, sty)
    end

Routing for a generic `RouteRule`, falling back to waypoint-to-waypoint routing.
"""
function _route!(path::Path, p_end::Point, α_end, rule::RouteRule, sty, waypoints, waydirs)
    for (wp, wd) in zip(waypoints, waydirs)
        _route_leg!(path, wp, wd, rule, sty)
    end
    return _route_leg!(path, p_end, α_end, rule, sty)
end

function _route!(
    path::Path,
    p_end::Point,
    α_end,
    rule::BSplineRouting,
    sty,
    waypoints,
    waydirs
)
    return bspline!(
        path,
        vcat(waypoints, [p_end]),
        α_end,
        sty,
        endpoints_speed=rule.endpoints_speed,
        auto_speed=rule.auto_speed,
        endpoints_curvature=rule.endpoints_curvature,
        auto_curvature=rule.auto_curvature
    )
end

function _route!(
    path::Path{S},
    p_end::Point,
    α_end,
    rule::DubinsRouting,
    sty,
    waypoints,
    waydirs
) where {S}
    # Solve every leg before drawing any, so a failure leaves the path untouched
    legs = DubinsSolution[]
    p, α = p1(path), α1(path)
    # Mismatched `waydirs` were reported by `reconcile!`; skip waypoints without directions
    m = min(length(waypoints), length(waydirs))
    for (next, nextdir) in zip(vcat(waypoints[1:m], [p_end]), vcat(waydirs[1:m], [α_end]))
        push!(legs, _dubins_leg(p, α, next, nextdir, rule.bend_radius))
        p, α = next, nextdir
    end
    for leg in legs
        _draw_dubins_leg!(path, leg, rule.bend_radius, sty)
    end
end

_degrees(α) = Float64(ustrip(°, uconvert(°, α)))

function _dubins_leg(p, α, next::Point, nextdir, r)
    dx = Float64(uconvert(NoUnits, (next.x - p.x) / r))
    dy = Float64(uconvert(NoUnits, (next.y - p.y) / r))
    # sincosd keeps cardinal directions exact
    s, c = sincosd(_degrees(α))
    φ = deg2rad(rem(_degrees(nextdir) - _degrees(α), 360, RoundNearest))
    return dubins_path(dx * c + dy * s, -dx * s + dy * c, φ)
end

function _draw_dubins_leg!(path::Path{S}, leg::DubinsSolution, r, sty) where {S}
    keep = findall(!iszero, leg.params)
    isempty(keep) && return
    lengths = [convert(S, leg.params[i] * r) for i in keep]
    # Taper styles need to know the total length to split the taper appropriately
    sty = _withlength!(sty isa AbstractDecoratedStyle ? copy(sty) : sty, sum(lengths))
    start = zero(S)
    for (n, i) in enumerate(keep)
        stop = start + lengths[n]
        seg_sty = if length(keep) == 1
            sty
        elseif n == 1
            pin(sty; stop=stop)
        elseif n == length(keep)
            pin(sty; start=start)
        else
            pin(sty; start=start, stop=stop)
        end
        # Attachments at a shared boundary belong to the following segment. `pin` shifts
        # attachment positions by `start`, so the boundary is at `stop - start` exactly.
        n < length(keep) && undecorate!(seg_sty, stop - start)
        c = String(leg.word)[i]
        if c == 'S'
            straight!(path, lengths[n], seg_sty)
        else
            turn!(path, (c == 'L' ? 1 : -1) * leg.params[i], r, seg_sty)
        end
        start = stop
    end
end

function route!(
    path::Path{S},
    p1::Point,
    α1,
    crr::CompoundRouteRule,
    sty=fill(Paths.nextstyle(path), length(crr.rules));
    waypoints=Point{S}[],
    waydirs=Vector{typeof(1.0°)}(undef, length(waypoints))
) where {S}
    sum(crr.leg_lengths) == length(waypoints) + 1 ||
        @error "CompoundRouteRule leg lengths must match the number of waypoints + endpoint" _group =
            :route
    length(waydirs) == length(waypoints) ||
        @error "CompoundRouteRule requires a direction for each waypoint" _group = :route
    leg_start = 1
    for (idx, leg_rule) in enumerate(crr.rules)
        if idx == length(crr.rules)
            route!(
                path,
                p1,
                α1,
                leg_rule,
                sty[idx],
                waypoints=waypoints[leg_start:end],
                waydirs=waydirs[leg_start:end]
            )
        else
            leg_end = leg_start + crr.leg_lengths[idx] - 1
            route!(
                path,
                waypoints[leg_end],
                waydirs[leg_end],
                leg_rule,
                sty[idx],
                waypoints=waypoints[leg_start:(leg_end - 1)],
                waydirs=waydirs[leg_start:(leg_end - 1)]
            )
            leg_start = leg_end + 1
        end
    end
end

# A leftover straight length within rounding error of zero would exist or not
# depending on floating-point details like FMA. For consistency and to avoid degenerate
# output, those segments should be filtered out, using `route!`'s default `atol` so that
# the endpoint can still be reached within `atol`.
_nonnegligible_length(l, ::Type{S}) where {S} =
    l > 1e-9 * DeviceLayout.onemicron(S) ? l : zero(l)

function _route_leg!(
    p::Path{S},
    next::Point,
    nextdir,
    rule::StraightAnd90,
    sty::Paths.Style=Paths.nextstyle(p)
) where {S}
    dx = next.x - p1(p).x
    dy = next.y - p1(p).y
    par = dx * cos(α1(p)) + dy * sin(α1(p))
    perp = -dx * sin(α1(p)) + dy * cos(α1(p)) # perp > 0 requires +90° turn

    if isapprox(perp, zero(dx), atol=1e-6 * oneunit(S))
        straight!(p, par, sty)
        return
    end

    bend_r = max(rule.min_bend_radius, min(rule.max_bend_radius, abs(perp), abs(par)))
    l1 = _nonnegligible_length(abs(par) - bend_r, S)
    l2 = π / 2 * bend_r
    l3 = _nonnegligible_length(abs(perp) - bend_r, S)

    # Taper styles need to know the total length to split the taper appropriately
    if isa(sty, ContinuousStyle{true})
        sty = typeof(sty)((getfield(sty, i) for i = 1:(nfields(sty) - 1))..., l1 + l2 + l3)
    end

    seg_sty = [
        l1 > zero(l1) ? pin(sty, stop=l1) : sty,
        l3 > zero(l3) ? pin(sty, start=l1, stop=l1 + l2) : pin(sty, start=l1),
        l3 > zero(l3) ? pin(sty, start=l1 + l2) : sty
    ]
    l1 > zero(dx) && straight!(p, l1, seg_sty[1])
    turn!(p, 90° * sign(perp), bend_r, seg_sty[2])
    return l3 > zero(dx) && straight!(p, l3, seg_sty[3])
end

function _route_leg!(
    p::Path{S},
    next::Point,
    nextdir,
    rule::StraightAnd45,
    sty::Paths.Style=Paths.nextstyle(p)
) where {S}
    dx = next.x - p1(p).x
    dy = next.y - p1(p).y

    par = dx * cos(α1(p)) + dy * sin(α1(p))
    perp = -dx * sin(α1(p)) + dy * cos(α1(p)) # perp > 0 requires +45° turn

    if isapprox(perp, zero(dx), atol=1e-6 * oneunit(S))
        straight!(p, par, sty)
        return
    end
    bend_r = max(
        rule.min_bend_radius,
        min(
            rule.max_bend_radius,
            abs(perp) / (1 - cos(45°)),
            (abs(par) - abs(perp)) / tan(45° / 2)
        )
    )
    d = bend_r * tan(22.5°)

    d_diag = _nonnegligible_length(sqrt(2) * abs(perp) - d, S)
    l_bend = pi / 4 * bend_r
    d_straight = _nonnegligible_length(abs(par) - abs(perp) - d, S)

    # Taper styles need to know the total length to split the taper appropriately
    if isa(sty, ContinuousStyle{true})
        sty = typeof(sty)(
            (getfield(sty, i) for i = 1:(nfields(sty) - 1))...,
            d_diag + l_bend + d_straight
        )
    end

    seg_sty = [
        d_straight > zero(d_straight) ? pin(sty, stop=d_straight) : sty,
        d_diag > zero(d_diag) ? pin(sty, start=d_straight, stop=d_straight + l_bend) :
        pin(sty, start=d_straight),
        d_diag > zero(d_diag) ? pin(sty, start=d_straight + l_bend) : sty
    ]

    d_straight > zero(dx) && straight!(p, d_straight, seg_sty[1])
    turn!(p, 45° * sign(perp), bend_r, seg_sty[2])
    return d_diag > zero(dx) && straight!(p, d_diag, seg_sty[3])
end
