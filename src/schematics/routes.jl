Route(rule, hook0::PointHook, endpoint::Point, end_direction; kwargs...) =
    Route(rule, path_out(hook0), endpoint, end_direction; kwargs...)

Route(rule, path0::Path, hook1::PointHook; kwargs...) =
    Route(rule, path0, hook1.p, hook1.in_direction; kwargs...)

Route(rule, hook0::PointHook, hook1::PointHook; kwargs...) =
    Route(rule, hook0.p, hook1.p, out_direction(hook0), hook1.in_direction; kwargs...)

"""
    mutable struct RouteComponent{T, R <: Paths.RouteRule} <: AbstractComponent{T}
        name::String
        r::Paths.Route{T, R}
        global_waypoints::Bool
        sty::Vector{Paths.Style}
        meta::Meta
        _path::Path{T}
        _planned::Bool
        _taper_ends::Union{Nothing, Tuple{Paths.Style, Paths.Style}}
        _local_waypoints::Union{Nothing, Tuple{Vector{Point{T}}, Vector{typeof(1.0°)}}}
        _planned_waypoints::Union{Nothing, Tuple{Vector{Point{T}}, Vector{typeof(1.0°)}}}

Wraps a `Route` in a `Component` type for use with schematics.

`name` should be unique. If `global_waypoints` is false, then the waypoints and waydirs are
taken to be in a route-local coordinate system, with the origin at the route start
and the x-axis in the route's initial direction. Otherwise, they will be relative to
the parent `Schematic` global coordinate system.

Planning a schematic replaces route-local `r.waypoints` and `r.waydirs` with global ones. If
either is changed afterwards, by assignment or in place, all of its values are taken to be
route-local again the next time the schematic is planned.

A `sty` vector with more than one style, applying `sty[i]` to the `i`th leg of a
`CompoundRouteRule`, is deprecated along with `CompoundRouteRule` and will be removed in
DeviceLayout.jl 2.0, when the field becomes a single style.
"""
mutable struct RouteComponent{T, R <: Paths.RouteRule} <: AbstractComponent{T}
    name::String
    r::Paths.Route{T, R}
    global_waypoints::Bool
    sty::Vector{Paths.Style}
    meta::Meta
    _path::Path{T}
    _planned::Bool
    # For a `Taper()` style, the styles of the hooks at its ends, set by `plan`
    _taper_ends::Union{Nothing, Tuple{Paths.Style, Paths.Style}}
    # Route-local waypoints and waydirs as given, which each `plan` transforms to global ones
    _local_waypoints::Union{Nothing, Tuple{Vector{Point{T}}, Vector{typeof(1.0°)}}}
    # Copies of the global ones the last `plan` set on `r`, to tell if they were changed since
    _planned_waypoints::Union{Nothing, Tuple{Vector{Point{T}}, Vector{typeof(1.0°)}}}
    function RouteComponent{T, R}(n, r, g, s, m) where {T, R}
        length(s) > 1 && Base.depwarn(
            "A `RouteComponent` with a vector of styles is deprecated and will be removed " *
            "in DeviceLayout.jl 2.0, along with `CompoundRouteRule`. Use one `route!` per " *
            "leg, each with a single style.",
            :RouteComponent
        )
        return new{T, R}(n, r, g, s, m, Path{T}(n), true, nothing, nothing, nothing)
    end
end
RouteComponent(
    name::String,
    r::Paths.Route{T, R},
    gw::Bool,
    sty::Paths.Style,
    meta::Meta
) where {T, R} = RouteComponent{T, R}(name, r, gw, [sty], meta)

_has_generic_taper(rc::RouteComponent) =
    length(rc.sty) == 1 && _undec(rc.sty[1]) isa Paths.Taper

_has_taper_ends(rc::RouteComponent) = _has_generic_taper(rc) && !isnothing(rc._taper_ends)

# The style a route with one style is drawn with, without attachments: a generic taper is
# replaced by the one resolved at `plan`
function _route_style(rc::RouteComponent{T}) where {T}
    _has_taper_ends(rc) || return _undec(only(rc.sty))
    sty0, sty1 = rc._taper_ends
    return Paths.taper_between(sty0, zero(T), sty1, zero(T))
end

function hooks(rc::RouteComponent{T}) where {T}
    rc._planned ||
        @warn "Route component $(rc.name) has not been planned; returning hooks at its unplanned endpoints with its declared styles. Call `plan` first."
    # Once the path is built, take styles from its ends, since they can depend on its length.
    # Don't build it here: `build!` reuses a built path, so it wouldn't report routing errors.
    if _has_taper_ends(rc)
        sty0, sty1 = rc._taper_ends
    elseif !isempty(rc._path)
        sty0, sty1 = hook_style(p0_hook(rc._path)), hook_style(p1_hook(rc._path))
    else
        sty0 = Paths.nextstyle(reverse(_undec(rc.sty[1]), pathlength(rc._path)))
        sty1 = Paths.nextstyle(_undec(rc.sty[end]))
    end
    p0 = StyledHook(PointHook(rc.r.p0, rc.r.α0), sty0, rc.meta)
    p1 = StyledHook(PointHook(rc.r.p1, rc.r.α1 + 180°), sty1, rc.meta)
    return (; p0, p1)
end

# Set the global waypoints and waydirs of a planned route from its route-local ones
function globalize_waypoints!(rc::RouteComponent)
    rc.global_waypoints && return nothing
    waypoints, waydirs = something(rc._local_waypoints, (nothing, nothing))
    planned_waypoints, planned_waydirs =
        something(rc._planned_waypoints, (nothing, nothing))
    # Ones that differ from what the last plan set were changed since, and are route-local
    rc.r.waypoints == planned_waypoints || (waypoints = copy(rc.r.waypoints))
    rc.r.waydirs == planned_waydirs || (waydirs = copy(rc.r.waydirs))
    rc._local_waypoints = (waypoints, waydirs)
    rc.r.waypoints = Rotation(rc.r.α0).(waypoints) .+ Ref(rc.r.p0)
    rc.r.waydirs = waydirs .+ rc.r.α0
    rc._planned_waypoints = (copy(rc.r.waypoints), copy(rc.r.waydirs))
    return nothing
end

# Discard a route's path so that it is drawn again. The path itself is left as it is, since a
# schematic built from an earlier plan refers to it.
function _discard_path!(rc::RouteComponent{T}) where {T}
    isempty(rc._path) && return nothing
    path = Path{T}(rc.name)
    _move_track!(rc.r.rule, rc._path, path)
    rc._path = path
    return nothing
end

# `SingleChannelRouting` looks up a route's track by its path
_move_track!(::RouteRule, from::Path, to::Path) = nothing
function _move_track!(rule::Paths.SingleChannelRouting, from::Path, to::Path)
    haskey(rule.segment_tracks, from) || return nothing
    Paths.set_track!(rule, to, pop!(rule.segment_tracks, from))
    return nothing
end

function resolve_taper!(rc::RouteComponent, h0, h1, hook0::Pair, hook1::Pair)
    if _has_generic_taper(rc)
        _discard_path!(rc) # drawn with the hook styles of an earlier plan
        rc._taper_ends = nothing
        rc._taper_ends = (_taper_end_style(rc, h0, hook0), _taper_end_style(rc, h1, hook1))
    elseif !isnothing(rc._taper_ends)
        _discard_path!(rc) # drawn with the taper of an earlier plan
        rc._taper_ends = nothing
    end
    return nothing
end

function _taper_end_style(rc::RouteComponent, h, hook::Pair)
    hs = hook_style(h)
    sty = isnothing(hs) ? hs : Paths.undecorated(hs)
    (sty isa Paths.SimpleTrace || sty isa Paths.SimpleCPW) && return sty
    found = isnothing(sty) ? "is not a `StyledHook`" : "has style $(summary(sty))"
    throw(
        ArgumentError(
            "Route $(rc.name) has a generic `Paths.Taper()` style, which needs a " *
            "constant-width `Trace` or `CPW` style at both ends, but hook " *
            "$(first(hook).id)=>:$(last(hook)) $found. Make it a `StyledHook` with a " *
            "constant-width `Trace` or `CPW` style, or give the route a " *
            "`Paths.TaperTrace` or `Paths.TaperCPW` style."
        )
    )
end

function redecorate!(path::Path, sty::Paths.Style) end
function redecorate!(path::Path, sty::Paths.DecoratedStyle)
    seg_lengths = pathlength.(path)
    seg_start_pos = [sum(seg_lengths[1:(i - 1)]) for i in eachindex(seg_lengths)]
    for (t, dir, ref) in zip(sty.ts, sty.dirs, sty.refs)
        if t < zero(t)
            t = pathlength(path) + t
        end
        idx = findlast(seg_start_pos .<= t)
        attach!(
            path,
            ref,
            t - seg_start_pos[idx],
            i=idx,
            location=Paths.location_symbol(dir)
        )
    end
end

_undec(sty::Paths.Style) = sty
_undec(sty::Paths.DecoratedStyle) = sty.s # just remove attachments, not overlays
function path(rc::RouteComponent)
    !isempty(rc._path) && return rc._path
    path = rc._path
    r = rc.r
    path.p0 = r.p0
    path.α0 = r.α0
    path.name = rc.name
    path.metadata = rc.meta
    # Routing can insert waypoints, so pass copies to leave the planned route unchanged
    if length(rc.sty) == 1
        route!(
            path,
            r.p1,
            r.α1,
            r.rule,
            _route_style(rc);
            waypoints=copy(r.waypoints),
            waydirs=copy(r.waydirs)
        )
        redecorate!(path, rc.sty[1]) # apply decorations
    else # Vector of styles for each segment
        route!(
            path,
            r.p1,
            r.α1,
            r.rule,
            _undec.(rc.sty);
            waypoints=copy(r.waypoints),
            waydirs=copy(r.waydirs)
        )
        redecorate!.(Ref(path), rc.sty)
    end

    return rc._path
end

function _geometry!(cs::CoordinateSystem, rc::RouteComponent)
    return _geometry!(cs, path(rc))
end

function route!(
    g,
    rule,
    node1::ComponentNode,
    node2::ComponentNode,
    sty,
    meta;
    name=uniquename("r_$(component(node1).name)_$(component(node2).name)"),
    kwargs...
)
    h1, h2 = matching_hooks(component(node1), component(node2))
    return route!(g, rule, node1 => h1, node2 => h2, sty, meta; name=name, kwargs...)
end

route!(
    g,
    rule,
    nodehook1::Pair{ComponentNode, Symbol},
    node2::ComponentNode,
    sty,
    meta;
    name=uniquename("r_$(component(nodehook1.first).name)_$(component(node2).name)"),
    kwargs...
) = route!(
    g,
    rule,
    nodehook1,
    node2 =>
        matching_hook(component(nodehook1.first), nodehook1.second, component(node2)),
    sty,
    meta;
    name=name,
    kwargs...
)

route!(
    g,
    rule,
    node1::ComponentNode,
    nodehook2::Pair{ComponentNode, Symbol},
    sty,
    meta;
    name=uniquename("r_$(component(node1).name)_$(component(nodehook2.first).name)"),
    kwargs...
) = route!(
    g,
    rule,
    node1 =>
        matching_hook(component(nodehook2.first), nodehook2.second, component(node1)),
    nodehook2,
    sty,
    meta;
    name=name,
    kwargs...
)

"""
    route!(g::SchematicGraph, rule::RouteRule,
        nodehook1::Pair{ComponentNode,Symbol}, nodehook2::Pair{ComponentNode,Symbol},
        sty, meta;
        waypoints=[], waydirs=[], global_waypoints=false,
        name=uniquename("r_\$(component(nodehook1.first).name)_\$(component(nodehook2.first).name)"),
        kwargs...)
    route!(g::SchematicGraph, rule::RouteRule, node1::ComponentNode, nodehook2::Pair{ComponentNode,Symbol}, sty, meta; kwargs...)
    route!(g::SchematicGraph, rule::RouteRule, nodehook1::Pair{ComponentNode,Symbol}, node2::ComponentNode, sty, meta; kwargs...)
    route!(g::SchematicGraph, rule::RouteRule, node1::ComponentNode, node2::ComponentNode, sty, meta; kwargs...)

Creates a `RouteComponent` with given style `sty` and metadata `meta`, and fuses it between the specified nodes and hooks in `g`.

Returns the resulting `ComponentNode` in `g`.

Example usage: `route!(g, BSplineRouting(), zline_node=>:feedline, z_launcher_node=>:line, Paths.CPW(10μm, 6μm), GDSMeta(1, 2))`

If one or both hook symbols are not specified, then `matching_hook` or `matching_hooks`
will be used to attempt to automatically find the correct hook or hooks.

The route will have start and endpoints at the origin until a method like `plan!` is called.
`waypoints` and `waydirs` are in route-local coordinates where the origin is the route start
and the x-axis is the route's initial direction (unless `global_waypoints` is `true`, in which
case they are in global coordinates of the parent `Schematic`), and `rule` determines how they will be used.

A generic `Paths.Taper()` style tapers from the style of the first hook to the style of the
second, both found when the graph is planned. Planning raises an error if either hook is not
a `StyledHook` with a constant-width `Trace` or `CPW` style.

Additional keyword arguments will become vertex properties for the `RouteComponent`'s node.

`name` should be unique.
"""
function route!(
    g::SchematicGraph,
    rule::RouteRule,
    nodehook1::Pair{ComponentNode, Symbol},
    nodehook2::Pair{ComponentNode, Symbol},
    sty,
    meta;
    waypoints=[],
    waydirs=[],
    global_waypoints=false,
    name=uniquename(
        "r_$(component(nodehook1.first).name)_$(component(nodehook2.first).name)"
    ),
    kwargs...
)
    S = typeof(1.0DeviceLayout.UPREFERRED)
    r = Route(
        rule,
        zero(Point{S}),
        zero(Point{S}),
        0,
        0,
        waypoints=waypoints,
        waydirs=waydirs
    )
    rc = RouteComponent(name, r, global_waypoints, sty, meta)
    # Its endpoints are placeholders until `plan` sets them
    rc._planned = false
    # Add node and fuse to nodehook1
    rn = add_node!(g, rc; kwargs...)
    fuse!(g, nodehook1, rn => :p0)
    # fuse to nodehook2
    fuse!(g, nodehook2, rn => :p1)
    _update_with_graph!(rule, rn, g; kwargs...)
    return rn
end

function attach!(
    r::RouteComponent,
    c::CoordSysRef,
    t::Coordinate;
    location::Union{Symbol, Int}=:center,
    mark_dirty=true
)
    mark_dirty && empty!(r._path)
    return r.sty[1] =
        Paths.decorate(r.sty[1], eltype(r.r), t, Paths.attach_location(location), c)
end

function attach!(r::RouteComponent, c::CoordSysRef, t; location=:center, mark_dirty=true)
    mark_dirty && empty!(r._path)
    for (ti, li) in zip(t, Paths.cycle_locations(location))
        attach!(r, c, ti, location=li, mark_dirty=false)
    end
end

# Update rules with information from schematic or graph
# Called from `route!(g::SchematicGraph, rule, ...)` and `plan`, respectively
function _update_with_graph!(rule::RouteRule, route_node, graph; kwargs...) end
function _update_with_plan!(rule::RouteRule, route_node, schematic) end

# SingleChannelRouting
# Set tracks when adding with `route!`
function _update_with_graph!(
    rule::Paths.SingleChannelRouting,
    route_node,
    graph;
    track=Paths.num_tracks(rule) + 1,
    kwargs...
)
    return Paths.set_track!(rule, route_node.component._path, track)
end

# Use global position of channel if it is a component in sch
function _update_with_plan!(rule::Paths.SingleChannelRouting, route_node, sch)
    isdefined(rule, :global_channel) && return
    idx = find_nodes(n -> component(n) === rule.channel, sch.graph)
    isempty(idx) && return # channel is not a component
    length(idx) > 1 && @error """
        Channel $(name(rule.channel)) appears multiple times in schematic. \
        To transform the channel to global coordinates for routing, it must \
        appear exactly once.
        """
    trans = transformation(sch, only(idx))
    global_node = trans(rule.channel.node)
    return rule.global_channel = Paths.RouteChannel(Path([global_node]))
end

# AutoChannelRouting
function _update_with_graph!(rule::Paths.AutoChannelRouting, route_node, graph; kwargs...)
    push!(rule.router.net_wires, Paths.NetWire()) # So we know how many routes to expect in planning
    return
end
# Only when planning
function _update_with_plan!(rule::Paths.AutoChannelRouting{T}, route_node, sch) where {T}
    pin_idx = length(rule.router.pins) + 1
    route_hooks = hooks(route_node.component)
    push!(rule.router.pins, PointHook{T}(route_hooks.p0.p, route_hooks.p0.in_direction))
    push!(rule.router.pins, PointHook{T}(route_hooks.p1.p, route_hooks.p1.in_direction))
    push!(rule.router.net_pins, (pin_idx, pin_idx + 1))
    # If all paths have been added, go ahead and run autorouting
    if length(rule.router.net_pins) == length(rule.router.net_wires)
        g, ixns = Paths.build_channel_graph(
            rule.router.pins,
            getproperty.(rule.router.channels, :path),
            T
        )
        # Populate the router's graph and intersection dict in-place
        # (ChannelRouter is immutable, but its mutable fields can be mutated)
        ar_g = rule.router.channel_graph
        for _ = 1:(Paths.nv(g) - Paths.nv(ar_g))
            Paths.add_vertex!(ar_g)
        end
        for e in edges(g)
            Paths.add_edge!(ar_g, e.src, e.dst)
        end
        merge!(rule.router.channel_intersections, ixns)
        Paths.assign_and_check!(
            rule,
            1:Paths.num_nets(rule.router),
            Dict{Int, Vector{Int}}()
        )
    end
end
