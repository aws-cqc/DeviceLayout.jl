@testitem "Routes" setup = [CommonTestSetup] begin
    # Break traversal into two routing segments
    p_start = Point(10.0, 20.0)
    p_end = Point(100.0, 200.0)
    α_start = 90°
    α_end = 90°
    r = Route(
        Paths.StraightAnd90(min_bend_radius=20, max_bend_radius=200),
        p_start,
        p_end,
        α_start,
        α_end
    )
    sty = Paths.CPW(10.0, 6.0)
    pa = Path(r, sty)
    @test p0(pa) == p_start
    @test p1(pa) == p_end
    @test α0(pa) == α_start
    @test α1(pa) == α_end

    p_end_bad = Point(20.0, 200.0)
    r = Route(
        Paths.StraightAnd90(min_bend_radius=20, max_bend_radius=200),
        p_start,
        p_end_bad,
        α_start,
        α_end
    )
    @test_logs (:error, r"Could not automatically route") match_mode = :any pa =
        Path(r, sty)
    @test length(pa) > 0 # Partial/best-effort route was drawn

    r = Route(
        Paths.StraightAnd90(min_bend_radius=20, max_bend_radius=200),
        p_start,
        p_end,
        α_start,
        pi
    )
    @test_logs (:error, r"Could not automatically route") (pa = Path(r, sty))

    r = Route(
        Paths.StraightAnd90(min_bend_radius=20, max_bend_radius=200),
        p_start,
        p_end,
        α_start,
        0
    )
    pa = Path(r, sty)
    @test p1(pa) ≈ p_end
    @test α1(pa) == 0

    r = Route(
        Paths.StraightAnd45(min_bend_radius=20, max_bend_radius=200),
        p_start,
        p_end,
        α_start,
        π / 4
    )
    pa = Path(r, sty)
    @test p1(pa) ≈ p_end
    @test α1(pa) == pi / 4

    # Use explicit waypoints
    p_start = Point(10.0, 20.0)
    p_end = Point(100.0, 200.0)
    α_start = 90°
    α_end = 0°
    waypoints = [Point(50.0, 40.0), Point(80.0, 90.0)]
    r2 = Route(
        Paths.StraightAnd90(min_bend_radius=20, max_bend_radius=200),
        p_start,
        p_end,
        α_start,
        α_end,
        waypoints=waypoints
    )
    pa = Path(r2, sty)
    @test p0(pa) == p_start
    @test p1(pa) == p_end
    @test p1(pa.nodes[2].seg) == waypoints[1]
    @test α0(pa) == α_start
    @test α1(pa) == α_end

    # Automatically snake to endpoint after last waypoint
    p_start = Point(10.0, 20.0)
    p_end = Point(100.0, 200.0)
    α_start = 90°
    α_end = 0°
    waypoints = [Point(50.0, 40.0)]
    r2 = Route(
        Paths.StraightAnd90(min_bend_radius=20, max_bend_radius=200),
        p_start,
        p_end,
        α_start,
        α_end,
        waypoints=waypoints
    )
    pa = Path(r2, sty)
    @test p0(pa) == p_start
    @test p1(pa) == p_end
    @test p1(pa.nodes[2].seg) == waypoints[1]
    @test p1(pa.nodes[4].seg) == Point(75.0, 120.0)
    @test α0(pa) == α_start
    @test α1(pa) == α_end

    # Use BSplineRouting
    r3 = Route(
        Paths.BSplineRouting(endpoints_speed=2000),
        p_start,
        p_end,
        α_start,
        α_end,
        waypoints=waypoints
    )
    pa = Path(r3, sty)
    @test p0(pa) == p_start
    @test p1(pa) ≈ p_end
    @test α0(pa) == α_start
    @test α1(pa) == α_end

    # Use StraightAnd45 with incompatible waypoints
    r4 = Route(
        Paths.StraightAnd45(min_bend_radius=20, max_bend_radius=20),
        p_start,
        p_end,
        α_start,
        α_end,
        waypoints=waypoints
    )
    @test_logs (:error, r"can't be reached") (pa = Path(r4, sty))

    # Use StraightAnd45
    p_end = Point(200, 150)
    waypoints = [Point(40.0, 80.0), Point(100.0, 100.0), Point(150.0, 125.0)]
    r4 = Route(
        Paths.StraightAnd45(min_bend_radius=20, max_bend_radius=20),
        p_start,
        p_end,
        α_start,
        α_end,
        waypoints=waypoints
    )
    pa = Path(r4, sty)
    @test p0(pa) == p_start
    @test p1(pa) == p_end
    @test p1(pa.nodes[3].seg) == waypoints[1]
    @test α0(pa) == α_start
    @test α1(pa) == α_end

    # StraightAnd45 with automatic snake after waypoints
    p_end = Point(200, 150)
    waypoints = [Point(40.0, 80.0), Point(100.0, 100.0)]
    r6 = Route(
        Paths.StraightAnd45(min_bend_radius=20, max_bend_radius=20),
        p_start,
        p_end,
        α_start,
        α_end,
        waypoints=waypoints
    )
    pa = Path(r6, sty)
    @test p0(pa) == p_start
    @test p1(pa) == p_end
    @test p1(pa.nodes[3].seg) == waypoints[1]
    @test p1(pa.nodes[9].seg) == Point(150.0, 125.0)
    @test α0(pa) == α_start
    @test α1(pa) == α_end

    # With 2 same-direction turns
    p_end = Point(200, 150)
    waypoints = [Point(40.0, 80.0), Point(100.0, 100.0)]
    r7 = Route(
        Paths.StraightAnd45(min_bend_radius=20, max_bend_radius=20),
        p_start,
        p_end,
        α_start,
        90°,
        waypoints=waypoints
    )
    pa = Path(r7, sty)
    @test p0(pa) == p_start
    @test p1(pa) == p_end
    @test p1(pa.nodes[3].seg) == waypoints[1]
    @test p1(pa.nodes[9].seg) == Point(180.0, 150.0) + 20 * Point(1, -1) / sqrt(2)
    @test α0(pa) == α_start
    @test α1(pa) == 90°

    r7 = Route(
        Paths.StraightAnd45(min_bend_radius=20, max_bend_radius=50),
        p_start,
        p_end,
        α_start,
        90°,
        waypoints=waypoints
    )
    pa2 = Path(r7, sty)
    @test pathlength(pa2) < pathlength(pa)

    # Should run without error
    pa = Path(Point(0.0nm, 0.0nm))
    route!(pa, Point(500μm, 500μm), 90°, Paths.StraightAnd90(), Paths.SimpleCPW(10μm, 6μm))

    # Waypoint inline with endpoint
    p_start = Point(0.0, 0.0)
    p_end = Point(50, 150)
    α_start = 0°
    α_end = 90°
    waypoints = [Point(50.0, 75.0)]
    waydirs = [90°]
    r7 = Route(
        Paths.StraightAnd45(min_bend_radius=20, max_bend_radius=20),
        p_start,
        p_end,
        α_start,
        α_end,
        waypoints=waypoints,
        waydirs=waydirs
    )
    sty = Paths.Trace(4)
    pa = Path(r7, sty)

    # Convenience constructor for fixed turn radius
    @test Paths.StraightAnd45(10.0).min_bend_radius ==
          Paths.StraightAnd45(10.0).max_bend_radius

    # A leftover straight within rounding error of zero is dropped, not drawn as a degenerate
    # sliver whose existence depends on floating-point details
    p_end = Point(20.0 + 1e-10, 100.0)
    r8 = Route(
        Paths.StraightAnd90(min_bend_radius=20, max_bend_radius=20),
        Point(0.0, 0.0),
        p_end,
        0°,
        90°
    )
    pa = @test_logs Path(r8, sty)
    @test length(pa) == 2
    @test Paths.segment(pa.nodes[1]) isa Paths.Turn
    @test p1(pa) ≈ p_end atol = 1e-9

    p_end = Point(50.0 + 20 * tan(22.5°) + 1e-10, 50.0)
    r9 = Route(
        Paths.StraightAnd45(min_bend_radius=20, max_bend_radius=20),
        Point(0.0, 0.0),
        p_end,
        0°,
        45°
    )
    pa = @test_logs Path(r9, sty)
    @test length(pa) == 2
    @test Paths.segment(pa.nodes[1]) isa Paths.Turn
    @test p1(pa) ≈ p_end atol = 1e-9
end

@testitem "Route tapers" setup = [CommonTestSetup] begin
    # (start, end) trace width of each node
    trace_ends(pa) = [
        (
            Paths.trace(undecorated(style(n)), zero(pathlength(n))),
            Paths.trace(undecorated(style(n)), pathlength(n))
        ) for n in pa
    ]
    channel = Path(100.0μm, 200.0μm)
    straight!(channel, 300μm, Paths.Trace(40μm))
    channel_rule = Paths.SingleChannelRouting(
        Paths.RouteChannel(channel),
        Paths.StraightAnd90(20μm),
        20μm
    )
    routes = [
        (Paths.StraightAnd90(50μm), Point{typeof(1.0μm)}[]),
        (Paths.StraightAnd90(50μm), [Point(200.0, 150.0)μm]),
        (Paths.StraightAnd45(50μm), Point{typeof(1.0μm)}[]),
        (Paths.BSplineRouting(), [Point(200.0, 150.0)μm]),
        (channel_rule, Point{typeof(1.0μm)}[])
    ]
    for (rule, waypoints) in routes,
        sty in (Paths.TaperTrace(10μm, 20μm), Paths.TaperCPW(10μm, 6μm, 20μm, 12μm))

        pa = Path(0.0μm, 0.0μm)
        rule isa Paths.SingleChannelRouting && Paths.set_track!(rule, pa, 1)
        route!(pa, Point(500.0, 300.0)μm, 0°, rule, sty; waypoints)
        @test p1(pa) ≈ Point(500.0, 300.0)μm atol = 1nm
        ends = trace_ends(pa)
        @test first(first(ends)) ≈ 10μm
        @test all(last(ends[i]) ≈ first(ends[i + 1]) for i = 1:(length(ends) - 1))
        # Widths follow arclength over the whole route
        s = cumsum([pathlength(n) for n in pa])
        @test all(
            isapprox(last(ends[i]), 10μm + 10μm * s[i] / s[end]; atol=1nm) for
            i in eachindex(ends)
        )
        @test Paths.nextstyle(pa) isa (sty isa Paths.TaperTrace ? Paths.Trace : Paths.CPW)
    end

    # A custom rule gets the taper style itself
    struct OneBSpline <: Paths.RouteRule end
    seen = Paths.Style[]
    function Paths._route_leg!(
        p::Path,
        next::Point,
        nextdir,
        ::OneBSpline,
        sty::Paths.Style
    )
        push!(seen, sty)
        return bspline!(p, [next], nextdir, sty)
    end
    route!(
        Path(0.0μm, 0.0μm),
        Point(500.0, 300.0)μm,
        0°,
        OneBSpline(),
        Paths.TaperTrace(10μm, 20μm)
    )
    @test only(seen) isa Paths.TaperTrace

    # Routes from the channel autorouter taper once too
    autochannel = Path(0.0μm, 0.0μm)
    straight!(autochannel, 2000μm, Paths.Trace(1000μm))
    pins = [
        PointHook(Point(20.0, 600.0)μm, 90°),
        PointHook(Point(1500.0, -600.0)μm, -90°),
        PointHook(Point(400.0, 600.0)μm, 90°),
        PointHook(Point(1800.0, -600.0)μm, -90°)
    ]
    ar = Paths.ChannelRouter([(1, 2), (3, 4)], pins, [Paths.RouteChannel(autochannel)])
    for rt in Paths.autoroute!(ar, Paths.StraightAnd90(20μm), 50μm)
        pa = Path(rt.p0, α0=rt.α0)
        route!(
            pa,
            rt.p1,
            rt.α1,
            rt.rule,
            Paths.TaperTrace(10μm, 20μm);
            rt.waypoints,
            rt.waydirs
        )
        ends = trace_ends(pa)
        @test first(first(ends)) ≈ 10μm
        @test last(last(ends)) ≈ 20μm
        @test all(last(ends[i]) ≈ first(ends[i + 1]) for i = 1:(length(ends) - 1))
    end

    # Zero-length nodes, as from a waypoint at the current point, render nothing
    pa = Path(0.0μm, 0.0μm)
    straight!(pa, 10μm, Paths.CPW(10μm, 6μm))
    taper = Paths.TaperCPW(10μm, 6μm, 20μm, 12μm)
    route!(
        pa,
        Point(500.0, 0.0)μm,
        0°,
        Paths.StraightAnd90(50μm),
        taper;
        waypoints=[Point(10.0, 0.0)μm]
    )
    @test pathlength(pa[2]) == 0μm
    @test style(pa[2]) == Paths.CPW(10.0μm, 6.0μm)
    @test last(last(trace_ends(pa))) ≈ 20μm
    c = Cell("zero", nm)
    render!(c, pa, GDSMeta())
    @test length(elements(c)) == 4
    # Between other nodes or at the end, they have the cross-section there
    pa = Path(0.0μm, 0.0μm)
    route!(
        pa,
        Point(500.0, 0.0)μm,
        0°,
        Paths.StraightAnd90(50μm),
        taper;
        waypoints=[Point(200.0, 0.0)μm, Point(200.0, 0.0)μm, Point(500.0, 0.0)μm]
    )
    @test [iszero(pathlength(n)) for n in pa] == [false, true, false, true]
    @test Paths.trace(style(pa[2]), 0μm) ≈ 14μm
    @test Paths.gap(style(pa[2]), 0μm) ≈ 8.4μm
    @test style(pa[4]) == Paths.CPW(20.0μm, 12.0μm)
    # A route of zero length
    pa = Path(0.0μm, 0.0μm)
    straight!(pa, 10μm, Paths.CPW(10μm, 6μm))
    route!(pa, Point(10.0, 0.0)μm, 0°, Paths.StraightAnd90(50μm), taper)
    @test pathlength(pa) == 10μm

    # Routes end at exactly the end width, though the path and style have different units
    for y = 200.0:7.0:400.0, rule in (Paths.StraightAnd90(50μm), Paths.BSplineRouting())
        local pa = Path(0.0μm, 0.0μm)
        route!(pa, Point(500.0, y)μm, 90°, rule, Paths.TaperTrace(10μm, 20μm))
        @test Paths.nextstyle(pa) == Paths.Trace(20.0μm)
    end

    # Tapers in an overlay
    for sty in (
        Paths.OverlayStyle(taper, Paths.Style[Paths.TaperTrace(30μm, 60μm)], [GDSMeta(3)]),
        Paths.OverlayStyle(
            Paths.CPW(10μm, 6μm),
            Paths.Style[Paths.TaperTrace(30μm, 60μm)],
            [GDSMeta(3)]
        )
    )
        local pa = Path(0.0μm, 0.0μm)
        route!(pa, Point(500.0, 300.0)μm, 0°, Paths.StraightAnd45(50μm), sty)
        overlay_ends = [
            Paths.width(only(style(n).overlay), l) for n in pa for l in (0μm, pathlength(n))
        ]
        @test first(overlay_ends) ≈ 30μm
        @test last(overlay_ends) ≈ 60μm
        @test all(overlay_ends[2i] ≈ overlay_ends[2i + 1] for i = 1:(length(pa) - 1))
    end

    # A decorated taper tapers over the whole route, with its attachments placed once
    cs = CoordinateSystem("dot", nm)
    place!(cs, centered(Rectangle(2μm, 2μm)), GDSMeta(2))
    decorated = Path(0.0μm, 0.0μm)
    straight!(decorated, 1μm, Paths.TaperCPW(10μm, 6μm, 20μm, 12μm))
    attach!(decorated, sref(cs), 0.5μm)
    pa = Path(0.0μm, 0.0μm)
    route!(pa, Point(500.0, 300.0)μm, 0°, Paths.StraightAnd90(50μm), style(decorated[1]))
    ends = trace_ends(pa)
    @test last(last(ends)) ≈ 20μm
    @test all(last(ends[i]) ≈ first(ends[i + 1]) for i = 1:(length(ends) - 1))
    @test length(refs(pa)) == 1
    # A zero-length node doesn't place the attachment again
    pa = Path(0.0μm, 0.0μm)
    straight!(pa, 10μm, Paths.CPW(10μm, 6μm))
    route!(
        pa,
        Point(500.0, 300.0)μm,
        0°,
        Paths.StraightAnd90(50μm),
        style(decorated[1]);
        waypoints=[Point(10.0, 0.0)μm]
    )
    @test length(refs(pa)) == 1
    # Nor does one with an attachment on an overlay
    overlay_sty = Paths.OverlayStyle(
        taper,
        Paths.Style[Paths.decorate(
            Paths.TaperTrace(30μm, 60μm),
            typeof(1.0μm),
            0.5μm,
            0,
            sref(cs)
        )],
        [GDSMeta(3)]
    )
    pa = Path(0.0μm, 0.0μm)
    straight!(pa, 10μm, Paths.CPW(10μm, 6μm))
    route!(
        pa,
        Point(500.0, 0.0)μm,
        0°,
        Paths.StraightAnd90(50μm),
        overlay_sty;
        waypoints=[Point(10.0, 0.0)μm]
    )
    c = Cell("overlay_dot", nm)
    render!(c, pa, GDSMeta())
    @test count(==(GDSMeta(2)), element_metadata(flatten(c))) == 1

    # Attachments where two nodes meet are placed once, on the style or on an overlay
    dots(sty) = foldl(
        (sty, t) -> Paths.decorate(sty, typeof(1.0μm), t, 0, sref(cs)),
        (0.0μm):(100.0μm):(700.0μm);
        init=sty
    )
    for sty in (
        dots(taper),
        Paths.OverlayStyle(
            taper,
            Paths.Style[dots(Paths.TaperTrace(30μm, 60μm))],
            [GDSMeta(3)]
        )
    )
        local pa = Path(0.0μm, 0.0μm)
        route!(pa, Point(500.0, 300.0)μm, 0°, Paths.StraightAnd90(50μm), sty)
        @test pathlength(pa[1]) == 200μm
        local c = Cell("dots", nm)
        render!(c, pa, GDSMeta())
        @test count(==(GDSMeta(2)), element_metadata(flatten(c))) == 8
    end

    # A generic taper renders like one set on the simplified route by hand
    function taper_between_cpws(pa)
        straight!(pa, 10μm, Paths.CPW(10μm, 6μm))
        route!(pa, Point(500.0, 300.0)μm, 0°, Paths.StraightAnd90(50μm), Paths.Taper())
        straight!(pa, 10μm, Paths.CPW(20μm, 12μm))
        return pa
    end
    pa = taper_between_cpws(Path(0.0μm, 0.0μm))
    @test length(pa) == 3
    @test style(pa[2]) isa Paths.Taper
    by_hand = Path(0.0μm, 0.0μm)
    straight!(by_hand, 10μm, Paths.CPW(10μm, 6μm))
    route!(
        by_hand,
        Point(500.0, 300.0)μm,
        0°,
        Paths.StraightAnd90(50μm),
        Paths.CPW(1μm, 1μm)
    )
    simplify!(by_hand, 2:length(by_hand))
    setstyle!(by_hand[2], Paths.Taper())
    straight!(by_hand, 10μm, Paths.CPW(20μm, 12μm))
    c, c_by_hand = Cell("taper", nm), Cell("by_hand", nm)
    render!(c, pa, GDSMeta())
    render!(c_by_hand, by_hand, GDSMeta())
    @test points.(elements(c)) == points.(elements(c_by_hand))
    # With an attachment, it renders the same, plus the attachment once
    decorated_taper = Paths.decorate(Paths.Taper(), typeof(1.0μm), 20μm, 0, sref(cs))
    pa = Path(0.0μm, 0.0μm)
    straight!(pa, 10μm, Paths.CPW(10μm, 6μm))
    route!(pa, Point(500.0, 300.0)μm, 0°, Paths.StraightAnd90(50μm), decorated_taper)
    straight!(pa, 10μm, Paths.CPW(20μm, 12μm))
    c = Cell("decorated_taper", nm)
    render!(c, pa, GDSMeta())
    flat = flatten(c)
    @test count(==(GDSMeta(2)), element_metadata(flat)) == 1
    @test points.(elements(flat)[element_metadata(flat) .== GDSMeta()]) ==
          points.(elements(c_by_hand))
    @test style(pa[2]) === decorated_taper
    # An attachment on the side is offset by the extent of the resolved taper
    side_ref = sref(cs)
    side_taper = Paths.decorate(Paths.Taper(), typeof(1.0μm), 20μm, 1, side_ref)
    pa = Path(0.0μm, 0.0μm)
    straight!(pa, 10μm, Paths.CPW(10μm, 6μm))
    route!(pa, Point(110.0, 0.0)μm, 0°, Paths.StraightAnd90(50μm), side_taper)
    # Extent goes from 11μm to 22μm over 100μm
    @test_throws "cannot start or finish" transformation(pa, side_ref)
    straight!(pa, 10μm, Paths.CPW(20μm, 12μm))
    @test origin(transformation(pa, side_ref)) ≈ Point(30.0, -13.2)μm
    @test style(pa[2]) === side_taper
    # A route with one segment stays as it is
    pa = Path(0.0μm, 0.0μm)
    straight!(pa, 10μm, Paths.CPW(10μm, 6μm))
    route!(pa, Point(500.0, 0.0)μm, 0°, Paths.StraightAnd90(50μm), Paths.Taper())
    @test length(pa) == 2
    @test segment(pa[2]) isa Paths.Straight
    @test style(pa[2]) isa Paths.Taper
end

@testsnippet RouteBetweenPathsSetup begin
    using .SchematicDrivenLayout
    # A route from path "a" to path "b", with the styles `sty0` and `sty1`
    function route_graph(
        sty0,
        sty1;
        waypoints=[],
        route_sty=Paths.Taper(),
        rule=Paths.StraightAnd90(50μm)
    )
        a = Path(0.0μm, 0.0μm; name="a")
        straight!(a, 100μm, sty0)
        b = Path(500.0μm, 300.0μm; name="b")
        straight!(b, 100μm, sty1)
        g = SchematicGraph("route")
        na, nb = add_node!(g, a), add_node!(g, b)
        rn = route!(g, rule, na => :p1, nb => :p0, route_sty, GDSMeta(); waypoints)
        return g, b, component(rn)
    end
end

@testitem "Schematic route with generic taper" setup =
    [CommonTestSetup, RouteBetweenPathsSetup] begin
    g, b, rc = route_graph(Paths.CPW(10μm, 6μm), Paths.CPW(20μm, 12μm))
    plan(g; log_dir=nothing)
    pa = SchematicDrivenLayout.path(rc)
    @test only(rc.sty) isa Paths.Taper
    @test all(style(n) isa Paths.TaperCPW for n in pa)
    @test Paths.trace(style(pa[1]), 0μm) ≈ 10μm
    @test Paths.trace(style(pa[end]), pathlength(pa[end])) ≈ 20μm
    @test Paths.gap(style(pa[end]), pathlength(pa[end])) ≈ 12μm
    @test all(
        Paths.trace(style(pa[i]), pathlength(pa[i])) ≈ Paths.trace(style(pa[i + 1]), 0μm)
        for i = 1:(length(pa) - 1)
    )
    @test hook_style(hooks(rc).p0) == Paths.CPW(10μm, 6μm)
    @test hook_style(hooks(rc).p1) == Paths.CPW(20μm, 12μm)
    # Planning again resolves the taper from the hooks' current styles
    setstyle!(b[1], Paths.CPW(30μm, 18μm))
    plan(g; log_dir=nothing)
    pa = SchematicDrivenLayout.path(rc)
    @test Paths.trace(style(pa[end]), pathlength(pa[end])) ≈ 30μm
    # A route whose style is no longer a generic taper drops the resolved one
    g, _, rc = route_graph(Paths.CPW(10μm, 6μm), Paths.CPW(20μm, 12μm))
    plan(g; log_dir=nothing)
    rc.sty[1] = Paths.CPW(10μm, 6μm)
    @test hook_style(hooks(rc).p1) == rc.sty[1]
    plan(g; log_dir=nothing)
    @test all(style(n) == rc.sty[1] for n in SchematicDrivenLayout.path(rc))

    # The route renders through `build!`
    g, _, rc = route_graph(Paths.CPW(10μm, 6μm), Paths.CPW(20μm, 12μm))
    sch = plan(g; log_dir=nothing)
    check!(sch)
    build!(sch)
    c = Cell("built", nm)
    render!(c, sch.coordinate_system; map_meta=_ -> GDSMeta())
    @test length(elements(flatten(c))) == 2 + 2 * length(SchematicDrivenLayout.path(rc)) + 2

    # Trace to CPW
    g, _, rc = route_graph(Paths.Trace(4μm), Paths.CPW(20μm, 12μm))
    plan(g; log_dir=nothing)
    pa = SchematicDrivenLayout.path(rc)
    @test Paths.trace(style(pa[1]), 0μm) ≈ 0μm
    @test Paths.gap(style(pa[1]), 0μm) ≈ 2μm
    @test Paths.trace(style(pa[end]), pathlength(pa[end])) ≈ 20μm
    # The route's hooks have the styles of the hooks they are fused to
    @test hook_style(hooks(rc).p0) == Paths.Trace(4μm)

    # Attachments on the taper are kept
    g, _, rc = route_graph(Paths.CPW(10μm, 6μm), Paths.CPW(20μm, 12μm))
    cs = CoordinateSystem("dot", nm)
    place!(cs, centered(Rectangle(2μm, 2μm)), GDSMeta(2))
    attach!(rc, sref(cs), 300μm)
    plan(g; log_dir=nothing)
    pa = SchematicDrivenLayout.path(rc)
    @test length(refs(pa)) == 1
    @test all(undecorated(style(n)) isa Paths.TaperCPW for n in pa)

    # A hook without a style can't resolve the taper
    a = Path(0.0μm, 0.0μm; name="a")
    straight!(a, 100μm, Paths.CPW(10μm, 6μm))
    g = SchematicGraph("bare")
    na = add_node!(g, a)
    ns = add_node!(g, Spacer(500μm, 300μm; name="s"))
    route!(
        g,
        Paths.StraightAnd90(50μm),
        na => :p1,
        ns => :p1_west,
        Paths.Taper(),
        GDSMeta()
    )
    logger = Test.TestLogger()
    with_logger(logger) do
        return plan(g; log_dir=nothing, strict=:no)
    end
    exceptions = [
        first(log.kwargs[:exception]) for
        log in logger.logs if haskey(log.kwargs, :exception)
    ]
    @test only(exceptions) isa ArgumentError
    @test contains(sprint(showerror, only(exceptions)), "s=>:p1_west is not a `StyledHook`")

    # A path's hook has the cross section at its end, so a variable-width trace resolves from
    # its width there
    g, b, rc = route_graph(Paths.Trace(t -> 10μm + t / 10), Paths.CPW(20μm, 12μm))
    plan(g; log_dir=nothing)
    pa = SchematicDrivenLayout.path(rc)
    @test Paths.trace(style(pa[1]), 0μm) + 2 * Paths.gap(style(pa[1]), 0μm) ≈ 20μm
    # A hook style that is neither a `Trace` nor a `CPW`
    g, b, rc = route_graph(Paths.Strands(2μm, 2μm, 2μm, 3), Paths.CPW(20μm, 12μm))
    logger = Test.TestLogger()
    with_logger(logger) do
        return plan(g; log_dir=nothing, strict=:no)
    end
    exception = only(
        first(l.kwargs[:exception]) for l in logger.logs if haskey(l.kwargs, :exception)
    )
    @test contains(sprint(showerror, exception), "a=>:p1 has style 3 strands")
    @test isnothing(rc._taper_ends)
    # The width of a variable-width hook style at the hook is unknown
    na = only(filter(n -> component(n) isa Path && component(n).name == "a", nodes(g)))
    @test_throws "a=>:p1 has style Trace with variable width" SchematicDrivenLayout._taper_end_style(
        rc,
        StyledHook(PointHook(0μm, 0μm, 0°), Paths.Trace(t -> 10μm + t / 10)),
        na => :p1
    )
    # A plan that can't resolve the taper drops the one from an earlier plan
    g, b, rc = route_graph(Paths.CPW(10μm, 6μm), Paths.CPW(20μm, 12μm))
    plan(g; log_dir=nothing)
    SchematicDrivenLayout.path(rc)
    setstyle!(b[1], Paths.Strands(2μm, 2μm, 2μm, 3))
    with_logger(NullLogger()) do
        return plan(g; log_dir=nothing, strict=:no)
    end
    @test isnothing(rc._taper_ends)
    @test isempty(rc._path)
end

@testitem "Planning routes again" setup = [CommonTestSetup, RouteBetweenPathsSetup] begin
    # Planning again draws the same centerline, with or without route-local waypoints
    for waypoints in ([], [Point(200.0, 100.0)μm])
        gw, _, rcw = route_graph(Paths.CPW(10μm, 6μm), Paths.CPW(20μm, 12μm); waypoints)
        plan(gw; log_dir=nothing)
        ends = [p1(n.seg) for n in SchematicDrivenLayout.path(rcw)]
        plan(gw; log_dir=nothing)
        @test [p1(n.seg) for n in SchematicDrivenLayout.path(rcw)] == ends
        @test isempty(waypoints) || Point(300.0, 100.0)μm in ends
    end
    # A plain route planned twice and drawn once goes through its route-local waypoint
    gw, _, rcw = route_graph(
        Paths.CPW(10μm, 6μm),
        Paths.CPW(10μm, 6μm);
        waypoints=[Point(200.0, 100.0)μm],
        route_sty=Paths.CPW(10μm, 6μm)
    )
    plan(gw; log_dir=nothing)
    plan(gw; log_dir=nothing)
    @test Point(300.0, 100.0)μm in [p1(n.seg) for n in SchematicDrivenLayout.path(rcw)]
    # Waypoints assigned after a plan are route-local at the next plan
    gw, _, rcw = route_graph(
        Paths.CPW(10μm, 6μm),
        Paths.CPW(10μm, 6μm);
        waypoints=[Point(200.0, 100.0)μm],
        route_sty=Paths.CPW(10μm, 6μm)
    )
    plan(gw; log_dir=nothing)
    rcw.r.waypoints = [Point(150.0, 200.0)μm]
    plan(gw; log_dir=nothing)
    ends = [p1(n.seg) for n in SchematicDrivenLayout.path(rcw)]
    @test Point(250.0, 200.0)μm in ends
    @test Point(300.0, 100.0)μm ∉ ends
    # So are ones changed in place
    function ends_after_edit(edit!)
        g, _, rc = route_graph(
            Paths.CPW(10μm, 6μm),
            Paths.CPW(10μm, 6μm);
            waypoints=[Point(200.0, 100.0)μm],
            route_sty=Paths.CPW(10μm, 6μm)
        )
        plan(g; log_dir=nothing)
        edit!(rc.r.waypoints)
        plan(g; log_dir=nothing)
        return rc.r.waypoints, [p1(n.seg) for n in SchematicDrivenLayout.path(rc)]
    end
    waypoints, ends = ends_after_edit(empty!)
    @test isempty(waypoints)
    @test Point(300.0, 100.0)μm ∉ ends
    waypoints, ends = ends_after_edit(w -> w[1] = Point(150.0, 200.0)μm)
    @test waypoints == [Point(250.0, 200.0)μm]
    @test Point(250.0, 200.0)μm in ends

    # A route with a generic taper is drawn again, but a schematic that was already built keeps
    # the route it was built with
    g, b, rc = route_graph(Paths.CPW(10μm, 6μm), Paths.CPW(20μm, 12μm))
    sch = plan(g; log_dir=nothing)
    check!(sch)
    build!(sch)
    function rendered_polygons()
        c = Cell("built", nm)
        render!(c, sch.coordinate_system; map_meta=_ -> GDSMeta())
        return points.(elements(flatten(c)))
    end
    before = rendered_polygons()
    b.p0 = Point(600.0, 400.0)μm
    plan(g; log_dir=nothing)
    @test length(rendered_polygons()) == length(before)
    @test p1(SchematicDrivenLayout.path(rc)) ≈ Point(600.0, 400.0)μm

    # and keeps its track in a channel
    channel = Path(200.0μm, 200.0μm)
    straight!(channel, 200μm, Paths.Trace(40μm))
    rule = Paths.SingleChannelRouting(
        Paths.RouteChannel(channel),
        Paths.StraightAnd90(20μm),
        20μm
    )
    g, b, rc = route_graph(Paths.CPW(4μm, 2μm), Paths.CPW(8μm, 4μm); rule)
    plan(g; log_dir=nothing)
    ends = [p1(n.seg) for n in SchematicDrivenLayout.path(rc)]
    plan(g; log_dir=nothing)
    @test [p1(n.seg) for n in SchematicDrivenLayout.path(rc)] == ends
    @test collect(values(rule.segment_tracks)) == [1]
end
