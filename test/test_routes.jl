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

@testitem "Dubins routing" setup = [CommonTestSetup] begin
    import Random
    P = DeviceLayout.Paths

    # Independent reference: closed-form word lengths from Shkel & Lumelsky (2001),
    # evaluated in BigFloat. The solver uses a tangent-circle construction instead.
    function shkel_length(x, y, φ)
        x, y, φ = big(x), big(y), big(φ)
        d = hypot(x, y)
        θ = iszero(d) ? big(0) : atan(y, x)
        a = mod2pi(-θ)
        b = mod2pi(φ - θ)
        sa, ca, sb, cb, cab = sin(a), cos(a), sin(b), cos(b), cos(a - b)
        lengths = BigFloat[]
        psq = 2 + d^2 - 2cab + 2d * (sa - sb) # LSL
        if psq >= 0
            t = atan(cb - ca, d + sa - sb)
            push!(lengths, mod2pi(t - a) + sqrt(psq) + mod2pi(b - t))
        end
        psq = 2 + d^2 - 2cab + 2d * (sb - sa) # RSR
        if psq >= 0
            t = atan(ca - cb, d - sa + sb)
            push!(lengths, mod2pi(a - t) + sqrt(psq) + mod2pi(t - b))
        end
        psq = -2 + d^2 + 2cab + 2d * (sa + sb) # LSR
        if psq >= 0
            p = sqrt(psq)
            t = atan(-ca - cb, d + sa + sb) - atan(big(-2), p)
            push!(lengths, mod2pi(t - a) + p + mod2pi(t - b))
        end
        psq = -2 + d^2 + 2cab - 2d * (sa + sb) # RSL
        if psq >= 0
            p = sqrt(psq)
            t = atan(ca + cb, d - sa - sb) - atan(big(2), p)
            push!(lengths, mod2pi(a - t) + p + mod2pi(b - t))
        end
        c = (6 - d^2 + 2cab + 2d * (sa - sb)) / 8 # RLR
        if abs(c) <= 1
            p = mod2pi(2 * big(π) - acos(c))
            t = mod2pi(a - atan(ca - cb, d - sa + sb) + p / 2)
            push!(lengths, t + p + mod2pi(a - b - t + p))
        end
        c = (6 - d^2 + 2cab + 2d * (sb - sa)) / 8 # LRL
        if abs(c) <= 1
            p = mod2pi(2 * big(π) - acos(c))
            t = mod2pi(-a - atan(ca - cb, d + sa - sb) + p / 2)
            push!(lengths, t + p + mod2pi(b - a - t + p))
        end
        return Float64(minimum(lengths))
    end

    # Pose reached by drawing the solution with DeviceLayout segments, independent of
    # the solver's own forward propagation
    function drawn_pose(sol)
        pa = Path(Point(0.0, 0.0))
        P._draw_dubins_leg!(pa, sol, 1.0, Paths.Trace(0.1))
        isempty(pa) && return 0.0, 0.0, 0.0
        q = p1(pa)
        return q.x, q.y, uconvert(NoUnits, α1(pa))
    end
    function pose_error(sol, x, y, φ)
        xd, yd, φd = drawn_pose(sol)
        return max(hypot(xd - x, yd - y), abs(rem2pi(φd - φ, RoundNearest)))
    end

    @testset "Solver" begin
        # Analytic cases
        sol = P.dubins_path(0, 0, 0)
        @test sol.length == 0
        sol = P.dubins_path(5, 0, 0)
        @test sol.params == (0.0, 5.0, 0.0) && String(sol.word)[2] == 'S'
        sol = P.dubins_path(1, 1, π / 2) # Left quarter circle
        @test sol.length ≈ π / 2
        @test count(!iszero, sol.params) == 1
        sol = P.dubins_path(1, -1, -π / 2) # Right quarter circle
        @test sol.length ≈ π / 2
        @test count(!iszero, sol.params) == 1
        sol = P.dubins_path(-3, 0, 0) # Directly behind: forward loop, never reverse
        @test sol.length ≈ 2π + 3
        @test all(>=(0), sol.params)
        sol = P.dubins_path(0, 0, π) # Coincident, opposite heading
        @test sol.length ≈ 7π / 3
        @test sol.word in (:RLR, :LRL)
        @test P.dubins_path(0, 4, 0).length ≈ 2π # Two semicircles, zero straight

        # Near-full loop is a real loop, not roundoff to be dropped
        ε = 1e-6
        sol = P.dubins_path(sin(2π - ε), 1 - cos(2π - ε), 2π - ε)
        @test sol.length ≈ 2π - ε atol = 1e-12
        @test pose_error(sol, sin(2π - ε), 1 - cos(2π - ε), 2π - ε) < 1e-14
        # Headings within roundoff of 0 or 2π do not add a loop
        @test P.dubins_path(5, 0, 2π - 1e-15).length ≈ 5
        @test P.dubins_path(5, 0, -1e-15).length ≈ 5
        # Short straights keep full precision
        @test P.dubins_path(1e-6, 0, 0).params == (0.0, 1e-6, 0.0)

        # Random poses: matches reference length, reaches the target, nonnegative params,
        # and every word wins somewhere
        rng = Random.Xoshiro(1)
        winners = Set{Symbol}()
        for _ = 1:2000
            sc = rand(rng, (0.1, 1.0, 3.0, 10.0))
            x, y = sc * (2 * rand(rng) - 1), sc * (2 * rand(rng) - 1)
            φ = 2π * rand(rng) - π
            sol = P.dubins_path(x, y, φ)
            push!(winners, sol.word)
            @test sol.length ≈ shkel_length(x, y, φ) atol = 1e-9
            @test pose_error(sol, x, y, φ) < 1e-12 * (1 + hypot(x, y))
            @test all(v -> isfinite(v) && v >= 0, sol.params)

            # Reflection across the x axis swaps L and R
            ref = P.dubins_path(x, -y, -φ)
            @test ref.length ≈ sol.length atol = 1e-12
            @test ref.word == Symbol(replace(String(sol.word), 'L' => 'R', 'R' => 'L'))
        end
        @test winners == Set(P._DUBINS_WORDS)

        # Ties are broken deterministically: symmetric cases pick the earlier word
        @test P.dubins_path(-3, 0, 0).word == :LSL
    end

    @testset "Routes" begin
        rule = Paths.DubinsRouting(200μm)
        @test rule isa Paths.RouteRule
        @test_throws ArgumentError Paths.DubinsRouting(0μm)
        @test_throws ArgumentError Paths.DubinsRouting(-1.0)
        @test_throws ArgumentError Paths.DubinsRouting(Inf * μm)

        # Same pose: no new nodes
        pa = Path(Point(0.0μm, 0.0μm))
        route!(pa, Point(0μm, 0μm), 0°, rule, Paths.Trace(5μm))
        @test isempty(pa)

        # Target behind and at coincident position: forward loops
        for (tgt, α) in ((Point(-300μm, 0μm), 0°), (Point(0μm, 0μm), 180°))
            pa = Path(Point(0.0μm, 0.0μm))
            @test_logs route!(pa, tgt, α, rule, Paths.Trace(5μm))
            @test p1(pa) ≈ tgt atol = 1e-9μm
            @test isapprox_angle(α1(pa), α)
        end

        # Random routes in various units hit the endpoint without logging errors
        rng = Random.Xoshiro(2)
        for (r, z, sc) in ((200.0, 0.0, 1.0), (0.2mm, 0.0nm, 1μm), (50_000nm, 0.0μm, 1μm))
            rule = Paths.DubinsRouting(r)
            for _ = 1:100
                pa = Path(
                    Point(z, z) + sc * Point(1000rand(rng) - 500, 1000rand(rng) - 500),
                    α0=360° * rand(rng)
                )
                tgt = sc * Point(1000rand(rng) - 500, 1000rand(rng) - 500)
                α = 720° * rand(rng) - 360°
                @test_logs route!(pa, tgt, α, rule, Paths.Trace(sc))
                @test all(pa) do n
                    seg = segment(n)
                    return pathlength(seg) > zero(pathlength(seg)) &&
                           (seg isa Paths.Straight || (seg isa Paths.Turn && seg.r == r))
                end
            end
        end

        # Translating and rotating both ends, or scaling everything, preserves the shape
        rule = Paths.DubinsRouting(200μm)
        len(p0, a0, p1, a1, rule) =
            pathlength(Path(Route(rule, p0, p1, a0, a1), Paths.Trace(5μm)))
        rot = Rotation(37°)
        shift = Translation(Point(123μm, -45μm))
        for (q, a) in (
            (Point(300μm, 50μm), 200°),
            (Point(-100μm, 20μm), 90°),
            (Point(900μm, -400μm), 10°)
        )
            L0 = len(Point(0.0μm, 0.0μm), 0°, q, a, rule)
            @test len(shift(Point(0.0μm, 0.0μm)), 37°, shift(rot(q)), a + 37°, rule) ≈ L0
            @test len(Point(0.0μm, 0.0μm), 0°, 3q, a, Paths.DubinsRouting(600μm)) ≈ 3L0
        end

        # Waypoints with directions
        wps = [Point(300μm, 300μm), Point(-200μm, 500μm)]
        wds = [180°, -90°]
        r = Route(
            rule,
            Point(0.0μm, 0.0μm),
            Point(0.0μm, 0.0μm),
            0°,
            0°;
            waypoints=wps,
            waydirs=wds
        )
        pa = @test_logs Path(r, Paths.Trace(5μm))
        @test p1(pa) ≈ Point(0μm, 0μm) atol = 1e-9μm
        ends = [(p1(segment(n)), α1(segment(n))) for n in pa]
        for (w, d) in zip(wps, wds)
            @test any(e -> isapprox(e[1], w; atol=1e-9μm) && isapprox_angle(e[2], d), ends)
        end

        # Missing waypoint directions default to the chord between neighboring points
        pa = Path(Point(0.0μm, 0.0μm))
        @test_logs route!(
            pa,
            Point(1mm, 0μm),
            0°,
            rule,
            Paths.Trace(5μm);
            waypoints=copy(wps)
        )
        @test p1(pa) ≈ Point(1mm, 0μm) atol = 1e-9μm
        ends = [(p1(segment(n)), α1(segment(n))) for n in pa]
        chords = [atan(500.0, -200.0), atan(-300.0, 700.0)] # (0,0)→wps[2], wps[1]→(1mm,0)
        for (w, d) in zip(wps, chords)
            @test any(e -> isapprox(e[1], w; atol=1e-9μm) && isapprox_angle(e[2], d), ends)
        end

        # Mismatched waypoint directions log an error and draw a best effort
        pa = Path(Point(0.0μm, 0.0μm))
        @test_logs (:error, r"one direction") route!(
            pa,
            Point(1mm, 0μm),
            0°,
            rule,
            Paths.Trace(5μm);
            waypoints=copy(wps),
            waydirs=[90°]
        )
        @test p1(pa) ≈ Point(1mm, 0μm) atol = 1e-9μm

        # Tapers stay continuous across segments and end at the final width
        sty = Paths.TaperTrace(10μm, 2μm)
        pa = Path(Point(0.0μm, 0.0μm))
        route!(pa, Point(1mm, 0.5mm), 30°, rule, sty)
        @test length(pa) == 3
        @test Paths.width(style(pa[1]), 0μm) ≈ 10μm
        @test Paths.width(style(pa[end]), pathlength(pa[end])) ≈ 2μm
        for i = 1:(length(pa) - 1)
            @test Paths.width(style(pa[i]), pathlength(pa[i])) ≈
                  Paths.width(style(pa[i + 1]), 0μm)
        end
        @test iszero(sty.length) # Caller's style is not modified

        # Overlay tapers likewise, without modifying the caller's style
        osty = Paths.OverlayStyle(
            sty,
            Paths.Style[Paths.TaperTrace(20μm, 4μm)],
            DeviceLayout.Meta[GDSMeta(2)]
        )
        pa = Path(Point(0.0μm, 0.0μm))
        route!(pa, Point(1mm, 0.5mm), 30°, rule, osty)
        @test Paths.width(style(pa[end]).overlay[1], pathlength(pa[end])) ≈ 4μm
        @test iszero(osty.s.length) && iszero(osty.overlay[1].length)

        # Decorations are split among segments; one at a boundary is not duplicated
        L = pathlength(pa)
        bounds = cumsum([pathlength(n) for n in pa])[1:(end - 1)]
        cs = CoordinateSystem("dot", nm)
        render!(cs, Rectangle(1μm, 1μm), GDSMeta())
        tmp = Path(Point(0.0nm, 0.0nm))
        straight!(tmp, L, Paths.Trace(5μm))
        attach!(tmp, sref(cs), vcat(range(zero(L), L, length=5), bounds))
        pa = Path(Point(0.0μm, 0.0μm))
        route!(pa, Point(1mm, 0.5mm), 30°, rule, style(tmp[1]))
        @test sum(n -> length(style(n).ts), pa) == 7

        # Hook to hook
        h0 = PointHook(Point(0.0μm, 0.0μm), 0°)
        h1 = PointHook(Point(-100μm, 50μm), 90°) # in_direction
        pa = @test_logs Path(Route(rule, h0, h1), Paths.Trace(5μm))
        @test p1(pa) ≈ h1.p atol = 1e-9μm
        @test isapprox_angle(α1(pa), h1.in_direction)

        # Within a CompoundRouteRule
        crule =
            Paths.CompoundRouteRule([Paths.StraightAnd90(50μm), Paths.DubinsRouting(100μm)])
        r = Route(
            crule,
            Point(0.0μm, 0.0μm),
            Point(-300μm, 800μm),
            0°,
            200°;
            waypoints=[Point(500μm, 200μm)],
            waydirs=[90°]
        )
        pa = @test_logs Path(r, [Paths.Trace(5μm), Paths.Trace(5μm)])
        @test p1(pa) ≈ Point(-300μm, 800μm) atol = 1e-9μm
        @test isapprox_angle(α1(pa), 200°)
    end
end
