@testitem "Line-arc rounding" setup = [CommonTestSetup] begin
    using LinearAlgebra
    using DeviceLayout.Curvilinear:
        arc_arc_cornerindices,
        edge_type_at_vertex,
        line_arc_cornerindices,
        rounded_corner_segment_line_arc

    # 24×16μm rectangle with 13 arc features covering various arc sweeps,
    # angles between straight lines, and tangency types (internal/external).
    #
    # Exterior (10 arcs):
    #   Bottom (y=0): B1 130° bump, B2 90° notch, B3 60° arc notch
    #   Right (x=W):  R1 270° notch, R2 180° notch
    #   Top (y=H):    T1 60° arc bump, T2 90° bump, T3 120° arc tab
    #   Left (x=0):   L1 270° bump, L2 180° bump
    #
    # Interior holes (3 pie-slice arcs, forming a halo via CurvilinearRegion):
    #   H1 90° arc  at (12, 8)μm r=3μm    (like T2)
    #   H2 60° arc  at (7, 8)μm  r=2.5μm  (like T1)
    #   H3 120° arc at (18, 8)μm r=2μm    (like T3)

    W = 24.0μm
    H = 16.0μm

    # Build a feature where a straight line from edge_pt at line_angle
    # meets a clockwise arc (centered at edge_pt) sweeping arc_sweep back to the edge.
    function make_edge_feature(edge_pt, line_angle, arc_sweep, r)
        pk = edge_pt + Point(r * cos(line_angle), r * sin(line_angle))
        end_angle = line_angle - arc_sweep
        rt = edge_pt + Point(r * cos(end_angle), r * sin(end_angle))
        α0 = atan((pk - edge_pt).y, (pk - edge_pt).x) - π / 2
        arc = Paths.Turn(-arc_sweep, r, p0=pk, α0=α0)
        return (; left=edge_pt, peak=pk, right=rt, arc=arc)
    end

    # Bottom edge
    b1 = make_edge_feature(Point(2.0μm, 0.0μm), 130.0 * π / 180, 130.0 * π / 180, 1.5μm)
    b2 = make_edge_feature(Point(7.0μm, 0.0μm), π / 2, π / 2, 2.0μm)
    b3 = make_edge_feature(Point(12.0μm, 0.0μm), π / 3, π / 3, 2.0μm)

    # Right edge: R1 270° notch (center inside polygon)
    r1_r = 1.0μm
    r1_cy = 4.0μm
    r1_bot = Point(W, r1_cy - r1_r)
    r1_top = Point(W, r1_cy + r1_r)
    r1_O = Point(W - r1_r, r1_cy)
    r1_R = r1_r * sqrt(2)
    r1_α0 = atan((r1_bot - r1_O).y, (r1_bot - r1_O).x) - π / 2
    r1_arc = Paths.Turn(-3π / 2, r1_R, p0=r1_bot, α0=r1_α0)

    # Right edge: R2 180° notch
    r2_r = 1.0μm
    r2_cy = 11.0μm
    r2_bot = Point(W, r2_cy - r2_r)
    r2_top = Point(W, r2_cy + r2_r)
    r2_arc = Paths.Turn(-π, r2_r, p0=r2_bot, α0=π)

    # Top edge (right to left): T1 60° arc bump (120° between lines)
    t1_r = 1.5μm
    t1_x = 18.0μm
    t1_right = Point(t1_x + t1_r, H)
    t1_center = Point(t1_x, H)
    t1_peak = t1_center + Point(t1_r * cos(π / 3), t1_r * sin(π / 3))
    t1_left = t1_center
    t1_α0 = atan((t1_right - t1_center).y, (t1_right - t1_center).x) + π / 2
    t1_arc = Paths.Turn(π / 3, t1_r, p0=t1_right, α0=t1_α0)

    # Top edge: T2 90° bump
    t2_r = 2.0μm
    t2_x = 12.0μm
    t2_right = Point(t2_x + t2_r, H)
    t2_center = Point(t2_x, H)
    t2_peak = Point(t2_x, H + t2_r)
    t2_left = Point(t2_x, H)
    t2_α0 = atan((t2_right - t2_center).y, (t2_right - t2_center).x) + π / 2
    t2_arc = Paths.Turn(π / 2, t2_r, p0=t2_right, α0=t2_α0)

    # Top edge: T3 120° arc tab (60° between lines)
    t3_r = 2.0μm
    t3_x = 4.0μm
    t3_right = Point(t3_x + t3_r, H)
    t3_center = Point(t3_x, H)
    t3_peak = t3_center + Point(t3_r * cos(2π / 3), t3_r * sin(2π / 3))
    t3_left = Point(t3_x, H)
    t3_α0 = atan((t3_right - t3_center).y, (t3_right - t3_center).x) + π / 2
    t3_arc = Paths.Turn(2π / 3, t3_r, p0=t3_right, α0=t3_α0)

    # Left edge: L1 270° bump (center outside polygon, protruding leftward)
    l1_r = 1.0μm
    l1_cy = 12.0μm
    l1_top = Point(0.0μm, l1_cy + l1_r)
    l1_bot = Point(0.0μm, l1_cy - l1_r)
    l1_O = Point(-l1_r, l1_cy)
    l1_R = l1_r * sqrt(2)
    l1_α0 = atan((l1_top - l1_O).y, (l1_top - l1_O).x) + π / 2
    l1_arc = Paths.Turn(3π / 2, l1_R, p0=l1_top, α0=l1_α0)

    # Left edge: L2 180° bump (protruding leftward)
    l2_r = 0.5μm
    l2_cy = 5.0μm
    l2_top = Point(0.0μm, l2_cy + l2_r)
    l2_bot = Point(0.0μm, l2_cy - l2_r)
    l2_arc = Paths.Turn(π, l2_r, p0=l2_top, α0=π)

    # H1: 90° pie-slice hole at (12, 8)
    hole_center = Point(12.0μm, 8.0μm)
    hole_r = 3.0μm
    hole_p1 = hole_center + Point(hole_r, 0.0μm)   # (15, 8)
    hole_p2 = hole_center + Point(0.0μm, hole_r)    # (12, 11)
    hole_α0 = π / 2  # tangent at hole_p1 for counterclockwise arc centered at hole_center
    hole_arc = Paths.Turn(π / 2, hole_r, p0=hole_p1, α0=hole_α0)

    # Verify arc endpoints
    @test isapprox(Paths.p1(hole_arc), hole_p2, atol=0.1nm)
    @test isapprox(Paths.p1(b1.arc), b1.right, atol=0.1nm)
    @test isapprox(Paths.p1(b2.arc), b2.right, atol=0.1nm)
    @test isapprox(Paths.p1(b3.arc), b3.right, atol=0.1nm)
    @test isapprox(Paths.p1(r1_arc), r1_top, atol=0.1nm)
    @test isapprox(Paths.p1(r2_arc), r2_top, atol=0.1nm)
    @test isapprox(Paths.p1(t1_arc), t1_peak, atol=0.1nm)
    @test isapprox(Paths.p1(t2_arc), t2_peak, atol=0.1nm)
    @test isapprox(Paths.p1(t3_arc), t3_peak, atol=0.1nm)
    @test isapprox(Paths.p1(l1_arc), l1_bot, atol=0.1nm)
    @test isapprox(Paths.p1(l2_arc), l2_bot, atol=0.1nm)

    # Counterclockwise polygon: 30 vertices, 10 arcs, 20 line-arc corners
    pts = [
        Point(0.0μm, 0.0μm),  # 1
        b1.left,              # 2
        b1.peak,              # 3  [arc: 3→4]
        b1.right,             # 4
        b2.left,              # 5
        b2.peak,              # 6  [arc: 6→7]
        b2.right,             # 7
        b3.left,              # 8
        b3.peak,              # 9  [arc: 9→10]
        b3.right,             # 10
        Point(W, 0.0μm),      # 11
        r1_bot,               # 12 [arc: 12→13]
        r1_top,               # 13
        r2_bot,               # 14 [arc: 14→15]
        r2_top,               # 15
        Point(W, H),          # 16
        t1_right,             # 17 [arc: 17→18]
        t1_peak,              # 18
        t1_left,              # 19
        t2_right,             # 20 [arc: 20→21]
        t2_peak,              # 21
        t2_left,              # 22
        t3_right,             # 23 [arc: 23→24]
        t3_peak,              # 24
        t3_left,              # 25
        Point(0.0μm, H),      # 26
        l1_top,               # 27 [arc: 27→28]
        l1_bot,               # 28
        l2_top,               # 29 [arc: 29→30]
        l2_bot                # 30
    ]
    arcs = [b1.arc, b2.arc, b3.arc, r1_arc, r2_arc, t1_arc, t2_arc, t3_arc, l1_arc, l2_arc]
    arc_idx = [3, 6, 9, 12, 14, 17, 20, 23, 27, 29]
    cp = CurvilinearPolygon(pts, arcs, arc_idx)

    # Straight corners have both edges straight
    for i in [1, 2, 5, 8, 11, 16, 19, 22, 25, 26]
        e = edge_type_at_vertex(cp, i)
        @test e.incoming == :straight
        @test e.outgoing == :straight
    end

    # Line-arc corners: arc outgoing
    for (vtx, arc_ref) in [
        (3, b1.arc),
        (6, b2.arc),
        (9, b3.arc),
        (12, r1_arc),
        (14, r2_arc),
        (17, t1_arc),
        (20, t2_arc),
        (23, t3_arc),
        (27, l1_arc),
        (29, l2_arc)
    ]
        @test edge_type_at_vertex(cp, vtx).outgoing == arc_ref
    end

    # Line-arc corners: arc incoming
    for (vtx, arc_ref) in [
        (4, b1.arc),
        (7, b2.arc),
        (10, b3.arc),
        (13, r1_arc),
        (15, r2_arc),
        (18, t1_arc),
        (21, t2_arc),
        (24, t3_arc),
        (28, l1_arc),
        (30, l2_arc)
    ]
        @test edge_type_at_vertex(cp, vtx).incoming == arc_ref
    end

    # Renders without rounding
    cs = CoordinateSystem("no_round", nm)
    @test_nowarn place!(cs, cp, GDSMeta())
    @test_nowarn render!(Cell("no_round", nm), cs)

    # Apply rounding
    fillet_r = 0.3μm
    rounded = to_polygons(cp, Rounded(fillet_r))
    rounded_pts = points(rounded)
    @test length(rounded_pts) > 30

    # G1 continuity: no angle jump exceeds the circular_arc discretization step.
    # dθ_max = 2 * sqrt(2 * atol / r_min) is the max step from circular_arc.
    dθ_max = 2 * sqrt(2 * ustrip(nm, 1.0nm) / ustrip(nm, fillet_r))
    check_g1_continuity(rounded_pts, dθ_max)

    # Renders after rounding
    @test_nowarn render!(Cell("rounded", nm), let
        cs = CoordinateSystem("r", nm)
        place!(cs, rounded, GDSMeta())
        cs
    end)

    # Fillet radius larger than arc radius — should not error
    big_rounded = to_polygons(cp, Rounded(5.0μm))
    @test length(points(big_rounded)) > 0

    # CurvilinearRegion with three pie-slice holes (halo)

    # Hole 1: H1 90° arc (like T2) at (12, 8)
    hole1_pts = [hole_center, hole_p1, hole_p2]
    hole1_cp = CurvilinearPolygon(hole1_pts, [hole_arc], [2])

    @test edge_type_at_vertex(hole1_cp, 1).incoming == :straight
    @test edge_type_at_vertex(hole1_cp, 1).outgoing == :straight
    @test edge_type_at_vertex(hole1_cp, 2).outgoing == hole_arc
    @test edge_type_at_vertex(hole1_cp, 3).incoming == hole_arc

    # Hole 2: H2 60° arc (like T1) at (7, 8), r=2.5μm
    hole2_center = Point(7.0μm, 8.0μm)
    hole2_r = 2.5μm
    hole2_p1 = hole2_center + Point(hole2_r, 0.0μm)
    hole2_p2 = hole2_center + Point(hole2_r * cos(π / 3), hole2_r * sin(π / 3))
    hole2_arc = Paths.Turn(π / 3, hole2_r, p0=hole2_p1, α0=π / 2)
    @test isapprox(Paths.p1(hole2_arc), hole2_p2, atol=0.1nm)
    hole2_cp = CurvilinearPolygon([hole2_center, hole2_p1, hole2_p2], [hole2_arc], [2])

    # Hole 3: H3 120° arc (like T3) at (18, 8), r=2μm
    hole3_center = Point(18.0μm, 8.0μm)
    hole3_r = 2.0μm
    hole3_p1 = hole3_center + Point(hole3_r, 0.0μm)
    hole3_p2 = hole3_center + Point(hole3_r * cos(2π / 3), hole3_r * sin(2π / 3))
    hole3_arc = Paths.Turn(2π / 3, hole3_r, p0=hole3_p1, α0=π / 2)
    @test isapprox(Paths.p1(hole3_arc), hole3_p2, atol=0.1nm)
    hole3_cp = CurvilinearPolygon([hole3_center, hole3_p1, hole3_p2], [hole3_arc], [2])

    region = CurvilinearRegion(cp, [hole1_cp, hole2_cp, hole3_cp])

    # Renders without rounding
    cs_region = CoordinateSystem("region_no_round", nm)
    @test_nowarn place!(cs_region, region, GDSMeta())
    @test_nowarn render!(Cell("region_no_round", nm), cs_region)

    # Apply rounding to region
    region_polys = to_polygons(region, Rounded(fillet_r))
    @test length(region_polys) > 0

    # Each line-arc corner's fillet is geometrically valid (tangent points on arc/line,
    # endpoints, G1 tangency, radius, center distances, on-circle sweep). See
    # check_line_arc_fillets in CommonTestSetup.
    check_line_arc_fillets(cp, pts, fillet_r)

    # One two-arc triangle with a near-cusp arc-arc corner and two near-cusp line-arc corners
    # along the closing segment.
    cusp_a = Paths.Turn(90°, 2.0μm; p0=Point(0.0μm, 0.0μm), α0=0°)
    cusp_b = Paths.Turn(90°, 2.0μm; p0=Paths.p1(cusp_a), α0=271°)
    cusp_cp = CurvilinearPolygon(
        [Paths.p0(cusp_a), Paths.p1(cusp_a), Paths.p1(cusp_b)],
        [cusp_a, cusp_b],
        [1, 2]
    )
    cusp_r = 0.2μm
    cusp_min_angle = 2 * π / 180
    @test line_arc_cornerindices(cusp_cp) == [1, 3]
    @test arc_arc_cornerindices(cusp_cp) == [2]
    for i in line_arc_cornerindices(cusp_cp)
        edge = edge_type_at_vertex(cusp_cp, i)
        arc_is_outgoing = edge.outgoing != :straight
        arc_curve = arc_is_outgoing ? edge.outgoing : edge.incoming
        p_line =
            arc_is_outgoing ? cusp_cp.p[mod1(i - 1, length(cusp_cp.p))] :
            cusp_cp.p[mod1(i + 1, length(cusp_cp.p))]
        seg = rounded_corner_segment_line_arc(
            p_line,
            cusp_cp.p[i],
            arc_curve,
            arc_is_outgoing,
            cusp_r;
            min_angle=cusp_min_angle
        )
        @test !isnothing(seg)

        v_line = (cusp_cp.p[i] - p_line) / norm(cusp_cp.p[i] - p_line)
        line_direction = atan(v_line.y, v_line.x)
        arc_direction =
            Paths.direction(arc_curve, Paths.pathlength_nearest(arc_curve, seg.T_arc))
        if arc_is_outgoing
            @test isapprox_angle(Paths.α0(seg.fillet), line_direction; atol=1e-6)
            @test isapprox_angle(Paths.α1(seg.fillet), arc_direction; atol=1e-6)
        else
            @test isapprox_angle(Paths.α0(seg.fillet), arc_direction; atol=1e-6)
            @test isapprox_angle(Paths.α1(seg.fillet), line_direction + π; atol=1e-6)
        end
    end
    rounded_cusp =
        Curvilinear.round_to_curvilinearpolygon(cusp_cp, cusp_r; min_angle=cusp_min_angle)
    @test length(rounded_cusp.curves) == 5
    @test count(c -> isapprox(abs(c.r), cusp_r, atol=1.0nm), rounded_cusp.curves) == 3

    # round_to_curvilinearpolygon (SolidModel pipeline)
    # Verify that styled_loop produces a CurvilinearPolygon with fillet curves
    # at line-arc corners and trimmed original arcs.
    import DeviceLayout.SolidModels: styled_loop
    rounded_cp = styled_loop(cp, Rounded(fillet_r))
    @test rounded_cp isa CurvilinearPolygon

    # Original: 30 points, 10 arcs, 20 line-arc corners, 10 straight-straight corners.
    # Each rounded corner (line-arc or line-line) adds one point and one curve.
    # Expected: 30 + 20 + 10 = 60 points, 10 + 20 + 10 = 40 curves.
    @test length(DeviceLayout.points(rounded_cp)) == 60
    @test length(rounded_cp.curves) == 40
    @test length(rounded_cp.curve_start_idx) == 40

    # All fillet curves should have the requested radius
    for curve in rounded_cp.curves
        if curve.r ≈ fillet_r
            @test abs(curve.α) < 180.0°
        end
    end

    # Discretizing the rounded CurvilinearPolygon should produce a valid polygon
    rounded_from_sm = to_polygons(rounded_cp)
    @test length(DeviceLayout.points(rounded_from_sm)) > 50

    # G1 continuity: bound from smallest arc radius.
    r_min_arc = minimum(abs(curve.r) for curve in rounded_cp.curves)
    dθ_max_sm = max(dθ_max, 2 * sqrt(2 * ustrip(nm, 1.0nm) / ustrip(nm, r_min_arc)))
    check_g1_continuity(DeviceLayout.points(rounded_from_sm), dθ_max_sm)

    # Renders without error
    @test_nowarn render!(Cell("sm_rounded", nm), let
        cs = CoordinateSystem("smr", nm)
        place!(cs, rounded_cp, GDSMeta())
        cs
    end)

    # Nested line-arc rounding on a semicircle (bump shape).
    # Diameter along x-axis, arc bulging upward. Both corners are line-arc.
    # Round one corner, then both, verifying G1 continuity at each step.
    import DeviceLayout.SolidModels: styled_loop
    semi_arc = Paths.Turn(-π, 3.0μm, p0=Point(0.0μm, 0.0μm), α0=90.0°)
    semi_cp =
        CurvilinearPolygon([Point(0.0μm, 0.0μm), Point(6.0μm, 0.0μm)], [semi_arc], [1])
    r_la = 0.5μm
    v1 = Point(0.0, 0.0)μm
    v2 = Point(6.0, 0.0)μm

    # Round first line-arc corner
    pol1 = styled_loop(semi_cp, Rounded(r_la; p0=[v1], selection_tolerance=1nm))
    pol1_poly = to_polygons(pol1)
    pol1_pts = points(pol1_poly)
    @test length(pol1_pts) > 2

    # Round both line-arc corners
    pol2 = styled_loop(pol1, Rounded(r_la; p0=[v2], selection_tolerance=1nm))
    pol2_poly = to_polygons(pol2)
    pol2_pts = points(pol2_poly)
    @test length(pol2_pts) > length(pol1_pts)

    # G1 continuity check on fully rounded result
    dθ_max_la = 2 * sqrt(2 * ustrip(nm, 1.0nm) / ustrip(nm, r_la))
    check_g1_continuity(pol2_pts, dθ_max_la)

    # No output vertex should coincide with the original sharp corners
    for corner in [v1, v2]
        dists = [norm(p - corner) for p in pol2_pts]
        @test minimum(dists) > 0.01μm
    end

    # Renders without error
    @test_nowarn render!(Cell("nested_rounded", nm), let
        cs = CoordinateSystem("nr", nm)
        place!(cs, pol2_poly, GDSMeta())
        cs
    end)

    # Inverse_selection with line-arc corners
    # Rounding with inverse_selection targeting line-arc vertices should only round
    # the straight-straight corners, not the line-arc ones.
    using DeviceLayout.Curvilinear: line_arc_cornerindices
    import DeviceLayout.Polygons: cornerindices

    simple_cp = let
        # Rectangle with a semicircular bump: 6 vertices, 1 arc
        bump_arc = Paths.Turn(-π, 1.0μm, p0=Point(10.0μm, 2.0μm), α0=π)
        CurvilinearPolygon(
            [
                Point(0.0μm, 0.0μm),
                Point(10.0μm, 0.0μm),
                Point(10.0μm, 2.0μm),
                Point(10.0μm, 4.0μm),
                Point(10.0μm, 6.0μm),
                Point(0.0μm, 6.0μm)
            ],
            [bump_arc],
            [3]
        )
    end
    la_pts = simple_cp.p[line_arc_cornerindices(simple_cp)]
    inv_sty = Rounded(0.5μm; p0=la_pts, inverse_selection=true, selection_tolerance=1nm)
    # inverse_selection with line-arc p0: should select all straight-straight corners
    sc = cornerindices(simple_cp, inv_sty)
    @test sort(sc) == sort(cornerindices(simple_cp))
    # and no line-arc corners
    la = line_arc_cornerindices(simple_cp, inv_sty)
    @test isempty(la)

    # The inverse: selecting with those p0 points should select the line-arc corners
    fwd_sty = Rounded(0.5μm; p0=la_pts, selection_tolerance=1nm)
    la_fwd = line_arc_cornerindices(simple_cp, fwd_sty)
    @test sort(la_fwd) == sort(line_arc_cornerindices(simple_cp))
    sc_fwd = cornerindices(simple_cp, fwd_sty)
    @test isempty(sc_fwd)

    # Negative curve_start_idx
    # A negative curve_start_idx means the curve is parameterized in reverse.
    # Construct a simple polygon with a negative index and verify rounding works.
    neg_arc = Paths.Turn(π / 2, 2.0μm, p0=Point(2.0μm, 4.0μm), α0=-π / 2)
    neg_cp = CurvilinearPolygon(
        [
            Point(0.0μm, 0.0μm),
            Point(4.0μm, 0.0μm),
            Point(4.0μm, 2.0μm),   # p1(neg_arc)
            Point(2.0μm, 4.0μm),   # p0(neg_arc)
            Point(0.0μm, 2.0μm)
        ],
        [neg_arc],
        [-3]  # negative: curve between p[3] and p[4], parameterized from p[4] to p[3]
    )
    @test neg_cp.curve_start_idx[1] > 0  # constructor normalizes to positive

    # Plain rendering must work (catches invalid vertex/curve mismatch)
    neg_plain = to_polygons(neg_cp)
    @test length(points(neg_plain)) > 5

    # Rounded rendering
    neg_rounded = to_polygons(neg_cp, Rounded(0.3μm))
    @test length(points(neg_rounded)) > 5

    # Strict G1 continuity check on ALL vertices
    dθ_max_neg = 2 * sqrt(2 * ustrip(nm, 1.0nm) / ustrip(nm, 0.3μm))
    check_g1_continuity(points(neg_rounded), dθ_max_neg)

    # Containment: rounded polygon must stay within the bounding box of the plain polygon
    plain_pts = points(neg_plain)
    rounded_pts = points(neg_rounded)
    plain_xs = [p.x for p in plain_pts]
    plain_ys = [p.y for p in plain_pts]
    bbox_margin = 0.01μm
    for p in rounded_pts
        @test p.x >= minimum(plain_xs) - bbox_margin
        @test p.x <= maximum(plain_xs) + bbox_margin
        @test p.y >= minimum(plain_ys) - bbox_margin
        @test p.y <= maximum(plain_ys) + bbox_margin
    end

    # Equivalence with positive-index version: same point count
    pos_cp = CurvilinearPolygon(
        [
            Point(0.0μm, 0.0μm),
            Point(4.0μm, 0.0μm),
            Point(4.0μm, 2.0μm),
            Point(2.0μm, 4.0μm),
            Point(0.0μm, 2.0μm)
        ],
        [reverse(neg_arc)],
        [3]
    )
    pos_rounded = to_polygons(pos_cp, Rounded(0.3μm))
    @test length(rounded_pts) == length(points(pos_rounded))

    # Relative rounding with line-arc corners (SolidModel path)
    # RelativeRounded uses a fraction of edge length as radius.
    import DeviceLayout.SolidModels: styled_loop, round_to_curvilinearpolygon
    rel_cp = round_to_curvilinearpolygon(cp, 0.05; relative=true)
    @test rel_cp isa CurvilinearPolygon
    # Should have more curves than the original (fillets added)
    @test length(rel_cp.curves) > length(cp.curves)
    # Discretizes without error
    @test length(points(to_polygons(rel_cp))) > 30

    # Relative rounding via to_polygons(CurvilinearPolygon, Rounded) — discretization path
    # RelativeRounded produces a dimensionless radius; to_polygons must convert per-corner.
    rel_rounded = to_polygons(cp, RelativeRounded(0.15))
    @test length(points(rel_rounded)) > 30

    # Relative result should differ from absolute (different radius semantics)
    @test length(points(rel_rounded)) != length(rounded_pts) ||
          !isapprox(points(rel_rounded)[1], rounded_pts[1]; atol=0.1nm)

    # RelativeRounded with a p0 selection must not error on the unit promotion
    rect = Rectangle(10.0μm2nm, 10.0μm2nm)
    rr = to_polygons(
        RelativeRounded(0.15; p0=[Point(0μm2nm, 0μm2nm)], selection_tolerance=1nm)(rect)
    )
    @test length(points(rr)) > 20

    # Unitful issue addressed by Unitful.jl PR#845 bypassed
    rect = Rectangle(10.0μm2μm, 10.0μm2μm)
    cr = CurvilinearRegion(CurvilinearPolygon(points(rect)))
    rnd_μm2nm = Rounded(1.0μm2nm)
    poly = only(to_polygons(rnd_μm2nm(cr))) # Runs without error
    @test coordinatetype(poly) == typeof(1.00μm2μm)
    # Test no-holes bypasses difference2d -- point order would be different
    @test poly == to_polygons(cr.exterior, rnd_μm2nm)
    @test only(to_polygons(cr)) == to_polygons(cr.exterior)
end

@testitem "Horseshoe landing pad rounding" setup = [CommonTestSetup] begin
    using LinearAlgebra
    using DeviceLayout.Curvilinear: edge_type_at_vertex

    # Horseshoe-shaped landing pad: two concentric arcs (outer counterclockwise ~270°, inner clockwise ~289°)
    # connected by straight gap segments with a trace extension.
    # This tests large-sweep arcs where the two straight edges at each arc endpoint
    # approach from nearly opposite directions — a geometry not covered by the
    # rectangle-with-features test above.

    R = 340.0μm        # outer radius
    gap = 100.0μm      # gap between arcs
    trace = 280.0μm    # trace width at opening
    trace_height = 100.0μm  # trace extension length

    total = trace + 2gap
    θ = asin(total / (2R))

    outer_start = Point(R * cos(θ), R * sin(θ))
    outer_end = Point(R * cos(θ), -R * sin(θ))
    x1 = Point(R * cos(θ) + trace_height, -R * sin(θ))
    x2 = Point(x1.x, x1.y + gap)

    r_inner = R - gap
    ϕ = asin(-x2.y / r_inner)
    inner_start = Point(r_inner * cos(ϕ), -r_inner * sin(ϕ))
    inner_end = Point(r_inner * cos(ϕ), r_inner * sin(ϕ))
    x3 = Point(x2.x, -x2.y)
    x4 = Point(x1.x, -x1.y)

    # Outer arc: counterclockwise from outer_start to outer_end
    outer_α = 2π - 2θ
    outer_α0 = atan(outer_start.y, outer_start.x) + π / 2
    outer_arc = Paths.Turn(outer_α, R, p0=outer_start, α0=outer_α0)

    # Inner arc: clockwise from inner_start to inner_end
    inner_α = -(2π - 2ϕ)
    inner_α0 = atan(inner_start.y, inner_start.x) - π / 2
    inner_arc = Paths.Turn(inner_α, r_inner, p0=inner_start, α0=inner_α0)

    # Verify arc endpoints
    @test isapprox(Paths.p1(outer_arc), outer_end, atol=0.1nm)
    @test isapprox(Paths.p1(inner_arc), inner_end, atol=0.1nm)

    pts = [outer_start, outer_end, x1, x2, inner_start, inner_end, x3, x4]
    horseshoe = CurvilinearPolygon(pts, [outer_arc, inner_arc], [1, 5])

    # Edge type verification
    @test edge_type_at_vertex(horseshoe, 1).outgoing == outer_arc  # LINE→ARC
    @test edge_type_at_vertex(horseshoe, 2).incoming == outer_arc  # ARC→LINE
    @test edge_type_at_vertex(horseshoe, 5).outgoing == inner_arc  # LINE→ARC
    @test edge_type_at_vertex(horseshoe, 6).incoming == inner_arc  # ARC→LINE
    for i in [3, 4, 7, 8]
        @test edge_type_at_vertex(horseshoe, i).incoming == :straight
        @test edge_type_at_vertex(horseshoe, i).outgoing == :straight
    end

    # Renders without rounding
    @test_nowarn render!(
        Cell("horseshoe_no_round", nm),
        let
            cs = CoordinateSystem("hnr", nm)
            place!(cs, horseshoe, GDSMeta())
            cs
        end
    )

    # Apply rounding — all 8 corners should be rounded
    fillet_r = 30.0μm
    rounded = to_polygons(horseshoe, Rounded(fillet_r))
    rounded_pts = points(rounded)
    @test length(rounded_pts) > 8  # must have more vertices than the 8 original

    # G1 continuity check on horseshoe rounding.
    # dθ_max accounts for both the fillet discretization step and the adaptive
    # discretization of original arcs, using the smallest arc radius.
    r_min_horseshoe = min(abs(outer_arc.r), abs(inner_arc.r))
    dθ_max = max(
        2 * sqrt(2 * ustrip(nm, 1.0nm) / ustrip(nm, fillet_r)),
        2 * sqrt(2 * ustrip(nm, 1.0nm) / ustrip(nm, r_min_horseshoe))
    )
    check_g1_continuity(rounded_pts, dθ_max)

    # Verify rounding at ALL 8 original vertices: no output vertex should coincide
    # with any original corner. If rounding worked, every corner is replaced by a
    # fillet arc and the original sharp point is gone.
    labels =
        ["outer_start", "outer_end", "x1", "x2", "inner_start", "inner_end", "x3", "x4"]
    original_pts = [outer_start, outer_end, x1, x2, inner_start, inner_end, x3, x4]
    for (vi, orig_pt) in enumerate(original_pts)
        dists = [norm(p - orig_pt) for p in rounded_pts]
        d = minimum(dists)
        d <= 0.1μm && @info "Vertex $vi ($(labels[vi])) NOT rounded: min_dist=$d"
        @test d > 0.1μm
    end

    # Renders after rounding
    @test_nowarn render!(Cell("horseshoe_rounded", nm), let
        cs = CoordinateSystem("hr", nm)
        place!(cs, rounded, GDSMeta())
        cs
    end)

    # Same per-corner fillet property checks as the rectangle block, exercised here on the
    # horseshoe's large-sweep (~270°) arcs. See check_line_arc_fillets in CommonTestSetup.
    horseshoe_fillet_r = 20.0μm
    horseshoe_pts_list = [outer_start, outer_end, x1, x2, inner_start, inner_end, x3, x4]
    check_line_arc_fillets(horseshoe, horseshoe_pts_list, horseshoe_fillet_r)

    # SolidModel styled_loop test for horseshoe
    import DeviceLayout.SolidModels: styled_loop
    horseshoe_sm = styled_loop(horseshoe, Rounded(horseshoe_fillet_r))
    @test horseshoe_sm isa CurvilinearPolygon
    @test length(horseshoe_sm.curves) > length(horseshoe.curves)
end

@testitem "Degenerate line-arc fillet" setup = [CommonTestSetup] begin
    using LinearAlgebra
    using DeviceLayout.SolidModels

    # CurvilinearPolygon with a nearly-tangent line-arc corner.
    # When fillet_r ≈ arc_r, the fillet center C_f coincides with the arc
    # center O, producing NaN from (C_f - O) / norm(C_f - O).
    R = 150.0μm
    δ = 0.002  # rad, just above min_angle (1e-3)
    fillet_r = R * cos(δ)

    arc = Paths.Turn(90.0°, R; p0=Point(0.0μm, 0.0μm), α0=(rad2deg(δ))°)
    arc_end = Paths.p1(arc)
    top_y = max(arc_end.y, Paths.curvaturecenter(arc).y) + 200.0μm
    poly = CurvilinearPolygon(
        [
            Point(-500.0μm, 0.0μm),
            Point(0.0μm, 0.0μm),
            arc_end,
            Point(arc_end.x, top_y),
            Point(-500.0μm, top_y)
        ],
        [arc],
        [2]
    )

    @test_nowarn to_polygons(poly, Rounded(fillet_r))

    # Polygon with a tiny-angle Turn rendered into a SolidModel.
    # GMSH rejects arcs with very small sweep angles; the fix falls back to a line.
    tiny_arc = Paths.Turn(2.0°, 175.0μm; p0=Point(0.0μm, 0.0μm), α0=0.0°)
    tiny_end = Paths.p1(tiny_arc)
    margin = 20.0μm
    tiny_poly = CurvilinearPolygon(
        [
            Point(-margin, -margin),
            Point(0.0μm, -margin),
            Point(0.0μm, 0.0μm),
            tiny_end,
            Point(tiny_end.x, tiny_end.y + margin),
            Point(-margin, tiny_end.y + margin)
        ],
        [tiny_arc],
        [3]
    )

    sm = SolidModel("tiny_arc_test"; overwrite=true)
    SolidModels.gmsh.option.setNumber("General.Verbosity", 0)
    cs_sm = CoordinateSystem("tiny_arc_sm", nm)
    place!(cs_sm, tiny_poly, GDSMeta(0, 0))
    @test_nowarn render!(sm, cs_sm)
end

@testitem "Fillets overlapping on a side" setup = [CommonTestSetup] begin
    using DeviceLayout.Polygons: signed_area, area
    using DeviceLayout.SolidModels: styled_loop
    # A polygon is simple if unioning it doesn't change its area
    is_simple(q) =
        isapprox(abs(signed_area(q)), sum(area.(to_polygons(union2d(q)))); rtol=1e-8)

    # Region of a circle cut by a rectangle. On the 1.97 μm bottom side, the line-line
    # fillet at (1, 0.4) μm takes 1 μm and the line-arc fillet at the circle 1.54 μm.
    t = Paths.Turn(
        (atand(sqrt(8)) - asind(0.4 / 3))°,
        3.0μm;
        p0=Point(sqrt(9 - 0.16)μm, 0.4μm),
        α0=(90 + asind(0.4 / 3))°
    )
    cut = CurvilinearPolygon(
        [Point(1.0μm, sqrt(8)μm), Point(1.0μm, 0.4μm), Point(sqrt(9 - 0.16)μm, 0.4μm)],
        [t],
        [3]
    )
    @test is_simple(to_polygons(cut, Rounded(1.0μm)))
    # The line-line corner keeps its fillet; the line-arc corner is left sharp
    rounded = styled_loop(cut, Rounded(1.0μm))
    @test length(rounded.curves) == 2
    @test Point(sqrt(9 - 0.16)μm, 0.4μm) in rounded.p

    # Lens: short straight sides between two line-arc corners each
    a1 = Paths.Turn(-30°, 5.0μm; p0=Point(1.5μm, 0.0μm), α0=90°)
    e = Paths.p1(a1)
    e_mirror = Point(1.5μm - e.x, e.y)
    a2 = Paths.Turn(-30°, 5.0μm; p0=e_mirror, α0=300°)
    lens = CurvilinearPolygon(
        [Point(0.0μm, 0.0μm), Point(1.5μm, 0.0μm), e, e_mirror],
        [a1, a2],
        [2, 4]
    )
    # Fillets that fit: all four corners round
    @test length(styled_loop(lens, Rounded(0.6μm)).curves) == 6
    @test is_simple(to_polygons(lens, Rounded(0.6μm)))
    # Each corner's fillet takes more than half of its side, and the two on each side take the
    # same: all four corners stay sharp
    @test length(styled_loop(lens, Rounded(1.0μm)).curves) == 2
    @test is_simple(to_polygons(lens, Rounded(1.0μm)))

    # A 0.59 μm cut arc between two line-arc corners: fillets that fit trim both of its ends;
    # larger ones would cross on it, so one is skipped
    cap =
        only(
            intersect2d_curved(
                Circle(Point(2.8, 2.0)μm, 5.27μm),
                Rectangle(Point(-2.0, 1.2)μm, Point(1.0, 4.7)μm)
            )
        ).exterior
    @test length(styled_loop(cap, Rounded(0.3μm)).curves) == 6
    @test length(styled_loop(cap, Rounded(0.85μm)).curves) == 5
    @test is_simple(to_polygons(cap, Rounded(0.85μm)))

    # Two arc-arc corners on each 0.39 μm arc: the fillet at (3.25, ±3.80) μm fits by itself,
    # and the one at (2.875, ±3.90) μm, which takes more of the arc, is left out. The
    # vertices at y = 0, where two arcs of one circle meet, are smooth and never rounded.
    lens2 = only(
        intersect2d_curved(
            Circle(zero(Point{typeof(1.0μm)}), 5.0μm),
            Circle(Point(6.0, 0.0)μm, 5.0μm)
        )
    )
    tri = only(intersect2d_curved(lens2, Circle(Point(2.0, 0.0)μm, 4.0μm))).exterior
    @test is_simple(to_polygons(tri, Rounded(0.6μm)))
    kept = styled_loop(tri, Rounded(0.6μm)).p
    @test all(p -> (p in kept) == (p.x ≈ 2.875μm || abs(p.y) < 1e-9μm), tri.p)

    # Plain polygons, through GDS (`_round_poly`) and SolidModel (`styled_loop`) rendering.
    # On the 3 μm left side, two equal 1.6 μm fillets: both corners stay sharp. On the slanted
    # side, the fillet at (12, 3) μm takes more and is left out. The same corners stay sharp
    # whatever the start vertex or orientation of the list.
    trap = Polygon([
        Point(0.0, 0.0)μm,
        Point(10.0, 0.0)μm,
        Point(12.0, 3.0)μm,
        Point(0.0, 3.0)μm
    ])
    sharp = Set([Point(0.0, 0.0)μm, Point(12.0, 3.0)μm, Point(0.0, 3.0)μm])
    @test is_simple(to_polygons(Rounded(1.6μm)(trap)))
    for t in (trap, Polygon(circshift(points(trap), 1)), Polygon(reverse(points(trap))))
        @test Set(filter(in(points(to_polygons(Rounded(1.6μm)(t)))), points(t))) == sharp
        @test Set(filter(in(styled_loop(t, Rounded(1.6μm)).p), points(t))) == sharp
    end
    # Two 2 μm fillets on each 3 μm side: the rectangle stays a rectangle
    rect = Polygon(points(Rectangle(3.0μm, 10.0μm)))
    @test points(to_polygons(Rounded(2.0μm)(rect))) == points(rect)
    @test isempty(styled_loop(rect, Rounded(2.0μm)).curves)

    # A fillet that takes more than its 1.1 μm side by itself is left out, whatever its
    # neighbors do
    kite = Polygon([
        Point(0.0, 0.0)μm,
        Point(2.0, 0.0)μm,
        Point(2 + 1.1cosd(130), 1.1sind(130))μm,
        Point(1.1cosd(40), 1.1sind(40))μm
    ])
    @test points(to_polygons(Rounded(1.0μm)(kite))) == points(kite)
    @test isempty(styled_loop(kite, Rounded(1.0μm)).curves)

    # Fillets that exactly fit keep their corners rounded, though the sum of their lengths
    # exceeds the side in floating point
    rr = Rotation(37°)(Polygon(points(Rectangle(2.0μm, 5.0μm))))
    sty = Rounded(1.0μm; min_side_len=0.0μm)
    @test !any(in(points(to_polygons(sty(rr)))), points(rr))
    @test length(styled_loop(rr, sty).curves) == 4
    # The same without units, where fits are checked to within 0.001
    rr0 = Rotation(37°)(Polygon(points(Rectangle(2.0, 5.0))))
    sty0 = Rounded(1.0; min_side_len=0.0)
    @test !any(in(points(to_polygons(sty0(rr0)))), points(rr0))
    @test length(styled_loop(rr0, sty0).curves) == 4
    rect0 = Polygon(points(Rectangle(3.0, 10.0)))
    @test points(to_polygons(Rounded(2.0)(rect0))) == points(rect0)
    @test isempty(styled_loop(rect0, Rounded(2.0)).curves)

    # A side runs across a vertex left unrounded as collinear: the 60° corner at the origin
    # keeps its 1.73 μm fillet, though a collinear vertex lies 1.2 μm along its side. The
    # fillet replaces the vertex, so the outline doesn't run out to it and back. The same goes
    # for a repeated collinear vertex.
    A, B, C = Point(0.0, 0.0)μm, Point(10.0, 0.0)μm, Point(5.0, 5sqrt(3))μm
    equi = Polygon([A, B, C])
    mid, D = A + 0.12 * (C - A), Point(1.2, 0.0)μm
    for (p, v) in ((Polygon([A, B, C, mid]), mid), (Polygon([A, D, D, B, C]), D))
        q = to_polygons(Rounded(1.0μm)(p))
        @test abs(signed_area(q)) ≈ abs(signed_area(to_polygons(Rounded(1.0μm)(equi))))
        @test !(v in points(q))
        c = styled_loop(p, Rounded(1.0μm))
        @test length(c.curves) == 3
        @test !(v in c.p)
    end
    # A repeated vertex is a zero-length side, whether or not `min_side_len` would skip it.
    # `styled_loop` removes repeated points from the polygon it's given, so each call builds
    # its own.
    rep() = Polygon([A, D, D, B, C])
    for sty in (Rounded(1.0μm; min_side_len=0.0μm), RelativeRounded(0.2))
        @test abs(signed_area(to_polygons(sty(rep())))) ≈
              abs(signed_area(to_polygons(styled_loop(rep(), sty))))
    end
    # The same next to an arc, with the vertex before or after the arc in the list
    sty = Rounded(0.5μm; min_side_len=0.0μm)
    cut_mid =
        CurvilinearPolygon([cut.p[1], Point(1.0μm, 0.7μm), cut.p[2], cut.p[3]], [t], [4])
    cut_mid2 =
        CurvilinearPolygon([cut.p[2], cut.p[3], cut.p[1], Point(1.0μm, 0.7μm)], [t], [2])
    for c in (cut_mid, cut_mid2)
        rc = styled_loop(c, sty)
        @test length(rc.curves) == 4
        @test !(Point(1.0μm, 0.7μm) in rc.p)
        @test abs(signed_area(to_polygons(rc))) ≈
              abs(signed_area(to_polygons(styled_loop(cut, sty))))
    end

    # `min_angle` can be an angle with units when calling `round_to_curvilinearpolygon` on
    # line-arc corners
    half_disk = CurvilinearPolygon(
        [Point(5.0, 0.0)μm, Point(-5.0, 0.0)μm],
        [Paths.Turn(180°, 5.0μm; p0=Point(5.0, 0.0)μm, α0=90°)],
        [1]
    )
    @test length(
        DeviceLayout.Curvilinear.round_to_curvilinearpolygon(
            half_disk,
            1.0μm;
            min_angle=1°
        ).curves
    ) == 3

    # `rounded_corner` gives the points of one fillet
    arc = rounded_corner(Point(10.0, 0.0)μm, Point(0.0, 0.0)μm, Point(0.0, 10.0)μm, 1.0μm)
    @test first(arc) ≈ Point(1.0, 0.0)μm
    @test last(arc) ≈ Point(0.0, 1.0)μm
    @test all(p -> isapprox(norm(p - Point(1.0, 1.0)μm), 1.0μm; atol=1e-6μm), arc)
end

@testitem "Un-roundable corner in line-line rounding producer" setup = [CommonTestSetup] begin
    # Call the SolidModels producer directly; `to_polygons(::Polygon, ::Rounded)` uses
    # the separate Polygons-module line-line rounding path.
    import DeviceLayout.SolidModels: round_to_curvilinearpolygon
    r = 5.0μm

    # Near-collinear corner: below min_angle, with sides long enough to pass min_side_len.
    ε = 0.005μm # ~5e-5 rad bend over a 100μm span, safely < min_angle
    collinear_poly = Polygon([
        Point(0.0μm, 0.0μm),
        Point(100.0μm, ε),
        Point(200.0μm, 0.0μm),
        Point(200.0μm, 100.0μm),
        Point(0.0μm, 100.0μm)
    ])
    collinear_rounded = round_to_curvilinearpolygon(collinear_poly, r)
    @test collinear_rounded isa CurvilinearPolygon
    @test any(p -> isapprox(p, Point(100.0μm, ε)), points(collinear_rounded))

    # Short side: the min_side_len guard skips this corner.
    short_side_poly = Polygon([
        Point(0.0μm, 0.0μm),
        Point(1.0μm, 0.0μm),
        Point(1.0μm, 50.0μm),
        Point(0.0μm, 50.0μm)
    ])
    short_rounded = round_to_curvilinearpolygon(short_side_poly, r)
    @test short_rounded isa CurvilinearPolygon
    @test any(p -> isapprox(p, Point(1.0μm, 0.0μm)), points(short_rounded))
end

@testitem "Nested rounding degenerate cases (#249)" setup = [CommonTestSetup] begin
    first_poly(x) = x isa AbstractVector ? only(x) : x
    a(p) = DeviceLayout.Polygons.area(p)

    r = Rectangle(1.0, 1.0)
    rr = Rounded(0.1)(r)

    # 1. Exact equal radius (issue #249 repro): must not throw, and must be a no-op.
    p_eq = to_polygons(Rounded(0.1)(rr))
    # Reference: single rounding through the same curvilinear discretization path.
    cp = Curvilinear.to_curvilinear(r, Rounded(0.1))
    p_ref = to_polygons(cp)
    @test p_eq ≈ p_ref
    # 2. Slightly larger/smaller radius (worked before the fix; lock in behavior).
    p_hi = to_polygons(Rounded(0.1 + 1e-9)(rr))
    p_lo = to_polygons(Rounded(0.1 - 1e-9)(rr))
    p_half = to_polygons(Rounded(0.05)(rr))
    @test p_eq ≈ p_hi
    @test p_eq ≈ p_lo
    @test p_eq ≈ p_half
    # 3. Reference: Pure-polygon path
    p_rr = to_polygons(rr)
    @test a(p_eq) ≈ a(p_rr) rtol = 1e-9 # fillets come down to same `circular_arc` call

    # 4. Two arcs meeting directly (r = half the side; fillets consume entire sides):
    #    arc-arc junctions are not line-arc corners and must pass through unrounded.
    p_circ = to_polygons(Rounded(0.5)(Rounded(0.5)(r)))
    p_circ_ref = to_polygons(Curvilinear.to_curvilinear(r, Rounded(0.5)))
    @test a(p_circ) ≈ a(p_circ_ref) rtol = 1e-9   # second rounding is a no-op
    @test a(p_circ) ≈ π * 0.5^2 rtol = 5e-3       # and the shape is a (discretized) circle

    # 5. SolidModel-side producer sees the same degenerate input; the resulting
    #    CurvilinearPolygon must keep valid curve/vertex bookkeeping (no spurious fillets).
    cp2 = Curvilinear.styled_loop(cp, Rounded(0.1))
    @test length(cp2.curves) == 4
    n = length(cp2.p)
    for (k, csi) in enumerate(cp2.curve_start_idx)
        @test isapprox(Paths.p0(cp2.curves[k]), cp2.p[csi]; atol=1e-9)
        @test isapprox(Paths.p1(cp2.curves[k]), cp2.p[mod1(csi + 1, n)]; atol=1e-9)
    end
end

@testitem "Arc-arc rounding" setup = [CommonTestSetup] begin
    using LinearAlgebra
    using Unitful: NoUnits
    using DeviceLayout.Curvilinear:
        edge_type_at_vertex,
        arc_arc_cornerindices,
        line_arc_cornerindices,
        rounded_corner_segment_arc_arc

    """
        check_arc_arc_fillets(cp, fillet_r; atol_length=1.0nm, atol_angle=1e-6)

    Assert that `rounded_corner_segment_arc_arc` produces valid fillets at every arc-arc
    corner of `cp`: the fillet is a `Paths.Turn` of the requested radius, its endpoints are the
    tangent points on the two arcs, those tangent points lie on the arcs' circles, and the
    fillet center is at distance R±r from each arc center (external or internal tangency).
    """
    function check_arc_arc_fillets(cp, fillet_r; atol_length=1.0nm, atol_angle=1e-6)
        n_aa = 0
        n_filleted = 0
        for i in arc_arc_cornerindices(cp)
            edge = edge_type_at_vertex(cp, i)
            n_aa += 1
            seg = rounded_corner_segment_arc_arc(edge.incoming, edge.outgoing, fillet_r)
            isnothing(seg) && continue
            n_filleted += 1

            @test seg.fillet isa Paths.Turn
            @test seg.fillet.r ≈ fillet_r

            O_in = Paths.curvaturecenter(edge.incoming)
            O_out = Paths.curvaturecenter(edge.outgoing)
            R_in = abs(edge.incoming.r)
            R_out = abs(edge.outgoing.r)

            # Tangent points lie on their respective arc circles.
            @test isapprox(norm(seg.T_in - O_in), R_in, atol=atol_length)
            @test isapprox(norm(seg.T_out - O_out), R_out, atol=atol_length)

            # Fillet runs T_in → T_out.
            @test isapprox(Paths.p0(seg.fillet), seg.T_in, atol=atol_length)
            @test isapprox(Paths.p1(seg.fillet), seg.T_out, atol=atol_length)

            # Fillet center is `fillet_r` from each tangent point, and R±r from each arc center.
            C_f = Paths.curvaturecenter(seg.fillet)
            @test isapprox(norm(C_f - seg.T_in), fillet_r, atol=atol_length)
            @test isapprox(norm(C_f - seg.T_out), fillet_r, atol=atol_length)
            d_in = norm(C_f - O_in)
            d_out = norm(C_f - O_out)
            @test isapprox(d_in, R_in + fillet_r, atol=atol_length) ||
                  isapprox(d_in, abs(R_in - fillet_r), atol=atol_length)
            @test isapprox(d_out, R_out + fillet_r, atol=atol_length) ||
                  isapprox(d_out, abs(R_out - fillet_r), atol=atol_length)

            # G1 tangency with the same traversal direction as each arc.
            α_in_arc = Paths.direction(
                edge.incoming,
                Paths.pathlength_nearest(edge.incoming, seg.T_in)
            )
            α_out_arc = Paths.direction(
                edge.outgoing,
                Paths.pathlength_nearest(edge.outgoing, seg.T_out)
            )
            @test isapprox_angle(Paths.α0(seg.fillet), α_in_arc, atol=atol_angle)
            @test isapprox_angle(Paths.α1(seg.fillet), α_out_arc, atol=atol_angle)

            # Sampled points along the fillet stay at radius `fillet_r` from its center.
            L_f = Paths.pathlength(seg.fillet)
            for t in range(zero(L_f), L_f, length=9)
                @test isapprox(norm(seg.fillet(t) - C_f), fillet_r, atol=atol_length)
            end
        end
        @test n_filleted == n_aa
    end

    # Build a Turn from p_start to p_end with a given signed sweep. Circle geometry:
    # R = |chord| / (2 sin(β/2)); start heading = chord angle − β/2.
    function arc_between(p_start, p_end, sweep)
        chord = p_end - p_start
        R = norm(chord) / (2 * sin(abs(sweep) / 2))
        return Paths.Turn(sweep, R; p0=p_start, α0=atan(chord.y, chord.x) - sweep / 2)
    end

    fillet_r = 0.8μm

    # Bulged triangle, concave legs (both legs curve inward toward the interior)
    bl = Point(0.0μm, 0.0μm)
    br = Point(10.0μm, 0.0μm)
    ap = Point(5.0μm, 9.0μm)
    tri_concave = CurvilinearPolygon(
        [bl, br, ap],
        [arc_between(br, ap, -55°), arc_between(ap, bl, -55°)],
        [2, 3]
    )
    @test arc_arc_cornerindices(tri_concave) == [3]        # apex is the arc-arc corner
    check_arc_arc_fillets(tri_concave, fillet_r)

    # Bulged triangle, one convex leg + one concave leg (mixed tangency at the apex)
    tri_mixed = CurvilinearPolygon(
        [bl, br, ap],
        [arc_between(br, ap, 55°), arc_between(ap, bl, -55°)],
        [2, 3]
    )
    @test arc_arc_cornerindices(tri_mixed) == [3]
    check_arc_arc_fillets(tri_mixed, fillet_r)

    # Closed two-arc spiral / crescent: big CW arc + smaller CCW arc closing back at the start
    # (inner sweep fixed by the chord relation). Both vertices are arc-arc; no straight edge.
    O = Point(0.0μm, 0.0μm)
    R_big = 8.0μm
    r_small = 6.5μm
    outer = Paths.Turn(-270°, R_big; p0=O, α0=90°)
    endo = Paths.p1(outer)
    L = norm(O - endo)
    β = 2π - 2 * asin(ustrip(NoUnits, L / (2 * r_small)))  # major arc that spans the chord
    chord_ang = atan((O - endo).y, (O - endo).x)
    inner = Paths.Turn(β * u"rad", r_small; p0=endo, α0=(chord_ang - β / 2) * u"rad")
    @test isapprox(Paths.p1(inner), O, atol=1.0nm)         # inner arc closes the loop at O
    crescent = CurvilinearPolygon([O, endo], [outer, inner], [1, 2])
    @test sort(arc_arc_cornerindices(crescent)) == [1, 2]
    check_arc_arc_fillets(crescent, fillet_r)

    # Positive cases using the same arc pairs as the oversized rejections below.
    case_a_in = reverse(Paths.Turn(300.0°, 1.0μm; α0=180.0°))
    case_a_out = Paths.Turn(-300°, 1.0μm; α0=170°)
    case_a = CurvilinearPolygon(
        [Paths.p0(case_a_in), Paths.p1(case_a_in), Paths.p1(case_a_out)],
        [case_a_in, case_a_out],
        [1, 2]
    )
    @test arc_arc_cornerindices(case_a) == [2]
    check_arc_arc_fillets(case_a, 0.2μm)

    case_a_mixed_in = reverse(Paths.Turn(300.0°, 1.0μm2nm; α0=180.0°))
    case_a_mixed_out = Paths.Turn(-300°, 1.0μm2μm; α0=170°)
    case_a_mixed = rounded_corner_segment_arc_arc(case_a_mixed_in, case_a_mixed_out, 0.2μm)
    promote_T = promote_type(typeof(1.0μm2nm), typeof(1.0μm2μm))
    fallback_T = typeof(1.0μm2nm) # May be different depending on Unitful version, either is acceptable
    @test !isnothing(case_a_mixed)
    @test case_a_mixed.fillet isa Union{Paths.Turn{promote_T}, Paths.Turn{fallback_T}}
    @test case_a_mixed.T_in isa Union{Point{promote_T}, Point{fallback_T}}
    @test case_a_mixed.T_out isa Union{Point{promote_T}, Point{fallback_T}}

    case_b_in = reverse(Paths.Turn(-60.0°, 1.0μm; α0=180.0°))
    case_b_out = Paths.Turn(70.0°, 1.1μm; α0=120°)
    case_b = CurvilinearPolygon(
        [Paths.p0(case_b_in), Paths.p1(case_b_in), Paths.p1(case_b_out)],
        [case_b_in, case_b_out],
        [1, 2]
    )
    @test arc_arc_cornerindices(case_b) == [2]
    check_arc_arc_fillets(case_b, 0.02μm)

    # Multi-corner via differencing: a clover subtracted from a rectangle becomes a star-shaped
    # hole whose four arc-arc cusps are rounded. Confirms differencing is lossless for an uncut
    # interior shape and that arc-arc rounding works on a hole boundary. (−45°: gentle concave
    # bulge; a deeper sweep would overshoot the cusps and self-intersect.)
    hw = 5.0μm
    cusps = [Point(hw, 0.0μm), Point(0.0μm, hw), Point(-hw, 0.0μm), Point(0.0μm, -hw)]
    clover = CurvilinearPolygon(
        cusps,
        Paths.Segment[arc_between(cusps[i], cusps[mod1(i + 1, 4)], -45°) for i = 1:4],
        [1, 2, 3, 4]
    )
    @test sort(arc_arc_cornerindices(clover)) == [1, 2, 3, 4]  # input has 4 arc-arc corners

    square = Rectangle(Point(-10.0μm, -10.0μm), Point(10.0μm, 10.0μm))
    diffed = difference2d_curved(square, clover)
    @test length(diffed) == 1
    region = only(diffed)
    @test length(region.holes) == 1
    star_hole = only(region.holes)
    @test length(star_hole.curves) == 4                       # all four clover arcs recovered
    @test sort(arc_arc_cornerindices(star_hole)) == [1, 2, 3, 4]
    check_arc_arc_fillets(star_hole, fillet_r)

    # Rounding the hole yields 4 fillet arcs + 4 trimmed originals = 8 curves.
    rounded_hole = Curvilinear.round_to_curvilinearpolygon(star_hole, fillet_r)
    @test length(rounded_hole.curves) == 8
    @test count(c -> isapprox(abs(c.r), fillet_r, atol=1.0nm), rounded_hole.curves) == 4
    # Every curve starts/ends exactly at its polygon vertices — directly verifies the trim
    # (each arc shortened to the fillet's tangent point, no gaps), not just the curve count.
    n_rh = length(rounded_hole.p)
    for (k, csi) in enumerate(rounded_hole.curve_start_idx)
        @test isapprox(Paths.p0(rounded_hole.curves[k]), rounded_hole.p[csi]; atol=1.0nm)
        @test isapprox(
            Paths.p1(rounded_hole.curves[k]),
            rounded_hole.p[mod1(csi + 1, n_rh)];
            atol=1.0nm
        )
    end
    @test !isempty(to_polygons(region, Rounded(fillet_r)))

    # Union of overlapping circles: with partial=false the crossing boundaries clip every arc
    # touching an intersection, so no arc-arc corner survives and rounding adds no fillet
    # there. By default, the cut arcs recover as trimmed Turns that meet at the petal cusps,
    # which round like any other arc-arc corner.
    overlapping = [
        Circle(c, 4.0μm) for c in (
            Point(0.0μm, 0.0μm),
            Point(5.0μm, 0.0μm),
            Point(0.0μm, 5.0μm),
            Point(5.0μm, 5.0μm)
        )
    ]
    blob = only(union2d_curved(overlapping, []; partial=false))
    @test isempty(arc_arc_cornerindices(blob.exterior))
    rounded_blob = Curvilinear.round_to_curvilinearpolygon(blob.exterior, fillet_r)
    @test count(c -> isapprox(abs(c.r), fillet_r, atol=1.0nm), rounded_blob.curves) == 0
    @test_nowarn to_polygons(blob, Rounded(fillet_r))
    blob = only(union2d_curved(overlapping, []))
    @test !isempty(arc_arc_cornerindices(blob.exterior))
    rounded_blob = Curvilinear.round_to_curvilinearpolygon(blob.exterior, fillet_r)
    @test count(c -> isapprox(abs(c.r), fillet_r, atol=1.0nm), rounded_blob.curves) == 4
    @test_nowarn to_polygons(blob, Rounded(fillet_r))

    # Selection: a p0 point rounds only the nearest arc-arc corner; inverse_selection the rest.
    sel = arc_arc_cornerindices(
        clover,
        Rounded(fillet_r; p0=[cusps[1]], selection_tolerance=1nm)
    )
    @test sel == [1]
    inv = arc_arc_cornerindices(
        clover,
        Rounded(fillet_r; p0=[cusps[1]], inverse_selection=true, selection_tolerance=1nm)
    )
    @test sort(inv) == [2, 3, 4]

    # Degenerate: tangent-continuous (G1) arcs need no fillet → nothing.
    a_smooth = Paths.Turn(90°, 2.0μm; p0=O, α0=0°)
    b_smooth = Paths.Turn(90°, 2.0μm; p0=Paths.p1(a_smooth), α0=Paths.α1(a_smooth))
    @test rounded_corner_segment_arc_arc(a_smooth, b_smooth, 0.3μm) === nothing

    # Degenerate: radius too large for the short arcs → nothing; a sane radius still rounds.
    a_kink = Paths.Turn(90°, 2.0μm; p0=O, α0=0°)
    b_kink = Paths.Turn(-90°, 2.0μm; p0=Paths.p1(a_kink), α0=Paths.α1(a_kink) + 40°)
    @test rounded_corner_segment_arc_arc(a_kink, b_kink, 50.0μm) === nothing
    @test !isnothing(rounded_corner_segment_arc_arc(a_kink, b_kink, 0.3μm))

    # Near-cusp: within the caller's anti-parallel tolerance, but still roundable.
    a_cusp = Paths.Turn(90°, 2.0μm; p0=O, α0=0°)
    b_cusp = Paths.Turn(90°, 2.0μm; p0=Paths.p1(a_cusp), α0=271°)
    cusp_seg = rounded_corner_segment_arc_arc(a_cusp, b_cusp, 0.2μm; min_angle=2 * π / 180)
    @test !isnothing(cusp_seg)
    cusp_t_in = Paths.pathlength_nearest(a_cusp, cusp_seg.T_in)
    cusp_t_out = Paths.pathlength_nearest(b_cusp, cusp_seg.T_out)
    @test isapprox_angle(
        Paths.α0(cusp_seg.fillet),
        Paths.direction(a_cusp, cusp_t_in);
        atol=1e-6
    )
    @test isapprox_angle(
        Paths.α1(cusp_seg.fillet),
        Paths.direction(b_cusp, cusp_t_out);
        atol=1e-6
    )

    # Reversed-direction candidates: tangent points lie on both arcs, but G1 traversal fails.
    wrong_dir_in = reverse(Paths.Turn(300.0°, 1.0μm; α0=180.0°))
    wrong_dir_out = Paths.Turn(-300°, 1.0μm; α0=170°)
    @test rounded_corner_segment_arc_arc(wrong_dir_in, wrong_dir_out, 2μm) === nothing

    wrong_dir_small_in = reverse(Paths.Turn(-60.0°, 1.0μm; α0=180.0°))
    wrong_dir_small_out = Paths.Turn(70.0°, 1.1μm; α0=120°)
    @test rounded_corner_segment_arc_arc(wrong_dir_small_in, wrong_dir_small_out, 0.2μm) ===
          nothing

    # Rendering the rounded shapes must not error.
    @test_nowarn render!(
        Cell("arc_arc_rounded", nm),
        let
            cs = CoordinateSystem("aa", nm)
            for pgon in (
                to_polygons(region, Rounded(fillet_r)) isa AbstractVector ?
                to_polygons(region, Rounded(fillet_r)) :
                [to_polygons(region, Rounded(fillet_r))]
            )
                place!(cs, pgon, GDSMeta())
            end
            cs
        end
    )

    # Non-Turn curves are out of scope: the arc-arc/line-arc solvers are Turn-only, so a
    # polygon carrying a BSpline must be classified conservatively and pass through unrounded
    # rather than MethodError. (BSpline <: Paths.Segment, so it can live in a CurvilinearPolygon.)
    bs = Paths.BSpline(
        [Point(0.0μm, 0.0μm), Point(3.0μm, 2.0μm), Point(6.0μm, 0.0μm)],
        Point(1.0μm, 1.0μm),
        Point(1.0μm, -1.0μm)
    )
    bs_end = Paths.p1(bs)
    bs_arc = Paths.Turn(120°, 3.0μm; p0=bs_end, α0=Paths.α1(bs) + 30°)
    # vertices: bspline on edge 1→2, Turn on edge 2→3, straight closing edge 3→1.
    bs_cp = CurvilinearPolygon(
        [Point(0.0μm, 0.0μm), bs_end, Paths.p1(bs_arc)],
        Paths.Segment[bs, bs_arc],
        [1, 2]
    )
    # The bspline-Turn corner (vtx 2) is not arc-arc; the bspline-straight corner (vtx 1) is
    # not line-arc. Only the genuine Turn-straight corner (vtx 3) is line-arc.
    @test isempty(arc_arc_cornerindices(bs_cp))
    @test line_arc_cornerindices(bs_cp) == [3]
    # Rounding must not throw — the bspline passes through untouched.
    @test_nowarn Curvilinear.round_to_curvilinearpolygon(bs_cp, 0.3μm)
    @test_nowarn to_polygons(bs_cp, Rounded(0.3μm))
end
