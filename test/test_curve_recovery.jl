@testitem "Curve recovery — preserved vertices survive Clipper" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, Polygon, union2d
    snap(p) = DeviceLayout.Polygons.clipperize(p)

    R = 10.0
    N = 64
    circ = [Point(R * cos(t), R * sin(t)) for t in range(0, 2π, length=N + 1)[1:(end - 1)]]
    poly = Polygon(circ)
    in_int = snap.(circ)

    sq = Polygon([
        Point(1000.0, 1000.0),
        Point(1001.0, 1000.0),
        Point(1001.0, 1001.0),
        Point(1000.0, 1001.0)
    ])
    res = union2d(poly, sq)

    function allcontours(node, acc)
        for c in node.children
            push!(acc, c.contour)
            allcontours(c, acc)
        end
        return acc
    end
    cons = allcontours(res.tree, Vector{Point{Float64}}[])
    circ_con = argmax(length, cons)
    out_set = Set(snap.(circ_con))

    @test all(p -> p in out_set, in_int)
    @test length(circ_con) == N
end

@testitem "Curve recovery — discretize_with_provenance captures arc runs" setup =
    [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, Paths, Polygon
    using DeviceLayout.Curvilinear: discretize_with_provenance
    # Create a square with one curved edge: (0,0) -> (10,0) -> Turn -> (0,10)
    # Turn from (10,0) with α0=90° (pointing up), radius 10, sweeping 90° ends at (0,10)
    pts = Point{Float64}[(0, 0), (10, 0), (0, 10)]
    turn = Paths.Turn(90.0°, 10.0; p0=Point(10.0, 0.0), α0=90.0°)
    cpoly = CurvilinearPolygon(pts, [turn], [2])
    polys, runs = discretize_with_provenance([cpoly], Float64)
    @test polys isa Vector{<:Polygon}
    @test length(runs) == 1
    @test runs[1].curve.p0 === turn.p0 # Can't just check segment identity bc Julia 1.10 makes a copy in Curvilinear constructor
    @test runs[1].curve.α0 === turn.α0
    @test runs[1].curve.α === turn.α
    @test runs[1].curve.r === turn.r
    @test runs[1].run[1] == DeviceLayout.Polygons.clipperize(Point(10.0, 0.0))
    @test length(runs[1].run) ≥ 3
end

@testitem "Curve recovery — spans cyclic + bidirectional" setup = [CommonTestSetup] begin
    using DeviceLayout: Point
    using DeviceLayout.Curvilinear: _find_spans, _run_point_index
    ip(x) = Point{Int64}(x, 0)
    function spans(contour, rs...)
        runpts = [ip.(r) for r in rs]
        return _find_spans(ip.(contour), runpts, _run_point_index(runpts))
    end
    contour = [1, 2, 3, 4, 5, 6]
    @test spans(contour, [2, 3, 4]) == [(1, (start=2, len=3, reversed=false, lo=1, hi=3))]
    # Cyclic wrap
    @test spans(contour, [5, 6, 1]) == [(1, (start=5, len=3, reversed=false, lo=1, hi=3))]
    # Reversed
    @test spans(contour, [4, 3, 2]) == [(1, (start=2, len=3, reversed=true, lo=1, hi=3))]
    # No two consecutive points
    @test isempty(spans(contour, [2, 4, 6]))
    # Surviving pieces: a prefix, a suffix, a reversed prefix
    @test spans(contour, [1, 2, 3, 50, 51]) ==
          [(1, (start=1, len=3, reversed=false, lo=1, hi=3))]
    @test spans(contour, [90, 91, 3, 4, 5]) ==
          [(1, (start=3, len=3, reversed=false, lo=3, hi=5))]
    @test spans(contour, [5, 4, 3, 90, 91]) ==
          [(1, (start=3, len=3, reversed=true, lo=1, hi=3))]
    # Both ends of one run survive, with its middle removed
    sp = spans([1, 2, 3, 100, 7, 8, 9, 200], [1, 2, 3, 4, 5, 6, 7, 8, 9])
    @test length(sp) == 2
    @test (1, (start=1, len=3, reversed=false, lo=1, hi=3)) in sp
    @test (1, (start=5, len=3, reversed=false, lo=7, hi=9)) in sp
    # Two runs sharing an endpoint each get their own span
    sp = spans(contour, [1, 2, 3], [3, 4, 5])
    @test (1, (start=1, len=3, reversed=false, lo=1, hi=3)) in sp
    @test (2, (start=3, len=3, reversed=false, lo=1, hi=3)) in sp
end

@testitem "Curve recovery — substitute_curves recovers one arc" setup = [CommonTestSetup] begin
    using DeviceLayout:
        Point, CurvilinearPolygon, CurvilinearRegion, Paths, union2d, Polygon
    using DeviceLayout.Curvilinear: discretize_with_provenance, substitute_curves
    # A CurvilinearPolygon whose exterior has a single recoverable arc.
    pts = Point{Float64}[(0, 0), (10, 0), (0, 10)]
    turn = Paths.Turn(90.0°, 10.0; p0=Point(10.0, 0.0), α0=90.0°)
    region = CurvilinearRegion(CurvilinearPolygon(pts, [turn], [2]))

    polys, runs = discretize_with_provenance([region], Float64)
    sq = Polygon([
        Point(1e4, 1e4),
        Point(1e4 + 1, 1e4),
        Point(1e4 + 1, 1e4 + 1),
        Point(1e4, 1e4 + 1)
    ])
    clipped = union2d(polys, [sq])              # ClippedPolygon, arc untouched
    report = Tuple[]
    out = substitute_curves(clipped, runs; report=report)
    @test out isa Vector{<:CurvilinearRegion}
    @test sum(length(r.exterior.curves) for r in out) == 1
    @test count(t -> t[1] == :recovered, report) == 1
    @test count(t -> t[1] == :clipped, report) == 0
end

@testitem "Curve recovery — substitute_curves recovers two arcs in order" setup =
    [CommonTestSetup] begin
    using DeviceLayout:
        Point, CurvilinearPolygon, CurvilinearRegion, Paths, union2d, Polygon
    using DeviceLayout.Curvilinear: discretize_with_provenance, substitute_curves
    # A CurvilinearPolygon with two recoverable arcs (two rounded corners) on its exterior.
    # Exercises the multi-curve ordering path: matched runs must be sorted by start index
    # so to_polygons' monotonic cursor doesn't drop/misorder vertices.
    t1 = Paths.Turn(90.0°, 2.0; p0=Point(10.0, 0.0), α0=0.0°)   # (10,0) heading +x → (12,2)
    t2 = Paths.Turn(90.0°, 2.0; p0=Point(12.0, 10.0), α0=90.0°) # (12,10) heading +y → (10,12)
    pts = Point{Float64}[(0, 0), (10, 0), (12, 2), (12, 10), (10, 12), (0, 12)]
    region = CurvilinearRegion(CurvilinearPolygon(pts, [t1, t2], [2, 4]))

    polys, runs = discretize_with_provenance([region], Float64)
    sq = Polygon([
        Point(1e4, 1e4),
        Point(1e4 + 1, 1e4),
        Point(1e4 + 1, 1e4 + 1),
        Point(1e4, 1e4 + 1)
    ])
    clipped = union2d(polys, [sq])
    report = Tuple[]
    out = substitute_curves(clipped, runs; report=report)
    # Clipper may order the disjoint square's region first, so select the curved
    # region by curve count rather than assuming an index.
    curved = out[findfirst(r -> !isempty(r.exterior.curves), out)]
    @test length(curved.exterior.curves) == 2
    # curve_start_idx must be ascending after sorting.
    @test issorted(curved.exterior.curve_start_idx)
    # to_polygons must yield more points than the 6 original vertices (the two curves
    # each contribute discretized interior points), not a degenerate near-empty polygon.
    @test length(DeviceLayout.to_polygons(curved.exterior).p) > 6
    @test count(t -> t[1] == :recovered, report) == 2
    @test count(t -> t[1] == :clipped, report) == 0
end

@testitem "Curve recovery — recover_curves end to end" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, union2d, union2d_curved, difference2d_curved
    pts = Point{Float64}[(0, 0), (10, 0), (0, 10)]
    turn = Paths.Turn(90.0°, 10.0; p0=Point(10.0, 0.0), α0=90.0°)
    region = CurvilinearRegion(CurvilinearPolygon(pts, [turn], [2]))
    sq = Polygon([
        Point(1e4, 1e4),
        Point(1e4 + 1, 1e4),
        Point(1e4 + 1, 1e4 + 1),
        Point(1e4, 1e4 + 1)
    ])

    a = recover_curves(union2d, region, sq)
    b = union2d_curved(region, sq)
    @test a isa Vector{<:CurvilinearRegion}
    @test b isa Vector{<:CurvilinearRegion}
    @test sum(length(r.exterior.curves) for r in a) == 1
    @test sum(length(r.exterior.curves) for r in b) == 1
    # report kwarg flows through
    report = Tuple[]
    recover_curves(union2d, region, sq; report=report)
    @test count(t -> t[1] == :recovered, report) == 1
end

@testitem "Curve recovery — interface methods" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, union2d, union2d_curved, difference2d_curved
    pts = Point{Float64}[(0, 0), (10, 0), (0, 10)]
    turn = Paths.Turn(90.0°, 10.0; p0=Point(10.0, 0.0), α0=90.0°)
    region = CurvilinearRegion(CurvilinearPolygon(pts, [turn], [2]))
    sq = Polygon([
        Point(1e4, 1e4),
        Point(1e4 + 1, 1e4),
        Point(1e4 + 1, 1e4 + 1),
        Point(1e4, 1e4 + 1)
    ])
    cs1 = CoordinateSystem{Float64}("test1")
    cs2 = CoordinateSystem{Float64}("test2")
    place!(cs1, region, :curved)
    place!(cs1, sq, :square)
    place!(cs2, sq, :square)
    out = union2d_curved(region, sq)
    a = union2d_curved(cs1)
    b = union2d_curved(region, cs2)
    c = union2d_curved(cs1 => :curved, cs1 => :square)
    d = union2d_curved([sq, cs1 => :curved])
    @test isempty(to_polygons(xor2d(out, a)))
    @test isempty(to_polygons(xor2d(a, b)))
    @test isempty(to_polygons(xor2d(b, c)))
    @test isempty(to_polygons(xor2d(c, d)))
    # Mutli-polygon ClippedPolygon input
    multi_cp = union2d(sq, sq + Point(10, 10))
    @test isempty(to_polygons(xor2d(multi_cp, union2d_curved(multi_cp))))
end

@testitem "Curve recovery — Path round trips" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, union2d, union2d_curved, difference2d_curved
    # Trace
    pa = Path()
    turn!(pa, 90°, 50μm, Paths.Trace(5μm))
    turn!(pa, 90°, 50μm, Paths.Trace(5μm))
    out = union2d_curved(pa)
    @test length(out) == 1 # Unioned into a single CurvilinearRegion
    curved = out[1]
    @test length(curved.exterior.curves) == 4 # original 4 curves
    @test length(curved.exterior.p) == 6 # original 6 points
    @test isempty(to_polygons(xor2d(curved, pathtopolys(pa))))

    # CPW
    pa = Path()
    turn!(pa, 90°, 50μm, Paths.CPW(5μm, 5μm))
    turn!(pa, 90°, 50μm, Paths.CPW(5μm, 5μm))
    out = union2d_curved(pa)
    @test length(out) == 2
    curved = out[1]
    @test length(curved.exterior.curves) == 4 # original 4 curves
    @test length(curved.exterior.p) == 6 # original 6 points
    @test isempty(to_polygons(xor2d(out, pathtopolys(pa))))

    # Zero-length continuous-style node (as left around attach!/launch!): skipped rather
    # than discretized, so the rest of the path still recovers its curves.
    pa = Path()
    straight!(pa, 0μm, Paths.Trace(5μm))
    turn!(pa, 90°, 50μm)
    out = union2d_curved(pa)
    @test length(out) == 1
    curved = out[1]
    @test length(curved.exterior.curves) == 2
    @test isempty(to_polygons(xor2d(curved, pathtopolys(pa))))

    # Generic curves
    pa = Path()
    turn!(pa, 90°, 50μm, Paths.TaperTrace(5μm, 10μm))
    out = union2d_curved(pa)
    @test length(out) == 1 # Unioned into a single CurvilinearRegion
    curved = out[1]
    @test length(curved.exterior.curves) == 2 # Recognizes offset turn
    @test isempty(to_polygons(xor2d(curved, pathtopolys(pa))))
    # BSpline offset
    pa = Path()
    bspline!(pa, [Point(0μm, 1mm)], 180°, Paths.Trace(10μm))
    out = union2d_curved(pa)
    @test length(out) == 1 # Unioned into a single CurvilinearRegion
    curved = out[1]
    @test length(curved.exterior.curves) == 2
    @test isempty(to_polygons(xor2d(curved, pathtopolys(pa))))
end

@testitem "Curve recovery — Rounded polygon round trips" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, union2d, union2d_curved, difference2d_curved
    r = centered(Rectangle(10.0μm, 10.0μm))
    rr = Rounded(r, 1μm)
    out = intersect2d_curved(r, rr)
    curved = out[1]
    @test length(curved.exterior.curves) == 4
    @test length(curved.exterior.p) == 8
    @test isempty(to_polygons(xor2d(curved, Curvilinear._normalize_curved_clip_arg(rr))))
    r2 = centered(Rectangle(100μm, 2μm))
    out = union2d_curved(rr, r2)
    curved = out[1]
    @test length(curved.exterior.curves) == 4
    @test length(curved.exterior.p) == 16
    @test isempty(
        to_polygons(xor2d(curved, [r2, Curvilinear._normalize_curved_clip_arg(rr)]))
    )
    out = difference2d_curved(rr, r2)
    @test length(out) == 2
    @test length(out[1].exterior.curves) == 2
    @test length(out[2].exterior.curves) == 2
    @test isempty(
        to_polygons(
            xor2d(out, difference2d(Curvilinear._normalize_curved_clip_arg(rr), r2))
        )
    )
end

@testitem "Curve recovery — single untouched arc, varied radius" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, union2d, to_polygons
    # An arc-bearing region unioned with a DISJOINT square recovers its arc intact
    # across a range of radii (the integer-grid run survives byte-identical).
    for R in (1.0, 100.0, 1.0μm, 100.0μm, 1.0mm)
        z = zero(R)
        T = typeof(R)
        um = DeviceLayout.onemicron(T)
        turn = Paths.Turn(90.0°, R; p0=Point(R, z), α0=90.0°)  # (R,0) heading +y → (0,R)
        region = CurvilinearRegion(
            CurvilinearPolygon(Point{T}[(z, z), (R, z), (z, R)], [turn], [2])
        )
        sq = Polygon([
            Point(1e4, 1e4)um,
            Point(1e4 + 1, 1e4)um,
            Point(1e4 + 1, 1e4 + 1)um,
            Point(1e4, 1e4 + 1)um
        ])
        report = Tuple[]
        out = recover_curves(union2d, region, sq; report=report)
        @test count(t -> t[1] == :recovered, report) == 1
        @test count(t -> t[1] == :clipped, report) == 0
        curved = out[findfirst(r -> !isempty(r.exterior.curves), out)]
        @test length(curved.exterior.curves) == 1
        @test length(curved.exterior.p) == 3
        @test length(to_polygons(curved.exterior).p) > 0
        @test isempty(to_polygons(xor2d(region, curved)))
    end
end

@testitem "Curve recovery — seam-rotation (union with self)" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, union2d
    # A rectangle with one rounded corner unioned with a copy of itself. Clipper
    # rotates the start vertex of the output contour so the seam lands on a kink.
    # Span matching is cyclic, so it handles that.
    t = Paths.Turn(90.0°, 2.0; p0=Point(18.0, 0.0), α0=0.0°)  # (18,0) heading +x → (20,2)
    region = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(0, 0), (18, 0), (20, 2), (20, 10), (0, 10)],
            [t],
            [2]
        )
    )
    report = Tuple[]
    out = recover_curves(union2d, region, region; report=report)
    # The arc survives the union-with-self and is recovered onto the merged contour.
    @test count(t -> t[1] == :recovered, report) ≥ 1
    @test count(t -> t[1] == :clipped, report) == 0
    curved = out[findfirst(r -> !isempty(r.exterior.curves), out)]
    @test length(curved.exterior.curves) == 1
    @test length(curved.exterior.p) == 5
    @test curved.exterior.curves[1] isa Paths.Turn
    @test isempty(to_polygons(xor2d(region, out)))
end

@testitem "Curve recovery — reversed winding (arc on a hole)" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout.Curvilinear: recover_curves, difference2d, discretize_with_provenance
    # Differencing a curved region out of a solid square puts the arc on the
    # resulting hole boundary, whose winding is reversed relative to the input
    # exterior. The arc's span on the hole contour must be found reversed.
    plus = Polygon([Point(0.0, 0), Point(30, 0), Point(30, 30), Point(0, 30)])
    tm = Paths.Turn(90.0°, 2.0; p0=Point(18.0, 10.0), α0=0.0°)  # (18,10) → (20,12)
    minus = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(10, 10), (18, 10), (20, 12), (20, 20), (10, 20)],
            [tm],
            [2]
        )
    )
    report = Tuple[]
    out = recover_curves(difference2d, plus, minus; report=report)
    @test count(t -> t[1] == :recovered, report) == 1
    @test count(t -> t[1] == :clipped, report) == 0
    # The recovered curve lands on a hole, not the exterior.
    @test sum(length(r.exterior.curves) for r in out) == 0
    @test sum(sum(length(h.curves) for h in r.holes; init=0) for r in out) == 1

    # Confirm the arc's span on the hole contour was found reversed.
    R = Float64
    polys_plus, _ = discretize_with_provenance([plus], R)
    polys_minus, runs_m = discretize_with_provenance([minus], R)
    clipped = difference2d(polys_plus, polys_minus)
    # Output is geometrically identical
    @test isempty(to_polygons(xor2d(clipped, out)))
    runpts = [pr.run for pr in runs_m]
    index = Curvilinear._run_point_index(runpts)
    saw_reversed = Ref(false)
    walk(node) =
        for c in node.children
            snapped = DeviceLayout.Polygons.clipperize.(collect(c.contour))
            for (_, sp) in Curvilinear._find_spans(snapped, runpts, index)
                sp.reversed && (saw_reversed[] = true)
            end
            walk(c)
        end
    walk(clipped.tree)
    @test saw_reversed[]

    # Now curve recovery with CR with a hole as input
    self_union = union2d_curved(out)
    @test sum(length(r.exterior.curves) for r in self_union) == 0
    @test sum(sum(length(h.curves) for h in r.holes; init=0) for r in self_union) == 1
    @test isempty(to_polygons(xor2d(self_union, out)))
    @test isempty(to_polygons(xor2d(self_union, union2d(out))))

    # Clipper op returns ClippedPolygon with grandchildren
    outer = centered(Rectangle(100.0, 100.0))
    curved_gc = difference2d_curved(outer, out)
    @test length(curved_gc) == 2 # Inner is separate region
    @test sum(length(r.exterior.curves) for r in curved_gc) == 1
    @test sum(sum(length(h.curves) for h in r.holes; init=0) for r in curved_gc) == 0
    @test isempty(to_polygons(xor2d(curved_gc, difference2d(outer, out))))
    @test isempty(to_polygons(xor2d(curved_gc, difference2d(outer, out))))
end

@testitem "Curve recovery — arcs on exterior and a hole" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, difference2d
    # A region with an arc on its exterior, differenced by a curved region that
    # becomes a hole carrying its own arc. Both arcs must be recovered, one on
    # the exterior contour and one on the hole contour.
    te = Paths.Turn(90.0°, 2.0; p0=Point(28.0, 0.0), α0=0.0°)  # exterior arc (28,0) → (30,2)
    plus = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(0, 0), (28, 0), (30, 2), (30, 30), (0, 30)],
            [te],
            [2]
        )
    )
    th = Paths.Turn(90.0°, 2.0; p0=Point(18.0, 10.0), α0=0.0°)  # hole arc (18,10) → (20,12)
    minus = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(10, 10), (18, 10), (20, 12), (20, 20), (10, 20)],
            [th],
            [2]
        )
    )
    report = Tuple[]
    out = recover_curves(difference2d, plus, minus; report=report)
    @test count(t -> t[1] == :recovered, report) == 2
    @test count(t -> t[1] == :clipped, report) == 0
    n_ext = sum(length(r.exterior.curves) for r in out)
    n_hole = sum(sum(length(h.curves) for h in r.holes; init=0) for r in out)
    @test n_ext == 1   # one arc on an exterior contour
    @test n_hole == 1  # one arc on a hole contour
    @test isempty(to_polygons(xor2d(difference2d(plus, minus), out)))
end

@testitem "Curve recovery — annulus / collision probe" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout.Curvilinear: recover_curves, union2d, discretize_with_provenance
    # Two arcs of different radii in one geometry. Each must map to its own curve.
    # Different radii produce different integer runs, so no cross-match collision
    # is possible — we assert the runs differ to make that intent explicit.
    t1 = Paths.Turn(90.0°, 2.0; p0=Point(10.0, 0.0), α0=0.0°)   # r=2: (10,0) → (12,2)
    t2 = Paths.Turn(90.0°, 5.0; p0=Point(12.0, 10.0), α0=90.0°) # r=5: (12,10) → (7,15)
    pts = Point{Float64}[(0, 0), (10, 0), (12, 2), (12, 10), (7, 15), (0, 15)]
    region = CurvilinearRegion(CurvilinearPolygon(pts, [t1, t2], [2, 4]))
    sq = Polygon([
        Point(1e4, 1e4),
        Point(1e4 + 1, 1e4),
        Point(1e4 + 1, 1e4 + 1),
        Point(1e4, 1e4 + 1)
    ])
    report = Tuple[]
    out = recover_curves(union2d, region, sq; report=report)
    @test count(t -> t[1] == :recovered, report) == 2
    @test count(t -> t[1] == :clipped, report) == 0
    curved = out[findfirst(r -> !isempty(r.exterior.curves), out)]
    @test length(curved.exterior.curves) == 2
    radii = sort([c.r for c in curved.exterior.curves])
    @test radii == [2.0, 5.0]   # each arc recovered as its own distinct curve
    @test isempty(to_polygons(xor2d(region, curved)))

    # The two provenance runs differ → no cross-match collision is possible.
    _, runs = discretize_with_provenance([region], Float64)
    @test runs[1].run != runs[2].run
end

@testitem "Curve recovery — straight edge cuts an arc (partial recovery)" setup =
    [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, difference2d
    # A straight rectangle that crosses the arc interior. Clipper inserts a new
    # intersection vertex on the arc, breaking its run. With partial=false recovery is
    # all-or-nothing, so the cut arc is reported :clipped and falls back to polyline.
    # By default, the surviving piece is recovered as a trimmed Turn that ends exactly on
    # the cutter's edge.
    t = Paths.Turn(90.0°, 2.0; p0=Point(18.0, 10.0), α0=0.0°)  # (18,10) → (20,12), center (18,12)
    region = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(10, 10), (18, 10), (20, 12), (20, 20), (10, 20)],
            [t],
            [2]
        )
    )
    cutter = Polygon([
        Point(18.5, 10.5),
        Point(25.0, 10.5),
        Point(25.0, 13.0),
        Point(18.5, 13.0)
    ])
    report = Tuple[]
    out = recover_curves(difference2d, region, cutter; report=report, partial=false)
    @test count(t -> t[1] == :recovered, report) == 0
    @test count(t -> t[1] == :clipped, report) == 1
    @test sum(length(r.exterior.curves) for r in out) == 0  # polyline fallback

    report = Tuple[]
    out = recover_curves(difference2d, region, cutter; report=report)
    @test [r[1] for r in report] == [:partial]
    @test report[1][2] == only(region.exterior.curves)
    ext = only(out).exterior
    trimmed = only(ext.curves)
    @test trimmed isa Paths.Turn
    @test trimmed.r == 2.0
    @test trimmed.α0 == 0.0°
    @test Paths.p0(trimmed) == Point(18.0, 10.0)
    # The arc meets the cutter's edge y = 10.5 at x = 18 + √(2² - 1.5²).
    p_cut = Point(18.0 + sqrt(4.0 - 1.5^2), 10.5)
    @test isapprox(Paths.p1(trimmed), p_cut; atol=1e-8)
    @test isapprox(trimmed.α, asind(sqrt(4.0 - 1.5^2) / 2) * °; atol=1e-6°)
    # The vertex Clipper made at the cut is moved to the curve's end.
    @test Paths.p1(trimmed) in ext.p
    # Same region as plain clipping, up to re-discretizing the trimmed arc.
    mismatch = to_polygons(xor2d(out, difference2d(region, cutter)))
    @test sum(abs.(DeviceLayout.Polygons.area.(mismatch)); init=0.0) < 1e-3
end

@testitem "Curve recovery — full circle across the seam" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, union2d, to_polygons
    # A closed-loop circle built from two half-circle Turns (a single 360° Turn is
    # degenerate — start and end vertices coincide), unioned with a disjoint square.
    # Both half-arcs must be recovered onto the single closed contour.
    R = 10.0
    t1 = Paths.Turn(180.0°, R; p0=Point(R, 0.0), α0=90.0°)    # top half: (R,0) → (-R,0)
    t2 = Paths.Turn(180.0°, R; p0=Point(-R, 0.0), α0=-90.0°)  # bottom half: (-R,0) → (R,0)
    region = CurvilinearRegion(
        CurvilinearPolygon(Point{Float64}[(R, 0), (-R, 0)], [t1, t2], [1, 2])
    )
    sq = Polygon([
        Point(1e4, 1e4),
        Point(1e4 + 1, 1e4),
        Point(1e4 + 1, 1e4 + 1),
        Point(1e4, 1e4 + 1)
    ])
    report = Tuple[]
    out = recover_curves(union2d, region, sq; report=report)
    @test count(t -> t[1] == :recovered, report) == 2
    @test count(t -> t[1] == :clipped, report) == 0
    curved = out[findfirst(r -> !isempty(r.exterior.curves), out)]
    @test length(curved.exterior.p) == 2
    @test length(curved.exterior.curves) == 2
    @test length(to_polygons(curved.exterior).p) > 0
    @test isempty(to_polygons(xor2d(region, curved)))
end

@testitem "Curve recovery — BSpline segment (type-agnostic)" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, union2d
    # A BSpline-bearing region unioned with a disjoint square. The recovery
    # mechanism is curve-type-agnostic: it must recover the BSpline, not just arcs.
    bpts = Point{Float64}[(10, 0), (13, 3), (16, 2), (18, 6)]
    bs = Paths.BSpline(bpts, Point(1.0, 1.0), Point(1.0, 1.0))
    pts = Point{Float64}[(0, 0), bs.p0, bs.p1, (0, 10)]
    region = CurvilinearRegion(CurvilinearPolygon(pts, [bs], [2]))
    sq = Polygon([
        Point(1e4, 1e4),
        Point(1e4 + 1, 1e4),
        Point(1e4 + 1, 1e4 + 1),
        Point(1e4, 1e4 + 1)
    ])
    report = Tuple[]
    out = recover_curves(union2d, region, sq; report=report)
    @test count(t -> t[1] == :recovered, report) == 1
    @test count(t -> t[1] == :clipped, report) == 0
    curved = out[findfirst(r -> !isempty(r.exterior.curves), out)]
    @test length(curved.exterior.curves) == 1
    @test curved.exterior.curves[1] isa Paths.BSpline
    @test isempty(to_polygons(xor2d(region, curved)))
end

@testitem "Curve recovery — clipped curve not spuriously recovered" setup =
    [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, difference2d
    # Safety property: a destroyed arc must NEVER emit a (wrong) curve. Uses the same
    # cut-arc geometry as the "straight edge cuts an arc" case and asserts, with
    # partial=false, zero recovery, a :clipped report, and a polyline (zero-curve) exterior.
    t = Paths.Turn(90.0°, 2.0; p0=Point(18.0, 10.0), α0=0.0°)
    region = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(10, 10), (18, 10), (20, 12), (20, 20), (10, 20)],
            [t],
            [2]
        )
    )
    cutter = Polygon([
        Point(18.5, 10.5),
        Point(25.0, 10.5),
        Point(25.0, 13.0),
        Point(18.5, 13.0)
    ])
    report = Tuple[]
    out = recover_curves(difference2d, region, cutter; report=report, partial=false)
    @test count(t -> t[1] == :recovered, report) == 0
    @test any(t -> t[1] == :clipped, report)
    @test all(isempty(r.exterior.curves) for r in out)
end

@testitem "Curve recovery — curve_start_idx sorted invariant" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, Paths, to_polygons, Reflection, °
    using DeviceLayout.Curvilinear: _reverse
    # to_polygons walks curves with a running cursor and slices p[i:csi], which requires
    # curve_start_idx ascending. _reverse and reflective transform both flip a curve that
    # wraps to the last vertex into the unsorted order [4, 2], which either throws an
    # AssertionError or silently duplicates vertices (corrupt geometry). The constructor
    # sorts curves and indices jointly so every producer preserves the invariant.

    # Stadium: straight bottom/top, semicircle caps. The left cap (vertex 4 → vertex 1)
    # is the wrap-around curve that triggers the bug under reversal/reflection.
    pts = Point{Float64}[(0, 0), (10, 0), (10, 10), (0, 10)]
    cap_r = Paths.Turn(180.0°, 5.0; p0=Point(10.0, 0.0), α0=0.0°)    # (10,0) → (10,10)
    cap_l = Paths.Turn(180.0°, 5.0; p0=Point(0.0, 10.0), α0=180.0°)  # (0,10) → (0,0)
    cp = CurvilinearPolygon(copy(pts), [cap_r, cap_l], [2, 4])
    n_fwd = length(to_polygons(cp).p)

    # Constructor reorders curves jointly with indices when given unsorted input.
    unsorted = CurvilinearPolygon(copy(pts), [cap_l, cap_r], [4, 2])
    @test issorted(unsorted.curve_start_idx)
    @test unsorted.curves == cp.curves
    @test to_polygons(unsorted).p == to_polygons(cp).p

    # _reverse produces a wrap-around curve (csi would be [4, 2]) — must stay sorted and
    # round-trip without the extra vertices the corrupt path introduced.
    rev = _reverse(cp)
    @test issorted(rev.curve_start_idx)
    @test length(to_polygons(rev).p) == n_fwd

    # Reflective transform uses the same csi-flip logic and had the identical bug.
    refl = DeviceLayout.transform(cp, Reflection(0.0°))
    @test issorted(refl.curve_start_idx)
    @test length(to_polygons(refl).p) == n_fwd

    # A curve starting at index 1 exercises the other boundary of the csi_rev formula.
    cap_b = Paths.Turn(180.0°, 5.0; p0=Point(0.0, 0.0), α0=-90.0°)  # (0,0) → (10,0)
    cp1 = CurvilinearPolygon(copy(pts), [cap_b], [1])
    n1 = length(to_polygons(cp1).p)
    rev1 = _reverse(cp1)
    @test issorted(rev1.curve_start_idx)
    @test length(to_polygons(rev1).p) == n1
end

@testitem "Curve recovery — styled entity expansion (to_curvilinear)" setup =
    [CommonTestSetup] begin
    using DeviceLayout: Rounded, StyleDict, MeshSized, WithDirection
    using DeviceLayout: union2d, union2d_curved, xor2d, to_polygons
    using DeviceLayout.Curvilinear: to_curvilinear, _normalize_curved_clip_arg

    # A plus-shaped ClippedPolygon: two overlapping rectangles unioned. Rounding it produces
    # 12 fillet arcs. Before the to_curvilinear unification, curve recovery reached only
    # `Rounded` on a bare Polygon/Rectangle, so every case below either silently dropped its
    # arcs (fell through to discretization) or threw a MethodError. All must now recover
    # arcs, and the recovered geometry must match the exact curvilinear expansion.
    r = centered(Rectangle(10.0μm, 10.0μm))
    bar = centered(Rectangle(4.0μm, 20.0μm))
    clip = union2d(r, bar)

    # `Rounded` and `StyleDict{Rounded}` on a ClippedPolygon.
    for sty in (Rounded(1μm), StyleDict(Rounded(1μm)))
        out = union2d_curved(sty(clip))
        @test sum(length(reg.exterior.curves) for reg in out) == 12
        # Recovered arcs match the exact curvilinear expansion (not merely a polygon area).
        ref = to_curvilinear(clip, StyleDict(Rounded(1μm)))
        @test isempty(to_polygons(xor2d(out, ref)))
    end

    # Nested no-op styles must not block the inner Rounded. `Rounded(MeshSized(rect))`
    # previously threw MethodError (styled_loop catch-all → contour(::Polygon)); the reverse
    # nesting silently discretized. Both now recover the four corner fillets.
    for ent in (Rounded(1μm)(MeshSized(1μm)(r)), MeshSized(1μm)(Rounded(1μm)(r)))
        out = union2d_curved(ent)
        @test sum(length(reg.exterior.curves) for reg in out) == 4
        @test isempty(to_polygons(xor2d(out, _normalize_curved_clip_arg(Rounded(1μm)(r)))))
    end

    # WithDirection is also a no-op for geometry: it passes through to the inner Rounded.
    out = union2d_curved(WithDirection(45°)(Rounded(1μm)(r)))
    @test sum(length(reg.exterior.curves) for reg in out) == 4
    @test isempty(to_polygons(xor2d(out, _normalize_curved_clip_arg(Rounded(1μm)(r)))))

    # Geometry-transparent styles on a Path node (e.g. meshsized_entity on a path element)
    # previously fell to the generic to_polygons fallback and silently discretized the arcs.
    pa = Path()
    turn!(pa, 90°, 50μm, Paths.Trace(5μm))
    for node in (MeshSized(1μm)(pa[1]), WithDirection(45°)(pa[1]))
        node_out = union2d_curved(node)
        @test length(node_out) == 1
        @test length(node_out[1].exterior.curves) == 2
        @test isempty(to_polygons(xor2d(node_out, pathtopolys(pa))))
    end
    # A zero-length continuous-style node under a style wrapper expands to nothing,
    # matching the bare-node behavior in _normalize_curved_clip_arg.
    pa0 = Path()
    straight!(pa0, 0μm, Paths.Trace(5μm))
    @test isempty(_normalize_curved_clip_arg(MeshSized(1μm)(pa0[1])))

    # `Plain` and `OptionalStyle` are geometry-transparent too. `not_simulated` resolves to
    # `Plain` by default, so a curved path node marked not-simulated must keep its arcs.
    not_simulated = DeviceLayout.SchematicDrivenLayout.not_simulated
    for node in (DeviceLayout.Plain()(pa[1]), not_simulated(pa[1]))
        node_out = union2d_curved(node)
        @test length(node_out) == 1
        @test length(node_out[1].exterior.curves) == 2
        @test isempty(to_polygons(xor2d(node_out, pathtopolys(pa))))
    end
    # The flag selects the branch: with `simulation=true`, not_simulated renders nothing.
    ns = not_simulated(pa[1])
    @test isempty(to_curvilinear(ns.ent, ns.sty; simulation=true))
    @test length(to_curvilinear(ns.ent, ns.sty; simulation=false).curves) == 2

    # Rounding
    rounded_node = to_curvilinear(pa[1], Rounded(2μm))
    @test length(rounded_node.curves) == 6
    # Works via `to_polygons`
    rounded_poly = to_polygons(Rounded(2μm)(pa[1]))
    @test rounded_poly == to_polygons(rounded_node)
    nested_rounded_poly = to_polygons(Rounded(2μm)(DeviceLayout.Plain()(pa[1])))
    @test nested_rounded_poly == rounded_poly
    nested_rounded_node = to_curvilinear(Rounded(2μm)(DeviceLayout.Plain()(pa[1])))
    @test to_polygons(nested_rounded_node) == rounded_poly
    nested_optional_node =
        to_curvilinear(OptionalStyle(Rounded(2μm), :rounding)(DeviceLayout.Plain()(pa[1])))
    @test to_polygons(nested_optional_node) == rounded_poly
    @test to_polygons(pathtopolys(pa[1]), Rounded(2μm)) == rounded_poly

    # Works for Straight
    pa1 = Path()
    straight!(pa1, 2μm, Paths.CPW(2μm, 2μm))
    @test sum(Polygons.area.(only.(to_polygons.(to_curvilinear(pa1[1], Rounded(1μm)))))) ≈
          2 * pi * (1μm)^2 atol = (2 * 2pi * 1μm * 1nm)
    opt_rnd = OptionalStyle(Rounded(1μm), :test)
    @test sum(Polygons.area.(only.(to_polygons.(to_curvilinear(pa1[1], opt_rnd))))) ≈
          2 * pi * (1μm)^2 atol = (2 * 2pi * 1μm * 1nm)

    # No effect on BSplines or variable width Turn
    pa2 = Path()
    bspline!(pa2, [Point(1mm, 1mm)], 0°, Paths.CPW(2μm, 2μm))
    @test isempty(
        to_polygons(xor2d(to_curvilinear(pa2[1], Rounded(1μm)), to_polygons(pa2[1])))
    )

    pa3 = Path()
    turn!(pa3, 90°, 50μm, Paths.TaperTrace(5μm, 6μm))
    @test to_polygons(to_curvilinear(pa3[1], Rounded(1μm))) == to_polygons(pa3[1])

    # Multi-segment resolution
    ## Split full turn
    pa4 = Path()
    turn!(pa4, 360°, 50μm, Paths.Trace(5μm))
    rounded_node_polys = to_polygons.(to_curvilinear(pa4[1], Rounded(1μm)))[1]
    node_polys = to_polygons(pa4[1])
    @test isempty(to_polygons(xor2d(rounded_node_polys, node_polys)))
    ## Compound segment
    pa5 = Path()
    turn!(pa5, 90°, 50μm, Paths.CPW(5μm, 5μm))
    turn!(pa5, 90°, 50μm)
    simplify!(pa5)
    pa6 = Path()
    turn!(pa6, 180°, 50μm, Paths.CPW(5μm, 5μm))
    compound_node_polys = vcat(to_polygons.(to_curvilinear(pa5[1], Rounded(2μm)))...)
    single_node_polys = vcat(to_polygons.(to_curvilinear(pa6[1], Rounded(2μm)))...)
    @test all(is_sliver.(to_polygons(xor2d(compound_node_polys, single_node_polys))))
end

@testitem "Curve recovery — warn once on silent curve loss" setup = [CommonTestSetup] begin
    using DeviceLayout: Ellipse, Rectangle, union2d_curved, MeshSized
    using DeviceLayout.Curvilinear: _curve_loss_warned
    # An Ellipse carries curves but has no curve-recovery method: it is discretized with
    # no provenance, so the loss must be warned (once per entity type, not per entity).
    empty!(_curve_loss_warned)
    ell = Ellipse(Point(0.0μm, 0.0μm), (10.0μm, 5.0μm), 0.0°)
    @test_logs (:warn, r"no curve-recovery method") min_level = Logging.Warn union2d_curved([
        ell,
        centered(Rectangle(4μm, 4μm))
    ])
    # Second Ellipse: already warned, and the entity still discretizes and clips normally.
    out = @test_logs min_level = Logging.Warn union2d_curved(ell)
    @test length(out) == 1
    @test isempty(out[1].exterior.curves)

    # The styled path also warns when the innermost entity carries curves and the style
    # expansion falls back to plain polygons (no to_curvilinear method for the pair).
    empty!(_curve_loss_warned)
    @test_logs (:warn, r"no curve-recovery method") min_level = Logging.Warn union2d_curved(
        MeshSized(1μm)(ell)
    )

    # StyleDict doesn't warn for curve loss
    empty!(_curve_loss_warned)
    @test_logs min_level = Logging.Warn union2d_curved(
        StyleDict(Rounded(1μm))(union2d(ell))
    )
    @test Curvilinear._carries_curves(StyleDict(Rounded(1μm))(union2d(ell)))
    @test !Curvilinear._carries_curves(StyleDict(DeviceLayout.Plain())(union2d(ell)))

    # Curve-free inputs discretize losslessly: never warn.
    empty!(_curve_loss_warned)
    @test_logs min_level = Logging.Warn union2d_curved(centered(Rectangle(4μm, 4μm)))
    @test_logs min_level = Logging.Warn union2d_curved(
        MeshSized(1μm)(centered(Rectangle(4μm, 4μm)))
    )
    @test isempty(_curve_loss_warned)
end

@testitem "Curve recovery — circle four-arc representation (#251)" setup = [CommonTestSetup] begin
    using DeviceLayout: union2d_curved, difference2d_curved, union2d, xor2d
    using DeviceLayout: Rounded, MeshSized
    using DeviceLayout.Curvilinear:
        CurvilinearPolygon,
        to_curvilinear,
        _normalize_curved_clip_arg,
        _curve_loss_warned,
        iscircle

    c = Circle(Point(1.0μm, 2.0μm), 3.0μm)
    @test iscircle(c)

    # Exact four-arc form: quarter turns meeting at the axis-aligned extreme points.
    cp = CurvilinearPolygon(c)
    @test cp.curve_start_idx == [1, 2, 3, 4]
    @test all(t -> t isa Paths.Turn && t.α == 90.0° && t.r == 3.0μm, cp.curves)
    # Every discretized point lies on the circle to within the default 1 nm tolerance.
    @test all(points(to_polygons(cp))) do pt
        return abs(norm(pt - Point(1.0μm, 2.0μm)) - 3.0μm) < 2nm
    end
    # Unitless coordinates work too.
    @test length(CurvilinearPolygon(Circle(1.0)).curves) == 4
    # An unequal-radii ellipse has no exact arc form.
    @test_throws ArgumentError CurvilinearPolygon(
        Ellipse(Point(0.0μm, 0.0μm), (2.0μm, 1.0μm), 0.0°)
    )

    # Self-union recovers all four arcs exactly, with no curve-loss warning (a circle has
    # an exact arc form; an unequal-radii ellipse warns and discretizes).
    empty!(_curve_loss_warned)
    report = []
    out = @test_logs min_level = Logging.Warn union2d_curved([c]; report)
    @test length(out) == 1
    @test length(out[1].exterior.curves) == 4
    @test all(r -> r[1] == :recovered, report)
    @test isempty(to_polygons(xor2d(out, cp)))

    # A clip cutting through two arcs: with partial=false the untouched arcs recover, the
    # cut ones fall back to polylines and are reported :clipped.
    knife = Rectangle(Point(2.0μm, -2.0μm), Point(5.0μm, 6.0μm))
    report = []
    cut = difference2d_curved(c, knife; report, partial=false)
    @test length(cut) == 1
    @test length(cut[1].exterior.curves) == 2
    @test count(r -> r[1] == :recovered, report) == 2
    @test count(r -> r[1] == :clipped, report) == 2
    @test isempty(to_polygons(xor2d(cut, difference2d(cp, knife))))

    # Geometry-transparent and no-op styles preserve the arcs: MeshSized passes through,
    # and Rounded is a no-op on a circle (no straight-straight or line-arc corners).
    empty!(_curve_loss_warned)
    for ent in (MeshSized(1μm)(c), Rounded(1μm)(c))
        styled_out = @test_logs min_level = Logging.Warn union2d_curved(ent)
        @test length(styled_out[1].exterior.curves) == 4
        @test isempty(to_polygons(xor2d(styled_out, cp)))
    end
end

@testitem "Curve recovery — run grids of cut curves" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout.Curvilinear: discretize_with_provenance, _run_grid, _grid_point
    # The grid of a cut curve parallels its run, runs from exactly 0 to exactly 1, and maps
    # back to the points of `discretize_curve`: for a Turn (sampled uniformly in angle by
    # `circular_arc`), its constant offset, and a constant offset of a BSpline (sampled by
    # the spline's parameter).
    atol = DeviceLayout.onenanometer(Float64)
    dup_atol = 1e-3 * atol
    function check(c)
        pts = Point{Float64}[(0, 0), Paths.p0(c), Paths.p1(c), (0, 10)]
        _, runs = discretize_with_provenance(
            [CurvilinearRegion(CurvilinearPolygon(pts, [c], [2]))],
            Float64
        )
        g = _run_grid(only(runs), Float64, dup_atol)
        @test !isnothing(g)
        @test length(g) == length(only(runs).run)
        @test (g[1], g[end]) == (0.0, 1.0)
        @test issorted(g)
        @test all(
            isapprox.(
                _grid_point.(Ref(c), g),
                DeviceLayout.discretize_curve(c, atol; rtol=nothing);
                atol=dup_atol
            )
        )
    end
    turn = Paths.Turn(90.0°, 10.0; p0=Point(10.0, 0.0), α0=90.0°)
    check(turn)
    check(Paths.offset(turn, 1.0))
    bs = Paths.BSpline(
        Point{Float64}[(10, 0), (13, 3), (16, 2), (18, 6)],
        Point(1.0, 1.0),
        Point(1.0, 1.0)
    )
    check(Paths.offset(bs, 0.5))
    check(bs)
    # A spline that doesn't run forward takes its points from its reverse.
    @test !Paths.runs_forward(reverse(bs))
    check(reverse(bs))
    check(Paths.offset(reverse(bs), -0.5))
end

@testitem "Curve recovery — partial, both ends of a cut arc" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, difference2d
    t = Paths.Turn(90.0°, 2.0; p0=Point(18.0, 10.0), α0=0.0°)  # (18,10) → (20,12), center (18,12)
    region = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(10, 10), (18, 10), (20, 12), (20, 20), (10, 20)],
            [t],
            [2]
        )
    )
    on_arc_x(x) = Point(x, 12.0 - sqrt(4.0 - (x - 18.0)^2))
    # A vertical strip that removes the arc's middle but leaves the region connected above
    # it: both pieces land on the same contour, each ending on its edge of the strip.
    cutter =
        Polygon([Point(18.8, 9.0), Point(19.4, 9.0), Point(19.4, 14.0), Point(18.8, 14.0)])
    report = Tuple[]
    out = recover_curves(difference2d, region, cutter; report=report, partial=true)
    @test [r[1] for r in report] == [:partial, :partial]
    @test report[1][2] === report[2][2]
    curves = only(out).exterior.curves
    @test length(curves) == 2
    @test all(c -> c isa Paths.Turn && c.r == 2.0, curves)
    @test any(
        c ->
            Paths.p0(c) == Point(18.0, 10.0) &&
                isapprox(Paths.p1(c), on_arc_x(18.8); atol=1e-8),
        curves
    )
    @test any(
        c ->
            isapprox(Paths.p0(c), on_arc_x(19.4); atol=1e-8) &&
                isapprox(Paths.p1(c), Point(20.0, 12.0); atol=1e-8),
        curves
    )
    mismatch = to_polygons(xor2d(out, difference2d(region, cutter)))
    @test sum(abs.(DeviceLayout.Polygons.area.(mismatch)); init=0.0) < 1e-3

    # A taller strip severs the region: the pieces land on two contours, and both recover.
    cutter2 =
        Polygon([Point(18.8, 5.0), Point(19.4, 5.0), Point(19.4, 25.0), Point(18.8, 25.0)])
    report2 = Tuple[]
    out2 = recover_curves(difference2d, region, cutter2; report=report2, partial=true)
    @test [r[1] for r in report2] == [:partial, :partial]
    @test report2[1][3] != report2[2][3]
    curves2 = reduce(vcat, [r.exterior.curves for r in out2])
    @test any(c -> isapprox(Paths.p1(c), on_arc_x(18.8); atol=1e-8), curves2)
    @test any(c -> isapprox(Paths.p0(c), on_arc_x(19.4); atol=1e-8), curves2)

    # A cut just past the first chord leaves two discretization points, enough for a piece.
    y_cut = 12.0 - 2cosd(5)   # the arc's height 5° along; the first chord spans ~3.6°
    cutter3 = Polygon([
        Point(17.0, y_cut),
        Point(25.0, y_cut),
        Point(25.0, 15.0),
        Point(17.0, 15.0)
    ])
    report3 = Tuple[]
    out3 = recover_curves(difference2d, region, cutter3; report=report3, partial=true)
    @test [r[1] for r in report3] == [:partial]
    c3 = only(reduce(vcat, [r.exterior.curves for r in out3]))
    @test isapprox(c3.α, 5.0°; atol=1e-6°)
end

@testitem "Curve recovery — partial BSpline" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, difference2d
    bpts = Point{Float64}[(10, 0), (13, 3), (16, 2), (18, 6)]
    bs = Paths.BSpline(bpts, Point(1.0, 1.0), Point(1.0, 1.0))
    # The parameter where the spline crosses x = x_cut, by bisection.
    function crossing(x_cut)
        lo, hi = 0.0, 1.0
        for _ = 1:60
            mid = (lo + hi) / 2
            bs.r(mid).x < x_cut ? (lo = mid) : (hi = mid)
        end
        return (lo + hi) / 2
    end
    # The cut leaves the interior points (13, 3) and (16, 2) on the piece, or only the first,
    # and the spline is held either way round.
    forward = CurvilinearPolygon(Point{Float64}[(0, 0), bs.p0, bs.p1, (0, 10)], [bs], [2])
    backward = CurvilinearPolygon(
        Point{Float64}[(0, 10), bs.p1, bs.p0, (0, 0)],
        [reverse(bs)],
        [2]
    )
    for x_cut in (12.0, 16.5), polygon in (forward, backward)
        region = CurvilinearRegion(polygon)
        cutter = Polygon([
            Point(x_cut, -5.0),
            Point(19.0, -5.0),
            Point(19.0, 7.0),
            Point(x_cut, 7.0)
        ])
        report = Tuple[]
        out = recover_curves(difference2d, region, cutter; report=report, partial=true)
        @test [r[1] for r in report] == [:partial]
        piece = only(only(out).exterior.curves)
        @test piece isa Paths.BSpline
        # The piece is the spline from its start to the cut, and ends exactly on the cut,
        # whichever way the result's contour runs.
        from_start = Paths.p0(piece) == bs.p0
        @test from_start || Paths.p1(piece) == bs.p0
        @test (from_start ? Paths.p1(piece) : Paths.p0(piece)).x ≈ x_cut atol = 1e-9
        t_cut = crossing(x_cut)
        for u = 0:0.125:1
            t = (from_start ? u : 1 - u) * t_cut
            @test isapprox(piece.r(u), bs.r(t); atol=1e-9)
        end
    end
end

@testitem "Curve recovery — partial on a hole (reversed winding)" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, difference2d
    # Differencing a curved region out of a solid square puts the arc on the hole contour,
    # in reverse. A second cutter merges into the hole and cuts the arc: the piece is
    # recovered reversed, on the hole, ending on the cutter's edge.
    plus = Polygon([Point(0.0, 0), Point(30, 0), Point(30, 30), Point(0, 30)])
    tm = Paths.Turn(90.0°, 2.0; p0=Point(18.0, 10.0), α0=0.0°)  # (18,10) → (20,12)
    minus = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(10, 10), (18, 10), (20, 12), (20, 20), (10, 20)],
            [tm],
            [2]
        )
    )
    cutter = Polygon([
        Point(18.5, 10.5),
        Point(25.0, 10.5),
        Point(25.0, 13.0),
        Point(18.5, 13.0)
    ])
    report = Tuple[]
    out = recover_curves(difference2d, plus, [minus, cutter]; report=report, partial=true)
    @test [r[1] for r in report] == [:partial]
    @test sum(length(r.exterior.curves) for r in out) == 0
    c = only(reduce(vcat, [h.curves for r in out for h in r.holes]))
    @test c isa Paths.Turn
    @test c.r == 2.0
    @test isapprox(abs(c.α), asind(sqrt(4.0 - 1.5^2) / 2) * °; atol=1e-6°)
    # Reversed: the piece starts at the cut and ends at the arc's start.
    @test isapprox(Paths.p0(c), Point(18.0 + sqrt(4.0 - 1.5^2), 10.5); atol=1e-8)
    @test Paths.p1(c) ≈ Point(18.0, 10.0)
end

@testitem "Curve recovery — partial, crossing curves" setup = [CommonTestSetup] begin
    using DeviceLayout: union2d_curved, difference2d_curved, union2d, difference2d, xor2d
    using DeviceLayout.Curvilinear: CurvilinearPolygon
    # Union of overlapping circles: every boundary arc is cut where it crosses another
    # circle, and both pieces that meet at a crossing end exactly there.
    centers =
        [Point(0.0μm, 0.0μm), Point(5.0μm, 0.0μm), Point(0.0μm, 5.0μm), Point(5.0μm, 5.0μm)]
    circles = [Circle(c, 4.0μm) for c in centers]
    report = []
    blob = only(union2d_curved(circles; report, partial=true))
    @test count(r -> r[1] == :recovered, report) == 4   # outer quarter arcs, untouched
    @test count(r -> r[1] == :partial, report) == 8
    @test count(r -> r[1] == :clipped, report) == 4     # quarter arcs inside the union
    ext = blob.exterior
    @test length(ext.curves) == 12
    @test length(ext.p) == 12
    @test all(c -> c isa Paths.Turn && c.r == 4.0μm, ext.curves)
    # Consecutive arcs meet, and the four cusps, where two circles' pieces meet, lie on both
    # circles. (The other vertices join two arcs of one circle.)
    for i in eachindex(ext.curves)
        @test norm(Paths.p1(ext.curves[i]) - Paths.p0(ext.curves[mod1(i + 1, end)])) <
              1e-9μm
    end
    on_circles(p) = count(c -> abs(norm(p - c) - 4.0μm) < 1e-9μm, centers)
    @test count(p -> on_circles(p) == 2, ext.p) == 4
    @test all(p -> on_circles(p) >= 1, ext.p)
    mismatch = to_polygons(xor2d(blob, union2d(circles)))
    @test sum(abs.(DeviceLayout.Polygons.area.(mismatch)); init=0.0μm^2) < 0.05μm^2

    # A circle cut by a rectangle: the two untouched quarter arcs recover whole, the two cut
    # ones in pieces ending on the rectangle's edge x = 2 μm.
    c = Circle(Point(1.0μm, 2.0μm), 3.0μm)
    knife = Rectangle(Point(2.0μm, -2.0μm), Point(5.0μm, 6.0μm))
    report = []
    cut = only(difference2d_curved(c, knife; report, partial=true))
    @test count(r -> r[1] == :recovered, report) == 2
    @test count(r -> r[1] == :partial, report) == 2
    @test length(cut.exterior.curves) == 4
    ends = [p for p in cut.exterior.p if p.x > 1.5μm]
    @test length(ends) == 2
    @test all(p -> isapprox(p.x, 2.0μm; atol=1e-9μm), ends)
    @test sort([p.y for p in ends]) ≈ [2.0 - sqrt(8.0), 2.0 + sqrt(8.0)]μm

    # A circle and its copy, cut by another circle so that a piece keeps only two points:
    # the copy's twin piece is left out, and the result is the union without the copy. The
    # twin is reported as recovered by the piece, not as clipped.
    c = Circle(Point(0.0μm, 0.0μm), 5.0μm)
    x = Point(5.0μm * cosd(3.4), 5.0μm * sind(3.4))
    d = Circle(x - Point(5.0μm * cosd(266.6), 5.0μm * sind(266.6)), 5.0μm)
    report = []
    blob = only(union2d_curved([c, c, d]; report))
    report_single = []
    union2d_curved([c, d]; report=report_single)
    of_c(r) = r[1] == :partial && Paths.curvaturecenter(r[2]) ≈ c.center
    @test !any(r -> r[1] == :clipped, report)
    @test count(r -> r[1] == :partial, report) ==
          count(r -> r[1] == :partial, report_single) + count(of_c, report_single)
    @test length(blob.exterior.curves) ==
          length(only(union2d_curved([c, d])).exterior.curves)
    on_both(p) = all(k -> abs(norm(p - k.center) - 5.0μm) < 1e-9μm, (c, d))
    @test count(on_both, blob.exterior.p) == 2
    mismatch = to_polygons(xor2d(blob, union2d([c, c, d])))
    @test sum(abs.(DeviceLayout.Polygons.area.(mismatch)); init=0.0μm^2) < 0.05μm^2
end

@testitem "Curve recovery — partial safety guards" setup = [CommonTestSetup] begin
    using DeviceLayout: Point, CurvilinearPolygon, CurvilinearRegion, Paths, Polygon
    using DeviceLayout: recover_curves, difference2d, intersect2d
    M = DeviceLayout.Curvilinear
    t = Paths.Turn(90.0°, 2.0; p0=Point(18.0, 10.0), α0=0.0°)
    region = CurvilinearRegion(
        CurvilinearPolygon(
            Point{Float64}[(10, 10), (18, 10), (20, 12), (20, 20), (10, 20)],
            [t],
            [2]
        )
    )
    # A curve removed entirely is still :clipped.
    swallow =
        Polygon([Point(17.0, 9.5), Point(21.0, 9.5), Point(21.0, 13.0), Point(17.0, 13.0)])
    report = Tuple[]
    out = recover_curves(difference2d, region, swallow; report=report, partial=true)
    @test [r[1] for r in report] == [:clipped]
    @test sum(length(r.exterior.curves) for r in out) == 0

    # A piece of the curve with no discretization point stays polyline: a small box around
    # the middle of one chord (45° is halfway between the points at 43.2° and 46.8°) keeps
    # less than a chord of the arc.
    θ = 45.0
    mid = Point(18.0 + 2sind(θ), 12.0 - 2cosd(θ))
    d = 5e-3
    box = Polygon([
        mid + Point(-d, -d),
        mid + Point(d, -d),
        mid + Point(d, d),
        mid + Point(-d, d)
    ])
    report = Tuple[]
    out = recover_curves(intersect2d, region, box; report=report, partial=true)
    @test [r[1] for r in report] == [:clipped]
    @test all(isempty(r.exterior.curves) for r in out)

    # Span conflicts: sharing an end vertex is allowed (adjacent curves, closed loops),
    # anything else is not.
    inner, ends = falses(10), falses(10)
    M._claim!(inner, ends, 1, 4)                  # vertices 1-4
    @test !M._conflicts(inner, ends, 4, 3)        # shares the end vertex 4 only
    @test M._conflicts(inner, ends, 3, 3)         # vertex 3 is inside the first span
    @test M._conflicts(inner, ends, 2, 2)
    @test M._conflicts(inner, ends, 10, 3)        # wraps around onto the end vertex 1
    @test !M._conflicts(inner, ends, 8, 4)        # 8, 9, 10, 1: ends at vertex 1
    inner, ends = falses(8), falses(8)
    M._claim!(inner, ends, 1, 5)                  # a closed loop of two curves
    @test !M._conflicts(inner, ends, 5, 5)        # 5, 6, 7, 8, 1

    # Slivers: an anchor within the constructor's duplicate tolerance of a neighbor, or of
    # the other anchor, rejects the piece.
    p(x, y=0.0) = Point(x, y)
    @test M._sliver_free(p(1), p(2), p(3), p(4, 1), 0.01)
    @test !M._sliver_free(p(1), p(2), p(3), p(3.005), 0.01)
    @test !M._sliver_free(p(1.995), p(2), p(3), p(4), 0.01)
    @test !M._sliver_free(p(1), p(2), p(2.005, 0.001), p(4), 0.01)

    # Crossings: two lines cross where they do, parallel lines don't, and a crossing outside
    # either interval isn't one.
    line(a, b) = t -> a + t * (b - a)
    fa, fb = line(p(0.0, 0.0), p(2.0, 0.0)), line(p(1.0, -1.0), p(1.0, 1.0))
    @test all(M._crossing(fa, (0.0, 1.0), 0.2, fb, (0.0, 1.0), 0.9, 1e-12) .≈ (0.5, 0.5))
    @test isnothing(
        M._crossing(
            fa,
            (0.0, 1.0),
            0.2,
            line(p(0.0, 1.0), p(2.0, 1.0)),
            (0.0, 1.0),
            0.5,
            1e-12
        )
    )
    @test isnothing(M._crossing(fa, (0.0, 0.4), 0.2, fb, (0.0, 1.0), 0.9, 1e-12))

    # Placing a piece: it replaces its span, unless its ends meet or it would leave an anchor
    # within the duplicate tolerance of a neighbor.
    pts = DeviceLayout.discretize_curve(t, 1e-3; rtol=nothing)
    pr = M.ProvenanceRun(DeviceLayout.Polygons.clipperize.(pts), t)
    grid = M._run_grid(pr, Float64, 1e-6)
    span = (start=1, len=3, reversed=false, lo=1, hi=3)
    contour_of(points) =
        M._Contour(points, DeviceLayout.Polygons.clipperize.(points), Tuple{Int, M._Span}[])
    far = [p(30.0, 30.0), p(0.0, 30.0)]
    contour = contour_of(Point{Float64}[pts[1:3]..., far...])
    @test M._place_piece!(contour, pr, grid, span, nothing, nothing, 1e-6)
    @test Paths.p1(only(contour.placed).seg) ≈ pts[3]
    contour = contour_of(Point{Float64}[pts[1:3]..., far...])
    @test !M._place_piece!(contour, pr, grid, span, grid[3], nothing, 1e-6)
    contour = contour_of(Point{Float64}[pts[1:3]..., pts[3] + p(1e-7, 0.0), far...])
    @test !M._place_piece!(contour, pr, grid, span, nothing, nothing, 1e-6)
    @test isempty(contour.placed)
    # A piece whose end would miss its vertex by more than the duplicate tolerance, as where
    # another piece moved a shared cut vertex first, stays polyline.
    t_cut = (grid[3] + grid[4]) / 2
    x_cut = M._grid_point(t, t_cut)
    for (shift, placed) in ((0.0, true), (1e-5, false))
        local contour = contour_of(Point{Float64}[pts[1:3]..., x_cut, far...])
        contour.moved[4] = x_cut + p(shift, 0.0)
        @test M._place_piece!(contour, pr, grid, span, nothing, t_cut, 1e-6) == placed
    end

    # Cut vertices: on the chord, strictly between its points, within one grid unit.
    ip(x, y) = Point{Int64}(x, y)
    @test M._on_chord(ip(5, 0), ip(0, 0), ip(10, 0))
    @test M._on_chord(ip(5, 1), ip(0, 0), ip(10, 0))
    @test !M._on_chord(ip(5, 2), ip(0, 0), ip(10, 0))
    @test !M._on_chord(ip(0, 0), ip(0, 0), ip(10, 0))
    @test !M._on_chord(ip(11, 0), ip(0, 0), ip(10, 0))
end

@testitem "Curve recovery — partial, path traces" setup = [CommonTestSetup] begin
    using DeviceLayout: difference2d_curved, union2d_curved, difference2d, xor2d
    # The edges of a path's trace are offsets of its segments, the curves the partial pass
    # is for. Each piece ends at the path's start or end, at the joint between its segments,
    # or exactly on a cutter's edge.
    function check_pieces(
        path,
        cutters;
        offset_type=Paths.ConstantOffset,
        max_mismatch=0.01μm^2
    )
        report = []
        out = difference2d_curved(path, cutters; report, partial=true)
        @test !isempty(report)
        @test all(r -> r[1] == :partial, report)
        pieces = [c for r in out for c in r.exterior.curves]
        @test length(pieces) == length(report)
        @test all(c -> c isa offset_type, pieces)
        on_cutter(q) =
            any(cutters) do k
                b, e = bounds(k), 1e-9μm
                return b.ll.x - e <= q.x <= b.ur.x + e &&
                       b.ll.y - e <= q.y <= b.ur.y + e &&
                       min(
                           abs(q.x - b.ll.x),
                           abs(q.x - b.ur.x),
                           abs(q.y - b.ll.y),
                           abs(q.y - b.ur.y)
                       ) < e
            end
        @test all(c -> on_cutter(Paths.p0(c)) != on_cutter(Paths.p1(c)), pieces)
        # Same region as clipping the path discretized at 0.01 nm (< 0.01 nm on average over
        # about a millimeter of edges). At the default 1 nm, plain clipping of a B-spline
        # trace is the less accurate side.
        fine(x) = to_polygons(x; atol=0.01nm)
        reference = difference2d(reduce(vcat, fine.(path.nodes)), cutters)
        mismatch = to_polygons(xor2d(reduce(vcat, fine.(out)), reference))
        @test sum(abs.(DeviceLayout.Polygons.area.(mismatch)); init=0.0μm^2) < max_mismatch
        return out
    end

    # A trace turn cut across the middle: two pieces per edge.
    trace = Path(Point(0.0μm, 0.0μm))
    turn!(trace, 90°, 50μm, Paths.Trace(10μm))
    out = check_pieces(trace, [Rectangle(Point(20μm, 10μm), Point(80μm, 30μm))])
    @test length(out) == 2
    @test all(r -> length(r.exterior.curves) == 2, out)

    # A CPW turn followed by a B-spline, each cut across the middle.
    cpw = Path(Point(0.0μm, 0.0μm))
    turn!(cpw, 90°, 50μm, Paths.CPW(10μm, 6μm))
    bspline!(cpw, [Point(100μm, 150μm)], 90°; auto_speed=true, auto_curvature=true)
    cutters = [
        Rectangle(Point(20μm, 10μm), Point(80μm, 30μm)),
        Rectangle(Point(60μm, 90μm), Point(120μm, 110μm))
    ]
    out = check_pieces(cpw, cutters)
    pieces = [c for r in out for c in r.exterior.curves]
    @test count(c -> c.seg isa Paths.Turn, pieces) == 8
    @test count(c -> c.seg isa Paths.BSpline, pieces) == 8

    # A tapered trace on a B-spline, cut across the middle. Its edges are general offsets,
    # whose pieces keep the taper: a piece with the wrong offset would show in the area. The
    # pieces are on the edges to 1e-9 nm, and the bound allows for the two discretizations
    # at 0.01 nm along about 3 mm of pieces.
    taper = Path(Point(0.0μm, 0.0μm))
    bspline!(
        taper,
        [Point(800μm, 60μm), Point(1600μm, 0μm)],
        0°,
        Paths.TaperTrace(20μm, 6μm)
    )
    out = check_pieces(
        taper,
        [Rectangle(Point(700μm, -100μm), Point(900μm, 200μm))];
        offset_type=Paths.GeneralOffset,
        max_mismatch=0.02μm^2
    )
    @test length(out) == 2
    @test all(r -> length(r.exterior.curves) == 2, out)

    # Two B-spline traces 2 mm long that cross: each piece ends on its contour vertices
    # within the CurvilinearPolygon tolerance, including where two pieces meet at a cut.
    a = Path(Point(0μm, 0μm); α0=0°)
    bspline!(
        a,
        [Point(1000μm, 89.337μm), Point(2000μm, 23.172μm)],
        -13.487°,
        Paths.Trace(10μm);
        auto_speed=true
    )
    b = Path(Point(200μm, 16.488μm); α0=2.29°)
    bspline!(
        b,
        [Point(1100μm, 31.755μm), Point(1800μm, 60.438μm)],
        2.29°,
        Paths.Trace(10μm);
        auto_speed=true
    )
    report = []
    out = union2d_curved([a[1], b[1]]; report)
    @test count(r -> r[1] == :partial, report) == 8
    @test sum(
        r -> length(r.exterior.curves) + sum(h -> length(h.curves), r.holes; init=0),
        out
    ) == 8
    @test sum(length.(to_polygons.(out))) > 0
end

@testitem "Curve recovery — partial, shallow cut and cut through a point" setup =
    [CommonTestSetup] begin
    using DeviceLayout: difference2d_curved, xor2d_curved, CurvilinearPolygon
    M = DeviceLayout.Curvilinear
    # A straight cut 2 nm below the top of a circle meets it at a shallow angle. The cut
    # vertices move along the cutting edge to the exact crossings, about 40 nm from where
    # clipping put them, and the pieces end there.
    c = Circle(Point(0.0μm, 0.0μm), 5.0μm)
    knife = Rectangle(Point(-1.0μm, 4.998μm), Point(1.0μm, 6.0μm))
    report = []
    cut = only(difference2d_curved(c, knife; report, partial=true))
    @test count(r -> r[1] == :partial, report) == 2
    x_cross = sqrt((5.0μm)^2 - (4.998μm)^2)
    top = [p for p in cut.exterior.p if p.y > 4.99μm]
    @test length(top) == 2
    @test all(p -> isapprox(p.y, 4.998μm; atol=1e-9μm), top)
    @test sort([p.x for p in top]) ≈ [-x_cross, x_cross]
    ends = [q for c in cut.exterior.curves for q in (Paths.p0(c), Paths.p1(c))]
    @test count(q -> any(p -> isapprox(q, p; atol=1e-9μm), top), ends) == 2

    # A cut exactly through a discretization point of an arc leaves that point on both sides,
    # and both pieces, which share it, are recovered.
    circ = CurvilinearPolygon(Circle(Point(0.0, 0.0), 5.0))
    _, runs = M.discretize_with_provenance([circ], Float64)
    run_points = runs[1].run
    q = run_points[cld(length(run_points), 2)]
    x_knife = q.x / DeviceLayout.Polygons.SCALE
    @test DeviceLayout.Polygons.clipperize(Point(x_knife, 0.0)).x == q.x
    half = Polygon([
        Point(x_knife, -6.0),
        Point(10.0, -6.0),
        Point(10.0, 6.0),
        Point(x_knife, 6.0)
    ])
    report = []
    out = xor2d_curved(circ, half; report, partial=true)
    @test count(r -> r[1] == :partial && r[2] === circ.curves[1], report) == 2
    @test sum(length(r.exterior.curves) for r in out) == 6
end

@testitem "Curve recovery — a shared curve held as a turn and its reverse" setup =
    [CommonTestSetup] begin
    using DeviceLayout: difference2d_curved, difference2d
    using DeviceLayout.Curvilinear: discretize_with_provenance
    # A sector, and a plate with that sector as a hole: the two regions share the arc, but
    # the plate holds it as the reversed turn, optionally with its heading written a full
    # turn larger. For these radii and positions, points calculated from each copy's own
    # fields differ in the last bits and snap to grid points one unit apart. The operation
    # does not cut the arc, so `sector - plate` must have it as the original curve, not as a
    # polyline of some 200 chords.
    function shared_arc(r, cx, θ0, turns)
        c = Point(cx, 777.0μm)
        t = Paths.Turn(90.0°, r; p0=c + Point(r * cosd(θ0), r * sind(θ0)), α0=(θ0 + 90.0)°)
        a, b = Paths.p0(t), Paths.p1(t)
        sector = CurvilinearRegion(CurvilinearPolygon([c, a, b], [t], [2]))
        rt = reverse(t)
        rt = Paths.Turn(rt.α, rt.r, rt.p0, rt.α0 + turns * 360.0°)
        square = [c + 3r * Point(x, y) for (x, y) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        plate = CurvilinearRegion(
            CurvilinearPolygon(square, Paths.Segment[], Int[]),
            [CurvilinearPolygon([c, b, a], [rt], [2])]
        )
        return sector, plate
    end
    for (r, cx, θ0, turns) in (
        (196.0μm, 250.0μm, 270.0, 0),
        (196.0μm, -777.0μm, 180.0, 0),
        (103.0μm, -3000.0μm, 90.0, 1),
        (147.5μm, 1234.0μm, 180.0, 1),
        (189.5μm, -777.0μm, 180.0, 1)
    )
        sector, plate = shared_arc(r, cx, θ0, turns)
        # The two copies have the same points on the grid.
        _, rs = discretize_with_provenance([sector], typeof(r))
        _, rp = discretize_with_provenance([plate], typeof(r))
        @test rs[1].run == reverse(rp[1].run)
        report = []
        out = only(difference2d_curved(sector, plate; report))
        @test length(out.exterior.p) == 3
        @test all(x -> x[1] == :recovered, report)
        curve = only(out.exterior.curves)
        @test curve.r == r && abs(curve.α) == 90.0°
        # Same region as the plain boolean, to within the chords' 1 nm sagitta.
        slivers = to_polygons(xor2d(out, difference2d(sector, plate)))
        @test sum(
            abs(DeviceLayout.Polygons.signed_area(p)) for p in slivers;
            init=0.0μm^2
        ) < 1nm * Paths.pathlength(curve)
        # Likewise after both regions are moved together, as when one reference places them.
        f = Translation(Point(1234.5μm, -777.7μm)) ∘ Rotation(33.0°)
        moved_sector, moved_plate = transform(sector, f), transform(plate, f)
        _, rs = discretize_with_provenance([moved_sector], typeof(r))
        _, rp = discretize_with_provenance([moved_plate], typeof(r))
        @test rs[1].run == reverse(rp[1].run)
        moved_out = only(difference2d_curved(moved_sector, moved_plate))
        @test length(moved_out.exterior.p) == 3 && length(moved_out.exterior.curves) == 1
    end
end

@testitem "Curve recovery — a shared curve held as a B-spline and its reverse" setup =
    [CommonTestSetup] begin
    using DeviceLayout: difference2d_curved
    using DeviceLayout.Curvilinear: discretize_with_provenance
    using Random
    # A region bounded by a spline, or an edge of a trace along one, and a plate with that
    # region as a hole, which holds the curve reversed. The operation doesn't cut the curve,
    # so `region - plate` must have it as the original curve, not as a polyline.
    rng = MersenneTwister(3)
    for _ = 1:20, offset in (false, true)
        c = Point(500rand(rng), -1000rand(rng)) * 1.0μm
        a, b = c + Point(-100.0μm, 50.0μm), c + Point(100.0μm, 50.0μm)
        interior = [c + Point(x, 50 + 20rand(rng)) * 1.0μm for x in (-33, 33)]
        tangent = Point(1.0, 0.5rand(rng) - 0.25) * 200.0μm
        curve = Paths.BSpline([[a]; interior[1:rand(rng, 0:2)]; [b]], tangent, tangent)
        offset && (curve = Paths.offset(curve, 2.0μm))
        a, b = Paths.p0(curve), Paths.p1(curve)
        region = CurvilinearRegion(CurvilinearPolygon([c, a, b], [curve], [2]))
        square =
            [c + 300.0μm * Point(x, y) for (x, y) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        plate = CurvilinearRegion(
            CurvilinearPolygon(square, Paths.Segment[], Int[]),
            [CurvilinearPolygon([c, b, a], [reverse(curve)], [2])]
        )
        _, rr = discretize_with_provenance([region], typeof(1.0μm))
        _, rp = discretize_with_provenance([plate], typeof(1.0μm))
        @test rr[1].run == reverse(rp[1].run)
        report = []
        out = only(difference2d_curved(region, plate; report))
        @test length(out.exterior.p) == 3
        recovered = only(out.exterior.curves)
        @test recovered isa typeof(curve)
        ends = (Paths.p0(recovered), Paths.p1(recovered))
        @test any(q -> isapprox(q, a; atol=1e-6nm), ends)
        @test any(q -> isapprox(q, b; atol=1e-6nm), ends)
        @test all(x -> x[1] == :recovered, report)
    end
    # The same with pieces of 2 mm splines, as a cut leaves them, held forward by the region.
    for _ = 1:20, offset in (false, true)
        c = Point(5000rand(rng), -10000rand(rng)) * 1.0μm
        a, b = c + Point(-1000.0μm, 500.0μm), c + Point(1000.0μm, 500.0μm)
        interior = [c + Point(x, 500 + 200rand(rng)) * 1.0μm for x in (-330, 330)]
        tangent = Point(1.0, 0.5rand(rng) - 0.25) * 2000.0μm
        spline = Paths.BSpline([[a]; interior[1:rand(rng, 0:2)]; [b]], tangent, tangent)
        piece = DeviceLayout.Curvilinear._trim_bspline(
            spline,
            0.05 + 0.2rand(rng),
            0.75 + 0.2rand(rng),
            true,
            true
        )
        Paths.runs_forward(piece) || (piece = reverse(piece))
        curve = offset ? Paths.offset(piece, 2.0μm) : piece
        a, b = Paths.p0(curve), Paths.p1(curve)
        apex = c + Point(0.0μm, 1500.0μm)
        region = CurvilinearRegion(CurvilinearPolygon([apex, a, b], [curve], [2]))
        square =
            [c + 3000.0μm * Point(x, y) for (x, y) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        plate = CurvilinearRegion(
            CurvilinearPolygon(square, Paths.Segment[], Int[]),
            [CurvilinearPolygon([apex, b, a], [reverse(curve)], [2])]
        )
        _, rr = discretize_with_provenance([region], typeof(1.0μm))
        _, rp = discretize_with_provenance([plate], typeof(1.0μm))
        @test rr[1].run == reverse(rp[1].run)
        report = []
        out = only(difference2d_curved(region, plate; report))
        @test only(out.exterior.curves) isa typeof(curve)
        @test all(x -> x[1] == :recovered, report)
    end
end

@testitem "Curve recovery — partial, a cut through the other curve's discretization point" setup =
    [CommonTestSetup] begin
    using DeviceLayout: union2d_curved, difference2d_curved
    statuses(report) =
        [count(e -> e[1] === s, report) for s in (:recovered, :partial, :clipped)]
    # B is centered on a diagonal of A, so the circles cross exactly at the 45°
    # discretization point of one of B's quarter arcs. B's piece reaches the cut vertex past
    # that point, and A's piece ends at the same vertex, which the point is within the
    # duplicate tolerance of, but inside B's piece. A's arc through B comes back in its two
    # pieces outside B, and only B's arc inside A is lost.
    A = Circle(Point(0.5, -0.5), 2.25)
    B = Circle(Point(2.0, -2.0), 0.75)
    report = []
    union2d_curved(A, B; report)
    @test statuses(report) == [4, 4, 1]
    # Here the piece that ends at such a cut is placed first, before the point beside it is
    # inside the other piece, and it is placed on a second try.
    A = Circle(Point(-1.0, -1.5), 4.25)
    B = Circle(Point(1.5, 0.25), 1.75)
    report = []
    regions = difference2d_curved(A, B; report)
    @test statuses(report) == [4, 4, 1]
    @test all(e -> e[1] === :clipped || e[3] == 1, report)
    @test length(only(regions).exterior.curves) == 8
end

@testitem "Curve recovery — a contour narrower than the duplicate tolerance" setup =
    [CommonTestSetup] begin
    using DeviceLayout: xor2d_curved, xor2d
    using DeviceLayout.Curvilinear: discretize_with_provenance, _normalize_curved_clip_arg
    # B touches A from inside, and `xor2d` of their discretizations returns three slivers
    # along the tangent point, one of them a triangle with pm edges. The CurvilinearPolygon
    # constructor would merge its vertices into a loop of two points, so it is left out. The
    # far circle comes after it in the clipped result, and the report's contour index for
    # its arcs follows it.
    A = Circle(Point(0.25, 0.75), 5.0)
    far = Circle(Point(-20.0, 0.0), 1.0)
    B = Circle(Point(-1.8211359202679902, 1.6291450391008668), 2.75)
    plus = [A, far]
    discretized(x) =
        first(discretize_with_provenance(_normalize_curved_clip_arg(x), Float64))
    @test length(to_polygons(xor2d(discretized(plus), discretized(B)))) == 5
    for partial in (true, false)
        report = []
        regions = xor2d_curved(plus, B; report, partial)
        @test length(regions) == 4
        @test all(r -> length(r.exterior.p) >= 3, regions)
        contours = [c for r in regions for c in (r.exterior, r.holes...)]
        k = only(findall(c -> length(c.curves) == 4 && c.curves[1].r == 1.0, contours))
        @test count(e -> e[1] === :recovered && e[3] == k, report) == 4
    end
    # A smaller sliver would come back as an empty loop, the `NoRender` sentinel.
    A = Circle(Point(-2.0, -0.75), 1.25)
    B = Circle(Point(-1.8454915028125263, -1.2255282581475768), 0.75)
    for partial in (true, false)
        @test all(r -> length(r.exterior.p) >= 3, xor2d_curved(A, B; partial))
    end
end

@testitem "Curve recovery — a piece too flat to leave a loop of two vertices" setup =
    [CommonTestSetup] begin
    using DeviceLayout: xor2d_curved
    # B touches A from inside, and one region of the result is a sliver 23.6 nm long. A
    # piece of B's arc could replace three of its four vertices, but the piece's sagitta is
    # under the 1 nm tolerance, so the loop would discretize to two points. The piece stays
    # polyline, as without `partial`.
    A = Circle(Point(0.175, 0.0), 0.15)
    B = Circle(Point(0.12114052766776084, -0.05219345974442358), 0.075)
    for partial in (true, false)
        regions = xor2d_curved(A, B; partial)
        @test length(regions) == 2
        @test all(r -> length(only(to_polygons(r)).p) >= 3, regions)
    end
end

@testitem "Curve recovery — a piece whose cut lands beside the next vertex" setup =
    [CommonTestSetup] begin
    using DeviceLayout: intersect2d_curved
    statuses(report) =
        [count(e -> e[1] === s, report) for s in (:recovered, :partial, :clipped)]
    # B touches A from inside. One piece of B's arc, extended to its cut, would end 0.07 pm
    # from the next vertex, which the CurvilinearPolygon constructor would merge with it. The
    # piece ends at its last surviving point instead, so B's arc comes back in both pieces.
    A = Circle(Point(-0.25, 1.5), 4.0)
    B = Circle(Point(-0.25, 1.5) + 2.25 * Point(cosd(310), sind(310)), 1.75)
    report = []
    regions = intersect2d_curved(A, B; report)
    @test statuses(report) == [3, 2, 4]
    @test length(only(regions).exterior.curves) == 5
end
