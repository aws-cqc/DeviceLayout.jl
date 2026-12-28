@testitem "Rounding" setup = [CommonTestSetup] begin
    using Random, LinearAlgebra
    rng = MersenneTwister(1337)
    c = Cell("main", nm)
    poly = Polygon(Point(0, 0)μm, Point(1, 0)μm, Point(1, 1)μm)
    render!(c, Polygons.Rounded(0.1μm)(poly); atol=20nm)
    @test length(points((elements(c)[1]))) == 9

    cs = CoordinateSystem("abc", nm)
    render!(cs, Polygons.Rounded(0.1μm)(poly), GDSMeta(0))
    c = Cell(cs, nm; atol=20nm)
    @test length(points((elements(c)[1]))) == 9

    # check that polygons aren't rounded if min_angle is set
    poly = Polygons._round_poly(circle_polygon(10μm, 5°), 0.5μm, min_angle=10 / 180 * π)
    @test length(points(poly)) == 72

    @test Polygons._round_poly(Rectangle(10.0, 10.0), 1.0) isa Polygon

    # check that for `_round_poly`, points corresponding to those not included in
    # `corner_indices` will be present in the returned polygon by construction, regardless
    # of rounding radius. Needed for `terminate!` to behave as expected.
    poly = Polygon(
        Point(0, 2.0)μm,
        Point(0, 1)μm,
        Point(1, 1)μm,
        Point(1, 0)μm,
        Point(2, 0)μm,
        Point(2, 2)μm
    )
    for r in (0.5μm, 1.0μm, 2.0μm)
        rpoly = Polygons._round_poly(poly, r; corner_indices=[3])
        @test Point(0, 1.0)μm in points(rpoly)
        @test Point(1.0, 0)μm in points(rpoly)
    end

    # Rounding a clipped polygon equivalent to clipping rounded polygons.
    r1 = centered(Rectangle(2μm, 2μm))
    r2 = centered(Rectangle(1μm, 1μm))

    # A clipped polygon, where the round has been discretized on each clip.
    rd1 = Polygons._round_poly(difference2d(r1, r2), 0.25μm)
    r1 = Polygons._round_poly(r1, 0.25μm)
    r2 = Polygons._round_poly(r2, 0.25μm)

    rd2 = difference2d(r1, r2)
    @test isapprox(rd1, rd2, atol=0.1nm)

    # Rounding with style
    r1 = centered(Rectangle(2μm, 2μm))
    r2 = centered(Rectangle(1μm, 1μm))
    rd3 = Polygons.Rounded(0.25μm)(difference2d(r1, r2))
    @test all(isapprox.(to_polygons(rd1), to_polygons(rd3), atol=0.1nm))

    # rendering a styled ClippedPolygon should give no warnings
    cs = CoordinateSystem("test", nm)
    place!(cs, rd3, GDSMeta())
    @test_nowarn render!(Cell("test", nm), cs)

    # Rounding of subset of vertices with style
    rs1 = Polygons.Rounded(0.25μm, p0=points(r1)[[1, 3]])(r1)
    rs2 = Polygons.Rounded(0.25μm, p0=points(r2)[[1, 3]])(r2)

    # Clipping subrounded style
    rd1 = Polygons._round_poly(difference2d(r1, r2), 0.25μm, corner_indices=[1, 3])
    # Infinite tolerance selects the nearest vertex of every contour
    rd2 = Polygons.Rounded(0.25μm, p0=points(r1)[[1, 3]], selection_tolerance=Inf * μm)(
        difference2d(r1, r2)
    )
    @test all(isapprox.(to_polygons(rd1), to_polygons(rd2), atol=0.1nm))

    # StyleDict to apply different style at each level.
    r1 = centered(Rectangle(2μm, 2μm))
    r2 = centered(Rectangle(1μm, 1μm))
    rd1 = difference2d(r1, r2)
    bk = deepcopy(rd1) # check no mutation

    # rendering with a plain style d should change nothing
    d = StyleDict()
    plain_render = to_polygons(rd1, d)
    @test all(isapprox.(plain_render, to_polygons(rd1), atol=0.1nm))

    # rendering with NoRender should give nothing
    d = StyleDict(DeviceLayout.NoRender())
    no_render = to_polygons(rd1, d)
    @test isempty(no_render)

    # rendering with a StyleDict of Rounded equivalent to same on all nodes.
    d = StyleDict(Polygons.Rounded(0.25μm))
    all_rounded_render = to_polygons(rd1, d)
    rdr = Polygons.Rounded(0.25μm)(rd1)
    @test all(isapprox.(all_rounded_render, to_polygons(rdr), atol=0.1nm))
    @test bk == rd1 # does not mutate rd1
    # On an entity without contours, the StyleDict applies the style of its single contour
    @test to_polygons(r1, d) == to_polygons(Polygons.Rounded(0.25μm)(r1))
    # and styles at other indices throw rather than being ignored
    d2 = StyleDict()
    d2[2] = Polygons.Rounded(0.25μm)
    cpw = Path(0.0μm, 0.0μm)
    straight!(cpw, 10.0μm, Paths.CPW(2.0μm, 1.0μm))
    @test_throws ArgumentError to_polygons(d2(cpw[1]))

    # Repeat call
    all_rounded_render = to_polygons(rd1, d)
    @test all(isapprox.(all_rounded_render, to_polygons(rdr), atol=0.1nm))
    @test bk == rd1 # does not mutate rd1

    # Apply a rounding to only the negative
    d = StyleDict()
    d[rd1[1, 1]] = Polygons.Rounded(0.25μm)

    cs = CoordinateSystem("test", nm)
    place!.(cs, to_polygons(rd1, d), GDSMeta())
    @test_nowarn render!(Cell("test", nm), cs)

    @test to_polygons(rd1, d) != plain_render
    @test to_polygons(rd1, d) != all_rounded_render

    rds = DeviceLayout.styled(rd1, d)
    @test to_polygons(rds) != plain_render
    @test to_polygons(rds) != all_rounded_render
    @test to_polygons(rd1, d) == to_polygons(rds)

    cs = CoordinateSystem("test", nm)
    place!(cs, rds, GDSMeta())
    @test_nowarn render!(Cell("test", μm), cs)

    cs = CoordinateSystem("test", μm)
    place!(cs, rds, GDSMeta())
    @test_nowarn render!(Cell("test", nm), cs)

    cs = CoordinateSystem("test", nm)
    place!.(cs, to_polygons(rds), GDSMeta())
    @test_nowarn render!(Cell("test", nm), cs)

    # Different accessors and setters for StyleDict
    d2 = StyleDict()
    d2[1, 1] = Polygons.Rounded(0.25μm)
    rds2 = DeviceLayout.styled(rd1, d2)
    @test to_polygons(rds) == to_polygons(rds2)

    d2 = StyleDict()
    d2[[1, 1]] = Polygons.Rounded(0.25μm)
    rds2 = DeviceLayout.styled(rd1, d2)
    @test to_polygons(rds) == to_polygons(rds2)

    @test d2[1] == DeviceLayout.Plain()
    @test d2[[1]] == DeviceLayout.Plain()
    @test radius(d2[1, 1]) == radius(Polygons.Rounded(0.25μm))
    @test d2[1, 1].min_side_len == Polygons.Rounded(0.25μm).min_side_len
    @test d2[1, 1].min_angle == Polygons.Rounded(0.25μm).min_angle
    @test d2[1, 1].p0 == Polygons.Rounded(0.25μm).p0

    @test radius(d2[[1, 1]]) == radius(Polygons.Rounded(0.25μm))
    @test d2[[1, 1]].min_side_len == Polygons.Rounded(0.25μm).min_side_len
    @test d2[[1, 1]].min_angle == Polygons.Rounded(0.25μm).min_angle
    @test d2[[1, 1]].p0 == Polygons.Rounded(0.25μm).p0

    # `addstyle!` is documented for all three location forms, and the `PolyNode` form must
    # agree with the `setindex!` spelling above, which routes through it.
    d3 = StyleDict()
    Polygons.addstyle!(d3, Polygons.Rounded(0.25μm), rd1[1, 1])
    @test to_polygons(DeviceLayout.styled(rd1, d3)) == to_polygons(rds)
    d3 = StyleDict()
    Polygons.addstyle!(d3, Polygons.Rounded(0.25μm), 1, 1)
    @test to_polygons(DeviceLayout.styled(rd1, d3)) == to_polygons(rds)
    d3 = StyleDict()
    Polygons.addstyle!(d3, Polygons.Rounded(0.25μm), [1, 1])
    @test to_polygons(DeviceLayout.styled(rd1, d3)) == to_polygons(rds)

    # Apply a Rounding style specified by target points
    sty = Polygons.Rounded(2.0μm, p0=[Point(1.0μm, 1.0μm), Point(-1.0μm, -1.0μm)])
    r = centered(Rectangle(2.0μm, 2.0μm))
    rs = styled(r, sty)
    cs = CoordinateSystem("test", nm)
    c = Cell("test", nm)
    @test_nowarn place!(cs, rs, GDSMeta())
    @test_nowarn render!(c, cs)

    @test Point(1.0μm, 1.0μm) ∉ points(to_polygons(rs))
    @test Point(-1.0μm, -1.0μm) ∉ points(to_polygons(rs))
    @test Point(1.0μm, -1.0μm) ∈ points(to_polygons(rs))
    @test Point(-1.0μm, 1.0μm) ∈ points(to_polygons(rs))

    # Applying a reflection about x = 0 transforms `p0`.
    yref = DeviceLayout.Reflection(π / 2)
    rsref = yref(rs)
    cs = CoordinateSystem("test", nm)
    c = Cell("test", nm)
    @test_nowarn place!(cs, rsref, GDSMeta())
    @test_nowarn render!(c, cs)

    @test Point(1.0μm, 1.0μm) ∈ points(to_polygons(rsref))
    @test Point(-1.0μm, -1.0μm) ∈ points(to_polygons(rsref))
    @test Point(1.0μm, -1.0μm) ∉ points(to_polygons(rsref))
    @test Point(-1.0μm, 1.0μm) ∉ points(to_polygons(rsref))

    # inverse selection reverses the effect
    sty = Polygons.Rounded(
        2.0μm,
        p0=[Point(1.0μm, 1.0μm), Point(-1.0μm, -1.0μm)],
        inverse_selection=true
    )
    rs = styled(r, sty)
    cs = CoordinateSystem("test", nm)
    c = Cell("test", nm)
    @test_nowarn place!(cs, rs, GDSMeta())
    @test_nowarn render!(c, cs)

    @test Point(1.0μm, 1.0μm) ∈ points(to_polygons(rs))
    @test Point(-1.0μm, -1.0μm) ∈ points(to_polygons(rs))
    @test Point(1.0μm, -1.0μm) ∉ points(to_polygons(rs))
    @test Point(-1.0μm, 1.0μm) ∉ points(to_polygons(rs))

    # Applying a reflection about x = 0 transforms `p0`.
    yref = DeviceLayout.Reflection(π / 2)
    rsref = yref(rs)
    cs = CoordinateSystem("test", nm)
    c = Cell("test", nm)
    @test_nowarn place!(cs, rsref, GDSMeta())
    @test_nowarn render!(c, cs)

    @test Point(1.0μm, 1.0μm) ∉ points(to_polygons(rsref))
    @test Point(-1.0μm, -1.0μm) ∉ points(to_polygons(rsref))
    @test Point(1.0μm, -1.0μm) ∈ points(to_polygons(rsref))
    @test Point(-1.0μm, 1.0μm) ∈ points(to_polygons(rsref))

    r = Rectangle(2μm, 1μm)
    cs_local = CoordinateSystem("test", μm)
    sty = Rounded(0.25μm, p0=points(r))
    place!(cs_local, styled(r, sty), GDSMeta())
    cs = CoordinateSystem("outer", nm)
    addref!(cs, sref(cs_local, rot=π / 2))

    # flattening must transform p0 too
    @test all(cs.refs[1].structure.elements[1].sty.p0 .≈ points(r))
    fc = DeviceLayout.flatten(cs)
    @test all(sort(fc.elements[1].sty.p0) .≈ sort(points(fc.elements[1].ent)))

    # mixing rendering units works, and directly on polygons works
    r = to_polygons(Rectangle(2μm, 1μm))
    cs_local = CoordinateSystem("test", nm)
    sty = Rounded(0.25μm, p0=points(r))
    place!(cs_local, styled(r, sty), GDSMeta())
    cs = CoordinateSystem("outer", nm)
    addref!(cs, sref(cs_local, rot=π / 2))

    # flattening must transform p0 too
    @test all(cs.refs[1].structure.elements[1].sty.p0 .≈ points(r))
    fc = flatten(cs)
    @test all(fc.elements[1].sty.p0 .≈ points(fc.elements[1].ent))

    sty = RelativeRounded(0.25)
    poly = Polygon(
        Point(0.0μm, 0.0μm),
        Point(1.0μm, 0.0μm),
        Point(2.0μm, 2.0μm),
        Point(0.0μm, 4.0μm)
    )

    cs = CoordinateSystem("test", nm)
    @test_nowarn place!(cs, styled(poly, sty), GDSMeta())
    c = Cell("test", nm)
    @test_nowarn render!(c, cs)

    poly = difference2d(Rectangle(2.0μm, 2.0μm), Rectangle(1.0μm, 1.0μm))
    e = styled(poly, sty)
    pp = points(to_polygons(e)[1])
    @test Point(0.0μm, 0.0μm) ∉ pp
    @test Point(2.0μm, 0.0μm) ∉ pp
    @test Point(2.0μm, 1.0μm) ∉ pp
    @test Point(1.0μm, 1.0μm) ∉ pp
    @test Point(1.0μm, 2.0μm) ∉ pp
    @test Point(0.0μm, 2.0μm) ∉ pp

    cs = CoordinateSystem("test", nm)
    @test_nowarn place!(cs, e, GDSMeta())
    c = Cell("test", nm)
    @test_nowarn render!(c, cs)

    poly =
        difference2d(centered(Rectangle(4.0μm, 4.0μm)), centered(Rectangle(2.0μm, 2.0μm)))

    sty = StyleDict()
    sty[1] = RelativeRounded(0.5, p0=[Point(2.0μm, 2.0μm), Point(-2.0μm, -2.0μm)])
    sty[1, 1] = RelativeRounded(0.5, p0=[Point(1.0μm, -1.0μm), Point(-1.0μm, 1.0μm)])
    e = styled(poly, sty)
    # correct end points removed
    pp = points(to_polygons(e)[1])
    @test Point(2.0μm, 2.0μm) ∉ pp
    @test Point(2.0μm, -2.0μm) ∈ pp
    @test Point(-2.0μm, -2.0μm) ∉ pp
    @test Point(-2.0μm, 2.0μm) ∈ pp

    @test Point(1.0μm, 1.0μm) ∈ pp
    @test Point(1.0μm, -1.0μm) ∉ pp
    @test Point(-1.0μm, -1.0μm) ∈ pp
    @test Point(-1.0μm, 1.0μm) ∉ pp

    # rounding start points are all present
    @test Point(2.0μm, 0.0μm) ∈ pp
    @test Point(1.0μm, 0.0μm) ∈ pp
    @test Point(-2.0μm, 0.0μm) ∈ pp
    @test Point(-1.0μm, 0.0μm) ∈ pp

    @test Point(0.0μm, 2.0μm) ∈ pp
    @test Point(0.0μm, 1.0μm) ∈ pp
    @test Point(0.0μm, -2.0μm) ∈ pp
    @test Point(0.0μm, -1.0μm) ∈ pp

    cs = CoordinateSystem("test", nm)
    @test_nowarn place!(cs, e, GDSMeta())
    c = Cell("test", nm)
    @test_nowarn render!(c, cs)

    er = Rotation(90°)(e)
    pp = points(Rotation(-90°)(to_polygons(er)[1]))
    # Should be equivalent to original (although keyhole will be different)
    # correct end points removed
    @test Point(2.0μm, 2.0μm) ∉ pp
    @test Point(2.0μm, -2.0μm) ∈ pp
    @test Point(-2.0μm, -2.0μm) ∉ pp
    @test Point(-2.0μm, 2.0μm) ∈ pp

    @test Point(1.0μm, 1.0μm) ∈ pp
    @test Point(1.0μm, -1.0μm) ∉ pp
    @test Point(-1.0μm, -1.0μm) ∈ pp
    @test Point(-1.0μm, 1.0μm) ∉ pp

    # rounding start points are all present
    @test Point(2.0μm, 0.0μm) ∈ pp
    @test Point(1.0μm, 0.0μm) ∈ pp
    @test Point(-2.0μm, 0.0μm) ∈ pp
    @test Point(-1.0μm, 0.0μm) ∈ pp

    @test Point(0.0μm, 2.0μm) ∈ pp
    @test Point(0.0μm, 1.0μm) ∈ pp
    @test Point(0.0μm, -2.0μm) ∈ pp
    @test Point(0.0μm, -1.0μm) ∈ pp

    # DeviceLayout#24 Rounding occasionally fails when radius equals min_side_len
    r = Rectangle(1.0μm, 1.0μm)
    rr = Polygons._round_poly(r, 500.0nm; corner_indices=[2, 4])
    rrr = Polygons._round_poly(rr, 500.0nm; corner_indices=[1]) # Round point at (0,0)
    @test !iszero(points(rrr)[1]) # first point would be (0,0) if rounding failed

    # DeviceLayout#115 Applying Rounded to ClippedPolygon
    r1 = centered(Rectangle(2.0μm, 2.0μm))
    r2 = centered(Rectangle(4.0μm, 4.0μm))
    p0 = [Point(1.0μm, 1.0μm)] # should be only point on outer poly
    # Infinite tolerance selects the nearest vertex of every contour
    sty = Rounded(1.0μm; p0, selection_tolerance=Inf * μm)

    # Removes top right
    pp = points(to_polygons(styled(r1, sty)))
    @test Point(1.0μm, 1.0μm) ∉ pp
    @test Point(-1.0μm, 1.0μm) ∈ pp
    @test Point(-1.0μm, -1.0μm) ∈ pp
    @test Point(1.0μm, -1.0μm) ∈ pp

    # Removes top right
    pp = points(to_polygons(styled(r2, sty)))
    @test Point(2.0μm, 2.0μm) ∉ pp
    @test Point(-2.0μm, 2.0μm) ∈ pp
    @test Point(-2.0μm, -2.0μm) ∈ pp
    @test Point(2.0μm, -2.0μm) ∈ pp

    cc = difference2d(r2, r1)
    csty = styled(cc, sty)
    pp = points(to_polygons(csty)[1])
    @test length(pp) > 11 # There are some rounded points
    @test Point(1.0μm, 1.0μm) ∉ pp # rounded
    @test Point(-1.0μm, 1.0μm) ∈ pp
    @test Point(-1.0μm, -1.0μm) ∈ pp
    @test Point(1.0μm, -1.0μm) ∈ pp

    @test Point(2.0μm, 2.0μm) ∉ pp # rounded
    @test Point(-2.0μm, 2.0μm) ∈ pp
    @test Point(-2.0μm, -2.0μm) ∈ pp
    @test Point(2.0μm, -2.0μm) ∈ pp

    # Default tolerance selects only vertices near p0
    sty = Rounded(1.0μm; p0)

    # Removes top right
    pp = points(to_polygons(styled(r1, sty)))
    @test Point(1.0μm, 1.0μm) ∉ pp # rounded
    @test Point(-1.0μm, 1.0μm) ∈ pp
    @test Point(-1.0μm, -1.0μm) ∈ pp
    @test Point(1.0μm, -1.0μm) ∈ pp

    # Removes top right
    pp = points(to_polygons(styled(r2, sty)))
    @test Point(2.0μm, 2.0μm) ∈ pp
    @test Point(-2.0μm, 2.0μm) ∈ pp
    @test Point(-2.0μm, -2.0μm) ∈ pp
    @test Point(2.0μm, -2.0μm) ∈ pp

    cc = difference2d(r2, r1)
    csty = styled(cc, sty)
    pp = points(to_polygons(csty)[1])
    @test length(pp) > 11 # There are some rounded points
    @test Point(1.0μm, 1.0μm) ∉ pp # rounded
    @test Point(-1.0μm, 1.0μm) ∈ pp
    @test Point(-1.0μm, -1.0μm) ∈ pp
    @test Point(1.0μm, -1.0μm) ∈ pp

    @test Point(2.0μm, 2.0μm) ∈ pp # not rounded
    @test Point(-2.0μm, 2.0μm) ∈ pp
    @test Point(-2.0μm, -2.0μm) ∈ pp
    @test Point(2.0μm, -2.0μm) ∈ pp

    cs = CoordinateSystem("abc", nm)
    @test_nowarn place!(cs, csty, GDSMeta())
    c = Cell("main", nm)
    @test_nowarn render!(c, cs)

    # Use float input polygon coordinatetype -- don't promote with rounded type
    r_int = Rectangle(2μm2μm, 2μm2μm)
    r_float = Rectangle(2.0μm2μm, 2.0μm2μm)
    rnd = Rounded(0.5μm2nm)
    @test coordinatetype(to_polygons(rnd(r_int))) == typeof(1.02μm2μm)
    @test coordinatetype(to_polygons(rnd(r_float))) == typeof(1.02μm2μm)
end

@testitem "Curvilinear" setup = [CommonTestSetup] begin
    # A basic, noncurved polygon
    pp = [Point(0.0μm, 0.0μm), Point(1.0μm, 0.0μm), Point(0.0μm, 1.0μm)]
    cp = CurvilinearPolygon(pp)
    cs = CoordinateSystem("abc", nm)
    @test_nowarn place!(cs, cp, GDSMeta())
    c = Cell("main", nm)
    @test_nowarn render!(c, cs)
    @test all(points(cp) .== pp)

    # A π/2 rotation to test transformation
    t = RotationPi(0.5)

    # Add a turn instead of the hypotenuse
    cp = CurvilinearPolygon(pp, [Paths.Turn(90°, 1.0μm, α0=90°, p0=pp[2])], [2])
    cs = CoordinateSystem("abc", nm)
    @test_nowarn place!(cs, cp, GDSMeta())
    c = Cell("main", nm)
    @test_nowarn render!(c, cs)
    pgen = points(to_polygons(cp))
    cpt = t(cp)
    ptgen = points(to_polygons(cpt))

    # Reverse parameterized turn
    cp = CurvilinearPolygon(pp, [Paths.Turn(-90°, 1.0μm, α0=0°, p0=pp[3])], [-2])
    cs = CoordinateSystem("abc", nm)
    @test_nowarn place!(cs, cp, GDSMeta())
    c = Cell("main", nm)
    @test_nowarn render!(c, cs)

    # Constructor normalizes negative curve_start_idx to positive via reverse()
    @test cp.curve_start_idx[1] == 2

    # Reverse parameterized and forward parameterized should produce same number of points
    @test length(points(to_polygons(cp))) == length(pgen)
    @test length(points(to_polygons(t(cp)))) == length(ptgen)

    cs = CoordinateSystem("abc", nm)
    @test_nowarn place!(cs, cpt, GDSMeta())
    c = Cell("main", nm)
    @test_nowarn render!(c, cs)

    # Transformed forward and reverse should give identical geometry.
    # (Constructor normalization makes them internally equivalent.)
    cpt_pts = points(to_polygons(cpt))
    tcp_pts = points(to_polygons(t(cp)))
    @test length(cpt_pts) == length(tcp_pts)
    @test all(isapprox.(cpt_pts, tcp_pts; atol=0.01nm))

    # Negative csi must be normalized before duplicate-point cleanup, otherwise
    # -3 ∉ [3] and the curve between duplicate points survives deletion.
    dup_pts =
        [Point(0.0μm, 0.0μm), Point(1.0μm, 0.0μm), Point(0.5μm, 1.0μm), Point(0.5μm, 1.0μm)]
    dup_seg = Paths.Turn(90°, 1.0μm, α0=0°, p0=dup_pts[4])
    dup_cp = CurvilinearPolygon(dup_pts, [dup_seg], [-3])
    @test length(dup_cp.p) == 3
    @test isempty(dup_cp.curves)
    @test isempty(dup_cp.curve_start_idx)

    # Convert a SimpleTrace to a CurvilinearRegion
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.SimpleTrace(10.0μm))
    turn!(pa, π, 50μm, Paths.SimpleTrace(10.0μm))
    cr = pathtopolys.(pa)
    cs = CoordinateSystem("abc", nm)
    place!(cs, cr[1], GDSMeta())
    place!(cs, cr[2], GDSMeta())
    c = Cell("main", nm)
    @test_nowarn render!(c, cs)

    # Tolerance-based discretization: coarser atol should produce fewer points than finer
    cp = CurvilinearPolygon(pp, [Paths.Turn(90°, 1.0μm, α0=90°, p0=pp[2])], [2])
    coarse = to_polygons(cp; atol=2.0nm)
    fine = to_polygons(cp; atol=0.1nm)
    @test length(points(coarse)) < length(points(fine))

    # Rounding through CurvilinearPolygon doesn't over-refine tight corners
    @test length(
        to_polygons(
            Curvilinear.round_to_curvilinearpolygon(Rectangle(1.0μm, 1.0μm), 0.1μm)
        ).p
    ) < 60
end

@testitem "CurvilinearPolygon curve storage (#262)" setup = [CommonTestSetup] begin
    # Curves are stored as a concrete Vector{Paths.Segment{T}}, so a polygon may mix
    # segment types (as curve recovery produces) and field access is type-stable.
    bs = Paths.BSpline(
        [Point(0.0μm, 0.0μm), Point(3.0μm, 2.0μm), Point(6.0μm, 0.0μm)],
        Point(1.0μm, 1.0μm),
        Point(1.0μm, -1.0μm)
    )
    arc = Paths.Turn(120°, 3.0μm; p0=Paths.p1(bs), α0=Paths.α1(bs) + 30°)
    pts = [Point(0.0μm, 0.0μm), Paths.p1(bs), Paths.p1(arc)]
    cp = CurvilinearPolygon(pts, [bs, arc], [1, 2])
    @test cp.curves isa Vector{Paths.Segment{typeof(1.0μm)}}
    @test cp.curves[1] === bs && cp.curves[2] === arc
    @inferred (x -> x.curves)(cp)

    # Homogeneous and untyped input vectors are converted, including to the polygon's
    # coordinate type
    @test CurvilinearPolygon(pts, Paths.Segment[bs], [1]).curves isa
          Vector{Paths.Segment{typeof(1.0μm)}}
    cpnm = CurvilinearPolygon{typeof(1.0nm)}(pts, [bs, arc], [1, 2])
    @test cpnm.curves isa Vector{Paths.Segment{typeof(1.0nm)}}
    @test cpnm.curves[2] isa Paths.Turn{typeof(1.0nm)}
    @test points(to_polygons(cpnm)) ≈ points(to_polygons(cp))
    # Curves whose coordinates can't convert to T are rejected rather than stored
    @test_throws Unitful.DimensionError CurvilinearPolygon{Float64}(
        [Point(0.0, 0.0), Point(1.0, 0.0), Point(1.0, 1.0)],
        [Paths.Turn(90°, 1.0μm)],
        [1]
    )

    # The constructor normalizes copies, leaving the caller's vectors untouched, even
    # when they already have the stored types
    dup_pts = [Point(0.0μm, 0.0μm), Point(0.0μm, 0.0μm), Point(1.0μm, 0.0μm)]
    turn = Paths.Turn(180°, 0.5μm; α0=90°, p0=dup_pts[3])
    curves = Paths.Segment{typeof(1.0μm)}[reverse(turn)]
    csi = [-3]
    dup_cp = CurvilinearPolygon(dup_pts, curves, csi)
    @test dup_cp.curve_start_idx == [2] && length(dup_cp.p) == 2
    @test length(dup_pts) == 3
    @test curves[1] == reverse(turn)
    @test csi == [-3]
    @test dup_cp.p !== dup_pts && dup_cp.curves !== curves
    poly = Polygon(dup_pts)
    @test length(CurvilinearPolygon(poly).p) == 2
    @test length(points(poly)) == 3
end

@testitem "CurvilinearRegion holes (#241)" setup = [CommonTestSetup] begin
    total_area(x) = sum(abs(Polygons.area(p)) for p in to_polygons(x); init=0.0μm^2)

    # A ClippedPolygon with a hole: holes come back clockwise (Clipper-native).
    cp = difference2d(centered(Rectangle(100μm, 100μm)), centered(Rectangle(40μm, 40μm)))
    @test isapprox(total_area(cp), (100^2 - 40^2)μm^2; rtol=1e-9)

    # Composing two Rounded styles routes the clockwise hole through a CurvilinearRegion.
    # Rounding each loop independently preserves winding, so the hole must still subtract.
    single = to_polygons(Rounded(5μm)(cp))
    composed = to_polygons(Rounded(5μm)(Rounded(5μm)(cp)))
    a_single = sum(abs(Polygons.area(p)) for p in single)
    a_composed = sum(abs(Polygons.area(p)) for p in composed)
    @test isapprox(a_composed, a_single; rtol=1e-6) # was ≈100² (hole dropped) before #241

    # Constructor normalizes hole winding to clockwise regardless of input orientation,
    # and to_polygons subtracts it. Exterior square, square hole built counterclockwise.
    ext = CurvilinearPolygon(points(convert(Polygon, centered(Rectangle(100μm, 100μm)))))
    hole_ccw = CurvilinearPolygon(points(convert(Polygon, centered(Rectangle(40μm, 40μm)))))
    @test Polygons.orientation(to_polygons(hole_ccw)) == 1 # counterclockwise as built
    cr = CurvilinearRegion(ext, [hole_ccw])
    @test Polygons.orientation(to_polygons(cr.holes[1])) == -1 # normalized to clockwise
    @test isapprox(total_area(cr), (100^2 - 40^2)μm^2; rtol=1e-9)

    # A curved (counterclockwise) hole: half-disk pair forming a circle of radius 15μm.
    # Its winding is invisible from the two vertices alone — normalization must read it
    # from the curves.
    h1 = Point(15.0μm, 0.0μm)
    h2 = Point(-15.0μm, 0.0μm)
    circ_hole = CurvilinearPolygon(
        [h1, h2],
        [Paths.Turn(π, 15.0μm, p0=h1, α0=π / 2), Paths.Turn(π, 15.0μm, p0=h2, α0=-π / 2)],
        [1, 2]
    )
    @test Polygons.orientation(to_polygons(circ_hole)) == 1 # counterclockwise as built
    cr_curved = CurvilinearRegion(ext, [circ_hole])
    @test Polygons.orientation(to_polygons(cr_curved.holes[1])) == -1 # normalized
    @test isapprox(total_area(cr_curved), (100^2)μm^2 - π * (15μm)^2; rtol=1e-3)

    # The exterior is normalized to counterclockwise likewise, so a region built with a
    # clockwise exterior keeps its area (to_polygons used to return no polygon for it).
    ext_cw = CurvilinearPolygon(reverse(points(ext)))
    @test Polygons.orientation(to_polygons(ext_cw)) == -1 # clockwise as built
    cr_cw = CurvilinearRegion(ext_cw, [hole_ccw])
    @test Polygons.orientation(to_polygons(cr_cw.exterior)) == 1 # normalized
    @test isapprox(total_area(cr_cw), (100^2 - 40^2)μm^2; rtol=1e-9)

    # A curved clockwise exterior: a circle of radius 50μm traversed backwards
    e1 = Point(50.0μm, 0.0μm)
    e2 = Point(-50.0μm, 0.0μm)
    circ_ext = CurvilinearPolygon(
        [e1, e2],
        [Paths.Turn(π, 50.0μm, p0=e1, α0=π / 2), Paths.Turn(π, 50.0μm, p0=e2, α0=-π / 2)],
        [1, 2]
    )
    circ_ext_cw = Curvilinear._reverse(circ_ext)
    @test Polygons.orientation(to_polygons(circ_ext_cw)) == -1 # clockwise as built
    cr_circ = CurvilinearRegion(circ_ext_cw, [hole_ccw])
    @test Polygons.orientation(to_polygons(cr_circ.exterior)) == 1 # normalized
    @test isapprox(total_area(cr_circ), π * (50μm)^2 - (40μm)^2; rtol=1e-3)

    # Curves on normalized holes survive curve recovery (holes discretize as stored).
    rec = union2d_curved(cr_curved)
    @test sum(sum(length(h.curves) for h in r.holes; init=0) for r in rec) == 2
    @test isempty(to_polygons(xor2d(rec, cr_curved)))
end

@testitem "Curvilinear perimeter" setup = [CommonTestSetup] begin
    using DeviceLayout.Curvilinear: to_curvilinear
    # Curves count by arclength, not by the chord between their endpoints
    t = Paths.Turn(180°, 1.0μm, p0=Point(1.0μm, 0.0μm), α0=90°)
    half_disk = CurvilinearPolygon([Point(-1.0μm, 0.0μm), Point(1.0μm, 0.0μm)], [t], [2])
    @test perimeter(half_disk) ≈ (2 + π)μm
    # Offset curves count by their own length, not the length of the original curve
    half_disk_offset = CurvilinearPolygon(
        [Point(-0.5μm, 0.0μm), Point(0.5μm, 0.0μm)],
        [Paths.offset(t, 0.5μm)],
        [2]
    )
    @test perimeter(half_disk_offset) ≈ (1 + π / 2)μm
    @test perimeter(to_curvilinear(RelativeRounded(0.5)(centered(Rectangle(2μm, 2μm))))) ≈
          2π * μm

    # Holes count, as for ClippedPolygon
    hole = CurvilinearPolygon(
        points(convert(Polygon, Rectangle(1.0μm, 0.4μm) + Point(-0.5μm, 0.1μm)))
    )
    @test perimeter(CurvilinearRegion(half_disk, [hole])) ≈ (2 + π + 2.8)μm
    outer = centered(Rectangle(4μm, 4μm))
    inner = centered(Rectangle(2μm, 2μm))
    region = CurvilinearRegion(
        CurvilinearPolygon(points(convert(Polygon, outer))),
        [CurvilinearPolygon(points(convert(Polygon, inner)))]
    )
    @test perimeter(region) ≈ perimeter(difference2d(outer, inner)) ≈ 24μm
end

@testitem "CurvilinearPolygon orientation" setup = [CommonTestSetup] begin
    # Straight edges only: same as the polygon
    sq = CurvilinearPolygon(points(convert(Polygon, centered(Rectangle(100μm, 40μm)))))
    @test Polygons.signed_area(sq) ≈ (100 * 40)μm^2
    @test Polygons.orientation(sq) == 1
    @test Polygons.orientation(Curvilinear._reverse(sq)) == -1

    # Arcs contribute their circular segments exactly, far from the origin too
    circ = CurvilinearPolygon(Circle(Point(1.0e5μm, -3.0e4μm), 20.0μm))
    @test Polygons.signed_area(circ) ≈ π * (20μm)^2 rtol = 1e-12
    @test Polygons.signed_area(Curvilinear._reverse(circ)) ≈ -π * (20μm)^2 rtol = 1e-12
    @test Polygons.orientation(circ) == 1
    @test Polygons.orientation(Curvilinear._reverse(circ)) == -1

    # Two vertices closed by two arcs: no winding at the vertices alone
    r = 5μm * sqrt(2)
    lens = CurvilinearPolygon(
        [Point(0.0μm, 0.0μm), Point(10.0μm, 0.0μm)],
        [
            Paths.Turn(90.0°, r, Point(0.0μm, 0.0μm), -45.0°),
            Paths.Turn(90.0°, r, Point(10.0μm, 0.0μm), 135.0°)
        ],
        [1, 2]
    )
    @test Polygons.signed_area(lens) ≈ r^2 * (π / 2 - 1) # two circular segments
    @test Polygons.orientation(lens) == 1
    @test Polygons.orientation(Curvilinear._reverse(lens)) == -1
    # The same lens mirrored, with negative radii: each arc sweeps opposite its angle
    lens_neg = CurvilinearPolygon(
        [Point(0.0μm, 0.0μm), Point(10.0μm, 0.0μm)],
        [
            Paths.Turn(90.0°, -r, Point(0.0μm, 0.0μm), 45.0°),
            Paths.Turn(90.0°, -r, Point(10.0μm, 0.0μm), -135.0°)
        ],
        [1, 2]
    )
    @test Polygons.signed_area(lens_neg) ≈ -r^2 * (π / 2 - 1)
    @test Polygons.orientation(lens_neg) ==
          Polygons.orientation(to_polygons(lens_neg)) ==
          -1

    # A BSpline closed by its chord is integrated exactly, also after a split (which keeps
    # the parent's knots)
    dense_area(b) = Polygons.signed_area(Polygon(b.r.(range(0, 1, length=100_001))))
    pa = Path(Point(0.0μm, 0.0μm))
    bspline!(pa, [Point(50.0μm, 30.0μm), Point(100.0μm, 0.0μm)], 0°, Paths.Trace(1μm))
    bs = pa[1].seg
    bsl = CurvilinearPolygon([bs.p0, bs.p1], [bs], [1])
    @test Polygons.signed_area(bsl) ≈ dense_area(bs) rtol = 1e-9
    bs1 = last(Paths._split(bs, pathlength(bs) / 3)) # has a knot inside (0, 1)
    bsl1 = CurvilinearPolygon([bs1.p0, bs1.p1], [bs1], [1])
    @test Polygons.signed_area(bsl1) ≈ dense_area(bs1) rtol = 1e-9
    @test Polygons.signed_area(Curvilinear._reverse(bsl)) ≈ -Polygons.signed_area(bsl)
    # The arc bulges above the chord, so traversing it from p0 to p1 is clockwise
    @test Polygons.orientation(bsl) == -1
    @test Polygons.orientation(Curvilinear._reverse(bsl)) == 1

    # A constant offset of an arc is an arc: a disk of radius 8μm made of an offset half-turn
    # and a plain half-turn, with the offset to either side of the turn's center
    # (past the center, the offset arc is traversed on the far side, so the closing arc
    # starts heading the other way)
    function offset_disk(d; α1=270.0°)
        off = Paths.offset(Paths.Turn(180.0°, 10.0μm, Point(10.0μm, 0.0μm), 90.0°), d)
        q0, q1 = off(0.0μm), off(pathlength(off))
        return CurvilinearPolygon(
            [q0, q1],
            [off, Paths.Turn(180.0°, 8.0μm, q1, α1)],
            [1, 2]
        )
    end
    disk = offset_disk(2.0μm)
    @test disk.curves[1] isa Paths.ConstantOffset{<:Any, <:Paths.Turn}
    @test Polygons.signed_area(disk) ≈ π * (8μm)^2 rtol = 1e-12
    @test Polygons.signed_area(Curvilinear._reverse(disk)) ≈ -π * (8μm)^2 rtol = 1e-12
    @test Polygons.signed_area(offset_disk(18.0μm; α1=90.0°)) ≈ π * (8μm)^2 rtol = 1e-12

    # Constant offsets of a spline (path regions) are exact too, also where the offset is wider
    # than the radius of curvature (so the offset curve has cusps) and where the tangent
    # turns by more than 360°. Reference: each offset spline sampled at 20001 points.
    function dense_offset_area(cl)
        pts = Point{eltype(cl.p[1])}[]
        curve_at = Dict(zip(cl.curve_start_idx, cl.curves))
        for (k, p) in enumerate(cl.p)
            push!(pts, p)
            haskey(curve_at, k) || continue
            ts = range(0, 1, length=20_001)[2:(end - 1)]
            append!(pts, DeviceLayout._offset_bspline_point.(Ref(curve_at[k]), ts))
        end
        return Polygons.signed_area(Polygon(pts))
    end
    for (pts, α, sty) in [
        ([Point(40.0μm, 40.0μm), Point(0.0μm, 80.0μm)], 180.0°, Paths.CPW(10μm, 6μm)),
        (
            [
                Point(100.0μm, 50.0μm),
                Point(50.0μm, 100.0μm),
                Point(-20.0μm, 50.0μm),
                Point(40.0μm, -20.0μm)
            ],
            90.0°,
            Paths.CPW(4μm, 3μm)
        )
    ]
        ps = Path(Point(0.0μm, 0.0μm))
        bspline!(ps, pts, α, sty)
        length(pts) > 2 && @test Curvilinear._turning_angle(ps[1].seg) ≈ 5π / 2
        for cl in pathtopolys(ps[1])
            @test all(c -> c isa Paths.ConstantOffset{<:Any, <:Paths.BSpline}, cl.curves)
            @test Polygons.signed_area(cl) ≈ dense_offset_area(cl) rtol = 1e-6
            @test Polygons.orientation(cl) == 1
            @test Polygons.orientation(Curvilinear._reverse(cl)) == -1
        end
    end

    # Other curves fall back to their discretization: the same disk with a general offset
    gdisk = offset_disk(t -> 2.0μm)
    @test gdisk.curves[1] isa Paths.GeneralOffset
    @test Polygons.signed_area(gdisk) ≈ π * (8μm)^2 rtol = 1e-3
    @test Polygons.orientation(Curvilinear._reverse(gdisk)) == -1

    # Unitless coordinates
    ucirc = CurvilinearPolygon(Circle(Point(0.0, 0.0), 2.0))
    @test Polygons.signed_area(ucirc) ≈ 4π
    @test Polygons.orientation(Curvilinear._reverse(ucirc)) == -1

    # Zero-area loops count as counterclockwise and pass through region normalization
    flat = CurvilinearPolygon([Point(0.0μm, 0.0μm), Point(1.0μm, 0.0μm)])
    @test Polygons.orientation(flat) == 1
    @test CurvilinearRegion(sq, [flat]).holes[1].p == flat.p
end

@testitem "Ellipses" setup = [CommonTestSetup] begin
    import LinearAlgebra: norm
    e = Ellipse(2 .* Point(2.0μm, 1.0μm), (2.0μm, 1.0μm), 0°)

    em = magnify(e, 2)
    @test isapprox(ustrip(norm(em.radii .- 2 .* e.radii)), 0.0, atol=1e-14)
    @test isapprox(ustrip(norm(em.angle .- e.angle)), 0.0, atol=1e-14)
    @test isapprox(ustrip(norm(em.center .- 2 .* e.center)), 0.0, atol=1e-14)

    et = translate(e, Point(1.0μm, 2.0μm))
    @test isapprox(ustrip(norm(et.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(ustrip(norm(et.angle .- e.angle)), 0.0, atol=1e-14)
    @test isapprox(
        ustrip(norm(et.center .- (e.center .+ Point(1.0μm, 2.0μm)))),
        0.0,
        atol=1e-14
    )
    et = transform(e, ScaledIsometry(Translation(Point(1.0μm, 2.0μm))))
    @test isapprox(ustrip(norm(et.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(ustrip(norm(et.angle .- e.angle)), 0.0, atol=1e-14)
    @test isapprox(
        ustrip(norm(et.center .- (e.center .+ Point(1.0μm, 2.0μm)))),
        0.0,
        atol=1e-14
    )
    @test et == Translation(Point(1.0μm, 2.0μm))(e)

    er = rotate(e, 45°)
    @test isapprox(ustrip(norm(er.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(ustrip(norm(er.angle .- e.angle)), 45.0, atol=1e-14)
    @test isapprox(ustrip(norm(er.center .- (Rotation(45°)(e.center)))), 0.0, atol=1e-14)
    er = transform(e, ScaledIsometry(Rotation(45°)))
    @test isapprox(ustrip(norm(er.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(ustrip(norm(er.angle .- e.angle)), 45.0, atol=1e-14)
    @test isapprox(ustrip(norm(er.center .- (Rotation(45°)(e.center)))), 0.0, atol=1e-14)
    @test er == Rotation(45°)(e)

    ex = reflect_across_xaxis(e)
    Refl = Reflection(0)
    @test isapprox(ustrip(norm(ex.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(
        ustrip(norm(ex.angle .- rotated_direction(e.angle, Refl))),
        0.0,
        atol=1e-14
    )
    @test isapprox(ustrip(norm(ex.center .- Refl(e.center))), 0.0, atol=1e-14)

    ex = transform(e, ScaledIsometry(Refl))
    @test isapprox(ustrip(norm(ex.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(
        ustrip(norm(ex.angle .- rotated_direction(e.angle, Refl))),
        0.0,
        atol=1e-14
    )
    @test isapprox(ustrip(norm(ex.center .- Refl(e.center))), 0.0, atol=1e-14)
    @test ex == Refl(e)

    er = reflect_across_line(e, Point(1.0μm, 2.0μm))
    Refl = Reflection(Point(1.0μm, 2.0μm))
    @test isapprox(ustrip(norm(er.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(
        ustrip(norm(er.angle .- rotated_direction(e.angle, Refl))),
        0.0,
        atol=1e-14
    )
    @test isapprox(ustrip(norm(er.center .- Refl(e.center))), 0.0, atol=1e-14)

    er = transform(e, ScaledIsometry(Refl))
    @test isapprox(ustrip(norm(er.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(
        ustrip(norm(er.angle .- rotated_direction(e.angle, Refl))),
        0.0,
        atol=1e-14
    )
    @test isapprox(ustrip(norm(er.center .- Refl(e.center))), 0.0, atol=1e-14)
    @test er == Refl(e)

    er = reflect_across_line(e, Point(0.0μm, 0.0μm), Point(1.0μm, 2.0μm))
    @test isapprox(ustrip(norm(er.radii .- e.radii)), 0.0, atol=1e-14)
    @test isapprox(
        ustrip(norm(er.angle .- rotated_direction(e.angle, Refl))),
        0.0,
        atol=1e-14
    )
    @test isapprox(ustrip(norm(er.center .- Refl(e.center))), 0.0, atol=1e-14)

    shear = Transformations.LinearMap(Transformations.@SMatrix [2 0; 0 1])
    @test !Transformations.preserves_angles(shear)
    es = shear(e) # Simple case with aligned axes
    @test es.angle == 0.0°
    @test es.center == shear(e.center)
    @test isapprox(ustrip(norm(es.radii .- [4.0μm, 1.0μm])), 0.0, atol=1e-14)

    cs = CoordinateSystem("test", nm)
    c = Cell("test", nm)
    @test_nowarn place!(cs, e, GDSMeta())
    @test_nowarn render!(c, cs)

    @test_nowarn place!(cs, ex, GDSMeta())
    @test_nowarn render!(c, cs)

    @test_nowarn place!(cs, er, GDSMeta())
    @test_nowarn render!(c, cs)

    # Test tolerance-based discretization (new default)
    e_default = to_polygons(e)  # Should use atol by default
    e_delta_style = to_polygons(e; Δθ=5°)  # Δθ-based approach

    # The new tolerance-based approach should produce more points than 5° steps
    @test length(points(e_default)) > length(points(e_delta_style))

    # Test that atol parameter works
    e_coarse = to_polygons(e; atol=0.1μm)  # Very coarse tolerance
    e_fine = to_polygons(e; atol=1.0nm)    # Very fine tolerance

    # Coarse tolerance should produce fewer points than fine tolerance
    @test length(points(e_coarse)) < length(points(e_fine))

    # If tolerance is too high the discretization will get too scared to update dt from 1%
    # It's OK if an improvement to the discretization algorithm renders this test obsolete
    # But currently that's the correct thing to do
    e_too_coarse = to_polygons(e; atol=1.0μm)
    @test length(points(e_too_coarse)) > length(points(e_coarse))

    # Test backward compatibility - Δθ should still work when explicitly provided
    e_10deg = to_polygons(e; Δθ=10°)
    e_5deg = to_polygons(e; Δθ=5°)

    # 10° steps should produce fewer points than 5° steps
    @test length(points(e_10deg)) < length(points(e_5deg))

    # Test that both atol and Δθ can be provided (Δθ should take precedence for backward compatibility)
    e_mixed = to_polygons(e; atol=1.0nm, Δθ=10°)
    @test length(points(e_mixed)) == length(points(e_10deg))

    # Test with circles (special case of ellipse)
    circ = Circle(Point(0.0μm, 0.0μm), 1.0μm)
    circ_default = to_polygons(circ)
    circ_delta = to_polygons(circ; Δθ=5.12°) # default atol gives ~5.12° spacing on this circle
    circ_delta_coarse = to_polygons(circ; Δθ=10°)

    # Delta method also takes away last point if it's closer than Δθ to the end, so n1=n2+1
    @test length(points(circ_default)) == length(points(circ_delta)) + 1
    @test length(points(circ_default)) > length(points(circ_delta_coarse))
    # Discretization should be very similar to circular_arc
    @test length(points(circ_default)) == length(circular_arc(2pi, 1.0μm, 1.0nm)) - 1 # last pt duplicated

    # Make sure error is as small as tolerance says
    e_fine = to_polygons(e; atol=0.1nm)
    poly = to_polygons(difference2d(e_fine, e_default))[1]
    @test is_sliver(poly; atol=1nm) # on average better than 1nm (area/perimeter)

    # Last two points are not too close together
    poly = points(to_polygons(e, atol=60nm))
    @test norm(poly[1] - poly[end]) > norm(poly[end] - poly[end - 1]) / 2

    # Issue #228
    @test Circle(Point(1µm, 1µm), 1.0µm) isa Ellipse  # was MethodError
    @test Circle(Point(1.0µm, 1µm), 1µm) isa Ellipse
    @test Circle(Point(1µm, 1µm), 1nm) isa Ellipse
    @test Circle(Point(1µm, 1µm), 1.0nm) isa Ellipse
    @test Ellipse(Point(1µm, 1µm); r=1.0µm) isa Ellipse
    @test Ellipse(Point(1µm, 1µm); r=1nm) isa Ellipse
end

@testitem "Circles (#251)" setup = [CommonTestSetup] begin
    import DeviceLayout:
        magnify,
        rotate,
        translate,
        reflect_across_xaxis,
        reflect_across_line,
        lowerleft,
        upperright
    import DeviceLayout.Polygons: iscircle
    c = Circle(Point(1.0μm, 2.0μm), 3.0μm)
    @test iscircle(c)
    @test !iscircle(Ellipse(Point(0.0μm, 0.0μm), (2.0μm, 1.0μm), 0.0°))

    @testset "Angle-preserving transformations preserve iscircle exactly" begin
        for tc in (
            rotate(c, 30°),
            translate(c, Point(1.0μm, 0.0μm)),
            magnify(c, 2),
            reflect_across_xaxis(c),
            reflect_across_line(c, 45°),
            reflect_across_line(c, Point(0.0μm, 0.0μm), Point(1.0μm, 1.0μm)),
            Rotation(45°)(c),
            (Translation(Point(1.0μm, 1.0μm)) ∘ Rotation(90°))(c)
        )
            @test iscircle(tc)
        end
        @test magnify(c, 2).radii == (6.0μm, 6.0μm)
        # Non-angle-preserving transformations produce a genuine ellipse
        shear = Transformations.LinearMap(Transformations.@SMatrix [2 0; 0 1])
        @test !iscircle(shear(c))
    end

    @testset "Fast bounds" begin
        @test lowerleft(c) == Point(-2.0μm, -1.0μm)
        @test upperright(c) == Point(4.0μm, 5.0μm)
        @test bounds(c) == Rectangle(Point(-2.0μm, -1.0μm), Point(4.0μm, 5.0μm))
        # Unequal radii fall back to the discretizing path
        e = Ellipse(Point(0.0μm, 0.0μm), (2.0μm, 1.0μm), 0.0°)
        @test lowerleft(e) == lowerleft(to_polygons(e))
        @test upperright(e) == upperright(to_polygons(e))
    end

    @testset "Discretization within tolerance without excessive sampling" begin
        for (kwargs, tol) in (
            ((;), 1nm), # default atol
            ((; atol=10nm), 10nm),
            ((; rtol=1e-2), 30nm) # rtol * r = 30nm dominates the 1nm default atol
        )
            pts = points(to_polygons(c; kwargs...))
            midpts = (pts .+ circshift(pts, 1)) / 2
            sagittas = abs.(3.0μm .- norm.(midpts .- Point(1.0μm, 2.0μm)))
            @test maximum(sagittas) < tol
            @test all(isapprox.(sagittas, tol, rtol=0.15))
        end
    end
end

@testitem "circular_arc equal angles" setup = [CommonTestSetup] begin
    # When θ1 = θ2, circular_arc should return a single point, not nothing.
    θ = convert(Float64, π)
    arc = circular_arc([θ, θ], 1.0μm, 1.0nm)
    @test !isnothing(arc)
    @test length(arc) == 1
end

@testitem "Sweeping" setup = [CommonTestSetup] begin
    poly = Polygon(Point(0.0, 0.0), Point(1, 0), Point(1, 1), Point(2, 1), Point(0, 3))
    p2 = sweep_poly(poly, Point(0, -1))
    @test length(points(to_polygons(p2)[1])) == 6
end

@testitem "Compound shapes" setup = [CommonTestSetup] begin
    hu = hatching_unit(1, 1) # runs without error
    @test Polygons.orientation(radial_cut(10, pi / 4, 5)) == 1
    @test Polygons.orientation(radial_stub(10, pi / 4, 5, 20)) == 1
    @test Polygons.orientation(simple_ell(1, 5)) == 1

    @testset "Checkerboard" begin
        c = Cell{Float64}("main")
        checkerboard!(c, 20.0, 2, false)
        @test length(c.refs) == 2
        flatten!(c)
        @test points(c.elements[1]) ≈
              [p(0.0, 0.0), p(20.0, 0.0), p(20.0, 20.0), p(0.0, 20.0)]
        @test points(c.elements[2]) ≈
              [p(20.0, 20.0), p(40.0, 20.0), p(40.0, 40.0), p(20.0, 40.0)]

        c = Cell("main", nm)
        checkerboard!(c, 20μm, 2, true)
        @test length(c.refs) == 2
        flatten!(c)
        @test points(c.elements[1]) ≈ [
            p(0.0nm, 20000.0nm),
            p(20000.0nm, 20000.0nm),
            p(20000.0nm, 40000.0nm),
            p(0.0nm, 40000.0nm)
        ]
        @test points(c.elements[2]) ≈ [
            p(20000.0nm, 0.0nm),
            p(40000.0nm, 0.0nm),
            p(40000.0nm, 20000.0nm),
            p(20000.0nm, 20000.0nm)
        ]
    end

    @testset "Grating" begin
        c = Cell("main", nm)
        grating!(c, 100nm, 100nm, 20μm)
        flatten!(c)
        @test length(c.elements) == 100
        @test points(c.elements[1]) ≈ [
            p(0.0nm, 0.0nm),
            p(100.0nm, 0.0nm),
            p(100.0nm, 20000.0nm),
            p(0.0nm, 20000.0nm)
        ]
    end

    @testset "IDC" begin
        c = Cell("main", nm)
        interdigit!(c, 1μm, 10μm, 1μm, 1μm, 2, true)
        flatten!(c)
        @test length(c.elements) == 3
        @test points(c.elements[1]) ≈ [
            p(0.0nm, 0.0nm),
            p(10000.0nm, 0.0nm),
            p(10000.0nm, 1000.0nm),
            p(0.0nm, 1000.0nm)
        ]
        @test points(c.elements[2]) ≈ [
            p(0.0nm, 4000.0nm),
            p(10000.0nm, 4000.0nm),
            p(10000.0nm, 5000.0nm),
            p(0.0nm, 5000.0nm)
        ]
        @test points(c.elements[3]) ≈ [
            p(1000.0nm, 2000.0nm),
            p(11000.0nm, 2000.0nm),
            p(11000.0nm, 3000.0nm),
            p(1000.0nm, 3000.0nm)
        ]
    end

    @testset "PolyText" begin
        using Random, LinearAlgebra
        rng = MersenneTwister(1337)
        # bounding box tests for tall font with random pixel size and spacing (no units)
        c = Cell{Float64}("main")
        (r1, r2) = (rand(rng), rand(rng))
        pixelsize = r1 * convert(Float64, π)
        pixelspacing = max(pixelsize, r2 * convert(Float64, exp(1)))
        sty = DotMatrix(; pixelsize, pixelspacing)

        polytext!(c, "█", sty)
        @test height(bounds(c)) ≈ pixelsize + pixelspacing * 9
        @test width(bounds(c)) ≈ pixelsize + pixelspacing * 4
        @test length(c.elements) == 0
        @test length(c.refs) == 1
        flatten!(c)
        @test length(c.elements) == (pixelsize >= pixelspacing ? 1 : 50)
        @test length(c.refs) == 0

        # bounding box tests for scripted fonts and random pixel size + spacing
        c = Cell("main", nm)
        (r1, r2) = (rand(rng), rand(rng))
        pixelsize = r1 * convert(Float64, π)μm
        pixelspacing = max(pixelsize, r2 * convert(Float64, exp(1))μm)
        sty = DotMatrix(; pixelsize, pixelspacing)

        polytext!(c, "█_█", sty; scripting=true)
        @test height(bounds(c)) ≈ pixelsize + pixelspacing * 9 + 11 * pixelspacing * 0.3
        @test width(bounds(c)) ≈ pixelsize + pixelspacing * 10
        @test length(c.elements) == 0
        @test length(c.refs) == 2
        flatten!(c)
        @test length(c.elements) == (pixelsize >= pixelspacing ? 2 : 100)
        @test length(c.refs) == 0

        c = Cell("main", nm)
        (r1, r2) = (rand(rng), rand(rng))
        pixelsize = r1 * convert(Float64, π)μm
        pixelspacing = max(pixelsize, r2 * convert(Float64, exp(1))μm)
        sty = DotMatrix(; pixelsize, pixelspacing)

        polytext!(c, "█^{██}", sty; scripting=true)
        @test height(bounds(c)) ≈ pixelsize + pixelspacing * 9 + 11 * pixelspacing * 0.3
        @test width(bounds(c)) ≈ pixelsize + pixelspacing * 16
        @test length(c.elements) == 0
        @test length(c.refs) == 3
        flatten!(c)
        @test length(c.elements) == (pixelsize >= pixelspacing ? 3 : 150)
        @test length(c.refs) == 0

        # bounding box tests for short font with random pixel size and spacing
        c = Cell("main", nm)
        (r1, r2) = (rand(rng), rand(rng))
        pixelsize = r1 * convert(Float64, π)μm
        pixelspacing = max(pixelsize, r2 * convert(Float64, exp(1))μm)
        sty = DotMatrix(; pixelsize, pixelspacing)

        polytext!(c, "a", sty)
        @test height(bounds(c)) ≈ pixelsize + pixelspacing * 4
        @test width(bounds(c)) ≈ pixelsize + pixelspacing * 4
        flatten!(c)
        @test length(c.elements) == (pixelsize >= pixelspacing ? 1 : 17)

        # bounding box tests with linelimit with random pixel size and spacing
        c = Cell("main", nm)
        (r1, r2) = (rand(rng), rand(rng))
        pixelsize = r1 * convert(Float64, π)μm
        pixelspacing = max(pixelsize, r2 * convert(Float64, exp(1))μm)
        linelimit = rand(rng, 25:35) # random line limit
        a_string = string('a')^rand(rng, (linelimit + 1):(linelimit * 10)) # random string length
        sty = DotMatrix(; pixelsize, pixelspacing)

        polytext!(c, a_string, sty; linelimit)
        @test height(bounds(c)) ≈
              pixelsize +
              pixelspacing * 4 +
              (ceil(length(a_string) / linelimit) - 1) * pixelspacing * 11
        @test width(bounds(c)) ≈
              pixelsize + linelimit * (pixelspacing * 5) + (linelimit - 2) * pixelspacing
        path = joinpath(tdir, "characters.gds")
        @test characters_demo(path) == 59866 # bytes written
        rm(path; force=true)
        path = joinpath(tdir, "referenced_characters.gds")
        logger = TestLogger()
        result = with_logger(logger) do
            return referenced_characters_demo(path, verbose_override=true)
        end
        @test result == 2428
        @test length(logger.logs) == 4
        @test all(
            log -> log.level == Logging.Warn && occursin("Cannot render", log.message),
            logger.logs
        )
        rm(path; force=true)
        path = joinpath(tdir, "scripted.gds")
        @test scripted_demo(path) == 8626
        rm(path; force=true)

        # testing other polytext, polytext! methods. Just looking for failure
        bigpixel1 = CoordinateSystem(uniquename("pixel"), nm)
        bigpixel2 = CoordinateSystem(uniquename("pixel"), nm)

        render!(bigpixel1, Polygons.Rounded(6µm)(Rectangle(26µm, 26µm)), GDSMeta(1, 2))
        render!(bigpixel2, Polygons.Rounded(6µm)(Rectangle(26µm, 26µm)), GDSMeta(1, 2))

        dict = Dict('█' => bigpixel1, '■' => bigpixel2)
        sty1 = DotMatrix(dict, 26μm, 28μm, 6μm, GDSMeta(1, 2))

        c = Cell(bigpixel1, nm)
        newmap = Dict{Char, typeof(c)}()
        for (k, v) in dict
            newmap[k] = typeof(c)(v)
        end
        sty2 = DotMatrix(newmap, 26μm, 28μm, 6μm, GDSMeta(1, 2))

        @test polytext("a", sty1) isa CoordinateSystem
        @test polytext("a", sty2) isa Cell
        @test polytext!(Cell("test", nm), "a", sty1) isa Cell
        @test polytext!(CoordinateSystem("test", nm), "a", sty1) isa CoordinateSystem
        @test polytext!(CoordinateSystem("test", nm), "a", sty2) isa CoordinateSystem

        # just test that contiguous rounding method works
        cs = CoordinateSystem("abc", nm)
        polytext!(cs, "AaBbCcDdEe", DotMatrix(; pixelsize=20μm, rounding=6μm))

        # test that other fonts works
        cs = polytext("AaBbCcDdEe", PolyTextSansMono(20.0μm, GDSMeta(0)))
        flatten(Cell(cs, nm))

        # test that no errors thrown with integer arg
        polytext("AaBbCcDdEe", PolyTextSansMono(20μm, GDSMeta(0)))

        # issue #321: glyph cell names must be unique case-insensitively (GDS readers compare
        # cell names case-insensitively) and must use only GDSII name characters
        let c = Cell("polytext321", nm)
            polytext!(c, "AaBbCcDdEe/\\\"'{}αΩ", PolyTextSansMono(20μm, GDSMeta(0)))
            glyphs = name.(structure.(c.refs))
            @test allunique(lowercase.(glyphs))
            @test all(occursin(r"^[A-Za-z0-9_?$]+$", g) && length(g) <= 32 for g in glyphs)
            @test_logs min_level = Logging.Warn save(
                joinpath(mktempdir(), "polytext321.gds"),
                c
            )
        end

        # issue #42, make sure it works with both Cell and CoordinateSystem
        let fmark = Cell("fmark_1", nm)
            polytext!(
                fmark,
                "F",
                DotMatrix(rounding=0.002mm, pixelsize=40μm, meta=GDSMeta(0, 0))
            )
        end
        let fmark = CoordinateSystem("fmark_1", nm)
            polytext!(
                fmark,
                "F",
                DotMatrix(rounding=0.002mm, pixelsize=40μm, meta=GDSMeta(0, 0))
            )
        end
    end
end

@testitem "Dimensionless rounding is absolute-by-default (#247)" setup = [CommonTestSetup] begin
    # Behavior shipped with the render unification: Rounded(::Real) on dimensionless
    # geometry uses the radius as an absolute length. This pins it so a silent return
    # to the length-relative interpretation fails.
    cp = CurvilinearPolygon(Point.([0.0, 10.0, 10.0, 0.0], [0.0, 0.0, 10.0, 10.0]))
    r_default = Curvilinear.round_to_curvilinearpolygon(cp, 0.05)
    r_abs = Curvilinear.round_to_curvilinearpolygon(cp, 0.05; relative=false)
    r_rel = Curvilinear.round_to_curvilinearpolygon(cp, 0.05; relative=true)

    @test points(r_default) == points(r_abs)
    # Absolute: every fillet arc has radius 0.05. The relative interpretation would
    # give 0.05 * min(side) = 0.5.
    @test all(c -> isapprox(c.r, 0.05), r_default.curves)
    @test all(c -> isapprox(c.r, 0.5), r_rel.curves)
    @test points(r_default) != points(r_rel)
end

@testitem "Constant-curvature discretization endpoints (#250)" setup = [CommonTestSetup] begin
    import DeviceLayout: discretize_curve

    # Offset turns with |offset| > r resolve to a flipped (negative-radius) arc;
    # endpoints must come from the original offset segment, not the resolved turn's
    # call operator (regression: the end point was off by exactly 2|r′|).
    t_ccw = Paths.Turn(90.0°, 5.0μm; p0=Point(0.0μm, 0.0μm), α0=0.0°)
    t_cw = Paths.Turn(-90.0°, 5.0μm; p0=Point(0.0μm, 0.0μm), α0=0.0°)
    t_big = Paths.Turn(90.0°, 10.0μm; p0=Point(0.0μm, 0.0μm), α0=0.0°)

    @testset "Endpoint exactness for |offset| > r (all quadrants)" begin
        for seg in (
            Paths.ConstantOffset(t_ccw, 8.0μm),   # resolved r′ = −3 μm (inner, flipped)
            Paths.ConstantOffset(t_cw, -8.0μm),   # mirror
            Paths.ConstantOffset(t_ccw, -8.0μm),  # outer side, r′ = +13 μm
            Paths.ConstantOffset(t_cw, 8.0μm),
            Paths.ConstantOffset(t_big, 15.0μm)
        )
            ps = discretize_curve(seg, 1.0nm)
            @test ps[1] == Paths.p0(seg)
            @test ps[end] == Paths.p1(seg)
        end
        ps = discretize_curve(Paths.ConstantOffset(t_ccw, 8.0μm), 1.0nm)
        @test isapprox(ps[end], Point(-3.0μm, 5.0μm); atol=1.0nm)
    end

    @testset "Degenerate turns produce two finite points" begin
        for seg in (
            Paths.Turn(0.0°, 5.0μm; p0=Point(0.0μm, 0.0μm), α0=0.0°),
            Paths.Turn(90.0°, 0.0μm; p0=Point(0.0μm, 0.0μm), α0=0.0°),
            Paths.ConstantOffset(t_ccw, 5.0μm),   # offset == r → zero effective radius
            Paths.ConstantOffset(t_cw, -5.0μm)
        )
            ps = discretize_curve(seg, 1.0nm)
            @test length(ps) == 2
            @test all(p -> isfinite(getx(p)) && isfinite(gety(p)), ps)
        end
    end

    @testset "Degree-Quantity θ matches Float64 radians in circular_arc" begin
        deg = circular_arc(90.0°, 5.0μm, 1.0nm)
        rad = circular_arc(convert(Float64, 90.0°), 5.0μm, 1.0nm)
        @test deg == rad
    end

    @testset "Negative radius semantics" begin
        # Offset with negative radius is flipped; turn with negative radius is just turn in other direction
        # Make sure resolution accounts for the difference
        # In practice shouldn't come up since `pathtopolys` clips off negative-radius part;
        # user has to explicity create and style OffsetSegment (DL internals)
        t = Paths.Turn(90.0°, 5.0μm)
        off = Paths.ConstantOffset(t, 8.0μm)
        # Runs without error, endpoints consistent, rtol triggers correctly
        poly = to_polygons(pathtopolys(Paths.Node(off, Paths.Trace(0.1μm))))
        poly_rtol = to_polygons(pathtopolys(Paths.Node(off, Paths.Trace(0.1μm))), rtol=0.1)
        @test length(points(poly)) > length(points(poly_rtol))
    end

    @testset "Negative-radius Turn matches Turn(t)" begin
        # Turn(α, -r) is the same curve as Turn(-α, r); the fast path must not
        # mirror the arc (regression: interior samples up to ~2|r| off-curve).
        for (α, r) in ((90.0°, -5.0μm), (-90.0°, -5.0μm), (270.0°, -5.0μm))
            t = Paths.Turn(α, r; p0=Point(0.0μm, 0.0μm), α0=10.0°)
            ps = discretize_curve(t, 1.0nm)
            L = pathlength(t)
            truth = t.(range(zero(L), L, length=length(ps)))
            @test maximum(norm.(ps .- truth)) < 1.0nm
            @test ps[1] == Paths.p0(t)
            @test ps[end] == Paths.p1(t)
            @test ps == discretize_curve(Paths.Turn(-α, -r; p0=t.p0, α0=t.α0), 1.0nm)
        end
    end
end
