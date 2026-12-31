@testitem "ConformalRender smoke" setup = [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout:
        Point,
        Rectangle,
        centered,
        Polygon,
        points,
        coordinatetype,
        onenanometer,
        ClippedPolygon,
        difference2d,
        Paths,
        Path,
        LineSegment,
        straight!,
        turn!,
        bspline!
    using DeviceLayout.Polygons: Rounded
    using DeviceLayout.Curvilinear: CurvilinearPolygon, CurvilinearRegion
    using DeviceLayout.SolidModels:
        SolidModel,
        ConformalRenderContext,
        add_conformal_loop!,
        render_conformal!,
        kernel,
        gmsh,
        hasgroup
    import DeviceLayout
    import DeviceLayout.SolidModels

    @testset "ConformalRenderContext construction" begin
        ctx = ConformalRenderContext()
        @test ctx.vertex_merge_atol == 2e-3
        @test ctx.center_merge_atol == SolidModels.POINT_MERGE_ATOL
        @test isempty(ctx.curve_cache)
        @test isempty(ctx.endpoint_curve_index)
        @test ctx.stats[:hits] == 0
        @test ctx.stats[:misses] == 0

        # Custom tolerances
        ctx2 = ConformalRenderContext(; vertex_merge_atol=5e-3)
        @test ctx2.vertex_merge_atol == 5e-3
    end

    @testset "add_conformal_loop! dedupes shared edges" begin
        # Two rectangles sharing an edge — the shared edge should resolve to
        # the same OCC tag in both loops, proving the cache works.
        sm = SolidModel("conformal_share_edge"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        # Left rect: (0,0) → (10,0) → (10,10) → (0,10)
        left = CurvilinearPolygon(
            Point{typeof(1.0μm)}[
                Point(0.0μm, 0.0μm),
                Point(10.0μm, 0.0μm),
                Point(10.0μm, 10.0μm),
                Point(0.0μm, 10.0μm)
            ]
        )
        # Right rect: (10,0) → (20,0) → (20,10) → (10,10) — shared edge is x=10 side
        right = CurvilinearPolygon(
            Point{typeof(1.0μm)}[
                Point(10.0μm, 0.0μm),
                Point(20.0μm, 0.0μm),
                Point(20.0μm, 10.0μm),
                Point(10.0μm, 10.0μm)
            ]
        )

        loop1 = add_conformal_loop!(ctx, left, k, 0.0μm; points_cache)
        loop2 = add_conformal_loop!(ctx, right, k, 0.0μm; points_cache)

        # After the second loop, we should see at least one cache hit — the
        # shared edge (10,0)→(10,10) should reuse the tag from the first loop.
        @test ctx.stats[:hits] >= 1
        @test loop1 != loop2  # they are different loops

        gmsh.finalize()
    end

    @testset "render_conformal! renders same geometry as render!" begin
        # Simple CS with two adjacent rectangles; verify both render! and
        # render_conformal! produce a valid SolidModel with the same number
        # of surface entities.
        cs = CoordinateSystem("adjacent", nm)
        place!(cs, Rectangle(Point(0.0μm, 0.0μm), Point(10.0μm, 10.0μm)), :l1)
        place!(cs, Rectangle(Point(10.0μm, 0.0μm), Point(20.0μm, 10.0μm)), :l1)

        sm_stock = SolidModel("stock"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render!(sm_stock, cs)
        n_surf_stock = length(gmsh.model.occ.getEntities(2))

        sm_conformal = SolidModel("conformal"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm_conformal, cs)
        n_surf_conformal = length(gmsh.model.occ.getEntities(2))

        # Both should produce two surfaces
        @test n_surf_stock >= 2
        @test n_surf_conformal >= 2
        # Both models have the expected physical group
        @test hasgroup(sm_stock, "l1", 2)
        @test hasgroup(sm_conformal, "l1", 2)

        gmsh.finalize()
    end

    @testset "render_conformal! fragment_backstop kwarg" begin
        cs = CoordinateSystem("bs", nm)
        place!(cs, Rectangle(Point(0.0μm, 0.0μm), Point(10.0μm, 10.0μm)), :l1)
        place!(cs, Rectangle(Point(10.0μm, 0.0μm), Point(20.0μm, 10.0μm)), :l1)

        # Default: no backstop
        sm1 = SolidModel("bs_default"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm1, cs)
        @test hasgroup(sm1, "l1", 2)

        # With backstop: same result (backstop runs as no-op when the cache
        # already produced conformal geometry).
        sm2 = SolidModel("bs_on"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm2, cs; fragment_backstop=true)
        @test hasgroup(sm2, "l1", 2)

        gmsh.finalize()
    end

    @testset "render_conformal! rejects GmshNative kernel" begin
        sm_native = SolidModel("native", SolidModels.GmshNative(); overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        cs = CoordinateSystem("dummy", nm)
        place!(cs, Rectangle(Point(0.0μm, 0.0μm), Point(1.0μm, 1.0μm)), :l1)
        @test_throws ErrorException render_conformal!(sm_native, cs)
        gmsh.finalize()
    end

    @testset "add_conformal_loop! with Paths.Turn (short arc)" begin
        # Direct exercise of _add_conformal_curve!(Paths.Turn) — a 90° arc.
        sm = SolidModel("turn_short"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        R = 100.0μm
        pp = [Point(0.0μm, 0.0μm), Point(R, 0.0μm), Point(0.0μm, R)]
        turn = Paths.Turn(90°, R, α0=90°, p0=pp[2])
        cp = CurvilinearPolygon(pp, [turn], [2])
        loop = add_conformal_loop!(ctx, cp, k, 0.0μm; points_cache)
        @test loop isa Integer
        gmsh.finalize()
    end

    @testset "add_conformal_loop! with Paths.Turn (large arc)" begin
        # Turn with |α| >= 180° triggers the multi-segment arc path.
        sm = SolidModel("turn_large"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        R = 50.0μm
        pp = [Point(0.0μm, 0.0μm), Point(R, 0.0μm), Point(-R, 0.0μm)]
        turn = Paths.Turn(180°, R, α0=90°, p0=pp[2])
        cp = CurvilinearPolygon(pp, [turn], [2])
        loop = add_conformal_loop!(ctx, cp, k, 0.0μm; points_cache)
        @test loop isa Integer
        gmsh.finalize()
    end

    @testset "add_conformal_loop! with Paths.BSpline" begin
        # Exercise _add_conformal_curve!(Paths.BSpline).
        sm = SolidModel("bspline"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        pp = [
            Point(0.0μm, 0.0μm),
            Point(100.0μm, 0.0μm),
            Point(100.0μm, 100.0μm),
            Point(0.0μm, 100.0μm)
        ]
        spline_pts = [pp[2], Point(150.0μm, 50.0μm), pp[3]]
        t0 = Point(1.0μm, 0.0μm)
        t1 = Point(-1.0μm, 0.0μm)
        seg = Paths.BSpline(spline_pts, t0, t1)
        cp = CurvilinearPolygon(pp, [seg], [2])
        loop = add_conformal_loop!(ctx, cp, k, 0.0μm; points_cache)
        @test loop isa Integer
        # Only the vertices: no interior point or pole of the spline is left in the model
        @test length(gmsh.model.occ.getEntities(0)) == 4
        gmsh.finalize()
    end

    @testset "render_conformal! with CurvilinearRegion (rounded rect)" begin
        # A Rounded(Rectangle) renders to a CurvilinearRegion — this exercises
        # _add_conformal!(CurvilinearRegion) and CurvilinearRegion's
        # exterior+holes assembly path.
        cs = CoordinateSystem("rounded", nm)
        rect = Rectangle(Point(0.0μm, 0.0μm), Point(50.0μm, 30.0μm))
        place!(cs, Rounded(5.0μm)(rect), :l1)

        sm = SolidModel("cvr"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        @test hasgroup(sm, "l1", 2)
        @test length(SolidModels.mesh_control_points()[(5.0, -1.0)]) == 4
        # A rounded rectangle should produce a single surface with curved edges.
        @test length(gmsh.model.occ.getEntities(2)) >= 1

        sm_off = SolidModel("cvr_off"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm_off, cs; curvature_sizing=false)
        @test isempty(SolidModels.mesh_control_points())
        gmsh.finalize()
    end

    @testset "render_conformal! with ClippedPolygon (holes)" begin
        # Exercise CurvilinearRegion's `holes` path via a ClippedPolygon.
        cs = CoordinateSystem("holed", nm)
        outer = Rectangle(Point(0.0μm, 0.0μm), Point(100.0μm, 100.0μm))
        inner = Rectangle(Point(30.0μm, 30.0μm), Point(70.0μm, 70.0μm))
        clipped = difference2d(outer, inner)
        place!(cs, clipped, :l1)

        sm = SolidModel("holed"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        @test hasgroup(sm, "l1", 2)
        tag = only(SolidModels.entitytags(sm["l1", 2]))
        @test gmsh.model.occ.getMass(2, tag) ≈ 100^2 - 40^2
        @test gmsh.model.isInside(2, tag, [50.0, 50.0, 0.0]) == 0
        gmsh.finalize()
    end

    @testset "render_conformal! subtracts curved and straight holes" begin
        # `add_plane_surface` subtracts a hole only if its loop winds like the exterior,
        # while a `CurvilinearRegion` stores its holes clockwise
        region = only(
            DeviceLayout.difference2d_curved(
                centered(Rectangle(200μm, 200μm)),
                [
                    centered(Rectangle(50μm, 50μm)) + Point(40μm, 0μm),
                    DeviceLayout.Polygons.Circle(Point(-40.0μm, 0.0μm), 20μm)
                ]
            )
        )
        expected = 200^2 - 50^2 - π * 20^2
        cs = CoordinateSystem("curved_holes", nm)
        place!(cs, region, :l1)
        sm = SolidModel("curved_holes"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        tag = only(SolidModels.entitytags(sm["l1", 2]))
        @test gmsh.model.occ.getMass(2, tag) ≈ expected rtol = 1e-6
        @test gmsh.model.isInside(2, tag, [40.0, 0.0, 0.0]) == 0
        @test gmsh.model.isInside(2, tag, [-40.0, 0.0, 0.0]) == 0
        @test gmsh.model.isInside(2, tag, [0.0, 80.0, 0.0]) == 1
        # Extruding it gives the volume of the face without its holes
        out = SolidModels.extrude_z!(sm, "l1", 10μm)
        SolidModels._synchronize!(sm)
        volume = sum(gmsh.model.occ.getMass(d, t) for (d, t) in out if d == 3)
        @test volume ≈ 10 * expected rtol = 1e-6
        gmsh.finalize()

        # The same face built by hand, as in the `add_conformal_loop!` docstring
        sm = SolidModel("curved_holes_by_hand"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k, ctx, points_cache =
            kernel(sm), ConformalRenderContext(), SolidModels.PointsCache()
        outer = add_conformal_loop!(ctx, region.exterior, k, 0.0μm; points_cache)
        holes = [
            add_conformal_loop!(ctx, h, k, 0.0μm; points_cache, reverse=true) for
            h in region.holes
        ]
        tag = k.add_plane_surface([outer; holes...])
        k.synchronize()
        @test gmsh.model.occ.getMass(2, tag) ≈ expected rtol = 1e-6
        gmsh.finalize()

        # A region built with a clockwise exterior is normalized and renders the same face
        cw_exterior = DeviceLayout.Curvilinear._reverse(region.exterior)
        cs = CoordinateSystem("curved_holes_cw", nm)
        place!(cs, CurvilinearRegion(cw_exterior, region.holes), :l1)
        sm = SolidModel("curved_holes_cw"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        tag = only(SolidModels.entitytags(sm["l1", 2]))
        @test gmsh.model.occ.getMass(2, tag) ≈ expected rtol = 1e-6
        gmsh.finalize()
    end

    @testset "render_conformal! preserves shared vertex identity" begin
        # Two adjacent rectangles → the shared edge should resolve to a single
        # OCC edge tag. If dedup works, the total edge count is < 8 (would be
        # 8 if the shared edge duplicated).
        cs = CoordinateSystem("shared", nm)
        place!(cs, Rectangle(Point(0.0μm, 0.0μm), Point(10.0μm, 10.0μm)), :l1)
        place!(cs, Rectangle(Point(10.0μm, 0.0μm), Point(20.0μm, 10.0μm)), :l1)

        ctx = ConformalRenderContext()
        sm = SolidModel("shared"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs; context=ctx)
        # Each rect contributes 4 edges; a duplicated shared edge would give 8.
        # With dedup, the shared edge is 1, so total = 7.
        @test length(gmsh.model.occ.getEntities(1)) == 7
        # The cache should have registered at least one hit for the shared edge.
        @test ctx.stats[:hits] >= 1
        gmsh.finalize()
    end

    @testset "render_conformal! zmap positions surfaces at nonzero z" begin
        # Exercise the zmap kwarg on render_conformal!.
        cs = CoordinateSystem("zmap", nm)
        place!(cs, Rectangle(Point(0.0μm, 0.0μm), Point(10.0μm, 10.0μm)), :l1)

        sm = SolidModel("zmap"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        z_target = 5.0μm
        render_conformal!(sm, cs; zmap=(_) -> z_target)
        @test hasgroup(sm, "l1", 2)
        # Bounding-box z should reflect the zmap.
        _, _, zmin, _, _, zmax =
            gmsh.model.occ.getBoundingBox(2, gmsh.model.occ.getEntities(2)[1][2])
        @test isapprox(zmin, ustrip(SolidModels.STP_UNIT, z_target); atol=1e-6)
        @test isapprox(zmax, ustrip(SolidModels.STP_UNIT, z_target); atol=1e-6)
        gmsh.finalize()
    end

    @testset "prefer-curve invariant: arc then line on shared endpoints" begin
        # After an arc on endpoints (a, b), a line request on the same endpoints
        # must reuse the arc tag (up to sign), not create a duplicate straight
        # edge — otherwise a shared boundary between an arc-side and a
        # line-side face is non-conformal.
        sm = SolidModel("prefer_curve_arc_line"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        R = 100.0μm
        pp = [Point(0.0μm, 0.0μm), Point(R, 0.0μm), Point(0.0μm, R)]
        turn = Paths.Turn(90°, R, α0=90°, p0=pp[2])
        cp_arc = CurvilinearPolygon(pp, [turn], [2])
        add_conformal_loop!(ctx, cp_arc, k, 0.0μm; points_cache)

        # Straight-edge polygon that shares the (pp[2], pp[3]) endpoints. It
        # would ordinarily be a chord, but the cache should return the arc tag.
        hits_before = ctx.stats[:hits]
        line_cp = CurvilinearPolygon(pp)  # no curve — pure line loop
        add_conformal_loop!(ctx, line_cp, k, 0.0μm; points_cache)
        @test ctx.stats[:hits] > hits_before  # arc was reused for a line request
        gmsh.finalize()
    end

    @testset "prefer-curve invariant: spline then line on shared endpoints" begin
        sm = SolidModel("prefer_curve_spline_line"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        pp = [
            Point(0.0μm, 0.0μm),
            Point(100.0μm, 0.0μm),
            Point(100.0μm, 100.0μm),
            Point(0.0μm, 100.0μm)
        ]
        spline_pts = [pp[2], Point(150.0μm, 50.0μm), pp[3]]
        seg = Paths.BSpline(spline_pts, Point(1.0μm, 0.0μm), Point(-1.0μm, 0.0μm))
        cp_spline = CurvilinearPolygon(pp, [seg], [2])
        add_conformal_loop!(ctx, cp_spline, k, 0.0μm; points_cache)

        hits_before = ctx.stats[:hits]
        line_cp = CurvilinearPolygon(pp)  # straight (pp[2], pp[3])
        add_conformal_loop!(ctx, line_cp, k, 0.0μm; points_cache)
        # If the spline registered itself in endpoint_curve_index, the later
        # line request hits — otherwise a duplicate straight edge is created
        # and the shared boundary is non-conformal.
        @test ctx.stats[:hits] > hits_before
        gmsh.finalize()
    end

    @testset "_add_conformal!(::LineSegment) 1D dispatch" begin
        # A LineSegment placed on a coordinate system exercises the 1D-entity
        # branch of _add_conformal!. It should register a curve and a physical
        # group at dim=1.
        cs = CoordinateSystem("linesegs", μm)
        place!(cs, LineSegment(Point(0.0μm, 0.0μm), Point(10.0μm, 0.0μm)), :l1)
        place!(cs, LineSegment(Point(10.0μm, 0.0μm), Point(10.0μm, 5.0μm)), :l1)

        sm = SolidModel("linesegs"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        # `l1` should end up as a group at dim=1 (segments do not get closed
        # into a 2D face) with at least two 1D entities in the model.
        @test hasgroup(sm, "l1", 1)
        @test length(gmsh.model.occ.getEntities(1)) >= 2
        gmsh.finalize()
    end

    @testset "arc curve_cache exact-key hit (existing !== nothing branch)" begin
        # Same Turn requested twice → second call hits the exact-key branch
        # and returns the same tag (up to sign).
        sm = SolidModel("arc_dup"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        R = 100.0μm
        pp = [Point(0.0μm, 0.0μm), Point(R, 0.0μm), Point(0.0μm, R)]
        turn = Paths.Turn(90°, R, α0=90°, p0=pp[2])
        cp1 = CurvilinearPolygon(pp, [turn], [2])
        cp2 = CurvilinearPolygon(pp, [turn], [2])  # same Turn object

        misses_before = ctx.stats[:misses]
        arcs_before = ctx.stats[:arcs]
        add_conformal_loop!(ctx, cp1, k, 0.0μm; points_cache)
        arcs_after_first = ctx.stats[:arcs]
        add_conformal_loop!(ctx, cp2, k, 0.0μm; points_cache)
        # Second render created zero new arcs (all hits from the cache).
        @test ctx.stats[:arcs] == arcs_after_first
        # And at least one exact-key hit was recorded.
        @test ctx.stats[:hits] >= 1
        gmsh.finalize()
    end

    @testset "spline curve_cache exact-key hit" begin
        sm = SolidModel("spline_dup"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        pp = [
            Point(0.0μm, 0.0μm),
            Point(100.0μm, 0.0μm),
            Point(100.0μm, 100.0μm),
            Point(0.0μm, 100.0μm)
        ]
        seg = Paths.BSpline(
            [pp[2], Point(150.0μm, 50.0μm), pp[3]],
            Point(1.0μm, 0.0μm),
            Point(-1.0μm, 0.0μm)
        )
        cp1 = CurvilinearPolygon(pp, [seg], [2])
        cp2 = CurvilinearPolygon(pp, [seg], [2])

        add_conformal_loop!(ctx, cp1, k, 0.0μm; points_cache)
        splines_after_first = ctx.stats[:splines]
        add_conformal_loop!(ctx, cp2, k, 0.0μm; points_cache)
        @test ctx.stats[:splines] == splines_after_first
        @test ctx.stats[:hits] >= 1
        gmsh.finalize()
    end

    @testset "midpoint check rejects 2-edge lens fusion" begin
        # Precondition 2 case: two arcs on the same endpoints but different
        # midpoints (bulge up vs. bulge down). Endpoint-only fusion would
        # collapse both into one OCC edge. The midpoint check must keep them
        # as two distinct entities.
        #
        # We drive the primitives directly rather than through
        # add_conformal_loop! so we can construct the exact "two arcs on the
        # same endpoints, different centers" case without a Path adapter.
        sm = SolidModel("lens_primitive"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        SolidModels = DeviceLayout.SolidModels
        points_cache = SolidModels.PointsCache()

        # Endpoints on the x axis; centers above and below.
        p1 = SolidModels.ConformalRender._cached_point_relaxed!(
            k,
            ctx,
            -50.0,
            0.0,
            0.0,
            points_cache
        )
        p2 = SolidModels.ConformalRender._cached_point_relaxed!(
            k,
            ctx,
            50.0,
            0.0,
            0.0,
            points_cache
        )
        # Center above chord: bulges downward → midpoint below chord.
        c_above = SolidModels.ConformalRender._cached_point_strict!(
            k,
            ctx,
            0.0,
            80.0,
            0.0,
            points_cache
        )
        # Center below chord: bulges upward → midpoint above chord.
        c_below = SolidModels.ConformalRender._cached_point_strict!(
            k,
            ctx,
            0.0,
            -80.0,
            0.0,
            points_cache
        )

        rej_before = ctx.stats[:midpoint_rejections]
        arcs_before = ctx.stats[:arcs]
        tag_a = SolidModels.ConformalRender._cached_add_arc!(k, ctx, p1, c_above, p2)
        tag_b = SolidModels.ConformalRender._cached_add_arc!(k, ctx, p1, c_below, p2)

        @test ctx.stats[:arcs] == arcs_before + 2  # both arcs created fresh
        @test ctx.stats[:midpoint_rejections] > rej_before
        @test abs(tag_a) != abs(tag_b)  # distinct OCC entities
        gmsh.finalize()
    end

    @testset "unsupported segment type throws ArgumentError" begin
        # A Paths.Straight reaching the curve dispatcher should error rather
        # than silently BSpline-approximating (which would leave the edge out
        # of the cache and break conformality with the caching side).
        sm = SolidModel("bad_seg"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        k = kernel(sm)
        ctx = ConformalRenderContext()
        import SpatialIndexing
        points_cache = SolidModels.PointsCache()

        a = Point(0.0μm, 0.0μm)
        b = Point(10.0μm, 0.0μm)
        # Hand-construct a CurvilinearPolygon carrying a Paths.Straight,
        # which would normally not appear here — just to hit the fallback.
        straight = Paths.Straight(10.0μm, a, 0.0°)
        cp = CurvilinearPolygon([a, b], [straight], [1])
        @test_throws ArgumentError add_conformal_loop!(ctx, cp, k, 0.0μm; points_cache)
        gmsh.finalize()
    end

    @testset "render_conformal! with Path(Trace) — straight + turn" begin
        # Trace path with a straight and a 90° turn — the production shape,
        # not a hand-built CurvilinearPolygon.
        cs = CoordinateSystem("trace_path", nm)
        pa = Path(Point(0.0μm, 0.0μm), α0=0°)
        straight!(pa, 50μm, Paths.Trace(2.0μm))
        turn!(pa, 90°, 20μm)
        straight!(pa, 50μm)
        place!(cs, pa, :l1)

        sm = SolidModel("trace_path"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        @test hasgroup(sm, "l1", 2)
        gmsh.finalize()
    end

    @testset "render_conformal! with Path(TaperTrace)" begin
        # TaperTrace path — the width changes along the segment, which is the
        # kind of style OffsetSegment gets pulled in for.
        cs = CoordinateSystem("taper_path", nm)
        pa = Path(Point(0.0μm, 0.0μm), α0=0°)
        straight!(pa, 40μm, Paths.TaperTrace(1.0μm, 3.0μm))
        turn!(pa, 45°, 30μm)
        place!(cs, pa, :l1)

        sm = SolidModel("taper_path"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        @test hasgroup(sm, "l1", 2)
        gmsh.finalize()
    end

    @testset "render_conformal! with Path(SimpleCPW) — bspline routing" begin
        # SimpleCPW with a bspline segment — exercises both the CPW inner+outer
        # boundary rendering and the BSpline dispatch.
        cs = CoordinateSystem("cpw_bspline", nm)
        pa = Path(Point(0.0μm, 0.0μm), α0=0°)
        straight!(pa, 20μm, Paths.SimpleCPW(2.0μm, 1.0μm))
        bspline!(pa, [Point(60.0μm, 40.0μm)], 90°)
        straight!(pa, 20μm)
        place!(cs, pa, :l1)

        sm = SolidModel("cpw_bspline"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        @test hasgroup(sm, "l1", 2)
        gmsh.finalize()
    end

    @testset "render_conformal! with a non-circular Ellipse (native OCC primitive)" begin
        # `to_primitives(sm, ::Ellipse)` keeps ellipses as native OCC ellipses
        # rather than discretizing to polygons. A non-circular ellipse is not
        # exactly representable as arcs (`CurvilinearPolygon(::Ellipse)` throws),
        # so `_add_conformal!(::Ellipse)` falls through to the native
        # `add_ellipse` path and emits a single smooth boundary curve.
        cs = CoordinateSystem("ellipse", nm)
        place!(cs, DeviceLayout.Ellipse(Point(0.0μm, 0.0μm), (5.0μm, 3.0μm), 0.0°), :l1)

        sm = SolidModel("ellipse"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs)
        @test hasgroup(sm, "l1", 2)
        @test length(gmsh.model.occ.getEntities(2)) == 1
        # OCC keeps the boundary as a single smooth ellipse curve (not a chord
        # chain), so the surface has exactly one bounding curve.
        surf_curves = gmsh.model.occ.getEntities(1)
        @test length(surf_curves) == 1
        gmsh.finalize()
    end

    @testset "render_conformal! routes a Circle through arc contour" begin
        # A circle IS exactly arc-representable, so `_add_conformal!(::Ellipse)`
        # routes it through `CurvilinearPolygon(e)` — four 90° `Paths.Turn` arcs,
        # the same contour a circular hole comes out of `difference2d_curved`.
        # This puts the arcs into the shared edge cache instead of emitting a
        # native `add_ellipse`, so a directly-placed circle can share entities
        # with a boolean-cut circular hole at the same location.
        cs = CoordinateSystem("mixed", nm)
        place!(cs, Rectangle(Point(0.0μm, 0.0μm), Point(10.0μm, 10.0μm)), :l1)
        place!(cs, Rectangle(Point(10.0μm, 0.0μm), Point(20.0μm, 10.0μm)), :l1)
        place!(cs, DeviceLayout.Polygons.Circle(Point(30.0μm, 5.0μm), 2.0μm), :l1)

        ctx = ConformalRenderContext()
        sm = SolidModel("mixed"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs; context=ctx)
        @test hasgroup(sm, "l1", 2)
        # 3 surfaces: two rects + circle.
        @test length(gmsh.model.occ.getEntities(2)) == 3
        # Edge count: 4 (left rect) + 3 (right rect, shared edge reused) + 4
        # (circle as four arcs) = 11. The rectangles' shared edge still dedups.
        @test length(gmsh.model.occ.getEntities(1)) == 11
        @test ctx.stats[:arcs] == 4   # the circle emitted four arc entities
        @test ctx.stats[:hits] >= 1   # rectangles' shared edge reused
        gmsh.finalize()
    end

    @testset "render_conformal! shares arcs between co-located circles" begin
        # The point of routing circles through `CurvilinearPolygon`: two circles
        # at the SAME center and radius (e.g. a placed `Circle` and a circular
        # hole cut into an adjacent layer) resolve to the SAME four cached arc
        # entities. Without arc caching each circle would emit its own four
        # curves (8 total); with it, the second circle's four arcs are all cache
        # hits and only four unique arc entities exist.
        cs = CoordinateSystem("cocirc", nm)
        place!(cs, DeviceLayout.Polygons.Circle(Point(10.0μm, 10.0μm), 3.0μm), :l1)
        place!(cs, DeviceLayout.Polygons.Circle(Point(10.0μm, 10.0μm), 3.0μm), :l2)

        ctx = ConformalRenderContext()
        sm = SolidModel("cocirc"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        render_conformal!(sm, cs; context=ctx)
        @test hasgroup(sm, "l1", 2)
        @test hasgroup(sm, "l2", 2)
        @test length(gmsh.model.occ.getEntities(2)) == 2  # two circle surfaces
        # Four unique arcs shared by both circles (8 without sharing).
        @test length(gmsh.model.occ.getEntities(1)) == 4
        @test ctx.stats[:hits] == 4  # second circle's four arcs all reused
        gmsh.finalize()
    end

    @testset "shared offset-BSpline boundary is conformal in both directions" begin
        # Two faces share a curved boundary that is a `Paths.OffsetSegment`
        # (offset of a `Paths.BSpline`). Each face traverses that boundary in the
        # opposite direction. `bspline_approximation` is not reversal-symmetric,
        # so without direction canonicalization the two faces get different
        # sub-BSpline chains on the shared edge and the boundary is left
        # non-manifold (an edge adjacent to only one face). Canonicalizing makes
        # both faces approximate the boundary identically, so every interior edge
        # is shared by exactly two faces.
        b = Paths.BSpline(
            Point.([(0, 0), (40, 20), (80, -20), (120, 20)]) .* μm,
            Point(100.0, 0.0)μm,
            Point(100.0, 0.0)μm
        )
        seg = Paths.offset(b, 2μm)
        P0, P1 = Paths.p0(seg), Paths.p1(seg)
        # A rectangle whose top side is `seg`, and its neighbor across `seg` (the
        # neighbor stores the reversed segment, as the closed loops require).
        region_B = CurvilinearPolygon(
            [P0, P1, Point(getx(P1), -30μm), Point(getx(P0), -30μm)],
            [seg],
            [1]
        )
        region_A = CurvilinearPolygon(
            [P1, P0, Point(getx(P0), 70μm), Point(getx(P1), 70μm)],
            [Paths.reverse(seg)],
            [1]
        )
        sm = SolidModel("offset_dir"; overwrite=true)
        gmsh.option.setNumber("General.Verbosity", 0)
        cs = CoordinateSystem("test")
        place!(cs, region_A, :l1)
        place!(cs, region_B, :l1)
        render_conformal!(sm, cs)
        tags_1d = last.(gmsh.model.occ.getEntities(1))
        adj_2d = first.(gmsh.model.getAdjacencies.(1, tags_1d))
        # Exactly the exterior edges have a single 2D neighbor; every edge on the
        # shared boundary is adjacent to both faces (a duplicated shared edge from
        # a direction-dependent approximation would push the single-adjacency
        # count above 6).
        @test count(adj -> length(adj) == 1, adj_2d) == 6
        @test count(adj -> length(adj) == 2, adj_2d) == length(tags_1d) - 6
        gmsh.finalize()
    end

    @testset "split_pinches after split_t_junctions! makes noded geometry renderable" begin
        # `a` has a notch whose tip touches its own bottom edge at (5, 0) without a vertex
        # there. Noding against `b`, which fills the notch, injects (5, 0) into that edge,
        # so `a` passes through (5, 0) twice and OCC rejects it.
        pts(xy) = [Point(x * 1.0μm, y * 1.0μm) for (x, y) in xy]
        a = CurvilinearRegion(
            CurvilinearPolygon(
                pts([(0, 0), (10, 0), (10, 10), (0, 10), (0, 6), (5, 0), (0, 4)])
            )
        )
        b = CurvilinearRegion(CurvilinearPolygon(pts([(0, 4), (5, 0), (0, 6)])))
        groups = Dict(:a => [a], :b => [b])
        @test split_t_junctions!(groups) == 1
        function render_groups(name, g)
            cs = CoordinateSystem(name, nm)
            for (layer, regions) in g, r in regions
                place!(cs, r, layer)
            end
            sm = SolidModel(name; overwrite=true)
            gmsh.option.setNumber("General.Verbosity", 0)
            return render_conformal!(sm, cs)
        end
        @test_throws ErrorException render_groups("noded", groups)
        gmsh.finalize()

        render_groups("noded_split", split_pinches(groups))
        # `a` splits at the pinch into a pentagon and a triangle, which share both of
        # `b`'s slanted sides: 5 + 3 edges for `a`'s pieces plus `b`'s third side.
        @test length(gmsh.model.occ.getEntities(2)) == 3
        @test length(gmsh.model.occ.getEntities(1)) == 9
        gmsh.finalize()
    end
end

@testitem "render_conformal!(sm, sch, target)" setup = [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    using DeviceLayout: Point, Rectangle, centered, coordinatetype, LineSegment
    using DeviceLayout: CurvilinearPolygon, CurvilinearRegion, to_polygons
    using DeviceLayout.Polygons: Circle, signed_area
    using DeviceLayout.SolidModels: gmsh, hasgroup, entitytags
    const SDL = SchematicDrivenLayout

    tech = ProcessTechnology((;), (; thickness=(; chip_area=525μm)))
    function schematic_of(cs)
        g = SchematicGraph("test")
        add_node!(g, BasicComponent(cs))
        sch = plan(g; log_dir=nothing)
        check!(sch)
        return sch
    end
    um2(a) = ustrip(μm^2, a)
    area2d(regs) =
        sum(regs; init=0.0) do r
            return abs(um2(signed_area(to_polygons(r.exterior)))) -
                   sum(h -> abs(um2(signed_area(to_polygons(h)))), r.holes; init=0.0)
        end
    occ_area(sm, name) = sum(t -> gmsh.model.occ.getMass(2, t), entitytags(sm[name, 2]))

    # A writeable ground area with a circle cut from it (curved feature), and a
    # fabrication-only `not_simulated` square that must be dropped from the simulation model.
    # `prerender_ops` form `metal = writeable_area − metal_negative`.
    function conformal_target_schematic()
        cs = CoordinateSystem("test")
        place!(cs, centered(Rectangle(200μm, 200μm)), :writeable_area)
        place!(cs, Circle(Point(0.0μm, 0.0μm), 40μm), :metal_negative)
        place!(
            cs,
            not_simulated(centered(Rectangle(20μm, 20μm)) + Point(70μm, 70μm)),
            :metal_negative
        )
        target = SolidModelTarget(
            tech;
            simulation=true,
            prerender_ops=[(
                "metal",
                difference_geom2d!,
                ("writeable_area", "metal_negative")
            )],
            retained_physical_groups=[("metal", 2)]
        )
        return schematic_of(cs), target
    end

    @testset "forms metal group with prerender_ops, keeping an uncut arc" begin
        sch, target = conformal_target_schematic()
        sm = SolidModel("conformal_target"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            @test_nowarn render_conformal!(sm, sch, target)
            # One surface: the ground with one hole, which OpenCASCADE subtracts
            @test hasgroup(sm, "metal", 2)
            @test length(entitytags(sm["metal", 2])) == 1
            @test occ_area(sm, "metal") ≈ 200^2 - π * 40^2 rtol = 1e-6
            # 2D scope: no 3D volumes built here
            @test isempty(gmsh.model.getEntities(3))
            # The circular cut stays a native arc
            @test any(
                ((d, t),) -> gmsh.model.getType(d, t) == "Circle",
                gmsh.model.getEntities(1)
            )
        finally
            gmsh.finalize()
        end
    end

    @testset "forms metal group with prerender_ops, keeping the pieces of a cut arc" begin
        # The circle overhangs the ground's edge x = 100 μm, so the difference cuts it there
        cs = CoordinateSystem("test")
        place!(cs, centered(Rectangle(200μm, 200μm)), :writeable_area)
        place!(cs, Circle(Point(110.0μm, 0.0μm), 40μm), :metal_negative)
        target = SolidModelTarget(
            tech;
            simulation=true,
            prerender_ops=[(
                "metal",
                difference_geom2d!,
                ("writeable_area", "metal_negative")
            )],
            retained_physical_groups=[("metal", 2)]
        )
        sm = SolidModel("conformal_cut_arc"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            @test_nowarn render_conformal!(sm, schematic_of(cs), target)
            # The notch is two native arcs, split at the circle's leftmost point, that end
            # exactly on the edge
            curves = gmsh.model.getEntities(1)
            @test count(((d, t),) -> gmsh.model.getType(d, t) == "Circle", curves) == 2
            y_cut = sqrt(40^2 - 10^2)
            vertices = [
                gmsh.model.getValue(0, t, Float64[]) for (_, t) in gmsh.model.getEntities(0)
            ]
            @test any(v -> isapprox(v, [100, y_cut, 0]; atol=1e-9), vertices)
            @test any(v -> isapprox(v, [100, -y_cut, 0]; atol=1e-9), vertices)
            notch_area = 40^2 * acos(10 / 40) - 10 * y_cut
            @test occ_area(sm, "metal") ≈ 200^2 - notch_area rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    @testset "renders into its own model when another is current" begin
        sch, target = conformal_target_schematic()
        sm = SolidModel("conformal_own"; overwrite=true)
        other = SolidModel("conformal_other"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, sch, target)
            gmsh.model.set_current(SolidModels.name(sm))
            @test length(gmsh.model.getEntities(2)) == 1
            gmsh.model.set_current(SolidModels.name(other))
            @test isempty(gmsh.model.getEntities(2))
        finally
            gmsh.finalize()
        end
    end

    @testset "drops fabrication-only (not_simulated) fill" begin
        sch, target = conformal_target_schematic()
        sm = SolidModel("conformal_nosim"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, sch, target)
            # Had the fill been kept, it would cut a second hole: the metal surface has
            # just the outer loop and the circular hole
            tags = entitytags(sm["metal", 2])
            @test length(tags) == 1
            @test sum(length(gmsh.model.occ.getCurveLoops(t)[1]) for t in tags) == 2
        finally
            gmsh.finalize()
        end
    end

    @testset "SolidModelTarget carries prerender_ops through the constructor" begin
        target = SolidModelTarget(
            tech;
            prerender_ops=[("metal", union_geom2d!, ("metal_negative",))]
        )
        @test length(target.prerenderer) == 1
        @test target.prerenderer[1][1] == "metal"
        @test isempty(target.postrenderer)
        # The positional form without a `prerenderer` still works
        positional = SolidModelTarget(tech, [], [], [], [], [], [], [], (;), [])
        @test isempty(positional.prerenderer)
        # As with `postrender_ops`, a tuple works, and helpers can add any operation
        target = SolidModelTarget(tech; prerender_ops=(("metal", union_geom2d!, ("a",)),))
        push!(target.prerenderer, ("metal", difference_geom2d!, ("metal", ["b", "c"])))
        @test length(target.prerenderer) == 2
    end

    @testset "prerender ops: union_geom2d! and difference_geom2d!" begin
        square(x) = centered(Rectangle(20μm, 20μm)) + Point(x, 0μm)
        groups() = Dict{Tuple{String, Int}, Any}(
            ("a", 2) => Any[square(0μm), square(10μm)], # overlapping entities
            ("b", 2) => Any[square(30μm)],
            ("c", 2) => Any[centered(Rectangle(4μm, 4μm))]
        )
        # A self-union merges a group's overlapping entities
        @test area2d(union_geom2d!(groups(), "a")) ≈ 600
        # Dimensions as in `postrender_ops` are accepted; only 2D is supported
        @test area2d(union_geom2d!(groups(), "a", "b", 2, 2)) ≈ 1000
        @test_throws ArgumentError union_geom2d!(groups(), "a", "b", 3, 3)
        # As with `union_geom!`, a single dimension is a self-union that removes the object
        g = groups()
        @test area2d(union_geom2d!(g, "a", 2)) ≈ 600
        @test !haskey(g, ("a", 2))
        @test_throws ArgumentError union_geom2d!(groups(), "a", 3)
        # A vector of group names stands for their union
        @test area2d(difference_geom2d!(groups(), ["a", "b"], "c")) ≈ 1000 - 16
        # A missing tool is logged and the object is used alone, merged into regions
        @test_logs (:info, r"not a group") match_mode = :any begin
            @test area2d(difference_geom2d!(groups(), "a", "missing")) ≈ 600
            @test area2d(union_geom2d!(groups(), "missing", "b")) ≈ 400
        end
        @test_logs (:error, r"not a group") match_mode = :any difference_geom2d!(
            groups(),
            "missing",
            "a"
        )
        # A missing name in a vector of names is logged too
        @test_logs (:info, r"\(typo, 2\) is not a group") match_mode = :any difference_geom2d!(
            groups(),
            "a",
            ["b", "typo"]
        )
        # remove_object / remove_tool delete the inputs after they are read
        g = groups()
        @test area2d(
            difference_geom2d!(g, "a", "c"; remove_object=true, remove_tool=true)
        ) ≈ 600 - 16
        @test !haskey(g, ("a", 2)) && !haskey(g, ("c", 2)) && haskey(g, ("b", 2))
    end

    @testset "ExamplePDK prerender_ops remove the ports from the metal" begin
        # As its postrender ops do, the conformal metal excludes the ports
        groups = Dict{Tuple{String, Int}, Any}(
            ("writeable_area", 2) => Any[centered(Rectangle(100μm, 100μm))],
            ("metal_negative", 2) => Any[centered(Rectangle(20μm, 20μm))],
            ("metal_positive", 2) => Any[centered(Rectangle(4μm, 4μm))],
            ("port", 2) => Any[centered(Rectangle(10μm, 10μm)) + Point(30μm, 30μm)],
            ("chip_area_extrusion", 3) => SDL._Group3D("chip_area_extrusion"),
            ("simulated_area_extrusion", 3) => SDL._Group3D("simulated_area_extrusion")
        )
        target = SchematicDrivenLayout.ExamplePDK.SINGLECHIP_SOLIDMODEL_TARGET
        SDL._run_prerender_ops!(
            groups,
            target.prerenderer;
            zs_by_group=Dict{String, Vector{Any}}(),
            by_plane=Dict{String, Dict{Any, Vector{Any}}}(),
            extruded=Dict{String, Any}(),
            op_outputs=Set{Tuple{String, Int}}()
        )
        @test area2d(groups[("metal", 2)]) ≈ 100^2 - 20^2 + 4^2 - 10^2
        @test !haskey(groups, ("writeable_area", 2)) &&
              !haskey(groups, ("metal_positive", 2))
        # and its 3D groups are the substrate and the vacuum around it: the pieces in the
        # chip area's extrusion, and the other pieces of the simulated area's
        has(g, labels...) = SDL._contains(groups[(g, 3)], collect(labels))
        @test has("substrate", "chip_area_extrusion", "simulated_area_extrusion")
        @test !has("substrate", "simulated_area_extrusion")
        @test has("vacuum", "simulated_area_extrusion")
        @test !has("vacuum", "chip_area_extrusion", "simulated_area_extrusion")
    end

    @testset "render_conformal! emits a retained group no prerender op formed" begin
        # Such a group is unioned: overlapping elements merge into one surface
        cs = CoordinateSystem("test")
        place!(cs, Circle(Point(0.0μm, 0.0μm), 30μm), :metal_negative)
        place!(cs, Circle(Point(20.0μm, 0.0μm), 30μm), :metal_negative)
        sch = schematic_of(cs)
        target = SolidModelTarget(
            tech;
            simulation=true,
            retained_physical_groups=[("metal_negative", 2)]
        )
        sm = SolidModel("conformal_raw"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, sch, target)
            @test length(entitytags(sm["metal_negative", 2])) == 1
            expected = area2d(
                union2d_curved(
                    Any[
                        Circle(Point(0.0μm, 0.0μm), 30μm),
                        Circle(Point(20.0μm, 0.0μm), 30μm)
                    ]
                )
            )
            @test occ_area(sm, "metal_negative") ≈ expected rtol = 1e-3
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! emits every group if none is retained" begin
        cs = CoordinateSystem("test")
        place!(cs, centered(Rectangle(10μm, 10μm)), :a)
        place!(cs, centered(Rectangle(10μm, 10μm)) + Point(20μm, 0μm), :b)
        sch = schematic_of(cs)
        sm = SolidModel("conformal_all"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, sch, SolidModelTarget(tech; simulation=true))
            @test hasgroup(sm, "a", 2) && hasgroup(sm, "b", 2)
            # As in `render!`, a list without 2D groups keeps none of them
            sm = SolidModel("conformal_none"; overwrite=true)
            target = SolidModelTarget(tech; retained_physical_groups=[("substrate", 3)])
            render_conformal!(sm, sch, target)
            @test isempty(SolidModels.dimgroupdict(sm, 2))
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! emits overlapping 2D groups" begin
        # Their overlap is one face in both groups, which is reported as `render!` reports it
        cs = CoordinateSystem("test")
        place!(cs, centered(Rectangle(10μm, 10μm)), :a)
        place!(cs, centered(Rectangle(10μm, 10μm)) + Point(5μm, 0μm), :b)
        target = SolidModelTarget(tech; retained_physical_groups=[("a", 2), ("b", 2)])
        sm = SolidModel("conformal_overlap"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            @test_logs (:warn, r"\"a\" and \"b\" of dimension 2 overlap") render_conformal!(
                sm,
                schematic_of(cs),
                target
            )
            @test length(gmsh.model.getEntities(2)) == 3
            @test occ_area(sm, "a") ≈ 100 && occ_area(sm, "b") ≈ 100
            @test length(intersect(entitytags(sm["a", 2]), entitytags(sm["b", 2]))) == 1
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! ignores skip_unused_layers and auto_union" begin
        # The groups are selected and unioned before they are emitted, so these rendering
        # options change nothing, even with no retained groups and no operations. The render
        # logs nothing, while a union of the emitted groups would log that each is a single
        # entity.
        cs = CoordinateSystem("test")
        place!(cs, centered(Rectangle(10μm, 10μm)), :a)
        place!(cs, centered(Rectangle(10μm, 10μm)) + Point(5μm, 0μm), :a)
        place!(cs, centered(Rectangle(10μm, 10μm)) + Point(30μm, 0μm), :b)
        for opts in ((;), (; skip_unused_layers=true), (; auto_union=true))
            sm = SolidModel("conformal_options"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            try
                @test_logs render_conformal!(
                    sm,
                    schematic_of(cs),
                    SolidModelTarget(tech; opts...)
                )
                @test hasgroup(sm, "a", 2) && length(entitytags(sm["a", 2])) == 1
                @test hasgroup(sm, "b", 2) && length(entitytags(sm["b", 2])) == 1
            finally
                gmsh.finalize()
            end
        end
    end

    @testset "render_conformal! runs post_fragment_ops" begin
        # The target's and those given as a keyword, on the model as built, which is
        # conformal as after the fragment pass of `render!`. A 2D group they read is emitted
        # for them and removed after them if it isn't retained.
        cs = CoordinateSystem("test")
        place!(cs, centered(Rectangle(10μm, 10μm)), :a)
        place!(cs, centered(Rectangle(10μm, 10μm)) + Point(5μm, 0μm), :b)
        ops = [("a", SolidModels.exclude_groups, ("a", ["b"], 2))]
        for (target, kw) in (
            (
                SolidModelTarget(
                    tech;
                    retained_physical_groups=[("a", 2)],
                    post_fragment_ops=ops
                ),
                (;)
            ),
            (
                SolidModelTarget(tech; retained_physical_groups=[("a", 2)]),
                (; post_fragment_ops=ops)
            )
        )
            sm = SolidModel("conformal_post_fragment"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            try
                @test_logs render_conformal!(sm, schematic_of(cs), target; kw...)
                @test occ_area(sm, "a") ≈ 50
                @test !hasgroup(sm, "b", 2)
            finally
                gmsh.finalize()
            end
        end
    end

    @testset "render_conformal! takes atol as a rendering option" begin
        # The BSpline fit to an offset trace follows `atol`, given as a keyword or in the
        # target's rendering options
        cs = CoordinateSystem("atol", nm)
        p = Path(0nm, 0nm)
        bspline!(p, [Point(500μm, 50μm), Point(1000μm, 0μm)], 0°, Paths.SimpleTrace(10.0μm))
        p[1].seg = Paths.offset(p[1].seg, 5μm)
        place!(cs, p, :a)
        retained = [("a", 2)]
        areas = map((
            (SolidModelTarget(tech; retained_physical_groups=retained), (;)),
            (SolidModelTarget(tech; retained_physical_groups=retained), (; atol=5μm)),
            (SolidModelTarget(tech; retained_physical_groups=retained, atol=5μm), (;))
        )) do (target, kw)
            sm = SolidModel("conformal_atol"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            try
                render_conformal!(sm, schematic_of(cs), target; kw...)
                return occ_area(sm, "a")
            finally
                gmsh.finalize()
            end
        end
        @test areas[2] ≈ areas[3]
        @test !isapprox(areas[1], areas[2]; rtol=1e-6)
    end

    @testset "render_conformal! leaves no BSpline poles in the model" begin
        # The interior poles of an exact BSpline edge are OCC points; every point left in the
        # model is a vertex of an edge
        cs = CoordinateSystem("poles", nm)
        p = Path(0nm, 0nm)
        bspline!(p, [Point(500μm, 50μm), Point(1000μm, 0μm)], 0°, Paths.SimpleTrace(10.0μm))
        place!(cs, p, :a)
        sm = SolidModel("conformal_poles"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, schematic_of(cs), SolidModelTarget(tech))
            @test any(
                ((_, c),) -> gmsh.model.getType(1, c) == "BSpline",
                gmsh.model.getEntities(1)
            )
            @test all(gmsh.model.getEntities(0)) do (_, t)
                return !isempty(first(gmsh.model.getAdjacencies(0, t)))
            end
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! logs its steps with verbose=true" begin
        # Each prerender operation, and each step of the construction, as `render!` logs its
        # postrender operations
        sm = SolidModel("conformal_verbose"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            # The schematic's logger forwards to the logger current when it is made
            # The step gives the key of the group it formed, which a custom operation reads
            @test_logs (:info, r"Executing `difference_geom2d!\(groups, \"writeable_area\"") (
                :info,
                r"\] +groups\[\(\"metal\", 2\)\]$"
            ) (:info, r"walls and volumes") (:info, r"render_conformal!: done") match_mode =
                :any begin
                sch, target = conformal_target_schematic()
                render_conformal!(sm, sch, target; verbose=true)
            end
            @test hasgroup(sm, "metal", 2)
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! renders a trace that turns more tightly than half its width" begin
        # Curve recovery leaves holes, and a region, without points in the union of such a
        # trace
        cs = CoordinateSystem("loop", nm)
        p = Path(0nm, 0nm)
        bspline!(p, [Point(100μm, 50μm)], 0°, Paths.Trace(3μm))
        place!(cs, p, :a)
        sm = SolidModel("conformal_loop"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            # The trace's inner edge runs backward, which discretization warns about
            @test_logs (:warn, r"offset curve runs backward") match_mode = :any render_conformal!(
                sm,
                schematic_of(cs),
                SolidModelTarget(tech)
            )
            # The area of the union of the discretized trace. The render keeps the pieces of
            # the trace's curves that the union cuts, which the discretization is within 1 nm
            # of, so the two differ by at most 1 nm times the perimeter.
            merged =
                @test_logs (:warn, r"offset curve runs backward") match_mode = :any union2d(
                    reduce(vcat, [to_polygons(n.seg, n.sty) for n in p.nodes])
                )
            @test abs(occ_area(sm, "a") - sum(um2 ∘ signed_area, to_polygons(merged))) <=
                  ustrip(μm, perimeter(merged)) * 1e-3
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! throws for a group at several heights" begin
        flipchip = SchematicDrivenLayout.ExamplePDK.EXAMPLE_FLIPCHIP_TECHNOLOGY
        cs = CoordinateSystem("test")
        place!(cs, centered(Rectangle(10μm, 10μm)), SemanticMeta(:a; level=1))
        place!(cs, centered(Rectangle(10μm, 10μm)), SemanticMeta(:a; level=2))
        sch = schematic_of(cs)
        sm = SolidModel("conformal_levels"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            @test_throws ArgumentError render_conformal!(
                sm,
                sch,
                SolidModelTarget(flipchip)
            )
            # A levelwise layer gives each level its own group and plane
            render_conformal!(sm, sch, SolidModelTarget(flipchip; levelwise_layers=[:a]))
            @test hasgroup(sm, "a_L1", 2) && hasgroup(sm, "a_L2", 2)
            # A prerender operation can't combine groups at different heights
            merged = SolidModelTarget(
                flipchip;
                levelwise_layers=[:a],
                prerender_ops=[("a", union_geom2d!, ("a_L1", "a_L2"))]
            )
            sm = SolidModel("conformal_levels_merged"; overwrite=true)
            @test_throws ArgumentError render_conformal!(sm, sch, merged)
            # A group at several heights that is neither emitted nor read is fine
            sm = SolidModel("conformal_levels_unused"; overwrite=true)
            render_conformal!(
                sm,
                sch,
                SolidModelTarget(flipchip; retained_physical_groups=[("b", 2)])
            )
            @test !hasgroup(sm, "a", 2)
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! passes its context to the render" begin
        sch, target = conformal_target_schematic()
        sm = SolidModel("conformal_context"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        ctx = SolidModels.ConformalRenderContext()
        try
            render_conformal!(sm, sch, target; context=ctx)
            @test !isempty(ctx.point_coords)
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! resolves optional styles with the rendering options" begin
        using DeviceLayout: OptionalStyle, NoRender, Plain
        # The second square renders unless the rendering option `keep` is false
        cs = CoordinateSystem("optional")
        place!(cs, centered(Rectangle(10μm, 10μm)), :a)
        keep = OptionalStyle(Plain(), NoRender(), :keep, true)
        place!(cs, keep(centered(Rectangle(10μm, 10μm)) + Point(30μm, 0μm)), :a)
        target = SolidModelTarget(tech; retained_physical_groups=[("a", 2)])
        for (opts, nfaces) in (((;), 2), ((; keep=false), 1))
            sm = SolidModel("conformal_optional"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            try
                render_conformal!(sm, schematic_of(cs), target; opts...)
                @test length(entitytags(sm["a", 2])) == nfaces
            finally
                gmsh.finalize()
            end
        end
    end

    @testset "render_conformal! nodes at the context's vertex merge tolerance" begin
        # `b`'s top-left corner is 3 nm from the middle of `a`'s right edge. Noded and merged
        # at 5 nm, that edge is split at the corner and its lower half is shared with `b`; at
        # the default 2 nm the faces share no curve.
        cs = CoordinateSystem("merge_tol", nm)
        place!(cs, Rectangle(Point(0.0μm, 0.0μm), Point(10.0μm, 10.0μm)), :a)
        place!(cs, Rectangle(Point(10.003μm, 0.0μm), Point(20.0μm, 5.0μm)), :b)
        target = SolidModelTarget(tech; retained_physical_groups=[("a", 2), ("b", 2)])
        edges(f) = Set(abs(t) for (_, t) in gmsh.model.getBoundary([(2, f)], false, false))
        for (merge_atol, nshared) in ((2e-3, 0), (5e-3, 1))
            sm = SolidModel("conformal_merge_tol"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            context = SolidModels.ConformalRenderContext(; vertex_merge_atol=merge_atol)
            try
                render_conformal!(sm, schematic_of(cs), target; context)
                fa, fb = only(entitytags(sm["a", 2])), only(entitytags(sm["b", 2]))
                @test length(intersect(edges(fa), edges(fb))) == nshared
            finally
                gmsh.finalize()
            end
        end
    end

    @testset "render_conformal! warns that it doesn't import SolidModelComponent parts" begin
        import DeviceLayout.SchematicDrivenLayout: SolidModelComponent
        # A 10 μm cube as external CAD
        SolidModel("conformal_smc_author"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        brep = joinpath(tdir, "conformal_smc_cube.brep")
        gmsh.model.add("conformal_smc_cad")
        gmsh.model.occ.addBox(-5, -5, -5, 10, 10, 10)
        gmsh.model.occ.synchronize()
        gmsh.write(brep)
        gmsh.model.remove()
        function smc_schematic()
            g = SchematicGraph("conformal_smc")
            add_node!(g, SolidModelComponent(brep, SemanticMeta(:chip_outline); name="cad"))
            sch = plan(g; log_dir=nothing)
            check!(sch)
            return sch
        end
        sm = SolidModel("conformal_smc"; overwrite=true)
        try
            # The schematic's logger forwards to the logger current when it is made
            @test_logs (:warn, r"SolidModelComponent") match_mode = :any render_conformal!(
                sm,
                smc_schematic(),
                SolidModelTarget(tech);
                strict=:no
            )
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! samples mesh sizes as render! does" begin
        using DeviceLayout: MeshSized
        cs = CoordinateSystem("test")
        place!(cs, centered(Rectangle(200μm, 200μm)), :writeable_area)
        place!(cs, MeshSized(5μm)(Circle(Point(0.0μm, 0.0μm), 40μm)), :metal_negative)
        target = SolidModelTarget(
            tech;
            simulation=true,
            # Each repeats the negative's control points along its extrusion
            prerender_ops=[
                ("metal", difference_geom2d!, ("writeable_area", "metal_negative")),
                ("etch", SolidModels.extrude_z!, ("metal_negative", -2μm))
            ],
            postrender_ops=[
                (
                    "metal",
                    SolidModels.difference_geom!,
                    ("writeable_area", "metal_negative")
                ),
                ("etch", SolidModels.extrude_z!, ("metal_negative", -2μm))
            ],
            retained_physical_groups=[("metal", 2)]
        )
        try
            sm = SolidModel("stock_sized"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            # `render!` logs that the target's chip area extrusion has nothing to extrude
            stock, conformal = with_expected_info(r"\(chip_area, 2\) is not a physical") do
                sch = schematic_of(cs)
                render!(sm, sch, target)
                points = deepcopy(SolidModels.mesh_control_points())
                render_conformal!(
                    SolidModel("conformal_sized"; overwrite=true),
                    sch,
                    target
                )
                return points, SolidModels.mesh_control_points()
            end
            @test !isempty(stock)
            @test any(p -> p[3] < 0, reduce(vcat, values(stock)))
            # The two renders collect the points in different orders
            as_sets(points) = Dict(k => Set(v) for (k, v) in points)
            @test as_sets(conformal) == as_sets(stock)
        finally
            gmsh.finalize()
        end
    end

    @testset "render_conformal! strict modes, indexed layers and 1D elements" begin
        # A port on an indexed layer exercises index_layer!, and a 1D element is skipped
        function port_schematic()
            cs = CoordinateSystem("test")
            place!(cs, centered(Rectangle(200μm, 200μm)), :writeable_area)
            place!(cs, centered(Rectangle(4μm, 4μm)) + Point(60μm, 60μm), :port)
            sch = schematic_of(cs)
            # A wave port, added as `ExamplePDK` adds them
            T = coordinatetype(sch.coordinate_system)
            line = LineSegment(Point{T}(-90μm, 0μm), Point{T}(-90μm, 20μm))
            render!(sch.coordinate_system, only_simulated(line), SemanticMeta(:wave_port))
            return sch
        end
        prerender_ops = [("metal", difference_geom2d!, ("writeable_area", "port"))]
        target = SolidModelTarget(
            tech;
            simulation=true,
            indexed_layers=[:port],
            prerender_ops,
            retained_physical_groups=[("metal", 2), ("port_1", 2), ("wave_port", 2)]
        )
        # Each schematic is made inside its `@test_logs`, since the schematic's logger forwards
        # to the logger current when it is made
        try
            sm = SolidModel("conformal_strict"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            @test_logs (:info, r"skipping the 1D elements of group wave_port") match_mode =
                :any render_conformal!(sm, port_schematic(), target; strict=:warn)
            @test hasgroup(sm, "metal", 2) && hasgroup(sm, "port_1", 2)
            @test !hasgroup(sm, "wave_port", 2)

            # A target with postrender_ops but no prerender_ops warns, which strict=:warn
            # turns into an error and strict=:no lets through
            stock_only = SolidModelTarget(
                tech;
                postrender_ops=[(
                    "metal",
                    SolidModels.difference_geom!,
                    ("writeable_area", "port")
                )]
            )
            no_prerender = (:warn, r"`postrender_ops` but no `prerender_ops`")
            sm = SolidModel("conformal_strict_warn"; overwrite=true)
            @test_logs no_prerender match_mode = :any begin
                @test_throws r"encountered warnings while rendering" render_conformal!(
                    sm,
                    port_schematic(),
                    stock_only;
                    strict=:warn
                )
            end
            sm = SolidModel("conformal_strict_no"; overwrite=true)
            @test_logs no_prerender match_mode = :any render_conformal!(
                sm,
                port_schematic(),
                stock_only;
                strict=:no
            )
            # The metal its postrender_ops would form isn't rendered, the other groups are
            @test !hasgroup(sm, "metal", 2)
            @test hasgroup(sm, "writeable_area", 2) && hasgroup(sm, "port", 2)
            # An unrecognized `strict` value warns and proceeds as though :no
            sm = SolidModel("conformal_strict_bad"; overwrite=true)
            @test_logs (:warn, r"got `:bogus`") match_mode = :any render_conformal!(
                sm,
                port_schematic(),
                target;
                strict=:bogus
            )
            @test hasgroup(sm, "metal", 2)
        finally
            gmsh.finalize()
        end
    end
end

@testitem "render_conformal!(sm, sch, target) geometry resolution recovery" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    using DeviceLayout.SolidModels: entitytags, gmsh

    @compdef struct FlakyComponent <: Component
        name = "flaky"
        fails::Bool = false
    end
    function SchematicDrivenLayout._geometry!(cs::CoordinateSystem, c::FlakyComponent)
        place!(cs, centered(Rectangle(10μm, 10μm)), :metal)
        c.fails && throw(ErrorException("geometry failed"))
        return cs
    end
    SchematicDrivenLayout.hooks(::FlakyComponent) = (; origin=PointHook(0μm, 0μm, 0°))

    # Plan under a TestLogger so the schematic logger tees render logs into it
    function flaky_schematic(logger)
        g = SchematicGraph("flaky")
        add_node!(g, FlakyComponent())
        add_node!(g, FlakyComponent(; fails=true))
        sch = with_logger(() -> plan(g; log_dir=nothing), logger)
        check!(sch)
        return sch
    end
    tech = ProcessTechnology((; metal=GDSMeta()), (; height=(; metal=0μm)))
    target =
        SolidModelTarget(tech; simulation=true, retained_physical_groups=[("metal", 2)])
    try
        # As in `render!`, the failing component renders empty and its error is logged
        logger = TestLogger()
        sm = SolidModel("conformal_recovered"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        render_conformal!(sm, flaky_schematic(logger), target; strict=:no)
        @test length(entitytags(sm["metal", 2])) == 1
        @test count(log -> log.level == Logging.Error, logger.logs) == 1
        # With the default `strict=:error`, the logged error throws
        @test_throws r"encountered errors while rendering" render_conformal!(
            SolidModel("conformal_unrecovered"; overwrite=true),
            flaky_schematic(TestLogger()),
            target
        )
    finally
        gmsh.finalize()
    end
end

@testitem "render_conformal! emits BSplines before other curves" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout.Curvilinear: CurvilinearPolygon
    using DeviceLayout.SolidModels:
        ConformalRenderContext, ConformalRender, render_conformal!
    const gmsh = SolidModels.gmsh
    # Curves (type, end vertices, parametric midpoint), face areas and point count, by value
    function summary()
        r(x) = round.(x; digits=6)
        curves = map(gmsh.model.getEntities(1)) do (_, c)
            lo, hi = gmsh.model.getParametrizationBounds(1, c)
            ends = [
                r(gmsh.model.getValue(0, abs(v), Float64[])) for
                (_, v) in gmsh.model.getBoundary([(1, c)], false, false, false)
            ]
            mid = r(gmsh.model.getValue(1, c, [(lo[1] + hi[1]) / 2]))
            return (gmsh.model.getType(1, c), sort(ends), mid)
        end
        areas = [r(gmsh.model.occ.getMass(2, f)) for (_, f) in gmsh.model.getEntities(2)]
        return sort(curves), sort(areas), length(gmsh.model.getEntities(0))
    end
    # `render_conformal!` without its BSpline pre-pass
    function render_in_order!(sm, cs)
        ctx = ConformalRenderContext()
        return SolidModels._render_orchestrator!(
            sm,
            cs;
            (emit!)=(els, meta, k; zmap, points_cache, kwargs...) ->
                ConformalRender._add_conformal!(
                    ctx,
                    els,
                    meta,
                    k;
                    zmap,
                    points_cache,
                    kwargs...
                ),
            (fragment!)=(_sm; kwargs...) -> nothing
        )
    end

    @testset "Same model" begin
        # A CPW route with straight, turn and BSpline segments, next to a rectangle
        cs = CoordinateSystem("prepass", nm)
        place!(cs, centered(Rectangle(20μm, 20μm)), :pad)
        pa = Path(Point(0.0μm, 20.0μm), α0=0°)
        straight!(pa, 20μm, Paths.SimpleCPW(2.0μm, 1.0μm))
        turn!(pa, 90°, 10μm)
        bspline!(pa, [Point(60.0μm, 80.0μm)], 0°; endpoints_speed=60μm)
        straight!(pa, 20μm)
        place!(cs, pa, :cpw)
        models = map((render_conformal!, render_in_order!)) do render
            sm = SolidModel("prepass"; overwrite=true)
            render(sm, cs)
            s = summary()
            gmsh.finalize()
            return s
        end
        @test models[1] == models[2]
        @test count(c -> c[1] == "BSpline", first(models[1])) > 0
    end

    @testset "A line and a spline on the same end vertices" begin
        # Two faces whose shared boundary is a line in the first and a two-point BSpline on
        # the same vertices in the second (violating precondition 2). Their midpoints are
        # 2.5 μm apart, so both are kept.
        corners = [
            Point(0.0μm, -40.0μm),
            Point(30.0μm, -40.0μm),
            Point(30.0μm, -20.0μm),
            Point(0.0μm, -20.0μm)
        ]
        bulge = Paths.BSpline(
            [corners[4], corners[3]],
            Point(30.0μm, 10.0μm),
            Point(30.0μm, -10.0μm)
        )
        cs = CoordinateSystem("lens", nm)
        place!(cs, CurvilinearPolygon(corners), :a)
        place!(
            cs,
            CurvilinearPolygon(
                [corners[4], corners[3], Point(30.0μm, 0.0μm), Point(0.0μm, 0.0μm)],
                [bulge],
                [1]
            ),
            :b
        )
        sm = SolidModel("lens"; overwrite=true)
        render_conformal!(sm, cs)
        ends = sort([
            round.([ustrip(μm, getx(q)), ustrip(μm, gety(q)), 0.0]; digits=6) for
            q in corners[3:4]
        ])
        @test sort([c[1] for c in first(summary()) if c[2] == ends]) == ["BSpline", "Line"]
        gmsh.finalize()
    end

    @testset "Faces bounded by a spline and another curve on the same end vertices" begin
        # A D shape, a straight edge and a parabolic bulge of area 150 μm², with either edge
        # first; and a lens of two bulges. Neither the line nor the other bulge may merge
        # into a bulge, whichever is emitted first.
        a, b = Point(0.0μm, 0.0μm), Point(30.0μm, 0.0μm)
        upper = Paths.BSpline([b, a], Point(-30.0μm, 30.0μm), Point(-30.0μm, -30.0μm))
        lower = Paths.BSpline([a, b], Point(30.0μm, -30.0μm), Point(30.0μm, 30.0μm))
        faces = [
            (CurvilinearPolygon([a, b], [upper], [2]), ["BSpline", "Line"], 150.0),
            (CurvilinearPolygon([b, a], [upper], [1]), ["BSpline", "Line"], 150.0),
            (
                CurvilinearPolygon([a, b], [lower, upper], [1, 2]),
                ["BSpline", "BSpline"],
                300.0
            )
        ]
        for (cp, types, area) in faces, render in (render_conformal!, render_in_order!)
            cs = CoordinateSystem("two_curves", nm)
            place!(cs, cp, :a)
            sm = SolidModel("two_curves"; overwrite=true)
            render(sm, cs)
            curves, areas, npoints = summary()
            @test first.(curves) == types
            @test areas ≈ [area]
            @test npoints == 2
            gmsh.finalize()
        end
    end

    @testset "Neighbors on both sides of a lens" begin
        # Each neighbor has its side of the lens reversed. A reversed BSpline's poles can differ
        # from the original's in the last bits, so the neighbor has to find its side by
        # midpoint, among both curves on the lens's end vertices.
        a, b = Point(0.0μm, 0.0μm), Point(30.0μm, 0.0μm)
        upper = Paths.BSpline([b, a], Point(-30.0μm, 30.0μm), Point(-30.0μm, -20.0μm))
        lower = Paths.BSpline([a, b], Point(30.0μm, -20.0μm), Point(30.0μm, 40.0μm))
        faces = [
            CurvilinearPolygon([a, b], [lower, upper], [1, 2]),
            CurvilinearPolygon(
                [a, b, Point(30.0μm, 20.0μm), Point(0.0μm, 20.0μm)],
                [Paths.reverse(upper)],
                [1]
            ),
            CurvilinearPolygon(
                [b, a, Point(0.0μm, -20.0μm), Point(30.0μm, -20.0μm)],
                [Paths.reverse(lower)],
                [1]
            )
        ]
        for render in (render_conformal!, render_in_order!)
            cs = CoordinateSystem("lens_neighbors", nm)
            for f in faces
                place!(cs, f, :a)
            end
            sm = SolidModel("lens_neighbors"; overwrite=true)
            render(sm, cs)
            curves, areas, npoints = summary()
            # Two bulges, shared with the neighbors, and three lines for each neighbor
            @test count(c -> c[1] == "BSpline", curves) == 2
            @test length(curves) == 8
            @test areas ≈ [275.0, 450.0, 475.0]
            @test npoints == 6
            gmsh.finalize()
        end
    end
end

@testitem "render_conformal!(sm, sch, target) in 3D" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    using DeviceLayout: Point, Rectangle, centered, CurvilinearPolygon, CurvilinearRegion
    using DeviceLayout: MeshSized
    using DeviceLayout.Polygons: Circle
    using DeviceLayout.SolidModels: gmsh, hasgroup, entitytags
    import DeviceLayout.SolidModels.ConformalRender:
        Prisms, union_prisms, section_at, render_slabs!
    const occ = gmsh.model.occ

    region(e) = CurvilinearRegion(CurvilinearPolygon(e))
    region(r::Rectangle) = CurvilinearRegion(CurvilinearPolygon(points(r)))
    square(w, c=Point(0.0μm, 0.0μm)) = region(centered(Rectangle(w, w)) + c)
    total(f, regions) = sum(f, regions; init=0.0)
    area(r::CurvilinearRegion) =
        abs(ustrip(μm^2, DeviceLayout.Polygons.area(to_polygons(r.exterior)))) -
        total(h -> abs(ustrip(μm^2, DeviceLayout.Polygons.area(to_polygons(h)))), r.holes)
    mass(sm, name, dim) = total(t -> occ.getMass(dim, t), entitytags(sm[name, dim]))
    surfaces() = last.(gmsh.model.getEntities(2))
    volumes_bounded(t) = length(gmsh.model.getAdjacencies(2, t)[1])
    entity_counts() = [length(gmsh.model.getEntities(d)) for d = 0:3]
    function schematic_of(cs)
        g = SchematicGraph("test")
        add_node!(g, BasicComponent(cs))
        sch = plan(g; log_dir=nothing)
        check!(sch)
        return sch
    end
    # Nothing for OpenCASCADE to merge, a mesh without duplicate nodes, and every volume of
    # positive size
    function test_conformal()
        @test all(((_, t),) -> occ.getMass(3, t) > 0, gmsh.model.getEntities(3))
        counts = entity_counts()
        occ.removeAllDuplicates()
        occ.synchronize()
        @test entity_counts() == counts
        gmsh.option.setNumber("Mesh.MeshSizeMax", 40.0)
        gmsh.model.mesh.generate(3)
        nodes, coords, _ = gmsh.model.mesh.getNodesByElementType(4, -1, false)
        @test !isempty(nodes)
        positions = Dict(
            n => Tuple(round.(coords[(3i - 2):(3i)]; digits=6)) for
            (i, n) in enumerate(nodes)
        )
        @test length(unique(values(positions))) == length(positions)
        return gmsh.model.mesh.clear()
    end

    tech = ProcessTechnology(
        (;),
        (;
            height=(; simulated_area=-100μm),
            thickness=(; simulated_area=200μm, chip_area=50μm, pillar=60μm)
        )
    )
    metal_ops = [
        (
            "metal",
            difference_geom2d!,
            ("writeable_area", "metal_negative"),
            :remove_object => true
        ),
        ("metal", difference_geom2d!, ("metal", "port"))
    ]
    volume_ops = [
        ("substrate", combine_groups, ("chip_area_extrusion", 3)),
        (
            "vacuum",
            SolidModels.exclude_groups,
            ("simulated_area_extrusion", ["substrate"], 3)
        )
    ]
    retained = [
        ("vacuum", 3),
        ("substrate", 3),
        ("metal", 2),
        ("port_1", 2),
        ("exterior_boundary", 2)
    ]
    slab_target(ops=vcat(metal_ops, volume_ops); technology=tech, kwargs...) =
        SolidModelTarget(
            technology;
            simulation=true,
            bounding_layers=[:simulated_area],
            substrate_layers=[:chip_area],
            indexed_layers=[:port],
            prerender_ops=ops,
            retained_physical_groups=retained,
            kwargs...
        )
    # A substrate disk of radius 100 μm, 50 μm thick, in a 300 μm box from z = -100 μm to
    # 100 μm, under a square of metal with a circular hole and a port
    function slab_schematic(; chip=Circle(Point(0.0μm, 0.0μm), 100μm), chip_size=nothing)
        cs = CoordinateSystem("slabs")
        place!(cs, centered(Rectangle(300μm, 300μm)), :simulated_area)
        place!(cs, isnothing(chip_size) ? chip : chip_size(chip), :chip_area)
        place!(cs, centered(Rectangle(120μm, 120μm)), :writeable_area)
        place!(cs, Circle(Point(-30.0μm, 0.0μm), 20μm), :metal_negative)
        place!(cs, centered(Rectangle(10μm, 10μm)) + Point(30μm, 0μm), :port)
        return schematic_of(cs)
    end
    V_substrate = π * 100^2 * 50
    V_box = 300^2 * 200

    @testset "builds volumes from shared faces" begin
        sm = SolidModel("slabs"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            @test_logs render_conformal!(sm, slab_schematic(), slab_target())
            @test length(entitytags(sm["substrate", 3])) == 1
            # Below, around and above the substrate
            @test length(entitytags(sm["vacuum", 3])) == 3
            @test mass(sm, "substrate", 3) ≈ V_substrate rtol = 1e-9
            @test mass(sm, "vacuum", 3) ≈ V_box - V_substrate rtol = 1e-9
            @test mass(sm, "metal", 2) ≈ 120^2 - π * 20^2 - 100 rtol = 1e-9
            @test mass(sm, "port_1", 2) ≈ 100 rtol = 1e-9
            # The box's ends and sides, each side in three pieces
            exterior = entitytags(sm["exterior_boundary", 2])
            @test length(exterior) == 14
            @test mass(sm, "exterior_boundary", 2) ≈ 2 * 300^2 + 4 * 300 * 200 rtol = 1e-9
            @test all(t -> volumes_bounded(t) == 1, exterior)
            @test all(t -> t in exterior || volumes_bounded(t) == 2, surfaces())
            # The wall around the substrate is ruled on the disk's four arcs, top and bottom
            walls = filter(t -> gmsh.model.getType(2, t) == "BSpline surface", surfaces())
            @test length(walls) == 4
            # so each point of it is on the disk's circle, with a horizontal normal
            for t in walls
                lo, hi = gmsh.model.getParametrizationBounds(2, t)
                uv =
                    [[u, v] for u in range(lo[1], hi[1], 7) for v in range(lo[2], hi[2], 7)]
                @test all(uv) do p
                    x, y, _ = gmsh.model.getValue(2, t, p)
                    return isapprox(hypot(x, y), 100; rtol=1e-12) &&
                           abs(gmsh.model.getNormal(t, p)[3]) < 1e-12
                end
            end
            test_conformal()
        finally
            gmsh.finalize()
        end
    end

    @testset "clips 2D groups to the domain" begin
        # Half of a square of metal at the box's edge lies outside it
        sch = slab_schematic()
        place!(
            sch.coordinate_system,
            centered(Rectangle(20μm, 20μm)) + Point(150μm, 0μm),
            :writeable_area
        )
        sm = SolidModel("slabs_clipped"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, sch, slab_target())
            @test mass(sm, "metal", 2) ≈ 120^2 - π * 20^2 - 100 + 200 rtol = 1e-9
            @test mass(sm, "vacuum", 3) ≈ V_box - V_substrate rtol = 1e-9
            test_conformal()
            # The same 2D groups without 3D groups, and no volumes
            sm = SolidModel("slabs_clipped_2d"; overwrite=true)
            target = SolidModelTarget(
                tech;
                simulation=true,
                bounding_layers=[:simulated_area],
                indexed_layers=[:port],
                prerender_ops=metal_ops,
                retained_physical_groups=[("metal", 2), ("port_1", 2)]
            )
            render_conformal!(sm, sch, target)
            @test mass(sm, "metal", 2) ≈ 120^2 - π * 20^2 - 100 + 200 rtol = 1e-9
            @test mass(sm, "port_1", 2) ≈ 100 rtol = 1e-9
            # The metal in two parts, and the port
            @test isempty(gmsh.model.getEntities(3))
            @test length(surfaces()) == 3
        finally
            gmsh.finalize()
        end
    end

    @testset "unitless thicknesses are in μm" begin
        unitless = ProcessTechnology(
            (;),
            (;
                height=(; simulated_area=-100μm),
                thickness=(; simulated_area=200, chip_area=50, pillar=60)
            )
        )
        sm = SolidModel("slabs_unitless"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, slab_schematic(), slab_target(; technology=unitless))
            @test mass(sm, "substrate", 3) ≈ V_substrate rtol = 1e-9
            @test mass(sm, "vacuum", 3) ≈ V_box - V_substrate rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    @testset "extrudes primitives in other coordinates than the schematic's" begin
        # The path's segments promote its μm and nm to m, and the schematic is in nm
        cs = CoordinateSystem("path_extrusion", nm)
        trace = Path(0nm, 0nm)
        straight!(trace, 100μm, Paths.SimpleTrace(10μm))
        place!(cs, trace, :trace)
        target = SolidModelTarget(
            ProcessTechnology((;), (; thickness=(; trace=2μm)));
            prerender_ops=[("trace_up", SolidModels.extrude_z!, ("trace", 1μm))],
            retained_physical_groups=[("trace_extrusion", 3), ("trace_up", 3)]
        )
        sm = SolidModel("slabs_path_extrusion"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            # The schematic is made inside `@test_logs`, since its logger forwards to the
            # logger current when it is made
            @test_logs (
                :warn,
                r"\"trace_extrusion\" and \"trace_up\" of dimension 3 overlap"
            ) render_conformal!(sm, schematic_of(cs), target)
            @test mass(sm, "trace_extrusion", 3) ≈ 100 * 10 * 2 rtol = 1e-9
            @test mass(sm, "trace_up", 3) ≈ 100 * 10 * 1 rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    @testset "matches render!" begin
        stock_ops = [
            (
                "metal",
                SolidModels.difference_geom!,
                ("writeable_area", "metal_negative"),
                :remove_object => true
            ),
            (
                "substrate",
                SolidModels.union_geom!,
                ("chip_area_extrusion", "chip_area_extrusion", 3, 3),
                :remove_object => true
            ),
            (
                "vacuum",
                SolidModels.difference_geom!,
                ("simulated_area_extrusion", "substrate", 3, 3)
            ),
            (
                "metal",
                SolidModels.difference_geom!,
                ("metal", "port"),
                :remove_object => true
            )
        ]
        # Mesh sizes on the substrate's edge are repeated along its extrusion
        sized = MeshSized(10μm)
        try
            sm = SolidModel("slabs_stock"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            # `render!` logs that the technology's pillar extrusion has nothing to extrude
            with_expected_info(r"\(pillar, 2\) is not a physical") do
                return render!(
                    sm,
                    slab_schematic(; chip_size=sized),
                    slab_target(; postrender_ops=stock_ops)
                )
            end
            stock = Dict(n => mass(sm, n, d) for (n, d) in retained)
            stock_sizes = Dict(k => Set(v) for (k, v) in SolidModels.mesh_control_points())
            sm = SolidModel("slabs_conformal"; overwrite=true)
            SolidModels.set_gmsh_option("General.Verbosity", 0)
            render_conformal!(sm, slab_schematic(; chip_size=sized), slab_target())
            for (n, d) in retained
                @test mass(sm, n, d) ≈ stock[n] rtol = 1e-6
            end
            sizes = Dict(k => Set(v) for (k, v) in SolidModels.mesh_control_points())
            @test sizes == stock_sizes
            @test length(sizes[(10.0, -1.0)]) > 200
        finally
            gmsh.finalize()
        end
    end

    @testset "leaves pieces in no emitted 3D group empty" begin
        # A pillar in the vacuum that no group retains, standing on the metal
        cs_ops = vcat(
            metal_ops,
            volume_ops[1:1],
            [(
                "vacuum",
                SolidModels.exclude_groups,
                ("simulated_area_extrusion", ["substrate", "pillar_extrusion"], 3)
            )]
        )
        function pillar_schematic()
            sch = slab_schematic()
            place!(
                sch.coordinate_system,
                centered(Rectangle(20μm, 20μm)) + Point(0μm, 40μm),
                :pillar
            )
            return sch
        end
        sm = SolidModel("slabs_void"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, pillar_schematic(), slab_target(cs_ops))
            @test mass(sm, "vacuum", 3) ≈ V_box - V_substrate - 20^2 * 60 rtol = 1e-9
            # The pillar's walls and top bound the vacuum only, and are in no group
            exterior = entitytags(sm["exterior_boundary", 2])
            grouped =
                union(exterior, entitytags(sm["metal", 2]), entitytags(sm["port_1", 2]))
            @test count(t -> volumes_bounded(t) == 1 && !(t in grouped), surfaces()) == 5
            # Its bottom is metal, bounding the substrate only
            @test mass(sm, "metal", 2) ≈ 120^2 - π * 20^2 - 100 rtol = 1e-9
            @test count(t -> volumes_bounded(t) == 1, entitytags(sm["metal", 2])) == 1
            test_conformal()
        finally
            gmsh.finalize()
        end
        # The boundary of the pillar is a 2D group: its walls, top and bottom, which bound a
        # volume. The boundary of a built 3D group is the boundary of its volumes combined:
        # the substrate's, its top in pieces where the metal and port cut it.
        ops = vcat(
            cs_ops,
            [
                ("pillar_surface", SolidModels.get_boundary, ("pillar_extrusion", 3)),
                ("substrate_surface", SolidModels.get_boundary, ("substrate", 3))
            ]
        )
        target = slab_target(
            ops;
            retained_physical_groups=[
                retained
                [("pillar_surface", 2), ("substrate_surface", 2)]
            ]
        )
        sm = SolidModel("slabs_void_boundary"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            # The boundaries overlap the metal, the port and each other, as `render!` reports
            @test_logs (:warn, r"\"metal\" and \"pillar_surface\"") (
                :warn,
                r"\"metal\" and \"substrate_surface\""
            ) (:warn, r"\"pillar_surface\" and \"substrate_surface\"") (
                :warn,
                r"\"port_1\" and \"substrate_surface\""
            ) render_conformal!(sm, pillar_schematic(), target)
            surface = entitytags(sm["pillar_surface", 2])
            @test length(surface) == 6
            @test mass(sm, "pillar_surface", 2) ≈ 4 * 20 * 60 + 2 * 20^2 rtol = 1e-9
            @test all(t -> volumes_bounded(t) == 1, surface)
            # The pillar's bottom is in the metal too
            @test length(intersect(surface, entitytags(sm["metal", 2]))) == 1
            grouped = union(
                entitytags(sm["exterior_boundary", 2]),
                entitytags(sm["metal", 2]),
                entitytags(sm["port_1", 2]),
                surface
            )
            @test all(t -> t in grouped || volumes_bounded(t) == 2, surfaces())
            @test mass(sm, "substrate_surface", 2) ≈ 2 * π * 100^2 + 2 * π * 100 * 50 rtol =
                1e-9
            # Each face bounds the vacuum too, except the one under the pillar
            @test count(
                t -> volumes_bounded(t) == 1,
                entitytags(sm["substrate_surface", 2])
            ) == 1
            # The same volumes as without the boundaries
            @test mass(sm, "vacuum", 3) ≈ V_box - V_substrate - 20^2 * 60 rtol = 1e-9
            test_conformal()
        finally
            gmsh.finalize()
        end
        # A group's boundary has no part outside the domain
        ops = vcat(
            cs_ops,
            [("pillar_surface", SolidModels.get_boundary, ("pillar_extrusion", 3))]
        )
        target =
            slab_target(ops; retained_physical_groups=[retained; [("pillar_surface", 2)]])
        function two_pillars()
            sch = pillar_schematic()
            place!(
                sch.coordinate_system,
                centered(Rectangle(20μm, 20μm)) + Point(400μm, 0μm),
                :pillar
            )
            return sch
        end
        sm = SolidModel("slabs_void_boundary_outside"; overwrite=true)
        try
            @test_logs (:warn, r"\"metal\" and \"pillar_surface\"") render_conformal!(
                sm,
                two_pillars(),
                target
            )
            @test mass(sm, "pillar_surface", 2) ≈ 4 * 20 * 60 + 2 * 20^2 rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    @testset "a 2D and a 3D group may have the same name" begin
        # A pad on the metal whose face and volume are both "pad", as a thick conductor's
        # can be in `render!`
        pad_tech = ProcessTechnology(
            (;),
            (;
                height=(; simulated_area=-100μm),
                thickness=(; simulated_area=200μm, chip_area=50μm, pad=5μm)
            )
        )
        ops = vcat(
            metal_ops,
            [
                ("substrate", combine_groups, ("chip_area_extrusion", 3)),
                ("pad", combine_groups, ("pad_extrusion", 3)),
                (
                    "vacuum",
                    SolidModels.exclude_groups,
                    ("simulated_area_extrusion", ["substrate", "pad"], 3)
                )
            ]
        )
        target = SolidModelTarget(
            pad_tech;
            simulation=true,
            bounding_layers=[:simulated_area],
            substrate_layers=[:chip_area],
            indexed_layers=[:port],
            prerender_ops=ops,
            retained_physical_groups=[retained; [("pad", 2), ("pad", 3)]]
        )
        function pad_schematic()
            sch = slab_schematic()
            place!(
                sch.coordinate_system,
                centered(Rectangle(10μm, 10μm)) + Point(0μm, 40μm),
                :pad
            )
            return sch
        end
        sm = SolidModel("slabs_same_name"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            # The pad's face is on the metal
            @test_logs (:warn, r"\"metal\" and \"pad\" of dimension 2 overlap") render_conformal!(
                sm,
                pad_schematic(),
                target
            )
            @test mass(sm, "pad", 2) ≈ 100 rtol = 1e-9
            @test mass(sm, "pad", 3) ≈ 100 * 5 rtol = 1e-9
            @test mass(sm, "vacuum", 3) ≈ V_box - V_substrate - 500 rtol = 1e-9
            # The pad's face is between the substrate and the pad's volume
            @test volumes_bounded(only(entitytags(sm["pad", 2]))) == 2
            test_conformal()
        finally
            gmsh.finalize()
        end
    end

    @testset "extrudes 2D groups that prerender ops form" begin
        # Thick metal on the chip, empty as a perfect conductor, and the metal's gaps etched
        # into the substrate
        ops = vcat(
            metal_ops,
            [
                ("metal_extrusion", SolidModels.extrude_z!, ("metal", 2μm)),
                ("etch", SolidModels.extrude_z!, ("metal_negative", -1μm, 2)),
                (
                    "substrate",
                    SolidModels.exclude_groups,
                    ("chip_area_extrusion", ["etch"], 3)
                ),
                (
                    "vacuum",
                    SolidModels.exclude_groups,
                    ("simulated_area_extrusion", ["substrate", "metal_extrusion"], 3)
                )
            ]
        )
        A_metal = 120^2 - π * 20^2 - 100
        sm = SolidModel("slabs_extrude_op"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, slab_schematic(), slab_target(ops))
            @test mass(sm, "substrate", 3) ≈ V_substrate - π * 20^2 rtol = 1e-9
            @test mass(sm, "vacuum", 3) ≈ V_box - V_substrate + π * 20^2 - 2 * A_metal rtol =
                1e-9
            @test mass(sm, "metal", 2) ≈ A_metal rtol = 1e-9
            test_conformal()
        finally
            gmsh.finalize()
        end
        # An extrusion can't replace another, only 2D groups are extruded, by a nonzero
        # thickness, and the extrusion isn't meshed in layers
        for op in [
            ("chip_area_extrusion", SolidModels.extrude_z!, ("metal", 2μm)),
            ("metal_extrusion", SolidModels.extrude_z!, ("chip_area_extrusion", 2μm, 3)),
            ("metal_extrusion", SolidModels.extrude_z!, ("metal", 0μm)),
            (
                "metal_extrusion",
                SolidModels.extrude_z!,
                ("metal", 2μm),
                :num_elements => [2]
            )
        ]
            sm = SolidModel("slabs_extrude_op_error"; overwrite=true)
            try
                @test_throws ArgumentError render_conformal!(
                    sm,
                    slab_schematic(),
                    slab_target([metal_ops; [op]; volume_ops])
                )
            finally
                gmsh.finalize()
            end
        end
        # A missing group is logged, and gives an empty 3D group, along which no mesh sizes
        # are repeated
        groups = Dict{Tuple{String, Int}, Any}()
        extrusions = Tuple{String, Any}[]
        @test_logs (:info, r"\(x, 2\) is not a group") SchematicDrivenLayout._run_prerender_ops!(
            groups,
            [("x_extrusion", SolidModels.extrude_z!, ("x", 2μm))];
            zs_by_group=Dict{String, Vector{typeof(1.0μm)}}(),
            by_plane=Dict{String, Dict{typeof(1.0μm), Vector{Any}}}(),
            extruded=Dict{String, Prisms{typeof(1.0μm)}}(),
            op_outputs=Set{Tuple{String, Int}}(),
            extrusions
        )
        @test isempty(groups[("x_extrusion", 3)])
        @test isempty(extrusions)
    end

    @testset "gives each hole of a sheet to the region that contains it" begin
        # Clipper can give a hole to a region that doesn't contain it: here the small square
        # owns a hole in the large one
        hole = centered(Rectangle(35μm, 20μm))
        misnested = [
            square(100μm),
            CurvilinearRegion(
                points(centered(Rectangle(20μm, 20μm)) + Point(200μm, 0μm)),
                [points(hole)]
            )
        ]
        domain = Prisms(
            -10.0μm,
            0.0μm,
            [region(centered(Rectangle(400μm, 200μm)) + Point(100μm, 0μm))]
        )
        sm = SolidModel("slabs_misnested"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_slabs!(
                sm,
                Dict("sheet" => (0.0μm, misnested)),
                Dict("d" => domain),
                domain
            )
            @test mass(sm, "sheet", 2) ≈ 100^2 - 35 * 20 + 20^2 rtol = 1e-9
            @test mass(sm, "d", 3) ≈ 400 * 200 * 10 rtol = 1e-9
            test_conformal()
        finally
            gmsh.finalize()
        end
    end

    @testset "nodes walls vertically" begin
        # A smaller, rectangular chip: the metal crosses its edge, so the edge's walls get
        # the crossings at the bottom of the substrate too
        chip = centered(Rectangle(200μm, 100μm))
        sm = SolidModel("slabs_noded"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, slab_schematic(; chip), slab_target())
            @test mass(sm, "substrate", 3) ≈ 200 * 100 * 50 rtol = 1e-9
            @test mass(sm, "metal", 2) ≈ 120^2 - π * 20^2 - 100 rtol = 1e-9
            # The metal is split at the chip's edge, on and off the substrate
            @test length(entitytags(sm["metal", 2])) == 3
            test_conformal()
        finally
            gmsh.finalize()
        end
        # Geometry level: the crossings are the noded vertices
        T = typeof(1.0μm)
        domain = Prisms(-100.0μm, 100.0μm, [square(300μm)])
        solids = Dict("chip" => Prisms(-50.0μm, 0.0μm, [region(chip)]))
        groups = Dict("substrate" => l -> "chip" in l, "vacuum" => l -> !("chip" in l))
        sheets = Dict("metal" => (0.0μm, [region(centered(Rectangle(120μm, 120μm)))]))
        sm = SolidModel("slabs_noded_geometry"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            stats = render_slabs!(sm, sheets, solids, domain; groups)
            @test stats.noded > 0
            @test stats.volumes == 4
            # Every shell is outward the first time it is sewn
            @test stats.orientation_retries == 0
            test_conformal()
        finally
            gmsh.finalize()
        end
    end

    @testset "builds walls whose tops are off vertical" begin
        # Sheets drawn as polygons over a circular solid: the circle's discretization, split in
        # two on the bottom plane and whole on the top. Vertical noding gives the top polygon
        # each vertex where the split crosses a chord, at the circle's nearest point, so the
        # walls between two lines on each side of it have their tops off vertical.
        bump = Circle(Point(0.0μm, 0.0μm), 15μm)
        # From Clipper, as the halves are, so that the planes share their other vertices
        disc = only(to_polygons(union2d(to_polygons(CurvilinearPolygon(bump)))))
        left = Rectangle(Point(-20μm, -20μm), Point(-3μm, 20μm))
        halves = [
            only(to_polygons(intersect2d(disc, left))),
            only(to_polygons(difference2d(disc, left)))
        ]
        sheets = Dict(
            "pad_left" => (0.0μm, [region(halves[1])]),
            "pad_right" => (0.0μm, [region(halves[2])]),
            "pad_top" => (80.0μm, [region(disc)])
        )
        domain = Prisms(0.0μm, 80.0μm, [square(100μm)])
        solids = Dict("bump" => Prisms(0.0μm, 80.0μm, [region(bump)]))
        groups = Dict("bump" => l -> "bump" in l, "vacuum" => l -> !("bump" in l))
        sm = SolidModel("slabs_off_vertical"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_slabs!(sm, sheets, solids, domain; groups)
            @test count(surfaces()) do t
                return gmsh.model.getType(2, t) == "BSpline surface" && all(
                    ((_, c),) -> gmsh.model.getType(1, abs(c)) == "Line",
                    gmsh.model.getBoundary([(2, t)], false, false, false)
                )
            end == 4
            # The bump's walls are over the polygons, which the vertices from noding move by
            # up to the vertex merge tolerance
            disc_area = ustrip(μm^2, DeviceLayout.Polygons.area(disc))
            @test mass(sm, "bump", 3) ≈ disc_area * 80 rtol = 1e-6
            @test mass(sm, "bump", 3) + mass(sm, "vacuum", 3) ≈ 100^2 * 80 rtol = 1e-9
            test_conformal()
        finally
            gmsh.finalize()
        end
    end

    @testset "builds the walls of a bump that the metal crosses on each chip" begin
        # A bump between the chips of a flipchip, whose circle the metal's edge crosses on
        # each chip. The metal cuts the circle into arcs, so the bump's walls are over arcs.
        flipchip = ProcessTechnology(
            (;),
            (;
                chip_thicknesses=[100μm, 100μm],
                flipchip_gaps=[80μm],
                height=(; simulated_area=-200μm),
                thickness=(; simulated_area=480μm, chip_area=[100μm, 100μm], bump=80μm)
            )
        )
        cs = CoordinateSystem("bump")
        place!(cs, centered(Rectangle(300μm, 300μm)), :simulated_area)
        for level = 1:2
            place!(cs, centered(Rectangle(200μm, 200μm)), SemanticMeta(:chip_area; level))
        end
        place!(cs, centered(Rectangle(156μm, 156μm)), SemanticMeta(:metal; level=1))
        place!(cs, centered(Rectangle(164μm, 164μm)), SemanticMeta(:metal; level=2))
        place!(cs, Circle(Point(-75.0μm, -40.0μm), 15μm), SemanticMeta(:bump; level=1))
        ops = [
            (
                "substrate",
                combine_groups,
                (["chip_area_L1_extrusion", "chip_area_L2_extrusion"], 3)
            ),
            (
                "vacuum",
                SolidModels.exclude_groups,
                ("simulated_area_extrusion", ["substrate", "bump_extrusion"], 3)
            ),
            # The bump's surface, a perfect conductor, as in the `render!` flipchip target
            (
                "bump_surface",
                SolidModels.get_boundary,
                ("bump_extrusion", 3),
                :oriented => false
            )
        ]
        metal = [("metal_L1", 2), ("metal_L2", 2)]
        bump_target(; retained=metal, kwargs...) = SolidModelTarget(
            flipchip;
            bounding_layers=[:simulated_area],
            substrate_layers=[:chip_area],
            levelwise_layers=[:chip_area, :metal],
            prerender_ops=ops,
            retained_physical_groups=[
                ("vacuum", 3)
                ("substrate", 3)
                retained
                ("bump_surface", 2)
            ],
            kwargs...
        )
        sm = SolidModel("slabs_bump"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            # The bump's ends on the metal are in the metal too, as `render!` reports. The
            # schematic is made inside `@test_logs`, since its logger forwards to the logger
            # current when it is made.
            @test_logs (:warn, r"\"bump_surface\" and \"metal_L1\" of dimension 2 overlap") (
                :warn,
                r"\"bump_surface\" and \"metal_L2\" of dimension 2 overlap"
            ) render_conformal!(sm, schematic_of(cs), bump_target())
            @test all(surfaces()) do t
                return gmsh.model.getType(2, t) == "Plane" || any(
                    ((_, c),) -> gmsh.model.getType(1, abs(c)) == "Circle",
                    gmsh.model.getBoundary([(2, t)], false, false, false)
                )
            end
            @test mass(sm, "substrate", 3) ≈ 2 * 200^2 * 100 rtol = 1e-9
            @test mass(sm, "vacuum", 3) ≈ 300^2 * 480 - 2 * 200^2 * 100 - π * 15^2 * 80 rtol =
                1e-9
            # Its walls over the arcs, and its ends on the chips, each in two pieces where
            # the metal's edge crosses it
            bump_surface = entitytags(sm["bump_surface", 2])
            @test length(bump_surface) == 12
            @test mass(sm, "bump_surface", 2) ≈ 2π * 15 * 80 + 2π * 15^2 rtol = 1e-9
            @test all(t -> volumes_bounded(t) == 1, bump_surface)
            test_conformal()
        finally
            gmsh.finalize()
        end
        # `post_fragment_ops` make them disjoint, as after the fragment pass of `render!`
        precedence = SolidModels.apply_precedence([metal; ("bump_surface", 2)])
        sm = SolidModel("slabs_bump_precedence"; overwrite=true)
        try
            @test_logs render_conformal!(
                sm,
                schematic_of(cs),
                bump_target(; post_fragment_ops=precedence)
            )
            bump_surface = entitytags(sm["bump_surface", 2])
            @test length(bump_surface) == 10
            @test isdisjoint(bump_surface, entitytags(sm["metal_L1", 2]))
            @test isdisjoint(bump_surface, entitytags(sm["metal_L2", 2]))
            # The bump keeps its walls and the parts of its ends beyond the metal's edges,
            # 3 and 7 μm from its center, and the metal keeps the rest
            segment(d) = 15^2 * acos(d / 15) - d * sqrt(15^2 - d^2)
            @test mass(sm, "bump_surface", 2) ≈ 2π * 15 * 80 + segment(3) + segment(7) rtol =
                1e-9
            @test mass(sm, "metal_L1", 2) ≈ 156^2 rtol = 1e-9
            @test mass(sm, "metal_L2", 2) ≈ 164^2 rtol = 1e-9
        finally
            gmsh.finalize()
        end
        # The 2D groups they read are rendered for them, then removed if not retained
        exclusion = [(
            "bump_surface",
            SolidModels.exclude_groups,
            ("bump_surface", ["metal_L1", "metal_L2"], 2)
        )]
        sm = SolidModel("slabs_bump_exclusion"; overwrite=true)
        try
            render_conformal!(
                sm,
                schematic_of(cs),
                bump_target(; retained=[], post_fragment_ops=exclusion)
            )
            @test length(entitytags(sm["bump_surface", 2])) == 10
            @test !hasgroup(sm, "metal_L1", 2) && !hasgroup(sm, "metal_L2", 2)
        finally
            gmsh.finalize()
        end
    end

    @testset "adds to the groups the model has" begin
        # As `render!` adds to them
        block = Prisms(0.0μm, 10.0μm, [square(20μm)])
        sheets = Dict("top" => (10.0μm, [square(10μm)]))
        sm = SolidModel("slabs_twice"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            for _ = 1:2
                render_slabs!(sm, sheets, Dict("block" => block), block)
            end
            @test length(entitytags(sm["block", 3])) == 2
            @test length(entitytags(sm["top", 2])) == 2
        finally
            gmsh.finalize()
        end
    end

    @testset "without bounding layers" begin
        # The domain is the union of the 3D groups; a sheet outside it is a free face
        T = typeof(1.0μm)
        block = Prisms(0.0μm, 10.0μm, [square(20μm)])
        sheets = Dict(
            "inside" => (10.0μm, [square(10μm)]),
            "outside" => (10.0μm, [square(10μm, Point(30μm, 0μm))])
        )
        sm = SolidModel("slabs_unbounded"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            stats = render_slabs!(sm, sheets, Dict("block" => block), block)
            @test stats.volumes == 1
            @test mass(sm, "block", 3) ≈ 20^2 * 10 rtol = 1e-9
            @test mass(sm, "outside", 2) ≈ 100 rtol = 1e-9
            @test volumes_bounded(only(entitytags(sm["outside", 2]))) == 0
            @test volumes_bounded(only(entitytags(sm["inside", 2]))) == 1
        finally
            gmsh.finalize()
        end
    end

    @testset "merges heights within the vertex merge tolerance" begin
        # 0.1 + 0.2 ≠ 0.3, so the top of `a` and the bottom of `b` are 5e-17 μm apart
        a = Prisms(0.0μm, 0.3μm, [square(10μm)])
        b = Prisms(0.1μm + 0.2μm, 1.0μm, [square(4μm)])
        sheets = Dict("top" => (0.1μm + 0.2μm, [square(4μm)]))
        sm = SolidModel("slabs_merged_heights"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            stats = render_slabs!(sm, sheets, Dict("a" => a, "b" => b), union_prisms(a, b))
            @test stats.slabs == 2
            @test mass(sm, "a", 3) ≈ 100 * 0.3 rtol = 1e-9
            @test mass(sm, "b", 3) ≈ 16 * 0.7 rtol = 1e-9
            # The sheet is the face between `a` and `b`
            @test volumes_bounded(only(entitytags(sm["top", 2]))) == 2
            test_conformal()
        finally
            gmsh.finalize()
        end
    end

    @testset "exterior boundary bounds volumes" begin
        # A void through the block, with a sheet over its bottom in the domain's boundary
        domain = Prisms(0.0μm, 10.0μm, [square(20μm)])
        hole = Prisms(0.0μm, 10.0μm, [square(4μm)])
        sheets = Dict("pad" => (0.0μm, [square(4μm)]))
        sm = SolidModel("slabs_exterior"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_slabs!(
                sm,
                sheets,
                Dict("hole" => hole),
                domain;
                groups=Dict("block" => l -> !("hole" in l)),
                boundaries=Dict("hole_surface" => l -> "hole" in l),
                exterior_boundary="exterior"
            )
            @test mass(sm, "block", 3) ≈ (400 - 16) * 10 rtol = 1e-9
            exterior = entitytags(sm["exterior", 2])
            @test !(only(entitytags(sm["pad", 2])) in exterior)
            @test mass(sm, "exterior", 2) ≈ 2 * (400 - 16) + 4 * 20 * 10 rtol = 1e-9
            @test all(t -> volumes_bounded(t) == 1, exterior)
            # and so does the boundary of the void: its walls, not its ends
            @test length(entitytags(sm["hole_surface", 2])) == 4
            @test mass(sm, "hole_surface", 2) ≈ 4 * 4 * 10 rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    @testset "overlapping groups" begin
        # Two 3D groups overlapping in a 10 × 20 × 10 block, which is one volume in both
        a = Prisms(0.0μm, 10.0μm, [square(20μm, Point(-5μm, 0μm))])
        b = Prisms(0.0μm, 10.0μm, [square(20μm, Point(5μm, 0μm))])
        # Two sheets on the top overlapping in a 4 × 8 rectangle, which is one face in both
        sheets = Dict(
            "p" => (10.0μm, [square(8μm, Point(-2μm, 0μm))]),
            "q" => (10.0μm, [square(8μm, Point(2μm, 0μm))])
        )
        sm = SolidModel("slabs_overlapping"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            stats = render_slabs!(sm, sheets, Dict("a" => a, "b" => b), union_prisms(a, b))
            @test stats.volumes == 3
            @test mass(sm, "a", 3) ≈ 20^2 * 10 rtol = 1e-9
            @test mass(sm, "b", 3) ≈ 20^2 * 10 rtol = 1e-9
            shared = intersect(entitytags(sm["a", 3]), entitytags(sm["b", 3]))
            @test occ.getMass(3, only(shared)) ≈ 10 * 20 * 10 rtol = 1e-9
            @test mass(sm, "p", 2) ≈ 64 rtol = 1e-9
            @test mass(sm, "q", 2) ≈ 64 rtol = 1e-9
            shared = intersect(entitytags(sm["p", 2]), entitytags(sm["q", 2]))
            @test occ.getMass(2, only(shared)) ≈ 32 rtol = 1e-9
            test_conformal()
        finally
            gmsh.finalize()
        end
        # A group of both is one volume, without walls inside it
        sm = SolidModel("slabs_merged_pieces"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            groups = Dict("ab" => l -> !isempty(l))
            stats = render_slabs!(
                sm,
                Dict(),
                Dict("a" => a, "b" => b),
                union_prisms(a, b);
                groups
            )
            @test stats.volumes == 1
            @test stats.walls == 4
            @test mass(sm, "ab", 3) ≈ 30 * 20 * 10 rtol = 1e-9
            test_conformal()
        finally
            gmsh.finalize()
        end
        # Overlapping regions of one `Prisms` are unioned
        p = Prisms(0.0μm, 10.0μm, [square(20μm), square(10μm)])
        sm = SolidModel("slabs_overlapping_regions"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            stats = render_slabs!(sm, Dict(), Dict("p" => p), p)
            @test stats.volumes == 1
            @test mass(sm, "p", 3) ≈ 20^2 * 10 rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    @testset "Prisms" begin
        T = typeof(1.0μm)
        a = Prisms(10.0μm, 0.0μm, [square(10μm)])
        b = Prisms(5.0μm, 20.0μm, [square(4μm)])
        @test a.z == [0.0μm, 10.0μm]
        u = union_prisms(a, b)
        @test u.z == [0.0μm, 5.0μm, 10.0μm, 20.0μm]
        @test [total(area, s) for s in u.sections] ≈ [100, 100, 16]
        @test total(area, section_at(u, 10.0μm)) ≈ 100
        @test total(area, section_at(u, 15.0μm)) ≈ 16
        @test isempty(section_at(u, 25.0μm))
        @test isempty(section_at(u, 20.001μm))
        @test total(area, section_at(u, 20.001μm; atol=0.002μm)) ≈ 16
        # Overlapping regions are unioned
        overlapping = Prisms(0.0μm, 1.0μm, [square(2μm), square(1μm)])
        @test total(area, only(overlapping.sections)) ≈ 4
        @test_throws ArgumentError Prisms(1.0μm, 1.0μm, [square(1μm)])
        @test_throws ArgumentError Prisms{T}([1.0μm, 0.0μm], [[square(1μm)]])
        @test_throws ArgumentError Prisms{T}([0.0μm], [[square(1μm)]])
    end

    @testset "prerender ops on 3D groups" begin
        Group3D = SchematicDrivenLayout._Group3D
        groups() = Dict{Tuple{String, Int}, Any}(
            ("a", 3) => Group3D("a"),
            ("b", 3) => Group3D("b"),
            ("c", 2) => Any[centered(Rectangle(4μm, 4μm))]
        )
        # Whether group `g` contains the piece in the extrusions `labels`
        has(g, labels...) = SchematicDrivenLayout._contains(g, collect(labels))
        u = combine_groups(groups(), ["a", "b"], 3)
        @test has(u, "a") && has(u, "b") && !has(u)
        @test has(combine_groups(groups(), "a", 3), "a")
        d = SolidModels.exclude_groups(groups(), "a", ["b"], 3)
        @test has(d, "a") && !has(d, "a", "b") && !has(d, "b")
        # Precedence, as after the fragment pass of `render!`
        g = groups()
        for (dest, op, args) in SolidModels.apply_precedence([("b", 3), ("a", 3)])
            g[(dest, 3)] = op(g, args...)
        end
        @test has(g[("a", 3)], "a") && !has(g[("a", 3)], "a", "b")
        @test has(g[("b", 3)], "a", "b")
        # Missing groups are skipped, unless none of them is a group
        @test_logs (:info, r"\(x, 3\) is not a group") combine_groups(
            groups(),
            ["a", "x"],
            3
        )
        @test_logs (:error, r"\(x, 3\) is not a group") combine_groups(groups(), "x", 3)
        # A missing excluded group is skipped, and a missing group is an error
        @test_logs (:info, r"not a group") SolidModels.exclude_groups(groups(), "a", "x", 3)
        @test_logs (:error, r"not a group") SolidModels.exclude_groups(
            groups(),
            "x",
            "a",
            3
        )
        # An empty result is an empty 3D group
        empty_results = [
            (@test_logs (:error, r"not a group") combine_groups(groups(), "x", 3)),
            (@test_logs (:error, r"not a group") SolidModels.exclude_groups(
                groups(),
                "x",
                "a",
                3
            )),
            SolidModels.exclude_groups(
                merge(groups(), Dict(("e", 3) => Group3D([], []))),
                "e",
                "a",
                3
            )
        ]
        @test all(g -> g isa Group3D && isempty(g), empty_results)
        # The groups and dimensions must be 3D: a 2D group of that name is not a 3D group
        @test_logs (:info, r"\(c, 3\) is not a group") combine_groups(
            groups(),
            ["a", "c"],
            3
        )
        @test_logs (:info, r"\(c, 3\)") SolidModels.exclude_groups(groups(), "a", "c", 3)
        @test_throws ArgumentError combine_groups(groups(), "a", 2)
        @test_throws ArgumentError SolidModels.exclude_groups(groups(), "a", "b", 2)
        # and the 2D operations don't take 3D groups
        @test_logs (:info, r"\(a, 2\) is not a group") union_geom2d!(groups(), "a", "c")
        @test_throws ArgumentError difference_geom2d!(groups(), "a", "b", 3, 3)
        # A 2D and a 3D group may have the same name, and each operation reads its own
        g = merge(groups(), Dict(("a", 2) => Any[centered(Rectangle(2μm, 2μm))]))
        @test only(union_geom2d!(g, "a")) isa CurvilinearRegion
        @test has(combine_groups(g, "a", 3), "a")
        # The boundary of a 3D group is a 2D group, of the pieces of that 3D group
        Boundary = SchematicDrivenLayout._Boundary
        b = SolidModels.get_boundary(groups(), "a", 3; oriented=false)
        @test b isa Boundary && has(b.group, "a") && !has(b.group, "b")
        # A missing group has no boundary
        missing_boundary =
            @test_logs (:info, r"\(x, 3\) is not a group") SolidModels.get_boundary(
                groups(),
                "x",
                3
            )
        @test isempty(missing_boundary.group)
        # Only of a 3D group, as a whole
        @test_throws r"boundary of 3D groups" SolidModels.get_boundary(groups(), "c")
        @test_throws r"combined=false" SolidModels.get_boundary(
            groups(),
            "a",
            3;
            combined=false
        )
        @test_throws r"direction=\"Z\"" SolidModels.get_boundary(
            groups(),
            "a",
            3;
            direction="Z"
        )
        # and the operations on regions in a plane don't take it
        g = merge(groups(), Dict(("s", 2) => b))
        @test_throws r"boundary of a 3D group" union_geom2d!(g, ["c", "s"], 2)
        @test_throws r"boundary of a 3D group" difference_geom2d!(g, "c", "s")
        @test_throws r"boundary of a 3D group" SolidModels.extrude_z!(g, "s", 1μm)
    end

    @testset "precedence" begin
        # The substrate takes precedence over the vacuum, which is the whole box
        ops = vcat(
            metal_ops,
            [
                ("substrate", combine_groups, ("chip_area_extrusion", 3)),
                ("vacuum", combine_groups, ("simulated_area_extrusion", 3)),
                SolidModels.apply_precedence([("substrate", 3), ("vacuum", 3)])...
            ]
        )
        sm = SolidModel("slabs_precedence"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            render_conformal!(sm, slab_schematic(), slab_target(ops))
            @test length(entitytags(sm["substrate", 3])) == 1
            @test length(entitytags(sm["vacuum", 3])) == 3
            @test mass(sm, "substrate", 3) ≈ V_substrate rtol = 1e-9
            @test mass(sm, "vacuum", 3) ≈ V_box - V_substrate rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    @testset "extrudes a group from each of its planes" begin
        # A layer that isn't levelwise, on both chips of a flipchip
        flipchip = ProcessTechnology(
            (;),
            (;
                chip_thicknesses=[100μm, 100μm],
                flipchip_gaps=[80μm],
                thickness=(; chip_area=50μm)
            )
        )
        cs = CoordinateSystem("two_planes")
        place!(cs, square(10μm), SemanticMeta(:chip_area; level=1))
        place!(cs, square(10μm), SemanticMeta(:chip_area; level=2))
        place!(cs, square(4μm), SemanticMeta(:port; level=1))
        # A layer with no thickness on both chips, which only `extrude_z!` extrudes
        place!(cs, square(4μm), SemanticMeta(:metal_negative; level=1))
        place!(cs, square(4μm), SemanticMeta(:metal_negative; level=2))
        sm = SolidModel("slabs_two_planes"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            target = SolidModelTarget(
                flipchip;
                retained_physical_groups=[("chip_area_extrusion", 3)]
            )
            render_conformal!(sm, schematic_of(cs), target)
            @test length(entitytags(sm["chip_area_extrusion", 3])) == 2
            @test mass(sm, "chip_area_extrusion", 3) ≈ 2 * 10^2 * 50 rtol = 1e-9
            # So does `extrude_z!` as a prerender operation
            sm = SolidModel("slabs_two_planes_op"; overwrite=true)
            target = SolidModelTarget(
                flipchip;
                prerender_ops=[("chip_up", SolidModels.extrude_z!, ("chip_area", 50μm))],
                retained_physical_groups=[("chip_up", 3)]
            )
            render_conformal!(sm, schematic_of(cs), target)
            @test length(entitytags(sm["chip_up", 3])) == 2
            @test mass(sm, "chip_up", 3) ≈ 2 * 10^2 * 50 rtol = 1e-9
            sm = SolidModel("slabs_two_planes_no_thickness"; overwrite=true)
            target = SolidModelTarget(
                flipchip;
                prerender_ops=[("neg_up", SolidModels.extrude_z!, ("metal_negative", 1μm))],
                retained_physical_groups=[("neg_up", 3)]
            )
            render_conformal!(sm, schematic_of(cs), target)
            @test length(entitytags(sm["neg_up", 3])) == 2
            @test mass(sm, "neg_up", 3) ≈ 2 * 4^2 * 1 rtol = 1e-9
            # The 2D render of another group doesn't extrude it
            sm = SolidModel("slabs_two_planes_2d"; overwrite=true)
            target = SolidModelTarget(flipchip; retained_physical_groups=[("port", 2)])
            render_conformal!(sm, schematic_of(cs), target)
            @test mass(sm, "port", 2) ≈ 16 rtol = 1e-9
        finally
            gmsh.finalize()
        end
    end

    @testset "errors" begin
        # Bounding layers with nothing to extrude bound no volume
        cs = CoordinateSystem("no_domain")
        place!(cs, Circle(Point(0.0μm, 0.0μm), 100μm), :chip_area)
        sm = SolidModel("slabs_no_domain"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        try
            @test_throws r"bounding layers" render_conformal!(
                sm,
                schematic_of(cs),
                slab_target(volume_ops[1:1])
            )
            # also where only 2D groups are emitted, which they would clip
            @test_throws r"bounding layers" render_conformal!(
                sm,
                schematic_of(cs),
                slab_target([]; retained_physical_groups=[("chip_area", 2)])
            )
            # A part of the domain in no group and no other extrusion isn't a void: here no
            # operation forms the vacuum
            @test_throws r"in simulated_area_extrusion, is in no group" render_conformal!(
                sm,
                slab_schematic(),
                slab_target(vcat(metal_ops, volume_ops[1:1]))
            )
        finally
            gmsh.finalize()
        end
    end
end
