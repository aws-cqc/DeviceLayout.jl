@testitem "SolidModels" setup = [CommonTestSetup, QuietGmshSetup] begin
    import DeviceLayout.SolidModels.STP_UNIT
    pa = Path(0nm, 0nm)
    turn!(pa, -90°, 50μm, Paths.SimpleTrace(10μm))
    seg = pa[1].seg
    off_seg = Paths.offset(seg, 5μm)
    @test Paths.arclength(off_seg) ≈ Paths.arclength(seg) + (pi / 2) * 5μm
    @test iszero(Paths.offset(off_seg, -5μm).offset)
    turn!(pa, 90°, 50μm)
    simplify!(pa)
    comp_seg = pa[1].seg
    comp_off_seg = Paths.offset(comp_seg, 5μm)
    bspline!(pa, [Point(3mm, 3mm)], -90°, Paths.TaperTrace(10μm, 30μm))
    b_gen_off_seg = Paths.offset(pa[end].seg, t -> Paths.extent(pa[end].sty, t))

    @testset "BSpline approximations" begin
        # Approximate circular arc
        b = Paths.bspline_approximation(seg)
        @test pathlength(b) ≈ pathlength(seg) atol = 1nm
        ts = (0:0.01:1) * pathlength(b)
        ps = b.(ts)
        err = abs.(Paths.norm.(ps .- Point(0μm, -50μm)) .- 50μm)
        @test maximum(err) < 1nm

        # Approximate compound right+left turns
        b2 = Paths.bspline_approximation(comp_seg)
        @test pathlength(b2) ≈ pathlength(comp_seg) atol = 1nm

        # Approximate offset curves
        b3 = Paths.bspline_approximation(off_seg)
        @test pathlength(b3) ≈ (5μm * pi / 2 + pathlength(seg)) atol = 1nm
        @test sum(Paths.arclength.(Paths.offset.(b.segments, 5μm))) ≈ pathlength(b3) atol =
            1nm
        b4 = Paths.bspline_approximation(comp_off_seg)
        @test pathlength(b4) ≈ pathlength(comp_seg) atol = 1nm
        @test b4(pathlength(b3)) ≈ Point(55μm, -50μm) atol = 0.01nm

        # Reverse offset should get the original curve (two 50μm arcs)
        b5 = Paths.bspline_approximation.(Paths.offset.(b4.segments, -5μm))
        centers = (Point(0μm, -50μm), Point(100μm, -50μm))
        for b in b5, s in range(zero(pathlength(b)), pathlength(b), length=51)
            @test minimum(c -> abs(Paths.norm(b(s) - c) - 50μm), centers) < 1nm
        end

        # General offset of bspline
        b6 = Paths.bspline_approximation(b_gen_off_seg)
        @test pathlength(b6) ≈ Paths.arclength(b_gen_off_seg) atol = 1nm
    end

    # Integration test
    # Render CS with CPW path and attached rectangle on different layers
    # Map layers to different z values
    # Extrude layers by +/- 10μm
    # Create Boolean union of 2 layers resulting in single volume
    # (Because extruded rectangle connects the two CPW gap extrusions)
    cs = CoordinateSystem("test", nm)
    cs2 = CoordinateSystem("attachment", nm)
    place!(cs2, centered(Rectangle(20μm, 12μm)), :l1)
    pa = Path(-0.5mm, 0nm)
    straight!(pa, 500μm, Paths.SimpleCPW(10μm, 6μm))
    turn!(pa, 180°, 50μm)
    straight!(pa, 500μm)
    attach!(pa, sref(cs2), 20μm)
    turn!(pa, -180°, 50μm)
    straight!(pa, 500μm, Paths.TaperCPW(10μm, 6μm, 2μm, 1μm))
    place!(cs, pa, SemanticMeta(:l2))

    uni1tag = 1000
    postrender_ops = [
        ("ext1", SolidModels.extrude_z!, (:l1, 5μm)),
        (
            "l2",
            SolidModels.union_geom!,
            ("l2", "l2"),
            :remove_tool => true,
            :remove_object => true
        ),
        ("ext2", SolidModels.extrude_z!, (:l2, 50μm)),
        (
            "uni1",
            SolidModels.union_geom!,
            ("ext1", "ext2", 3, 3),
            :tag => uni1tag # Set tag explicitly — works as long as union is one entity,
        )
    ]
    zmap = (m) -> (layer(m) == :l1 ? 5μm : 0μm)

    sm = SolidModel("test"; overwrite=true)
    render!(sm, cs, zmap=zmap, postrender_ops=postrender_ops)
    @test length(SolidModels.entitytags(sm["uni1", 3])) == 5 # Boolean fragments of volume
    @test all(
        isapprox.(
            SolidModels.bounds3d(sm["ext1", 3]),
            ustrip.(STP_UNIT, (-30μm, 94μm, 5μm, -10μm, 106μm, 10μm)),
            atol=1e-6
        )
    )
    # Below will not work without native curves because discretization doesn't have far right point
    @test all(
        isapprox.(
            SolidModels.bounds3d(sm["uni1", 3]),
            ustrip.(STP_UNIT, (-561μm, -11μm, 0μm, 61μm, 211μm, 50μm)),
            atol=1e-6 # If discretized, the right boundary is < 61 (atol ~1e-4)
        )
    )
    @test_nowarn SolidModels.gmsh.model.mesh.generate(3) # Should run without error

    # Try native kernel
    smg = SolidModel("test", SolidModels.GmshNative(); overwrite=true)
    render!(smg, cs, zmap=zmap, postrender_ops=postrender_ops[[1, 3]]) # skip union operations
    @test all(
        isapprox.(
            SolidModels.bounds3d(smg["ext1", 3]),
            ustrip.(STP_UNIT, (-30μm, 94μm, 5μm, -10μm, 106μm, 10μm)),
            atol=1e-6
        )
    )

    # rtol must reach GmshNative's curve-flattening path.
    @testset "GmshNative honors rtol" begin
        gmsh_turn_points(rtol) = begin
            cs_t = CoordinateSystem("rtol_t", nm)
            pa_t = Path(0.0nm, 0.0nm)
            turn!(pa_t, 90°, 500.0μm, Paths.SimpleTrace(10.0μm))
            place!(cs_t, pa_t, SemanticMeta(:l1))
            sm_t = SolidModel("rtol_t", SolidModels.GmshNative(); overwrite=true)
            if isnothing(rtol)
                render!(sm_t, cs_t, zmap=(_) -> 0.0μm)
            else
                render!(sm_t, cs_t, zmap=(_) -> 0.0μm, rtol=rtol)
            end
            return length(SolidModels.gmsh.model.getEntities(0)) # count points (dim-0 entities)
        end
        @test gmsh_turn_points(0.1) < gmsh_turn_points(nothing)
    end

    # Try BSpline approximations
    cs = CoordinateSystem("test", nm)
    pa = Path(-0.5mm, 0nm)
    straight!(pa, 500μm, Paths.SimpleCPW(10μm, 6μm))
    turn!(pa, 180°, 50μm, Paths.TaperCPW(10μm, 6μm, 2μm, 1μm))
    bspline!(
        pa,
        [Point(-0.5mm, 0.2mm), Point(-0.5mm, 0.0mm)],
        0,
        Paths.TaperCPW(2μm, 1μm, 10μm, 6μm)
    )
    place!(cs, pa, SemanticMeta(:l1))
    sm = SolidModel("test"; overwrite=true)
    zmap = (m) -> (layer(m) == :l1 ? 25μm : 0μm)
    render!(sm, cs, zmap=zmap)
    # Compare the bounds of the 3D model's curves with the discretized version from cs.
    # (`bounds3d` is looser: OCC's box for a spline encloses its control points.)
    xy = mapreduce(vcat, SolidModels.gmsh.model.getEntities(1)) do (_, c)
        lo, hi = SolidModels.gmsh.model.getParametrizationBounds(1, c)
        v = SolidModels.gmsh.model.getValue(1, c, collect(range(lo[1], hi[1], length=1001)))
        return [v[1:3:end] v[2:3:end]]
    end
    x0, y0 = minimum(xy, dims=1)
    x1, y1 = maximum(xy, dims=1)
    x0d, y0d = bounds(cs).ll.x, bounds(cs).ll.y
    x1d, y1d = bounds(cs).ur.x, bounds(cs).ur.y
    @test all(
        isapprox.([x0, y0, x1, y1], ustrip.(STP_UNIT, [x0d, y0d, x1d, y1d]), atol=2e-3)
    )
    n_bnd = length(SolidModels.get_boundary(sm["l1", 2]))
    # Try BSpline approximation with fewer points
    sm = SolidModel("test"; overwrite=true)
    render!(sm, cs, zmap=zmap, atol=100.0nm)
    @test length(SolidModels.get_boundary(sm["l1", 2])) < n_bnd

    # Try rounded polygon
    cs = CoordinateSystem("test", nm)
    rc = Polygons.Rounded(0.5μm)(simple_cross(2μm, 7μm))
    sm = SolidModel("test"; overwrite=true)
    place!(cs, rc, :test)
    render!(sm, cs)
    curves = SolidModels.to_primitives(sm, rc).exterior.curves
    @test all(getproperty.(curves, :α)[1:3:end] .== -90°)
    @test all(getproperty.(curves, :α)[2:3:end] .== 90°)

    cs = CoordinateSystem("test", nm)
    sc = simple_cross(2μm, 7μm)
    pcorner = points(sc)
    xmin = minimum(getindex.(pcorner, 1))
    xmax = maximum(getindex.(pcorner, 1))
    ymin = minimum(getindex.(pcorner, 2))
    ymax = maximum(getindex.(pcorner, 2))
    # Find the coordinates of all points which have at least one coordinate at one of these limits
    pp = filter(c -> c[1] ≈ xmin || c[1] ≈ xmax || c[2] ≈ ymin || c[2] ≈ ymax, pcorner)
    rs = RelativeRounded(0.25; inverse_selection=true, p0=pp, selection_tolerance=1nm)
    rsc = rs(union2d([sc]))
    prim = SolidModels.to_primitives(sm, rsc)

    sty_points = points(prim[1])
    @test all(x ∈ sty_points for x ∈ pp) # Excluded points should be there
    @test all(x ∉ sty_points for x ∈ setdiff(points(sc), pp)) # All non-excluded shouldn't be

    sm = SolidModel("test"; overwrite=true)
    place!(cs, rsc, :test)
    @test_nowarn render!(sm, cs)

    # Other Path primitives (trace and CPWOpenTermination)
    cs = CoordinateSystem("test", nm)
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.SimpleTrace(10.0μm))
    straight!(pa, 100μm, Paths.TaperTrace(10μm, 5μm))
    straight!(pa, 10μm, Paths.SimpleCPW(5μm, 2μm))
    terminate!(pa; rounding=2.5μm)

    place!(cs, pa, SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    render!(sm, cs)
    x0, y0, z0, x1, y1, z1 = SolidModels.bounds3d(sm["test", 2])
    # Compare 3D model bounds with cs bounds
    x0d, y0d = bounds(cs).ll.x, bounds(cs).ll.y
    x1d, y1d = bounds(cs).ur.x, bounds(cs).ur.y
    @test all(
        isapprox.([x0, y0, x1, y1], ustrip.(STP_UNIT, [x0d, y0d, x1d, y1d]), atol=1e-6)
    )

    # Termination on curve is still drawn with circular arcs
    cs = CoordinateSystem("test", nm)
    pa = Path(0nm, 0nm)
    turn!(pa, 90°, 10μm, Paths.SimpleCPW(5μm, 2μm))
    terminate!(pa; rounding=2.5μm)
    place!(cs, pa, SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    render!(sm, cs)
    @test length(SolidModels.gmsh.model.occ.getEntities(0)) < 20 # would be >100 points if discretized

    # Compound segment/style
    cs = CoordinateSystem("test", nm)
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.SimpleTrace(10.0μm))
    straight!(pa, 100μm, Paths.TaperTrace(10μm, 5μm))
    straight!(pa, 10μm, Paths.SimpleCPW(5μm, 2μm))
    simplify!(pa)

    place!(cs, pa, SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    render!(sm, cs)
    x0, y0, z0, x1, y1, z1 = SolidModels.bounds3d(sm["test", 2])
    # Compare 3D model bounds with cs bounds
    x0d, y0d = bounds(cs).ll.x, bounds(cs).ll.y
    x1d, y1d = bounds(cs).ur.x, bounds(cs).ur.y
    @test all(
        isapprox.([x0, y0, x1, y1], ustrip.(STP_UNIT, [x0d, y0d, x1d, y1d]), atol=1e-6)
    )
    sm["test_bdy"] = SolidModels.get_boundary(sm["test", 2])
    sm["test_bdy_xmin"] =
        SolidModels.get_boundary(sm["test", 2]; direction="X", position="min")
    sm["test_bdy_xmax"] =
        SolidModels.get_boundary(sm["test", 2]; direction="X", position="max")
    sm["test_bdy_ymin"] =
        SolidModels.get_boundary(sm["test", 2]; direction="Y", position="min")
    sm["test_bdy_ymax"] =
        SolidModels.get_boundary(sm["test", 2]; direction="Y", position="max")
    sm["test_bdy_zmin"] =
        SolidModels.get_boundary(sm["test", 2]; direction="Z", position="min")
    sm["test_bdy_zmax"] =
        SolidModels.get_boundary(sm["test", 2]; direction="Z", position="max")

    @test isempty(
        @test_logs (
            :info,
            "get_boundary(sm, test, 3): (test, 3) is not a physical group, thus has no boundary."
        ) SolidModels.get_boundary(sm, "test", 3)
    )
    @test isempty(
        @test_logs (
            :info,
            "get_boundary(sm, Physical Group test of dimension 2 with 4 entities): direction a is not all, X, Y, or Z, thus has no boundary."
        ) SolidModels.get_boundary(sm["test", 2]; direction="a", position="min")
    )
    @test isempty(
        @test_logs (
            :info,
            "get_boundary(sm, Physical Group test of dimension 2 with 4 entities): position no is not all, min, or max, thus has no boundary."
        ) SolidModels.get_boundary(sm["test", 2]; direction="X", position="no")
    )

    SolidModels.remove_group!(sm, "test", 2; recursive=false, remove_entities=false)
    @test !SolidModels.hasgroup(sm, "test", 2)
    @test !isempty(SolidModels.dimtags(sm["test_bdy", 1]))
    @test !isempty(SolidModels.dimtags(sm["test_bdy_xmin", 1]))
    @test !isempty(SolidModels.dimtags(sm["test_bdy_xmax", 1]))
    @test !isempty(SolidModels.dimtags(sm["test_bdy_ymin", 1]))
    @test !isempty(SolidModels.dimtags(sm["test_bdy_ymax", 1]))
    @test !isempty(SolidModels.dimtags(sm["test_bdy_zmin", 1]))
    @test !isempty(SolidModels.dimtags(sm["test_bdy_zmax", 1]))

    @test SolidModels.dimtags(get(sm, "foo", 2, sm["test_bdy", 1])) ==
          SolidModels.dimtags(sm["test_bdy", 1])
    @test isempty(
        @test_logs (
            :info,
            "remove_group!(sm, foo, 3; recursive=true, remove_entities=false): (foo, 3) is not a physical group."
        ) SolidModels.remove_group!(sm, "foo", 3; remove_entities=false)
    )
    @test isempty(
        @test_logs (
            :error,
            "union_geom!(sm, foo, bar, 2, 2): (foo, 2) and (bar, 2) are not physical groups."
        ) SolidModels.union_geom!(sm, "foo", "bar")
    )
    @test isempty(
        @test_logs (
            :error,
            "intersect_geom!(sm, foo, bar, 2, 2): (foo, 2) is not a physical group."
        ) SolidModels.intersect_geom!(sm, "foo", "bar")
    )
    @test isempty(
        @test_logs (
            :error,
            "difference_geom!(sm, foo, bar, 2, 2): (foo, 2) is not a physical group."
        ) SolidModels.difference_geom!(sm, "foo", "bar")
    )
    @test isempty(
        @test_logs (
            :error,
            "fragment_geom!(sm, foo, bar, 2, 2): (foo, 2) and (bar, 2) are not physical groups."
        ) SolidModels.fragment_geom!(sm, "foo", "bar")
    )
    @test isempty(
        @test_logs (
            :info,
            "extrude_z!(sm, foo, 3 μm, 2): (foo, 2) is not a physical group."
        ) SolidModels.extrude_z!(sm, "foo", 3μm)
    )
    @test isempty(
        @test_logs (
            :error,
            "translate!(sm, foo, 3 μm, 2 μm, 1 μm, 2; copy=true): (foo, 2) is not a physical group."
        ) SolidModels.translate!(sm, "foo", 3μm, 2μm, 1μm)
    )
    @test isempty(
        @test_logs (
            :error,
            "revolve!(sm, foo, 2, (3 μm, 2 μm, 1 μm, 3 μm, 2 μm, 1 μm, 5.0)): (foo, 2) is not a physical group."
        ) SolidModels.revolve!(sm, "foo", 2, 3μm, 2μm, 1μm, 3μm, 2μm, 1μm, 5.0)
    )

    @test !isempty(
        @test_logs (
            :info,
            "union_geom!(sm, test_bdy, bar, 1, 2): (bar, 2) is not a physical group, using only (test_bdy, 1)."
        ) SolidModels.union_geom!(sm, "test_bdy", "bar", 1, 2, remove_tool=true)
    )
    @test SolidModels.hasgroup(sm, "test_bdy", 1)
    @test (@test_logs (
        :info,
        "fragment_geom!(sm, test_bdy, bar, 1, 2): (bar, 2) is not a physical group, using only (test_bdy, 1)."
    ) SolidModels.fragment_geom!(sm, "test_bdy", "bar", 1, 2, remove_tool=true)) ==
          SolidModels.fragment_geom!(sm, "test_bdy", "test_bdy", 1, 1)
    @test SolidModels.hasgroup(sm, "test_bdy", 1)
    @test (@test_logs (
        :info,
        "difference_geom!(sm, test_bdy, bar, 1, 2): (bar, 2) is not a physical group, using only (test_bdy, 1)."
    ) SolidModels.difference_geom!(sm, "test_bdy", "bar", 1, 2, remove_tool=true)) ==
          SolidModels.dimtags(sm["test_bdy", 1])
    @test SolidModels.hasgroup(sm, "test_bdy", 1)

    @test !isempty(
        @test_logs (
            :info,
            "union_geom!(sm, bar, test_bdy, 2, 1): (bar, 2) is not a physical group, using only (test_bdy, 1)."
        ) SolidModels.union_geom!(sm, "bar", "test_bdy", 2, 1, remove_object=true)
    )
    @test SolidModels.hasgroup(sm, "test_bdy", 1)

    @test (@test_logs (
        :info,
        "fragment_geom!(sm, bar, test_bdy, 2, 1): (bar, 2) is not a physical group, using only (test_bdy, 1)."
    ) SolidModels.fragment_geom!(sm, "bar", "test_bdy", 2, 1, remove_object=true)) ==
          SolidModels.fragment_geom!(sm, "test_bdy", "test_bdy", 1, 1)
    @test SolidModels.hasgroup(sm, "test_bdy", 1)

    @testset "Revolve unit handling" begin
        function revolved_bounds(name, point, axis)
            cs_r = CoordinateSystem(name, nm)
            place!(cs_r, Rectangle(10μm, 5μm) + Point(20μm, 10μm), SemanticMeta(:surface))
            sm_r = SolidModel(name; overwrite=true)
            render!(sm_r, cs_r; skip_postrender=true)
            result = SolidModels.revolve!(sm_r["surface", 2], point..., axis..., π / 3)
            @test count(dt -> first(dt) == 3, result) == 1
            SolidModels._synchronize!(sm_r)
            return SolidModels.bounds3d(filter(dt -> first(dt) == 3, result))
        end

        unitful_bounds =
            revolved_bounds("revolve_unitful", (0.001mm, 2μm, 3000nm), (1mm, 1μm, 1nm))
        unitless_bounds = revolved_bounds("revolve_unitless", (1, 2, 3), (1, 1e-3, 1e-6))
        @test all(isapprox.(unitful_bounds, unitless_bounds))
    end

    # The collection-accepting forms of `dimtags` and `remove_group!` return a flat dimtag vector
    @testset "Collection forms return flat dimtags" begin
        cs_c = CoordinateSystem("collections", nm)
        place!(cs_c, Rectangle(10μm, 10μm), SemanticMeta(:a))
        place!(cs_c, Rectangle(4μm, 4μm) + Point(20μm, 0μm), SemanticMeta(:b))

        # dimtags
        sm_c = SolidModel("collections"; overwrite=true)
        render!(sm_c, cs_c; skip_postrender=true)
        ga, gb = sm_c["a", 2], sm_c["b", 2]
        @test !isempty(SolidModels.dimtags(ga))
        @test !isempty(SolidModels.dimtags(gb))
        @test SolidModels.dimtags([ga, gb]) ==
              vcat(SolidModels.dimtags(ga), SolidModels.dimtags(gb))
        @test eltype(SolidModels.dimtags([ga, gb])) <: Tuple
        @test isempty(SolidModels.dimtags(typeof(ga)[]))
        @test eltype(SolidModels.dimtags(typeof(ga)[])) <: Tuple

        # remove_group!
        @test isempty(SolidModels.remove_group!(sm_c, ["a", "b"], 2; remove_entities=false))
        @test eltype(SolidModels.remove_group!(sm_c, String[], 2; remove_entities=false)) <:
              Tuple
        @test !SolidModels.hasgroup(sm_c, "a", 2)
        @test !SolidModels.hasgroup(sm_c, "b", 2)

        # ...and through the postrender protocol
        sm_v = SolidModel("collections_vec"; overwrite=true)
        @test_nowarn render!(
            sm_v,
            cs_c;
            postrender_ops=[("gone", SolidModels.remove_group!, (["a", "b"], 2))]
        )
        @test !SolidModels.hasgroup(sm_v, "a", 2)
        @test !SolidModels.hasgroup(sm_v, "b", 2)

        # scalar control
        sm_s = SolidModel("collections_scalar"; overwrite=true)
        @test_nowarn render!(
            sm_s,
            cs_c;
            postrender_ops=[("gone", SolidModels.remove_group!, ("a", 2))]
        )
        @test !SolidModels.hasgroup(sm_s, "a", 2)
        @test SolidModels.hasgroup(sm_s, "b", 2)
    end

    # Simple keyhole polygon - one square from another
    r1 = difference2d(centered(Rectangle(4μm, 4μm)), centered(Rectangle(3μm, 3μm)))
    r2 = difference2d(centered(Rectangle(2μm, 2μm)), centered(Rectangle(1μm, 1μm)))
    u = difference2d(r1, r2)
    cs = CoordinateSystem("test", nm)
    place!(cs, u, SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)

    # Compound keyhole polygons - lattice of squares
    r1 = centered(Rectangle(12μm, 12μm))
    r2 = centered(Rectangle(4μm, 4μm))
    r3 = centered(Rectangle(2μm, 2μm))
    r4 = centered(Rectangle(1μm, 1μm))
    δ = 3μm

    cc = [r2 + Point(+δ, +δ); r2 + Point(-δ, +δ); r2 + Point(+δ, -δ); r2 + Point(-δ, -δ)]
    u = difference2d(r1, cc)

    ss = difference2d(r3, r4)
    cc2 = [ss + Point(+δ, +δ); ss + Point(-δ, +δ); ss + Point(+δ, -δ); ss + Point(-δ, -δ)]
    u = union2d(u, cc2)
    cs = CoordinateSystem("test", nm)

    place!(cs, u, SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)
    @test SolidModels.hasgroup(sm, "test", 2)

    @test length(SolidModels.gmsh.model.get_entities(0)) == 12 * 4 + 4
    @test length(SolidModels.gmsh.model.get_entities(1)) == 12 * 4 + 4
    @test length(SolidModels.gmsh.model.get_entities(2)) == 5
    @test length(SolidModels.gmsh.model.get_entities(3)) == 0

    cs = CoordinateSystem("test", nm)

    prim = SolidModels.to_primitives(sm, u)
    @test length(SolidModels.to_primitives(sm, u)) == 5
    @test length(SolidModels.to_primitives(sm, Polygons.Rounded(0.25μm)(u))) == 5

    place!(cs, Polygons.Rounded(0.25μm)(u), SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)
    @test SolidModels.hasgroup(sm, "test", 2)

    # Each corner has start, end and center.
    @test length(SolidModels.gmsh.model.get_entities(0)) == (12 * 4 + 4) * 3
    # Each corner gets added as another edge.
    @test length(SolidModels.gmsh.model.get_entities(1)) == (12 * 4 + 4) * 2
    @test length(SolidModels.gmsh.model.get_entities(2)) == 5
    @test length(SolidModels.gmsh.model.get_entities(3)) == 0

    cs = CoordinateSystem("test", nm)
    selected_rounding = with_test_logger(
        log ->
            log.level == Logging.Warn &&
                occursin("Non-finite `selection_tolerance`", log.message)
    ) do
        return Polygons.Rounded(0.25μm, p0=points(r1)[[1, 3]])
    end
    place!(cs, selected_rounding(u), SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)
    @test SolidModels.hasgroup(sm, "test", 2)

    # Half of all corners are rounded.
    @test length(SolidModels.gmsh.model.get_entities(0)) == 2 * (12 * 4 + 4)
    # Each rounded corner adds an edge.
    @test length(SolidModels.gmsh.model.get_entities(1)) == 3 * (12 * 4 + 4) / 2
    @test length(SolidModels.gmsh.model.get_entities(2)) == 5
    @test length(SolidModels.gmsh.model.get_entities(3)) == 0

    ## Duplicated points
    rr1 = Polygons.Rounded(6μm)(r1) # half side length -> duplicates side midpoint
    rr2 = Polygons.Rounded(0μm)(r2) # zero rounding radius -> duplicates corners
    # Same shapes but in a clipped polygon
    r_cl = difference2d(r1, r2)
    d = StyleDict()
    d[r_cl[1, 1]] = Polygons.Rounded(6μm)
    d[r_cl[1, 1]] = Polygons.Rounded(0μm)
    rr_cl = styled(r_cl, d)
    # Polygon with explicit duplicate points at start and end
    p_dup = Polygon(
        Point(0μm, 0μm),
        Point(1μm, 0μm),
        Point(1μm, 1μm),
        Point(0μm, 1μm),
        Point(0μm, 0μm)
    )
    # Try them all
    cs = CoordinateSystem("test", nm)
    place!(cs, rr1, :test)
    place!(cs, rr2, :test)
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)
    @test_nowarn SolidModels.gmsh.model.mesh.generate(2)

    cs = CoordinateSystem("test", nm)
    place!(cs, rr_cl + Point(20μm, 0μm), :test)
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)
    @test_nowarn SolidModels.gmsh.model.mesh.generate(2)

    cs = CoordinateSystem("test", nm)
    place!(cs, p_dup - Point(20μm, 0μm), :test)
    place!(cs, p_dup - Point(21μm, 0μm), :test) # Add adjoining copy while we're here
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)
    @test_nowarn SolidModels.gmsh.model.mesh.generate(2)
    ##

    # Ellipse
    e = Ellipse(2 .* Point(2.0μm, 1.0μm), (2.0μm, 1.0μm), 45°)
    cs = CoordinateSystem("test", nm)
    place!(cs, e, SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    render!(sm, cs)
    @test SolidModels.to_primitives(sm, e) === e
    @test length(points(SolidModels.to_primitives(sm, e; Δθ=360° / 8))) == 8
    @test length(points(SolidModels.to_primitives(sm, e; Δθ=pi / 2))) == 4
    smg = SolidModel("test_gmsh_ellipse", SolidModels.GmshNative(); overwrite=true)
    @test SolidModels.to_primitives(smg, e) isa Polygon
    @test length(points(SolidModels.to_primitives(smg, e; Δθ=360° / 8))) == 8
    cs = CoordinateSystem("test_gmsh_ellipse", nm)
    place!(cs, e, SemanticMeta(:test))
    @test_nowarn render!(smg, cs)

    # CurvilinearPolygon
    # A basic, noncurved polygon
    pp = [Point(0.0μm, 0.0μm), Point(1.0μm, 0.0μm), Point(0.0μm, 1.0μm)]
    cp = CurvilinearPolygon(pp)
    cs = CoordinateSystem("abc", nm)
    place!(cs, cp, SemanticMeta(:test))

    # Add a turn instead of the hypotenuse
    cp = CurvilinearPolygon(pp, [Paths.Turn(90°, 1.0μm, α0=90°, p0=pp[2])], [2])
    place!(cs, cp, SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)
    prim1 = SolidModels.to_primitives(sm, cp)
    prim2 = SolidModels.to_primitives(
        sm,
        styled(
            Rectangle(1.0μm, 1.0μm),
            Rounded(1.0μm, p0=[Point(1.0μm, 1.0μm)], selection_tolerance=1nm)
        )
    )
    # Manually check the fields given Turn is mutable.
    function test_turn(x, y, op)
        return op(x.p0, y.p0) && op(x.α0, y.α0) && op(x.α, y.α) && op(x.r, y.r)
    end
    @test test_turn(prim1.exterior.curves[1], prim1.exterior.curves[1], isequal)
    @test length(prim1.exterior.curves) == length(prim2.exterior.curves)
    @test typeof(prim1) == typeof(prim2)

    # Apply a rotation
    t = RotationPi(0.5)
    place!(cs, t(cp), SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)

    # Example definition of a Pac-man shape for testing
    function Pacman(ϕ, radius)
        dy = radius * sin(ϕ)
        p = [
            Point(radius * cos(ϕ), -dy),
            Point(zero(radius), zero(radius)),
            Point(radius * cos(ϕ), dy)
        ]
        c = Paths.Turn(2 * (π - ϕ), radius, p0=p[end], α0=ϕ + π / 2)
        return CurvilinearPolygon(p, [c], [3])
    end

    # Render pacman, translated pacman, and a pacman with a rounded mouth
    cs = CoordinateSystem("abc", nm)
    cp = Pacman(π / 6, 1.0μm)
    place!(cs, cp, SemanticMeta(:test))
    cp2 = Translation(Point(5μm * cos(π / 6), 0.0μm))(cp)
    place!(cs, cp2, SemanticMeta(:test))
    sty = RelativeRounded(0.25)
    place!(
        cs,
        Translation(Point(5μm * cos(π / 6), 0.0μm))(styled(cp2, sty)),
        SemanticMeta(:test)
    )
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)

    cps = styled(cp, sty)
    pri = SolidModels.to_primitives(sm, cps)
    @test points(cp)[2] ≈ Point(0.0μm, 0.0μm)
    @test points(pri.exterior)[2] ≉ Point(0.0μm, 0.0μm) # the sharp point is removed

    # Recursively rounded style
    pp =
        [Point(0.0μm, 0.0μm), Point(1.0μm, 0.0μm), Point(1.0μm, 1.0μm), Point(0.0μm, 1.0μm)]
    poly = Polygon(pp)
    sty = [
        RelativeRounded(0.05, p0=[pp[1]], selection_tolerance=1nm),
        RelativeRounded(0.125, p0=[pp[2]], selection_tolerance=1nm),
        RelativeRounded(0.25, p0=[pp[3]], selection_tolerance=1nm),
        RelativeRounded(0.5, p0=[pp[4]], selection_tolerance=1nm)
    ]
    psty = styled(styled(styled(styled(poly, sty[1]), sty[2]), sty[3]), sty[4])
    pri = SolidModels.to_primitives(sm, psty)

    @test length(pri.exterior.p) == 8 # all corners became 2 points
    @test length(pri.exterior.curves) == 4 # each corner has a curve
    δx = Point(1.0μm, 0.0μm)
    δy = Point(0.0μm, 1.0μm)
    # The rounding length point compounds based on the sequence of application.
    @test pri.exterior.p[1] ≈ pp[1] + sty[1].rel_r * δy
    @test pri.exterior.p[2] ≈ pp[1] + sty[1].rel_r * δx
    @test pri.exterior.p[3] ≈ pp[2] - sty[2].rel_r * (1 - sty[1].rel_r) * δx
    @test pri.exterior.p[4] ≈ pp[2] + sty[2].rel_r * (1 - sty[1].rel_r) * δy
    @test pri.exterior.p[5] ≈
          pp[3] - sty[3].rel_r * (1 - sty[2].rel_r * (1 - sty[1].rel_r)) * δy
    @test pri.exterior.p[6] ≈
          pp[3] - sty[3].rel_r * (1 - sty[2].rel_r * (1 - sty[1].rel_r)) * δx
    @test pri.exterior.p[7] ≈
          pp[4] +
          sty[4].rel_r * (1 - sty[3].rel_r * (1 - sty[2].rel_r * (1 - sty[1].rel_r))) * δx
    @test pri.exterior.p[8] ≈
          pp[4] -
          sty[4].rel_r * (1 - sty[3].rel_r * (1 - sty[2].rel_r * (1 - sty[1].rel_r))) * δy

    # Recursive rounding of a ClippedPolygon -- "lollipop sign"
    r = Rectangle(10.0μm, 10.0μm)
    ss = Align.below(Rectangle(2.0μm, 5.0μm), r, centered=true)
    cc = union2d(r, ss)
    cs = CoordinateSystem("abc", nm)
    place!(cs, cc, SemanticMeta(:test))
    place!(cs, Rounded(1.0μm)(cc), SemanticMeta(:test))
    sty1 = Rounded(2.0μm, p0=points(r), selection_tolerance=1nm)
    sty2 = Rounded(0.5μm, p0=points(ss), selection_tolerance=1nm)
    cs = CoordinateSystem("abc", nm)
    place!(cs, styled(styled(cc, sty1), sty2), SemanticMeta(:test))
    @test_nowarn render!(SolidModel("test"; overwrite=true), cs)

    prim = SolidModels.to_primitives(sm, styled(styled(cc, sty1), sty2))
    @test length(prim) == 1
    prim = prim[1]
    @test length(prim.exterior.p) == 16
    @test length(prim.exterior.curve_start_idx) == 8

    δx = Point(2.0μm, 0.0μm)
    δy = Point(0.0μm, 2.0μm)
    pr = points(r)
    shifted_pr = [
        pr[1] + δy,
        pr[1] + δx,
        pr[2] - δx,
        pr[2] + δy,
        pr[3] - δy,
        pr[3] - δx,
        pr[4] + δx,
        pr[4] - δy
    ]
    for pp in shifted_pr
        @test count(Ref(pp) .≈ prim.exterior.p) == 1 # each shifted point is found once.
    end
    δx = Point(0.5μm, 0.0μm)
    δy = Point(0.0μm, 0.5μm)
    ps = points(ss)
    shifted_ps = [
        ps[1] + δy,
        ps[1] + δy,
        ps[2] - δx,
        ps[2] + δy,
        ps[3] - δy,
        ps[3] + δx,
        ps[4] - δx,
        ps[4] - δy
    ]
    for pp in shifted_ps
        @test count(Ref(pp) .≈ prim.exterior.p) == 1 # each shifted point is found once.
    end

    # StyleDict
    c = Translation(Point(2.0μm, 2.0μm))(Rectangle(6.0μm, 6.0μm))
    cc = difference2d(cc, c)
    sty = StyleDict()
    sty[1] = sty2 # small rounding of stick in lollipop
    sty[1, 1] = Rounded(1.5μm)
    cs = CoordinateSystem("test", nm)
    place!(cs, styled(styled(cc, sty), sty1), SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)

    prim = SolidModels.to_primitives(sm, styled(styled(cc, sty), sty1))
    @test length(prim) == 1
    prim = prim[1]
    @test length(prim.holes) == 1
    # Repeat test, the exterior should match the nested without a style dict
    for pp in shifted_pr
        @test count(Ref(pp) .≈ prim.exterior.p) == 1 # each shifted point is found once.
    end
    for pp in shifted_ps
        @test count(Ref(pp) .≈ prim.exterior.p) == 1 # each shifted point is found once.
    end

    # The interior hole should have 1.5μm rounding
    δx = Point(1.5μm, 0.0μm)
    δy = Point(0.0μm, 1.5μm)
    pc = points(c)
    shifted_pc = [
        pc[1] + δy,
        pc[1] + δx,
        pc[2] - δx,
        pc[2] + δy,
        pc[3] - δy,
        pc[3] - δx,
        pc[4] + δx,
        pc[4] - δy
    ]
    for pp in shifted_pc
        @test count(Ref(pp) .≈ prim.holes[1].p) == 1 # each shifted point is found once.
    end

    @test_nowarn render!(sm, cs)

    @test_nowarn SolidModels.to_primitives(
        sm,
        styled(styled(styled(cc, sty), sty1), MeshSized(0.25μm))
    )
    cs = CoordinateSystem("test", nm)
    place!(
        cs,
        styled(styled(styled(cc, sty), sty1), MeshSized(0.25μm)),
        SemanticMeta(:test)
    )
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)
    @test SolidModels.meshsize(styled(styled(styled(cc, sty), sty1), MeshSized(0.25μm))) ==
          Unitful.ustrip(STP_UNIT, 0.25μm)

    # Convert a SimpleTrace to a CurvilinearRegion
    pa = Path(Point(0nm, 0nm), α0=0.0)
    straight!(pa, 0μm, Paths.SimpleTrace(10.0μm))
    straight!(pa, 100μm, Paths.SimpleTrace(10.0μm))
    turn!(pa, π, 50μm, Paths.SimpleTrace(10.0μm))
    cr = pathtopolys(pa)
    cs = CoordinateSystem("abc", nm)
    place!(cs, cr[1], SemanticMeta(:test))
    place!(cs, cr[2], SemanticMeta(:test))
    @test length(cr) == 2 # The zero length path is erased
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)

    @testset "pathtopolys(::Path) is flat and forwards kwargs" begin
        # CPW nodes return multiple polygons; the path-level result should be flat.
        pac = Path(0nm, 0nm)
        turn!(pac, 90°, 100μm, Paths.SimpleCPW(10μm, 6μm))
        turn!(pac, -90°, 100μm, Paths.SimpleCPW(10μm, 6μm))
        crc = pathtopolys(pac)
        @test crc isa AbstractVector
        @test !any(x -> x isa AbstractVector, crc)
        @test length(crc) == 4

        # Tighter atol must reach the offset BSpline approximation.
        build_off() = begin
            p = Path(0nm, 0nm)
            bspline!(
                p,
                [Point(300μm, 200μm), Point(600μm, 0μm)],
                0°,
                Paths.SimpleTrace(10μm)
            )
            p[1].seg = Paths.offset(p[1].seg, 5μm)
            p
        end
        @test length(pathtopolys(build_off(); atol=1nm)) >
              length(pathtopolys(build_off(); atol=5μm))
    end

    # A 2π rotation should do nothing
    t = RotationPi(2)
    crt = t.(cr)

    cs = CoordinateSystem("abc", nm)
    place!(cs, crt[1], SemanticMeta(:test))
    @test cr[1] == crt[1]
    @test all(cr[2].p .== crt[2].p)
    @test all(
        test_turn.((x -> x.seg).(cr[2].curves), (x -> x.seg).(crt[2].curves), isequal)
    )
    place!(cs, crt[1], SemanticMeta(:test))
    place!(cs, crt[2], SemanticMeta(:test))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)

    # Meshsizing
    r = Rectangle(2μm, 3μm)
    rs = meshsized_entity(r, 1μm, 1.1)
    @test SolidModels.meshsize(r) == 0.0
    @test SolidModels.meshsize(rs) == Unitful.ustrip(STP_UNIT, 1μm)
    @test SolidModels.meshgrading(r) == -1.0
    @test SolidModels.meshgrading(rs) == 1.1

    # mesh grading of zero defaults to the default keyword of 1.0
    rs = meshsized_entity(r, 1μm)
    @test SolidModels.meshsize(rs) == Unitful.ustrip(STP_UNIT, 1μm)
    @test SolidModels.meshgrading(r) == -1.0
    @test SolidModels.meshgrading(rs) == -1.0

    # Composition of styles
    rr = Polygons.Rounded(r, 0.5μm)
    rrs = meshsized_entity(rr, 1μm, 1.2)
    @test SolidModels.meshsize(rr) == 0.0
    @test SolidModels.meshsize(rrs) == Unitful.ustrip(STP_UNIT, 1μm)
    @test SolidModels.meshgrading(rr) == -1.0
    @test SolidModels.meshgrading(rrs) == 1.2

    # Sizing will only capture outermost sizing.
    rs = meshsized_entity(r, 1μm, 1.1)
    rsr = Polygons.Rounded(rs, 1μm)
    @test SolidModels.meshsize(rsr) == Unitful.ustrip(STP_UNIT, 1μm)
    @test SolidModels.meshgrading(rsr) == 1.1

    # Optional sizing field.
    sty = OptionalStyle(MeshSized(1μm, 0.8), :refine, false_style=MeshSized(0.5μm, 0.6))
    rs = styled(r, sty)
    @test SolidModels.meshsize(rs, refine=true) == Unitful.ustrip(STP_UNIT, 1μm)
    @test SolidModels.meshgrading(rs, refine=true) == 0.8
    @test SolidModels.meshsize(rs, refine=false) == Unitful.ustrip(STP_UNIT, 0.5μm)
    @test SolidModels.meshgrading(rs, refine=false) == 0.6

    # Optional sizing field of already styled component.
    rr = Polygons.Rounded(rs, 1μm)
    rrs = styled(rr, sty)
    @test SolidModels.meshsize(rrs, refine=true) == Unitful.ustrip(STP_UNIT, 1μm)
    @test SolidModels.meshgrading(rrs, refine=true) == 0.8
    @test SolidModels.meshsize(rrs, refine=false) == Unitful.ustrip(STP_UNIT, 0.5μm)
    @test SolidModels.meshgrading(rrs, refine=false) == 0.6

    # Composite optional style - no sizing if rounded, else refined or non-refined.
    rr = OptionalStyle(Polygons.Rounded(0.5μm), :round, false_style=sty)(r)
    @test SolidModels.meshsize(rr, refine=true, round=false) ==
          Unitful.ustrip(STP_UNIT, 1μm)
    @test SolidModels.meshgrading(rr, refine=true, round=false) == 0.8
    @test SolidModels.meshsize(rr, refine=false, round=false) ==
          Unitful.ustrip(STP_UNIT, 0.5μm)
    @test SolidModels.meshgrading(rr, refine=false, round=false) == 0.6
    @test SolidModels.meshsize(rr, refine=true, round=true) == 0.0
    @test SolidModels.meshgrading(rr, refine=true, round=true) == -1.0
    @test SolidModels.meshsize(rr, refine=false, round=true) == 0.0
    @test SolidModels.meshgrading(rr, refine=false, round=true) == -1.0

    # Styled ClippedPolygon
    d = difference2d(centered(Rectangle(4μm, 4μm)), centered(Rectangle(3μm, 3μm)))
    ds = OptionalStyle(Polygons.Rounded(0.5μm), :round, false_style=sty, default=false)(d)
    @test SolidModels.meshsize(ds, refine=true, round=false) ==
          Unitful.ustrip(STP_UNIT, 1μm)
    @test SolidModels.meshgrading(ds, refine=true, round=false) == 0.8
    @test SolidModels.meshsize(ds, refine=false, round=false) ==
          Unitful.ustrip(STP_UNIT, 0.5μm)
    @test SolidModels.meshgrading(ds, refine=false, round=false) == 0.6
    @test SolidModels.meshsize(ds, refine=true, round=true) == 0.0
    @test SolidModels.meshgrading(ds, refine=true, round=true) == -1.0
    @test SolidModels.meshsize(ds, refine=false, round=true) == 0.0
    @test SolidModels.meshgrading(ds, refine=false, round=true) == -1.0

    # Styled Ellipse
    e = Ellipse(2 .* Point(2.0μm, 1.0μm), (2.0μm, 1.0μm), 45°)
    sty = OptionalStyle(MeshSized(0.5μm, 0.8), :refine, false_style=MeshSized(1.0μm, 0.6))
    es = styled(e, sty)
    @test SolidModels.to_primitives(sm, es) == es.ent
    @test SolidModels.meshsize(es, refine=true) == Unitful.ustrip(STP_UNIT, 0.5μm)
    @test SolidModels.meshgrading(es, refine=true) == 0.8
    @test SolidModels.meshsize(es, refine=false) == Unitful.ustrip(STP_UNIT, 1.0μm)
    @test SolidModels.meshgrading(es, refine=false) == 0.6

    @test isempty(SolidModels.to_primitives(sm, styled(e, DeviceLayout.NoRender())))
    sty = OptionalStyle(
        DeviceLayout.NoRender(),
        :simulation,
        false_style=DeviceLayout.Plain()
    )
    @test isempty(SolidModels.to_primitives(sm, styled(e, sty); simulation=true))
    @test SolidModels.to_primitives(sm, styled(e, sty); simulation=false) == e

    # Apply a Rounding style specified by target points
    sty = Polygons.Rounded(
        1.0μm,
        p0=[Point(1.0μm, 1.0μm), Point(-1.0μm, -1.0μm)],
        selection_tolerance=1nm
    )
    r = centered(Rectangle(2.0μm, 2.0μm))
    rs = styled(r, sty)
    cs = CoordinateSystem("test", nm)
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn place!(cs, rs, SemanticMeta(:test))
    @test_nowarn render!(sm, cs)

    # Targetted rounding with tight tolerance should skip outer
    cc = difference2d(centered(Rectangle(4.0μm, 4.0μm)), r)
    sty = Polygons.Rounded(
        1.0μm,
        p0=[Point(1.0μm, 1.0μm), Point(-1.0μm, -1.0μm)],
        selection_tolerance=1nm
    )
    ccs = styled(cc, sty)
    cs = CoordinateSystem("test", nm)
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn place!(cs, ccs, SemanticMeta(:test))
    @test_nowarn render!(sm, cs)

    # Reference transform should transform p0 too
    r = to_polygons(Rectangle(2μm, 1μm))
    cs_local = CoordinateSystem("test", nm)
    sty = Rounded(0.25μm, p0=points(r), selection_tolerance=1nm)
    place!(cs_local, styled(r, sty), SemanticMeta(:test))
    cs = CoordinateSystem("outer", nm)
    addref!(cs, sref(cs_local, rot=π / 2))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)

    # Reference transform should transform p0 too
    r = to_polygons(Rectangle(2μm, 1μm))
    cs_local = CoordinateSystem("test", nm)
    sty = RelativeRounded(0.25, p0=points(r)[[1, 2]], selection_tolerance=1nm)
    place!(cs_local, styled(r, sty), SemanticMeta(:test))
    cs = CoordinateSystem("outer", nm)
    addref!(cs, sref(cs_local, rot=π / 2))
    sm = SolidModel("test"; overwrite=true)
    @test_nowarn render!(sm, cs)

    # Path sizing
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.SimpleTrace(10μm))
    @test SolidModels.meshsize(pa.nodes[1]) == Unitful.ustrip(STP_UNIT, 20μm)
    @test SolidModels.meshgrading(pa.nodes[1]) == -1.0
    terminate!(pa, rounding=1μm)
    @test SolidModels.meshsize(pa.nodes[2]) == Unitful.ustrip(STP_UNIT, 20μm)
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.TaperTrace(10μm, 5μm))
    @test SolidModels.meshsize(pa.nodes[1]) == Unitful.ustrip(STP_UNIT, 10.0μm)
    @test SolidModels.meshgrading(pa.nodes[1]) == -1.0
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.SimpleCPW(5μm, 2μm))
    @test SolidModels.meshsize(pa.nodes[1]) == Unitful.ustrip(STP_UNIT, 4μm)
    @test SolidModels.meshgrading(pa.nodes[1]) == -1.0
    terminate!(pa, gap=0.0μm, rounding=1μm)
    @test SolidModels.meshsize(pa.nodes[2]) == Unitful.ustrip(STP_UNIT, 4μm)
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.TaperCPW(10μm, 5μm, 5μm, 2μm))
    @test SolidModels.meshsize(pa.nodes[1]) == Unitful.ustrip(STP_UNIT, 4.0μm)
    @test SolidModels.meshgrading(pa.nodes[1]) == -1.0
    # GeneralTrace and GeneralCPW are sampled, including endpoints
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.Trace(x -> 10.0μm + x))
    @test SolidModels.meshsize(pa.nodes[1]) == Unitful.ustrip(STP_UNIT, 20.0μm)
    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.CPW(x -> 10.0μm + x, x -> 6.0μm + (100μm - x)))
    @test SolidModels.meshsize(pa.nodes[1]) == Unitful.ustrip(STP_UNIT, 12.0μm)

    pa = Path(0nm, 0nm)
    straight!(pa, 100μm, Paths.SimpleTrace(10μm))
    straight!(pa, 100μm, Paths.TaperTrace(10μm, 5μm))
    straight!(pa, 100μm, Paths.SimpleCPW(5μm, 2μm))
    straight!(pa, 100μm, Paths.TaperCPW(5μm, 2μm, 10μm, 2μm))
    simplify!(pa)
    @test SolidModels.meshsize(pa.nodes[1]) == Unitful.ustrip(STP_UNIT, 4.0μm)
    @test SolidModels.meshgrading(pa.nodes[1]) == -1.0

    function test_sm()
        sm = SolidModel("test"; overwrite=true)
        SolidModels.gmsh.option.setNumber("General.Verbosity", 0)
        return sm
    end

    r = Rectangle(1μm, 1μm)
    cs = CoordinateSystem("test", nm)
    place!(cs, r, SemanticMeta(:test))
    sm = test_sm()
    render!(sm, cs)
    @test length(SolidModels.gmsh.model.get_entities(0)) == 4
    @test length(SolidModels.gmsh.model.get_entities(1)) == 4
    @test length(SolidModels.gmsh.model.get_entities(2)) == 1
    @test length(SolidModels.gmsh.model.get_entities(3)) == 0

    # Adding sizing does not change the primitive
    r_sty = Polygons.Rounded(0.25μm)
    m_sty = MeshSized(0.25μm)
    for e ∈
        [styled(r, r_sty), styled(styled(r, r_sty), m_sty), styled(styled(r, m_sty), r_sty)]
        local cs = CoordinateSystem("test", nm)
        local sm = test_sm()
        place!(cs, e, SemanticMeta(:test))
        render!(sm, cs)
        # 8 vertices, 4 radius origins
        @test length(SolidModels.gmsh.model.get_entities(0)) == 12
        @test length(SolidModels.gmsh.model.get_entities(1)) == 8
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
    end

    # Placing an optional rounded style at the bottom of a style tree is valid.
    r_sty =
        OptionalStyle(Polygons.Rounded(0.25μm), :rounded, false_style=DeviceLayout.Plain())
    e = styled(styled(r, r_sty), m_sty)
    for rounded ∈ (false, true)
        local cs = CoordinateSystem("test", nm)
        local sm = test_sm()
        place!(cs, e, SemanticMeta(:test))
        render!(sm, cs, rounded=rounded)
        @test length(SolidModels.gmsh.model.get_entities(0)) == (rounded ? 12 : 4)
        @test length(SolidModels.gmsh.model.get_entities(1)) == (rounded ? 8 : 4)
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
    end

    r_sty = Polygons.Rounded(0.25μm)
    m_sty = OptionalStyle(MeshSized(0.25μm), :meshed)
    e = styled(styled(r, m_sty), r_sty)
    for meshed ∈ (false, true)
        local cs = CoordinateSystem("test", nm)
        local sm = test_sm()
        place!(cs, e, SemanticMeta(:test))
        render!(sm, cs, meshed=meshed)
        @test length(SolidModels.gmsh.model.get_entities(0)) == 12
        @test length(SolidModels.gmsh.model.get_entities(1)) == 8
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
    end

    # TODO: support for nested optional styles
    c = difference2d(centered(Rectangle(2μm, 2μm)), centered(Rectangle(1μm, 1μm)))
    cs = CoordinateSystem("test", nm)
    sm = SolidModel("test"; overwrite=true)
    place!(cs, c, SemanticMeta(:test))
    render!(sm, cs)
    @test length(SolidModels.gmsh.model.get_entities(0)) == 8
    @test length(SolidModels.gmsh.model.get_entities(1)) == 8
    @test length(SolidModels.gmsh.model.get_entities(2)) == 1
    @test length(SolidModels.gmsh.model.get_entities(3)) == 0

    # Adding sizing does not change the primitive
    for e ∈
        [styled(c, r_sty), styled(styled(c, r_sty), m_sty), styled(styled(c, m_sty), r_sty)]
        local cs = CoordinateSystem("test", nm)
        local sm = test_sm()
        place!(cs, e, SemanticMeta(:test))
        render!(sm, cs)
        # 16 vertices, 8 radius origins
        @test length(SolidModels.gmsh.model.get_entities(0)) == 24
        @test length(SolidModels.gmsh.model.get_entities(1)) == 16
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
    end

    # Placing an optional style at the bottom is valid.
    r_sty =
        OptionalStyle(Polygons.Rounded(0.25μm), :rounded, false_style=DeviceLayout.Plain())
    m_sty = MeshSized(0.25μm)
    e = styled(styled(c, r_sty), m_sty)
    for rounded ∈ (false, true)
        local cs = CoordinateSystem("test", nm)
        local sm = test_sm()
        place!(cs, e, SemanticMeta(:test))
        render!(sm, cs, rounded=rounded)
        @test length(SolidModels.gmsh.model.get_entities(0)) == (rounded ? 24 : 8)
        @test length(SolidModels.gmsh.model.get_entities(1)) == (rounded ? 16 : 8)
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
    end

    # RelativeRounded works with L shape
    r_sty = OptionalStyle(
        Polygons.RelativeRounded(0.25),
        :rounded,
        false_style=DeviceLayout.Plain()
    )
    poly = Polygon(
        Point.([(0μm, 0μm), (2μm, 0μm), (2μm, 1μm), (1μm, 1μm), (1μm, 2μm), (0μm, 2μm)])
    )
    e = styled(poly, r_sty)
    for rounded ∈ (false, true)
        local cs = CoordinateSystem("test", nm)
        local sm = test_sm()
        place!(cs, e, SemanticMeta(:test))
        render!(sm, cs, rounded=rounded)
        @test length(SolidModels.gmsh.model.get_entities(0)) == (rounded ? 3 * 6 : 6)
        @test length(SolidModels.gmsh.model.get_entities(1)) == (rounded ? 2 * 6 : 6)
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
    end

    # RelativeRounded works with L shaped ClippedPolygon
    poly = difference2d(Rectangle(2μm, 2μm), Rectangle(1μm, 1μm))
    e = styled(poly, r_sty)
    for rounded ∈ (false, true)
        local cs = CoordinateSystem("test", nm)
        local sm = test_sm()
        place!(cs, e, SemanticMeta(:test))
        render!(sm, cs, rounded=rounded)
        @test length(SolidModels.gmsh.model.get_entities(0)) == (rounded ? 3 * 6 : 6)
        @test length(SolidModels.gmsh.model.get_entities(1)) == (rounded ? 2 * 6 : 6)
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
    end

    # RelativeRounded works with holey ClippedPolygon
    e = styled(c, r_sty)
    for rounded ∈ (false, true)
        local cs = CoordinateSystem("test", nm)
        local sm = test_sm()
        place!(cs, e, SemanticMeta(:test))
        render!(sm, cs, rounded=rounded)
        @test length(SolidModels.gmsh.model.get_entities(0)) == (rounded ? 24 : 8)
        @test length(SolidModels.gmsh.model.get_entities(1)) == (rounded ? 16 : 8)
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
    end

    # Point coincident with rounded ClippedPolygon
    r1 = Rectangle(2μm, 2μm)
    r2 = Rectangle(1μm, 1μm) + Point(0.5μm, 0.5μm)
    cs = CoordinateSystem("test", nm)
    sty = StyleDict()
    sty[1] = Rounded(
        1μm;
        p0=[Point(0.0μm, 0.0μm)],
        inverse_selection=true,
        selection_tolerance=1nm
    )
    sty[1, 1] = Rounded(
        0.5μm;
        p0=[Point(0.5μm, 0.5μm)],
        inverse_selection=true,
        selection_tolerance=1nm
    )
    place!(cs, sty(difference2d(r1, r2)), :test)
    place!(cs, Rectangle(0.5μm, 0.5μm), :test)
    sm = test_sm()
    render!(sm, cs) # runs without error

    # Use get_boundary and set_periodic!
    cs = CoordinateSystem("test", nm)
    place!(cs, centered(Rectangle(500μm, 100μm)), :l1)
    postrender_ops = [("ext", SolidModels.extrude_z!, (:l1, 20μm))]
    sm = test_sm()
    zmap = (m) -> (0μm)
    render!(sm, cs, zmap=zmap, postrender_ops=postrender_ops)
    sm["Xmin"] = SolidModels.get_boundary(sm["ext", 3]; direction="X", position="min")
    sm["Xmax"] = SolidModels.get_boundary(sm["ext", 3]; direction="X", position="max")
    sm["Ymax"] = SolidModels.get_boundary(sm["ext", 3]; direction="Y", position="max")
    @test isempty(
        @test_logs (
            :info,
            "set_periodic!(sm, Xmin, Xmax, 1, 1) only supports d1 = d2 = 2."
        ) SolidModels.set_periodic!(sm, "Xmin", "Xmax", 1, 1)
    )
    @test isempty(
        @test_logs (
            :info,
            "set_periodic! only supports distinct parallel axis-aligned surfaces."
        ) SolidModels.set_periodic!(sm, "Xmin", "Ymax")
    )
    periodic_tags = SolidModels.set_periodic!(sm["Xmin", 2], sm["Xmax", 2])
    @test !isempty(periodic_tags)

    # check_overlap
    cs = CoordinateSystem("test", nm)
    r1 = Rectangle(2μm, 2μm)
    r2 = translate(r1, Point(1μm, 0μm))
    r3 = translate(r1, Point(2μm, 0μm))
    place!(cs, r1, SemanticMeta(Symbol("r1")))
    place!(cs, r2, SemanticMeta(Symbol("r2")))
    sm = test_sm()
    render!(sm, cs)
    @test @test_logs (:warn, "Overlap of SolidModel groups r1 and r2 of dimension 2.") SolidModels.check_overlap(
        sm
    ) == [(
        "r1",
        "r2",
        2
    )]

    cs = CoordinateSystem("test", nm)
    place!(cs, r1, SemanticMeta(Symbol("r1")))
    place!(cs, r3, SemanticMeta(Symbol("r3")))
    sm = test_sm()
    render!(sm, cs)
    @test isempty(SolidModels.check_overlap(sm))

    cs = CoordinateSystem("test", nm)
    place!(cs, r1, SemanticMeta(Symbol("r1")))
    place!(cs, r2, SemanticMeta(Symbol("r2")))
    postrender_ops = [(
        "r2",
        SolidModels.difference_geom!,
        ("r2", "r2", 2, 2),
        :remove_object => true,
        :remove_tool => true
    )]
    sm = test_sm()
    render!(sm, cs; postrender_ops=postrender_ops)
    @test isempty(SolidModels.check_overlap(sm))

    # TODO: Composing OptionalStyle

    # Explicitly MeshSized Path.
    # TODO

    @testset "BooleanOperations" begin
        # Helper to create a cs with 3x3 tiles. Basis for boolean operations
        function tiled_cs(duplicate=false)
            cs = CoordinateSystem("test", nm)
            for i ∈ 0:2
                for j ∈ 0:2
                    ll = Point(i * 1μm, j * μm)
                    r = Rectangle(ll, ll + Point(1μm, 1μm))
                    place!(cs, r, SemanticMeta(Symbol("tile$i$j")))
                    duplicate && place!(cs, r, SemanticMeta(Symbol("tile$i$j")))
                end
            end
            return cs
        end

        tiles = [
            "tile00",
            "tile01",
            "tile02",
            "tile10",
            "tile11",
            "tile12",
            "tile20",
            "tile21",
            "tile22"
        ]

        bad_tiles = union(tiles, ["foo"])

        sm = SolidModel("test", overwrite=true)
        with_expected_info("invalid arguments") do
            return render!(
                sm,
                tiled_cs();
                postrender_ops=[(
                    "tile",
                    SolidModels.union_geom!,
                    (bad_tiles, 2),
                    :remove_object => true,
                    :remove_tool => true
                )]
            )
        end
        @test length(SolidModels.gmsh.model.get_entities(0)) == 4
        @test length(SolidModels.gmsh.model.get_entities(1)) == 4
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
        @test SolidModels.hasgroup(sm, "tile", 2)
        @test !any(SolidModels.hasgroup.(sm, tiles, 2))

        sm = SolidModel("test", overwrite=true)
        with_expected_info("invalid arguments") do
            return render!(
                sm,
                tiled_cs();
                postrender_ops=[(
                    "tile",
                    SolidModels.union_geom!,
                    (bad_tiles[1:4], bad_tiles[5:end], 2, 2),
                    :remove_object => true,
                    :remove_tool => true
                )]
            )
        end
        @test length(SolidModels.gmsh.model.get_entities(0)) == 4
        @test length(SolidModels.gmsh.model.get_entities(1)) == 4
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
        @test SolidModels.hasgroup(sm, "tile", 2)
        @test !any(SolidModels.hasgroup.(sm, tiles, 2))

        sm = SolidModel("test", overwrite=true)
        with_expected_info("invalid arguments") do
            return render!(
                sm,
                tiled_cs();
                postrender_ops=[
                    (
                        "diff",
                        SolidModels.difference_geom!,
                        (bad_tiles, ["tile11", "tile21", "tile12", "bar"], 2, 2),
                        :remove_object => true,
                        :remove_tool => true
                    ),
                    ("diff", SolidModels.union_geom!, ("diff", 2))
                ]
            )
        end
        @test length(SolidModels.gmsh.model.get_entities(0)) == 10
        @test length(SolidModels.gmsh.model.get_entities(1)) == 10
        @test length(SolidModels.gmsh.model.get_entities(2)) == 2
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
        @test SolidModels.hasgroup(sm, "diff", 2)
        @test !any(SolidModels.hasgroup.(sm, tiles, 2))

        sm = SolidModel("test", overwrite=true)
        with_expected_info("invalid arguments") do
            return render!(
                sm,
                tiled_cs();
                postrender_ops=[
                    (
                        "int",
                        SolidModels.intersect_geom!,
                        (
                            [
                                "tile00",
                                "tile01",
                                "tile10",
                                "tile02",
                                "tile12",
                                "tile11",
                                "tile21",
                                "tile20",
                                "foo"
                            ],
                            [
                                "tile22",
                                "tile21",
                                "tile12",
                                "tile02",
                                "tile12",
                                "tile11",
                                "tile21",
                                "tile20",
                                "bar"
                            ],
                            2,
                            2
                        ),
                        :remove_object => true,
                        :remove_tool => true
                    ),
                    ("int", SolidModels.union_geom!, ("int", 2))
                ]
            )
        end
        @test length(SolidModels.gmsh.model.get_entities(0)) == 10
        @test length(SolidModels.gmsh.model.get_entities(1)) == 10
        @test length(SolidModels.gmsh.model.get_entities(2)) == 1
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
        @test SolidModels.hasgroup(sm, "int", 2)
        @test !any(SolidModels.hasgroup.(sm, tiles, 2))

        sm = SolidModel("test", overwrite=true)
        with_expected_info("invalid arguments") do
            return render!(
                sm,
                tiled_cs(true);
                postrender_ops=[(
                    "frag",
                    SolidModels.fragment_geom!,
                    (bad_tiles, 2),
                    :remove_object => true
                )]
            )
        end
        @test length(SolidModels.gmsh.model.get_entities(0)) == 16
        @test length(SolidModels.gmsh.model.get_entities(1)) == 2 * 4 * 3
        @test length(SolidModels.gmsh.model.get_entities(2)) == 9
        @test length(SolidModels.gmsh.model.get_entities(3)) == 0
        @test SolidModels.hasgroup(sm, "frag", 2)
        @test !any(SolidModels.hasgroup.(sm, tiles, 2))

        sm = SolidModel("test", overwrite=true)
        render!(sm, tiled_cs())

        @test (@test_logs (
            :info,
            "union_geom!(sm, [\"tile00\", \"foo\"], [\"bar\"], 2, 2): invalid arguments ([\"foo\"], 2)"
        ) (
            :info,
            "union_geom!(sm, [\"tile00\", \"foo\"], [\"bar\"], 2, 2): invalid arguments ([\"bar\"], 2)"
        ) SolidModels.union_geom!(sm, ["tile00", "foo"], ["bar"])) == [(2, 1)]

        @test (@test_logs (
            :info,
            "difference_geom!(sm, [\"tile00\", \"foo\"], [\"bar\"], 2, 2): invalid arguments ([\"foo\"], 2)"
        ) (
            :info,
            "difference_geom!(sm, [\"tile00\", \"foo\"], [\"bar\"], 2, 2): invalid arguments ([\"bar\"], 2)"
        ) SolidModels.difference_geom!(sm, ["tile00", "foo"], ["bar"])) == [(2, 1)]

        @test (@test_logs (
            :info,
            "difference_geom!(sm, [\"foo\"], [\"tile00\", \"bar\"], 2, 2): invalid arguments ([\"foo\"], 2)"
        ) (
            :info,
            "difference_geom!(sm, [\"foo\"], [\"tile00\", \"bar\"], 2, 2): invalid arguments ([\"bar\"], 2)"
        ) (
            :error,
            "difference_geom!(sm, [\"foo\"], [\"tile00\", \"bar\"], 2, 2): insufficient valid arguments"
        ) SolidModels.difference_geom!(sm, ["foo"], ["tile00", "bar"])) == []

        @test (@test_logs (
            :info,
            "intersect_geom!(sm, [\"foo\"], [\"tile00\", \"bar\"], 2, 2): invalid arguments ([\"foo\"], 2)"
        ) (
            :info,
            "intersect_geom!(sm, [\"foo\"], [\"tile00\", \"bar\"], 2, 2): invalid arguments ([\"bar\"], 2)"
        ) (
            :error,
            "intersect_geom!(sm, [\"foo\"], [\"tile00\", \"bar\"], 2, 2): insufficient valid arguments"
        ) SolidModels.intersect_geom!(sm, ["foo"], ["tile00", "bar"])) == []

        @test (@test_logs (
            :info,
            "intersect_geom!(sm, [\"tile00\", \"foo\"], [\"tile01\", \"bar\"], 2, 2): invalid arguments ([\"foo\"], 2)"
        ) (
            :info,
            "intersect_geom!(sm, [\"tile00\", \"foo\"], [\"tile01\", \"bar\"], 2, 2): invalid arguments ([\"bar\"], 2)"
        ) SolidModels.intersect_geom!(sm, ["tile00", "foo"], ["tile01", "bar"])) == []

        @test (@test_logs (
            :info,
            "fragment_geom!(sm, [\"tile00\", \"foo\"], [\"tile01\", \"bar\"], 2, 2): invalid arguments ([\"foo\"], 2)"
        ) (
            :info,
            "fragment_geom!(sm, [\"tile00\", \"foo\"], [\"tile01\", \"bar\"], 2, 2): invalid arguments ([\"bar\"], 2)"
        ) SolidModels.fragment_geom!(sm, ["tile00", "foo"], ["tile01", "bar"])) ==
              [(2, 1), (2, 2)]
    end

    @testset "Mesh size modifications" begin
        using StaticArrays
        SolidModels.gmsh.is_initialized() == 0 && SolidModels.gmsh.initialize()

        SolidModels.reset_mesh_control!()
        SolidModels.clear_mesh_control_points!()
        SolidModels.finalize_size_fields!()

        @test SolidModels.mesh_scale() == 1.0
        @test SolidModels.mesh_grading_default() == 0.75
        @test SolidModels.mesh_order() == 1
        @test isempty(SolidModels.mesh_control_points())
        @test isempty(SolidModels.mesh_control_trees())

        # Integer settings are stored as floats, so later calls still work
        @test SolidModels.mesh_scale(1) === 1.0
        @test SolidModels.mesh_scale() === 1.0
        @test SolidModels.mesh_grading_default(1) === 1.0
        @test SolidModels.mesh_grading_default() === 1.0

        @test SolidModels.mesh_scale(0.5) == 0.5
        @test SolidModels.mesh_grading_default(0.85) == 0.85
        SolidModels.mesh_order(2)

        @test SolidModels.mesh_scale() == 0.5
        @test SolidModels.mesh_grading_default() == 0.85
        @test SolidModels.mesh_order() == 2

        SolidModels.add_mesh_size_point([1.0, 2.0, 3.0]; h=0.5, α=0.75)
        SolidModels.add_mesh_size_point([2.0, 3.0, 4.0]; h=0.75, α=-1)

        @test !isempty(SolidModels.mesh_control_points())
        @test isempty(SolidModels.mesh_control_trees())
        SolidModels.finalize_size_fields!()
        @test !isempty(SolidModels.mesh_control_trees())

        @test all(
            sort(collect(keys(SolidModels.mesh_control_points()))) .==
            [(0.5, 0.75), (0.75, -1.0)]
        )
        @test all(
            sort(collect(keys(SolidModels.mesh_control_trees()))) .==
            [(0.5, 0.75), (0.75, 0.85)]
        )

        SolidModels.reset_mesh_control!()
        SolidModels.clear_mesh_control_points!()
        SolidModels.finalize_size_fields!()

        @test SolidModels.mesh_scale() == 1.0
        @test SolidModels.mesh_grading_default() == 0.75
        @test SolidModels.mesh_order() == 1
        @test isempty(SolidModels.mesh_control_points())
        @test isempty(SolidModels.mesh_control_trees())

        p = [SVector(1.0, 2.0, 3.0), SVector(2.0, 3.0, 4.0), SVector(3.0, 4.0, 5.0)]

        SolidModels.add_mesh_size_point(p; h=0.5, α=-1)
        @test all(sort(collect(keys(SolidModels.mesh_control_points()))) .== [(0.5, -1.0)])
        SolidModels.finalize_size_fields!()
        @test all(sort(collect(keys(SolidModels.mesh_control_trees()))) .== [(0.5, 0.75)])

        SolidModels.clear_mesh_control_points!()
        p = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]

        SolidModels.add_mesh_size_point(p; h=0.5, α=-1)
        @test all(sort(collect(keys(SolidModels.mesh_control_points()))) .== [(0.5, -1.0)])
        SolidModels.finalize_size_fields!()
        @test all(sort(collect(keys(SolidModels.mesh_control_trees()))) .== [(0.5, 0.75)])

        # Explicit and default grading can normalize to the same tree key. Both point sets
        # must survive finalization.
        SolidModels.clear_mesh_control_points!()
        SolidModels.add_mesh_size_point([0.0, 0.0, 0.0]; h=0.5, α=-1)
        SolidModels.add_mesh_size_point([10.0, 0.0, 0.0]; h=0.5, α=0.75)
        SolidModels.finalize_size_fields!()
        @test collect(keys(SolidModels.mesh_control_trees())) == [(0.5, 0.75)]
        for x in (0.0, 10.0)
            @test SolidModels.gmsh_meshsize(
                Cint(0),
                Cint(0),
                Cdouble(x),
                Cdouble(0.0),
                Cdouble(0.0),
                Cdouble(0.0)
            ) == 0.5
        end

        # Check that the KDTree implementation matches a brute force search
        import Random: seed!, default_rng, rand
        rng = seed!(default_rng(), 111)
        SolidModels.clear_mesh_control_points!()

        # Add 5 random (h,a) fields made up of 100 points.
        for n = 1:5
            SolidModels.add_mesh_size_point(
                rand(rng, SVector{3, Float64}, 100);
                h=rand(rng, Float64),
                α=rand(rng, Float64)
            )
        end

        SolidModels.finalize_size_fields!()
        function bruteforce(x, y, z)
            # Alternative implementation with brute force search for testing.
            l = Inf64
            # Explicit type tag here to remove hypothetical type instability.
            for ((h, α), vs) in SolidModels.MESHSIZE_PARAMS[:cp]::Dict{
                Tuple{Float64, Float64},
                Vector{SVector{3, Float64}}
            }
                local_α = α < 0 ? SolidModels.MESHSIZE_PARAMS[:global_α] : α
                for v in vs
                    d = sqrt((x - v[1])^2 + (y - v[2])^2 + (z - v[3])^2)
                    l = min(
                        l,
                        h * max(
                            SolidModels.MESHSIZE_PARAMS[:mesh_scale]::Float64,
                            (d / h)^local_α
                        )
                    )
                end
            end
            return l
        end

        for p in rand(rng, SVector{3, Float64}, 100)
            @test bruteforce(p...) ≈ SolidModels.gmsh_meshsize(
                Cint(0),
                Cint(0),
                Cdouble(p[1]),
                Cdouble(p[2]),
                Cdouble(p[3]),
                Cdouble(0.0)
            )
        end

        @testset "Primitive-level control points (no kernel)" begin
            SolidModels.clear_mesh_control_points!()
            SolidModels._collect_mesh_control_points!(
                [Rectangle(10μm, 10μm)],
                1.0,
                0.75,
                0.0
            )
            @test sum(length, values(SolidModels.mesh_control_points())) == 40
            @test collect(keys(SolidModels.mesh_control_points())) == [(1.0, 0.75)]

            SolidModels.clear_mesh_control_points!()
            SolidModels._collect_mesh_control_points!(
                [Rectangle(10μm, 10μm)],
                0.0,
                -1.0,
                0.0
            )
            @test isempty(SolidModels.mesh_control_points())

            pa = Path(Point(0nm, 0nm))
            straight!(pa, 100μm, Paths.SimpleCPW(10μm, 6μm))
            cr = pathtopolys(pa)
            SolidModels.clear_mesh_control_points!()
            SolidModels._collect_mesh_control_points!(cr, 2.0, 0.9, 5.0)
            cps = first(values(SolidModels.mesh_control_points()))
            @test !isempty(cps)
            @test all(p -> p[3] == 5.0, cps)
        end

        @testset "Curvature-center control points" begin
            turn = Paths.Turn(90°, 2.0μm; p0=Point(0.0μm, 0.0μm), α0=0°)

            SolidModels.clear_mesh_control_points!()
            SolidModels._collect_mesh_control_points!(turn, 0.0, -1.0, 5.0)
            cps = SolidModels.mesh_control_points()
            @test collect(keys(cps)) == [(2.0, -1.0)]
            @test only(cps[(2.0, -1.0)]) ≈ SVector(0.0, 2.0, 5.0)

            SolidModels.finalize_size_fields!()
            for s in range(zero(pathlength(turn)), pathlength(turn), length=3)
                p = turn(s)
                @test SolidModels.gmsh_meshsize(
                    Cint(0),
                    Cint(0),
                    Cdouble(ustrip(STP_UNIT, p.x)),
                    Cdouble(ustrip(STP_UNIT, p.y)),
                    Cdouble(5.0),
                    Cdouble(0.0)
                ) ≈ 2.0
            end

            SolidModels.clear_mesh_control_points!()
            offset_turn = Paths.offset(turn, 0.5μm)
            SolidModels._collect_mesh_control_points!(offset_turn, 0.0, -1.0, 3.0)
            cps = SolidModels.mesh_control_points()
            @test collect(keys(cps)) == [(1.5, -1.0)]
            @test only(cps[(1.5, -1.0)]) ≈ SVector(0.0, 2.0, 3.0)

            circle = Circle(Point(3μm, 4μm), 2μm)
            SolidModels.clear_mesh_control_points!()
            SolidModels._collect_mesh_control_points!(circle, 0.0, -1.0, 7.0)
            cps = SolidModels.mesh_control_points()
            @test collect(keys(cps)) == [(2.0, -1.0)]
            @test only(cps[(2.0, -1.0)]) ≈ SVector(3.0, 4.0, 7.0)

            SolidModels.clear_mesh_control_points!()
            SolidModels._collect_mesh_control_points!(
                CurvilinearPolygon(circle),
                0.0,
                -1.0,
                7.0
            )
            @test length(only(values(SolidModels.mesh_control_points()))) == 1

            SolidModels.clear_mesh_control_points!()
            ellipse = Ellipse(Point(3μm, 4μm), (2μm, 1μm), 0°)
            SolidModels._collect_mesh_control_points!(ellipse, 0.0, -1.0, 7.0)
            @test isempty(SolidModels.mesh_control_points())

            SolidModels.clear_mesh_control_points!()
            SolidModels._collect_mesh_control_points!(
                turn,
                0.0,
                -1.0,
                5.0;
                curvature_sizing=false
            )
            @test isempty(SolidModels.mesh_control_points())
        end

        @testset "Rounded geometry curvature sizing" begin
            cs = CoordinateSystem("curvature_sizing", nm)
            render!(cs, Polygons.Rounded(2μm)(Rectangle(10μm, 10μm)), SemanticMeta(:curved))

            sm_curved = SolidModel("curvature_sizing_on", overwrite=true)
            render!(sm_curved, cs)
            cps = SolidModels.mesh_control_points()
            @test haskey(cps, (2.0, -1.0))
            @test length(cps[(2.0, -1.0)]) == 4

            sm_uncontrolled = SolidModel("curvature_sizing_off", overwrite=true)
            render!(sm_uncontrolled, cs; curvature_sizing=false)
            @test isempty(SolidModels.mesh_control_points())
        end

        @testset "B-spline curvature sizing" begin
            # A finger whose tip, a quadratic part, has a radius of curvature of 1.25 μm at its
            # apex (50, 5) μm: points at its centers of curvature, sized by their radii
            # rounded down to powers of √2, the smallest at the apex's center (48.75, 5) μm.
            b0, b1, b2 = Point(40.0μm, 0.0μm), Point(60.0μm, 5.0μm), Point(40.0μm, 10.0μm)
            tip = Paths.BSpline([b0, b2], 2 * (b1 - b0), 2 * (b2 - b1))
            finger = CurvilinearPolygon(
                [Point(0.0μm, 0.0μm), b0, b2, Point(0.0μm, 10.0μm)],
                [tip],
                [2]
            )
            cs = CoordinateSystem("bspline_curvature", nm)
            render!(cs, finger, SemanticMeta(:metal))
            sm = SolidModel("bspline_curvature", overwrite=true)
            render!(sm, cs)
            cps = SolidModels.mesh_control_points()
            sizes = sort(first.(collect(keys(cps))))
            @test first(sizes) == 1.0
            @test all(h -> log2(h) * 2 ≈ round(log2(h) * 2), sizes)
            @test minimum(p -> hypot(p[1] - 48.75, p[2] - 5.0), cps[(1.0, -1.0)]) < 0.1
            @test sum(length, values(cps)) < 20
            render!(
                SolidModel("bspline_curvature_off", overwrite=true),
                cs;
                curvature_sizing=false
            )
            @test isempty(SolidModels.mesh_control_points())
            # A trace along a B-spline that bends: points for each of its edges, the offsets of
            # its centerline, which share their centers but not their radii. A straight one
            # gets none.
            function trace(y)
                pa = Path(Point(0.0μm, 0.0μm); α0=0°)
                waypoints = [Point(100.0μm, y), Point(200.0μm, 0.0μm)]
                bspline!(pa, waypoints, 0°, Paths.Trace(10μm); auto_speed=true)
                cs = CoordinateSystem("trace", nm)
                place!(cs, pa, SemanticMeta(:metal))
                render!(SolidModel("trace_off", overwrite=true), cs; curvature_sizing=false)
                plain = deepcopy(SolidModels.mesh_control_points())
                render!(SolidModel("trace", overwrite=true), cs)
                return Dict(
                    k => v for (k, v) in SolidModels.mesh_control_points() if
                    length(v) != length(get(plain, k, []))
                )
            end
            @test isempty(trace(0.0μm))
            bent = trace(30.0μm)
            @test length(bent) >= 2
            @test sum(length, values(bent)) < 40
        end

        @testset "Mesh-size extrusion ladder" begin
            SolidModels.clear_mesh_control_points!()
            seen = Set{NTuple{5, Float64}}()
            source_points = Set{NTuple{5, Float64}}()
            SolidModels._add_composable_mesh_size_point!(
                0.0,
                0.0,
                5.0,
                2.0,
                0.8,
                seen,
                source_points
            )
            points_by_group = Dict(("curve", 1) => source_points)

            @test SolidModels._compose_meshsize!(
                points_by_group,
                SolidModels.extrude_z!,
                ("curve", -5μm, 1),
                (),
                seen
            )
            z_levels = sort([p[3] for p in SolidModels.mesh_control_points()[(2.0, 0.8)]])
            @test first(z_levels) ≈ 0.0
            @test last(z_levels) ≈ 5.0
            @test maximum(diff(z_levels)) <= 2.0
            @test !SolidModels._compose_meshsize!(
                points_by_group,
                SolidModels.extrude_z!,
                ("curve", 1μm, 2),
                (),
                seen
            )
            @test !SolidModels._compose_meshsize!(
                points_by_group,
                SolidModels.extrude_z!,
                ("curve", 0μm, 1),
                (),
                seen
            )

            SolidModels.clear_mesh_control_points!()
            empty!(seen)
            empty!(source_points)
            SolidModels._add_composable_mesh_size_point!(
                0.0,
                0.0,
                0.0,
                2.0,
                0.8,
                seen,
                source_points
            )
            @test SolidModels._compose_meshsize!(
                points_by_group,
                SolidModels.extrude_z!,
                ("curve", 10μm, 1),
                (:num_elements => [2, 1], :heights => [0.4, 1.0]),
                seen
            )
            z_levels = sort([p[3] for p in SolidModels.mesh_control_points()[(2.0, 0.8)]])
            @test z_levels ≈ [0.0, 2.0, 4.0, 10.0]
        end

        @testset "Mesh sizing composes with extrusion" begin
            sized_cs = CoordinateSystem("extruded_mesh_sizing", nm)
            render!(
                sized_cs,
                styled(Rectangle(4μm, 4μm), MeshSized(2μm, 0.8)),
                SemanticMeta(:sized)
            )
            render!(
                sized_cs,
                styled(
                    Rectangle(Point(10μm, 10μm), Point(14μm, 14μm)),
                    MeshSized(2μm, 0.8)
                ),
                SemanticMeta(:unextruded)
            )
            sized_sm = SolidModel("extruded_mesh_sizing", overwrite=true)
            render!(
                sized_sm,
                sized_cs;
                curvature_sizing=false,
                postrender_ops=[(
                    "volume",
                    SolidModels.extrude_z!,
                    ("sized", 5μm),
                    :num_elements => [2, 1],
                    :heights => [0.4, 1.0]
                )]
            )
            sized_cps = SolidModels.mesh_control_points()[(2.0, 0.8)]
            z_levels = sort(unique(p[3] for p in sized_cps))
            @test z_levels ≈ [0.0, 1.0, 2.0, 5.0]
            @test count(p -> p[3] ≈ 0.0, sized_cps) == 16
            @test all(z -> count(p -> p[3] ≈ z, sized_cps) == 8, z_levels[2:end])
        end

        @testset "Curvature sizing composes with extrusion" begin
            extruded_cs = CoordinateSystem("extruded_rounding", nm)
            render!(
                extruded_cs,
                Polygons.Rounded(2μm)(Rectangle(10μm, 10μm)),
                SemanticMeta(:rounded)
            )
            render!(extruded_cs, Circle(Point(30μm, 30μm), 2μm), SemanticMeta(:unextruded))
            extruded_sm = SolidModel("extruded_rounding", overwrite=true)
            render!(
                extruded_sm,
                extruded_cs;
                postrender_ops=[("volume", SolidModels.extrude_z!, ("rounded", 100μm))]
            )
            extruded_cps = SolidModels.mesh_control_points()[(2.0, -1.0)]
            z_levels = sort(unique(p[3] for p in extruded_cps))
            @test first(z_levels) ≈ 0.0
            @test last(z_levels) ≈ 100.0
            @test maximum(diff(z_levels)) <= 2.0
            @test count(p -> p[3] ≈ first(z_levels), extruded_cps) == 5
            @test all(z -> count(p -> p[3] ≈ z, extruded_cps) == 4, z_levels[2:end])
        end

        # Checking option access
        SolidModels.set_gmsh_option("Mesh.ElementOrder", 3)
        SolidModels.set_gmsh_option("Geometry.OCCTargetUnit", "M")
        @test SolidModels.get_gmsh_number("Mesh.ElementOrder") == 3
        @test SolidModels.get_gmsh_string("Geometry.OCCTargetUnit") == "M"

        dict = Dict("Mesh.ElementOrder" => 2, "Geometry.OCCTargetUnit" => "UM")
        SolidModels.set_gmsh_option(dict)
        @test SolidModels.get_gmsh_number("Mesh.ElementOrder") == 2
        @test SolidModels.get_gmsh_string("Geometry.OCCTargetUnit") == "UM"
        dict["Mesh.ElementOrder"] = 1
        SolidModels.set_gmsh_option("Mesh.ElementOrder", dict)
        @test SolidModels.get_gmsh_number("Mesh.ElementOrder") == 1
    end

    @testset "auto_union" begin
        # Two overlapping rectangles on the same layer should be unioned into one entity
        cs = CoordinateSystem("test_auto_union", nm)
        r1 = Rectangle(Point(0μm, 0μm), Point(2μm, 1μm))
        r2 = Rectangle(Point(1μm, 0μm), Point(3μm, 1μm))
        place!(cs, r1, SemanticMeta(:overlap))
        place!(cs, r2, SemanticMeta(:overlap))

        # With auto_union=true (default), overlapping entities are consolidated
        sm = SolidModel("test_auto_union", overwrite=true)
        render!(sm, cs; auto_union=true)
        # After auto-union + fragment, the "overlap" group should have a single surface
        @test SolidModels.hasgroup(sm, "overlap", 2)
        @test length(SolidModels.dimtags(sm["overlap", 2])) == 1

        # With auto_union=false, overlapping entities are NOT consolidated before postrender.
        # After fragmentation, the overlap region is split into separate fragments.
        sm2 = SolidModel("test_auto_union_off", overwrite=true)
        render!(sm2, cs; auto_union=false)
        @test SolidModels.hasgroup(sm2, "overlap", 2)
        @test length(SolidModels.dimtags(sm2["overlap", 2])) > 1

        # auto_union composes with postrender_ops: union happens first, then ops run
        cs2 = CoordinateSystem("test_auto_union_compose", nm)
        r3 = Rectangle(Point(0μm, 0μm), Point(2μm, 1μm))
        r4 = Rectangle(Point(1μm, 0μm), Point(3μm, 1μm))
        r5 = Rectangle(Point(5μm, 5μm), Point(7μm, 7μm))
        place!(cs2, r3, SemanticMeta(:a))
        place!(cs2, r4, SemanticMeta(:a))
        place!(cs2, r5, SemanticMeta(:b))
        sm3 = SolidModel("test_auto_union_compose", overwrite=true)
        with_expected_info("single entity") do
            return render!(
                sm3,
                cs2;
                auto_union=true,
                postrender_ops=[("combined", SolidModels.union_geom!, ("a", "b", 2, 2))]
            )
        end
        @test SolidModels.hasgroup(sm3, "combined", 2)
        @test length(SolidModels.dimtags(sm3["combined", 2])) == 2
    end

    @testset "skip_unused_layers" begin
        # Create a cs with three layers: "used", "intermediate", and "unused"
        cs = CoordinateSystem("test_skip_unused", nm)
        place!(cs, Rectangle(Point(0μm, 0μm), Point(1μm, 1μm)), SemanticMeta(:used))
        place!(cs, Rectangle(Point(2μm, 0μm), Point(3μm, 1μm)), SemanticMeta(:intermediate))
        place!(cs, Rectangle(Point(4μm, 0μm), Point(5μm, 1μm)), SemanticMeta(:unused))

        # Without skip_unused_layers, all three layers are rendered
        sm = SolidModel("test_skip_unused_off", overwrite=true)
        render!(
            sm,
            cs;
            skip_unused_layers=false,
            postrender_ops=[(
                "result",
                SolidModels.union_geom!,
                ("used", "intermediate", 2, 2),
                :remove_object => true,
                :remove_tool => true
            )]
        )
        # "unused" was rendered
        @test SolidModels.hasgroup(sm, "unused", 2)

        # With skip_unused_layers=true, "unused" is never rendered
        sm2 = SolidModel("test_skip_unused_on", overwrite=true)
        render!(
            sm2,
            cs;
            skip_unused_layers=true,
            postrender_ops=[(
                "result",
                SolidModels.union_geom!,
                ("used", "intermediate", 2, 2),
                :remove_object => true,
                :remove_tool => true
            )]
        )
        @test !SolidModels.hasgroup(sm2, "unused", 2)

        # A layer referenced only by a post-fragment operation is still rendered
        sm4 = SolidModel("test_skip_post_fragment", overwrite=true)
        render!(
            sm4,
            cs;
            skip_unused_layers=true,
            post_fragment_ops=[(
                "kept",
                (sm, g) -> SolidModels.dimtags(sm[g, 2]),
                ("unused",)
            )]
        )
        @test SolidModels.hasgroup(sm4, "unused", 2)
        @test SolidModels.hasgroup(sm4, "kept", 2)
        @test !SolidModels.hasgroup(sm4, "used", 2)

        # Indexed layers: "port_1" kept when base layer "port" is referenced
        cs3 = CoordinateSystem("test_skip_indexed", nm)
        place!(cs3, Rectangle(Point(0μm, 0μm), Point(1μm, 1μm)), SemanticMeta(:metal))
        place!(
            cs3,
            Rectangle(Point(2μm, 0μm), Point(3μm, 1μm)),
            SemanticMeta(:port, index=0)
        )
        place!(
            cs3,
            Rectangle(Point(4μm, 0μm), Point(5μm, 1μm)),
            SemanticMeta(:port, index=1)
        )
        place!(
            cs3,
            Rectangle(Point(6μm, 0μm), Point(7μm, 1μm)),
            SemanticMeta(:port, index=2)
        )
        place!(cs3, Rectangle(Point(8μm, 0μm), Point(9μm, 1μm)), SemanticMeta(:unused))
        # map_meta that appends _$(index) for non-zero port indices (like _map_meta_fn)
        indexed_map = m -> begin
            name = string(layer(m))
            if layer(m) == :port
                idx = DeviceLayout.layerindex(m)
                idx != 0 && (name = name * "_$(idx)")
            end
            return name
        end
        sm4 = SolidModel("test_skip_indexed", overwrite=true)
        render!(
            sm4,
            cs3;
            skip_unused_layers=true,
            map_meta=indexed_map,
            postrender_ops=[(
                "result",
                SolidModels.difference_geom!,
                ("metal", "port", 2, 2)
            )]
        )
        # "port" referenced by postrender_ops → indexed variants kept via base name
        @test SolidModels.hasgroup(sm4, "port_1", 2)
        @test SolidModels.hasgroup(sm4, "port_2", 2)
        # "unused" not referenced and has no referenced base layer
        @test !SolidModels.hasgroup(sm4, "unused", 2)

        # Verify the _used_group_names helper extracts names correctly
        ops = [
            ("metal", SolidModels.union_geom!, ("metal_negative", "metal_negative", 2, 2)),
            ("base", SolidModels.difference_geom!, ("writeable_area", "base_negative"))
        ]
        retained = [("vacuum", 3), ("substrate", 3)]
        names = DeviceLayout.SolidModels._used_group_names(ops, retained)
        @test "metal" ∈ names
        @test "metal_negative" ∈ names
        @test "base" ∈ names
        @test "writeable_area" ∈ names
        @test "base_negative" ∈ names
        @test "vacuum" ∈ names
        @test "substrate" ∈ names

        # Verify transitive deps: intermediate names referenced by ops are included
        ops2 =
            [("final", SolidModels.difference_geom!, ("big", ["small1", "small2"], 2, 2))]
        names2 = DeviceLayout.SolidModels._used_group_names(ops2, [])
        @test "final" ∈ names2
        @test "big" ∈ names2
        @test "small1" ∈ names2
        @test "small2" ∈ names2
    end
end

@testitem "Full turns render in SolidModel (#252)" setup = [CommonTestSetup, QuietGmshSetup] begin
    # A 360° turn previously reached OpenCASCADE as a collapsed 2-point polygon and
    # produced a silent zero-area surface; it now renders as two half-annulus surfaces.
    for (sty, nsurf, expected) in [
        (Paths.Trace(10.0μm), 2, 2π * 100 * 10),
        (Paths.CPW(10.0μm, 6.0μm), 4, 2 * 2π * 100 * 6)
    ]
        cs = CoordinateSystem("ring", nm)
        pa = Path(Point(0.0μm, 0.0μm))
        turn!(pa, 360°, 100.0μm, sty)
        place!(cs, pa, SemanticMeta(:ring))
        sm = SolidModel("ring"; overwrite=true)
        render!(sm, cs, zmap=(_) -> 0.0μm)
        tags = SolidModels.entitytags(sm["ring", 2])
        area = sum(SolidModels.gmsh.model.occ.getMass(2, t) for t in tags; init=0.0)
        @test length(tags) == nsurf
        @test area ≈ expected rtol = 1e-6
    end

    @testset "_get_or_add_point! multi-candidate resolution" begin
        # With multiple candidates in the tolerance box, return the closest.
        import SpatialIndexing
        sm = SolidModel("get_or_add_point_multi"; overwrite=true)
        k = SolidModels.kernel(sm)
        cache = SolidModels.PointsCache()
        t1 = SolidModels._get_or_add_point!(
            k,
            0.0,
            0.0,
            0.0,
            cache;
            atol=SolidModels.POINT_MERGE_ATOL
        )
        t2 = SolidModels._get_or_add_point!(
            k,
            0.1,
            0.0,
            0.0,
            cache;
            atol=SolidModels.POINT_MERGE_ATOL
        )
        @test t1 != t2
        # (0.02, 0, 0) with wide atol catches both; closer is t1.
        @test SolidModels._get_or_add_point!(k, 0.02, 0.0, 0.0, cache; atol=1.0) == t1
        # (0.08, 0, 0) with the same wide atol — closer is t2.
        @test SolidModels._get_or_add_point!(k, 0.08, 0.0, 0.0, cache; atol=1.0) == t2
        SolidModels.gmsh.finalize()
    end

    @testset "_get_or_add_point! equidistant tie-break by lower tag" begin
        # If two inserted points are exactly equidistant from the query,
        # R-tree iteration order is not guaranteed deterministic — the
        # returned tag must be the lower one.
        import SpatialIndexing
        sm = SolidModel("get_or_add_point_tie"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        k = SolidModels.kernel(sm)
        cache = SolidModels.PointsCache()
        # Symmetric pair around the origin.
        t_neg = SolidModels._get_or_add_point!(
            k,
            -0.1,
            0.0,
            0.0,
            cache;
            atol=SolidModels.POINT_MERGE_ATOL
        )
        t_pos = SolidModels._get_or_add_point!(
            k,
            0.1,
            0.0,
            0.0,
            cache;
            atol=SolidModels.POINT_MERGE_ATOL
        )
        @test t_neg < t_pos  # insertion order gives ascending tags
        # Query at exact midpoint — both candidates equidistant. Must
        # return the lower tag deterministically.
        @test SolidModels._get_or_add_point!(k, 0.0, 0.0, 0.0, cache; atol=1.0) == t_neg
        SolidModels.gmsh.finalize()
    end

    @testset "_get_or_add_point! recovers from stale RTree tag" begin
        # `k.cut` can retag or delete points after they were inserted into the
        # points_cache. A subsequent lookup that finds a stale tag must fall
        # back to a fresh `add_point` and drop the stale entry from the tree.
        import SpatialIndexing
        sm = SolidModel("get_or_add_point_stale"; overwrite=true)
        SolidModels.set_gmsh_option("General.Verbosity", 0)
        k = SolidModels.kernel(sm)
        cache = SolidModels.PointsCache()
        stale = SolidModels._get_or_add_point!(
            k,
            3.0,
            4.0,
            0.0,
            cache;
            atol=SolidModels.POINT_MERGE_ATOL
        )
        # Simulate `k.cut` removing the point — the RTree still holds the
        # (now-stale) mapping to `stale`, and the live-point snapshot is
        # marked stale exactly the way `_add_to_current_solidmodel!` does
        # after a real `k.cut`.
        k.remove([(0, stale)])
        SolidModels._mark_points_stale!(cache)
        @test try
            k.getBoundingBox(0, stale)
            false
        catch
            true
        end
        # A follow-up query on the same coordinates must return a LIVE tag —
        # `_get_or_add_point!` should detect that the cached candidate is
        # stale and synthesize a fresh point. (OCC may recycle the freed tag
        # value, so we assert liveness rather than tag inequality.)
        fresh = SolidModels._get_or_add_point!(
            k,
            3.0,
            4.0,
            0.0,
            cache;
            atol=SolidModels.POINT_MERGE_ATOL
        )
        @test try
            k.getBoundingBox(0, fresh)
            true
        catch
            false
        end
        # And the tree should now hold exactly one entry for this coordinate,
        # pointing at the live tag (the stale entry was dropped and replaced).
        reg = SpatialIndexing.Rect((2.9, 3.9, -0.1), (3.1, 4.1, 0.1))
        remaining = collect(SpatialIndexing.contained_in(cache.tree, reg))
        @test length(remaining) == 1
        @test remaining[1].val == fresh
        SolidModels.gmsh.finalize()
    end
end

@testitem "Mesh sizing for imported models" setup = [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels:
        dimtags,
        gmsh,
        gmsh_meshsize,
        mesh_respect_lc,
        load_mesh_control_points!,
        set_mesh_size_callback!,
        mesh_control_points,
        clear_mesh_control_points!,
        reset_mesh_control!,
        mesh_grading_default

    # A 10 μm cube as external CAD, imported twice below.
    chip = SolidModel("sizing_chip"; overwrite=true)
    brep = joinpath(tdir, "sizing_box.brep")
    gmsh.model.add("sizing_author")
    gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    # The shape a JSON parser returns for an externally written control-point file.
    doc = Dict(
        "points" => [
            Dict(
                "h_um" => 1.0,
                "alpha" => -1.0,
                "coords_um" => [[0.0, 0.0, 0.0], [10.0, 10.0, 10.0]]
            ),
            Dict("h_um" => 4.0, "alpha" => 0.5, "coords_um" => [[5.0, 5.0, 5.0]])
        ]
    )

    @testset "load_mesh_control_points! fills the field by tier" begin
        tiers = load_mesh_control_points!(doc)
        @test length(tiers) == 2
        @test tiers[1].n == 2 && tiers[2].n == 1
        cp = mesh_control_points()
        @test haskey(cp, (1.0, -1.0)) && length(cp[(1.0, -1.0)]) == 2   # -1 kept: global default
        @test haskey(cp, (4.0, 0.5)) && cp[(4.0, 0.5)][1] == [5.0, 5.0, 5.0]
        # scale applies to sizes and coordinates; clear=false appends.
        load_mesh_control_points!(doc; scale=2.0, clear=false)
        cp = mesh_control_points()
        @test haskey(cp, (2.0, -1.0)) && cp[(2.0, -1.0)][2] == [20.0, 20.0, 20.0]
        @test length(cp[(1.0, -1.0)]) == 2                                # untouched
        @test_throws ArgumentError load_mesh_control_points!(Dict("nope" => []))
        @test_throws ArgumentError load_mesh_control_points!(
            Dict(
                "points" =>
                    [Dict("h_um" => 1.0, "alpha" => -1.0, "coords_um" => [[0.0, 0.0]])]
            )
        )
    end

    @testset "mesh_respect_lc combines with gmsh's proposal" begin
        load_mesh_control_points!(doc)
        args(lc) = (Cint(3), Cint(1), Cdouble(0.0), Cdouble(0.0), Cdouble(0.0), Cdouble(lc))
        @test !mesh_respect_lc()                          # default off
        @test gmsh_meshsize(args(0.25)...) ≈ 1.0          # at a control point of h = 1, lc ignored
        mesh_respect_lc(true)
        @test gmsh_meshsize(args(0.25)...) ≈ 0.25         # gmsh's smaller proposal wins
        @test gmsh_meshsize(args(3.0)...) ≈ 1.0           # control point still wins when smaller
        clear_mesh_control_points!()
        load_mesh_control_points!(Dict("points" => []))
        @test gmsh_meshsize(args(7.0)...) ≈ 7.0           # no control points: lc alone
        reset_mesh_control!()
        @test !mesh_respect_lc()
        @test mesh_grading_default() == 0.75
    end

    @testset "set_mesh_size_callback! sizes an imported model" begin
        # Nodes within 1 μm of the cube corner at the origin. Gmsh's default sizing on a 10 μm
        # cube puts elements of a micron or two there, so only the corner node itself is inside;
        # a 0.25 μm control point at the corner (grading 0.25·(d/0.25)^0.75) packs in dozens.
        function nodes_near_origin()
            _, coords, _ = gmsh.model.mesh.getNodes()
            xyz = reshape(coords, 3, :)
            return count(i -> sqrt(sum(abs2, @view xyz[:, i])) < 1.0, axes(xyz, 2))
        end
        coarse = SolidModel("sizing_coarse"; overwrite=true)
        coarse["part"] = gmsh.model.occ.importShapes(brep)
        gmsh.model.mesh.removeSizeCallback()                 # gmsh default sizing
        gmsh.model.mesh.generate(3)
        n_coarse = nodes_near_origin()

        fine = SolidModel("sizing_fine"; overwrite=true)
        fine["part"] = gmsh.model.occ.importShapes(brep)
        load_mesh_control_points!(
            Dict(
                "points" => [
                    Dict("h_um" => 0.25, "alpha" => -1.0, "coords_um" => [[0.0, 0.0, 0.0]])
                ]
            )
        )
        set_mesh_size_callback!()
        gmsh.model.mesh.generate(3)
        n_fine = nodes_near_origin()
        @test n_coarse <= 3
        @test n_fine >= 20
        gmsh.model.mesh.removeSizeCallback()
        clear_mesh_control_points!()
    end
end

@testitem "SolidModel leaves OpenCASCADE threading off" setup = [CommonTestSetup] begin
    using DeviceLayout.SolidModels

    SolidModel("occ_parallel_a"; overwrite=true)
    @test SolidModels.get_gmsh_number("Geometry.OCCParallel") == 0
    # The option is global to gmsh, so a new model resets a value set for an earlier one.
    SolidModels.set_gmsh_option("Geometry.OCCParallel", 1)
    SolidModel("occ_parallel_b"; overwrite=true)
    @test SolidModels.get_gmsh_number("Geometry.OCCParallel") == 0
end

@testitem "Physical group names survive a stale name registry" setup = [CommonTestSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: gmsh, dimtags, dimgroupdict

    sm = SolidModel("stale_names"; overwrite=true)
    gmsh.model.set_current("stale_names")
    a = gmsh.model.occ.addBox(0, 0, 0, 1, 1, 1)
    b = gmsh.model.occ.addBox(2, 0, 0, 1, 1, 1)
    gmsh.model.occ.synchronize()
    pgname(pg) = gmsh.model.getPhysicalName(pg.dim, pg.grouptag)

    @testset "re-registering a name after the table was wiped" begin
        sm["part"] = [(3, a)]
        @test pgname(sm["part", 3]) == "part"
        # Booleans followed by a synchronize drop group entries but keep their names registered.
        gmsh.model.removePhysicalGroups()
        delete!(dimgroupdict(sm, 3), "part")
        sm["part"] = [(3, b)]
        @test length(dimtags(sm["part", 3])) == 1
        @test pgname(sm["part", 3]) == "part"
    end

    @testset "same name in two dimensions keeps both names" begin
        f = gmsh.model.getBoundary([(3, a)], false, false, false)[1]
        sm["mixed"] = [(2, abs(f[2])), (3, a)]
        @test pgname(sm["mixed", 2]) == "mixed"
        @test pgname(sm["mixed", 3]) == "mixed"
        sm["mixed"] = [(3, b)]                  # replace the dim-3 group only
        @test pgname(sm["mixed", 3]) == "mixed"
        @test pgname(sm["mixed", 2]) == "mixed" # dim-2 name restored after the clear
    end
end

@testitem "_remap_orphans! matches vanished entities by bounding box" setup =
    [CommonTestSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: gmsh, _remap_orphans!

    # OCC occasionally reports an operand as deleted with no successor while a new entity
    # with the same bounding box appears. The recovery is geometric, so it can be exercised
    # without provoking that history: fabricate a vanished operand whose recorded box equals
    # that of entities the model has never seen.
    DT = Tuple{Int32, Int32}
    sm = SolidModel("remap_orphans"; overwrite=true)
    gmsh.model.set_current("remap_orphans")
    a = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    gmsh.model.occ.synchronize()
    box = gmsh.model.getBoundingBox(3, a)
    vanished = DT((3, 999))
    setup() = ([vanished], [DT[]], Dict(vanished => box), Set{DT}())

    @testset "a unique new entity with the same box is adopted" begin
        allents, entmap, boxes_before, ents_before = setup()
        @test_logs (:info, r"recovered 1 of 1") _remap_orphans!(
            entmap,
            allents,
            boxes_before,
            ents_before,
            [3]
        )
        @test entmap[1] == [DT((3, a))]
    end

    @testset "two candidates sharing the box are ambiguous and warned about" begin
        b = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)   # coincident with `a`
        gmsh.model.occ.synchronize()
        allents, entmap, boxes_before, ents_before = setup()
        @test_logs (:warn, r"2 new entities share its bounding box") _remap_orphans!(
            entmap,
            allents,
            boxes_before,
            ents_before,
            [3]
        )
        @test isempty(entmap[1])
    end
end

@testitem "exclude_groups and apply_precedence" setup = [CommonTestSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels:
        gmsh, dimtags, exclude_groups, apply_precedence, _postrender!

    # Model the overlapping memberships left by fragmentation.
    sm = SolidModel("matpart"; overwrite=true)
    v = [gmsh.model.occ.addBox(20i, 0, 0, 10, 10, 10) for i = 0:3]
    gmsh.model.occ.synchronize()
    sm["chip"] = [(3, v[1]), (3, v[2])]
    sm["vacuum"] = [(3, v[2]), (3, v[3]), (3, v[4])]
    sm["annotation"] = [(3, v[4])]
    tagset(g) = Set(Int(t) for (d, t) in dimtags(sm[g, 3]))

    @testset "exclude_groups is a membership difference" begin
        @test Set(Int(t) for (_, t) in exclude_groups(sm, "vacuum", "chip", 3)) ==
              Set(Int.(v[3:4]))
        # Any string type works, alone or in a collection.
        @test Set(
            Int(t) for (_, t) in exclude_groups(sm, "vacuum", split("chip", ","), 3)
        ) == Set(Int.(v[3:4]))
        # Absent excluded groups are skipped, with an info message so typos are visible.
        res = @test_logs (:info, r"\(missing, 3\) is not a physical group") exclude_groups(
            sm,
            "vacuum",
            ["chip", "missing"],
            3
        )
        @test Set(Int(t) for (_, t) in res) == Set(Int.(v[3:4]))
        @test tagset("vacuum") == Set(Int.(v[2:4]))      # read-only: no group changed
        @test (@test_logs (:error, r"not a physical group") exclude_groups(
            sm,
            "missing",
            ["chip"],
            3
        )) == Tuple{Int32, Int32}[]
    end

    @testset "apply_precedence generates exclusion operations" begin
        prec = [("chip", 3), ("vacuum", 3), ("annotation", 3), ("ports", 2)]
        ops = apply_precedence(prec)
        # One op per group below the top of its dimension; "ports" is alone in dimension 2.
        @test [op[1] for op in ops] == ["vacuum", "annotation"]
        @test ops[2][3] == ("annotation", ["chip", "vacuum"], 3)
        @test_throws ArgumentError apply_precedence([("chip", 3), ("chip", 3)])
        @test_throws ArgumentError apply_precedence([("chip", 4)])
        @test isempty(apply_precedence([("chip", 3)]))
    end

    @testset "operations make the groups mutually exclusive" begin
        _postrender!(sm, apply_precedence([("chip", 3), ("vacuum", 3)]))
        @test tagset("chip") == Set(Int.(v[1:2]))
        @test tagset("vacuum") == Set(Int.(v[3:4]))
        @test isempty(intersect(tagset("chip"), tagset("vacuum")))
        @test tagset("annotation") == Set([Int(v[4])])  # unlisted groups are unchanged
        @test gmsh.model.getPhysicalName(3, sm["vacuum", 3].grouptag) == "vacuum"
    end

    @testset "a group left with no entities is removed, its entities kept" begin
        # Assigning the empty result alone would leave the old member in place.
        _postrender!(sm, [("annotation", exclude_groups, ("annotation", ["vacuum"], 3))])
        @test !SolidModels.hasgroup(sm, "annotation", 3)
        @test (3, v[4]) in gmsh.model.getEntities(3)
        @test tagset("vacuum") == Set(Int.(v[3:4]))
    end
end

@testitem "SolidModel verbose rendering (#266)" setup = [CommonTestSetup, QuietGmshSetup] begin
    using Logging
    cs = CoordinateSystem("verbose", nm)
    place!(cs, centered(Rectangle(20μm, 10μm)), :l1)
    postrender_ops = [
        ("ext1", SolidModels.extrude_z!, (:l1, 5μm)),
        # `get_boundary` (used by every bounded `SolidModelTarget`) is oriented by default,
        # so it returns signed tags that the kernel only recognizes unsigned
        ("bnd", SolidModels.get_boundary, ("ext1", 3)),
        ("missing_ext", SolidModels.extrude_z!, (:nonexistent, 5μm))
    ]
    render_verbose(verbose) = begin
        sm = SolidModel("verbose"; overwrite=true)
        logs, _ = Test.collect_test_logs(min_level=Logging.Info) do
            return render!(
                sm,
                cs,
                zmap=(_) -> 0μm,
                postrender_ops=postrender_ops,
                post_fragment_ops=[("bnd_post", SolidModels.get_boundary, ("ext1", 3))],
                verbose=verbose
            )
        end
        return sm, logs
    end

    sm, logs = render_verbose(true)
    msgs = string.(getproperty.(logs, :message))
    # Groups rendered from `cs` are reported with entity count and bounds
    # (bounds are the OpenCASCADE bounding box, so they aren't tight)
    @test any(
        contains.(
            msgs,
            "l1: 1 entities (dim 2) in bounds (x1, y1, z1, x2, y2, z2) = (-10.0, -5."
        )
    )
    # Each postrender operation is reported before it runs, then summarized
    @test any(contains.(msgs, "sm[\"ext1\"] = extrude_z!(sm, :l1, 5 μm)"))
    # Extrusion returns the volume plus its top and lateral boundary surfaces
    @test any(contains.(msgs, "ext1: 6 entities (dim 2, 3)"))
    # An operation with signed tags is summarized without erroring on the bounds query
    @test any(contains.(msgs, "bnd: 6 entities (dim 2) in bounds"))
    # An operation with no result is still summarized rather than erroring
    @test any(contains.(msgs, "missing_ext: 0 entities"))
    # No message generation failed (`@info` reports those as `Error` records)
    @test !any(record -> record.level >= Logging.Error, logs)
    @test any(contains.(msgs, "fragmented dimensions [2, 3]"))
    # Post-fragment operations are reported like postrender operations
    @test any(contains.(msgs, "sm[\"bnd_post\"] = get_boundary(sm, \"ext1\", 3)"))
    @test any(contains.(msgs, "bnd_post: 6 entities (dim 2) in bounds"))
    @test any(contains.(msgs, "render!: done"))
    # Elapsed time comes first, in a fixed-width label, so slow steps can be skimmed for
    @test any(startswith.(msgs, r"\[ +\d+\.\d{3} s\]   l1: "))
    @test any(occursin.(r"^\[ +\d+\.\d{3} s\] render!: done$", msgs))
    # Verbose logging doesn't change the geometry
    @test length(SolidModels.entitytags(sm["ext1", 3])) == 1

    _, quiet_logs = render_verbose(false)
    quiet_msgs = string.(getproperty.(quiet_logs, :message))
    @test !any(contains.(quiet_msgs, "render!:"))
    @test !any(contains.(quiet_msgs, "Executing"))
end

@testitem "fragment_near! bounding-box-pruned fragmentation" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels:
        SolidModel, dimtags, gmsh, fragment_near!, _fragment_three_pass!, GmshNative
    using Unitful: μm

    # A fake "package": two pads (tops at z=10) with a chip resting on them, plus two far-away
    # boxes the chip never touches. Mirrors a package+chip stitch at (tiny) scale.
    function build_package(nm)
        sm = SolidModel(nm; overwrite=true)
        gmsh.model.set_current(nm)
        occ = gmsh.model.occ
        pa = occ.addBox(-40, -40, 0, 30, 30, 10)
        pb = occ.addBox(10, 10, 0, 30, 30, 10)
        ch = occ.addBox(-40, -40, 10, 80, 80, 20)   # rests on both pad tops (z=10)
        f1 = occ.addBox(500, 500, 0, 10, 10, 10)
        f2 = occ.addBox(-500, -500, 0, 10, 10, 10)
        occ.synchronize()
        sm["pad_a"] = [(Int32(3), Int32(pa))]
        sm["pad_b"] = [(Int32(3), Int32(pb))]
        sm["chip"]  = [(Int32(3), Int32(ch))]
        sm["far1"]  = [(Int32(3), Int32(f1))]
        sm["far2"]  = [(Int32(3), Int32(f2))]
        return sm
    end
    boundary_tags(dts) =
        Set(abs(t) for (d, t) in gmsh.model.getBoundary(dts, false, false, false))
    faceset(sm, grp) = boundary_tags(dimtags(sm[grp, 3]))
    shared(sm, a, b) = length(intersect(faceset(sm, a), faceset(sm, b)))
    vtags(sm, grp) = Set(t for (d, t) in dimtags(sm[grp, 3]))
    # Faces on no volume boundary: orphans left by fragmentation, meshed as detached triangles.
    function orphan_faces(sm)
        gmsh.model.set_current(SolidModels.name(sm))
        vf = boundary_tags(gmsh.model.getEntities(3))
        return [t for (_, t) in gmsh.model.getEntities(2) if !(t in vf)]
    end
    function nentities(sm, dim)
        gmsh.model.set_current(SolidModels.name(sm))
        return length(gmsh.model.getEntities(dim))
    end
    # Tag the chip's bottom (z=10) face before fragmenting, like a boundary-condition
    # surface.
    function tag_chip_bottom!(sm)
        ch = only(dimtags(sm["chip", 3]))
        function at_z10(dt)
            bb = gmsh.model.getBoundingBox(dt[1], abs(dt[2]))   # (xmin, ymin, zmin, xmax, ymax, zmax)
            return bb[3] ≈ 10.0 && bb[6] ≈ 10.0
        end
        faces =
            [(d, abs(t)) for (d, t) in gmsh.model.getBoundary([ch], false, false, false)]
        sm["chip_bottom"] = filter(at_z10, faces)
        return nothing
    end
    @testset "fragments with neighbors, leaves the rest untouched" begin
        sm = build_package("tf_pruned")
        far1_before, far2_before = vtags(sm, "far1"), vtags(sm, "far2")
        fragment_near!(sm, "chip")
        @test shared(sm, "chip", "pad_a") == 1      # conformal interface formed
        @test shared(sm, "chip", "pad_b") == 1
        @test shared(sm, "chip", "far1") == 0       # never touched the far boxes
        @test vtags(sm, "far1") == far1_before      # far entities not re-fragmented
        @test vtags(sm, "far2") == far2_before
        gmsh.model.set_current("tf_pruned")
        gmsh.model.mesh.generate(3)
        _, et, _ = gmsh.model.mesh.getElements(3)
        @test sum(length, et) > 0
        @test minimum(gmsh.model.mesh.getElementQualities(reduce(vcat, et))) > 0.1
    end

    @testset "targeted matches global: no orphan entities, dim-2 groups land on real faces" begin
        smg = build_package("tf_global")
        tag_chip_bottom!(smg)
        _fragment_three_pass!(smg)                  # global reference
        @test shared(smg, "chip", "pad_a") == 1
        @test shared(smg, "chip", "pad_b") == 1
        @test isempty(orphan_faces(smg))
        nf_global, nc_global = nentities(smg, 2), nentities(smg, 1)

        smt = build_package("tf_auto_cmp")
        tag_chip_bottom!(smt)
        fragment_near!(smt, "chip"; warn=false)
        # Same entity counts as the global pass and nothing floating.
        @test nentities(smt, 2) == nf_global
        @test nentities(smt, 1) == nc_global
        @test isempty(orphan_faces(smt))
        # The pre-tagged bottom face was split into three pieces (pad_a contact, pad_b
        # contact, remainder), every one of which is a genuine boundary face of the chip.
        cb = Set(t for (_, t) in dimtags(smt["chip_bottom", 2]))
        @test length(cb) == 3
        @test cb ⊆ faceset(smt, "chip")
    end

    @testset "free-standing sheet inside the region is fragmented too" begin
        # A zero-thickness sheet (like a lumped port) in the chip bottom plane, on no volume.
        function with_sheet(nm)
            sm = build_package(nm)
            gmsh.model.set_current(nm)
            sheet = gmsh.model.occ.addRectangle(-40, -40, 10, 80, 80)
            gmsh.model.occ.synchronize()
            sm["sheet"] = [(Int32(2), Int32(sheet))]
            return sm
        end
        smg = with_sheet("tf_sheet_global")
        _fragment_three_pass!(smg)
        n_global = length(dimtags(smg["sheet", 2]))
        @test n_global == 3

        smt = with_sheet("tf_sheet_targeted")
        fragment_near!(smt, "chip"; warn=false)
        sheet_faces = Set(t for (_, t) in dimtags(smt["sheet", 2]))
        @test length(sheet_faces) == n_global
        @test sheet_faces ⊆ faceset(smt, "chip")   # every piece is now a chip boundary face
        @test isempty(orphan_faces(smt))
    end

    @testset "a sheet is a fragment partner even with no other volume nearby" begin
        # One box and a sheet lying on its bottom face, nothing else. The sheet is the only
        # neighbour, so a check that looks for volumes alone would skip the fragment.
        sm = SolidModel("tf_sheet_only"; overwrite=true)
        gmsh.model.set_current("tf_sheet_only")
        box = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
        sheet = gmsh.model.occ.addRectangle(2, 2, 0, 4, 4)
        gmsh.model.occ.synchronize()
        sm["chip"] = [(Int32(3), Int32(box))]
        sm["sheet"] = [(Int32(2), Int32(sheet))]
        @test sheet ∉ faceset(sm, "chip")         # detached before the fragment
        @test_logs fragment_near!(sm, "chip")     # no "nothing to fragment" warning
        sheet_faces = Set(t for (_, t) in dimtags(sm["sheet", 2]))
        @test length(sheet_faces) == 1
        @test sheet_faces ⊆ faceset(sm, "chip")   # imprinted onto the box's bottom face
        @test isempty(orphan_faces(sm))
    end

    # A 1D physical group on an edge of `vol_group`, via volume → faces → curves
    # (getBoundary recursive=true would jump straight to points).
    function tag_edge!(sm, vol_group, edge_group)
        pa = [(Int32(3), only(vtags(sm, vol_group)))]
        faces = gmsh.model.getBoundary(pa, false, false, false)
        curves = gmsh.model.getBoundary(faces, false, false, false)
        sm[edge_group] = [(Int32(1), abs(first(curves)[2]))]
        return nothing
    end

    @testset "lower-dim groups: far preserved, neighborhood no worse than global" begin
        # (a) A 1D group far from the box (on far1) is left exactly untouched.
        sm = build_package("tf_faredge")
        tag_edge!(sm, "far1", "far_edge")
        before = Set(t for (d, t) in dimtags(sm["far_edge", 1]))
        fragment_near!(sm, "chip")
        @test Set(t for (d, t) in dimtags(sm["far_edge", 1])) == before

        # (b) For an edge inside the fragmented neighborhood, targeted is no worse than
        # global. Fragmentation can retag/drop a dim-1 group on a fragmented boundary under
        # either path.
        # `dimtags` queries gmsh's current model, so read each result before building the next.
        sg = build_package("tf_edge_global")
        tag_edge!(sg, "pad_a", "edge_grp")
        _fragment_three_pass!(sg)
        n_global = length(dimtags(sg["edge_grp", 1]))
        st = build_package("tf_edge_targeted")
        tag_edge!(st, "pad_a", "edge_grp")
        fragment_near!(st, "chip")
        @test length(dimtags(st["edge_grp", 1])) == n_global
    end

    @testset "groups on a fragmented volume's boundary outside the region" begin
        # A small box on the middle of a slab's top face. The slab is fragmented (its top
        # face is imprinted), but its other faces and all of its edges lie outside the
        # region.
        function slab_and_top(nm)
            sm = SolidModel(nm; overwrite=true)
            gmsh.model.set_current(nm)
            slab = gmsh.model.occ.addBox(0, 0, 0, 100, 100, 10)
            top = gmsh.model.occ.addBox(40, 40, 10, 20, 20, 5)
            gmsh.model.occ.synchronize()
            sm["slab"] = [(Int32(3), Int32(slab))]
            sm["top"] = [(Int32(3), Int32(top))]
            faces = gmsh.model.getBoundary([(3, slab)], false, false, false)
            sm["slab_faces"] = [(d, abs(t)) for (d, t) in faces]
            curves = gmsh.model.getBoundary(faces, false, false, false)
            sm["slab_edges"] = unique([(d, abs(t)) for (d, t) in curves])
            return sm
        end
        sg = slab_and_top("tf_slab_global")
        _fragment_three_pass!(sg)
        n_edges_global = length(dimtags(sg["slab_edges", 1]))
        @test n_edges_global == 12

        st = slab_and_top("tf_slab_targeted")
        fragment_near!(st, "top")
        # The slab is rebuilt, and gmsh rebinds its faces and edges outside the region under
        # new tags. Fails if the groups do not follow them.
        @test Set(dimtags(st["slab_faces", 2])) == Set((2, t) for t in faceset(st, "slab"))
        @test length(dimtags(st["slab_edges", 1])) == n_edges_global
        @test shared(st, "slab", "top") == 1
    end

    @testset "a large enclosing volume's far boundary is not submitted (#392)" begin
        # A container around a slab carrying `n` pads, fragmented globally once. Its boundary
        # holds the faces of every pad, but a part far from all of them should be fragmented
        # with the container alone, at a cost that does not grow with `n`.
        function container(nm, n)
            sm = SolidModel(nm; overwrite=true)
            gmsh.model.set_current(nm)
            occ = gmsh.model.occ
            vac = occ.addBox(-100, -100, -100, 1000, 1000, 300)
            slab = occ.addBox(0, 0, 0, 800, 800, 50)
            pads = [occ.addBox(60 * i, 0, 50, 20, 20, 5) for i = 0:(n - 1)]
            occ.synchronize()
            faces = gmsh.model.getBoundary([(3, vac)], false, false, false)
            curves = gmsh.model.getBoundary(faces, false, false, false)
            sm["vacuum"] = [(Int32(3), Int32(vac))]
            sm["slab"] = [(Int32(3), Int32(slab))]
            sm["pads"] = [(Int32(3), Int32(p)) for p in pads]
            sm["outer"] = [(d, abs(t)) for (d, t) in faces]
            sm["outer_edges"] = unique([(d, abs(t)) for (d, t) in curves])
            _fragment_three_pass!(sm)
            sm["vacuum"] = setdiff(
                dimtags(sm["vacuum", 3]),
                dimtags(sm["slab", 3]),
                dimtags(sm["pads", 3])
            )
            part = occ.addBox(700, 700, 150, 10, 10, 10)   # floating, far from every pad
            occ.synchronize()
            sm["part"] = [(Int32(3), Int32(part))]
            return sm
        end
        boxes(sm, g, d) = Set(
            round.(gmsh.model.getBoundingBox(dt...); digits=6) for dt in dimtags(sm[g, d])
        )
        n_operands = map((2, 12)) do n
            sm = container("tf_container_$n", n)
            region = [SolidModels.bounds3d(dimtags(sm["part", 3]); delta=1e-3)]
            ops = SolidModels._entities_in_region(sm, [2, 3], region)
            outer, edges = boxes(sm, "outer", 2), boxes(sm, "outer_edges", 1)
            @test (@test_logs min_level = Logging.Warn fragment_near!(sm, "part")) ==
                  dimtags(sm["part", 3])
            # The container's outer faces and edges are rebuilt under new tags; their groups
            # follow them.
            @test length(dimtags(sm["outer", 2])) == 6
            @test boxes(sm, "outer", 2) == outer
            @test length(dimtags(sm["outer_edges", 1])) == 12
            @test boxes(sm, "outer_edges", 1) == edges
            @test length(dimtags(sm["pads", 3])) == n
            vac = setdiff(dimtags(sm["vacuum", 3]), dimtags(sm["part", 3]))
            @test length(vac) == 1
            @test length(intersect(faceset(sm, "part"), boundary_tags(vac))) == 6
            @test isempty(orphan_faces(sm))
            return length(ops)
        end
        # The part, its faces and the container: the pads' faces are not operands.
        @test n_operands[1] == n_operands[2] == 8
    end

    # What `_bystanders` records for a bystander `old` whose geometry was that of `dt` now.
    snapshot(dt) =
        (SolidModels._entity_signature(dt), Tuple(gmsh.model.getBoundingBox(dt...)))
    function tracked(geometry; closure=Set{Tuple{Int32, Int32}}(), tol=1e-4)
        return (;
            shapes=Dict(old => first(g) for (old, g) in geometry),
            boxes=Dict(old => last(g) for (old, g) in geometry),
            closure=Set{Tuple{Int32, Int32}}(closure),
            tol
        )
    end
    entmap = [[(Int32(3), Int32(1))]]   # an operand that maps to none of the entities below

    @testset "a retagged bystander without a unique match is dropped with a warning" begin
        sm = SolidModel("tf_bystander_lost"; overwrite=true)
        gmsh.model.set_current("tf_bystander_lost")
        # Two coincident sheets, so two entities have the same centroid, area and box.
        a = gmsh.model.occ.addRectangle(0, 0, 0, 1, 1)
        gmsh.model.occ.addRectangle(0, 0, 0, 1, 1)
        gmsh.model.occ.synchronize()
        sig, box = snapshot((Int32(2), Int32(a)))
        gone = (Int32(2), Int32(999))   # a bystander whose tag no longer exists
        none_before = Set{Tuple{Int32, Int32}}()
        # Both sheets count as new and match, so neither can be chosen.
        moved =
            @test_logs (:warn, r"2 entities match its centroid and size") SolidModels._retagged_bystanders(
                sm,
                tracked(Dict(gone => (sig, box))),
                none_before,
                entmap
            )
        @test isempty(moved[gone])
        # No new entity matches.
        moved =
            @test_logs (:warn, r"0 entities match its centroid and size") SolidModels._retagged_bystanders(
                sm,
                tracked(Dict(gone => ((first(sig) .+ 100.0, last(sig)), box))),
                none_before,
                entmap
            )
        @test isempty(moved[gone])
    end

    @testset "retagged pieces of a split face are told apart" begin
        # The two triangles of a square split along its diagonal have the same bounding box
        # (as the pieces of a split B-spline face do, whose boxes come from the untrimmed
        # surface), but not the same centroid.
        sm = SolidModel("tf_split_face"; overwrite=true)
        gmsh.model.set_current("tf_split_face")
        occ = gmsh.model.occ
        function triangle(p, q, r)
            pts = [occ.addPoint(x, y, 0) for (x, y) in (p, q, r)]
            loop = occ.addCurveLoop([occ.addLine(pts[i], pts[mod1(i + 1, 3)]) for i = 1:3])
            return (Int32(2), Int32(occ.addPlaneSurface([loop])))
        end
        lower = triangle((0, 0), (100, 0), (100, 100))
        upper = triangle((0, 0), (100, 100), (0, 100))
        occ.synchronize()
        @test collect(gmsh.model.getBoundingBox(lower...)) ≈
              collect(gmsh.model.getBoundingBox(upper...))
        gone = (Int32(2), Int32(999))   # the lower triangle under its old tag
        moved = @test_logs min_level = Logging.Warn SolidModels._retagged_bystanders(
            sm,
            tracked(Dict(gone => snapshot(lower))),
            Set{Tuple{Int32, Int32}}(),
            entmap
        )
        @test moved[gone] == [lower]
        # gmsh can give the rebuilt face a tag that the fragment freed, one from the operands'
        # boundary.
        moved = @test_logs min_level = Logging.Warn SolidModels._retagged_bystanders(
            sm,
            tracked(Dict(gone => snapshot(lower)); closure=[lower, upper]),
            Set([lower, upper]),
            entmap
        )
        @test moved[gone] == [lower]
        # A tag from elsewhere in the model is not a candidate.
        moved = @test_logs (:warn, r"0 entities match") SolidModels._retagged_bystanders(
            sm,
            tracked(Dict(gone => snapshot(lower)); closure=[upper]),
            Set([lower, upper]),
            entmap
        )
        @test isempty(moved[gone])
    end

    @testset "pieces of a B-spline face that swapped tags move with their geometry" begin
        # A sheet splits a B-spline patch into two pieces, whose boxes are both the patch's.
        sm = SolidModel("tf_swapped_tags"; overwrite=true)
        gmsh.model.set_current("tf_swapped_tags")
        occ = gmsh.model.occ
        pts = [occ.addPoint(100i, 100j, 30 * (i == j == 1)) for j = 0:2 for i = 0:2]
        patch = occ.addBSplineSurface(pts, 3)
        sheet = occ.addRectangle(70, 0, -50, 100, 200)
        occ.rotate([(2, sheet)], 70, 0, -50, 0, 1, 0, -pi / 2)
        _, pieces = occ.fragment([(Int32(2), Int32(patch))], [(Int32(2), Int32(sheet))])
        occ.synchronize()
        a, b = first(pieces)
        @test gmsh.model.getType(a...) == "BSpline surface"
        @test collect(gmsh.model.getBoundingBox(a...)) ≈
              collect(gmsh.model.getBoundingBox(b...))
        # Before the fragment, tag `a` held what is now `b`, and the other way round. Both
        # tags survive with the same box, so only the signature shows that they changed.
        moved = @test_logs min_level = Logging.Warn SolidModels._retagged_bystanders(
            sm,
            tracked(Dict(a => snapshot(b), b => snapshot(a)); closure=[a, b]),
            Set([a, b]),
            entmap
        )
        @test moved == Dict(a => [b], b => [a])
    end

    @testset "a square and its rotation share a signature; the box breaks the tie" begin
        sm = SolidModel("tf_tie_break"; overwrite=true)
        gmsh.model.set_current("tf_tie_break")
        occ = gmsh.model.occ
        square = (Int32(2), Int32(occ.addRectangle(0, 0, 0, 10, 10)))
        turned = (Int32(2), Int32(occ.addRectangle(0, 0, 0, 10, 10)))
        occ.rotate([turned], 5, 5, 0, 0, 0, 1, pi / 4)
        occ.synchronize()
        gone = (Int32(2), Int32(999))
        moved = @test_logs min_level = Logging.Warn SolidModels._retagged_bystanders(
            sm,
            tracked(Dict(gone => snapshot(turned))),
            Set{Tuple{Int32, Int32}}(),
            entmap
        )
        @test moved[gone] == [turned]
    end

    @testset "a tag that OCC does not know is not measured" begin
        # gmsh 4.15 can list tags that OCC has dropped. A discrete entity is one too, and
        # OCC throws if asked its mass.
        sm = SolidModel("tf_stale_tag"; overwrite=true)
        gmsh.model.set_current("tf_stale_tag")
        face = (Int32(2), Int32(gmsh.model.occ.addRectangle(0, 0, 0, 1, 1)))
        gmsh.model.occ.synchronize()
        stale = (Int32(2), Int32(gmsh.model.addDiscreteEntity(2)))
        @test stale in gmsh.model.getEntities(2)
        gone = (Int32(2), Int32(999))
        # Both are new, so the stale tag would be measured if it were a candidate.
        moved = @test_logs min_level = Logging.Warn SolidModels._retagged_bystanders(
            sm,
            tracked(Dict(gone => snapshot(face))),
            Set{Tuple{Int32, Int32}}(),
            entmap
        )
        @test moved[gone] == [face]
    end

    @testset "several parts in one call, one box per volume" begin
        # A second part resting on far1, and an overlapping pair between the two parts. A single
        # box around both parts would take in the pair and fragment it; one box per volume
        # leaves it as it was, like everything else outside the region.
        sm = build_package("tf_multi")
        gmsh.model.set_current("tf_multi")
        part = gmsh.model.occ.addBox(500, 500, 10, 10, 10, 5)
        m1 = gmsh.model.occ.addBox(200, 200, 0, 10, 10, 10)
        m2 = gmsh.model.occ.addBox(205, 200, 0, 10, 10, 10)
        gmsh.model.occ.synchronize()
        sm["part"] = [(Int32(3), Int32(part))]
        sm["m1"] = [(Int32(3), Int32(m1))]
        sm["m2"] = [(Int32(3), Int32(m2))]
        far2_before = vtags(sm, "far2")
        res = fragment_near!(sm, ["chip", "part"])
        @test Set(res) == Set(vcat(dimtags(sm["chip", 3]), dimtags(sm["part", 3])))
        @test shared(sm, "chip", "pad_a") == 1
        @test shared(sm, "chip", "pad_b") == 1
        @test shared(sm, "part", "far1") == 1
        @test shared(sm, "m1", "m2") == 0          # outside every part's box: not fragmented
        @test vtags(sm, "far2") == far2_before
    end

    @testset "an entity enclosed by the object is fragmented" begin
        # Boxes around the object's faces alone would miss `inner`, which touches none of them.
        sm = SolidModel("tf_enclosed"; overwrite=true)
        gmsh.model.set_current("tf_enclosed")
        inner = gmsh.model.occ.addBox(10, 10, 10, 10, 10, 10)
        outer = gmsh.model.occ.addBox(0, 0, 0, 30, 30, 30)
        gmsh.model.occ.synchronize()
        sm["inner"] = [(Int32(3), Int32(inner))]
        sm["outer"] = [(Int32(3), Int32(outer))]
        fragment_near!(sm, "outer")
        @test shared(sm, "outer", "inner") == 6
        gmsh.model.mesh.generate(3)
        _, et, _ = gmsh.model.mesh.getElements(3)
        @test minimum(gmsh.model.mesh.getElementQualities(reduce(vcat, et))) > 0.1
    end

    @testset "validation and API" begin
        sm = build_package("tf_valid")
        # Missing group must error (not silently fall back to a global fragment).
        @test_throws ArgumentError fragment_near!(sm, "nope")
        @test_throws ArgumentError fragment_near!(sm, ["chip", "nope"])
        @test_throws ArgumentError fragment_near!(sm, String[])
        # Non-OpenCascade kernel is rejected.
        smn = SolidModel("tf_native", GmshNative(); overwrite=true)
        @test_throws ArgumentError fragment_near!(smn, "chip")
        # Symbol group names are accepted and behave like the String form.
        sm2 = build_package("tf_symbol")
        @test fragment_near!(sm2, :chip) == dimtags(sm2["chip", 3])
        # A SubString is one name, not a list of characters.
        sm4 = build_package("tf_substring")
        @test fragment_near!(sm4, split("chip,x", ",")[1]) == dimtags(sm4["chip", 3])
        # Targeted selection is the default.
        sm3 = build_package("tf_auto")
        far_before = vtags(sm3, "far1")
        fragment_near!(sm3, "chip"; warn=false)
        @test shared(sm3, "chip", "pad_a") == 1
        @test shared(sm3, "chip", "pad_b") == 1
        @test vtags(sm3, "far1") == far_before

        gmsh.model.set_current("tf_valid")
        @test_throws ArgumentError fragment_near!(sm, "chip"; delta=-1μm)
        # A group whose entities were consumed is caught rather than returning [].
        gmsh.model.occ.remove(dimtags(sm["chip", 3]))
        gmsh.model.occ.synchronize()
        @test_throws ArgumentError fragment_near!(sm, "chip")
    end

    @testset "nothing else in the region warns and is a no-op" begin
        sm = SolidModel("tf_isolated"; overwrite=true)
        gmsh.model.set_current("tf_isolated")
        vol = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
        gmsh.model.occ.synchronize()
        sm["chip"] = [(Int32(3), Int32(vol))]
        before = dimtags(sm["chip", 3])
        @test (@test_logs (:warn,) fragment_near!(sm, "chip")) == before
        @test (@test_logs fragment_near!(sm, "chip"; warn=false)) == before
        @test dimtags(sm["chip", 3]) == before
    end

    # Two boxes stacked at z = 0, already conformal, with a group on every dimension that a
    # later imprint could disturb: both volumes, their shared face, and the edges of that face.
    function conformal_stack(nm)
        sm = SolidModel(nm; overwrite=true)
        gmsh.model.set_current(nm)
        lower = gmsh.model.occ.addBox(0, 0, -10, 10, 10, 10)
        upper = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
        gmsh.model.occ.synchronize()
        sm["diel"] = [(Int32(3), Int32(lower))]
        sm["vac"] = [(Int32(3), Int32(upper))]
        _fragment_three_pass!(sm)
        iface = only(intersect(faceset(sm, "diel"), faceset(sm, "vac")))
        sm["interface"] = [(Int32(2), Int32(iface))]
        edges = gmsh.model.getBoundary([(2, iface)], false, false, false)
        sm["interface_edges"] = unique([(d, abs(t)) for (d, t) in edges])
        return sm
    end
    area(sm, grp) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dimtags(sm[grp, 2]))
    volume(sm, grp) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dimtags(sm[grp, 3]))

    @testset "dim=2: a port face is imprinted and every group is kept" begin
        sm = conformal_stack("tf_port")
        gmsh.model.set_current("tf_port")
        port = gmsh.model.occ.addRectangle(2, 2, 0, 4, 4)   # on the shared face
        gmsh.model.occ.synchronize()
        sm["port"] = [(Int32(2), Int32(port))]
        n_volumes = nentities(sm, 3)
        n_edges = length(dimtags(sm["interface_edges", 1]))

        res = @test_logs fragment_near!(sm, "port"; dim=2)  # no "nothing to fragment" warning
        @test Set(res) == Set(dimtags(sm["port", 2]))
        # No duplicate volumes beside the fragments (cf. `fragment_geom!` with defaults).
        @test nentities(sm, 3) == n_volumes
        @test length(vtags(sm, "diel")) == 1 && length(vtags(sm, "vac")) == 1
        @test volume(sm, "diel") ≈ 1000 && volume(sm, "vac") ≈ 1000
        # The port is now a face of both volumes, and the shared face holds the port and the
        # rest of the old face.
        port_faces = Set(t for (_, t) in dimtags(sm["port", 2]))
        @test port_faces ⊆ intersect(faceset(sm, "diel"), faceset(sm, "vac"))
        @test area(sm, "port") ≈ 16
        @test length(dimtags(sm["interface", 2])) == 2
        @test area(sm, "interface") ≈ 100
        # The interface's outer edges lie outside the port and survive as they were.
        @test length(dimtags(sm["interface_edges", 1])) == n_edges
        @test isempty(orphan_faces(sm))
    end

    @testset "dim=2: a port at a corner of the shared face" begin
        # The global pass merges the coincident corner points of the two boxes, and gmsh
        # keeps listing the merged points' tags. The port's region holds one of them.
        sm = conformal_stack("tf_port_corner")
        gmsh.model.set_current("tf_port_corner")
        @test !isempty(setdiff(gmsh.model.getEntities(0), gmsh.model.occ.getEntities(0)))
        port = gmsh.model.occ.addRectangle(0, 0, 0, 4, 4)
        gmsh.model.occ.synchronize()
        sm["port"] = [(Int32(2), Int32(port))]
        fragment_near!(sm, "port"; dim=2)
        port_faces = Set(t for (_, t) in dimtags(sm["port", 2]))
        @test port_faces ⊆ intersect(faceset(sm, "diel"), faceset(sm, "vac"))
        @test area(sm, "port") ≈ 16
        @test area(sm, "interface") ≈ 100
        @test nentities(sm, 3) == 2
        @test isempty(orphan_faces(sm))
    end

    @testset "dim=1: a curve is imprinted into a face" begin
        sm = conformal_stack("tf_curve")
        gmsh.model.set_current("tf_curve")
        a = gmsh.model.occ.addPoint(0, 5, 10)
        b = gmsh.model.occ.addPoint(10, 5, 10)
        line = gmsh.model.occ.addLine(a, b)     # across the top face of `vac`
        gmsh.model.occ.synchronize()
        sm["cut"] = [(Int32(1), Int32(line))]
        top_faces() =
            filter(faceset(sm, "vac")) do t
                bb = gmsh.model.getBoundingBox(2, t)
                return bb[3] ≈ 10 && bb[6] ≈ 10
            end
        @test length(top_faces()) == 1
        fragment_near!(sm, "cut"; dim=1)
        @test length(top_faces()) == 2          # the top face is split along the curve
        curves(ts) = Set(
            abs(t) for
            (_, t) in gmsh.model.getBoundary([(2, f) for f in ts], false, false, false)
        )
        @test Set(t for (_, t) in dimtags(sm["cut", 1])) ⊆ curves(top_faces())
        @test volume(sm, "vac") ≈ 1000
        @test isempty(orphan_faces(sm))
    end

    @testset "dim: validation" begin
        sm = conformal_stack("tf_dim_valid")
        gmsh.model.set_current("tf_dim_valid")
        port = gmsh.model.occ.addRectangle(2, 2, 0, 4, 4)
        gmsh.model.occ.synchronize()
        sm["port"] = [(Int32(2), Int32(port))]
        @test_throws ArgumentError fragment_near!(sm, "port")           # no dim-3 "port"
        @test_throws ArgumentError fragment_near!(sm, "vac"; dim=2)     # no dim-2 "vac"
        @test_throws ArgumentError fragment_near!(sm, "port"; dim=0)
        @test_throws ArgumentError fragment_near!(sm, "port"; dim=4)
    end

    @testset "objects touching only each other are fragmented" begin
        sm = SolidModel("tf_pair"; overwrite=true)
        gmsh.model.set_current("tf_pair")
        a = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
        b = gmsh.model.occ.addBox(10, 0, 0, 10, 10, 10)
        gmsh.model.occ.synchronize()
        sm["a"] = [(Int32(3), Int32(a))]
        sm["b"] = [(Int32(3), Int32(b))]
        faces(g) = Set(
            abs(t) for
            (_, t) in gmsh.model.getBoundary(dimtags(sm[g, 3]), false, false, false)
        )
        @test isempty(intersect(faces("a"), faces("b")))
        @test_logs fragment_near!(sm, ["a", "b"])   # no "nothing to fragment" warning
        @test length(intersect(faces("a"), faces("b"))) == 1
    end
end

@testitem "SolidModel rendering applies entity styles" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout: GeometryEntityStyle, Plain, ToTolerance, WithDirection
    import DeviceLayout.SolidModels: to_primitives, GmshNative

    # A style that grows its entity, implemented through `to_polygons` as the docs recommend
    struct Bias <: GeometryEntityStyle
        d::typeof(1.0μm)
    end
    DeviceLayout.to_polygons(p::Polygon, s::Bias; kwargs...) = only(offset(p, s.d))

    sm = SolidModel("styles_occ"; overwrite=true)
    smg = SolidModel("styles_native", GmshNative(); overwrite=true)
    r = Rectangle(10.0μm, 10.0μm)
    c = Circle(5.0μm)
    grown = Rectangle(Point(-2.0μm, -2.0μm), Point(12.0μm, 12.0μm))

    @testset "Styles without a SolidModel method apply via to_polygons" begin
        @test bounds(to_primitives(sm, Bias(2μm)(r))) ≈ grown
        @test bounds(to_primitives(smg, Bias(2μm)(r))) ≈ grown
        # Rounding on GmshNative
        rr = to_primitives(smg, Rounded(2μm)(r))
        @test length(points(rr)) > 4
        @test Polygons.area(rr) ≈ Polygons.area(to_polygons(Rounded(2μm)(r)))
        # Discretizing a curve on OpenCascade warns; GmshNative discretizes everything anyway
        empty!(DeviceLayout.Curvilinear._curve_loss_warned)
        @test_logs (:warn, r"no OpenCascade `SolidModels.to_primitives` method") to_primitives(
            sm,
            Bias(1μm)(c)
        )
        @test_logs to_primitives(smg, Bias(1μm)(c))
    end

    @testset "ToTolerance renders with its atol" begin
        coarse = to_polygons(c; atol=100nm)
        @test points(to_primitives(smg, ToTolerance(100nm)(c))) == points(coarse)
        @test to_primitives(sm, ToTolerance(100nm)(c)) === c # Native circle kept
    end

    @testset "Geometry-transparent styles keep native curves" begin
        for sty in (Plain(), MeshSized(1μm), WithDirection(0°))
            @test to_primitives(sm, sty(c)) === c
            @test to_primitives(sm, sty(r)) == to_primitives(sm, r)
        end
    end

    @testset "StyleDict on entities without contours" begin
        sd = StyleDict(Rounded(2μm))
        reg = to_primitives(sm, sd(to_polygons(r)))
        @test reg isa CurvilinearRegion
        @test length(reg.exterior.curves) == 4
        native = to_primitives(smg, sd(to_polygons(r)))
        @test Polygons.area(native) ≈ Polygons.area(to_polygons(Rounded(2μm)(r)))
        cp = CurvilinearPolygon(points(r))
        @test length(to_primitives(sm, sd(cp)).exterior.curves) == 4
        native_reg = to_primitives(smg, sd(CurvilinearRegion(cp)))
        @test Polygons.area(only(native_reg)) ≈ Polygons.area(native)
        # Other entities: a `Rectangle` keeps exact arcs and a circle stays an exact
        # ellipse on OpenCascade; on GmshNative they are rounded via `to_polygons`
        @test length(to_primitives(sm, sd(r)).exterior.curves) == 4
        @test Polygons.area(to_primitives(smg, sd(r))) ≈ Polygons.area(native)
        @test to_primitives(sm, sd(c)) === c
        e = Ellipse(Point(0.0μm, 0.0μm), (5.0μm, 3.0μm), 0°)
        pa = Path(0.0μm, 0.0μm)
        straight!(pa, 10.0μm, Paths.SimpleTrace(2.0μm))
        node = pa[1]
        empty!(DeviceLayout.Curvilinear._curve_loss_warned)
        @test (@test_logs to_primitives(sm, sd(e))) === e
        @test (@test_logs to_primitives(sm, sd(node))) isa CurvilinearRegion
        for ent in (e, node)
            @test (@test_logs to_primitives(smg, sd(ent))) isa Polygon
        end
        # Styles at other indices have no contour to apply to
        sd2 = StyleDict()
        sd2[2] = Rounded(1μm)
        @test_throws ArgumentError to_primitives(sm, sd2(r))
        @test_throws ArgumentError to_primitives(smg, sd2(r))
        # Nested inside `Rounded`, which on GmshNative goes through `styled_loop`
        twice = to_primitives(smg, Rounded(1μm)(sd(r)))
        @test Polygons.area(twice) ≈ Polygons.area(native) rtol = 1e-3
    end

    @testset "Nested styles" begin
        rounded_area = Polygons.area(to_polygons(Rounded(2μm)(r)))
        for m in (sm, smg)
            for ent in (MeshSized(1μm)(Rounded(2μm)(r)), Rounded(2μm)(MeshSized(1μm)(r)))
                @test sum(Polygons.area, vcat(to_polygons(to_primitives(m, ent)))) ≈
                      rounded_area
            end
        end
    end

    @testset "Rounded ellipses stay exact" begin
        # An ellipse has no corners, so OpenCascade keeps the native one, without a warning
        empty!(DeviceLayout.Curvilinear._curve_loss_warned)
        @test (@test_logs to_primitives(sm, Rounded(1μm)(c))) === c
        e = Ellipse(Point(0.0μm, 0.0μm), (5.0μm, 3.0μm), 0°)
        @test (@test_logs to_primitives(sm, Rounded(1μm)(e))) === e
    end

    @testset "Styled entities render" begin
        cs = CoordinateSystem("styles", nm)
        place!(cs, Rounded(2μm)(r), SemanticMeta(:rounded))
        place!(cs, Bias(2μm)(r + Point(20μm, 0μm)), SemanticMeta(:biased))
        place!(cs, Rounded(1μm)(c + Point(50μm, 0μm)), SemanticMeta(:circle))
        for m in (sm, smg)
            render!(m, cs; zmap=(_) -> 0μm)
            x0, _, _, x1, _, _ = SolidModels.bounds3d(m["biased", 2])
            @test x1 - x0 ≈ 14 atol = 1e-3 # μm, grown by 2μm on each side
            @test length(SolidModels.get_boundary(m["rounded", 2])) > 4
            @test SolidModels.hasgroup(m, "circle", 2)
        end
    end
end

@testitem "SolidModel verbose rendering through a Schematic" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout, Logging
    # The schematic's logger tees to the `current_logger()` at `plan` time, so the test logger
    # standing in for the console must be installed before planning.
    console = TestLogger(min_level=Logging.Info)
    logdir = mktempdir()
    g = SchematicGraph("verbose_sch")
    add_node!(g, Spacer())
    floorplan = with_logger(console) do
        return plan(g; log_dir=logdir, log_level=Logging.Debug)
    end
    render!(
        floorplan.coordinate_system,
        centered(Rectangle(20μm, 10μm)),
        SemanticMeta(:simulated_area)
    )
    check!(floorplan)
    tech = ProcessTechnology(
        (; simulated_area=GDSMeta(2)),
        (; height=(; simulated_area=-1μm), thickness=(; simulated_area=2μm))
    )
    target = SchematicDrivenLayout.SolidModelTarget(
        tech;
        bounding_layers=[:simulated_area],
        postrender_ops=[("bnd", SolidModels.get_boundary, ("simulated_area_extrusion", 3))],
        solidmodel=true,
        simulation=true
    )
    sm = SolidModel("verbose_sch"; overwrite=true)
    with_logger(console) do
        return render!(sm, floorplan, target; verbose=true)
    end
    msgs = string.(getproperty.(console.logs, :message))
    @test any(
        contains.(msgs, "sm[\"bnd\"] = get_boundary(sm, \"simulated_area_extrusion\", 3)")
    )
    @test any(occursin.(r"^\[ +\d+\.\d{3} s\] render!: done$", msgs))
    # The rendering stage is a line prefix in the log file only, not a keyword on the console
    @test !any(log -> haskey(log.kwargs, :stage), console.logs)
    logfile = read(joinpath(logdir, "verbose_sch.log"), String)
    @test occursin(r"render_solidmodel \| \[Info\] \[ +[\d.]+ s\] render!: done", logfile)

    # Debug messages below the console's level go to the log file only
    SchematicDrivenLayout.reopen_logfile(floorplan, :debug_check)
    with_logger(floorplan.logger) do
        @debug "verbose_sch debug message"
    end
    # ...unless `JULIA_DEBUG` enables them
    withenv("JULIA_DEBUG" => "all") do
        with_logger(floorplan.logger) do
            @debug "verbose_sch JULIA_DEBUG message"
        end
    end
    SchematicDrivenLayout.close_logfile(floorplan)
    console_msgs = string.(getproperty.(console.logs, :message))
    @test !any(contains.(console_msgs, "verbose_sch debug message"))
    @test any(contains.(console_msgs, "JULIA_DEBUG message"))
    @test contains(
        read(joinpath(logdir, "verbose_sch.log"), String),
        "debug_check | [Debug] verbose_sch debug message"
    )
end

@testitem "SolidModel BSpline edges reproduce their BSplines" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout.Curvilinear: CurvilinearPolygon
    const gmsh = SolidModels.gmsh
    stp(p) = ustrip.(μm, [getx(p), gety(p)])
    # Points along every spline edge in the model
    function spline_samples(n)
        curves = [
            t for
            (_, t) in gmsh.model.getEntities(1) if gmsh.model.getType(1, t) == "BSpline"
        ]
        return map(curves) do c
            lo, hi = gmsh.model.getParametrizationBounds(1, c)
            v = gmsh.model.getValue(1, c, collect(range(lo[1], hi[1], length=n)))
            return [v[(3i - 2):(3i - 1)] for i = 1:n]
        end
    end
    # Largest distance from the spline edges to the polyline through `exact`
    function max_deviation(exact)
        segdist(x, a, b) =
            norm(x - (a + clamp(dot(x - a, b - a) / dot(b - a, b - a), 0, 1) * (b - a)))
        function dist(x)
            i = argmin(j -> norm(exact[j] - x), eachindex(exact))
            nbrs = [j for j in (i - 1, i + 1) if checkbounds(Bool, exact, j)]
            return minimum(j -> segdist(x, exact[i], exact[j]), nbrs)
        end
        return maximum(dist, Iterators.flatten(spline_samples(201)))
    end
    renders = (render!, SolidModels.render_conformal!)

    @testset "Two-point BSpline" begin
        # An S-shaped segment whose shape depends on its tangent magnitudes. OCC keeps only
        # the directions of the end tangents `addSpline` is given, which would put this edge
        # 5.6 μm off the BSpline.
        b = Paths.BSpline(
            [Point(0.0μm, 0.0μm), Point(100.0μm, 230.0μm)],
            Point(0.0μm, 450.0μm),
            Point(0.0μm, 450.0μm)
        )
        cp = CurvilinearPolygon(
            [Point(-50.0μm, 0.0μm), b.p[1], b.p[2], Point(-50.0μm, 230.0μm)],
            [b],
            [2]
        )
        exact = [stp(b.r(t)) for t in range(0, 1, length=40001)]
        for render in renders
            cs = CoordinateSystem("bspline_edge", nm)
            place!(cs, cp, :a)
            sm = SolidModel("bspline_edge"; overwrite=true)
            render(sm, cs)
            @test length(spline_samples(2)) == 1
            @test max_deviation(exact) < 1e-6 # 1 pm
            # No control point is left in the model
            @test length(gmsh.model.getEntities(0)) == 4
        end
    end

    # The 4-point S-curve that the offset test below offsets
    s_curve = Paths.BSpline(
        Point.([(0, 0), (40, 20), (80, -20), (120, 20)]) .* μm,
        Point(100.0, 0.0)μm,
        Point(100.0, 0.0)μm
    )

    @testset "BSpline with interior points" begin
        # `addSpline` would interpolate the points with tangent magnitudes of its own,
        # 10.6 μm off the BSpline, and leave them in the model as points.
        b = s_curve
        cp = CurvilinearPolygon(
            [b.p[1], b.p[end], Point(120.0μm, -30.0μm), Point(0.0μm, -30.0μm)],
            [b],
            [1]
        )
        exact = [stp(b.r(t)) for t in range(0, 1, length=40001)]
        for render in renders
            cs = CoordinateSystem("bspline_points", nm)
            place!(cs, cp, :a)
            sm = SolidModel("bspline_points"; overwrite=true)
            render(sm, cs)
            @test length(spline_samples(2)) == 1
            @test max_deviation(exact) < 1e-6 # 1 pm
            @test length(gmsh.model.getEntities(0)) == 4
        end
    end

    @testset "Part of a BSpline" begin
        # After `split`, a BSpline is part of the curve through its points
        L = Paths.pathlength(s_curve)
        for b in (
            Paths.split(s_curve, L / 3)...,
            Paths.reverse(last(Paths.split(s_curve, L / 3)))
        )
            cp = CurvilinearPolygon(
                [Paths.p0(b), Paths.p1(b), Point(60.0μm, -60.0μm)],
                [b],
                [1]
            )
            exact = [stp(b.r(t)) for t in range(0, 1, length=40001)]
            for render in renders
                cs = CoordinateSystem("bspline_part", nm)
                place!(cs, cp, :a)
                sm = SolidModel("bspline_part"; overwrite=true)
                render(sm, cs)
                @test length(spline_samples(2)) == 1
                @test max_deviation(exact) < 1e-6 # 1 pm
            end
        end
    end

    @testset "Part of a BSpline split at one of its points" begin
        # The part has a knot of its parent at 1, up to rounding (0.9999999999999999). The knot
        # inserted at 1 beside it would leave a span OCC rejects as too short.
        b = Paths.BSpline(
            [Point(20.0i, 20.0 * isodd(i))μm for i = 0:7],
            Point(20.0, 0.0)μm,
            Point(20.0, 0.0)μm
        )
        part = Paths.reverse(last(Paths.split(b, Paths.t_to_arclength(b, 4 / 7))))
        cp = CurvilinearPolygon(
            [Paths.p0(part), Paths.p1(part), Point(110.0μm, -100.0μm)],
            [part],
            [1]
        )
        exact = [stp(part.r(t)) for t in range(0, 1, length=40001)]
        for render in renders
            cs = CoordinateSystem("bspline_part_at_point", nm)
            place!(cs, cp, :a)
            sm = SolidModel("bspline_part_at_point"; overwrite=true)
            render(sm, cs)
            @test length(spline_samples(2)) == 1
            @test max_deviation(exact) < 1e-6 # 1 pm
        end
    end

    @testset "Offset BSpline within atol" begin
        # The edges of the BSpline approximation of an offset curve are within `atol` of the
        # offset curve itself, not only DeviceLayout's approximation of it
        seg = Paths.offset(s_curve, 2μm)
        P0, P1 = Paths.p0(seg), Paths.p1(seg)
        cp = CurvilinearPolygon(
            [P0, P1, Point(getx(P1), -30μm), Point(getx(P0), -30μm)],
            [seg],
            [1]
        )
        L = Paths.pathlength(seg)
        exact = [stp(seg(s)) for s in range(zero(L), L, length=40001)]
        for render in renders
            cs = CoordinateSystem("offset_bspline_edge", nm)
            place!(cs, cp, :a)
            sm = SolidModel("offset_bspline_edge"; overwrite=true)
            render(sm, cs)
            @test !isempty(spline_samples(2))
            @test max_deviation(exact) < 1e-3 # 1 nm
        end
    end
end

@testitem "Boolean removal of the surface an extrusion was built from" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    import DeviceLayout.SolidModels: gmsh, dimtags, dimgroupdict
    sq(x0, y0, x1, y1) = Rectangle(Point(x0, y0) * μm, Point(x1, y1) * μm)
    extrude_chip = ("substrate", SolidModels.extrude_z!, ("chip", -100μm))
    # A chip with an opening, extruded into a substrate. With the bump, which overlaps the
    # chip outside the opening, the final fragment has to split the substrate's top face.
    # Every member of every group is an entity the kernel holds
    members_in_kernel(sm) = all(
        dt in gmsh.model.occ.getEntities(d) for d = 0:3 for
        (_, g) in pairs(dimgroupdict(sm, d)) for dt in dimtags(g)
    )
    function render_chip(
        ops;
        bump=true,
        with_strip=false,
        cover=false,
        retained=[("gnd", 2), ("substrate", 3)]
    )
        cs = CoordinateSystem("chip", nm)
        place!(cs, sq(-450, -450, 450, 450), SemanticMeta(:chip))
        place!(cs, sq(-160, -160, 160, 160), SemanticMeta(:open))
        bump && place!(cs, sq(290, 290, 310, 310), SemanticMeta(:bump))
        with_strip && place!(cs, sq(-500, 200, 500, 220), SemanticMeta(:strip))
        cover && place!(cs, sq(-500, -500, 500, 500), SemanticMeta(:cover))
        sm = SolidModel("chip"; overwrite=true)
        render!(
            sm,
            cs;
            map_meta=layer,
            postrender_ops=[extrude_chip, ops...],
            retained_physical_groups=retained
        )
        @test members_in_kernel(sm)
        return sm
    end
    # Each group as (name, dimension, entity count, area or volume), and the entity counts
    function model_summary(sm)
        groups = [
            (
                name,
                d,
                length(dimtags(g)),
                sum(gmsh.model.occ.getMass(dt...) for dt in dimtags(g))
            ) for d = 0:3 for
            (name, g) in pairs(dimgroupdict(sm, d)) if !isempty(dimtags(g))
        ]
        return sort(groups), length.(gmsh.model.getEntities.(0:3))
    end
    function same_model(a, b)
        (groups_a, counts_a), (groups_b, counts_b) = a, b
        return counts_a == counts_b &&
               [g[1:3] for g in groups_a] == [g[1:3] for g in groups_b] &&
               all(
                   isapprox(ga[4], gb[4]; atol=1e-6) for (ga, gb) in zip(groups_a, groups_b)
               )
    end
    D, U, I =
        SolidModels.difference_geom!, SolidModels.union_geom!, SolidModels.intersect_geom!

    @testset "Removing the chip gives the same model as keeping it" begin
        # The removal keywords, and the same without the one that names "chip"
        for (op, args, removal, expected_removal) in [
            (D, ("chip", "open", 2, 2), [:remove_object => true], []),
            (
                D,
                ("chip", "open", 2, 2),
                [:remove_object => true, :remove_tool => true],
                [:remove_tool => true]
            ),
            (U, ("bump", "chip", 2, 2), [:remove_tool => true], []),
            (
                U,
                ("bump", "chip", 2, 2),
                [:remove_object => true, :remove_tool => true],
                [:remove_object => true]
            )
        ]
            expected = model_summary(render_chip([("gnd", op, args, expected_removal...)]))
            @test same_model(
                model_summary(render_chip([("gnd", op, args, removal...)])),
                expected
            )
        end
        groups, _ = model_summary(render_chip([("gnd", D, ("chip", "open", 2, 2))]))
        @test [g[1:2] for g in groups] == [("gnd", 2), ("substrate", 3)]
        @test groups[1][4] ≈ 900^2 - 320^2 # μm²

        # The same with gmsh's own removing cut
        function raw_cut(sm, object, tool)
            out, _ = gmsh.model.occ.cut(
                dimtags(sm[object, 2]),
                dimtags(sm[tool, 2]),
                -1,
                true,
                false
            )
            gmsh.model.occ.synchronize()
            return out
        end
        @test same_model(
            model_summary(render_chip([("gnd", raw_cut, ("chip", "open"))])),
            model_summary(render_chip([("gnd", D, ("chip", "open", 2, 2))]))
        )
    end

    @testset "Renders without the bump are unchanged" begin
        # Values that don't depend on the kernel filter: with one removal and no bump, no
        # tag goes stale
        groups, counts = model_summary(
            render_chip(
                [("gnd", D, ("chip", "open", 2, 2), :remove_object => true)];
                bump=false,
                retained=[]
            )
        )
        @test counts == [12, 16, 7, 1]
        @test [g[1:3] for g in groups] == [
            ("chip", 2, 1),
            ("gnd", 2, 1),
            ("open", 2, 1),
            ("substrate", 2, 5),
            ("substrate", 3, 1)
        ]
        @test groups[2][4] ≈ 900^2 - 320^2 # μm²
        for (args, removal) in [
            (("chip", "open", 2, 2), :remove_object => true),
            (("open", "chip", 2, 2), :remove_tool => true)
        ]
            groups, _ = model_summary(
                render_chip([("gnd", I, args, removal)]; bump=false, retained=[])
            )
            gnd = only(filter(g -> g[1] == "gnd", groups))
            @test gnd[3] == 1
            @test gnd[4] ≈ 320^2 # μm²
        end
    end

    @testset "Chained removals, with and without restrict_to_volume!" begin
        # The second removal makes the surface's tag stale before the final fragment.
        # `SolidModelTarget` runs `restrict_to_volume!` when it has `bounding_layers`.
        restrict = ("substrate", SolidModels.restrict_to_volume!, ("substrate",))
        for bump in (true, false), last_ops in ([], [restrict])
            ops(removal...) = [
                ("gnd", D, ("chip", "open", 2, 2), removal...),
                ("gnd2", D, ("gnd", "strip", 2, 2), removal...),
                last_ops...
            ]
            retained = [("gnd2", 2), ("substrate", 3)]
            expected = model_summary(render_chip(ops(); bump, with_strip=true, retained))
            @test same_model(
                model_summary(
                    render_chip(
                        ops(:remove_object => true);
                        bump,
                        with_strip=true,
                        retained
                    )
                ),
                expected
            )
            gnd2 = only(filter(g -> g[1] == "gnd2", first(expected)))
            @test gnd2[4] ≈ 900^2 - 320^2 - 20 * 900 # μm²
        end
    end

    @testset "get_boundary after removals lacks the removed surface" begin
        # The substrate's whole boundary is 2 × 900² + 4 × 900 × 100 μm²
        boundary = ("bnd", SolidModels.get_boundary, ("substrate", 3))
        retained = [("bnd", 2)]
        single_removal =
            [("gnd", D, ("chip", "open", 2, 2), :remove_object => true), boundary]
        groups, _ = model_summary(render_chip(single_removal; bump=false, retained))
        @test only(groups)[4] ≈ 2 * 900^2 + 4 * 900 * 100 - 320^2 # μm²
        chained_removals = [
            ("gnd", D, ("chip", "open", 2, 2), :remove_object => true),
            ("gnd2", D, ("gnd", "strip", 2, 2), :remove_object => true),
            boundary
        ]
        groups, _ = model_summary(
            render_chip(chained_removals; bump=false, with_strip=true, retained)
        )
        @test only(groups)[4] ≈ 900^2 + 4 * 900 * 100 # μm²
    end

    @testset "A removal that leaves a group without geometry throws" begin
        # With `cover` larger than the substrate, `restrict_to_volume!` after the removal
        # leaves `gnd` a surface the kernel no longer holds
        restrict = ("substrate", SolidModels.restrict_to_volume!, ("substrate",))
        ops = [("gnd", D, ("chip", "open", 2, 2), :remove_object => true), restrict]
        @test_throws "no longer in the model's geometry" render_chip(
            ops;
            bump=false,
            cover=true
        )
        # Without the removal, the same render keeps `gnd`
        groups, _ = model_summary(
            render_chip(
                [("gnd", D, ("chip", "open", 2, 2)), restrict];
                bump=false,
                cover=true
            )
        )
        @test groups[1][1:3] == ("gnd", 2, 1)
        @test groups[1][4] ≈ 900^2 - 320^2 # μm²
    end
end
