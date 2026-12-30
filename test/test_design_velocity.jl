@testsnippet DesignVelocitySetup begin
    const SM = DeviceLayout.SolidModels
    # A fixed rectangular cutout containing a pad whose position and width are parameters.
    function pad_in_cutout(p)
        cs = CoordinateSystem("pad_in_cutout", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        render!(
            cs,
            Rectangle(Point(p.x0, -75μm), Point(p.x0 + p.w, 75μm)),
            SemanticMeta(:pad)
        )
        return cs
    end
    const PAD_P0 = (x0=20.0μm, w=240.0μm)
    # Run `f`, and then restore the Gmsh options `names`, which it may change, even if it
    # fails.
    function with_gmsh_options(f, names...)
        saved = [name => SM.get_gmsh_number(name) for name in names]
        try
            return f()
        finally
            for (name, value) in saved
                SM.set_gmsh_option(name, value)
            end
        end
    end
end

@testitem "Design velocities of polygons" setup = [CommonTestSetup, DesignVelocitySetup] begin
    dv = SM.design_velocities(pad_in_cutout, PAD_P0; zlimits=(-150μm, 150μm))
    @test keys(dv) == (:x0, :w)
    @test SM.parameter_unit(dv.x0) == SM.STP_UNIT
    # Inside the pad, a translation is rigid and a width change is linear in x: P1 harmonic
    # interpolation reproduces both exactly.
    for (x, y) in ((100.0, 0.0), (21.0, 70.0), (259.0, -74.0), (140.0, 10.0))
        @test dv.x0(x, y, 0.0) ≈ [1, 0, 0] atol = 1e-9
        @test dv.w(x, y, 0.0) ≈ [(x - 20) / 240, 0, 0] atol = 1e-9
    end
    # Zero on and outside the fixed cutout, and beyond the profile.
    @test iszero(dv.x0(300.0, 0.0, 0.0))
    @test iszero(dv.x0(0.0, 200.0, 0.0))
    @test iszero(dv.x0(350.0, 0.0, 0.0))
    @test iszero(dv.x0(100.0, 0.0, -150.0))
    @test iszero(dv.x0(100.0, 0.0, 200.0))
    # The profile is linear between the plane and zlimits, and V stays in-plane.
    @test dv.x0(100.0, 0.0, 75.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test dv.x0(100.0, 0.0, -30.0) ≈ [0.8, 0, 0] atol = 1e-9
    # Unitful points, and a matrix of points.
    @test dv.w(140μm, 10μm, 0μm) ≈ dv.w(140.0, 10.0, 0.0)
    X = [100.0 140.0 350.0; 0.0 10.0 0.0; 0.0 75.0 0.0]
    @test dv.w(X) == hcat(dv.w(100.0, 0.0, 0.0), dv.w(140.0, 10.0, 75.0), zeros(3))

    # Combined displacement Σ δp V, with parameter changes in any length unit.
    d = SM.design_displacement(dv, (x0=1μm, w=2000nm))
    @test d(140.0, 10.0, 0.0) ≈ dv.x0(140.0, 10.0, 0.0) + 2 * dv.w(140.0, 10.0, 0.0)
    @test_throws ArgumentError SM.design_displacement(dv, (x0=1.0,))
    @test_throws ArgumentError SM.design_displacement(dv, (y=1μm,))

    # Unitless coordinates (μm) give the same field.
    function unitless(p)
        cs = CoordinateSystem{Float64}("unitless")
        render!(cs, centered(Rectangle(600.0, 400.0)), SemanticMeta(:cutout))
        render!(
            cs,
            Rectangle(Point(p.x0, -75.0), Point(p.x0 + p.w, 75.0)),
            SemanticMeta(:pad)
        )
        return cs
    end
    du = SM.design_velocities(unitless, (x0=20.0, w=240.0); zlimits=(-150, 150))
    @test SM.parameter_unit(du.w) == Unitful.NoUnits
    @test du.w(140.0, 10.0, 0.0) ≈ [0.5, 0, 0] atol = 1e-9

    # The layout is built with parameters of one type, here from integer lengths, so that it
    # is compiled once.
    types = Set{DataType}()
    counted(p) = (push!(types, typeof(p)); pad_in_cutout(p))
    dt = SM.design_velocities(counted, (x0=20μm, w=240μm); zlimits=(-150μm, 150μm))
    @test length(types) == 1
    @test dt.w(140.0, 10.0, 0.0) ≈ dv.w(140.0, 10.0, 0.0) atol = 1e-9

    # Entities that `map_meta` skips do not constrain the field: without the cutout, the
    # field around the pad decays to the window boundary instead.
    dskip = SM.design_velocities(
        pad_in_cutout,
        PAD_P0;
        parameters=(:x0,),
        map_meta=m -> layer(m) == :cutout ? nothing : layername(m),
        zlimits=(-150μm, 150μm)
    )
    @test 0 < dskip.x0(300.0, 0.0, 0.0)[1] < 1 # where the skipped cutout's edge is
    @test iszero(dskip.x0(400.0, 0.0, 0.0)) # outside the default window
end

@testitem "Design velocities of concentric loops" setup =
    [CommonTestSetup, DesignVelocitySetup] begin
    # The loops of a ring have the same centroid and number of vertices: the vertices tell
    # them apart, whatever their order at p0 ± step.
    square(s) = centered(Rectangle(s, s))
    function ring(p)
        cs = CoordinateSystem("ring", μm)
        render!(
            cs,
            Rounded(10μm)(difference2d(square(200μm + p.r), square(100μm))),
            SemanticMeta(:ring)
        )
        return cs
    end
    dv = SM.design_velocities(ring, (r=10.0μm,); zlimits=(-10μm, 10μm))
    @test dv.r(105.0, 0.0, 0.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test dv.r(50.0, 0.0, 0.0) ≈ zeros(3) atol = 1e-12
    loop(s) = [s -s -s s; s s -s -s]
    @test SM._align_loops([loop(100.0), loop(50.0)], [loop(50.0), loop(100.001)]) ==
          [loop(100.001), loop(50.0)]
    # A loop with no unambiguous match.
    @test isnothing(SM._align_loops([loop(100.0)], [loop(50.0)]))
end

@testitem "Design gradients" setup = [CommonTestSetup, DesignVelocitySetup] begin
    import Random
    # The derivatives from a gradient at the nodes of a mesh are those from the velocities
    # at the nodes, for one plane and for the two planes of an extruded pad.
    rng = Random.Xoshiro(1)
    X = [800 .* rand(rng, 2, 2000) .- 400; 400 .* rand(rng, 1, 2000) .- 200]
    G = randn(rng, 3, 2000, 2)
    for thickness in (m -> 0μm, m -> layer(m) == :pad ? 50μm : 0μm)
        dv = SM.design_velocities(pad_in_cutout, PAD_P0; thickness, zlimits=(-150μm, 150μm))
        d = SM.design_gradient(dv, X, G)
        # The adjoint of the harmonic interpolation solves for none of the fields.
        @test all(isnothing(pf.values[]) for v in dv for pf in v.planes)
        @test keys(d) == keys(dv)
        # The adjoint and the fields differ by the solves' tolerance, relative to the terms
        # of the sum.
        for k in keys(dv), q = 1:2
            terms = G[:, :, q] .* dv[k](X)
            @test d[k][q] ≈ sum(terms) atol = 1e-12 * sum(abs, terms)
        end
    end
    # One velocity and one quantity, at positions with units.
    dv = SM.design_velocities(pad_in_cutout, PAD_P0; zlimits=(-150μm, 150μm))
    terms = G[:, :, 1] .* dv.w(X)
    @test SM.design_gradient(dv.w, X .* μm, G[:, :, 1]) ≈ sum(terms) atol =
        1e-12 * sum(abs, terms)
    # Positions and a gradient in the mesh's length unit.
    dmm = SM.design_gradient(dv.w, X ./ 1000, 1000 .* G[:, :, 1]; unit=mm)
    @test dmm ≈ sum(terms) atol = 1e-12 * sum(abs, terms)
    @test_throws ArgumentError SM.design_gradient(dv, X[1:2, :], G)
    @test_throws ArgumentError SM.design_gradient(dv, X, G[:, 1:10, :])
    # A displacement is one solve on each plane, of the sum of the fields' given values.
    dd = SM.design_velocities(pad_in_cutout, PAD_P0; zlimits=(-150μm, 150μm))
    D = SM.design_displacement(dd, (x0=1μm, w=2μm))(X)
    @test all(isnothing(pf.values[]) for v in dd for pf in v.planes)
    @test D ≈ dd.x0(X) .+ 2 .* dd.w(X) rtol = 1e-12
end

@testitem "Design velocities of overlapping and touching geometry" setup =
    [CommonTestSetup, DesignVelocitySetup] begin
    # A rectangle moving diagonally across a fixed one: where their edges cross, the
    # crossing slides along the fixed edge.
    function crossing(p)
        cs = CoordinateSystem("crossing", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:box))
        render!(cs, Rectangle(Point(-100μm, -50μm), Point(0μm, 50μm)), SemanticMeta(:a))
        render!(
            cs,
            Rectangle(Point(-50μm + p.s, -20μm + p.s), Point(50μm + p.s, 20μm + p.s)),
            SemanticMeta(:b)
        )
        return cs
    end
    dv = SM.design_velocities(crossing, (s=0.0μm,); zlimits=(-10μm, 10μm))
    @test dv.s(0.0, 20.0, 0.0) ≈ [0, 1, 0] atol = 1e-9
    @test dv.s(0.0, -20.0, 0.0) ≈ [0, 1, 0] atol = 1e-9
    # The fixed edge between the crossings slides tangentially, and stays fixed beyond.
    @test dv.s(0.0, 0.0, 0.0) ≈ [0, 1, 0] atol = 1e-9
    @test dv.s(0.0, 40.0, 0.0) ≈ [0, 1 / 3, 0] atol = 1e-9
    @test dv.s(-50.0, 50.0, 0.0) ≈ [0, 0, 0] atol = 1e-9
    @test dv.s(50.0, 0.0, 0.0) ≈ [1, 1, 0] atol = 1e-9

    # A pad that touches the cutout's edge and slides along it.
    function sliding(p)
        cs = CoordinateSystem("sliding", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        render!(
            cs,
            Rectangle(Point(p.x0, 100μm), Point(p.x0 + 50μm, 200μm)),
            SemanticMeta(:pad)
        )
        return cs
    end
    dv = SM.design_velocities(sliding, (x0=0.0μm,); zlimits=(-10μm, 10μm))
    @test dv.x0(0.0, 200.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    @test dv.x0(25.0, 200.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    @test iszero(dv.x0(100.0, 200.0, 0.0))
    @test iszero(dv.x0(-100.0, 200.0, 0.0))

    # Coincident entities on several layers, and a clipped polygon with a hole, which is
    # rendered as its contours rather than the keyholed polygon of `to_polygons`.
    function clipped(p)
        cs = CoordinateSystem("clipped", nm)
        area = centered(Rectangle(600μm, 400μm))
        render!(cs, area, SemanticMeta(:area_a))
        render!(cs, area, SemanticMeta(:area_b))
        ring = difference2d(
            centered(Rectangle(200μm + p.r, 200μm + p.r)),
            centered(Rectangle(100μm, 100μm))
        )
        render!(cs, ring, SemanticMeta(:ring))
        return cs
    end
    dv = SM.design_velocities(clipped, (r=0.0μm,); zlimits=(-10μm, 10μm))
    @test dv.r(100.0, 0.0, 0.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test dv.r(100.0, 100.0, 0.0) ≈ [0.5, 0.5, 0] atol = 1e-9
    @test iszero(dv.r(50.0, 0.0, 0.0)) # the fixed hole
    @test iszero(dv.r(0.0, 0.0, 0.0))
end

@testitem "Design velocities of curves from other packages" setup =
    [CommonTestSetup, DesignVelocitySetup] begin
    # A region whose lower side is a quadratic B-spline, as an entity type of this test. Its
    # `to_polygons` samples each part of the spline by its shape, one step for a straight
    # part, or in `pieces` equal steps of the part's parameter.
    struct SplineSide{T} <: DeviceLayout.GeometryEntity{T}
        ctrl::Vector{Point{T}}
        top::T
    end
    SplineSide(ctrl, top) = SplineSide{typeof(1.0μm)}(ctrl, top)
    function DeviceLayout.to_polygons(
        r::SplineSide{T};
        atol=1.0nm,
        pieces=nothing,
        kwargs...
    ) where {T}
        pts = Point{T}[]
        for i = 1:(length(r.ctrl) - 2)
            b0, b1 = (r.ctrl[i] + r.ctrl[i + 1]) / 2, r.ctrl[i + 1]
            b2 = (r.ctrl[i + 1] + r.ctrl[i + 2]) / 2
            bend = b0 - 2 * b1 + b2
            n = something(
                pieces,
                max(1, ceil(Int, sqrt(hypot(bend.x, bend.y) / (4 * atol))))
            )
            append!(
                pts,
                [(1 - t)^2 * b0 + 2t * (1 - t) * b1 + t^2 * b2 for t in (0:(n - 1)) ./ n]
            )
        end
        push!(pts, (r.ctrl[end - 1] + r.ctrl[end]) / 2)
        push!(pts, Point(pts[end].x, r.top), Point(pts[1].x, r.top))
        return Polygon(pts)
    end
    DeviceLayout.transform(r::SplineSide, f::DeviceLayout.Transformation) =
        SplineSide(f.(r.ctrl), r.top)
    Base.convert(::Type{DeviceLayout.GeometryEntity{T}}, r::SplineSide) where {T} =
        SplineSide{T}(convert.(Point{T}, r.ctrl), convert(T, r.top))
    # The height h of the middle control point raises the side by its basis function: 0.5 at
    # x = 60 and 100 μm, the ends of the middle part, and 0.75 in its middle.
    function region(p)
        cs = CoordinateSystem("region", nm)
        ctrl = [Point(40.0μm * j, j == 2 ? p.h : 0.0μm) for j = 0:4]
        place!(cs, SplineSide(ctrl, 30.0μm), SemanticMeta(:region))
        return cs
    end
    zlimits = (-10μm, 10μm)
    # Its curves are taken to be sampled by shape, so h may not change their shape...
    @test_throws r"has_adaptive_curves" SM.design_velocities(region, (h=0.0μm,); zlimits)
    # ...nor when it says so, while with a fixed number of steps the field follows the spline.
    SM.has_adaptive_curves(::SplineSide; pieces=nothing, kwargs...) = isnothing(pieces)
    @test_throws r"has_adaptive_curves" SM.design_velocities(region, (h=0.0μm,); zlimits)
    dv = SM.design_velocities(region, (h=0.0μm,); zlimits, pieces=16)
    @test dv.h(60.0, 0.0, 0.0) ≈ [0, 0.5, 0] atol = 1e-9
    @test dv.h(80.0, 0.0, 0.0) ≈ [0, 0.75, 0] atol = 1e-3
    # A bend that the sampling at the step hides fails too: `a` shifts the region and moves the
    # control points up and down in turn, `bend` times as much, so that each part bends while
    # its ends stay on their line, and a straight part stays one edge at p0 ± step...
    function bent(p; bend=1.0, shift=1.0, wave=0.0μm)
        cs = CoordinateSystem("region", nm)
        ctrl = [Point(40.0μm * j + shift * p.a, (-1)^j * (wave + bend * p.a)) for j = 0:4]
        place!(cs, SplineSide(ctrl, 30.0μm), SemanticMeta(:region))
        return cs
    end
    velocity(f; kwargs...) = SM.design_velocities(f, (a=0.0μm,); zlimits, kwargs...).a
    @test_throws r"has_adaptive_curves" velocity(bent)
    # ...also when no vertex moves...
    @test_throws r"has_adaptive_curves" velocity(p -> bent(p; shift=0.0))
    # ...down to a bend of about a thousandth of the parameter's change.
    @test_throws r"has_adaptive_curves" velocity(p -> bent(p; bend=1e-2))
    @test velocity(p -> bent(p; bend=1e-4))(80.0, 0.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    # A rigid motion passes, also when the step moves curved parts farther than their vertices
    # are apart on the finer sampling, and a fixed sampling follows the bend.
    @test velocity(p -> bent(p; bend=0.0))(80.0, 0.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    wavy(p) = bent(p; bend=0.0, shift=5.0, wave=10.0μm)
    @test velocity(wavy)(80.0, 5.0, 0.0) ≈ [5, 0, 0] atol = 1e-6
    @test velocity(bent; pieces=16)(80.0, 0.0, 0.0) ≈ [1, 0.5, 0] atol = 1e-3
    # A rotation passes too, of a region bounded by a closed quadratic B-spline, like
    # SplineComponents' `SplineRegion`.
    struct SplineLoop{T} <: DeviceLayout.GeometryEntity{T}
        ctrl::Vector{Point{T}}
    end
    function DeviceLayout.to_polygons(r::SplineLoop{T}; atol=1.0nm, kwargs...) where {T}
        n = length(r.ctrl)
        pts = Point{T}[]
        for i = 1:n
            b1 = r.ctrl[mod1(i + 1, n)]
            b0, b2 = (r.ctrl[i] + b1) / 2, (b1 + r.ctrl[mod1(i + 2, n)]) / 2
            bend = b0 - 2 * b1 + b2
            m = max(1, ceil(Int, sqrt(hypot(bend.x, bend.y) / (4 * atol))))
            append!(
                pts,
                [(1 - t)^2 * b0 + 2t * (1 - t) * b1 + t^2 * b2 for t in (0:(m - 1)) ./ m]
            )
        end
        return Polygon(pts)
    end
    DeviceLayout.transform(r::SplineLoop, f::DeviceLayout.Transformation) =
        SplineLoop(f.(r.ctrl))
    Base.convert(::Type{DeviceLayout.GeometryEntity{T}}, r::SplineLoop) where {T} =
        SplineLoop{T}(convert.(Point{T}, r.ctrl))
    hexagon = [Point(100.0μm * cos(k * π / 3), 100.0μm * sin(k * π / 3)) for k = 0:5]
    function turned(p)
        cs = CoordinateSystem("turned", nm)
        loop = DeviceLayout.transform(SplineLoop(hexagon), Rotation(p.θ))
        place!(cs, loop, SemanticMeta(:region))
        return cs
    end
    dθ = SM.design_velocities(turned, (θ=0.0°,); steps=(θ=1e-3°,), zlimits).θ
    # At the middle of a side of the hexagon, a point of the curve, in μm per degree.
    x, y = 75.0, 50.0 * sqrt(3) / 2
    @test dθ(x, y, 0.0) ≈ [-y, x, 0] .* (π / 180) rtol = 1e-6
    # Nor may a declared parameter bend an entity that declares nothing: a pad declares the
    # velocity of its right edge, and `w` also bends a side.
    function declared(p; bend=1.0)
        cs = CoordinateSystem("declared", nm)
        pad = Polygon([
            Point(0.0μm, 0.0μm),
            Point(100.0μm + p.w, 0.0μm),
            Point(100.0μm + p.w, 50.0μm),
            Point(0.0μm, 50.0μm)
        ])
        v = Point(1, 0)
        edges = [1 => [zero(v), v], 2 => [v, v], 3 => [v, zero(v)]]
        place!(cs, SM.WithVelocities(:w => edges)(pad), SemanticMeta(:metal))
        ctrl = [Point(40.0μm * j, 200.0μm + (-1)^j * bend * p.w) for j = 0:4]
        place!(cs, SplineSide(ctrl, 230.0μm), SemanticMeta(:metal))
        return cs
    end
    dw = SM.design_velocities(p -> declared(p; bend=0.0), (w=0.0μm,); zlimits).w
    @test dw(100.0, 25.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    @test_throws r"changes its shape with the declared parameters" SM.design_velocities(
        declared,
        (w=0.0μm,);
        zlimits
    )
    # An entity whose sampling turns adaptive or fixed with the parameter changes topology.
    struct Switch{T} <: DeviceLayout.GeometryEntity{T}
        side::SplineSide{T}
        adaptive::Bool
    end
    DeviceLayout.to_polygons(s::Switch; kwargs...) = to_polygons(s.side; kwargs...)
    DeviceLayout.transform(s::Switch, f::DeviceLayout.Transformation) =
        Switch(DeviceLayout.transform(s.side, f), s.adaptive)
    Base.convert(::Type{DeviceLayout.GeometryEntity{T}}, s::Switch) where {T} =
        Switch{T}(convert(DeviceLayout.GeometryEntity{T}, s.side), s.adaptive)
    SM.has_adaptive_curves(s::Switch; kwargs...) = s.adaptive
    function switched(p, adaptive)
        cs = CoordinateSystem("switched", nm)
        ctrl = [Point(40.0μm * j + p.a, 0.0μm) for j = 0:4]
        place!(cs, Switch(SplineSide(ctrl, 30.0μm), adaptive(p.a)), SemanticMeta(:region))
        return cs
    end
    for adaptive in (a -> a > zero(a), a -> a <= zero(a))
        @test_throws r"samples its curves by their shape changed" velocity(
            p -> switched(p, adaptive)
        )
    end
    # Entities with the same data are skipped; data that cannot be compared, such as data that
    # refer to themselves, count as changed.
    side(y) = SplineSide([Point(0.0μm, y), Point(40.0μm, 0.0μm)], 30.0μm)
    @test SM._same_data(side(1.0μm), side(1.0μm))
    @test !SM._same_data(side(1.0μm), side(1.5μm))
    @test !SM._same_data(side(1.0μm), Rectangle(1μm, 1μm))
    @test SM._same_data(Dict(:a => [1.0]), Dict(:a => [1.0]))
    @test SM._same_data(Vector{Any}(undef, 2), Vector{Any}(undef, 2))
    @test !SM._same_data(Any[1, 2], Vector{Any}(undef, 2))
    mutable struct Link
        next::Any
    end
    l1, l2 = Link(nothing), Link(nothing)
    l1.next, l2.next = l1, l2
    @test !SM._same_data(l1, l2)
    # Entities in a vector take the keywords too.
    ellipse = Ellipse(Point(0.0μm, 0.0μm), (10.0μm, 5.0μm), 0.0°)
    @test SM.has_adaptive_curves([ellipse])
    @test !SM.has_adaptive_curves([ellipse]; Δθ=1°)
    # Entities without curves are not.
    @test !SM.has_adaptive_curves(Rectangle(10μm, 10μm))
    @test !SM.has_adaptive_curves(difference2d(Rectangle(10μm, 10μm), Rectangle(5μm, 5μm)))
    @test !SM.has_adaptive_curves(
        DeviceLayout.Polygons.LineSegment(Point(0μm, 0μm), Point(1μm, 0μm))
    )
end

@testitem "Design velocities of extrusions that touch other geometry" setup =
    [CommonTestSetup, DesignVelocitySetup] begin
    # A flip chip, as with ExamplePDK's bumps: a bump extruded from the bottom chip at z = 0
    # to the top chip at z = 10 μm, and a pad on each chip. `t` widens the top pad, `x` moves
    # the bump, and `s` moves the bump and the top pad's right edge together. The bump moves
    # with its vertices on both planes, so it moves rigidly, and the geometry of each plane
    # constrains only its own field.
    function flipchip(p)
        cs = CoordinateSystem("flipchip", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:topcutout))
        render!(cs, centered(Rectangle(100μm, 100μm)), SemanticMeta(:pad))
        render!(
            cs,
            Rectangle(Point(-20μm + p.x + p.s, -20μm), Point(20μm + p.x + p.s, 20μm)),
            SemanticMeta(:bump)
        )
        render!(
            cs,
            Rectangle(Point(-30μm - p.t / 2, -30μm), Point(30μm + p.t / 2 + p.s, 30μm)),
            SemanticMeta(:toppad)
        )
        return cs
    end
    chips = (
        zmap=m -> layer(m) in (:toppad, :topcutout) ? 10μm : 0μm,
        thickness=m -> layer(m) == :bump ? 10μm : 0μm,
        zlimits=(-100μm, 110μm)
    )
    dv = SM.design_velocities(flipchip, (x=0.0μm, t=0.0μm, s=0.0μm); chips...)
    for z in (0.0, 5.0, 10.0)
        # The fixed bump that lands on the moving top pad's plane stays fixed.
        @test dv.t(20.0, 0.0, z) ≈ zeros(3) atol = 1e-9
        # The moving bump moves rigidly, and the fixed pads that it touches stay fixed.
        @test dv.x(20.0, 0.0, z) ≈ [1, 0, 0] atol = 1e-9
        # The bump and the top pad's edge that move together.
        @test dv.s(20.0, 0.0, z) ≈ [1, 0, 0] atol = 1e-9
    end
    @test dv.t(30.0, 0.0, 10.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test dv.x(30.0, 0.0, 10.0) ≈ zeros(3) atol = 1e-9
    @test dv.x(50.0, 0.0, 0.0) ≈ zeros(3) atol = 1e-9
    @test dv.s(30.0, 0.0, 10.0) ≈ [1, 0, 0] atol = 1e-9
    @test dv.s(50.0, 0.0, 0.0) ≈ zeros(3) atol = 1e-9
    # Each plane where geometry moves has its field, interpolated linearly in z between the
    # planes.
    @test [pf.slab for pf in dv.s.planes] == [(0.0, 0.0), (10.0, 10.0)]
    @test [pf.support for pf in dv.s.planes] == [(-100.0, 10.0), (0.0, 110.0)]
    @test only(dv.t.planes).support == (0.0, 110.0)
    # Pads aligned on both chips, which touch only in projection.
    function aligned(p)
        cs = CoordinateSystem("aligned", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:topcutout))
        render!(cs, centered(Rectangle(60μm, 60μm)), SemanticMeta(:pad))
        render!(
            cs,
            Rectangle(Point(-20μm + p.x, -20μm), Point(20μm + p.x, 20μm)),
            SemanticMeta(:bump)
        )
        render!(cs, centered(Rectangle(60μm + p.t, 60μm)), SemanticMeta(:toppad))
        return cs
    end
    da = SM.design_velocities(aligned, (x=0.0μm, t=0.0μm); chips...)
    @test da.t(30.0, 0.0, 10.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test da.t(30.0, 0.0, 0.0) ≈ zeros(3) atol = 1e-9
    @test da.x(20.0, 0.0, 5.0) ≈ [1, 0, 0] atol = 1e-9
    @test da.x(30.0, 0.0, 10.0) ≈ zeros(3) atol = 1e-9
    # A moving extrusion with a fixed sheet within its heights, in the window: the extrusion
    # is present on each plane it passes through, so that every plane gives its walls their
    # velocity.
    function block(p)
        cs = CoordinateSystem("block", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        render!(
            cs,
            centered(Rectangle(40μm, 40μm), on_pt=Point(p.x, 0μm)),
            SemanticMeta(:block)
        )
        render!(
            cs,
            centered(Rectangle(8μm, 8μm), on_pt=Point(34μm, 0μm)),
            SemanticMeta(:sheet)
        )
        return cs
    end
    db = SM.design_velocities(
        block,
        (x=0.0μm,);
        zmap=m -> layer(m) == :sheet ? 10μm : 0μm,
        thickness=m -> layer(m) == :block ? 20μm : 0μm,
        zlimits=(-100μm, 120μm)
    )
    @test length(db.x.planes) == 3
    for z in (0.0, 5.0, 10.0, 15.0, 20.0)
        @test db.x(20.0, 0.0, z) ≈ [1, 0, 0] atol = 1e-9
    end
    @test db.x(30.0, 0.0, 10.0) ≈ zeros(3) atol = 1e-9
end

@testitem "Design velocities of curves" setup =
    [CommonTestSetup, QuietGmshSetup, DesignVelocitySetup] begin
    # A B-spline trace, which `x0` translates and `y1` reshapes.
    function trace(p)
        cs = CoordinateSystem("trace", nm)
        pa = Path(Point(p.x0, 0μm); α0=0°)
        bspline!(
            pa,
            [Point(p.x0 + 100μm, p.y1), Point(p.x0 + 200μm, 0μm)],
            0°,
            Paths.Trace(2μm)
        )
        place!(cs, pa, SemanticMeta(:metal))
        return cs
    end
    p0 = (x0=0.0μm, y1=50.0μm)
    dv = SM.design_velocities(trace, p0; zlimits=(-100μm, 100μm))
    @test dv.x0(0.0, 1.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    # The trace's edges are offsets of the B-spline, which the solid model approximates, so
    # they are sampled, and `y1` may change their shape. At the spline's middle, where its
    # tangent is horizontal, the upper edge rises with the spline's point, to within the
    # sampling's tolerance.
    @test dv.y1(100.0, 51.0, 0.0) ≈ [0, 1, 0] atol = 1e-6
    # The edges of a tapered turn are not arcs: they are sampled too, and at the end of the
    # turn the outer edge moves out by half the change in width.
    function taper(p)
        cs = CoordinateSystem("taper", nm)
        pa = Path(Point(0μm, 0μm); α0=0°)
        turn!(pa, 90°, 100μm, Paths.TaperTrace(10μm, p.w))
        place!(cs, pa, SemanticMeta(:metal))
        return cs
    end
    dt = SM.design_velocities(taper, (w=4.0μm,); zlimits=(-100μm, 100μm))
    @test dt.w(102.0, 100.0, 0.0) ≈ [0.5, 0, 0] atol = 1e-9
    # Sampled curves are sampled until their chords are within the tolerance: the edges of a
    # route of 2 mm, which 32 chords would miss by microns.
    route = Path(Point(0μm, 0μm); α0=0°)
    bspline!(
        route,
        [Point(600μm, 400μm), Point(1200μm, -300μm), Point(2000μm, 0μm)],
        0°,
        Paths.CPW(10μm, 6μm);
        auto_speed=true
    )
    sampled = [q for l in SM._curve_loops(route[1]) for q in l if q isa SM._SampledPiece]
    @test length(sampled) == 4
    for q in sampled
        m = length(q.points) - 1
        @test m > SM.SAMPLED_CURVE_STEPS
        chord_error = maximum(
            SM._distance_to_segment(q.curve((k - 0.5) / m), q.points[k], q.points[k + 1]) for k = 1:m
        )
        @test chord_error <= SM.CURVE_SAMPLE_ATOL
    end
    # The layouts at p0 ± step are differenced at the samples of p0, however they sample.
    q = first(sampled)
    coarse = SM._resampled(q, (length(q.points) - 1) ÷ 2)
    @test SM._same_structure([[coarse]], [[q]])
    @test maximum(abs, SM._data_difference(coarse, q, q)) < 1e-9
    # Arcs, exactly: the corner radius of a rounded pad. The midpoint of a corner's arc moves
    # by 1/√2 - 1 in x and y.
    function rounded(p)
        cs = CoordinateSystem("rounded", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        place!(cs, Rounded(p.r)(centered(Rectangle(200μm, 150μm))), SemanticMeta(:pad))
        return cs
    end
    dr = SM.design_velocities(rounded, (r=20.0μm,); zlimits=(-100μm, 100μm))
    mid = (80 + 20 / √2, 55 + 20 / √2)
    @test dr.r(mid..., 0.0) ≈ [1 / √2 - 1, 1 / √2 - 1, 0] atol = 1e-9
    # An ellipse, as the solid model keeps it: its radii and the angle of its axis.
    function ellipse(p)
        cs = CoordinateSystem("ellipse", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        render!(cs, Ellipse(Point(0μm, 0μm), (p.a, 40.0μm), p.θ), SemanticMeta(:ellipse))
        return cs
    end
    de = SM.design_velocities(
        ellipse,
        (a=80.0μm, θ=0.0°);
        zlimits=(-100μm, 100μm),
        steps=(θ=0.01°,)
    )
    @test de.a(80.0, 0.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    @test de.a(0.0, 40.0, 0.0) ≈ [0, 0, 0] atol = 1e-9
    @test de.θ(80.0, 0.0, 0.0) ≈ [0, 80π / 180, 0] atol = 1e-6
    @test de.θ(-80cos(π / 6), 40sin(π / 6), 0.0) ≈
          (π / 180) .* [-40sin(π / 6), -80cos(π / 6), 0] atol = 1e-6
    # The pieces of a path node with a turn, and of a rounded rectangle, are those of the
    # primitives that the solid model renders.
    pa = Path(Point(0μm, 0μm); α0=0°)
    straight!(pa, 50μm, Paths.CPW(10μm, 6μm))
    turn!(pa, 90°, 40μm)
    sm = SolidModel("pieces"; overwrite=true)
    for e in (pa[2], Rounded(20μm)(centered(Rectangle(200μm, 150μm))))
        prims = SM.to_primitives(sm, e)
        pieces = reduce(
            vcat,
            [SM._curve_loops(q) for q in (prims isa AbstractVector ? prims : [prims])]
        )
        @test [[SM._data(q) for q in loop] for loop in SM._curve_loops(e)] == [[SM._data(q) for q in loop] for loop in pieces]
    end
end

@testitem "Design velocities of exact curves" setup = [CommonTestSetup, DesignVelocitySetup] begin
    using Unitful: uconvert
    import Random
    import StaticArrays: SVector
    # A region whose lower side is a quadratic B-spline of five control points, as
    # `CurvilinearPolygon`s render it exactly: a 2-point `BSpline` for each part. `h` is the
    # height of the middle control point, which raises the side by its basis function.
    function region(p)
        cs = CoordinateSystem("region", nm)
        c = [Point(40.0μm * j, j == 2 ? uconvert(μm, p.h) : 0.0μm) for j = 0:4]
        parts = [((c[i] + c[i + 1]) / 2, c[i + 1], (c[i + 1] + c[i + 2]) / 2) for i = 1:3]
        top = [Point(parts[end][3].x, 30.0μm), Point(parts[1][1].x, 30.0μm)]
        curves = [
            Paths.BSpline([b0, b2], 2 * (b1 - b0), 2 * (b2 - b1)) for (b0, b1, b2) in parts
        ]
        polygon =
            CurvilinearPolygon([first.(parts); [parts[end][3]]; top], curves, [1, 2, 3])
        place!(cs, MeshSized(2μm)(polygon), SemanticMeta(:region))
        return cs
    end
    basis(x) = (
        t = (x - 20) / 40;
        t < 0 || t > 3 ? 0.0 :
        t < 1 ? t^2 / 2 : t < 2 ? 1 / 2 + (t - 1) - (t - 1)^2 : (3 - t)^2 / 2
    )
    zlimits = (-10μm, 10μm)
    dv = SM.design_velocities(region, (h=0.0μm,); zlimits)
    # Exact on the side, at h = 0 the line y = 0, and between its samples, which the in-plane
    # field interpolates linearly, within 10⁻³ of the largest velocity just off it.
    @test maximum(abs(dv.h(x, 0.0, 0.0)[2] - basis(x)) for x = 20:0.25:140) < 1e-12
    @test maximum(abs(dv.h(x, 0.001, 0.0)[2] - basis(x)) for x = 20:0.25:140) < 2e-3
    # The parts are curves at any design, so that the derivative is the same where one more
    # nanometre of the spline's bend would add a vertex to its polygon.
    @test SM.design_velocities(region, (h=4.0nm,); zlimits).h(80.0, 0.003, 0.0) ≈
          [0, 0.75, 0] atol = 1e-6
    # At points of the curves, such as the nodes of a mesh, the velocity is the curves' own,
    # exactly, here on the side bent by h = 8 μm: the B-spline's point at u ∈ [0, 3].
    db = SM.design_velocities(region, (h=8.0μm,); zlimits)
    ctrl = [SVector(40.0 * j, j == 2 ? 8.0 : 0.0) for j = 0:4]
    function on_side(u)
        i = min(floor(Int, u), 2) + 1
        t = u - (i - 1)
        b0, b1, b2 =
            (ctrl[i] + ctrl[i + 1]) / 2, ctrl[i + 1], (ctrl[i + 1] + ctrl[i + 2]) / 2
        return (1 - t)^2 * b0 + 2t * (1 - t) * b1 + t^2 * b2
    end
    us = range(0, 3, length=301)
    @test maximum(abs(db.h(on_side(u)..., 0.0)[2] - basis(20 + 40u)) for u in us) < 1e-12
    # Off the sheet's plane, the point is not on the curve, and the field gives it.
    @test db.h(on_side(1.5)..., 5.0)[2] ≈ 0.75 / 2 atol = 1e-3
    # The gradient at nodes on the curve is contracted with the curve's velocities.
    rng = Random.Xoshiro(5)
    X = hcat(
        reduce(hcat, [[on_side(u)..., 0.0] for u in us]),
        [
            160 .* rand(rng, 1, 300)
            40 .* rand(rng, 1, 300) .- 5
            10 .* rand(rng, 1, 300) .- 5
        ]
    )
    G = randn(rng, 3, size(X, 2))
    terms = G .* db.h(X)
    @test SM.design_gradient(db.h, X, G) ≈ sum(terms) atol = 1e-12 * sum(abs, terms)
    @test SM.design_displacement(db, (h=2μm,))(X) ≈ 2 .* db.h(X) atol = 1e-12

    # A B-spline of four points, whose second point `y` moves: at the points of the curve,
    # its velocity is the derivative of the curve at a fixed parameter.
    spline(y) = Paths.BSpline(
        [
            Point(0.0μm, 0.0μm),
            Point(50.0μm, y),
            Point(100.0μm, -20.0μm),
            Point(150.0μm, 0.0μm)
        ],
        Point(100.0μm, 0.0μm),
        Point(100.0μm, 0.0μm)
    )
    function wave(p)
        cs = CoordinateSystem("wave", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        pts = [
            Point(0.0μm, 0.0μm),
            Point(150.0μm, 0.0μm),
            Point(150.0μm, 60.0μm),
            Point(0.0μm, 60.0μm)
        ]
        place!(cs, CurvilinearPolygon(pts, [spline(p.y)], [1]), SemanticMeta(:wave))
        return cs
    end
    dw = SM.design_velocities(wave, (y=20.0μm,); zlimits)
    h = 1e-3μm
    for t in (0.1, 0.3, 0.5, 0.7, 0.9)
        x = spline(20.0μm).r(t)
        v = (spline(20.0μm + h).r(t) - spline(20.0μm - h).r(t)) / 2h
        @test dw.y(ustrip(μm, x.x), ustrip(μm, x.y), 0.0)[1:2] ≈ [v.x, v.y] atol = 1e-8
    end
    # Where the curve crosses another entity's edge, here that of a fixed strip at y = 10 μm,
    # the point is on both, and the field gives it the velocity of the crossing, which
    # slides along the fixed edge, instead of the curve's own.
    function crossed(p)
        cs = wave(p)
        render!(cs, Rectangle(Point(-20μm, 10μm), Point(170μm, 12μm)), SemanticMeta(:strip))
        return cs
    end
    dc = SM.design_velocities(crossed, (y=20.0μm,); zlimits)
    function rising(lo, hi) # the curve's parameter where it rises through y = 10 μm
        for _ = 1:60
            mid = (lo + hi) / 2
            spline(20.0μm).r(mid).y < 10μm ? (lo = mid) : (hi = mid)
        end
        return lo
    end
    tc = rising(0.0, 0.5)
    xc = spline(20.0μm).r(tc)
    own = (spline(20.0μm + h).r(tc) - spline(20.0μm - h).r(tc)) / 2h
    vc = dc.y(ustrip(μm, xc.x), ustrip(μm, xc.y), 0.0)
    @test abs(own.y) > 0.1
    @test abs(vc[2]) < 1e-2 * abs(own.y)
    # The polygon's other edges are fixed.
    @test iszero(dw.y(0.0, 30.0, 0.0)) && iszero(dw.y(150.0, 30.0, 0.0))
    # The pieces are those of the polygon, through styles that leave its geometry unchanged.
    polygon = CurvilinearPolygon(
        [Point(0.0μm, 0.0μm), Point(150.0μm, 0.0μm), Point(150.0μm, 60.0μm)],
        [spline(20.0μm)],
        [1]
    )
    @test length.(SM._curve_loops(polygon)) == [5] # three spans of the spline and two lines
    @test SM._curve_loops(MeshSized(1μm)(polygon))[1][2].points ==
          SM._curve_loops(polygon)[1][2].points
    @test isnothing(SM._curve_loops(CurvilinearPolygon(points(Rectangle(10μm, 10μm)))))
    # Optional styles are chosen as the rendering options say, and ellipses are kept unless
    # discretized, as `to_primitives` does.
    optional = DeviceLayout.OptionalStyle(
        DeviceLayout.Plain(),
        :simulation;
        false_style=DeviceLayout.NoRender(),
        default=false
    )(
        polygon
    )
    @test length.(SM._curve_loops(optional; simulation=true)) == [5]
    @test isnothing(SM._curve_loops(optional))
    e = Ellipse(Point(0.0μm, 0.0μm), (10.0μm, 5.0μm), 0.0°)
    @test !isnothing(SM._curve_loops(e)) && isnothing(SM._curve_loops(e; Δθ=1°))
    @test !isnothing(SM._curve_loops(e; Δθ=1°, rounded=true))
    @test isnothing(SM._curve_loops(e; rounded=false))
    # A step that changes the kind of a curve changes the layout's topology.
    function kinked(p)
        cs = CoordinateSystem("kinked", nm)
        pts = [Point(0.0μm, 0.0μm), Point(150.0μm, 0.0μm), Point(150.0μm, 60.0μm)]
        n = p.y > 20μm ? 3 : 2
        curve = Paths.BSpline(
            [Point(0.0μm, 0.0μm), Point(50.0μm, p.y), Point(150.0μm, 0.0μm)][[
                1:(n - 1)
                3
            ]],
            Point(100.0μm, 0.0μm),
            Point(100.0μm, 0.0μm)
        )
        place!(cs, CurvilinearPolygon(pts, [curve], [1]), SemanticMeta(:wave))
        return cs
    end
    @test_throws r"changed in number or kind" SM.design_velocities(
        kinked,
        (y=20.0μm,);
        zlimits
    )
end

@testitem "Declared design velocities" setup =
    [CommonTestSetup, QuietGmshSetup, DesignVelocitySetup] begin
    using Unitful: uconvert
    import Random
    # The quadratic B-spline region, with the velocities of `h` declared: the middle control
    # point c₃ moves up, and with it the last control point of part 1, ((c₂ + c₃) / 2), all
    # of part 2, and the first of part 3.
    function region(p; scale=1.0, pad=false, x0=0.0μm)
        cs = CoordinateSystem("region", nm)
        c = [Point(40.0μm * j + x0, j == 2 ? uconvert(μm, p.h) : 0.0μm) for j = 0:4]
        parts = [((c[i] + c[i + 1]) / 2, c[i + 1], (c[i + 1] + c[i + 2]) / 2) for i = 1:3]
        top = [Point(parts[end][3].x, 30.0μm), Point(parts[1][1].x, 30.0μm)]
        curves = [
            Paths.BSpline([b0, b2], 2 * (b1 - b0), 2 * (b2 - b1)) for (b0, b1, b2) in parts
        ]
        polygon =
            CurvilinearPolygon([first.(parts); [parts[end][3]]; top], curves, [1, 2, 3])
        O, U = Point(0.0, 0.0), Point(0.0, scale)
        v = [1 => [O, O, U / 2], 2 => [U / 2, U, U / 2], 3 => [U / 2, O, O]]
        place!(cs, SM.WithVelocities(polygon, :h => v), SemanticMeta(:region))
        pad && render!(
            cs,
            Rectangle(Point(-50μm, 0μm), Point(-40μm, 10μm + p.h)),
            SemanticMeta(:pad)
        )
        return cs
    end
    zlimits = (-10μm, 10μm)
    # Two layouts check the declaration, and none are needed for the derivative.
    calls = Ref(0)
    counted(p) = (calls[] += 1; region(p))
    dv = SM.design_velocities(counted, (h=0.0μm,); zlimits)
    @test calls[] == 3
    calls[] = 0
    SM.design_velocities(counted, (h=0.0μm,); zlimits, check=false)
    @test calls[] == 1
    # They are the velocities of differences of the control points.
    function undeclared(p)
        cs = region(p)
        DeviceLayout.elements(cs)[1] = DeviceLayout.unstyled(DeviceLayout.elements(cs)[1])
        return cs
    end
    du = SM.design_velocities(undeclared, (h=0.0μm,); zlimits)
    X = [
        160 .* rand(Random.Xoshiro(2), 1, 200) .+ 0
        40 .* rand(Random.Xoshiro(3), 1, 200) .- 5
        zeros(1, 200)
    ]
    @test dv.h(X) ≈ du.h(X) atol = 1e-9
    # A wrong declaration, unless it is not checked, and an entity that moves with `h` but
    # declares nothing.
    @test_throws r"do not give its change" SM.design_velocities(
        p -> region(p; scale=1.01),
        (h=0.0μm,);
        zlimits
    )
    @test SM.design_velocities(
        p -> region(p; scale=1.01),
        (h=0.0μm,);
        zlimits,
        check=false
    ).h(
        80.0,
        0.0,
        0.0
    ) ≈ [0, 0.7575, 0] atol = 1e-9
    @test_throws r"declares no velocities" SM.design_velocities(
        p -> region(p; pad=true),
        (h=0.0μm,);
        zlimits
    )
    # Parameters without declarations are differenced, here a translation of the region.
    dx = SM.design_velocities(p -> region(p; x0=p.x0), (h=0.0μm, x0=0.0μm); zlimits)
    @test dx.x0(80.0, 10.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    @test dx.h(80.0, 0.0, 0.0) ≈ [0, 0.75, 0] atol = 1e-9
    # A placement that reflects the region carries the velocities with it: (x, y) is
    # reflected to (x, -y), then turned to (y, x).
    function placed(p)
        cs = CoordinateSystem("placed", nm)
        addref!(cs, sref(region(p), Point(0μm, 0μm); xrefl=true, rot=90°))
        return cs
    end
    dp = SM.design_velocities(placed, (h=0.0μm,); zlimits)
    @test dp.h(0.0, 80.0, 0.0) ≈ [0.75, 0, 0] atol = 1e-9
    @test dp.h(0.0, 60.0, 0.0) ≈ [0.5, 0, 0] atol = 1e-9
    # The style leaves the rendering unchanged.
    styled = only(DeviceLayout.elements(region((h=0.0μm,))))
    @test to_polygons(styled) == to_polygons(DeviceLayout.unstyled(styled))
    sm = SolidModel("declared"; overwrite=true)
    @test SM.to_primitives(sm, styled) isa CurvilinearRegion
    # A straight edge moves linearly, so a declaration that bends it is an error, as is one
    # that gives a shared vertex two velocities.
    @test_throws r"must be a curve" SM.WithVelocities(
        Rectangle(10μm, 10μm),
        :h => [1 => [Point(0, 0), Point(0, 1), Point(0, 0)]]
    )
    @test_throws r"different velocities" SM.WithVelocities(
        Rectangle(10μm, 10μm),
        :h => [1 => [Point(0, 0), Point(0, 1)]]
    )
    # Declarations refer to the entity's geometry: not under a style that changes it, nor
    # around one, nor twice for one edge.
    O, U = Point(0.0, 0.0), Point(0.0, 1.0)
    rect = Rectangle(10μm, 10μm)
    @test_throws r"styles keep their geometry" SM.WithVelocities(
        Rounded(1μm)(rect),
        :h => [1 => [O, O]]
    )
    @test_throws r"changes the entity's geometry" SM._declared_edges(
        Rounded(1μm)(SM.WithVelocities(rect, :h => [i => [U, U] for i = 1:4]))
    )
    @test_throws r"twice" SM.WithVelocities(rect, :h => [1 => [O, O], 1 => [O, O]])
    # A vertex's velocity may be given in different units on its two edges.
    a, b = Point(1.0μm, 0.0μm), Point(1000.0nm, 0.0nm)
    @test SM.WithVelocities(
        rect,
        :u => [1 => [a, a], 2 => [b, b], 3 => [a, a], 4 => [b, b]]
    ) isa DeviceLayout.StyledEntity
    # A B-spline of three points, its middle one declared to move, by the velocities of its
    # poles: those of the B-spline of the points' and tangents' velocities, by linearity. In a
    # placement that reflects it, the declared and differenced velocities agree.
    spline(y) = Paths.BSpline(
        [Point(0.0μm, 0.0μm), Point(60.0μm, y), Point(120.0μm, 0.0μm)],
        Point(100.0μm, 0.0μm),
        Point(100.0μm, 0.0μm)
    )
    vpoles = first(Paths._clamped_bspline(Paths.BSpline([O, U, O], O, O)))
    function bump(p; declare=true)
        cs = CoordinateSystem("bump", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        pts = [
            Point(0.0μm, 0.0μm),
            Point(120.0μm, 0.0μm),
            Point(120.0μm, 50.0μm),
            Point(0.0μm, 50.0μm)
        ]
        polygon = CurvilinearPolygon(pts, [spline(p.y)], [1])
        e = declare ? SM.WithVelocities(polygon, :y => [1 => vpoles]) : polygon
        inner = CoordinateSystem("inner", nm)
        place!(inner, e, SemanticMeta(:bump))
        addref!(cs, sref(inner, Point(10μm, -20μm); xrefl=true, rot=30°))
        return cs
    end
    dd = SM.design_velocities(bump, (y=20.0μm,); zlimits)
    df = SM.design_velocities(p -> bump(p; declare=false), (y=20.0μm,); zlimits)
    Xr = [400 .* rand(Random.Xoshiro(7), 2, 500) .- 200; zeros(1, 500)]
    @test maximum(abs, dd.y(Xr) .- df.y(Xr)) < 1e-9
    # The hole of a region, its edges keyed by loop and edge, moving with `x`, in a layout in
    # nm of a region in μm.
    function holed(p; declare=true)
        cs = CoordinateSystem("holed", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        hole = CurvilinearPolygon(
            points(Rectangle(Point(p.x, 0.0μm), Point(p.x + 40μm, 30μm)))
        )
        region = CurvilinearRegion(
            CurvilinearPolygon(points(centered(Rectangle(200μm, 150μm)))),
            [hole]
        )
        X = Point(1.0, 0.0)
        e =
            declare ? SM.WithVelocities(region, :x => [(2, i) => [X, X] for i = 1:4]) :
            region
        place!(cs, e, SemanticMeta(:region))
        return cs
    end
    dh = SM.design_velocities(holed, (x=-20.0μm,); zlimits)
    dhf = SM.design_velocities(p -> holed(p; declare=false), (x=-20.0μm,); zlimits)
    @test dh.x(0.0, 10.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    @test maximum(abs, dh.x(Xr) .- dhf.x(Xr)) < 1e-9

    # A closed quadratic B-spline of 240 control points, each moving radially with its own
    # parameter: 3 layouts, and gradients equal to the contraction of the velocities.
    P = 240
    function blob(p)
        cs = CoordinateSystem("blob", nm)
        render!(cs, centered(Rectangle(1000μm, 1000μm)), SemanticMeta(:cutout))
        u = [Point(cos(2π * j / P), sin(2π * j / P)) for j = 1:P]
        c = [(300.0μm + uconvert(μm, p[j])) * u[j] for j = 1:P]
        b(i) = ((c[mod1(i, P)] + c[mod1(i + 1, P)]) / 2, c[mod1(i + 1, P)])
        starts = [first(b(i)) for i = 1:P]
        curves = [
            Paths.BSpline(
                [first(b(i)), first(b(i + 1))],
                2 * (b(i)[2] - first(b(i))),
                2 * (first(b(i + 1)) - b(i)[2])
            ) for i = 1:P
        ]
        polygon = CurvilinearPolygon(starts, curves, collect(1:P))
        O = Point(0.0, 0.0)
        # Control point j is the middle of part j - 1 and an end of parts j - 2 and j.
        v = [
            Symbol("r$j") => [
                mod1(j - 2, P) => [O, O, u[j] / 2],
                mod1(j - 1, P) => [u[j] / 2, u[j], u[j] / 2],
                j => [u[j] / 2, O, O]
            ] for j = 1:P
        ]
        place!(cs, SM.WithVelocities(polygon, v...), SemanticMeta(:blob))
        return cs
    end
    p0 = NamedTuple{Tuple(Symbol("r$j") for j = 1:P)}(Tuple(0.0μm for _ = 1:P))
    calls[] = 0
    counted_blob(p) = (calls[] += 1; blob(p))
    db = SM.design_velocities(counted_blob, p0; zlimits=(-100μm, 100μm))
    @test calls[] == 3
    # At the end of part j - 1, (c_j + c_{j+1}) / 2, a point moves by half of each.
    j = 10
    e = 300 * (cos(2π * j / P) + cos(2π * (j + 1) / P)) / 2,
    300 * (sin(2π * j / P) + sin(2π * (j + 1) / P)) / 2
    @test db[j](e..., 0.0)[1:2] ≈ [cos(2π * j / P), sin(2π * j / P)] ./ 2 atol = 1e-9
    rng = Random.Xoshiro(4)
    Xb = [800 .* rand(rng, 2, 3000) .- 400; 200 .* rand(rng, 1, 3000) .- 100]
    Gb = randn(rng, 3, 3000)
    dg = SM.design_gradient(db, Xb, Gb)
    # Within the tolerance of the solves, on planes of about 10⁴ vertices.
    for k in (1, 120, 240)
        terms = Gb .* db[k](Xb)
        @test dg[k] ≈ sum(terms) atol = 1e-10 * sum(abs, terms)
    end
end

@testitem "Design velocities in z" setup = [CommonTestSetup, DesignVelocitySetup] begin
    using .SchematicDrivenLayout
    import .SchematicDrivenLayout.ExamplePDK
    import .SchematicDrivenLayout.ExamplePDK: LayerVocabulary
    import Random
    # The pad's thickness `t` moves its top plane, everywhere in x and y, and `w` its edge:
    # the vertical field is the plane's velocity, interpolated linearly in z between planes.
    pad(p) = pad_in_cutout((x0=20.0μm, w=p.w))
    dv = SM.design_velocities(
        pad,
        (t=50.0μm, w=240.0μm);
        thickness=(m, p) -> layer(m) == :pad ? p.t : 0μm,
        zlimits=(-150μm, 150μm)
    )
    @test dv.t(100.0, 0.0, 50.0) ≈ [0, 0, 1] atol = 1e-12
    @test dv.t(100.0, 0.0, 25.0) ≈ [0, 0, 0.5] atol = 1e-12
    @test dv.t(300.0, 300.0, 100.0) ≈ [0, 0, 0.5] atol = 1e-12
    @test iszero(dv.t(100.0, 0.0, 0.0)) && iszero(dv.t(100.0, 0.0, -10.0))
    @test dv.w(140.0, 10.0, 25.0) ≈ [0.5, 0, 0] atol = 1e-9
    rng = Random.Xoshiro(6)
    X = [800 .* rand(rng, 2, 500) .- 400; 300 .* rand(rng, 1, 500) .- 150]
    G = randn(rng, 3, 500)
    for k in (:t, :w)
        terms = G .* dv[k](X)
        @test SM.design_gradient(dv[k], X, G) ≈ sum(terms) atol = 1e-12 * sum(abs, terms)
    end
    @test SM.design_displacement(dv, (t=2μm, w=1μm))(X) ≈ 2 .* dv.t(X) .+ dv.w(X) atol =
        1e-12
    # Through the target: the substrate's depth, a parameter of the technology, moves its
    # bottom, and the substrate stretches between the metal and the simulation box.
    function qubit(p)
        g = SchematicGraph("qubit")
        floorplan = plan(g)
        cs = floorplan.coordinate_system
        render!(cs, centered(Rectangle(600μm, 400μm)), LayerVocabulary.METAL_NEGATIVE)
        render!(cs, centered(Rectangle(240μm, 150μm)), LayerVocabulary.METAL_POSITIVE)
        area = centered(Rectangle(2mm, 2mm))
        for m in (
            LayerVocabulary.SIMULATED_AREA,
            LayerVocabulary.WRITEABLE_AREA,
            LayerVocabulary.CHIP_AREA
        )
            render!(cs, area, m)
        end
        check!(floorplan)
        return floorplan
    end
    t0 = ExamplePDK.singlechip_solidmodel_target()
    function target(p)
        parameters = t0.technology.parameters
        thickness = merge(parameters.thickness, (chip_area=p.depth,))
        technology = SchematicDrivenLayout.ProcessTechnology(
            t0.technology.layer_record,
            merge(parameters, (thickness=thickness,))
        )
        return SchematicDrivenLayout.SolidModelTarget(
            technology,
            (getfield(t0, k) for k in fieldnames(typeof(t0))[2:end])...
        )
    end
    ds = SM.design_velocities(qubit, (depth=525.0μm,), target)
    @test ds.depth(0.0, 0.0, -525.0) ≈ [0, 0, -1] atol = 1e-12
    @test ds.depth(0.0, 0.0, -262.5) ≈ [0, 0, -0.5] atol = 1e-12
    @test iszero(ds.depth(0.0, 0.0, 0.0)) && iszero(ds.depth(0.0, 0.0, -1000.0))
end

@testitem "Design velocity errors" setup = [CommonTestSetup, DesignVelocitySetup] begin
    # A pad that detaches from the edge it touches changes the layout's topology.
    function detaching(p)
        cs = CoordinateSystem("detaching", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        render!(
            cs,
            Rectangle(Point(0μm, 100μm + p.y), Point(50μm, 200μm + p.y)),
            SemanticMeta(:pad)
        )
        return cs
    end
    @test_throws r"leaves the edge it lies on" SM.design_velocities(
        detaching,
        (y=0.0μm,);
        zlimits=(-10μm, 10μm)
    )
    # A window that leaves out moving geometry, and one that cuts through a moving edge.
    @test_throws r"does not contain the moving geometry" SM.design_velocities(
        pad_in_cutout,
        PAD_P0;
        zlimits=(-150μm, 150μm),
        window=Rectangle(Point(-300μm, -200μm), Point(100μm, 200μm))
    )
    # A moving vertex inside the window whose edges reach fixed vertices outside it.
    function lead(p)
        cs = CoordinateSystem("lead", nm)
        render!(
            cs,
            Polygon([Point(p.x, 0μm), Point(500μm, -50μm), Point(500μm, 50μm)]),
            SemanticMeta(:lead)
        )
        return cs
    end
    @test_throws r"window cuts a moving edge" SM.design_velocities(
        lead,
        (x=0.0μm,);
        zlimits=(-10μm, 10μm),
        window=centered(Rectangle(400μm, 400μm))
    )
    # A change in the number of entities.
    function appearing(p)
        cs = CoordinateSystem("appearing", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        p.w > 100μm && render!(cs, centered(Rectangle(p.w, 50μm)), SemanticMeta(:pad))
        return cs
    end
    @test_throws r"number of rendered entities changed" SM.design_velocities(
        appearing,
        (w=100.0μm,);
        zlimits=(-10μm, 10μm)
    )
    # A parameter that lifts the pad off the plane of its cutout splits the plane.
    @test_throws r"moves in z with some of its geometry only" SM.design_velocities(
        p -> pad_in_cutout(PAD_P0),
        (z=0.0μm,);
        zmap=(m, p) -> layer(m) == :pad ? p.z : 0μm,
        zlimits=(-10μm, 10μm)
    )
    # Nothing bounds the profile without zlimits.
    @test_throws r"pass `zlimits`" SM.design_velocities(pad_in_cutout, PAD_P0)
    # Parameters must be continuous, known, and have a step if they are not lengths.
    @test_throws ArgumentError SM.design_velocities(pad_in_cutout, PAD_P0; parameters=(:h,))
    @test_throws r"integer" SM.design_velocities(
        p -> pad_in_cutout(PAD_P0),
        (n=3,);
        zlimits=(-10μm, 10μm)
    )
    @test_throws r"give its finite-difference step" SM.design_velocities(
        p -> pad_in_cutout(PAD_P0),
        (θ=10°,);
        zlimits=(-10μm, 10μm)
    )
    # A parameter that moves nothing gives a warning and a zero velocity.
    dv = @test_logs (:warn, r"does not move any rendered geometry") SM.design_velocities(
        (p -> pad_in_cutout(merge(PAD_P0, (x0=p.x0,)))),
        (x0=20.0μm, unused=1.0μm);
        zlimits=(-10μm, 10μm)
    )
    @test isempty(dv.unused.planes)
    @test iszero(dv.unused(100.0, 0.0, 0.0))
    @test dv.x0(100.0, 0.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
end

@testitem "Design velocities from a SolidModelTarget" setup = [CommonTestSetup] begin
    using .SchematicDrivenLayout
    import .SchematicDrivenLayout.ExamplePDK
    import .SchematicDrivenLayout.ExamplePDK: LayerVocabulary
    const SM = DeviceLayout.SolidModels
    # A pair of pads in a ground-plane cutout on the ExamplePDK single-chip target.
    function qubit(p)
        g = SchematicGraph("qubit")
        floorplan = plan(g)
        cs = floorplan.coordinate_system
        render!(cs, centered(Rectangle(600μm, 400μm)), LayerVocabulary.METAL_NEGATIVE)
        for s in (-1, 1)
            render!(
                cs,
                centered(
                    Rectangle(p.width, 150μm),
                    on_pt=Point(s * (p.gap + p.width) / 2, 0μm)
                ),
                LayerVocabulary.METAL_POSITIVE
            )
        end
        area = centered(Rectangle(2mm, 2mm))
        render!(cs, area, LayerVocabulary.SIMULATED_AREA)
        render!(cs, area, LayerVocabulary.WRITEABLE_AREA)
        render!(cs, area, LayerVocabulary.CHIP_AREA)
        check!(floorplan)
        return floorplan
    end
    target = ExamplePDK.singlechip_solidmodel_target()
    p0 = (gap=40.0μm, width=240.0μm)
    dv = SM.design_velocities(qubit, p0, target)
    # The pads move apart by half the change in the gap, and their centers by half the
    # change in their width.
    @test dv.gap(140.0, 0.0, 0.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test dv.gap(-140.0, 0.0, 0.0) ≈ [-0.5, 0, 0] atol = 1e-9
    @test dv.width(140.0, 0.0, 0.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test iszero(dv.gap(400.0, 0.0, 0.0))
    # The profile ends at the substrate's bottom and the simulation box's top.
    pf = only(dv.gap.planes)
    @test pf.slab == (0.0, 0.0)
    @test pf.support == (-525.0, 1000.0)
    @test dv.gap(140.0, 0.0, -262.5) ≈ [0.25, 0, 0] atol = 1e-9
    # zlimits within the technology's planes take precedence.
    dz =
        SM.design_velocities(qubit, p0, target; parameters=(:gap,), zlimits=(-150μm, 150μm))
    @test only(dz.gap.planes).support == (-150.0, 150.0)
    # `only_nodes` and `ignore_nodes` select nodes as `render!` does: node `b`, whose pad's
    # edge moves with `x`, is left out, as a node of another schematic, or by its id...
    function chip(p)
        g = SchematicGraph("chip")
        csa, csb = CoordinateSystem("a", nm), CoordinateSystem("b", nm)
        pad = Rectangle(Point(-300μm, -50μm), Point(-100μm, 50μm))
        render!(csa, pad, LayerVocabulary.METAL_NEGATIVE)
        pad = Rectangle(Point(100μm + p.x, -50μm), Point(300μm, 50μm))
        render!(csb, pad, LayerVocabulary.METAL_NEGATIVE)
        add_node!(g, BasicComponent(csa))
        add_node!(g, BasicComponent(csb))
        sch = plan(g; log_dir=nothing)
        area = centered(Rectangle(2mm, 2mm))
        for m in (
            LayerVocabulary.SIMULATED_AREA,
            LayerVocabulary.WRITEABLE_AREA,
            LayerVocabulary.CHIP_AREA
        )
            render!(sch.coordinate_system, area, m)
        end
        check!(sch)
        return sch
    end
    x0 = (x=0.0μm,)
    @test SM.design_velocities(chip, x0, target).x(100.0, 0.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    a = first(nodes(chip(x0).graph))
    for kw in ((only_nodes=[a],), (only_nodes="a",), (ignore_nodes=[:b],))
        dx = @test_logs (:warn, r"does not move") match_mode = :any SM.design_velocities(
            chip,
            x0,
            target;
            kw...
        )
        @test iszero(dx.x(100.0, 0.0, 0.0))
    end
    # ...or by the target's rendering options.
    fnames = fieldnames(typeof(target))
    fields = Any[getfield(target, k) for k in fnames]
    i = findfirst(==(:rendering_options), fnames)
    fields[i] = merge(target.rendering_options, (only_nodes=["a"],))
    only_a = typeof(target)(fields...)
    dx = @test_logs (:warn, r"does not move") match_mode = :any SM.design_velocities(
        chip,
        x0,
        only_a
    )
    @test iszero(dx.x(100.0, 0.0, 0.0))
end

@testitem "Design velocities with air bridges" setup = [CommonTestSetup] begin
    using .SchematicDrivenLayout
    import .SchematicDrivenLayout.ExamplePDK
    import .SchematicDrivenLayout.ExamplePDK: LayerVocabulary
    const SM = DeviceLayout.SolidModels
    # The single-chip target's staple bridges raise their platforms and legs by 10 μm from
    # the layers of the bridges and their scaffolds.
    target = ExamplePDK.singlechip_solidmodel_target()
    heights = SchematicDrivenLayout._raised_heights(target.postrenderer)
    @test heights == Dict("bridge" => 10μm, "bridge_base" => 10μm)
    # A pad whose right edge `x1` moves, with a bridge across it that moves with it.
    function bridged(p)
        g = SchematicGraph("bridged")
        floorplan = plan(g)
        cs = floorplan.coordinate_system
        render!(cs, centered(Rectangle(600μm, 400μm)), LayerVocabulary.METAL_NEGATIVE)
        render!(
            cs,
            Rectangle(Point(-120μm, -75μm), Point(p.x1, 75μm)),
            LayerVocabulary.METAL_POSITIVE
        )
        for (meta, size) in (
            (LayerVocabulary.BRIDGE, (10μm, 60μm)),
            (LayerVocabulary.BRIDGE_BASE, (12μm, 30μm))
        )
            render!(cs, centered(Rectangle(size...), on_pt=Point(p.x1, 0μm)), meta)
        end
        area = centered(Rectangle(2mm, 2mm))
        for m in (
            LayerVocabulary.SIMULATED_AREA,
            LayerVocabulary.WRITEABLE_AREA,
            LayerVocabulary.CHIP_AREA
        )
            render!(cs, area, m)
        end
        check!(floorplan)
        return floorplan
    end
    dv = SM.design_velocities(bridged, (x1=120.0μm,), target)
    # The metal plane's field is constant up to the platforms, which move with the edge
    # below them, rigidly, and decreases to the box's top beyond.
    pf = only(dv.x1.planes)
    @test pf.slab == (0.0, 10.0)
    @test pf.support == (-525.0, 1000.0)
    for z in (0.0, 5.0, 10.0)
        @test dv.x1(120.0, 10.0, z) ≈ [1, 0, 0] atol = 1e-9
    end
    @test dv.x1(120.0, 10.0, 505.0) ≈ [0.5, 0, 0] atol = 1e-9
    # Without a target, `raised` gives the heights, and geometry inside them is an error.
    function pads(p)
        cs = CoordinateSystem("pads", nm)
        render!(cs, centered(Rectangle(600μm, 400μm)), SemanticMeta(:cutout))
        render!(cs, Rectangle(Point(-120μm, -75μm), Point(p.x1, 75μm)), SemanticMeta(:pad))
        render!(
            cs,
            centered(Rectangle(10μm, 60μm), on_pt=Point(p.x1, 0μm)),
            SemanticMeta(:bridge)
        )
        render!(
            cs,
            centered(Rectangle(20μm, 20μm), on_pt=Point(0μm, 150μm)),
            SemanticMeta(:top)
        )
        return cs
    end
    raised(m) = layer(m) == :bridge ? 5μm : 0μm
    dp = SM.design_velocities(
        pads,
        (x1=120.0μm,);
        raised,
        zmap=m -> 0μm,
        zlimits=(-50μm, 50μm)
    )
    @test only(dp.x1.planes).slab == (0.0, 5.0)
    # Fixed raised geometry needs no slab, such as a box made by extruding a fixed area.
    boxed(m) = layer(m) == :cutout ? 100μm : 0μm
    db = SM.design_velocities(pads, (x1=120.0μm,); raised=boxed, zlimits=(-50μm, 50μm))
    @test only(db.x1.planes).slab == (0.0, 0.0)
    # A platform translated and then extruded is raised to its top, and a union with
    # geometry that is not raised raises none of that.
    ops = [
        ("_p", SM.translate!, ("bridge", 0μm, 0μm, 3μm)),
        ("_p", SM.extrude_z!, ("_p", 2μm, 2)),
        ("all", SM.union_geom!, ("_p", "metal", 2, 2))
    ]
    @test SchematicDrivenLayout._raised_heights(ops) == Dict("bridge" => 5μm)
    # A translation in the plane, or a revolution, moves geometry that the velocities cannot.
    @test_throws r"in the plane" SchematicDrivenLayout._raised_heights([(
        "_p",
        SM.translate!,
        ("bridge", 1μm, 0μm, 3μm)
    )])
    @test_throws r"revolution" SchematicDrivenLayout._raised_heights([(
        "_p",
        SM.revolve!,
        ("bridge", 2, 0μm, 0μm, 0μm, 0, 1, 0, π / 2)
    )])
    # Raised heights that change with the parameters are an error.
    function target_at(p)
        t = ExamplePDK.singlechip_solidmodel_target()
        p.x1 == 120.0μm && return t
        i = findfirst(op -> op[2] === SM.translate!, t.postrenderer)
        op = t.postrenderer[i]
        t.postrenderer[i] = (op[1], op[2], (op[3][1:3]..., op[3][4] + 1μm), op[4:end]...)
        return t
    end
    @test_throws r"change with the parameters" SM.design_velocities(
        bridged,
        (x1=120.0μm,),
        target_at
    )
    @test_throws r"lie within the heights" SM.design_velocities(
        pads,
        (x1=120.0μm,);
        raised,
        zmap=m -> layer(m) == :top ? 3μm : 0μm,
        zlimits=(-50μm, 50μm)
    )
end

@testitem "Design velocities of the single-transmon example" setup = [CommonTestSetup] begin
    const SM = DeviceLayout.SolidModels
    include(joinpath(pkgdir(DeviceLayout), "examples", "SingleTransmon", "schematic.jl"))
    p0 = (cap_length=620.0μm,)
    floorplan0, target = single_transmon_schematic(; p0..., log_dir=nothing)
    # Centered on a fixed point rather than on the floorplan, the simulation domain does not
    # move with the island's length, and the field is constant up to the bridges' height.
    c0 = DeviceLayout.center(floorplan0)
    fixed(p) = first(single_transmon_schematic(; p..., domain_center=c0, log_dir=nothing))
    dv = SM.design_velocities(fixed, p0, target)
    pf = only(dv.cap_length.planes)
    @test pf.slab == (0.0, 10.0)
    corner = DeviceLayout.lowerleft(DeviceLayout.bounds(floorplan0.coordinate_system))
    @test iszero(dv.cap_length(ustrip(μm, corner.x) + 1, ustrip(μm, corner.y) + 1, 0.0))
    @test maximum(abs, SM._values!(pf)) > 0.1
end

@testitem "Design velocities from a flip-chip SolidModelTarget" setup = [CommonTestSetup] begin
    using .SchematicDrivenLayout
    import .SchematicDrivenLayout.ExamplePDK
    import .SchematicDrivenLayout.ExamplePDK: LayerVocabulary
    const SM = DeviceLayout.SolidModels
    # A bump from a pad on the bottom chip to a pad on the top chip of ExamplePDK's flip-chip
    # target. `x` moves the bump, and `t` widens the top pad.
    function chips(p)
        g = SchematicGraph("flipchip")
        floorplan = plan(g)
        cs = floorplan.coordinate_system
        render!(cs, centered(Rectangle(600μm, 400μm)), LayerVocabulary.METAL_NEGATIVE)
        render!(cs, centered(Rectangle(100μm, 100μm)), LayerVocabulary.METAL_POSITIVE)
        render!(
            cs,
            centered(Rectangle(600μm, 400μm)),
            facing(LayerVocabulary.METAL_NEGATIVE)
        )
        render!(
            cs,
            centered(Rectangle(60μm + p.t, 60μm)),
            facing(LayerVocabulary.METAL_POSITIVE)
        )
        render!(
            cs,
            Rectangle(Point(-20μm + p.x, -20μm), Point(20μm + p.x, 20μm)),
            SemanticMeta(:bump)
        )
        area = centered(Rectangle(2mm, 2mm))
        render!(cs, area, LayerVocabulary.SIMULATED_AREA)
        for m in (LayerVocabulary.WRITEABLE_AREA, LayerVocabulary.CHIP_AREA)
            render!(cs, area, m)
            render!(cs, area, facing(m))
        end
        check!(floorplan)
        return floorplan
    end
    target = ExamplePDK.flipchip_solidmodel_target()
    dv = SM.design_velocities(chips, (x=0.0μm, t=0.0μm), target)
    # The bump's planes are the bottom chip's at z = 0 and the top chip's at z = 80 μm.
    @test [pf.slab for pf in dv.x.planes] == [(0.0, 0.0), (80.0, 80.0)]
    @test only(dv.t.planes).slab == (80.0, 80.0)
    for z in (0.0, 40.0, 80.0)
        @test dv.x(20.0, 0.0, z) ≈ [1, 0, 0] atol = 1e-9
        @test dv.t(20.0, 0.0, z) ≈ zeros(3) atol = 1e-9
    end
    @test dv.x(30.0, 0.0, 80.0) ≈ zeros(3) atol = 1e-9
    @test dv.t(30.0, 0.0, 80.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test dv.x(50.0, 0.0, 0.0) ≈ zeros(3) atol = 1e-9
end

@testitem "Design velocities from a SolidModelsExperimental target" setup =
    [CommonTestSetup] begin
    using .SchematicDrivenLayout
    import .SolidModelsExperimental as SME
    const SM = DeviceLayout.SolidModels
    # A metal pad on a 500 μm substrate, which an operation extrudes down.
    stack = SME.SourceStack(
        :metal => SME.SourceLayer(SME.METAL; level=1),
        :substrate => SME.SourceLayer(SME.DIELECTRIC; level=1, thickness=-500μm);
        levels=(1 => 0μm,)
    )
    function pad(p)
        cs = CoordinateSystem("pad", nm)
        place!(cs, centered(Rectangle(600μm, 400μm)), SME.LayerRef(:substrate))
        metal = Rectangle(Point(p.x0, -75μm), Point(p.x0 + p.w, 75μm))
        place!(cs, metal, SME.LayerRef(:metal))
        g = SchematicGraph("pad")
        add_node!(g, BasicComponent(cs))
        return check!(plan(g; log_dir=nothing))
    end
    p0 = (x0=20.0μm, w=240.0μm)
    zlimits = (-600μm, 100μm)
    target = SME.SolidModelTarget(stack, [SME.Extrude(:substrate)])
    dv = SM.design_velocities(pad, p0, target; zlimits)
    # The pad's edges move with `x0` and `w`, and the field decreases to the substrate's
    # bottom.
    @test dv.w(260.0, 0.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    @test dv.w(260.0, 0.0, -250.0) ≈ [0.5, 0, 0] atol = 1e-9
    @test dv.x0(20.0, 0.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    # A target that `render!` refuses: the substrate declares a thickness that no operation
    # extrudes.
    @test_throws r"never extruded" SM.design_velocities(
        pad,
        p0,
        SME.SolidModelTarget(stack);
        zlimits
    )
    # A parameter of the stack, through a function of the parameters: the substrate's depth.
    function deep(p)
        s = SME.SourceStack(
            :metal => SME.SourceLayer(SME.METAL; level=1),
            :substrate => SME.SourceLayer(SME.DIELECTRIC; level=1, thickness=-p.depth);
            levels=(1 => 0μm,)
        )
        return SME.SolidModelTarget(s, [SME.Extrude(:substrate)])
    end
    dd = SM.design_velocities(_ -> pad(p0), (depth=500.0μm,), deep; zlimits).depth
    @test dd(0.0, 0.0, -500.0) ≈ [0, 0, -1] atol = 1e-12
    @test dd(0.0, 0.0, -250.0) ≈ [0, 0, -0.5] atol = 1e-12
    # The operations of the documentation's Imon: a level span, cuts, a boundary and a
    # removal, none of which raises geometry. `s` widens the island.
    imon_stack = SME.SourceStack(
        :metal_neg => SME.SourceLayer(SME.NULL; level=1),
        :metal_pos => SME.SourceLayer(SME.METAL; level=1),
        :chip_outline => SME.SourceLayer(SME.NULL; level=1),
        :substrate => SME.SourceLayer(SME.DIELECTRIC; level=1, thickness=-500μm),
        :bounding_volume =>
            SME.SourceLayer(SME.NULL; level=0 => 1, offset=(-500μm, 500μm));
        levels=(0 => -500μm, 1 => 0μm)
    )
    ops = [
        SME.Extrude(:substrate),
        SME.Extrude(:bounding_volume),
        SME.Cut(:metal_pos, :chip_outline, :metal_neg),
        SME.Cut(:vacuum, :bounding_volume, :substrate),
        SME.GetBoundary(:exterior_boundary, :bounding_volume),
        SME.Remove(:bounding_volume; remove_entities=false)
    ]
    function imon(p)
        cs = CoordinateSystem("imon", nm)
        island = centered(Rectangle(20μm + 2 * p.s, 200μm))
        place!(cs, difference2d(offset(island, 30μm)[1], island), SME.LayerRef(:metal_neg))
        box = centered(Rectangle(500μm, 500μm))
        for l in (:chip_outline, :substrate, :bounding_volume)
            place!(cs, box, SME.LayerRef(l))
        end
        g = SchematicGraph("imon")
        add_node!(g, BasicComponent(cs))
        return check!(plan(g; log_dir=nothing))
    end
    imon_target = SME.SolidModelTarget(imon_stack, ops)
    @test isempty(SME._raised_heights(imon_target))
    ds = SM.design_velocities(imon, (s=0.0μm,), imon_target; zlimits=(-1000μm, 500μm)).s
    @test ds(10.0, 0.0, 0.0) ≈ [1, 0, 0] atol = 1e-9
    @test ds(10.0, 0.0, -250.0) ≈ [0.5, 0, 0] atol = 1e-9
    # A generated layer extruded from the metal raises geometry above the metal's plane, and
    # the field is constant up to its top.
    thick = SME.SolidModelTarget(
        stack,
        [SME.Extrude(:substrate), SME.Fuse(:thick, (:metal,)), SME.Extrude(:thick, 2μm)]
    )
    @test SME._raised_heights(thick) == Dict("metal" => 2μm)
    @test SM.design_velocities(pad, p0, thick; zlimits).w(260.0, 0.0, 1.0) ≈ [1, 0, 0] atol =
        1e-9
    # A layer that an operation removes raises nothing.
    removed = SME.SolidModelTarget(
        stack,
        [
            SME.Extrude(:substrate),
            SME.Translate(:lifted, :metal, 0μm, 0μm, 5μm),
            SME.Remove(:lifted)
        ]
    )
    @test isempty(SME._raised_heights(removed))
    # Moves that the velocities cannot follow are refused.
    moved = SME.SolidModelTarget(
        stack,
        [SME.Extrude(:substrate), SME.Translate(:copy, :metal, 5μm, 0μm, 0μm)]
    )
    @test_throws r"in the plane" SM.design_velocities(pad, p0, moved; zlimits)
    revolved = SME.Revolve(:metal, (0μm, 0μm, 0μm), (0, 1, 0), π / 2)
    @test_throws r"revolution" SME._raised_heights(SME.SolidModelTarget(stack, [revolved]))
    sunk = SME.SolidModelTarget(
        stack,
        [SME.Extrude(:substrate), SME.Translate(:substrate, 0μm, 0μm, -10μm)]
    )
    @test_throws r"beyond its extrusion" SME._raised_heights(sunk)
    # Nodes are selected as for `render!`: without the pad's node, nothing moves.
    function pads(p)
        g = SchematicGraph("pads")
        base, top = CoordinateSystem("base", nm), CoordinateSystem("top", nm)
        place!(base, centered(Rectangle(600μm, 400μm)), SME.LayerRef(:substrate))
        metal = Rectangle(Point(p.x0, -75μm), Point(p.x0 + p.w, 75μm))
        place!(top, metal, SME.LayerRef(:metal))
        add_node!(g, BasicComponent(base))
        add_node!(g, BasicComponent(top))
        return check!(plan(g; log_dir=nothing))
    end
    top = last(nodes(pads(p0).graph))
    @test SM.design_velocities(pads, p0, target; zlimits).w(260.0, 0.0, 0.0) ≈ [1, 0, 0] atol =
        1e-9
    dn = @test_logs (:warn, r"does not move") match_mode = :any SM.design_velocities(
        pads,
        p0,
        target;
        zlimits,
        ignore_nodes=[top]
    )
    @test iszero(dn.w(260.0, 0.0, 0.0))
end

@testitem "Mesh morphing" setup = [CommonTestSetup, QuietGmshSetup, DesignVelocitySetup] begin
    import .SolidModels.gmsh
    # Mesh a box containing the pad, morph it in every supported Gmsh format, and read it
    # back with Gmsh.
    sm = SolidModel("morph_test"; overwrite=true)
    cs = pad_in_cutout(PAD_P0)
    zmap(m) = 0μm
    render!(
        sm,
        cs;
        zmap=zmap,
        postrender_ops=[
            ("above", SM.extrude_z!, ("cutout", 100μm)),
            ("below", SM.extrude_z!, ("cutout", -100μm)),
            ("domain", SM.union_geom!, ("above", "below", 3, 3))
        ]
    )
    dv = SM.design_velocities(pad_in_cutout, PAD_P0; zlimits=(-100μm, 100μm))
    δp = (x0=2μm, w=-5μm)
    d = SM.design_displacement(dv, δp)
    options = (
        "Mesh.ElementOrder",
        "Mesh.HighOrderOptimize",
        "Mesh.Binary",
        "Mesh.MshFileVersion"
    )
    with_gmsh_options(options...) do
        for order in (1, 2)
            SM.mesh_order(order)
            gmsh.model.mesh.clear()
            gmsh.model.mesh.generate(3)
            for (ext, version) in (("msh2", 2.2), ("msh", 4.1)), binary in (0, 1)
                SM.set_gmsh_option("Mesh.Binary", binary)
                SM.set_gmsh_option("Mesh.MshFileVersion", version)
                src = joinpath(tdir, "morph_o$(order)_$(binary).$ext")
                dst = joinpath(tdir, "morph_o$(order)_$(binary)_morphed.$ext")
                save(src, sm)
                q = SM.morph_mesh(src, dst, dv, δp)
                @test gmsh.model.get_current() == "morph_test"
                @test q.num_inverted == 0
                @test q.num_elements > 0
                @test 0.5 < q.min_jacobian_ratio <= 1 <= q.max_jacobian_ratio < 2
                binary == 1 && @test filesize(dst) == filesize(src)
                groups() = [
                    (d, t, gmsh.model.get_physical_name(d, t)) for
                    (d, t) in gmsh.model.get_physical_groups()
                ]
                a = SM._with_mesh(m -> (m, groups()), src, version)
                b = SM._with_mesh(m -> (m, groups()), dst, version)
                @test a[2] == b[2]
                version > 3 && @test a[1].tags == b[1].tags
                X0, X1 = a[1].nodes, SM._corresponding_nodes(a[1], b[1], src, dst)
                @test X1 ≈ X0 .+ d(X0) atol = 1e-12
                @test q.max_displacement ≈ maximum(sqrt.(sum(abs2, X1 .- X0, dims=1)))
                # Nodes on the pad's edges end up on the edges of the pad of the new design.
                x0, w = 20.0, 240.0
                x1, w1 = x0 + 2.0, w - 5.0
                on(a, b) = abs(a - b) < 1e-9
                for j in axes(X0, 2)
                    on(X0[3, j], 0) || continue
                    if (on(X0[1, j], x0) || on(X0[1, j], x0 + w)) && abs(X0[2, j]) <= 75
                        @test on(X1[1, j], on(X0[1, j], x0) ? x1 : x1 + w1)
                    elseif on(abs(X0[2, j]), 75) && x0 <= X0[1, j] <= x0 + w
                        @test on(abs(X1[2, j]), 75) &&
                              x1 - 1e-9 <= X1[1, j] <= x1 + w1 + 1e-9
                    end
                end
            end
        end
    end

    # A displacement that inverts elements is rejected, and nothing is written.
    src = joinpath(tdir, "morph_o2_1.msh2")
    bad = joinpath(tdir, "inverted.msh2")
    @test_throws r"inverts" SM.morph_mesh(src, bad, X -> -2 .* X)
    @test !isfile(bad)
    q = SM.morph_mesh(src, bad, X -> -2 .* X; check=false)
    @test q.num_inverted == q.num_elements
    # The quality of a sequence of morphs, relative to the first mesh.
    step = joinpath(tdir, "step.msh2")
    SM.morph_mesh(src, step, d)
    SM.morph_mesh(step, joinpath(tdir, "step2.msh2"), d)
    q2 = SM.morph_quality(src, joinpath(tdir, "step2.msh2"))
    @test q2.max_displacement ≈ 2 * SM.morph_quality(src, step).max_displacement rtol = 0.05
    @test_throws r"does not have the elements" SM.morph_quality(
        src,
        joinpath(tdir, "morph_o1_1.msh2")
    )
    # The file's unit scales the displacement: a mesh in mm moves by d / 1000.
    q1 = SM.morph_mesh(src, joinpath(tdir, "mm.msh2"), X -> ones(size(X)); unit=mm)
    @test q1.max_displacement ≈ sqrt(3) / 1000
end

@testitem "Morphing meshes of exact curves" setup =
    [CommonTestSetup, QuietGmshSetup, DesignVelocitySetup] begin
    using Unitful: uconvert
    import .SolidModels.gmsh
    import StaticArrays: SVector
    # The quadratic B-spline region, in a cutout, with the velocities of `h` declared.
    function region(p)
        cs = CoordinateSystem("region", nm)
        render!(cs, centered(Rectangle(400μm, 300μm)), SemanticMeta(:cutout))
        c = [Point(40.0μm * j, j == 2 ? uconvert(μm, p.h) : 0.0μm) for j = 0:4]
        parts = [((c[i] + c[i + 1]) / 2, c[i + 1], (c[i + 1] + c[i + 2]) / 2) for i = 1:3]
        top = [Point(parts[end][3].x, 30.0μm), Point(parts[1][1].x, 30.0μm)]
        curves = [
            Paths.BSpline([b0, b2], 2 * (b1 - b0), 2 * (b2 - b1)) for (b0, b1, b2) in parts
        ]
        polygon =
            CurvilinearPolygon([first.(parts); [parts[end][3]]; top], curves, [1, 2, 3])
        O, U = Point(0.0, 0.0), Point(0.0, 1.0)
        v = [1 => [O, O, U / 2], 2 => [U / 2, U, U / 2], 3 => [U / 2, O, O]]
        place!(
            cs,
            SM.WithVelocities(MeshSized(5μm)(polygon), :h => v),
            SemanticMeta(:region)
        )
        return cs
    end
    sm = SolidModel("curve_morph"; overwrite=true)
    render!(sm, region((h=8.0μm,)); zmap=m -> 0μm)
    src, dst = joinpath(tdir, "curve.msh2"), joinpath(tdir, "curve_morphed.msh2")
    with_gmsh_options("Mesh.ElementOrder", "Mesh.HighOrderOptimize") do
        SM.mesh_order(2)
        gmsh.model.mesh.generate(2)
        return save(src, sm)
    end
    # Morphing by δh = 2 μm moves the nodes on the curve onto the curve of h = 10 μm.
    dv = SM.design_velocities(region, (h=8.0μm,); zlimits=(-10μm, 10μm))
    SM.morph_mesh(src, dst, dv, (h=2μm,))
    a, b = SM._with_mesh(m -> m, src, 2.2), SM._with_mesh(m -> m, dst, 2.2)
    X0, X1 = a.nodes, SM._corresponding_nodes(a, b, src, dst)
    curve(h) =
        filter(p -> SM._degree(p) > 1, only(SM._curve_loops(region((h=h,)).elements[2])))
    c8, c10 = curve(8.0μm), curve(10.0μm)
    distance(pieces, x) = minimum(last(SM._project(p, SVector(x[1], x[2]))) for p in pieces)
    on8 = [j for j in axes(X0, 2) if distance(c8, X0[:, j]) < 1e-9]
    @test length(on8) > 20
    @test maximum(distance(c10, X1[:, j]) for j in on8) < 1e-9
end

@testitem "Mesh edges on exact curves" setup =
    [CommonTestSetup, QuietGmshSetup, DesignVelocitySetup] begin
    using Unitful: uconvert
    import .SolidModels.gmsh
    import StaticArrays: SVector
    # The quadratic B-spline side, bent, each part a 2-point `BSpline`.
    function region(p)
        cs = CoordinateSystem("region", nm)
        c = [Point(40.0μm * j, j == 2 ? uconvert(μm, p.h) : 0.0μm) for j = 0:4]
        parts = [((c[i] + c[i + 1]) / 2, c[i + 1], (c[i + 1] + c[i + 2]) / 2) for i = 1:3]
        top = [Point(parts[end][3].x, 30.0μm), Point(parts[1][1].x, 30.0μm)]
        curves = [
            Paths.BSpline([b0, b2], 2 * (b1 - b0), 2 * (b2 - b1)) for (b0, b1, b2) in parts
        ]
        polygon =
            CurvilinearPolygon([first.(parts); [parts[end][3]]; top], curves, [1, 2, 3])
        place!(cs, MeshSized(4μm)(polygon), SemanticMeta(:region))
        return cs
    end
    pieces =
        filter(p -> !SM._is_line(p), only(SM._curve_loops(region((h=8.0μm,)).elements[1])))
    distance(x) = minimum(last(SM._project(p, SVector(x[1], x[2]))) for p in pieces)
    # Where a refinement puts nodes on the quadratic edges along the curves: a quarter and
    # three quarters of the way, on the polynomial through each edge's three nodes.
    function edge_error()
        worst = 0.0
        for (dim, curve) in gmsh.model.get_entities(1)
            gmsh.model.get_type(dim, curve) == "BSpline" || continue
            _, _, nodes = gmsh.model.mesh.get_elements(1, curve)
            ns = only(nodes)
            for e = 1:3:length(ns)
                a, b, m = (gmsh.model.mesh.get_node(ns[e + k])[1][1:2] for k = 0:2)
                for s in (0.25, 0.75)
                    x = (1 - s) * (1 - 2s) .* a .+ 4s * (1 - s) .* m .+ s * (2s - 1) .* b
                    worst = max(worst, distance(x))
                end
            end
        end
        return worst
    end
    with_gmsh_options("Mesh.ElementOrder", "Mesh.HighOrderOptimize", "Mesh.MeshSizeMax") do
        sm = SolidModel("parametric_nodes"; overwrite=true)
        render!(sm, region((h=8.0μm,)); zmap=m -> 0μm)
        SM.mesh_order(2)
        gmsh.model.mesh.generate(2)
        # Gmsh puts the middle nodes evenly along the curves' lengths, so that the edges are
        # off the curves, by up to a few nanometres; at evenly spaced parameters, they are on
        # them.
        @test edge_error() > 1e-5
        @test SM.parametric_edge_nodes!(sm) > 0
        @test edge_error() < 1e-9
        # A finger whose tip, a quadratic part, has a radius of curvature of 1.25 μm at its
        # apex, in edges of 12 μm: at their curve's parameters, the tip's middle nodes would
        # invert elements, so they stay where Gmsh placed them.
        cs = CoordinateSystem("finger", nm)
        b0, b1, b2 = Point(40.0μm, 0.0μm), Point(60.0μm, 5.0μm), Point(40.0μm, 10.0μm)
        tip = Paths.BSpline([b0, b2], 2 * (b1 - b0), 2 * (b2 - b1))
        outline = CurvilinearPolygon(
            [Point(0.0μm, 0.0μm), b0, b2, Point(0.0μm, 10.0μm)],
            [tip],
            [2]
        )
        place!(cs, MeshSized(12μm)(outline), SemanticMeta(:metal))
        box = centered(Rectangle(300μm, 200μm); on_pt=Point(40μm, 5μm))
        place!(cs, box, SemanticMeta(:cutout))
        finger = SolidModel("finger"; overwrite=true)
        render!(
            finger,
            cs;
            zmap=(_) -> 0μm,
            curvature_sizing=false,
            postrender_ops=[
                ("above", SM.extrude_z!, ("cutout", 100μm)),
                ("below", SM.extrude_z!, ("cutout", -100μm)),
                ("domain", SM.union_geom!, ("above", "below", 3, 3))
            ]
        )
        gmsh.model.mesh.generate(3)
        tets = reduce(vcat, gmsh.model.mesh.get_elements(3)[2])
        @test all(>(0), gmsh.model.mesh.get_element_qualities(tets, "minSJ"))
        @test_logs (:warn, r"would invert elements") match_mode = :any SM.parametric_edge_nodes!(
            finger
        )
        @test all(>(0), gmsh.model.mesh.get_element_qualities(tets, "minSJ"))
        # A closed curve, as other packages build: the edges at its seam, where its
        # parameter wraps around, get evenly spaced parameters too, so that every edge's
        # middle node moves.
        closed = SolidModel("closed_curve"; overwrite=true)
        occ = gmsh.model.occ
        tags = [occ.add_point(100cos(2π * k / 8), 60sin(2π * k / 8), 0) for k = 0:7]
        curve = occ.add_bspline([tags; tags[1]])
        occ.add_plane_surface([occ.add_curve_loop([curve])])
        occ.synchronize()
        SM.set_gmsh_option("Mesh.MeshSizeMax", 20)
        gmsh.model.mesh.generate(2)
        _, _, nodes = gmsh.model.mesh.get_elements(1, curve)
        @test length(only(nodes)) > 30
        @test SM.parametric_edge_nodes!(closed) == length(only(nodes)) ÷ 3
    end
end

@testitem "Targeting through a re-mesh" setup =
    [CommonTestSetup, QuietGmshSetup, DesignVelocitySetup] begin
    import .SolidModels.gmsh
    # A driver that targets the pad's area, which it computes on a mesh with its gradient at
    # the nodes, as a solver would, takes steps of the pad's width by morphing the mesh, and
    # re-meshes when the morphs since the last mesh have degraded it.
    # A pad of width `w` centered in a large cutout, meshed finely.
    function pad(p)
        cs = CoordinateSystem("pad", nm)
        render!(cs, centered(Rectangle(1200μm, 800μm)), SemanticMeta(:cutout))
        render!(cs, MeshSized(10μm)(centered(Rectangle(p.w, 150μm))), SemanticMeta(:pad))
        return cs
    end
    mesh_count = Ref(0)
    function mesh_at(w)
        mesh_count[] += 1
        sm = SolidModel("targeting"; overwrite=true)
        render!(sm, pad((w=w,)); zmap=m -> 0μm)
        gmsh.model.mesh.generate(2)
        path = joinpath(tdir, "targeting_$(mesh_count[]).msh2")
        save(path, sm)
        return path
    end
    # The area of the pad's triangles, and its gradient with respect to their nodes.
    function area(path)
        return SM._with_mesh(path, 2.2) do m
            surfaces = Int[]
            for (dim, tag) in gmsh.model.get_physical_groups(2)
                gmsh.model.get_physical_name(dim, tag) == "pad" &&
                    append!(surfaces, gmsh.model.get_entities_for_physical_group(dim, tag))
            end
            A, G = 0.0, zeros(size(m.nodes))
            for b in m.blocks
                (b.dim == 2 && b.entity in surfaces) || continue
                for e in axes(b.nodes, 2)
                    i, j, k = b.nodes[1:3, e]
                    p, q, r = m.nodes[1:2, i], m.nodes[1:2, j], m.nodes[1:2, k]
                    s = sign((q - p)[1] * (r - p)[2] - (q - p)[2] * (r - p)[1])
                    A += s * ((q - p)[1] * (r - p)[2] - (q - p)[2] * (r - p)[1]) / 2
                    for (a, (u, v)) in ((i, (q, r)), (j, (r, p)), (k, (p, q)))
                        G[1, a] += s * (u[2] - v[2]) / 2
                        G[2, a] += s * (v[1] - u[1]) / 2
                    end
                end
            end
            return A, G, copy(m.nodes)
        end
    end
    target = 120.0 * 150.0 # μm²: a width of 120 μm
    function drive()
        w, path = 240.0, mesh_at(240.0μm)
        reference, remeshes, morphs = path, 0, 0
        for step = 1:20
            A, G, X = area(path)
            abs(A - target) < 1e-6 * target && break
            dv = SM.design_velocities(pad, (w=w * μm,); margin=400μm, zlimits=(-10μm, 10μm))
            dA = SM.design_gradient(dv.w, X, G) # μm² per μm
            @test dA ≈ 150 rtol = 1e-9
            δw = clamp((target - A) / dA, -20.0, 20.0) # a trust region of 20 μm
            next = joinpath(tdir, "targeting_step_$step.msh2")
            SM.morph_mesh(path, next, dv, (w=δw * μm,))
            w += δw
            if SM.needs_remesh(SM.morph_quality(reference, next))
                path = reference = mesh_at(w * μm)
                remeshes += 1
            else
                path = next
                morphs += 1
            end
        end
        return w, path, reference, morphs, remeshes
    end
    w, path, reference, morphs, remeshes = drive()
    @test w ≈ 120 atol = 1e-9
    @test first(area(path)) ≈ target rtol = 1e-9
    # Each step strains the mesh by about 0.2, most at the pad's corners, so the driver
    # morphs once from each mesh and re-meshes at the next step.
    @test morphs >= 2 && remeshes >= 2
    @test !SM.needs_remesh(SM.morph_quality(reference, path))
end

@testitem "Velocity tables" setup = [CommonTestSetup, QuietGmshSetup, DesignVelocitySetup] begin
    import .SolidModels.gmsh
    # The table of the velocities at the nodes of a mesh file, as a solver reads it.
    sm = SolidModel("table_test"; overwrite=true)
    render!(
        sm,
        pad_in_cutout(PAD_P0);
        zmap=m -> 0μm,
        postrender_ops=[
            ("above", SM.extrude_z!, ("cutout", 100μm)),
            ("below", SM.extrude_z!, ("cutout", -100μm)),
            ("domain", SM.union_geom!, ("above", "below", 3, 3))
        ]
    )
    dv = SM.design_velocities(pad_in_cutout, PAD_P0; zlimits=(-100μm, 100μm))
    function read_table(path)
        lines = readlines(path)
        rows = [parse.(Float64, split(l, ",")) for l in lines[2:end]]
        return strip.(split(lines[1], ",")), reduce(hcat, rows)
    end
    with_gmsh_options(
        "Mesh.ElementOrder",
        "Mesh.HighOrderOptimize",
        "Mesh.MshFileVersion"
    ) do
        SM.mesh_order(2)
        gmsh.model.mesh.generate(3)
        for (ext, version) in (("msh2", 2.2), ("msh", 4.1))
            SM.set_gmsh_option("Mesh.MshFileVersion", version)
            src = joinpath(tdir, "table.$ext")
            save(src, sm)
            path = joinpath(tdir, "velocities_$ext.csv")
            @test SM.write_velocities(path, src, dv) == path
            header, T = read_table(path)
            @test header == ["x", "y", "z", "x0.x", "x0.y", "x0.z", "w.x", "w.y", "w.z"]
            # Each row is a node of the file, exactly, with its velocities; the nodes it
            # does not list do not move.
            X = SM._with_mesh(m -> m.nodes, src, version)
            V = (dv.x0(X), dv.w(X))
            index = Dict(Tuple(X[:, j]) => j for j in axes(X, 2))
            listed = falses(size(X, 2))
            for k in axes(T, 2)
                j = index[Tuple(T[1:3, k])]
                listed[j] = true
                @test T[4:6, k] == V[1][:, j] && T[7:9, k] == V[2][:, j]
            end
            @test 0 < count(listed) < length(listed)
            @test all(j -> iszero(V[1][:, j]) && iszero(V[2][:, j]), findall(!, listed))
        end
    end

    # In a file in mm, the velocities are in mm per μm of the parameters.
    src = joinpath(tdir, "table.msh2")
    _, T = read_table(
        SM.write_velocities(
            joinpath(tdir, "mm.csv"),
            src,
            (; c=X -> ones(size(X)));
            unit=mm
        )
    )
    @test all(T[4:6, :] .== 1e-3)
    @test sortslices(T[1:3, :]; dims=2) ==
          sortslices(SM._with_mesh(m -> m.nodes, src, 2.2); dims=2)
    @test_throws ArgumentError SM.write_velocities(joinpath(tdir, "none.csv"), src, (;))
end

@testsnippet MshSetup begin
    # A unit hexahedron, and the text of an MSH 2.2 file with nodes (3 × N) and elements
    # (lines of type, tags and nodes).
    const HEX = [0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1]
    msh(nodes, elements) = """
    \$MeshFormat
    2.2 0 8
    \$EndMeshFormat
    \$Nodes
    $(size(nodes, 2))
    $(join(("$j $(nodes[1, j]) $(nodes[2, j]) $(nodes[3, j])" for j in axes(nodes, 2)), "\n"))
    \$EndNodes
    \$Elements
    $(length(elements))
    $(join(("$e $(elements[e])" for e in eachindex(elements)), "\n"))
    \$EndElements
    """
end

@testitem "Morph quality of hexahedra, prisms and pyramids" setup =
    [CommonTestSetup, QuietGmshSetup, MshSetup] begin
    const SM = DeviceLayout.SolidModels
    # A unit hexahedron, prism and pyramid, side by side.
    prism = [0 1 0 0 1 0; 0 0 1 0 0 1; 0 0 0 1 1 1] .+ [2, 0, 0]
    pyramid = [0 1 1 0 0; 0 0 1 1 0; 0 0 0 0 1] .+ [4, 0, 0]
    X = hcat(HEX, prism, pyramid)
    src = joinpath(tdir, "mixed.msh2")
    write(
        src,
        msh(
            X,
            [
                "5 2 1 1 $(join(1:8, ' '))",
                "6 2 1 1 $(join(9:14, ' '))",
                "7 2 1 1 $(join(15:19, ' '))"
            ]
        )
    )
    # A shear preserves the Jacobian determinant everywhere.
    q = SM.morph_mesh(
        src,
        joinpath(tdir, "mixed_sheared.msh2"),
        Y -> [0.5 .* Y[3:3, :]; zeros(2, size(Y, 2))]
    )
    @test q.num_elements == 3
    @test q.num_inverted == 0
    @test q.min_jacobian_ratio ≈ 1
    @test q.max_jacobian_ratio ≈ 1
    @test q.max_strain ≈ 0.5
    # A reflection inverts every element.
    @test_throws r"inverts 3 of 3" SM.morph_mesh(
        src,
        joinpath(tdir, "x.msh2"),
        Y -> [zeros(2, size(Y, 2)); -2 .* Y[3:3, :]]
    )
    # Moving one corner of the hexahedron through the opposite face inverts the element at
    # that corner, although its volume stays positive.
    corner(Y) = (D = zeros(size(Y)); D[3, 7] = -1.5; D)
    q = SM.morph_mesh(src, joinpath(tdir, "x.msh2"), corner; check=false)
    @test q.num_inverted == 1
    @test q.min_jacobian_ratio < 0
    # A scaling of one hexahedron, through a sequence of two morphs.
    src = joinpath(tdir, "hex.msh2")
    write(src, msh(HEX, ["5 2 1 1 $(join(1:8, ' '))"]))
    q = SM.morph_mesh(src, joinpath(tdir, "hex_morphed.msh2"), Y -> 0.1 .* Y)
    @test q.num_elements == 1
    @test q.min_jacobian_ratio ≈ 1.1^3
    SM.morph_mesh(
        joinpath(tdir, "hex_morphed.msh2"),
        joinpath(tdir, "hex_2.msh2"),
        Y -> 0.1 .* Y
    )
    @test SM.morph_quality(src, joinpath(tdir, "hex_2.msh2")).max_jacobian_ratio ≈ 1.21^3
end

@testitem "Morphing physical groups and file formats" setup =
    [CommonTestSetup, QuietGmshSetup, MshSetup] begin
    const SM = DeviceLayout.SolidModels
    # MSH 2.2 repeats an element for each physical group it is in; a morph keeps it so.
    quad = "3 2 2 7 $(join(1:4, ' '))"
    src = joinpath(tdir, "groups.msh2")
    write(
        src,
        msh(HEX, ["5 2 1 1 $(join(1:8, ' '))", quad, replace(quad, "2 2 7" => "2 3 7")])
    )
    dst = joinpath(tdir, "groups_morphed.msh2")
    SM.morph_mesh(src, dst, Y -> 0.1 .* Y)
    SM.morph_mesh(dst, dst, Y -> 0.1 .* Y)
    count_elements(f) =
        parse(Int, first(split(split(read(f, String), "\$Elements\n")[2], '\n')))
    @test count_elements(dst) == 3
    # Elements outside physical groups cannot be kept in MSH 2.2.
    write(src, msh(HEX, ["5 2 1 1 $(join(1:8, ' '))", "3 2 0 7 $(join(1:4, ' '))"]))
    @test_throws r"outside physical groups" SM.morph_mesh(src, dst, Y -> 0.1 .* Y)
    # The destination keeps the source's format, which its extension must not change.
    @test_throws r"use the extension .msh or .msh2" SM.morph_mesh(
        src,
        joinpath(tdir, "x.msh4"),
        Y -> zeros(size(Y))
    )
    # Only Gmsh MSH 2.2 and 4.1 files.
    write(joinpath(tdir, "not_a_mesh.mesh"), "MFEM mesh v1.0\n")
    @test_throws r"Unsupported mesh format" SM.morph_mesh(
        joinpath(tdir, "not_a_mesh.mesh"),
        joinpath(tdir, "x.mesh"),
        Y -> zeros(size(Y))
    )
end
