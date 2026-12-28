@testitem "GeometryEntity" setup = [CommonTestSetup] begin
    # Plus shape entity to test methods
    struct OriginPlus{S} <: GeometryEntity{S}
        h::S
        w::S
        function OriginPlus(h, w)
            (h, w) = promote(h, w)
            return new{typeof(h)}(h, w)
        end
    end
    DeviceLayout.to_polygons(p::OriginPlus; kwargs...) =
        to_polygons(union2d(centered(Rectangle(p.w, p.h)), centered(Rectangle(p.h, p.w))))[1]
    DeviceLayout.halo(p::OriginPlus, delta, inner_delta=nothing) =
        OriginPlus(p.h + 2 * delta, p.w + 2 * delta)

    function DeviceLayout.transform(p::OriginPlus, f::Transformation)
        preserves_angles(f) && return transform(p, ScaledIsometry(f))
        return f(to_polygons(p))
    end

    function DeviceLayout.transform(p::OriginPlus, f::ScaledIsometry)
        if isapprox_cardinal(rotation(f), atol=1e-12, rtol=1e-6)
            if isnothing(origin(f)) || iszero(origin(f))
                if isapprox_cardinal(rotation(f) / 2, atol=1e-12, rtol=1e-6)
                    return OriginPlus(p.h * mag(f), p.w * mag(f))
                end
                return OriginPlus(p.w * mag(f), p.h * mag(f))
            end
        end
        return f(to_polygons(p))
    end
    Base.:(==)(a::OriginPlus, b::OriginPlus) = (a.h == b.h) && (a.w == b.w)
    Base.isapprox(a::OriginPlus, b::OriginPlus; kwargs...) =
        isapprox(a.h, b.h, kwargs...) && isapprox(a.w, b.w, kwargs...)

    plus = OriginPlus(5, 2)
    @test rotate(plus, 90°) == OriginPlus(2, 5)
    @test rotate90(plus, 2) == plus
    @test reflect_across_xaxis(plus) == plus
    @test rotate(rotate(plus, 45°), 45°) ≈ rotate(to_polygons(plus), 90°)
    @test (Rotation(45°) ∘ Rotation(45°))(plus) ≈ OriginPlus(2, 5)
    @test translate(plus, Point(10, 0)) == to_polygons(plus) + Point(10, 0)
    @test length(points(to_polygons(plus))) == 12
    @test bounds(plus) == centered(Rectangle(5, 5))
    @test bounds(2 * plus) == 2 * bounds(plus)
    aplus = [plus, plus - Point(10, 0)]
    @test footprint(aplus) == Rectangle(Point(-12.5, -2.5), Point(2.5, 2.5))
    @test halo(plus, 1) == OriginPlus(7, 4)
    @test length(halo(aplus, 1)) == 2 # separate halos

    @testset "EntityStyle" begin
        pr = Polygons.Rounded(plus, 0.1)
        @test DeviceLayout.unstyled(pr) == plus
        @test DeviceLayout.unstyled_type(pr) == typeof(plus)
        poly = to_polygons(pr)
        ### Issue #85
        @test to_polygons(translate(pr, Point(1, 1))) ≈ translate(poly, Point(1, 1))
        ###

        opt_plus = optional_entity(plus, :opt_ent; default=false)
        opt_round_plus = OptionalStyle(plus, Polygons.Rounded(0.1), :opt_round)
        c = Cell{Float64}("styles")
        render!(c, opt_plus)
        @test length(elements(c)) == 0
        render!(c, opt_plus; opt_ent=true)
        @test length(elements(c)) == 1
        render!(c, opt_round_plus)
        @test last(elements(c)) == to_polygons(pr)
        render!(c, opt_round_plus; opt_round=false)
        @test last(elements(c)) == to_polygons(plus)
        render!(c, ToTolerance(opt_round_plus, 0.01))
        @test length(points(last(elements(c)))) < length(points(to_polygons(pr)))
        @test length(points(last(elements(c)))) > length(points(to_polygons(plus)))
        @test halo(opt_round_plus, 2) == halo(plus, 2) # forwarded to underlying ent
        @test footprint(opt_round_plus) == footprint(plus)
        # Other interface functions use default style; NoRender -> zero bounds
        @test isempty(halo(opt_plus, 2))
        @test !isproper(footprint(opt_plus))
        @test !isproper(bounds(opt_plus))
    end

    @testset "1D entities" begin
        seg = LineSegment(Point(1.0μm, 5.0μm), Point(1.0μm, 2.0μm))
        expected_bounds = Rectangle(Point(1.0μm, 2.0μm), Point(1.0μm, 5.0μm))
        @test bounds(seg) == expected_bounds
        @test bounds(WithDirection(0°)(seg)) == expected_bounds

        # Placing converts to the coordinate system's type, and references transform it
        child = CoordinateSystem("segment_child", nm)
        place!(child, seg, GDSMeta())
        @test only(elements(child)) isa LineSegment{coordinatetype(child)}
        parent = CoordinateSystem("segment_parent", nm)
        addref!(parent, child, Point(10.0μm, 0.0μm); rot=90°)
        flat_seg = only(elements(flatten(parent)))
        @test flat_seg.p0 ≈ Point(5.0μm, 1.0μm)
        @test flat_seg.p1 ≈ Point(8.0μm, 1.0μm)

        for D1Type in (Polygons.Ray, Polygons.Line)
            d1 = D1Type(Point(0μm, 0μm), Point(1μm, 0μm))
            rotated = rotate(d1, 90°)
            @test rotated isa D1Type
            @test rotated.p1 ≈ Point(0μm, 1μm)
            @test convert(GeometryEntity{typeof(1.0nm)}, d1) isa D1Type{typeof(1.0nm)}
        end
    end

    @testset "Path Nodes" begin
        # Create a halo of a path
        pa = Path(0nm, 0nm)
        straight!(pa, 100μm, Paths.SimpleCPW(10μm, 6μm))
        turn!(pa, pi / 2, 50μm)
        straight!(pa, 100μm, Paths.TaperCPW(10μm, 6μm, 2μm, 1μm))
        halopath = halo(pa, 2μm)

        # Try the same but flatten first
        cs = CoordinateSystem("test", nm)
        place!(cs, pa, SemanticMeta(:test))
        flatten!(cs)
        @test Paths.style(elements(cs)[3]).length == 100μm # Make sure taper got reconciled
        flathalo = halo(elements(cs), 2μm)
        @test eltype(flathalo) <: Paths.Node
        @test all(
            Paths.width.(Paths.style.(elements(halopath)), 0nm) .≈
            Paths.width.(Paths.style.(flathalo), 0nm)
        )
        @test Paths.style(flathalo[4]).length == 100μm

        # Issue: Corner transformation
        pa = Path(μm)
        straight!(pa, 20.0μm, Paths.Trace(1.0μm))
        corner!(pa, π / 2, Paths.SimpleTraceCorner())
        straight!(pa, 20.0μm)
        pa2 = XReflection()(pa)
        @test p1(pa2) == XReflection()(p1(pa))
    end

    @testset "Path halo" begin

        # create a path and decorate it with some bumps
        pth = Path(Point(100μm, 100μm); α0=π / 2)
        straight!(pth, 800μm, Paths.Trace(20μm))
        rr = centered(Rectangle(10μm, 10μm))
        cs_rr = CoordinateSystem(uniquename("test"), nm)
        place!(cs_rr, rr, SemanticMeta(:bump))
        attach!(pth, sref(cs_rr), (0μm):(50μm):(800μm))
        cs = CoordinateSystem(uniquename("pth"), nm)
        place!(cs, pth, SemanticMeta(:base_negative))

        # create halo of the path, testing if decorations are getting halos
        cs_halo1 = halo(cs, 15μm; only_layers=[:base_negative, :bump])
        cs_halo2 = halo(cs, 15μm; only_layers=[:bump])
        cs_halo3 = halo(cs, 15μm; ignore_layers=[:base_negative])
        cs_halo4 = halo(cs, 15μm; ignore_layers=[:bump])

        @test bounds(cs_halo1) ≈ Rectangle(Point(75μm, 80μm), Point(125μm, 920μm))
        @test bounds(cs_halo2) ≈ Rectangle(Point(80μm, 80μm), Point(120μm, 920μm))
        @test bounds(cs_halo3) ≈ Rectangle(Point(80μm, 80μm), Point(120μm, 920μm))
        @test bounds(cs_halo4) ≈ Rectangle(Point(75μm, 85μm), Point(125μm, 915μm))

        # TaperTrace halo
        pth = Path()
        straight!(pth, 10μm, Paths.TaperTrace(10μm, 20μm))
        @test halo(pth[1].sty, 20μm, 10μm) ==
              Paths.TaperCPW{typeof(1.0μm)}(30μm, 10μm, 40μm, 10μm, 10μm)

        # Terminations have constant extent and should use the same simple halo styles as
        # SimpleTrace/SimpleCPW rather than functional styles with general offsets.
        termination_styles = (
            Paths.TraceTermination(10μm, 2μm),
            Paths.CPWOpenTermination(10μm, 6μm, 2μm),
            Paths.CPWShortTermination(10μm, 6μm, 2μm)
        )
        outer_delta = 3μm
        inner_delta = 1μm
        for sty in termination_styles
            ext = Paths.extent(sty)
            @test halo(sty, outer_delta) == Paths.SimpleTrace(2 * (ext + outer_delta))
            @test halo(sty, outer_delta, inner_delta) ==
                  Paths.SimpleCPW(2 * (ext + inner_delta), outer_delta - inner_delta)
        end

        # On curved initial/final, open/short terminations, simple halo styles produce
        # exact constant-offset edges. Endpoint extension remains path-level behavior.
        for initial in (true, false), gap in (6μm, 0μm)
            terminated_turn = Path(nm)
            turn!(terminated_turn, 90°, 50μm, Paths.CPW(10μm, 6μm))
            terminate!(terminated_turn; rounding=2μm, gap, initial)
            termination_type =
                iszero(gap) ? Paths.CPWShortTermination : Paths.CPWOpenTermination
            termination_node = initial ? terminated_turn[1] : terminated_turn[end]
            @test style(termination_node) isa termination_type

            for inner in (nothing, inner_delta)
                terminated_halo = if isnothing(inner)
                    halo(terminated_turn, outer_delta)
                else
                    halo(terminated_turn, outer_delta, inner)
                end
                termination_halo_node =
                    initial ? terminated_halo[2] : terminated_halo[end - 1]
                expected_style = isnothing(inner) ? Paths.SimpleTrace : Paths.SimpleCPW
                @test style(termination_halo_node) isa expected_style

                initial_direction = Paths.α0(terminated_turn)
                final_direction = Paths.α1(terminated_turn)
                @test Paths.p0(terminated_halo) ≈
                      Paths.p0(terminated_turn) -
                      outer_delta * Point(cos(initial_direction), sin(initial_direction))
                @test Paths.p1(terminated_halo) ≈
                      Paths.p1(terminated_turn) +
                      outer_delta * Point(cos(final_direction), sin(final_direction))

                termination_halo_polys = pathtopolys(termination_halo_node)
                # The node can lower to regions (a compound of the end segment and the
                # termination), whose loops carry the curves
                halo_loops = [
                    loop for poly in vcat(termination_halo_polys) for loop in
                    (poly isa CurvilinearRegion ? [poly.exterior; poly.holes] : [poly]) if
                    hasproperty(loop, :curves)
                ]
                halo_curves = reduce(vcat, [loop.curves for loop in halo_loops])
                @test !isempty(halo_curves)
                @test all(curve -> curve isa Paths.ConstantOffset, halo_curves)
                @test !any(curve -> curve isa Paths.GeneralOffset, halo_curves)
            end
        end

        # SimpleNoRender suppresses source geometry but its finite extent still represents
        # a keepout. Its halo must therefore render, unlike the zero-extent NoRender styles.
        simple_norender_halo = halo(Paths.SimpleNoRender(5μm), 5μm)
        @test simple_norender_halo isa Paths.Trace
        @test Paths.extent(simple_norender_halo, 0μm) == 7.5μm
        @test Paths.extent(halo(Paths.NoRender(), 5μm), 0μm) == 0μm

        keepout_path = Path(μm)
        straight!(keepout_path, 10μm, Paths.SimpleNoRender(10μm, virtual=true))
        keepout_cs = CoordinateSystem(uniquename("keepout"), μm)
        place!(keepout_cs, keepout_path, SemanticMeta(:keepout))
        keepout = elements(flatten(Cell(halo(keepout_cs, 5μm), map_meta=(_) -> GDSMeta())))
        @test only(gridpoints_in_polygon(keepout, [5μm], [0μm]))

        # A compound style is haloed substyle by substyle, so one starting with a
        # zero-extent substyle still gets a halo for its remaining substyles. Both
        # `AbstractCompoundStyle` subtypes must agree: `PeriodicStyle` here, and the
        # `CompoundStyle` covering the same styles over the same intervals as a control.
        periodic = Paths.PeriodicStyle([Paths.NoRender(), Paths.Trace(10μm)], [5μm, 5μm])
        compound = Paths.CompoundStyle(
            Paths.Style[Paths.NoRender(), Paths.Trace(10μm)],
            [0.0μm, 5.0μm, 10.0μm],
            :halo_periodic_control
        )
        for sty in (periodic, compound)
            h = halo(sty, 2μm)
            @test !isa(h, Paths.NoRender)
            @test iszero(Paths.extent(h, 2μm))       # zero-extent substyle stays unrendered
            @test Paths.extent(h, 7μm) ≈ 7μm         # 5μm trace half-width plus 2μm
        end
        @test halo(periodic, 2μm).lengths == periodic.lengths

        # Two equivalent canonical ways of bridging a path must agree on halos:
        # Overlaying a `PeriodicStyle` built from a template path, and `attach!` over a range.
        bridge_cs = CoordinateSystem(uniquename("bridge"), nm)
        place!(bridge_cs, centered(Rectangle(10μm, 40μm)), SemanticMeta(:bridge))
        template = Path()
        straight!(template, 100μm, Paths.NoRender())
        attach!(template, sref(bridge_cs), 50μm)
        function bridged(use_overlay)
            pa = Path(Point(0μm, 0μm))
            straight!(pa, 500μm, Paths.CPW(10μm, 6μm))
            if use_overlay
                overlay!(pa, Paths.PeriodicStyle(template), DeviceLayout.NORENDER_META)
            else
                attach!(pa, sref(bridge_cs), (50μm):(100μm):(450μm))
            end
            cs = CoordinateSystem(uniquename("bridged"), nm)
            place!(cs, pa, SemanticMeta(:base))
            return cs
        end
        nbridges(cs) =
            count(m -> layer(m) == :bridge, DeviceLayout.element_metadata(flatten(cs)))

        overlay_halo = halo(bridged(true), 5μm)
        attach_halo = halo(bridged(false), 5μm)
        @test nbridges(attach_halo) == 5
        @test nbridges(overlay_halo) == nbridges(attach_halo)
        @test bounds(overlay_halo) ≈ bounds(attach_halo)

        function halo_polys(x)
            c = Cell(uniquename("halo"), nm)
            for el in (x isa AbstractVector ? x : [x])
                render!(c, el, GDSMeta())
            end
            return union2d(elements(c))
        end
        # Area of `inner` outside `outer`; `covers` allows for clipping roundoff
        excess_area(inner, outer) = sum(
            abs.(DeviceLayout.Polygons.area.(to_polygons(difference2d(inner, outer))));
            init=0.0nm^2
        )
        covers(outer, inner) = excess_area(inner, outer) < 1e-3μm^2

        # Styles with zero extent at t = 0 still get a halo over the rest of their length,
        # extended before the start like any other
        taper_from_zero = Path(μm)
        straight!(taper_from_zero, 100μm, Paths.TaperTrace(0μm, 10μm))
        @test bounds(halo(taper_from_zero, 2μm)) ≈
              Rectangle(Point(-2μm, -7μm), Point(102μm, 7μm))
        ring_from_zero = halo(taper_from_zero, 2μm, 1μm)
        @test ring_from_zero[1].sty isa Paths.SimpleCPW
        @test Paths.trace(ring_from_zero[1].sty) ≈ 2μm
        @test Paths.gap(ring_from_zero[1].sty) ≈ 1μm
        @test pathlength(ring_from_zero[1]) ≈ 2μm
        taper_cs = CoordinateSystem(uniquename("taper"), nm)
        place!(taper_cs, taper_from_zero, SemanticMeta(:base))
        flatten!(taper_cs)
        @test bounds(halo_polys(halo(elements(taper_cs), 2μm))) ≈
              Rectangle(Point(-2μm, -7μm), Point(102μm, 7μm))
        @test halo(Paths.TaperTrace{typeof(1.0μm)}(0.0μm, 0.0μm, 10.0μm), 2μm) isa
              Paths.NoRender
        @test halo(
            Paths.TaperCPW{typeof(1.0μm)}(0.0μm, 0.0μm, 10.0μm, 6.0μm, 10.0μm),
            2μm,
            1μm
        ) == Paths.TaperCPW{typeof(1.0μm)}(2μm, 1μm, 24μm, 1μm, 10μm)
        trace_from_zero = Path(μm)
        straight!(trace_from_zero, 100μm, Paths.Trace(t -> t / 10))
        @test Paths.extent(halo(Paths.Trace(t -> t / 10), 2μm), 50μm) ≈ 4.5μm
        @test covers(halo_polys(halo(trace_from_zero, 2μm)), halo_polys(trace_from_zero))

        # A sharp corner's halo is the miter-joined offset of the corner
        function cornered_path(α; terminal=false)
            pa = Path(μm)
            straight!(pa, 50μm, Paths.Trace(10μm))
            corner!(pa, α, Paths.SimpleTraceCorner())
            terminal || straight!(pa, 50μm)
            return pa
        end
        for α in (30°, -30°, -90°, 90°, 135°), terminal in (false, true)
            cornered = cornered_path(α; terminal)
            cornered_halo = halo_polys(halo(cornered, 2μm))
            miter_offset = union2d(offset(to_polygons(halo_polys(cornered)), 2μm))
            @test covers(cornered_halo, halo_polys(cornered))
            @test covers(cornered_halo, miter_offset)
            # Clipper's miter limit squares off the sharper corner
            abs(α) <= 90° && !terminal && @test covers(miter_offset, cornered_halo)
            # A path ending in a corner gets a rectangular end cap, which over-covers at most
            # a triangle of area (√2 - 1)²δ² on the inside of the turn
            abs(α) <= 90° &&
                terminal &&
                @test excess_area(cornered_halo, miter_offset) <= 0.18 * (2μm)^2
            # Past an obtuse end corner, the halo reaches δ(tan(|α|/2) - 1) too far across
            # its width
            abs(α) > 90° &&
                terminal &&
                @test excess_area(cornered_halo, miter_offset) <=
                      2 * (5μm + 2μm) * 2μm * (tan(abs(α) / 2) - 1) + 0.25 * (2μm)^2
            # Halos of a flattened path's nodes cover the same region
            cornered_cs = CoordinateSystem(uniquename("cornered"), nm)
            place!(cornered_cs, cornered, SemanticMeta(:base))
            flatten!(cornered_cs)
            corner_node = only(filter(n -> n.seg isa Paths.Corner, elements(cornered_cs)))
            corner_extent = corner_node.seg.extent
            node_halo = halo_polys(halo(elements(cornered_cs), 2μm))
            @test corner_node.seg.extent == corner_extent
            @test covers(cornered_halo, node_halo)
            @test covers(node_halo, cornered_halo)
        end
        @test bounds(halo(cornered_path(90°), 2μm)) ≈
              Rectangle(Point(-2μm, -7μm), Point(57μm, 52μm))
        @test_throws ArgumentError halo(cornered_path(90°), 4μm, 2μm)
        # The error comes before generic tapers are made concrete in the original path
        tapered = Path(μm)
        straight!(tapered, 50μm, Paths.Trace(10μm))
        straight!(tapered, 20μm, Paths.Taper())
        straight!(tapered, 20μm, Paths.Trace(4μm))
        corner!(tapered, 90°, Paths.SimpleTraceCorner())
        straight!(tapered, 10μm)
        @test_throws ArgumentError halo(tapered, 4μm, 2μm)
        @test tapered[2].sty isa Paths.Taper
        # Excluded paths with corners only contribute their attachments' halos
        cornered_cs = CoordinateSystem(uniquename("cornered"), nm)
        place!(cornered_cs, cornered_path(90°), SemanticMeta(:metal))
        @test isempty(
            to_polygons(
                halo_polys(
                    elements(flatten(halo(cornered_cs, 4μm, 2μm; ignore_layers=[:metal])))
                )
            )
        )
        @test isempty(
            to_polygons(
                halo_polys(
                    elements(flatten(halo(cornered_cs, 4μm, 2μm; only_layers=[:other])))
                )
            )
        )
        # Over-coverage at an acute end corner doesn't grow with the trace width
        wide = Path(μm)
        straight!(wide, 100μm, Paths.Trace(100μm))
        corner!(wide, 60°, Paths.SimpleTraceCorner())
        wide_offset = union2d(offset(to_polygons(halo_polys(wide)), 2μm))
        @test excess_area(halo_polys(halo(wide, 2μm)), wide_offset) <= 0.18 * (2μm)^2
        wide_obtuse = Path(μm)
        straight!(wide_obtuse, 500μm, Paths.Trace(100μm))
        corner!(wide_obtuse, 135°, Paths.SimpleTraceCorner())
        wide_obtuse_offset = union2d(offset(to_polygons(halo_polys(wide_obtuse)), 2μm))
        @test excess_area(halo_polys(halo(wide_obtuse, 2μm)), wide_obtuse_offset) <=
              2 * (50μm + 2μm) * 2μm * (tan(135° / 2) - 1) + 0.25 * (2μm)^2
        # With no offset, a path ending in an acute corner needs no end extension
        @test bounds(halo(cornered_path(60°; terminal=true), 0μm)) ≈
              bounds(halo_polys(cornered_path(60°; terminal=true)))
        # Unitless paths
        unitless = Path(Point(0.0, 0.0))
        straight!(unitless, 50.0, Paths.Trace(10.0))
        corner!(unitless, 30°, Paths.SimpleTraceCorner())
        cap_length = 5 * tan(15°) + 2
        @test bounds(halo(unitless, 2.0)) ≈ Rectangle(
            Point(-2.0, -7.0),
            Point(
                50 + cap_length * cos(30°) + 7 * sin(30°),
                cap_length * sin(30°) + 7 * cos(30°)
            )
        )
        # A corner that doesn't render gets no end extension
        unrendered = Path(μm)
        straight!(unrendered, 50μm, Paths.Trace(10μm))
        corner!(unrendered, 30°, Paths.NoRender())
        @test bounds(halo(unrendered, 2μm)) ≈ Rectangle(Point(-2μm, -7μm), Point(50μm, 7μm))
        @test all(n -> n.sty isa Paths.SimpleCPW, halo(unrendered, 2μm, 1μm)[1:(end - 1)])
    end
end

@testitem "Halos of path overlays extend past the path ends" setup = [CommonTestSetup] begin
    base_meta = SemanticMeta(:base)
    copy_meta = SemanticMeta(:base_copy)
    # Overlay every rendered node with a copy of its style, as a second rendering of the path.
    function overlay_copy!(pa)
        for i in eachindex(pa.nodes)
            sty = Paths.undecorated(style(pa[i]))
            sty isa Paths.SimpleNoRender && continue
            overlay!(pa, deepcopy(sty), copy_meta; i)
        end
        return pa
    end
    function cpw_path()
        pa = Path(μm)
        straight!(pa, 100μm, Paths.CPW(10μm, 6μm))
        turn!(pa, 90°, 50μm)
        straight!(pa, 50μm)
        terminate!(pa; initial=true)
        terminate!(pa; rounding=2μm)
        return pa
    end
    function corner_path()
        pa = Path(μm)
        straight!(pa, 100μm, Paths.Trace(10μm))
        corner!(pa, 45°, Paths.SimpleTraceCorner())
        return pa
    end
    function halo_by_meta(pa, args...; kwargs...)
        cs = CoordinateSystem(uniquename("overlaid"), nm)
        place!(cs, pa, base_meta)
        flat = flatten(halo(cs, args...; kwargs...))
        polys = Dict(meta => Polygon{typeof(1.0nm)}[] for meta in (base_meta, copy_meta))
        for (ent, meta) in zip(elements(flat), element_metadata(flat))
            append!(polys[meta], vcat(to_polygons(ent)))
        end
        return Dict(meta => union2d(p) for (meta, p) in polys)
    end
    xor_area(a, b) =
        sum(abs.(DeviceLayout.Polygons.area.(to_polygons(xor2d(a, b)))); init=0.0μm^2)

    # Simplifying moves the overlays inside a compound style
    for build in (cpw_path, corner_path),
        finish! in (identity, simplify!),
        deltas in ((2μm,), (2μm, 1μm))

        build === corner_path && length(deltas) == 2 && continue # rings unsupported
        build === corner_path && finish! === simplify! && continue # corners can't be simplified
        plain = halo_by_meta(finish!(build()), deltas...)[base_meta]
        @test !isempty(to_polygons(plain))
        overlaid = halo_by_meta(finish!(overlay_copy!(build())), deltas...)
        # The overlay doesn't change the path's own halo.
        @test xor_area(overlaid[base_meta], plain) < 1e-3μm^2
        @test xor_area(overlaid[copy_meta], plain) < 1e-3μm^2
        for kwargs in (
            (; only_layers=[:base_copy]),
            (; only_layers=[copy_meta]),
            (; ignore_layers=[:base])
        )
            filtered = halo_by_meta(finish!(overlay_copy!(build())), deltas...; kwargs...)
            @test isempty(to_polygons(filtered[base_meta]))
            @test xor_area(filtered[copy_meta], plain) < 1e-3μm^2
        end
        ignored = halo_by_meta(
            finish!(overlay_copy!(build())),
            deltas...;
            ignore_layers=[:base_copy]
        )
        @test xor_area(ignored[base_meta], plain) < 1e-3μm^2
        @test isempty(to_polygons(ignored[copy_meta]))
    end

    # An overlaid sharp corner still rejects `inner_delta` before generic tapers are resolved.
    tapered = Path(μm)
    straight!(tapered, 50μm, Paths.Trace(10μm))
    straight!(tapered, 20μm, Paths.Taper())
    straight!(tapered, 20μm, Paths.Trace(4μm))
    corner!(tapered, 90°, Paths.SimpleTraceCorner())
    straight!(tapered, 10μm)
    corner_index = findfirst(node -> segment(node) isa Paths.Corner, tapered.nodes)
    overlay!(tapered, Paths.SimpleTraceCorner(), copy_meta; i=corner_index)
    @test_throws ArgumentError halo(tapered, 4μm, 2μm)
    @test style(tapered[2]) isa Paths.Taper
    # Generic tapers are also restored when the path's own layer is excluded
    halo(tapered, 4μm; only_layers=[:base_copy])
    @test style(tapered[2]) isa Paths.Taper

    # An overlay on a path that doesn't render gets the extensions of its own style.
    for kwargs in ((;), (; only_layers=[:base_copy]))
        hidden = Path(μm)
        straight!(hidden, 50μm, Paths.NoRender())
        overlay!(hidden, Paths.Trace(10μm), copy_meta)
        hidden_halo = halo_by_meta(hidden, 2μm; kwargs...)
        @test isempty(to_polygons(hidden_halo[base_meta]))
        @test bounds(hidden_halo[copy_meta]) ≈
              Rectangle(Point(-2μm, -7μm), Point(52μm, 7μm))
    end
end

@testitem "WithDirection" setup = [CommonTestSetup] begin
    ## Construction
    @test WithDirection().direction == 0°
    # Numeric argument converts to degrees
    @test WithDirection(pi / 4).direction ≈ 45°
    ## Transformation
    sty = WithDirection(90°)
    @test transform(sty, Rotation(90°)).direction == 180°
    @test transform(sty, Rotation(270°)).direction % 360° == 0°
    @test isapprox_angle(transform(sty, XReflection()).direction, 270°)
    @test transform(WithDirection(), XReflection()).direction == 0°
    @test transform(WithDirection(), ScaledIsometry(nothing, 90°, true, 1.0)).direction ==
          90°
    @test isapprox_angle(
        transform(sty, ScaledIsometry(nothing, 90°, true, 1.0)).direction,
        0°
    )
    @test transform(sty, Transformations.IdentityTransformation()).direction == 90°
    ## Rendering
    rect = Rectangle(2μm, 3μm)
    @test to_polygons(sty(rect)) == to_polygons(rect)

    @testset "port_directions" begin
        # Not currently API functionality but worth testing alongside WithDirection
        using DeviceLayout.SchematicDrivenLayout
        import DeviceLayout: extract_direction
        import .SchematicDrivenLayout.ExamplePDK: port_directions, _direction_config
        ## Direction extraction
        rect = Rectangle(2μm, 3μm)
        @test to_polygons(sty(rect)) == to_polygons(rect)
        opt = optional_entity(rect, :foo; default=true)
        msz = meshsized_entity(opt, 0.5μm)
        wd_outer = WithDirection(90°)(msz)
        wd_inner = WithDirection(45°)(rect)
        msz2 = meshsized_entity(wd_inner, 0.5μm)
        opt2 = optional_entity(msz2, :foo; default=true)
        # Extract direction
        @test extract_direction(wd_outer) == 90°
        @test extract_direction(wd_inner) == 45°
        @test extract_direction(opt2) == 45°
        @test extract_direction(opt) === nothing
        @test extract_direction(rect) === nothing
        # If multiple WithDirection layers exist, outer wins (expected behavior, not a contract)
        double = WithDirection(0°)(WithDirection(90°)(rect))
        @test extract_direction(double) == 0°
        # Mesh sizing tolerates WithDirection in the style stack, in either nesting
        # order (the launcher PORT rectangle uses the first form; see issue #246)
        import DeviceLayout.SolidModels: meshsize
        launcher_like = only_simulated(WithDirection(meshsized_entity(rect, 0.5μm)))
        @test meshsize(launcher_like) == 0.5 # WithDirection over MeshSized
        @test extract_direction(launcher_like) == 0°
        @test meshsize(wd_outer) == 0.5 # WithDirection over MeshSized(OptionalStyle)
        @test meshsize(opt2) == 0.5     # OptionalStyle(MeshSized) over WithDirection
        ## _direction_config
        @test _direction_config(0°) == "+X"
        @test _direction_config(90°) == "+Y"
        @test _direction_config(180°) == "-X"
        @test _direction_config(270°) == "-Y"

        # Normalization: 360° → +X, -90° → -Y, 450° → +Y
        @test _direction_config(360°) == "+X"
        @test _direction_config(-90°) == "-Y"
        @test _direction_config(450°) == "+Y"

        # Off-axis: [dx, dy, 0.0] format
        s45 = _direction_config(45°)
        @test s45 ≈ [cos(45°), sin(45°), 0.0]

        ## Port directions
        # Within atol tolerance → still +X
        @test _direction_config(0.0005°) == "+X"
        @test _direction_config(-0.0005°) == "+X"
        @test _direction_config(359.9995°) == "+X"
        # Place three rectangles directly on the schematic's top-level coordsys.
        # Two of them carry WithDirection; one is bare.
        g = SchematicGraph("test-g")
        sch = plan(g)
        rect1 = centered(Rectangle(1μm, 1μm))
        rect2 = centered(Rectangle(1μm, 1μm))
        rect3 = centered(Rectangle(1μm, 1μm))
        place!(sch, WithDirection(0°)(rect1), SemanticMeta(:myport))
        place!(sch, WithDirection(90°)(rect2), SemanticMeta(:myport))
        place!(sch, rect3, SemanticMeta(:myport))  # bare, no direction
        # Needs to be indexed first
        @test_throws "Repeated index" port_directions(sch, :myport)

        SchematicDrivenLayout.index_layer!(sch, :myport)
        dirs = port_directions(sch, :myport)
        # Indexed entities 1 and 2 have directions; entity 3 is bare so no entry.
        @test length(dirs) == 2
        @test dirs[1] == "+X"
        @test dirs[2] == "+Y"
        @test !haskey(dirs, 3)

        g = SchematicGraph("test-g-empty")
        sch = plan(g)
        rect = centered(Rectangle(1μm, 1μm))
        place!(sch, rect, SemanticMeta(:bareport))  # no WithDirection
        SchematicDrivenLayout.index_layer!(sch, :bareport)
        dirs = port_directions(sch, :bareport)
        @test isempty(dirs)
        # Entities with explicit index=0 (e.g. inner component entities after a
        # Phase-2 `index_layer!` flatten-and-clear pass) must be skipped by
        # port_directions.
        g = SchematicGraph("test-g-zeroidx")
        sch = plan(g)
        rect = centered(Rectangle(1μm, 1μm))
        place!(sch, WithDirection(0°)(rect), SemanticMeta(:zly, index=0))
        dirs = port_directions(sch, :zly)
        @test isempty(dirs)

        # SchematicGraph with component and rotated sub-cs
        cs = CoordinateSystem("comp")
        cs2 = CoordinateSystem("subcs")
        place!(cs2, WithDirection(0°)(rect1), SemanticMeta(:myport))
        addref!(cs, sref(cs2, rot=90°))
        comp = BasicComponent(cs)
        g = SchematicGraph("test")
        add_node!(g, comp)
        sch = plan(g)
        SchematicDrivenLayout.index_layer!(sch, :myport)
        dirs = port_directions(sch, :myport)
        @test length(dirs) == 1
        @test dirs[1] == "+Y"
    end
end
