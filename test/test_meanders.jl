@testitem "Meander specs" setup = [CommonTestSetup] begin
    ends(pa) = [p1(n.seg) for n in pa if pathlength(n.seg) > zero(pathlength(n.seg))]
    spec(; kw...) = Paths.MeanderSpec(; bend_radius=30μm, kw...)
    meander(s; to=Point(600μm, 0μm), kw...) =
        meander!(Path(μm), s, Paths.Trace(2μm); to, kw...)
    region = Rectangle(Point(-50μm, -50μm), Point(650μm, 600μm))
    inside(b, r) = all(b.ll .>= r.ll .- 1e-9μm) && all(b.ur .<= r.ur .+ 1e-9μm)
    errmsg(f) =
        try
            f()
            ""
        catch err
            err isa ArgumentError || rethrow()
            err.msg
        end
    builds(s; to=Point(600μm, 0μm), length) = pathlength(meander(s; to, length)) ≈ length

    @testset "Same geometry as bellow and radiator" begin
        for r in (50μm, -50μm)
            pb = Paths.bellow(Point(800.0μm, 0.0μm), 2000μm, r, Paths.Trace(2μm))
            side = r > zero(r) ? :left : :right
            s = Paths.MeanderSpec(
                bend_radius=50μm,
                rows=2,
                pattern=Paths.Transverse(; side)
            )
            pm = meander(s; to=Point(800μm, 0μm), length=2000μm)
            @test ends(pm) ≈ ends(pb) atol = 1e-9μm
        end
        for (nseg, offset) in ((1, 0.7), (2, 0.0), (3, -0.5))
            pr = Paths.radiator(
                Point(1500.0μm, 0.0μm),
                6000μm,
                nseg,
                50μm,
                Paths.Trace(2μm);
                offset
            )
            # `radiator`'s `offset` is a fraction of its end rows' mean length
            hₑ = pathlength(pr[3].seg) / (1 + offset)
            s = Paths.MeanderSpec(
                bend_radius=50μm,
                pattern=Paths.Transverse(side=:both, side_offset=offset * hₑ),
                rows=2nseg + 1
            )
            pm = meander(s; to=Point(1500μm, 0μm), length=6000μm)
            @test ends(pm) ≈ ends(pr) atol = 1e-9μm
        end
    end

    @testset "Length, endpoint and region" begin
        # A centerline region 1 μm inside `region` keeps the 2 μm trace inside `region`
        inner(r) = Rectangle(r.ll + Point(0μm, 1μm), r.ur - Point(0μm, 1μm))
        s = spec(; region=inner(region))
        pa = meander(s; length=2500μm)
        @test pathlength(pa) ≈ 2500μm atol = 1e-9μm
        @test p1(pa) ≈ Point(600μm, 0μm) atol = 1e-9μm
        @test α1(pa) ≈ 0° atol = 1e-9°
        @test inside(bounds(pa), region)
        # Fewest rows: 4, each as long as the length requires
        @test count(n -> n.seg isa Paths.Turn, pa) == 5
        @test pathlength(pa[3].seg) ≈ 440.7522203923062μm
        pm = meander(spec(; region=inner(region), rows=:most); length=2500μm)
        @test count(n -> n.seg isa Paths.Turn, pm) == 11
        @test pathlength(pm) ≈ 2500μm atol = 1e-9μm

        outer = Rectangle(Point(-50μm, -300μm), Point(650μm, 300μm))
        s = spec(;
            region=inner(outer),
            pattern=Paths.Transverse(side=:both, side_offset=50μm, forward_offset=-60μm)
        )
        lo, hi = Paths.meander_capacity(s, 600μm)
        for e in (lo, (lo + hi) / 2, hi)
            pa = meander(s; length=600μm + e)
            @test pathlength(pa) ≈ 600μm + e atol = 1e-9μm
            @test p1(pa) ≈ Point(600μm, 0μm) atol = 1e-9μm
            @test inside(bounds(pa), outer)
            # The middle of the meander is at the offsets
            @test bounds(pa).ll.y + bounds(pa).ur.y ≈ 2 * 50μm
            @test pathlength(pa[1].seg) - pathlength(pa[end].seg) ≈ 2 * -60μm
            # No degenerate segments from rounding at the ends of the range
            @test all(n -> pathlength(n.seg) > 1e-9μm, pa)
        end
        lo1, _ = Paths.meander_capacity(spec(), 600μm)
        @test all(n -> pathlength(n.seg) > 1e-9μm, meander(spec(); length=600μm + lo1))
        @test_throws ArgumentError meander(s; length=600μm + lo - 1μm)
        @test_throws ArgumentError meander(s; length=600μm + hi + 1μm)
        @test Paths.meander_capacity(spec(), 600μm)[2] == Inf * μm

        # On one side, `side_offset` moves the turns nearest the line to `to`
        for (side, o) in ((:left, -20μm), (:left, 20μm), (:right, -20μm), (:right, 20μm))
            pa = meander(
                spec(; rows=4, pattern=Paths.Transverse(; side, side_offset=o));
                length=2500μm
            )
            @test pathlength(pa) ≈ 2500μm atol = 1e-9μm
            @test p1(pa) ≈ Point(600μm, 0μm) atol = 1e-9μm
            # The inner turns' outer edge, or the straights on the line if they are farther
            b = bounds(pa)
            @test (side === :left ? b.ll.y : b.ur.y) ≈
                  (side === :left ? min(o, 0μm) - 1μm : max(o, 0μm) + 1μm)
        end
        # With 2 rows there are no inner turns
        @test ends(meander(spec(; rows=2); length=1000μm)) ≈ ends(
            meander(
                spec(; rows=2, pattern=Paths.Transverse(side_offset=20μm));
                length=1000μm
            )
        )

        # A larger pitch, and a region that binds on the right
        outer = Rectangle(Point(-50μm, -300μm), Point(650μm, 150μm))
        for side in (:left, :right)
            s = spec(; region=inner(outer), pitch=75μm, pattern=Paths.Transverse(; side))
            lo, hi = Paths.meander_capacity(s, 600μm)
            pa = meander(s; length=600μm + hi)
            @test pathlength(pa) ≈ 600μm + hi atol = 1e-9μm
            @test p1(pa) ≈ Point(600μm, 0μm) atol = 1e-9μm
            @test inside(bounds(pa), outer)
            @test bounds(pa).ur.y ≈ (side === :left ? 150μm : 1μm)
            @test bounds(pa).ll.y ≈ (side === :left ? -1μm : -300μm)
            @test_throws "can be at most" meander(s; length=600μm + hi + 1μm)
        end

        # A region that starts at the path's end and at the line to `to`
        s = spec(; region=Rectangle(Point(0μm, 0μm), Point(600μm, 600μm)))
        @test pathlength(meander(s; length=2500μm)) ≈ 2500μm

        # A length equal to the distance is a straight, unless `rows` is fixed
        pa = meander(spec(; region); length=600μm)
        @test length(pa) == 1 && pa[1].seg isa Paths.Straight
        @test pathlength(pa) ≈ 600μm
        @test_throws "Increase the length, use `rows=:fewest` for a straight, or move `to` " *
                     "531.504 μm ahead." meander(spec(; rows=2); length=600μm)
        @test builds(spec(; rows=2); to=Point(531.504μm, 0μm), length=600μm)

        # Any start pose, `total_length`, other units
        pa = Path(Point(10μm, 20μm); α0=30°)
        straight!(pa, 100μm, Paths.CPW(10μm, 6μm))
        to = p1(pa) + 900μm * Point(cosd(30), sind(30))
        meander!(pa, spec(pattern=Paths.Transverse(side=:right)); to, total_length=3mm)
        @test pathlength(pa) ≈ 3mm atol = 1e-9μm
        @test p1(pa) ≈ to atol = 1e-9μm
        @test α1(pa) ≈ 30°
        @test all(n -> n.sty == Paths.CPW(10μm, 6μm), pa)
        # A taper applies to the first segment, as with `straight!`
        pa = meander!(
            Path(μm),
            spec(),
            Paths.TaperTrace(10μm, 2μm);
            to=Point(600μm, 0μm),
            length=2500μm
        )
        @test pa[1].sty isa Paths.TaperTrace
        @test all(n -> n.sty == Paths.Trace(2μm), pa[2:end])
        # `region` is in the meander's frame, not the path's coordinates
        p0 = Point(10μm, 20μm)
        pa = Path(p0; α0=90°)
        meander!(
            pa,
            spec(; region=inner(region)),
            Paths.Trace(2μm);
            to=p0 + Point(0μm, 600μm),
            length=2500μm
        )
        @test p1(pa) ≈ p0 + Point(0μm, 600μm) atol = 1e-9μm
        @test inside(bounds(pa), bounds((Translation(p0) ∘ Rotation(90°))(region)))
        pa = Path(nm)
        meander!(
            pa,
            spec(pattern=Paths.Transverse(side=:both, side_offset=20μm)),
            Paths.Trace(2μm);
            to=Point(600μm, 0μm),
            length=2.5mm
        )
        @test pathlength(pa) ≈ 2.5mm
        @test bounds(pa).ll.y + bounds(pa).ur.y ≈ 40μm
        pa = Path(Point(0.0, 0.0))
        meander!(
            pa,
            Paths.MeanderSpec(bend_radius=30, pattern=Paths.Transverse(forward_offset=10)),
            Paths.Trace(2.0);
            to=Point(600, 0),
            length=2500
        )
        @test pathlength(pa) ≈ 2500
        # A unitless zero offset takes the other's unit
        @test Paths.Transverse(side_offset=10μm).forward_offset === 0.0μm
        @test spec().pattern.side_offset === 0.0μm
        # `pitch = 2bend_radius` in other units, with no straights between turns
        @test Paths.MeanderSpec(bend_radius=0.03mm, pitch=60μm).pitch == 60μm
        pa = meander(spec(; pitch=60000nm); length=2500μm)
        @test count(n -> n.seg isa Paths.Turn, pa) == 3
        @test length(pa) == 7
    end

    @testset "Errors" begin
        @test_throws "`side` must be" Paths.Transverse(side=:up)
        @test_throws "`side_offset` must be finite" Paths.Transverse(side_offset=Inf * μm)
        @test_throws "`forward_offset` must be finite" Paths.Transverse(
            forward_offset=NaN * μm
        )
        @test_throws "`bend_radius` must be positive" spec(bend_radius=0μm)
        @test_throws "`bend_radius` must be positive and finite" spec(bend_radius=Inf * μm)
        @test_throws "`pitch` must be finite" spec(pitch=Inf * μm)
        @test_throws "`pitch` must be at least" spec(pitch=50μm)
        @test_throws "`rows` must be" spec(rows=1)
        @test_throws "exactly one of" meander(spec(); length=2500μm, total_length=2500μm)
        @test_throws "straight ahead" meander(spec(); to=Point(600μm, 1μm), length=2500μm)
        @test_throws "meander!(path, endpoint, len, nseg, r)" meander(
            spec();
            to=Point(600μm, 1μm),
            length=2500μm
        )
        @test_throws "not behind it" meander(spec(); to=Point(-600μm, 0μm), length=2500μm)
        # Every remedy offered builds
        @test_throws "Move `to` 120.0 μm ahead or reduce `bend_radius` to 25.0 μm." meander(
            spec();
            to=Point(100μm, 0μm),
            length=2500μm
        )
        @test builds(spec(); to=Point(120μm, 0μm), length=2500μm)
        @test builds(spec(bend_radius=25μm); to=Point(100μm, 0μm), length=2500μm)
        # `pitch = 2bend_radius` still needs 120 μm, so it isn't offered
        @test_throws "Move `to` 140.0 μm ahead or reduce `bend_radius` to 10.0 μm." meander(
            spec(; pitch=80μm);
            to=Point(100μm, 0μm),
            length=2500μm
        )
        @test builds(
            spec(bend_radius=10μm, pitch=80μm);
            to=Point(100μm, 0μm),
            length=2500μm
        )
        # `to` can't move past `region`
        s = spec(; region=Rectangle(Point(0μm, -1μm), Point(100μm, 300μm)))
        @test errmsg(() -> meander(s; to=Point(100μm, 0μm), length=300μm)) ==
              "`to` is 100.0 μm ahead of the end of the path, too close for a meander " *
              "with `side=:left`, which needs at least 120.0 μm at `bend_radius` = " *
              "30.0 μm and `pitch` = 60.0 μm. Reduce `bend_radius` to 25.0 μm."
        s = spec(; region=Rectangle(Point(0μm, -1μm), Point(600μm, 600μm)), rows=12)
        @test_throws "12 rows need `to` at least 720.0 μm ahead of the end of the path, but " *
                     "it is 600.0 μm ahead. Use 10 rows or reduce `bend_radius` to 25.0 μm." meander(
            s;
            length=2500μm
        )
        @test builds(spec(; region=s.region, rows=10); length=2500μm)
        @test builds(spec(; region=s.region, rows=12, bend_radius=25μm); length=2500μm)
        @test_throws "but the length requested is 170.0 μm. Reduce `bend_radius` to " *
                     "4.37984 μm." meander(
            spec(; rows=4);
            to=Point(150μm, 0μm),
            length=170μm
        )
        @test builds(
            spec(; rows=4, bend_radius=4.37984μm);
            to=Point(150μm, 0μm),
            length=170μm
        )
        # `forward_offset` needs distance on both sides of the middle
        s = spec(; pattern=Paths.Transverse(forward_offset=250μm))
        @test errmsg(() -> meander(s; length=2500μm)) ==
              "`to` is 600.0 μm ahead of the end of the path, too close for a meander " *
              "with `side=:left`, which needs at least 620.0 μm at `bend_radius` = " *
              "30.0 μm, `pitch` = 60.0 μm and `forward_offset` = 250.0 μm. Move `to` " *
              "620.0 μm ahead or reduce `bend_radius` to 25.0 μm."
        @test builds(s; to=Point(620μm, 0μm), length=2500μm)
        @test builds(
            spec(; bend_radius=25μm, pattern=s.pattern);
            to=Point(600μm, 0μm),
            length=2500μm
        )
        # `side_offset` lengthens the shortest meander, and only its turns scale with
        # `bend_radius`
        s = spec(; pattern=Paths.Transverse(side=:both, side_offset=40μm))
        msg = errmsg(() -> meander(s; length=900μm))
        @test startswith(
            msg,
            "a meander to `to`, 600.0 μm ahead, must be at least 922.743 μm"
        )
        @test occursin("reduce `bend_radius` to 25.8075 μm", msg)
        @test endswith(msg, "or move `to` 577.256 μm ahead.")
        @test builds(s; to=Point(577.256μm, 0μm), length=900μm)
        @test builds(
            spec(; bend_radius=25.8075μm, pattern=s.pattern);
            to=Point(600μm, 0μm),
            length=900μm
        )
        # No single change works, so none is offered
        s = spec(; region=Rectangle(Point(0μm, -1μm), Point(400μm, 100μm)), rows=6)
        @test endswith(errmsg(() -> meander(s; to=Point(200μm, 0μm), length=3mm)), "ahead.")
        # Below the distance, moving `to` closer gives a straight
        @test_throws "must be at least that long, but the length requested is 50.0 μm. " *
                     "Increase the length or move `to` 50.0 μm ahead." meander(
            spec();
            to=Point(100μm, 0μm),
            length=50μm
        )
        @test_throws "the meander's length must be finite" meander(spec(); length=NaN * μm)
        @test_throws "the meander's length must be finite" meander(spec(); length=Inf * μm)
        @test_throws "must be at least 668.496 μm long" meander(spec(); length=610μm)
        # Fewer rows are offered only if they fit
        @test_throws "Increase the length, reduce `bend_radius` to 2.18992 μm, or move `to` " *
                     "473.008 μm ahead." meander(spec(; rows=4); length=610μm)
        @test builds(spec(; rows=4); to=Point(473.008μm, 0μm), length=610μm)
        @test_throws "Increase the length, reduce `bend_radius` to 21.8992 μm, use 2 rows, " *
                     "or move `to` 563.008 μm ahead." meander(spec(; rows=4); length=700μm)
        @test builds(spec(; rows=4, bend_radius=21.8992μm); length=700μm)
        @test builds(spec(; rows=2); length=700μm)
        # Moving `to` closer, when the length is above the distance but below the minimum
        s = spec(; region=Rectangle(Point(0μm, -1μm), Point(600μm, 300μm)))
        @test_throws "Increase the length, reduce `bend_radius` to 17.5193 μm, or move `to` " *
                     "571.504 μm ahead." meander(s; length=640μm)
        @test builds(s; to=Point(571.504μm, 0μm), length=640μm)
        @test builds(spec(; region=s.region, bend_radius=17.5193μm); length=640μm)
        # Below the distance to `to`, no `bend_radius` helps
        @test_throws "must be at least that long, but the length requested is 500.0 μm. " *
                     "Increase the length or move `to` 500.0 μm ahead." meander(
            spec();
            length=500μm
        )
        pa = Path(μm)
        straight!(pa, 3500μm, Paths.Trace(2μm))
        @test_throws "`total_length` = 3000.0 μm leaves -500.0 μm for the meander. " *
                     "Increase the length." meander!(
            pa,
            spec();
            to=Point(4100μm, 0μm),
            total_length=3mm
        )
        # In the path's unit
        @test_throws "668496.0 nm long with 2 rows at `bend_radius` = 30000.0 nm" meander!(
            Path(nm),
            spec(),
            Paths.Trace(2μm);
            to=Point(600μm, 0μm),
            length=610μm
        )
        # Only remedies that work by themselves: `side=:both` has no room on the right in
        # `region`, and `pitch` doesn't limit a fixed row count
        @test_throws "can be at most 6342.48 μm long with 10 rows at `pitch` = 60.0 μm " *
                     "in `region`, but the length requested is 25000.0 μm. Enlarge " *
                     "`region`." meander(spec(; region); length=25mm)
        @test_throws "Enlarge `region` or use 6 rows." meander(
            spec(; region, rows=4, pitch=80μm);
            length=3000μm
        )
        @test builds(spec(; region, rows=6, pitch=80μm); length=3000μm)
        @test_throws "Enlarge `region`." meander(
            spec(; region, rows=6, pitch=80μm);
            length=5000μm
        )
        s = spec(; region=Rectangle(Point(-50μm, -300μm), Point(650μm, 300μm)))
        @test_throws "Enlarge `region` or use `side=:both`." meander(s; length=4000μm)
        s = spec(; region=Rectangle(Point(-50μm, -300μm), Point(650μm, 150μm)))
        @test_throws "or use `side=:both` with `side_offset` = -75.0 μm." meander(
            s;
            length=2500μm
        )
        s = spec(; region=s.region, pattern=Paths.Transverse(side=:both, side_offset=-75μm))
        @test pathlength(meander(s; length=2500μm)) ≈ 2500μm
        @test_throws "Enlarge `region` or reduce `pitch`." meander(
            spec(; region=Rectangle(Point(-50μm, -1μm), Point(650μm, 300μm)), pitch=80μm);
            length=3000μm
        )
        # `to` can move only as far as `region` reaches; the distance offered works
        s = spec(; region=Rectangle(Point(-50μm, -50μm), Point(1000μm, 600μm)))
        @test_throws "Enlarge `region` or move `to` 840.0 μm ahead." meander(
            s;
            length=8000μm
        )
        @test pathlength(meander(s; to=Point(840μm, 0μm), length=8000μm)) ≈ 8000μm
        # Without an x limit; on nm paths, large numbers print without an exponent
        s = spec(; region=Rectangle(Point(-50μm, -50μm), Point(Inf * μm, 600μm)))
        @test_throws "Enlarge `region` or move `to` 2400.0 μm ahead." meander(
            s;
            length=25mm
        )
        @test builds(s; to=Point(2400μm, 0μm), length=25mm)
        # An unbounded y edge on the unused side: no `side_offset` to offer, but the other side fits
        for (side, other, ll, ur) in (
            (:left, :right, Point(-50μm, -Inf * μm), Point(650μm, 100μm)),
            (:right, :left, Point(-50μm, -100μm), Point(650μm, Inf * μm))
        )
            s = spec(; region=Rectangle(ll, ur), pattern=Paths.Transverse(; side))
            @test_throws "requested is 25000.0 μm. Enlarge `region` or use `side=:$other`." meander(
                s;
                length=25mm
            )
            @test builds(
                spec(; region=s.region, pattern=Paths.Transverse(; side=other));
                length=25mm
            )
        end
        @test_throws "can be at most 6342480 nm long with 10 rows at `pitch` = 60000.0 nm " *
                     "in `region`, but the length requested is 8000000 nm. Enlarge `region` " *
                     "or move `to` 840000.0 nm ahead." meander!(
            Path(nm),
            spec(; region=Rectangle(Point(-50μm, -50μm), Point(1000μm, 600μm))),
            Paths.Trace(2μm);
            to=Point(600μm, 0μm),
            length=8000μm
        )
        # More rows that would land in a gap between row counts aren't offered
        @test_throws "requested is 700.0 μm. Enlarge `region`." meander(
            spec(; region=Rectangle(Point(0μm, -1μm), Point(600μm, 70μm)), rows=2);
            length=700μm
        )
        # The other side is offered when it fits, and `side=:both` isn't when its minimum
        # is too long
        s = spec(; region=Rectangle(Point(0μm, -300μm), Point(180μm, 60μm)))
        @test_throws "Enlarge `region` or use `side=:right`." meander(
            s;
            to=Point(180μm, 0μm),
            length=280μm
        )
        s = spec(; region=s.region, pattern=Paths.Transverse(side=:right))
        @test pathlength(meander(s; to=Point(180μm, 0μm), length=280μm)) ≈ 280μm
        @test_throws "even number of rows" spec(; rows=3)
        @test_throws "`rows` must be" Paths.MeanderSpec{typeof(1.0μm)}(
            30.0μm,
            60.0μm,
            nothing,
            Paths.Transverse(),
            :foo
        )
        @test_throws "12 rows need `to` at least 720.0 μm" meander(
            spec(; rows=12);
            length=2500μm
        )
        @test_throws "`d` = 600.0 μm is too short for 12 rows, which need at least 720.0 μm" Paths.meander_capacity(
            spec(; rows=12),
            600μm
        )
        @test_throws "`d` must be finite" Paths.meander_capacity(spec(), Inf * μm)
        @test_throws "must contain the line" meander(
            spec(region=Rectangle(Point(0μm, 0μm), Point(500μm, 600μm)));
            length=2500μm
        )
        @test_throws "leaves no space for rows" meander(
            spec(region=region, pattern=Paths.Transverse(side=:both));
            length=2500μm
        )
        # `bend_radius` is offered only if rows fit and reach the length with it
        s = spec(; region=Rectangle(Point(0μm, -1μm), Point(600μm, 40μm)))
        ℓ = 600μm + 4 * (π - 2) * 20μm
        @test_throws "to the right. Enlarge `region` or reduce `bend_radius` to 20.0 μm." meander(
            s;
            length=ℓ
        )
        @test builds(spec(; region=s.region, bend_radius=20μm); length=ℓ)
        @test_throws "to the right. Enlarge `region`." meander(s; length=700μm)
        s = spec(; region=Rectangle(Point(0μm, -1μm), Point(600μm, 0μm)))
        @test_throws "but `region` leaves 0.0 μm to the left and 1.0 μm to the right. " *
                     "Enlarge `region`." meander(s; length=2500μm)
        # Turns that `side_offset` moves across the line to `to` need room there too
        s = spec(; region=s.region, rows=4, pattern=Paths.Transverse(side_offset=-5μm))
        @test_throws "they reach at least 60.0 μm to the left and 5.0 μm to the right" meander(
            s;
            length=2500μm
        )
        # A fixed row count always adds length, so only a straight fits the distance
        s = spec(; region=Rectangle(Point(0μm, -1μm), Point(600μm, 0μm)), rows=2)
        @test_throws "requested is 600.0 μm. Use `rows=:fewest` for a straight." meander(
            s;
            length=600μm
        )
        @test_throws "leaves no space for rows" Paths.meander_capacity(
            spec(region=region, pattern=Paths.Transverse(side=:both)),
            600μm
        )
        # Row counts whose ranges of length leave a gap
        @test_throws "2 rows give 668.496 μm to 708.496 μm, 4 rows give 736.991 μm to " *
                     "816.991 μm. Change" meander(
            spec(region=Rectangle(Point(0μm, 0μm), Point(600μm, 80μm)));
            length=720μm
        )
        # Only the counts on either side of the length
        @test_throws "ahead: 4 rows give" meander(
            spec(region=Rectangle(Point(0μm, -1μm), Point(600μm, 70μm)));
            length=790μm
        )
    end
end
