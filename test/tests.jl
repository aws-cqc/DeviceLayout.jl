@testitem "Points" setup = [CommonTestSetup] begin
    @testset "> Point constructors" begin
        @test_throws ErrorException Point(2, 3m2μm)
        @test_throws ErrorException Point(2s, 3s)    # has to be a length
        @test typeof(Point(2, 3)) == Point{Int}
        @test typeof(Point(2, 3.0)) == Point{Float64}
        @test typeof(Point(2.0, 3)) == Point{Float64}
        @test typeof(Point(2m2μm, 3.0m2μm)) == Point{typeof(3.0m2μm)}
        @test typeof(Point(2m2μm, 3cm2μm)) == Point{typeof(2μm2μm)}
        @test typeof(Point(2.0m2μm, 3cm2μm)) == Point{typeof(2.0μm2μm)}
        @test typeof(Point(2m2nm, 3.0m2nm)) == Point{typeof(3.0m2nm)}
        @test typeof(Point(2m2nm, 3cm2nm)) == Point{typeof(2nm2nm)}
        @test typeof(Point(2.0m2nm, 3cm2nm)) == Point{typeof(2.0nm2nm)}
        @test typeof(Point(1.0 / μm2μm, 1.0 / nm2μm)) == Point{typeof(1.0 / μm2μm)}
        @test typeof(Point(1.0 / μm2nm, 1.0 / nm2nm)) == Point{typeof(1.0 / nm2nm)}
        @test typeof(Point(1.0nm / μm, 1.0nm / μm)) == Point{Float64}
        @test typeof(Point(1nm / μm, 1nm / μm)) == Point{Rational{Int}}
    end

    @testset "> Point arithmetic" begin
        @test Point(2, 3) + Point(4, 5) === Point(6, 8)
        @test Point(1, 0) - Point(0, 1) === Point(1, -1)
        @test Point(3, 3) / 3 === Point(1.0, 1.0)
        @test Point(1, 1) * 3 === Point(3, 3)
        @test 3 * Point(1, 1) === Point(3, 3)
        @test Point(2m2μm, 3m2μm) + Point(4m2μm, 5m2μm) === Point(6m2μm, 8m2μm)
        @test Point(2m2μm, 3m2μm) + Point(4cm2μm, 5cm2μm) ===
              Point(2040000μm2μm, 3050000μm2μm)
        @test Point(2.0m2μm, 3m2μm) + Point(4cm2μm, 5cm2μm) ===
              Point(2040000.0μm2μm, 3050000.0μm2μm)
        @test Point(2m2nm, 3m2nm) + Point(4m2nm, 5m2nm) === Point(6m2nm, 8m2nm)
        @test Point(2m2nm, 3m2nm) + Point(4cm2nm, 5cm2nm) ===
              Point(2040000000nm2nm, 3050000000nm2nm)
        @test Point(2.0m2nm, 3m2nm) + Point(4cm2nm, 5cm2nm) ===
              Point(2040000000.0nm2nm, 3050000000.0nm2nm)
        # Robust predicates
        @test DeviceLayout.orientation(Point(0.0, 0.0), Point(1.0, 1.0), Point(2.0, 2.0)) ==
              0.0
        @test DeviceLayout.orientation(
            Point(0.0, 1e-40),
            Point(1.0, 1.0),
            Point(2.0, 2.0)
        ) == 1.0
        # Exact for integers whose products overflow, like femtometer-grid coordinates 1 cm apart
        @test DeviceLayout.orientation(Point(0, 0), Point(10^13, 0), Point(0, 10^13)) == 1
        @test DeviceLayout.orientation(Point(0, 0), Point(0, 10^13), Point(10^13, 0)) == -1
    end

    @testset "> Point array arithmetic" begin
        @test [Point(1, 2), Point(3, 4)] .+ Point(1, 1) == [Point(2, 3), Point(4, 5)]
        @test Point(1, 1) .+ [Point(1, 2), Point(3, 4)] == [Point(2, 3), Point(4, 5)]
        @test [Point(1, 2), Point(3, 4)] + [Point(1, 1), Point(-1, 2)] ==
              [Point(2, 3), Point(2, 6)]

        @test [Point(1, 2), Point(3, 4)] .- Point(1, 1) == [Point(0, 1), Point(2, 3)]
        @test Point(1, 1) .- [Point(1, 2), Point(2, 3)] == [Point(0, -1), Point(-1, -2)]
        @test [Point(2, 3)] - [Point(1, 3)] == [Point(1, 0)]
        @test_throws DimensionMismatch Point(1, 2) - [Point(1, 0)]
        @test_throws DimensionMismatch [Point(2, 3)] - Point(1, 0)
        @test_throws DimensionMismatch Point(1, 2) + [Point(3, 4)]
        @test_throws DimensionMismatch [Point(1, 2)] + Point(3, 4)

        @test [Point(1, 3)] .* 3 == [Point(3, 9)]
        @test [Point(1, 3)] * 3 == [Point(3, 9)]
        @test 3 .* [Point(1, 3)] == [Point(3, 9)]
        @test 3 * [Point(1, 3)] == [Point(3, 9)]

        @test [Point(1m2μm, 2m2μm)] + [Point(1cm2μm, 2cm2μm)] ==
              [Point(101000000μm2μm // 100, 202000000μm2μm // 100)]
        @test [Point(1m2μm, 2m2μm)] .+ Point(1cm2μm, 2cm2μm) ==
              [Point(101000000μm2μm // 100, 202000000μm2μm // 100)]
        @test [Point(1m2μm, 2m2μm)] - [Point(1cm2μm, 2cm2μm)] ==
              [Point(99000000μm2μm // 100, 198000000μm2μm // 100)]
        @test [Point(1m2μm, 2m2μm)] .- Point(1cm2μm, 2cm2μm) ==
              [Point(99000000μm2μm // 100, 198000000μm2μm // 100)]

        @test [Point(1m2nm, 2m2nm)] + [Point(1cm2nm, 2cm2nm)] ==
              [Point(101000000000nm2nm // 100, 202000000000nm2nm // 100)]
        @test [Point(1m2nm, 2m2nm)] .+ Point(1cm2nm, 2cm2nm) ==
              [Point(101000000000nm2nm // 100, 202000000000nm2nm // 100)]
        @test [Point(1m2nm, 2m2nm)] - [Point(1cm2nm, 2cm2nm)] ==
              [Point(99000000000nm2nm // 100, 198000000000nm2nm // 100)]
        @test [Point(1m2nm, 2m2nm)] .- Point(1cm2nm, 2cm2nm) ==
              [Point(99000000000nm2nm // 100, 198000000000nm2nm // 100)]
    end

    @testset "> Point array isapprox" begin
        p, q = Point(1.0, 2.0), Point(3.0, 4.0)
        @test !isapprox(Point{Float64}[], [p])
        @test !isapprox([p], Point{Float64}[])
        @test !isapprox([p], [p, q, q])
        @test !isapprox(reshape([p, q], 1, 2), [p, q])
        @test isapprox(Point{Float64}[], Point{Float64}[])
        @test isapprox([p, q], [p, q + Point(1e-12, 0)])
        @test !isapprox([p, q], [p, q + Point(1e-3, 0)])
        @test isapprox([p, q], [p, q + Point(1e-3, 0)]; atol=1e-2)
        @test !isapprox([Point(1.0μm, 2.0μm)], Point{typeof(1.0μm)}[])
        @test isapprox([Point(1.0μm, 2.0μm)], [Point(1000.0nm, 2000.0nm)])
        @test !isapprox([Point(1.0μm, 2.0μm)], [Point(1000.0nm, 2000.0nm), p * μm])
        @test isapprox([Point(1, 2)], [Point(1.0, 2.0)])
        @test !isapprox([Point(1, 2)], [Point(1.0, 2.0), q])
        tri = [Point(0.0, 0.0), Point(1.0, 0.0), Point(1.0, 1.0)]
        @test !isapprox(Polygon(tri), Polygon([tri..., Point(0.0, 1.0)]))
        @test isapprox(Polygon(tri), Polygon([tri[1], tri[2], tri[3] + Point(1e-12, 0)]))
    end

    @testset "> Point accessors" begin
        @test getx(Point(1, 2)) == 1
        @test gety(Point(1, 2)) == 2
    end

    @testset "> Point conversion" begin
        @test [Point(1, 3), Point(2, 4)] .* m2μm ==
              [Point(1m2μm, 3m2μm), Point(2m2μm, 4m2μm)]
        @test convert(Point{Float64}, Clipper.IntPoint(1, 2)) == Point(1.0, 2.0)
        @test convert(Point{Int}, Clipper.IntPoint(1, 2)) == Point(1, 2)
    end

    @testset "> Point promotion" begin
        @test promote_type(typeof(Point(1, 2)), typeof(Point(1μm / nm, 1μm / nm))) ==
              Point{Int}
        @test promote_type(typeof(Point(1, 2)), typeof(Point(1μm / nm, 1nm / μm))) ==
              Point{Rational{Int}}
        @test promote_type(
            typeof(Point(1.0nm2μm, 2.0nm2μm)),
            typeof(Point(1.0cm2μm, 1.0cm2μm))
        ) == Point{typeof(1.0μm2μm)}
        @test promote_type(
            typeof(Point(1.0 / nm2μm, 2.0 / nm2μm)),
            typeof(Point(1.0 / cm2μm, 1.0 / cm2μm))
        ) == Point{typeof(1.0 / μm2μm)}
        @test coordinatetype([Point(1nm2μm, 1nm2μm), Point(1.0cm2μm, 1.0cm2μm)]) ==
              coordinatetype(Point{typeof(1.0μm2μm)})
    end
end

@testitem "Preferences" setup = [CommonTestSetup] begin
    @test DeviceLayout.unit_preference == "PreferNanometers"
    @test_throws ArgumentError DeviceLayout.set_unit_preference!("Nanometers")
    @test_logs (:info, r"New unit preference set") DeviceLayout.set_unit_preference!(
        "PreferMicrons";
        local_only=false
    )
    @test DeviceLayout.load_preference(DeviceLayout, "units") == "PreferMicrons"
    @test_logs (:info, r"currently compiled setting") DeviceLayout.set_unit_preference!(
        "PreferNanometers"
    ) # local_only => will override
    @test DeviceLayout.load_preference(DeviceLayout, "units") == "PreferNanometers"
    # Delete units preference in generated LocalPreferences.toml; this ensures that
    # a second execution of this test block will pass when running locally.
    # Specifically, ensures that the line above 
    #   DeviceLayout.set_unit_preference!("PreferMicrons"; local_only=false)
    # is not ignored.
    Preferences.delete_preferences!("DeviceLayout", "units"; force=true)

    # Color themes -- default is light theme
    @test DeviceLayout.Graphics.get_color_scheme() == :glasbey_bw_minc_20_maxl_70_n256
    c = DeviceLayout.Graphics.lcolor(1)
    # Switch to dark
    @test_logs (:info, r"Color scheme set") DeviceLayout.Graphics.set_theme!("dark")
    @test DeviceLayout.Graphics.get_color_scheme() == :glasbey_bw_minc_20_minl_30_n256
    # Change takes place without restarting
    @test DeviceLayout.Graphics.lcolor(1) != c
    @test_throws "Theme must be" DeviceLayout.Graphics.set_theme!("invalid")
    # Leave no preference
    Preferences.delete_preferences!(
        DeviceLayout,
        DeviceLayout.Graphics.COLOR_THEME_PREF,
        force=true
    )
end

@testitem "Polygon basics" setup = [CommonTestSetup] begin
    @testset "> Rectangle construction" begin
        # lower-left and upper-right constructor
        r = Rectangle(Point(1, 2), Point(2, 0))
        @test typeof(r) == Rectangle{Int}
        @test r.ll == Point(1, 0)
        @test r.ur == Point(2, 2)

        # with units
        # @test typeof(Rectangle(Point(1m,2cm), Point(3nm,4μm))) ==
        # Rectangle{typeof(1ru//1)} #TODO: uncomment once Julia #18465 is fixed

        # width and height constructor
        @test typeof(Rectangle(1, 2)) == Rectangle{Int}
        @test typeof(Rectangle(1.0, 2)) == Rectangle{Float64}
        @test typeof(Rectangle(1.0m2μm, 2.0μm2μm)) == Rectangle{typeof(1.0 * μm2μm)}
    end

    @testset "> Polygon construction" begin
        @test_throws ErrorException Polygon(Point(1, 2), Point(3, 5), Point(4cm2μm, 7cm2μm))
    end

    @testset "> Rectangle methods" begin
        # width and height
        @test width(Rectangle(1, 2)) === 1
        @test height(Rectangle(1, 2)) === 2
        @test width(Rectangle(1m, 2m)) === 1m
        @test height(Rectangle(1m, 2m)) === 2m

        # propriety
        @test Rectangle(Point(3, 3), Point(0, 0)) == Rectangle(Point(0, 0), Point(3, 3))
        @test isproper(Rectangle(3, 3))
        @test !isproper(Rectangle(0, 0))

        # centering
        @test centered(Rectangle(1, 1)) == Rectangle(Point(-0.5, -0.5), Point(0.5, 0.5))

        # Rectangle equality
        @test Rectangle(1, 2) == Rectangle(1, 2)
        @test Rectangle(1, 2) ≈ Rectangle(1, 2)

        # Rectangle bounds
        @test bounds(Rectangle(1, 2)) == Rectangle(1, 2)
    end

    @testset "> Polygon methods" begin
        pfloat = Polygon(Point(0.0m, 0.0m), Point(1.0m, 0.0m), Point(0.0m, 1.0m))
        # Polygon equality
        @test pfloat == Polygon(Point(0.0m, 0.0m), Point(1.0m, 0.0m), Point(0.0m, 1.0m))
        @test pfloat ≈ Polygon(Point(0.0m, 0.0m), Point(1.0m, 0.0m), Point(0.0m, 1.0m))

        # Bounds
        @test bounds(pfloat) ≈ Rectangle(1m, 1m)

        # Perimeter
        @test perimeter(pfloat) ≈ (2 + sqrt(2))m
        badpoly = Polygon(Point{Float64}[])
        @test perimeter(badpoly) == 0.0

        @test Polygons.signed_area(pfloat) == 0.5m^2
        @test Polygons.signed_area(Polygon(reverse(points(pfloat)))) == -0.5m^2
        @test Polygons.area(Polygon(reverse(points(pfloat)))) == 0.5m^2
        @test (!).(is_sliver(pfloat))
    end
end

@testitem "Polygon coordinate transformations" setup = [CommonTestSetup] begin
    pfloat = Polygon(Point(0.0m, 0.0m), Point(1.0m, 0.0m), Point(0.0m, 1.0m))
    pint = Polygon(Point(0m, 0m), Point(1m, 0m), Point(0m, 1m))
    rfloat = Rectangle(1.0m, 1.0m)
    rint = Rectangle(1m, 1m)
    pfloatrot = Polygon(Point(0.0m, 0.0m), Point(0.0m, 1.0m), Point(-1.0m, 0.0m))
    pfloattr = Polygon(Point(1.0m, 2.0m), Point(2.0m, 2.0m), Point(1.0m, 3.0m))
    rotDeg = Rotation(90°)
    rotRad = Rotation(π / 2 * rad)
    rotFlt = Rotation(π / 2)
    rotPi2 = RotationPi(1 / 2)
    trU = Translation(1m, 2m)
    @test rotDeg(pfloat) ≈ pfloatrot
    @test rotRad(pfloat) ≈ pfloatrot
    @test rotFlt(pfloat) ≈ pfloatrot
    @test rotDeg(pint) ≈ pfloatrot
    @test rotRad(pint) ≈ pfloatrot
    @test rotFlt(pint) ≈ pfloatrot
    @test rotPi2(pfloat) == pfloatrot
    @test rotPi2(pint) == pfloatrot
    @test trU(pfloat) ≈ pfloattr
    @test trU(pint) ≈ pfloattr
    @test isnothing(origin(rotFlt))
    @test origin(XReflection() ∘ trU) == Point(1m, -2m)
    @test Transformations.preserves_angles(trU)
    @test mag(trU) == 1
    @test mag(Transformations.LinearMap([2 0; 0 2])) == 2
    @test_throws DomainError mag(Transformations.LinearMap([2 1; 1 1]))
    @test Transformations.preserves_angles(rotFlt)
    @test reflect_across_line(rfloat, 90°) == rfloat - Point(1.0m, 0.0m)
    @test reflect_across_line(rfloat, Point(0, 0)m, Point(1, 0)m) ==
          rfloat - Point(0.0m, 1.0m)
    @test rfloat * 2 == Rectangle(4.0m, 4.0m) / 2

    @test rotDeg == ScaledIsometry(rotDeg)
    @test Transformations.rounding_safe(typeof(1nm), rotPi2)
    @test isapprox_cardinal(3π / 2)
    @test isapprox_angle(7π / 2, -90°)
    @test ScaledIsometry(rotDeg)(pint) ≈ pfloatrot
    @test trU ∘ (ScaledIsometry(XReflection()) ∘ ScaledIsometry(rotDeg)) ≈
          trU ∘ XReflection() ∘ rotDeg
    @test Rotation(3pi / 2)(Rectangle(1, 2)) isa Rectangle

    id = Transformations.LinearMap(Transformations.@SMatrix [1 0; 0 1])
    @test id ≈ inv(ScaledIsometry(nothing, 180°, false, -1.0)) # negative mag is pi rotation

    xr1_yr1 =
        Reflection(Point(1, 1)m, Point(0, 1)m) ∘ Reflection(Point(1, 0)m, Point(1, 1)m)
    @test Rotation(π, around_pt=Point(1m, 1m)) ≈ xr1_yr1
    @test RotationPi(1, around_pt=Point(1m, 1m)) ≈ xr1_yr1

    pfloatref = Polygon(Point(0.0m, 1.0m), Point(-1.0m, 0.0m), Point(0.0m, 0.0m))
    pintref = Polygon(Point(0m, 1m), Point(-1m, 0m), Point(0m, 0m))
    @test Reflection(Point(0.0m, 1.0m))(pfloat) ≈ pfloatref
    @test Reflection(Point(0m, 1m))(pint) ≈ pintref
    @test Reflection(Point(0m, 1m)).linear ==
          Reflection(Point(0m, 2m), Point(0m, 4m)).linear

    @test Reflection(Point(0.0m, 1.0m))(pfloat) ≈ pfloatref
    @test Reflection(90°)(pint) ≈ pintref

    tr = ScaledIsometry(Point(1, 2), 90°, true, 2.0)
    io = IOBuffer()
    show(io, tr)
    @test preserves_angles(tr)
    @test contains(String(take!(io)), "XReflection")
    @test id == tr ∘ inv(tr)
    @test tr ∘ inv(tr) == id
    @test tr ∘ Transformations.IdentityTransformation() ==
          Transformations.IdentityTransformation() ∘ tr
    @test origin(Translation(-Point(1, 2)) ∘ tr) == Point(0, 0)

    proj = Transformations.LinearMap(Transformations.@SMatrix [1 0; 0 0])
    @test tr ∘ proj != proj ∘ tr

    @test !xrefl(rotDeg)
    @test !xrefl(trU)
    @test xrefl(rotFlt ∘ XReflection() ∘ rotDeg ∘ trU)
    @test !xrefl(rotFlt ∘ YReflection() ∘ trU ∘ XReflection() ∘ rotDeg)

    tr = convert(ScaledIsometry{Nothing}, ScaledIsometry())
    @test iszero(@allocated tr2 = convert(ScaledIsometry{Nothing}, tr))
    @test convert(ScaledIsometry{Point{Int}}, tr).origin isa Point{Int}
    @test hash(ScaledIsometry()) == hash(ScaledIsometry(Point(0, 0)))

    # Stored linear map agrees with the normalized fields
    tr = ScaledIsometry(Point(1.0m, 2.0m), 30°, true, -2.0)
    @test tr(Point(1.0m, 0.0m)) ≈ Point(1.0m, 2.0m) + Point(-2cosd(30)m, -2sind(30)m)
    @test tr(Point(0.0m, 1.0m)) ≈ Point(1.0m, 2.0m) + Point(-2sind(30)m, 2cosd(30)m)
    expected =
        Translation(Point(1.0m, 2.0m)) ∘ Rotation(210°) ∘
        Transformations.LinearMap([2 0; 0 2]) ∘ XReflection()
    @test tr.(points(pfloat)) ≈ expected.(points(pfloat))

    # Point vector unfolding
    ux = Point(1, 0)
    uy = Point(0, 1)
    # Ints
    pts = [Point(-1, 0), Point(-1, 1)]
    @test unfold(pts, uy) ≈ [Point(-1, 0), Point(-1, 1), Point(1, 1), Point(1, 0)]
    # Floats
    pts = [Point(-1.0, 0.0), Point(-1.0, 1.0)]
    @test unfold(pts, uy) ≈
          [Point(-1.0, 0.0), Point(-1.0, 1.0), Point(1.0, 1.0), Point(1.0, 0.0)]
    # Mixed Ints/Floats
    pts = [Point(-1, 0), Point(-1, 1)]
    @test unfold(pts, Point(0.0, 1.0)) ≈
          [Point(-1.0, 0.0), Point(-1.0, 1.0), Point(1.0, 1.0), Point(1.0, 0.0)]
    # x-axis reflection
    pts = [Point(-1, -1), Point(1, -1)]
    @test unfold(pts, ux) ≈ [Point(-1, -1), Point(1, -1), Point(1, 1), Point(-1, 1)]
    # With units
    pts = [Point(-1μm, 0μm), Point(-1μm, 1μm)]
    @test unfold(pts, uy) ≈
          [Point(-1μm, 0μm), Point(-1μm, 1μm), Point(1μm, 1μm), Point(1μm, 0μm)]
    @test unfold(pts, uy * μm) ≈
          [Point(-1μm, 0μm), Point(-1μm, 1μm), Point(1μm, 1μm), Point(1μm, 0μm)]
    # With angle instead of vector
    @test unfold(pts, 90°) ≈
          [Point(-1μm, 0μm), Point(-1μm, 1μm), Point(1μm, 1μm), Point(1μm, 0μm)]
    # Axis by two points
    @test unfold(pts, Point(0μm, 0μm), Point(0μm, 1μm)) ≈
          [Point(-1μm, 0μm), Point(-1μm, 1μm), Point(1μm, 1μm), Point(1μm, 0μm)]
    # Less trivial case (off-center axis)
    @test unfold(pts, Point(1μm, 0μm), Point(1μm, 1μm)) ≈
          [Point(-1μm, 0μm), Point(-1μm, 1μm), Point(3μm, 1μm), Point(3μm, 0μm)]
end

@testitem "Polygon rendering" setup = [CommonTestSetup] begin
    @testset "Rectangle rendering" begin
        c3 = Cell{Float64}("c3")
        r = Rectangle(5, 10)
        @test_throws Unitful.DimensionError render!(c3, Rectangle(5m, 10m), GDSMeta())
    end
end

@testitem "Intersections" setup = [CommonTestSetup] begin
    @test promote(Polygons.Line(p(0, 0), p(1, 1)), Polygons.Line(p(1.0, 0.0), p(2, 0))) ===
          (Polygons.Line(p(0.0, 0.0), p(1.0, 1.0)), Polygons.Line(p(1.0, 0.0), p(2.0, 0.0)))
    @test promote(
        Polygons.Line(p(0, 0)μm2μm, p(1, 1)μm2μm),
        Polygons.Line(p(1.0, 0.0)nm2μm, p(2.0, 0.0)nm2μm)
    ) === (
        Polygons.Line(p(0.0, 0.0)μm2μm, p(1.0, 1.0)μm2μm),
        Polygons.Line(p(0.001, 0.0)μm2μm, p(0.002, 0.0)μm2μm)
    )

    ls = Polygons.LineSegment(Point(0, 0), Point(1.0, 1.0))
    l = Polygons.Line(ls)
    r = Polygons.Ray(Point(0, 0), Point(1.0, 1.0))
    @test Polygons.iscolinear(Point(2, 2), ls)
    @test Polygons.intersects(Point(2, 2), r)
    @test !(Polygons.intersects(Point(2, 2), ls))
    @test !(Polygons.intersects(Point(2, 0), ls))
    @test Polygons.intersects(Point(1, 1), ls)

    # A ray through a segment endpoint hits it exactly, so the hit is within the segment's
    # bounds. Normalizing the direction in floating point put this one at y = -43 - 1 ulp.
    r = Polygons.Ray(Point(-20, 10), Point(-20, 9))
    seg = Polygons.LineSegment(Point(-20, -43), Point(-1, -22))
    @test Polygons.intersection(r, seg) == (true, Point(-20, -43))
    # Rays through an endpoint of integer segments, in several directions, at coordinate
    # scales up to that of femtometer-grid coordinates from `clipperize`.
    dirs = Point.([(0, -1), (1, -2), (3, -1)])
    as = [Point(x, y) for x = -3:2:3 for y = -2:3:4]
    bs = [Point(x, y) for x = -11:3:11 for y = -10:4:10]
    misses = []
    for sc in (1, 10^6, 10^12), d in dirs, k in (1, 7), a0 in as, b0 in bs
        u, a, b = sc * d, sc * a0, sc * b0
        (b - a).x * u.y == (b - a).y * u.x && continue # parallel
        p0 = a - k * u
        hit = Polygons.intersection(Polygons.Ray(p0, p0 + u), Polygons.LineSegment(a, b))
        hit == (true, a) || push!(misses, (p0, u, b))
    end
    @test isempty(misses)
end

@testitem "Cell methods" setup = [CommonTestSetup] begin
    # Setup nested cell refs
    c = Cell{Float64}("main")
    c2 = Cell{Float64}("c2")
    c3 = Cell{Float64}("c3")
    c2ref = StructureReference(c2, Point(-10.0, 0.0); mag=1.0, rot=180°)
    c3ref = StructureReference(c3, Point(10.0, 0.0); mag=2.0, rot=90°)

    @test bounds(c3) == Rectangle(0, 0)
    @test !isproper(bounds(c3))
    @test structure(c2ref) === c2
    @test bounds(c2ref) == Rectangle(0, 0) + Point(-10.0, 0.0)

    r = Rectangle(5, 10)
    render!(c3, r, GDSMeta())
    push!(c.refs, c2ref)
    push!(c2.refs, c3ref)
    tr = transformation(c, c3ref)

    # Test cell transformations
    @test tr(Point(1, 1)) ≈ Point(-18.0, -2.0)
    @test c["c2"]["c3"] == c3ref
    c′ = c + Point(10.0, 10.0)
    c2ref′ = c2ref + Point(10.0, 10.0)

    # Test bounds with cell refs
    @test bounds(c3) == r
    @test bounds(c2) == bounds(c3ref)
    @test bounds(c) == bounds(c2ref)
    @test bounds(c′) ≈ (bounds(c) + Point(10.0, 10.0))
    @test bounds(c2ref′) ≈ (bounds(c2ref) + Point(10.0, 10.0))

    # Test `flatten!` when encountering a CellReference
    let c2 = flatten(c; name="flat_ref")
        @test name(c2) == "flat_ref"
        @test bounds(c) == bounds(c2ref)
    end
    let c2 = flatten(c; depth=1)
        @test isempty(elements(c2))
        @test c2.refs[1].rot ≈ 270°
        @test c2.refs[1].origin ≈ Point(-20.0, 0.0)
    end
    @test flatten!(c) === c
    @test bounds(c) == bounds(c2ref)

    # setup reflected CellReference
    c = Cell{Float64}("main")
    c2 = Cell{Float64}("rect")
    render!(c2, Rectangle(5, 5), GDSMeta())
    c2ref = StructureReference(c2, Point(-10.0, 0.0); xrefl=true)
    push!(c.refs, c2ref)
    @test bounds(c) == bounds(c2) + Point(-10.0, -5.0)
    @test flatten!(c) === c
    @test bounds(c) == bounds(c2ref)
    @test bounds(flatten(c2ref)) == bounds(c)

    # More setup
    c = Cell{Float64}("main")
    c2 = Cell{Float64}("rect")
    render!(c2, Rectangle(5, 5), GDSMeta())
    arr = ArrayReference(c2, Point(0, 0); dc=Point(10, 0), dr=Point(0, 10), nc=10, nr=10)
    @test coordsys(arr) === c2
    push!(c.refs, arr)

    # Test bounds with cell arrays
    @test bounds(c) == Rectangle(95, 95)

    # Test `flatten!` when encountering a CellArray
    let c2 = flatten(c; name="flat_arr")
        @test name(c2) == "flat_arr"
    end
    @test flatten!(c) === c
    @test bounds(c) == Rectangle(95, 95)
    @test bounds(flatten(arr)) == Rectangle(95, 95)

    # TODO Test push! and pop!

    # === Issues 17 and 18 ===
    c = Cell("main", nm)
    c2 = Cell("test", nm)
    render!(c2, Rectangle(1μm, 2μm))
    push!(c.refs, sref(c2))
    flatten!(c) # just don't want it to throw an error
    @test all(
        points((elements(c))[1]) .===
        [p(0.0nm, 0.0nm), p(1000.0nm, 0.0nm), p(1000.0nm, 2000.0nm), p(0.0nm, 2000.0nm)]
    )

    c = Cell("main", nm)
    c2 = Cell("test", μm)
    render!(c2, Rectangle(1μm, 2μm))
    push!(c.refs, sref(c2))
    flatten!(c)
    @test all(
        points((elements(c))[1]) .===
        [p(0.0nm, 0.0nm), p(1000.0nm, 0.0nm), p(1000.0nm, 2000.0nm), p(0.0nm, 2000.0nm)]
    )

    c = Cell("main", nm)
    c2 = Cell{Float64}("test")
    render!(c2, Rectangle(1, 1))
    push!(c.refs, sref(c2))
    @test_throws DimensionError flatten!(c)

    c = Cell("main", nm)
    c2 = Cell("test", nm)
    push!(c.refs, sref(c2))
    flatten!(c)
    @test isempty(elements(c))

    @test (Rectangle(0, 0) + Point(20, 0)).ll == Point(20, 0)

    # non-empty reference with improper bounds still has zero extent
    # just like empty reference
    path = Path(0.0nm, 0.0nm)
    straight!(path, 0nm, Paths.SimpleCPW(2000.0nm, 1000.0nm))
    c = Cell("main", nm)
    c2 = Cell("test", nm)
    render!(c2, path, GDSMeta())
    addref!(c, c2, rot=45°)
    addref!(c, Cell("test2", nm), Point(5000nm, 0nm))
    @test !isproper(bounds(c))

    # === End Issues 17 and 18 ===

    @test_throws DimensionError StructureReference(Cell("junk", nm), Point(0, 0))

    # Bounds has same coordinate type as structure, growing if necessary
    c = Cell{Int}("main")
    c2 = Cell{Int}("test")
    render!(c2, Rectangle(1, 1), GDSMeta())
    addref!(c, c2, Point(0.5, 0.5))
    @test bounds(c) == Rectangle(2, 2)
    c = Cell{typeof(1nm)}("main")
    c2 = Cell{typeof(1nm)}("test")
    render!(c2, Rectangle(1nm, 1nm), GDSMeta())
    addref!(c, c2, Point(0.5, 0.5)nm)
    @test bounds(c) == Rectangle(2nm, 2nm)

    # Alternative constructors
    c1 = Cell("test", nm, pm)
    c2 = Cell("test", Polygon{typeof(1.0nm)}[], GDSMeta[])
    c3 = Cell("test", Polygon{typeof(1.0nm)}[], GDSMeta[], [])
    @test Cells.dbscale(c1, c2, c3) == 1.0pm
end

@testitem "Negative-radius Turn stores a positive radius" setup = [CommonTestSetup] begin
    # Turn(α, -r) traces the same arc as Turn(-α, r). Heading (α1, direction) and offsets
    # read α and r directly and assume r ≥ 0, so the stored form must be the positive-radius one.
    t = Paths.Turn(90.0°, -10.0μm; p0=Point(0.0μm, 0.0μm), α0=0.0°)

    @testset "Stored form" begin
        @test t.α == -90.0°
        @test t.r == 10.0μm
        @test t == Paths.Turn(-90.0°, 10.0μm; p0=Point(0.0μm, 0.0μm), α0=0.0°)
    end

    @testset "Endpoint and heading" begin
        @test Paths.p1(t) ≈ Point(10.0μm, -10.0μm) atol = 1nm
        @test Paths.α1(t) ≈ -90.0°
        @test t(Paths.pathlength(t)) ≈ Paths.p1(t) atol = 1nm
    end

    @testset "Offset turn" begin
        off = Paths.Turn(Paths.ConstantOffset(t, 2.0μm))
        @test Paths.p0(off) ≈ Point(0.0μm, 2.0μm) atol = 1nm
        @test Paths.p1(off) ≈ Point(12.0μm, -10.0μm) atol = 1nm
        @test Paths.α1(off) ≈ -90.0°
        @test off.r ≈ 12.0μm
    end

    @testset "Path continues from the turn's heading" begin
        p = Path(Point(0.0μm, 0.0μm); α0=0.0°)
        turn!(p, 90.0°, -10.0μm, Paths.Trace(2.0μm))
        @test α1(p) ≈ -90.0°
        @test p1(p) ≈ Point(10.0μm, -10.0μm) atol = 1nm
        straight!(p, 10.0μm, Paths.Trace(2.0μm))
        @test p1(p) ≈ Point(10.0μm, -20.0μm) atol = 1nm
    end
end

@testitem "Path basics" setup = [CommonTestSetup] begin
    @testset "> Path constructors" begin
        @test typeof(Path()) == Path{typeof(1.0nm2nm)}
        @test typeof(Path(0, 0)) == Path{Float64}
        @test typeof(Path(Point(0, 0))) == Path{Float64}
        @test α0(Path()) == 0.0° == 0.0 == 0.0rad

        # FreeUnits (plain Unitful) normalize to preferred type (#93)
        up = DeviceLayout.UPREFERRED
        @test typeof(Path(0.0μm, 0.0μm)) == Path{typeof(1.0up)}
        @test typeof(Path(0.0mm, 0.0mm)) == Path{typeof(1.0up)}
        # ContextUnits preserve their preferred context
        @test typeof(Path(0.0μm2μm, 0.0μm2μm)) == Path{typeof(1.0up)}
        @test typeof(Path(0.0μm2μm, 0.0nm2μm)) == Path{typeof(1.0up)}
        # Unit constructor preserves explicit unit choice (matches Cell("name", μm))
        @test typeof(Path(μm)) == Path{typeof(1.0μm)}
        @test typeof(Path(μm2nm, Point(0.0nm2nm, 0.0nm2nm))) == Path{typeof(1.0μm2nm)}
        @test typeof(Path(μm2nm, Point(0, 0)μm2μm)) == Path{typeof(1.0μm2nm)}
        @test typeof(Path(μm, Point(0, 0)μm2μm)) == Path{typeof(1.0μm)}

        @test α0(Path(Point(0.0μm, 0.0μm); α0=90°)) == 90.0° == π * rad / 2 == π / 2
        @test α0(Path(Point(0.0μm, 0.0μm); α0=π / 2)) == 90.0° == π * rad / 2 == π / 2

        # Coordinate values preserved after normalization
        @test getx(Path(1.0mm, 2.0mm).p0) ≈ 1.0mm

        @test_throws DimensionError Path(0, 0μm)
        @test_throws DimensionError Path(0nm, 0)
    end

    @testset "> Path segments" begin
        pa = Path{Float64}()
        @test_throws ArgumentError straight!(pa, -10.0, Paths.Trace(10.0)) # Issue 11
        @test_throws Unitful.DimensionError straight!(pa, 10.0μm, Paths.Trace(10.0μm))
        @test pathlength(pa) == 0.0
        straight!(pa, 10, Paths.Trace(10))
        @test pathlength(pa) == 10
        @test pathlength(segment(pa[1])) == 10
        turn!(pa, π / 2, 5.0)
        @test pathlength(pa) == 10 + 5 * π / 2
        @test pathlength(segment(pa[2])) == 5π / 2
        @test ForwardDiff.derivative(segment(pa[1]), 0.0) ≈ Point(1.0, 0.0)
        @test ForwardDiff.derivative(segment(pa[1]), 10.0) ≈ Point(1.0, 0.0)
        @test DeviceLayout.Paths.curvature(segment(pa[1]), 0.0) ≈ Point(0.0, 0.0)
        @test DeviceLayout.Paths.curvature(segment(pa[1]), 10.0) ≈ Point(0.0, 0.0)
        @test ForwardDiff.derivative(segment(pa[2]), 0.0) ≈ Point(1.0, 0.0)
        @test ForwardDiff.derivative(segment(pa[2]), 5π / 2) ≈ Point(0.0, 1.0)
        @test DeviceLayout.Paths.curvature(segment(pa[2]), 0.0) ≈ Point(0.0, 0.2)
        @test DeviceLayout.Paths.curvature(segment(pa[2]), 5π / 2) ≈ Point(-0.2, 0.0)
        grid = Paths.discretization(segment(pa[2]))
        @test first(grid) == 0.0
        @test last(grid) == pathlength(segment(pa[2]))
        @test !(first(grid) isa Point)

        pa = Path(μm)
        @test_throws Unitful.DimensionError straight!(pa, 10.0, Paths.Trace(10))
        @test pathlength(pa) == 0.0μm
        straight!(pa, 10μm, Paths.Trace(10.0μm))
        @test pathlength(pa) == 10μm
        @test pathlength(segment(pa[1])) == 10μm
        turn!(pa, π / 2, 5.0μm)
        @test pathlength(pa) == (10 + 5 * π / 2)μm
        @test pathlength(segment(pa[2])) == (5π / 2)μm
        @test ForwardDiff.derivative(segment(pa[1]), 0.0μm) ≈ Point(1.0, 0.0)
        @test ForwardDiff.derivative(segment(pa[1]), 10.0μm) ≈ Point(1.0, 0.0)
        @test DeviceLayout.Paths.curvature(segment(pa[1]), 0.0μm) ≈
              Point(0.0 / μm, 0.0 / μm)
        @test DeviceLayout.Paths.curvature(segment(pa[1]), 10.0μm) ≈
              Point(0.0 / μm, 0.0 / μm)
        @test ForwardDiff.derivative(segment(pa[2]), 0.0μm) ≈ Point(1.0, 0.0)
        @test ForwardDiff.derivative(segment(pa[2]), (5π / 2)μm) ≈ Point(0.0, 1.0)
        @test DeviceLayout.Paths.curvature(segment(pa[2]), 0.0μm) ≈
              Point(0.0 / μm, 0.2 / μm)
        @test DeviceLayout.Paths.curvature(segment(pa[2]), (5π / 2)μm) ≈
              Point(-0.2 / μm, 0.0 / μm)
        @test α0(path_in(p0_hook(pa))) == α0(pa)
        @test mod2pi(α0(path_out(p1_hook(pa)))) == α1(pa)
        pa_nm = convert(Path{typeof(1.0nm)}, pa)
        # setindex!, pop!, push!, insert!...
        n = popfirst!(pa)
        @test p0(n.seg) == p0(pa_nm)
        insert!(pa, 1, n.seg, n.sty)
        n = pop!(pa)
        @test p1(n.seg) ≈ p1(pa_nm)
        push!(pa, n, n)
        @test pathlength(pa) ≈ (10 + 5 * π)μm
        push!(pa, n.seg, n.sty)
        insert!(pa, 3, n, n)
        pushfirst!(pa, n)
        empty!(pa)
        @test size(pa) == (0,)

        # test setsegment!, setstyle! works correctly
        pa = Path(μm, α0=90°)
        straight!(pa, 100μm, Paths.Trace(2μm))
        straight!(pa, 100μm, Paths.Trace(3μm))
        insert!(pa, 2, copy(segment(pa[1])))
        @test pa[2].sty == Paths.Trace(2μm)
        pa[1] = copy(segment(pa[1]))
        pa[1] = Paths.Trace(3μm)
        @test α0(pa) == 90°
        insert!(pa, 1, copy(segment(pa[1])))
        @test style0(pa) == Paths.Trace(3μm)
        # misc
        @test DeviceLayout.parameters(pa).name == pa.name
        @test contains(summary(pa), "$(pa.α0)")
        @test coordinatetype(Path{typeof(1nm)}()) == typeof(1nm)

        # string turn commands
        pa = Path(μm)
        turn!(pa, "lrrl", 25μm, Paths.Trace(10μm))
        @test Paths.p1(pa) == Point(100μm, 0μm)
        @test Paths.α1(pa) == 0

        # Straight/Turn == and hash
        pa = Path()
        straight!(pa, 10μm, Paths.Trace(10μm))
        straight!(pa, 10μm)
        turn!(pa, 90°, 10μm)
        turn!(pa, 90°, 10μm)
        @test pa[1].seg != pa[2].seg
        @test hash(pa[1].seg) != hash(pa[2].seg)
        @test pa[3].seg != pa[4].seg
        @test hash(pa[3].seg) != hash(pa[4].seg)
        straight_um = convert(Paths.Straight{typeof(1.0μm)}, pa[1].seg)
        turn_um = convert(Paths.Turn{typeof(1.0μm)}, pa[3].seg)
        @test pa[1].seg == straight_um
        @test hash(pa[1].seg) == hash(straight_um)
        @test pa[3].seg == turn_um
        @test hash(pa[3].seg) == hash(turn_um)
        @test pa[1].seg != Paths.Straight(10.0)
        @test hash(pa[1].seg) != hash(Paths.Straight(10.0))

        # Zero-length turn
        pa = Path(α0=90°)
        turn!(pa, 0°, 10μm, Paths.Trace(10μm))
        @test Paths.direction(pa[1].seg, 0μm) == 90°
    end

    @testset "> Path transformations" begin
        # Issue #66
        pa = Path(10μm, 0μm)
        turn!(pa, pi / 2, 10μm, Paths.Trace(10μm))
        bspline!(pa, [Point(100μm, 0μm), Point(20μm, -100μm)], -3pi / 4)

        c0 = CoordinateSystem("path", nm)
        render!(c0, pa, GDSMeta())
        c1 = CoordinateSystem("parent", nm)
        ref = sref(c0, Point(0μm, 20μm), rot=pi / 4, xrefl=true)
        push!(c1.refs, ref)
        f = transformation(c1, ref)
        c2 = flatten(c1)

        pa2 = Path(convert(Vector{eltype(pa)}, elements(c2)))
        @test pathlength(pa2) ≈ pathlength(pa)
        @test p1(pa2) ≈ f(p1(pa))
        @test pa2[2].seg.r(0.5) ≈ f(pa[2].seg.r(0.5))
        @test α1(pa2) ≈ rotated_direction(α1(pa), f)

        pa3 = Translation(Point(100nm, 100nm))(pa2)
        @test α0(pa3) == α0(pa2)
        @test α1(pa3) == α1(pa2)
        @test p0(pa3) ≈ p0(pa2) + Point(100, 100)nm
        @test p1(pa3) ≈ p1(pa2) + Point(100, 100)nm

        @test length(elements(flatten(pa, depth=0))) == length(pa)
    end

    @testset "> Path splitting" begin
        # Splitting turns (MR !198)
        pa = Path(0μm, 0μm)
        turn!(pa, π / 2, 10μm, Paths.Trace(10μm))
        turn!(pa, -π / 2, 10μm)
        splice!(pa, 1, split(pa[1], π / 4 * 10μm))
        splice!(pa, 3, split(pa[3], π / 4 * 10μm))

        @test (α1(pa[2].seg) ≈ π / 2) && (α1(pa[1].seg) ≈ α0(pa[2].seg))
        @test (α1(pa[4].seg) ≈ 0) && (α1(pa[3].seg) ≈ α0(pa[4].seg))

        # Splitting bsplines near endpoints (MR !198)
        pa = Path(0μm, 0μm)
        bspline!(pa, [Point(100μm, 0μm)], -π / 2, Paths.Trace(10μm))
        splice!(pa, 1, split(pa[1], 1nm))
        splice!(pa, 2, split(pa[2], pathlength(pa[2]) - 1nm))

        @test isapprox(pathlength(pa[1]), 1nm; atol=1e-3nm)
        @test isapprox(pathlength(pa[3]), 1nm; atol=1e-3nm)
    end

    @testset "> Path-based launchers" begin
        # w/o units
        pa = Path{Float64}()
        sty = launch!(pa, trace1=4.2, gap1=3.8)
        @test isa(sty, Paths.CPW)
        @test length(pa) == 3
        @test Paths.gap(sty) === 3.8
        @test Paths.trace(sty) === 4.2

        # w/ units
        pa = Path(μm)
        sty = launch!(pa)
        @test Paths.gap(sty) === 6.0μm
        @test Paths.trace(sty) === 10.0μm
        straight!(pa, 10μm, sty)
        launch!(pa) # terminate path with launcher

        pa = Path(nm)
        sty = launch!(pa; rounding=0nm)
        @test Paths.gap(sty) === 6000.0nm
        @test Paths.trace(sty) === 10000.0nm
        @test pa[1].sty isa Paths.CPWOpenTermination
        @test bounds(pa).ll ≈ -Point(pa[1].sty.gap, Paths.extent(pa[1].sty))

        pa = Path(μm)
        sty = launch!(pa, trace1=4.2μm, gap1=3801nm)
        @test Paths.gap(sty) === 3.801μm
        @test Paths.trace(sty) === 4.2μm

        # test dimensionerrors
        pa = Path(μm)
        @test_throws DimensionError launch!(pa, trace1=3.0)
    end

    @testset "> Decorated Paths" begin
        # Bumps
        rr = centered(Rectangle(10μm, 10μm))
        cs_rr = CoordinateSystem(uniquename("test"), nm)
        place!(cs_rr, rr, SemanticMeta(:bump))

        # Trace
        pth = Path(Point(100μm, 100μm); α0=π / 2)
        straight!(pth, 800μm, Paths.Trace(20.0μm))
        attach!(pth, sref(cs_rr), (0μm):(50μm):(800μm))
        @test Paths.trace(pth.nodes[1].sty) === 20.0μm
        @test Paths.width(pth.nodes[1].sty) === 20.0μm
        @test Paths.extent(pth.nodes[1].sty) === 10.0μm

        # CPW
        pth = Path(Point(100μm, 100μm); α0=π / 2)
        straight!(pth, 800μm, Paths.SimpleCPW(10.0μm, 6.0μm))
        attach!(pth, sref(cs_rr), (0μm):(50μm):(800μm))
        @test Paths.trace(pth.nodes[1].sty) === 10.0μm
        @test Paths.gap(pth.nodes[1].sty) === 6.0μm
        @test Paths.extent(pth.nodes[1].sty) === 11.0μm
    end

    @testset "> CompoundSegment" begin
        pa = Path{Float64}()
        straight!(pa, 200.0, Paths.Trace(10))
        turn!(pa, π / 4, 50.0)
        straight!(pa, 200.0)
        simplify!(pa)
        f = segment(pa[1])
        @test f(0.0) == p(0.0, 0.0)
        @test f(1.0) == p(1.0, 0.0)
        @test f(-1.0) == p(-1.0, 0.0)
        @test f(200 + 50 * π / 4 + 199) ≈
              p(200 + 50 / sqrt(2) + 199 / sqrt(2), 50 - 50 / sqrt(2) + 199 / sqrt(2))
        @test f(200 + 50 * π / 4 + 200) ≈
              p(200 + 50 / sqrt(2) + 200 / sqrt(2), 50 - 50 / sqrt(2) + 200 / sqrt(2))
        @test f(200 + 50 * π / 4 + 201) ≈
              p(200 + 50 / sqrt(2) + 201 / sqrt(2), 50 - 50 / sqrt(2) + 201 / sqrt(2))
        g = x -> ForwardDiff.derivative(f, x)
        @test g(-1.0) ≈ g(0.0) ≈ g(1.0)
        @test g(200 + 50 * π / 4 + 199) ≈
              g(200 + 50 * π / 4 + 200) ≈
              g(200 + 50 * π / 4 + 201)
    end

    @testset "> Meanders" begin
        pa = Paths.radiator(p(1000, 0), 3000, 2, 100, Paths.Trace(10))
        @test pathlength(pa) ≈ 3000.0
        meander!(pa, p(2000, 0), 5000, 1, 100)
        @test pathlength(pa) ≈ 5000.0
        @test_throws ArgumentError meander!(pa, p(3000, 0), 7000, 2, 100)
        Paths.bellow!(pa, p(4000, 0), 9000, 100)
        @test pathlength(pa) == 9000
    end
end

@testitem "Backends" setup = [CommonTestSetup] begin
    @testset "GDS format" begin
        @test GDSWriterOptions().rename_duplicates

        s1 = Cell("sub1", nm)
        render!(s1, Rectangle(10μm, 10μm), GDSMeta(1, 0))
        s2 = Cell("sub2", nm)
        render!(s2, Rectangle(10μm, 10μm), GDSMeta(2, 0))
        main = Cell("main", nm)
        render!(main, Rectangle(10μm, 10μm), GDSMeta(0, 0))
        push!(main.refs, CellReference(s1, p(0.0μm, 20.0μm)))
        push!(
            main.refs,
            CellArray(
                s2,
                p(20.0μm, 0.0μm);
                nr=2,
                nc=1,
                dc=p(0.0μm, 0.0μm),
                dr=p(0.0μm, 20.0μm)
            )
        )
        path = joinpath(tdir, "test.gds")
        @test save(path, main) == 454 # bytes written
        cells = load(path)
        @test haskey(cells, "main")
        @test isa(cells["main"], Cell{typeof(1.0 * DeviceLayout.nm)})
        @test length(cells["main"].refs) == 2
        @test length(elements(cells["main"])) == 1
        rm(path, force=true)

        # Duplicate cell names are auto-renamed by default
        dup = Cell("top", nm)
        push!(dup.refs, sref(main))
        push!(dup.refs, sref(Cell("main", nm)))
        @test_logs (:info, r"Renamed duplicate cell") save(joinpath(tdir, "dup.gds"), dup)

        # With rename_duplicates=false, warns for duplicate cell names
        no_rename_opts = GDSWriterOptions(rename_duplicates=false)
        @test_logs (:warn, r"Duplicate cell name") save(
            joinpath(tdir, "dup.gds"),
            dup;
            options=no_rename_opts
        )
        # Even if the duplicate is buried in a path attachment
        dup_cs = CoordinateSystem("top", nm)
        push!(dup_cs.refs, sref(CoordinateSystem("dup", nm)))
        p_dup = Path(0nm, 0nm)
        straight!(p_dup, 100μm, Paths.NoRender())
        att_cs = CoordinateSystem("att", nm)
        push!(att_cs.refs, sref(CoordinateSystem("dup", nm)))
        attach!(p_dup, sref(att_cs), 50μm)
        render!(dup_cs, p_dup, GDSMeta(0))
        dup = Cell(dup_cs, nm)
        @test_logs (:warn, r"Duplicate cell name") save(
            joinpath(tdir, "dup.gds"),
            dup;
            options=no_rename_opts
        )
        # Case insensitive
        dup = Cell("top", nm)
        push!(dup.refs, sref(main))
        push!(dup.refs, sref(Cell("Main", nm)))
        @test_logs (:warn, r"Duplicate cell name") save(
            joinpath(tdir, "dup.gds"),
            dup;
            options=no_rename_opts
        )

        # rename_duplicates=true: auto-rename exact duplicates
        rename_opts = GDSWriterOptions(rename_duplicates=true)
        s_orig = Cell("sub", nm)
        render!(s_orig, Rectangle(10μm, 10μm), GDSMeta(1, 0))
        s_dup = Cell("sub", nm)
        render!(s_dup, Rectangle(5μm, 5μm), GDSMeta(2, 0))
        top = Cell("top", nm)
        push!(top.refs, CellReference(s_orig, p(0.0μm, 0.0μm)))
        push!(top.refs, CellReference(s_dup, p(10.0μm, 0.0μm)))
        dup_path = joinpath(tdir, "rename_dup.gds")
        @test_logs (:info, r"Renamed duplicate cell") save(
            dup_path,
            top;
            options=rename_opts
        )
        cells = load(dup_path)
        cell_names = sort(collect(keys(cells)))
        @test "top" in cell_names
        # The original "sub" plus the renamed one (sub$2)
        @test count(n -> startswith(n, "sub"), cell_names) == 2
        @test any(n -> contains(n, "\$\$"), cell_names)
        # Original Cell objects are not mutated
        @test s_orig.name == "sub"
        @test s_dup.name == "sub"
        # All loaded cells should have refs that point to cells present in the file
        for (_, cell) in cells
            for r in cell.refs
                @test r.structure.name in keys(cells)
            end
        end

        # rename_duplicates=true: case-insensitive rename
        s_lower = Cell("block", nm)
        render!(s_lower, Rectangle(10μm, 10μm), GDSMeta(1, 0))
        s_upper = Cell("Block", nm)
        render!(s_upper, Rectangle(5μm, 5μm), GDSMeta(2, 0))
        top_ci = Cell("top_ci", nm)
        push!(top_ci.refs, CellReference(s_lower, p(0.0μm, 0.0μm)))
        push!(top_ci.refs, CellReference(s_upper, p(10.0μm, 0.0μm)))
        ci_path = joinpath(tdir, "rename_ci.gds")
        @test_logs (:info, r"Renamed duplicate cell") save(
            ci_path,
            top_ci;
            options=rename_opts
        )
        cells_ci = load(ci_path)
        ci_names = collect(keys(cells_ci))
        @test length(unique(lowercase.(ci_names))) == length(ci_names)

        # rename_duplicates=true: cascading collisions (foo, foo, foo$$2)
        c_foo1 = Cell("foo", nm)
        render!(c_foo1, Rectangle(10μm, 10μm), GDSMeta(1, 0))
        c_foo2 = Cell("foo", nm)
        render!(c_foo2, Rectangle(5μm, 5μm), GDSMeta(2, 0))
        c_foo_1 = Cell("foo\$\$2", nm)
        render!(c_foo_1, Rectangle(3μm, 3μm), GDSMeta(3, 0))
        top_casc = Cell("top_casc", nm)
        push!(top_casc.refs, CellReference(c_foo1, p(0.0μm, 0.0μm)))
        push!(top_casc.refs, CellReference(c_foo2, p(10.0μm, 0.0μm)))
        push!(top_casc.refs, CellReference(c_foo_1, p(20.0μm, 0.0μm)))
        casc_path = joinpath(tdir, "rename_casc.gds")
        @test_logs (:info, r"Renamed duplicate cell") (:info, r"Renamed duplicate cell") save(
            casc_path,
            top_casc;
            options=rename_opts
        )
        cells_casc = load(casc_path)
        casc_names = collect(keys(cells_casc))
        # All cell names must be unique (case-insensitively)
        @test length(unique(lowercase.(casc_names))) == length(casc_names)
        # All foo-family cells present
        @test count(n -> startswith(n, "foo"), casc_names) == 3

        # rename_duplicates=true with CellArray
        arr_inner = Cell("arr_cell", nm)
        render!(arr_inner, Rectangle(10μm, 10μm), GDSMeta(1, 0))
        arr_dup = Cell("arr_cell", nm)
        render!(arr_dup, Rectangle(5μm, 5μm), GDSMeta(2, 0))
        top_arr = Cell("top_arr", nm)
        push!(top_arr.refs, CellReference(arr_inner, p(0.0μm, 0.0μm)))
        push!(
            top_arr.refs,
            CellArray(
                arr_dup,
                p(20.0μm, 0.0μm);
                nr=2,
                nc=1,
                dc=p(0.0μm, 0.0μm),
                dr=p(0.0μm, 20.0μm)
            )
        )
        arr_path = joinpath(tdir, "rename_arr.gds")
        @test_logs (:info, r"Renamed duplicate cell") save(
            arr_path,
            top_arr;
            options=rename_opts
        )
        cells_arr = load(arr_path)
        arr_names = collect(keys(cells_arr))
        @test count(n -> startswith(n, "arr_cell"), arr_names) == 2

        # Warns against invalid characters according to GDS spec
        bad_names = ["bad.name", "badname!", "bad-name", repeat("b", 33)]
        for n in bad_names
            main = Cell(n, nm)
            render!(main, Rectangle(10μm, 10μm), GDSMeta(0, 0))
            path = joinpath(tdir, "bad_name.gds")
            @test_logs (:warn, r"cell names must only have characters") save(path, main)
            @test_nowarn save(path, main; spec_warnings=false) # w/ GDS spec warnings disabled
        end

        # Warns against layers outside configured range
        # By default max_layer=32767, so layer 64 is valid
        # Layer -1 is always invalid (negative)
        main = Cell("main", nm)
        render!(main, Rectangle(10μm, 10μm), GDSMeta(-1, 0))
        path = joinpath(tdir, "bad_layer.gds")
        quiet_test_output(;
            allowed_log=log ->
                log.level == Logging.Warn && occursin("Layer -1", log.message)
        ) do
            @test_throws CapturedException save(path, main)
        end

        # Layer 64 with strict GDSII spec limits should warn
        main = Cell("main", nm)
        render!(main, Rectangle(10μm, 10μm), GDSMeta(64, 0))
        strict_opts = GDSWriterOptions(max_layer=63, max_datatype=63)
        @test_logs (:warn, r"Layer 64 exceeds configured maximum \(63\)") save(
            path,
            main;
            options=strict_opts
        )
        @test_nowarn save(path, main) # default max_layer=32767, so layer 64 is OK

        # Layer 65535 is allowed but gets warning by default
        main = Cell("main", nm)
        render!(main, Rectangle(10μm, 10μm), GDSMeta(65535, 0))
        @test_logs (:warn, r"exceeds configured maximum") save(path, main)
        @test_nowarn save(path, main; spec_warnings=false)

        # Test datatype checking too
        main = Cell("main", nm)
        render!(main, Rectangle(10μm, 10μm), GDSMeta(0, 100))
        strict_opts = GDSWriterOptions(max_layer=63, max_datatype=63)
        @test_logs (:warn, r"Datatype 100 exceeds configured maximum \(63\)") save(
            path,
            main;
            options=strict_opts
        )
        @test_nowarn save(path, main) # default max_datatype=32767

        # Corrupt file tests: records
        @test_logs (:warn, r"unknown record type 0xffff") load(
            joinpath(dirname(@__FILE__), "unknown_record.gds")
        )
        @test_logs (:warn, r"unimplemented record type 0x2202") load(
            joinpath(dirname(@__FILE__), "unimplemented_record.gds")
        )
        quiet_test_output() do
            @test_throws CapturedException load(
                joinpath(dirname(@__FILE__), "badbytes_record.gds")
            )
        end
        @test_logs (:warn, r"did not start with a BGNLIB") load(
            joinpath(dirname(@__FILE__), "no_bgnlib.gds")
        )
        @test_logs (:warn, r"end with an ENDLIB") load(
            joinpath(dirname(@__FILE__), "no_endlib.gds")
        )

        # Corrupt file tests: cells
        quiet_test_output() do
            @test_throws CapturedException load(
                joinpath(dirname(@__FILE__), "badbytes_cell.gds")
            )
            @test_throws CapturedException load(
                joinpath(dirname(@__FILE__), "unknown_cell.gds")
            ) # unknown token in cell (0xffff)
            @test_throws CapturedException load(
                joinpath(dirname(@__FILE__), "unimplemented_cell.gds")
            ) # unimplemented token in cell (0x0c00, TEXT)
        end

        # Corrupt file tests: boundaries
        quiet_test_output() do
            @test_throws CapturedException load(
                joinpath(dirname(@__FILE__), "badbytes_boundary.gds")
            )
            @test_throws CapturedException load(
                joinpath(dirname(@__FILE__), "unknown_boundary.gds")
            ) # unknown token in boundary (0xffff)
        end

        # Round-trip tests
        let c = Cell("main", nm), c2 = Cell("sub", nm)
            render!(c2, Rectangle(1μm, 1μm), GDSMeta(0))
            c2ref = CellReference(c2, xrefl=true, rot=90°)
            push!(c.refs, c2ref)
            path = joinpath(tdir, "test.gds")
            save(path, c)
            gds = load(path)
            @test gds["main"].refs[1].xrefl == true
            @test gds["main"].refs[1].rot == 90°
            rm(path, force=true)
        end
        let c = Cell{Float64}("main"), c2 = Cell{Float64}("sub")
            render!(c2, Rectangle(1, 1), GDSMeta(0))
            c2ref = CellReference(c2, xrefl=true, rot=90°)
            push!(c.refs, c2ref)
            path = joinpath(tdir, "test.gds")
            save(path, c)
            gds = load(path)
            @test gds["main"].refs[1].xrefl == true
            @test gds["main"].refs[1].rot == 90°
            rm(path, force=true)
        end

        # Round-trip test: out-of-range rotation is normalized to [0, 360)
        let c = Cell("main", nm), c2 = Cell("sub", nm)
            render!(c2, Rectangle(1μm, 1μm), GDSMeta(0))
            c2ref = CellReference(c2, rot=540°)
            push!(c.refs, c2ref)
            path = joinpath(tdir, "test_normalize.gds")
            save(path, c)
            gds = load(path)
            @test gds["main"].refs[1].rot == 180°
            rm(path, force=true)
        end

        # Round-trip test: ArrayReference with nonzero origin (#222)
        let c = Cell("main"), c2 = Cell("sub")
            render!(c2, Rectangle(1μm, 2μm), GDSMeta(0))
            c2ref = aref(
                c2,
                Point(5, -5)μm;
                xrefl=true,
                rot=90°,
                nr=3,
                nc=2,
                dr=Point(0, 10)μm,
                dc=Point(10, 0)μm,
                mag=2.0
            )
            push!(c.refs, c2ref)
            path = joinpath(tdir, "test_aref_roundtrip.gds")
            save(path, c)
            c_rt = load(path)["main"]
            c2ref_rt = c_rt.refs[1]
            @test c2ref_rt.origin == c2ref.origin
            @test c2ref_rt.deltacol == c2ref.deltacol
            @test c2ref_rt.deltarow == c2ref.deltarow
            @test c2ref_rt.col == c2ref.col
            @test c2ref_rt.row == c2ref.row
            @test c2ref_rt.xrefl == c2ref.xrefl
            @test c2ref_rt.mag == c2ref.mag
            @test c2ref_rt.rot == c2ref.rot
            rm(path, force=true)
        end

        # test we can recognize PROPATTR and PROPVALUE tags (though ignored)
        @test_logs (:info, r"PROPATTR: 0") match_mode = :any load(
            joinpath(@__DIR__, "propattr.gds");
            verbose=true
        )
        @test_logs (:info, r"PROPVALUE: abc") match_mode = :any load(
            joinpath(@__DIR__, "propattr.gds");
            verbose=true
        )

        # Normalized GDS tests
        cf = Cell{Float64}("main")
        render!(cf, Rectangle(10, 10), GDSMeta())
        render!(cf, Rectangle(20, 20), GDSMeta(1))
        addref!(cf, Cell{Float64}("sub1"), Point(10, 10))
        addref!(cf, Cell{Float64}("sub2"), Point(20, 20))
        text!(cf, "test2", Point(20, 20), GDSMeta(1))
        text!(cf, "test", Point(30, 30), GDSMeta())
        c = Cell("main", nm)
        render!(c, Rectangle(10μm, 10μm), GDSMeta())
        render!(c, Rectangle(20μm, 20μm), GDSMeta(1))
        addref!(c, Cell("sub2", nm), Point(20, 20)μm)
        addref!(c, Cell("sub1", nm), Point(10, 10)μm)
        text!(c, "test", Point(30, 30)μm, GDSMeta())
        text!(c, "test2", Point(20, 20)μm, GDSMeta(1))
        path1 = joinpath(tdir, "test1.gds")
        path2 = joinpath(tdir, "test2.gds")
        save(path1, cf, options=GDSWriterOptions(normalize=true))
        save(path2, c, options=GDSWriterOptions(normalize=true))
        @test success(`cmp --quiet $path1 $path2`)
        @test Cells.geometry_fingerprint(cf) == Cells.geometry_fingerprint(c)
        # regression test -- if this changes, we have to decide whether it's breaking
        @test Cells.geometry_fingerprint(c) ==
              "5d9a98b1fa77f31f1e658e4be0dd09f90be2d734c32224b82884b857cf08a682"
        # negative test
        render!(cf, Rectangle(10, 10), GDSMeta())
        @test Cells.geometry_fingerprint(cf) != Cells.geometry_fingerprint(c)
    end

    @testset "Graphics formats" begin
        s1 = Cell("sub1", nm)
        render!(s1, Rectangle(10μm, 10μm), GDSMeta(1, 0))
        path = joinpath(tdir, "test.svg")
        save(path, s1, width=10cm)
        rm(path, force=true)
        path = joinpath(tdir, "test.eps")
        save(path, s1, height=10cm)
        rm(path, force=true)
        path = joinpath(tdir, "test.pdf")
        save(path, s1, height=72 * 8)
        rm(path, force=true)
        path = joinpath(tdir, "test.png")
        save(path, s1, width=72 * 4)
        rm(path, force=true)

        wide = Cell("wide", nm)
        render!(wide, Rectangle(20μm, 10μm), GDSMeta(1, 0))
        path = joinpath(tdir, "wide.png")
        save(path, wide; width=800)
        @test png_dimensions(path) == (800, 400)
        save(path, wide; height=100)
        @test png_dimensions(path) == (200, 100)
        save(path, wide; dpi=144)
        @test png_dimensions(path) == (576, 288)
        save(path, wide; width=100, bbox=Rectangle(10μm, 10μm))
        @test png_dimensions(path) == (100, 100)
        path = joinpath(tdir, "cross_unit_bbox.svg")
        save(
            path,
            wide;
            width=100,
            bbox=Rectangle(10μm, 10μm),
            layercolors=Dict(1 => (1.0, 0.0, 0.0, 1.0))
        )
        @test occursin("rgb(100%, 0%, 0%)", read(path, String))
        rm(path, force=true)

        tall = Cell("tall", nm)
        render!(tall, Rectangle(10μm, 20μm), GDSMeta(1, 0))
        path = joinpath(tdir, "tall.png")
        save(path, tall; dpi=144)
        @test png_dimensions(path) == (288, 576)

        layered = Cell("layered", nm)
        render!(layered, Rectangle(10μm, 10μm), GDSMeta(1, 0))
        render!(layered, Rectangle(Point(20μm, 0μm), Point(30μm, 10μm)), GDSMeta(2, 0))
        path = joinpath(tdir, "filtered.svg")
        save(
            path,
            layered;
            width=100,
            metadata_filter=layer_inclusion(GDSMeta(2, 0), []),
            layercolors=Dict(
                GDSMeta(1, 0) => (1.0, 0.0, 0.0, 1.0),
                GDSMeta(2, 0) => (0.0, 1.0, 0.0, 1.0)
            )
        )
        filtered_svg = read(path, String)
        @test occursin("rgb(0%, 100%, 0%)", filtered_svg)
        @test !occursin("rgb(100%, 0%, 0%)", filtered_svg)

        save(
            path,
            layered;
            width=100,
            bbox=Rectangle(Point(-10μm, -10μm), Point(40μm, 20μm)),
            background=:white
        )
        @test occursin("fill=\"rgb(100%, 100%, 100%)\"", read(path, String))
        save(
            path,
            layered;
            width=100,
            bbox=Rectangle(Point(-10μm, -10μm), Point(40μm, 20μm)),
            background=(0.5, 0.5, 0.5, 1.0)
        )
        @test occursin("fill=\"rgb(50%, 50%, 50%)\"", read(path, String))

        referenced = Cell("referenced", nm)
        addref!(referenced, s1, Point(0μm, 0μm))
        save(path, referenced; width=100, bboxes=true)
        @test occursin("stroke=\"rgb(100%, 100%, 0%)\"", read(path, String))
        rm(path, force=true)

        @test DeviceLayout.Graphics.fillcolor(Dict{Symbol, Any}(), GDSMeta(300, 0)) !=
              (0.0, 0.0, 0.0, 0.5)
        @test DeviceLayout.Graphics.fillcolor(Dict{Symbol, Any}(), GDSMeta(1, 0)) !=
              DeviceLayout.Graphics.fillcolor(Dict{Symbol, Any}(), GDSMeta(1, 1))
        @test DeviceLayout.Graphics.fillcolor(
            Dict{Symbol, Any}(:layercolors => Dict(GDSMeta(300, 2) => (1, 0, 0, 1))),
            GDSMeta(300, 2)
        ) == (1, 0, 0, 1)

        # Test current intended functionality, but note graphical output changes are not breaking
        @testset "> datatype color variants (#306)" begin
            G = DeviceLayout.Graphics
            lch(c) = convert(G.LCHab, G.RGB(c[1], c[2], c[3]))
            hue_dist(a, b) = abs(mod(a - b + 180, 360) - 180)
            # Fill as seen over the theme background at the fill's own opacity
            composite(c, bg) = G.RGB((c[4] .* c[1:3] .+ (1 - c[4]) * bg)...)
            opts = Dict{Symbol, Any}()

            function check_variants(bg, prefer_darker)
                n = G.DATATYPE_CYCLE
                bgc = G.RGB(bg, bg, bg)
                for l = 0:255
                    colors = [G.fillcolor(opts, GDSMeta(l, d)) for d = 0:(n - 1)]
                    base = lch(colors[1])
                    # One cycle of datatypes is pairwise distinguishable over the background,
                    # and no variant fades into it
                    over = [composite(c, bg) for c in colors]
                    for i = 1:n, j = (i + 1):n
                        @test G.colordiff(over[i], over[j]) > 3.5
                    end
                    for (c, o) in zip(colors, over)
                        @test G.colordiff(o, bgc) > 6
                        @test hue_dist(lch(c).h, base.h) < 1
                        @test c[4] == colors[1][4] # alpha preserved
                    end
                    # Colors repeat with the cycle length
                    @test G.fillcolor(opts, GDSMeta(l, 2n + 3)) == colors[4]
                    # The first variant moves in the theme's preferred direction unless the
                    # base is already near that edge of the lightness range
                    lmin, lmax = G.DATATYPE_LIGHTNESS_RANGE
                    room = prefer_darker ? base.l - lmin : (100 - lmin) - base.l
                    if room > (lmax - lmin) / n
                        @test (lch(colors[2]).l < base.l) == prefer_darker
                    end
                end
            end

            # Force a known theme/`layercolors` state
            @test_logs (:info, r"Color scheme set") G.set_theme!("light")
            try
                # Datatype 0 uses base color
                @test G.fillcolor(opts, GDSMeta(7, 0)) == G.lcolor(7)
                check_variants(1.0, true)

                # DemoQPU17's metal_negative = GDSMeta(1, 2): a purple variant of layer 1's
                # color, rather than the pre-#306 collision with layer 63
                # (mod(1 + 31*2, 256) == 63), an unrelated green.
                variant_h = lch(G.fillcolor(opts, GDSMeta(1, 2))).h
                @test hue_dist(variant_h, lch(G.lcolor(1)).h) < 1
                @test hue_dist(variant_h, lch(G.lcolor(63)).h) > 30

                @test_logs (:info, r"Color scheme set") G.set_theme!("dark")
                check_variants(0.0, false)
            finally
                @test_logs (:info, r"Color scheme set") G.set_theme!("light")
                Preferences.delete_preferences!(
                    DeviceLayout,
                    G.COLOR_THEME_PREF,
                    force=true
                )
            end
        end

        @test eltype(
            DeviceLayout.Graphics.canvas_size(Dict(:width => 4.6, :height => 4.6), 1, 1)
        ) <: Integer
        @test_throws ArgumentError DeviceLayout.Graphics.canvas_size(
            Dict{Symbol, Any}(:dpi => 0),
            1,
            1
        )
        @test_throws ArgumentError DeviceLayout.Graphics.background_color(:blue)
        @test_throws ArgumentError show(
            IOBuffer(),
            MIME"image/svg+xml"(),
            layered;
            bbox=Rectangle(0μm, 10μm)
        )
        @test_throws ArgumentError show(
            IOBuffer(),
            MIME"image/svg+xml"(),
            layered;
            bbox=(0μm, 10μm)
        )

        # Non-Cell straight to graphics
        cs1 = CoordinateSystem("test", nm)
        r1 = Rectangle(10μm, 10μm)
        polys = union2d(r1, r1 + Point(20μm, 20μm))
        render!(cs1, polys, SemanticMeta(:test))
        path = joinpath(tdir, "test_cs.png")
        save(path, cs1)
        rm(path, force=true)

        # Text in graphics
        cs2 = CoordinateSystem("test")
        r1 = Rectangle(10mm, 10mm)
        t1 = Texts.Text("test1", Point(1, 1)mm, rot=10°, xalign=Align.XCenter())
        t2 = Texts.Text(
            "test2",
            Point(1, 1)mm,
            rot=pi / 2,
            yalign=Align.YCenter(),
            width=2mm
        )
        t3 = Texts.Text(
            "test3",
            Point(1, 1)mm,
            xalign=Align.RightEdge(),
            yalign=Align.BottomEdge(),
            mag=2
        )
        place!(cs2, r1, :nontext)
        place!(cs2, t1, :text)
        place!(cs2, t2, :text)
        place!(cs2, t3, :text)
        save(path, cs2)
        rm(path, force=true)
        # With intermediate cell
        c = @test_logs (:warn, r"Automatically converting") (
            :warn,
            r"Automatically converting"
        ) (:warn, r"Automatically converting") (:warn, r"Automatically converting") Cell(
            cs2
        )
        save(path, c)
        rm(path, force=true)
    end
end

@testitem "Render manifests" setup = [CommonTestSetup] begin
    using JSON
    using SHA
    using DeviceLayout.SchematicDrivenLayout

    matrix(json_matrix) = [Float64(json_matrix[i][j]) for i = 1:3, j = 1:3]
    metadata_pairs(records) = [(record["layer"], record["datatype"]) for record in records]
    # Premultiplied 0xAARRGGBB pixels, indexed [row, column] from the top left
    function png_pixels(path)
        Cairo = DeviceLayout.Graphics.Cairo
        surface = Cairo.read_from_png(path)
        height, width = Int(surface.height), Int(surface.width)
        row_length = div(Cairo.format_stride_for_width(Cairo.FORMAT_ARGB32, width), 4)
        GC.@preserve surface begin
            data = Ptr{UInt32}(Cairo.image_surface_get_data(surface))
            return [
                unsafe_load(data, (row - 1) * row_length + column) for row = 1:height,
                column = 1:width
            ]
        end
    end

    cell = Cell("artifact", nm)
    render!(cell, Rectangle(Point(10μm, 20μm), Point(30μm, 30μm)), GDSMeta(5, 1))
    ordinary_path = joinpath(tdir, "ordinary.png")
    save(ordinary_path, cell; width=300)
    @test !isfile(joinpath(tdir, "ordinary.render.json"))

    image_path = joinpath(tdir, "chip.v2.png")
    viewport = Rectangle(Point(0μm, 10μm), Point(40μm, 30μm))
    artifact = save_render(
        image_path,
        cell;
        width=300,
        height=300,
        bbox=viewport,
        background=:white,
        layercolors=Dict(GDSMeta(5, 1) => (0.25, 0.5, 0.75, 1.0))
    )
    manifest_path = joinpath(tdir, "chip.v2.render.json")
    @test artifact isa RenderArtifact
    @test artifact.manifest isa Dict{String, Any}
    @test artifact.image_path == abspath(image_path)
    @test artifact.manifest_path == abspath(manifest_path)
    @test artifact.cell === cell
    @test isfile(image_path)
    @test isfile(manifest_path)
    if !Sys.iswindows()
        @test filemode(image_path) & 0o777 == filemode(ordinary_path) & 0o777
        @test filemode(manifest_path) & 0o777 == filemode(ordinary_path) & 0o777
    end
    @test png_dimensions(image_path) == (300, 300)
    parity_path = joinpath(tdir, "parity.png")
    save(
        parity_path,
        cell;
        width=300,
        height=300,
        bbox=viewport,
        background=:white,
        layercolors=Dict(GDSMeta(5, 1) => (0.25, 0.5, 0.75, 1.0))
    )
    @test read(parity_path) == read(image_path)

    manifest = JSON.parsefile(manifest_path)
    @test manifest["schema_version"] == "0.1"
    @test manifest["image"] == "chip.v2.png"
    @test manifest["format"] == "png"
    @test manifest["image_sha256"] == bytes2hex(SHA.sha256(read(image_path)))
    @test manifest == artifact.manifest
    @test manifest["geometry"]["type"] == "Cell"
    @test manifest["geometry"]["name"] == "artifact"
    @test manifest["geometry"]["unit"] == "nm"
    @test manifest["geometry"]["rendered_cell_fingerprint"]["sha256"] ==
          Cells.geometry_fingerprint(cell)
    @test (manifest["canvas"]["width"], manifest["canvas"]["height"]) == (300, 300)
    @test manifest["canvas"]["unit"] == "px"
    @test manifest["render_options"]["width"]["unit"] == "px"
    @test manifest["render_options"]["height"]["unit"] == "px"
    @test manifest["layout_to_canvas"]["output_unit"] == "px"
    @test manifest["layout_to_canvas"]["anchoring"] == "top-left"
    @test manifest["layout_to_canvas"]["content_rect"]["xmax"] ≈ 300
    @test manifest["layout_to_canvas"]["content_rect"]["ymax"] ≈ 150
    @test manifest["layout_to_canvas"]["content_rect"]["unit"] == "px"
    @test manifest["background"]["requested"] == "white"
    @test collect(manifest["background"]["rgba"]) == [1.0, 1.0, 1.0, 1.0]
    @test metadata_pairs(manifest["selected_metadata"]) == [(5, 1)]
    @test collect(manifest["selected_metadata"][1]["rgba"]) == [0.25, 0.5, 0.75, 1.0]
    @test manifest["metadata_selection"] == "all"

    original_image_sha256 = manifest["image_sha256"]
    @test_throws ArgumentError save_render(
        image_path,
        cell;
        manifest_path=manifest_path,
        dpi=0
    )
    preserved_manifest = JSON.parsefile(manifest_path)
    @test preserved_manifest["image_sha256"] == original_image_sha256
    @test preserved_manifest["image_sha256"] == bytes2hex(SHA.sha256(read(image_path)))

    forward = matrix(manifest["layout_to_canvas"]["matrix"])
    inverse = matrix(manifest["layout_to_canvas"]["inverse"])
    upper_left = [manifest["viewport"]["xmin"], manifest["viewport"]["ymax"], 1.0]
    lower_right = [manifest["viewport"]["xmax"], manifest["viewport"]["ymin"], 1.0]
    @test forward * upper_left ≈ [0.0, 0.0, 1.0]
    @test forward * lower_right ≈ [300.0, 150.0, 1.0]
    @test inverse * (forward * lower_right) ≈ lower_right

    # Geometry continuing past the bottom of the viewport
    fill_cell = Cell("fill", nm)
    render!(fill_cell, Rectangle(Point(0μm, 0μm), Point(30μm, 30μm)), GDSMeta(1, 0))
    blue = Dict(GDSMeta(1, 0) => (0.0, 0.0, 1.0, 1.0))
    fill_viewport = Rectangle(Point(0μm, 10μm), Point(30μm, 20μm))
    # The derived height 33.3 px is rounded up to 34; the partial last row is filled
    derived = save_render(
        joinpath(tdir, "derived-height.png"),
        fill_cell;
        width=100,
        bbox=fill_viewport,
        background=:white,
        layercolors=blue
    )
    derived_pixels = png_pixels(derived.image_path)
    @test size(derived_pixels) == (34, 100)
    @test derived.manifest["layout_to_canvas"]["content_rect"]["ymax"] ≈ 100 / 3
    @test all(==(0xff0000ff), derived_pixels)
    # With a mismatched explicit height, the clip stops at the pixel row holding the edge
    mismatched = save_render(
        joinpath(tdir, "mismatched-height.png"),
        fill_cell;
        width=100,
        height=100,
        bbox=fill_viewport,
        background=:white,
        layercolors=blue
    )
    mismatched_pixels = png_pixels(mismatched.image_path)
    @test all(==(0xff0000ff), mismatched_pixels[1:34, :])
    @test all(==(0xffffffff), mismatched_pixels[35:end, :])

    filtered = Cell("filtered", nm)
    render!(filtered, Rectangle(10μm, 10μm), GDSMeta(1, 0))
    render!(filtered, Rectangle(Point(20μm, 0μm), Point(30μm, 10μm)), GDSMeta(2, 0))
    override_manifest = joinpath(tdir, "custom-manifest.json")
    filtered_artifact = save_render(
        joinpath(tdir, "filtered.svg"),
        filtered;
        manifest_path=override_manifest,
        width=100,
        height=200,
        metadata_filter=layer_inclusion(GDSMeta(2, 0), []),
        layercolors=Dict(2 => (0.0, 1.0, 0.0, 1.0))
    )
    @test filtered_artifact.manifest_path == abspath(override_manifest)
    filtered_manifest = JSON.parsefile(override_manifest)
    @test filtered_manifest["format"] == "svg"
    @test filtered_manifest["metadata_selection"] == "filtered"
    @test metadata_pairs(filtered_manifest["selected_metadata"]) == [(2, 0)]
    @test collect(filtered_manifest["selected_metadata"][1]["rgba"]) == [0.0, 1.0, 0.0, 1.0]
    @test filtered_manifest["layout_to_canvas"]["content_rect"]["ymax"] ≈ 100
    @test filtered_manifest["canvas"]["unit"] == "pt"
    @test filtered_manifest["render_options"]["width"]["unit"] == "pt"
    @test filtered_manifest["layout_to_canvas"]["output_unit"] == "pt"
    @test filtered_manifest["layout_to_canvas"]["content_rect"]["unit"] == "pt"
    @test occursin("width=\"100pt\"", read(joinpath(tdir, "filtered.svg"), String))

    for format in ("pdf", "eps")
        vector_artifact =
            save_render(joinpath(tdir, "vector.$format"), cell; width=72, height=36)
        vector_manifest = JSON.parsefile(vector_artifact.manifest_path)
        @test vector_manifest["format"] == format
        @test vector_manifest["canvas"]["unit"] == "pt"
        @test vector_manifest["render_options"]["width"]["unit"] == "pt"
        @test vector_manifest["render_options"]["height"]["unit"] == "pt"
        @test vector_manifest["layout_to_canvas"]["output_unit"] == "pt"
        @test vector_manifest["layout_to_canvas"]["content_rect"]["unit"] == "pt"
        @test vector_manifest["image_sha256"] ==
              bytes2hex(SHA.sha256(read(vector_artifact.image_path)))
    end

    empty_artifact = save_render(joinpath(tdir, "empty.png"), Cell("empty", nm); width=10)
    empty_manifest = JSON.parsefile(empty_artifact.manifest_path)
    @test matrix(empty_manifest["layout_to_canvas"]["inverse"]) ==
          [1.0 0.0 0.0; 0.0 -1.0 0.0; 0.0 0.0 1.0]

    collision_path = joinpath(tdir, "collision.png")
    @test_throws ArgumentError save_render(
        collision_path,
        cell;
        manifest_path=collision_path
    )
    @test_throws ArgumentError save_render(joinpath(tdir, "unsupported.txt"), cell)

    technology = ProcessTechnology(
        (;
            a=GDSMeta(5, 0),
            b=GDSMeta(5, 0),
            c=GDSMeta(7, 0),
            disabled=GDSMeta(5, 0),
            label=GDSMeta(8, 0),
            skipped=nothing
        ),
        (;)
    )
    target = ArtworkTarget(technology; levels=[1])
    target.map_meta_dict[SemanticMeta(:stale)] = GDSMeta(99, 0)
    cs = CoordinateSystem("semantic", nm)
    place!(cs, Rectangle(10μm, 10μm), SemanticMeta(:a))
    place!(cs, Rectangle(Point(20μm, 0μm), Point(30μm, 10μm)), SemanticMeta(:b))
    place!(cs, Rectangle(Point(40μm, 0μm), Point(50μm, 10μm)), SemanticMeta(:c))
    place!(cs, Rectangle(Point(60μm, 0μm), Point(70μm, 10μm)), SemanticMeta(:skipped))
    place!(
        cs,
        only_simulated(Rectangle(Point(80μm, 0μm), Point(90μm, 10μm))),
        SemanticMeta(:disabled)
    )
    child = CoordinateSystem("semantic-text", nm)
    place!(child, Texts.Text("label", Point(5μm, 5μm); width=1μm), SemanticMeta(:label))
    addref!(cs, child)
    target_artifact = save_render(
        joinpath(tdir, "semantic.png"),
        cs,
        target;
        width=100,
        metadata_filter=layer_inclusion(GDSMeta(5, 0), []),
        render_options=(; atol=2nm)
    )
    target_manifest = JSON.parsefile(target_artifact.manifest_path)
    @test target_manifest["geometry"]["type"] == "CoordinateSystem"
    @test target_manifest["geometry"]["name"] == "semantic"
    expected_cell = Cell(cs, target; atol=2nm)
    @test target_manifest["geometry"]["rendered_cell_fingerprint"]["sha256"] ==
          Cells.geometry_fingerprint(expected_cell)
    @test Cells.geometry_fingerprint(target_artifact.cell) ==
          Cells.geometry_fingerprint(expected_cell)
    geometry_options = target_manifest["render_options"]["geometry_render_options"]
    @test !geometry_options["simulation"]
    @test geometry_options["artwork"]
    @test geometry_options["atol"]["value"] == 2
    @test geometry_options["atol"]["unit"] == "nm"
    @test metadata_pairs(target_manifest["selected_metadata"]) == [(5, 0)]
    mapping = target_manifest["metadata_mapping"]
    @test [record["source"]["layer"] for record in mapping] == ["a", "b", "disabled"]
    @test all(record["target"]["layer"] == 5 for record in mapping)
    @test all(record["target"]["datatype"] == 0 for record in mapping)
    @test !("stale" in [record["source"]["layer"] for record in mapping])
    @test !("c" in [record["source"]["layer"] for record in mapping])
    @test !("label" in [record["source"]["layer"] for record in mapping])
    @test !("skipped" in [record["source"]["layer"] for record in mapping])

    text_artifact = save_render(
        joinpath(tdir, "semantic-text.svg"),
        cs,
        target;
        width=100,
        metadata_filter=layer_inclusion(GDSMeta(8, 0), [])
    )
    text_manifest = JSON.parsefile(text_artifact.manifest_path)
    @test metadata_pairs(text_manifest["selected_metadata"]) == [(8, 0)]
    @test [record["source"]["layer"] for record in text_manifest["metadata_mapping"]] == ["label"]

    @test_throws ArgumentError save_render(
        joinpath(tdir, "bad-render-options.png"),
        cs,
        target;
        render_options=[]
    )
    @test_throws ArgumentError save_render(
        joinpath(tdir, "bad-map-meta.png"),
        cs,
        target;
        render_options=(; map_meta=identity)
    )
    plain_cs_artifact = save_render(joinpath(tdir, "plain-cs.png"), cs; width=100)
    plain_cs_manifest = JSON.parsefile(plain_cs_artifact.manifest_path)
    @test !haskey(plain_cs_manifest["geometry"], "rendered_cell_fingerprint")
    @test isnothing(plain_cs_artifact.cell)

    graph = SchematicGraph("semantic-schematic")
    add_node!(graph, BasicComponent(cs))
    sch = plan(graph; log_dir=nothing)
    @test_throws "unchecked Schematic" save_render(
        joinpath(tdir, "unchecked.png"),
        sch,
        target;
        width=100
    )
    check!(sch)
    schematic_artifact = save_render(
        joinpath(tdir, "schematic.png"),
        sch,
        target;
        width=100,
        metadata_filter=layer_inclusion(GDSMeta(5, 0), [])
    )
    schematic_manifest = schematic_artifact.manifest
    @test schematic_manifest["geometry"]["type"] == "Schematic"
    @test schematic_manifest["geometry"]["name"] == "semantic-schematic"
    schematic_cell = Cell("schematic-cell", nm)
    render!(schematic_cell, sch, target)
    @test Cells.geometry_fingerprint(schematic_artifact.cell) ==
          Cells.geometry_fingerprint(schematic_cell)
    @test [
        record["source"]["layer"] for record in schematic_manifest["metadata_mapping"]
    ] == ["a", "b", "disabled"]

    bad_target = ArtworkTarget(
        technology;
        levels=[1],
        rendering_options=(; simulation=false, artwork=true, map_meta=identity)
    )
    @test_throws ArgumentError save_render(
        joinpath(tdir, "bad-target-map-meta.png"),
        cs,
        bad_target
    )
end
