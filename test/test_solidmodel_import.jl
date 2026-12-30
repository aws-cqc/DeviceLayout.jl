@testitem "SolidModel CAD import" setup = [CommonTestSetup, QuietGmshSetup] begin
    import DeviceLayout: ScaledIsometry, Point
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: import_solid!, dimtags, gmsh, GmshNative, _postrender!

    # Create a temporary external-style CAD source: a 10 μm cube at the origin
    # with volume 1000 μm³ and centroid (5, 5, 5). Build it in a separate Gmsh
    # model, export it to BREP, and discard the source model before importing it
    # into `chip`. Constructing `chip` first also initializes Gmsh.
    chip = SolidModel("import_chip"; overwrite=true)
    brep = joinpath(tdir, "box.brep")
    gmsh.model.add("authoring")
    gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    # Convenience probes: volume (getMass on a 3D entity) and centroid of a physical group.
    vol(pg) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dimtags(pg))
    com(pg) = gmsh.model.occ.getCenterOfMass(dimtags(pg)[1]...)

    @testset "places an imported solid at a hook-style pose" begin
        # Rotate 90° CCW, translate to (100, 50)μm, lift z = 20μm.
        place = ScaledIsometry(Point(100μm, 50μm), 90°, false, 1.0)
        new_dimtags = import_solid!(chip, brep; transform=place, z=20μm, groupname="part")
        @test unique(first.(new_dimtags)) == Int32[3] # Volume, not a shell.
        pg = chip["part", 3]
        # Cross-check the hand-built 3D OCC affine against DeviceLayout's own (independent) 2D
        # transform application: the source centroid (5,5) must land where `place` sends it.
        expected_centroid = place(Point(5μm, 5μm))
        c = com(pg)
        @test c[1] ≈ ustrip(μm, getx(expected_centroid)) atol = 1e-6
        @test c[2] ≈ ustrip(μm, gety(expected_centroid)) atol = 1e-6
        @test c[3] ≈ 25.0 atol = 1e-6                   # source z (5) + 20μm lift
    end

    @testset "volume is invariant under rigid placement" begin
        # A rotation + translation is an isometry, so the imported volume must be unchanged
        # regardless of the (non-cardinal) angle or offset chosen.
        s1 = SolidModel("import_rigid"; overwrite=true)
        import_solid!(
            s1,
            brep;
            transform=ScaledIsometry(Point(7μm, -3μm), 33°, false, 1.0),
            z=4μm,
            groupname="part"
        )
        @test vol(s1["part", 3]) ≈ 1000.0 atol = 1e-6
    end

    @testset "uniform scale scales volume as the cube (default-z regression)" begin
        # No `z` kwarg here, which exercises the default z (= 0.0 * STP_UNIT). A default of
        # `zero(STP_UNIT)` — zero of a bare unit — used to throw; this guards that path.
        s2 = SolidModel("import_scaled"; overwrite=true)
        import_solid!(s2, brep; scale=2.0, groupname="part")
        @test vol(s2["part", 3]) ≈ 8000.0 atol = 1e-6   # (2^3) * 1000
        @test com(s2["part", 3])[3] ≈ 10.0 atol = 1e-6  # centroid z = 5 scaled by 2, no lift
    end

    @testset "reflection and in-plane magnification match ScaledIsometry" begin
        reflected = SolidModel("import_reflected"; overwrite=true)
        place = ScaledIsometry(Point(40μm, -20μm), 30°, true, 2.0)
        import_solid!(reflected, brep; transform=place, z=7μm, groupname="part")

        expected_centroid = place(Point(5μm, 5μm))
        c = com(reflected["part", 3])
        @test c[1] ≈ ustrip(μm, getx(expected_centroid)) atol = 1e-6
        @test c[2] ≈ ustrip(μm, gety(expected_centroid)) atol = 1e-6
        @test c[3] ≈ 12.0 atol = 1e-6              # mag affects x/y; source z (5) + 7μm lift
        @test vol(reflected["part", 3]) ≈ 4000.0 atol = 1e-6  # (2^2) * 1000
    end

    @testset "imported solid is watertight / meshable" begin
        # The strongest correctness gate for downstream FEM use: a valid closed solid meshes
        # in 3D without error and produces volume elements.
        s3 = SolidModel("import_mesh"; overwrite=true)
        import_solid!(s3, brep; groupname="part")
        gmsh.model.set_current("import_mesh")
        gmsh.model.mesh.generate(3)
        _, etags, _ = gmsh.model.mesh.getElements(3)
        @test sum(length, etags) > 0
    end

    @testset "groupname=nothing returns dimtags without creating a group" begin
        s4 = SolidModel("import_nogroup"; overwrite=true)
        new_dimtags = import_solid!(s4, brep; groupname=nothing)
        @test unique(first.(new_dimtags)) == Int32[3]
        @test !SolidModels.hasgroup(s4, "imported", 3)
    end

    @testset "postrender operation creates only the destination group" begin
        s5 = SolidModel("import_postrender"; overwrite=true)
        place = ScaledIsometry(Point(12μm, 8μm), 90°, false, 1.0)
        operations = [(
            "part",
            import_solid!,
            (brep,),
            :transform => place,
            :z => 3μm,
            :groupname => nothing
        )]
        _postrender!(s5, operations)

        @test SolidModels.hasgroup(s5, "part", 3)
        @test !SolidModels.hasgroup(s5, "imported", 3)
        expected_centroid = place(Point(5μm, 5μm))
        c = com(s5["part", 3])
        @test c[1] ≈ ustrip(μm, getx(expected_centroid)) atol = 1e-6
        @test c[2] ≈ ustrip(μm, gety(expected_centroid)) atol = 1e-6
        @test c[3] ≈ 8.0 atol = 1e-6
    end

    # A box and a cylinder in a STEP and a BREP file, to check surface types after
    # placement.
    gmsh.model.add("authoring_mixed")
    gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    gmsh.model.occ.addCylinder(20, 0, 0, 0, 0, 10, 3)
    gmsh.model.occ.synchronize()
    step = joinpath(tdir, "mixed.step")
    brep_mixed = joinpath(tdir, "mixed.brep")
    # OCC's STEP writer prints transfer statistics to stdout regardless of Gmsh verbosity.
    redirect_stdout(() -> gmsh.write(step), devnull)
    gmsh.write(brep_mixed)
    gmsh.model.remove()
    function surface_types(sm)
        gmsh.model.set_current(SolidModels.name(sm))
        return Set(gmsh.model.getType(2, t) for (_, t) in gmsh.model.getEntities(2))
    end

    @testset "STEP import with placement and scale" begin
        s6 = SolidModel("import_step"; overwrite=true)
        place = ScaledIsometry(Point(100μm, 50μm), 90°, false, 1.0)
        new = import_solid!(s6, step; transform=place, z=20μm, scale=2.0, groupname="part")
        @test length(new) == 2 && unique(first.(new)) == Int32[3]
        vols = sort([gmsh.model.occ.getMass(d, t) for (d, t) in new])
        @test vols[1] ≈ 2^3 * π * 3^2 * 10 atol = 1e-3   # cylinder r=3, h=10, scaled by 2
        @test vols[2] ≈ 2^3 * 1000 atol = 1e-3
        # The box centroid (5, 5, 5) scales to (10, 10, 10), then `place` and the lift
        # apply.
        box = only(dt for dt in new if gmsh.model.occ.getMass(dt...) ≈ 8000)
        c = gmsh.model.occ.getCenterOfMass(box...)
        expected = place(Point(10μm, 10μm))
        @test c[1] ≈ ustrip(μm, getx(expected)) atol = 1e-6
        @test c[2] ≈ ustrip(μm, gety(expected)) atol = 1e-6
        @test c[3] ≈ 30.0 atol = 1e-6
    end

    @testset "rotation, translation, and scale keep analytic surfaces" begin
        place = ScaledIsometry(Point(7μm, -3μm), 33°, false, 1.0)
        for (nm, file) in
            (("import_analytic_step", step), ("import_analytic_brep", brep_mixed))
            sa = SolidModel(nm; overwrite=true)
            import_solid!(sa, file; transform=place, z=4μm, scale=1000.0, groupname="part")
            @test surface_types(sa) == Set(["Plane", "Cylinder"])
        end
    end

    @testset "input validation" begin
        # Missing file is rejected up front.
        @test_throws ArgumentError import_solid!(
            chip,
            joinpath(tdir, "does_not_exist.brep")
        )
        # The GmshNative kernel can neither read CAD nor do booleans, so import is rejected
        # (the kernel check runs before the file check, so a real file still throws here).
        native = SolidModel("import_native", GmshNative(); overwrite=true)
        @test_throws ArgumentError import_solid!(native, brep)
    end
end

@testitem "SolidModel CAD import from .xao with physical groups" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    import DeviceLayout: ScaledIsometry, Point
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: import_solid!, dimtags, dimgroupdict, gmsh, hasgroup

    # Author a two-solid part with physical groups in every dimension that matters, save it as
    # .xao, and discard the source model. The groups get the lowest tags gmsh hands out, which
    # is exactly what a fresh destination model's own first groups also get.
    src = SolidModel("xao_author"; overwrite=true)
    gmsh.model.set_current("xao_author")
    a = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    b = gmsh.model.occ.addBox(10, 0, 0, 10, 10, 10)     # shares the x = 10 face with `a`
    gmsh.model.occ.fragment([(3, a)], [(3, b)])
    gmsh.model.occ.synchronize()
    src["left"] = [(3, a)]
    src["right"] = [(3, b)]
    tops =
        [(2, t) for (_, t) in gmsh.model.getEntitiesInBoundingBox(-1, -1, 9, 21, 11, 11, 2)]
    src["top"] = tops
    xao = joinpath(tdir, "part.xao")
    DeviceLayout.save(xao, src)
    gmsh.model.remove()

    vol(pg) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dimtags(pg))
    com(pg) = gmsh.model.occ.getCenterOfMass(dimtags(pg)[1]...)

    @testset "file groups survive a tag collision with existing groups" begin
        sm = SolidModel("xao_dest"; overwrite=true)
        gmsh.model.set_current("xao_dest")
        c = gmsh.model.occ.addBox(100, 100, 100, 1, 1, 1)
        gmsh.model.occ.synchronize()
        sm["existing"] = [(3, c)]                # dim-3 tag 1, same as `left` in the file
        new = import_solid!(sm, xao; groupname="part")
        @test unique(first.(new)) == Int32[3]    # only the two solids, not their boundary
        @test length(new) == 2
        @test length(dimtags(sm["existing", 3])) == 1
        @test length(dimtags(sm["left", 3])) == 1
        @test length(dimtags(sm["right", 3])) == 1
        @test length(dimtags(sm["top", 2])) == 2
        @test length(dimtags(sm["part", 3])) == 2
        @test vol(sm["left", 3]) ≈ 1000.0 atol = 1e-6
        # The shared face is still shared: the imported part stays conformal.
        shared = intersect(
            Set(
                abs(t) for (_, t) in
                gmsh.model.getBoundary(dimtags(sm["left", 3]), false, false, false)
            ),
            Set(
                abs(t) for (_, t) in
                gmsh.model.getBoundary(dimtags(sm["right", 3]), false, false, false)
            )
        )
        @test length(shared) == 1
    end

    @testset "group_map renames, nothing discards, placement applies" begin
        sm = SolidModel("xao_mapped"; overwrite=true)
        place = ScaledIsometry(Point(100μm, 50μm), 90°, false, 1.0)
        import_solid!(
            sm,
            xao;
            transform=place,
            z=20μm,
            scale=2.0,
            groupname=nothing,
            group_map=n -> n * "_pkg"
        )
        @test hasgroup(sm, "left_pkg", 3) && hasgroup(sm, "top_pkg", 2)
        @test !hasgroup(sm, "left", 3) && !hasgroup(sm, "imported", 3)
        @test vol(sm["left_pkg", 3]) ≈ 8000.0 atol = 1e-6          # scale cubed
        expected = place(Point(10μm, 10μm))                          # scaled centroid (5,5)·2
        c = com(sm["left_pkg", 3])
        @test c[1] ≈ ustrip(μm, getx(expected)) atol = 1e-6
        @test c[2] ≈ ustrip(μm, gety(expected)) atol = 1e-6
        @test c[3] ≈ 30.0 atol = 1e-6                                # 5·2 + 20 lift
        # The face group moved with the solids: its faces are still on their boundary, at the
        # placed top (z = 10·2 + 20).
        bdry = Set(
            abs(t) for (_, t) in gmsh.model.getBoundary(
                vcat(dimtags(sm["left_pkg", 3]), dimtags(sm["right_pkg", 3])),
                false,
                false,
                false
            )
        )
        @test length(dimtags(sm["top_pkg", 2])) == 2
        @test Set(t for (_, t) in dimtags(sm["top_pkg", 2])) ⊆ bdry
        for (_, t) in dimtags(sm["top_pkg", 2])
            bb = gmsh.model.getBoundingBox(2, t)
            @test bb[3] ≈ 40.0 atol = 1e-3
            @test bb[6] ≈ 40.0 atol = 1e-3
        end

        sd = SolidModel("xao_discard"; overwrite=true)
        import_solid!(sd, xao; group_map=nothing)
        @test isempty(dimgroupdict(sd, 2))
        @test collect(keys(dimgroupdict(sd, 3))) == ["imported"]
    end
end

@testitem "SolidModel CAD import of many copies" setup = [CommonTestSetup, QuietGmshSetup] begin
    import DeviceLayout: ScaledIsometry, Point
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: import_solid!, dimtags, dimgroupdict, gmsh, hasgroup

    # Sources: a 10 μm cube as BREP, and a two-box .xao with a solid group per box and a face
    # group on the top, as in the .xao import test.
    sm0 = SolidModel("copies_author"; overwrite=true)
    brep = joinpath(tdir, "copies_box.brep")
    gmsh.model.add("copies_brep")
    gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()
    gmsh.model.set_current("copies_author")
    a = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    b = gmsh.model.occ.addBox(10, 0, 0, 10, 10, 10)
    gmsh.model.occ.fragment([(3, a)], [(3, b)])
    gmsh.model.occ.synchronize()
    sm0["left"] = [(3, a)]
    sm0["right"] = [(3, b)]
    sm0["top"] =
        [(2, t) for (_, t) in gmsh.model.getEntitiesInBoundingBox(-1, -1, 9, 21, 11, 11, 2)]
    xao = joinpath(tdir, "copies_part.xao")
    DeviceLayout.save(xao, sm0)
    gmsh.model.remove()

    vol(dts) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dts)
    com(dts) = gmsh.model.occ.getCenterOfMass(dts[1]...)
    faces(dts) = Set(abs(t) for (_, t) in gmsh.model.getBoundary(dts, false, false, false))
    # Rotated placements, as most real ones are.
    trs = [
        ScaledIsometry(Point(100μm, 0μm), 0°, false, 1.0),
        ScaledIsometry(Point(0μm, 100μm), 90°, false, 1.0),
        ScaledIsometry(Point(-100μm, -50μm), 33°, false, 1.0)
    ]

    @testset "copies match separate imports" begin
        sm = SolidModel("copies_brep"; overwrite=true)
        placed = import_solid!(sm, brep, trs; z=[0μm, 5μm, 10μm], scale=2.0)
        @test length(placed) == 3
        @test all(dts -> unique(first.(dts)) == Int32[3], placed)
        # Every copy is in the default group, scaled once (read-time scaling for BREP).
        @test length(dimtags(sm["imported", 3])) == 3
        ref = SolidModel("copies_ref"; overwrite=true)
        for (i, tr) in enumerate(trs)
            gmsh.model.set_current("copies_ref")
            one = import_solid!(ref, brep; transform=tr, z=5μm * (i - 1), scale=2.0)
            c_ref, v_ref = com(one), vol(one)
            gmsh.model.set_current("copies_brep")
            @test vol(placed[i]) ≈ v_ref atol = 1e-6
            @test vol(placed[i]) ≈ 8000.0 atol = 1e-6
            @test all(isapprox.(com(placed[i]), c_ref; atol=1e-6))
        end
    end

    @testset "per-copy and shared group names" begin
        sm = SolidModel("copies_names"; overwrite=true)
        import_solid!(sm, brep, trs; groupname=["c1", "c2", "c1"])
        @test length(dimtags(sm["c1", 3])) == 2
        @test length(dimtags(sm["c2", 3])) == 1
        @test !hasgroup(sm, "imported", 3)
    end

    @testset ".xao groups follow each copy" begin
        sm = SolidModel("copies_xao"; overwrite=true)
        gmsh.model.set_current("copies_xao")
        c = gmsh.model.occ.addBox(500, 500, 500, 1, 1, 1)
        gmsh.model.occ.synchronize()
        sm["existing"] = [(3, c)]
        maps = [n -> "p$(i)_$n" for i in eachindex(trs)]
        placed = import_solid!(sm, xao, trs; z=20μm, groupname=nothing, group_map=maps)
        @test length(dimtags(sm["existing", 3])) == 1
        @test !hasgroup(sm, "imported", 3)
        for (i, tr) in enumerate(trs)
            left, right = dimtags(sm["p$(i)_left", 3]), dimtags(sm["p$(i)_right", 3])
            top = dimtags(sm["p$(i)_top", 2])
            # Each copy's groups hold its own entities, placed like a single import.
            @test Set(vcat(left, right)) == Set(placed[i])
            @test vol(left) ≈ 1000.0 atol = 1e-6
            expected = tr(Point(5μm, 5μm))
            @test com(left)[1] ≈ ustrip(μm, getx(expected)) atol = 1e-6
            @test com(left)[2] ≈ ustrip(μm, gety(expected)) atol = 1e-6
            @test com(left)[3] ≈ 25.0 atol = 1e-6
            # The shared face is still shared, and the face group lies on this copy's top.
            @test length(intersect(faces(left), faces(right))) == 1
            @test length(top) == 2
            @test Set(t for (_, t) in top) ⊆ union(faces(left), faces(right))
            for (_, t) in top
                @test gmsh.model.occ.getCenterOfMass(2, t)[3] ≈ 30.0 atol = 1e-6
            end
        end

        # One group_map for every copy collects each group from all copies.
        sd = SolidModel("copies_xao_shared"; overwrite=true)
        import_solid!(sd, xao, trs)
        @test length(dimtags(sd["left", 3])) == 3
        @test length(dimtags(sd["top", 2])) == 6
        @test length(dimtags(sd["imported", 3])) == 6
    end

    @testset "argument checks" begin
        sm = SolidModel("copies_err"; overwrite=true)
        @test_throws ArgumentError import_solid!(sm, brep, ScaledIsometry[])
        @test_throws ArgumentError import_solid!(sm, brep, trs; z=[0μm, 1μm])
        @test_throws ArgumentError import_solid!(sm, brep, trs; groupname=["a"])
    end

    # Centers of mass of each group's entities, sorted, for comparing a copy with a single
    # import of the same placement.
    function group_signature(sm, prefix, names)
        gmsh.model.set_current(SolidModels.name(sm))
        return Dict(
            (g, d) => sort([
                round.(gmsh.model.occ.getCenterOfMass(dt...); digits=6) for
                dt in dimtags(sm[prefix * g, d])
            ]) for g in names for d = 0:3 if hasgroup(sm, prefix * g, d)
        )
    end

    @testset "reflected and magnified .xao copies match single imports" begin
        odd = [
            ScaledIsometry(Point(100μm, 0μm), 30°, true, 1.0),
            ScaledIsometry(Point(0μm, 50μm), 90°, false, 2.0),
            ScaledIsometry(Point(-7μm, 3μm), 0°, true, 1.0)
        ]
        sm = SolidModel("copies_odd"; overwrite=true)
        import_solid!(
            sm,
            xao,
            odd;
            scale=1.5,
            z=[1μm, 2μm, 3μm],
            groupname=["c$i" for i = 1:3],
            group_map=[n -> "c$(i)_$n" for i = 1:3]
        )
        for i = 1:3
            ref = SolidModel("copies_odd_ref$i"; overwrite=true)
            import_solid!(
                ref,
                xao;
                transform=odd[i],
                scale=1.5,
                z=i * 1μm,
                group_map=n -> "c$(i)_$n"
            )
            names = ("left", "right", "top")
            @test group_signature(sm, "c$(i)_", names) ==
                  group_signature(ref, "c$(i)_", names)
        end
    end

    @testset "free-standing group entities are copied" begin
        # A cube plus a separate sheet that is on no solid's boundary, each with a group.
        src = SolidModel("copies_sheet_author"; overwrite=true)
        gmsh.model.set_current("copies_sheet_author")
        cube = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
        sheet = gmsh.model.occ.addRectangle(20, 0, 0, 4, 4)
        gmsh.model.occ.synchronize()
        src["body"] = [(3, cube)]
        src["port"] = [(2, sheet)]
        sheetfile = joinpath(tdir, "copies_sheet.xao")
        DeviceLayout.save(sheetfile, src)
        gmsh.model.remove()

        sm = SolidModel("copies_sheet"; overwrite=true)
        placed = import_solid!(
            sm,
            sheetfile,
            trs;
            groupname=nothing,
            group_map=[n -> "p$(i)_$n" for i in eachindex(trs)]
        )
        @test all(dts -> unique(first.(dts)) == Int32[3], placed)
        for (i, tr) in enumerate(trs)
            port = dimtags(sm["p$(i)_port", 2])
            @test length(port) == 1
            @test gmsh.model.occ.getMass(only(port)...) ≈ 16.0 atol = 1e-6
            expected = tr(Point(22μm, 2μm))
            c = gmsh.model.occ.getCenterOfMass(only(port)...)
            @test c[1] ≈ ustrip(μm, getx(expected)) atol = 1e-6
            @test c[2] ≈ ustrip(μm, gety(expected)) atol = 1e-6
        end
        # Each copy's sheet is its own entity.
        @test allunique(only(dimtags(sm["p$(i)_port", 2])) for i in eachindex(trs))
    end

    @testset "a sheet attached to solids is read once per copy" begin
        # Two pads with a sheet in the gap whose side edges are the pads' bottom edges, as
        # for a lumped port. Copying would give each copy's sheet its own edges.
        src = SolidModel("copies_port_author"; overwrite=true)
        gmsh.model.set_current("copies_port_author")
        pa = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 1)
        pb = gmsh.model.occ.addBox(12, 0, 0, 10, 10, 1)
        gap = gmsh.model.occ.addRectangle(10, 0, 0, 2, 10)
        gmsh.model.occ.fragment([(3, pa), (3, pb)], [(2, gap)])
        gmsh.model.occ.synchronize()
        src["pads"] = gmsh.model.getEntities(3)
        # The gap is the only face entirely within this box.
        src["port"] = gmsh.model.getEntitiesInBoundingBox(9, -1, -1, 13, 11, 1e-3, 2)
        @test length(dimtags(src["port", 2])) == 1
        portfile = joinpath(tdir, "copies_port.xao")
        DeviceLayout.save(portfile, src)
        gmsh.model.remove()

        # The curves on the boundary of `dts`.
        curves(dts) = Set(abs(t) for (d, t) in SolidModels._boundary_closure(dts) if d == 1)
        names = ("pads", "port")
        sm = SolidModel("copies_port"; overwrite=true)
        placed = import_solid!(
            sm,
            portfile,
            trs;
            groupname=["q$i" for i in eachindex(trs)],
            group_map=[n -> "q$(i)_$n" for i in eachindex(trs)]
        )
        for (i, tr) in enumerate(trs)
            ref = SolidModel("copies_port_ref$i"; overwrite=true)
            import_solid!(ref, portfile; transform=tr, group_map=n -> "q$(i)_$n")
            @test group_signature(sm, "q$(i)_", names) ==
                  group_signature(ref, "q$(i)_", names)
            gmsh.model.set_current("copies_port")
            @test Set(placed[i]) == Set(dimtags(sm["q$i", 3]))
            # The sheet still shares its edges with this copy's pads.
            port, pads = dimtags(sm["q$(i)_port", 2]), dimtags(sm["q$(i)_pads", 3])
            @test length(intersect(curves(port), curves(pads))) == 2
        end

        # Without group tracking the copies are still read whole, so the model holds as many
        # curves as three separate imports.
        one = SolidModel("copies_port_one"; overwrite=true)
        import_solid!(one, portfile)
        ncurves = length(gmsh.model.getEntities(1))
        sn = SolidModel("copies_port_nomap"; overwrite=true)
        import_solid!(sn, portfile, trs; group_map=nothing)
        @test length(gmsh.model.getEntities(1)) == 3 * ncurves
        @test length(dimtags(sn["imported", 3])) == 6

        # With the default shared names, each group collects its entities from every copy
        # rather than being replaced by the last one.
        sd = SolidModel("copies_port_shared"; overwrite=true)
        @test_logs (:debug, r"read once per copy") min_level = Logging.Debug match_mode =
            :any import_solid!(sd, portfile, trs)
        @test length(dimtags(sd["imported", 3])) == 6
        @test length(dimtags(sd["pads", 3])) == 6
        @test length(dimtags(sd["port", 2])) == 3
        @test sum(gmsh.model.occ.getMass(dt...) for dt in dimtags(sd["port", 2])) ≈ 60.0 atol =
            1e-6
    end

    @testset "concentric faces keep their groups" begin
        # A tube: its inner and outer walls share a center of mass but not an area.
        src = SolidModel("copies_tube_author"; overwrite=true)
        gmsh.model.set_current("copies_tube_author")
        outer = gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, 10, 5)
        inner = gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, 10, 2)
        tube, _ = gmsh.model.occ.cut([(3, outer)], [(3, inner)])
        gmsh.model.occ.synchronize()
        walls = [
            (2, abs(t)) for
            (_, t) in gmsh.model.getBoundary(tube, false, false, false) if
            gmsh.model.getType(2, abs(t)) == "Cylinder"
        ]
        area(dt) = gmsh.model.occ.getMass(dt...)
        src["inner"] = [argmin(area, walls)]
        src["outer"] = [argmax(area, walls)]
        tubefile = joinpath(tdir, "copies_tube.xao")
        DeviceLayout.save(tubefile, src)
        gmsh.model.remove()

        sm = SolidModel("copies_tube"; overwrite=true)
        import_solid!(
            sm,
            tubefile,
            trs;
            group_map=[n -> "t$(i)_$n" for i in eachindex(trs)]
        )
        for i in eachindex(trs)
            @test area(only(dimtags(sm["t$(i)_inner", 2]))) ≈ 2π * 2 * 10 atol = 1e-6
            @test area(only(dimtags(sm["t$(i)_outer", 2]))) ≈ 2π * 5 * 10 atol = 1e-6
        end
    end

    @testset "Symbol group names" begin
        sm = SolidModel("copies_symbol"; overwrite=true)
        import_solid!(sm, brep; groupname=:part)
        import_solid!(sm, brep, trs; groupname=[:a, :b, :a])
        @test hasgroup(sm, "part", 3)
        @test length(dimtags(sm["a", 3])) == 2
    end

    @testset "an error restores the model's groups" begin
        sm = SolidModel("copies_restore"; overwrite=true)
        gmsh.model.set_current("copies_restore")
        c = gmsh.model.occ.addBox(500, 500, 500, 1, 1, 1)
        gmsh.model.occ.synchronize()
        sm["existing"] = [(3, c)]
        # A unitless z fails while placing a copy, after the merge has stripped all groups.
        @test_throws Exception import_solid!(sm, xao, trs; z=Any[0μm, 1.0, 0μm])
        pg = sm["existing", 3]
        @test gmsh.model.getEntitiesForPhysicalGroup(3, pg.grouptag) == [c]
    end

    @testset "a copy that doesn't coincide with its prototype is rejected" begin
        # The pairing check guards against mislabeled groups; moving the copy before matching
        # makes every center differ, which no real import reaches.
        sm = SolidModel("copies_mismatch"; overwrite=true)
        gmsh.model.set_current("copies_mismatch")
        box = [(Int32(3), gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10))]
        cp = gmsh.model.occ.copy(box)
        gmsh.model.occ.translate(cp, 1, 0, 0)
        @test_throws ErrorException SolidModels._copy_closures(sm, box, [cp])
    end
end

@testitem "SolidModel CAD import upside down" setup = [CommonTestSetup, QuietGmshSetup] begin
    import DeviceLayout: ScaledIsometry, Point
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: import_solid!, dimtags, gmsh, hasgroup

    # Source: a 10 × 20 × 5 μm box at the origin and a free cylinder (r = 2, h = 3) beside
    # it, with groups on the solids, on two faces of the box, and on the cylinder's side. The
    # same geometry goes to a BREP (no groups) and a .xao (groups).
    src = SolidModel("flip_author"; overwrite=true)
    gmsh.model.set_current("flip_author")
    box = gmsh.model.occ.addBox(0, 0, 0, 10, 20, 5)
    post = gmsh.model.occ.addCylinder(30, 10, 0, 0, 0, 3, 2)
    gmsh.model.occ.synchronize()
    face_at(x, y, z) = only(
        (2, t) for (_, t) in gmsh.model.getEntities(2) if
        all(isapprox.(gmsh.model.occ.getCenterOfMass(2, t), (x, y, z); atol=1e-9))
    )
    src["box"] = [(3, box)]
    src["post"] = [(3, post)]
    src["box_top"] = [face_at(5, 10, 5)]
    src["box_front"] = [face_at(5, 0, 2.5)]
    src["post_side"] = [
        (2, t) for
        (_, t) in gmsh.model.getEntities(2) if gmsh.model.getType(2, t) == "Cylinder"
    ]
    xao = joinpath(tdir, "flip_part.xao")
    brep = joinpath(tdir, "flip_part.brep")
    DeviceLayout.save(xao, src)
    gmsh.write(brep)
    gmsh.model.remove()

    vol(dts) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dts)
    com(dts) = gmsh.model.occ.getCenterOfMass(dts[1]...)
    function surface_types(sm)
        gmsh.model.set_current(SolidModels.name(sm))
        return Set(gmsh.model.getType(2, t) for (_, t) in gmsh.model.getEntities(2))
    end
    # Where a point (x, y, z) of the file lands when flipped and then placed by `tr` and `z`.
    flipped(tr, z, (x, y, zp)) = (ustrip.(μm, tr(Point(x * μm, -y * μm)))..., z - zp)
    exact_post = π * 2^2 * 3
    place = ScaledIsometry(Point(100μm, 50μm), 30°, false, 1.0)

    @testset "a flipped cylinder keeps analytic surfaces and its exact volume" begin
        for (nm, file) in (("flip_brep", brep), ("flip_xao", xao))
            sm = SolidModel(nm; overwrite=true)
            placed = import_solid!(sm, file; transform=place, z=40μm, flip=true)
            # A half-turn is a rotation: no surface becomes a BSpline, unlike a mirror image.
            @test surface_types(sm) == Set(["Plane", "Cylinder"])
            vols = sort([gmsh.model.occ.getMass(dt...) for dt in placed])
            @test vols[1] ≈ exact_post rtol = 1e-12
            @test vols[2] ≈ 1000.0 rtol = 1e-12
            # The box lands upside down below z = 40, its centroid where the map sends it.
            b = only(dt for dt in placed if gmsh.model.occ.getMass(dt...) ≈ 1000)
            @test all(isapprox.(com([b]), flipped(place, 40, (5, 10, 2.5)); atol=1e-6))
            bb = gmsh.model.getBoundingBox(b...)
            @test bb[3] ≈ 35.0 atol = 1e-6
            @test bb[6] ≈ 40.0 atol = 1e-6
        end
    end

    @testset ".xao groups survive the flip on the right entities" begin
        sm = SolidModel("flip_groups"; overwrite=true)
        gmsh.model.set_current("flip_groups")
        c = gmsh.model.occ.addBox(500, 500, 500, 1, 1, 1)
        gmsh.model.occ.synchronize()
        sm["existing"] = [(3, c)]
        import_solid!(sm, xao; transform=place, z=40μm, flip=true, groupname="part")
        @test length(dimtags(sm["existing", 3])) == 1
        @test length(dimtags(sm["part", 3])) == 2
        b, p = dimtags(sm["box", 3]), dimtags(sm["post", 3])
        @test vol(b) ≈ 1000.0 rtol = 1e-12
        @test vol(p) ≈ exact_post rtol = 1e-12
        box_faces = Set(gmsh.model.getBoundary(b, false, false, false))
        post_faces = Set(gmsh.model.getBoundary(p, false, false, false))
        # The former top is now the bottom face of the box, at z = 40 - 5.
        top = dimtags(sm["box_top", 2])
        @test length(top) == 1 && top[1] in box_faces
        @test all(isapprox.(com(top), flipped(place, 40, (5, 10, 5)); atol=1e-6))
        front = dimtags(sm["box_front", 2])
        @test length(front) == 1 && front[1] in box_faces
        @test all(isapprox.(com(front), flipped(place, 40, (5, 0, 2.5)); atol=1e-6))
        side = dimtags(sm["post_side", 2])
        @test length(side) == 1 && side[1] in post_faces
        @test gmsh.model.getType(side[1]...) == "Cylinder"
    end

    @testset "per-copy flips match single imports" begin
        trs = [place, ScaledIsometry(Point(-60μm, 0μm), 90°, true, 1.0), place]
        flips = [false, true, true]
        sm = SolidModel("flip_copies"; overwrite=true)
        placed = import_solid!(
            sm,
            xao,
            trs;
            z=[0μm, 10μm, 20μm],
            flip=flips,
            groupname=nothing,
            group_map=[n -> "c$(i)_$n" for i = 1:3]
        )
        for i = 1:3
            ref = SolidModel("flip_copies_ref$i"; overwrite=true)
            import_solid!(
                ref,
                xao;
                transform=trs[i],
                z=10μm * (i - 1),
                flip=flips[i],
                group_map=n -> "c$(i)_$n"
            )
            for (g, d) in (("box", 3), ("post", 3), ("box_top", 2), ("box_front", 2))
                gmsh.model.set_current("flip_copies_ref$i")
                expected = com(dimtags(ref["c$(i)_$g", d]))
                gmsh.model.set_current("flip_copies")
                @test all(isapprox.(com(dimtags(sm["c$(i)_$g", d])), expected; atol=1e-6))
            end
        end
        # The unflipped copy's top is above its z, the flipped copies' tops below theirs.
        gmsh.model.set_current("flip_copies")
        box_top_z(i) = com(dimtags(sm["c$(i)_box_top", 2]))[3]
        @test box_top_z(1) ≈ 5.0 atol = 1e-6
        @test box_top_z(2) ≈ 5.0 atol = 1e-6
        @test box_top_z(3) ≈ 15.0 atol = 1e-6
    end

    @testset "argument checks" begin
        sm = SolidModel("flip_err"; overwrite=true)
        @test_throws ArgumentError import_solid!(sm, brep, [place, place]; flip=[true])
        @test_throws ArgumentError import_solid!(sm, brep; flip=1)
    end
end

@testitem "SolidModel CAD import placed in a scratch model" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    import DeviceLayout: ScaledIsometry, Point
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: import_solid!, dimtags, dimgroupdict, gmsh, hasgroup
    const SM = DeviceLayout.SolidModels

    # A placed `.xao` part is read and placed in a scratch model and merged into the
    # destination already in place. Compare that with placing it in the destination itself,
    # which is what `import_solid!` does for a part that does not move: the same steps,
    # called directly.
    function place_directly!(
        sm,
        file,
        trs;
        z=0μm,
        scale=1.0,
        flip=false,
        groupname="imported",
        group_map
    )
        n = length(trs)
        group_maps = SM._per_copy(group_map, n, :group_map)
        gmsh.model.set_current(SM.name(sm))
        proto, file_groups, own_groups = SM._merge_xao!(sm, file)
        filter!(g -> !isempty(g[2]), file_groups)
        placed, placement_groups = SM._place_copies!(
            sm,
            file,
            proto,
            file_groups,
            trs,
            SM._per_copy(z, n, :z),
            SM._per_copy(flip, n, :flip),
            scale;
            needs_map=!isempty(file_groups) && any(!isnothing, group_maps[1:(n - 1)])
        )
        SM._restore_groups!(sm, own_groups)
        return SM._register_placed!(
            sm,
            placed,
            placement_groups,
            SM._per_copy(groupname, n, :groupname),
            group_maps
        )
    end
    # A destination that already holds a group, whose tag collides with the file's.
    function destination(nm)
        sm = SolidModel(nm; overwrite=true)
        gmsh.model.set_current(nm)
        c = gmsh.model.occ.addBox(500, 500, 500, 1, 1, 1)
        gmsh.model.occ.synchronize()
        sm["existing"] = [(3, c)]
        return sm
    end
    r(x) = round.(x; digits=6)
    entity_sig(dt) = (
        dt[1],
        r(first(SM._entity_signature(dt))),
        r(last(SM._entity_signature(dt))),
        gmsh.model.getType(dt...)
    )
    # Everything but entity tags: each group's tag and entities, how many entities of each
    # dimension the model holds, and which faces bound each group's solids.
    function model_sig(sm)
        gmsh.model.set_current(SM.name(sm))
        groups = Dict(
            (nm, d) => (
                pg.grouptag,
                sort(entity_sig.(dimtags(pg))),
                d == 3 ?
                sort(
                    entity_sig.(gmsh.model.getBoundary(dimtags(pg), false, false, false))
                ) : nothing
            ) for d = 0:3 for (nm, pg) in dimgroupdict(sm, d)
        )
        counts = [length(gmsh.model.getEntities(d)) for d = 0:3]
        return groups, counts
    end
    placed_sig(sm, placed) =
        (gmsh.model.set_current(SM.name(sm)); [sort(entity_sig.(p)) for p in placed])

    # Two boxes sharing a face, a cylinder, and groups of every dimension.
    src = SolidModel("scratch_author"; overwrite=true)
    gmsh.model.set_current("scratch_author")
    a = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    b = gmsh.model.occ.addBox(10, 0, 0, 10, 10, 10)
    gmsh.model.occ.fragment([(3, a)], [(3, b)])
    post = gmsh.model.occ.addCylinder(40, 5, 0, 0, 0, 4, 2)
    gmsh.model.occ.synchronize()
    src["left"] = [(3, a)]
    src["right"] = [(3, b)]
    src["post"] = [(3, post)]
    src["top"] =
        [(2, t) for (_, t) in gmsh.model.getEntitiesInBoundingBox(-1, -1, 9, 21, 11, 11, 2)]
    src["edge"] = [
        (1, abs(t)) for
        (_, t) in gmsh.model.getBoundary(dimtags(src["top", 2]), false, false, false)
    ][1:2]
    src["corner"] = [(0, 1)]
    xao = joinpath(tdir, "scratch_part.xao")
    DeviceLayout.save(xao, src)
    gmsh.model.remove()

    trs = [
        ScaledIsometry(Point(100μm, 0μm), 30°, false, 1.0),
        ScaledIsometry(Point(0μm, 100μm), 90°, true, 1.0),
        ScaledIsometry(Point(-100μm, -50μm), 0°, false, 2.0)
    ]
    maps = [n -> "p$(i)_$n" for i in eachindex(trs)]

    @testset "copies with per-copy groups" begin
        models_before = gmsh.model.list()
        sd = destination("scratch_direct")
        pd = place_directly!(sd, xao, trs; z=[0μm, 5μm, 10μm], group_map=maps)
        ss = destination("scratch_placed")
        ps = import_solid!(ss, xao, trs; z=[0μm, 5μm, 10μm], group_map=maps)
        # The scratch model is gone and the destination is current.
        @test gmsh.model.getCurrent() == "scratch_placed"
        @test sort(gmsh.model.list()) ==
              sort([models_before; "scratch_direct"; "scratch_placed"])
        @test model_sig(ss) == model_sig(sd)
        @test placed_sig(ss, ps) == placed_sig(sd, pd)
    end

    @testset "one placement, scaled, shared group names" begin
        tr = ScaledIsometry(Point(7μm, -3μm), 45°, false, 1.0)
        sd = destination("scratch_direct_1")
        pd = place_directly!(sd, xao, [tr]; z=3μm, scale=1.5, group_map=identity)
        ss = destination("scratch_placed_1")
        ps = import_solid!(ss, xao, [tr]; z=3μm, scale=1.5)
        @test model_sig(ss) == model_sig(sd)
        @test placed_sig(ss, ps) == placed_sig(sd, pd)
        # Copies sharing names, groups only from the last copy's map.
        sd = destination("scratch_direct_2")
        pd = place_directly!(sd, xao, trs; group_map=[nothing, nothing, identity])
        ss = destination("scratch_placed_2")
        ps = import_solid!(ss, xao, trs; group_map=[nothing, nothing, identity])
        @test model_sig(ss) == model_sig(sd)
        @test placed_sig(ss, ps) == placed_sig(sd, pd)
    end

    @testset "flipped copies, and a flip alone" begin
        flips = [false, true, true]
        sd = destination("scratch_direct_flip")
        pd = place_directly!(sd, xao, trs; z=[0μm, 5μm, 10μm], flip=flips, group_map=maps)
        ss = destination("scratch_placed_flip")
        ps = import_solid!(ss, xao, trs; z=[0μm, 5μm, 10μm], flip=flips, group_map=maps)
        @test model_sig(ss) == model_sig(sd)
        @test placed_sig(ss, ps) == placed_sig(sd, pd)
        # A flip with no other motion still moves the part, so it takes the scratch path.
        @test SM._moves(ScaledIsometry(), 0μm, 1.0, true)
        @test !SM._moves(ScaledIsometry(), 0μm, 1.0, false)
        sd = destination("scratch_direct_fliponly")
        pd = place_directly!(sd, xao, [ScaledIsometry()]; flip=true, group_map=identity)
        ss = destination("scratch_placed_fliponly")
        ps = import_solid!(ss, xao, [ScaledIsometry()]; flip=true)
        @test model_sig(ss) == model_sig(sd)
        @test placed_sig(ss, ps) == placed_sig(sd, pd)
    end

    @testset "a sheet attached to solids, read once per copy" begin
        src = SolidModel("scratch_port_author"; overwrite=true)
        gmsh.model.set_current("scratch_port_author")
        pa = gmsh.model.occ.addBox(0, 0, 0, 10, 10, 1)
        pb = gmsh.model.occ.addBox(12, 0, 0, 10, 10, 1)
        gap = gmsh.model.occ.addRectangle(10, 0, 0, 2, 10)
        gmsh.model.occ.fragment([(3, pa), (3, pb)], [(2, gap)])
        gmsh.model.occ.synchronize()
        src["pads"] = gmsh.model.getEntities(3)
        src["port"] = gmsh.model.getEntitiesInBoundingBox(9, -1, -1, 13, 11, 1e-3, 2)
        portfile = joinpath(tdir, "scratch_port.xao")
        DeviceLayout.save(portfile, src)
        gmsh.model.remove()

        sd = destination("scratch_port_direct")
        pd =
            place_directly!(sd, portfile, trs; groupname=["q1", "q2", "q3"], group_map=maps)
        ss = destination("scratch_port_placed")
        ps = import_solid!(ss, portfile, trs; groupname=["q1", "q2", "q3"], group_map=maps)
        @test model_sig(ss) == model_sig(sd)
        @test placed_sig(ss, ps) == placed_sig(sd, pd)
    end

    @testset "a failed placement leaves the destination as it was" begin
        ss = destination("scratch_error")
        before = model_sig(ss)
        models_before = gmsh.model.list()
        # A unitless z fails while placing a copy in the scratch model.
        @test_throws Exception import_solid!(ss, xao, trs; z=Any[0μm, 1.0, 0μm])
        @test model_sig(ss) == before
        @test sort(gmsh.model.list()) == sort(models_before)
    end

    @testset "a model already named like the scratch model is left alone" begin
        ss = destination("scratch_taken")
        # The scratch model would be "scratch_taken_import"; a model with that name exists.
        gmsh.model.add("scratch_taken_import")
        gmsh.model.occ.addBox(0, 0, 0, 1, 1, 1)
        gmsh.model.occ.synchronize()
        models_before = gmsh.model.list()
        ps = import_solid!(ss, xao, trs[1:1]; z=5μm)
        @test gmsh.model.getCurrent() == "scratch_taken"
        @test sort(gmsh.model.list()) == sort(models_before)
        @test length(only(ps)) == 3
        gmsh.model.set_current("scratch_taken_import")
        @test length(gmsh.model.getEntities(3)) == 1
        gmsh.model.remove()
    end
end

@testitem "SolidModel CAD import conformal fusion" setup = [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: import_solid!, dimtags, gmsh, _fragment_and_map!

    # Verify that imported and native solids become conformal after render's fragment/remap pass.
    # A conformal interface is one topological face shared by both volumes.

    # Export a 10 μm cube as external CAD.
    chip = SolidModel("fuse_chip"; overwrite=true)
    brep = joinpath(tdir, "fuse_cube.brep")
    gmsh.model.add("authoring")
    gmsh.model.occ.addBox(0, 0, 0, 10, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    # Add a pad whose top face coincides with the cube's base.
    gmsh.model.set_current("fuse_chip")
    pad = gmsh.model.occ.addBox(-10, -10, -5, 30, 30, 5)
    chip["pad_metal"] = [(3, pad)]

    import_solid!(chip, brep; groupname="part")

    faceset(pg) =
        Set(abs(t) for (d, t) in gmsh.model.getBoundary(dimtags(pg), false, false, false))
    vol(pg) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dimtags(pg))

    @testset "coincident faces are distinct before fusion" begin
        @test isempty(intersect(faceset(chip["part", 3]), faceset(chip["pad_metal", 3])))
    end

    _fragment_and_map!(chip, [2, 3])

    @testset "fusion makes the shared interface conformal" begin
        shared = intersect(faceset(chip["part", 3]), faceset(chip["pad_metal", 3]))
        @test length(shared) == 1

        # Fragmentation preserves the total volume of the touching solids.
        @test vol(chip["part", 3]) + vol(chip["pad_metal", 3]) ≈ 5500.0 atol = 1e-6

        gmsh.model.mesh.generate(3)
        _, etags, _ = gmsh.model.mesh.getElements(3)
        @test sum(length, etags) > 0
    end
end

@testitem "SolidModel CAD import — base/pedestals/chip stack" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels: import_solid!, dimtags, gmsh, _fragment_and_map!

    # Exercise conformal fusion across a base, four pedestals, an imported chip, and vacuum.

    sm = SolidModel("stack"; overwrite=true)

    # Export the chip separately so the test covers external CAD import.
    chipfile = joinpath(tdir, "stack_chip.brep")
    gmsh.model.add("stack_chip_author")
    gmsh.model.occ.addBox(-20, -20, -10, 40, 40, 20)
    gmsh.model.occ.synchronize()
    gmsh.write(chipfile)
    gmsh.model.remove()

    gmsh.model.set_current("stack")
    occ = gmsh.model.occ
    # Extrude from one face so base and vacuum share topology along their full-footprint interface.
    # Separate coincident boxes leave duplicate exterior facets that TetGen cannot recover.
    iface  = occ.addRectangle(-50, -50, -30, 100, 100)                # interface at z=-30
    downdt = occ.extrude([(Int32(2), Int32(iface))], 0, 0, -20.0)    # base   z[-50,-30]
    updt   = occ.extrude([(Int32(2), Int32(iface))], 0, 0, 80.0)    # vacuum z[-30,50]
    occ.synchronize()
    sm["base"] = [dt for dt in downdt if dt[1] == 3]
    sm["vacuum"] = [dt for dt in updt if dt[1] == 3]
    peds = [
        (Int32(3), Int32(occ.addBox(x0, y0, -30, 8, 8, 20)))         # on base top, top z=-10
        for (x0, y0) in ((10, 10), (10, -18), (-18, 10), (-18, -18))
    ]
    sm["pedestals"] = peds

    import_solid!(sm, chipfile; groupname="chip")

    vol(pg) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dimtags(pg))
    faceset(pg) =
        Set(abs(t) for (d, t) in gmsh.model.getBoundary(dimtags(pg), false, false, false))
    shared(a, b) = length(intersect(faceset(sm[a, 3]), faceset(sm[b, 3])))

    @test vol(sm["base", 3]) ≈ 200000.0 atol = 1e-3       # 100×100×20
    @test vol(sm["chip", 3]) ≈ 32000.0 atol = 1e-3        # 40×40×20
    @test vol(sm["pedestals", 3]) ≈ 5120.0 atol = 1e-3    # 4 × 8×8×20

    _fragment_and_map!(sm, [2, 3])

    # Fragmentation preserves ancestry, so remove solid-owned volumes from the background vacuum.
    vtags(pg) = Set(t for (d, t) in dimtags(pg))
    solid_tags =
        union(vtags(sm["base", 3]), vtags(sm["pedestals", 3]), vtags(sm["chip", 3]))
    sm["vacuum"] = [(3, t) for (d, t) in dimtags(sm["vacuum", 3]) if !(t in solid_tags)]

    @testset "multi-body conformal interfaces" begin
        @test shared("base", "pedestals") == 4
        @test shared("pedestals", "chip") == 4
        # Fragmentation may subdivide the base-vacuum interface around pedestal footprints.
        @test shared("base", "vacuum") >= 1
    end

    @testset "vacuum is the exclusive material complement" begin
        # After solid precedence, no volume is owned by both the vacuum and a solid group...
        @test isempty(intersect(vtags(sm["vacuum", 3]), solid_tags))
        # ...and the vacuum equals the enclosure minus the inclusions:
        # 100×100×80 − chip(32000) − pedestals(5120) = 762880 µm³.
        @test vol(sm["vacuum", 3]) ≈ 762880.0 atol = 1e-3
    end

    @testset "stack meshes" begin
        gmsh.model.mesh.generate(3)
        _, etags, _ = gmsh.model.mesh.getElements(3)
        @test sum(length, etags) > 0
    end
end

@testitem "SolidModelComponent renders + meshes in a schematic" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent
    import DeviceLayout.SolidModels: gmsh, hasgroup, dimtags
    using DeviceLayout: SemanticMeta, GDSMeta

    # Author a 10 μm cube as external CAD.
    _tmp = SolidModel("smc_author"; overwrite=true)
    brep = joinpath(tdir, "smc_cube.brep")
    gmsh.model.add("smc_auth")
    gmsh.model.occ.addBox(-5, -5, -5, 10, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    reset_uniquename!()
    g = SchematicGraph("smc")
    smc = SolidModelComponent(brep, SemanticMeta(:chip_outline); name="cad")
    cad_id = add_node!(g, smc).id
    sch = plan(g; log_dir=nothing)
    check!(sch)

    tech = ProcessTechnology((; chip_outline=GDSMeta()), (;))
    target = SolidModelTarget(tech)
    sm = SolidModel("smc"; overwrite=true)
    @test_nowarn render!(sm, sch, target)

    @testset "component imported as its own physical group" begin
        @test hasgroup(sm, cad_id, 3)                # named after the node id
        vol = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dimtags(sm[cad_id, 3]))
        @test vol ≈ 1000.0 atol = 1e-6
    end

    @testset "meshes" begin
        gmsh.model.set_current("smc")
        gmsh.model.mesh.generate(3)
        _, et, _ = gmsh.model.mesh.getElements(3)
        @test sum(length, et) > 0
    end
end

@testitem "SolidModelComponent lands at its hook-mated pose" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent, Spacer
    import DeviceLayout.SolidModels: gmsh, dimtags
    using DeviceLayout: SemanticMeta, GDSMeta, Point

    # Author a 10 μm cube centred at the origin (centroid (0,0,0) in its own frame).
    _tmp = SolidModel("smc2_author"; overwrite=true)
    brep = joinpath(tdir, "smc2_cube.brep")
    gmsh.model.add("smc2_auth")
    gmsh.model.occ.addBox(-5, -5, -5, 10, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    # Place the component not at the origin: mate it to a Spacer whose far hook is at (100,50)μm.
    # A centred cube's centroid follows the component origin, so after mating it must sit at (100,50).
    reset_uniquename!()
    g = SchematicGraph("smc2")
    sp_node = add_node!(g, Spacer(; p1=Point(100μm, 50μm)))
    fuse!(
        g,
        sp_node => :p1_east,
        SolidModelComponent(brep, SemanticMeta(:chip_outline); name="cad") => :west
    )
    sch = plan(g; log_dir=nothing)
    check!(sch)

    tech = ProcessTechnology((; chip_outline=GDSMeta()), (;))
    sm = SolidModel("smc2"; overwrite=true)
    @test_nowarn render!(sm, sch, SolidModelTarget(tech))

    # The imported cube must have moved to the mated pose (rotation-invariant: centroid = mate point).
    grp = only(
        filter(
            n -> startswith(n, "cad"),
            collect(keys(SchematicDrivenLayout.SolidModels.dimgroupdict(sm, 3)))
        )
    )
    c = gmsh.model.occ.getCenterOfMass(dimtags(sm[grp, 3])[1]...)
    @test c[1] ≈ 100.0 atol = 1e-6
    @test c[2] ≈ 50.0 atol = 1e-6

    gmsh.model.set_current("smc2")
    gmsh.model.mesh.generate(3)
    _, et, _ = gmsh.model.mesh.getElements(3)
    @test sum(length, et) > 0
end

@testitem "SolidModelComponent fuses with schematic geometry" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent
    import DeviceLayout.SolidModels: gmsh, dimtags, hasgroup
    using DeviceLayout: SemanticMeta, GDSMeta, Rectangle, centered

    # External CAD: a 40 μm cube whose base is at z=0 (so it rests on the substrate top plane).
    _tmp = SolidModel("smcf_author"; overwrite=true)
    brep = joinpath(tdir, "smcf_cube.brep")
    gmsh.model.add("smcf_auth")
    gmsh.model.occ.addBox(-20, -20, 0, 40, 40, 40)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    # Schematic: one SolidModelComponent at the origin, plus a 2D chip-outline rectangle that
    # extrudes into a substrate directly beneath it. The render fragment pass should fuse them.
    reset_uniquename!()
    g = SchematicGraph("smcf")
    cad_id =
        add_node!(g, SolidModelComponent(brep, SemanticMeta(:chip_outline); name="cad")).id
    floorplan = plan(g; log_dir=nothing)
    render!(
        floorplan.coordinate_system,
        centered(Rectangle(200μm, 200μm)),
        SemanticMeta(:chip_outline)
    )
    check!(floorplan)

    substrate_z = 50μm
    tech = ProcessTechnology(
        (; chip_outline=GDSMeta()),
        (; thickness=(; chip_outline=[substrate_z]), chip_thicknesses=[substrate_z])
    )
    # `substrate_layers` makes chip_outline extrude DOWNWARD (z=-50…0), so the substrate sits
    # beneath the z=0 plane and the cube (z=0…40) rests on top — a touching interface. Without
    # it the layer extrudes upward (z=0…50) and the cube would be buried inside the substrate.
    target = SolidModelTarget(
        tech;
        levelwise_layers=[:chip_outline],
        substrate_layers=[:chip_outline]
    )
    sm = SolidModel("smcf"; overwrite=true)
    @test_nowarn render!(sm, floorplan, target)

    faceset(grp) = Set(
        abs(t) for
        (d, t) in gmsh.model.getBoundary(dimtags(sm[grp, 3]), false, false, false)
    )

    @testset "component + substrate present and conformal" begin
        @test hasgroup(sm, cad_id, 3)                        # imported CAD group
        @test hasgroup(sm, "chip_outline_L1_extrusion", 3)   # extruded substrate
        # The cube rests on the substrate top → the fragment pass makes a shared interface face.
        @test !isempty(intersect(faceset(cad_id), faceset("chip_outline_L1_extrusion")))
    end

    @testset "meshes" begin
        gmsh.model.set_current("smcf")
        gmsh.model.mesh.generate(3)
        _, et, _ = gmsh.model.mesh.getElements(3)
        @test sum(length, et) > 0
    end
end

@testitem "SolidModelComponent fragment modes and file groups" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent, Spacer
    import DeviceLayout.SolidModels: gmsh, dimtags, hasgroup, dimgroupdict
    using DeviceLayout: SemanticMeta, GDSMeta, Rectangle, centered, Point

    # External CAD as .xao so it carries a face group: a 40 μm cube resting on z = 0, with its
    # top face in a group named "lid".
    _tmp = SolidModel("smcm_author"; overwrite=true)
    gmsh.model.set_current("smcm_author")
    b = gmsh.model.occ.addBox(-20, -20, 0, 40, 40, 40)
    gmsh.model.occ.synchronize()
    _tmp["cube"] = [(3, b)]
    _tmp["lid"] = [
        (2, t) for
        (_, t) in gmsh.model.getEntitiesInBoundingBox(-21, -21, 39, 21, 21, 41, 2)
    ]
    xao = joinpath(tdir, "smcm_cube.xao")
    DeviceLayout.save(xao, _tmp)
    gmsh.model.remove()

    tech = ProcessTechnology(
        (; chip_outline=GDSMeta()),
        (; thickness=(; chip_outline=[50μm]), chip_thicknesses=[50μm])
    )
    target = SolidModelTarget(
        tech;
        levelwise_layers=[:chip_outline],
        substrate_layers=[:chip_outline]
    )

    # Substrate extruded downward from a chip-outline rectangle, with `n` cubes resting on its
    # top plane side by side.
    function build(fragment; n=1, target=target)
        reset_uniquename!()
        g = SchematicGraph("smcm_$fragment")
        # Cube centres at the spacer's ends, 60 μm apart, leaving a 20 μm gap between cubes.
        sp = add_node!(g, Spacer(; p1=Point(60μm, 0μm)))
        cube() = SolidModelComponent(xao, SemanticMeta(:chip_outline); name="cad")
        ends = [sp => :p0_west, sp => :p1_east][1:n]
        mates = [:east, :west]
        ids = [fuse!(g, e, cube() => m).id for (e, m) in zip(ends, mates)]
        fp = plan(g; log_dir=nothing)
        render!(
            fp.coordinate_system,
            centered(Rectangle(200μm, 200μm)),
            SemanticMeta(:chip_outline)
        )
        check!(fp)
        sm = SolidModel("smcm_$fragment"; overwrite=true)
        kw = isnothing(fragment) ? (;) : (; component_fragment=fragment)
        render!(sm, fp, target; kw...)
        return sm, ids
    end
    faceset(sm, grp) = Set(
        abs(t) for
        (_, t) in gmsh.model.getBoundary(dimtags(sm[grp, 3]), false, false, false)
    )
    shared(sm, a, b="chip_outline_L1_extrusion") = intersect(faceset(sm, a), faceset(sm, b))

    @testset ":near fragments locally and keeps mapped file groups" begin
        sm, (id,) = build(:near)
        @test hasgroup(sm, id, 3)
        @test hasgroup(sm, "$(id)_cube", 3)      # file group, prefixed with the node id
        @test hasgroup(sm, "$(id)_lid", 2)
        @test length(shared(sm, id)) == 1        # one shared interface face
        @test length(dimtags(sm["$(id)_lid", 2])) == 1
    end

    @testset ":global fuses through the global pass, and is the default" begin
        for fragment in (:global, nothing)
            sm, (id,) = build(fragment)
            @test length(shared(sm, id)) == 1
        end
    end

    @testset ":near fragments all parts in one call, keeping their groups apart" begin
        sm, ids = build(:near; n=2)
        @test length(ids) == 2
        for id in ids
            @test length(dimtags(sm[id, 3])) == 1
            @test length(shared(sm, id)) == 1
        end
        # No group beyond the parts' own and their file groups.
        @test Set(keys(dimgroupdict(sm, 3))) ==
              Set(["chip_outline_L1_extrusion"; ids; ids .* "_cube"])
    end

    @testset "mode from the target's rendering options" begin
        sm, (id,) = build(
            nothing;
            target=SolidModelTarget(
                tech;
                levelwise_layers=[:chip_outline],
                substrate_layers=[:chip_outline],
                component_fragment=:near
            )
        )
        @test length(shared(sm, id)) == 1
    end

    @test_throws ArgumentError build(:sideways)
end

@testitem "SolidModelComponent placed in several nodes" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent, Spacer, component, nodes
    import DeviceLayout.SolidModels: gmsh, dimtags, hasgroup
    using DeviceLayout: SemanticMeta, GDSMeta, Point

    # A connector-like part as .xao with its own groups: a 10 μm cube "body" and its top
    # face "pin".
    _tmp = SolidModel("smcn_author"; overwrite=true)
    gmsh.model.set_current("smcn_author")
    b = gmsh.model.occ.addBox(-5, -5, 0, 10, 10, 10)
    gmsh.model.occ.synchronize()
    _tmp["body"] = [(3, b)]
    _tmp["pin"] =
        [(2, t) for (_, t) in gmsh.model.getEntitiesInBoundingBox(-6, -6, 9, 6, 6, 11, 2)]
    xao = joinpath(tdir, "smcn_connector.xao")
    DeviceLayout.save(xao, _tmp)
    gmsh.model.remove()

    # The same component in three nodes: at both ends of one spacer and at the far end of a
    # second spacer attached to the first.
    reset_uniquename!()
    conn = SolidModelComponent(xao, SemanticMeta(:conn); name="conn")
    g = SchematicGraph("smcn")
    sp1 = add_node!(g, Spacer(; p1=Point(100μm, 0μm)))
    sp2 = fuse!(g, sp1 => :p1_east, Spacer(; p1=Point(100μm, 0μm)) => :p0_west)
    ids = [
        fuse!(g, sp1 => :p0_west, conn => :east).id,
        fuse!(g, sp1 => :p1_east, conn => :west).id,
        fuse!(g, sp2 => :p1_east, conn => :west).id
    ]
    # A trace at z = 0 running under all three cubes, so the cubes have a neighbour to be
    # made conformal with.
    trace = Path(; metadata=SemanticMeta(:metal))
    straight!(trace, 200μm, Paths.Trace(4μm))
    fuse!(g, sp1 => :p0_west, trace => :p0)
    sch = plan(g; log_dir=nothing)
    check!(sch)
    tech = ProcessTechnology(
        (; conn=GDSMeta(), metal=GDSMeta(1)),
        (; height=(; conn=0μm, metal=0μm))
    )
    sm = SolidModel("smcn"; overwrite=true)
    render!(sm, sch, SolidModelTarget(tech))

    @test allunique(ids)
    # The three instances share a file, so one operation imports them all.
    ops = SchematicDrivenLayout.component_solidmodel_ops(sch, SolidModelTarget(tech))
    @test length(ops.postrender) == 1
    for id in ids
        # One solid named after the node, and the file's groups prefixed with the node id.
        @test hasgroup(sm, id, 3)
        @test length(dimtags(sm[id, 3])) == 1
        @test hasgroup(sm, "$(id)_body", 3)
        @test hasgroup(sm, "$(id)_pin", 2)
        @test length(dimtags(sm["$(id)_pin", 2])) == 1
        @test dimtags(sm["$(id)_body", 3]) == dimtags(sm[id, 3])
    end
    # Each node got its own solid, at its own position.
    vols = [only(dimtags(sm[id, 3])) for id in ids]
    @test allunique(vols)
    xs = [gmsh.model.occ.getCenterOfMass(v...)[1] for v in vols]
    @test sort(round.(xs)) == [0.0, 100.0, 200.0]   # the cube is centred on its hook point

    # Inside a composite, the node id is prefixed with the parent's id, so two instances of
    # the same composite still give distinct groups.
    reset_uniquename!()
    inner = SchematicGraph("inner")
    sp = add_node!(inner, Spacer(; p1=Point(10μm, 0μm)))
    fuse!(inner, sp => :p1_east, conn => :west)
    comp = BasicCompositeComponent(inner)
    gc = SchematicGraph("smcn_composite")
    s0 = add_node!(gc, Spacer(; p1=Point(100μm, 0μm)))
    parents = [
        fuse!(gc, s0 => :p0_west, comp => :_1_p0_west).id,
        fuse!(gc, s0 => :p1_east, comp => :_1_p0_west).id
    ]
    schc = plan(gc; log_dir=nothing)
    check!(schc)
    smc = SolidModel("smcn_composite"; overwrite=true)
    render!(smc, schc, SolidModelTarget(tech))
    child = only(n.id for n in nodes(inner) if component(n) isa SolidModelComponent)
    cids = ["$(p).$(child)" for p in parents]
    @test allunique(cids)
    for id in cids
        @test hasgroup(smc, id, 3)
        @test hasgroup(smc, "$(id)_body", 3)
    end
    cvols = [only(dimtags(smc[id, 3])) for id in cids]
    @test allunique(cvols)

    # Instances at different scales need their own read; `:near` fragments every instance
    # of a batch in its one `fragment_near!`.
    reset_uniquename!()
    gs = SchematicGraph("smcn_scales")
    s1 = add_node!(gs, Spacer(; p1=Point(100μm, 0μm)))
    scaled = SolidModelComponent(xao, SemanticMeta(:conn); name="conn2", scale=2.0)
    sids = [
        fuse!(gs, s1 => :p0_west, conn => :east).id,
        fuse!(gs, s1 => :p1_east, scaled => :west).id
    ]
    schs = plan(gs; log_dir=nothing)
    check!(schs)
    @test length(
        SchematicDrivenLayout.component_solidmodel_ops(
            schs,
            SolidModelTarget(tech)
        ).postrender
    ) == 2
    near = SchematicDrivenLayout.component_solidmodel_ops(
        sch,
        SolidModelTarget(tech);
        fragment=:near
    )
    @test length(near.post_fragment) == 2      # one batched import, one fragment_near!
    @test last(near.post_fragment)[3] == (ids,)
    smnear = SolidModel("smcn_near"; overwrite=true)
    # The trace overlaps each cube's bottom face, so `fragment_near!` has work to do and
    # does not warn that the region is empty.
    @test_logs min_level = Logging.Warn render!(
        smnear,
        sch,
        SolidModelTarget(tech);
        component_fragment=:near
    )
    @test all(id -> hasgroup(smnear, id, 3) && hasgroup(smnear, "$(id)_pin", 2), ids)
    # Each cube now shares a face with the trace: the fragment split the trace at the cube
    # footprints and reused those pieces as the cubes' bottom faces.
    metal = Set(t for (_, t) in dimtags(smnear["metal", 2]))
    for id in ids
        faces = gmsh.model.getBoundary(dimtags(smnear[id, 3]), false, false, false)
        @test any(abs(t) in metal for (_, t) in faces)
    end
end

@testitem "SolidModelComponent placement: rotation and layer z" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent, Spacer, transformation
    import DeviceLayout.SolidModels: gmsh, dimtags
    import DeviceLayout: SemanticMeta, GDSMeta, Point, rotation, getx, gety

    # ASYMMETRIC CAD: a 40×10×10 μm bar from the origin. Its centroid (20,5,5) is not at the
    # component origin, so a rotation actually moves it — orientation is observable (unlike a
    # centred cube). z-centroid is 5.
    _tmp = SolidModel("smcr_author"; overwrite=true)
    brep = joinpath(tdir, "smcr_bar.brep")
    gmsh.model.add("smcr_auth")
    gmsh.model.occ.addBox(0, 0, 0, 40, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    # Mate so the transform includes a real rotation: component :east hook (dir 0°) onto the
    # spacer's :p1_north hook (at (100,50), dir 90°) → component rotated (hooks point opposite).
    reset_uniquename!()
    g = SchematicGraph("smcr")
    sp = add_node!(g, Spacer(; p1=Point(100μm, 50μm)))
    smc_node = fuse!(
        g,
        sp => :p1_north,
        SolidModelComponent(brep, SemanticMeta(:comp_layer); name="cad") => :east
    )
    sch = plan(g; log_dir=nothing)
    check!(sch)

    # comp_layer sits at a NONZERO height (100 μm) in the process stack → tests meta→layer_z→z.
    tech = ProcessTechnology((; comp_layer=GDSMeta()), (; height=(; comp_layer=100μm)))
    sm = SolidModel("smcr"; overwrite=true)
    @test_nowarn render!(sm, sch, SolidModelTarget(tech))

    trans = transformation(sch, smc_node)
    @test rotation(trans) ≈ -90°

    # The imported solid's centroid must equal the solved transform applied to the CAD centroid
    # (xy) and the CAD z-centroid lifted by the layer height (z). Asymmetric solid ⇒ this fails
    # if the rotation is wrong; nonzero layer height ⇒ this fails if the z-lift is wrong.
    exp_xy = trans(Point(20μm, 5μm))
    grp = only(
        filter(
            n -> startswith(n, "cad"),
            collect(keys(SchematicDrivenLayout.SolidModels.dimgroupdict(sm, 3)))
        )
    )
    c = gmsh.model.occ.getCenterOfMass(dimtags(sm[grp, 3])[1]...)
    @test c[1] ≈ ustrip(μm, getx(exp_xy)) atol = 1e-6
    @test c[2] ≈ ustrip(μm, gety(exp_xy)) atol = 1e-6
    @test c[3] ≈ 105.0 atol = 1e-6                 # CAD z-centroid (5) + layer_z (100 μm)

    gmsh.model.set_current("smcr")
    gmsh.model.mesh.generate(3)
    _, et, _ = gmsh.model.mesh.getElements(3)
    @test sum(length, et) > 0
end

@testitem "SolidModelComponent honours user-supplied hooks" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent, Spacer, transformation
    import DeviceLayout.SolidModels: gmsh, dimtags
    import DeviceLayout: SemanticMeta, GDSMeta, Point, PointHook, rotation

    # Use a centred cube so its centroid tracks the component origin.
    _tmp = SolidModel("smch_author"; overwrite=true)
    brep = joinpath(tdir, "smch_cube.brep")
    gmsh.model.add("smch_auth")
    gmsh.model.occ.addBox(-5, -5, -5, 10, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    # Place the mate hook 10 μm away from the CAD origin, pointing west.
    reset_uniquename!()
    g = SchematicGraph("smch")
    sp = add_node!(g, Spacer(; p1=Point(100μm, 50μm)))
    smc = SolidModelComponent(
        brep,
        SemanticMeta(:chip_outline);
        name="cad",
        hooks=(; mount=PointHook(10μm, 0μm, 180°))
    )
    smc_node = fuse!(g, sp => :p1_east, smc => :mount)
    sch = plan(g; log_dir=nothing)
    check!(sch)

    tech = ProcessTechnology((; chip_outline=GDSMeta()), (;))
    sm = SolidModel("smch"; overwrite=true)
    @test_nowarn render!(sm, sch, SolidModelTarget(tech))

    trans = transformation(sch, smc_node)
    @test rotation(trans) ≈ 0° # West-to-east mating requires no rotation.
    # Mating (10,0) to (100,50) places the CAD origin, and therefore its centroid, at (90,50).
    grp = only(
        filter(
            n -> startswith(n, "cad"),
            collect(keys(SchematicDrivenLayout.SolidModels.dimgroupdict(sm, 3)))
        )
    )
    c = gmsh.model.occ.getCenterOfMass(dimtags(sm[grp, 3])[1]...)
    @test c[1] ≈ 90.0 atol = 1e-6
    @test c[2] ≈ 50.0 atol = 1e-6
end

@testitem "SolidModelComponent hook-mated, conformal in vacuum, exclusive material" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent, Spacer, find_components
    import DeviceLayout.SolidModels: gmsh, dimtags, apply_precedence
    import DeviceLayout: SemanticMeta, GDSMeta, Point

    _tmp = SolidModel("smcv_author"; overwrite=true)
    brep = joinpath(tdir, "smcv_cube.brep")
    gmsh.model.add("smcv_auth")
    gmsh.model.occ.addBox(-20, -20, -20, 40, 40, 40)
    gmsh.model.occ.synchronize()
    gmsh.write(brep)
    gmsh.model.remove()

    tech = ProcessTechnology(
        (; vacuum=GDSMeta(), cad=GDSMeta(2)),
        (; height=(; vacuum=-50μm, cad=0μm), thickness=(; vacuum=100μm))
    )
    function planned()
        reset_uniquename!()
        g = SchematicGraph("smcv")
        sp = add_node!(g, Spacer(; p1=Point(10μm, 0μm)))
        fuse!(
            g,
            sp => :p1_east,
            SolidModelComponent(brep, SemanticMeta(:cad); name="cad") => :west
        )
        sch = plan(g; log_dir=nothing)
        check!(sch)
        render!(
            sch.coordinate_system,
            centered(Rectangle(100μm, 100μm)),
            SemanticMeta(:vacuum)
        )
        check!(sch)
        return sch, sch.graph[only(find_components(SolidModelComponent, sch))].id
    end
    precedence(cad_group) = apply_precedence([(cad_group, 3), ("vacuum_extrusion", 3)])

    # `dimtags` queries gmsh's current model, so each check runs right after its render.
    function check_model(sm, cad_group)
        gmsh.model.set_current(SolidModels.name(sm))
        vol(g) = sum(gmsh.model.occ.getMass(d, t) for (d, t) in dimtags(sm[g, 3]))
        faceset(g) = Set(
            abs(t) for
            (d, t) in gmsh.model.getBoundary(dimtags(sm[g, 3]), false, false, false)
        )
        vtags(g) = Set((d, t) for (d, t) in dimtags(sm[g, 3]))

        @testset "pose" begin
            c = gmsh.model.occ.getCenterOfMass(dimtags(sm[cad_group, 3])[1]...)
            @test c[1] ≈ 10.0 atol = 1e-6
            @test c[2] ≈ 0.0 atol = 1e-6
            @test c[3] ≈ 0.0 atol = 1e-6
        end
        @testset "conformal + exclusive material" begin
            @test !isempty(intersect(faceset(cad_group), faceset("vacuum_extrusion")))
            @test isempty(intersect(vtags(cad_group), vtags("vacuum_extrusion")))
            @test vol(cad_group) ≈ 64000.0 atol = 1e-3
            @test vol("vacuum_extrusion") ≈ 1e6 - 64000.0 atol = 1e-3
        end
        @testset "meshes" begin
            gmsh.model.mesh.generate(3)
            _, et, _ = gmsh.model.mesh.getElements(3)
            @test sum(length, et) > 0
        end
    end

    @testset "global fragment, precedence from the target" begin
        sch, cad_group = planned()
        target = SolidModelTarget(tech; post_fragment_ops=precedence(cad_group))
        sm = SolidModel("smcv"; overwrite=true)
        @test_nowarn render!(sm, sch, target)
        check_model(sm, cad_group)
    end

    @testset "near fragment, precedence from the call" begin
        # The import and `fragment_near!` are themselves post-fragment operations, so this
        # fails if the user's operations replace the component's instead of following them.
        sch, cad_group = planned()
        sm = SolidModel("smcv_near"; overwrite=true)
        @test_nowarn render!(
            sm,
            sch,
            SolidModelTarget(tech);
            component_fragment=:near,
            post_fragment_ops=precedence(cad_group)
        )
        check_model(sm, cad_group)
    end
end

@testitem "import_solid! rejects a file with no entities" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    import DeviceLayout.SolidModels: import_solid!
    # OCC reads these without an error but imports nothing.
    for (fname, contents) in (("empty.brep", ""), ("garbage.brep", "not a brep\n"))
        f = joinpath(tdir, fname)
        write(f, contents)
        sm = SolidModel("isnone"; overwrite=true)
        # OCC's BREP reader complains about the missing header on stdout.
        @test_throws ArgumentError redirect_stdout(() -> import_solid!(sm, f), devnull)
    end
end

@testitem "import_solid! rejects a model with stale groups (#391)" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using DeviceLayout.SolidModels
    import DeviceLayout.SolidModels:
        import_solid!, dimtags, dimgroupdict, gmsh, hasgroup, remove_group!, translate!
    occ = gmsh.model.occ

    # A file whose first group gets the lowest 2D tag gmsh hands out, (2, 1): the same tag as
    # the destination's first group below.
    gmsh.model.add("stale_author")
    s1 = occ.addRectangle(0, 0, 50, 0.5, 0.5)
    s2 = occ.addRectangle(2, 0, 50, 0.5, 0.5)
    occ.synchronize()
    gmsh.model.addPhysicalGroup(2, [s1], -1, "b1")
    gmsh.model.addPhysicalGroup(2, [s2], -1, "b2")
    xao = joinpath(tdir, "stale_squares.xao")
    gmsh.write(xao)
    brep = joinpath(tdir, "stale_squares.brep")
    gmsh.write(brep)
    gmsh.model.remove()

    # Two unit boxes with groups "top" (the top face of the first, tag (2, 1)), "vac" (the
    # first box) and "sol" (the second).
    topface(b, z) = [
        (2, abs(f[2])) for f in gmsh.model.getBoundary([(3, b)], false, false, false) if
        occ.getCenterOfMass(2, abs(f[2]))[3] ≈ z
    ]
    function boxes(nm)
        sm = SolidModel(nm; overwrite=true)
        b1 = occ.addBox(0, 0, 0, 1, 1, 1)
        b2 = occ.addBox(2, 0, 0, 1, 1, 1)
        occ.synchronize()
        sm["top"] = topface(b1, 1)
        sm["vac"] = [(3, b1)]
        sm["sol"] = [(3, b2)]
        return sm, b1, b2
    end
    com(pg) = occ.getCenterOfMass(only(dimtags(pg))...)
    groups(sm) = Set((nm, d) for d = 0:3 for nm in keys(dimgroupdict(sm, d)))
    caught(f) =
        try
            f()
            nothing
        catch e
            e
        end

    @testset "a raw OCC transform makes the import throw" begin
        sm, b1, b2 = boxes("stale_xao")
        # gmsh deletes the groups of the moved boxes at the next synchronize. The import used
        # to drop "vac" and "sol" and register the file's "b1" square as "top".
        occ.translate([(3, b1), (3, b2)], 0, 0, 10)
        err = caught(() -> import_solid!(sm, xao; groupname=nothing))
        @test err isa ErrorException
        msg = sprint(showerror, err)
        # Each stale group is named; the order and separators are not part of the test.
        @test all(occursin(msg), ["\"sol\" (dim 3)", "\"top\" (dim 2)", "\"vac\" (dim 3)"])
        @test occursin("gmsh.model.occ", msg)
        @test occursin("sm[name] = dimtags", msg)
        # Nothing was read and the dictionary is untouched.
        @test groups(sm) == Set([("top", 2), ("vac", 3), ("sol", 3)])
        @test length(gmsh.model.getEntities(3)) == 2

        # Re-registering the moved entities clears the error, and every group is right.
        sm["vac"] = [(3, b1)]
        sm["sol"] = [(3, b2)]
        sm["top"] = topface(b1, 11)
        import_solid!(sm, xao; groupname=nothing)
        @test com(sm["top", 2])[3] ≈ 11
        @test com(sm["vac", 3])[3] ≈ 10.5
        @test com(sm["b1", 2])[1] ≈ 0.25 && com(sm["b1", 2])[3] ≈ 50
        @test com(sm["b2", 2])[1] ≈ 2.25
    end

    @testset "BREP imports are checked too" begin
        sm, b1, b2 = boxes("stale_brep")
        occ.translate([(3, b2)], 0, 0, 10)
        occ.synchronize()
        before = gmsh.model.getEntities()
        # Placed copies are checked at the synchronize that places them, and removed again.
        places = [ScaledIsometry(Point(x, 0μm), 0°, false, 1.0) for x in (0μm, 5μm)]
        err = caught(() -> import_solid!(sm, brep, places; groupname="sq"))
        @test err isa ErrorException
        @test occursin("\"sol\" (dim 3)", sprint(showerror, err))
        @test gmsh.model.getEntities() == before
        @test !hasgroup(sm, "sq", 2)
        # The failed import records nothing, so trying again throws again.
        @test caught(() -> import_solid!(sm, brep; groupname="sq")) isa ErrorException
        @test caught(() -> import_solid!(sm, xao; groupname=nothing)) isa ErrorException
        # Dropping the stale group also clears the error.
        remove_group!(sm, "sol", 3; remove_entities=false)
        import_solid!(sm, brep; groupname="sq")
        @test !hasgroup(sm, "sol", 3)
        @test length(dimtags(sm["sq", 2])) == 2
    end

    @testset "translate!(copy=false) and remove_group! leave no stale groups" begin
        sm, b1, b2 = boxes("stale_inplace")
        # Groups that hold the moved box together with another, and faces of both.
        sm["both"] = [(3, b1), (3, b2)]
        sm["tops"] = [topface(b1, 1); topface(b2, 1)]
        # The boxes share nothing, so nothing is left behind and there is no warning.
        @test (@test_logs min_level = Logging.Warn translate!(
            sm,
            "vac",
            0μm,
            0μm,
            10μm,
            3;
            copy=false
        )) == [(3, b1)]
        @test groups(sm) ==
              Set([("top", 2), ("vac", 3), ("sol", 3), ("both", 3), ("tops", 2)])
        @test com(sm["vac", 3])[3] ≈ 10.5
        @test com(sm["top", 2])[3] ≈ 11         # followed its face to a new tag
        @test Set(dimtags(sm["both", 3])) == Set([(3, b1), (3, b2)])
        @test sort([occ.getCenterOfMass(dt...)[3] for dt in dimtags(sm["tops", 2])]) ≈ [1, 11]
        @test only(dimtags(sm["top", 2])) in [
            (2, abs(t)) for (_, t) in gmsh.model.getBoundary([(3, b1)], false, false, false)
        ]
        import_solid!(sm, xao; groupname=nothing)

        # Removing the box removes its faces: "top" is emptied and stays listed with no
        # members, while "tops" and "both" keep their members on the other box.
        remove_group!(sm, "vac", 3)
        @test groups(sm) ==
              Set([("top", 2), ("sol", 3), ("both", 3), ("tops", 2), ("b1", 2), ("b2", 2)])
        @test isempty(dimtags(sm["top", 2]))
        @test dimtags(sm["both", 3]) == [(3, b2)]
        @test length(dimtags(sm["tops", 2])) == 1
        import_solid!(sm, brep; groupname="sq")
        @test length(dimtags(sm["sq", 2])) == 2
    end

    @testset "translate!(copy=false) leaves a shared boundary with the entity that stays" begin
        # Bounding-box centers, which are defined for every entity of the model.
        function center(dt)
            x = gmsh.model.getBoundingBox(dt...)
            return ((x[1] + x[4]) / 2, (x[2] + x[5]) / 2, (x[3] + x[6]) / 2)
        end
        bounds(dt) = [
            (Int32(dt[1] - 1), Int32(abs(t))) for
            (_, t) in gmsh.model.getBoundary([dt], false, false, false)
        ]
        # Two shapes of dimension `dim` that touch at x = 1, fragmented so that they share
        # the entity between them. `a` is moved and `b` stays.
        function touching(nm, dim)
            sm = SolidModel(nm; overwrite=true)
            add(x) =
                dim == 3 ? occ.addBox(x, 0, 0, 1, 1, 1) : occ.addRectangle(x, 0, 0, 1, 1)
            out, _ = occ.fragment([(dim, add(0))], [(dim, add(1))])
            occ.synchronize()
            parts = filter(dt -> dt[1] == dim, out)
            a = only(filter(dt -> center(dt)[1] ≈ 0.5, parts))
            b = only(filter(dt -> center(dt)[1] ≈ 1.5, parts))
            shared = only(intersect(bounds(a), bounds(b)))
            sm["a"] = [a]
            sm["b"] = [b]
            sm["a_bounds"] = bounds(a)
            sm["b_bounds"] = bounds(b)
            sm["shared"] = [shared]
            sm["shared_bounds"] = bounds(shared)
            return sm, a, b, shared
        end
        for dim in (3, 2)
            sm, a, b, shared = touching("stale_shared_$dim", dim)
            b_bounds, shared_bounds = bounds(b), bounds(shared)
            # The move warns that the shared entities stay behind, naming their groups.
            moved_to =
                @test_logs (:warn, r"shared with entities that are not moved.*\"shared\"") translate!(
                    sm,
                    "a",
                    0μm,
                    5μm,
                    0μm,
                    dim;
                    copy=false
                )
            @test moved_to == [a]
            @test center(a)[2] ≈ 5.5
            # Groups on `b` and on the shared entity are as they were, on unmoved entities.
            @test bounds(b) == b_bounds
            @test Set(dimtags(sm["b", dim])) == Set([b])
            @test Set(dimtags(sm["b_bounds", dim - 1])) == Set(b_bounds)
            @test dimtags(sm["shared", dim - 1]) == [shared]
            @test center(shared)[2] ≈ 0.5
            @test Set(dimtags(sm["shared_bounds", dim - 2])) == Set(shared_bounds)
            # `a` and the rest of its boundary followed the move. Its copy of the shared
            # entity is new and in no group.
            @test dimtags(sm["a", dim]) == [a]
            moved = setdiff(dimtags(sm["a_bounds", dim - 1]), [shared])
            @test length(moved) == length(b_bounds) - 1
            @test moved ⊆ bounds(a)
            @test all(center(dt)[2] >= 5 for dt in moved)   # `a` now spans y in [5, 6]
            # The stale-group check passes after the move.
            import_solid!(sm, brep; groupname="sq")
        end

        # A box filling a cavity of a larger one shares its whole boundary. Its edges and
        # points have only its own faces as parents, but those faces stay, so they stay too.
        sm = SolidModel("stale_enclosed"; overwrite=true)
        out, _ = occ.fragment(
            [(3, occ.addBox(0, 0, 0, 3, 3, 3))],
            [(3, occ.addBox(1, 1, 1, 1, 1, 1))]
        )
        occ.synchronize()
        a = only(dt for dt in out if dt[1] == 3 && occ.getMass(dt...) ≈ 1)
        b = only(dt for dt in out if dt[1] == 3 && occ.getMass(dt...) ≈ 26)
        cavity = SolidModels._boundary_closure([a])[2:end]
        sm["a"] = [a]
        for (d, nm) in ((2, "cavity_faces"), (1, "cavity_edges"), (0, "cavity_points"))
            sm[nm] = filter(dt -> dt[1] == d, cavity)
        end
        @test_logs (:warn, r"26 boundary entities.*\"cavity_points\"") translate!(
            sm,
            "a",
            0μm,
            0μm,
            10μm,
            3;
            copy=false
        )
        @test center(a)[3] ≈ 11.5
        on_b = Set(SolidModels._boundary_closure([b]))
        for (d, nm, n) in
            ((2, "cavity_faces", 6), (1, "cavity_edges", 12), (0, "cavity_points", 8))
            members = dimtags(sm[nm, d])
            @test length(members) == n
            @test Set(members) == Set(filter(dt -> dt[1] == d, cavity))
            @test all(in(on_b), members)
            @test all(center(dt)[3] < 3 for dt in members)
        end

        # An entity that bounds one that stays cannot be moved in place; nothing changes.
        sm, a, b, shared = touching("stale_bounding", 3)
        before = gmsh.model.getEntities()
        @test_throws "pass `copy=true`" translate!(
            sm,
            "shared",
            0μm,
            5μm,
            0μm,
            2;
            copy=false
        )
        # The error does not depend on the shift.
        @test_throws ArgumentError translate!(sm, "shared", 0μm, 0μm, 0μm, 2; copy=false)
        @test gmsh.model.getEntities() == before
        @test dimtags(sm["shared", 2]) == [shared]

        # A zero shift moves nothing, so no entity is retagged.
        @test translate!(sm, "a", 0μm, 0μm, 0μm, 3; copy=false) == [a]
        @test gmsh.model.getEntities() == before
        @test dimtags(sm["a", 3]) == [a]
    end

    @testset "every raw OCC operation named in the error is caught" begin
        ops = [
            dt -> occ.rotate(dt, 0, 0, 0, 1, 0, 0, π),
            dt -> occ.mirror(dt, 0, 1, 0, 0),
            dt -> occ.dilate(dt, 0, 0, 0, 2, 2, 2),
            dt -> occ.affineTransform(dt, [1.0, 0, 0, 5, 0, 1, 0, 0, 0, 0, 1, 0]),
            dt -> occ.remove(dt, true)
        ]
        for (i, op) in enumerate(ops)
            sm, b1, b2 = boxes("stale_op_$i")
            op([(3, b2)])
            err = caught(() -> import_solid!(sm, xao; groupname=nothing))
            @test err isa ErrorException
            @test occursin("\"sol\" (dim 3)", sprint(showerror, err))
        end
    end

    @testset "groups kept through the API pass the check" begin
        sm, b1, b2 = boxes("stale_api")
        # Booleans and copying translations keep every listed group in gmsh.
        sm["cut"] = SolidModels.difference_geom!(sm, "vac", "sol", 3, 3)
        sm["moved"] = translate!(sm, "sol", 0μm, 0μm, 10μm, 3; copy=true)
        import_solid!(sm, xao; groupname=nothing)
        import_solid!(sm, brep; groupname="sq")
        @test com(sm["b1", 2])[1] ≈ 0.25
        @test com(sm["moved", 3])[3] ≈ 10.5
        @test com(sm["top", 2])[3] ≈ 1
        @test length(dimtags(sm["sq", 2])) == 2
    end

    @testset "a group that loses some of its entities is caught" begin
        # A raw move of an ungrouped box takes its face out of a group that also holds a
        # face of another box, so the group survives with one member. With or without a raw
        # synchronize after the move, the import compares with the record from before it.
        for raw_sync in (true, false)
            sm = SolidModel("stale_partial"; overwrite=true)
            a = occ.addBox(0, 0, 0, 1, 1, 1)
            b = occ.addBox(3, 0, 0, 1, 1, 1)
            occ.synchronize()
            sm["b"] = [(3, b)]
            sm["two_faces"] = [topface(a, 1); topface(b, 1)]
            occ.translate([(3, a)], 0, 0, 5)
            raw_sync && occ.synchronize()
            err = caught(() -> import_solid!(sm, xao; groupname=nothing))
            @test err isa ErrorException
            msg = sprint(showerror, err)
            @test occursin("\"two_faces\" (dim 2) lost entities", msg)
            @test !occursin("\"b\"", msg)
            @test length(dimtags(sm["two_faces", 2])) == 1
            sm["two_faces"] = [topface(a, 6); topface(b, 1)]
            import_solid!(sm, xao; groupname=nothing)
            @test length(dimtags(sm["two_faces", 2])) == 2
        end
    end

    @testset "entities removed through the API are not lost entities" begin
        sm, b1, b2 = boxes("stale_consumed")
        sm["both"] = [(3, b1), (3, b2)]
        sm["faces"] = [topface(b1, 1); topface(b2, 1)]
        # The cut consumes `b1`, which "both" also held, and `remove_group!` removes `b2`
        # with its faces, one of which "faces" held.
        SolidModels.difference_geom!(sm, "vac", "sol", 3, 3; remove_object=true)
        remove_group!(sm, "sol", 3)
        import_solid!(sm, xao; groupname=nothing)
        @test hasgroup(sm, "b1", 2)
    end

    @testset "groups a boolean consumes don't block an import" begin
        # The cut consumes the tool group and a third group holding the same entities. They
        # stay listed, empty, and the import doesn't call them stale.
        sm = SolidModel("stale_consumed_tool"; overwrite=true)
        big = occ.addRectangle(0, 0, 0, 10, 10)
        small = occ.addRectangle(2, 2, 0, 2, 2)
        occ.synchronize()
        sm["a"] = [(2, big)]
        sm["b"] = [(2, small)]
        sm["also_b"] = [(2, small)]
        SolidModels.difference_geom!(sm, "a", "b", 2, 2; remove_tool=true)
        @test isempty(dimtags(sm["b", 2])) && isempty(dimtags(sm["also_b", 2]))
        import_solid!(sm, xao; groupname=nothing)
        @test hasgroup(sm, "a", 2) && hasgroup(sm, "b1", 2)

        # The same in `render!`, with the import as a post-fragment operation.
        cs = CoordinateSystem("consumed", nm)
        place!(cs, Rectangle(100μm, 100μm), SemanticMeta(:a))
        place!(cs, Rectangle(20μm, 20μm) + Point(10μm, 10μm), SemanticMeta(:b))
        sm = SolidModel("stale_consumed_render"; overwrite=true)
        render!(
            sm,
            cs;
            postrender_ops=[(
                "c",
                SolidModels.difference_geom!,
                ("a", "b", 2, 2),
                :remove_tool => true
            )],
            post_fragment_ops=[("part", import_solid!, (xao,), :groupname => nothing)]
        )
        @test hasgroup(sm, "c", 2) && hasgroup(sm, "b1", 2)
    end

    @testset "a consumed group's name doesn't pass to a file group with its tag" begin
        # "b" holds the 2D tag (2, 1), as the file's "b1" does, and the cut consumes it.
        sm = SolidModel("stale_consumed_name"; overwrite=true)
        small = occ.addRectangle(2, 2, 0, 2, 2)
        big = occ.addRectangle(0, 0, 0, 10, 10)
        occ.synchronize()
        sm["b"] = [(2, small)]
        sm["a"] = [(2, big)]
        @test sm["b", 2].grouptag == 1
        SolidModels.difference_geom!(sm, "a", "b", 2, 2; remove_tool=true)
        import_solid!(sm, xao; groupname=nothing)
        @test length(dimtags(sm["b1", 2])) == 1
        @test com(sm["b1", 2])[3] ≈ 50
        @test !hasgroup(sm, "b", 2) || isempty(dimtags(sm["b", 2]))
        @test Set(
            gmsh.model.getPhysicalName(d, t) for (d, t) in gmsh.model.getPhysicalGroups()
        ) == Set(["a", "b1", "b2"])
    end
end

@testitem "SolidModelComponent on an ignored layer is skipped" setup =
    [CommonTestSetup, QuietGmshSetup] begin
    using .SchematicDrivenLayout
    import DeviceLayout.SchematicDrivenLayout: SolidModelComponent
    import DeviceLayout.SolidModels: gmsh, hasgroup
    using DeviceLayout: SemanticMeta, GDSMeta

    @test !(:SolidModelComponent in names(SchematicDrivenLayout))   # not exported

    gmsh.model.add("smci_author")
    gmsh.model.occ.addBox(-20, -20, 0, 40, 40, 40)
    gmsh.model.occ.synchronize()
    brep = joinpath(tdir, "smci_cube.brep")
    gmsh.write(brep)
    gmsh.model.remove()

    tech = ProcessTechnology(
        (; cad=GDSMeta(), kept=GDSMeta(1)),
        (; height=(; cad=0μm, kept=0μm))
    )
    for (meta, target, kept) in (
        (SemanticMeta(:cad), SolidModelTarget(tech; ignored_layers=[:cad]), false),
        (DeviceLayout.NORENDER_META, SolidModelTarget(tech), false),
        (SemanticMeta(:kept), SolidModelTarget(tech; ignored_layers=[:cad]), true)
    )
        reset_uniquename!()
        g = SchematicGraph("smci")
        id = add_node!(g, SolidModelComponent(brep, meta; name="cad")).id
        sch = plan(g; log_dir=nothing)
        check!(sch)
        sm = SolidModel("smci"; overwrite=true)
        render!(sm, sch, target)
        @test hasgroup(sm, id, 3) == kept
    end
end
