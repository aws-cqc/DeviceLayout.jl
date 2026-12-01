@testsnippet SubstructuringSetup begin
    using .SchematicDrivenLayout
    import .SchematicDrivenLayout: with_region, write_design_record, DesignRecord
    import DeviceLayout.SolidModels:
        gmsh,
        dimtags,
        SubstructuringRegion,
        region_group,
        interface_faces,
        substructuring_cost

    # A chip of 1000 μm × 600 μm, its substrate 200 μm below its surface and its vacuum
    # 300 μm above, and a metal strip 20 μm wide along x through its middle.
    tech = ProcessTechnology(
        (; sim=GDSMeta(1), chip=GDSMeta(2), metal=GDSMeta(3)),
        (; height=(; sim=-200μm), thickness=(; sim=500μm, chip=200μm))
    )
    target = SolidModelTarget(
        tech;
        bounding_layers=[:sim],
        substrate_layers=[:chip],
        postrender_ops=[
            ("substrate", SolidModels.union_geom!, ("chip_extrusion", 3)),
            ("vacuum", SolidModels.difference_geom!, ("sim_extrusion", "substrate", 3, 3))
        ],
        retained_physical_groups=[
            ("substrate", 3),
            ("vacuum", 3),
            ("metal", 2),
            ("exterior_boundary", 2)
        ]
    )
    function strip_schematic(logger)
        g = SchematicGraph("strip")
        sch = with_logger(() -> plan(g; log_dir=nothing), logger)
        area = centered(Rectangle(1000μm, 600μm))
        render!(sch.coordinate_system, area, SemanticMeta(:sim))
        render!(sch.coordinate_system, area, SemanticMeta(:chip))
        render!(
            sch.coordinate_system,
            centered(Rectangle(1000μm, 20μm)),
            SemanticMeta(:metal)
        )
        check!(sch)
        return sch
    end
    # Render with `region` split off, failing on any warning (such as overlapping groups).
    function render_with_region(region; modelname="substructuring")
        sm = SolidModel(modelname; overwrite=true)
        sch = strip_schematic(TestLogger())
        render!(sm, sch, with_region(target, region); strict=:warn)
        return sm, sch
    end
    measure(sm, groupname, dim) =
        sum(gmsh.model.occ.getMass(dim, t) for (_, t) in dimtags(sm[groupname, dim]))
end

@testitem "Substructuring region" setup =
    [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    @test_throws "zmin < zmax" SubstructuringRegion(Rectangle(1μm, 1μm), (1μm, 0μm))
    @test_throws "is empty" SubstructuringRegion(
        Rectangle(1μm, 1μm),
        (0μm, 1μm);
        margin=-1μm
    )
    @test_throws "without '/'" SubstructuringRegion(
        Rectangle(1μm, 1μm),
        (0μm, 1μm);
        name="a/b"
    )
    r = SubstructuringRegion(
        centered(Rectangle(200μm, 200μm)),
        (-100μm, 100μm);
        margin=10μm
    )
    @test r.box == (-110.0, -110.0, -100.0, 110.0, 110.0, 100.0)
    @test region_group(r, "metal") == "region/metal"
    # Lengths without units are in μm
    @test SubstructuringRegion(centered(Rectangle(200.0, 200.0)), (-100, 100)).box ==
          (-100.0, -100.0, -100.0, 100.0, 100.0, 100.0)
end

@testitem "with_region splits the groups by the region" setup =
    [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    @testset "a region inside the chip" begin
        region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))
        sm, _ = render_with_region(region)
        # Each group's part inside the box is the region's, the rest keeps the name.
        @test measure(sm, "region/substrate", 3) ≈ 200 * 200 * 100
        @test measure(sm, "region/vacuum", 3) ≈ 200 * 200 * 100
        @test measure(sm, "substrate", 3) ≈ 1000 * 600 * 200 - 200 * 200 * 100
        @test measure(sm, "vacuum", 3) ≈ 1000 * 600 * 300 - 200 * 200 * 100
        @test measure(sm, "region/metal", 2) ≈ 200 * 20
        @test measure(sm, "metal", 2) ≈ 800 * 20
        @test !SolidModels.hasgroup(sm, "region/exterior_boundary", 2)
        @test !SolidModels.hasgroup(sm, "_region_box", 3)
        # Γ: the box's faces, its sides split by the chip's surface.
        faces = interface_faces(sm, region)
        @test length(faces) == 10
        @test sum(f -> gmsh.model.occ.getMass(f...), faces) ≈ 6 * 200 * 200
    end

    @testset "a region reaching the top of the domain" begin
        region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 300μm))
        sm, _ = render_with_region(region)
        # The box's top is the region's part of the exterior boundary, not Γ.
        @test measure(sm, "region/exterior_boundary", 2) ≈ 200 * 200
        @test measure(sm, "exterior_boundary", 2) ≈
              2 * (1000 * 600 + 1000 * 500 + 600 * 500) - 200 * 200
        faces = interface_faces(sm, region)
        @test length(faces) == 9
        @test sum(f -> gmsh.model.occ.getMass(f...), faces) ≈ 200 * 200 + 4 * 200 * 400
    end

    @testset "the target is not modified" begin
        region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))
        retained = copy(target.retained_physical_groups)
        ops = copy(target.postrenderer)
        t = with_region(target, region)
        @test target.retained_physical_groups == retained
        @test target.rendering_options.retained_physical_groups == retained
        @test target.postrenderer == ops
        @test ("region/metal", 2) in t.rendering_options.retained_physical_groups
        @test t.retained_physical_groups === t.rendering_options.retained_physical_groups
    end
end

@testitem "substructuring_cost counts Γ's mesh" setup =
    [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    region = SubstructuringRegion(
        centered(Rectangle(200μm, 200μm)),
        (-100μm, 100μm);
        interface_meshsize=25μm
    )
    sm, _ = render_with_region(region)
    cost = substructuring_cost(sm, region)
    @test cost.faces == 10
    @test cost.area ≈ 6 * 200 * 200
    @test cost.quadrilaterals == 0
    # Triangles of about 25 μm on 240,000 μm².
    @test 200 < cost.triangles < 2000
    # A closed surface: Euler's formula
    @test cost.vertices - cost.edges + cost.triangles == 2
    @test cost.unknowns == cost.edges
    @test cost.bytes == 16 * cost.unknowns * (cost.unknowns + 1) ÷ 2
    @test substructuring_cost(sm, region; nodal=true).unknowns == cost.vertices
    @test substructuring_cost(sm, region; order=2).unknowns ==
          2 * cost.edges + 2 * cost.triangles
    # Refined once: each triangle in four, each edge in two, and three edges inside each.
    @test substructuring_cost(sm, region; uniform_levels=1).unknowns ==
          2 * cost.edges + 3 * cost.triangles
end

@testitem "Design records" setup = [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))
    sm, sch = render_with_region(region)
    SolidModels.mesh_order(2)
    path = joinpath(tdir, "strip_design.json")
    @test write_design_record(path, sch, sm, target, region) == path
    record = DesignRecord(path)
    @test record.region == region
    @test record.group_tags == SolidModels.physical_group_tags(sm)
    @test record.mesh_order == 2
    @test record.mesh_scale == SolidModels.mesh_scale()
    @test record.technology == Dict(
        "height" => repr((; sim=-200μm)),
        "thickness" => repr((; sim=500μm, chip=200μm))
    )
    @test record.devicelayout_version == string(pkgversion(DeviceLayout))
    # The layout: a GDS layer for each group of 2D entities, by name.
    @test record.layout_layers == Dict("chip" => 1, "metal" => 2, "sim" => 3)
    @test record.layout_file == joinpath(tdir, "strip_design_layout.gds")
    layout = load(record.layout_file)["layout"]
    @test sort(unique(gdslayer.(layout.element_metadata))) == [1, 2, 3]
    SolidModels.mesh_order(1)

    open(joinpath(tdir, "not_a_record.json"), "w") do io
        return write(io, "{\"a\": 1}")
    end
    @test_throws "is not a substructuring design record" DesignRecord(
        joinpath(tdir, "not_a_record.json")
    )
end
