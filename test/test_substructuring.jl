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

    # Γ as Palace writes it: the offline mesh's faces of Γ (triangles or quadrilaterals, of the
    # mesh's order), with `attribute`, the one Palace gives Γ, above those it generates at
    # material interfaces. With `reverse`, every other face is oriented the other way.
    function write_interface(path, sm, region; attribute=42, reverse=false)
        nodes = Dict{Int, Vector{Float64}}()
        elements = Tuple{Int, Vector{Int}}[]
        for f in interface_faces(sm, region)
            types, _, conn = gmsh.model.mesh.getElements(f...)
            for (type, c) in zip(types, conn)
                npe = gmsh.model.mesh.getElementProperties(type)[4]
                for i = 1:npe:length(c)
                    push!(elements, (type, Int.(c[i:(i + npe - 1)])))
                    for n in last(elements[end])
                        nodes[n] = gmsh.model.mesh.getNode(n)[1]
                    end
                end
            end
        end
        if reverse
            elements = map(enumerate(elements)) do (i, (type, e))
                iseven(i) || return (type, e)
                nc = type in (2, 9) ? 3 : 4
                corners, mids, rest =
                    e[1:nc], e[(nc + 1):min(end, 2nc)], e[(2nc + 1):end]
                corners = [corners[1]; Base.reverse(corners[2:nc])]
                isempty(mids) || (mids = [mids[nc]; Base.reverse(mids[1:(nc - 1)])])
                return (type, [corners; mids; rest])
            end
        end
        order = first(elements)[1] in (2, 3) ? 1 : 2
        open(path, "w") do io
            println(io, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat")
            println(io, "\$PalaceInterface\nversion 1\ngeometric_order $order")
            println(io, "order 1\nlength_unit 1e-06\n\$EndPalaceInterface")
            println(io, "\$Nodes\n$(length(nodes))")
            for (n, x) in sort!(collect(nodes))
                println(io, n, " ", join(x, " "))
            end
            println(io, "\$EndNodes\n\$Elements\n$(length(elements))")
            for (i, (type, e)) in enumerate(elements)
                println(io, i, " ", type, " 2 ", attribute, " 1 ", join(e, " "))
            end
            return println(io, "\$EndElements")
        end
        return elements, nodes
    end
    # The elements on the given faces, by their corners, with their other nodes (rounded),
    # in no order: the corner an element starts from, and its orientation, are not the
    # file's.
    function elements_of(faces)
        key(x) = Tuple(round.(Int, x .* 1e6))
        els = Dict{Any, Vector{Any}}()
        for f in faces
            types, _, conn = gmsh.model.mesh.getElements(f...)
            for (type, c) in zip(types, conn)
                npe, nv = gmsh.model.mesh.getElementProperties(type)[[4, 6]]
                for i = 1:npe:length(c)
                    xs = [key(gmsh.model.mesh.getNode(n)[1]) for n in c[i:(i + npe - 1)]]
                    els[Tuple(sort(xs[1:nv]))] = sort(xs[(nv + 1):end])
                end
            end
        end
        return els
    end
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

    @testset "render_conformal! does not split a region" begin
        region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))
        @test_throws "does not split a substructuring region" SolidModels.render_conformal!(
            SolidModel("conformal"; overwrite=true),
            strip_schematic(TestLogger()),
            with_region(target, region)
        )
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
    @test cost.online_bytes == 16 * cost.unknowns^2
    @test substructuring_cost(sm, region; nodal=true).unknowns == cost.vertices
    @test substructuring_cost(sm, region; order=2).unknowns ==
          2 * cost.edges + 2 * cost.triangles
    # Refined once: each triangle in four, each edge in two, and three edges inside each.
    @test substructuring_cost(sm, region; uniform_levels=1).unknowns ==
          2 * cost.edges + 3 * cost.triangles
end

@testitem "Design records" setup = [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    import JSON
    region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))
    sm, sch = render_with_region(region)
    SolidModels.mesh_order(2)
    dir = mktempdir()
    path = joinpath(dir, "strip_design.json")
    @test write_design_record(path, sch, sm, target, region) == path
    # One file, which reads alone elsewhere, as a workflow tool's copy of it does.
    @test readdir(dir) == ["strip_design.json"]
    copied = joinpath(mktempdir(), "record.json")
    cp(path, copied)
    record = DesignRecord(copied)
    @test record.region == region
    @test record.group_tags == SolidModels.physical_group_tags(sm)
    @test record.mesh_order == 2
    @test record.mesh_scale == SolidModels.mesh_scale()
    @test record.technology == Dict(
        "height" => repr((; sim=-200μm)),
        "thickness" => repr((; sim=500μm, chip=200μm))
    )
    @test record.devicelayout_version == string(pkgversion(DeviceLayout))
    # The simulated area, at 200 μm below the chip's surface, is below the region.
    @test record.layout_beside == ["sim"]
    # The target's operations and layer roles, the region's own operations left out.
    @test record.operations == SchematicDrivenLayout._target_operations(target)
    @test record.operations ==
          SchematicDrivenLayout._target_operations(with_region(target, region))
    @test "postrender: \"substrate\", union_geom!, (\"chip_extrusion\", 3)" in
          record.operations
    @test "substrate_layers: [:chip]" in record.operations
    # The layout: a GDS layer for each group of 2D entities, by name, embedded.
    @test record.layout_layers == Dict("chip" => 1, "metal" => 2, "sim" => 3)
    layout = SchematicDrivenLayout._load_layout(record.layout)
    @test sort(unique(gdslayer.(layout.element_metadata))) == [1, 2, 3]
    # A layout that differs from its checksum is told.
    corrupt = JSON.parsefile(path)
    corrupt["layout"]["sha256"] = repeat("0", 64)
    corrupt_path = joinpath(dir, "corrupt.json")
    open(io -> JSON.json(io, corrupt), corrupt_path, "w")
    @test_throws "is corrupt" DesignRecord(corrupt_path)
    # The record of a model rendered without the region
    plain = SolidModel("plain"; overwrite=true)
    render!(plain, sch, target)
    @test_throws "has no group of the substructuring region" write_design_record(
        joinpath(dir, "plain.json"),
        sch,
        plain,
        target,
        region
    )
    SolidModels.mesh_order(1)

    open(joinpath(tdir, "not_a_record.json"), "w") do io
        return write(io, "{\"a\": 1}")
    end
    @test_throws "is not a substructuring design record" DesignRecord(
        joinpath(tdir, "not_a_record.json")
    )
end

@testitem "Redesigns of the region mesh against Γ" setup =
    [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    import DeviceLayout.SolidModels: interface_group, mesh_against_interface!

    gamma_attribute = 42
    # Whether the triangles of the given faces are faces of the mesh's tetrahedra.
    function conforming(faces)
        tetfaces = Set{Any}()
        for (_, t) in gmsh.model.getEntities(3)
            types, _, conn = gmsh.model.mesh.getElements(3, t)
            for (type, c) in zip(types, conn)
                npe = gmsh.model.mesh.getElementProperties(type)[4]
                for i = 1:npe:length(c), f in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
                    push!(tetfaces, Tuple(sort(c[i - 1 .+ collect(f)])))
                end
            end
        end
        return all(faces) do f
            _, _, conn = gmsh.model.mesh.getElements(f...)
            return all(conn) do c
                npe = length(c) ÷ length(gmsh.model.mesh.getElements(f...)[2][1])
                return all(i -> Tuple(sort(c[i:(i + 2)])) in tetfaces, 1:npe:length(c))
            end
        end
    end
    embedded_in_region(sm, groupname) = all(
        in([
            e for v in dimtags(sm["region/vacuum", 3]) for
            e in gmsh.model.mesh.getEmbedded(v...)
        ]),
        dimtags(sm[groupname, 2])
    )

    # A deck floating in the vacuum (as a bridge's), a pad layer that only a redesign has, and
    # a patch on its own layer far from the region, which an operation of the target needs.
    deck_tech = ProcessTechnology(
        (;
            sim=GDSMeta(1),
            chip=GDSMeta(2),
            metal=GDSMeta(3),
            deck=GDSMeta(4),
            pad=GDSMeta(5)
        ),
        (; height=(; sim=-200μm, deck=50μm), thickness=(; sim=500μm, chip=200μm))
    )
    deck_target = SolidModelTarget(
        deck_tech;
        bounding_layers=[:sim],
        substrate_layers=[:chip],
        postrender_ops=[
            ("substrate", SolidModels.union_geom!, ("chip_extrusion", 3)),
            ("vacuum", SolidModels.difference_geom!, ("sim_extrusion", "substrate", 3, 3)),
            ("far", SolidModels.union_geom!, ("far", 2))
        ],
        retained_physical_groups=[
            ("substrate", 3),
            ("vacuum", 3),
            ("metal", 2),
            ("deck", 2),
            ("pad", 2)
        ]
    )
    function chip(; redesign=false)
        sch = strip_schematic(TestLogger())
        cs = sch.coordinate_system
        render!(cs, Rectangle(20μm, 20μm) + Point(400μm, 200μm), SemanticMeta(:far))
        render!(cs, Rectangle(40μm, 40μm) + Point(-60μm, 20μm), SemanticMeta(:deck))
        if redesign
            render!(cs, Rectangle(30μm, 30μm) + Point(40μm, 30μm), SemanticMeta(:metal))
            render!(cs, Rectangle(20μm, 20μm) + Point(40μm, -60μm), SemanticMeta(:pad))
        end
        return sch
    end
    region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))

    for order in (2, 1)
        @testset "geometric order $order" begin
            offline = SolidModel("offline"; overwrite=true)
            SolidModels.mesh_order(order)
            sch = chip()
            render!(offline, sch, with_region(deck_target, region); strict=:warn)
            record_path = joinpath(tdir, "chip_design_$order.json")
            write_design_record(record_path, sch, offline, deck_target, region)
            record = DesignRecord(record_path)
            @test !haskey(record.group_tags, ("region/pad", 2))
            gmsh.model.mesh.generate(3)
            # The deck, in no volume's boundary, is the region's, embedded in its vacuum.
            @test embedded_in_region(offline, "region/deck")
            @test conforming(dimtags(offline["region/deck", 2]))
            interface_path = joinpath(tdir, "environment_interface_$order.msh")
            elements, _ = write_interface(interface_path, offline, region)
            reversed_path = joinpath(tdir, "environment_interface_reversed_$order.msh")
            write_interface(reversed_path, offline, region; reverse=true)
            frozen = elements_of(interface_faces(offline, region))

            redesign(neighborhood) = begin
                sm = SolidModel("redesign"; overwrite=true)
                SolidModels.mesh_order(order)
                render!(
                    sm,
                    chip(redesign=true),
                    with_region(deck_target, record);
                    neighborhood,
                    strict=:warn
                )
                return sm
            end
            if order == 2
                whole, near = redesign(false), redesign(true)
                names(sm) = Set(keys(SolidModels.physical_group_tags(sm)))
                @test names(near) == names(whole)
                @test measure(near, "region/metal", 2) ≈ 200 * 20 + 30 * 30
                for (groupname, dim) in names(near)
                    @test measure(near, groupname, dim) ≈ measure(whole, groupname, dim)
                end
            end
            # Restricted to the region by removing the entities outside it, without Boolean
            # operations: Gmsh warns of no entity removed twice, as the pieces of a cut by
            # the box were.
            verbosity = SolidModels.get_gmsh_number("General.Verbosity")
            gmsh.logger.start()
            SolidModels.set_gmsh_option("General.Verbosity", 2)
            sm = try
                redesign(true)
            finally
                SolidModels.set_gmsh_option("General.Verbosity", verbosity)
            end
            messages = gmsh.logger.get()
            gmsh.logger.stop()
            @test !any(contains("Unknown OpenCASCADE entity"), messages)
            # Restricted to the region, the deck stays embedded in its vacuum.
            @test embedded_in_region(sm, "region/deck")
            result = mesh_against_interface!(sm, record, interface_path)
            @test length(result.faces) == 10
            @test result.triangles == length(elements)
            @test elements_of(dimtags(sm[interface_group(region), 2])) == frozen
            @test conforming(dimtags(sm["region/deck", 2]))
            # The offline groups keep their tags, and the new one is numbered above Γ's.
            tags = SolidModels.physical_group_tags(sm)
            @test tags[(interface_group(region), 2)] == gamma_attribute
            for k in ("region/substrate", "region/vacuum", "region/metal", "region/deck")
                dim = k in ("region/substrate", "region/vacuum") ? 3 : 2
                @test tags[(k, dim)] == record.group_tags[(k, dim)]
            end
            @test tags[("region/pad", 2)] > gamma_attribute

            # The attributes of both sides, for a configuration of the offline model and of the
            # redesign written by one function: those outside the region from the record.
            attrs = SolidModels.substructuring_attributes(sm, record)
            offline_attrs = SolidModels.substructuring_attributes(offline, region)
            offline_tags = SolidModels.physical_group_tags(offline)
            @test attrs.interface == gamma_attribute
            @test isnothing(offline_attrs.interface)
            @test attrs.environment ==
                  offline_attrs.environment ==
                  sort([offline_tags[("substrate", 3)], offline_tags[("vacuum", 3)]])
            @test attrs.region ==
                  offline_attrs.region ==
                  sort([tags[("region/substrate", 3)], tags[("region/vacuum", 3)]])
            @test attrs.groups["metal"] ==
                  offline_attrs.groups["metal"] ==
                  [offline_tags[("metal", 2)], offline_tags[("region/metal", 2)]]
            @test attrs.groups["deck"] == [offline_tags[("region/deck", 2)]]
            @test attrs.groups["pad"] == [tags[("region/pad", 2)]]
            @test !haskey(offline_attrs.groups, "pad")
            @test !haskey(attrs.groups, "interface")

            # Each of Γ's faces is oriented as its CAD face, whatever the file's
            # orientations.
            meshed(path) = begin
                sm = redesign(true)
                mesh_against_interface!(sm, record, path)
                nodes, xyz, _ = gmsh.model.mesh.getNodes()
                return (
                    nodes,
                    xyz,
                    gmsh.model.mesh.getElements(),
                    SolidModels.physical_group_tags(sm)
                )
            end
            @test meshed(reversed_path) == meshed(interface_path)
        end
    end

    @testset "render! checks the redesign against the record first" begin
        record = DesignRecord(joinpath(tdir, "chip_design_2.json"))
        # `neighborhood` is true or false: the region bounds it.
        @test_throws "is `true` or `false`" render!(
            SolidModel("rectangle"; overwrite=true),
            chip(redesign=true),
            with_region(deck_target, record);
            neighborhood=centered(Rectangle(200μm, 200μm))
        )
        sch = chip(redesign=true)
        # A patch outside the region, which the condensed environment does not have.
        render!(
            sch.coordinate_system,
            Rectangle(20μm, 20μm) + Point(-400μm, 200μm),
            SemanticMeta(:metal)
        )
        sm = SolidModel("checked"; overwrite=true)
        SolidModels.mesh_order(2)
        @test_throws r"layer metal differs from the offline design near \(-0\.39 mm, 0\.21 mm\)" render!(
            sm,
            sch,
            with_region(deck_target, record);
            neighborhood=true
        )
        # Before rendering anything
        @test isempty(gmsh.model.getEntities(3))
        render!(
            sm,
            sch,
            with_region(deck_target, record);
            neighborhood=true,
            check_design=false
        )
        @test haskey(SolidModels.physical_group_tags(sm), ("region/vacuum", 3))
    end

    @testset "a mismatch is told by its position" begin
        record = DesignRecord(joinpath(tdir, "chip_design_2.json"))
        interface_path = joinpath(tdir, "environment_interface_2.msh")
        # Meshed at Γ's geometric order in the file, whatever the mesh order, with a message.
        sm = SolidModel("redesign"; overwrite=true)
        SolidModels.mesh_order(1)
        render!(
            sm,
            chip(redesign=true),
            with_region(deck_target, record);
            neighborhood=true
        )
        result =
            @test_logs (:info, r"meshing at geometric order 2") match_mode = :any mesh_against_interface!(
                sm,
                record,
                interface_path
            )
        @test SolidModels.mesh_order() == 1
        types = Set(t for f in result.faces for t in gmsh.model.mesh.getElements(f...)[1])
        @test types == Set([9])  # 6-node triangles
        # Meshed at another mesh scale than the offline model, with a warning.
        scale = SolidModels.mesh_scale()
        rescaled = SolidModel("rescaled"; overwrite=true)
        SolidModels.mesh_order(2)
        render!(
            rescaled,
            chip(redesign=true),
            with_region(deck_target, record);
            neighborhood=true
        )
        SolidModels.mesh_scale(2 * scale)
        try
            @test_logs (:warn, r"meshed at mesh scale") match_mode = :any begin
                mesh_against_interface!(rescaled, record, interface_path)
            end
        finally
            SolidModels.mesh_scale(scale)
        end
        gmsh.model.set_current(SolidModels.name(sm))
        # A model with a mesh already, against which Γ's could not be imposed
        @test_throws "has a mesh already" mesh_against_interface!(
            sm,
            record,
            interface_path
        )
        # The region shrunk in x: Γ's faces at x = ±100 μm are on no face of the boundary.
        small = SubstructuringRegion(centered(Rectangle(180μm, 200μm)), (-100μm, 100μm))
        small_record = DesignRecord(
            small,
            record.group_tags,
            2,
            record.mesh_scale,
            record.mesh_grading,
            record.technology,
            record.operations,
            record.layout,
            record.layout_layers,
            record.layout_beside,
            record.devicelayout_version
        )
        sm = SolidModel("small"; overwrite=true)
        SolidModels.mesh_order(2)
        render!(sm, chip(), with_region(deck_target, small_record); neighborhood=true)
        @test_throws "on no face of the region's boundary" mesh_against_interface!(
            sm,
            small_record,
            interface_path
        )
    end
    SolidModels.mesh_order(1)
end

@testitem "A feature crossing Γ away from its faces' edges" setup =
    [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    import DeviceLayout.SolidModels: interface_group, mesh_against_interface!

    # A deck floating in the vacuum (as a bridge's) across the region's face at x = 100 μm,
    # away from the face's edges: its edge there is a curve embedded in Γ's face, offline as
    # in a redesign, which gets the interface file's edges along it.
    deck_tech = ProcessTechnology(
        (; sim=GDSMeta(1), chip=GDSMeta(2), metal=GDSMeta(3), deck=GDSMeta(4)),
        (; height=(; sim=-200μm, deck=50μm), thickness=(; sim=500μm, chip=200μm))
    )
    deck_target = SolidModelTarget(
        deck_tech;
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
            ("deck", 2)
        ]
    )
    function chip()
        sch = strip_schematic(TestLogger())
        render!(
            sch.coordinate_system,
            Rectangle(40μm, 20μm) + Point(80μm, -70μm),
            SemanticMeta(:deck)
        )
        return sch
    end
    # Whether the triangles of the given faces are faces of the mesh's tetrahedra.
    function conforming(faces)
        tetfaces = Set{Any}()
        for (_, t) in gmsh.model.getEntities(3)
            types, _, conn = gmsh.model.mesh.getElements(3, t)
            for (type, c) in zip(types, conn)
                npe = gmsh.model.mesh.getElementProperties(type)[4]
                for i = 1:npe:length(c), f in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
                    push!(tetfaces, Tuple(sort(c[i - 1 .+ collect(f)])))
                end
            end
        end
        return all(faces) do f
            types, _, conn = gmsh.model.mesh.getElements(f...)
            return all(zip(types, conn)) do (type, c)
                npe = gmsh.model.mesh.getElementProperties(type)[4]
                return all(i -> Tuple(sort(c[i:(i + 2)])) in tetfaces, 1:npe:length(c))
            end
        end
    end
    region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))

    for order in (2, 1)
        @testset "geometric order $order" begin
            offline = SolidModel("crossing"; overwrite=true)
            SolidModels.mesh_order(order)
            sch = chip()
            render!(offline, sch, with_region(deck_target, region); strict=:warn)
            record_path = joinpath(tdir, "crossing_design_$order.json")
            write_design_record(record_path, sch, offline, deck_target, region)
            record = DesignRecord(record_path)
            faces = interface_faces(offline, region)
            @test count(f -> !isempty(gmsh.model.mesh.getEmbedded(f...)), faces) == 1
            gmsh.model.mesh.generate(3)
            interface_path = joinpath(tdir, "crossing_interface_$order.msh")
            write_interface(interface_path, offline, region)
            frozen = elements_of(faces)

            sm = SolidModel("crossing_redesign"; overwrite=true)
            SolidModels.mesh_order(order)
            render!(
                sm,
                chip(),
                with_region(deck_target, record);
                neighborhood=true,
                strict=:warn
            )
            mesh_against_interface!(sm, record, interface_path)
            @test elements_of(dimtags(sm[interface_group(region), 2])) == frozen
            @test conforming(dimtags(sm["region/deck", 2]))
        end
    end
    SolidModels.mesh_order(1)
end

@testitem "Palace's interface file" setup =
    [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    import DeviceLayout.SolidModels: interface_group, mesh_against_interface!

    # The interface file Palace (awslabs/palace#1275) wrote for the strip chip with its
    # region split off and meshed at geometric order 1: an electrostatic offline run, the
    # substrate (11.45) and the vacuum around the metal strip (a terminal), grounded on the
    # exterior boundary. A redesign of the region meshes against it as Palace writes it.
    region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))
    offline, sch = render_with_region(region)
    record_path = joinpath(tdir, "strip_design.json")
    write_design_record(record_path, sch, offline, target, region)
    record = DesignRecord(record_path)
    path = joinpath(@__DIR__, "substructuring_strip_interface.msh")
    sm = SolidModel("strip_redesign"; overwrite=true)
    SolidModels.mesh_order(1)
    render!(
        sm,
        strip_schematic(TestLogger()),
        with_region(target, record);
        neighborhood=true
    )
    result = mesh_against_interface!(sm, record, path)
    lines = readlines(path)
    i = findfirst(==("\$Nodes"), lines)
    nodes = [
        parse.(Float64, split(l)[2:4]) for
        l in lines[(i + 2):(i + 1 + parse(Int, lines[i + 1]))]
    ]
    @test result.triangles == parse(Int, lines[findfirst(==("\$Elements"), lines) + 1])
    @test SolidModels.physical_group_tags(sm)[(interface_group(region), 2)] == 40
    # Γ's nodes are the file's.
    key(x) = Tuple(round.(Int, x .* 1e6))
    gamma = Set{Any}()
    for f in dimtags(sm[interface_group(region), 2])
        _, _, conn = gmsh.model.mesh.getElements(f...)
        for c in conn, n in c
            push!(gamma, key(gmsh.model.mesh.getNode(n)[1]))
        end
    end
    @test gamma == Set(key(x) for x in nodes)
end

@testitem "Quadrilateral faces of Γ" setup =
    [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    import DeviceLayout.SolidModels: interface_group, mesh_against_interface!

    # A structured slab (prisms in 4 layers) floating in the vacuum, of the region's footprint,
    # so that Γ's sides run along its quadrilateral sides.
    slab_tech = ProcessTechnology(
        (; sim=GDSMeta(1), chip=GDSMeta(2), metal=GDSMeta(3), film=GDSMeta(4)),
        (; height=(; sim=-200μm, film=50μm), thickness=(; sim=500μm, chip=200μm))
    )
    slab_target = SolidModelTarget(
        slab_tech;
        bounding_layers=[:sim],
        substrate_layers=[:chip],
        postrender_ops=[
            ("substrate", SolidModels.union_geom!, ("chip_extrusion", 3)),
            (
                "film_layers",
                SolidModels.extrude_z!,
                ("film", 20μm, 2),
                :num_elements => [4],
                :recombine => true
            ),
            (
                "vacuum",
                SolidModels.difference_geom!,
                ("sim_extrusion", ["substrate", "film_layers"], 3, 3)
            )
        ],
        retained_physical_groups=[
            ("substrate", 3),
            ("vacuum", 3),
            ("film_layers", 3),
            ("metal", 2)
        ]
    )
    function slab_chip()
        sch = strip_schematic(TestLogger())
        render!(
            sch.coordinate_system,
            centered(Rectangle(200μm, 200μm)),
            SemanticMeta(:film)
        )
        return sch
    end
    region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))
    for order in (1, 2)
        @testset "geometric order $order" begin
            offline = SolidModel("slab"; overwrite=true)
            # Gmsh's high-order optimization fails on second-order prisms and pyramids.
            SolidModels.mesh_order(order, 0)
            sch = slab_chip()
            render!(offline, sch, with_region(slab_target, region); strict=:warn)
            record_path = joinpath(tdir, "slab_design_$order.json")
            write_design_record(record_path, sch, offline, slab_target, region)
            gmsh.model.mesh.generate(3)
            interface_path = joinpath(tdir, "slab_interface_$order.msh")
            elements, _ = write_interface(interface_path, offline, region)
            quadrilaterals = count(e -> e[1] in (3, 10), elements)
            @test quadrilaterals > 0
            frozen = elements_of(interface_faces(offline, region))

            sm = SolidModel("slab_redesign"; overwrite=true)
            SolidModels.mesh_order(order, 0)
            record = DesignRecord(record_path)
            render!(sm, slab_chip(), with_region(slab_target, record); neighborhood=true)
            # Complete second-order elements whatever the option, as the file's
            SolidModels.set_gmsh_option("Mesh.SecondOrderIncomplete", 1)
            result = mesh_against_interface!(sm, record, interface_path)
            @test SolidModels.get_gmsh_number("Mesh.SecondOrderIncomplete") == 1
            SolidModels.set_gmsh_option("Mesh.SecondOrderIncomplete", 0)
            @test result.quadrilaterals == quadrilaterals
            @test result.triangles == length(elements) - quadrilaterals
            # Γ's quadrilaterals and triangles, their second-order nodes and the centers of the
            # quadrilaterals included, are the file's.
            @test elements_of(dimtags(sm[interface_group(region), 2])) == frozen
        end
    end
    SolidModels.mesh_order(1)
end

@testitem "check_design! compares the layout outside the region" setup =
    [CommonTestSetup, QuietGmshSetup, SubstructuringSetup] begin
    import .SchematicDrivenLayout: check_design!

    function design(; patch=false, far=Point(400μm, 200μm), strip=20μm)
        logger = TestLogger()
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
        # Wider inside the region, up to its boundary at x = ±100 μm
        render!(
            sch.coordinate_system,
            centered(Rectangle(200μm, strip)),
            SemanticMeta(:metal)
        )
        render!(sch.coordinate_system, Rectangle(20μm, 20μm) + far, SemanticMeta(:metal))
        patch && render!(
            sch.coordinate_system,
            Rectangle(30μm, 30μm) + Point(40μm, 30μm),
            SemanticMeta(:metal)
        )
        check!(sch)
        return sch
    end
    region = SubstructuringRegion(centered(Rectangle(200μm, 200μm)), (-100μm, 100μm))
    sm = SolidModel("offline"; overwrite=true)
    sch = design()
    render!(sm, sch, with_region(target, region); strict=:warn)
    path = joinpath(tdir, "check_design.json")
    write_design_record(path, sch, sm, target, region)
    record = DesignRecord(path)

    @test isnothing(check_design!(design(), record, target))
    # Inside the region, anything may change.
    @test isnothing(check_design!(design(patch=true), record, target))
    # The target's operations, which the layout does not show, are compared too: a
    # difference is a warning.
    @test_logs check_design!(design(), record, target)
    raised = SolidModelTarget(
        tech;
        bounding_layers=[:sim],
        substrate_layers=[:chip],
        postrender_ops=[
            target.postrenderer
            ("raised", SolidModels.extrude_z!, ("metal", 1μm))
        ],
        retained_physical_groups=target.retained_physical_groups
    )
    @test_logs (:warn, r"redesign only: postrender: \"raised\", extrude_z!") check_design!(
        design(),
        record,
        raised
    )
    # Outside, nothing: told by layer and position
    @test_throws r"layer metal differs from the offline design near \(0\.41 mm, 0\.225 mm\)" check_design!(
        design(far=Point(400μm, 210μm)),
        record,
        target
    )
    # nor where features cross Γ: the strip widened up to the region's boundary
    @test_throws r"layer metal differs from the offline design near \(0\.1 mm, 0\.011 mm\)" check_design!(
        design(strip=24μm),
        record,
        target
    )
    @test_throws "the layer stack differs" check_design!(
        design(),
        record,
        SolidModelTarget(
            ProcessTechnology(
                tech.layer_record,
                (; height=(; sim=-200μm), thickness=(; sim=600μm, chip=200μm))
            );
            bounding_layers=[:sim],
            substrate_layers=[:chip],
            postrender_ops=target.postrenderer,
            retained_physical_groups=target.retained_physical_groups
        )
    )

    # An indexed layer (a port) outside the region, which only rendering indexes: checked
    # before rendering, it is indexed as `render!` indexes it.
    port_target = SolidModelTarget(
        tech;
        bounding_layers=[:sim],
        substrate_layers=[:chip],
        indexed_layers=[:port],
        retained_physical_groups=[("sim_extrusion", 3), ("port_1", 2)]
    )
    function port_design()
        sch = design()
        render!(
            sch.coordinate_system,
            Rectangle(10μm, 20μm) + Point(-480μm, -10μm),
            SemanticMeta(:port)
        )
        return sch
    end
    sch = port_design()
    sm = SolidModel("ports"; overwrite=true)
    render!(sm, sch, with_region(port_target, region); strict=:warn)
    write_design_record(path, sch, sm, port_target, region)
    @test haskey(DesignRecord(path).layout_layers, "port_1")
    @test isnothing(check_design!(port_design(), DesignRecord(path), port_target))

    # A layer above the region is compared everywhere, inside its footprint too.
    top_tech = ProcessTechnology(
        (; sim=GDSMeta(1), chip=GDSMeta(2), metal=GDSMeta(3), top=GDSMeta(4)),
        (; height=(; sim=-200μm, top=150μm), thickness=(; sim=500μm, chip=200μm))
    )
    top_target = SolidModelTarget(
        top_tech;
        bounding_layers=[:sim],
        substrate_layers=[:chip],
        retained_physical_groups=[("sim_extrusion", 3), ("top", 2)]
    )
    function top_design(x)
        sch = design()
        render!(
            sch.coordinate_system,
            Rectangle(20μm, 20μm) + Point(x, 0μm),
            SemanticMeta(:top)
        )
        return sch
    end
    sch = top_design(0μm)
    sm = SolidModel("top"; overwrite=true)
    render!(sm, sch, with_region(top_target, region); strict=:warn)
    write_design_record(path, sch, sm, top_target, region)
    @test isnothing(check_design!(top_design(0μm), DesignRecord(path), top_target))
    @test_throws r"layer top differs from the offline design near \(0\.0[0-9]+ mm, 0\.01 mm\)" check_design!(
        top_design(30μm),
        DesignRecord(path),
        top_target
    )
    # Also when the redesign has no element on that layer any more: the record tells that
    # it is above the region.
    @test "top" in DesignRecord(path).layout_beside
    @test_throws r"layer top differs from the offline design near \(0\.01 mm, 0\.01 mm\)" check_design!(
        design(),
        DesignRecord(path),
        top_target
    )
end
