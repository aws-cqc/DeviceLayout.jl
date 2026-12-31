@testitem "Size fields from coordinate systems" setup = [CommonTestSetup] begin
    cs = CoordinateSystem("size_fields", nm)

    render!(
        cs,
        styled(centered(Rectangle(10μm, 10μm)), MeshSized(1μm, 0.8)),
        SemanticMeta(:fine)
    )

    pa = Path(Point(20μm, 0μm); metadata=SemanticMeta(:path))
    straight!(pa, 100μm, Paths.SimpleCPW(10μm, 6μm))
    render!(cs, pa, SemanticMeta(:path))

    cp = SolidModels.populate_size_fields!(cs; zmap=_ -> 3μm)

    @test (1.0, 0.8) in keys(cp)
    @test (12.0, -1.0) in keys(cp)
    @test length(cp[(1.0, 0.8)]) == 40
    @test !isempty(cp[(12.0, -1.0)])
    @test !isempty(SolidModels.mesh_control_trees())
    @test all(p -> p[3] == 3.0, Iterators.flatten(values(cp)))

    SolidModels.clear_mesh_control_points!()
    cp = SolidModels.populate_size_fields!(cs)
    @test all(p -> p[3] == 0.0, Iterators.flatten(values(cp)))

    # A 1-D primitive (LineSegment) has no boundary to sample: it hits the
    # generic fallback and contributes no control points.
    SolidModels.clear_mesh_control_points!()
    SolidModels._collect_mesh_control_points!(
        [DeviceLayout.LineSegment(Point(0μm, 0μm), Point(10μm, 0μm))],
        1.0,
        0.5,
        0.0
    )
    @test isempty(SolidModels.mesh_control_points())

    # Regression: when a positive-`h` group's primitives emit NO samples (e.g. a
    # sub-3-vertex polygon), the `(h, α)` bucket is never created. Recording
    # (`mesh_seen`/`mesh_points` non-nothing) must not index a missing key — it
    # previously threw `KeyError((h, α))`. This is the recording path
    # `_render_orchestrator!` uses, so it must be a safe no-op here.
    SolidModels.clear_mesh_control_points!()
    seen = Set{NTuple{5, Float64}}()
    collected = Set{NTuple{5, Float64}}()
    SolidModels._collect_mesh_control_points!(
        [Polygon([Point(0μm, 0μm), Point(1μm, 0μm)])],  # 2 vertices → no samples
        75.0,
        -1.0,
        0.0;
        curvature_sizing=false,
        mesh_seen=seen,
        mesh_points=collected
    )
    @test isempty(collected)
    @test isempty(seen)

    circle_cs = CoordinateSystem("circle_size_fields", nm)
    render!(circle_cs, Circle(Point(3μm, 4μm), 2μm), SemanticMeta(:circle))
    render!(circle_cs, Circle(Point(3μm, 4μm), 2μm), SemanticMeta(:circle_copy))
    preserve_primitives(el; kwargs...) = el

    cp = SolidModels.populate_size_fields!(
        circle_cs;
        primitives_of=preserve_primitives,
        zmap=_ -> 7μm
    )
    @test collect(only(cp[(2.0, -1.0)])) == [3.0, 4.0, 7.0]

    plain_cs = CoordinateSystem("custom_primitives", nm)
    render!(plain_cs, Rectangle(10μm, 10μm), SemanticMeta(:plain))
    custom_calls = Ref(0)
    function circle_from_plain(el; kwargs...)
        custom_calls[] += 1
        return Circle(Point(3μm, 4μm), 2μm)
    end
    custom_cp = SolidModels.populate_size_fields!(plain_cs; primitives_of=circle_from_plain)
    @test custom_calls[] == 1
    @test collect(only(custom_cp[(2.0, -1.0)])) == [3.0, 4.0, 0.0]

    primitive_calls = Ref(0)
    function count_primitives(el; kwargs...)
        primitive_calls[] += 1
        return el
    end
    SolidModels.populate_size_fields!(
        circle_cs;
        primitives_of=count_primitives,
        curvature_sizing=false
    )
    @test primitive_calls[] == 0
    @test isempty(SolidModels.mesh_control_points())
end

@testitem "Mesh size under styles that don't set one" setup = [CommonTestSetup] begin
    import DeviceLayout: Plain
    import DeviceLayout.SolidModels: meshsize, meshgrading
    import DeviceLayout.SchematicDrivenLayout: only_simulated

    pa = Path(μm)
    straight!(pa, 100μm, Paths.CPW(10μm, 6μm))
    node = pa[1]
    @test meshsize(node) == 12
    @test meshsize(only_simulated(node); simulation=true) == 12
    @test meshsize(Plain()(node)) == 12
    @test meshsize(WithDirection(0°)(node)) == 12
    @test meshsize(only_simulated(pa); simulation=true) == 12
    pu = Path(Point(0.0, 0.0))
    straight!(pu, 100.0, Paths.CPW(10.0, 6.0))
    @test meshsize(Plain()(pu[1])) == 12
    @test meshsize(only_simulated(pu[1]); simulation=true) == 12

    # The outermost style that sets a size wins, including one selected by an OptionalStyle,
    # and the grading comes with it
    r = Rectangle(2μm, 3μm)
    inner = MeshSized(2μm, 0.5)(r)
    @test (meshsize(Plain()(inner)), meshgrading(Plain()(inner))) == (2, 0.5)
    outer = MeshSized(1μm, 0.8)(Plain()(inner))
    @test (meshsize(outer), meshgrading(outer)) == (1, 0.8)
    opt = OptionalStyle(MeshSized(1μm, 0.8), :refine)(inner)
    @test (meshsize(opt; refine=true), meshgrading(opt; refine=true)) == (1, 0.8)
    @test (meshsize(opt; refine=false), meshgrading(opt; refine=false)) == (2, 0.5)
    # An explicit MeshSized(0) still turns sizing off
    @test meshsize(MeshSized(0μm)(node)) == 0

    # Simulated-only CPWs get their trace and gap refinement in the size field
    cs = CoordinateSystem("simulated_cpw", nm)
    place!(cs, only_simulated(pa), SemanticMeta(:path))
    cp = SolidModels.populate_size_fields!(cs; simulation=true)
    @test (12.0, -1.0) in keys(cp)
    SolidModels.clear_mesh_control_points!()
    @test isempty(SolidModels.populate_size_fields!(cs; simulation=false))
    SolidModels.clear_mesh_control_points!()
end

@testitem "Mesh size search" setup = [CommonTestSetup] begin
    using Random, StaticArrays
    import DeviceLayout.SolidModels:
        MESHSIZE_PARAMS,
        add_mesh_size_point,
        clear_mesh_control_points!,
        finalize_size_fields!,
        gmsh_meshsize,
        mesh_control_trees,
        mesh_grading_default,
        mesh_respect_lc,
        mesh_scale
    import NearestNeighbors: nn

    # The definition of the size field: the closest point of each (h, α), one after the other
    function every_tree(p, lc)
        smallest = Inf
        for ((h, α), tree) in mesh_control_trees()
            _, d = nn(tree, p)
            smallest = min(smallest, h * max(mesh_scale(), (d / h)^α))
        end
        return mesh_respect_lc() ? min(smallest, lc) : smallest
    end
    callback(p, lc) = gmsh_meshsize(Cint(1), Cint(1), p[1], p[2], p[3], lc)
    callback_allocations(p, lc) = @allocated callback(p, lc)

    rng = Xoshiro(108)
    # Clusters of points, like the perimeters of small entities far from each other
    function add_points!(h, α)
        center = 1000 * rand(rng, SVector{3, Float64})
        points = [center + 10h * randn(rng, SVector{3, Float64}) for _ = 1:rand(rng, 1:60)]
        return add_mesh_size_point(points; h, α)
    end
    function fill_field!(sizes, gradings)
        clear_mesh_control_points!()
        foreach(h -> add_points!(h, rand(rng, gradings)), sizes)
        return finalize_size_fields!()
    end
    log_uniform(lo, hi) = exp(log(lo) + rand(rng) * (log(hi) - log(lo)))

    mesh_scale(1.0)
    mesh_respect_lc(false)
    @testset "gradings $gradings" for gradings in (
        [-1.0],
        [0.3, 0.75, 1.0, -1.0],
        [0.0, 1e-3, 0.09, 0.1, 0.11], # Powers of sizes would overflow for the smallest
        [0.9, 1.5]
    )
        fill_field!([log_uniform(0.1, 100.0) for _ = 1:200], gradings)
        control_points = reduce(vcat, [tree.data for tree in values(mesh_control_trees())])
        queries = vcat(
            rand(rng, control_points, 100),
            [
                p + log_uniform(1e-2, 1e3) * randn(rng, SVector{3, Float64}) for
                p in rand(rng, control_points, 400)
            ]
        )
        for s in (0.1, 1.0, 3.0), respect_lc in (false, true)
            mesh_scale(s)
            mesh_respect_lc(respect_lc)
            @test all(p -> callback(p, 5.0) === every_tree(p, 5.0), queries)
        end
        mesh_scale(1.0)
        mesh_respect_lc(false)
        # Gmsh calls this from its own threads, where an allocation can deadlock
        callback_allocations(first(queries), 5.0)
        @test maximum(p -> callback_allocations(p, 5.0), queries) == 0
    end

    @testset "Points shared by several sizes, grading $α" for α in (0.75, 1.0)
        # Like the corners of adjacent entities. With α = 1, sizes away from such a point are the
        # same for every h, so which one is evaluated changes the result by rounding.
        clear_mesh_control_points!()
        points = [100 * rand(rng, SVector{3, Float64}) for _ = 1:100]
        foreach(h -> add_mesh_size_point(points; h, α), (0.7, 1.1, 2.3, 5.9))
        finalize_size_fields!()
        queries = [100 * rand(rng, SVector{3, Float64}) for _ = 1:200]
        same = α == 1 ? (≈) : (===)
        @test all(p -> same(callback(p, 5.0), every_tree(p, 5.0)), vcat(points, queries))
    end

    @testset "Halves of a tree node don't overlap" begin
        # If they do, sizes are still right, but the search visits most of the tree
        fill_field!(repeat([1.0, 2.0, 4.0], 70), [-1.0])
        tree = only(MESHSIZE_PARAMS[:st])
        @test sort(tree.points) ==
              sort(reduce(vcat, [kdtree.data for kdtree in values(mesh_control_trees())]))
        halves = [
            (node, tree.nodes[n + 1], tree.nodes[node.right]) for
            (n, node) in enumerate(tree.nodes) if node.right != 0
        ]
        @test !isempty(halves)
        @test all(any(left.hi .<= right.lo) for (_, left, right) in halves)
        @test all(
            vcat(left.points, right.points) == node.points for (node, left, right) in halves
        )
    end

    @testset "No search with one or two sizes per grading" begin
        clear_mesh_control_points!()
        for _ = 1:20
            add_points!(1.0, -1.0)
            add_points!(2.0, 0.5)
            add_points!(5.0, 0.5)
        end
        finalize_size_fields!()
        @test all(tree -> isempty(tree.nodes), MESHSIZE_PARAMS[:st])
        queries = [1000 * rand(rng, SVector{3, Float64}) for _ = 1:500]
        @test all(p -> callback(p, 5.0) === every_tree(p, 5.0), queries)
    end

    @testset "An error while building leaves the trees as they were" begin
        clear_mesh_control_points!()
        foreach(h -> add_points!(h, -1.0), (1.0, 2.0, 5.0))
        finalize_size_fields!()
        p = SVector(1.0, 2.0, 3.0)
        before = callback(p, 5.0)
        add_mesh_size_point([p]; h=-1.0)
        @test_throws DomainError mesh_grading_default(0.7)
        @test callback(p, 5.0) === before
        clear_mesh_control_points!()
        mesh_grading_default(0.75)
    end

    clear_mesh_control_points!()
    @test callback(SVector(0.0, 0.0, 0.0), 5.0) == Inf
    finalize_size_fields!()
    @test callback(SVector(0.0, 0.0, 0.0), 5.0) == Inf
    # A key without points gives no size
    add_mesh_size_point(Float64[]; h=1.0)
    finalize_size_fields!()
    @test callback(SVector(0.0, 0.0, 0.0), 5.0) == Inf
    clear_mesh_control_points!()
end
