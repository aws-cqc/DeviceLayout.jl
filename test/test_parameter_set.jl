@testitem "ParameterSet" setup = [CommonTestSetup] begin
    using DeviceLayout.SchematicDrivenLayout:
        ParameterSet, ParameterKeyError, resolve, leaf_params, SchematicGraph

    @testset "Construction" begin
        # Empty ParameterSet has required namespaces
        ps = ParameterSet()
        @test haskey(ps.data, "globals")
        @test haskey(ps.data, "components")
        @test ps.data["globals"] isa Dict
        @test ps.data["components"] isa Dict
        @test ps.path == ""

        # From Dict - required namespaces are added if missing
        ps = ParameterSet(Dict{String, Any}("custom" => 42))
        @test haskey(ps.data, "globals")
        @test haskey(ps.data, "components")
        @test ps.data["custom"] == 42

        # From Dict - existing namespaces are preserved
        ps = ParameterSet()
        ps.globals.version = 1
        ps.components.qubit = ("cap_width" => 300)
        @test ps.globals.version == 1
        @test ps.components.qubit.cap_width == 300

        # Constructing a ParameterSet from a caller-held dict must not mutate
        # that dict (the REQUIRED_NAMESPACES injection is done on a copy).
        user_dict = Dict{String, Any}("custom" => 42)
        _ = ParameterSet(user_dict)
        @test !haskey(user_dict, "globals")
        @test !haskey(user_dict, "components")
        @test collect(keys(user_dict)) == ["custom"]

        # If the caller's dict already has both required namespaces, no copy
        # is needed and we may keep using the same storage (either behavior is
        # fine - just check no new keys get sneaked in).
        user_dict2 = Dict{String, Any}(
            "globals" => Dict{String, Any}(),
            "components" => Dict{String, Any}(),
            "extra" => "hello"
        )
        original_keys = sort(collect(keys(user_dict2)))
        _ = ParameterSet(user_dict2)
        @test sort(collect(keys(user_dict2))) == original_keys

        # Legacy "global" namespace is read as "globals" (with a warning), and
        # the caller's dict is left alone.
        legacy = Dict{String, Any}("global" => Dict{String, Any}("version" => 1))
        ps = @test_logs (:warn, r"`global`") ParameterSet(legacy)
        @test ps.globals.version == 1
        @test !haskey(ps.data, "global")
        @test haskey(legacy, "global")

        # An explicit "globals" wins; "global" is then just an ordinary namespace.
        both = ParameterSet(
            Dict{String, Any}(
                "global" => Dict{String, Any}("version" => 1),
                "globals" => Dict{String, Any}("version" => 2)
            )
        )
        @test both.globals.version == 2
        @test getproperty(both, :global).version == 1  # `global` is a Julia keyword
    end

    @testset "Dot access" begin
        ps = ParameterSet()
        ps.globals.version = 1
        ps.components.qubit = ("cap_width" => 300)
        ps.components.qubit.cap_gap = 20

        # Namespace access returns scoped ParameterSet
        qubit_ps = ps.components.qubit
        @test qubit_ps isa ParameterSet

        # Leaf access returns value
        @test ps.components.qubit.cap_width == 300
        @test ps.components.qubit.cap_gap == 20
        @test ps.globals.version == 1

        # Reading a missing key shows error (no exception from show)
        @test contains(string(ps.nonexistent), "ParameterKeyError")
        @test contains(string(ps.components.qubit.missing_param), "ParameterKeyError")

        # Using a missing key as a value throws
        @test_throws ParameterKeyError iterate(ps.nonexistent)
        @test_throws ParameterKeyError length(ps.nonexistent)
    end

    @testset "showerror(ParameterKeyError)" begin
        # Empty path: omit the `at path "…"` suffix
        err = ParameterKeyError("foo", "")
        s = sprint(showerror, err)
        @test contains(s, "ParameterKeyError: ParameterSet has no key :foo")
        @test !contains(s, "at path")

        # Non-empty path: suffix includes the qualified path
        err2 = ParameterKeyError("foo", "a.b.foo")
        s2 = sprint(showerror, err2)
        @test contains(s2, "ParameterKeyError: ParameterSet has no key :foo")
        @test contains(s2, "at path \"a.b.foo\"")
    end

    @testset "resolve" begin
        ps = ParameterSet()
        ps.components.qubit = ("cap_width" => 300)

        # Resolve to subtree
        qubit_ps = resolve(ps, "components.qubit")
        @test qubit_ps isa ParameterSet

        # Resolve to leaf
        @test resolve(ps, "components.qubit.cap_width") == 300

        # Resolve to namespace
        comp_ps = resolve(ps, "components")
        @test comp_ps isa ParameterSet

        # Empty address is a no-op - returns the root ParameterSet
        @test resolve(ps, "") === ps

        # Empty segments from leading/trailing/repeated dots are skipped
        @test resolve(ps, ".components.qubit").data === ps.components.qubit.data
        @test resolve(ps, "components.qubit.").data === ps.components.qubit.data
        @test resolve(ps, "components..qubit").data === ps.components.qubit.data
    end

    @testset "leaf_params" begin
        ps = ParameterSet()
        ps.components.cap_width = 300
        ps.components.cap_gap = 20
        ps.components.junction = ("width" => 200)

        # Extracts only non-Dict entries
        lp = leaf_params(ps.components)
        @test :cap_width in keys(lp)
        @test :cap_gap in keys(lp)
        @test !(:junction in keys(lp))
        @test lp.cap_width == 300
        @test lp.cap_gap == 20

        # Empty dict returns empty NamedTuple
        lp_empty = leaf_params(ps.globals)
        @test lp_empty == (;)
    end

    @testset "Access tracking" begin
        ps = ParameterSet()
        ps.components.qubit = ("cap_width" => 300)
        ps.components.qubit.cap_gap = 20

        # Tracked set is initially empty
        @test isempty(ps.accessed)

        # Accessing a leaf tracks it with the fully qualified path
        _ = ps.components.qubit.cap_width
        @test "components.qubit.cap_width" in ps.accessed

        # Tracking is shared across scoped views and still qualified
        sub = ps.components.qubit
        _ = sub.cap_gap
        @test "components.qubit.cap_gap" in ps.accessed
    end

    @testset "MissingNamespace error path includes scope prefix" begin
        ps = ParameterSet()
        ps.components.qubit.cap_width = 300

        # Missing key on a scoped view - the error path should include the scope
        sub = ps.components.qubit
        @test contains(string(sub.missing_param), "components.qubit.missing_param")

        # Chained missing across the scope boundary keeps the prefix
        @test contains(string(sub.a.b.c), "components.qubit.a.b.c")

        # Thrown ParameterKeyError also carries the qualified path
        @test_throws ParameterKeyError("missing_param", "components.qubit.missing_param") iterate(
            sub.missing_param
        )

        # 3-arg `show(io, MIME"text/plain", ::MissingNamespace)` renders the same
        # qualified-path error string as the 2-arg form (e.g. REPL display).
        io = IOBuffer()
        show(io, MIME("text/plain"), sub.missing_param)
        s = String(take!(io))
        @test contains(s, "ParameterKeyError")
        @test contains(s, "components.qubit.missing_param")
    end

    @testset "Dot-access mutation" begin
        ps = ParameterSet()

        # Set a leaf value
        ps.globals.version = 1
        @test ps.globals.version == 1

        # Set a new namespace
        ps.components.qubit = ("cap_width" => 300)
        @test ps.components.qubit.cap_width == 300

        # Overwrite a leaf value
        ps.components.qubit.cap_width = 500
        @test ps.components.qubit.cap_width == 500

        # Chained auto-vivification for deep paths
        ps2 = ParameterSet()
        ps2.components.transmon.island.cap_length = 520
        @test ps2.components.transmon.island.cap_length == 520

        # Assigning to reserved struct-field names surfaces a clear error
        # (rather than bottoming out in `setfield!` on an immutable struct).
        ps3 = ParameterSet()
        @test_throws "reserved" (ps3.path = "x")
        @test_throws "reserved" (ps3.data = Dict{String, Any}())
        @test_throws "reserved" (ps3.accessed = Set{String}())
        @test_throws "reserved" (ps3.prefix = "")
    end

    @testset "setproperty! returns the original RHS" begin
        # Julia convention: `a.b = x` evaluates to `x`. Even when we wrap a
        # `Pair` RHS into a nested Dict for storage, the expression's value
        # must be the user's original Pair - otherwise chained assignment and
        # any code that captures the RHS behaves surprisingly.
        ps = ParameterSet()

        # Scalar RHS on ParameterSet
        rv_ps_scalar = (ps.components.foo = 10)
        @test rv_ps_scalar === 10

        # Pair RHS on ParameterSet: returns original Pair, not wrapped Dict
        p = "cap_width" => 300
        rv_ps_pair = (ps.components.bar = p)
        @test rv_ps_pair === p
        @test ps.components.bar.cap_width == 300  # storage still works

        # Same guarantee on MissingNamespace writes. `ps2.missing_root` returns
        # a MissingNamespace (root-level key absent), so `.foo = ...` dispatches
        # to setproperty!(::MissingNamespace, ...).
        ps2 = ParameterSet()
        rv_mn_scalar = (ps2.missing_root.foo = 42)
        @test rv_mn_scalar === 42
        @test ps2.missing_root.foo == 42

        p2 = "k" => 1
        ps3 = ParameterSet()
        rv_mn_pair = (ps3.missing_root.nested = p2)
        @test rv_mn_pair === p2
        @test ps3.missing_root.nested.k == 1
    end

    @testset "Auto-vivification collides with existing leaf" begin
        # Normal dot-access can't reach _materialize! on a path that already holds
        # a leaf - getproperty short-circuits at the leaf and returns its value.
        # The collision path IS reachable when a MissingNamespace reference is
        # held across a mutation that overwrites its target with a leaf, then the
        # held reference is used for an auto-vivifying write.
        ps = ParameterSet()
        mn = ps.components.new_section   # MissingNamespace (target doesn't exist)
        ps.components.new_section = 500  # target now holds a leaf value

        # ArgumentError message carries the qualified path and the "leaf value"
        # phrase; match on both via a regex so the check runs once.
        @test_throws r"components\.new_section.+leaf value" (mn.foo = 99)
        @test_throws ArgumentError (mn.foo = 99)

        # Same collision one level deeper: leaf at an intermediate path segment
        ps2 = ParameterSet()
        mn2 = ps2.a.b                    # MissingNamespace chain
        ps2.a.b = 42                     # b becomes a leaf
        @test_throws ArgumentError (mn2.c = 1)
        @test_throws "a.b" (mn2.c = 1)
    end

    @testset "Copied subtree assignment" begin
        library = ParameterSet()
        library.templates.qubit.width = 300
        library.templates.qubit.routing.offsets = [1, 2]

        design = ParameterSet()
        assigned = (design.components.q1 = library.templates.qubit)
        @test assigned isa ParameterSet
        @test assigned.data === library.templates.qubit.data
        @test isempty(library.accessed)
        @test design.components.q1.width == 300
        @test design.components.q1.routing.offsets == [1, 2]

        design.components.q1.width = 350
        push!(design.components.q1.routing.offsets, 3)
        @test library.templates.qubit.width == 300
        @test library.templates.qubit.routing.offsets == [1, 2]

        # The same copy behavior applies when a missing destination path must
        # first be materialized.
        design2 = ParameterSet()
        design2.variants.fast.q1 = library.templates.qubit
        design2.variants.fast.q1.width = 400
        @test library.templates.qubit.width == 300

        root_template = ParameterSet()
        root_template.width = 500
        root_template.routing.offsets = [4, 5]
        design.components.q2 = root_template
        @test design.components.q2.width == 500
        @test !haskey(design.components.q2.data, "globals")
        @test !haskey(design.components.q2.data, "components")

        raw_template = Dict{String, Any}(
            "width" => 600,
            "routing" => Dict{String, Any}("offsets" => [6, 7])
        )
        design.components.q3 = raw_template
        push!(design.components.q3.routing.offsets, 8)
        @test raw_template["routing"]["offsets"] == [6, 7]
    end

    @testset "Recursive ParameterSet merge" begin
        base = ParameterSet()
        base.components.q1.width = 300
        base.components.q1.routing.gap = 20
        base.components.q1.routing.offsets = [1, 2]
        base.components.q1.mode.options = 1
        base.components.q1.replaced = 1

        process = ParameterSet()
        process.components.q1.routing.gap = 25
        process.components.q1.mode = "fast"
        process.components.q1.replaced.value = 2

        local_overrides = ParameterSet()
        local_overrides.components.q1.width = 350

        result =
            merge(base.components.q1, process.components.q1, local_overrides.components.q1)
        @test isempty(base.accessed)
        @test isempty(process.accessed)
        @test isempty(local_overrides.accessed)
        @test result.width == 350
        @test result.routing.gap == 25
        @test result.routing.offsets == [1, 2]
        @test result.mode == "fast"
        @test result.replaced.value == 2
        @test result.path == ""
        @test result.prefix == "components.q1"

        # The non-mutating result and mutating destination are both detached
        # from every source.
        push!(result.routing.offsets, 3)
        @test base.components.q1.routing.offsets == [1, 2]

        destination = ParameterSet()
        destination.components.q1 = base.components.q1
        empty!(base.accessed)
        returned = merge!(
            destination.components.q1,
            process.components.q1,
            local_overrides.components.q1
        )
        @test returned isa ParameterSet
        @test isempty(destination.accessed)
        @test isempty(base.accessed)
        @test isempty(process.accessed)
        @test isempty(local_overrides.accessed)
        @test destination.components.q1.width == 350
        @test destination.components.q1.routing.gap == 25
        @test destination.components.q1.mode == "fast"
        @test destination.components.q1.replaced.value == 2

        process.components.q1.routing.gap = 99
        @test destination.components.q1.routing.gap == 25

        # Self-merge is a no-op rather than recursively descending forever.
        @test merge!(destination.components.q1, destination.components.q1) isa ParameterSet
        @test destination.components.q1.width == 350

        auto = ParameterSet()
        merge!(auto.components.q1, base.components.q1)
        @test auto.components.q1.width == 300

        shared = Dict{String, Any}("offsets" => [1, 2])
        aliased_destination = ParameterSet(
            Dict{String, Any}(
                "globals" => Dict{String, Any}(),
                "components" =>
                    Dict{String, Any}("q1" => Dict{String, Any}("routing" => shared))
            )
        )
        aliased_source = ParameterSet(
            Dict{String, Any}(
                "globals" => Dict{String, Any}(),
                "components" =>
                    Dict{String, Any}("q1" => Dict{String, Any}("routing" => shared))
            )
        )
        merge!(aliased_destination.components.q1, aliased_source.components.q1)
        push!(aliased_destination.components.q1.routing.offsets, 3)
        @test shared["offsets"] == [1, 2]
        @test aliased_source.components.q1.routing.offsets == [1, 2]

        # Rebuilding the destination subtree is what buys detachment, so scoped
        # views taken before the merge are stale in both directions.
        stale_destination = ParameterSet()
        stale_destination.components.q1.width = 300
        stale_source = ParameterSet()
        stale_source.components.q1.width = 350

        stale_view = stale_destination.components.q1
        merge!(stale_destination, stale_source)
        @test stale_destination.components.q1.width == 350
        @test stale_view.width == 300
        stale_view.width = 999
        @test stale_destination.components.q1.width == 350
        # A view re-derived after the merge tracks the destination again.
        fresh_view = stale_destination.components.q1
        fresh_view.width = 375
        @test stale_destination.components.q1.width == 375

        # Only namespaces strictly below the merge target are rebuilt, so a view
        # at the target level survives while a deeper one goes stale.
        level_destination = ParameterSet()
        level_destination.components.q1.routing.gap = 10
        level_source = ParameterSet()
        level_source.components.q1.routing.gap = 99

        same_level_view = level_destination.components.q1
        nested_view = level_destination.components.q1.routing
        merge!(level_destination.components.q1, level_source.components.q1)
        @test same_level_view.routing.gap == 99
        @test nested_view.gap == 10
    end

    @testset "propertynames" begin
        ps = ParameterSet()
        ps.extra = 42
        pnames = propertynames(ps)
        @test :globals in pnames
        @test :components in pnames
        @test :extra in pnames
    end

    @testset "Scoped views skip namespace injection" begin
        # Scoped ParameterSets (from `ps.components.qubit` etc.) must NOT have
        # "globals"/"components" keys injected into the interior subtree. Only
        # the top-level ParameterSet carries the required-namespace invariant.
        ps = ParameterSet()
        ps.components.qubit.cap_width = 300

        sub = ps.components.qubit
        @test sub isa ParameterSet
        # Scoped view exposes only the qubit subtree's own keys
        @test Set(propertynames(sub)) == Set([:cap_width])
        @test !haskey(sub.data, "globals")
        @test !haskey(sub.data, "components")

        # And the top-level data wasn't polluted by the scoped lookup
        @test !haskey(ps.data["components"]["qubit"], "globals")
        @test !haskey(ps.data["components"]["qubit"], "components")
    end

    @testset "show" begin
        ps = ParameterSet()
        ps.components.qubit.cap_width = 300

        # Compact show (single line)
        io = IOBuffer()
        show(io, ps)
        s = String(take!(io))
        @test contains(s, "ParameterSet")
        @test contains(s, "globals")
        @test contains(s, "components")

        # Key order in compact show is sorted (not Dict iteration order) so
        # output is deterministic for tests and stable for humans.
        ps_sorted = ParameterSet()
        ps_sorted.zeta = 1
        ps_sorted.alpha = 1
        ps_sorted.mu = 1
        io2 = IOBuffer()
        show(io2, ps_sorted)
        s2 = String(take!(io2))
        # Extract the keys substring and confirm alphabetical order
        m = match(r"keys: (.+)\)$", s2)
        @test m !== nothing
        keys_listed = split(m.captures[1], ", ")
        @test keys_listed == sort(keys_listed)

        # text/plain - indented tree (top namespaces indented)
        io = IOBuffer()
        show(io, MIME("text/plain"), ps)
        s = String(take!(io))
        @test contains(s, "ParameterSet")
        @test contains(s, "  components")
        @test contains(s, "    qubit")
        @test contains(s, "      cap_width = 300")

        # text/markdown - nested list
        io = IOBuffer()
        show(io, MIME("text/markdown"), ps)
        s = String(take!(io))
        @test contains(s, "**ParameterSet**")
        @test contains(s, "- **components**")
        @test contains(s, "    - cap_width = `300`")

        # text/html - nested <ul>
        io = IOBuffer()
        show(io, MIME("text/html"), ps)
        s = String(take!(io))
        @test contains(s, "<b>ParameterSet</b>")
        @test contains(s, "<b>qubit</b>")
        @test contains(s, "cap_width = <code>300</code>")

        # When the ParameterSet carries a source path, each show MIME prints it
        # in the header (the `!isempty(path)` branch).
        ps_with_path = ParameterSet("design.yaml", Dict{String, Any}())
        ps_with_path.components.qubit.cap_width = 300

        io = IOBuffer()
        show(io, MIME("text/plain"), ps_with_path)
        @test contains(String(take!(io)), "ParameterSet (design.yaml)")

        io = IOBuffer()
        show(io, MIME("text/markdown"), ps_with_path)
        @test contains(String(take!(io)), "**ParameterSet** (design.yaml)")

        io = IOBuffer()
        show(io, MIME("text/html"), ps_with_path)
        @test contains(String(take!(io)), "<b>ParameterSet</b> (design.yaml)")
    end
end

@testitem "SchematicGraph with ParameterSet" setup = [CommonTestSetup] begin
    using DeviceLayout.SchematicDrivenLayout:
        ParameterSet, SchematicGraph, parameter_set, create_component

    @testset "Default constructor" begin
        g = SchematicGraph("test")
        @test g.name == "test"
        @test g.parameter_set === nothing
    end

    @testset "Constructor with ParameterSet" begin
        ps = ParameterSet()
        ps.globals.version = 1
        ps.components.qubit = ("cap_width" => 300)

        g = SchematicGraph("test", ps)
        @test g.parameter_set === ps
        @test g.parameter_set.components.qubit.cap_width == 300
        @test g.name == "test"
    end

    @testset "getproperty accesses parameter_set" begin
        ps = ParameterSet()
        g = SchematicGraph("test", ps)
        @test g.parameter_set === ps
        @test g.parameter_set isa ParameterSet
    end

    @testset "Constructor accepts Union{Nothing, ParameterSet}" begin
        # Call sites that forward a `Union{Nothing, ParameterSet}` rely on
        # dispatch working for both branches without an `isnothing` guard.
        @test hasmethod(SchematicGraph, Tuple{String, Nothing})
        @test hasmethod(SchematicGraph, Tuple{String, ParameterSet})

        # Explicit-`nothing` construction matches the default-arg construction.
        @test SchematicGraph("bare", nothing).parameter_set === nothing
        @test SchematicGraph("bare").parameter_set === nothing

        # Forwarding a ParameterSet preserves identity (not a copy).
        ps = ParameterSet()
        ps.components.qubit = ("cap_width" => 300)
        g = SchematicGraph("original", ps)
        @test g.parameter_set === ps
        @test g.name == "original"
    end

    @testset "parameter_set function" begin
        # Returns nothing for graph without ParameterSet
        g = SchematicGraph("test")
        @test parameter_set(g) === nothing

        # Returns the ParameterSet for graph with one
        ps = ParameterSet()
        ps.components.qubit = ("cap_width" => 300)
        g = SchematicGraph("test", ps)
        @test parameter_set(g) === ps
        @test parameter_set(g).components.qubit.cap_width == 300
    end

    @testset "create_component with ParameterSet" begin
        using DeviceLayout.SchematicDrivenLayout: parameters
        using DeviceLayout.SchematicDrivenLayout.ExamplePDK.Transmons:
            ExampleRectangleIsland

        ps = ParameterSet()
        ps.components.island = ("cap_width" => 30)
        ps.components.island.cap_length = 400

        # Create component from parameter set subtree
        island = create_component(ExampleRectangleIsland, ps, "components.island")
        @test island isa ExampleRectangleIsland
        p = parameters(island)
        @test p.cap_width == 30
        @test p.cap_length == 400

        # Accessed parameters are tracked
        @test "components.island.cap_width" in ps.accessed
        @test "components.island.cap_length" in ps.accessed
    end

    @testset "create_component with scoped ParameterSet" begin
        using DeviceLayout.SchematicDrivenLayout: parameters
        using DeviceLayout.SchematicDrivenLayout.ExamplePDK.Transmons:
            ExampleRectangleIsland

        ps = ParameterSet()
        ps.components.island.cap_width = 30
        ps.components.island.cap_length = 400

        # Scoped dot-chain access returns a ParameterSet that can be passed directly
        sub = ps.components.island
        @test sub isa ParameterSet

        island = create_component(ExampleRectangleIsland, sub)
        @test island isa ExampleRectangleIsland
        p = parameters(island)
        @test p.cap_width == 30
        @test p.cap_length == 400
        # Defaults preserved for unset leaves
        @test p.cap_gap == parameters(ExampleRectangleIsland()).cap_gap

        # Accessed tracking: qualified paths (scoped ParameterSet carries its prefix)
        @test "components.island.cap_width" in ps.accessed
        @test "components.island.cap_length" in ps.accessed

        # Inline chained form works identically
        ps2 = ParameterSet()
        ps2.components.island.cap_width = 50
        island2 = create_component(ExampleRectangleIsland, ps2.components.island)
        @test parameters(island2).cap_width == 50

        # Missing path - address form should throw ParameterKeyError with the
        # qualified path, not a generic MethodError.
        using DeviceLayout.SchematicDrivenLayout: ParameterKeyError
        ps3 = ParameterSet()
        @test_throws ParameterKeyError("nonexistent", "components.nonexistent") create_component(
            ExampleRectangleIsland,
            ps3,
            "components.nonexistent"
        )

        # Same for chained-dot form
        @test_throws ParameterKeyError("nonexistent", "components.nonexistent") create_component(
            ExampleRectangleIsland,
            ps3.components.nonexistent
        )

        # Root PS (empty prefix) is not a valid scoped view: the bare leaf
        # names have no meaningful qualified path, so tracking would diverge
        # from the address-string form. Surface this with ArgumentError rather
        # than silently tracking unqualified keys in `ps.accessed`.
        ps4 = ParameterSet()
        @test_throws "scoped view" create_component(ExampleRectangleIsland, ps4)
        @test_throws ArgumentError create_component(ExampleRectangleIsland, ps4)

        # Same check via the address form with an empty address (resolves to
        # the root PS and then hits the scoped form's guard).
        @test_throws ArgumentError create_component(ExampleRectangleIsland, ps4, "")
    end

    @testset "set_parameters with ParameterSet-sourced kwargs" begin
        using DeviceLayout.SchematicDrivenLayout: parameters, set_parameters
        using DeviceLayout.SchematicDrivenLayout.ExamplePDK.Transmons:
            ExampleRectangleIsland
        using Unitful: μm

        ps = ParameterSet()
        ps.components.transmon.junction_gap = 15μm

        island = ExampleRectangleIsland()
        # Forwarding a PS leaf into the same-named parameter
        island2 = set_parameters(island; junction_gap=ps.components.transmon.junction_gap)
        @test parameters(island2).junction_gap == 15μm

        # Forwarding a value under a different parameter name
        island3 = set_parameters(island; cap_gap=ps.components.transmon.junction_gap)
        @test parameters(island3).cap_gap == 15μm
        # Untouched parameters keep their previous values
        @test parameters(island3).cap_width == parameters(island).cap_width

        # Multiple kwargs
        island4 = set_parameters(island; cap_width=40μm, cap_length=600μm)
        @test parameters(island4).cap_width == 40μm
        @test parameters(island4).cap_length == 600μm

        # Zero kwargs is a no-op copy
        island6 = set_parameters(island)
        @test parameters(island6).cap_width == parameters(island).cap_width

        # Reading a value from the ParameterSet for forwarding records it in
        # `accessed` with the fully qualified path.
        ps_audit = ParameterSet()
        ps_audit.components.transmon.junction_gap = 15μm
        @test isempty(ps_audit.accessed)

        _ = set_parameters(island; junction_gap=ps_audit.components.transmon.junction_gap)
        @test "components.transmon.junction_gap" in ps_audit.accessed

        # Passing a MissingNamespace (PS lookup failed) as a kwarg value must
        # throw ParameterKeyError at the set_parameters call site, not silently
        # store the MissingNamespace as the component's parameter value.
        using DeviceLayout.SchematicDrivenLayout: ParameterKeyError
        ps_missing = ParameterSet()
        @test_throws ParameterKeyError("junction_gap", "components.transmon.junction_gap") set_parameters(
            island;
            junction_gap=ps_missing.components.transmon.junction_gap
        )
        # Same guard fires when calling `create_component` directly.
        @test_throws ParameterKeyError("junction_gap", "components.transmon.junction_gap") create_component(
            ExampleRectangleIsland;
            junction_gap=ps_missing.components.transmon.junction_gap
        )
    end
end

@testitem "SchematicGraph ParameterSet extraction" setup = [CommonTestSetup] begin
    using .SchematicDrivenLayout
    using DeviceLayout.SchematicDrivenLayout.ExamplePDK.Transmons: ExampleRectangleIsland
    using Unitful: μm
    using YAML

    @compdef struct ExtractionComposite <: CompositeComponent
        name = "assembly"
        cap_length = 600μm
        template = ExampleRectangleIsland(name="template", cap_width=30μm)
        templates = (island=ExampleRectangleIsland(name="nested_template"),)
    end

    function SchematicDrivenLayout._build_subcomponents(c::ExtractionComposite)
        island = set_parameters(c.template, "island"; cap_length=c.cap_length)
        return (; island)
    end

    function SchematicDrivenLayout._graph!(
        g::SchematicGraph,
        ::ExtractionComposite,
        subcomponents::NamedTuple
    )
        add_node!(g, subcomponents.island)
        return g
    end

    SchematicDrivenLayout.map_hooks(::Type{ExtractionComposite}) =
        Dict{Pair{Int, Symbol}, Symbol}()

    @compdef struct ExtractionCollisionComposite <: CompositeComponent
        name = "collision"
        child = 1
    end

    function SchematicDrivenLayout._build_subcomponents(::ExtractionCollisionComposite)
        return (; child=ExampleRectangleIsland(name="child"))
    end

    function SchematicDrivenLayout._graph!(
        g::SchematicGraph,
        ::ExtractionCollisionComposite,
        subcomponents::NamedTuple
    )
        add_node!(g, subcomponents.child)
        return g
    end

    SchematicDrivenLayout.map_hooks(::Type{ExtractionCollisionComposite}) =
        Dict{Pair{Int, Symbol}, Symbol}()

    @compdef struct ExtractionArrayComponent <: Component
        name = "array_component"
        offsets = [0μm, 25μm]
        unsupported_points = typeof(Point(0μm, 0μm))[]
        mixed_values = Any[1, Point(0μm, 0μm)]
        settings = Dict{String, Any}("gain" => 2, "origin" => Point(0μm, 0μm))
        unsupported_settings = Dict{String, Any}("origin" => Point(0μm, 0μm))
        unsupported_matrix = [0μm 25μm; 50μm 75μm]
        stepped_offsets = (0μm):(25μm):(50μm)
        counted_indices = 1:3
        viewed_offsets = view([0μm, 25μm, 50μm], 1:2)
        unsupported_point = Point(0μm, 0μm)
    end

    @compdef struct ExtractionMergeCollisionComponent <: Component
        name = "parent"
        settings = (gain=2,)
        child = 1
    end

    @compdef struct ExtractionNamedTupleComponent <: Component
        name = "line"
        style = (; trace=10μm, gap=6μm)
    end
    SchematicDrivenLayout._geometry!(
        cs::CoordinateSystem,
        ::ExtractionNamedTupleComponent
    ) = cs
    SchematicDrivenLayout.hooks(::ExtractionNamedTupleComponent) = (;)

    @compdef struct ExtractionNestedNamedTupleComponent <: Component
        name = "line"
        style = (;
            trace=10μm,
            gap=6μm,
            inner=(; a=1, b=2),
            extra=(;),
            labels=Dict{Symbol, Any}(:k => 1)
        )
        meta = (;)
    end
    SchematicDrivenLayout._geometry!(
        cs::CoordinateSystem,
        ::ExtractionNestedNamedTupleComponent
    ) = cs

    @compdef struct ExtractionAnyDictComponent <: Component
        name = "ad"
        meta = Dict()
    end
    SchematicDrivenLayout._geometry!(cs::CoordinateSystem, ::ExtractionAnyDictComponent) =
        cs

    @compdef struct ExtractionRequiredComponent <: Component
        name = "req"
        style::NamedTuple
        labels::Dict{Symbol, Any}
        tags::Dict
    end
    SchematicDrivenLayout._geometry!(cs::CoordinateSystem, ::ExtractionRequiredComponent) =
        cs

    @compdef struct ExtractionNonContainerComponent <: Component
        name = "req"
        style
        width::Float64
        eltype = Float64
    end
    SchematicDrivenLayout._geometry!(
        cs::CoordinateSystem,
        ::ExtractionNonContainerComponent
    ) = cs

    @testset "Complete detached extraction" begin
        source = ParameterSet()
        source.globals.process = "fab-v3"
        source.templates.qubit.cap_width = 24μm
        source.custom.revision = 7
        source.components.stale.width = 999μm

        g = SchematicGraph("chip", source)
        assembly = ExtractionComposite(cap_length=700μm)
        add_node!(g, assembly; base_id="module.q1")
        shared = ExampleRectangleIsland(name="shared", cap_width=40μm)
        add_node!(g, shared; base_id="q2")
        add_node!(g, shared; base_id="q3")

        extracted = extract_parameter_set(g)

        @test extracted.path == ""
        @test isempty(extracted.accessed)
        @test extracted.globals.process == "fab-v3"
        @test extracted.templates.qubit.cap_width == 24μm
        @test extracted.custom.revision == 7
        @test !haskey(extracted.data["components"], "stale")

        # Dotted IDs become nested namespaces. Supported parent defaults and
        # overrides are represented; component-valued parameters are omitted.
        q1 = extracted.components.module.q1
        @test q1.name == "assembly"
        @test q1.cap_length == 700μm
        @test !haskey(q1.data, "template")
        @test !haskey(q1.data, "templates")

        # Accessing the composite child realizes its lazy graph and captures
        # the child's final parameters, including the forwarded parent value.
        @test q1.island.name == "island"
        @test q1.island.cap_width == 30μm
        @test q1.island.cap_length == 700μm

        @test extracted.components.q2.cap_width == 40μm
        @test extracted.components.q3.cap_width == 40μm

        extracted.globals.process = "changed"
        extracted.templates.qubit.cap_width = 100μm
        extracted.components.q2.cap_width = 10μm
        @test source.globals.process == "fab-v3"
        @test source.templates.qubit.cap_width == 24μm
        @test parameters(shared).cap_width == 40μm
        @test parameter_set(g) === source
    end

    @testset "Unsupported Point is omitted" begin
        g = SchematicGraph("spacer")
        add_node!(g, Spacer(10μm, 20μm); base_id="anchor")

        extracted = extract_parameter_set(g)
        @test extracted.components.anchor.name == "spacer"
        @test !haskey(extracted.components.anchor.data, "p1")

        io = IOBuffer()
        @test save_parameter_set(io, extracted) === io
        reloaded = ParameterSet(IOBuffer(take!(io)))
        @test reloaded.components.anchor.name == "spacer"
        @test !haskey(reloaded.components.anchor.data, "p1")
    end

    @testset "Ordinary Array is retained" begin
        component = ExtractionArrayComponent()
        g = SchematicGraph("array")
        add_node!(g, component; base_id="route")

        extracted = extract_parameter_set(g)
        @test extracted.components.route.offsets == [0μm, 25μm]
        @test !haskey(extracted.components.route.data, "unsupported_points")
        @test !haskey(extracted.components.route.data, "mixed_values")
        @test extracted.components.route.settings.gain == 2
        @test !haskey(extracted.components.route.settings.data, "origin")
        @test !haskey(extracted.components.route.data, "unsupported_settings")
        @test !haskey(extracted.components.route.data, "unsupported_matrix")

        # Non-`Vector` `AbstractVector`s (ranges, views) are materialized as
        # plain vectors rather than dropped.
        @test extracted.components.route.stepped_offsets == [0μm, 25μm, 50μm]
        @test extracted.components.route.stepped_offsets isa Vector
        @test extracted.components.route.counted_indices == [1, 2, 3]
        @test extracted.components.route.counted_indices isa Vector
        @test extracted.components.route.viewed_offsets == [0μm, 25μm]
        @test extracted.components.route.viewed_offsets isa Vector
        # `Point` is a `StaticVector`, so it stays omitted instead of becoming
        # a two-element coordinate array.
        @test !haskey(extracted.components.route.data, "unsupported_point")

        push!(extracted.components.route.offsets, 50μm)
        @test parameters(component).offsets == [0μm, 25μm]

        io = IOBuffer()
        save_parameter_set(io, extracted)
        reloaded = ParameterSet(IOBuffer(take!(io)))
        @test reloaded.components.route.stepped_offsets == [0μm, 25μm, 50μm]
        @test reloaded.components.route.counted_indices == [1, 2, 3]
        @test reloaded.components.route.viewed_offsets == [0μm, 25μm]
    end

    @testset "Extraction without attached source and YAML round-trip" begin
        g = SchematicGraph("bare")
        add_node!(
            g,
            ExampleRectangleIsland(name="island", cap_width=41μm);
            base_id="island"
        )

        extracted = extract_parameter_set(g)
        @test isempty(extracted.globals.data)
        @test extracted.components.island.cap_width == 41μm
        @test extracted.components.island.cap_length ==
              parameters(ExampleRectangleIsland()).cap_length
        @test extracted.components.island.junction_pos == :bottom

        io = IOBuffer()
        save_parameter_set(io, extracted)
        reloaded = ParameterSet(IOBuffer(take!(io)))
        @test reloaded.components.island.cap_width == 41μm
        @test reloaded.components.island.cap_length ==
              parameters(ExampleRectangleIsland()).cap_length
        @test reloaded.components.island.junction_pos == :bottom
    end

    @testset "Component path collision" begin
        g = SchematicGraph("collision")
        add_node!(g, ExtractionCollisionComposite())
        err = try
            extract_parameter_set(g)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("components.collision.child", err.msg)
        @test occursin("parameter leaf", err.msg)

        merge_g = SchematicGraph("merge_collision")
        add_node!(
            merge_g,
            ExampleRectangleIsland(name="nested");
            base_id="parent.settings.nested"
        )
        add_node!(merge_g, ExampleRectangleIsland(name="child"); base_id="parent.child")
        add_node!(merge_g, ExtractionMergeCollisionComponent(); base_id="parent")
        merge_err = try
            extract_parameter_set(merge_g)
            nothing
        catch e
            e
        end
        @test merge_err isa ArgumentError
        @test occursin("components.parent.child", merge_err.msg)
        @test occursin("parameter leaf", merge_err.msg)
    end

    @testset "NamedTuple parameter round-trips through create_component" begin
        g = SchematicGraph("g")
        add_node!(g, ExtractionNamedTupleComponent(; style=(; trace=1μm, gap=2μm)))
        ps = extract_parameter_set(g)
        @test ps.components.line.style.trace == 1μm

        c = create_component(ExtractionNamedTupleComponent, ps, "components.line")
        @test c.style.trace == 1μm
        @test c.style.gap == 2μm
        @test "components.line.style.trace" in ps.accessed
        @test "components.line.style.gap" in ps.accessed
    end

    @testset "Partial NamedTuple namespace merges with defaults" begin
        ps = ParameterSet()
        ps.components.line.style.trace = 3μm
        c = create_component(ExtractionNamedTupleComponent, ps, "components.line")
        @test c.style.trace == 3μm
        @test c.style.gap == 6μm

        c2 = create_component(ExtractionNamedTupleComponent, ps.components.line)
        @test c2.style == c.style
    end

    @testset "set_parameters reads NamedTuple namespaces" begin
        ps = ParameterSet()
        ps.components.line.style.gap = 4μm
        template = ExtractionNamedTupleComponent(; style=(; trace=7μm, gap=6μm))
        c = set_parameters(template, ps, "components.line")
        @test c.style.trace == 7μm
        @test c.style.gap == 4μm
        @test "components.line.style.gap" in ps.accessed
    end

    @testset "Unknown key in a NamedTuple namespace is an ArgumentError" begin
        T = ExtractionNestedNamedTupleComponent
        for (set!, typo) in (
            (ps -> (ps.components.line.style.trce = 3μm), "components.line.style.trce"),
            (ps -> (ps.components.line.style.inner.c = 5), "components.line.style.inner.c")
        )
            ps = ParameterSet()
            set!(ps)
            @test_throws ArgumentError create_component(T, ps, "components.line")
            @test_throws ArgumentError create_component(T, ps.components.line)
            @test_throws ArgumentError set_parameters(T(), ps, "components.line")
            @test !(typo in ps.accessed)
        end
        # a sub-namespace under a scalar field is rejected too
        ps = ParameterSet()
        ps.components.line.style.trace.x = 1μm
        @test_throws ArgumentError create_component(T, ps, "components.line")
    end

    @testset "Empty NamedTuple defaults accept any namespace keys" begin
        ps = ParameterSet()
        ps.components.line.meta.anything = 1
        ps.components.line.meta.deeper.k = 2
        ps.components.line.style.extra.x = 3
        c = create_component(ExtractionNestedNamedTupleComponent, ps, "components.line")
        @test c.meta.anything == 1
        @test c.meta.deeper.k == 2
        @test c.style.extra.x == 3
        @test c.style.trace == 10μm
        @test "components.line.meta.deeper.k" in ps.accessed
    end

    @testset "Required NamedTuple and Dict parameters read from namespaces" begin
        T = ExtractionRequiredComponent
        ps = ParameterSet()
        ps.components.req.style.trace = 5μm
        ps.components.req.labels.a = 1
        ps.components.req.tags.b = 2
        for c in (
            create_component(T, ps, "components.req"),
            create_component(T, ps.components.req)
        )
            @test c.style == (; trace=5μm)
            @test c.labels == Dict{Symbol, Any}(:a => 1)
            @test c.tags == Dict{String, Any}("b" => 2)
        end
        @test "components.req.style.trace" in ps.accessed
        @test "components.req.labels.a" in ps.accessed
        @test "components.req.tags.b" in ps.accessed

        g = SchematicGraph("g")
        add_node!(
            g,
            T(;
                style=(; trace=5μm, gap=(; x=1)),
                labels=Dict{Symbol, Any}(:a => 1),
                tags=Dict{String, Any}("b" => 2)
            )
        )
        extracted = extract_parameter_set(g)
        c = create_component(T, extracted, "components.req")
        @test c.style.trace == 5μm
        @test c.style.gap == (; x=1)
        @test c.labels == Dict{Symbol, Any}(:a => 1)
        @test c.tags == Dict{String, Any}("b" => 2)
    end

    @testset "Namespace for a non-container parameter is an ArgumentError" begin
        T = ExtractionNonContainerComponent
        for set! in (
            ps -> (ps.components.req.style.trace = 5μm),  # required, untyped
            ps -> (ps.components.req.width.x = 1.0),      # required, ::Float64
            ps -> (ps.components.req.eltype.x = 1)        # Type-valued default
        )
            ps = ParameterSet()
            set!(ps)
            @test_throws ArgumentError create_component(T, ps, "components.req")
            @test_throws ArgumentError create_component(T, ps.components.req)
        end
    end

    @testset "Dict parameter round-trips through create_component" begin
        # `extract_parameter_set` writes Dict parameters as namespaces too
        g = SchematicGraph("g")
        add_node!(
            g,
            ExtractionArrayComponent(;
                name="route",
                settings=Dict{String, Any}(
                    "gain" => 5,
                    "nested" => Dict{String, Any}("k" => 1)
                )
            )
        )
        ps = extract_parameter_set(g)
        c = create_component(ExtractionArrayComponent, ps, "components.route")
        @test c.settings ==
              Dict{String, Any}("gain" => 5, "nested" => Dict{String, Any}("k" => 1))
        @test "components.route.settings.gain" in ps.accessed
        @test "components.route.settings.nested.k" in ps.accessed
        # the namespace replaces the Dict (no merge), with the parameter's key type
        ps.components.route.settings = Dict{String, Any}("other" => 1)
        @test create_component(ExtractionArrayComponent, ps, "components.route").settings ==
              Dict{String, Any}("other" => 1)
        template = ExtractionArrayComponent(; settings=Dict{Symbol, Any}(:gain => 2))
        @test set_parameters(template, ps, "components.route").settings ==
              Dict{Symbol, Any}(:other => 1)
    end

    @testset "Dict parameter with Any keys round-trips with String keys" begin
        T = ExtractionAnyDictComponent
        g = SchematicGraph("g")
        add_node!(g, T())
        ps = extract_parameter_set(g)
        @test isempty(create_component(T, ps, "components.ad").meta)
        @test isempty(set_parameters(T(), ps, "components.ad").meta)
        ps.components.ad.meta.k = 1
        @test create_component(T, ps, "components.ad").meta == Dict("k" => 1)
        @test set_parameters(T(), ps, "components.ad").meta == Dict("k" => 1)
    end

    @testset "Dict nested in a NamedTuple parameter round-trips" begin
        T = ExtractionNestedNamedTupleComponent
        g = SchematicGraph("g")
        add_node!(g, T())
        ps = extract_parameter_set(g)
        c = create_component(T, ps, "components.line")
        @test c.style.labels isa Dict{Symbol}
        @test c.style.labels == T().style.labels
        @test c.style.inner.a == 1

        ps.components.line.style.labels.other = 2
        c = set_parameters(T(), ps, "components.line")
        @test c.style.labels isa Dict{Symbol}
        @test c.style.labels[:other] == 2
    end

    @testset "Namespace naming a non-NamedTuple parameter is an error" begin
        # a list/scalar parameter written as a mapping used to keep its default silently
        ps = ParameterSet()
        ps.components.route.offsets.x = 1μm
        @test_throws ArgumentError create_component(
            ExtractionArrayComponent,
            ps,
            "components.route"
        )
        @test_throws ArgumentError set_parameters(
            ExtractionArrayComponent(),
            ps,
            "components.route"
        )
        # sub-component namespaces (keys that are not parameters) are still ignored
        ps.components.route.child.x = 1μm
        ps2 = ParameterSet()
        ps2.components.route.child.x = 1μm
        @test create_component(ExtractionArrayComponent, ps2, "components.route") isa
              ExtractionArrayComponent
    end

    @testset "Address resolving to a leaf is an ArgumentError" begin
        ps = ParameterSet()
        ps.components.line.style.trace = 3μm
        @test_throws ArgumentError create_component(
            ExtractionNamedTupleComponent,
            ps,
            "components.line.style.trace"
        )
        @test_throws ArgumentError create_component(ExtractionNamedTupleComponent, ps, "")
        @test_throws ParameterKeyError create_component(
            ExtractionNamedTupleComponent,
            ps,
            "components.missing"
        )
    end
end

@testitem "ParameterSet YAML IO" setup = [CommonTestSetup] begin
    using DeviceLayout.SchematicDrivenLayout:
        ParameterSet, resolve, leaf_params, save_parameter_set, load_parameter_set
    using YAML
    using Unitful: μm, ustrip, unit

    @testset "save_parameter_set to IO" begin
        ps = ParameterSet()
        ps.globals.version = 1
        ps.globals.process_node = "fab_v3"
        ps.globals.junction_pos = :bottom
        ps.components.cap.finger_length = 150μm
        ps.components.cap.finger_count = 6

        io = IOBuffer()
        save_parameter_set(io, ps)
        yaml_str = String(take!(io))

        # Unitful quantities use plain YAML scalars.
        @test contains(yaml_str, "finger_length: 150μm") ||
              contains(yaml_str, "finger_length: 150.0μm")
        # Ordinary strings retain YAML.jl's default quoting.
        @test contains(yaml_str, "process_node: \"fab_v3\"")
        @test contains(yaml_str, "junction_pos: !symbol \"bottom\"")
        # Plain numbers stay as numbers
        @test contains(yaml_str, "finger_count: 6")
        @test contains(yaml_str, "version: 1")

        reloaded = ParameterSet(IOBuffer(yaml_str))
        @test reloaded.globals.process_node == "fab_v3"
        @test reloaded.globals.junction_pos == :bottom
    end

    @testset "ParameterSet from IO" begin
        yaml_str = """
        globals:
          version: 2
        components:
          qubit:
            cap_width: 300μm
            cap_gap: 20μm
            finger_count: 4
        """
        io = IOBuffer(yaml_str)
        ps = ParameterSet(io)

        @test ps.globals.version == 2
        @test ps.components.qubit.cap_width == 300μm
        @test ps.components.qubit.cap_gap == 20μm
        @test ps.components.qubit.finger_count == 4
    end

    @testset "YAML anchors and merge keys" begin
        yaml_str = """
        globals:
          version: 1
        templates:
          qubit: &qubit
            cap_width: 24μm
            cap_length: 520μm
            cap_gap: 30μm
            routing:
              offsets: [0μm, 25μm]
        components:
          q1:
            <<: *qubit
            cap_length: 600μm
        """
        ps = ParameterSet(IOBuffer(yaml_str))

        @test ps.components.q1.cap_width == 24μm
        @test ps.components.q1.cap_length == 600μm
        @test ps.components.q1.cap_gap == 30μm
        push!(ps.components.q1.routing.offsets, 50μm)
        @test ps.templates.qubit.routing.offsets == [0μm, 25μm]
    end

    @testset "ParameterSet from IO parses unit arrays" begin
        # Each element is its own YAML scalar (`0μm`), so the array walk in
        # `_parse_units!` converts them element-wise to ContextUnits quantities.
        yaml_str = """
        components:
          routing:
            pad_offsets: [0μm, 25μm, 50μm]
        """
        ps = ParameterSet(IOBuffer(yaml_str))

        offsets = ps.components.routing.pad_offsets
        @test offsets == [0μm, 25μm, 50μm]
        @test all(x -> x isa Unitful.Quantity, offsets)
        @test all(x -> Unitful.unit(x) isa Unitful.ContextUnits, offsets)
        @test leaf_params(ps.components.routing).pad_offsets == offsets
    end

    @testset "Ordinary arrays save and reload" begin
        ps = ParameterSet()
        ps.components.routing.pad_offsets = [0μm, 25μm, 50μm]

        io = IOBuffer()
        save_parameter_set(io, ps)
        reloaded = ParameterSet(IOBuffer(take!(io)))

        @test reloaded.components.routing.pad_offsets == [0μm, 25μm, 50μm]
    end

    @testset "Unsupported array-like values fail clearly" begin
        point_ps = ParameterSet()
        point_ps.components.anchor.p1 = Point(10μm, 20μm)
        @test_throws ArgumentError save_parameter_set(IOBuffer(), point_ps)

        matrix_ps = ParameterSet()
        matrix_ps.components.routing.offsets = [0μm 25μm; 50μm 75μm]
        @test_throws ArgumentError save_parameter_set(IOBuffer(), matrix_ps)
    end

    @testset "Factored unit after a flow sequence is not valid YAML" begin
        # `[0, 25, 50]μm` is not a YAML scalar: a token after the closing `]` of
        # a flow sequence is a syntax error, so YAML.load rejects it before any
        # unit conversion can run. We deliberately do not preprocess this
        # notation - write the unit on each element (`[0μm, 25μm, 50μm]`).
        yaml_str = """
        components:
          routing:
            pad_offsets: [0, 25, 50]μm
        """
        @test_throws YAML.ParserError ParameterSet(IOBuffer(yaml_str))
    end

    @testset "Bare unit strings are preserved as strings" begin
        # Strings that `Unitful.uparse` recognizes as bare units (not Quantities)
        # must NOT be coerced - `process_node: "s"` should stay the string "s",
        # not become the seconds unit.
        yaml_str = """
        globals:
          process_node: "s"
          lithography: "m"
          label: "cm"
          comment: "not a unit at all"
        components:
          cap:
            finger_length: 150μm
            notes: "μm"
        """
        io = IOBuffer(yaml_str)
        ps = ParameterSet(io)

        @test ps.globals.process_node == "s"
        @test ps.globals.lithography == "m"
        @test ps.globals.label == "cm"
        @test ps.globals.comment == "not a unit at all"
        @test ps.components.cap.notes == "μm"
        # But a genuine quantity with magnitude + unit is still converted
        @test ps.components.cap.finger_length == 150μm
    end

    @testset "IO round-trip with Unitful" begin
        ps = ParameterSet()
        ps.globals.process_node = "fab_v3"
        ps.components.jj.junction_width = 1μm
        ps.components.jj.junction_lead_gap = 0.5μm
        ps.components.jj.count = 2

        # Write
        io = IOBuffer()
        save_parameter_set(io, ps)
        yaml_bytes = take!(io)

        # Read back
        ps2 = ParameterSet(IOBuffer(yaml_bytes))

        @test ps2.globals.process_node == "fab_v3"
        @test ps2.components.jj.junction_width == 1μm
        @test ps2.components.jj.junction_lead_gap == 0.5μm
        @test ps2.components.jj.count == 2
    end

    @testset "IO round-trip with a Unitful array" begin
        # Arrays of quantities serialize element-wise to unit strings and parse
        # back element-wise, so the vector survives the round-trip with its
        # values intact and re-enters as ContextUnits quantities.
        ps = ParameterSet()
        ps.components.routing.pad_offsets = [0μm, 25μm, 50μm]

        io = IOBuffer()
        save_parameter_set(io, ps)
        yaml_bytes = take!(io)

        ps2 = ParameterSet(IOBuffer(yaml_bytes))

        offsets = ps2.components.routing.pad_offsets
        @test offsets == [0μm, 25μm, 50μm]
        @test all(x -> x isa Unitful.Quantity, offsets)
        @test all(x -> Unitful.unit(x) isa Unitful.ContextUnits, offsets)
    end

    @testset "ParameterSet from IO with path" begin
        yaml_str = """
        globals:
          version: 1
        components:
          res:
            length: 500μm
        """
        io = IOBuffer(yaml_str)
        ps = ParameterSet(io, "my_design.yaml")

        @test ps.path == "my_design.yaml"
        @test ps.components.res.length == 500μm
    end

    @testset "File round-trip" begin
        ps = ParameterSet()
        ps.globals.version = 1
        ps.components.cap.width = 150μm
        ps.components.cap.gap = 3μm
        ps.components.cap.count = 6

        path = joinpath(tdir, "test_ps.yaml")
        save_parameter_set(path, ps)

        ps2 = ParameterSet(path)
        @test ps2.path == path
        @test ps2.globals.version == 1
        @test ps2.components.cap.width == 150μm
        @test ps2.components.cap.gap == 3μm
        @test ps2.components.cap.count == 6
    end

    @testset "load_parameter_set from file path" begin
        ps = ParameterSet()
        ps.globals.version = 7
        ps.components.cap.width = 150μm
        path = joinpath(tdir, "loader_ps.yaml")
        save_parameter_set(path, ps)

        # The named counterpart to save_parameter_set: loads the YAML file at `path`.
        loaded = load_parameter_set(path)
        @test loaded.path == path
        @test loaded.globals.version == 7
        @test loaded.components.cap.width == 150μm
    end

    @testset "Nested namespaces round-trip" begin
        ps = ParameterSet()
        ps.components.transmon.island.cap_length = 520μm
        ps.components.transmon.island.cap_width = 24μm
        ps.components.transmon.junction.junction_width = 1μm

        io = IOBuffer()
        save_parameter_set(io, ps)
        ps2 = ParameterSet(IOBuffer(take!(io)))

        @test ps2.components.transmon.island.cap_length == 520μm
        @test ps2.components.transmon.island.cap_width == 24μm
        @test ps2.components.transmon.junction.junction_width == 1μm
    end

    @testset "Parsed lengths share DeviceLayout's promotion context" begin
        # `Unitful.uparse` returns FreeUnits quantities (promotion target `m`),
        # which mismatch DeviceLayout's ContextUnits (target `nm` or `μm`).
        # Mixing them through `+` (e.g. inside `layer_z`) used to fail with
        # `MethodError: no method matching (::FreeUnits{(m,), 𝐋, nothing})()` -
        # see https://github.com/JuliaPhysics/Unitful.jl/pull/845. Lengths
        # parsed from YAML must therefore enter the system already wrapped in
        # the package's preferred context via `DeviceLayout.uparse`.
        yaml_str = """
        components:
          cap:
            finger_length: 150μm
            t_chip: 525μm
            inv_length: 1/μm
        """
        ps = ParameterSet(IOBuffer(yaml_str))
        v = ps.components.cap.finger_length

        @test v isa Unitful.Quantity
        @test Unitful.unit(v) isa Unitful.ContextUnits
        # The parsed length must add cleanly to a value carrying the package's
        # preferred context - this was the operation that previously threw.
        @test (v + 1 * DeviceLayout.PreferredUnits.UPREFERRED) isa Unitful.Quantity

        # Compound expressions involving length symbols must also resolve
        # against PreferredUnits so the embedded length carries ContextUnits.
        @test ps.components.cap.inv_length isa Unitful.Quantity

        # Reproduce the original `level_z` failure path: mixing YAML-loaded
        # chip thicknesses (parsed as μm) with package-internal nm-targeted
        # ContextUnits inside the same arithmetic chain. Pre-fix this raised
        # the FreeUnits MethodError on the second `+`/`-`.
        t_chips = [v, v]
        t_gap = ps.components.cap.t_chip
        nm_value = 1 * DeviceLayout.nm
        z = sum(t_chips) + t_gap - nm_value
        @test (z + nm_value) isa Unitful.Quantity
    end

    @testset "uparse gives the result of Unitful.uparse without eval" begin
        # `DeviceLayout.uparse` must not `eval` (it would throw in a precompile workload)
        for str in (
            "400.0μm",
            "-2.5mm",
            "1/μm",
            "3μm^2",
            "2μm^-1",
            "1//2*nm",
            "√(4)*s",
            "sqrt(9)Hz",
            "(1+2)*fH",
            "1.0*dB",
            "m/s",
            "(μm, s)"
        )
            ref = try # the implementation with `eval`
                Unitful.uparse(str; unit_context=DeviceLayout.PreferredUnits)
            catch
                Unitful.uparse(str)
            end
            @test DeviceLayout.uparse(str) === ref
        end
        @test_throws ArgumentError DeviceLayout.uparse("exp(1)")
        @test_throws ArgumentError DeviceLayout.uparse("foo")
    end
end

@testitem "Composite ParameterSet flow" setup = [CommonTestSetup] begin
    using .SchematicDrivenLayout
    import .SchematicDrivenLayout: ParameterSet, parameter_set
    using DeviceLayout.SchematicDrivenLayout.ExamplePDK.Transmons: ExampleRectangleIsland
    using DeviceLayout.SchematicDrivenLayout.ExamplePDK.SimpleJunctions:
        ExampleSimpleJunction
    using Unitful: μm

    @compdef struct PSFlowTestTransmon <: CompositeComponent
        name = "ps_flow_transmon"
        junction_gap = 12μm
    end

    # A component-valued parameter named like the subcomponent's namespace
    @compdef struct PSFlowComponentParamComposite <: CompositeComponent
        name = "ft"
        island = ExampleRectangleIsland(name="island", cap_width=30μm)
    end
    function SchematicDrivenLayout._build_subcomponents(c::PSFlowComponentParamComposite)
        ps = parameter_set(c._graph)
        return (set_parameters(c.island, ps, "components.ft.island"),)
    end
    SchematicDrivenLayout._graph!(
        g::SchematicGraph,
        ::PSFlowComponentParamComposite,
        subcomps::NamedTuple
    ) = add_node!(g, subcomps.island)

    # A composite that stores no private `_graph`, like `BasicCompositeComponent`
    struct PSFlowGraphlessComposite <: CompositeComponent
        name::String
        gap::typeof(1.0μm)
    end
    PSFlowGraphlessComposite(; name="graphless", gap=1.0μm) =
        PSFlowGraphlessComposite(name, gap)
    SchematicDrivenLayout.default_parameters(::Type{PSFlowGraphlessComposite}) =
        (; name="graphless", gap=1.0μm)

    function SchematicDrivenLayout._build_subcomponents(tr::PSFlowTestTransmon)
        ps = parameter_set(tr._graph)
        @assert ps !== nothing "regression for MR issue #1: composite _graph missing PS"
        island = create_component(
            ExampleRectangleIsland,
            ps,
            "components.ps_flow_transmon.island"
        )
        island = set_parameters(island, junction_gap=tr.junction_gap)
        junction = create_component(
            ExampleSimpleJunction,
            ps,
            "components.ps_flow_transmon.junction"
        )
        junction = set_parameters(junction; ground_island_length=tr.junction_gap)
        return (island, junction)
    end

    function SchematicDrivenLayout._graph!(
        g::SchematicGraph,
        cc::PSFlowTestTransmon,
        subcomps::NamedTuple
    )
        n = add_node!(g, subcomps.island)
        fuse!(g, n => :junction, subcomps.junction => :island)
        return g
    end
    SchematicDrivenLayout.map_hooks(::Type{PSFlowTestTransmon}) =
        Dict{Pair{Int, Symbol}, Symbol}()

    @composite_variant PSFlowTestTransmonVariant PSFlowTestTransmon new_defaults =
        (; junction_gap=20μm)

    @testset "PS propagates into composite _graph" begin
        ps = ParameterSet()
        ps.components.ps_flow_transmon.junction_gap = 15μm
        ps.components.ps_flow_transmon.island.cap_width = 42μm
        ps.components.ps_flow_transmon.island.cap_length = 600μm
        ps.components.ps_flow_transmon.junction.junction_width = 2μm
        ps.components.ps_flow_transmon.junction.junction_lead_gap = 2μm

        tr = create_component(PSFlowTestTransmon, ps, "components.ps_flow_transmon")
        # PS is threaded into the composite's private graph - the core fix.
        @test parameter_set(tr._graph) === ps
        # Composite's own leaf consumed by create_component.
        @test tr.junction_gap == 15μm

        # Triggering graph(tr) runs _build_subcomponents, which reads the PS.
        g_inner = graph(tr)
        @test g_inner === tr._graph
        comps = components(tr)
        @test length(comps) == 2

        island = comps[1]
        junction = comps[2]
        @test island isa ExampleRectangleIsland
        @test junction isa ExampleSimpleJunction
        # Leaf parameters from the PS were applied to the subcomponents.
        @test parameters(island).cap_width == 42μm
        @test parameters(island).cap_length == 600μm
        @test parameters(junction).junction_width == 2μm
        # Shared parameter forwarded via `set_parameters` from the composite.
        @test parameters(island).junction_gap == 15μm
        @test parameters(junction).ground_island_length == 15μm

        # Access tracking records qualified paths (both the composite's own
        # leaf and the subcomponent leaves).
        @test "components.ps_flow_transmon.junction_gap" in ps.accessed
        @test "components.ps_flow_transmon.island.cap_width" in ps.accessed
        @test "components.ps_flow_transmon.junction.junction_width" in ps.accessed
    end

    @testset "PS propagates into composite variant _graph" begin
        ps = ParameterSet()
        ps.components.ps_flow_transmon.junction_gap = 15μm
        ps.components.ps_flow_transmon.island.cap_width = 42μm
        ps.components.ps_flow_transmon.junction.junction_width = 2μm

        base = create_component(PSFlowTestTransmon, ps, "components.ps_flow_transmon")
        @test parameter_set(base._graph) === ps

        tr = create_component(PSFlowTestTransmonVariant, ps, "components.ps_flow_transmon")
        @test parameter_set(tr._graph) === ps
        @test !haskey(parameters(tr), :_graph)
        # PS leaf overrides the variant default.
        @test tr.junction_gap == 15μm

        # The base `_build_subcomponents` sees the PS (it asserts on `nothing`).
        island, junction = components(tr)
        @test parameters(island).cap_width == 42μm
        @test parameters(junction).junction_width == 2μm
        @test parameters(island).junction_gap == 15μm
        @test "components.ps_flow_transmon.island.cap_width" in ps.accessed

        # Without a PS, the variant's graph has none.
        @test isnothing(parameter_set(PSFlowTestTransmonVariant()._graph))
    end

    @testset "set_parameters keeps the composite's ParameterSet" begin
        ps = ParameterSet()
        ps.components.ps_flow_transmon.junction_gap = 15μm
        ps.components.ps_flow_transmon.island.cap_width = 42μm
        ps.components.ps_flow_transmon.junction.junction_width = 2μm

        for T in (PSFlowTestTransmon, PSFlowTestTransmonVariant)
            tr = create_component(T, ps, "components.ps_flow_transmon")
            tr2 = set_parameters(tr; junction_gap=20μm)
            @test tr2.junction_gap == 20μm
            @test parameter_set(tr2._graph) === ps
            island, junction = components(tr2)
            @test parameters(island).cap_width == 42μm
            @test parameters(island).junction_gap == 20μm
            # a renamed composite gets a graph named after the new name
            tr3 = set_parameters(tr; name="renamed")
            @test name(tr3) == "renamed"
            @test startswith(name(tr3._graph), "renamed")
            @test parameter_set(tr3._graph) === ps
        end
        # without a ParameterSet nothing changes
        plain = set_parameters(PSFlowTestTransmon(); junction_gap=20μm)
        @test isnothing(parameter_set(plain._graph))
    end

    @testset "set_parameters(c, ps, address) attaches ps to the composite" begin
        ps1 = ParameterSet()
        ps1.components.ps_flow_transmon.island.cap_width = 42μm
        ps1.components.ps_flow_transmon.junction.junction_width = 1μm
        ps2 = ParameterSet()
        ps2.components.ps_flow_transmon.junction_gap = 15μm
        ps2.components.ps_flow_transmon.island.cap_width = 99μm
        ps2.components.ps_flow_transmon.junction.junction_width = 2μm

        for T in (PSFlowTestTransmon, PSFlowTestTransmonVariant)
            # replaces a ParameterSet already attached
            tr = create_component(T, ps1, "components.ps_flow_transmon")
            tr2 = set_parameters(tr, ps2, "components.ps_flow_transmon")
            @test parameter_set(tr2._graph) === ps2
            @test tr2.junction_gap == 15μm
            @test parameters(components(tr2)[1]).cap_width == 99μm

            # attaches one where there was none; kwargs still win
            tr3 = set_parameters(T(), ps2, "components.ps_flow_transmon"; junction_gap=5μm)
            @test parameter_set(tr3._graph) === ps2
            @test tr3.junction_gap == 5μm
            @test parameters(components(tr3)[1]).cap_width == 99μm
        end
    end

    @testset "Component-valued parameter namespace is left to the subcomponent" begin
        T = PSFlowComponentParamComposite
        ps = ParameterSet()
        ps.components.ft.island.cap_length = 600μm
        for c in (
            create_component(T, ps, "components.ft"),
            set_parameters(T(), ps, "components.ft")
        )
            island = only(components(c))
            @test parameters(island).cap_length == 600μm
            @test parameters(island).cap_width == 30μm
        end

        g = SchematicGraph("g", ps)
        add_node!(g, create_component(T, ps, "components.ft"))
        extracted = extract_parameter_set(g)
        island = only(components(create_component(T, extracted, "components.ft")))
        @test parameters(island).cap_length == 600μm
        @test parameters(island).cap_width == 30μm
    end

    @testset "set_parameters on a composite without a `_graph` field" begin
        c = PSFlowGraphlessComposite()
        @test set_parameters(c; gap=2.0μm).gap == 2.0μm
        @test name(set_parameters(c, "renamed")) == "renamed"
        ps = ParameterSet()
        ps.components.graphless.gap = 3.0μm
        @test set_parameters(c, ps, "components.graphless").gap == 3.0μm
        @test "components.graphless.gap" in ps.accessed
    end

    @testset "Composite address resolving to a leaf is an ArgumentError" begin
        ps = ParameterSet()
        ps.components.ps_flow_transmon.junction_gap = 15μm
        @test_throws ArgumentError create_component(
            PSFlowTestTransmon,
            ps,
            "components.ps_flow_transmon.junction_gap"
        )
        @test_throws ArgumentError create_component(PSFlowTestTransmon, ps, "")
        @test_throws ParameterKeyError create_component(
            PSFlowTestTransmon,
            ps,
            "components.nope"
        )
    end

    @testset "Top-level plan runs end-to-end" begin
        ps = ParameterSet()
        ps.components.ps_flow_transmon.junction_gap = 10μm
        ps.components.ps_flow_transmon.island.cap_width = 30μm
        ps.components.ps_flow_transmon.island.cap_length = 500μm
        ps.components.ps_flow_transmon.junction.junction_width = 1μm

        g = SchematicGraph("chip", ps)
        tr = create_component(PSFlowTestTransmon, ps, "components.ps_flow_transmon")
        add_node!(g, tr)
        # The real regression - `plan(g)` would previously throw inside
        # `_build_subcomponents` because `parameter_set(tr._graph)` was nothing.
        floorplan = plan(g; log_dir=nothing)
        @test floorplan !== nothing
    end

    @testset "Chained-dot composite form is rejected" begin
        ps = ParameterSet()
        ps.components.ps_flow_transmon.junction_gap = 11μm
        # Scoped view has no reference to the root PS - the helpful error
        # points back to the address-string form.
        @test_throws "address form" create_component(
            PSFlowTestTransmon,
            ps.components.ps_flow_transmon
        )
        @test_throws ArgumentError create_component(
            PSFlowTestTransmon,
            ps.components.ps_flow_transmon
        )
    end
end

@testitem "set_parameters with template + ParameterSet" setup = [CommonTestSetup] begin
    using .SchematicDrivenLayout
    import .SchematicDrivenLayout:
        ParameterSet, ParameterKeyError, parameter_set, parameters, set_parameters
    using DeviceLayout.SchematicDrivenLayout.ExamplePDK.Transmons: ExampleRectangleIsland
    using DeviceLayout.SchematicDrivenLayout.ExamplePDK.SimpleJunctions:
        ExampleSimpleJunction
    using Unitful: μm

    # Composite that declares subcomponent templates via the NamedTuple convention.
    # `_build_subcomponents` overlays PS on top of each template (templates-aliasing)
    # and then applies composite-level overrides via the keyword arguments.
    @compdef struct TestTemplatesTransmon <: CompositeComponent
        name = "template_transmon"
        junction_gap = 12μm
        templates = (
            island=ExampleRectangleIsland(name="island", cap_width=30μm),
            junction=ExampleSimpleJunction(name="junction")
        )
    end

    function SchematicDrivenLayout._build_subcomponents(tr::TestTemplatesTransmon)
        ps = parameter_set(tr._graph)
        island = set_parameters(tr.templates.island, ps, "components.$(name(tr)).island")
        island = set_parameters(island; junction_gap=tr.junction_gap)
        junction =
            set_parameters(tr.templates.junction, ps, "components.$(name(tr)).junction")
        junction = set_parameters(junction; ground_island_length=tr.junction_gap)
        return (island, junction)
    end

    function SchematicDrivenLayout._graph!(
        g::SchematicGraph,
        cc::TestTemplatesTransmon,
        subcomps::NamedTuple
    )
        n = add_node!(g, subcomps.island)
        fuse!(g, n => :junction, subcomps.junction => :island)
        return g
    end
    SchematicDrivenLayout.map_hooks(::Type{TestTemplatesTransmon}) =
        Dict{Pair{Int, Symbol}, Symbol}()

    @testset "Happy path - address form" begin
        ps = ParameterSet()
        ps.components.template_transmon.junction_gap = 15μm
        ps.components.template_transmon.island.cap_length = 600μm
        ps.components.template_transmon.junction.junction_width = 2μm

        tr = create_component(TestTemplatesTransmon, ps, "components.template_transmon")
        island = components(tr)[1]
        junction = components(tr)[2]
        @test parameters(island).cap_length == 600μm
        # Template default for cap_width (30μm) is preserved - PS didn't set it
        @test parameters(island).cap_width == 30μm
        @test parameters(junction).junction_width == 2μm
    end

    @testset "Happy path - scoped form" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm

        template_island = ExampleRectangleIsland(name="island", cap_width=30μm)
        island = set_parameters(template_island, ps.components.template_transmon.island)
        @test parameters(island).cap_length == 600μm
        @test parameters(island).cap_width == 30μm
    end

    @testset "Precedence: template → PS override" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm

        template_island = ExampleRectangleIsland(name="island", cap_width=30μm)
        island = set_parameters(template_island, ps, "components.template_transmon.island")
        # cap_width came from the template (PS didn't set it)
        @test parameters(island).cap_width == 30μm
        # cap_length came from PS
        @test parameters(island).cap_length == 600μm
    end

    @testset "Precedence: composite override wins over PS" begin
        ps = ParameterSet()
        ps.components.template_transmon.junction_gap = 15μm
        # PS tries to set island's junction_gap to 99μm, but the composite then
        # forwards its own `tr.junction_gap` (15μm) on top via the keyword argument.
        ps.components.template_transmon.island.junction_gap = 99μm
        # junction namespace must exist for `set_parameters(..., ps, ".junction")`
        # to resolve; content is irrelevant here.
        ps.components.template_transmon.junction.junction_width = 1μm

        tr = create_component(TestTemplatesTransmon, ps, "components.template_transmon")
        island = components(tr)[1]
        # Composite's forwarded value (15μm) wins over PS's 99μm - documented
        # precedence: template → PS → composite.
        @test parameters(island).junction_gap == 15μm
    end

    @testset "Typo detection - address form" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm
        ps.components.template_transmon.island.fictional_param = 5μm

        template_island = ExampleRectangleIsland(name="island")
        err = try
            set_parameters(template_island, ps, "components.template_transmon.island")
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("fictional_param", err.msg)
        @test occursin("ExampleRectangleIsland", err.msg)
    end

    @testset "Typo detection - scoped form" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm
        ps.components.template_transmon.island.fictional_param = 5μm

        template_island = ExampleRectangleIsland(name="island")
        err = try
            set_parameters(template_island, ps.components.template_transmon.island)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("fictional_param", err.msg)
    end

    @testset "Missing address throws ParameterKeyError" begin
        ps = ParameterSet()
        template_island = ExampleRectangleIsland(name="island")
        @test_throws ParameterKeyError set_parameters(
            template_island,
            ps,
            "components.does_not_exist"
        )
    end

    @testset "Empty address throws actionable ArgumentError" begin
        # `resolve(ps, "")` returns root `ps`; without this guard the scoped
        # form's root rejection would tell the caller to use the address-form
        # they just called. Reject up front with a message that says what
        # `address` should be.
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm
        template_island = ExampleRectangleIsland(name="island")
        err = try
            set_parameters(template_island, ps, "")
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("non-empty", err.msg)
    end

    @testset "Leaf address throws ArgumentError" begin
        # `resolve` returns the leaf scalar, not a namespace; the scoped form
        # cannot consume that, so the address-form must surface the misuse
        # directly rather than falling through to a MethodError.
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm
        template_island = ExampleRectangleIsland(name="island")
        err = try
            set_parameters(
                template_island,
                ps,
                "components.template_transmon.island.cap_length"
            )
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("leaf value", err.msg)
        @test occursin("cap_length", err.msg)
    end

    @testset "set_parameters(c, ::MissingNamespace) throws ParameterKeyError" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm
        template_island = ExampleRectangleIsland(name="island")

        # Direct call: a MissingNamespace as the second argument surfaces the
        # qualified path in a ParameterKeyError rather than a generic MethodError.
        mn = ps.components.does_not_exist
        @test_throws ParameterKeyError("does_not_exist", "components.does_not_exist") set_parameters(
            template_island,
            mn
        )

        # Deeper missing chain: the qualified path tracks the full lookup.
        mn_chain = ps.components.template_transmon.island.fictional.deeper
        @test_throws ParameterKeyError(
            "deeper",
            "components.template_transmon.island.fictional.deeper"
        ) set_parameters(template_island, mn_chain)
    end

    @testset "Combined form: kwargs apply on top of PS overlay" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm
        ps.components.template_transmon.island.junction_gap = 99μm

        template_island = ExampleRectangleIsland(name="island", cap_width=30μm)
        island = set_parameters(
            template_island,
            ps,
            "components.template_transmon.island";
            junction_gap=15μm
        )
        # Template default preserved
        @test parameters(island).cap_width == 30μm
        # PS overlay
        @test parameters(island).cap_length == 600μm
        # kwargs win over PS
        @test parameters(island).junction_gap == 15μm
    end

    @testset "Combined form: ParameterSet as kwarg value is rejected" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm
        ps.parent_component.junction_gap = 15μm

        template_island = ExampleRectangleIsland(name="island")
        # Forgot the leaf: passes a scoped ParameterSet rather than its `.junction_gap`
        @test_throws ArgumentError set_parameters(
            template_island,
            ps,
            "components.template_transmon.island";
            junction_gap=ps.parent_component
        )
    end

    @testset "Combined form: MissingNamespace as kwarg value is rejected" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm
        # No `parent_component` namespace - `ps.parent_component.junction_gap`
        # returns a MissingNamespace.

        template_island = ExampleRectangleIsland(name="island")
        @test_throws ParameterKeyError set_parameters(
            template_island,
            ps,
            "components.template_transmon.island";
            junction_gap=ps.parent_component.junction_gap
        )
    end

    @testset "Root ParameterSet rejected by scoped form" begin
        ps = ParameterSet()
        template_island = ExampleRectangleIsland(name="island")
        @test_throws ArgumentError set_parameters(template_island, ps)
    end

    @testset "Access tracking records PS leaves only" begin
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_length = 600μm

        template_island = ExampleRectangleIsland(name="island", cap_width=30μm)
        @test isempty(ps.accessed)
        _ = set_parameters(template_island, ps, "components.template_transmon.island")
        # PS leaf is tracked with the qualified path
        @test "components.template_transmon.island.cap_length" in ps.accessed
        # Template-only defaults (cap_width, junction_gap, ...) are NOT tracked
        # they never flowed through the PS.
        @test !("components.template_transmon.island.cap_width" in ps.accessed)
        @test !("components.template_transmon.island.junction_gap" in ps.accessed)
    end

    @testset "Access tracking: PS leaf equal to template default is still recorded" begin
        # Documented audit semantics: `accessed` records "the loader read this
        # PS leaf", not "the value differed from the template default".
        ps = ParameterSet()
        ps.components.template_transmon.island.cap_width = 30μm  # same as template

        template_island = ExampleRectangleIsland(name="island", cap_width=30μm)
        _ = set_parameters(template_island, ps, "components.template_transmon.island")
        @test "components.template_transmon.island.cap_width" in ps.accessed
    end

    @testset "Access tracking: PS leaf shadowed by trailing kwarg is still recorded" begin
        # A kwarg that wins over a PS leaf does NOT unmark the leaf — the
        # documented semantics is "PS was read", regardless of what eventually
        # reached the component.
        ps = ParameterSet()
        ps.components.template_transmon.island.junction_gap = 99μm

        template_island = ExampleRectangleIsland(name="island")
        _ = set_parameters(
            template_island,
            ps,
            "components.template_transmon.island";
            junction_gap=15μm
        )
        @test "components.template_transmon.island.junction_gap" in ps.accessed
    end

    @testset "plan(g) runs end-to-end on templates-aliasing composite" begin
        ps = ParameterSet()
        ps.components.template_transmon.junction_gap = 10μm
        ps.components.template_transmon.island.cap_length = 500μm
        ps.components.template_transmon.junction.junction_width = 1μm

        g = SchematicGraph("chip_phase2", ps)
        tr = create_component(TestTemplatesTransmon, ps, "components.template_transmon")
        add_node!(g, tr)
        floorplan = plan(g; log_dir=nothing)
        @test floorplan !== nothing
        # PS values actually flowed to subcomponent fields (not just "plan didn't throw").
        comps = components(tr)
        island = comps[1]
        junction = comps[2]
        @test parameters(island).cap_length == 500μm
        @test parameters(junction).junction_width == 1μm
        # Composite override wins over PS for shared parameter.
        @test parameters(island).junction_gap == 10μm
        @test parameters(junction).ground_island_length == 10μm
    end

    # The tutorial promises "subcomponents at any depth can access the same
    # parameter set." Wrap the templates-aliasing composite inside another
    # composite and verify PS leaves under the inner composite's address still
    # reach the inner subcomponents. This guards against a PS-threading
    # regression in nested `_graph` copies.
    #
    # `TestTemplatesTransmon._build_subcomponents` reads templates at
    # `"components.$(name(tr)).{island,junction}"`. To keep the outer/inner
    # PS layout coherent, the outer overrides the inner's `name` to match the
    # path it was created from (`"inner"`), so the inner's templates live at
    # `"components.inner.*"`.
    @compdef struct OuterTemplatesComposite <: CompositeComponent
        name = "outer"
    end

    function SchematicDrivenLayout._build_subcomponents(o::OuterTemplatesComposite)
        ps = parameter_set(o._graph)
        # `create_component(T, ps, address)` requires `address` to resolve.
        # We populate `ps.components.outer.inner.*` in the test so the
        # namespace exists; the inner composite's `name` leaf there steers
        # its templates path.
        inner = create_component(TestTemplatesTransmon, ps, "components.outer.inner")
        return (inner,)
    end

    function SchematicDrivenLayout._graph!(
        g::SchematicGraph,
        o::OuterTemplatesComposite,
        subcomps::NamedTuple
    )
        add_node!(g, subcomps.inner)
        return g
    end
    SchematicDrivenLayout.map_hooks(::Type{OuterTemplatesComposite}) =
        Dict{Pair{Int, Symbol}, Symbol}()

    @testset "Templates-aliasing composes at depth 2" begin
        ps = ParameterSet()
        # Inner composite's own leaves at the depth-2 address. Setting `name`
        # here aligns the inner's templates path with `"components.inner.*"`.
        ps.components.outer.inner.name = "inner"
        ps.components.outer.inner.junction_gap = 13μm
        # Inner composite's templates - read at `"components.$(name(inner)).*"`.
        ps.components.inner.island.cap_length = 700μm
        ps.components.inner.junction.junction_width = 3μm

        g = SchematicGraph("chip_nested", ps)
        outer = create_component(OuterTemplatesComposite, ps, "components.outer")
        add_node!(g, outer)

        # Depth-1: the inner composite consumed its own scalar leaves at the
        # depth-2 address.
        inner = components(outer)[1]
        @test inner isa TestTemplatesTransmon
        @test name(inner) == "inner"
        @test parameters(inner).junction_gap == 13μm

        # Depth-2: PS leaves under `"components.inner.{island,junction}"`
        # reached the inner's subcomponents through templates-aliasing.
        inner_island = components(inner)[1]
        inner_junction = components(inner)[2]
        @test parameters(inner_island).cap_length == 700μm
        @test parameters(inner_junction).junction_width == 3μm

        # Inner-composite override propagates to its subcomponents.
        @test parameters(inner_island).junction_gap == 13μm
        @test parameters(inner_junction).ground_island_length == 13μm

        # `plan` runs end-to-end with nested PS-driven composites.
        floorplan = plan(g; log_dir=nothing)
        @test floorplan !== nothing
    end
end
