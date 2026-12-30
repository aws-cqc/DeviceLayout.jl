# Changelog

The format of this changelog is based on
[Keep a Changelog](https://keepachangelog.com/), and this project adheres to
[Semantic Versioning](https://semver.org/).

## Unreleased

### Added

  - `BasicCompositeComponent` takes a `hook_map` keyword, a `Dict` like the one `map_hooks`
    returns for other composite components, so a subcomponent hook can be exposed as
    `:readout` instead of `:_2_readout`. (#19)
  - `render_conformal!(sm, sch, target::SolidModelTarget)` renders the target's 3D groups,
    conformal by construction: volumes share their faces, without a fragment pass. Like the
    rest of the schematic-level `render_conformal!`, this is experimental.

      + Each group the technology gives a thickness is a 3D group `"<group>_extrusion"` for
        the target's `prerender_ops`.
      + `combine_groups`, a new operation, and `SolidModels.exclude_groups` form 3D groups
        in `prerender_ops`, so `SolidModels.apply_precedence` works there too.
        `SolidModels.extrude_z!` in `prerender_ops` extrudes any 2D group, such as the metal
        that the operations form, to a 3D group.
      + A part of the model in no emitted 3D group is left empty, as for a perfect
        conductor, if it lies in an extrusion other than the bounding layers', such as one
        excluded from the vacuum, and is an error elsewhere.
      + `SolidModels.get_boundary` in `prerender_ops` gives the boundary of a 3D group as a
        2D group, as in `postrender_ops`, so the surface of a part left empty, such as the
        bumps of a flipchip, can be given a boundary condition.
      + `post_fragment_ops` run on the built model, as `render!` runs them after its
        fragment pass, so `SolidModels.exclude_groups` and `SolidModels.apply_precedence`
        can make 2D groups such as the bumps' surface and the metal disjoint. Retained groups
        that overlap are reported with a warning, as in `render!`.
      + The `ExamplePDK` single-chip target's `prerender_ops` form its substrate and vacuum;
        see `examples/DemoQPU17/solidmodel_conformal.jl`.

  - A generic `Paths.Taper()` style works on `route!`
    ([#12](https://github.com/aws-cqc/DeviceLayout.jl/issues/12)). On a `Path`, the new
    segments are combined into one node that tapers between its neighbors. On a
    `SchematicGraph`, the taper is resolved from the `StyledHook`s at the route's ends when
    the graph is planned.

### Changed

  - `render_conformal!(sm, sch, target)` builds a model with only 2D groups the same way as
    one with 3D groups. Its 2D groups in one plane may now overlap, and with
    `bounding_layers` they are clipped to the rendered volume, as in `render!`, so a 2D
    group outside it is no longer emitted, and bounding layers with nothing to extrude are
    an error.
  - Prerender operations receive the groups as a `Dict` keyed by `(name, dimension)`, as a
    `SolidModel` keys its physical groups, so a 2D and a 3D group may have the same name.

### Fixed

  - `render_conformal!(sm, sch, target)` renders a trace that turns more tightly than half
    its width, such as a `BSpline` with a sharp hairpin, instead of failing with "Could not
    create wire": the holes without points that curve recovery leaves in its union are
    dropped.
  - A curve-preserving Boolean could return a region whose exterior has two points or none,
    such as a sliver where two circles touch. Such regions are now left out.
  - `flatten` resolves more hooks of composite components. Previously, planning the flattened
    graph logged "does not have hook" and left the node at the origin, or `flatten` threw, for
    a node fused or routed to:
      + an additional hook of the composite's first subcomponent, when the composite's node
        also had additional hooks;
      + any hook of a composite component with a single subcomponent;
      + an additional hook of the composite's node, as `fuse!(g, node => hook, ...)` adds;
      + on composite types other than `BasicCompositeComponent`, an element `name_k` of a hook
        array, or an additional hook of a subcomponent.

  - `route!` with a `TaperTrace` or `TaperCPW` tapers once over the whole route
    ([#12](https://github.com/aws-cqc/DeviceLayout.jl/issues/12)).

      + A route with more than one leg, including one with waypoints or one where
        `StraightAnd90` or `StraightAnd45` adds a leg, previously tapered each leg from the
        start width to the end width, so the width jumped back to the start width at each
        leg.
      + Tapers wrapped in a `DecoratedStyle` or `OverlayStyle`, including a taper overlay on
        a plain style, work with `StraightAnd90` and `StraightAnd45`; they threw an error
        before. A decorated taper places its attachments once along the route, where other
        decorated styles place them on each leg.
  - A generic `Paths.Taper()` node with attachments renders; it threw a `MethodError`.
  - Planning a schematic more than once no longer moves a route with route-local waypoints.
  - Splitting a segment at an attachment on one of its overlays no longer duplicates the
    attachment.
  - `fragment_near!` keeps the physical groups of the pieces of a split B-spline face on the
    boundary of a fragmented volume, outside the region. They could be dropped from their
    groups with a warning.

## 1.25.0 (2026-12-28)

### Added

  - `SolidModels.import_solid!(sm, filename, transforms; ...)` reads a file once and places a
    copy at each transform, instead of re-reading the file and synchronizing the model for
    every placement. Physical groups from a `.xao` file are assigned to each copy, under one
    shared name or per-copy names. `SolidModelComponent` instances that share a file and
    `scale` are imported this way automatically.
  - Experimental design velocities: the derivatives of a rendered solid model's geometry
    with respect to layout parameters, for shape sensitivities and mesh morphing
    ([#373](https://github.com/aws-cqc/DeviceLayout.jl/pull/373)).
    `SolidModels.design_velocities` builds them; `write_velocities` writes them at the nodes
    of a Gmsh mesh for solvers such as Palace
    ([awslabs/palace#1127](https://github.com/awslabs/palace/pull/1127)); `design_gradient`
    turns a solver's gradient at the nodes into derivatives with respect to the parameters;
    and `morph_mesh` moves a mesh's nodes by a displacement without re-meshing. Adds
    DelaunayTriangulation.jl and SparseArrays as dependencies.
  - `SolidModels.import_solid!` takes `flip=true` to import a part upside down, for parts
    mounted face down or authored with z reversed
    ([#393](https://github.com/aws-cqc/DeviceLayout.jl/issues/393)). The flip is a half-turn
    about the x axis, so analytic surfaces and volumes are kept, and a `.xao` file's physical
    groups are assigned after it. The multi-placement form takes one value per copy.
  - `SolidModels.fragment_near!` takes `dim`, the dimension of its object groups (3 by
    default). With `dim=2` or `dim=1`, it imprints surfaces or curves, such as a port face,
    into a model that is already conformal, and every group keeps its entities
    ([#390](https://github.com/aws-cqc/DeviceLayout.jl/issues/390)).
  - `render!` and `render_conformal!` of a `Schematic` take `only_nodes` and `ignore_nodes`
    keywords that render part of a schematic, for example to simulate one qubit and its
    readout, with each node where it is in the full layout. A target's `rendering_options`
    can also give them ([#9](https://github.com/aws-cqc/DeviceLayout.jl/issues/9)).

### Changed

  - Curvature mesh sizing covers B-splines and their offsets, as it does arcs: points at
    their centers of curvature, half a radius apart along the curve and sized by the radius,
    keep mesh edges short at tight bends ([#421](https://github.com/aws-cqc/DeviceLayout.jl/pull/421#issuecomment-7900141641)).
  - In `SolidModelsExperimental`, the error for a metal connected component with no
    `Terminal` or `Ground` locator gives the number of surfaces and the bounding box of the
    component, so you can find it in the model.

  - The curve-preserving Booleans (`difference2d_curved` and so on) and `recover_curves` also
    recover the pieces of curves that the operation cuts, each trimmed where it was cut,
    instead of discretizing those curves
    ([#405](https://github.com/aws-cqc/DeviceLayout.jl/issues/405)). Pass `partial=false` to
    them for the previous behavior. `round_layer`, `Rounded` on paths and styled entities,
    and the prerender operations of `render_conformal!` use them, so they recover the
    pieces too.

      + Where an edge cuts a curve, the vertex there moves along the edge onto the curve: by
        about the discretization tolerance, or by up to about one discretization chord where
        the edge meets the curve at a shallow angle.
      + A result and another shape with the same curve, such as
        `difference2d_curved(ground, circle)` and `circle`, meet along a cut curve within the
        discretization tolerance, where they met vertex for vertex.
      + A corner at a cut, where a piece meets the cutting edge or another piece, keeps its
        curved sides, so `Rounded` fillets it as a line-arc or arc-arc corner where those
        sides are arcs.
      + Where two curves touch, as tangent circles do, the result's discretization can cross
        itself, by less than the discretization tolerance.
      + Pieces are reported as `:partial`.

  - Curve recovery is much faster on results with many curves, for example `union2d_curved` of
    thousands of rounded rectangles.

  - Polygon clipping and offsetting use
    [Clipper2 3.0.0](https://github.com/PolyClipping/Clipper2/wiki/Changes#version-300),
    through Clipper.jl 0.8, instead of 2.0.1. The DemoQPU17 example renders identically.
    Some rare Clipper2 edge-case bugs (see 1.24.0) are fixed or much rarer, and again
    most clipping operations are faster.
  - `fragment_near!` no longer submits the whole boundary of every volume it fragments, so
    its cost no longer grows with the features on a large enclosing volume far from the
    parts ([#392](https://github.com/aws-cqc/DeviceLayout.jl/issues/392)). A part that
    touches a face carrying those features costs as much as before. Physical groups on the
    volume's boundary outside the region follow the new tags that the fragment gives them.

  - Component construction and `parameters` resolve parameter names at compile time instead
    of looking each one up dynamically, and a `@variant` component creates its base variant
    once instead of on every call to `hooks`, `_geometry!`, or the rotation checks. Planning
    and rendering schematics with many-parameter components or variants is several times
    faster. Because the base variant is no longer recreated, fewer `uniquename` counters are
    consumed, so automatically numbered coordinate system and cell names can differ from
    earlier versions; geometry is unchanged.
  - Saving a GDS file checks for duplicate cell names in linear rather than quadratic time.

  - `SolidModels.import_solid!` throws an error naming the physical groups of the model that
    gmsh no longer has, instead of importing into a model whose groups are out of date
    ([#391](https://github.com/aws-cqc/DeviceLayout.jl/issues/391)). Gmsh takes an entity
    moved or removed outside the `SolidModel`, for example by a raw
    `gmsh.model.occ.translate` or `rotate`, out of its groups, and drops a group left empty.
    Importing then silently dropped those groups, and a `.xao` import could give a stale
    group's name to one of the file's groups. The error also names groups that still exist
    but lost entities, such as a face group holding a face of a moved solid. It catches
    changes made since the last `SolidModel` operation that changed the model, which records
    the groups as they are. Re-register or remove such groups after the raw call.

### Fixed

  - A `.xao` import could give one of the file's groups the name of a group that an earlier
    operation had emptied, such as the tool group of `difference_geom!` with
    `remove_tool=true`. Gmsh keeps an emptied group's name under its old tag, and the
    file's group arriving with that tag took it. `import_solid!` now clears the names of
    the model's groups before the merge and re-registers them afterwards.
  - `SolidModels.import_solid!` no longer slows down with the size of the model when it
    moves a `.xao` part into place
    ([#394](https://github.com/aws-cqc/DeviceLayout.jl/issues/394)). A `.xao` merge
    synchronizes the part's entities, and moving synchronized entities makes the next
    synchronize take time in proportion to the whole model. Such a part is now read and
    placed in a temporary model and then merged into the `SolidModel` in place.
  - `DeviceLayout.uparse`, and so a `ParameterSet` loaded from YAML, now works while another
    package precompiles, for example in a `PrecompileTools` workload. Before, `Unitful.uparse`
    called `eval` into `Unitful`, which Julia forbids during precompilation, and each unit
    string such as `"400.0μm"` stayed a `String`.
  - `SolidModels.translate!` with `copy=false` keeps the physical groups of the entities it
    moves, including groups on their boundaries, and `SolidModels.remove_group!` also drops
    the record of any other group whose entities it removed. Both used to leave the
    `SolidModel` listing groups that gmsh no longer had. A boundary entity shared with an
    entity that is not moved stays in place and in its groups, with a warning, since the
    moved part is no longer joined to its neighbour there.
  - `SolidModels.translate!` with `copy=false` throws an `ArgumentError` for an entity on
    the boundary of an entity that is not moved, such as a face of a volume. It used to
    leave that entity in place and add a detached copy. Move the parent entity, or pass
    `copy=true`.
  - A curve-preserving Boolean of two regions that share a curve, such as a region and the
    hole it fills, could return the curve as a polyline in one of them. One region holds the
    curve and the other its `reverse`, and the two were discretized at different points: a
    `Paths.BSpline` or an offset of one at different places along the curve, and a
    `Paths.Turn` or a constant offset of one at points that differ in the last bits. They are
    now discretized at the same points, or for a varying offset of a `BSpline`, such as a
    taper's edge, at points within rounding error of each other. This holds for pieces of
    `BSpline`s too, and for copies moved together before one of them was reversed. A
    `BSpline` and its reverse that are transformed separately can still get different points.

      + One long edge of every polygon of a B-spline trace, and about half of all other
        `BSpline`s and their offsets, are now discretized starting from their other end, so
        their polygons have different points along the curve.
      + Other results with turns change in the last bits: the points of a discretized
        `Turn`, and the results of `reverse`, `transform` and `convert` of a `Turn`, whose
        start points move by up to about 1e-8 nm at coordinates of 10 mm. The heading of the
        `reverse` of a right turn is 360° lower than before.

  - `render!` and `render_conformal!` render `Paths.BSpline` curves exactly. These include
    every segment of a `bspline_approximation`, so every offset curve, taper and other non-arc
    curve. OpenCASCADE used to interpolate them with tangent magnitudes of its own:
      + An edge could be microns off its curve, well outside the `atol` of the approximation,
        and the two edges of a narrow gap could cross. B-spline edges move by up to that error.
      + A part of a `Paths.BSpline`, as from `Paths.split`, could be far off: it was drawn with
        the points and end tangents of the whole curve.
      + A `Paths.BSpline` with interior points left a point in the model at each of them, and
        `render!` split the edge there.
  - `render_conformal!` could merge a two-point `Paths.BSpline` with a line or another
    BSpline on the same end vertices, however far apart they were, so a face bounded by both
    could have zero area. They now merge only if their midpoints are within
    `vertex_merge_atol`.
  - A schematic `render!` or `render_conformal!` no longer throws under `strict` because an
    earlier render of the same schematic logged an error.

### Deprecated

  - `cell` is deprecated in favor of `structure`. Use `structure(ref)` to get the structure
    that a reference points to.

## 1.24.0 (2026-12-01)

### Changed

  - Polygon clipping and offsetting use Clipper2 2.0.1, through Clipper.jl 0.7, instead of
    Clipper1 ([#199](https://github.com/aws-cqc/DeviceLayout.jl/issues/199)). Most operations
    are faster. What changes for users:

      + **Code that picks vertices of a clipping result by index can now give wrong
        geometry.** Output contours can start at a different vertex and come in a different
        order, so `Rounded(r; p0=points(p)[[3, 4]])` on a `union2d` result, for example, can
        round other corners. Select the corners by position instead.
      + `to_polygons` can divide a region into polygons at different places, so a miter
        offset of several polygons, as in `halo` of a `Cell`, can change near those
        divisions. Round joins don't.
      + Otherwise, results agree with Clipper1's to within the integer grid Clipper works
        on (1 fm for floating-point coordinates, one unit for integer coordinates), apart
        from edge cases at very sharp or nearly straight corners and the limitation below.
      + `offset` gives nothing for closed polygons of zero signed area, such as a rectangle of
        zero width, whatever the sign of `delta`. This includes self-intersecting polygons
        whose lobes cancel, like a symmetric bowtie. The documentation now states that the
        results of operations other than clipping on self-intersecting polygons are
        unspecified.
      + Some large operations are slower: up to 1.5× for a union whose result has thousands
        of holes.
      + Known Clipper2 limitation: nearly coincident edges can make Clipper2 fill a hole or
        otherwise return too much area, with no error, or return a sliver hole that makes
        `to_polygons` throw. This is most likely when the output of one operation is clipped
        against one of its operands, as in `union2d(difference2d(a, b), b)`, or when many
        polygons abut. In random trials on comb, U and brick shapes, it happened up to 8
        times in 100. The ledger in `test/laws/README.md` has reproducers.

  - The Clipper1 names that `clip` and `offset` take (`Clipper.ClipTypeUnion`,
    `Clipper.JoinTypeMiter`, and so on) are defined in `DeviceLayout.Clipper`, as aliases of
    Clipper.jl 0.7's values, and `ClippedPolygon`'s tree is a `DeviceLayout.Clipper.PolyNode`.
    Code that does `import Clipper` can still use `Clipper.ClipType…`, `Clipper.JoinType…`,
    `Clipper.children`, `Clipper.contour`, and `Clipper.ishole`, but must take
    `PolyFillType…` and `EndType…` from `DeviceLayout.Clipper`; likewise
    `DeviceLayout.Clipper.IntPoint` for `IntPoint`.

### Fixed

  - `offset` with `e=Clipper.EndTypeOpenButt`, `Clipper.EndTypeOpenSquare`, or
    `Clipper.EndTypeOpenRound` gives the ends it names. They used to give round, butt, and
    square ends, respectively.
  - Clipping can run in concurrent tasks. Every call used to share one Clipper engine, so
    calls on several threads at once could crash Julia.
  - Small `offset`s of polygons with a sharp corner no longer leave the corner's vertex in
    place, and square and miter offsets no longer cut into a sharp tip that follows a
    nearly straight vertex.
  - `halo` of a path extends the halos of overlays at its ends past the path's ends, like the
    halo of the path's own style, including with `only_layers` or `ignore_layers` that select
    only the overlays. This includes overlays inside the compound style of a simplified first
    or last segment. An overlay on a path's final sharp corner no longer changes the halo of
    the path itself.
  - `halo` of a path whose own layer is excluded by `only_layers` or `ignore_layers` no longer
    leaves its generic tapers resolved.
  - `flatten` with a finite `max_copy` no longer throws a `KeyError` for paths with overlays.

## 1.23.0 (2026-11-30)

### Changed

  - `SolidModel` no longer turns on OpenCASCADE's threaded boolean operations
    (`Geometry.OCCParallel`). In fragment timings they used 2× to 12× the CPU without
    reducing wall time. To turn them back on, call
    `SolidModels.gmsh.option.setNumber("Geometry.OCCParallel", 1)` after creating the model.
  - `gridpoints_in_polygon` and `autofill!` are much faster and use much less memory. They
    also now use several threads when Julia has more than one. The result is unchanged.
  - `check!` no longer throws on the first rule violation it encounters. It logs all violations
    instead.
  - The styles of `Path` hooks are the cross sections at the ends of the path, rather than
    `nextstyle` of the path or reversed first segment, which could be incorrect for some styles
    including `GeneralTrace` and `PeriodicStyle`.
  - Once a route's path is built, `RouteComponent` hook styles are its end cross sections, so
    they account for styles that depend on the route's length. Calling `hooks` on a route added
    with `route!` that has not been planned logs a warning.
  - `@variant` and `@composite_variant` apply `map_meta` to the metadata carried by hooks
    (including overlay metadata), as well as to geometry, so `map_meta` must also handle
    `UNDEF_META`, the metadata of hooks built without any.
  - In the ExamplePDK, `ExampleZTermination` and `ExampleSeriesClawCapacitor` hooks carry the
    style and metadata of their lines, and the `p2` hooks of `ExampleShuntClawCapacitor` have
    its `output_style` instead of its `input_style`.

### Added

  - `save_render` writes a PNG, SVG, PDF, or EPS image together with a versioned JSON
    manifest containing the exact viewport-to-canvas transform, selected output metadata,
    resolved colors, rendering options, and image SHA-256. Overloads for a `CoordinateSystem`
    or `Schematic` and a `LayoutTarget` record per-call semantic-to-GDS mappings.
  - `SchematicDrivenLayout.hook_styles_match`, a design rule for `check!` that verifies that
    wherever two `StyledHook`s are fused, including inside composite components, their cross
    sections match: the same path style (up to 1e-6 nm) and the same metadata, including overlay
    styles and metadata in any order. A styled hook whose metadata or overlay metadata is
    undefined fails the check.
    Routes that have not been built are built for the check and then discarded. Run it with
    `check!(sch; rules=[SchematicDrivenLayout.rotations_valid, SchematicDrivenLayout.hook_styles_match])`;
    the DemoQPU17 example does.
  - `StyledHook` carries the metadata of the path cross section at the hook, returned by the new
    `hook_metadata` (`nothing` for hooks without a style). `StyledHook(h, style)` leaves it
    `UNDEF_META`; pass it as `StyledHook(h, style, metadata)`. Path hooks use the path's
    metadata, and `RouteComponent` hooks use the route's.
  - Graph-level `terminate!` accepts a `metadata` keyword. Without it, the termination uses the
    hook's metadata rather than `UNDEF_META`.
  - `render!` and `SolidModels.populate_size_fields!` warn about each keyword argument they
    don't recognize, which they would otherwise ignore silently, once per session and once per
    `Schematic` render. `OptionalStyle` flags are recognized automatically, and
    `DeviceLayout.register_render_kwarg!` registers other custom rendering options.
  - Converting a B-spline path segment to polygons warns when the extent of the style exceeds
    the centerline's radius of curvature, creating an inverted edge. (#247)
      + The warning is logged at each conversion, so `bounds` and `render!` on the same path
        each warn, and rendering a schematic with `strict=:warn` throws.
  - `render!(sm::SolidModel, sch::Schematic, target)` warns for each pair of the target's
    `retained_physical_groups` of dimension 1, 2 or 3 that overlap (share fragments), such as
    a port that was not subtracted from the metal around it.
    With `strict=:warn`, this is an error. (#10)

### Fixed

  - `SolidModels.mesh_scale` and `SolidModels.mesh_grading_default` store an integer
    argument as a `Float64`. Previously, after `mesh_scale(1)` or `mesh_grading_default(1)`,
    every later call to the same function threw a `TypeError`.
  - `SolidModelsExperimental` locators wrapped in a style, for example by `only_simulated!`
    or `not_simulated!`, resolve like plain locators instead of throwing an `ArgumentError`.
    Styles, including `OptionalStyle`s, don't affect selection; the `select_*` keywords of
    `render!` turn it off.
  - Converting a curve with a cusp to polygons could run without end and exhaust memory.
    Discretization now stops refining at the tolerance.
  - `hooks` of a `@composite_variant` no longer errors when the base component has a
    vector-valued hook.
  - `@composite_variant` resolves its `new_defaults` and `map_meta` in the module that calls
    it, as `@variant` does, so they can use names that `SchematicDrivenLayout` doesn't define.
  - A failing `check!` leaves the schematic unchecked even if an earlier `check!` passed.
  - `map_metadata!` of a path maps overlay metadata on segments that also have attachments;
    `@variant` with `map_meta` maps it too. It gives each segment a new style instead of
    changing the overlay style in place.
  - `copy` of a `Paths.SimpleTrace` keeps the type of its width.

## 1.22.0 (2026-11-16)

### Added

  - `SolidModelsExperimental.Extrude` accepts the `num_elements`, `heights`, and `recombine`
    keywords of `SolidModels.extrude_z!`, meshing the extrusion as structured layers.
  - Added experimental channel autorouting through predefined `RouteChannel`s, including
    automatic channel assignment, crossing-aware track assignment refined against the tracks
    of neighboring channels, an optional minimum spacing between wires leaving a channel to
    opposite sides, partial rerouting, fixed channel paths, schematic-driven routing with
    `AutoChannelRouting`, diagnostics, examples, and documentation. Its API and its solutions
    for a given problem may change in minor versions.

### Fixed

  - `halo` of a path style with zero extent at its start covers the rest of the style, and
    a path's halo extends past such an endpoint like any other. A `TaperTrace` or `TaperCPW`
    starting from zero width, or a `Trace` with a width function that is zero at the start,
    previously got no halo. A style without its own `halo` method, such as a `Trace` with a
    width function, now gets a halo of width `2 * outer_delta` where its extent is zero.
  - `halo` of a path with sharp corners (`corner!` with `Paths.SimpleTraceCorner`), including
    a path ending in a corner, gives a mitered halo around each corner instead of throwing a
    `MethodError`. With an `inner_delta`, it throws an `ArgumentError`.
  - Channel sections used by `SingleChannelRouting` and channel autorouting now clamp to the
    available channel extent and handle exact B-spline endpoints without an out-of-range split.

## 1.21.0 (2026-11-10)

### Added

  - `SolidModels.exclude_groups` returns the entities of a physical group that belong to none of
    a list of other groups, a membership difference with the postrender-operation signature.
    A group left with no entities is removed (its entities stay in the model).
    `SolidModels.apply_precedence` turns a priority list of material groups into such operations;
    run after fragmentation, they make the groups mutually exclusive.
  - `SolidModels.mesh_respect_lc` makes the mesh-size callback return the smaller of the
    control-point size and the size gmsh proposes itself, so curvature or boundary sizing
    applies to geometry without control points, such as imported CAD. Off by default.
  - `SolidModels.load_mesh_control_points!` loads a parsed control-point document (tiers of
    `h_um`, `alpha`, `coords_um`) into the mesh-size field, and
    `SolidModels.set_mesh_size_callback!` installs the size callback for models assembled
    without `render!`.
  - `split_pinches` splits self-touching contours of `CurvilinearRegion`s, which
    OpenCASCADE can reject when rendering to a `SolidModel`, into simple regions. Pieces are
    classified by winding, so keyholed islands and holes are kept. Run it after boolean
    operations and `split_t_junctions!`.
  - `render!` accepts `post_fragment_ops`, postrender operations executed after the global
    fragmentation pass.
  - `SolidModels.fragment_near!` makes one or more dim-3 physical groups (e.g. imported CAD
    parts) conformal with nearby geometry by fragmenting only the entities that touch the
    bounding boxes of their volumes, instead of the whole model.
  - `SolidModels.import_solid!` imports an external CAD solid (STEP, BREP, or Gmsh `.xao`)
    into a `SolidModel`, positioned by an in-plane `ScaledIsometry`, a `z` offset, and an
    optional uniform `scale`, and registers it as a physical group. A `.xao` file's own
    physical groups are registered too, renamed through `group_map`, and never collide with
    groups already in the model. Requires the `OpenCascade` kernel. Can also be used as a
    postrender operation.
  - `SchematicDrivenLayout.SolidModelComponent` (not exported) places an imported CAD solid
    in a schematic. It emits no 2D geometry; during solid-model rendering it contributes an
    `import_solid!` operation at its solved transform and the z of its layer. `hooks` supplies
    named mate points, defaulting to a `compass` at the CAD origin. The solid's physical
    group is named after its node id, and a `.xao` file's own groups are prefixed with it.
  - `render!(sm, sch, target)` accepts `component_fragment` and `post_fragment_ops`, as
    keywords or in the target's rendering options. `component_fragment=:global` (default)
    imports `SolidModelComponent` parts before the global fragmentation pass;
    `component_fragment=:near` imports them afterwards and runs one `fragment_near!` over
    all of them. `post_fragment_ops` run after the components' own operations.
  - `import_solid!` and `SolidModelComponent` are experimental: their API, including the
    names of generated physical groups, may change in minor versions.
  - `SolidModelsExperimental` module, which renders a schematic to a solid model from
    `LayerRef` geometry, locators, a `SourceStack`, and layer operations, and returns metadata
    following `schemas/sm_metadata.schema.json`. `render!(cell, cs, stack)` renders the
    matching artwork. The API may change before DeviceLayout 2.0.
  - `SolidModels.render!` accepts `preflattened=true` to skip flattening `cs`.
  - `render_conformal!(sm, sch, target::SolidModelTarget)` renders a schematic like
    `render!(sm, sch, target)`, but through the conformal render, which resolves shared
    boundaries with an edge cache instead of a fragment pass. Its 2D groups are formed
    before emission by the target's new `prerender_ops`, authored like `postrender_ops`:
    `union_geom2d!` and `difference_geom2d!` operations that keep the curves they don't
    cut. It renders 2D geometry only; see `examples/DemoQPU17/solidmodel_conformal.jl`.
    `SolidModelTarget` gains a `prerender_ops` keyword and a `prerenderer` field, added
    last, and the `ExamplePDK` single-chip target defines `prerender_ops`. The method,
    `prerender_ops` and their operations are experimental: their API may change in minor
    versions, for example as 3D construction is added.
  - `SchematicDrivenLayout.ExamplePDKExperimental`, a version of `ExamplePDK`'s single-transmon
    components and single-chip target for `SolidModelsExperimental`, and the
    `SingleTransmonExperimental` example, whose `configfile` builds a Palace configuration
    from the saved metadata.
  - `render!(::SolidModel, ...)` accepts `verbose=true` (also usable as a `SolidModelTarget`
    rendering option), which logs each physical group created while rendering and each
    postrendering operation, along with the resulting entity count, bounding box, and elapsed
    time. Operations are logged before they run, so the operation responsible for a failure is
    the last one logged. (#266)
  - Single-shot SolidModel rendering and meshing benchmarks in `benchmark/solidmodel/` for the
    single-transmon and DemoQPU17 workloads, with a comparison script and a manual
    `Benchmark SolidModel` GitHub workflow. The examples expose their schematic construction
    for reuse: `examples/SingleTransmon/schematic.jl` defines `single_transmon_schematic`
    (included by `SingleTransmon.jl`), and `examples/DemoQPU17/solidmodel.jl` wraps its setup
    in `qpu17_solidmodel_setup` instead of running it at include time.
  - Property-based tests of the 2D polygon operations (`test/laws/`, test item tag
    `:geomlaws`), with Supposition.jl as a new test-only dependency. Laws for the boolean
    operations, `offset`, the keyhole cuts of `to_polygons`, path `halo`s, rigid-transform
    equivariance, and unit invariance are checked on generated inputs, comparing outputs
    as regions with exact arithmetic that doesn't use the clipping library. They run at
    a fixed seed in the regular suite and with fresh seeds in a weekly GeomLaws workflow,
    and known failures are kept as minimal reproducers. `test/laws/README.md` describes
    what the laws cover and what they don't.

### Changed

  - `SolidModels.connected_components` (and therefore `check_port_connectivity`) now always
    connects faces through curves embedded in another face's interior, such as contacts made
    via bridges with 2D feet. This uses gmsh's embedded-entity topology. Callers that relied
    on the default not merging air bridges now get fewer, larger components. This costs a few
    milliseconds even on large models, where the former geometric search took about a minute
    on DemoQPU17.
  - `Polygons.orientation(::CurvilinearPolygon)` returns the winding of a curved contour from
    its signed area. Arcs, `BSpline`s, and constant offsets of either (as in path regions)
    contribute their exact area against their chords, so the contour is not discretized; other
    curves are discretized.
  - `CurvilinearRegion` reads the winding of its exterior and holes from their exact signed
    area instead of discretizing them, so constructing a region with a circular exterior and
    a circular hole takes about 6 µs instead of 120 µs.
  - Finding path intersections (`Intersect.intersect!`, `prepared_intersections`, and
    `SchematicDrivenLayout.crossovers!`) uses a sort-and-sweep over line segments instead of
    enumerating every pair of segments that overlap in x. Results are unchanged, but
    `crossovers!` in the DemoQPU17 example takes about 0.05 s instead of 0.85 s.
    `Intersect.intersections` now reports each intersection once rather than once per
    ordering of the segment pair.
  - `ScaledIsometry` stores its linear map when constructed instead of recomputing it each time
    it is applied, so transforming an entity computes `cos`/`sin` once rather than once per
    point. Results are unchanged; `flatten` of the DemoQPU17 example's artwork takes about
    40 ms instead of 66 ms. Constructing a `ScaledIsometry` costs about 55 ns more.
  - Messages logged to the console while planning, building, or rendering a `Schematic` no
    longer carry a `stage` keyword, so the console no longer prints `└ stage = ...` beneath
    each one. The stage still prefixes each line of the schematic's log file.

### Deprecated

  - The `detect_non_boundary_contacts` and `non_boundary_contact_tol` keywords of
    `SolidModels.connected_components` and `SolidModels.check_port_connectivity` are
    deprecated and have no effect.
  - DXF export (`save("file.dxf", c, python)`); save to GDS and convert with an external tool
    such as KLayout.
  - `Paths.GeneralStrands`, including `Paths.Strands` with a callable `offset`, `width`, or
    `spacing`; use constant arguments, or draw each strand as its own `Path`.
  - `Paths.CompoundRouteRule`, and `RouteComponent` with a vector of styles (one per
    `CompoundRouteRule` leg); call `route!` once per leg, or use channel routing.
  - Integer `location` in `attach!` for `Path`, `RouteComponent`, and `SchematicGraph`, whose
    sign is opposite the offset convention (positive to the left); use `location=:left`,
    `:center`, or `:right` instead of `-1`, `0`, or `1`.
  - `zero(::Segment)` and `zero(::Type{Segment{T}})`, which return a length rather than a
    segment; use `zero(eltype(seg))` or `zero(T)`.
  - Keyword synonyms in `sref`, `aref`, `StructureReference`, `ArrayReference`, `addref!`, and
    `addarr!` (such as `mirror`, `zoom`, `angle`, `deltacol`, or `ncols`); use `xrefl`, `mag`,
    `rot`, `dc`, `dr`, `nc`, and `nr`.

### Removed

  - `reinterpret(::Type, ::Point)`, which always threw a `MethodError`. `Point` now falls back to the
    `AbstractArray` method from Base.

### Fixed

  - `isapprox` on arrays of `Point`s, and so on `Polygon`s, returns `false` when the
    arrays differ in size. Previously it compared only the elements both arrays have, so
    an empty array was approximately equal to any other.
  - `==` and `isapprox` on `ClippedPolygon`s return `false` when the polygon trees have
    different numbers of children at any level, such as an extra disjoint shape or an extra
    hole. Previously, extra children on either side were ignored.
  - Schematic `render!` to a `Cell` or a `SolidModel` with `strict=:no` logs a component
    whose geometry fails to build and renders it as empty geometry, instead of throwing.
    (#287)
  - Rendering to a `SolidModel` applies entity styles instead of silently dropping them.
    Styles without a kernel-native implementation are discretized through `to_polygons`,
    with a warning on OpenCascade.
  - `Rounded` circles and ellipses render to an OpenCascade `SolidModel` as exact ellipses
    instead of recursing until the stack overflows.
  - `StyleDict` on an entity other than a `ClippedPolygon` or `CurvilinearRegion`, such as a
    `Rectangle`, applies its style at `[1]` instead of recursing until the stack overflows,
    and throws an `ArgumentError` if it has styles at other indices.
  - `LineSegment`s can be placed in coordinate systems of a different coordinate type and
    transformed through references, which previously threw a `MethodError`, and their
    `bounds` (and `lowerleft`/`upperright`) now give their extent instead of a zero
    rectangle at the origin.
  - `flatten` and `flatten!` with finite `max_copy` no longer duplicate geometry when a
    reference kept for exceeding `max_copy` has references of its own. The contents of a
    kept reference stay inside it instead of also being flattened or kept at the top level.
  - `flatten` and `flatten!` with finite `max_copy` count each element of an
    `ArrayReference` toward `max_copy`. Previously, an array counted as a single reference to
    its structure regardless of its size, so the structure's contents could be copied to the
    top level many more than `max_copy` times.
  - `flatten` and `flatten!` place the contents of a structure referenced by an
    `ArrayReference` at every array element. Previously, references inside that structure
    were placed only at the first element.
  - `render_conformal!` built faces with holes that OpenCASCADE treated as including the
    holes: their area and extruded volume added the holes instead of subtracting them, and
    points inside a hole counted as inside the face. `add_plane_surface` subtracts a hole
    only if its loop winds like the exterior, but a `CurvilinearRegion` stores its holes
    clockwise, opposite its counterclockwise exterior. The holes are now reversed, and
    `add_conformal_loop!` takes `reverse=true` for building such hole loops by hand. Its
    docstring example now does that, and passes a `SolidModels.PointsCache` instead of an
    `RTree`, which threw a `MethodError`.
  - `CurvilinearRegion` now normalizes its exterior to counterclockwise on construction, as
    it does its holes to clockwise. A region built with a clockwise exterior and holes lost
    its area: `to_polygons` returned no polygon for it.
  - When OpenCASCADE's fragment history reports an entity as deleted with no successor while
    the result holds a geometrically identical entity under a new tag, `SolidModel`
    fragmentation now matches the two by bounding box, so the entity keeps its physical groups
    instead of silently dropping out of them.
  - `offset` with `Clipper.JoinTypeRound` or `Clipper.EndTypeOpenRound` discretizes arcs to a
    tolerance of 1 nm for floating-point coordinates instead of a quarter femtometer, which
    gave on the order of 10⁵ vertices per rounded corner. The new `atol` keyword sets the
    tolerance; integer coordinates keep Clipper's default of a quarter grid unit.
  - `to_polygons(::ClippedPolygon)` throws an error when Clipper has rounded a hole's lowest
    vertex to just outside the polygon (beyond its enclosing contour, or inside another
    hole), instead of silently dropping the hole (#317) or attaching it with a cut through
    the exterior. This can only happen when a vertex of one shape lies on or very near a
    non-axis-aligned edge of another.
  - `to_polygons(::ClippedPolygon)` warns when rounding a keyhole cut's attachment point to
    the grid may make the cut polygon self-intersect: when the hole or a neighboring vertex
    comes within a grid unit of the edge the cut attaches to, or a neighboring edge folds
    back across it at an acute vertex.
  - `to_polygons(::ClippedPolygon)` removes consecutive repeated points, left by a keyhole
    cut landing on a vertex or a hole touching its enclosing contour. Some rendered polygons
    have fewer vertices as a result, with the same shape.
  - The intersection of a ray with a segment that it meets exactly at an endpoint is found
    for integer coordinates. Floating-point rounding could put the computed point just
    outside the segment, so `to_polygons(::ClippedPolygon)` dropped a hole whose lowest
    vertex was directly above a vertex of its enclosing contour.
  - `Intersect.AirBridge` crossings give the CPW open termination after the bridge
    `initial=true`, so its trace-corner vertices sit on the side facing the following segment
    and are shared with that segment's gap polygons instead of leaving T-junctions.
  - Assigning a physical group to a `SolidModel` by name now clears any stale entry for that
    name in gmsh's name registry first. Booleans and synchronization drop group-table entries
    but keep names registered, and a stale name silently left the re-created group unnamed, so
    it was written to `.xao` as `G_<dim>_<tag>`.
  - `StraightAnd90` and `StraightAnd45` routes no longer add a straight segment whose length
    is within rounding error of zero, as when waypoints are exactly one bend radius apart.
    Such a segment rendered as zero-area polygons, and whether it appeared depended on
    floating-point details such as whether the CPU fused multiply-adds, so the same layout
    could render with different fingerprints on different machines.
  - `SolidModels.meshsize` and `meshgrading` of a styled entity use the entity's own size when
    the style doesn't set one. Previously a style other than `MeshSized` applied directly to
    an entity reported no sizing, so a CPW under `only_simulated`, `Plain` or `WithDirection`
    lost its trace and gap refinement in `render!`. The outermost `MeshSized` still wins, now
    including one selected by an `OptionalStyle` wrapping an already sized entity. A custom
    style sets a size by implementing `meshsize(::GeometryEntity, ::MyStyle)`; a style-only
    `meshsize(::MyStyle)` is no longer used.
  - `create_component(T, ps, address)` and `set_parameters(c, ps, address)` read `NamedTuple`
    and `Dict` parameters from nested namespaces, as written by `extract_parameter_set`, and
    reject namespace keys that are not fields of a non-empty `NamedTuple` parameter. Required
    parameters declared as a `NamedTuple` or `Dict` are read from namespaces too. (#335)
  - `@variant` and `@composite_variant` constructors reject unknown keyword arguments. (#336)
  - A `@composite_variant` created from a `ParameterSet` passes it on to
    `_build_subcomponents`. (#337)
  - `create_component` and `set_parameters` give clearer errors for invalid `ParameterSet`
    addresses and namespaces, and `set_parameters` on a composite keeps its `ParameterSet`.

## 1.20.0 (2026-10-06)

### Changed

  - The required top-level `ParameterSet` namespace `global` is renamed to
    `globals`, so shared parameters are now accessed as `ps.globals.version` (and written as
    `globals:` in YAML). A YAML file or `Dict` that still uses `global:` is read as `globals`
    with a warning (once per session), so existing parameter files keep working.
  - Deprecation warnings follow a consistent policy (#300): `Base.depwarn` (visible under
    `--depwarn=yes`, once per call site) where a spelling is simply going away, and a
    default-visible `@warn` with `maxlog=1` where there is a new behavior to opt into. The
    `meshing_parameters` keyword no longer forces its warning past `--depwarn=no` on every
    `render!`, non-finite `Rounded` `selection_tolerance` no longer warns once per style
    construction, and every message names the replacement spelling. `layers(::Cell)` no
    longer shadows the `layers` deprecation, so `layers` now warns and points at
    `gdslayers` for cells as it already did for other structures.
  - B-spline approximation of curves and offset curves (used in SolidModel and conformal
    rendering) estimates candidate error at Gauss-Legendre nodes against the exact curve
    and fits the candidate endpoint tangent magnitudes by least squares before
    subdividing. Construction is several times faster and typically produces 2–5× fewer
    subsegments at the same tolerance.

### Fixed

  - `uniquename(str, dlm)` dropped the delimiter when reconstructing the base name of a
    `str0 * dlm * n` input containing several delimiters (`uniquename("x_3_1", '_')` returned
    `"x3_1"`), and a bare number was treated as a suffix. `uniquename` also takes a new keyword
    `parse_suffix=false` to count a name literally, which `add_node!` now uses so that schematic
    node ids honor their documented behavior: a `base_id` ending in `_<n>` (e.g. `x_3_1`) is used
    as-is and only gets a `_n` suffix if that id is already in use.
  - The `SingleTransmon` example's `single_transmon` now honors its `mesh_order` keyword: the
    solid-model meshing order was hardcoded to `2`, so passing `mesh_order` had no effect. It
    now calls `SolidModels.mesh_order(mesh_order)`, and the docstring lists the previously
    omitted `mesh_order` and `total_length` keywords.
  - `polytext!` names glyph cells by Unicode codepoint (e.g. `PolyTextSansMono_U0041`) instead
    of by the character itself, so upper- and lowercase glyphs no longer produce cell names that
    collide under the GDS writer's case-insensitive duplicate check, and glyphs for characters
    outside the GDSII name charset (`/`, `"`, `α`, …) no longer trigger invalid-name warnings
    on save. (#321)
  - `bspline_approximation` now canonicalizes traversal direction, so approximating a segment
    and its `reverse` yields chains that are exact reverses of one another (same sub-segment
    count, same split points). Previously the error-driven refinement was not reversal-symmetric,
    so it could place split points at ulp-different coordinates — or split into a different number
    of sub-segments — depending on traversal direction. This surfaced in `render_conformal!`: two
    faces sharing a curved edge traverse it in opposite directions, so a direction-dependent
    approximation left the shared boundary non-manifold. Endpoints are compared with a tolerance
    band (so nearly-coincident endpoints don't flip on floating-point noise), and the result is
    reversed back to the caller's traversal direction, so GDS discretization, stock `render!`, and
    `render_conformal!` all agree on a shared curve.
  - Graphics: datatypes other than `0` on a GDS layer now get a color derived from that
    layer's base color (same hue, four evenly spread CIELCh lightness levels, repeating every
    five datatypes) instead of an unrelated categorical color from a large index jump. Datatype
    `0` colors are unchanged. (#306)

## 1.19.0 (2026-09-14)

### Added

  - `load_parameter_set` (exported from `SchematicDrivenLayout`) loads a `ParameterSet` from a
    YAML file path. Requires `YAML.jl` to be loaded.
  - `split_t_junctions!` (exported from `DeviceLayout`) injects foreign vertices onto edges
    (straight or `Paths.Turn`/`Paths.BSpline`) using an `RTree`-based noding core, with three
    methods: asymmetric `(targets, sources...)` for general 2D / GDS-gap use, single-argument
    `(regions)` for self-noding shorthand, and symmetric all-pairs `(groups::AbstractDict)`
    that injects each group's vertices onto every other group's edges — the form needed to
    make adjacent physical groups conformal before `render_conformal!`. Curved edges are split
    natively via `Paths.split`; no discretization.
  - `SemanticMeta` is now totally ordered (`Base.isless` on `(layer, index, level)`), so it can
    key a sorted collection. In particular the all-pairs `split_t_junctions!(groups::AbstractDict)`
    can be keyed directly by `SemanticMeta`, giving deterministic all-pairs ownership without a
    caller-supplied `Symbol` key.

### Fixed

  - `render_conformal!` now handles `Ellipse` primitives (including circles
    produced by `Circle` and by autofill patterns). Previously `to_primitives`
    kept ellipses as native OCC primitives, but the conformal-emit dispatch had
    no `Ellipse` method, so `render_conformal!` on any `CoordinateSystem`
    containing an ellipse fell through to the generic vector path and errored.
    Circles route through `CurvilinearPolygon` (four 90° arcs), the same contour
    a circular hole comes out of `difference2d_curved`, so a placed circle and a
    boolean-cut circular hole at the same location share cached arc entities.
    Non-circular ellipses (not exactly arc-representable) emit a native
    `add_ellipse`; a smooth closed curve has nothing to share with neighbours.

### Changed

  - Added a precompile workload for the schematic workflow. Precompilation will take longer, but
  first execution in all subsequent new Julia sessions will be faster.
  - `Route` and `RouteComponent` now have their concrete `RouteRule` type as a second type parameter
  (after coordinate type). This should not have functional consequences for ordinary usage, but it
  does mean that `Route{T}` and `RouteComponent{T}` are no longer concrete, and their `RouteRule` cannot
  be changed in-place to a different type.
  - Improved pretty printing at the REPL for paths, routes, schematics, coordinate systems,
    components, solid models, geometry entities, styles, hooks, references, and text. Compact
    displays now summarize the most useful state, while detailed displays expose items such as
    nodes, edges, coordinates, style settings, array shape, and physical-group entity counts.

### Removed

  - `ArrayEntity`, an unexported and undocumented wrapper that presented an array of
    `GeometryEntity` as a single entity. Use a plain `Vector` of entities instead.

## 1.18.1 (2026-09-07)

### Fixed

  - B-spline approximation of an offset curve near or beyond a cusp (offset magnitude
    approaching or exceeding the base curve's radius of curvature) could silently return
    results exceeding the requested tolerance; such curves are now refined to tolerance
    where possible and warn otherwise.
  - Curve recovery (`union2d_curved` and friends) preserves arcs from path nodes styled with
    `Plain` or `OptionalStyle` (as produced by `not_simulated`/`only_simulated` and friends),
    which previously fell back to discretization.
  - The `Rounded` style now works on `Paths.Node` with `Straight` or `Turn` segments
  - Fixed KeyError in `_collect_mesh_control_points!` when a group emits no samples

## 1.18.0 (2026-08-24)

### Added

  - OpenCascade SolidModel rendering adds radius-sized mesh control points at the centers of
    exact circular arcs by default, locally capping rounded-corner and path-turn mesh sizes
    at the radius when `mesh_scale() <= 1`, without refining their entire enclosing entities.
    For `extrude_z!` postrender operations, generated perimeter and curvature controls are
    repeated along the extrusion.
    Pass `curvature_sizing=false` to `render!` or `render_conformal!` to retain perimeter-only sizing.
  - Graphics export accepts a layout-coordinate `bbox` viewport, a `metadata_filter` passed
    through to `flatten`, configurable `dpi`, and transparent, white, black, or RGB(A) backgrounds.
    `layercolors` may use exact `GDSMeta` keys to distinguish datatypes on the same GDS layer.

### Fixed

  - Mesh control-point sets that resolve to the same `(h, α)` no longer overwrite one another
    when the default grading parameter is applied.
  - Graphics export now preserves aspect ratio when only `width` or `height` is supplied, rather than
    capping width-only output at 288 pixels high. If neither is supplied, the maximum dimension is capped at 4 inches. Reference bounding boxes render again, and GDS layers
    above 255 receive palette colors instead of all falling back to black.
  - Path termination and `SimpleNoRender` halos now use constant-offset edges instead of the generic
    functional-offset fallback. The rendered discretization of these halos on curves may change but
    will be geometrically equivalent within tolerance.
  - `SolidModels.revolve!` now accepts unitful axis points and directions, converting point
    coordinates to the solid-model unit and direction components to a common unit. Unitless
    points and directions remain supported.
  - `SolidModels.dimtags` applied to a vector of physical groups now returns a flat vector of
    `(dimension, tag)` tuples, as its docstring specifies, instead of a vector of per-group
    vectors.
  - `SolidModels.remove_group!` applied to a collection of group names now returns a flat
    (empty) dimtag vector, so it can be used as a postrender operation. Previously it returned
    a vector of vectors and raised a `BoundsError` when the postrender machinery assigned the
    result to a physical group.
  - `addstyle!(d::StyleDict, s::GeometryEntityStyle, node::Clipper.PolyNode)` no longer throws
    an `UndefVarError`. This documented form of `addstyle!` referred to an undefined name in
    its body, so it never worked; the equivalent `d[node] = s` spelling was unaffected.
  - `rem_node!` now removes the node from a `SchematicGraph`'s name lookup as well as from its
    node list. Previously the removed node stayed reachable as `g.<id>`, and using it then
    failed obscurely — with a `MethodError` mentioning `Nothing`, or a `KeyError` whose key is
    the whole `ComponentNode` — instead of reporting that the node had been removed.

## 1.17.0 (2026-08-10)

### Added

  - Corner rounding now handles **arc-arc corners** (where two circular arcs meet), in
    addition to straight-straight and line-arc corners. `Rounded` fillets such a corner with
    an arc tangent to both adjacent arcs, honoring `p0`/`inverse_selection` like the other
    corner types, on both the GDS and `SolidModel` paths. New exports
    `Curvilinear.arc_arc_cornerindices` and `Curvilinear.rounded_corner_segment_arc_arc`.
  - Added recursive `merge` and `merge!` support for `ParameterSet`, with later sources taking
    precedence and no mutable parameter data shared with the sources. `merge!` rebuilds the
    destination's namespaces, so scoped views held from before the merge are stale and must be
    re-derived.
  - Added `extract_parameter_set(g::SchematicGraph)` to create a detached parameter tree from
    supported final graph-component values, including defaults and recursively realized
    composite subgraphs while preserving attached top-level metadata. Scalar leaves and
    one-dimensional `AbstractArray`s including ranges and views are retained as plain vectors;
    unsupported custom values such as `Point`s are omitted.
  - Added in-place style helpers `only_simulated!` and `only_solidmodel!` to match the in-place versions
    of `not_simulated!` and `not_solidmodel!`. All eight style helpers (in-place and out-of-place versions)
    are exported from `.SchematicDrivenLayout`.
  - The style helpers `not_simulated!` and `not_solidmodel!` now recurse through all references
    to structures of any valid type. Previously array references and non-`CoordinateSystem` structures
    raised a `MethodError` part-way through the traversal. References to `Path`s are handled by
    replacing the `Path` with an equivalent `CoordinateSystem` containing its references and its undecorated
    nodes separately.
  - `round_layer` and `round_layer!` apply corner rounding to the rendered geometry of a
    layer as a post-render pass. The layer's elements (including those inside references)
    are flattened and unioned before rounding, so corners are rounded correctly where
    separately-drawn shapes meet, and holes are preserved. Rounding is symbolic
    (`CurvilinearRegion` with true arcs); for `CoordinateSystem` input, curves already
    present in the layer survive the union exactly when their full discretized footprint
    remains on the result boundary.
  - Added `SolidModels.ConformalRender` submodule with `ConformalRenderContext` and `render_conformal!(::SolidModel, ...)`, an alternative method for rendering to a `SolidModel` that reuses 1D OCC entities where possible, allowing the global fragment-and-map pass to be skipped if preconditions are met.

### Changed

  - `ParameterSet` namespaces are now copied by assignment from another root or scoped
    `ParameterSet`, enabling independent programmatic templates such as
    `design.components.q1 = library.templates.qubit`.
  - Parameter-set YAML output now emits `Unitful.Quantity` values as unquoted plain scalars.

### Fixed

  - The style helpers are now idempotent, and will not change entities that already have the identical
  `OptionalStyle` as their outer style.
  - `ArrayReferences` as `Path` attachments now work with retrieving references and finding transformations (`refs` and `transformation`).
  - `SolidModelTarget` extrusion of levelwise layers treats positive thickness as "away from substrate" at all levels. Previously a levelwise `thickness` vector extruded levels 3 and 4 (and 7 and 8, and so on) toward the substrate instead of away from it.
  - `halo` of a `PeriodicStyle` is now taken substyle by substyle, as for
    `CompoundStyle`. Previously, attachments on the periodic substyles were dropped
    from the halo, and periodic styles starting with a zero-extent substyle produced no halo.

## 1.16.1 (2026-07-28)

### Fixed

  - Zero-length path nodes and compound subsegments with continuous styles (for example a
    zero-angle `Turn`) are ignored during rendering instead of triggering the closed-segment
    check meant for full turns. As a result, zero-length pieces (such as those left around
    overlay terminations) no longer emit degenerate zero-area polygons in rendered output. (#269)
  - Loops removed by styling (`NoRender`, including via `OptionalStyle`/`optional_entity` or a
    `StyleDict` entry, nested inside `Rounded`) expand to no polygons instead of zero-point
    `Polygon`s, which reached `Cell`s and could not be written to GDS. (#269)

## 1.16.0 (2026-07-20)

In addition to new features and bug fixes, this release substantially refactors
rendering of curvilinear entities. Rendered point counts and positions will change,
but the resulting geometry is generally at least as faithful to tolerance.

### Rendering

  - GDS curvilinear rendering (`Turn`, `Trace`, `CPW`, `Strands`, offset segments, corner
    rounding, etc.) is now routed through the same `pathtopolys`/`CurvilinearPolygon`
    pipeline as `SolidModel` rendering, so both backends resolve curves and round
    corners identically.
  - Removed `DeviceLayout.adapted_grid`; all curve discretization is now
    curvature-based and tolerance-controlled via `atol`/`rtol`. The `max_recursions`,
    `max_change`, `rand_factor`, and `grid_step` render keywords no longer have any
    effect.
  - `Turn` and constant-offset `Turn` segments are sampled uniformly instead of marching with the
    general curvature-controlled kernel, making turn discretization faster and avoiding
    over-refinement in some cases. Degenerate turns (zero sweep, zero radius,
    `|offset| == r`) now discretize to exactly two points, and offset turns with
    `|offset| > r` keep exact endpoints.
  - Discretization of a circle (equal-radii `Ellipse`) now uses uniform sampling at the
    tolerance-derived angular step (`circular_arc`) instead of the general
    curvature-controlled kernel, and circles take a fast bounding-box path with no
    discretization.
  - Added a cached arc-length reparameterization to `Paths.BSpline`, making `pathlength`,
    `Paths.t_to_arclength`, and `Paths.arclength_to_t` much faster (~15x for a single
    `arclength_to_t` call). The forward map still uses QuadGK integration; `arclength_to_t` now uses a
    table-seeded Newton iteration (relative tolerance `1e-12`) in place of `Optim`-based
    minimization, so results may differ from previous versions within tolerance.
  - A path node with a 360-degree `Turn` is now split into two half turns during rendering.

### Added

  - Added `recover_curves` and the curve-preserving Boolean variants `union2d_curved`,
    `difference2d_curved`, `intersect2d_curved`, and `xor2d_curved`, which recover
    original curves (arcs, splines) from a clipped result wherever their discretized
    footprint survived the operation intact, returning a `Vector{CurvilinearRegion}`.
  - Added `WithDirection <: GeometryEntityStyle` to annotate geometry entities with a direction (CCW from +x in local frame). The direction transforms with the entity under rotations and reflections, allowing extraction of the final global direction for use in simulation configuration. `ExamplePDK.ChipTemplates.example_launcher` now styles its simulated-only `PORT` rectangle with `WithDirection`, and the `DemoQPU17` solidmodel example extracts port and junction directions with `ExamplePDK.port_directions` instead of computing them by hand (removing the `lumped_direction` keyword from its config-building functions).
  - Added `SolidModels.check_port_connectivity`, using `SolidModels.connected_components` to report ports as `:open`, `:short`, `:floating`, or `:missing`
  - Added `detect_non_boundary_contacts=false` keyword argument to `SolidModels.connected_components`; when `true`, 1d edges embedded in the interior of 2D surfaces (like the feet of staple air bridges) will be treated as connecting
  - Added `examples/DemoQPU17/solidmodel.jl` demonstrating large-scale SolidModel construction and configuration, including a check for open charge lines and shorted flux lines with the new functionality above
  - Parsing and serializing a `ParameterSet` to/from YAML now supports arrays of `Unitful` quantities (e.g. `[0μm, 25μm, 50μm]`), matching scalar handling

### Fixed

  - `Rounded` applied to a dimensionless polygon or `CurvilinearPolygon` now treats a
    real-valued radius as an absolute length by default (pass `relative=true` to
    `round_to_curvilinearpolygon` for length-relative fillets).
  - Rendering an offset segment with a `CompoundStyle` now throws an `ArgumentError`.
  - Fixed composite rounding of a `ClippedPolygon` dropping its holes (#241). Internally, `CurvilinearRegion` now normalizes holes to clockwise winding on construction (matching `ClippedPolygon` hole contours), and `to_polygons` reconstitutes the region with a single positive-fill `union2d` instead of `difference2d`, so hole subtraction no longer depends on input winding.
  - Fixed bug where exact floating point comparison in `autofill` could lead to a gridpoint on an interior edge being filled
  - Fixed `RelativeRounded`'s element-type fallback to use the preferred coordinate type instead of bare `Unitful.μm`, avoiding unit-promotion errors when selecting a rounding point (`p0`) without an explicit coordinate type
  - Fixed a nested-rounding parity check in line-arc corner rounding that caused an error for repeated rounding with identical radius

## 1.15.0 (2026-06-14)

  - Added `SolidModels.populate_size_fields!(cs::AbstractCoordinateSystem)`
so the size-field control points can be built from a `Schematic` (or any
coordinate system) with no `SolidModel` and no geometry kernel.
  - Renamed `ExamplePDK` component parameters to follow the component style guide
    (`<feature>_<dimension>` naming, `_count`/`_trace`/`_radius`/`_gap` suffixes, no
    `w_`/`h_`/`l_`/`n_` prefixes or non-searchable names) and added length-type
    annotations to absolute `rounding` parameters. Affected components include
    `ExampleChip`, `ExampleSeriesClawCapacitor`/`ExampleShuntClawCapacitor`,
    `ExampleSimpleJunction`/`ExampleSimpleSQUID`, `ExampleTappedHairpin`,
    `ExampleFilteredHairpinReadout`, `ExampleClawedMeanderReadout`, `ExampleStarTransmon`,
    `ExampleStarIsland`, and `ExampleRectangleTransmon`/`ExampleRectangleIsland`. Magic
    numbers in `ExampleStarTransmon`/`ExampleStarIsland` geometry were extracted to
    parameters. `ExamplePDK` makes no API-stability guarantee, so these are not treated
    as breaking changes to DeviceLayout.jl.

## 1.14.0 (2026-05-28)

  - Added `ParameterSet`, a nested dictionary wrapper with dot-access for reading and
    writing design parameters, plus `resolve` and `leaf_params` helpers
    - Added a `ParameterSetYAMLExt` weak-dep extension loaded via `using YAML` that
    enables `ParameterSet(path::String)` / `ParameterSet(io::IO)` construction and
    `save_parameter_set` with Unitful round-tripping
    - Added `SchematicGraph(name, ps)` to carry a `ParameterSet` on the graph, plumbed
    through `_build_subcomponents` via `parameter_set(graph)` and
    `create_component(T, ps, address)`
    - Added `set_parameters(c, ps, address; kwargs...)` and the scoped form
    `set_parameters(c, sub::ParameterSet)` for the templates-aliasing pattern:
    overlay `ParameterSet` leaves on top of a template instance, with optional
    composite-level kwargs winning over the overlay. Unknown leaves under the
    address surface as `ArgumentError` at composite-build time
  - Added `SchematicDrivenLayout.footprint_halo` for implementing fast custom halos with less boilerplate
  - Added optional `rtol` keyword argument for `render!`/`to_polygons` to allow larger features to be rendered with relaxed tolerance; if provided, curves are discretized with tolerance `max(atol, rtol * local_curvature_radius)`
  - Added `StyledHook <: Hook`, which wraps a hook with a `Paths.Style`; `Path` and `RouteComponent` hooks are now `SyledHooks`
  - Added graph-level `terminate!`, which fuses an open or short path termination to a specified node and hook, with cross-section for termination provided by the hook (if a `StyledHook`) or by the user
  - Docs: Added SolidModel section to FAQ/Troubleshooting addressing common issues and suggesting a debugging checklist
  - Fixed `Path` intersections on mixed coordinate contexts
  - Fixed issue where rendering keyword arguments could be dropped for compound segments with non-compound styles
  - Fixed overly-strict `Ellipse` and `Circle` constructors to allow different center and radius coordinate types
  - Fixed incorrect loading of GDS array references with nonzero origin

## 1.13.0 (2026-04-28)

  - Added layerwise Booleans `union2d_layerwise`, `difference2d_layerwise`, `intersect2d_layerwise`, and `xor2d_layerwise`
  - Added `clip_tiled` for tiled clipping of large polygon sets
  - Added `Polygons.area`
  - Normalized rotation angles to [0, 360) when writing GDS files
  - `Path` now uses the preferred coordinate type (`typeof(1.0UPREFERRED)`) when the coordinate type is not explicitly specified; use `Path{T}(...)` or (e.g.) `Path(nm, ...)` for explicit control
  - `offset` now returns polygons with interior cuts instead of separate outer and hole contours when holes are present
  - Deprecated `cliptree(op, s, c; kwargs...)` in favor of `clip(op, s, c; kwargs...).tree`
  - Fixed bug where `default_parameters` would throw an error if `@compdef` parameter defaults referenced earlier parameters
  - Fixed overly-strict argument types for polygon clipping methods
  - Fixed `selection_tolerance` not being forwarded when applying a transformation to a `Rounded` style
  - Fixed `perimeter(::ClippedPolygon)` to sum over all outermost contours rather than just the first
  - Fixed errors when rendering or clipping an empty `ClippedPolygon`
  - Fixed degenerate cases in line-arc corner rounding that could produce `NaN` values or arcs too small for SolidModel rendering

## 1.12.0 (2026-04-13)

  - Added `auto_union` SolidModel rendering option; if `true`, self-unions every 2D group before any other postrendering (default `false`)
  - Added `skip_unused_layers` SolidModel rendering option; if `true`, entities in layers not referenced by postrendering operations or `retained_physical_groups` are not rendered (default `false`)
  - Added `SolidModels.connected_components`, which takes a group or collection of groups and returns the connected components of entities in those groups as vectors of `(dim, tag)` tuples
  - Added tolerance-based `to_polygons` rendering for CurvilinearPolygon and CurvilinearRegion (no longer using a fixed 181 points per curve)
  - Improved efficiency of autofill point-in-polygon algorithm
  - Fixed `uniquename` not being called on default route names in some schematic routing methods
  - Fixed ClippedPolygon rendering bug that allowed keyhole cuts to pass through other holes

## 1.11.2 (2026-03-31)

  - Fixed unit promotion in rounding that could hit a Unitful bug (Unitful.jl#845)
  - Fixed `kwargs...` forwarding for CurvilinearRegion `to_polygons`

## 1.11.1 (2026-03-30)

  - Fixed dispatch error for rounding of styled entities introduced by 1.11.0
  - Fixed relative radius handling in line-arc rounding
  - Fixed `circular_arc([θ1, θ2], ...)` method so `θ1 = θ2` gives a vector with a single point rather than `nothing`

## 1.11.0 (2026-03-23)

This release adds line-arc corner rounding and improves SolidModel robustness:

  - Added support for rounding line-arc corners in `CurvilinearPolygon` and the SolidModel rendering pipeline, extending the `Rounded` style which previously only handled straight-straight corners
  - Changed SolidModel fragment recipe to fragment adjacent dimensions pairwise, fixing `PLC Error` failures when meshing geometries with extrusions at multiple height levels
  - Added `hash` and `==` for `Straight` and `Turn` path segments; also fixed `BSpline` hash and equality to give consistent results for equivalent segments with different `Unitful` unit choices
  - Improved `plan` performance by caching `hooks` results per component, avoiding redundant recomputation

Several bugs have also been fixed:

  - Fixed `render!` overwriting user-provided path metadata with default `GDSMeta()` when rendering a `Path` to `Cell`
  - Fixed `show` for empty `Cell`
  - Fixed `extent` calculation for `SimpleStrands` with more than one strand
  - Fixed error computing halo of a taper with inner delta
  - Fixed operator precedence in 45-degree routing double turn check
  - Fixed `CompoundRouteRule` default `leg_lengths` type (`Vector{Int}` instead of `Vector{Float64}`)
  - Fixed `route!` with `CompoundRouteRule` using wrong length for default style vector
  - Fixed `direction` for zero-angle `Turn` to avoid division by zero

## 1.10.0 (2026-03-04)

This release includes several new features and fixes involving Path styles:

  - Added `Paths.PeriodicStyle`, which cycles between substyles in a repeating sequence
  - Added `margin` keyword to `terminate!` to allow terminating a specified distance before the end of the path
  - Added `Paths.round_trace_transitions!` for splicing rounded tapers between `Trace` styles
  - Added `overlay_index` keyword to `terminate!` to allow applying terminations to overlay styles
  - Fixed incorrect behaviors when extending certain `Paths`: overlay styles continue as overlays, while terminations continue as `NoRenderContinuous`
  - Fixed incompatibility issues for combinations of compound, decorated, overlay, and termination styles
  - Fixed bug where zero-length path segments could cause SolidModel rendering to fail
  - Fixed bug where a generic taper inside a `simplify`-ed path would lead to an error thrown in rendering
  - Fixed bug where references in a decorated style applied as an overlay would be ignored by `halo`

There are also several minor features and fixes:

  - Added `SchematicDrivenLayout.filter_parameters` for sharing parameters between composite components and subcomponents
  - Added `rename_duplicates` option to `GDSWriterOptions`
  - Added experimental Text entity support to graphics backend
  - Fixed bug where `map_metadata!` would map multiply-referenced structures multiple times
  - Fixed bug where `@composite_variant` would not forward `map_hooks` to base variant when defined with component instance rather than type

The documentation has also been reorganized and improved:

  - Moved API reference material to separate pages
  - Added several tutorials
  - Added a style guide for component definition
  - Improved or expanded several sections, including explanation of rendering and solid models

## 1.9.0 (2026-02-09)

  - Added `SingleChannelRouting`, which allows multiple paths to be routed in parallel in the same `Channel` (defined by a path with a trace style), entering and exiting the channel in different places
  - Added memoization for B-spline optimization (`auto_speed`), so a given curve only needs `auto_speed` to do any computation once per Julia session
  - Changed default CPW mesh size to use `2 * min(trace, gap)` (higher element quality when trace and gap are very different)
  - Changed default global mesh grading from `0.9` to `0.75` (more robust meshing for complex geometries, relatively small cost)
  - Changed threshold for GDSII layer/datatype number spec warning to 32767; added `GDSWriterOptions` to configure this
  - Fixed `SolidModel` rendering issue where some exterior boundaries might not be tagged
  - Fixed breaking error with `apply_size_to_surfaces=true` supplied via `MeshingParameters`; it is still deprecated as of 1.8.0 and has no effect, but no longer throws an error

## 1.8.0 (2026-01-05)

  - Mesh size fields are no longer controlled via `PhysicalGroup` internally, this change
    allows for changing the size field associated to a `SolidModel` after `render!` via the
    global parameters accessed in `MeshSized`. This reduces the number of entities in any
    global boolean operations, improving performance, along with separating the concerns of
    rendering and meshing thereby improving user experience.

  - Deprecated `SolidModels.MeshingParameters` in favour of new `mesh_scale`, `mesh_order`,
    `mesh_grading_default` accessed from `SolidModels`. Removed `apply_size_to_surfaces`.
  - Improvements to `SolidModels.render!` to improve stability and performance.

      + Changed `SolidModels.restrict_to_volume!` to perform a check if the simulation domain
        already bounds all two and three dimensional objects, if so skips operation.
      + Changed `SolidModels.render!` to incorporate a two stage `_fragment_and_map!` operation,
        reconciling vertices and segments before reconciling all entities. This improves the
        robustness of the OpenCascade integration which can error in synchronization if too much
        reconciliation is required all at once by `fragment`.
      + These two operations in conjunction with the removal of `MeshSized` entities results in
        a ~3x performance improvement in rendering the QPU17 example to `SolidModel`, and ~4.5x
        reduction in time from schematic to mesh.
  - Fixed Julia 1.11+ performance regression for B-spline optimization.

## 1.7.0 (2025-11-26)

  - Added `xor2d` for polygon XOR

  - Improved support for wave port boundaries in a `SolidModel`

      + `SolidModelTargets` now take `wave_port_layers`, a list of layer symbols used to define wave port boundary conditions
      + Added support for `LineSegment` in SolidModel
      + Added `add_wave_ports!` to automatically place wave port boundaries where specified paths/routes intersect the simulation area
      + Added option to use wave ports instead of lumped ports in the single transmon example
  - Fixed bug where `Rounded` might incorrectly not apply to a `ClippedPolygon` with a
    negative.
  - Introduced `selection_tolerance` for `Rounded` which allows a rounding style to not
    select a point unless it is within a tolerance of the target. This defaults to infinite,
    but in a future major release will be reduced to a value consistent with floating point arithmetic.
  - Improved rendering performance for curves and circles

For developers, the test suite now uses the TestItem framework, and new benchmarks have been added to the benchmark suite.

## 1.6.0 (2025-10-16)

  - Improved metadata handling for `LayoutTarget` and `SolidModelTarget`

      + SolidModelTargets will now ignore `NORENDER_META` (the `:norender` layer)
      + SolidModelTargets now take `ignored_layers`, a list of layer symbols which are not rendered
      + LayoutTargets now allow overriding the mapping of `GDSMeta` by setting `target.map_meta_dict[my_gdsmeta] = my_override`, allowing changes to different `GDSMeta` or `nothing` rather than always mapping a `GDSMeta` to itself

  - Changed `remove_group!` SolidModel postrendering operation to use `remove_entities=true` by default, fixing the unexpected and undesired default behavior that only removed the record of the group and not its entities
  - Changed routing errors to be logged instead of throwing exceptions, so that a "best-effort" route is always drawn
  - Changed graphical backend to display everything in the entire reference hierarchy by default, rather than only displaying the contents of the top-level coordinate system
  - Added default metadata map, so that a CoordinateSystem or Component with SemanticMeta can be rendered directly to a Cell for quick GDS inspection
  - Added graphical `show` method for CoordinateSystem (like what `Cell` already had), so `julia> my_cs` or `julia> geometry(my_component)` will display the geometry if graphical output is available (for example, in the Julia for VS Code REPL)
  - Added dark theme for graphical output (lighter colors that look better on dark background) and `DeviceLayout.Graphics.set_theme!(theme)` for `"light"` (default) and `"dark"` themes
  - Changed ellipse rendering to use `atol` for absolute tolerance by default (supplying `Δθ` keyword will still use that as angular step)
  - Deprecated `circle` in favor of `Circle` (exact circle entity) and `circle_polygon` (discretized by angular step)
  - Deprecated `rounded` keyword in SolidModel rendering; supplying `Δθ` keyword alone will discretize ellipses

## 1.5.0 (2025-10-10)

  - Added `auto_speed`, `endpoints_curvature`, and `auto_curvature` keyword options to `bspline!` and `BSplineRouting`

      + `auto_speed` sets the speed at endpoints to avoid sharp bends (minimizing the integrated square of the curvature derivative with respect to arclength)
      + `endpoints_curvature` sets boundary conditions on the curvature (by inserting extra waypoints)
      + `auto_curvature` B-spline sets curvature at endpoints to match previous segment (or to zero if there is no previous segment)
      + Both `endpoints_speed` and `endpoints_curvature` can be specified as two-element iterables to set the start and end boundary conditions separately

  - Added `spec_warnings` keyword option for `save` to allow disabling warnings about cell names violating the GDSII specification (modern tools will accept a broader range of names than strictly allowed by the specification)
  - Added `unfold` method for point arrays to help construct polygons with mirror symmetry
  - Added FAQ entry about MeshSized/OptionalEntity styling on Paths
  - Fixed incorrect conversion and reflection of split BSplines
  - Fixed issue causing duplicate `Cell` names with paths and composite components, where rendering would use the component's name rather than a unique name

## 1.4.2 (2025-07-16)

  - Removed invalid keyword constructor without type parameters for `@compdef`-ed components with type parameters, so it can be overridden without warnings
  - Fixed `1` character in PolyTextSansMono
  - Fixed autofill exclusion in DemoQPU17
  - Removed stale Memoize.jl dependency
  - Minor documentation improvements

## 1.4.1 (2025-07-08)

  - `SolidModels.check_overlap` now skips empty groups
  - Built-in components `Spacer`, `ArrowAnnotation`, and `WeatherVane` now default to coordinate type `typeof(1.0UPREFERRED)` if no coordinate type is specified in the constructor
  - Improvements to ExamplePDK/DemoQPU17 component mesh sizing
  - Minor documentation improvements

## 1.4.0 (2025-07-01)

  - Added `SolidModels.check_overlap(::SolidModel)` for checking overlap of physical groups in a `SolidModel`
  - `Path`s containing offset B-splines and other arbitrary curves are rendered to `SolidModel` more quickly and using fewer entities for B-spline approximation
  - Rendering keyword `atol` now controls tolerance of B-spline approximation of offset B-splines and other arbitrary curves when rendering to a `SolidModel` (default tolerance remains `1.0nm`)

## 1.3.0 (2025-06-06)

  - Added `set_periodic!` to `SolidModels` to enable periodic meshes
  - `CompositeComponent` geometry now preserves subcomponents instead of replacing them with `CoordinateSystem`s, unless `build!` is called explicitly on the composite component's schematic or the parent schematic
  - Minor documentation improvements

### Fixed

  - `DecoratedStyle` and `CompoundStyle` are no longer missing any of the methods `width`, `trace`, or `gap` (forwarded to the underlying style)
  - `GeometryEntity` interface methods (`lowerleft/upperright/bounds`, `footprint`, `halo`) for `StyledEntity` now fall back to underlying entity as documented;
    specialized behavior for `NoRender` and `OptionalStyle` is preserved but now documented
  - `halo(c::ClippedPolygon)` is now consistent with the halo of an `AbstractPolygon` vector containing `c`, using the clipped polygon itself rather than its `bounds`
  - `footprint(::ClippedPolygon)` now uses outer contour if there's only one (and `bounds` otherwise, as before)

## 1.2.0 (2025-04-28)

  - Composite components can define `_build_subcomponents` to return a `NamedTuple` with keys that differ from component names
  - `Turn` segments with `SimpleTrace` or `SimpleCPW` styles now use `atol` to determine the discretization; this is faster and in some cases more accurate than the fallback method using `adapted_grid`

### Fixed

  - Rounding no longer fails when available length is less than `min_side_len` only due to numerical precision issues
  - Circular arcs in rounded polygons will no longer occasionally produce very short edges near the endpoints, and are instead now drawn with equally spaced points including the endpoints
  - Added missing `hash` and `convert` methods for `ScaledIsometry`

## 1.1.1 (2025-04-16)

  - Improved performance of nested `CompositeComponent`s by storing hooks after first computation
  - Improved performance of `ComponentNode` global transformation calculations by traversing the coordinate system hierarchy bottom-up
  - Updated compat for MetaGraphs.jl to require 0.8, fixing precompilation on Julia v1.12 beta

## 1.1.0 (2025-04-07)

  - Added `generate_pdk`, `generate_component_package`, and `generate_component_definition` to `SchematicDrivenLayout` to help users create packages and files from templates
  - Lowered default for meshing parameter `α_default` from `1.0` to `0.9` to improve robustness
  - Docs: Added closed-loop optimization example with single transmon
  - Docs: Updated to clarify that `build!` is not necessary

### Fixed

  - `launch!` without rounding now has the correct gap behind the pad
  - `terminate!` with `initial=true` appends the termination before the `Path` start as documented (previously incorrectly kept `p0(path)` constant, shifting the rest of the `Path` forward)
  - `terminate!` with rounding on a curve is still drawn as straight but keeps the full underlying segment (previously consumed some turn angle to replace with straight segment including rounding length)

## 1.0.0 (2025-02-27)

Initial release.
