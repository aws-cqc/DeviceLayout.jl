# [Solid Models](@id concept-solidmodels)

We can render geometry to a [3D model](./solidmodels.md). DeviceLayout.jl uses [Open CASCADE Technology](https://dev.opencascade.org/), an open-source 3D geometry library, through the API provided by [Gmsh](https://www.gmsh.info/doc/texinfo/gmsh.html), a 3D finite element mesh generator.

Starting with purely 2D geometry, we can generate a [`SolidModel`](@ref) by providing a map from layer name to position in the third dimension (`zmap`) as well as a list of Booleans, extrusions, and other operations to perform after rendering the 2D entities (`postrender_ops`).

It's not really recommended to do this directly from geometry-level layout. There are tools in the schematic-driven layout interface that handle some of the complexity for you (see [`SchematicDrivenLayout.SolidModelTarget`](@ref)). Making out-of-plane "crossovers" can also be a bit involved, so there's a helper method [`SolidModels.staple_bridge_postrendering`](@ref) to generate the postrendering operations for a basic "staple" configuration.

The 2D-to-3D pipeline is one reason to work with "native" geometry in a `CoordinateSystem`, rather than discretizing everything into `Polygon`s as we would for a `Cell`. When we render curved Paths and rounded shapes to a `SolidModel`, circular arcs in paths and rounded corners are represented as exact circular arcs, and arbitrary curves are approximated with cubic B-splines. This not only keeps model size down but also allows Gmsh to make better meshes.

Moreover, when DeviceLayout.jl renders path segments and certain other entities, it automatically sets mesh sizing information to help Gmsh make better meshes. You can also annotate entities with the [`MeshSized`](@ref) style to provide such information manually.

See [API Reference: SolidModels](@ref api-solidmodels).

## What is a SolidModel?

A [`SolidModel`](@ref) wraps the Gmsh meshing library, managing a named Gmsh model together with a collection of **physical groups** that organize entities by name and dimension. Internally it holds four dictionaries of physical groups -- one per geometric dimension (0 through 3) -- plus a reference to the geometry kernel.

The default Open CASCADE kernel is the right choice for virtually all simulation workflows. It provides exact B-Rep geometry, Boolean operations, and conformal fragmentation. There is also some support for the "native" Gmsh kernel, which can be useful for simple meshes but cannot perform the Boolean operations essential for building a valid simulation model.

## Physical groups

Physical groups are the central abstraction connecting geometry to simulation. A **physical group** is a named collection of geometric entities at a single dimension.

When rendering to a `SolidModel`, entity metadata creates physical groups whose names default to the original layer names as strings. You generally work with physical groups rather than individual entities in the 3D interface.

When a simulation solver like Palace reads the exported mesh, it uses physical group names to assign material properties, boundary conditions, and excitation ports. The [`attributes`](@ref SolidModels.attributes) function builds a dictionary mapping group names to integer tags for solver configuration files.

You will generally work with physical groups rather than individual entities in the 3D geometry interface, using "postrendering" operations to build up new physical groups that correspond to materials and boundaries.

## The 2D-to-3D pipeline

Rendering a design to a `SolidModel` follows the general [rendering pattern](@ref concept-rendering) with extra "postrendering" steps for the third dimension. The five stages are:

```
flatten --> to_primitives --> physical groups --> postrender ops --> fragment & cleanup
```

### 1. Flatten

`flatten(cs)` collapses the coordinate-system hierarchy into a single list of positioned elements with their metadata, resolving all `StructureReference` transformations into global coordinates.

### 2. Primitive dispatch

Each element is converted to kernel-native geometry via `to_primitives(sm, entity)`. OpenCascade represents curves and ellipses as exact geometry. Exact arcs produce smoother meshes with fewer elements—see the example [here](./geometry.md#Solid-Models).

Styles are applied to styled entities. Styles that don't change the geometry, such as [`MeshSized`](@ref), keep native curves, and `Rounded` keeps exact arcs on OpenCascade. Any other style, including a user-defined one, is applied through `to_polygons` as in 2D rendering, which discretizes curves; OpenCascade warns when that happens.

### 3. Physical group creation

Rendered entities are grouped by their mapped layer name. The `map_meta` function controls this mapping; when rendering through a `SolidModelTarget`, it applies rules for levelwise layers (appending `_L1`, `_L2`, etc.) and indexed layers (appending `_1`, `_2`, etc.). At this stage, entities also receive mesh sizing information from [`MeshSized`](@ref) metadata.

### 4. Postrender operations

After all 2D geometry is placed at its z-height, a sequence of **postrender operations** transforms flat surfaces into a complete 3D model. These operations are specified as a list of tuples:

```julia
(destination_name, operation, (args...), kwargs...)
```

The recommended pattern is to provide all postrendering operations to the `postrender_ops` keyword argument or `SolidModelTarget` in `render!`, because `render!` performs important cleanup at the very end. Specifically, it removes duplicate elements using the `fragment` operation; because this can also change the labeling of elements, it then reassigns the resulting elements to their corresponding groups.

### 5. Fragment and cleanup

The final stage ensures a **conformal mesh** where every mesh element belongs to exactly one material region and neighboring regions share faces. `render!` calls `_fragment_and_map!` twice: first on dimensions `[1, 0]` (curves and points), then on `[1, 2, 3]` (curves, surfaces, and volumes). The fragment operation splits all overlapping entities at their shared boundaries and reassigns the resulting pieces back to their original physical groups. After fragmentation, `render!` installs a mesh sizing callback and optionally removes physical groups not listed in `retained_physical_groups`.

### [SolidModelTarget and schematic-driven rendering](@id concept-solidmodeltarget)

For most users, solid modeling happens through the schematic-driven workflow rather than by calling `render!` on a `CoordinateSystem` directly. [`SolidModelTarget`](@ref SchematicDrivenLayout.SolidModelTarget) orchestrates the entire 2D-to-3D conversion:

```julia
target = SolidModelTarget(
    technology;
    bounding_layers = [:simulated_area],
    levelwise_layers = [:metal_negative],
    indexed_layers = [],
    substrate_layers = [:chip_area],
    postrender_ops = custom_ops
)
sm = SolidModel("model")
render!(sm, schematic, target)
```

**Metadata mapping:** `SolidModelTarget` controls how element metadata maps to physical group names. Entities with the `:norender` layer or layers in `ignored_layers` are skipped. The base group name comes from `layername(meta)`. Levelwise layers get `"_L$(level)"` appended; indexed layers get `"_$(index)"` appended when the index is nonzero.

**Automatic extrusion:** Extrusion heights come from the `ProcessTechnology` associated with the target. The `thickness` parameter maps each layer symbol to a thickness (or a per-level vector of thicknesses). Layers in `substrate_layers` extrude downward; all others extrude upward from their z-height. Levelwise layers are an exception, as explained below.

**Flipchip handling**: `SolidModelTarget` can be used to apply a specific interpretation of `level` in `SemanticMeta`. The level of a geometric entity describes the vertical index of its substrate surface in a "flipchip"-style stack of substrates. Metadata types without a
level attribute will default to level 1.

```
▒    ...        ▒
▒   level 3 ↓   ▒
█████████████████
▒   level 2 ↑   ▒
▒               ▒
▒   level 1 ↓   ▒
█████████████████
▒   level 0 ↑   ▒
```

The "substrate surface" z-height for a given `SemanticMeta` is calculated based on its level together with technology `chip_thicknesses` and `flipchip_gaps`. For non-levelwise layers, height and thickness are always measured along the global positive z axis, as explained above. For layers in `levelwise_layers`, positive height or extrusion thickness is always away from the substrate.

## Conformal rendering

[`render_conformal!`](@ref SolidModels.render_conformal!) is an alternative render strategy. Instead of reconciling coincident edges with the global fragment pass ([step 5](#5.-Fragment-and-cleanup)), it deduplicates shared edges through a per-render cache, so adjacent faces resolve a shared boundary to a single kernel curve. It has a geometry-level method, `render_conformal!(sm, cs::AbstractCoordinateSystem; ...)`, and a schematic-level method, the counterpart of `render!(sm, sch, target)`:

```julia
render_conformal!(sm, schematic, target)
```

!!! warning "Experimental API"
    The schematic-level method, the target's `prerender_ops` and their operations are experimental and may change in minor versions, for example as they are harmonized with the [experimental solid-model pipeline](solidmodels_experimental.md). Current limitations:

      - Each emitted 2D group of regions and the inputs of each 2D prerender operation lie in one plane, at their layer's height. The boundary of a 3D group lies in several planes, so it is a group of its own, which the 2D operations don't take.
      - `postrender_ops` and bridges are not run.
      - 1D elements such as wave ports are skipped.
      - `SolidModelComponent` parts are not imported.
      - A curve that a prerender operation cuts, or that an overlapping element of its group crosses, comes out in pieces, each ending where it was cut. A piece that [`recover_curves`](@ref) can't recover, such as one with fewer than two surviving discretization points, comes out as a polyline, where `render!` keeps it a curve. Where two groups share a cut, such as a ground formed by a difference and the union of the shapes it was cut by, each can place the cut vertex differently, up to about one discretization chord apart (see [`recover_curves`](@ref)), which leaves a short edge between them.

The schematic-level method uses the [`SolidModelTarget`](@ref SchematicDrivenLayout.SolidModelTarget)'s layers, levels, indices, technology, rendering options and physical-group names as `render!` does, and converts elements with `to_primitives` as `render!` does. Because each group is emitted once, through the edge cache, the groups are formed before emission, by the target's **`prerender_ops`** rather than its `postrender_ops`. The `ExamplePDK` single-chip target forms its metal, substrate and vacuum with these operations, shown here without the default arguments that the target spells out, or the `remove_object` and `remove_tool` options that drop its intermediate groups:

```julia
prerender_ops = [
    ("metal_negative", union_geom2d!, ("metal_negative",)),
    ("metal", difference_geom2d!, ("writeable_area", "metal_negative")),
    ("metal", union_geom2d!, ("metal", "metal_positive")),
    ("metal", difference_geom2d!, ("metal", "port")),
    ("substrate", combine_groups, ("chip_area_extrusion", 3)),
    ("vacuum", SolidModels.exclude_groups, ("simulated_area_extrusion", ["substrate"], 3))
]
```

The operations and the groups they act on, before emission:

  - The 2D operations, [`union_geom2d!`](@ref SchematicDrivenLayout.union_geom2d!) and [`difference_geom2d!`](@ref SchematicDrivenLayout.difference_geom2d!), are authored like the `union_geom!` and `difference_geom!` postrender operations, with the same dimension arguments, vectors of group names, and `remove_object` / `remove_tool` options. They use Clipper booleans that recover the curves, and the pieces of those they cut ([`recover_curves`](@ref)).
  - Each group that the technology gives a thickness is available as a 3D group `"<group>_extrusion"`, as `render!` names its extrusions, extruded from the plane of each of its elements.
  - `SolidModels.extrude_z!` as a prerender operation, `("metal_extrusion", SolidModels.extrude_z!, ("metal", 2μm))`, extrudes any 2D group, including one that operations form, such as the metal. It extrudes the group from the plane of each of its elements to a 3D group named after the destination, as `extrude_z!` does in `postrender_ops`.
  - A 3D group is a set of the pieces into which the model is cut, described below, so the 3D operations form no geometry: `combine_groups` takes the pieces in any of its groups, and [`SolidModels.exclude_groups`](@ref) removes the pieces of other groups, as it removes entities after the fragment pass of `render!`. So [`SolidModels.apply_precedence`](@ref) gives prerender operations too.
  - `SolidModels.get_boundary` as a prerender operation, `("bump_surface", SolidModels.get_boundary, ("bump_extrusion", 3))`, gives the boundary of a 3D group as a 2D group, as it does in `postrender_ops`: the faces and walls between the group's pieces and the other pieces or the outside of the domain, where they bound a volume. So the surface of a conductor left empty, such as a bump between the chips of a flipchip, can be a group, for a boundary condition.

The model is built from the 3D and 2D groups without 3D Booleans:

  - The domain is the union of the extrusions of the target's `bounding_layers`, or of the extrusions the emitted 3D groups are made of if there are none. It is cut into slabs at the heights of the 2D groups and wherever the domain or an extrusion that an emitted 3D group or boundary refers to starts, ends or changes cross-section, and each slab into pieces by the cross-sections of those extrusions. Each emitted 3D group is the set of pieces its operations choose.
  - In each plane between slabs, the pieces below and above and the 2D groups in that plane divide the plane into faces, which are emitted through the edge cache. Shared boundaries are noded with [`split_t_junctions!`](@ref), and self-touching contours are split with [`split_pinches`](@ref), both at the edge cache's vertex merge tolerance.
  - Each wall between two pieces of a slab is a plane, or a ruled surface over a curve, built on the curves that the faces at its bottom and top already have, so a vertex on a wall in one of those planes is added to the other too. Each piece's volume is bounded by the faces and walls it shares with its neighbors.

Which parts of the model are emitted:

  - A piece in no emitted 3D group is left empty if it lies in an extrusion that an emitted 3D group refers to, other than those of the bounding layers, such as a conductor excluded from the vacuum; the faces and walls around it bound its neighbors only, and are in a group only where a 2D group covers them or the boundary of a 3D group, such as the conductor's, includes them. Any other piece in no emitted 3D group, such as one of a vacuum that no operation forms, is an error, unless no 3D group is emitted.
  - With `bounding_layers`, the 2D groups are clipped to the domain, as `render!` restricts the model to the rendered volume, so a 2D group outside the domain is not emitted. Without them, a 2D group may extend outside the domain, as faces that bound no volume.
  - The 3D groups may overlap, and so may the 2D groups in one plane. A 2D and a 3D group may have the same name, as physical groups of different dimensions may in `render!`.
  - With `bounding_layers`, the faces on the boundary of the domain form `"exterior_boundary"` and the domain forms `"rendered_volume"` if they are emitted, as in `render!`.
  - The model is conformal as built, so `post_fragment_ops` run on it as `render!` runs them after its fragment pass. Use them to make the retained groups disjoint before meshing, with [`SolidModels.exclude_groups`](@ref) or [`SolidModels.apply_precedence`](@ref) on 2D groups, such as the surface of the bumps and the metal it touches. The 2D groups they read are emitted too. Then the groups not retained are removed, and retained groups that still share entities are reported with a warning, as in `render!`.

Mesh sizes are sampled from all the original elements, as `render!` does without `skip_unused_layers`, repeated along the extrusions of the technology and of `extrude_z!` as `render!` does, and the mesh-size callback is installed.

See the [conformal rendering API](@ref api-solidmodels) for the full set of functions and preconditions.

## Meshing

Entities can carry mesh sizing information with them when rendered to a `SolidModel`. Many
entities will default to a maximal size to reasonably resolve the geometry. This is
particularly useful together with adaptive mesh refinement to efficiently refine your mesh
to minimize estimated error with as few elements as possible. You can also style entities
with [`MeshSized`](@ref) to manually control mesh sizing, the [`SolidModels.mesh_scale`](@ref),
[`SolidModels.mesh_order`](@ref) and [`SolidModels.mesh_grading_default`](@ref) methods are used to modify the
global default parameters used in each sizing field (see [`MeshSized`](@ref)).

Size fields within a `SolidModel` are specified in terms of control points, which are
spatial locations combined with an `(h, α)` as in [`MeshSized`](@ref). When a model is
rendered, a set of control points are computed from the geometry, and these are then used to
create `KDTree` structures to allow for rapid evaluation. Additional points can be manually
inserted after `render!` is called using [`DeviceLayout.SolidModels.add_mesh_size_point`](@ref), and the global size parameters
[`SolidModels.mesh_scale`](@ref), [`SolidModels.mesh_order`](@ref) and [`SolidModels.mesh_grading_default`](@ref) modified without requiring `render!`
to be called again. This allows for iteration on the mesh for a given fixed geometry. Manual
modification of the control points is in general not necessary but can be achieved through
[`DeviceLayout.SolidModels.add_mesh_size_point`](@ref), [`DeviceLayout.SolidModels.finalize_size_fields!`](@ref),
[`DeviceLayout.SolidModels.clear_mesh_control_points!`](@ref) and
[`DeviceLayout.SolidModels.reset_mesh_control!`](@ref). Once an improved mesh has been
achieved through addition of custom size fields like this, it is generally suggested to
incorporate this information back into the `MeshSized` style used on the original entities.

!!! info
    
    If [`SolidModels.mesh_control_points`](@ref) is modified, then it is important to call
    [`SolidModels.finalize_size_fields!`](@ref) in order to ensure that the `KDTree` are rebuilt.
    Additionally, to generate a new mesh `SolidModels.gmsh.model.mesh.clear()` must be called
    otherwise `gmsh` will return only any previously generated mesh.

### Mesh control points

**Default mesh sizing is subject to change within major versions.**

Currently, control points are generated for the following:

  - `MeshSized` entities: control points are placed at intervals along each boundary.
  - Path segments with CPW and trace styles: control points placed along trace and gap boundaries with `h = 2*min(trace, gap)` (or just `h = 2*trace` for trace styles). For variable-trace/gap styles, the minimum along the segment is used for `trace` and `gap`.
  - Circular arcs, including on curved paths and in rounded polygons: a control point is generated at the circle's center with `h` equal to the radius. This can be disabled with the `curvature_sizing=false` keyword in `render!`.
  - Extruded entities: any of the above control points are copied along the `z` axis in `extrude_z!` postrender operations. New control points are generated on the far extruded face, with intermediate control points spaced in `z` by at most `h`.

## Example

Below, we create a 3D model of a meandered CPW on a chip, restricting the model to a small
volume (for example, for the purposes of simulation).

```julia
using DeviceLayout
using FileIO

cs = CoordinateSystem("test", nm)

# Create a CPW meander
pa = Path(-0.5mm, 0nm)
straight!(pa, 900μm, Paths.SimpleCPW(10μm, 6μm))
turn!(pa, 180°, 50μm)
straight!(pa, 900μm)
turn!(pa, -180°, 50μm)
straight!(pa, 900μm)
turn!(pa, 180°, 50μm)
straight!(pa, 900μm)
terminate!(pa)
render!(cs, pa, SemanticMeta(:base_negative))

render!(cs, centered(Rectangle(10mm, 10mm)), SemanticMeta(:chip_area))
render!(cs, centered(Rectangle(9mm, 9mm)), SemanticMeta(:writeable_area))
render!(cs, centered(Rectangle(2mm, 2mm)), SemanticMeta(:simulated_area))

# Define z heights and thickness (where nonzero)
layer_z = Dict(:chip_area => -525μm, :simulated_area => -1mm)
layer_thickness = Dict(:chip_area => 525μm, :simulated_area => 2mm)

# Define postrendering operations:
# Extrusions, geometric Boolean operations, and other transformations
postrender_ops = vcat(
    [   # Extrude layers with nonzero thickness
        (string(layer) * "_extrusion", SolidModels.extrude_z!, (layer, thickness)) for
        (layer, thickness) in pairs(layer_thickness)
    ],
    [   # sm["chip_sim"] = intersect_geom!(sm, "simulated_area_extrusion", ...)
        (   # Intersect chip volume with simulation volume
            "chip_sim", # New physical group name
            SolidModels.intersect_geom!, # Operation
            # Arguments: Object, tool, object dimension, tool dimension
            ("simulated_area_extrusion", "chip_area_extrusion", 3, 3), # Vol ∩ Vol
            # Keyword arguments
            :remove_tool => true # Remove the "chip_area_extrusion" group
        ),
        (   # Intersect writeable area with simulation volume
            "writeable_sim",
            SolidModels.intersect_geom!,
            ("simulated_area_extrusion", "writeable_area", 3, 2), # Volume ∩ Area
            :remove_tool => true # Remove "writeable_area" group
        ),
        (   # Create group for non-chip volumes (vacuum)
            "vac_sim",
            SolidModels.difference_geom!, # Subtract "tool" from "object"
            ("simulated_area_extrusion", "chip_sim", 3, 3),
            :remove_object => true # Remove "simulated_area_extrusion" group
        ),
        (   # Subtract negative from writeable area to get metal area
            "base_metal",
            SolidModels.difference_geom!,
            ("writeable_sim", "base_negative"), # Uses default dimension 2
            :remove_object => true # Remove "writeable_sim" group
        )
    ]
)

sm = SolidModel("model"; overwrite=true)
SolidModels.render!(
    sm,
    cs,
    zmap=(m) -> get(layer_z, layer(m), 0μm),
    postrender_ops=postrender_ops
)
SolidModels.gmsh.model.mesh.generate() # Generate default mesh (low quality)
save("model.msh2", sm) # Use older MSH v2 format (Gmsh format compatible with Palace)
# save("model.stp", sm) # Use standard STEP format
SolidModels.gmsh.finalize() # Finalize the Gmsh API when done using Gmsh
```

## Integration with Palace

Physical groups are the interface between DeviceLayout.jl and electromagnetic solvers. In a Palace simulation workflow:

1. Physical group **names** identify material regions, boundary surfaces, and excitation ports.
2. Physical group **integer tags** become the "attribute" numbers referenced in Palace's JSON configuration file.
3. The [`attributes`](@ref SolidModels.attributes) function builds the name-to-tag mapping needed for configuration generation.

For a complete worked example, see the [Single Transmon tutorial](@ref single-transmon-example).

To optimize a design's parameters against simulated targets, [design velocities](@ref concept-design-velocities) give the derivative of the rendered geometry with respect to each parameter, and mesh morphing moves an existing mesh to a new design without re-meshing.

## See also

- [Concepts: Geometry](@ref geometry-concepts) and [Concepts: rendering](@ref concept-rendering), which focus on 2D geometry but have content relevant to 3D
- [Solid Models API reference](@ref api-solidmodels)