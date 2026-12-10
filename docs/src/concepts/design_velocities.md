# [Design Velocities and Mesh Morphing](@id concept-design-velocities)

!!! warning "Experimental API"
    
    This API may change in minor versions. Palace's support for it, the velocity tables it
    reads and the gradients it writes, is in
    [awslabs/palace#1127](https://github.com/awslabs/palace/pull/1127), not yet merged.

Simulation-driven design adjusts a component's parameters until the simulated device meets
its targets, for example a qubit's frequency or a coupler's capacitance. Each change to the
parameters normally means rendering, meshing and simulating again. Two tools in
[`SolidModels`](@ref api-solidmodels) make that loop cheaper and its derivatives reliable:

  - A **design velocity** is the derivative of the rendered geometry with respect to one
    layout parameter: a field ``V(x, y, z) = ∂X/∂p`` giving the rate at which each point
    ``X`` of the solid model moves as the parameter ``p`` changes. It is built from the 2D
    layout before any meshing, so it can be evaluated at the nodes of any mesh of the model,
    including meshes that a solver has refined or partitioned.
  - A **mesh morph** moves the nodes of an existing mesh file by a displacement
    ``Σᵢ δpᵢ Vᵢ``, without re-meshing. The mesh's topology, and with it the solver's
    discretization, stays the same between designs.

Together they give smooth, accurate finite differences of simulated quantities with respect
to layout parameters, with no noise from re-meshing. They also give derivatives from a
single simulation with solvers that compute shape sensitivities, such as Palace: given the
velocities at the nodes of its mesh, such a solver returns ``dJ/dp = Σₖ gₖ ⋅ V(xₖ)``,
where ``gₖ`` is the gradient of a quantity ``J`` with respect to the position ``xₖ`` of
node ``k``. The design velocity carries the layout's design intent to the solver's mesh, and
the solver needs no knowledge of the layout.

Design velocities are geometry: they know nothing about the physics of the simulation. A
parameter is a geometry control knob, as everywhere in DeviceLayout.jl.

## Building design velocities

[`SolidModels.design_velocities`](@ref) takes a function that builds the layout from a
`NamedTuple` of parameters, and the parameters at which to differentiate. With a
[`SchematicDrivenLayout.SolidModelTarget`](@ref), the function returns a planned and checked
`Schematic`, and the target supplies the layer mapping, z positions and extrusions, exactly
as for `render!(sm, sch, target)`:

```julia
using DeviceLayout, DeviceLayout.SchematicDrivenLayout, DeviceLayout.PreferredUnits
import .SchematicDrivenLayout.ExamplePDK: LayerVocabulary, singlechip_solidmodel_target

# A pair of pads in a ground-plane cutout, with the pads' gap and width as parameters.
function qubit(p)
    g = SchematicGraph("qubit")
    floorplan = plan(g)
    cs = floorplan.coordinate_system
    render!(cs, centered(Rectangle(600μm, 400μm)), LayerVocabulary.METAL_NEGATIVE)
    for s in (-1, 1)
        center = Point(s * (p.gap + p.width) / 2, 0μm)
        pad = centered(Rectangle(p.width, 150μm); on_pt=center)
        render!(cs, pad, LayerVocabulary.METAL_POSITIVE)
    end
    area = centered(Rectangle(2mm, 2mm))
    render!(cs, area, LayerVocabulary.SIMULATED_AREA)
    render!(cs, area, LayerVocabulary.WRITEABLE_AREA)
    render!(cs, area, LayerVocabulary.CHIP_AREA)
    check!(floorplan)
    return floorplan
end

target = singlechip_solidmodel_target()
dv = SolidModels.design_velocities(qubit, (gap=40μm, width=240μm), target)
dv.gap(140, 0, 0) # ≈ [0.5, 0, 0]: the right pad moves by half the change in the gap
```

For a plain coordinate system, pass `map_meta`, `zmap` and `thickness` instead of a target,
as for [`render!(::SolidModel, ::CoordinateSystem)`](@ref).

The construction has three steps:

 1. **Vertex velocities.** The layout is built at `p0` and at `p0 ± h` for each parameter,
    and the velocity of every vertex of the rendered geometry is the central difference of
    its position. The differences are exact for vertices that are affine in the
    parameters, and second order in `h` otherwise, as long as each vertex is the same point
    of the geometry at `p0 ± h`. Curves are discretized as by `to_polygons`: arcs uniformly
    in angle, so their vertices are the same points while their number is unchanged, and
    other curves, such as B-splines, adaptively, so they may only move rigidly.
    [`SolidModels.has_adaptive_curves`](@ref) says which entities sample their curves by
    shape. Entity types it does not know, such as those of other packages, are taken to,
    unless they declare a sampling that does not depend on the design, such as a fixed
    number of steps per segment. Between vertices the field is linear. The velocity of an
    arc's discretization differs from that of the exact arc, which OpenCASCADE renders, by
    a fraction of about `atol / r`: the discretization tolerance (1 nm by default) over the
    radius. A curve that a parameter bends may need more vertices than its shape: a straight
    part is one edge, whose velocity is linear even where the curve's is not. With a fixed
    number of steps, that error falls as the square of their number.
 2. **In-plane fields.** The rendered geometry lies on planes: those of its sheets and of
    both ends of its extrusions. On each plane where geometry moves, the edges present on
    the plane in a rectangular window around the moving geometry, those of its sheets and
    of the extrusions that start, end or pass through it, form a planar arrangement, like
    the fragmentation of the solid model: edges are split where they cross or touch, and
    each crossing moves with the derivative of the crossing point. A constrained
    triangulation of the window interpolates the edge velocities harmonically. The field
    is zero on fixed edges and on the window boundary. A field is solved for when it is
    first evaluated.
 3. **Profile in z.** The fields of the planes are interpolated linearly in z between them:
    each decreases linearly to 0 at the planes above and below it, for example the top of
    the other chip, the bottom of the substrate or the top of the simulation box, and
    `zlimits` bounds it further. An extrusion moves with its vertices on every plane it
    meets, so that it moves rigidly, as a flip-chip bump between moving and fixed pads.

The result is continuous, moves every rendered edge with the velocities of its vertices,
and keeps planar interfaces planar. It is zero wherever the geometry is fixed: on fixed edges,
outside the window, and beyond the profile.

## When construction fails

Rather than return a field that is not the derivative of the rendered geometry,
`design_velocities` throws an error when:

  - a step changes the layout's topology: the number of entities, boundary loops or
    vertices, or whether features touch;
  - a parameter changes the shape of a curve other than a line or an arc, such as a
    B-spline, or of an entity type from another package that does not declare a sampling of
    its curves that does not depend on the design;
  - a moving edge crosses the window boundary;
  - a parameter changes the z or thickness of an entity (only in-plane velocities are
    supported);
  - nothing bounds the profile in z, in which case `zlimits` must be given.

A parameter that moves nothing gives a warning and a zero velocity. A simulation area
centered on the layout's bounding box moves with its extent: center it on a fixed point to
keep the domain fixed.

Geometry created by postrendering operations, such as the decks of air bridges, is not part
of the 2D layout, so design velocities do not account for it. Keep such geometry away from
moving edges, or bound the profile below it with `zlimits`.

## Morphing a mesh

[`SolidModels.morph_mesh`](@ref) writes a copy of a mesh file with its nodes moved:

```julia
quality = SolidModels.morph_mesh("design.msh2", "design_morphed.msh2", dv, (gap=1μm,))
```

Gmsh reads the mesh, an MSH 2.2 or 4.1 file of any order, and writes it back in the same
format with only the nodes moved; MSH 2.2 files have their nodes and elements renumbered. The returned
[`SolidModels.MorphQuality`](@ref) reports the change in element quality at the corners of
every element. An inverted element is an error. A small minimum Jacobian ratio (below about
0.3) or a large strain (above about 0.3) means the morph has degraded the mesh, and the
design should be re-meshed.

Morphing keeps the mesh's topology, so the boundary of a mesh region stays where it is if
the design velocity vanishes there. This allows, for example, a region of a substructured
model to be redesigned without recomputing the rest. Use a `window` and `zlimits` that keep
the velocity zero on the region's boundary.

## Velocities for a solver

[`SolidModels.write_velocities`](@ref) writes the velocities at the nodes of a mesh file,
for a solver that computes shape sensitivities:

```julia
SolidModels.write_velocities("velocities.csv", "design.msh2", dv)
```

The table lists the coordinates of the nodes at which some velocity is nonzero, as in the
file, and the velocities in the file's length unit per
[`SolidModels.parameter_unit`](@ref). It is the input of the `"Velocities"` of Palace's
`"Sensitivity"` configuration, which writes the derivatives of the simulated quantities
with respect to each parameter. Palace evaluates the interpolant of the table at the nodes
of the mesh it solves on, which move with it when the mesh file is morphed, so the
derivatives are those of simulations on morphed meshes.

## Gradients from a solver

With many parameters, such as the control points of curves, a table holds three values per
node for each parameter. A solver may instead return the gradient of each quantity at the
nodes of its mesh, and [`SolidModels.design_gradient`](@ref) gives the derivatives from it,
as the transpose of evaluating the velocities at the nodes:

```julia
# X: the 3 × N positions of the nodes, and G: the 3 × N gradient of a quantity there (or
# 3 × N × K for K quantities), in the mesh's length unit, as the solver writes them
dJ = SolidModels.design_gradient(dv, X, G; unit=μm) # (gap = ..., width = ...)
```

Each node is located once on the triangulation of each plane, and the adjoint of the
harmonic interpolation carries the gradient to the vertices where the fields are given: one
solve for each quantity and component on each plane. The fields of the parameters are not
solved for. A displacement, as `morph_mesh` takes, is one solve too, so a driver that only
takes gradients and displacements never pays for a field per parameter. Palace writes
such gradients with `"Gradient"` in its `"Sensitivity"` configuration. Its documentation
gives the terms that the gradients leave out, from the geometry of its lumped ports and
current sources.

## See also

  - [Solid Models](@ref concept-solidmodels) for the 2D-to-3D pipeline
  - [API Reference: Design velocities and meshes](@ref api-design-velocities)
