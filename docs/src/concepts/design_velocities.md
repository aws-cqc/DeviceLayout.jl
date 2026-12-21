# [Design Velocities and Mesh Morphing](@id concept-design-velocities)

!!! warning "Experimental API"
    
    This API may change in minor versions. Palace's support for it, the velocity tables it
    reads and the gradients it writes, is in
    [awslabs/palace#1127](https://github.com/awslabs/palace/pull/1127), under review.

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

A [`SolidModelsExperimental.SolidModelTarget`](@ref DeviceLayout.SolidModelsExperimental.SolidModelTarget)
works the same way: its stack supplies the z positions and extrusions of the source layers,
and its operations the heights to which they raise geometry.

For a plain coordinate system, pass `map_meta`, `zmap` and `thickness` instead of a target,
as for [`render!(::SolidModel, ::CoordinateSystem)`](@ref).

The construction has three steps:

 1. **Boundary velocities.** The layout is built at `p0` and at `p0 ± h` for each
    parameter, and the boundary's velocity is the central difference of its data.
      + DeviceLayout's curvilinear entities, as the solid model renders them, are
        differenced at the data of their curves: `CurvilinearPolygon`s and
        `CurvilinearRegion`s, rounded polygons, path nodes with curves, and ellipses. The
        data are the control points of lines and B-splines, the centers, radii and angles of
        arcs and ellipses, and, for curves that the solid model approximates, such as the
        offsets of B-splines and tapers, their points at equal fractions of their lengths,
        as many as keep their chords within 1 nm of them. The differences are exact for
        data affine in the parameters, and second order in `h` otherwise, whatever the shape
        of the curves, which a parameter may change. The curves are then sampled at fixed
        parameters, finely enough for their positions (1 nm) and their velocities (10⁻³ of
        each parameter's largest).
      + Other entities, such as polygons and entity types from other packages, are
        differenced at the vertices of `to_polygons`, which must be the same points of the
        geometry at `p0 ± h`. [`SolidModels.has_adaptive_curves`](@ref) says which entities
        sample their curves by shape, which may then only move rigidly. Since a sampling
        hides changes of shape below its tolerance, the motion is also checked on a sampling
        a thousand times finer than the step's displacement, which resolves bends of more
        than 10⁻³ of the parameter's change. Entity types it does
        not know, such as those of other packages, are taken to, unless they declare a
        sampling that does not depend on the design, such as a fixed number of steps per
        segment. Between vertices the field is linear, so a curve that a parameter bends may
        need more vertices than its shape: a straight part is one edge, whose velocity is
        linear even where the curve's is not. With a fixed number of steps, that error falls
        as the square of their number.
      + Parameters whose velocities an entity declares are not differenced (see
        [Declared velocities](#Declared-velocities)).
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

The result is continuous, moves every rendered edge with its velocity, and keeps planar
interfaces planar. It is zero wherever the geometry is fixed: on fixed edges, outside the
window, and beyond the profile. At points of the exact curves of curvilinear entities
(lines, B-splines, arcs and ellipses), such as the nodes of a mesh of the solid model, it
is the curves' own velocity, so that the mesh's boundary moves with the curves exactly;
where entities touch or cross, the interpolation gives the velocity.

## Declared velocities

With many parameters, such as the control points of curves, the `2P + 1` layouts of the
differences dominate the cost. An entity that knows how its edges move declares it with
[`SolidModels.WithVelocities`](@ref), a style that leaves its rendering unchanged: the
velocities of its edges' control points for each parameter. Those parameters then need no
layouts. A quadratic B-spline, for example, is drawn exactly as a `CurvilinearPolygon` with
a 2-point `Paths.BSpline` for each part, and a parameter that moves its middle control
point moves the control points of three parts:

```julia
# Part i of the spline of control points c: from (c[i] + c[i+1]) / 2 to (c[i+1] + c[i+2]) / 2.
parts = [((c[i] + c[i + 1]) / 2, c[i + 1], (c[i + 1] + c[i + 2]) / 2) for i = 1:3]
curves = [Paths.BSpline([b0, b2], 2 * (b1 - b0), 2 * (b2 - b1)) for (b0, b1, b2) in parts]
side = CurvilinearPolygon([first.(parts); [parts[end][3]]; top], curves, [1, 2, 3])
# h raises c[3]: the last control point of part 1, all of part 2, the first of part 3.
O, U = Point(0, 0), Point(0, 1)
velocities = :h => [1 => [O, O, U / 2], 2 => [U / 2, U, U / 2], 3 => [U / 2, O, O]]
place!(cs, SolidModels.WithVelocities(side, velocities), SemanticMeta(:metal))
```

`design_velocities` checks the declarations with two layouts in a random combination of the
declared parameters: they must change the control points as declared, and move no entity
that declares nothing. With the gradient path, `design_gradient`, a design of hundreds of
control points then takes three layouts and two solves for each plane and quantity.

## Parameters that move planes

`zmap` and `thickness` may take the parameters, `zmap(m, p)` and `thickness(m, p)`, and the
method that takes a target accepts a function `target(p)`, for parameters of the technology
such as a layer's height, a metal's thickness, or a substrate's depth. All the geometry on a
plane must then move with it in z. The velocity's z component is each moving plane's
velocity, interpolated linearly in z to the planes below and above it, everywhere in x and
y: planes stay planar, and the domain's side walls move along themselves.

## Air bridges

Postrendering operations can raise geometry above its plane, such as the platforms and legs
of `staple_bridge_postrendering`, which a linear profile would move less than their feet.
`raised(m)` gives the height to which geometry made from entities with metadata `m` is
raised; the field of their plane is then constant up to that height, so that bridges move
with the edges below them. A target supplies the heights from its postrendering
operations.

## When construction fails

Rather than return a field that is not the derivative of the rendered geometry,
`design_velocities` throws an error when:

  - a step changes the layout's topology: the number of entities, boundary loops, vertices
    or curves, or whether features touch;
  - a parameter changes the shape of curves differenced at their vertices that
    [`SolidModels.has_adaptive_curves`](@ref) says are sampled by their shape, such as
    those of an entity type from another package;
  - declared velocities disagree with the layout, or an entity moves with declared
    parameters without declaring them;
  - a moving edge crosses the window boundary;
  - a parameter moves some of the geometry on a plane in z but not the rest, or geometry
    lies within the heights to which postrendering raises geometry from a plane;
  - nothing bounds the profile in z, in which case `zlimits` must be given.

A parameter that moves nothing gives a warning and a zero velocity. A simulation area
centered on the layout's bounding box moves with its extent: center it on a fixed point to
keep the domain fixed.

Other geometry created by postrendering operations, such as imported parts, is not part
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

In an optimization, a driver morphs the mesh from step to step, and re-meshes when
[`SolidModels.needs_remesh`](@ref) says that the morphs since the last mesh have degraded it:

```julia
q = SolidModels.morph_mesh(mesh, next, dv, δp)
if SolidModels.needs_remesh(SolidModels.morph_quality(reference, next))
    # Render and mesh at the new design; it is the reference for the next morphs.
end
dv = SolidModels.design_velocities(f, p) # at the new design
```

Expect the simulated quantities to jump by the discretization error between two meshes,
and restart the step control there. With `SolidModels.mesh_order(2)` or higher,
[`SolidModels.parametric_edge_nodes!`](@ref) puts the inner nodes of mesh edges on
B-splines at evenly spaced parameters, so that the edges, and the nodes that a solver adds
when it refines the mesh, lie on curves of low degree, such as quadratic parts, exactly.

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
