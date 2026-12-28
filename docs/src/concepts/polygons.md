## Polygons

Polygons in DeviceLayout.jl are subtypes of [`DeviceLayout.AbstractPolygon`](@ref), regardless of their representation in memory. Usually, when we write "polygon" in unformatted text, we mean `AbstractPolygon`. (In this documentation, we try to follow this pattern for common words and corresponding abstract types. For example, we'll use "coordinate system" to mean any `AbstractCoordinateSystem` including `Cell`, not necessarily just `CoordinateSystem`.)

The most important polygon subtype is [`Polygon`](@ref), which is defined by a vector of points, where the last point is not repeated. `Polygon` is the primitive entity type for `Cell`—any shape being rendered to a `Cell` must end up represented as one or more `Polygon`s. The `GeometryEntity` interface provides a `to_polygons` function that produces that representation.

Other `AbstractPolygon`s include [`Rectangle`](@ref) and [`ClippedPolygon`](@ref).

Most functions in the geometry interface (besides transformation, which must be implemented by subtypes) will fall back to calling `to_polygons` on entities first if there is no specialized method.
For example, if you ask for the bounding box of a path node (which could define a shape like multiple parallel brushstrokes) `bounds(node)` will simply find the bounding box of the polygon(s) from `to_polygons(node)`, using the default tolerance for discretization of curves.

See [API Reference: Polygons](@ref api-polygons).

## Clipping

Geometric Boolean operations on polygons are called "clipping" operations. For 2D geometry, these—`union2d`, `difference2d`, `intersection2d`, and `xor2d`—are the only geometric Booleans available. Other geometry types are first converted to polygons using `to_polygons` to perform clipping.

!!! warning

    Because clipping converts entities into polygons, rounding should be performed *after* clipping, not before. Otherwise, rounded corners are discretized into many points in the clipping operation, which can make geometry operations expensive and lead to poor 3D meshes.

!!! info

    Boolean operations in 3D with `SolidModel` are handled by the Open CASCADE Technology kernel, which works directly with rich geometry types rendered from our native `CoordinateSystem`. If you need boolean operations involving curved geometry whose results can't be achieved by clipping-then-rounding, you have two options: keep curves in 2D using the curve-preserving Boolean variants (see [Recovering curves through clipping](@ref) below), or defer the boolean operation until `SolidModel` postrendering so that the result will still be represented with curves.

For many use cases, `union2d`, `difference2d`, `intersect2d`, and `xor2d` behave as expected and are easiest to use.
More general operations may be accomplished using the `clip` function.

The results of clipping are represented using the `ClippedPolygon <: AbstractPolygon` type, which stores a tree of positive and negative contours. These mainly exist to represent polygons with holes without having to generate "keyhole" polygons as required by the GDSII format. This ends up being convenient for other backends that don't want keyhole polygons as well as for applying different styles to different boundary or hole contours.

A related operation is [`offset`](@ref), which grows or shrinks the polygon by offsetting its edges a given distance.

### Self-intersecting polygons

A polygon whose boundary crosses itself, like a bowtie, doesn't say what region it covers
until a fill rule does. Clipping takes a fill rule. `union2d` and the other Boolean
functions use `Clipper.PolyFillTypePositive`: a point is covered where the boundary winds
around it counterclockwise more often than clockwise, so a bowtie's clockwise lobe is not
covered. `clip` takes other rules as well. The results of other operations on
self-intersecting polygons, such as `offset`, `halo`, and `Rounded`, are unspecified: they
can include slivers or lose lobes, and they may change in any release (see
[What counts as breaking?](@ref dev-breaking)). Rendering backends and GDS viewers may also
disagree about what such a polygon covers. To get a polygon that doesn't cross itself, clip
it first, for example with `union2d(p)`.

## Curvilinear polygons

A [`CurvilinearPolygon`](@ref) is a polygon where some edges are replaced by circular arcs
(stored as [`Paths.Turn`](@ref) segments). This preserves exact arc geometry for the
`SolidModel` rendering path while still supporting discretization to a plain `Polygon` for
`Cell` / GDS output.

`CurvilinearPolygon`s arise naturally when rendering [`Path`](@ref) segments (e.g.,
`SimpleTrace`, `CPW`) and can also be constructed directly.

A [`CurvilinearRegion`](@ref) pairs a `CurvilinearPolygon` exterior with zero or more
`CurvilinearPolygon` holes. Holes are normalized to clockwise winding on construction,
matching the convention `ClippedPolygon` uses for hole contours.

See [API Reference: Curvilinear geometry](@ref api-curvilinear).

### Recovering curves through clipping

Boolean operations (`union2d`, `difference2d`, etc.) discretize curved geometry to polygons
before passing them to the Clipper library. Normally, the original curves (arcs, splines)
are lost in this process. The [`recover_curves`](@ref) function and its convenience
wrappers (`difference2d_curved`, `union2d_curved`, `intersect2d_curved`, `xor2d_curved`)
track each input curve's discretized integer-grid footprint and substitute the original
curve back into the result wherever that footprint survived the boolean operation intact.

The curve-preserving variants return a `Vector{CurvilinearRegion}` rather than a single
`ClippedPolygon`. Each region in the vector corresponds to one outer contour in the clipped
result (the disjoint pieces each become a separate region). For example:

```julia
# Standard clipping discretizes curves to polygons:
result = difference2d(a, b)  # ClippedPolygon

# Curve-preserving variant recovers arcs where possible:
regions = difference2d_curved(a, b)  # Vector{CurvilinearRegion}, arcs preserved

# Single-argument self-union merges overlapping curved entities (for example the
# nodes of a `Path`) into one region per disjoint piece:
merged = union2d_curved(path)
```

Curve-bearing inputs are expanded to their exact arc geometry before clipping via the same
converter the `SolidModel` render path uses, so `Rounded` applied to `Polygon`, `Rectangle`,
`ClippedPolygon`, `CurvilinearRegion`, and `CurvilinearPolygon`, as well as nestings with
no-op styles (`MeshSized`, `WithDirection`) and per-contour `StyleDict`s — including on
`Path` nodes — all recover their arcs where the footprint survives. A circle (an `Ellipse`
with exactly equal radii, e.g. from `Circle`) is represented exactly as
four 90° arcs, so circles participate in curve recovery too (an ellipse with unequal radii
is not representable as arcs and still discretizes).

**Partial recovery:** If the operation cuts through a curve (e.g., a straight edge crossing
an arc's interior), the pieces of the cut curve are recovered as trimmed curves that end
where the operation cut them:

```julia
# The arcs cut by `b` are recovered as shorter arcs ending on `b`'s edges:
regions = difference2d_curved(a, b)

# Overlapping circles: the pieces of neighboring circles meet exactly at their crossings,
# so the cusps there are arc-arc corners that `Rounded` can fillet.
merged = union2d_curved(circles)
```

A piece with fewer than two surviving discretization points stays polyline. With
`partial=false`, a curve is recovered only if its entire discretized run survives the
operation with exact integer equality, and a cut curve falls back to a polyline. See
[`recover_curves`](@ref) for the details.

An input entity with no curve-recovery method (for example an `Ellipse` with unequal
radii, or a style combination not listed above) is discretized via `to_polygons` with no
provenance, so any curves it carries cannot be recovered; a warning is logged once per
entity type when this happens.

## Styles

In addition to other generic [entity styles](./geometry.md#Entity-Styles) like `NoRender`, `AbstractPolygon`s can be paired with the `Rounded` style. `ClippedPolygon`s support `StyleDict`, which allows for different styles to be applied to different contours in its tree.

### Rounding

The [`Rounded`](@ref Polygons.Rounded) style applies fillet arcs to selected corners of a
polygon. It handles three kinds of corners:

  - **Straight-straight corners** (two straight edges meeting at a vertex) — available for
    both `Polygon` and `CurvilinearPolygon`.
  - **Line-arc corners** (a straight edge meeting a circular arc) — for
    `CurvilinearPolygon` only.
  - **Arc-arc corners** (two circular arcs meeting at a vertex) — for `CurvilinearPolygon`
    only. The fillet is the arc of radius `r` tangent to both adjacent arcs.

Arc-arc corners arise, for example, where the recovered arcs of two curved features meet, or
in curve-bearing shapes built directly from arcs. Where two curved boundaries cross, a
curve-preserving Boolean recovers the pieces of the two arcs, which meet at the crossing
(see [Recovering curves through clipping](@ref)). With `partial=false`, the cut arcs are
clipped to polylines and the corner becomes line-arc or polygonal.

Corner selection uses the `p0` keyword to target specific vertices by their coordinates.
A vertex is selected only if it lies within `selection_tolerance` (default 1nm) of a point in
`p0`. When `p0` is empty (the default), all eligible corners are rounded. The
`inverse_selection` flag inverts the selection.

#### Per-corner fillet radii (nested rounding)

Different corners can be rounded with different radii by stacking `Rounded` styles:

```julia
poly = Rectangle(10mm, 6mm)
r1_pts = [Point(0, 0)mm, Point(10, 6)mm]
r2_pts = [Point(10, 0)mm, Point(0, 6)mm]

inner  = Rounded(1mm; p0=r1_pts)(poly)
result = Rounded(0.3mm; p0=r2_pts)(inner)
to_polygons(result)  # all four corners rounded with two different radii
```

This works for both the Cell and SolidModel rendering paths. The inner `Rounded` produces
a `CurvilinearPolygon` with exact fillet arcs, and the outer `Rounded` applies line-arc
rounding at the transitions.

#### Circles and rings

`RelativeRounded(0.5)` on a square places all four fillet arc centers at the square's
center, so the result is an exact circle built from four 90° arcs:

```julia
mycircle(r) = RelativeRounded(0.5)(centered(Rectangle(2r, 2r)))
```

An idiomatic ring (annulus) is then the same rounding applied to the difference of
two such squares, which is exact for both the Cell and SolidModel rendering paths:

```julia
myring(r_outer, r_inner) = RelativeRounded(0.5)(
    difference2d(
        centered(Rectangle(2r_outer, 2r_outer)),
        centered(Rectangle(2r_inner, 2r_inner))
    )
)
```

(A ring can also be drawn as a `Path` with a full 360° turn, which renders as one
ring with a hole: a keyhole polygon in a `Cell`, an annulus surface in a `SolidModel`.)

#### Selecting line-arc corners

[`Curvilinear.line_arc_cornerindices`](@ref) identifies vertices where a straight edge meets a circular arc.
This is useful for components that need to round only arc-to-straight transitions while leaving other corners sharp:

```julia
cp = some_curvilinear_polygon()
la_pts = cp.p[line_arc_cornerindices(cp)]
rounded = Rounded(r; p0=la_pts)(cp)  # only line-arc corners get filleted
```
