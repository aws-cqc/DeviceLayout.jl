# [API Reference](@id reference-index)

This section provides complete API documentation for DeviceLayout.jl.

## Module Overview

```
DeviceLayout                          # Core abstractions
├── Points, Polygons, Rectangles      # Basic geometry
├── CoordinateSystems                 # Native hierarchical geometry representation
├── Cells                             # Hierarchical geometry for GDSII
├── Paths                             # Path-based geometry
├── Intersect                         # Path intersections
├── Transformations                   # Coordinate transforms
├── Align                             # Bounding-box alignment transforms
├── GDS, DXF, Graphics                # File import/export backends
├── Texts, PolyText                   # Text elements
├── Autofill                          # Dummy fill for empty space
├── SimpleShapes                      # Simple geometry library
├── SolidModels                       # 3D geometry
└── SchematicDrivenLayout             # High-level design
```

## Reference Pages

Docstrings are split up over a few pages:

- [Geometry-Level Layout API](api.md)
- [Path API](path_api.md)
- [Schematic-Driven Design API](schematic_api.md)
- [Experimental Solid Model API](solidmodels_experimental_api.md)
- [Design Velocity API](design_velocities_api.md)
- [Experimental Substructuring API](substructuring_api.md)
- [ParameterSet API Reference](parameter_set_api.md)
- [Shape Library](shapes.md)

Or jump straight to a particular topic:

### Core Geometry

- [Units](@ref api-units) — unit preferences and coordinate types
- [Points](@ref api-points) — `Point` type and coordinate access
- [AbstractGeometry](@ref api-abstractgeometry) — base geometry interface
- [GeometryEntity](@ref api-geometryentity) — basic entities and rendering styles
- [GeometryStructure](@ref api-geometrystructure) — hierarchical structures and references
- [GeometryReference](@ref api-geometryreference) — structure and array references
- [Transformations](@ref api-transformations) — rotations, reflections, translations, alignment
- [Polygons](@ref api-polygons) — polygon types, rounding, and boolean clipping
- [Shapes](@ref api-shapes) — circles, ellipses, and simple shapes (with graphical demonstrations [here](./shapes.md))
- [Coordinate Systems](@ref api-coordinate-systems) — semantic metadata layers, `place!`, cells, and GDS I/O
- [Texts](@ref api-texts) — text annotations and polytext rendering
- [Rendering](@ref api-rendering) — `render!` and curve discretization

### Paths and routes

- [Paths](@ref api-paths) — path construction, endpoints, directions
- [Path Manipulation](@ref api-path-manipulation) — `straight!`, `turn!`, `meander!`, `bspline!`, `attach!`
- [Path Styles](@ref api-path-styles) — `Trace`, `CPW`, `Taper`, `Strands`, `CompoundStyle`, `DecoratedStyle`
- [Routes](@ref api-routes) — automated path construction

### Schematic-Driven Layout

- [Components](@ref api-components) — `@compdef`, `@variant`, built-in and composite components
- [Hooks](@ref api-hooks) — `PointHook`, `HandedPointHook`, compass directions
- [Autofill](@ref api-autofill) — automatic pattern fill ("dummy fill")
- [Schematics](@ref api-schematics) — `SchematicGraph`, routing, `plan`, `check!`, `build!`
- [Technologies](@ref api-technologies) — `ProcessTechnology` and layer configuration
- [Targets](@ref api-targets) — `ArtworkTarget`, `SimulationTarget`, `SolidModelTarget`
- [PDKs](@ref api-pdks) — PDK generation utilities

### Solid Models

- [SolidModels](@ref api-solidmodels) — 3D geometry, physical groups, postrendering, and meshing
- [Substructuring](@ref substructuring-api) — a region split off a model, design records, and
  redesigns meshed against the interface (experimental)
