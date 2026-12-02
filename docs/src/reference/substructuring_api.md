# [Experimental Substructuring API Reference](@id substructuring-api)

Substructuring splits a region off a solid model, so that a solver such as Palace condenses the
rest of the model, the environment, onto the interface Γ between them once, and then solves
redesigns of the region alone. The steps go in the designer's script: offline, the region split
off by the target (`with_region(target, region)`), the cost of the condensed model, and the
design record; per redesign, the check against the record (`check_design!`), the render of the region's
neighborhood (`with_region(target, record)`, with `neighborhood=true`), and the meshing
against Γ as the solver discretized it (`mesh_against_interface!(sm, record, path)`), after
which the script writes the solver's configuration. None of these names is exported.

## Regions

```@docs
    SolidModels.SubstructuringRegion
    SolidModels.region_group
    SolidModels.substructuring_ops
    SolidModels.interface_faces
    SolidModels.substructuring_cost
```

## Design records and redesigns

```@docs
    SchematicDrivenLayout.with_region
    SchematicDrivenLayout.DesignRecord
    SchematicDrivenLayout.write_design_record
    SchematicDrivenLayout.check_design!
    SolidModels.interface_group
    SolidModels.mesh_against_interface!
```
