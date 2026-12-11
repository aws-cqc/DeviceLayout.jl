# [Experimental Substructuring API Reference](@id substructuring-api)

Substructuring splits a region off a solid model, so that a solver such as Palace condenses the
rest of the model, the environment, onto the interface Γ between them once, and then solves
redesigns of the region alone. The steps go in the designer's script:

  - Offline, once: the region split off by the target (`with_region(target, region)`), the
    cost of the condensed model (`substructuring_cost`), and the design record
    (`write_design_record`), one file that a redesign needs with the solver's interface file.
  - Per redesign: the render of the region's neighborhood (`with_region(target, record)`, with
    `neighborhood=true`), which first checks the layout outside the region against the record
    (`check_design!`), and the meshing against Γ as the solver discretized it
    (`mesh_against_interface!(sm, record, path)`).
  - In both: the solver's configuration, which the script writes with the tags of each group on
    both sides of Γ (`substructuring_attributes`), so that one function writes it for the
    offline model and for its redesigns.

None of these names is exported.

## A script for the offline model and its redesigns

The same script renders the offline model and its redesigns, so that the environment comes out
of the same code; a redesign differs by its parameters, and by the design record and the
interface file it is given (Palace's `environment_interface.msh`, among the offline run's
outputs). `build_schematic`, `target` and `write_config` stand for the designer's own code.

```julia
using DeviceLayout, DeviceLayout.SchematicDrivenLayout, DeviceLayout.PreferredUnits
const SDL = SchematicDrivenLayout

function render_chip(dir; record=nothing, interface=nothing, parameters...)
    sch, q9 = build_schematic(; parameters...) # the schematic, and the node of a qubit
    sm = SolidModel("chip"; overwrite=true)
    SolidModels.mesh_order(2)
    if isnothing(record) # offline
        region = SolidModels.SubstructuringRegion(
            bounds(sch, q9), # a box around the qubit
            (-300μm, 300μm);
            margin=300μm,
            interface_meshsize=40μm
        )
        render!(sm, sch, SDL.with_region(target, region))
        @info SolidModels.substructuring_cost(sm, region; order=2)
        SolidModels.gmsh.model.mesh.generate(3)
        SDL.write_design_record(joinpath(dir, "design.json"), sch, sm, target, region)
        attributes = SolidModels.substructuring_attributes(sm, region)
    else # a redesign: checked against the record, then meshed against Γ
        record = SDL.DesignRecord(record)
        render!(sm, sch, SDL.with_region(target, record); neighborhood=true)
        SolidModels.mesh_against_interface!(sm, record, interface)
        attributes = SolidModels.substructuring_attributes(sm, record)
    end
    save(joinpath(dir, "mesh.msh2"), sm)
    # For example "Attributes" => attributes.groups["metal"], and the substructuring
    # "Region" and "Environment" attributes from attributes.region and .environment
    write_config(joinpath(dir, "config.json"), attributes; offline=isnothing(record))
    return dir
end
```

## Regions

```@docs
    SolidModels.SubstructuringRegion
    SolidModels.region_group
    SolidModels.substructuring_ops
    SolidModels.interface_faces
    SolidModels.substructuring_cost
    SolidModels.substructuring_attributes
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
