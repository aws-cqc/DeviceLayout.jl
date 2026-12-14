using Documenter, DeviceLayout, FileIO, CoordinateTransformations, .SchematicDrivenLayout
DocMeta.setdocmeta!(
    DeviceLayout,
    :DocTestSetup,
    quote
        using Unitful, DeviceLayout
    end;
    recursive=true
)
DocMeta.setdocmeta!(
    DeviceLayout.SchematicDrivenLayout,
    :DocTestSetup,
    quote
        using Unitful, DeviceLayout, .SchematicDrivenLayout
    end;
    recursive=true
)
DocMeta.setdocmeta!(
    CoordinateTransformations,
    :DocTestSetup,
    :(using CoordinateTransformations),
    recursive=true
)

makedocs(
    repo=Documenter.Remotes.GitHub("aws-cqc", "DeviceLayout.jl"),
    modules=[
        DeviceLayout,
        CoordinateTransformations,
        DeviceLayout.SchematicDrivenLayout,
        DeviceLayout.SolidModelsExperimental
    ],
    warnonly=true,
    checkdocs=:none,
    format=Documenter.HTML(
        prettyurls=true,
        assets=["assets/favicon.ico", "assets/dark_figures.css"],
        size_threshold=500_000,
        collapselevel=1
    ),
    sitename="DeviceLayout.jl",
    authors="""
  AWS Center for Quantum Computing
  """,
    pages=[
        "Home" => "index.md",
        "Getting Started" => "how_to/get_started.md",
        "Tutorials" => [
            "Overview" => "tutorials/index.md",
            "First Layout" => "tutorials/first_layout.md",
            "Working with Paths" => "tutorials/working_with_paths.md",
            "Building a Component" => "tutorials/building_a_component.md",
            "Schematic Basics" => "tutorials/schematic_basics.md",
            "Composite Components" => "tutorials/composite_components.md",
            "Data-Driven Design with ParameterSet" => "tutorials/parameter_set.md",
            "Creating a PDK" => "tutorials/creating_a_pdk.md"
        ],
        "Concepts" => [
            "Overview" => "concepts/index.md",
            "Units" => "concepts/units.md",
            "Points" => "concepts/points.md",
            "Geometry" => "concepts/geometry.md",
            "Transformations" => "concepts/transformations.md",
            "Polygons" => "concepts/polygons.md",
            "Coordinate Systems" => "concepts/coordinate_systems.md",
            "Texts" => "concepts/texts.md",
            "Paths" => "concepts/paths.md",
            "Routes" => "concepts/routes.md",
            "Channel Autorouter" => "concepts/channel_autorouter.md",
            "Rendering and Export" => "concepts/render.md",
            "Solid Models (3D Geometry)" => "concepts/solidmodels.md",
            "Solid Models (Experimental)" => "concepts/solidmodels_experimental.md",
            "Design Velocities and Mesh Morphing" => "concepts/design_velocities.md",
            "Schematic-Driven Design" => "concepts/schematic_driven_design.md",
            "Components" => "concepts/components.md",
            "Autofill" => "concepts/autofill.md",
            "PDKs" => "concepts/pdks.md",
            "Style Guide" => "concepts/styleguide.md"
        ],
        "Examples" => [
            "ExamplePDK" => "examples/examplepdk.md",
            "Quantum Processor" => "examples/qpu17.md",
            "Single-Transmon Simulation" => "examples/singletransmon.md",
            "Channel Autorouter" => "examples/autorouter.md"
        ],
        "Reference" => [
            "Overview" => "reference/index.md",
            "Geometry API Reference" => "reference/api.md",
            "Path API Reference" => "reference/path_api.md",
            "Schematic API Reference" => "reference/schematic_api.md",
            "Experimental Solid Model API Reference" => "reference/solidmodels_experimental_api.md",
            "Design Velocity API Reference" => "reference/design_velocities_api.md",
            "Experimental Substructuring API Reference" => "reference/substructuring_api.md",
            "ParameterSet API Reference" => "reference/parameter_set_api.md",
            "Shape Reference" => "reference/shapes.md"
        ],
        "FAQ/Troubleshooting" => "how_to/faq.md",
        "Developer Guide" => [
            "Overview" => "developers/index.md",
            "Design Principles" => "developers/principles.md",
            "Conventions" => "developers/conventions.md",
            "Contributing" => "developers/contributing.md",
            "Versioning Policy" => "developers/versioning.md",
            "Maintainer Runbook" => "developers/maintenance.md"
        ]
    ]
)

deploydocs(
    repo="https://github.com/aws-cqc/DeviceLayout.jl",
    devbranch="main",
    push_preview=true,
    forcepush=true
)
