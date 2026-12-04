module SchematicDrivenLayout

using DeviceLayout
using FileIO
using NamedTupleTools
using Unitful
import DeviceLayout: nm, μm, mm
using Accessors

import Base: getproperty, hasproperty
import Logging
import Logging:
    AbstractLogger,
    LogLevel,
    current_logger,
    handle_message,
    min_enabled_level,
    shouldlog,
    with_logger
import LoggingExtras: FormatLogger, MinLevelLogger, TeeLogger
import StaticArrays

import DeviceLayout:
    AbstractComponent,
    AbstractCoordinateSystem,
    AbstractGeometry,
    Cell,
    Coordinate,
    CoordSysRef,
    GeometryEntity,
    GeometryStructure,
    Hook,
    Meta,
    PointHook,
    StyledHook,
    Transformation,
    UPREFERRED
import DeviceLayout: hook_metadata, hook_style
import DeviceLayout:
    attach!,
    autofill!,
    bspline!,
    bounds,
    center,
    compass,
    elements,
    flatten,
    flatten!,
    footprint,
    halo,
    hooks,
    in_direction,
    make_halo,
    map_metadata!,
    name,
    origin,
    out_direction,
    parameters,
    refs,
    render!,
    sref,
    straight!,
    terminate!,
    transform,
    transformation,
    _geometry!
import ..Paths
import ..Paths: setα0p0!, setp0!, Route, RouteRule, route!
import ..CoordinateSystems: append_coordsys!
import ..SolidModels
import ..SolidModels: render_conformal!
import ..SolidModels.ConformalRender: Prisms, union_prisms, clip_to_section, render_slabs!

export Component,
    BasicComponent, ComponentNode, GDSComponent, RouteComponent, Spacer, WeatherVane
export PLAN_SKIPS_EDGE
export Schematic, SchematicGraph, BasicCompositeComponent, CompositeComponent
export @component,
    @compdef,
    add_node!,
    attach!,
    autofill!,
    backing,
    build!,
    check!,
    compass,
    component,
    components,
    create_component,
    default_parameters,
    extract_parameter_set,
    facing,
    filter_parameters,
    find_components,
    find_nodes,
    flatten,
    flatten!,
    fuse!,
    generate_component_definition,
    generate_component_package,
    generate_pdk,
    _geometry!,
    geometry,
    graph,
    hooks,
    layer_record,
    name,
    nodes,
    not_simulated,
    not_simulated!,
    only_simulated,
    only_simulated!,
    not_solidmodel,
    not_solidmodel!,
    only_solidmodel,
    only_solidmodel!,
    origin,
    parameters,
    parameter_names,
    parameter_set,
    plan,
    position_dependent_replace!,
    rem_node!,
    replace_component!,
    route!,
    set_parameters
export ParameterSet,
    MissingNamespace,
    ParameterKeyError,
    resolve,
    leaf_params,
    save_parameter_set,
    load_parameter_set
export ProcessTechnology, SimulationTarget, ArtworkTarget, SolidModelTarget
export base_variant, flipchip!, map_metadata!, @composite_variant, @variant
export render_conformal!, union_geom2d!, difference_geom2d!, combine_groups

"""
    const Component = AbstractComponent{typeof(1.0UPREFERRED)}

`Component` is an alias for `AbstractComponent` with the coordinate type `typeof(1.0UPREFERRED)`.

[`DeviceLayout.UPREFERRED`](@ref) is a constant set according to the `unit` preference in `Project.toml` or `LocalPreferences.toml`.
The default (`"PreferNanometers"`) gives `const UPREFERRED = DeviceLayout.nm`, with mixed-unit operations
preferring conversion to `nm`.
"""
const Component = AbstractComponent{typeof(1.0UPREFERRED)}

include("technologies.jl")
include("utils.jl")
include("targets.jl")
include("parameter_set.jl")
include("schematics.jl")
include("check.jl")
include("components/components.jl")
include("components/compdef.jl")
include("components/composite_components.jl")
include("components/builtin_components.jl")
include("parameter_set_extraction.jl")
include("routes.jl")
include("components/variants.jl")
include("solidmodels.jl")
include("pdktools.jl")

include("ExamplePDK/ExamplePDK.jl")

end # module
