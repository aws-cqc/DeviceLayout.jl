######## Design velocities of the solid model that a `SolidModelTarget` renders

import DeviceLayout.SchematicDrivenLayout:
    _check_rendering, _entity_rendering, _rendered_nodes, _target_design_velocities

"""
    SolidModels.design_velocities(f, p0::NamedTuple, target::SolidModelTarget;
        only_nodes=[], ignore_nodes=[], kwargs...)

Return the design velocities of the solid model that `render!(sm, f(p), target)` renders,
with respect to the parameters in `p0`. `f(p::NamedTuple)` returns a planned and checked
`Schematic`.

The velocities are those of the geometry that `render!` renders: the entities in the source
layers of the solid model, at their layer's z and extruded by its thickness or level span,
and what the target's operations make from them. Operations that extrude a generated layer
or translate a layer in z raise geometry above its plane, as `raised` does in
[`SolidModels.design_velocities`](@ref); operations that move geometry in the plane or
revolve it are refused, as is a target that `render!` would refuse. `only_nodes` and
`ignore_nodes` select nodes as in `render!`, by id. For parameters of the stack, such as a
layer's thickness, a function `target(p)` may give the target. Other keyword arguments are
as in [`SolidModels.design_velocities`](@ref).
"""
SolidModels.design_velocities(f, p0::NamedTuple, target::SolidModelTarget; kwargs...) =
    _target_design_velocities(f, p0, _ -> target; kwargs...)

_rendered_nodes(::SolidModelTarget) = ([], [])
_entity_rendering(target::SolidModelTarget, _) = (;
    group=_map_meta(target),
    z=m -> layer_z(m.layer, target.stack),
    thickness=m -> thickness(sourcelayer(m, target.stack), target.stack),
    raised=_raised_heights(target),
    options=(;)
)
# The operations must compile for the layout, with every layer that declares a thickness
# extruded, as `render!` requires.
function _check_rendering(target::SolidModelTarget, cs)
    registry = initial_registry(DeviceLayout.flatten(cs), target.stack)
    _, compiled, _ = compile_ops(target.ops, target.stack, registry)
    check_declared_thicknesses(compiled, target.stack)
    return nothing
end

# The heights above their planes to which the target's operations raise geometry made from
# each source layer beyond its own extrusion, by layer name. For each layer, the analysis holds
# the lowest and highest offsets in z of its geometry from the plane of each source layer that
# it is made from: an operation's output takes those of its inputs, shifted by a translation
# or spread by an extrusion. Moves in the plane, revolutions and unknown operations are refused.
function _raised_heights(target::SolidModelTarget)
    stack = target.stack
    Offsets = Dict{Symbol, NTuple{2, Float64}}
    offsets = Dict{Symbol, Offsets}()
    of(l) = get(offsets, l, haskey(stack.layers, l) ? Offsets(l => (0.0, 0.0)) : Offsets())
    merged(ds...) = merge((a, b) -> (min(a[1], b[1]), max(a[2], b[2])), Offsets(), ds...)
    # An operation's output replaces its destination or makes a new one, and its consumed
    # inputs are gone.
    function made!(destination, inputs, out, consumed=())
        offsets[destination] = destination in inputs ? out : merged(of(destination), out)
        for l in consumed
            l == destination || delete!(offsets, l)
        end
    end
    for op in target.ops
        if op isa Extrude
            # The distance that geometry at offset `lo` from the plane of source layer `l` is
            # extruded, as `_extrusion_distance` resolves it.
            function distance(l, lo)
                haskey(stack.layers, op.source) &&
                    return _stp_float(thickness(stack.layers[op.source], stack))
                isnothing(op.dz) || return _stp_float(op.dz)
                level = stack.levels[op.to_level]
                z = _stp_float(level + something(op.offset, zero(level)))
                return z - (_stp_float(layer_z(l, stack)) + lo)
            end
            out = Offsets(
                l => (min(lo, lo + distance(l, lo)), max(hi, hi + distance(l, lo))) for
                (l, (lo, hi)) in of(op.source)
            )
            made!(op.destination, (op.source,), out)
        elseif op isa Translate
            (iszero(op.dx) && iszero(op.dy)) || throw(
                ArgumentError(
                    "design velocities cannot follow the translation of layer :$(op.source) in the plane"
                )
            )
            dz = _stp_float(op.dz)
            out = Offsets(l => (lo + dz, hi + dz) for (l, (lo, hi)) in of(op.source))
            made!(op.destination, (op.source,), out)
        elseif op isa Cut
            inputs = (op.object, op.tools...)
            consumed = (
                (op.remove_object ? (op.object,) : ())...,
                (op.remove_tool ? op.tools : ())...
            )
            made!(op.destination, inputs, merged(map(of, inputs)...), consumed)
        elseif op isa Fuse
            consumed = op.remove_sources ? op.sources : ()
            made!(op.destination, op.sources, merged(map(of, op.sources)...), consumed)
        elseif op isa Intersect
            inputs = (op.object, op.tool)
            consumed = (
                (op.remove_object ? (op.object,) : ())...,
                (op.remove_tool ? (op.tool,) : ())...
            )
            made!(op.destination, inputs, merged(map(of, inputs)...), consumed)
        elseif op isa GetInterface
            inputs = (op.object, op.tool)
            made!(op.destination, inputs, merged(map(of, inputs)...))
        elseif op isa GetBoundary
            made!(op.destination, (op.source,), of(op.source))
        elseif op isa Remove
            op.remove_entities && delete!(offsets, op.source)
        elseif op isa Revolve
            throw(
                ArgumentError(
                    "design velocities cannot follow the revolution of layer :$(op.source)"
                )
            )
        elseif !(op isa Union{RestrictTo, Hollow, SetPeriodic})
            throw(
                ArgumentError(
                    "design velocities cannot follow the operation $(nameof(typeof(op)))"
                )
            )
        end
    end
    heights = Dict{String, Any}()
    for layer_offsets in values(offsets), (l, (lo, hi)) in layer_offsets
        t = _stp_float(thickness(stack.layers[l], stack))
        for w in (lo, hi)
            # Geometry within the layer's own extrusion moves with its planes.
            min(0.0, t) - 1e-9 <= w <= max(0.0, t) + 1e-9 && continue
            iszero(t) || throw(
                ArgumentError(
                    "design velocities cannot follow geometry that the target's operations make from layer :$l beyond its extrusion, at $w μm from its plane"
                )
            )
            old = ustrip(STP_UNIT, get(heights, string(l), 0.0 * STP_UNIT))
            abs(w) > abs(old) && (heights[string(l)] = w * STP_UNIT)
        end
    end
    return heights
end
