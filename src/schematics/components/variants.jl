"""
    base_variant(comp::AbstractComponent)

If `comp` is a [`@variant`](@ref) of some other component type `T <: AbstractComponent`, return an instance of `T` with the same name as `comp`; otherwise, return `comp`.

When the base component shares a parameter with `comp`, then in the returned component,
that parameter will take the value it has in `comp`.
"""
base_variant(comp::T) where {T <: AbstractComponent} = comp

"""
    base_variant(comptype::Type{<:AbstractComponent})

If `comptype` is a [`@variant`](@ref) of some other component type `T <: AbstractComponent`, return `T`; otherwise, return `comptype`.
"""
base_variant(::Type{T}) where {T <: AbstractComponent} = T

# A variant stores its parameters in a `NamedTuple`, so an unknown keyword (e.g. a typo)
# would otherwise be silently added as a new parameter.
function _check_variant_kwargs(::Type{T}, kwargs) where {T}
    names = parameter_names(T)
    unknown = filter(!in(names), collect(keys(kwargs)))
    isempty(unknown) && return nothing
    throw(
        ArgumentError(
            "unknown keyword(s) for $T: $(join(unknown, ", ")); valid parameters are: " *
            "$(join(names, ", "))."
        )
    )
end

# Julia's own missing-field error would list the variant's struct fields, not its parameters
_throw_missing_property(comp, prop::Symbol) = throw(
    ArgumentError(
        "$(typeof(comp)) has no property `$prop`; its parameters are: " *
        "$(join(parameter_names(comp), ", "))."
    )
)

# A variant's `map_meta` applies to the metadata carried by its hooks as well as to its geometry,
# so that termination and `hook_styles_match` see the layers that are actually drawn
map_hook_metadata(hs::NamedTuple, ::Nothing) = hs
map_hook_metadata(hs::NamedTuple, map_meta) = map(h -> map_hook_metadata(h, map_meta), hs)
map_hook_metadata(hs::Union{AbstractArray, Tuple}, map_meta) =
    map(h -> map_hook_metadata(h, map_meta), hs)
map_hook_metadata(h::Hook, map_meta) = h
map_hook_metadata(h::StyledHook, map_meta) = StyledHook(
    h.h,
    Paths.map_overlay_metadata(hook_style(h), map_meta),
    map_meta(hook_metadata(h))
)

# The `map_meta` of a `@composite_variant`, applied by `hooks(::AbstractCompositeComponent)`.
# Applying it there rather than in a generated `hooks` method leaves `hooks` free to override.
composite_map_meta(::AbstractCompositeComponent) = nothing

function variant_expr(T::Expr, name::Symbol; new_defaults::Expr=:((;)), map_meta=nothing)
    escname = esc(name)
    esctype = esc(:(Type{$name}))
    return quote
        ($T <: AbstractCompositeComponent) &&
            error("Use @composite_variant for CompositeComponent $($T)")
        Base.@__doc__(struct $name <: supertype($T)
            parameters::NamedTuple
            _geometry::CoordinateSystem{coordinatetype($T)}
            _base::Base.RefValue{Any} # base variant, created on first use
        end)
        ($escname)(parameters::NamedTuple, _geometry::CoordinateSystem) =
            ($escname)(parameters, _geometry, Ref{Any}(nothing))
        SchematicDrivenLayout.parameters(comp::$escname) = comp.parameters
        SchematicDrivenLayout.parameter_names(::$esctype) =
            union(parameter_names($T), keys($new_defaults))
        SchematicDrivenLayout.default_parameters(::$esctype) =
            _merge_recursive(default_parameters($T), $new_defaults)
        Base.getproperty(comp::$escname, prop::Symbol) = begin
            prop === :parameters && return getfield(comp, :parameters)
            prop === :_geometry && return getfield(comp, :_geometry)
            params = getfield(comp, :parameters)
            hasfield(typeof(params), prop) && return getfield(params, prop)
            return _throw_missing_property(comp, prop)
        end
        Base.propertynames(comp::$escname) =
            union([:parameters, :_geometry], parameter_names(comp))
        function ($escname)(; kwargs...)
            _check_variant_kwargs($escname, kwargs)
            params = _merge_recursive(default_parameters($escname), (; pairs(kwargs)...))
            return ($escname)(
                params,
                CoordinateSystem{coordinatetype($T)}(uniquename(params.name))
            )
        end

        # Base variant has the same name and parameters (for shared parameters). It is
        # created once per variant instance: `hooks`, `_geometry!`, and the rotation checks
        # all go through it, and components may call `hooks` many times.
        SchematicDrivenLayout.base_variant(comp::$escname) = begin
            base = getfield(comp, :_base)
            if isnothing(base[])
                base[] = create_component(
                    $T,
                    comp.name;
                    select(comp.parameters, parameter_names($T))...
                )
            end
            return base[]::$T
        end
        SchematicDrivenLayout.base_variant(::$esctype) = $T
        # Hooks are the same, except for metadata if a map_meta function was specified
        SchematicDrivenLayout.hooks(comp::$escname) =
            map_hook_metadata(hooks(base_variant(comp)), $map_meta)
        # Geometry is the same, unless a map_meta function was specified
        SchematicDrivenLayout._geometry!(cs::CoordinateSystem, comp::$escname) = begin
            _geometry!(cs, base_variant(comp))
            !isnothing($map_meta) && map_metadata!(cs, $map_meta)
        end
        # Allowed rotations are the same
        SchematicDrivenLayout.check_rotation(comp::$escname) =
            check_rotation(base_variant(comp))
        SchematicDrivenLayout.allowed_rotation_angles(comp::$escname) =
            allowed_rotation_angles(base_variant(comp))
        # Last line will be RHS of assignment (@variant MyOwnNameForVariant = BaseComponent)
        $escname
    end
end

function composite_variant_expr(
    T::Expr,
    name::Symbol;
    new_defaults::Expr=:((;)),
    map_meta=nothing
)
    escname = esc(name)
    esctype = esc(:(Type{$name}))
    return quote
        Base.@__doc__(struct $name <: supertype($T)
            parameters::NamedTuple
            _graph::SchematicGraph
            _schematic::Schematic{coordinatetype($T)}
            _hooks::Dict{Symbol, Union{Hook, Vector{<:Hook}}}
        end)

        SchematicDrivenLayout.parameters(comp::$escname) = comp.parameters
        SchematicDrivenLayout.parameter_names(::$esctype) =
            union(parameter_names($T), keys($new_defaults))
        # Default parameters are overridden via recursive merge with new_defaults
        SchematicDrivenLayout.default_parameters(::$esctype) =
            _merge_recursive(default_parameters($T), $new_defaults)
        Base.getproperty(comp::$escname, prop::Symbol) = begin
            prop === :parameters && return getfield(comp, :parameters)
            prop === :_geometry && return getfield(comp, :_geometry)
            prop === :_graph && return getfield(comp, :_graph)
            prop === :_schematic && return getfield(comp, :_schematic)
            prop === :_hooks && return getfield(comp, :_hooks)
            return getfield(getfield(comp, :parameters), prop)
        end
        Base.propertynames(comp::$escname) =
            union(parameter_names(comp), [:parameters, :_graph, :_schematic, :_hooks])
        # Like the `@compdef` constructor, accept the composite-internal fields as
        # keywords (e.g. `create_component(T, ps, address)` passes a `_graph` with
        # the `ParameterSet` attached) rather than storing them as parameters
        function ($escname)(;
            _graph::Union{Nothing, SchematicGraph}=nothing,
            _schematic::Union{Nothing, Schematic}=nothing,
            _hooks::Union{Nothing, AbstractDict}=nothing,
            kwargs...
        )
            _check_variant_kwargs($escname, kwargs)
            params = _merge_recursive(default_parameters($escname), (; pairs(kwargs)...))
            g = isnothing(_graph) ? SchematicGraph(uniquename(params.name)) : _graph
            sch = something(_schematic, Schematic{coordinatetype($T)}(g; log_dir=nothing))
            h = something(_hooks, Dict{Symbol, Union{Hook, Vector{<:Hook}}}())
            return ($escname)(params, g, sch, h)
        end

        # Base variant has the same name and parameters (for shared parameters),
        # and its graph carries the same `ParameterSet` so that the base
        # `_build_subcomponents` can read it
        SchematicDrivenLayout.base_variant(comp::$escname) = create_component(
            $T,
            comp.name;
            _graph=SchematicGraph(
                uniquename(comp.name),
                parameter_set(getfield(comp, :_graph))
            ),
            select(comp.parameters, parameter_names($T))...
        )
        SchematicDrivenLayout.base_variant(::$esctype) = $T
        # Hook map is the same
        SchematicDrivenLayout.map_hooks(::$esctype) = map_hooks($T)
        # Hooks are the same, except for metadata if a map_meta function was specified
        SchematicDrivenLayout.composite_map_meta(::$escname) = $map_meta
        SchematicDrivenLayout.map_hooks(comp::$escname) = map_hooks(base_variant(comp))
        # Subcomponents are the same
        SchematicDrivenLayout._build_subcomponents(comp::$escname) =
            _build_subcomponents(base_variant(comp))
        # Graph is the same
        SchematicDrivenLayout._graph!(
            g::SchematicGraph,
            comp::$escname,
            subcomps::NamedTuple
        ) = _graph!(g, base_variant(comp), subcomps)
        # Geometry is the same, unless a map_meta function was specified
        SchematicDrivenLayout.geometry_from_graph(cc::$escname) = begin
            floorplan = schematic(cc)
            floorplan.checked[] = true # Skip check
            build!(floorplan)
            if !isnothing($map_meta)
                # Hooks read metadata from the subcomponents, which this maps in place, so cache
                # them first
                composite_hooks(cc)
                map_metadata!(floorplan.coordinate_system, $map_meta)
            end
            return floorplan.coordinate_system
        end
        # Allowed rotations are the same
        SchematicDrivenLayout.check_rotation(comp::$escname) =
            check_rotation(base_variant(comp))
        SchematicDrivenLayout.allowed_rotation_angles(comp::$escname) =
            allowed_rotation_angles(base_variant(comp))
        $escname
    end
end

"""
    @variant NewType BaseType new_defaults=(;) map_meta=nothing

Create `NewType <: AbstractComponent` based on `BaseType`, with optional `new_defaults` and `map_meta`.

Default parameters for the new type will be `new_defaults` merged into `default_parameters(T)`.
You can override the original defaults or add entirely new parameters this way.
Passing a keyword that is not a parameter of the new type throws an `ArgumentError`.

The parameters of the new type are properties, not fields. For an instance `comp` of the new type,
read one with `comp.param`, and check for one with `hasproperty(comp, :param)` or
`:param in parameter_names(comp)`, not with `hasfield`.

If provided, `map_meta` should be a function of `DeviceLayout.Meta` that returns another `DeviceLayout.Meta`.
It will be applied recursively to the geometry of the base component using `map_metadata!`,
and to the metadata carried by its `StyledHook`s (including overlay metadata).

Individual methods like `hooks` and `_geometry!` can then be overridden to create variant behavior.
"""
macro variant(new_type, base_type, kws...)
    kwargs = Pair{Symbol, Any}[]
    for kw in kws
        Base.Meta.isexpr(kw, :(=)) || error("""
                                      Invalid macro call: @variant $new_type $base_type $(join(kws," "))"
                                      """)
        push!(kwargs, Pair(kw.args[1], esc(kw.args[2])))
    end
    return variant_expr(esc(base_type), new_type; kwargs...)
end

"""
    @composite_variant NewType BaseType new_defaults=(;) map_meta=nothing

Create `NewType <: AbstractCompositeComponent` based on `BaseType`, with optional `new_defaults` and `map_meta`.

Default parameters for the new type will be `new_defaults` merged into `default_parameters(T)`.
Passing a keyword that is not a parameter of the new type throws an `ArgumentError`.

As with a `@compdef` composite, the constructor accepts the internal fields `_graph`,
`_schematic`, and `_hooks` as keywords. In particular, `create_component(NewType, ps, address)`
attaches the `ParameterSet` `ps` to the variant's graph, and the base type's
`_build_subcomponents` sees it via `parameter_set(cc._graph)`.

If provided, `map_meta` should be a function of `DeviceLayout.Meta` that returns another `DeviceLayout.Meta`.
It will be applied recursively to the geometry of the base component using [`map_metadata!`](@ref),
and to the metadata carried by its `StyledHook`s (including overlay metadata).

Individual methods like `hooks` and `_geometry!` can then be overridden to create variant behavior.
"""
macro composite_variant(new_type, base_type, kws...)
    kwargs = Pair{Symbol, Any}[]
    for kw in kws
        Base.Meta.isexpr(kw, :(=)) || error("""
                                      Invalid macro call: @variant $new_type $base_type $(join(kws," "))"
                                      """)
        push!(kwargs, Pair(kw.args[1], esc(kw.args[2])))
    end
    return composite_variant_expr(esc(base_type), new_type; kwargs...)
end
