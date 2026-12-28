##### GeometryStructure interface
DeviceLayout.elements(c::AbstractComponent) = elements(geometry(c))
DeviceLayout.element_metadata(c::AbstractComponent) = element_metadata(geometry(c))
DeviceLayout.refs(c::AbstractComponent) = refs(geometry(c))
DeviceLayout.transform(c::AbstractComponent, f::DeviceLayout.Transformation) =
    transform(geometry(c), f)

##### Component interface
"""
    default_parameters(::Type{T}) where T <: AbstractComponent
    default_parameters(::T) where T <: AbstractComponent

A `NamedTuple` of default parameters for component type `T`.
"""
default_parameters(::Type{T}) where {T <: AbstractComponent} = (; name=string(T))
default_parameters(::T) where {T <: AbstractComponent} = default_parameters(T)

"""
    parameter_names(::Type{T}) where T <: AbstractComponent
    parameter_names(::T) where T <: AbstractComponent

Parameter name `Symbol`s for component type `T`.
"""
parameter_names(::Type{T}) where {T <: AbstractComponent} =
    setdiff(fieldnames(T), [:_geometry, :_graph, :_schematic, :_hooks])
parameter_names(::T) where {T <: AbstractComponent} = parameter_names(T)

##### Creation
# Same result as `NamedTupleTools.merge_recursive(a, b)`, with the key union and the field
# lookups resolved at compile time. The NamedTupleTools method looks every key up
# dynamically, which dominated component construction for components with many parameters.
_merge_recursive(a, b) = b
@generated function _merge_recursive(a::NamedTuple{A}, b::NamedTuple{B}) where {A, B}
    names = (A..., (k for k in B if !(k in A))...)
    vals = map(names) do k
        q = QuoteNode(k)
        k in A && k in B && return :(_merge_recursive(getfield(a, $q), getfield(b, $q)))
        return k in A ? :(getfield(a, $q)) : :(getfield(b, $q))
    end
    return :(NamedTuple{$names}(($(vals...),)))
end

"""
    create_component(
        ::Type{T},
        name::String=default_parameters(T).name,
        base_parameters::NamedTuple=default_parameters(T);
        kwargs...
    ) where {T <: AbstractComponent}

Create a component of type `T` named `name`, with parameters `base_parameters` updated by `kwargs`.

`NamedTuple`-valued parameters are merged recursively, so a keyword argument only needs the
fields that change.

# Examples

```julia
# `Line` has parameters `length = 100μm` and `style = (; trace=10μm, gap=6μm)`
line = create_component(Line, "feedline"; length=200μm, style=(; gap=4μm))
line.style # (trace = 10μm, gap = 4μm)
```
"""
function create_component(
    ::Type{T},
    name::String=default_parameters(T).name,
    base_parameters::NamedTuple=default_parameters(T);
    kwargs...
) where {T <: AbstractComponent}
    # Surface ParameterSet-shaped values at the call site rather than silently
    # storing them in the component and erroring later.
    for (k, v) in kwargs
        # Failed PS lookup (typo or stale address) — surface the qualified path.
        v isa MissingNamespace &&
            throw(ParameterKeyError(getfield(v, :key), _namespace_path(v)))
        # A ParameterSet (root or scoped view) is never a valid component-field
        # value; the user almost certainly forgot a leaf access. Templates-aliasing
        # is the right entry point for overlaying a ParameterSet subtree.
        v isa ParameterSet && throw(
            ArgumentError(
                "kwarg `$k` received a `ParameterSet`. Did you forget a leaf " *
                "access (e.g. `ps.components.x.length` instead of `ps.components.x`)? " *
                "To overlay an entire ParameterSet subtree onto a template, use " *
                "`set_parameters(c, ps, address)` rather than passing the subtree " *
                "as a kwarg."
            )
        )
    end
    p = _merge_recursive(base_parameters, (; name=name, pairs(kwargs)...))
    return (T)(; p...)
end

"""
    create_component(::Type{T}, ps::ParameterSet, address::String) where {T <: AbstractComponent}

Create a component of type `T` from the parameters in `ps` at `address`.

Parameters missing from `ps` keep their defaults. Parameters read from `ps` are recorded in
`ps.accessed`. If `T` is a composite component, `ps` is attached to its graph, so that
`_build_subcomponents` can read it with `parameter_set(cc._graph)`.

# Examples

```julia
# `Line` has parameters `length = 100μm`, `style = (; trace=10μm, gap=6μm)`,
# and `labels = Dict("in" => "A")`
ps = ParameterSet()
ps.components.line.length = 200μm
ps.components.line.style.gap = 4μm   # merged into the default `style`
ps.components.line.labels.out = "B"  # replaces the default `labels`
ps.components.line.pad.width = 20μm  # not a parameter of `Line`: ignored

line = create_component(Line, ps, "components.line")
line.style  # (trace = 10μm, gap = 4μm)
line.labels # Dict("out" => "B")

bad = ParameterSet()
bad.components.line.length.value = 1μm # `length` is neither a `NamedTuple` nor a `Dict`
create_component(Line, bad, "components.line") # ArgumentError
```
"""
function create_component(
    ::Type{T},
    ps::ParameterSet,
    address::String
) where {T <: AbstractComponent}
    return create_component(T, _resolve_namespace(ps, address))
end

function _resolve_namespace(ps::ParameterSet, address::String)
    isempty(address) && throw(
        ArgumentError(
            "`address` must be non-empty. Pass the dot-separated path to the namespace " *
            "whose leaves match the component's parameters (e.g. \"components.transmon.island\")."
        )
    )
    sub = resolve(ps, address)
    sub isa MissingNamespace &&
        throw(ParameterKeyError(getfield(sub, :key), _namespace_path(sub)))
    # `resolve` returns a leaf value when the address terminates at a scalar
    # (e.g. "components.x.junction_gap"); that is never a valid namespace.
    sub isa ParameterSet || throw(
        ArgumentError(
            "address \"$address\" resolves to a leaf value ($(typeof(sub))), not a " *
            "ParameterSet namespace. `address` must point at the namespace whose leaves " *
            "match the component's parameters; pass a leaf as a kwarg instead, e.g. " *
            "`<param>=resolve(ps, \"$address\")`."
        )
    )
    return sub
end

"""
    create_component(::Type{T}, sub::ParameterSet) where {T <: AbstractComponent}

Create a component of type `T` from the parameters in `sub`, a namespace of a `ParameterSet`
such as `ps.components.line`.

Parameters read from `sub` are recorded in its `ParameterSet`'s `accessed` field. Not
supported for composite components, which need the address form
`create_component(T, ps, address)`.

# Examples

```julia
junction = create_component(ExampleSimpleJunction, ps.components.transmon.junction)
```
"""
function create_component(
    ::Type{T},
    sub::ParameterSet;
    kwargs...
) where {T <: AbstractComponent}
    prefix = getfield(sub, :prefix)
    isempty(prefix) && throw(
        ArgumentError(
            "create_component(T, ::ParameterSet) requires a scoped view " *
            "(e.g. `ps.components.qubit`). For a root ParameterSet, use " *
            "`create_component(T, ps, address)` with an explicit address."
        )
    )
    kw = leaf_params(sub)
    nested_kw, nested_paths = _namedtuple_namespaces(sub, default_parameters(T), T)
    # Track accessed parameter leaves with the scoped ParameterSet's qualified prefix
    accessed = getfield(sub, :accessed)
    for k in keys(kw)
        if k in parameter_names(T)
            push!(accessed, prefix * "." * String(k))
        end
    end
    union!(accessed, nested_paths)
    kw = merge(kw, nested_kw)
    # `kwargs` lets callers inject fields like `_graph=...` - e.g. the composite
    # address-form needs to thread the root PS into the composite's private graph.
    return create_component(T; kwargs..., pairs(kw)...)
end

# Nested namespaces in the scoped `ParameterSet` `sub` that correspond to parameters of `T`
# (the shape `extract_parameter_set` writes for `NamedTuple`- and `Dict`-valued parameters),
# converted back to the parameter's type. `base` holds the parameters' default or current
# values; a parameter of `T` missing from `base` is required, and is read by its field type.
# Returns the keyword arguments together with the qualified paths of every leaf they
# contain, for access tracking.
function _namedtuple_namespaces(
    sub::ParameterSet,
    base::NamedTuple,
    ::Type{T}
) where {T <: AbstractComponent}
    prefix = getfield(sub, :prefix)
    kw = Pair{Symbol, Any}[]
    paths = String[]
    for (k, v) in getfield(sub, :data)
        v isa Dict || continue
        s = Symbol(k)
        path = prefix * "." * k
        if haskey(base, s)
            # A component-valued parameter's namespace belongs to that subcomponent
            base[s] isa AbstractComponent && continue
            push!(kw, s => _namespace_from_value!(paths, v, path, s, base[s]))
        elseif s in parameter_names(T)
            push!(kw, s => _namespace_from_fieldtype!(paths, v, path, s, fieldtype(T, s)))
        end
        # Otherwise not a parameter (e.g. a sub-component namespace), so not ours to read
    end
    return (isempty(kw) ? (;) : NamedTuple(kw)), paths
end

# Namespace for a parameter or NamedTuple field with value `value`, converted to the
# value's type.
_namespace_from_value!(paths, d, path, s, value::NamedTuple) =
    _namespace_to_namedtuple!(paths, d, path, value)
function _namespace_from_value!(paths, d, path, s, value::AbstractDict)
    K = keytype(value)
    # Namespace keys are strings, so an unconstrained key type reads them as `String`
    return _namespace_to_dict!(paths, d, path, K === Any ? String : K)
end
function _namespace_from_value!(paths, d, path, s, value)
    throw(
        ArgumentError(
            "namespace \"$path\" names `$s`, whose value is a $(typeof(value)), not " *
            "a NamedTuple or Dict. Only NamedTuple- and Dict-valued parameters and " *
            "fields can be written as a namespace; write `$s` as a leaf value."
        )
    )
end

# Namespace for a required parameter declared as `F`, converted to that type.
# A NamedTuple has no default to list its valid fields, so any keys are accepted.
_namespace_from_fieldtype!(paths, d, path, s, ::Type{<:NamedTuple}) =
    _namespace_to_namedtuple!(paths, d, path, (;))
function _namespace_from_fieldtype!(paths, d, path, s, F::Type{<:AbstractDict})
    K = _dict_keytype(F)
    # Namespace keys are strings, so an unconstrained key type reads them as `String`
    return _namespace_to_dict!(paths, d, path, K === Any ? String : K)
end
function _namespace_from_fieldtype!(paths, d, path, s, F::Type)
    throw(
        ArgumentError(
            "namespace \"$path\" names the required parameter `$s`, which is " *
            "declared as `$F`, not a NamedTuple or Dict, so it cannot be read from a " *
            "namespace. Declare `$s` as a NamedTuple or Dict, or pass it as a keyword " *
            "argument."
        )
    )
end

_dict_keytype(::Type{<:AbstractDict{K}}) where {K} = K
_dict_keytype(::Type{<:AbstractDict}) = Any

# Keys of `d` must be fields of `template`, except that an empty `template` accepts any keys.
function _namespace_to_namedtuple!(
    paths::Vector{String},
    d::Dict,
    path::String,
    template::NamedTuple
)
    open = isempty(template)
    fields = Pair{Symbol, Any}[]
    for (k, v) in d
        subpath = path * "." * k
        s = Symbol(k)
        if !open && !haskey(template, s)
            throw(
                ArgumentError(
                    "namespace key \"$subpath\" is not a field of the NamedTuple at " *
                    "\"$path\"; valid fields are: $(join(keys(template), ", "))."
                )
            )
        end
        if v isa Dict
            # An open template has no field values, so sub-namespaces are read as open too
            value = open ? (;) : template[s]
            push!(fields, s => _namespace_from_value!(paths, v, subpath, s, value))
        else
            push!(paths, subpath)
            push!(fields, s => v)
        end
    end
    return isempty(fields) ? (;) : NamedTuple(fields)
end

function _namespace_to_dict!(
    paths::Vector{String},
    d::Dict,
    path::String,
    ::Type{K}
) where {K}
    K <: Union{String, Symbol} || throw(
        ArgumentError(
            "namespace \"$path\" names a Dict with keys of type $K; only Dicts with " *
            "String or Symbol keys can be read from a namespace."
        )
    )
    result = Dict{K, Any}()
    for (k, v) in d
        subpath = path * "." * k
        if v isa Dict
            result[K(k)] = _namespace_to_dict!(paths, v, subpath, K)
        else
            push!(paths, subpath)
            result[K(k)] = v
        end
    end
    return result
end

# Reached when `create_component(T, ps, address)` or `create_component(T, ps.x.y)`
# targets a path that does not exist. Surface the qualified path in a
# ParameterKeyError instead of letting the caller see a generic MethodError.
function create_component(::Type{<:AbstractComponent}, sub::MissingNamespace)
    throw(ParameterKeyError(getfield(sub, :key), _namespace_path(sub)))
end

# Composite-specific `create_component` specializations live in
# `composite_components.jl` (included after this file) because they dispatch
# on `AbstractCompositeComponent`.

"""
    (c::AbstractComponent)(
        name::String=name(c),
        params::NamedTuple=parameters(c);
        kwargs...
    )

Equivalent to `set_parameters(c, name, params; kwargs...)`.

# Examples

```julia
wide = Line("wide_line"; style=(; trace=20μm))
```
"""
function (c::AbstractComponent)(
    name::String=name(c),
    params::NamedTuple=parameters(c);
    kwargs...
)
    return create_component(typeof(c), name, params; kwargs...)
end

"""
    set_parameters(
        c::AbstractComponent,
        name::String=name(c),
        params::NamedTuple=parameters(c);
        kwargs...
    )

Create a copy of `c` named `name`, with parameters `params` updated by `kwargs`.

`NamedTuple`-valued parameters are merged recursively, so a keyword argument only needs the
fields that change. The same can be written as `c(name, params; kwargs...)`.

# Examples

```julia
# `line` has parameters `length = 100μm` and `style = (; trace=10μm, gap=6μm)`
longer = set_parameters(line; length=200μm, style=(; gap=4μm))
longer.style # (trace = 10μm, gap = 4μm)
```
"""
function set_parameters(
    c::AbstractComponent,
    name::String=name(c),
    params::NamedTuple=parameters(c);
    kwargs...
)
    return create_component(typeof(c), name, params; kwargs...)
end

"""
    set_parameters(c::AbstractComponent, ps::ParameterSet, address::String; kwargs...)

Create a copy of `c` with its parameters updated from `ps` at `address`, then by `kwargs`.

Parameters read from `ps` are recorded in `ps.accessed`. Values at `address` that aren't
parameters of `c` throw an `ArgumentError`. If `c` is a composite component, `ps` is attached
to the result's graph, so that `_build_subcomponents` can read it with
`parameter_set(cc._graph)`.

# Examples

In `_build_subcomponents`, apply the `ParameterSet` to a template subcomponent, while the
composite keeps control of a shared parameter:

```julia
function SchematicDrivenLayout._build_subcomponents(tr::MyTransmon)
    ps = parameter_set(tr._graph)
    island = set_parameters(
        tr.templates.island,
        ps,
        "components.\$(name(tr)).island";
        junction_gap=tr.junction_gap
    )
    return (island,)
end
```

Nested namespaces:

```julia
# `line` has parameters `style = (; trace=10μm, gap=6μm)` and `labels = Dict("in" => "A")`
ps.components.line.style.gap = 4μm   # merged into `line.style`
ps.components.line.labels.out = "B"  # replaces `line.labels`
ps.components.line.pad.width = 20μm  # not a parameter of `line`: ignored

new_line = set_parameters(line, ps, "components.line")
new_line.style  # (trace = 10μm, gap = 4μm)
new_line.labels # Dict("out" => "B")
```
"""
function set_parameters(c::AbstractComponent, ps::ParameterSet, address::String; kwargs...)
    sub = _resolve_namespace(ps, address)
    overlaid = set_parameters(c, sub)
    isempty(kwargs) && return overlaid
    return set_parameters(overlaid; kwargs...)
end

"""
    set_parameters(c::AbstractComponent, sub::ParameterSet)

Create a copy of `c` with its parameters updated from `sub`, a namespace of a `ParameterSet`
such as `ps.components.transmon.island`.

Parameters read from `sub` are recorded in its `ParameterSet`'s `accessed` field. Values in
`sub` that aren't parameters of `c` throw an `ArgumentError`.

# Examples

```julia
island = set_parameters(tr.templates.island, ps.components.transmon.island)
```
"""
function set_parameters(c::AbstractComponent, sub::ParameterSet)
    prefix = getfield(sub, :prefix)
    isempty(prefix) && throw(
        ArgumentError(
            "set_parameters(c, ::ParameterSet) requires a scoped view " *
            "(e.g. `ps.components.transmon.island`). For a root ParameterSet " *
            "use `set_parameters(c, ps, address)` with an explicit address."
        )
    )
    kw = leaf_params(sub)
    names_c = parameter_names(typeof(c))
    unknown = [String(k) for k in keys(kw) if !(k in names_c)]
    if !isempty(unknown)
        throw(
            ArgumentError(
                "ParameterSet at \"$prefix\" has unknown leaves for " *
                "$(typeof(c)): $(join(unknown, ", ")). " *
                "Valid parameters: $(join(names_c, ", "))."
            )
        )
    end
    nested_kw, nested_paths = _namedtuple_namespaces(sub, parameters(c), typeof(c))
    accessed = getfield(sub, :accessed)
    for k in keys(kw)
        push!(accessed, prefix * "." * String(k))
    end
    union!(accessed, nested_paths)
    return set_parameters(c; pairs(kw)..., pairs(nested_kw)...)
end

# Reached when a caller passes a chained-dot lookup that fizzled, e.g.
# `set_parameters(c, ps.foo.bar)` where `foo` (or any segment after) is not a
# namespace in `ps`. The address-form `set_parameters(c, ps, address)` already
# guards `MissingNamespace` before delegating, so this method exists as
# defense-in-depth for the direct-invocation path. Surface the qualified path
# in a `ParameterKeyError` rather than a generic `MethodError`.
function set_parameters(::AbstractComponent, sub::MissingNamespace)
    return throw(ParameterKeyError(getfield(sub, :key), _namespace_path(sub)))
end

function Base.show(io::IO, ::MIME"text/plain", c::T) where {S, T <: AbstractComponent{S}}
    print(io, DeviceLayout.type_with_coordinate_string(T, S), " ")
    show(io, name(c))
    print(io, " with non-default parameters ")
    return show(io, non_default_parameters(c))
end

"""
    non_default_parameters(c::AbstractComponent)

A `NamedTuple` of the parameters of `c` that were set to values other than their defaults.
"""
function non_default_parameters(c::AbstractComponent)
    changed = Symbol[]
    for (k, v) in pairs(parameters(c))
        (k == :_geometry || k == :_graph || k == :_schematic || k == :_hooks) && continue
        if !haskey(default_parameters(c), k) || !(default_parameters(c)[k] == v)
            if v isa Tuple && all(v .== default_parameters(c)[k])
                continue
            end
            push!(changed, k)
        end
    end
    return NamedTupleTools.select(parameters(c), changed)
end

"""
    name(comp::AbstractComponent)

The component's name.
"""
name(comp::AbstractComponent) = comp.name

"""
    parameters(comp::AbstractComponent)

The component's `NamedTuple` of parameters.
"""
function parameters(comp::AbstractComponent)
    nt = _field_parameters(comp)
    names = parameter_names(comp)
    # Fast path unless `parameter_names` is overridden for this component type
    length(names) == length(nt) && all(splat(===), zip(names, keys(nt))) && return nt
    return select(ntfromstruct(comp), names)
end

# The fields of `comp` other than the internal caches, with names resolved at compile time
@generated function _field_parameters(comp::T) where {T <: AbstractComponent}
    names = Tuple(setdiff(fieldnames(T), (:_geometry, :_graph, :_schematic, :_hooks)))
    vals = [:(getfield(comp, $(QuoteNode(n)))) for n in names]
    return :(NamedTuple{$names}(($(vals...),)))
end

"""
    hooks(comp::AbstractComponent)

A component's `Hook`s (a set of locations and rules for attaching to other components).

Returns a `NamedTuple` of `Hook`s and/or arrays of `Hook`s for a AbstractComponent instance.
To access a `Hook` directly whether or not it's in an array, use
[`hooks(::AbstractComponent, ::Symbol)`](@ref).
"""
hooks(::AbstractComponent) = (;)

"""
    hooks(comp::AbstractComponent, h::Symbol)

A component's `Hook` identified by `h`.

Preferred way to retrieve a hook over accessing the `NamedTuple` directly (`hooks(comp).h`).
Allows access to hooks in arrays by interpreting `:hookname_i` as `hooks(comp).hookname[i]`
if `:hookname_i` is not itself a key in `hooks(comp)`.
"""
function hooks(comp::AbstractComponent, h::Symbol)
    hasproperty(hooks(comp), h) && return getproperty(hooks(comp), h)

    s = rsplit(string(h), "_", limit=2)
    if length(s) == 2
        idx = tryparse(Int, s[2])
        if !isnothing(idx) && hasproperty(hooks(comp), Symbol(s[1]))
            return hooks(comp, Symbol(s[1]), idx)
        end
    end
    return error(
        "$(typeof(comp)) $(name(comp)) has no hook $h. Available hooks are $(keys(hooks(comp)))."
    )
end

function hooks(comp::AbstractComponent, h::Symbol, idx::Int)
    h_arr = hooks(comp, h)
    try
        return h_arr[idx]
    catch
        error("$(typeof(comp)) $(name(comp)): No hook $h[$idx] or $(h)_$idx")
    end
end

function has_hook(comp::AbstractComponent, h::Symbol)
    hasproperty(hooks(comp), h) && return true

    s = rsplit(string(h), "_", limit=2)
    if length(s) == 2
        # check that hook array exists; if so, is it a valid index?
        idx = tryparse(Int, s[2])
        if !isnothing(idx) && hasproperty(hooks(comp), Symbol(s[1]))
            return idx in eachindex(hooks(comp, Symbol(s[1])))
        end
    end
    return false
end

# Julia always executes code inside a Task, including ordinary top-level calls. Store the
# active renderer's recovery policy on that implicit current Task so geometry accessors
# deep in traversal code can see it without changing their public signatures.
const _GEOMETRY_RESOLUTION_CONTEXT_KEY = gensym(:geometry_resolution_context)

_geometry_resolution_context() =
    get(task_local_storage(), _GEOMETRY_RESOLUTION_CONTEXT_KEY, nothing)

function with_geometry_resolution_context(f::F) where {F}
    on_error = function (component, err, backtrace)
        @error "failed to resolve component geometry for $(name(component))" exception =
            (err, backtrace)
        return nothing
    end
    tls = task_local_storage()
    # Save and restore any outer scope so nested rendering remains well behaved.
    had_context = haskey(tls, _GEOMETRY_RESOLUTION_CONTEXT_KEY)
    previous_context = get(tls, _GEOMETRY_RESOLUTION_CONTEXT_KEY, nothing)
    # The policy and per-render component cache are visible only to this Task while f runs.
    tls[_GEOMETRY_RESOLUTION_CONTEXT_KEY] = (cache=IdDict{Any, Any}(), on_error)
    try
        return f()
    finally
        if had_context
            tls[_GEOMETRY_RESOLUTION_CONTEXT_KEY] = previous_context
        else
            delete!(tls, _GEOMETRY_RESOLUTION_CONTEXT_KEY)
        end
    end
end

"""
    geometry(comp::AbstractComponent)

A `CoordinateSystem` containing the `AbstractComponent`'s geometry with metadata.

The result for each unique `comp` (by `===`) is memoized.

The result has `result.name == uniquename(name(comp))`.
"""
function geometry(comp::AbstractComponent)
    # Renderer-provided context used for geometry caching and error recovery.
    # We use a separate cache because elements, element_metadata, and refs query geometry
    # independently. The scoped cache ensures a shared component is resolved only
    # once per render, including components that do not define the optional _geometry field.
    # When no such context exists, preserve the standard geometry behavior and its
    # optional component-owned _geometry cache.
    context = _geometry_resolution_context()
    !isnothing(context) && haskey(context.cache, comp) && return context.cache[comp]

    result = try
        # If we have a _geometry field, then use that to cache the result.
        if hasproperty(comp, :_geometry)
            isempty(comp._geometry) && _geometry!(comp._geometry, comp)
            comp._geometry
        else
            # Otherwise, just make a new coordinate system with a unique name.
            cs = CoordinateSystem{coordinatetype(comp)}(uniquename(name(comp)))
            _geometry!(cs, comp)
            cs
        end
    catch err
        # Never recover from Ctrl-C, so an interrupted render actually stops.
        (isnothing(context) || err isa InterruptException) && rethrow()
        # Use the context-provided callback to log the failure.
        context.on_error(comp, err, catch_backtrace())
        # Clear any partially built component cache, then cache an empty CoordinateSystem
        # for subsequent queries so strict=:no can continue without rerunning the failure.
        if hasproperty(comp, :_geometry)
            empty!(elements(comp._geometry))
            empty!(element_metadata(comp._geometry))
            empty!(refs(comp._geometry))
        end
        CoordinateSystem{coordinatetype(comp)}(uniquename(name(comp)))
    end

    !isnothing(context) && (context.cache[comp] = result)
    return result
end

"""
    _geometry!(cs::CoordinateSystem, comp::AbstractComponent)

Render the geometry of `comp` to `cs`.
"""
function _geometry!(cs::CoordinateSystem, comp::AbstractComponent) end

_footprint!(cs::AbstractCoordinateSystem, comp::AbstractComponent, meta) =
    render!(cs, DeviceLayout.footprint(comp), meta)
function footprint(comp::AbstractComponent, meta)
    cs = CoordinateSystem(uniquename(name(comp) * "_foot"), nm)
    _footprint!(cs, comp, meta)
    return cs
end
make_footprint(meta) = (c) -> footprint(c, meta)

"""
    check_rotation(::AbstractComponent)

Determines whether the global orientation of a component will be checked by
`check!(::Schematic)`. `check_rotation(::AbstractComponent`) returns `false`, so any components
of type `T` requiring rotation checks must overload
this method as `check_rotation(::T) = true`. Checkable components
must also overload the method `allow_rotation_angles(::T)`.
"""
check_rotation(::AbstractComponent) = false

"""
    allowed_rotation_angles(::AbstractComponent)

Return a vector of allowed rotation angles. If the net rotation of a component in a
planned `Schematic` (the rotation of its native axes relative to the axes of the
global coordinate system) matches a number in this list, the component passes the check.
"""
allowed_rotation_angles(::AbstractComponent) = nothing

"""
    halo(c::AbstractComponent, delta, inner_delta=nothing; only_layers=[], ignore_layers=[])

A component's halo, intended for use as an exclusion zone parameterized by a bias `delta`.

By default, this applies a `delta` halo to all `geometry` elements whose metadata matches
the inclusion/exclusion requirements. For example, polygons are offset
by `delta` (enlarged by growing `delta` away from each original edge).
Any entities in layers in `ignore_layers` will be skipped.
If `only_layers` is not empty, only those layers will be used to generate the halo.
Layers for inclusion and exclusion can be provided as layer name `Symbol`s, in which case
only the layer name needs to be matched, or as full `DeviceLayout.Meta` objects, in which case all
metadata fields (e.g., index and level for `SemanticMeta`) must match.

An `inner_delta` may be specified to subtract the halo at that bias from the result.

`AbstractComponent`s may define their own `halo` methods.
"""
function halo(c::AbstractComponent, outer_delta, inner_delta=nothing; kwargs...)
    cs = geometry(c)
    return halo(cs, outer_delta, inner_delta; kwargs...)
end

"""
    footprint_halo(comp::AbstractComponent, outer_delta, inner_delta=nothing; kwargs...)

Compute a component's halo from its [`footprint`](@ref) rather than from all geometry elements.

This is much cheaper than the default `halo(::AbstractComponent, ...)` when the component has
a simple bounding entity (e.g., a `circle_polygon` or `Rectangle`) that covers all its geometry.
The footprint is `halo`ed once and replicated across all matching layers.

Component authors opt in by defining a `footprint` method and delegating:

```julia
DeviceLayout.footprint(c::MyComponent) = circle_polygon(c.outer_radius + c.gap)
DeviceLayout.halo(c::MyComponent, d, d_i=nothing; kw...) = footprint_halo(c, d, d_i; kw...)
```

Keyword arguments `only_layers` and `ignore_layers` are forwarded with
the same semantics as [`halo(::CoordinateSystem, ::Any, ::Any)`](@ref).

Custom footprints can be validated with [`DeviceLayout.has_valid_footprint`](@ref).
"""
function footprint_halo(
    comp::AbstractComponent{T},
    outer_delta,
    inner_delta=nothing;
    only_layers=[],
    ignore_layers=[],
    memoized_halos=Dict{GeometryStructure, GeometryStructure}()
) where {T}
    haskey(memoized_halos, comp) && return memoized_halos[comp]

    halo_cs = CoordinateSystem{T}(uniquename("halo_" * name(comp)))
    memoized_halos[comp] = halo_cs

    fp_halo = halo(footprint(comp), outer_delta, inner_delta)

    cs = geometry(comp)
    all_meta = unique(_collect_metadata(cs))
    halo_meta = filter(layer_inclusion(only_layers, ignore_layers), all_meta)
    for meta in halo_meta
        place!.(halo_cs, fp_halo, meta)
    end

    return halo_cs
end

function _collect_metadata(cs::GeometryStructure, seen=Set{UInt}())
    id = objectid(cs)
    id in seen && return eltype(element_metadata(cs))[]
    push!(seen, id)
    result = collect(element_metadata(cs))
    for ref in refs(cs)
        append!(result, _collect_metadata(structure(ref), seen))
    end
    return result
end

##### Macros
"""
    @component comp = MyComponent param1=val1 param2=val2 ...
    @component comp = MyComponent begin
        param1 = val1
        param2 = val2
        ...
    end
    @component comp[1:10] = MyComponent begin 
        param1 .= vals1_vec
        param2 = val2
        ...
    end
    @component comp[1:10, 1:10] = MyComponent begin
        param1 .= vals1_arr
        param2 = val2
        ...
    end

Create a `Component` or vector of components with specified name and parameters.

For a single component, the symbol on the left-hand side is passed as the `name` of the
component. Parameters can be provided like keyword arguments on the same line or in a
block (multiple lines enclosed by `begin` and `end`).

If the left-hand side is written as `comp[1:n]`, then `comp` will be an array of `n`
components with names `comp1`, `comp2`, ..., `comp\$n`. A parameter can be passed to all instances
using the same syntax as for a single component, or each component can be passed its parameter
out of a vector of parameters values `vals_vec` by using broadcast assignment (`param .= vals_vec`).

Similarly, multidimensional arrays of components can be created using `@component comp[1:m, 1:n]`.

A component instance can also be used in place of the component type, in which case the
"default" values for unspecified parameters will be those of that component.
"""
macro component(name_equals_type, params...)
    Base.Meta.isexpr(name_equals_type, :(=)) ||
        error("Invalid macro call: @component $name_equals_type")
    compname, comptype = name_equals_type.args

    return component_expr(compname, comptype, params...)
end

function check_name(name)
    return name isa Symbol || throw(
        Base.Meta.ParseError(
            "The left-hand side must be a symbol (comp) or a ref (comp[1:10]). Got $name."
        )
    )
end

function parse_param!(kwargs, vector_kwargs, ex::Expr)
    Base.Meta.isexpr(ex, :(=)) || Base.Meta.isexpr(ex, :(.=)) || error("""
                                Invalid parameter expression: @component ... $ex"
                                """)
    if Base.Meta.isexpr(ex, :(.=)) # Vector of parameters
        push!(vector_kwargs, Pair(ex.args[1], esc(ex.args[2])))
    else
        push!(kwargs, Pair(ex.args[1], esc(ex.args[2])))
    end
end

function component_expr(compname, comptype, params...)
    kwargs = Pair{Symbol, Any}[]
    vector_kwargs = Pair{Symbol, Any}[]
    # Parse parameters
    for expr in params
        if Base.Meta.isexpr(expr, :block) # begin ... end
            for ex in expr.args
                ex isa LineNumberNode && continue
                parse_param!(kwargs, vector_kwargs, ex)
            end
        else
            parse_param!(kwargs, vector_kwargs, expr)
        end
    end
    params = (; kwargs...)
    vector_params = (; vector_kwargs...)
    if Base.Meta.isexpr(compname, :ref)
        # Make a vector of components
        vecname, idxs... = compname.args
        ndims = length(idxs)
        dims = [esc(i) for i in idxs]
        check_name(vecname)
        namestr = "$vecname"
        escname = esc(vecname)
        esctype = esc(comptype)
        return quote
            vals = ($(values(params)...),)
            param_tuple = NamedTuple{keys($params)}(vals)
            T = ($esctype isa AbstractComponent ? typeof($esctype) : $esctype)
            $escname = Array{T, $ndims}(undef, length.([$(dims...)])...)
            for i in eachindex($escname) # Select the ith value for all vectorized parameters
                vector_vals = ($(values(vector_params)...),)
                vector_tuple = NamedTuple{keys($vector_params)}(getindex.(vector_vals, i))
                if $esctype isa AbstractComponent
                    setindex!(
                        $escname,
                        ($esctype)($namestr * string(i); param_tuple..., vector_tuple...),
                        i
                    )
                else
                    setindex!(
                        $escname,
                        create_component(
                            T;
                            name=($namestr * string(i)),
                            param_tuple...,
                            vector_tuple...
                        ),
                        i
                    )
                end
            end
            $escname
        end
    else
        return single_component_expr(compname, comptype; kwargs...)
    end
end

function single_component_expr(compname, comptype; params...)
    check_name(compname)
    namestr = "$compname"
    escname = esc(compname)
    esctype = esc(comptype)
    return quote
        vals = ($(values(params)...),)
        param_tuple = NamedTuple{keys($params)}(vals)
        $escname = if $esctype isa AbstractComponent
            ($esctype)($namestr; param_tuple...)
        else
            create_component($esctype; name=($namestr), param_tuple...)
        end
        $escname
    end
end

DeviceLayout.coordsys_name(comp::AbstractComponent) = name(geometry(comp))
