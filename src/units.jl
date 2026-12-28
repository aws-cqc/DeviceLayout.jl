using Unitful
import Unitful: °, rad
export °, rad

import Preferences: @load_preference, @set_preferences!, load_preference, set_preferences!

module PreferNanometers
import Unitful
syms = (:fm, :pm, :nm, :μm, :mm, :cm, :dm, :m)
for s in syms
    eval(:(const $s = Unitful.ContextUnits(Unitful.$s, Unitful.nm)))
    eval(Expr(:export, s))
end
const UPREFERRED = nm
@doc """
    const PreferNanometers.UPREFERRED = $nm

Constant for DeviceLayout.jl compiled with `units = "PreferNanometers"` in `LocalPreferences.toml`.

Default value if no preference specified. Other options are `PreferMicrons` and `NoUnits`.
""" UPREFERRED
export UPREFERRED
end

module PreferMicrons
import Unitful
syms = (:fm, :pm, :nm, :μm, :mm, :cm, :dm, :m)
for s in syms
    eval(:(const $s = Unitful.ContextUnits(Unitful.$s, Unitful.μm)))
    eval(Expr(:export, s))
end
const UPREFERRED = μm
@doc """
    const PreferMicrons.UPREFERRED = $μm

Constant for DeviceLayout.jl compiled with `units = "PreferMicrons"` in `LocalPreferences.toml`.

Other options are `PreferNanometers` (the default) and `NoUnits`.
""" UPREFERRED
export UPREFERRED
end

module PreferNoUnits
import Unitful
syms = (:fm, :pm, :nm, :μm, :mm, :cm, :dm, :m)
for s in syms
    eval(:(const $s = Unitful.$s))
    eval(Expr(:export, s))
end
const UPREFERRED = Unitful.NoUnits
@doc """
    const UPREFERRED = Unitful.NoUnits

Constant for DeviceLayout.jl compiled with `units = "NoUnits"` in LocalPreferences.toml.

Other options are `PreferNanometers` (the default) and `PreferMicrons`.
""" UPREFERRED
export UPREFERRED
end

function ForwardDiff.derivative(f, x::Unitful.Length)
    ux = Unitful.ustrip(x)
    ox = one(ux)
    T = typeof(ForwardDiff.Tag(nothing, typeof(ux)))
    r = f(Unitful.unit(x) * ForwardDiff.Dual{T}(ux, ox)) ./ oneunit(x)
    return ForwardDiff.extract_derivative(T, r)
end

ForwardDiff.extract_derivative(::Type{T}, x::Quantity) where {T} =
    ForwardDiff.extract_derivative(T, Unitful.ustrip(x)) * Unitful.unit(x)

const unit_preference = @load_preference("units", "PreferNanometers")

@static if unit_preference == "PreferMicrons"
    using .PreferMicrons
    const PreferredUnits = PreferMicrons
elseif unit_preference == "PreferNanometers"
    using .PreferNanometers
    const PreferredUnits = PreferNanometers
else # unit_preference == "NoUnits"
    using .PreferNoUnits
    const PreferredUnits = PreferNoUnits
end
@doc """
    module PreferredUnits

Module exporting `fm, pm, nm, μm, mm, cm, dm, m`.

Mixed unit operations with these imports will be converted based on the unit
preference set by [`DeviceLayout.set_unit_preference!`](@ref) (default `nm`).
""" PreferredUnits

# Short names for the coordinate types users are expected to encounter, keyed on the exact
# type so nothing can be misidentified. Entries are written as the constructor expression
# (`typeof(1.0nm)`) that the docs and code already use to spell these types, qualified by
# module so that units with a promotion context other than the package preference (or none,
# for plain `Unitful` units) remain visibly distinct. `PreferredUnits` entries are inserted
# last so they take precedence over the equivalent `PreferNanometers`/`PreferMicrons` entry
# (or the `Unitful` entry, under the `NoUnits` preference).
const COORDINATE_TYPE_NAMES = Dict{DataType, String}()
for (modname, mod) in (
        ("Unitful", Unitful),
        ("PreferNanometers", PreferNanometers),
        ("PreferMicrons", PreferMicrons),
        ("", PreferredUnits)
    ),
    s in (:fm, :pm, :nm, :μm, :mm, :cm, :dm, :m),
    (num, numstr) in ((1.0, "1.0"), (1, "1"))

    prefix = isempty(modname) ? "" : modname * "."
    COORDINATE_TYPE_NAMES[typeof(num * getfield(mod, s))] = "typeof($numstr$prefix$s)"
end

"""
    coordinate_type_string(::Type{T})

A short string naming the coordinate type `T`, for use in `show` methods.

Common length types are written as the expression constructing them, assuming
`using DeviceLayout.PreferredUnits`: `typeof(1.0nm)`, `typeof(1μm)`. Lengths whose
promotion context differs from the package preference are qualified by module, e.g.
`typeof(1.0PreferMicrons.μm)` or `typeof(1.0Unitful.μm)`. Any other type is printed in
full.
"""
coordinate_type_string(::Type{T}) where {T} = get(COORDINATE_TYPE_NAMES, T, string(T))

# Preserve the actual concrete type while abbreviating occurrences of its coordinate type.
# In particular, a subtype can fix its coordinate type without being parametric itself, or
# can have additional parameters whose values remain important for dispatch and debugging.
function type_with_coordinate_string(T::Type, S::Type)
    T === S && return coordinate_type_string(S)
    T isa DataType || return string(T)
    isempty(T.parameters) && return string(nameof(T))
    wrapper = string(nameof(T))
    params = map(T.parameters) do p
        return p isa Type ? type_with_coordinate_string(p, S) : repr(p)
    end
    return string(wrapper, "{", join(params, ", "), "}")
end

"""
    uparse(str)

Parse `str` as a `Unitful.Quantity`, resolving length symbols (`fm`, `pm`, `nm`,
`μm`, `mm`, `cm`, `dm`, `m`) against [`PreferredUnits`](@ref) so the parsed value
carries the package's promotion context (`Unitful.ContextUnits`) instead of bare
`Unitful.FreeUnits`. Non-length symbols (e.g. `s`, `Hz`, `fH`) fall back to
`Unitful` and behave exactly as `Unitful.uparse`.

Use this in place of `Unitful.uparse` when ingesting unit strings from external
sources (YAML, JSON, user input) — bare `FreeUnits` lengths cause the mixed-context
promotion bug in https://github.com/JuliaPhysics/Unitful.jl/pull/845 when later
combined with package-internal `ContextUnits` values (e.g. inside `layer_z`).
"""
function uparse(str::AbstractString)
    # Try PreferredUnits first; fall back to Unitful for any non-length symbol
    # that PreferredUnits does not redefine. This avoids `Unitful.uparse`'s
    # "found in multiple registered unit modules" warning for shared length
    # symbols (μm, nm, ...) that exist in both modules with different values.
    try
        return _uparse(str, PreferredUnits)
    catch
        return _uparse(str, Unitful)
    end
end

# `Unitful.uparse` without its `eval` into `Unitful`, which throws while another package
# precompiles (for example a workload that loads a YAML `ParameterSet`).
# `lookup_units` substitutes the units and allows only a `:tuple` or calls to `+ - * / // ^ √ sqrt`.
_uparse(str, ctx) = _ueval(Unitful.lookup_units(ctx, Base.Meta.parse(str)))
_ueval(x) = x
function _ueval(ex::Expr)
    ex.head === :tuple && return Tuple(map(_ueval, ex.args))
    f = getfield(Base, ex.args[1])
    args = map(_ueval, ex.args[2:end])
    # `eval` lowers `x^2` with a literal integer exponent to `literal_pow`
    f === (^) &&
        ex.args[3] isa Integer &&
        return Base.literal_pow(^, args[1], Val(ex.args[3]))
    return f(args...)
end

onemicron(v::T) where {T <: Unitful.Length} =
    one(T) * Unitful.ContextUnits(Unitful.μm, Unitful.unit(Unitful.upreferred(v)))
onemicron(T::Type{<:Unitful.Length}) =
    one(T) * Unitful.ContextUnits(Unitful.μm, Unitful.upreferred(Unitful.unit(T)))
onemicron(T::Type{<:Real}) = one(T)
onemicron(v::Real) = one(v)

onenanometer(v::T) where {T <: Unitful.Length} =
    one(T) * Unitful.ContextUnits(Unitful.nm, Unitful.unit(Unitful.upreferred(v)))
onenanometer(T::Type{<:Unitful.Length}) =
    one(T) * Unitful.ContextUnits(Unitful.nm, Unitful.upreferred(Unitful.unit(T)))
onenanometer(T::Type{<:Real}) = 1e-3 * one(T)
onenanometer(v::Real) = 1e-3 * one(v)

"""
    set_unit_preference!(pref::String; local_only=true)

Set the unit preference. `pref` must be one of "NoUnits", "PreferMicrons", or "PreferNanometers".

If `local_only` is `true`, add the preference to `LocalPreferences.toml`. Otherwise, add it to `Project.toml`.

Because this preference is used at compile time, Julia must be restarted for a change to take effect.
"""
function set_unit_preference!(pref::String; local_only=true)
    allowed_unit_prefs = ["NoUnits", "PreferMicrons", "PreferNanometers"]
    if !(pref in allowed_unit_prefs)
        throw(
            ArgumentError(
                """Unit preference must be one of "NoUnits", "PreferMicrons", or "PreferNanometers" """
            )
        )
    end
    if local_only
        @set_preferences!("units" => pref)
    else
        set_preferences!(DeviceLayout, "units" => pref; export_prefs=true, force=true)
    end
    if @load_preference("units", "PreferNanometers") != unit_preference
        @info(
            "New unit preference set; restart your Julia session for this change to take effect!"
        )
    else
        @info "Unit preference set to currently compiled setting; no Julia restart required."
    end
end
