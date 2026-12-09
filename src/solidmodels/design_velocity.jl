######## Design velocities
#
# A design velocity is the derivative of the position of every point of a rendered solid
# model with respect to one layout parameter. It is built from the 2D layout alone, before
# any meshing, so that it can be evaluated at the nodes of any mesh of the model:
#
#   - geometry preparation (design_geometry.jl): the boundary loops that the layout renders;
#   - boundary derivatives (design_derivatives.jl): the velocities of their vertices;
#   - the in-plane field (design_field.jl): a harmonic interpolation of the vertex
#     velocities on a constrained triangulation of a window around the moving geometry;
#   - the design velocity (this file): the in-plane fields of the planes of the geometry,
#     interpolated linearly in z between them.

import Unitful
import DeviceLayout: Rectangle, lowerleft, upperright
import SparseArrays: SparseMatrixCSC, nzrange, rowvals, nonzeros, nnz

# The in-plane field of one parameter on one plane, and its profile in z: 1 for z in `slab`
# (the plane), linear to 0 at `support` (the planes next to it), 0 beyond. The field is the
# harmonic interpolation of its given values, which it is solved for when first evaluated.
struct _PlaneField
    mesh::_PlaneMesh
    system::_PlaneSystem
    slab::NTuple{2, Float64}
    support::NTuple{2, Float64}
    given::SparseMatrixCSC{Float64, Int} # n × 2, zero at the free vertices
    values::Base.RefValue{Union{Nothing, Matrix{Float64}}} # 2 × n, once solved for
    # The exact curves of the geometry: at points on them, the curves' velocities replace
    # the field.
    curves::_CurveSet
end
_PlaneField(mesh, system, slab, support, given, curves) = _PlaneField(
    mesh,
    system,
    slab,
    support,
    given,
    Ref{Union{Nothing, Matrix{Float64}}}(nothing),
    curves
)

# The velocities of the pieces of a curve set (piece => data derivative), for points on them.
const _CurveVelocities = Tuple{_CurveSet, Dict{Int, Vector{Float64}}}

# The values of a field at the vertices of its triangulation, solved for on first use.
function _values!(pf::_PlaneField)
    v = pf.values[]
    isnothing(v) || return v
    return lock(pf.system.lock) do
        isnothing(pf.values[]) && (pf.values[] = _harmonic_values(pf.system, pf.given))
        return pf.values[]::Matrix{Float64}
    end
end

"""
    struct DesignVelocity

The design velocity of a layout parameter `p`: the field ``V(x, y, z) = ∂X/∂p`` that gives
the rate at which each point ``X`` of the rendered solid model moves as `p` changes.
Construct with [`SolidModels.design_velocities`](@ref).

A `DesignVelocity` `dv` is callable:

  - `dv(x, y, z)` returns ``V`` at one point as an `SVector{3, Float64}`.
  - `dv(X)` returns a `3 × N` matrix of ``V`` at the columns of a `3 × N` matrix `X`.

Coordinates are in `SolidModels.STP_UNIT` (μm), the units of meshes exported by
`SolidModel`, unless they are `Unitful` lengths. ``V`` is dimensionless for a length
parameter and in `STP_UNIT` per `SolidModels.parameter_unit(dv)` otherwise.

On each plane of the rendered geometry where it moves, ``V`` is the harmonic interpolation
of the velocities of the edges on the plane in a rectangular window around the moving
geometry, and it is interpolated linearly in z between the planes. It is zero on fixed
edges, on the window boundary, outside the window and beyond the planes next to the moving
geometry. Its z component is zero, so planar interfaces stay planar, except for parameters
that move planes, such as a layer's height or thickness: then it is the planes' velocity in
z, interpolated linearly in z between the planes, everywhere in x and y.

At points of the exact curves of DeviceLayout's curvilinear entities (their lines,
B-splines, arcs and ellipses), within 1 pm of a curve and at the z of its entity, as are
the nodes of a mesh of the solid model, ``V`` is the curve's own velocity, so that the
mesh's boundary moves with the curves exactly. Where entities touch or cross, the
interpolation gives the velocity.
"""
struct DesignVelocity
    parameter::Symbol
    unit::Unitful.Units
    planes::Vector{_PlaneField}
    curves::Vector{_CurveVelocities}
    vertical::Vector{NTuple{4, Float64}} # (z, velocity, below, above) of each moving plane
end

"""
    parameter_unit(dv::DesignVelocity)

The unit of the parameter that `dv` differentiates with respect to: `STP_UNIT` for a length
parameter, so that `dv` is dimensionless, the unit of the parameter otherwise, or
`Unitful.NoUnits` for a unitless parameter.
"""
parameter_unit(dv::DesignVelocity) = dv.unit

"""
    struct DesignDisplacement

A displacement field ``Σᵢ δpᵢ Vᵢ`` combining the design velocities ``Vᵢ`` of several
parameters, constructed with [`SolidModels.design_displacement`](@ref). Callable like a
[`SolidModels.DesignVelocity`](@ref); the result is a displacement in `STP_UNIT`.
"""
struct DesignDisplacement
    planes::Vector{_PlaneField}
    curves::Vector{_CurveVelocities}
    vertical::Vector{NTuple{4, Float64}}
end

function Base.show(io::IO, dv::DesignVelocity)
    return print(
        io,
        "DesignVelocity(:",
        dv.parameter,
        ", ",
        length(dv.planes),
        length(dv.planes) == 1 ? " plane)" : " planes)"
    )
end

######## Evaluation

(dv::DesignVelocity)(x, y, z) = _evaluate(dv, x, y, z)
(dv::DesignVelocity)(X::AbstractMatrix) = _evaluate(dv, X)
(d::DesignDisplacement)(x, y, z) = _evaluate(d, x, y, z)
(d::DesignDisplacement)(X::AbstractMatrix) = _evaluate(d, X)

function _evaluate(dv, x, y, z)
    return _evaluate_point(dv, _stp_float(x), _stp_float(y), _stp_float(z))
end

function _evaluate(dv, X::AbstractMatrix)
    size(X, 1) == 3 || throw(ArgumentError("expected a 3 × N matrix of points"))
    out = zeros(3, size(X, 2))
    for j in axes(X, 2)
        v = _evaluate_point(
            dv,
            _stp_float(X[1, j]),
            _stp_float(X[2, j]),
            _stp_float(X[3, j])
        )
        out[1, j] = v[1]
        out[2, j] = v[2]
        out[3, j] = v[3]
    end
    return out
end

# The velocity at a point: on an exact curve, that of the curve, and elsewhere the fields of
# the planes, interpolated in z; and the vertical field.
function _evaluate_point(dv, x::Float64, y::Float64, z::Float64)
    vx, vy = 0.0, 0.0
    oncurve = IdDict{_CurveSet, Tuple{Int, Float64}}()
    on(cs) = get!(() -> _on_curve(cs, x, y, z), oncurve, cs)
    for (cs, d) in dv.curves
        c, t = on(cs)
        iszero(c) && continue
        v = _curve_velocity(cs, d, c, t)
        vx += v[1]
        vy += v[2]
    end
    for pf in dv.planes
        ψ = _profile(pf, z)
        iszero(ψ) && continue
        iszero(first(on(pf.curves))) || continue
        t, λ = _locate(pf.mesh, x, y)
        iszero(t) && continue
        values = _values!(pf)
        tri = view(pf.mesh.triangles, :, t)
        for k = 1:3
            vx += ψ * λ[k] * values[1, tri[k]]
            vy += ψ * λ[k] * values[2, tri[k]]
        end
    end
    return SVector(vx, vy, _vertical(dv.vertical, z))
end

# The values of the velocities or displacements `vs` (and of any other functions of `X`
# among them) at the columns of `X`, as `[v(X) for v in vs]` gives them, locating each point
# on the triangulation of each plane once for all of `vs` instead of once for each.
_evaluate_all(vs, X::AbstractMatrix) =
    _evaluate_all!([zeros(3, size(X, 2)) for _ in vs], vs, X)

# The same into the `3 × N` matrices `out`, one for each of `vs`. The fields are taken one
# at a time, so that each one's values stay in cache over the points, and each point is
# located on each plane when first needed.
function _evaluate_all!(out, vs, X::AbstractMatrix)
    size(X, 1) == 3 || throw(ArgumentError("expected a 3 × N matrix of points"))
    fields = Int[]
    for (k, v) in enumerate(vs)
        v isa Union{DesignVelocity, DesignDisplacement} ? push!(fields, k) :
        (out[k] .= v(X))
    end
    isempty(fields) && return out
    n = size(X, 2)
    x = [_stp_float(X[1, j]) for j = 1:n]
    y = [_stp_float(X[2, j]) for j = 1:n]
    z = [_stp_float(X[3, j]) for j = 1:n]
    slot = IdDict{_PlaneMesh, Int}()
    for k in fields, pf in vs[k].planes
        get!(slot, pf.mesh, length(slot) + 1)
    end
    triangle = zeros(Int, length(slot), n)
    weights = zeros(SVector{3, Float64}, length(slot), n)
    done = falses(length(slot), n)
    # The pieces that the points lie on, for each curve set, found once.
    classified = IdDict{_CurveSet, Tuple{Vector{Int}, Vector{Float64}}}()
    on(cs) =
        get!(classified, cs) do
            ct = [_on_curve(cs, x[j], y[j], z[j]) for j = 1:n]
            return first.(ct), last.(ct)
        end
    for k in fields
        o = out[k]
        fill!(o, 0.0)
        for (cs, d) in vs[k].curves
            cs_c, cs_t = on(cs)
            for j = 1:n
                iszero(cs_c[j]) && continue
                v = _curve_velocity(cs, d, cs_c[j], cs_t[j])
                o[1, j] += v[1]
                o[2, j] += v[2]
            end
        end
        for pf in vs[k].planes
            m = slot[pf.mesh]
            values = nothing
            curve = isempty(pf.curves.pieces) ? nothing : first(on(pf.curves))
            for j = 1:n
                ψ = _profile(pf, z[j])
                iszero(ψ) && continue
                isnothing(curve) || iszero(curve[j]) || continue
                if !done[m, j]
                    triangle[m, j], weights[m, j] = _locate(pf.mesh, x[j], y[j])
                    done[m, j] = true
                end
                t = triangle[m, j]
                iszero(t) && continue
                λ = weights[m, j]
                values = something(values, _values!(pf))
                for c = 1:3
                    v = pf.mesh.triangles[c, t]
                    o[1, j] += ψ * λ[c] * values[1, v]
                    o[2, j] += ψ * λ[c] * values[2, v]
                end
            end
        end
        isempty(vs[k].vertical) && continue
        for j = 1:n
            o[3, j] = _vertical(vs[k].vertical, z[j])
        end
    end
    return out
end

function _profile(pf::_PlaneField, z::Float64)
    (a, b), (lo, hi) = pf.slab, pf.support
    a <= z <= b && return 1.0
    lo < z < a && return (z - lo) / (a - lo)
    b < z < hi && return (hi - z) / (hi - b)
    return 0.0
end

"""
    design_displacement(velocities, δp::NamedTuple)

The displacement field ``Σᵢ δpᵢ Vᵢ`` for parameter changes `δp`, where `velocities` is the
`NamedTuple` of [`SolidModels.DesignVelocity`](@ref) returned by
[`SolidModels.design_velocities`](@ref) (or any collection with the keys of `δp`).

Each `δp[k]` has the units of the parameter, or none for a unitless parameter. Returns a
[`SolidModels.DesignDisplacement`](@ref).
"""
function design_displacement(velocities, δp::NamedTuple)
    # Fields on the same triangulation (from one `design_velocities` call) are summed by
    # their given values, so that the displacement is one harmonic solve per component.
    combined = IdDict{_PlaneMesh, _PlaneField}()
    order = _PlaneMesh[]
    curves = IdDict{_CurveSet, Dict{Int, Vector{Float64}}}()
    vertical = Dict{NTuple{3, Float64}, Float64}()
    for (k, δ) in pairs(δp)
        haskey(velocities, k) ||
            throw(ArgumentError("no design velocity for parameter :$k"))
        dv = velocities[k]
        w = _parameter_float(δ, dv.unit, k)
        for pf in dv.planes
            if haskey(combined, pf.mesh)
                old = combined[pf.mesh]
                (old.slab == pf.slab && old.support == pf.support) ||
                    error("design velocities on the same plane have different profiles")
                combined[pf.mesh] = _PlaneField(
                    pf.mesh,
                    pf.system,
                    pf.slab,
                    pf.support,
                    old.given + w * pf.given,
                    pf.curves
                )
            else
                combined[pf.mesh] = _PlaneField(
                    pf.mesh,
                    pf.system,
                    pf.slab,
                    pf.support,
                    w * pf.given,
                    pf.curves
                )
                push!(order, pf.mesh)
            end
        end
        for (cs, d) in dv.curves
            merged = get!(Dict{Int, Vector{Float64}}, curves, cs)
            for (c, dc) in d
                merged[c] = haskey(merged, c) ? merged[c] .+ w .* dc : w .* dc
            end
        end
        for (zl, v, lo, hi) in dv.vertical
            vertical[(zl, lo, hi)] = get(vertical, (zl, lo, hi), 0.0) + w * v
        end
    end
    return DesignDisplacement(
        [combined[m] for m in order],
        _CurveVelocities[(cs, d) for (cs, d) in curves],
        [(zl, v, lo, hi) for ((zl, lo, hi), v) in vertical]
    )
end

"""
    design_gradient(velocities, X, G)

The derivatives ``dJ/dp = Σₖ gₖ ⋅ V(xₖ)`` of a quantity ``J`` with respect to the design
parameters, from its gradient `G` with respect to the positions `X` of the nodes of a mesh:
the transpose of evaluating the design velocities at the nodes, for solvers that return
such a gradient instead of taking velocities.

`velocities` is the `NamedTuple` of [`SolidModels.DesignVelocity`](@ref) returned by
[`SolidModels.design_velocities`](@ref), or one `DesignVelocity`. `X` is a `3 × N` matrix of
positions, in `STP_UNIT` unless they are `Unitful` lengths, and `G` the `3 × N` matrix of
the gradient, in units of ``J`` per `STP_UNIT`, or a `3 × N × K` array of the gradients of
`K` quantities. The result has the keys of `velocities`, or is a number for one
`DesignVelocity`: the derivatives in units of ``J`` per
[`SolidModels.parameter_unit`](@ref), or vectors of `K` of them.

Each node is located once on the triangulation of each plane, and the adjoint of the
harmonic interpolation carries the gradient to the vertices where the fields are given, one
solve for each quantity and component on each plane. At nodes on exact curves, the gradient
is contracted with the curves' velocities directly. The fields are not solved for, so that
the cost grows with the number of nodes and of quantities, and hardly with that of
parameters, rather than with their product as for `sum(G .* dv(X))` for each parameter `dv`.
"""
function design_gradient(velocities::NamedTuple, X::AbstractMatrix, G::AbstractArray)
    return NamedTuple{keys(velocities)}(_design_gradient(values(velocities), X, G))
end
design_gradient(dv::DesignVelocity, X::AbstractMatrix, G::AbstractArray) =
    only(_design_gradient((dv,), X, G))

function _design_gradient(dvs, X, G)
    size(X, 1) == 3 || throw(ArgumentError("expected a 3 × N matrix of points"))
    (ndims(G) in (2, 3) && size(G, 1) == 3 && size(G, 2) == size(X, 2)) ||
        throw(ArgumentError("expected a 3 × N or 3 × N × K gradient at the 3 × N points"))
    K = size(G, 3)
    n = size(X, 2)
    x = [_stp_float(X[1, j]) for j = 1:n]
    y = [_stp_float(X[2, j]) for j = 1:n]
    z = [_stp_float(X[3, j]) for j = 1:n]
    # The pieces that the nodes lie on, for each curve set: there the gradient is contracted
    # with the curves' velocities directly, and not carried by the adjoint of the fields.
    classified = IdDict{_CurveSet, Tuple{Vector{Int}, Vector{Float64}}}()
    on(cs) =
        get!(classified, cs) do
            ct = [_on_curve(cs, x[j], y[j], z[j]) for j = 1:n]
            return first.(ct), last.(ct)
        end
    # The gradient accumulated on the vertices of each triangulation, for each profile: at
    # vertex i, the in-plane part of Σₖ ψ(zₖ) λᵢ(xₖ) gₖ. The adjoint of the harmonic
    # interpolation then carries it to the vertices with given values.
    H = IdDict{_PlaneMesh, Dict{NTuple{4, Float64}, Array{Float64, 3}}}()
    for dv in dvs, pf in dv.planes
        profiles = get!(Dict{NTuple{4, Float64}, Array{Float64, 3}}, H, pf.mesh)
        key = (pf.slab..., pf.support...)
        haskey(profiles, key) && continue
        h = zeros(2, size(pf.mesh.points, 2), K)
        curve = isempty(pf.curves.pieces) ? nothing : first(on(pf.curves))
        for j in axes(X, 2)
            ψ = _profile(pf, z[j])
            iszero(ψ) && continue
            isnothing(curve) || iszero(curve[j]) || continue
            t, λ = _locate(pf.mesh, x[j], y[j])
            iszero(t) && continue
            for c = 1:3
                i, w = pf.mesh.triangles[c, t], ψ * λ[c]
                for q = 1:K
                    h[1, i, q] += w * G[1, j, q]
                    h[2, i, q] += w * G[2, j, q]
                end
            end
        end
        for q = 1:K, c = 1:2
            h[c, :, q] .= _harmonic_adjoint(pf.system, view(h, c, :, q))
        end
        profiles[key] = h
    end
    # The nodes on each curve set's pieces, by piece, for the parameters that move them.
    oncurve = IdDict{_CurveSet, Dict{Int, Vector{Int}}}()
    for dv in dvs, (cs, _) in dv.curves
        haskey(oncurve, cs) && continue
        cs_c, _ = on(cs)
        nodes = Dict{Int, Vector{Int}}()
        for j = 1:n
            iszero(cs_c[j]) || push!(get!(Vector{Int}, nodes, cs_c[j]), j)
        end
        oncurve[cs] = nodes
    end
    return map(dvs) do dv
        d = zeros(K)
        for pf in dv.planes
            w = H[pf.mesh][(pf.slab..., pf.support...)]
            rows, vals = rowvals(pf.given), nonzeros(pf.given)
            for c = 1:2, a in nzrange(pf.given, c), q = 1:K
                d[q] += vals[a] * w[c, rows[a], q]
            end
        end
        for (cs, dc) in dv.curves
            _, cs_t = on(cs)
            for (c, _) in dc, j in get(oncurve[cs], c, Int[])
                v = _curve_velocity(cs, dc, c, cs_t[j])
                for q = 1:K
                    d[q] += G[1, j, q] * v[1] + G[2, j, q] * v[2]
                end
            end
        end
        if !isempty(dv.vertical)
            for j = 1:n
                vz = _vertical(dv.vertical, z[j])
                iszero(vz) && continue
                for q = 1:K
                    d[q] += G[3, j, q] * vz
                end
            end
        end
        return ndims(G) == 2 ? d[1] : d
    end
end

######## Construction

"""
    design_velocities(f, p0::NamedTuple;
        parameters=keys(p0),
        steps=(;),
        map_meta=layer,
        zmap=(_) -> 0.0,
        thickness=(_) -> 0.0,
        window=nothing,
        margin=nothing,
        zlimits=(-Inf, Inf),
        triangle_size=nothing,
        min_angle=25°,
        check=true,
        raised=(_) -> 0.0,
        kwargs...)

Return a `NamedTuple` mapping each name in `parameters` to its
[`SolidModels.DesignVelocity`](@ref), the derivative of the rendered solid model's geometry
with respect to that parameter at `p0`.

`f(p::NamedTuple)` builds the 2D geometry (an `AbstractCoordinateSystem`) that would be
rendered to a `SolidModel` for parameters `p`. It is called at `p0` and at `p0` with each
parameter changed by `± steps[k]`, so it must be deterministic. A parameter's step defaults
to 1 nm for a length parameter (or `0.001` for a unitless one, interpreted as μm) and must
be given otherwise.

  - DeviceLayout's curvilinear entities (`CurvilinearPolygon`s, `CurvilinearRegion`s,
    rounded polygons, path nodes with curves, and ellipses) are differenced at the data of
    their curves, from the same data as the solid model renders, so that their curves may
    change shape: the control points of lines and B-splines, the centers, radii and angles
    of arcs and ellipses, and, for curves that the solid model approximates, such as the
    offsets of B-splines and tapers, their points at fixed parameters. The differences are
    exact for data affine in the parameters, and second order in the step otherwise. The
    loops are then sampled at fixed parameters of the curves.
  - Other entities, such as polygons and entity types from other packages, are
    differenced at the vertices of `to_polygons`, which must be the same points of the
    geometry at `p0 ± steps[k]`; [`SolidModels.has_adaptive_curves`](@ref) says which
    entities sample curves by their shape, which may then only move rigidly.
  - Parameters whose velocities an entity declares with [`SolidModels.WithVelocities`](@ref)
    are not differenced: two layouts in a random combination of them check the
    declarations, unless `check=false`.

`map_meta`, `zmap` and `kwargs` have the same meaning as in
[`render!(::SolidModel, ::CoordinateSystem)`](@ref): entities whose metadata `map_meta` maps
to `nothing` are skipped, `zmap(m)` is the z coordinate of entities with metadata `m`, and
`kwargs` are passed to `to_polygons` (for example `simulation=true` to include
simulation-only geometry). `thickness(m)` is the signed distance by which entities with
metadata `m` are extruded in z (zero for sheets). `zmap(m, p)` and `thickness(m, p)` may take
the parameters too, for parameters that move planes: all the geometry on a plane must then
move with it.

The velocity of every vertex of the rendered geometry is computed by central differences.
The rendered geometry lies on planes, those of its sheets and of both ends of its
extrusions. On each plane where geometry moves, the edges on the plane in a window around
the moving geometry constrain an in-plane field, which interpolates their velocities
harmonically and vanishes on the window boundary. The fields are interpolated linearly in z
between the planes: each decreases to 0 at the planes above and below it, or at `zlimits`
if nearer.

# Keywords

  - `parameters`: The parameter names to differentiate with respect to.
  - `steps`: A `NamedTuple` of finite-difference steps by parameter name.
  - `window`: A `Rectangle` outside which the velocities vanish. It must contain all the
    moving geometry. By default, the bounding box of all moving edges, expanded by `margin`
    on each side.
  - `margin`: The default window's margin around the moving edges; by default half the
    larger side of their bounding box.
  - `zlimits`: The lowest and highest z at which the velocities may be nonzero, for example
    the faces of a substructuring region whose boundary must not move.
  - `triangle_size`: The largest triangle size of the in-plane triangulation (default: the
    larger side of the window over 40).
  - `min_angle`: The minimum angle of the in-plane triangulation.
  - `check`: Whether to check declared velocities against a difference of the layout.
  - `raised`: `raised(m)` is the signed height above their plane to which postrendering
    operations raise geometry made from entities with metadata `m`, such as the platforms
    and legs of air bridges. The field of a plane with such geometry is constant up to that
    height, so that it moves with the edges below it. A target supplies it from its
    postrendering operations.

The construction fails, rather than return a velocity that is not the derivative of the
rendered geometry, when a step changes the topology of the layout (the number of entities,
boundary loops, vertices or curves, or whether features touch), when it changes the shape of
a curve other than a line, an arc or a B-spline of a curvilinear polygon, when declared
velocities disagree with the layout, when the window does not contain all moving geometry, when a
parameter moves some of the geometry on a plane in z but not the rest, or when nothing bounds
the profile in z.
"""
function design_velocities(
    f,
    p0::NamedTuple;
    parameters=keys(p0),
    steps=NamedTuple(),
    map_meta=layer,
    zmap=(_) -> 0.0,
    thickness=(_) -> 0.0,
    window=nothing,
    margin=nothing,
    zlimits=(-Inf, Inf),
    triangle_size=nothing,
    min_angle=25°,
    check=true,
    raised=(_) -> 0.0,
    kwargs...
)
    names = Tuple(Symbol(k) for k in parameters)
    isempty(names) && throw(ArgumentError("no parameters to differentiate with respect to"))
    for k in names
        haskey(p0, k) || throw(ArgumentError("parameter :$k is not in p0"))
    end
    # `zmap` and `thickness` may take the parameters too, for parameters that move planes.
    prepare(p) = _layout_entities(
        f(p),
        map_meta,
        m -> _call_with(zmap, m, p),
        m -> _call_with(thickness, m, p),
        m -> _call_with(raised, m, p);
        kwargs...
    )
    base, velocities, units, curves, vertical =
        _boundary_velocities(prepare, p0, names, steps; check)
    return _design_velocities(
        names,
        units,
        base,
        velocities,
        curves,
        vertical;
        window,
        margin,
        zlimits,
        triangle_size,
        min_angle
    )
end

# The design velocities of the parameters `names` that extend the vertex velocities of the
# geometry `base`: the in-plane field of each plane of the geometry where it moves, and its
# profile in z.
_call_with(g, m, p) = applicable(g, m, p) ? g(m, p) : g(m)

function _design_velocities(
    names,
    units,
    base,
    velocities,
    curves,
    vertical;
    window,
    margin,
    zlimits,
    triangle_size,
    min_angle
)
    zlo, zhi = _stp_float(zlimits[1]), _stp_float(zlimits[2])
    zlo < zhi || throw(ArgumentError("zlimits must be increasing, got $zlimits"))
    hats = [_vertical_hats(base, vertical[j], zlo, zhi) for j in eachindex(names)]
    moves = [_entity_moves(velocities, i) for i in eachindex(base)]
    if !any(moves) # parameters that only move planes, or nothing
        return NamedTuple{names}(
            Tuple(
                DesignVelocity(
                    names[j],
                    units[j],
                    _PlaneField[],
                    _CurveVelocities[],
                    hats[j]
                ) for j in eachindex(names)
            )
        )
    end
    win = _velocity_window(base, velocities, window, margin)
    _check_moving_extrusions(base, moves, win)
    levels = _levels(base, win)
    cs = _curve_set(base, win)
    fields = [_PlaneField[] for _ in names]
    for (k, z) in enumerate(levels)
        any(i -> moves[i] && _present(base[i], z), eachindex(base)) || continue
        slab = _raised_slab(base, levels, z, win, zlo, zhi)
        support = _level_support(levels, k, zlo, zhi)
        support = (min(support[1], slab[1]), max(support[2], slab[2]))
        mesh, system, given = _plane_velocity(
            base,
            velocities,
            length(names),
            z,
            win,
            triangle_size,
            min_angle
        )
        for j in eachindex(names)
            nnz(given[j]) == 0 && continue
            push!(fields[j], _PlaneField(mesh, system, slab, support, given[j], cs))
        end
    end
    # The velocities of the exact pieces, in the order of the curve set.
    moving = [Dict{Int, Vector{Float64}}() for _ in names]
    for (c, (i, l, q)) in enumerate(_exact_pieces(base, win))
        for (j, d) in curves[i][l][q]
            moving[j][c] = d
        end
    end
    return NamedTuple{names}(
        Tuple(
            DesignVelocity(
                names[j],
                units[j],
                fields[j],
                isempty(cs.pieces) ? _CurveVelocities[] : _CurveVelocities[(cs, moving[j])],
                hats[j]
            ) for j in eachindex(names)
        )
    )
end

# Whether vertex `k` of loop `l` of entity `i` moves with any parameter.
_moves(vel, i, l, k) = !isempty(nzrange(vel[i][l], k))

function _velocity_window(base, vel, window, margin)
    if !isnothing(window)
        window isa Rectangle ||
            throw(ArgumentError("window must be a Rectangle, got $(typeof(window))"))
        ll, ur = lowerleft(window), upperright(window)
        win = (_stp_float(ll.x), _stp_float(ur.x), _stp_float(ll.y), _stp_float(ur.y))
        # The field vanishes outside the window, which must contain every moving vertex.
        for (i, e) in enumerate(base), (l, loop) in enumerate(e.loops), k in axes(loop, 2)
            _moves(vel, i, l, k) || continue
            x, y = loop[1, k], loop[2, k]
            (win[1] < x < win[2] && win[3] < y < win[4]) || error(
                "The design velocity window does not contain the moving geometry of layer $(layer(e.meta)) at ($x, $y) μm; enlarge the window"
            )
        end
        return win
    end
    xmin, xmax, ymin, ymax = Inf, -Inf, Inf, -Inf
    for (i, e) in enumerate(base), (l, loop) in enumerate(e.loops)
        n = size(loop, 2)
        for k = 1:n
            # An edge with a moving endpoint moves, so all of it belongs in the window.
            (
                _moves(vel, i, l, k) ||
                _moves(vel, i, l, mod1(k + 1, n)) ||
                _moves(vel, i, l, mod1(k - 1, n))
            ) || continue
            xmin, xmax = min(xmin, loop[1, k]), max(xmax, loop[1, k])
            ymin, ymax = min(ymin, loop[2, k]), max(ymax, loop[2, k])
        end
    end
    isfinite(xmin) || error("no rendered geometry moves; cannot choose a window")
    m = isnothing(margin) ? max(xmax - xmin, ymax - ymin) / 2 : _stp_float(margin)
    m > 0 || throw(ArgumentError("the window margin must be positive"))
    return (xmin - m, xmax + m, ymin - m, ymax + m)
end

function _bbox_overlaps(loops, win)
    xmin, xmax, ymin, ymax = win
    for loop in loops
        (
            maximum(view(loop, 1, :)) < xmin ||
            minimum(view(loop, 1, :)) > xmax ||
            maximum(view(loop, 2, :)) < ymin ||
            minimum(view(loop, 2, :)) > ymax
        ) && continue
        return true
    end
    return false
end

_entity_moves(vel, i) = any(v -> nnz(v) > 0, vel[i])

# The planes (z values) of the rendered geometry in the window: those of the sheets and of
# both ends of the extrusions.
function _levels(base, win)
    levels = Float64[]
    for e in base
        _bbox_overlaps(e.loops, win) || continue
        for w in (e.z, e.z + e.thickness)
            any(z -> abs(z - w) <= VELOCITY_MERGE_ATOL, levels) || push!(levels, w)
        end
    end
    return sort!(levels)
end

# The heights over which the field of the plane `z` is constant: from the plane to the
# height to which postrendering raises geometry made from the entities on the plane in the
# window, so that the platforms and legs of air bridges move with the edges below them.
function _raised_slab(base, levels, z, win, zlo, zhi)
    lo, hi = z, z
    for e in base
        iszero(e.raised) && continue
        (abs(e.z - z) <= VELOCITY_MERGE_ATOL && _bbox_overlaps(e.loops, win)) || continue
        lo, hi = min(lo, z + e.raised), max(hi, z + e.raised)
    end
    (lo, hi) == (z, z) && return lo, hi
    # The field must decrease to zero beyond the raised geometry, within `zlimits`.
    for w in (levels..., zlo, zhi)
        w == z && continue
        lo - VELOCITY_MERGE_ATOL <= w <= hi + VELOCITY_MERGE_ATOL || continue
        error(
            "Rendered geometry or zlimits at z = $w μm lie within the heights $lo to $hi μm to which postrendering raises geometry from the plane z = $z μm, such as air bridges, which must move with that plane"
        )
    end
    return lo, hi
end

# The vertical field of a parameter with the velocities `dz` in z of the two planes of each
# entity: on each plane of the geometry, the velocity of all the geometry on it, which must
# be the same, interpolated linearly in z to 0 at the planes below and above it, within
# `zlimits`. Returns (z, velocity, below, above) for each moving plane.
function _vertical_hats(base, dz, zlo, zhi)
    isnothing(dz) && return NTuple{4, Float64}[]
    levels, speeds, layers = Float64[], Float64[], Vector{Symbol}[]
    for (i, e) in enumerate(base),
        (w, v) in ((e.z, dz[i][1]), (e.z + e.thickness, dz[i][2]))

        k = findfirst(z -> abs(z - w) <= VELOCITY_MERGE_ATOL, levels)
        if isnothing(k)
            push!(levels, w)
            push!(speeds, v)
            push!(layers, [layer(e.meta)])
            continue
        end
        push!(layers[k], layer(e.meta))
        abs(speeds[k] - v) <= 1e-6 * max(1.0, abs(v), abs(speeds[k])) || error(
            "The plane at z = $w μm moves in z with some of its geometry only, among layers $(join(unique(layers[k]), ", ")); a parameter that moves planes must move all the geometry on each"
        )
    end
    order = sortperm(levels)
    levels, speeds = levels[order], speeds[order]
    hats = NTuple{4, Float64}[]
    for (k, v) in enumerate(speeds)
        iszero(v) && continue
        any(e -> !iszero(e.raised) && abs(e.z - levels[k]) <= VELOCITY_MERGE_ATOL, base) &&
            error(
                "The plane at z = $(levels[k]) μm moves in z, with geometry that postrendering raises from it, such as air bridges; only planes without raised geometry may move in z"
            )
        below, above = _level_support(levels, k, zlo, zhi)
        push!(hats, (levels[k], v, below, above))
    end
    return hats
end

# The vertical field at `z`.
function _vertical(hats, z::Float64)
    vz = 0.0
    for (zl, v, lo, hi) in hats
        if z == zl
            vz += v
        elseif lo < z < zl
            vz += v * (z - lo) / (zl - lo)
        elseif zl < z < hi
            vz += v * (hi - z) / (hi - zl)
        end
    end
    return vz
end

# Whether an entity is present on the plane `z`: a sheet on it, or an extrusion that starts,
# ends or passes through it.
_present(e::_LayoutEntity, z) =
    min(e.z, e.z + e.thickness) - VELOCITY_MERGE_ATOL <=
    z <=
    max(e.z, e.z + e.thickness) + VELOCITY_MERGE_ATOL

# The support of the profile of the plane `levels[k]`, which decreases linearly to 0 at the
# planes below and above it, within `zlimits`, so that the fields of the planes are
# interpolated linearly in z between them.
function _level_support(levels, k, zlo, zhi)
    z = levels[k]
    (zlo <= z <= zhi) ||
        error("The moving geometry at z = $z is outside zlimits = ($zlo, $zhi)")
    below = k > 1 ? max(zlo, levels[k - 1]) : zlo
    above = k < length(levels) ? min(zhi, levels[k + 1]) : zhi
    (isfinite(below) && isfinite(above)) || error(
        "No rendered geometry bounds the design velocity of the plane z = $z " *
        (isfinite(below) ? "above" : "below") *
        "; pass `zlimits`."
    )
    return below, above
end

# Moving extrusions may contain no rendered geometry other than that on their own plane: such
# an extrusion is most often an area centered on the layout's bounding box, which moves with
# its extent. `moves[i]` is whether entity `i` moves.
function _check_moving_extrusions(base, moves, win)
    for (i, e) in enumerate(base)
        (moves[i] && !iszero(e.thickness)) || continue
        a, b = minmax(e.z, e.z + e.thickness)
        for o in base
            (abs(o.z - e.z) <= VELOCITY_MERGE_ATOL || !_bbox_overlaps(o.loops, win)) &&
                continue
            for w in (o.z, o.z + o.thickness)
                a + VELOCITY_MERGE_ATOL < w < b - VELOCITY_MERGE_ATOL || continue
                error(
                    "Rendered geometry on layer $(layer(o.meta)) at z = $w lies within the " *
                    "extrusion from z = $a to $b of moving geometry on layer $(layer(e.meta)); " *
                    "only sheets and extrusions that contain no other geometry can move. " *
                    "Should these layers move with the parameter? An area centered on the " *
                    "layout's bounding box, for example, moves with its extent."
                )
            end
        end
    end
end
