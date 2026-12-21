######## Design velocities: boundary derivatives
#
# The velocities of the vertices of the prepared geometry with respect to each parameter,
# by central differences of the geometry at p0 ± h. The in-plane field and the profile
# depend only on these velocities, so other means of differentiation can replace this part.

import Unitful: NoUnits
import DeviceLayout: onenanometer
import Random
import SparseArrays: SparseMatrixCSC, SparseVector, sparse, nzrange, rowvals, nonzeros, nnz

# The prepared geometry at `p0`, the velocities of its vertices with respect to the
# parameters in `names`, and the units of the parameters. The velocities of loop `l` of
# entity `i` are the sparse `2np × n` matrix `vel[i][l]`: column `k` holds the velocity of
# vertex `k`, in rows `2j - 1` and `2j` for parameter `j`, so that they take memory for the
# vertices that each parameter moves only.
function _boundary_velocities(prepare, p0, names, steps; check=true)
    units = Unitful.Units[_velocity_unit(p0[k]) for k in names]
    # The layout is built with parameters of one type, so that it is compiled once: those
    # differentiated as floating-point numbers, and each step in the type of its parameter.
    p = _with_float(p0, names)
    base = prepare(p)
    isempty(base) && error("the layout has no rendered entities")
    entries = _velocity_entries(base)
    curves = _curve_velocity_lists(base)
    # The velocities in z of the two planes of each entity (its z, and z + thickness).
    vertical = Vector{Union{Nothing, Vector{NTuple{2, Float64}}}}(nothing, length(names))
    # Parameters with declared velocities (`WithVelocities`) need no layouts: the pieces
    # that each moves, and their control points' velocities.
    declared = Dict{Symbol, Vector{Tuple{Int, Int, Int, Vector{Point}}}}()
    for (i, e) in enumerate(base)
        isnothing(e.declared) && continue
        for (l, loop) in enumerate(e.declared),
            (q, piece) in enumerate(loop),
            (k, vs) in piece

            k in names && push!(
                get!(Vector{Tuple{Int, Int, Int, Vector{Point}}}, declared, k),
                (i, l, q, vs)
            )
        end
    end
    step(j) = _parameter_step(p0[names[j]], get(steps, names[j], nothing), names[j])
    # The samplings at p0 of the rigidity check of entities with adaptive curves.
    fine = Dict{Tuple{Int, Float64}, Vector{Matrix{Float64}}}()
    for (j, k) in enumerate(names)
        if haskey(declared, k)
            _add_declared_velocities!(curves, declared[k], j, k, p0[k], units[j]) ||
                @warn "Parameter :$k does not move any rendered geometry; its design velocity is zero."
            continue
        end
        hj = step(j)
        plus, minus = _with(p, k, p[k] + hj), _with(p, k, p[k] - hj)
        # The step taken, once rounded to the type of the parameter.
        hfloat = _parameter_float((plus[k] - minus[k]) / 2, units[j], k)
        # The step's displacement, for a length parameter.
        δ = _is_length_unit(units[j]) ? abs(hfloat) : nothing
        v, d, dz =
            _vertex_velocities(base, prepare(plus), prepare(minus), hfloat, k, δ, fine)
        moved = _snap_velocities!(v, d, base)
        _add_curve_velocities!(curves, d, j)
        if any(z -> any(!iszero, z), dz)
            vertical[j] = dz
            moved = true
        end
        moved ||
            @warn "Parameter :$k does not move any rendered geometry; its design velocity is zero."
        _add_entries!(entries, v, j)
    end
    js = [j for (j, k) in enumerate(names) if haskey(declared, k)]
    check &&
        !isempty(js) &&
        _check_declared(prepare, p, base, curves, names, js, step, units, fine)
    _sample_curves!(base, curves, entries, length(names))
    return base, _velocity_matrices(base, entries, length(names)), units, curves, vertical
end

# Add the declared velocities of parameter `j` (`k`), for the pieces `(i, l, q)` with
# control-point velocities `vs` in `pieces`, as their data derivatives; return whether any
# piece moves.
function _add_declared_velocities!(curves, pieces, j, k, pk, u)
    moved = false
    for (i, l, q, vs) in pieces
        d = reduce(vcat, [_velocity_floats(v, pk, u, k) for v in vs])
        any(!iszero, d) || continue
        push!(curves[i][l][q], j => d)
        moved = true
    end
    return moved
end

# A declared velocity `v`, such that `v * δp` is a displacement, in STP_UNIT per `u`.
function _velocity_floats(v, pk, u, k)
    try
        δ = oneunit(pk)
        return SVector(
            Float64(ustrip(STP_UNIT, v.x * δ)),
            Float64(ustrip(STP_UNIT, v.y * δ))
        ) ./ _parameter_float(δ, u, k)
    catch e
        e isa Unitful.DimensionError || rethrow()
        throw(
            ArgumentError(
                "the declared velocity $v of :$k, times a change of the parameter, is not a length"
            )
        )
    end
end

# Check the declared velocities of the parameters `js`: the layouts at p ± h r, for a random
# combination r of them, must differ as their velocities say, and entities that declare
# nothing must not move.
function _check_declared(prepare, p, base, curves, names, js, step, units, fine)
    rng = Random.Xoshiro(0x6465636c)
    # The parameters at p ± h r, built in one pass: one `_with` for each would cost the
    # square of their number.
    ks = keys(p)
    vplus, vminus = Any[values(p)...], Any[values(p)...]
    steps = Dict{Int, Float64}()
    for j in js
        i = findfirst(==(names[j]), ks)
        s = rand(rng, (-1, 1)) * step(j)
        vplus[i] = convert(typeof(p[i]), p[i] + s)
        vminus[i] = convert(typeof(p[i]), p[i] - s)
        steps[j] = _parameter_float((vplus[i] - vminus[i]) / 2, units[j], names[j])
    end
    plus, minus = typeof(p)(Tuple(vplus)), typeof(p)(Tuple(vminus))
    # The smallest displacement of the steps of length parameters, or 1 nm.
    δ = minimum((abs(steps[j]) for j in js if _is_length_unit(units[j])); init=Inf)
    isinf(δ) && (δ = 1e-3)
    lp, lm = prepare(plus), prepare(minus)
    (length(lp) == length(base) && length(lm) == length(base)) || error(
        "The number of rendered entities changes with the declared parameters, at p0 ± step"
    )
    # The largest change and the largest difference from the declared one, of each entity.
    changes = Tuple{Int, Float64, Float64}[]
    for (i, b) in enumerate(base)
        (lp[i].z == b.z == lm[i].z && lp[i].thickness == b.thickness == lm[i].thickness) ||
            error(
                "The declared parameters change the z or thickness of the entity on layer $(layer(b.meta)), which declared velocities cannot; differentiate those parameters by differences"
            )
        if !isnothing(b.pieces)
            (
                !isnothing(lp[i].pieces) &&
                !isnothing(lm[i].pieces) &&
                _same_structure(b.pieces, lp[i].pieces) &&
                _same_structure(b.pieces, lm[i].pieces)
            ) || error(
                "The curves of an entity on layer $(layer(b.meta)) change in number or kind with the declared parameters"
            )
            change, diff = 0.0, 0.0
            for (l, loop) in enumerate(b.pieces), (q, piece) in enumerate(loop)
                fd = _data_difference(lp[i].pieces[l][q], lm[i].pieces[l][q], piece) ./ 2
                expected = zero(fd)
                for (j, d) in curves[i][l][q]
                    haskey(steps, j) && (expected .+= steps[j] .* d)
                end
                # In lengths, for arcs and ellipses whose data have angles too.
                change = max(change, _velocity_scale(piece, expected))
                diff = max(diff, _velocity_scale(piece, fd .- expected))
            end
            push!(changes, (i, change, diff))
        else
            la, lb = _align_loops(b.loops, lp[i].loops), _align_loops(b.loops, lm[i].loops)
            (isnothing(la) || isnothing(lb)) && error(
                "The entity on layer $(layer(b.meta)) changes its topology with the declared parameters, but declares no velocities for them"
            )
            diff = maximum(maximum(abs, (a .- c) ./ 2) for (a, c) in zip(la, lb); init=0.0)
            # Adaptive curves may also change shape between their vertices.
            if !isnothing(b.adaptive)
                d = _shape_change(b, lp[i], lm[i], la, lb, δ, fine, i)
                isnothing(d) && error(
                    "The entity on layer $(layer(b.meta)) changes its shape with the declared parameters, but declares no velocities for them"
                )
                diff = max(diff, d)
            end
            push!(changes, (i, 0.0, diff))
        end
    end
    scale = maximum(c[2] for c in changes; init=0.0)
    for (i, change, diff) in changes
        diff <= 1e-6 * scale + 1e-12 && continue
        b = base[i]
        isnothing(b.declared) && error(
            "The entity on layer $(layer(b.meta)) moves with the declared parameters, by up to $diff μm along a combination of them where the declared velocities move geometry by up to $scale μm, but declares no velocities for them; declare them with `WithVelocities`"
        )
        error(
            "The declared velocities of the entity on layer $(layer(b.meta)) do not give its change along a combination of the declared parameters: its control points move by up to $diff μm more or less than declared, of $change μm. Check the declarations, or pass `check=false`"
        )
    end
end

# The velocities of the pieces of each curvilinear entity's loops: for each piece, the pairs
# `j => d` of the parameters `j` that move it and the derivatives `d` of its data.
_curve_velocity_lists(base) = [
    isnothing(e.pieces) ? nothing :
    [[Pair{Int, Vector{Float64}}[] for _ in loop] for loop in e.pieces] for e in base
]

# Add the data derivatives `d` of parameter `j`; return whether any piece moves.
function _add_curve_velocities!(curves, d, j)
    moved = false
    for (i, di) in enumerate(d)
        isnothing(di) && continue
        for (l, loop) in enumerate(di), (q, dq) in enumerate(loop)
            any(!iszero, dq) || continue
            push!(curves[i][l][q], j => dq)
            moved = true
        end
    end
    return moved
end

# Sample the pieces of each curvilinear entity at fixed parameters, finely enough for their
# positions and velocities (`_sample_steps`), as the loops of the entity, and add the
# velocities of the samples to `entries`.
const CURVE_SAMPLE_ATOL = 1e-3 # μm
const CURVE_SAMPLE_RTOL = 1e-3

function _sample_curves!(base, curves, entries, np)
    vmax = zeros(np)
    for (i, e) in enumerate(base)
        if isnothing(e.pieces)
            for (rows, _, vals) in entries[i], (r, v) in zip(rows, vals)
                j = (r + 1) ÷ 2
                vmax[j] = max(vmax[j], abs(v))
            end
        else
            for (l, loop) in enumerate(curves[i]),
                (q, piece) in enumerate(loop),
                (j, d) in piece

                vmax[j] = max(vmax[j], _velocity_scale(e.pieces[l][q], d))
            end
        end
    end
    for (i, e) in enumerate(base)
        isnothing(e.pieces) && continue
        for (l, loop) in enumerate(e.pieces)
            xs, ys = Float64[], Float64[]
            rows, cols, vals = entries[i][l]
            for (q, piece) in enumerate(loop)
                dv = curves[i][l][q]
                m = _sample_steps(piece, dv, vmax, CURVE_SAMPLE_ATOL, CURVE_SAMPLE_RTOL)
                for s = 0:(m - 1)
                    t = s / m
                    x = _position(piece, t)
                    push!(xs, x[1])
                    push!(ys, x[2])
                    for (j, d) in dv, (c, vc) in enumerate(_velocity(piece, d, t))
                        iszero(vc) && continue
                        push!(rows, 2j - 2 + c)
                        push!(cols, length(xs))
                        push!(vals, vc)
                    end
                end
            end
            push!(e.loops, permutedims(hcat(xs, ys)))
        end
    end
end

# The nonzero velocities of each loop's vertices as they are found, one parameter at a time:
# rows, columns and values of `vel[i][l]`.
_velocity_entries(base) =
    [[(Int32[], Int32[], Float64[]) for _ in something(e.pieces, e.loops)] for e in base]

function _add_entries!(entries, v, j)
    for (i, loops) in enumerate(v), (l, loop) in enumerate(loops)
        rows, cols, vals = entries[i][l]
        for k in axes(loop, 2), c = 1:2
            iszero(loop[c, k]) && continue
            push!(rows, 2j - 2 + c)
            push!(cols, k)
            push!(vals, loop[c, k])
        end
    end
end

function _velocity_matrices(base, entries, np)
    # Curvilinear entities have their loops once sampled (`_sample_curves!`).
    return [
        [
            sparse(rows, cols, vals, 2np, size(e.loops[l], 2)) for
            (l, (rows, cols, vals)) in enumerate(entries[i])
        ] for (i, e) in enumerate(base)
    ]
end

# `p` with the parameters `names` as floating-point numbers.
_with_float(p::NamedTuple{ks}, names) where {ks} =
    NamedTuple{ks}(map(k -> k in names ? float(p[k]) : p[k], ks))

# `p` with parameter `k` set to `v` in the type of `p[k]`, so that `p` keeps its type: merging
# in a `NamedTuple` with a key known only at run time specializes for each key, at a cost that
# grows with the number of parameters.
function _with(p::NamedTuple{ks}, k, v) where {ks}
    i = findfirst(==(k), ks)
    return NamedTuple{ks}(Base.setindex(values(p), convert(typeof(p[i]), v), i))
end

# The step of a parameter, in the units of the parameter.
_parameter_step(p, h, _) = h
_parameter_step(p::Length, ::Nothing, _) = onenanometer(p)
_parameter_step(p::AbstractFloat, ::Nothing, _) = onenanometer(p)
function _parameter_step(p, ::Nothing, k)
    p isa Integer && throw(
        ArgumentError(
            "parameter :$k is an integer; design velocities need a continuous parameter"
        )
    )
    throw(
        ArgumentError(
            "parameter :$k is not a length; give its finite-difference step in `steps`"
        )
    )
end

# Velocities of length parameters are dimensionless, with steps converted to STP_UNIT.
_velocity_unit(::Length) = STP_UNIT
_velocity_unit(::Real) = NoUnits
_velocity_unit(p) = unit(p)

_parameter_float(δ::Real, ::typeof(NoUnits), _) = Float64(δ)
function _parameter_float(δ, u, k)
    try
        return Float64(ustrip(u, δ))
    catch e
        e isa Unitful.DimensionError || rethrow()
        throw(ArgumentError("parameter change for :$k must have units of $u, got $δ"))
    end
end

function _topology_error(k, msg)
    return error(
        "Cannot compute the design velocity of :$k: $msg between the layouts at p0 ± step. " *
        "The parameter must change the geometry continuously; a smaller step may help if " *
        "the change is due to discretization."
    )
end

# The velocities of the vertices of the polygons of `base`, and the derivatives of the data of
# the pieces of its curvilinear entities (nothing for the others), from the layouts `plus` and
# `minus` at p0 ± h. `δ` is the step's displacement for a length parameter (nothing for
# others), and `fine` the cache of `_shape_change`.
function _vertex_velocities(base, plus, minus, h, k, δ, fine)
    adaptive = Tuple{Int, Vector{Matrix{Float64}}, Vector{Matrix{Float64}}}[]
    (length(plus) == length(base) && length(minus) == length(base)) ||
        _topology_error(k, "the number of rendered entities changed")
    velocities = Vector{Vector{Matrix{Float64}}}(undef, length(base))
    curves = Vector{Union{Nothing, Vector{Vector{Vector{Float64}}}}}(nothing, length(base))
    dz = Vector{NTuple{2, Float64}}(undef, length(base))
    for (i, b) in enumerate(base)
        bp, bm = plus[i], minus[i]
        (
            bp.index == b.index &&
            bm.index == b.index &&
            bp.meta == b.meta &&
            bm.meta == b.meta
        ) || _topology_error(k, "the sequence of rendered entities changed")
        # The velocities in z of the entity's two planes; in-plane velocities are those of
        # its geometry, whatever its planes do.
        dz[i] =
            ((bp.z - bm.z) / (2h), ((bp.z + bp.thickness) - (bm.z + bm.thickness)) / (2h))
        if !isnothing(b.pieces)
            (
                !isnothing(bp.pieces) &&
                !isnothing(bm.pieces) &&
                _same_structure(b.pieces, bp.pieces) &&
                _same_structure(b.pieces, bm.pieces)
            ) || _topology_error(
                k,
                "the curves of an entity on layer $(layer(b.meta)) changed in number or kind"
            )
            curves[i] = [
                [_data_difference(pp, pm, pb) ./ (2h) for (pp, pm, pb) in zip(la, lb, l0)] for (la, lb, l0) in zip(bp.pieces, bm.pieces, b.pieces)
            ]
            velocities[i] = Matrix{Float64}[]
            continue
        end
        isnothing(bp.adaptive) == isnothing(b.adaptive) == isnothing(bm.adaptive) ||
            _topology_error(
                k,
                "whether an entity on layer $(layer(b.meta)) samples its curves by their shape changed"
            )
        lp = _align_loops(b.loops, bp.loops)
        lm = _align_loops(b.loops, bm.loops)
        if isnothing(lp) || isnothing(lm)
            isnothing(b.adaptive) || _adaptive_error(k, b)
            _topology_error(
                k,
                "the boundary of an entity on layer $(layer(b.meta)) changed its number of loops or vertices"
            )
        end
        velocities[i] = [(lp[l] .- lm[l]) ./ (2h) for l in eachindex(b.loops)]
        isnothing(b.adaptive) && continue
        _is_rigid(b.loops, velocities[i]) || _adaptive_error(k, b)
        push!(adaptive, (i, lp, lm))
    end
    _check_rigid_motions(base, plus, minus, adaptive, velocities, h, δ, k, fine)
    return velocities, curves, dz
end

_is_length_unit(u) = u == STP_UNIT || u == NoUnits # unitless parameters are in μm

# The tolerance of the rigidity check's sampling, relative to the step's displacement.
const RIGID_CHECK_RTOL = 1e-3

# Check that the entities with adaptive curves `adaptive`, `(i, lp, lm)` with the loops of
# entity `i` at p0 ± h matched to its vertices, move rigidly. `δ` is the step's displacement,
# or nothing for the largest of a vertex.
function _check_rigid_motions(base, plus, minus, adaptive, velocities, h, δ, k, fine)
    isempty(adaptive) && return nothing
    if isnothing(δ)
        vmax =
            maximum(v -> maximum(abs, v; init=0.0), Iterators.flatten(velocities); init=0.0)
        δ = iszero(vmax) ? 1e-3 : abs(h) * vmax # 1 nm if no vertex moves
    end
    for (i, lp, lm) in adaptive
        d = _shape_change(base[i], plus[i], minus[i], lp, lm, δ, fine, i)
        # The tolerance of `_is_rigid`, as a displacement over the step.
        vmax = maximum(v -> maximum(abs, v; init=0.0), velocities[i]; init=0.0)
        (isnothing(d) || d > 1e-4 * max(1.0, vmax) * abs(h)) && _adaptive_error(k, base[i])
    end
    return nothing
end

# The largest change of shape of `b`, an entity with adaptive curves, to `bp` and `bm` at
# p0 ± h, whose vertices match its own as `lp` and `lm`, or nothing if their structure
# changes. A sampling hides changes below its tolerance, so they are compared on samplings
# within `RIGID_CHECK_RTOL * δ`, those at p0 ± h pulled back by the rigid motion of the
# vertices. `fine` caches the sampling at p0, of entity `i`.
function _shape_change(b, bp, bm, lp, lm, δ, fine, i)
    (isnothing(bp.adaptive) || isnothing(bm.adaptive)) && return nothing
    # Entities with the same data render the same.
    _same_data(bp.adaptive.entity, b.adaptive.entity) &&
        _same_data(bm.adaptive.entity, b.adaptive.entity) &&
        return 0.0
    atol = _check_atol(b.adaptive, RIGID_CHECK_RTOL * δ)
    f0 = get!(() -> _adaptive_loops(b.adaptive, atol), fine, (i, atol))
    change = 0.0
    for (o, l) in ((bp, lp), (bm, lm))
        loops = _adaptive_loops(o.adaptive, atol)
        if l != b.loops
            θ, c0, c1 = _rigid_fit(b.loops, l)
            R = [cos(θ) sin(θ); -sin(θ) cos(θ)] # the rotation by -θ
            loops = [R * (x .- c1) .+ c0 for x in loops]
        end
        aligned = _align_loops(f0, loops)
        isnothing(aligned) && return nothing
        for (a, f) in zip(aligned, f0)
            change = max(change, maximum(abs, a .- f; init=0.0))
        end
    end
    return change
end

# The rotation θ and centroids c0 and c1 of the rigid motion x ↦ R(θ) (x - c0) + c1 that best
# maps the loops `a` to `b`, vertex by vertex.
function _rigid_fit(a, b)
    x, y = reduce(hcat, a), reduce(hcat, b)
    c0, c1 = sum(x, dims=2) ./ size(x, 2), sum(y, dims=2) ./ size(y, 2)
    dx, dy = x .- c0, y .- c1
    θ = atan(sum(dx[1, :] .* dy[2, :] .- dx[2, :] .* dy[1, :]), sum(dx .* dy))
    return θ, c0, c1
end

# The check's sampling tolerance in μm: `atol`, or the rendering's if finer.
_check_atol(a::_AdaptiveEntity, atol) =
    haskey(a.options, :atol) ? min(atol, _stp_float(a.options.atol)) : atol

# The loops of an entity with adaptive curves, sampled within `atol` μm.
_adaptive_loops(a::_AdaptiveEntity, atol) = _boundary_loops(
    a.entity;
    a.options...,
    atol=atol * DeviceLayout.onemicron(DeviceLayout.coordinatetype(a.entity))
)

# Whether `a` and `b` hold the same data to the bit, field by field and element by element,
# so that `to_polygons` samples them the same; false when that cannot be told.
_same_data(a, b, depth=0) = false
function _same_data(a::T, b::T, depth=0) where {T}
    a === b && return true
    (isbitstype(T) || a isa Union{Type, Module} || depth >= 8) && return false
    if a isa AbstractArray
        axes(a) == axes(b) || return false
        return all(eachindex(a)) do i
            return isassigned(a, i) == isassigned(b, i) &&
                   (!isassigned(a, i) || _same_data(a[i], b[i], depth + 1))
        end
    end
    n = fieldcount(T)
    n == 0 && return false
    return all(1:n) do i
        return isdefined(a, i) == isdefined(b, i) &&
               (!isdefined(a, i) || _same_data(getfield(a, i), getfield(b, i), depth + 1))
    end
end

function _adaptive_error(k, b)
    _devicelayout_type(b.type) && error(
        "Cannot compute the design velocity of :$k: it changes the shape of a curve on layer $(layer(b.meta)) that is not a line or an arc. Such curves, like B-splines, are discretized adaptively, so their vertices are not the same points of the curve at p0 ± step, and they may only move rigidly."
    )
    return error(
        "Cannot compute the design velocity of :$k: it changes the shape of an entity of type $(nameof(b.type)) on layer $(layer(b.meta)), from another package, whose curves are taken to be discretized adaptively, so that their vertices are not the same points of the curves at p0 ± step. If `to_polygons` samples its curves at values of their parameters that do not depend on the design, or it has none, declare it with a method of `SolidModels.has_adaptive_curves` that returns `false`; or render it as DeviceLayout's curvilinear entities, whose curves may change shape."
    )
end

# Whether the vertex velocities `vel` of the loops `loops` are a rigid motion: a translation
# and a rotation, fitted by least squares about the centroid. The tolerance is far above the
# differences' round-off and far below the residual of a change of shape.
function _is_rigid(loops, vel)
    x, v = reduce(hcat, loops), reduce(hcat, vel)
    dx = x .- sum(x, dims=2) ./ size(x, 2)
    dv = v .- sum(v, dims=2) ./ size(v, 2)
    den = sum(abs2, dx)
    ω = iszero(den) ? 0.0 : sum(dx[1, :] .* dv[2, :] .- dx[2, :] .* dv[1, :]) / den
    residual = dv .- ω .* [-dx[2:2, :]; dx[1:1, :]]
    return maximum(abs, residual; init=0.0) <= 1e-4 * max(1.0, maximum(abs, v; init=0.0))
end

# Reorder the loops of `other` and their vertices to match `base`, or return nothing. Each
# loop of `base` takes the loop of `other` that `_align_vertices` matches to it with the
# smallest largest vertex displacement, which must be less than a quarter of that of any
# other, so that loops with the same centroid, like those of a ring, are told apart.
function _align_loops(base, other)
    length(base) == length(other) || return nothing
    used = falses(length(other))
    centroids = map(_centroid, other)
    aligned = Vector{Matrix{Float64}}(undef, length(base))
    for (i, a) in enumerate(base)
        ca = _centroid(a)
        # A centroid moves by no more than the largest vertex displacement, so the loops are
        # tried by distance of their centroids, while they could compete with the best.
        dc = [
            (used[j] || size(b, 2) != size(a, 2)) ? Inf :
            sqrt(sum(abs2, centroids[j] - ca)) for (j, b) in enumerate(other)
        ]
        tried = falses(length(other))
        best, bestd, second = nothing, Inf, Inf
        while true
            j = argmin(j -> tried[j] ? Inf : dc[j], eachindex(dc))
            (tried[j] || isinf(dc[j]) || dc[j] >= 4 * bestd) && break
            tried[j] = true
            m = _align_vertices(a, other[j])
            isnothing(m) && continue
            idx, d = m
            if d < bestd
                best, bestd, second = (j, idx), d, bestd
            else
                second = min(second, d)
            end
        end
        (isnothing(best) || !(bestd < second / 4)) && return nothing
        j, idx = best
        used[j] = true
        aligned[i] = other[j][:, idx]
    end
    return aligned
end

_centroid(a) = SVector(sum(view(a, 1, :)), sum(view(a, 2, :))) / size(a, 2)

# The cyclic order (and direction) of the columns of `b` that matches `a`, and its largest
# vertex displacement, when it is unambiguous: that displacement is less than a quarter of
# that of any other of the orders near the nearest vertex.
function _align_vertices(a, b)
    n = size(a, 2)
    j0 = argmin(j -> hypot(b[1, j] - a[1, 1], b[2, j] - a[2, 1]), 1:n)
    best, bestd, second = (1, 0), Inf, Inf
    for dir in (1, -1), shift in unique(mod1.(j0 .+ (-2:2), n))
        d = 0.0
        for i = 1:n
            j = mod1(shift + dir * (i - 1), n)
            d = max(d, hypot(b[1, j] - a[1, i], b[2, j] - a[2, i]))
        end
        if d < bestd
            best, bestd, second = (dir, shift), d, bestd
        elseif d < second
            second = d
        end
    end
    bestd < second / 4 || return nothing
    dir, shift = best
    return [mod1(shift + dir * (i - 1), n) for i = 1:n], bestd
end

# Set the velocities of a parameter below round-off of the layout's coordinates to exactly
# zero, so that fixed geometry is exactly fixed: those of the vertices `vel` and of the curves'
# data `curves`, against the largest of either. Return whether anything moves.
function _snap_velocities!(vel, curves, base)
    vmax = 0.0
    for loops in vel, v in loops, j in axes(v, 2)
        vmax = max(vmax, hypot(v[1, j], v[2, j]))
    end
    for (i, di) in enumerate(curves)
        isnothing(di) && continue
        for (l, loop) in enumerate(di), (q, d) in enumerate(loop)
            vmax = max(vmax, _velocity_scale(base[i].pieces[l][q], d))
        end
    end
    iszero(vmax) && return false
    tol = 1e-6 * vmax
    for loops in vel, v in loops, j in axes(v, 2)
        hypot(v[1, j], v[2, j]) < tol && (v[:, j] .= 0.0)
    end
    for (i, di) in enumerate(curves)
        isnothing(di) && continue
        for (l, loop) in enumerate(di), (q, d) in enumerate(loop)
            _velocity_scale(base[i].pieces[l][q], d) < tol && fill!(d, 0.0)
        end
    end
    return true
end
