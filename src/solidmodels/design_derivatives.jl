######## Design velocities: boundary derivatives
#
# The velocities of the vertices of the prepared geometry with respect to each parameter,
# by central differences of the geometry at p0 ± h. The in-plane field and the profile
# depend only on these velocities, so other means of differentiation can replace this part.

import Unitful: NoUnits
import DeviceLayout: onenanometer
import SparseArrays: SparseMatrixCSC, SparseVector, sparse, nzrange, rowvals, nonzeros, nnz

# The prepared geometry at `p0`, the velocities of its vertices with respect to the
# parameters in `names`, and the units of the parameters. The velocities of loop `l` of
# entity `i` are the sparse `2np × n` matrix `vel[i][l]`: column `k` holds the velocity of
# vertex `k`, in rows `2j - 1` and `2j` for parameter `j`, so that they take memory for the
# vertices that each parameter moves only.
function _boundary_velocities(prepare, p0, names, steps)
    h = [_parameter_step(p0[k], get(steps, k, nothing), k) for k in names]
    units = Unitful.Units[_velocity_unit(p0[k]) for k in names]
    # The layout is built with parameters of one type, so that it is compiled once: those
    # differentiated as floating-point numbers, and each step in the type of its parameter.
    p = _with_float(p0, names)
    base = prepare(p)
    isempty(base) && error("the layout has no rendered entities")
    entries = _velocity_entries(base)
    for (j, k) in enumerate(names)
        plus, minus = _with(p, k, p[k] + h[j]), _with(p, k, p[k] - h[j])
        # The step taken, once rounded to the type of the parameter.
        hfloat = _parameter_float((plus[k] - minus[k]) / 2, units[j], k)
        v = _vertex_velocities(base, prepare(plus), prepare(minus), hfloat, k)
        _snap_velocities!(v) ||
            @warn "Parameter :$k does not move any rendered geometry; its design velocity is zero."
        _add_entries!(entries, v, j)
    end
    return base, _velocity_matrices(base, entries, length(names)), units
end

# The nonzero velocities of each loop's vertices as they are found, one parameter at a time:
# rows, columns and values of `vel[i][l]`.
_velocity_entries(base) = [[(Int32[], Int32[], Float64[]) for _ in e.loops] for e in base]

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

function _vertex_velocities(base, plus, minus, h, k)
    (length(plus) == length(base) && length(minus) == length(base)) ||
        _topology_error(k, "the number of rendered entities changed")
    velocities = Vector{Vector{Matrix{Float64}}}(undef, length(base))
    for (i, b) in enumerate(base)
        bp, bm = plus[i], minus[i]
        (
            bp.index == b.index &&
            bm.index == b.index &&
            bp.meta == b.meta &&
            bm.meta == b.meta
        ) || _topology_error(k, "the sequence of rendered entities changed")
        (
            bp.z == b.z &&
            bm.z == b.z &&
            bp.thickness == b.thickness &&
            bm.thickness == b.thickness
        ) || error(
            "Cannot compute the design velocity of :$k: it changes the z or thickness " *
            "of entities on layer $(layer(b.meta)), and only in-plane design velocities are supported"
        )
        lp = _align_loops(b.loops, bp.loops)
        lm = _align_loops(b.loops, bm.loops)
        if isnothing(lp) || isnothing(lm)
            b.adaptive && _adaptive_error(k, b)
            _topology_error(
                k,
                "the boundary of an entity on layer $(layer(b.meta)) changed its number of loops or vertices"
            )
        end
        velocities[i] = [(lp[l] .- lm[l]) ./ (2h) for l in eachindex(b.loops)]
        b.adaptive && !_is_rigid(b.loops, velocities[i]) && _adaptive_error(k, b)
    end
    return velocities
end

function _adaptive_error(k, b)
    _devicelayout_type(b.type) && error(
        "Cannot compute the design velocity of :$k: it changes the shape of a curve on layer $(layer(b.meta)) that is not a line or an arc. Such curves, like B-splines, are discretized adaptively, so their vertices are not the same points of the curve at p0 ± step, and they may only move rigidly."
    )
    return error(
        "Cannot compute the design velocity of :$k: it changes the shape of an entity of type $(nameof(b.type)) on layer $(layer(b.meta)), from another package, whose curves are taken to be discretized adaptively, so that their vertices are not the same points of the curves at p0 ± step. If `to_polygons` samples its curves at values of their parameters that do not depend on the design, or it has none, declare it with a method of `SolidModels.has_adaptive_curves` that returns `false`."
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

# Set velocities below round-off of the layout's coordinates to exactly zero, so that fixed
# geometry is exactly fixed. Return whether anything moves.
function _snap_velocities!(vel)
    vmax = 0.0
    for loops in vel, v in loops, j in axes(v, 2)
        vmax = max(vmax, hypot(v[1, j], v[2, j]))
    end
    iszero(vmax) && return false
    tol = 1e-6 * vmax
    for loops in vel, v in loops, j in axes(v, 2)
        hypot(v[1, j], v[2, j]) < tol && (v[:, j] .= 0.0)
    end
    return true
end
