######## Design velocities: exact velocities at points on the curves
#
# A point of a mesh on an exact curve of the geometry takes the velocity of the curve there,
# instead of the field's interpolation between the curve's samples, so that the boundary of
# the mesh moves with the curves exactly.

_dot(a::SVector{2}, b::SVector{2}) = a[1] * b[1] + a[2] * b[2]

function _bezier_second(c::AbstractVector{<:SVector{2}}, t)
    n = length(c) - 1
    n < 2 && return zero(SVector{2, Float64})
    b = _bernstein(n - 2, t)
    return n * (n - 1) * sum(b[i] * (c[i + 2] - 2c[i + 1] + c[i]) for i = 1:(n - 1))
end

# The parameter of the point of `p` nearest to `x`, and its distance: Newton's method for the
# zero of (C(t) - x) · C'(t), from the nearest of a few points of the curve, within [0, 1].
function _project(p::_BezierPiece, x::SVector{2, Float64})
    c = p.points
    ts = range(0.0, 1.0, length=2 * length(c) + 1)
    t = argmin(t -> sum(abs2, _bezier_point(c, t) - x), ts)
    for _ = 1:20
        r = _bezier_point(c, t) - x
        d1 = _bezier_tangent(c, t)
        f = _dot(r, d1)
        fp = _dot(d1, d1) + _dot(r, _bezier_second(c, t))
        fp > 0 || break
        tn = clamp(t - f / fp, 0.0, 1.0)
        done = abs(tn - t) < 1e-15
        t = tn
        done && break
    end
    return t, sqrt(sum(abs2, _bezier_point(c, t) - x))
end

# On an arc, the nearest point is along the ray from the center, or an end of the arc.
function _project(p::_ArcPiece, x::SVector{2, Float64})
    r = x - p.center
    φ = atan(r[2], r[1])
    # The parameter of the angle φ along the sweep, from the start, within one turn.
    t = mod((φ - p.start) * sign(p.sweep), 2π) / abs(p.sweep)
    if t > 1 # outside the arc: the nearer end
        t = sum(abs2, _position(p, 1.0) - x) < sum(abs2, _position(p, 0.0) - x) ? 1.0 : 0.0
    end
    return t, sqrt(sum(abs2, _position(p, t) - x))
end

# On an ellipse, Newton's method in its angle, from the nearest of 32 of its points.
function _project(p::_EllipsePiece, x::SVector{2, Float64})
    t = argmin(t -> sum(abs2, _position(p, t) - x), range(0.0, 1.0, length=33)[1:32])
    u, w = _unit(p.angle), _normal(p.angle)
    a, b = p.radii
    for _ = 1:30
        θ = 2π * t
        r = _position(p, t) - x
        d1 = 2π * (-a * sin(θ) * u + b * cos(θ) * w)
        d2 = (2π)^2 * (-a * cos(θ) * u - b * sin(θ) * w)
        f, fp = _dot(r, d1), _dot(d1, d1) + _dot(r, d2)
        fp > 0 || break
        tn = mod(t - f / fp, 1.0)
        done = abs(tn - t) < 1e-15
        t = tn
        done && break
    end
    return t, sqrt(sum(abs2, _position(p, t) - x))
end

# The bounding box of a piece, for the grid of a curve set.
_piece_box(p::_BezierPiece) = _hull_box(p.points)
function _piece_box(p::_ArcPiece)
    q = [_position(p, t) for t in range(0.0, 1.0, length=65)]
    x0, x1, y0, y1 = _hull_box(q)
    # The chords are within the sagitta of the arc for 64 steps.
    s = p.radius * (1 - cos(abs(p.sweep) / 128))
    return (x0 - s, x1 + s, y0 - s, y1 + s)
end
function _piece_box(p::_EllipsePiece)
    a = p.radii[1]
    return (p.center[1] - a, p.center[1] + a, p.center[2] - a, p.center[2] + a)
end

# The exact pieces of the curvilinear entities in a window, with the z extent of their
# entities and their places in their loops, for the velocities of points on them: a point
# within VELOCITY_MERGE_ATOL of one piece (or of two consecutive pieces of a loop, where they
# meet), at the z of its entity, and not near any other entity's edge, takes the velocity of
# the piece, instead of the field's interpolation between the samples of the curves.
struct _CurveSet
    pieces::Vector{_Piece}
    boxes::Vector{NTuple{4, Float64}} # the bounding box of each piece's control points
    entity::Vector{Int} # the entity of each piece, its loop, and its place in the loop
    loop::Vector{NTuple{2, Int}}
    place::Vector{NTuple{2, Int}} # (index, number of pieces in the loop)
    zrange::Vector{NTuple{2, Float64}}
    grid::_SegmentGrid # of the pieces' bounding boxes
    # The edges of the entities' loops (their sampled chords for curvilinear ones), by
    # entity, to tell points where entities touch, whose velocity is the field's.
    edges::Vector{NTuple{2, SVector{2, Float64}}}
    edge_entity::Vector{Int}
    edge_zrange::Vector{NTuple{2, Float64}}
    edge_grid::_SegmentGrid
end

# The exact pieces of the curvilinear entities of `base` that overlap the window `win`, in
# order: entity `i`, loop `l` and piece `q` for each.
_exact_pieces(base, win) = (
    (i, l, q) for
    (i, e) in enumerate(base) if !isnothing(e.pieces) && _bbox_overlaps(e.loops, win) for
    (l, loop) in enumerate(e.pieces) for q in eachindex(loop) if _exact(loop[q])
)

# The exact pieces of the curvilinear entities of `base` that overlap the window `win`.
function _curve_set(base, win)
    pieces, boxes = _Piece[], NTuple{4, Float64}[]
    entity, loops, place = Int[], NTuple{2, Int}[], NTuple{2, Int}[]
    zrange = NTuple{2, Float64}[]
    for (i, l, q) in _exact_pieces(base, win)
        e = base[i]
        zr = minmax(e.z, e.z + e.thickness)
        piece = e.pieces[l][q]
        begin
            push!(pieces, piece)
            push!(boxes, _piece_box(piece))
            push!(entity, i)
            push!(loops, (i, l))
            push!(place, (q, length(e.pieces[l])))
            push!(zrange, zr)
        end
    end
    edges, edge_entity = NTuple{2, SVector{2, Float64}}[], Int[]
    edge_zrange, edge_boxes = NTuple{2, Float64}[], NTuple{4, Float64}[]
    if !isempty(pieces)
        for (i, e) in enumerate(base)
            _bbox_overlaps(e.loops, win) || continue
            zr = minmax(e.z, e.z + e.thickness)
            for loop in e.loops, k in axes(loop, 2)
                k2 = mod1(k + 1, size(loop, 2))
                a, b = SVector(loop[1, k], loop[2, k]), SVector(loop[1, k2], loop[2, k2])
                push!(edges, (a, b))
                push!(edge_entity, i)
                push!(edge_zrange, zr)
                push!(edge_boxes, _hull_box((a, b)))
            end
        end
    end
    return _CurveSet(
        pieces,
        boxes,
        entity,
        loops,
        place,
        zrange,
        _box_grid(boxes, win),
        edges,
        edge_entity,
        edge_zrange,
        _box_grid(edge_boxes, win)
    )
end

function _hull_box(c)
    x0, x1 = extrema(q[1] for q in c)
    y0, y1 = extrema(q[2] for q in c)
    return (x0, x1, y0, y1)
end

# The distance within which a point is near another entity's edge: within the curves'
# sampling tolerance of their chords.
const _TOUCH_ATOL = 2 * CURVE_SAMPLE_ATOL

# A uniform grid over the window listing the boxes (xmin, xmax, ymin, ymax), widened by
# `_TOUCH_ATOL`, that overlap each cell.
function _box_grid(boxes, win)
    xmin, xmax, ymin, ymax = win
    nc = max(1, round(Int, sqrt(length(boxes))))
    grid = _SegmentGrid(
        (xmin, ymin),
        ((xmax - xmin) / nc, (ymax - ymin) / nc),
        Dict{NTuple{2, Int}, Vector{Int}}()
    )
    pad = _TOUCH_ATOL
    for (s, (x0, x1, y0, y1)) in enumerate(boxes)
        i0, j0 = _cellindex(grid, SVector(x0 - pad, y0 - pad))
        i1, j1 = _cellindex(grid, SVector(x1 + pad, y1 + pad))
        for cx = i0:i1, cy = j0:j1
            push!(get!(grid.cells, (cx, cy), Int[]), s)
        end
    end
    return grid
end

_in_range(z, (lo, hi)) = lo - VELOCITY_MERGE_ATOL <= z <= hi + VELOCITY_MERGE_ATOL
_in_box(x, y, (x0, x1, y0, y1), pad) =
    x0 - pad <= x <= x1 + pad && y0 - pad <= y <= y1 + pad

# The piece that the point (x, y, z) lies on and its parameter there, or (0, 0.0).
function _on_curve(cs::_CurveSet, x::Float64, y::Float64, z::Float64)
    isempty(cs.pieces) && return 0, 0.0
    X = SVector(x, y)
    best, tbest = 0, 0.0
    for c in get(cs.grid.cells, _cellindex(cs.grid, X), Int[])
        (_in_range(z, cs.zrange[c]) && _in_box(x, y, cs.boxes[c], VELOCITY_MERGE_ATOL)) ||
            continue
        t, d = _project(cs.pieces[c], X)
        d <= VELOCITY_MERGE_ATOL || continue
        if best == 0
            best, tbest = c, t
        elseif !_consecutive(cs, best, c)
            return 0, 0.0 # on two curves: where they cross, the field has the crossing
        end
    end
    best == 0 && return 0, 0.0
    # Near another entity's edge, entities touch, and the field keeps them so.
    for s in get(cs.edge_grid.cells, _cellindex(cs.edge_grid, X), Int[])
        (cs.edge_entity[s] == cs.entity[best] || !_in_range(z, cs.edge_zrange[s])) &&
            continue
        a, b = cs.edges[s]
        _distance_to_segment(X, a, b) <= _TOUCH_ATOL && return 0, 0.0
    end
    return best, tbest
end

_consecutive(cs, a, b) =
    cs.loop[a] == cs.loop[b] && (
        mod1(cs.place[a][1] + 1, cs.place[a][2]) == cs.place[b][1] ||
        mod1(cs.place[b][1] + 1, cs.place[b][2]) == cs.place[a][1]
    )

function _distance_to_segment(x, a, b)
    d = b - a
    L2 = _dot(d, d)
    t = iszero(L2) ? 0.0 : clamp(_dot(x - a, d) / L2, 0.0, 1.0)
    return sqrt(sum(abs2, a + t * d - x))
end

# The velocity at parameter `t` of piece `c`, for the data derivatives `d` of the pieces
# (piece => derivative), zero for a piece they do not move.
function _curve_velocity(cs::_CurveSet, d::Dict{Int, Vector{Float64}}, c, t)
    dc = get(d, c, nothing)
    isnothing(dc) && return SVector(0.0, 0.0)
    return _velocity(cs.pieces[c], dc, t)
end
