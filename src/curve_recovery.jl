# Provenance-based curve recovery.
# Included in Curvilinear — needs CurvilinearRegion, discretize_curve, and the Polygons clip functions.

using .Polygons: clipperize, ClippedPolygon, union2d, difference2d, intersect2d, xor2d
import Unitful: ustrip

# One discretized curve's footprint on the integer grid, paired with its source segment.
# The integer-grid coordinate type P matches whatever Polygons.clipperize(::Point{R}) produces.
struct ProvenanceRun{P}
    run::Vector{P}
    curve::Paths.Segment
end

# Returns (polys::Vector{Polygon{R}}, runs::Vector{ProvenanceRun}) for one operand.
# `R` is the promoted coordinate type clip will use; discretization uses clip's default atol.
function discretize_with_provenance(entities, ::Type{R}) where {R}
    polys = Polygon{R}[]
    runs = ProvenanceRun[]
    atol = DeviceLayout.onenanometer(R)
    for ent in entities
        _collect_provenance!(polys, runs, ent, R, atol)
    end
    return polys, runs
end

# CurvilinearPolygon: walk exactly like to_polygons(::CurvilinearPolygon), but also
# record each curve's full [start, interior…, end] run, snapped to the integer grid.
function _collect_provenance!(polys, runs, e::CurvilinearPolygon, ::Type{R}, atol) where {R}
    ec = convert(CurvilinearPolygon{R}, e)
    i = 1
    p = Point{R}[]
    for (csi, c) in zip(ec.curve_start_idx, ec.curves)
        append!(p, ec.p[i:csi])
        wrapped_end = mod1(csi + 1, length(ec.p))
        pp = DeviceLayout.discretize_curve(c, atol; rtol=nothing)
        run_pts = vcat([ec.p[csi]], pp[2:(end - 1)], [ec.p[wrapped_end]])
        push!(runs, ProvenanceRun(clipperize.(run_pts), c))
        append!(p, pp[2:(end - 1)])
        i = csi + 1
    end
    append!(p, ec.p[i:end])
    push!(polys, Polygon{R}(p))
    return nothing
end

# CurvilinearRegion: exterior + holes, each a CurvilinearPolygon. Holes are stored with
# clockwise winding (constructor-normalized), which is what positive-fill clipping expects,
# so they discretize as-is.
function _collect_provenance!(polys, runs, e::CurvilinearRegion, ::Type{R}, atol) where {R}
    _collect_provenance!(polys, runs, e.exterior, R, atol)
    for h in e.holes
        _collect_provenance!(polys, runs, h, R, atol)
    end
    return nothing
end

# Any other entity: no curves to recover; discretize to polygons.
function _collect_provenance!(polys, runs, e, ::Type{R}, atol) where {R}
    _maybe_warn_curve_loss(e)
    # Convert to polygons and append. to_polygons returns a polygon or array.
    poly_result = DeviceLayout.to_polygons(e)
    if poly_result isa Polygon
        push!(polys, convert(Polygon{R}, poly_result))
    else
        # It's a vector or other collection of polygons
        for poly in poly_result
            push!(polys, convert(Polygon{R}, poly))
        end
    end
    return nothing
end

# Where run points lie on the integer grid. `heads[key]` is the first of the run points at
# that grid point in `entries`, each entry (run index, position in run, next entry or 0). A
# grid point can hold several run points, such as the shared endpoint of two adjacent
# curves. Keyed by the raw integers, which hash much faster than unitful points. Entries are
# in run order, so point j of run ri is entry `offset[ri] + j`.
struct _RunPointIndex
    heads::Dict{Tuple{Int64, Int64}, Int}
    entries::Vector{Tuple{Int, Int, Int}}
    offset::Vector{Int}
end
_gridkey(q::Point) = (ustrip(q.x), ustrip(q.y))
function _run_point_index(runpts)
    heads = Dict{Tuple{Int64, Int64}, Int}()
    sizehint!(heads, sum(length, runpts; init=0))
    entries = Tuple{Int, Int, Int}[]
    offset = Int[]
    for (ri, run_points) in enumerate(runpts)
        push!(offset, length(entries))
        for (j, q) in enumerate(run_points)
            k = _gridkey(q)
            push!(entries, (ri, j, get(heads, k, 0)))
            heads[k] = length(entries)
        end
    end
    return _RunPointIndex(heads, entries, offset)
end

# A stretch of an output contour that follows a run point by point: contour vertices start,
# start+1, …, start+len-1 (cyclic) are run points lo, lo+1, …, hi, or hi, hi-1, …, lo when
# `reversed` (as on a hole contour, whose winding is opposite to the input's).
const _Span = @NamedTuple{start::Int, len::Int, reversed::Bool, lo::Int, hi::Int}

# The longest span through contour vertex i, given that it equals point j of `run_points`,
# or `nothing` if no neighbor continues the run (a span needs two points, one chord).
# Comparison is exact equality on the integer grid, as for the whole-curve case: a cut
# changes which points survive, never their coordinates.
function _grow_span(snapped, run_points, i, j)
    n, m = length(snapped), length(run_points)
    best = nothing
    for reversed in (false, true)
        d = reversed ? -1 : 1
        f = 0
        while f + 1 < n &&
                  1 <= j + d * (f + 1) <= m &&
                  snapped[mod1(i + f + 1, n)] == run_points[j + d * (f + 1)]
            f += 1
        end
        b = 0
        while f + b + 1 < n &&
                  1 <= j - d * (b + 1) <= m &&
                  snapped[mod1(i - b - 1, n)] == run_points[j - d * (b + 1)]
            b += 1
        end
        len = f + b + 1
        (len >= 2 && (isnothing(best) || len > best.len)) || continue
        lo, hi = reversed ? (j - f, j + b) : (j - b, j + f)
        best = (start=mod1(i - b, n), len=len, reversed=reversed, lo=lo, hi=hi)
    end
    return best
end

# Every span of every run on contour `ci`, as (run index, span), given the runs' points
# `runpts` and their `_run_point_index`. Each contour vertex is looked up once, so this is
# linear in the contour's length rather than in the number of runs times their lengths.
# `seen[e] == ci` marks run points already in a span on this contour; `seen` is shared by
# all contours, so it is allocated once.
function _find_spans(
    snapped,
    runpts,
    index::_RunPointIndex,
    seen=zeros(Int, length(index.entries)),
    ci=1
)
    spans = Tuple{Int, _Span}[]
    for i in eachindex(snapped)
        e = get(index.heads, _gridkey(snapped[i]), 0)
        while e != 0
            ri, j, next = index.entries[e]
            if seen[e] != ci
                sp = _grow_span(snapped, runpts[ri], i, j)
                if !isnothing(sp)
                    seen[index.offset[ri] .+ ((sp.lo):(sp.hi))] .= ci
                    push!(spans, (ri, sp))
                end
            end
            e = next
        end
    end
    return spans
end

# Curve recovery tracks a cut curve's pieces by their discretization parameters. A segment's
# point at normalized parameter `t` ∈ [0, 1] is mapped the way `discretize_curve` maps its grid
# (render/discretization.jl): generic segments by (base) arclength t × pathlength, BSplines
# and their offsets by the spline's own parameter. `_trim_curve` cuts pieces at the same
# parameters. `_run_grid` checks these maps against `discretize_curve`, so a segment type that
# it samples some other way stays polyline when cut, rather than being cut in the wrong place.
# A cut segment type must also have a `Paths._split` method, which `_trim_curve` uses.
_grid_point(c::Paths.Segment, t) = c(t * pathlength(c))
_grid_point(c::Paths.BSpline, t) = c.r(t)
_grid_point(c::Paths.ConstantOffset{T, <:Paths.BSpline{T}}, t) where {T} =
    DeviceLayout._offset_bspline_point(c, t)
_grid_point(c::Paths.GeneralOffset{T, <:Paths.BSpline{T}}, t) where {T} =
    DeviceLayout._offset_bspline_point(c, t)

const _BSplineCurve{T} = Union{
    Paths.BSpline{T},
    Paths.ConstantOffset{T, <:Paths.BSpline{T}},
    Paths.GeneralOffset{T, <:Paths.BSpline{T}}
}

# The discretization parameters of curve `c`, whose discretization has `n` points. Turns and
# their constant offsets are sampled uniformly in angle by `circular_arc`.
_discretization_params(c::Paths.Segment, n, atol) =
    DeviceLayout.discretization_grid(c, atol; rtol=nothing)
# A spline takes its points from `Paths.forward_spline`, as `discretize_curve` does.
function _discretization_params(c::_BSplineCurve, n, atol)
    forward, flipped = Paths.forward_spline(c)
    ts = DeviceLayout.discretization_grid(forward, atol; rtol=nothing)
    return flipped ? 1 .- reverse!(ts) : ts
end
_discretization_params(
    ::Union{Paths.Turn{T}, Paths.ConstantOffset{T, Paths.Turn{T}}},
    n,
    atol
) where {T} = range(0.0, 1.0, length=n)

# The discretization parameter of each point of run `pr`, or `nothing` if the parameters
# don't reproduce `discretize_curve`'s points within `dup_atol`.
function _run_grid(pr::ProvenanceRun, ::Type{T}, dup_atol) where {T}
    atol = DeviceLayout.onenanometer(T)
    points = DeviceLayout.discretize_curve(pr.curve, atol; rtol=nothing)
    length(points) == length(pr.run) || return nothing
    ts = collect(Float64, _discretization_params(pr.curve, length(points), atol))
    length(ts) == length(points) || return nothing
    all(
        j -> isapprox(_grid_point(pr.curve, ts[j]), points[j]; atol=dup_atol),
        eachindex(ts)
    ) || return nothing
    return ts
end

# The piece of `c` between grid parameters t_lo and t_hi. A side with `trim_*` false keeps the
# curve's own endpoint, so a piece that reaches it doesn't split off a zero-length end.
# Generic segments are split at arclength with the `split` family: closed form for a Turn,
# offset and compound segments recurse. The second split is clamped to the remaining length,
# which is computed anew and can come out a rounding error short of x_hi - x_lo.
function _trim_curve(c::Paths.Segment, t_lo, t_hi, trim_lo::Bool, trim_hi::Bool)
    x_lo, x_hi = t_lo * pathlength(c), t_hi * pathlength(c)
    seg = c
    if trim_lo
        seg = Paths.split(seg, x_lo)[2]
        x_hi -= x_lo
    end
    trim_hi && (seg = Paths.split(seg, min(x_hi, pathlength(seg)))[1])
    return seg
end

_trim_curve(c::Paths.BSpline, t_lo, t_hi, trim_lo::Bool, trim_hi::Bool) =
    _trim_bspline(c, t_lo, t_hi, trim_lo, trim_hi)

# Offsets of BSplines are trimmed in the spline's parameter, in one step, so the piece ends at
# the curve's points at t_lo and t_hi to rounding error. Two splits at arclength would put the
# second end off by the error of the first piece's arclength table, which on a spline a
# millimeter long exceeds the CurvilinearPolygon endpoint tolerance.
_trim_curve(
    c::Paths.ConstantOffset{T, <:Paths.BSpline{T}},
    t_lo,
    t_hi,
    trim_lo::Bool,
    trim_hi::Bool
) where {T} = Paths.offset(_trim_bspline(c.seg, t_lo, t_hi, trim_lo, trim_hi), c.offset)
function _trim_curve(
    c::Paths.GeneralOffset{T, <:Paths.BSpline{T}},
    t_lo,
    t_hi,
    trim_lo::Bool,
    trim_hi::Bool
) where {T}
    x_lo = trim_lo ? Paths.t_to_arclength(c.seg, t_lo) : zero(T)
    piece = _trim_bspline(c.seg, t_lo, t_hi, trim_lo, trim_hi)
    return Paths.offset(piece, s -> c.offset(s + x_lo))
end

# The piece of BSpline `b` between parameters t_lo and t_hi, reparameterized to [0, 1] as
# `Paths.split` reparameterizes each half.
function _trim_bspline(b::Paths.BSpline, t_lo, t_hi, trim_lo::Bool, trim_hi::Bool)
    tmin, tmax = b.r.ranges[1][1], b.r.ranges[1][end]
    width = t_hi - t_lo
    r = Paths.Interpolations.scale(
        b.r.itp,
        range((tmin - t_lo) / width, stop=(tmax - t_lo) / width, length=length(b.p))
    )
    direction_at(t) = (g = Paths.Interpolations.gradient(b.r, t)[1]; atan(g.y, g.x))
    p0, α0 = trim_lo ? (b.r(t_lo), direction_at(t_lo)) : (Paths.p0(b), Paths.α0(b))
    p1, α1 = trim_hi ? (b.r(t_hi), direction_at(t_hi)) : (Paths.p1(b), Paths.α1(b))
    return Paths.BSpline(copy(b.p), b.t0, b.t1, r, p0, p1, α0, α1)
end

# Where contour vertex `x` projects onto the chord from run point `a` to run point `b`, as a
# fraction of the chord, and its distance from the chord's line, both in grid units. Computed
# on differences, which are exact in Float64 at any layout size.
function _chord_projection(x, a, b)
    f(v) = Float64(ustrip(v))
    abx, aby = f(b.x - a.x), f(b.y - a.y)
    axx, axy = f(x.x - a.x), f(x.y - a.y)
    l2 = abx^2 + aby^2
    return (axx * abx + axy * aby) / l2, abs(abx * axy - aby * axx) / sqrt(l2)
end

# Whether contour vertex `x` lies on the chord from run point `a` to run point `b`, strictly
# between them: a vertex the operation created where another edge crosses that chord. Such a
# vertex is the crossing point rounded to the integer grid, so it is within one grid unit of
# the chord's line.
function _on_chord(x, a, b)
    fraction, distance = _chord_projection(x, a, b)
    return 0 < fraction < 1 && distance <= 1
end

# The parameters (ta, tb) in the intervals `ia` and `ib` where curves `fa` and `fb` (functions
# from parameter to point) cross, by Newton's method from (ta, tb), or `nothing` if they
# don't cross there within `tol` (as when they're tangent, or cross just outside an
# interval). Newton runs a fixed number of steps rather than stopping at `tol`: within one
# chord the curves are nearly straight, so it reaches rounding error in a few.
function _crossing(fa, ia, ta, fb, ib, tb, tol)
    # Forward difference, or backward at the end of the interval, since BSplines aren't
    # defined past their parameter range.
    function slope(f, (t0, t1), t)
        h = 1e-6 * (t1 - t0)
        t + h > t1 && (h = -h)
        return (f(t + h) - f(t)) / h
    end
    for _ = 1:8
        r = fa(ta) - fb(tb)
        iszero(r) && break
        da, db = slope(fa, ia, ta), slope(fb, ib, tb)
        # Solve da Δa - db Δb = -r.
        D = db.x * da.y - da.x * db.y
        iszero(D) && return nothing
        ta += (r.x * db.y - db.x * r.y) / D
        tb += (da.y * r.x - da.x * r.y) / D
        (ia[1] <= ta <= ia[2] && ib[1] <= tb <= ib[2]) || return nothing
    end
    return norm(fa(ta) - fb(tb)) <= tol ? (ta, tb) : nothing
end

# Whether a curve anchored at `a` and `b`, between contour neighbors `before` and `after`,
# survives the CurvilinearPolygon constructor. The constructor deletes a vertex within `atol`
# of the next one, together with any curve anchored there (curvilinear.jl), which would
# silently discard the recovered piece, e.g. when a cut lands a sub-tolerance distance from
# the piece's end.
_sliver_free(before, a, b, after, atol) =
    !isapprox(before, a; atol=atol) &&
    !isapprox(b, after; atol=atol) &&
    !isapprox(a, b; atol=atol)

# Contour vertices taken by accepted curves: `inner` marks the vertices a curve replaces,
# `ends` its two anchors. Adjacent curves share an anchor (a closed loop of two curves shares
# both), but nothing else: the reduced-point build can drop a vertex for only one curve.
function _conflicts(inner, ends, s, len)
    n = length(inner)
    (inner[s] || inner[mod1(s + len - 1, n)]) && return true
    return any(k -> (i = mod1(s + k, n); inner[i] || ends[i]), 1:(len - 2))
end
function _claim!(inner, ends, s, len)
    n = length(inner)
    ends[s] = ends[mod1(s + len - 1, n)] = true
    for k = 1:(len - 2)
        inner[mod1(s + k, n)] = true
    end
    return nothing
end

# A curve placed on a contour: it replaces contour vertices start … start+len-1 (cyclic),
# whose two ends are its anchors. (A struct rather than a tuple: converting a tuple to one
# with an abstract `Segment` field is slow.)
struct _Placed
    start::Int
    len::Int
    seg::Paths.Segment
end

# One output contour during recovery: its vertices, also on the integer grid, the spans of
# runs found on it as (run index, span), and the curves placed on it. `inner` and `ends` mark
# the vertices placed curves take (see `_conflicts`), `moved` holds the vertices moved onto
# the end of a piece, and `dropped` marks the vertices inside placed curves, which
# `_build_cpoly` drops.
struct _Contour{T, P}
    points::Vector{Point{T}}
    snapped::Vector{P}
    spans::Vector{Tuple{Int, _Span}}
    placed::Vector{_Placed}
    moved::Dict{Int, Point{T}}
    inner::BitVector
    ends::BitVector
    dropped::BitVector
end
function _Contour(points::Vector{Point{T}}, snapped, spans) where {T}
    n = length(points)
    return _Contour(
        points,
        snapped,
        spans,
        _Placed[],
        Dict{Int, Point{T}}(),
        falses(n),
        falses(n),
        falses(n)
    )
end

# Records a placed curve, and marks the vertices inside it, which the contour as built leaves
# out.
function _place!(contour::_Contour, c::_Placed)
    push!(contour.placed, c)
    n = length(contour.dropped)
    for k = 1:(c.len - 2)
        contour.dropped[mod1(c.start + k, n)] = true
    end
    return nothing
end

# A piece of run `run` found on contour `contour`, before it is trimmed. `twins` are the
# runs with the same span (copies of the curve), which the piece recovers too.
struct _Piece
    contour::Int
    run::Int
    span::_Span
    twins::Vector{Int}
end

# A piece end's claim on the contour vertex just past it, a cut vertex on the chord from
# run point `chord` to `chord + 1`. `dir` is +1 if the vertex follows the piece on the
# contour and -1 if it precedes it.
struct _Claim
    piece::Int
    side::Symbol     # :lo or :hi, the end of the piece in run order
    chord::Int
    dir::Int
end

# The regions of a PolyNode tree as (outer contour, holes), in the order they're built: a
# region, then the regions inside each of its holes.
function _regions(tree::N) where {N}
    regions = Tuple{N, Vector{N}}[]
    function visit(node)
        push!(regions, (node, node.children))
        for child in node.children, grandchild in child.children
            visit(grandchild)
        end
    end
    foreach(visit, tree.children)
    return regions
end

# Walk a ClippedPolygon's PolyNode tree, substituting known curves back into each contour
# wherever a ProvenanceRun's discretized integer-grid point-run survived a boolean op intact,
# and with `partial=true`, the pieces of curves the operation cut. Returns
# Vector{CurvilinearRegion{T}}: one region per outer contour (its direct children are holes;
# grandchildren start new regions), mirroring to_primitives(::SolidModel, ::ClippedPolygon).
#
# Whole curves are placed first, over all contours; each run is placed whole at most once.
# Then pieces (`_choose_pieces!`), which extend to the vertices where the operation cut them
# (`_cut_claims`, `_cut_reach`).
#
# `report`, if given, collects (status::Symbol, curve, contour_index) tuples with
# status ∈ (:recovered, :partial, :clipped), one :partial tuple per piece. :clipped runs
# (no part recovered) carry contour_index 0.
function substitute_curves(
    clipped::ClippedPolygon{T},
    runs;
    report=nothing,
    partial=true
) where {T}
    regions = _regions(clipped.tree)
    # The comprehension narrows to the runs' concrete point type, for the loops below.
    runpts = [pr.run for pr in runs]
    index = _run_point_index(runpts)
    seen = zeros(Int, length(index.entries))
    # Contours numbered in build order: each region's outer contour, then its holes.
    nodes = [node for (outer, holes) in regions for node in (outer, holes...)]
    contours = map(enumerate(nodes)) do (ci, node)
        points = collect(node.contour)
        snapped = clipperize.(points)
        return _Contour(points, snapped, _find_spans(snapped, runpts, index, seen, ci))
    end

    used = falses(length(runs))
    first_entry = isnothing(report) ? 1 : length(report) + 1
    _place_whole_curves!(contours, runs, used, report)
    partial_hit = falses(length(runs))
    partial && _place_pieces!(contours, runs, used, partial_hit, report, T)

    out = CurvilinearRegion{T}[]
    # The constructor merges vertices within `_endpoint_atol`, so a sliver of the clipped
    # result narrower than that can come back as a loop of two points, or of none, and no
    # curve, which bounds no area (OpenCASCADE can't make a wire of it). Such a loop is left
    # out, and a region with it as its exterior, so the report's contour indices are
    # renumbered.
    renumber = zeros(Int, length(contours))
    ci, kept = 1, 0
    for (_, holes) in regions
        # Clipper hole contours come out clockwise, already matching the constructor's
        # hole-winding convention, so they are used as-is.
        cpolys =
            CurvilinearPolygon{T}[_build_cpoly(contours[k]) for k = ci:(ci + length(holes))]
        if _bounds_area(cpolys[1])
            renumber[ci] = (kept += 1)
            keep = filter(k -> _bounds_area(cpolys[k]), 2:length(cpolys))
            for k in keep
                renumber[ci + k - 1] = (kept += 1)
            end
            push!(out, CurvilinearRegion{T}(cpolys[1], cpolys[keep]))
        end
        ci += length(holes) + 1
    end
    if !isnothing(report)
        for i = first_entry:length(report)
            status, curve, k = report[i]
            report[i] = (status, curve, renumber[k])
        end
        for (ri, pr) in enumerate(runs)
            used[ri] || partial_hit[ri] || push!(report, (:clipped, pr.curve, 0))
        end
    end
    return out
end

_bounds_area(cp::CurvilinearPolygon) = length(cp.p) >= 3 || !isempty(cp.curves)

# Place each run whose whole discretization survived on some contour, at most once. Runs go
# in run order, as do their reports. Identical runs (a curve unioned with a copy of itself)
# cover the same span, and the last of them is placed there.
function _place_whole_curves!(contours, runs, used, report)
    for (ci, contour) in enumerate(contours)
        placed_at = Dict{Tuple{Int, Int}, Int}()    # (start, len) => index in contour.placed
        for (ri, span) in sort(contour.spans; by=first)
            pr = runs[ri]
            (used[ri] || span.len < length(pr.run)) && continue
            # Segments stored in a CurvilinearPolygon must support `reverse` — the
            # constructor's negative-index normalization imposes the same requirement.
            placed =
                _Placed(span.start, span.len, span.reversed ? reverse(pr.curve) : pr.curve)
            k = get(placed_at, (span.start, span.len), 0)
            if k == 0
                _conflicts(contour.inner, contour.ends, span.start, span.len) && continue
                _claim!(contour.inner, contour.ends, span.start, span.len)
                _place!(contour, placed)
                placed_at[(span.start, span.len)] = length(contour.placed)
            else
                contour.placed[k] = placed
            end
            used[ri] = true
            !isnothing(report) && push!(report, (:recovered, pr.curve, ci))
        end
    end
    return nothing
end

# The partial pass of `substitute_curves`: place the pieces of the runs not placed whole.
function _place_pieces!(contours, runs, used, partial_hit, report, ::Type{T}) where {T}
    dup_atol = _endpoint_atol(T)
    grids = Dict{Int, Union{Nothing, Vector{Float64}}}()
    pieces = _choose_pieces!(contours, runs, used, grids, dup_atol, T)
    claims = _cut_claims(contours, runs, pieces)
    reach = _cut_reach(contours, runs, grids, pieces, claims, dup_atol)
    # Places piece `k`, extended to its cut at `lo` and `hi` where they aren't `nothing`, and
    # reports it and its twins. Returns whether it was placed.
    function try_place!(k, lo, hi)
        piece = pieces[k]
        _place_piece!(
            contours[piece.contour],
            runs[piece.run],
            grids[piece.run],
            piece.span,
            lo,
            hi,
            dup_atol
        ) || return false
        for ri in (piece.run, piece.twins...)
            partial_hit[ri] = true
            !isnothing(report) && push!(report, (:partial, runs[ri].curve, piece.contour))
        end
        return true
    end
    # A piece tried before the other piece at its cut can see that piece's point beside the
    # cut vertex as a sliver neighbor, which the other piece then takes inside it (see
    # `_place_piece!`). So the pieces left over are tried again until a round places none.
    pending = collect(eachindex(pieces))
    while !isempty(pending)
        left = filter(pending) do k
            return !try_place!(k, get(reach, (k, :lo), nothing), get(reach, (k, :hi), nothing))
        end
        length(left) == length(pending) && break
        pending = left
    end
    # Extended to its cut, a piece can end within `dup_atol` of the next vertex, as where two
    # curves touch, or leave a loop that bounds no area. Such a piece ends at its last
    # surviving point instead.
    for k in pending
        (haskey(reach, (k, :lo)) || haskey(reach, (k, :hi))) &&
            try_place!(k, nothing, nothing)
    end
    return nothing
end

# The pieces to place, longest first, so that a conflict keeps the one that recovers the most
# curve. The pieces of one run share at most an end point (where a cut passes through one of
# its discretization points), so a curve cut into pieces on one contour or several recovers
# each of them. Claims their contour vertices, and fills `grids` for their runs.
function _choose_pieces!(contours, runs, used, grids, dup_atol, ::Type{T}) where {T}
    pieces = _Piece[]
    taken = [UnitRange{Int}[] for _ in runs]       # stretches of each run already chosen
    for (ci, contour) in enumerate(contours)
        candidates = filter(contour.spans) do (ri, span)
            return !used[ri] && span.len < length(runs[ri].run)
        end
        sort!(candidates; by=((ri, span),) -> (-span.len, ri, span.start))
        # Identical runs (a curve and its copy) give twin spans. A two-point span has no
        # interior for `_conflicts` to see, so its twin is skipped here, and recorded with
        # the chosen piece; otherwise both would claim the cut vertices at its ends.
        chosen = Dict{Tuple{Int, Int}, Int}()     # (start, len) => index in `pieces`
        for (ri, span) in candidates
            stretch = (span.lo):(span.hi)
            k = get(chosen, (span.start, span.len), 0)
            if k != 0
                push!(pieces[k].twins, ri)
                continue
            end
            any(r -> length(intersect(r, stretch)) > 1, taken[ri]) && continue
            _conflicts(contour.inner, contour.ends, span.start, span.len) && continue
            grid = get!(() -> _run_grid(runs[ri], T, dup_atol), grids, ri)
            isnothing(grid) && continue
            _claim!(contour.inner, contour.ends, span.start, span.len)
            push!(taken[ri], stretch)
            push!(pieces, _Piece(ci, ri, span, Int[]))
            chosen[(span.start, span.len)] = length(pieces)
        end
    end
    return pieces
end

# The contour vertices just past each end of a span, as (lo side, hi side) in run order.
function _neighbors(n, span::_Span)
    before, after = mod1(span.start - 1, n), mod1(span.start + span.len, n)
    return span.reversed ? (after, before) : (before, after)
end

# The cut vertices that piece ends claim, by (contour, vertex). A piece end claims the contour
# vertex just past it when that vertex is no run's point and lies on the cut chord, the one
# between the piece's last point and the next point of the run.
function _cut_claims(contours, runs, pieces)
    covered = map(contours) do contour
        isrun = falses(length(contour.points))
        for (_, span) in contour.spans, k = 0:(span.len - 1)
            isrun[mod1(span.start + k, length(isrun))] = true
        end
        return isrun
    end
    claims = Dict{Tuple{Int, Int}, Vector{_Claim}}()
    for (k, piece) in enumerate(pieces)
        ci, span = piece.contour, piece.span
        contour, run_points = contours[ci], runs[piece.run].run
        vertex_lo, vertex_hi = _neighbors(length(contour.points), span)
        for (side, vertex, chord) in
            ((:lo, vertex_lo, span.lo - 1), (:hi, vertex_hi, span.hi))
            1 <= chord < length(run_points) || continue
            covered[ci][vertex] && continue
            # A piece covering all but one vertex of its contour sees that vertex at both ends.
            side === :hi && vertex == vertex_lo && haskey(claims, (ci, vertex)) && continue
            _on_chord(contour.snapped[vertex], run_points[chord], run_points[chord + 1]) ||
                continue
            dir = (side === :hi) == span.reversed ? -1 : 1
            push!(get!(Vector{_Claim}, claims, (ci, vertex)), _Claim(k, side, chord, dir))
        end
    end
    return claims
end

# The grid parameter each claiming piece end extends to: where its curve crosses the other
# edge at the cut vertex. That edge is the other claimant's curve, where two cut curves meet,
# or else the straight edge to the vertex beyond. Where no crossing is found, the end stays
# at its last surviving point, and so does the vertex, which keeps a straight cutting edge
# exact.
function _cut_reach(contours, runs, grids, pieces, claims, dup_atol)
    reach = Dict{Tuple{Int, Symbol}, Float64}()
    for ((ci, vertex), claimants) in claims
        contour = contours[ci]
        x = contour.points[vertex]
        first_claim = first(claimants)
        fa, ia, ta = _curve_near(runs, grids, pieces, first_claim, contour.snapped[vertex])
        if length(claimants) == 2
            fb, ib, tb =
                _curve_near(runs, grids, pieces, last(claimants), contour.snapped[vertex])
        else
            y = contour.points[mod1(vertex + first_claim.dir, length(contour.points))]
            fb, ib, tb = (t -> y + t * (x - y)), (0.0, 2.0), 1.0
        end
        crossing = _crossing(fa, ia, ta, fb, ib, tb, 1e-1 * dup_atol)
        isnothing(crossing) && continue
        reach[(first_claim.piece, first_claim.side)] = crossing[1]
        if length(claimants) == 2
            reach[(last(claimants).piece, last(claimants).side)] = crossing[2]
        end
    end
    return reach
end

# The curve of a claim, as a function of grid parameter, the range of the parameter where it
# may cross the other edge, and where to start looking: the parameter at the cut vertex's
# projection on the cut chord. The curves deviate from their chords, so near a discretization
# point the curves can cross on a chord next to the cut one. (A piece has at least two points,
# so the range stays within the piece's other end.)
function _curve_near(runs, grids, pieces, claim::_Claim, snapped_vertex)
    ri = pieces[claim.piece].run
    pr, grid, k = runs[ri], grids[ri], claim.chord
    fraction, _ = _chord_projection(snapped_vertex, pr.run[k], pr.run[k + 1])
    start = grid[k] + fraction * (grid[k + 1] - grid[k])
    return (t -> _grid_point(pr.curve, t)),
    (grid[max(k - 1, 1)], grid[min(k + 2, end)]),
    start
end

# Place a piece of run `pr` on `contour`, trimmed to its span or, at an end with a `reach_*`
# parameter, extended to that parameter, with the cut vertex past that end moved onto the
# piece's end. Returns whether it was placed.
function _place_piece!(
    contour::_Contour{T},
    pr::ProvenanceRun,
    grid,
    span::_Span,
    reach_lo,
    reach_hi,
    dup_atol
) where {T}
    n = length(contour.points)
    t_lo, t_hi = something(reach_lo, grid[span.lo]), something(reach_hi, grid[span.hi])
    # Both ends of a two-point piece can move inside it, toward each other.
    t_lo < t_hi || return false
    seg = _trim_curve(pr.curve, t_lo, t_hi, span.lo > 1, span.hi < length(pr.run))
    # Each extended end adds its cut vertex to the span. In contour order, the span starts
    # at its lo end unless it is reversed.
    vertex_lo, vertex_hi = _neighbors(n, span)
    on_piece = Dict{Int, Point{T}}()
    isnothing(reach_lo) || (on_piece[vertex_lo] = Paths.p0(seg))
    isnothing(reach_hi) || (on_piece[vertex_hi] = Paths.p1(seg))
    start =
        isnothing(span.reversed ? reach_hi : reach_lo) ? span.start :
        mod1(span.start - 1, n)
    len = span.len + length(on_piece)
    stop = mod1(start + len - 1, n)
    # Where each vertex ends up: a cut vertex that another piece moved first stays there.
    vertex_position(i) = get(contour.moved, i, get(on_piece, i, contour.points[i]))
    # The anchors' neighbors in the built contour leave out the vertices inside curves
    # already placed. Where a cut passes through a discretization point of the other curve
    # at the cut, that curve's piece reaches the cut vertex, and the point it passes on the
    # way, within the duplicate tolerance of the vertex, is inside it.
    before, after = _built_neighbors(contour, start, stop)
    _sliver_free(
        vertex_position(before),
        vertex_position(start),
        vertex_position(stop),
        vertex_position(after),
        dup_atol
    ) || return false
    placed = span.reversed ? reverse(seg) : seg
    # `to_polygons` requires the ends of each curve's discretization to be on its vertices
    # within `dup_atol`. A piece whose ends can't meet them stays polyline.
    (
        isapprox(_grid_point(placed, 0.0), vertex_position(start); atol=dup_atol) &&
        isapprox(_grid_point(placed, 1.0), vertex_position(stop); atol=dup_atol)
    ) || return false
    # A contour left with two vertices bounds an area only if one of its curves discretizes
    # to more than its ends; otherwise `to_polygons` would make it a two-point polygon.
    n - count(contour.dropped) - (len - 2) >= 3 ||
        _bulges(placed, T) ||
        any(c -> _bulges(c.seg, T), contour.placed) ||
        return false
    for (i, p) in on_piece
        get!(contour.moved, i, p)
    end
    _place!(contour, _Placed(start, len, placed))
    return true
end

function _bulges(seg, ::Type{T}) where {T}
    points = DeviceLayout.discretize_curve(seg, DeviceLayout.onenanometer(T); rtol=nothing)
    return length(points) > 2
end

# The vertices before `start` and after `stop` in the contour that `_build_cpoly` makes of
# the curves placed so far.
function _built_neighbors(contour::_Contour, start, stop)
    n = length(contour.points)
    before, after = mod1(start - 1, n), mod1(stop + 1, n)
    while contour.dropped[before] && before != stop
        before = mod1(before - 1, n)
    end
    while contour.dropped[after] && after != start
        after = mod1(after + 1, n)
    end
    return before, after
end

# The CurvilinearPolygon of a contour with its placed curves. A curve replaces its span: keep
# only the span's two endpoints, drop the len-2 interior vertices, and point curve_start_idx
# at the (reduced-list) start vertex.
function _build_cpoly(contour::_Contour{T}) where {T}
    points, n = contour.points, length(contour.points)
    isempty(contour.placed) && return CurvilinearPolygon{T}(points, Paths.Segment[], Int[])
    start_seg = Dict{Int, Paths.Segment}()
    for c in contour.placed
        start_seg[c.start] = c.seg
    end
    # Single ordered pass: build reduced point list and record curve starts at their index in
    # the reduced list. (Starts/ends are never dropped, so they survive.)
    reduced = Point{T}[]
    curves = Paths.Segment[]
    csis = Int[]
    for i = 1:n
        contour.dropped[i] && continue
        push!(reduced, get(contour.moved, i, points[i]))
        if haskey(start_seg, i)
            push!(curves, start_seg[i])
            push!(csis, length(reduced))      # this vertex's index in `reduced`
        end
    end
    return CurvilinearPolygon{T}(reduced, curves, csis)
end

# Normalize a clip operand into a flat Vector of entities, preserving curve-bearing
# entities intact (unlike _normalize_clip_arg, which discretizes via to_polygons).
_normalize_curved_clip_arg(p::DeviceLayout.GeometryEntity) = [p]
# Circles convert to their exact four-arc form so their curves are recoverable;
# unequal-radii ellipses have no exact arc form and discretize (with a loss warning).
_normalize_curved_clip_arg(p::Ellipse) = iscircle(p) ? [CurvilinearPolygon(p)] : [p]
_normalize_curved_clip_arg(p::AbstractArray) =
    collect(Iterators.flatten(_normalize_curved_clip_arg.(p)))
_normalize_curved_clip_arg(p::Union{GeometryStructure, GeometryReference}) =
    _normalize_curved_clip_arg(flat_elements(p))
_normalize_curved_clip_arg(p::Pair{<:Union{GeometryStructure, GeometryReference}}) =
    _normalize_curved_clip_arg(flat_elements(p))
function _normalize_curved_clip_arg(p::Paths.Node)
    iszero(pathlength(p.seg)) && p.sty isa Paths.ContinuousStyle && return []
    return _normalize_curved_clip_arg(pathtopolys(p)) # Use `islinear` dispatch on segment and style
end
# Styled entities expand through the shared `to_curvilinear` converter, which preserves arcs
# (e.g. Rounded corners, nested styles, per-contour StyleDicts) so they survive the clip
# wherever their discretized footprint is left intact. `to_curvilinear` returns a
# CurvilinearPolygon/CurvilinearRegion or a Vector of those; `_normalize_curved_clip_arg` re-flattens.
# A (type, style) combination `to_curvilinear` doesn't handle falls back to `to_polygons`
# and produces plain polygons; if the innermost entity carried curves, that discretization
# is a silent curve loss, so warn on it here — by the time the plain polygons reach
# `_collect_provenance!`, their origin is no longer visible.
function _normalize_curved_clip_arg(p::StyledEntity)
    expanded = to_curvilinear(p.ent, p.sty)
    return _normalize_curved_clip_arg(expanded)
end

# Promoted coordinate type matching what clip's promote_type would pick.
function _recover_coordtype(plus, minus)
    return promote_type(
        DeviceLayout.coordinatetype(plus),
        DeviceLayout.coordinatetype(minus)
    )
end

"""
    recover_curves(op, plus, minus; report=nothing, partial=true)

Run a boolean operation `op` on `plus` and `minus`, then recover original curves from the
discretized result wherever they survived the operation. Returns `Vector{CurvilinearRegion}`
— one region per outer contour in the clipped result (each disjoint piece becomes a separate
region).

## Positional arguments

The first argument `op` must be one of the polygon clipping operations: `difference2d`,
`union2d`, `intersect2d`, or `xor2d`.

The second and third arguments (`plus` and `minus`) accept the same forms as the
corresponding clipping operation: a `GeometryEntity` or array of `GeometryEntity`, a
`GeometryStructure` or `GeometryReference` (whose flattened elements are used), or a pair
`geom => layer` selecting only elements in those layers from the flattened structure.

Curve-bearing entities have their curves tracked through discretization and recovered in
the result: `CurvilinearPolygon`, `CurvilinearRegion`, `Path` nodes (e.g. `Turn`/`BSpline`
segments rendered with a `Style`), equal-radii `Ellipse`s (represented exactly as four 90°
arcs), and `Rounded`-styled `Polygon`/`Rectangle`. All other entities are discretized via
`to_polygons`.

## Keyword arguments

`report` may be a `Vector` that will be filled with `(status, curve, contour_index)` tuples
tracking recovery results. `status` is `:recovered` if the curve's entire discretized run
survived the boolean operation intact, `:partial` for each piece of a cut curve recovered,
or `:clipped` if no part of the curve was recovered and it fell back to
a polyline. `curve` is the input curve, also for a piece. `contour_index` is the 1-based
index of the output contour where the curve or piece was recovered, or `0` for `:clipped`
curves.

Curves that the operation cuts are recovered in pieces too, unless `partial=false`. Each piece
of a cut curve whose discretization keeps at least two consecutive points is replaced by the
same piece of the original curve: a `Turn` with a smaller sweep, a piece of a path's offset
edge, and so on. Where the operation cut the curve, the piece extends to where the curve
crosses the cutting edge, and the vertex the operation created there moves along the edge
to that crossing. It moves by about the discretization tolerance (1 nm) where the edge
crosses the curve steeply, and by up to about one discretization chord where it meets the
curve at a shallow angle. Where two cut curves cross, as on the boundary of a union of
overlapping circles, both pieces end at their crossing point.

## Return type

Returns `Vector{CurvilinearRegion}` (one region per outer contour). This differs from
`difference2d` and similar functions, which return a single `ClippedPolygon`. Callers
migrating from `difference2d(a, b)` to `recover_curves(difference2d, a, b)` must handle a
vector result. A contour of the clipped result is left out where merging its vertices within
1 pm of each other, as the `CurvilinearPolygon` constructor does, leaves fewer than three
vertices and no curve.

## Limitations

**Matching:** A curve or piece is recovered only where its discretized points (on the
integer grid that clipping works on) survive the operation unchanged and consecutively. With
`partial=false`, a curve that the operation cuts falls back to a polyline and is reported
`:clipped`.

**Partial recovery:**

  - A piece of a curve with fewer than two surviving discretization points stays polyline.
  - Where the cut can't be placed on the curve, a piece ends at its last surviving point, and
    the rest of the way to the cut stays polyline. This happens where the vertex after that
    point is not on the curve's next chord, where two cut curves meet nearly tangent to
    each other, or where the piece extended to the cut would end within 1 pm of the next
    vertex, as where two curves touch.
  - Where two curves touch, as circles tangent to each other do, inside or outside, their
    discretizations cross twice close together, and the pieces recovered at the two
    crossings can overlap there. The result's discretization then crosses itself, by less
    than the discretization tolerance.
  - Where two cut curves cross within 1 pm of a discretization point of each, but not at
    it, the pieces that end at the crossing stay polyline.
  - A piece that would leave a loop whose discretization bounds no area (two vertices,
    joined by curves that discretize to their ends alone) ends at its last surviving point
    instead, or stays polyline where that too would leave such a loop.
  - A cut vertex moves only in a result that recovers a piece ending there. So two results
    that share a cut, such as `difference2d_curved(ground, shapes)` and
    `union2d_curved(shapes)`, or two regions of one `xor2d_curved` result that touch at a
    cut, can place it differently, up to about one discretization chord apart. With
    `partial=false`, both keep the vertex where the plain operation puts it.
  - A piece is discretized on its own grid, not at the whole curve's points. So a result
    and another shape with the same curve, such as `difference2d_curved(ground, circle)`
    and `circle`, meet along a cut curve within the discretization tolerance, not vertex for
    vertex. With `partial=false`, both have the whole curve's points there.

See also [`difference2d`](@ref), [`union2d`](@ref), [`intersect2d`](@ref), [`xor2d`](@ref),
[`difference2d_curved`](@ref), [`union2d_curved`](@ref), [`intersect2d_curved`](@ref),
[`xor2d_curved`](@ref).
"""
function recover_curves(op, plus, minus; report=nothing, partial=true)
    R = _recover_coordtype(plus, minus)
    pp, runs_p = discretize_with_provenance(_normalize_curved_clip_arg(plus), R)
    pm, runs_m = discretize_with_provenance(_normalize_curved_clip_arg(minus), R)
    # Annotate the result so a wrong `op` (not one of difference2d/union2d/intersect2d/
    # xor2d) fails here with a clear TypeError rather than deep inside substitute_curves.
    clipped = op(pp, pm)::ClippedPolygon
    return substitute_curves(clipped, vcat(runs_p, runs_m); report=report, partial=partial)
end

"""
    difference2d_curved(plus, minus; report=nothing, partial=true)

Curve-preserving variant of [`difference2d`](@ref), returning `Vector{CurvilinearRegion}`.
See [`recover_curves`](@ref).

Styles on the inputs are not carried to the result; see
[Entity Styles](@ref concept-entitystyles).
"""
difference2d_curved(p, m; kwargs...) = recover_curves(difference2d, p, m; kwargs...)
"""
    union2d_curved(p1, p2; report=nothing, partial=true)
    union2d_curved(p; report=nothing, partial=true)

Curve-preserving variant of [`union2d`](@ref), returning `Vector{CurvilinearRegion}`.
The single-argument form self-unions `p` (equivalent to `union2d_curved(p, [])`), which is
useful for merging a collection of overlapping curved entities into one region per piece.
See [`recover_curves`](@ref).

Styles on the inputs are not carried to the result; see
[Entity Styles](@ref concept-entitystyles).
"""
union2d_curved(p, m; kwargs...) = recover_curves(union2d, p, m; kwargs...)
union2d_curved(p; kwargs...) = recover_curves(union2d, p, []; kwargs...)

"""
    intersect2d_curved(p1, p2; report=nothing, partial=true)

Curve-preserving variant of [`intersect2d`](@ref), returning `Vector{CurvilinearRegion}`.
See [`recover_curves`](@ref).

Styles on the inputs are not carried to the result; see
[Entity Styles](@ref concept-entitystyles).
"""
intersect2d_curved(p, m; kwargs...) = recover_curves(intersect2d, p, m; kwargs...)
"""
    xor2d_curved(p1, p2; report=nothing, partial=true)

Curve-preserving variant of [`xor2d`](@ref), returning `Vector{CurvilinearRegion}`.
See [`recover_curves`](@ref).

Styles on the inputs are not carried to the result; see
[Entity Styles](@ref concept-entitystyles).
"""
xor2d_curved(p, m; kwargs...) = recover_curves(xor2d, p, m; kwargs...)
