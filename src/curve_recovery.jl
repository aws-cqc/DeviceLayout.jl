# Provenance-based curve recovery.
# Included in Curvilinear — needs CurvilinearRegion, discretize_curve, and the Polygons clip functions.

using .Polygons: clipperize, ClippedPolygon, union2d, difference2d, intersect2d, xor2d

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

# Search `contour` (treated as cyclic) for `run` as a contiguous block, forward or reversed.
# Returns (start, reversed) of the first hit (1-based start index into contour), or nothing.
# Exact integer equality — no tolerance.
function match_run(contour::AbstractVector{P}, run::AbstractVector{P}) where {P}
    n = length(contour)
    m = length(run)
    (m == 0 || m > n) && return nothing
    rev = reverse(run)
    for s = 1:n
        fwd_ok = true
        rev_ok = true
        for k = 0:(m - 1)
            cv = contour[mod1(s + k, n)]
            fwd_ok &= (cv == run[k + 1])
            rev_ok &= (cv == rev[k + 1])
            (fwd_ok || rev_ok) || break
        end
        fwd_ok && return (start=s, reversed=false)
        rev_ok && return (start=s, reversed=true)
    end
    return nothing
end

# Walk a ClippedPolygon's PolyNode tree, substituting known curves back into each contour
# wherever a ProvenanceRun's discretized integer-grid point-run survived a boolean op intact.
# Returns Vector{CurvilinearRegion{T}}: one region per outer contour (its direct children are
# holes; grandchildren start new regions), mirroring to_primitives(::SolidModel, ::ClippedPolygon).
#
# Each run matches at most once globally — `used` is shared across all contours.
# `report`, if given, collects (status::Symbol, curve, contour_index) tuples with
# status ∈ (:recovered, :clipped); :clipped runs (never matched, or matched only in a dropped
# contour) carry contour_index 0. Only contours in the output are counted.
function substitute_curves(clipped::ClippedPolygon{T}, runs; report=nothing) where {T}
    out = CurvilinearRegion{T}[]
    contour_index = Ref(0)
    used = falses(length(runs))                  # shared across ALL contours
    # Returns the contour and the indices of the runs it matched.
    function build_cpoly(node)
        pts = collect(node.contour)              # Vector{Point{T}}
        snapped = clipperize.(pts)
        n = length(pts)
        hits = Int[]
        # Find each surviving run's span: (start, m, segment), start 1-based into `pts`,
        # m = number of contour vertices the run occupies (cyclically start … start+m-1).
        matched = Tuple{Int, Int, Paths.Segment}[]
        # match_run is exact and translation-sensitive: two geometrically distinct curves
        # produce distinct integer runs, so first-match-wins cannot misattribute. Only
        # overlapping (degenerate) curves could share a run, which is not handled.
        for (ri, pr) in enumerate(runs)
            used[ri] && continue
            hit = match_run(snapped, pr.run)
            isnothing(hit) && continue
            # Segments stored in a CurvilinearPolygon must support `reverse` — the
            # constructor's negative-index normalization imposes the same requirement.
            seg = hit.reversed ? reverse(pr.curve) : pr.curve
            push!(matched, (hit.start, length(pr.run), seg))
            used[ri] = true
            push!(hits, ri)
        end
        isempty(matched) &&
            return (CurvilinearPolygon{T}(pts, Paths.Segment{T}[], Int[]), hits)

        # A curve replaces its discretized run: keep only the run's two endpoints, drop the
        # m-2 interior vertices, and point curve_start_idx at the (reduced-list) start vertex.
        # Mark interior positions to drop, and starts to tag.
        drop = falses(n)
        start_seg = Dict{Int, Paths.Segment}()
        for (s, m, seg) in matched
            start_seg[s] = seg
            for k = 1:(m - 2)                    # strictly-interior positions, cyclic
                drop[mod1(s + k, n)] = true
            end
        end
        # Single ordered pass: build reduced point list and record curve starts at their
        # index in the reduced list. (Starts/ends are never dropped, so they survive.)
        reduced = Point{T}[]
        curves = Paths.Segment{T}[]
        csis = Int[]
        for i = 1:n
            drop[i] && continue
            push!(reduced, pts[i])
            if haskey(start_seg, i)
                push!(curves, start_seg[i])
                push!(csis, length(reduced))      # this vertex's index in `reduced`
            end
        end
        return (CurvilinearPolygon{T}(reduced, curves, csis), hits)
    end
    # Kept contours are numbered in output order; runs matched only in a dropped contour
    # are reported as clipped.
    function record!(hits, kept)
        if kept
            contour_index[] += 1
            outcome, index = :recovered, contour_index[]
        else
            outcome, index = :clipped, 0
        end
        isnothing(report) && return
        for ri in hits
            push!(report, (outcome, runs[ri].curve, index))
        end
    end
    function add_region(node)
        ext, ext_hits = build_cpoly(node)
        # Clipper hole contours come out clockwise, already matching the constructor's
        # hole-winding convention, so they are used as-is.
        built_holes = [build_cpoly(child) for child in node.children]
        # Where an edge overlaps itself or another input by a hair, Clipper emits contours
        # whose points the `CurvilinearPolygon` constructor merges to one or two, or none.
        # They bound no area, and OpenCASCADE can't make a wire from them, so they're
        # dropped.
        kept_ext = bounds_area(ext)
        record!(ext_hits, kept_ext)
        holes = CurvilinearPolygon{T}[]
        for (hole, hole_hits) in built_holes
            kept = kept_ext && bounds_area(hole)
            record!(hole_hits, kept)
            kept && push!(holes, hole)
        end
        kept_ext && push!(out, CurvilinearRegion{T}(ext, holes))
        for child in node.children
            for gc in child.children
                add_region(gc)
            end
        end
    end
    for child in clipped.tree.children
        add_region(child)
    end
    if !isnothing(report)
        for (ri, pr) in enumerate(runs)
            used[ri] || push!(report, (:clipped, pr.curve, 0))
        end
    end
    return out
end

# Two vertices bound an area only when a curve joins them, as in a ring's loops.
function bounds_area(p::CurvilinearPolygon)
    n = length(points(p))
    return n >= 3 || (n == 2 && !isempty(p.curves))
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
    recover_curves(op, plus, minus; report=nothing)

Run a boolean operation `op` on `plus` and `minus`, then recover original curves from the
discretized result wherever they survived the operation intact. Returns
`Vector{CurvilinearRegion}` — one region per outer contour in the clipped result (each
disjoint piece becomes a separate region). Contours so small that their points merge,
which the clipper can leave where an edge overlaps another by a hair, are dropped.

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
survived the boolean operation intact, or `:clipped` if it was cut and fell back to a
polyline. `contour_index` is the 1-based index of the output contour where the curve was
recovered, or `0` for `:clipped` curves.

## Return type

Returns `Vector{CurvilinearRegion}` (one region per outer contour). This differs from
`difference2d` and similar functions, which return a single `ClippedPolygon`. Callers
migrating from `difference2d(a, b)` to `recover_curves(difference2d, a, b)` must handle a
vector result.

## Limitations

**All-or-nothing recovery:** A curve is recovered only if its entire discretized run (the
sequence of integer-grid vertices produced by `discretize_curve`) survives the boolean
operation with exact integer equality. If the operation cuts through a curve, that curve is
reported `:clipped` and falls back to a polyline. Partial-curve recovery is not supported.

See also [`difference2d`](@ref), [`union2d`](@ref), [`intersect2d`](@ref), [`xor2d`](@ref),
[`difference2d_curved`](@ref), [`union2d_curved`](@ref), [`intersect2d_curved`](@ref),
[`xor2d_curved`](@ref).
"""
function recover_curves(op, plus, minus; report=nothing)
    R = _recover_coordtype(plus, minus)
    pp, runs_p = discretize_with_provenance(_normalize_curved_clip_arg(plus), R)
    pm, runs_m = discretize_with_provenance(_normalize_curved_clip_arg(minus), R)
    # Annotate the result so a wrong `op` (not one of difference2d/union2d/intersect2d/
    # xor2d) fails here with a clear TypeError rather than deep inside substitute_curves.
    clipped = op(pp, pm)::ClippedPolygon
    return substitute_curves(clipped, vcat(runs_p, runs_m); report=report)
end

"""
    difference2d_curved(plus, minus; report=nothing)

Curve-preserving variant of [`difference2d`](@ref), returning `Vector{CurvilinearRegion}`.
See [`recover_curves`](@ref).

Styles on the inputs are not carried to the result; see
[Entity Styles](@ref concept-entitystyles).
"""
difference2d_curved(p, m; kwargs...) = recover_curves(difference2d, p, m; kwargs...)
"""
    union2d_curved(p1, p2; report=nothing)
    union2d_curved(p; report=nothing)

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
    intersect2d_curved(p1, p2; report=nothing)

Curve-preserving variant of [`intersect2d`](@ref), returning `Vector{CurvilinearRegion}`.
See [`recover_curves`](@ref).

Styles on the inputs are not carried to the result; see
[Entity Styles](@ref concept-entitystyles).
"""
intersect2d_curved(p, m; kwargs...) = recover_curves(intersect2d, p, m; kwargs...)
"""
    xor2d_curved(p1, p2; report=nothing)

Curve-preserving variant of [`xor2d`](@ref), returning `Vector{CurvilinearRegion}`.
See [`recover_curves`](@ref).

Styles on the inputs are not carried to the result; see
[Entity Styles](@ref concept-entitystyles).
"""
xor2d_curved(p, m; kwargs...) = recover_curves(xor2d, p, m; kwargs...)
