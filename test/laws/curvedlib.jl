# GeomLaws — generators and checks for the curve laws in test_curved.jl: the
# curve-preserving booleans `union2d_curved` and friends, which clip the discretized
# operands and then put the operands' curves back wherever their discretization survived
# (`recover_curves`). Included by the `CurvedLawsSetup` test snippet after `lawslib.jl`,
# whose predicates, comparisons, and generator helpers it uses; the other laws don't load
# it.
#
# Shapes are in Float64 μm, so the kernel's lattice is 1 fm, and recovery discretizes
# at its fixed `atol` of 1 nm, 10⁶ lattice units. Each generated operand is a vector of
# `CurvilinearPolygon`s, as `recover_curves` normalizes its arguments, so the curves in
# a report are the generator's own objects.

const CURVE_ATOL = _gridcoord(1e-3)
const CURVED_OPS = (
    (union2d, DeviceLayout.union2d_curved),
    (intersect2d, DeviceLayout.intersect2d_curved),
    (difference2d, DeviceLayout.difference2d_curved),
    (xor2d, DeviceLayout.xor2d_curved)
)
curved_operand(e) = DeviceLayout.Curvilinear._normalize_curved_clip_arg(e)
# What the kernel sees of an operand, and the plain operation on it.
curved_discretization(A) =
    first(DeviceLayout.Curvilinear.discretize_with_provenance(A, Float64))
curved_plain(op, A, B) = op(curved_discretization(A), curved_discretization(B))
# C4 looks these up by identity. The abstract element type keeps the curves themselves: before
# Julia 1.11, collecting into a `Vector{Turn{T}}` converts each one, and converting copies.
operand_curves(A) =
    Paths.Segment[c for e in A if e isa CurvilinearPolygon for c in e.curves]
curved_contours(regions) = [cp for r in regions for cp in (r.exterior, r.holes...)]
# A curved result read as contours on the lattice, discretized as `to_polygons` does,
# without the kernel: holes through `_hole_polygon`, as `to_polygons` cuts them. A loop
# with no points (which C7 rejects, ledger L23) has no area and adds no contour.
curved_grid(regions) = Vector{GridPt}[
    togrid(
        loop === r.exterior ? to_polygons(loop) :
        DeviceLayout.Curvilinear._hole_polygon(loop)
    ) for r in regions for loop in (r.exterior, r.holes...) if !isempty(loop.p)
]
# An operand is valid if each of its polygons discretizes to a simple counterclockwise
# contour. Rounding a sharp corner can push the fillet's tangent points past the ends
# of its edges, and the rounded shape then crosses itself.
valid_curved_operand(A) =
    all(A) do e
        g = togrid(to_polygons(e))
        return length(g) >= 3 && is_simple_exact(g) && signed_area2_exact(g) > 0
    end
function curved_or_reject(e)
    A = curved_operand(e)
    valid_curved_operand(A) || reject!()
    return A
end
# Counterexample data, recorded only inside a generative check.
function law_event(label, data)
    Test.get_testset() isa Supposition.SuppositionReport && event!(label, data)
    return false
end
# Operands print as summaries, so checks record their points and curves.
curve_data(c::Paths.Turn) = (; α=c.α, r=c.r, p0=c.p0, α0=c.α0)
curve_data(c) = c
operand_data(A) = [
    e isa CurvilinearPolygon ?
    (; p=e.p, curves=curve_data.(e.curves), curve_start_idx=e.curve_start_idx) : e for
    e in A
]
function record_operands(A, B)
    Test.get_testset() isa Supposition.SuppositionReport &&
        event!("operands", (operand_data(A), operand_data(B)))
    return nothing
end

# Shape parameters are integers in quarter μm: centers within 2 μm of the origin and
# sizes from 0.5 to 5 μm, so that two shapes usually overlap.
const gen_quarter = Data.Integers(-8, 8)
curved_circle =
    @composed function _curved_circle(x=gen_quarter, y=gen_quarter, r=Data.Integers(2, 20))
        return curved_or_reject(DeviceLayout.Circle(Point(x / 4, y / 4), r / 4))
    end
# A rounding radius of up to 0.95 of the half-width leaves a straight edge on each side.
curved_rounded_rectangle = @composed function _curved_rounded_rectangle(
    x=gen_quarter,
    y=gen_quarter,
    w=Data.Integers(2, 20),
    h=Data.Integers(2, 20),
    f=grid_fraction(0.05, 0.95)
)
    c, s = Point(x / 4, y / 4), Point(w / 4, h / 4)
    return curved_or_reject(styled(Rectangle(c, c + s), Rounded(f * min(w, h) / 8)))
end
# A star polygon with every corner rounded, convex and concave, by up to 0.4 of its
# shortest edge. Concave corners give curves that bulge into the shape.
curved_rounded_star = @composed function _curved_rounded_star(
    n=Data.Integers(4, 8),
    θ=gen_angles,
    r=gen_radii,
    x=gen_quarter,
    y=gen_quarter,
    f=grid_fraction(0.05, 0.4)
)
    c = Point(x / 4, y / 4)
    pts = [
        c + Point(round(4rr * cos(t); digits=2), round(4rr * sin(t); digits=2)) for
        (t, rr) in zip(sort(θ[1:n]), r[1:n])
    ]
    P = make_polygon(pts)
    valid_polygon(P) || reject!()
    L = minimum(norm(P.p[i] - P.p[mod1(i + 1, end)]) for i in eachindex(P.p))
    return curved_or_reject(styled(P, Rounded(f * L)))
end
curved_shape = curved_circle | curved_rounded_rectangle | curved_rounded_star
# Each pair comes with one of the four operations, as (plain, curved), so that an example
# costs one curved operation (with and without `partial`) rather than four.
const gen_curved_op = Data.SampledFrom(collect(CURVED_OPS))
curved_pair =
    @composed function _curved_pair(A=curved_shape, B=curved_shape, op=gen_curved_op)
        return (A, B, op)
    end

# Pairs whose curves meet the way recovery finds hardest: the same curve in both
# operands, or a near copy; circles tangent outside or inside, within ±k nm, or nearly
# concentric; a straight edge cutting a circle shallowly, through one of its
# discretization points ± k fm, or along its center line ± k fm, through the ends of two
# of its quarter arcs; a circle through one of another circle's discretization points; a
# slot from 0.5 nm to 500 nm wide across a circle, anywhere or with an edge through a
# discretization point ± k fm; rounded rectangles abutting within ±k nm; and a circle on a
# rounded corner's arc.
const CURVED_DEGENERACIES = (
    :copy,
    :shifted,
    :tangent_out,
    :tangent_in,
    :concentric,
    :shallow,
    :through_sample,
    :through_center,
    :circle_through_sample,
    :slot,
    :slot_through_sample,
    :abutting,
    :corner_arc
)
const gen_k_nm = Data.SampledFrom([-10, -2, -1, 0, 0, 0, 1, 2, 10])
const gen_k_fm = Data.SampledFrom([-10, -2, -1, 0, 0, 1, 2, 10])
curved_degenerate_pair = @composed function _curved_degenerate_pair(
    kind=Data.SampledFrom(CURVED_DEGENERACIES),
    x=gen_quarter,
    y=gen_quarter,
    r1=Data.Integers(4, 20),
    r2=Data.Integers(1, 20),
    θ=Data.Integers(0, 359),
    k=gen_k_nm,
    kfm=gen_k_fm,
    small=Data.SampledFrom([1, 3, 10, 30, 100, 1000]),
    f=grid_fraction(0.05, 0.95),
    i=Data.Integers(1, 1000),
    op=gen_curved_op
)
    Circle = DeviceLayout.Circle
    c, R1, R2, kμ = Point(x / 4, y / 4), r1 / 4, r2 / 4, k * 1e-3
    u = Point(cosd(θ), sind(θ))
    rounded(origin, w, h) =
        styled(Rectangle(origin, origin + Point(w, h)), Rounded(f * min(w, h) / 2))
    A, B = if kind === :copy
        (Circle(c, R1), Circle(c, R1))
    elseif kind === :shifted
        w, h = R1, R2 + 0.5
        (rounded(c, w, h), rounded(c + Point(small * 1e-3, 0.0), w, h))
    elseif kind === :tangent_out
        (Circle(c, R1), Circle(c + (R1 + R2 + kμ) * u, R2))
    elseif kind === :tangent_in
        R2 < R1 || reject!()
        (Circle(c, R1), Circle(c + (R1 - R2 + kμ) * u, R2))
    elseif kind === :concentric
        R2 < R1 || reject!()
        (Circle(c, R1), Circle(c + kμ * u, R2))
    elseif kind === :shallow
        depth = small * 1e-3
        (Circle(c, R1), Rectangle(c - Point(2R1, 2R1), c + Point(2R1, depth - R1)))
    elseif kind === :through_sample
        turn = first(only(curved_operand(Circle(c, R1))).curves)
        pts = DeviceLayout.discretize_curve(turn, 1e-3; rtol=nothing)
        q = pts[mod1(i, length(pts) - 2) + 1]
        (Circle(c, R1), Rectangle(c - Point(2R1, 2R1), Point(c.x + 2R1, q.y + kfm * 1e-9)))
    elseif kind === :through_center
        (Circle(c, R1), Rectangle(c - Point(2R1, 2R1), c + Point(2R1, kfm * 1e-9)))
    elseif kind === :circle_through_sample
        turn = first(only(curved_operand(Circle(c, R1))).curves)
        pts = DeviceLayout.discretize_curve(turn, 1e-3; rtol=nothing)
        q = pts[mod1(i, length(pts) - 2) + 1]
        (Circle(c, R1), Circle(q + R2 * u, R2))
    elseif kind === :slot || kind === :slot_through_sample
        w = small * 5e-4
        x0 = if kind === :slot
            c.x + (θ / 359 - 0.5) * 1.5R1
        else
            turn = first(only(curved_operand(Circle(c, R1))).curves)
            pts = DeviceLayout.discretize_curve(turn, 1e-3; rtol=nothing)
            pts[mod1(i, length(pts) - 2) + 1].x + kfm * 1e-9
        end
        (Circle(c, R1), Rectangle(Point(x0, c.y - 2R1), Point(x0 + w, c.y + 2R1)))
    elseif kind === :abutting
        w, h = R1, R2 + 0.5
        (rounded(c, w, h), rounded(c + Point(w + kμ, 0.0), w, h))
    else  # :corner_arc
        w, h = R1, R2 + 0.5
        ρ = f * min(w, h) / 2
        (rounded(c, w, h), Circle(c + Point(w - ρ, h - ρ), ρ + kμ))
    end
    return (curved_or_reject(A), curved_or_reject(B), op, kind)
end
# Internally tangent circles within ±k nm, which the other degenerate kinds draw rarely, and
# down to radii of 25 nm, where a recovered piece can be flatter than the discretization
# tolerance.
curved_tangent_pair = @composed function _curved_tangent_pair(
    x=gen_quarter,
    y=gen_quarter,
    r1=Data.Integers(4, 20),
    r2=Data.Integers(1, 19),
    θ=Data.Integers(0, 359),
    k=gen_k_nm,
    scale=Data.SampledFrom([4, 4, 4, 40]),
    op=gen_curved_op
)
    r2 < r1 || reject!()
    c, R1, R2 = Point(x / 4, y / 4), r1 / scale, r2 / scale
    u = Point(cosd(θ), sind(θ))
    return (
        curved_or_reject(DeviceLayout.Circle(c, R1)),
        curved_or_reject(DeviceLayout.Circle(c + (R1 - R2 + k * 1e-3) * u, R2)),
        op,
        :tangent_in
    )
end

# Points along a curve, and a point's distance from a curve.
curve_samples(c, m=9) = (L = Paths.pathlength(c); [c(L * k / (m - 1)) for k = 0:(m - 1)])
curve_distance(q, u) = norm(u(Paths.pathlength_nearest(u, q)) - q)
# A recovered curve is the same curve as its source, or a piece of it, to rounding:
# within a lattice unit (a Turn piece and its source agree to under 0.01 fm).
const CURVE_ON_TOL = 1e-9
on_curve(c, u) = all(q -> curve_distance(q, u) <= CURVE_ON_TOL, curve_samples(c))
same_curve(c, u) =
    abs(Paths.pathlength(c) - Paths.pathlength(u)) <= CURVE_ON_TOL &&
    on_curve(c, u) &&
    (
        norm(Paths.p0(c) - Paths.p0(u)) <= CURVE_ON_TOL ||
        norm(Paths.p0(c) - Paths.p1(u)) <= CURVE_ON_TOL
    )

# C1. The result is the plain operation's region, to within what recovery changes: a
# recovered curve and its discretization differ by less than `atol` (the sagitta), and
# a cut vertex moves along its cutting edge onto the curve. Without `partial`, whole
# curves come back at their own discretization points, so only the CurvilinearPolygon
# constructor changes anything: it merges vertices within 1 pm (`_endpoint_atol`).
const CURVE_MERGE = _gridcoord(1e-6)
function curved_region_agrees(op, A, B, regions; partial=true)
    tol = (partial ? CURVE_ATOL : CURVE_MERGE) + 2
    return first(region_within(curved_grid(regions), togrid(curved_plain(op, A, B)), tol))
end

# C2. Which side of the other operand each operation keeps a curve of operand k on:
# inside it (true), outside it (false), or either (nothing, for xor).
const CURVE_SIDE = Dict(
    union2d => (false, false),
    intersect2d => (true, true),
    difference2d => (false, true),
    xor2d => (nothing, nothing)
)
# Every curve of the result runs between its contour's vertices and lies on a curve of
# one operand, on the side of the other operand that the operation keeps, wherever it
# is clear of that operand's boundary. Membership in an operand is read from its
# discretization, whose boundary is within `atol` of the operand's true boundary, so
# points within `atol` of it are undecided. The plain result is no substitute for the
# operands here: at a convex corner where two curves meet at angle θ, the recovered
# corner lies up to `atol`/sin(θ/2) beyond the corner the plain result has.
function curves_sound(op, A, B, regions)
    ends_tol = DeviceLayout.Curvilinear._endpoint_atol(Float64)
    sources = (operand_curves(A), operand_curves(B))
    grids = (togrid(curved_discretization(A)), togrid(curved_discretization(B)))
    for cp in curved_contours(regions)
        n = length(cp.p)
        for (c, csi) in zip(cp.curves, cp.curve_start_idx)
            norm(Paths.p0(c) - cp.p[csi]) <= ends_tol ||
                return law_event("curve start off its vertex", c)
            norm(Paths.p1(c) - cp.p[mod1(csi + 1, n)]) <= ends_tol ||
                return law_event("curve end off its vertex", c)
            hosts = [k for k = 1:2 if any(u -> on_curve(c, u), sources[k])]
            isempty(hosts) && return law_event("curve on no operand curve", c)
            # A curve that both operands share is on both boundaries.
            length(hosts) == 2 && continue
            k = only(hosts)
            keep = CURVE_SIDE[op][k]
            isnothing(keep) && continue
            other = grids[3 - k]
            for q in curve_samples(c)
                g = togrid(q)
                boundary_distance(g, other) > CURVE_ATOL + 2 || continue
                point_in_region_exact(g, other) === keep ||
                    return law_event("curve on the wrong side of the other operand", c)
            end
        end
    end
    return true
end

# C3. Where an operand's curve is clear of the other operand, recovery must find it. A
# chord of a curve's discretization is clear when it lies farther than `CURVE_CLEAR` from
# the other operand's boundary: the kernel then leaves its points alone. A curve whose
# chords are all clear comes back whole if the operation keeps its side of the other
# operand, and is gone otherwise. With `partial`, a curve with a clear chord on the kept
# side comes back at least in part: a piece needs two surviving points. The margin is
# above the 1 pm within which the CurvilinearPolygon constructor merges vertices, and
# with it a piece that ends there (`_sliver_free`). And with `partial`, each chord of a
# curve that is an edge of the plain result comes back as part of a curve, not as a
# straight edge of the result.
const CURVE_CLEAR = 2 * _gridcoord(1e-6)
function _segment_distance(a, b, c, d)
    segments_intersect_exact(a, b, c, d) && return 0.0
    return min(
        _dist_point_segment(a, c, d),
        _dist_point_segment(b, c, d),
        _dist_point_segment(c, a, b),
        _dist_point_segment(d, a, b)
    )
end
function clear_of(a, b, polys::GridRegion, margin)
    for v in polys, i in eachindex(v)
        _segment_distance(a, b, v[i], v[mod1(i + 1, end)]) > margin || return false
    end
    return true
end
edges(contours) = Set((v[i], v[mod1(i + 1, end)]) for v in contours for i in eachindex(v))
function straight_edges(regions)
    out = Set{Tuple{GridPt, GridPt}}()
    for cp in curved_contours(regions)
        g, starts = togrid.(cp.p), Set(cp.curve_start_idx)
        for i in eachindex(g)
            i in starts || push!(out, (g[i], g[mod1(i + 1, end)]))
        end
    end
    return out
end
function curves_complete(op, A, B, regions, report; partial=true)
    runs = (
        last(DeviceLayout.Curvilinear.discretize_with_provenance(A, Float64)),
        last(DeviceLayout.Curvilinear.discretize_with_provenance(B, Float64))
    )
    grids = (togrid(curved_discretization(A)), togrid(curved_discretization(B)))
    for k = 1:2, pr in runs[k]
        other = grids[3 - k]
        pts = togrid.(pr.run)  # already on the lattice
        clear =
            [clear_of(pts[i], pts[i + 1], other, CURVE_CLEAR) for i = 1:(length(pts) - 1)]
        keep = CURVE_SIDE[op][k]
        kept = map(1:(length(pts) - 1)) do i
            m = ((pts[i][1] + pts[i + 1][1]) ÷ 2, (pts[i][2] + pts[i + 1][2]) ÷ 2)
            return isnothing(keep) || point_in_region_exact(m, other) === keep
        end
        st = [e[1] for e in report if e[2] === pr.curve]
        if all(clear)
            expected = all(kept) ? [:recovered] : !any(kept) ? [:clipped] : nothing
            isnothing(expected) ||
                st == expected ||
                return law_event("clear curve not recovered as expected", (pr.curve, st))
        elseif partial && any(clear .& kept)
            st == [:clipped] && return law_event("clear chord not recovered", pr.curve)
        end
    end
    partial || return true
    plain, straight = edges(togrid(curved_plain(op, A, B))), straight_edges(regions)
    for k = 1:2, pr in runs[k]
        pts = togrid.(pr.run)
        for i = 1:(length(pts) - 1)
            chord = (pts[i], pts[i + 1])
            reversed = (pts[i + 1], pts[i])
            (chord in plain || reversed in plain) &&
                (chord in straight || reversed in straight) &&
                return law_event("surviving chord left straight", (pr.curve, i))
        end
    end
    return true
end

# C4. The report accounts for every input curve, once as `:recovered` or `:clipped` or
# as one or more `:partial` pieces; each entry it makes is realized in the contour it
# names; and every curve of the result is realized by an entry naming its contour. A
# curve both operands have (the same arc in each) occupies one span, and both are
# reported there, so entries can outnumber the result's curves; where they share none,
# each contour has as many entries naming it as curves.
realizes(c, entry) =
    entry[1] === :recovered ? same_curve(c, entry[2]) : on_curve(c, entry[2])
function report_accounts(regions, report, A, B)
    contours = curved_contours(regions)
    inputs = vcat(operand_curves(A), operand_curves(B))
    for e in report
        e[1] in (:recovered, :partial, :clipped) || return law_event("status", e)
        any(u -> u === e[2], inputs) || return law_event("not an input curve", e)
        if e[1] === :clipped
            e[3] == 0 || return law_event("clipped with a contour", e)
        else
            1 <= e[3] <= length(contours) || return law_event("no such contour", e)
            any(c -> realizes(c, e), contours[e[3]].curves) ||
                return law_event("entry not in its contour", e)
        end
    end
    for u in inputs
        st = [e[1] for e in report if e[2] === u]
        (
            st == [:recovered] ||
            st == [:clipped] ||
            (!isempty(st) && all(==(:partial), st))
        ) || return law_event("input curve statuses", (u, st))
    end
    for (ci, cp) in enumerate(contours), c in cp.curves
        any(e -> e[3] == ci && realizes(c, e), report) ||
            return law_event("curve with no entry", (ci, c))
    end
    shares_curve(A, B) && return true
    for (ci, cp) in enumerate(contours)
        count(e -> e[1] !== :clipped && e[3] == ci, report) == length(cp.curves) ||
            return law_event("entries for a contour", ci)
    end
    return true
end
# Whether a curve of A and a curve of B overlap along some length, sampled at their points.
shares_curve(A, B) = any(
    ((u, v),) ->
        any(q -> curve_distance(q, v) <= CURVE_ON_TOL, curve_samples(u)) ||
            any(q -> curve_distance(q, u) <= CURVE_ON_TOL, curve_samples(v)),
    Iterators.product(operand_curves(A), operand_curves(B))
)

# C5. Re-unioning a region of a result changes nothing: every curve comes back whole and
# the region is the same. With `whole`, the result is re-unioned at once, which for a
# union result also merges nothing. Stated for regions whose discretization is valid
# (C7's subject): where it crosses itself, the kernel resolves the crossing and cuts
# curves.
function recovery_fixed_point(regions; whole=false)
    for group in (whole ? [regions] : [[r] for r in regions])
        isempty(group) && continue
        g = curved_grid(group)
        all(v -> is_simple_exact(v; weak=true), g) || continue
        report = Tuple[]
        out = DeviceLayout.union2d_curved(group; report)
        ncurves = sum(r -> length(operand_curves((r.exterior, r.holes...))), group)
        length(report) == ncurves && all(e -> e[1] === :recovered, report) ||
            return law_event("re-union cut a curve", report)
        sum(r -> length(operand_curves((r.exterior, r.holes...))), out) == ncurves ||
            return law_event("re-union changed the curves", out)
        first(region_within(curved_grid(out), g, 2)) ||
            return law_event("re-union changed the region", out)
    end
    return true
end

# C7. Every loop of the result bounds an area: it has at least three vertices, or two joined
# by a curve, and its discretization has three points and nonzero area. Exteriors run
# counterclockwise and holes clockwise inside their exterior, and no two regions overlap by
# more than recovery's band. A loop that crosses itself has no winding to check; the
# crossing check (`curved_result_simple`) rejects it, except where C7 exempts it (L22).
function valid_curved_result(regions)
    for r in regions
        for loop in (r.exterior, r.holes...)
            n = length(loop.p)
            n >= 3 ||
                (n == 2 && !isempty(loop.curves)) ||
                return law_event("loop bounds no area", loop.p)
            length(to_polygons(loop).p) >= 3 ||
                return law_event("loop discretizes to two points", loop)
        end
        ext = togrid(to_polygons(r.exterior))
        a = signed_area2_exact(ext)
        a != 0 || return law_event("exterior discretizes to no area", ext)
        a > 0 || crosses_itself(ext) || return law_event("exterior clockwise", ext)
        for h in r.holes
            g = togrid(DeviceLayout.Curvilinear._hole_polygon(h))
            a = signed_area2_exact(g)
            a != 0 || return law_event("hole discretizes to no area", g)
            a < 0 || crosses_itself(g) || return law_event("hole counterclockwise", g)
            hole_inside(g, ext) || return law_event("hole outside its exterior", g)
        end
    end
    # Even-odd [Xᵢ; Xⱼ] is Xᵢ ⊕ Xⱼ, so the points of Xᵢ outside it are Xᵢ ∩ Xⱼ.
    grids = [curved_grid([r]) for r in regions]
    for i in eachindex(grids), j = (i + 1):length(grids)
        first(region_subset_within(grids[i], vcat(grids[i], grids[j]), CURVE_ATOL + 2)) ||
            return law_event("regions overlap", (i, j))
    end
    return true
end
# For a loop with nonzero area: `is_simple_exact` also rejects repeated vertices, so merge
# them first, and what it still rejects is a crossing.
crosses_itself(v) = !is_simple_exact(dedupe_contour(v); weak=true)
# A hole can reach up to a lattice unit outside its exterior: the kernel puts a hole vertex
# there (ledger L4), as where circles touch inside each other exactly, and a hole recovered
# whole keeps it.
hole_inside(g, ext) =
    contour_contained(g, ext) || first(region_subset_within([g], [ext], 1))
# C7, continued. No loop's discretization crosses itself (touching is allowed, as in union
# output, ledger L2).
function curved_result_simple(regions)
    for r in regions
        ext = togrid(to_polygons(r.exterior))
        is_simple_exact(ext; weak=true) || return law_event("exterior crosses itself", ext)
        for h in r.holes
            g = togrid(DeviceLayout.Curvilinear._hole_polygon(h))
            is_simple_exact(g; weak=true) || return law_event("hole crosses itself", g)
        end
    end
    return true
end
# Whether an arc of A and an arc of B touch: their circles are tangent, inside or outside,
# within `CURVE_TOUCH`, at a point on both arcs. There, partial recovery can make the result
# cross itself (ledger L22, accepted). In 3,000 pairs of circles within 10 nm of tangency,
# results crossed themselves only within 1 nm of it.
const CURVE_TOUCH = 2e-3
function curves_touch(A, B)
    arcs(X) = [c for c in operand_curves(X) if c isa Paths.Turn]
    for u in arcs(A), v in arcs(B)
        cu, cv, ru, rv =
            Paths.curvaturecenter(u), Paths.curvaturecenter(v), abs(u.r), abs(v.r)
        d = norm(cv - cu)
        d > CURVE_TOUCH || continue
        abs(d - (ru + rv)) <= CURVE_TOUCH ||
            abs(d - abs(ru - rv)) <= CURVE_TOUCH ||
            continue
        # The tangent point is on the line of centers, a radius from the larger circle's
        # center (either one's, for circles outside each other) toward the other center.
        outside = abs(d - (ru + rv)) <= CURVE_TOUCH
        c, r, toward = outside || ru >= rv ? (cu, ru, cv) : (cv, rv, cu)
        t = c + r * (toward - c) / d
        curve_distance(t, u) <= CURVE_TOUCH &&
            curve_distance(t, v) <= CURVE_TOUCH &&
            return true
    end
    return false
end

# C8. `difference2d_curved(A, B)` and `intersect2d_curved(A, B)` tile A: read together
# with the even-odd rule they are A, so they leave no gap in A and overlap nowhere, to
# within recovery's band. They can place a shared cut differently (the docstring's
# "Partial recovery" limitations), by up to a chord along the cutting edge, and this
# bounds the effect.
function curved_tiles(A, B; partial=true)
    D = curved_grid(DeviceLayout.difference2d_curved(A, B; partial))
    I = curved_grid(DeviceLayout.intersect2d_curved(A, B; partial))
    return first(
        region_within(vcat(D, I), togrid(curved_discretization(A)), CURVE_ATOL + 2)
    )
end
