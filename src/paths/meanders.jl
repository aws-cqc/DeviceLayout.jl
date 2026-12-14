"""
    Paths.Transverse(; side=:left, side_offset=0, forward_offset=0)

A meander pattern for [`Paths.MeanderSpec`](@ref) whose rows run perpendicular to the
path, between the end of the path and a point straight ahead of it. The offsets are
distances in the meander's frame (see `region` in [`Paths.MeanderSpec`](@ref)).

  - `side`: `:left` or `:right` puts every row on that side of the line to `to`, with an
    even number of rows. `:both` puts rows on both sides, with an odd number of rows,
    starting on the left.

  - `side_offset`: where the meander sits across the line to `to`, as a y coordinate
    (positive to the left). The first and last rows lengthen or shrink to reach it.

      + For `side=:both`, the y coordinate of the meander's middle, halfway between its
        outermost turns on the left and on the right. The default 0 centers it on the line.
      + For `:left` and `:right`, the y coordinate of the turns nearest the line. The
        default 0 puts them on the line. With 2 rows there are no such turns, so
        `side_offset` has no effect.
  - `forward_offset`: how far the meander's middle sits ahead of the point halfway to `to`,
    as an x distance. The default 0 centers the meander, with equal straights before and
    after it.
"""
struct Transverse{T}
    side::Symbol
    side_offset::T
    forward_offset::T
    function Transverse{T}(side, side_offset, forward_offset) where {T}
        side in (:left, :right, :both) ||
            throw(ArgumentError("`side` must be :left, :right or :both, not $(repr(side))"))
        isfinite(side_offset) ||
            throw(ArgumentError("`side_offset` must be finite, not $side_offset"))
        isfinite(forward_offset) ||
            throw(ArgumentError("`forward_offset` must be finite, not $forward_offset"))
        return new{T}(side, side_offset, forward_offset)
    end
end
function Transverse(; side=:left, side_offset=0, forward_offset=0)
    # A zero offset takes the other's unit, so that only one needs a unit
    iszero(side_offset) && (side_offset = zero(forward_offset))
    iszero(forward_offset) && (forward_offset = zero(side_offset))
    o, f = promote(float(side_offset), float(forward_offset))
    return Transverse{typeof(o)}(side, o, f)
end

# A zero given without a unit stands for zero in any unit
_meander_convert(::Type{T}, x) where {T} = iszero(x) ? zero(T) : convert(T, x)

"""
    Paths.MeanderSpec(; bend_radius, pitch=2bend_radius, region=nothing,
        pattern=Paths.Transverse(), rows=:fewest)

How [`meander!(path, spec; to, length)`](@ref meander!) fills space with a meander. The
row count and row lengths are solved from the length the meander must have.

  - `bend_radius`: the radius of every turn.
  - `pitch`: the distance between the centerlines of adjacent rows, at least
    `2bend_radius`.
  - `region`: a `Rectangle` that the centerline must stay in, or `nothing` for no limit.
    The rendered trace extends half its width beyond the centerline. The coordinates are
    in the meander's frame: the origin is the end of the path before the meander, and the
    x-axis points along the path there.
  - `pattern`: the shape of the meander, [`Paths.Transverse`](@ref).
  - `rows`: the number of rows, or how to choose it. `:fewest`: the smallest row count that
    reaches the length inside `region`, which gives the tallest meander. `:most`: the
    largest row count that reaches the length before `to`, which gives the lowest.
"""
struct MeanderSpec{T <: Coordinate}
    bend_radius::T
    pitch::T
    region::Union{Nothing, Rectangle{T}}
    pattern::Transverse{T}
    rows::Union{Symbol, Int}
    function MeanderSpec{T}(r, s, region, pattern, rows) where {T <: Coordinate}
        r, s = convert(T, r), convert(T, s)
        (r > zero(r) && isfinite(r)) ||
            throw(ArgumentError("`bend_radius` must be positive and finite, not $r"))
        isfinite(s) || throw(ArgumentError("`pitch` must be finite, not $s"))
        # `pitch = 2bend_radius` given in other units can round to either side of it
        isapprox(s, 2r; rtol=1e-9) && (s = 2r)
        s >= 2r ||
            throw(ArgumentError("`pitch` must be at least 2bend_radius = $(2r), not $s"))
        (rows in (:fewest, :most) || (rows isa Integer && rows >= 2)) || throw(
            ArgumentError(
                "`rows` must be :fewest, :most or an integer of at least 2, not $rows"
            )
        )
        nmin = pattern.side === :both ? 3 : 2
        rows isa Integer &&
            isodd(rows) != isodd(nmin) &&
            throw(
                ArgumentError(
                    "`rows` = $rows is not possible with `side=$(repr(pattern.side))`, " *
                    "which needs an $(isodd(nmin) ? "odd" : "even") number of rows"
                )
            )
        pat = Transverse{T}(
            pattern.side,
            _meander_convert(T, pattern.side_offset),
            _meander_convert(T, pattern.forward_offset)
        )
        reg = isnothing(region) ? nothing : convert(Rectangle{T}, region)
        return new{T}(r, s, reg, pat, rows isa Symbol ? rows : Int(rows))
    end
end

function MeanderSpec(;
    bend_radius,
    pitch=2bend_radius,
    region=nothing,
    pattern=Transverse(),
    rows=:fewest
)
    r, s = promote(float(bend_radius), float(pitch))
    return MeanderSpec{typeof(r)}(r, s, region, pattern, rows)
end

# Space for the meander's rows on each side of the line to `to`. Throws if `region` doesn't
# contain that line.
function _meander_room(spec::MeanderSpec, d, tol)
    isnothing(spec.region) && return (; left=oneunit(d) * Inf, right=oneunit(d) * Inf)
    (; ll, ur) = spec.region
    (ll.x <= tol && ur.x >= d - tol && ll.y <= tol && ur.y >= -tol) || throw(
        ArgumentError(
            "`region` must contain the line from the end of the path to `to`, which runs " *
            "from (0, 0) to ($(_meander_fmt(d)), 0) in the meander's frame, but it spans " *
            "x from $(_meander_fmt(ll.x)) to $(_meander_fmt(ur.x)) and y from " *
            "$(_meander_fmt(ll.y)) to $(_meander_fmt(ur.y))."
        )
    )
    return (; left=ur.y, right=-ll.y)
end

_meander_min_rows(spec::MeanderSpec) = spec.pattern.side === :both ? 3 : 2

# +1 if the first row heads left, -1 if it heads right
_meander_sign(pattern::Transverse) = pattern.side === :right ? -1 : 1

# The distance to `to` that `n` rows need
_meander_span(spec::MeanderSpec, n) =
    2spec.bend_radius + (n - 1) * spec.pitch + 2abs(spec.pattern.forward_offset)

# The most rows that fit in the distance `d` to `to`, of any parity
_meander_max_rows(spec::MeanderSpec, d, tol) =
    d < _meander_span(spec, 1) - tol ? 0 :
    floor(Int, (d - _meander_span(spec, 1) + tol) / spec.pitch) + 1

# Row counts that fit in the distance `d` to `to`; empty if none does
function _meander_row_counts(spec::MeanderSpec, d, tol)
    nmax = _meander_max_rows(spec, d, tol)
    spec.rows isa Int && return (spec.rows):2:min(spec.rows, nmax)
    return _meander_min_rows(spec):2:nmax
end

# The rows' lengths depend on one free length `x` between `lo` and `hi`, and they add
# `base + k * x` to the straight to `to`; `hi < lo` if they don't fit in `room`. Each row
# and its turns add (π - 2)r more length than the distance they advance toward `to`.
function _meander_free(spec::MeanderSpec, n, room, tol)
    r = spec.bend_radius
    (; side, side_offset) = spec.pattern
    c = (π - 2) * r
    if side === :both
        # `x` is the end rows' mean length: they are x ± side_offset, and inner rows 2x + 2r
        o = side_offset
        return (;
            base=n * c + 2r * (n - 2),
            k=2(n - 1),
            lo=abs(o),
            hi=min(room.left - 2r - o, room.right - 2r + o)
        )
    end
    # Mirrored for `side=:right`, so that the rows reach toward `own`
    own, other = side === :left ? (room.left, room.right) : (room.right, room.left)
    n == 2 && return (; base=2c, k=2, lo=zero(r), hi=own - 2r)
    # `x` is the inner rows' length, and the end rows are x + o, so that the inner turns
    # reach y = o
    o = _meander_sign(spec.pattern) * side_offset
    return (;
        base=n * c + 2o,
        k=n,
        lo=max(zero(o), -o),
        hi=other < -o - tol ? -oneunit(r) * Inf : own - 2r - o
    )
end

# The added length `n` rows can make, as `(; min, max)`, with `max < min` if they don't fit
function _meander_range(spec::MeanderSpec, n, room, tol)
    (; base, k, lo, hi) = _meander_free(spec, n, room, tol)
    return (; min=base + k * lo, max=base + k * hi)
end

# Row lengths of `n` rows that add `e`, in the order the path takes them
function _meander_row_lengths(spec::MeanderSpec, n, e, room, tol)
    (; base, k, lo) = _meander_free(spec, n, room, tol)
    x = max((e - base) / k, lo)
    r, o = spec.bend_radius, spec.pattern.side_offset
    spec.pattern.side === :both && return [x + o; fill(2x + 2r, n - 2); x - o]
    n == 2 && return [x, x]
    o′ = _meander_sign(spec.pattern) * o
    return [x + o′; fill(x, n - 2); x + o′]
end

# How far the shortest meander with `n` rows reaches on each side of the line to `to`
function _meander_reach(spec::MeanderSpec, n)
    r, o = spec.bend_radius, spec.pattern.side_offset
    spec.pattern.side === :both && return (; left=2r + abs(o) + o, right=2r + abs(o) - o)
    o′ = n == 2 ? zero(o) : _meander_sign(spec.pattern) * o
    own, other = 2r + max(o′, zero(o′)), max(-o′, zero(o′))
    return spec.pattern.side === :left ? (; left=own, right=other) :
           (; left=other, right=own)
end

# The part of the shortest meander's added length that scales with `bend_radius`
_meander_bends(spec::MeanderSpec, n) =
    n * (π - 2) * spec.bend_radius +
    (spec.pattern.side === :both ? 2spec.bend_radius * (n - 2) : zero(spec.bend_radius))

"""
    Paths.meander_capacity(spec::Paths.MeanderSpec, d)

The smallest and largest length a meander with `spec` can add to a straight of length `d`,
as a tuple `(min_added, max_added)`. A [`meander!`](@ref) to a point `d` ahead of the
end of a path accepts `length`s from `d + min_added` to `d + max_added`. Without a
`region`, `max_added` is infinite. A `length` of exactly `d` also works, as a straight,
unless `spec.rows` is a number.

When `region` leaves little more space than the turns need, some lengths in between may be
out of reach; [`meander!`](@ref) then says which constraint fails.
"""
function meander_capacity(spec::MeanderSpec, d)
    d = convert(typeof(spec.bend_radius), d)
    isfinite(d) || throw(ArgumentError("`d` must be finite, not $d"))
    tol = _meander_tol(spec, d)
    room = _meander_room(spec, d, tol)
    ns = _meander_row_counts(spec, d, tol)
    if isempty(ns)
        n = spec.rows isa Int ? spec.rows : _meander_min_rows(spec)
        throw(
            ArgumentError(
                "`d` = $(_meander_fmt(d)) is too short for $n rows, which need at least " *
                "$(_meander_fmt(_meander_span(spec, n))) at " *
                _meander_x_parameters(spec) *
                "."
            )
        )
    end
    ranges = filter(
        rg -> rg.max >= rg.min - tol,
        [_meander_range(spec, n, room, tol) for n in ns]
    )
    isempty(ranges) && throw(
        ArgumentError(_meander_room_text(spec, first(ns), room) * " Enlarge `region`.")
    )
    return (minimum(rg -> rg.min, ranges), maximum(rg -> rg.max, ranges))
end

_meander_tol(spec, d) = 1e-9 * (abs(d) + spec.bend_radius)

# Adding zero turns -0.0 into 0.0. Integers print without the exponent that floats get from
# 1e6 up.
function _meander_fmt(x)
    v = round(x / oneunit(x); sigdigits=6) + 0
    return (1e6 <= abs(v) < 1e15 ? Int(v) : v) * unit(x)
end

# `x` rounded to the digits that messages show
_meander_round(x, mode=RoundNearest) = round(x / oneunit(x), mode; sigdigits=6) * oneunit(x)

# The parameters that set the distance rows need
function _meander_x_parameters(spec::MeanderSpec)
    r, s, f = spec.bend_radius, spec.pitch, spec.pattern.forward_offset
    iszero(f) &&
        return "`bend_radius` = $(_meander_fmt(r)) and `pitch` = $(_meander_fmt(s))"
    return "`bend_radius` = $(_meander_fmt(r)), `pitch` = $(_meander_fmt(s)) and " *
           "`forward_offset` = $(_meander_fmt(f))"
end

function _meander_room_text(spec::MeanderSpec, n, room)
    reach = _meander_reach(spec, n)
    sides = (
        "$(_meander_fmt(getproperty(reach, side))) to the $side" for
        side in (:left, :right) if getproperty(reach, side) > zero(reach.left)
    )
    return "`region` leaves no space for rows: they reach at least $(join(sides, " and ")) " *
           "of the line to `to`, but `region` leaves $(_meander_fmt(room.left)) to the " *
           "left and $(_meander_fmt(room.right)) to the right."
end

_meander_alt(
    spec::MeanderSpec{T};
    pitch=spec.pitch,
    pattern=spec.pattern,
    rows=spec.rows
) where {T} = MeanderSpec{T}(spec.bend_radius, pitch, spec.region, pattern, rows)

# Whether a meander with `spec` adds `e` to the straight of length `d` with some allowed row
# count, by the same test as `_solve_meander`
function _meander_fits(spec::MeanderSpec, d, e, room, tol)
    return any(_meander_row_counts(spec, d, tol)) do n
        rg = _meander_range(spec, n, room, tol)
        return rg.min - tol <= e <= rg.max + tol
    end
end

# A request that no meander fits: `spec` adding `added` to the straight of length
# `distance` to `to`, with `room` on each side. `asked` describes the requested length.
struct MeanderRequest{T <: Coordinate}
    spec::MeanderSpec{T}
    distance::T
    added::T
    room::@NamedTuple{left::T, right::T}
    tol::T
    asked::String
end

_meander_fits(req::MeanderRequest, spec=req.spec; added=req.added, room=req.room) =
    _meander_fits(spec, req.distance, added, room, req.tol)

# The distance to `to` nearest the requested one, inside `region`, at which a meander with
# `spec` (or a straight, if `rows` isn't fixed) has the requested length, as a remedy, or
# `nothing`. The range of added lengths for a row count doesn't depend on the distance, so
# for each count the distances that work form an interval. The distance is rounded away
# from the requested one to the digits that messages show, and checked again after rounding.
function _meander_move_to(req::MeanderRequest)
    (; spec, distance, room) = req
    d, ℓ = distance, distance + req.added
    dmax = isnothing(spec.region) ? oneunit(d) * Inf : spec.region.ur.x
    candidates = typeof(d)[]
    spec.rows isa Symbol && zero(ℓ) < ℓ <= dmax && push!(candidates, ℓ)
    n = spec.rows isa Int ? spec.rows : _meander_min_rows(spec)
    while true
        rg = _meander_range(spec, n, room, _meander_tol(spec, d))
        hi = min(dmax, ℓ - rg.min)
        # Each further row needs more distance and leaves less of the length for it
        _meander_span(spec, n) > hi && break
        lo = max(_meander_span(spec, n), ℓ - rg.max)
        lo <= hi && push!(candidates, clamp(d, lo, hi))
        # Without a limit on row height, the first count that works is the nearest
        (spec.rows isa Int || (lo <= hi && isinf(rg.max))) && break
        n += 2
    end
    for d′ in sort!(candidates; by=x -> abs(x - d))
        d′ = _meander_round(d′, d′ > d ? RoundUp : RoundDown)
        tol = _meander_tol(spec, d′)
        straight = spec.rows isa Symbol && abs(ℓ - d′) <= tol
        (zero(d′) < d′ <= dmax && d′ != d) || continue
        (straight || _meander_fits(spec, d′, ℓ - d′, room, tol)) &&
            return "move `to` $(_meander_fmt(d′)) ahead"
    end
    return nothing
end

# `bend_radius` reduced to `r′`, rounded down to the digits that messages show, as a remedy
# if it makes the meander fit, or `nothing`. A `pitch` of `2bend_radius` shrinks with it.
function _meander_radius_remedy(req::MeanderRequest{T}, r′) where {T}
    (; spec, distance, added, room) = req
    r, s = spec.bend_radius, spec.pitch
    r′ = _meander_round(r′, RoundDown)
    zero(r′) < r′ < r || return nothing
    alt = MeanderSpec{T}(r′, s == 2r ? 2r′ : s, spec.region, spec.pattern, spec.rows)
    _meander_fits(alt, distance, added, room, _meander_tol(alt, distance)) || return nothing
    return "reduce `bend_radius` to $(_meander_fmt(r′))"
end

# The first row count in `counts` with which the meander fits, as a remedy, or `nothing`
function _meander_rows_remedy(req::MeanderRequest, counts)
    k = findfirst(n -> _meander_fits(req, _meander_alt(req.spec; rows=n)), counts)
    return isnothing(k) ? nothing : "use $(counts[k]) rows"
end

_meander_fewer_rows(spec::MeanderSpec) = (spec.rows - 2):-2:_meander_min_rows(spec)

_meander_add!(remedies, remedy) = isnothing(remedy) || push!(remedies, remedy)

_meander_join(remedies) =
    uppercasefirst(join(remedies, ", ", length(remedies) == 2 ? " or " : ", or "))

_meander_message(msg, remedies) =
    isempty(remedies) ? msg : msg * " " * _meander_join(remedies) * "."

# Names the first constraint that fails, and the changes that each make the meander fit by
# themselves, checked with the solver's own test
function _meander_failure(req::MeanderRequest, ns, ranges)
    (; spec, added, tol) = req
    n₀ = spec.rows isa Int ? spec.rows : _meander_min_rows(spec)
    # The shortest meander with `n₀` rows, which doesn't depend on `room`
    emin₀ = _meander_range(spec, n₀, req.room, tol).min
    spec.rows isa Symbol && added < -tol && return _meander_below_distance_message(req)
    added < emin₀ - tol && return _meander_short_message(req, n₀, emin₀)
    isempty(ns) && return _meander_close_message(req, n₀)
    fit = findall(rg -> rg.max >= rg.min - tol, ranges)
    isempty(fit) && return _meander_room_message(req, n₀)
    k = argmax(i -> ranges[i].max, fit)
    added > ranges[k].max && return _meander_long_message(req, ns[k], ranges[k].max)
    return _meander_gap_message(req, ns[fit], ranges[fit])
end

# The length is below the distance to `to`, and `rows` isn't fixed
function _meander_below_distance_message(req::MeanderRequest)
    msg =
        "a meander to `to`, $(_meander_fmt(req.distance)) ahead, must be at least that " *
        "long, but $(req.asked)."
    remedies = ["increase the length"]
    _meander_add!(remedies, _meander_move_to(req))
    return _meander_message(msg, remedies)
end

# The length is below the shortest meander with the fewest rows allowed, `n`
function _meander_short_message(req::MeanderRequest, n, emin)
    (; spec, distance, added, tol) = req
    r = spec.bend_radius
    msg =
        "a meander to `to`, $(_meander_fmt(distance)) ahead, must be at least " *
        "$(_meander_fmt(distance + emin)) long with $n rows at `bend_radius` = " *
        "$(_meander_fmt(r)), but $(req.asked)."
    remedies = String[]
    _meander_fits(req; added=emin) && push!(remedies, "increase the length")
    # Only the turns' part of the shortest meander scales with `bend_radius`
    fixed = emin - _meander_bends(spec, n)
    added > fixed + tol && _meander_add!(
        remedies,
        _meander_radius_remedy(req, r * (added - fixed) / (emin - fixed))
    )
    if spec.rows isa Int
        _meander_add!(remedies, _meander_rows_remedy(req, _meander_fewer_rows(spec)))
        abs(added) <= tol && push!(remedies, "use `rows=:fewest` for a straight")
    end
    _meander_add!(remedies, _meander_move_to(req))
    return _meander_message(msg, remedies)
end

# `to` is too close for the fewest rows allowed, `n`
function _meander_close_message(req::MeanderRequest, n)
    (; spec, distance) = req
    (; bend_radius, pitch, pattern, rows) = spec
    r = bend_radius
    need = _meander_fmt(_meander_span(spec, n))
    msg =
        rows isa Int ?
        "$rows rows need `to` at least $need ahead of the end of the path, but it is " *
        "$(_meander_fmt(distance)) ahead." :
        "`to` is $(_meander_fmt(distance)) ahead of the end of the path, too close for a " *
        "meander with `side=$(repr(pattern.side))`, which needs at least $need at " *
        _meander_x_parameters(spec) *
        "."
    remedies = String[]
    _meander_add!(remedies, _meander_move_to(req))
    rows isa Int &&
        _meander_add!(remedies, _meander_rows_remedy(req, _meander_fewer_rows(spec)))
    rows isa Symbol &&
        pitch > 2r &&
        _meander_fits(req, _meander_alt(spec; pitch=2r)) &&
        push!(remedies, "reduce `pitch`")
    # The radius at which `n` rows just fit before `to`
    width = distance - 2abs(pattern.forward_offset)
    r′ = pitch == 2r ? width / 2n : (width - (n - 1) * pitch) / 2
    _meander_add!(remedies, _meander_radius_remedy(req, r′))
    return _meander_message(msg, remedies)
end

# No allowed row count has room for its rows in `region`
function _meander_room_message(req::MeanderRequest, n)
    (; spec, added, room, tol) = req
    r = spec.bend_radius
    remedies = String[]
    no_limit = (; left=oneunit(r) * Inf, right=oneunit(r) * Inf)
    _meander_fits(req; room=no_limit) && push!(remedies, "enlarge `region`")
    # The radius at which the rows just fit on the sides that their turns reach
    reach = _meander_reach(spec, n)
    sides = spec.pattern.side === :both ? (:left, :right) : (spec.pattern.side,)
    r′ =
        r +
        minimum(getproperty(room, side) - getproperty(reach, side) for side in sides) / 2
    _meander_add!(remedies, _meander_radius_remedy(req, r′))
    spec.rows isa Int &&
        abs(added) <= tol &&
        push!(remedies, "use `rows=:fewest` for a straight")
    _meander_add!(remedies, _meander_move_to(req))
    return _meander_message(_meander_room_text(spec, n, room), remedies)
end

# The length is above the longest meander that fits, which `n` rows make. A change is
# offered only if it reaches the length by itself. Enlarging `region` always can.
function _meander_long_message(req::MeanderRequest{T}, n, emax) where {T}
    (; spec, distance, room) = req
    (; bend_radius, pitch, pattern, rows) = spec
    r = bend_radius
    remedies = ["enlarge `region`"]
    _meander_add!(remedies, _meander_move_to(req))
    if rows isa Int
        more = (rows + 2):2:_meander_max_rows(spec, distance, req.tol)
        _meander_add!(remedies, _meander_rows_remedy(req, more))
    else
        pitch > 2r &&
            _meander_fits(req, _meander_alt(spec; pitch=2r)) &&
            push!(remedies, "reduce `pitch`")
    end
    if pattern.side !== :both
        other = pattern.side === :left ? :right : :left
        mirrored = Transverse{T}(other, pattern.side_offset, pattern.forward_offset)
        _meander_fits(req, _meander_alt(spec; pattern=mirrored)) &&
            push!(remedies, "use `side=:$other`")
        # The `side_offset` that centers the meander in `region`. With an unbounded side
        # there is none, and the other side covers that case.
        if rows isa Symbol && isfinite(room.left) && isfinite(room.right)
            o = _meander_round((room.left - room.right) / 2)
            both = Transverse{T}(:both, o, pattern.forward_offset)
            _meander_fits(req, _meander_alt(spec; pattern=both)) && push!(
                remedies,
                abs(o) <= req.tol ? "use `side=:both`" :
                "use `side=:both` with `side_offset` = $(_meander_fmt(o))"
            )
        end
    end
    msg =
        "a meander to `to`, $(_meander_fmt(distance)) ahead, can be at most " *
        "$(_meander_fmt(distance + emax)) long with $n rows at `pitch` = " *
        "$(_meander_fmt(pitch)) in `region`, but $(req.asked)."
    return _meander_message(msg, remedies)
end

# Names the row counts on either side of the requested length
function _meander_gap_message(req::MeanderRequest, ns, ranges)
    (; distance, added) = req
    below = findlast(rg -> rg.max < added, ranges)
    above = findfirst(rg -> rg.min > added, ranges)
    counts = join(
        (
            "$(ns[k]) rows give $(_meander_fmt(distance + ranges[k].min)) to " *
            "$(_meander_fmt(distance + ranges[k].max))" for
            k in (below, above) if !isnothing(k)
        ),
        ", "
    )
    return "$(req.asked), but no row count gives a meander of that length to `to`, " *
           "$(_meander_fmt(distance)) ahead: $counts. Change the length, or enlarge " *
           "`region`."
end

# Row count and row lengths for a meander adding `e` to the straight of length `d`, and the
# straights before and after it. `asked` describes the requested length for messages.
function _solve_meander(spec::MeanderSpec, d, e, asked)
    r, s, f = spec.bend_radius, spec.pitch, spec.pattern.forward_offset
    tol = _meander_tol(spec, d)
    room = _meander_room(spec, d, tol)
    ns = _meander_row_counts(spec, d, tol)
    ranges = [_meander_range(spec, n, room, tol) for n in ns]
    fits = findall(rg -> rg.min - tol <= e <= rg.max + tol, ranges)
    if isempty(fits)
        req = MeanderRequest(spec, d, e, room, tol, asked)
        throw(ArgumentError(_meander_failure(req, ns, ranges)))
    end
    n = ns[spec.rows === :most ? last(fits) : first(fits)]
    # At the extremes of the range, rounding leaves lengths of about 1e-14 that would
    # become degenerate segments
    S = typeof(d)
    rows = _nonnegligible_length.(_meander_row_lengths(spec, n, e, room, tol), S)
    half_slack = (d - 2r - (n - 1) * s) / 2
    a = _nonnegligible_length(half_slack + f, S)
    b = _nonnegligible_length(half_slack - f, S)
    return n, rows, a, b
end

"""
    meander!(path::Path, spec::Paths.MeanderSpec, sty=nextstyle(path);
        to, length=nothing, total_length=nothing)

Extend `path` to the point `to` with a meander, solving the row count and row lengths from
`spec` (see [`Paths.MeanderSpec`](@ref)). Give the meander's `length`, or the
`total_length` of `path` once it's added. `to` must lie straight ahead of the end of
`path`, which then ends at `to` with its direction unchanged. The first new segment has the
style `sty`, which must be given if `path` has no style yet, and later segments continue
from it as with [`straight!`](@ref). So a taper style tapers over the first new segment
only, which can be a short straight before the first turn. A `length` equal to the
distance to `to` gives a straight, unless `spec.rows` is a number.

Lengths are matched to within `1e-9 * (d + bend_radius)`, where `d` is the distance to
`to`, and rows or straights shorter than 1e-9 μm are left out. `to` may lie up to 1 nm off
the line ahead of the path, which then ends at the nearest point on that line. For an end
point off that line, use `meander!(path, endpoint, len, nseg, r)`, where `len` is the
`total_length` of `path` once the meander is added and the meander makes `2nseg` U-turns.

If no meander fits, throws an `ArgumentError` that names the constraint, and the changes
to one input that would each make the meander fit.
[`Paths.meander_capacity`](@ref) gives the range of lengths that fit.

```julia
spec = Paths.MeanderSpec(
    bend_radius=30μm,
    region=Rectangle(Point(-50μm, -50μm), Point(650μm, 600μm))
)
pa = Path(μm)
meander!(pa, spec, Paths.Trace(2μm); to=Point(600μm, 0μm), length=2500μm)
```

This path starts at the origin heading along x, so the meander's frame, in which `region`
is given, is the same as the path's coordinates. `to` is always in the path's coordinates.
"""
function meander!(
    path::Path{T},
    spec::MeanderSpec,
    sty::Style=nextstyle(path);
    to::Point,
    length=nothing,
    total_length=nothing
) where {T}
    isnothing(length) == isnothing(total_length) &&
        throw(ArgumentError("give exactly one of `length` and `total_length`"))
    ℓ = convert(T, isnothing(length) ? total_length - pathlength(path) : length)
    isfinite(ℓ) || throw(ArgumentError("the meander's length must be finite, not $ℓ"))
    asked =
        isnothing(length) ?
        "`total_length` = $(_meander_fmt(convert(T, total_length))) leaves " *
        "$(_meander_fmt(ℓ)) for the meander" : "the length requested is $(_meander_fmt(ℓ))"
    d, v = transformappend(path, convert(Point{T}, to))
    abs(v) <= DeviceLayout.onenanometer(T) || throw(
        ArgumentError(
            "`to` must lie straight ahead of the end of the path, but it is " *
            "$(_meander_fmt(abs(v))) to the $(v > zero(v) ? "left" : "right") of that line" *
            ". For an end point off that line, use `meander!(path, endpoint, len, nseg, r)`."
        )
    )
    d > zero(d) ||
        throw(ArgumentError("`to` must lie ahead of the end of the path, not behind it"))
    # In the path's unit, so that error messages use one unit
    spec =
        MeanderSpec{T}(spec.bend_radius, spec.pitch, spec.region, spec.pattern, spec.rows)
    tol = _meander_tol(spec, d)
    if spec.rows isa Symbol && abs(ℓ - d) <= tol
        _meander_room(spec, d, tol) # `region` must still contain the straight
        straight!(path, d, sty)
        return path
    end
    n, rows, a, b = _solve_meander(spec, d, ℓ - d, asked)
    r, s = spec.bend_radius, spec.pitch
    σ = _meander_sign(spec.pattern)
    # `sty` for the first new segment only; later ones take `nextstyle`, so a taper
    # happens once
    if a > zero(a)
        straight!(path, a, sty)
        turn!(path, σ * 90°, r)
    else
        turn!(path, σ * 90°, r, sty)
    end
    for (k, h) in enumerate(rows)
        h > zero(h) && straight!(path, h)
        k == n && break
        # Odd rows head toward σ, so the U-turn after them turns against σ
        σᵤ = isodd(k) ? -σ : σ
        if s == 2r
            turn!(path, σᵤ * 180°, r)
        else
            turn!(path, σᵤ * 90°, r)
            straight!(path, s - 2r)
            turn!(path, σᵤ * 90°, r)
        end
    end
    turn!(path, (isodd(n) ? -σ : σ) * 90°, r)
    b > zero(b) && straight!(path, b)
    return path
end
