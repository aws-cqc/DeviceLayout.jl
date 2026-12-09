"""
    mutable struct Turn{T} <: ContinuousSegment{T}

A circular turn is parameterized by the turn angle `α` and turning radius `r`.
It begins at a point `p0` with initial angle `α0`.
"""
mutable struct Turn{T} <: ContinuousSegment{T}
    α::typeof(1.0°)
    r::T
    p0::Point{T}
    α0::typeof(1.0°)
    # Store r ≥ 0: a negative radius is the same arc turning the other way. Heading,
    # pathlength and offset code assume r ≥ 0.
    Turn{T}(α, r, p0, α0) where {T} =
        r < zero(r) ? new{T}(-α, -r, p0, α0) : new{T}(α, r, p0, α0)
end
function (s::Turn)(t)
    # assuming s.α not zero
    x = ifelse(s.r == zero(s.r), typeof(s.r)(one(s.r)), s.r) # guard against div by zero
    cen = s.p0 + Point(-s.r * sign(s.α)sin(s.α0), s.r * sign(s.α)cos(s.α0))
    return cen + Point(
        s.r * (cos(s.α0) * sin(t / x) + sign(s.α) * sin(s.α0) * cos(t / x)),
        s.r * (sin(s.α0) * sin(t / x) - sign(s.α) * cos(s.α0) * cos(t / x))
    )
end

"""
    Turn(α, r::T; p0::Point=Point(zero(T), zero(T)), α0=0.0°) where {T<:Coordinate}

Outer constructor for `Turn` segments.
"""
Turn(α, r::T; p0::Point=Point(zero(T), zero(T)), α0=0.0°) where {T <: Coordinate} =
    Turn{T}(α, r, p0, α0)
Turn(α, r::T, p0::Point{T}, α0) where {T} = Turn{T}(α, r, p0, α0)
# Converting coordinates rounds them. A turn and its reverse must still settle into the same
# pair afterwards (see `settled_left_turn`), so the converted turn is taken from the
# converted settled turn. Integer coordinates can't hold that turn's start point, so they
# take the fields as they are.
function convert(::Type{Turn{T}}, x::Turn) where {T}
    T <: FloatCoordinate || return Turn{T}(x.α, T(x.r), convert(Point{T}, x.p0), x.α0)
    settled, flipped = settled_left_turn(x)
    y = Turn{T}(settled.α, T(settled.r), convert(Point{T}, settled.p0), settled.α0)
    return flipped ? reverse(y) : y
end
convert(::Type{Turn{T}}, x::Turn{T}) where {T} = copy(x)
convert(::Type{Segment{T}}, x::Turn) where {T} = convert(Turn{T}, x)
copy(s::Turn{T}) where {T} = Turn{T}(s.α, s.r, s.p0, s.α0)

function Base.:(==)(a::Turn, b::Turn)
    return a.α == b.α && a.r == b.r && a.p0 == b.p0 && (a.α0 % 360° == b.α0 % 360°)
end

function Base.hash(a::Turn, h::UInt)
    um = unit(DeviceLayout.onemicron(a.r))
    h = hash(Turn, h)
    h = hash(1um, h) # Unitful and unitless segments are not equal
    h = hash(a.α, h)
    h = hash(ustrip(um, a.r), h)  # Workaround Unitful.jl issue #379
    h = hash(ustrip(um, a.p0), h) # Same segment hash for different units
    return hash(a.α0 % 360°, h)
end

pathlength(s::Turn{T}) where {T} = convert(T, abs(s.r * s.α))
p0(s::Turn) = s.p0
α0(s::Turn) = s.α0
# positive curvature radius is a left handed turn, negative right handed.
curvatureradius(s::Turn, length) = s.α > zero(s.α) ? s.r : -s.r
summary(s::Turn) = "Turn by $(s.α) with radius $(s.r)"
function curvaturecenter(s::Turn{T}) where {T}
    return p0(s) + curvatureradius(s, zero(T)) * Point(-sin(α0(s)), cos(α0(s)))
end

function pathlength_nearest(seg::Paths.Turn, pt::Point)
    dir = sign(seg.α)
    # get pt relative to center of turn circle
    pt_rel = pt - curvaturecenter(seg)

    # find out whether point is in the sector of the turn
    # value in [0, 2π] if CCW, [-2π, 0] if CW
    rnd = (dir < 0 ? RoundUp : RoundDown)
    α_s = rem2pi(atan(pt_rel.y, pt_rel.x), rnd)

    dα = rem2pi(α_s - (α0(seg) - dir * 90°), rnd)
    dα_1 = rem2pi(seg.α - dα, rnd)

    in_sector = (abs(dα) < abs(seg.α)) || abs(seg.α) > 2π
    in_sector && return seg.r * abs(dα)

    p0_nearest = abs(rem2pi(dα, RoundNearest)) < abs(rem2pi(dα_1, RoundNearest))
    return seg.r * (p0_nearest ? 0 : uconvert(NoUnits, abs(seg.α)))
end

"""
    setp0!(s::Turn, p::Point)

Set the p0 of a turn.
"""
setp0!(s::Turn, p::Point) = s.p0 = p

"""
    setα0!(s::Turn, α0′)

Set the starting angle of a turn.
"""
setα0!(s::Turn, α0′) = s.α0 = α0′

α1(s::Turn) = s.α0 + s.α

# The fields of the reverse of the turn with fields (α, r, p0, α0).
#
# Reversing shifts the heading by `α ± 180°` and the start point by the turn's chord. The
# reversed turn's heading shift is the exact negation of this one, and once the heading has
# settled, so is its chord. A floating-point `x + y - y` stops changing after the first round
# trip (Reiser and Knuth; Theorem 5 of Goldberg, "What every computer scientist should know
# about floating-point arithmetic"), so although reversing twice need not return the same
# bits, reversals settle into a pair of turns that reverse into each other bit for bit.
# `settled_left_turn` relies on this: an algebraically equivalent way of writing either
# shift can break it. `normal0` is `_left_normal(α0)`, and the reversed heading's normal is
# returned with the fields, so that a sequence of reversals calculates each normal once.
function reversed_fields(α, r, p0, α0, normal0=_left_normal(α0))
    α0_rev = α0 + (α + copysign(180.0°, α))
    normal_rev = _left_normal(α0_rev)
    chord = (r * sign(α)) * (normal0 + normal_rev)
    return (-α, r, p0 + chord, α0_rev), normal_rev
end
_left_normal(θ) = ((s, c) = sincos(θ); Point(-s, c))

# The left-turning member of the pair of turns that reversals of `s` settle into, and
# whether it runs opposite to `s`. Every turn reached from `s` by reversing settles into the
# same pair, so points calculated from the returned turn are the same bits for all of them.
# The pair is in floating point, since integer coordinates can't hold its start points.
function settled_left_turn(s::Turn{T}) where {T}
    # One round trip settles the heading and nearly always the start point, which a sum
    # at a rounding boundary can leave one more round trip from settling. A right turn
    # takes one more reversal to the left turn of the pair.
    flipped = signbit(s.α)
    fields, normal = (s.α, s.r, s.p0, s.α0), _left_normal(s.α0)
    for _ = 1:(flipped ? 5 : 4)
        fields, normal = reversed_fields(fields..., normal)
    end
    return Turn{float(T)}(fields...), flipped
end

# A turn and its reverse must still settle into the same pair after both are transformed,
# so the transformed turn is taken from the transformed settled turn. Turns with integer
# coordinates use the `Segment` method.
function transform(x::Turn{<:FloatCoordinate}, f::Transformation)
    settled, flipped = settled_left_turn(x)
    y = invoke(transform, Tuple{Segment, Transformation}, settled, f)
    return flipped ? reverse(y) : y
end

"""
    turn!(p::Path, α, r::Coordinate, sty::Style=nextstyle(p))

Turn a path `p` by angle `α` with a turning radius `r` in the current direction.
Positive angle turns left. By default, we take the last continuous style in the path.
"""
function turn!(p::Path, α, r::Coordinate, sty::Style=nextstyle(p))
    T = coordinatetype(p)
    dimension(T) != dimension(typeof(r)) && throw(DimensionError(T(1), r))
    !isempty(p) &&
        (segment(last(p)) isa Paths.Corner) &&
        error("`Paths.Straight` segments must follow `Paths.Corner`s.")
    seg = Turn{T}(α, r, p1(p), α1(p))
    push!(p, Node(seg, convert(ContinuousStyle, sty)))
    return nothing
end

"""
    turn!(p::Path, str::String, r::Coordinate, sty::Style=nextstyle(p))

Turn a path `p` with direction coded by string `str`:

  - "l": turn by 90° (left)
  - "r": turn by -90° (right)
  - "lrlrllrrll": do those turns in that order

By default, we take the last continuous style in the path.
"""
function turn!(p::Path, str::String, r::Coordinate, sty::Style=nextstyle(p))
    T = coordinatetype(p)
    dimension(T) != dimension(typeof(r)) && throw(DimensionError(T(1), r))
    !isempty(p) &&
        (segment(last(p)) isa Paths.Corner) &&
        error("`Paths.Straight` segments must follow `Paths.Corner`s.")
    for ch in str
        if ch == 'l'
            α = 90°
        elseif ch == 'r'
            α = -90°
        else
            error("Unrecognizable turn command.")
        end
        seg = Turn{T}(α, r, p1(p), α1(p))
        # convert takes NoRender() → NoRenderContinuous()
        push!(p, Node(seg, convert(ContinuousStyle, sty)))
    end
    return nothing
end

function _split(seg::Turn{T}, x) where {T}
    r, α = seg.r, seg.α
    α1 = sign(α) * x / r
    α2 = α - α1
    s1 = Turn{T}(α1, seg.r, seg.p0, seg.α0)
    s2 = Turn{T}(α2, seg.r, seg(x), seg.α0 + α1)
    return s1, s2
end

direction(s::Turn, t) = iszero(s.α) ? s.α0 : s.α0 + s.α * (t / pathlength(s))
