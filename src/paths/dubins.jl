# Shortest forward paths with bounded curvature between oriented points (Dubins, 1957).
# Everything here works in a frame where the start pose is (0, 0, 0), lengths are normalized
# by the turning radius, and angles are in radians.
#
# Candidates are built from tangents between the unit turning circles at each end, rather
# than the expanded closed forms of Shkel & Lumelsky (2001). The closed forms compute squared
# straight lengths like `2 - 2cos(a - b) + ...`, whose cancellation leaves absolute error of
# order eps that `sqrt` amplifies to ~sqrt(eps) for short straights and near-boundary
# configurations. The tangent construction only takes differences of coordinates, keeping
# endpoint error at roundoff level.

# Fixed order so that ties between equal-length words are broken reproducibly
const _DUBINS_WORDS = (:LSL, :RSR, :LSR, :RSL, :RLR, :LRL)

struct DubinsSolution
    word::Symbol
    params::NTuple{3, Float64} # Turn angles for L/R, normalized length for S
    length::Float64
end

# Center of the left (s = 1) or right (s = -1) unit turning circle at pose (x, y, h)
_dubins_center(x, y, h, s) = (x - s * sin(h), y + s * cos(h))

# Heading at a point on a unit circle turning with handedness s, from the center offset
# (point - center) = s * (sin h, -cos h)
_dubins_heading(u, s) = atan(s * u[1], -s * u[2])

# Candidate parameters for `word` to reach (x, y, φ), or an empty tuple if infeasible.
# Two-circle CCC words have two candidates (the middle circle on either side).
function _dubins_word(word::Symbol, x, y, φ)
    w = String(word)
    s1 = w[1] == 'L' ? 1 : -1
    s3 = w[3] == 'L' ? 1 : -1
    a = _dubins_center(0.0, 0.0, 0.0, s1)
    b = _dubins_center(x, y, φ, s3)
    D = (b[1] - a[1], b[2] - a[2])
    dist = hypot(D...)
    if w[2] == 'S'
        if s1 == s3 # Outer tangent, parallel to the line between centers
            p = dist
            h = atan(D[2], D[1])
        else # Inner tangent, crossing the line between centers
            dist < 2 && return ()
            p = sqrt((dist - 2) * (dist + 2))
            h = atan(D[2], D[1]) + s1 * atan(2.0, p)
        end
        return ((mod2pi(s1 * h), p, mod2pi(s3 * (φ - h))),)
    end
    # CCC: middle circle of opposite handedness touches both end circles
    dist > 4 && return ()
    height = sqrt(max((2 - dist / 2) * (2 + dist / 2), 0.0))
    n = iszero(dist) ? (0.0, 1.0) : (-D[2] / dist, D[1] / dist)
    return map((1, -1)) do side
        c = (a[1] + D[1] / 2 + side * height * n[1], a[2] + D[2] / 2 + side * height * n[2])
        h1 = _dubins_heading(((c[1] - a[1]) / 2, (c[2] - a[2]) / 2), s1)
        # The second tangent point is (b + c) / 2, seen from the middle circle
        h2 = _dubins_heading(((b[1] - c[1]) / 2, (b[2] - c[2]) / 2), -s3)
        return (mod2pi(s1 * h1), mod2pi(s1 * (h1 - h2)), mod2pi(s3 * (φ - h2)))
    end
end

# Pose reached from (0, 0, 0) by following `word` with parameters `params`
function _dubins_endpose(word::Symbol, params)
    x, y, h = 0.0, 0.0, 0.0
    for (c, v) in zip(String(word), params)
        if c == 'L'
            x, y, h = x + sin(h + v) - sin(h), y - cos(h + v) + cos(h), h + v
        elseif c == 'R'
            x, y, h = x - sin(h - v) + sin(h), y + cos(h - v) - cos(h), h - v
        else
            sh, ch = sincos(h)
            x, y = x + v * ch, y + v * sh
        end
    end
    return x, y, h
end

function _dubins_error(word, params, x, y, φ)
    xe, ye, he = _dubins_endpose(word, params)
    return max(hypot(xe - x, ye - y), abs(rem2pi(he - φ, RoundNearest)))
end

"""
    dubins_path(x, y, φ)

Shortest Dubins path from `(0, 0)` with heading `0` to `(x, y)` with heading `φ`, where
lengths are normalized by the turning radius and angles are in radians.

Returns a `DubinsSolution`. Each candidate is checked by forward propagation, so a
candidate that does not reproduce the target pose is never selected.
"""
function dubins_path(x::Real, y::Real, φ::Real)
    x, y, φ = Float64(x), Float64(y), Float64(φ)
    scale = 1 + hypot(x, y)
    roundoff = 64 * eps(Float64) * scale
    δ = 1e-9
    best = nothing
    for word in _DUBINS_WORDS
        for params in _dubins_word(word, x, y, φ)
            err = _dubins_error(word, params, x, y, φ)
            err > sqrt(eps(Float64)) * scale && continue
            # Roundoff can turn a parameter that should be zero into a tiny positive value
            # or (through `mod2pi`) into a value just below 2π, which would draw a spurious
            # full loop. Such a parameter is zeroed only if that reproduces the target about
            # as well. A genuine near-2π loop fails that test: dropping it moves the endpoint
            # by about the loop deficit, far more than roundoff.
            for i = 1:3
                v = params[i]
                iszero(v) && continue
                if v < δ || (String(word)[i] != 'S' && v > 2π - δ)
                    alt = Base.setindex(params, 0.0, i)
                    alt_err = _dubins_error(word, alt, x, y, φ)
                    if alt_err <= max(2 * err, roundoff)
                        params, err = alt, alt_err
                    end
                end
            end
            len = sum(params)
            # Replace only if meaningfully shorter, so ties go to the earlier word
            if isnothing(best) || len < best.length - 1e-12 * scale
                best = DubinsSolution(word, params, len)
            end
        end
    end
    isnothing(best) && error("No Dubins path found to ($x, $y, $φ); this is a bug.")
    return best
end
