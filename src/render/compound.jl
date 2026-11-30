# The subsegments of a compound segment as nodes, each with `s` pinned to its span.
function _compound_pinned_nodes(f::Paths.CompoundSegment{T}, s::Paths.Style) where {T}
    starts = cumsum([zero(T); pathlength.(f.segments[1:(end - 1)])])
    stops = starts .+ pathlength.(f.segments)
    # Zero-length subsegments (e.g. zero-angle turns) carry no geometry; skip them
    # so their coincident endpoints don't trip the closed-segment check (issue #269).
    return [
        Paths.Node(se, Paths.pin(s; start=l0, stop=l)) for
        (se, l0, l) in zip(f.segments, starts, stops) if !iszero(pathlength(se))
    ]
end
