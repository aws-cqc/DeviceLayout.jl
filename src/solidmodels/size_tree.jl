# ─── Search for the control point that gives the smallest mesh size ──────────
#
# With one grading exponent α and mesh scale s, the size at distance d from a control point of
# size h is `h * max(s, (d/h)^α)` (see `MeshSized`). Raised to the power 2/α, that is
#
#     max(h^(2/α) * s^(2/α), h^(2(1-α)/α) * d²)
#
# so the point that gives the smallest size is a nearest neighbor under a fixed weight per
# point. One tree over the points of every h finds it, however many different h there are, and
# comparing powers of sizes instead of sizes leaves no power to compute per point.

# Below this exponent, h^(2/α) and s^(2/α) can overflow or underflow, so sizes are compared
# as they are.
const _MIN_POWER_α = 0.1

const _SIZE_TREE_LEAF_POINTS = 16

# With this many sizes or fewer, the search saves too little over querying the KDTree of each.
const _MAX_SIZES_WITHOUT_SEARCH = 2

struct _SizeTreeNode
    lo::SVector{3, Float64}
    hi::SVector{3, Float64}
    floor_weight::Float64    # Smallest of the node's points
    distance_weight::Float64 # Smallest of the node's points
    points::UnitRange{Int}
    right::Int               # Right child, 0 in a leaf. The left child is the next node.
end

"""
    struct SizeTree
    SizeTree(α, points, h)

Tree over control `points` with sizes `h` (one per point) and a common grading exponent `α`,
for [`smallest_size_candidates`](@ref). With one or two different sizes there is nothing to gain
from a search, so the tree holds only those sizes, and no points or nodes.
"""
struct SizeTree
    α::Float64
    power::Float64 # Sizes are compared raised to this power
    points::Vector{SVector{3, Float64}}
    h::Vector{Float64}
    floor_weight::Vector{Float64}
    distance_weight::Vector{Float64}
    nodes::Vector{_SizeTreeNode}
end

function SizeTree(α, points, h)
    power = α < _MIN_POWER_α ? 1.0 : 2 / α
    sizes = unique(h)
    if length(sizes) <= _MAX_SIZES_WITHOUT_SEARCH
        return SizeTree(α, power, [], sizes, [], [], [])
    end
    order = collect(eachindex(points))
    floor_weight = h .^ power
    distance_weight = h .^ (power * (1 - α))
    nodes = _SizeTreeNode[]
    function build!(span)
        members = view(order, span)
        lo = reduce((a, b) -> min.(a, b), (points[i] for i in members))
        hi = reduce((a, b) -> max.(a, b), (points[i] for i in members))
        weights = (
            minimum(i -> floor_weight[i], members),
            minimum(i -> distance_weight[i], members)
        )
        push!(nodes, _SizeTreeNode(lo, hi, weights..., span, 0))
        length(span) <= _SIZE_TREE_LEAF_POINTS && return nothing
        node = length(nodes)
        dim = argmax(hi - lo)
        # Sorted in full because `partialsort!` doesn't promise to partition the points around
        # the middle one. If the boxes of the halves overlap, the search is right but slow.
        sort!(members; by=i -> points[i][dim])
        middle = (first(span) + last(span)) ÷ 2
        build!(first(span):middle)
        right = length(nodes) + 1
        build!((middle + 1):last(span))
        nodes[node] = _SizeTreeNode(lo, hi, weights..., span, right)
        return nothing
    end
    build!(eachindex(order))
    return SizeTree(
        α,
        power,
        points[order],
        h[order],
        floor_weight[order],
        distance_weight[order],
        nodes
    )
end

# `d2` is a squared distance and `scale` is `s^power`.
@inline function _size_power(tree::SizeTree, floor_weight, distance_weight, d2, scale)
    distance_power = tree.α < _MIN_POWER_α ? d2^(tree.α / 2) : d2
    return max(floor_weight * scale, distance_weight * distance_power)
end

# No point of the node has a smaller size at `p` than this.
@inline function _size_power_bound(tree::SizeTree, node::_SizeTreeNode, p, scale)
    outside = max.(node.lo - p, p - node.hi, 0.0)
    return _size_power(
        tree,
        node.floor_weight,
        node.distance_weight,
        sum(abs2, outside),
        scale
    )
end

"""
    smallest_size_candidates(tree::SizeTree, p, s, limit) -> UnitRange{Int}

Indices into `tree.h` of the sizes to evaluate at `p` for the mesh scale `s`: one of them gives
the smallest mesh size at `p`. After a search, that is the size of one control point, or none if
no point gives a size smaller than `limit`. Without one, it is every size of the tree.

Doesn't allocate: gmsh calls it from its own threads.
"""
function smallest_size_candidates(tree::SizeTree, p, s, limit)
    isempty(tree.nodes) && return 1:length(tree.h)
    index = _search_size_tree(tree, 1, p, s^tree.power, limit^tree.power, 0)[2]
    return index == 0 ? (1:0) : (index:index)
end

function _search_size_tree(tree::SizeTree, n::Int, p, scale, best::Float64, index::Int)
    node = tree.nodes[n]
    if node.right == 0
        for i in node.points
            d2 = sum(abs2, tree.points[i] - p)
            candidate =
                _size_power(tree, tree.floor_weight[i], tree.distance_weight[i], d2, scale)
            candidate < best && ((best, index) = (candidate, i))
        end
        return best, index
    end
    near, far = n + 1, node.right
    near_bound = _size_power_bound(tree, tree.nodes[near], p, scale)
    far_bound = _size_power_bound(tree, tree.nodes[far], p, scale)
    if far_bound < near_bound
        near, far, near_bound, far_bound = far, near, far_bound, near_bound
    end
    if near_bound < best
        best, index = _search_size_tree(tree, near, p, scale, best, index)
    end
    if far_bound < best
        best, index = _search_size_tree(tree, far, p, scale, best, index)
    end
    return best, index
end
