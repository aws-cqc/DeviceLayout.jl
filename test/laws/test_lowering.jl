# Path lowering laws over `pathtopolys`, which turns a path node into the regions it
# renders, for `Cell`s and `SolidModel`s alike. README.md lists every law.

@testitem "GeomLaws P1–P6: path lowering" setup = [CommonTestSetup, LawsSetup] tags =
    [:geomlaws] begin
    # A `Node` prints without its segments, so each check records them for the
    # counterexample.
    record(node) = event!(
        "node",
        (node.seg isa Paths.CompoundSegment ? node.seg.segments : node.seg, node.sty)
    )
    # P1: a node renders what its pieces render, where the pieces are the same geometry
    # as separate nodes, none of them compound or a full turn.
    @lawcheck function lowering_covers_compound(case=compound_case)
        (; node, pieces) = case
        record(node)
        return lowering_covers_pieces(node, pieces)
    end
    @lawcheck function lowering_covers_fullturn(case=fullturn_case)
        (; node, pieces) = case
        record(node)
        return lowering_covers_pieces(node, pieces)
    end
    @lawcheck function lowering_covers_winding(case=winding_compound_case)
        (; node, pieces) = case
        record(node)
        return lowering_covers_pieces(node, pieces)
    end
    @lawcheck function lowering_covers_bspline(case=bspline_compound_case)
        (; node, pieces) = case
        record(node)
        return lowering_covers_pieces(node, pieces)
    end
    # P2: a node lowers to one region per side of its style, so that rounding and other
    # per-region operations never see a boundary between two pieces of one side.
    @lawcheck function lowering_regions_compound(case=compound_case)
        (; node, nsides, nholes) = case
        record(node)
        return lowering_has_regions(node, nsides, nholes)
    end
    @lawcheck function lowering_regions_fullturn(case=fullturn_case)
        (; node, nsides, nholes) = case
        record(node)
        return lowering_has_regions(node, nsides, nholes)
    end
    # P3: every loop of the lowering is simple, with holes inside their exterior.
    @lawcheck function lowering_valid_compound(case=compound_case)
        (; node) = case
        record(node)
        return valid_lowering(node)
    end
    @lawcheck function lowering_valid_fullturn(case=fullturn_case)
        (; node) = case
        record(node)
        return valid_lowering(node)
    end
    @lawcheck function lowering_valid_winding(case=winding_compound_case)
        (; node) = case
        record(node)
        return valid_lowering(node; weak=true)
    end
    # P4: no two regions of the lowering overlap.
    @lawcheck function lowering_disjoint_compound(case=compound_case)
        (; node) = case
        record(node)
        return disjoint_lowering(node)
    end
    @lawcheck function lowering_disjoint_fullturn(case=fullturn_case)
        (; node) = case
        record(node)
        return disjoint_lowering(node)
    end
    @lawcheck function lowering_disjoint_winding(case=winding_compound_case)
        (; node) = case
        record(node)
        return disjoint_lowering(node)
    end
    @lawcheck function lowering_disjoint_bspline(case=bspline_compound_case)
        (; node) = case
        record(node)
        return disjoint_lowering(node)
    end
    # P6: where a node's segments stitch into one loop per side without a union, the loops
    # are what the union would give.
    @lawcheck function lowering_stitched_compound(case=compound_case)
        (; node, pieces, nsides) = case
        record(node)
        return stitched_lowering_is_union(pieces, nsides)
    end
    @lawcheck function lowering_stitched_winding(case=winding_compound_case)
        (; node, pieces, nsides) = case
        record(node)
        return stitched_lowering_is_union(pieces, nsides)
    end
    @lawcheck function lowering_stitched_bspline(case=bspline_compound_case)
        (; node, pieces, nsides) = case
        record(node)
        return stitched_lowering_is_union(pieces, nsides)
    end
    # P5: every loop of the lowering bounds an area.
    @lawcheck function lowering_loops_bound_area_winding(case=winding_compound_case)
        (; node) = case
        record(node)
        return lowering_loops_bound_area(node)
    end
    @lawcheck function lowering_loops_bound_area_bspline(case=bspline_compound_case)
        (; node) = case
        record(node)
        return lowering_loops_bound_area(node)
    end
end
