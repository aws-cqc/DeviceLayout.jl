# Laws over the curve-preserving booleans `union2d_curved`, `intersect2d_curved`,
# `difference2d_curved`, and `xor2d_curved`, which clip the discretized operands and
# then recover the operands' curves in the result (`recover_curves`). README.md lists
# every law.
#
# Region laws can't see most of what recovery gets wrong. Recovery discretizes at a
# fixed 1 nm, so an arc that bulges the wrong way, or a piece of a curve kept just past
# where it was cut, moves the boundary by at most about 2 nm, inside any usable region
# tolerance. These laws check the curves themselves.
#
# Each generated pair carries one of the four operations, `(op, opc)` for the plain and
# the curved one, which a check runs with and without `partial`.

@testitem "GeomLaws C1: the result is the plain result's region" setup =
    [CommonTestSetup, LawsSetup, CurvedLawsSetup] tags = [:geomlaws] begin
    for gen in (curved_pair, curved_degenerate_pair)
        @lawcheck function region_agrees(pair=gen)
            A, B, (op, opc) = pair
            record_operands(A, B)
            return all((true, false)) do p
                return curved_region_agrees(op, A, B, opc(A, B; partial=p); partial=p)
            end
        end
    end
end

@testitem "GeomLaws C2: recovered curves are sound" setup =
    [CommonTestSetup, LawsSetup, CurvedLawsSetup] tags = [:geomlaws] begin
    for gen in (curved_pair, curved_degenerate_pair)
        @lawcheck function sound(pair=gen)
            A, B, (op, opc) = pair
            record_operands(A, B)
            return all(p -> curves_sound(op, A, B, opc(A, B; partial=p)), (true, false))
        end
    end
end

@testitem "GeomLaws C3: curves clear of the other operand are recovered" setup =
    [CommonTestSetup, LawsSetup, CurvedLawsSetup] tags = [:geomlaws] begin
    function complete(A, B, (op, opc))
        record_operands(A, B)
        return all((true, false)) do p
            report = Tuple[]
            regions = opc(A, B; report, partial=p)
            return curves_complete(op, A, B, regions, report; partial=p)
        end
    end
    @lawcheck function complete_pair(pair=curved_pair)
        return complete(pair[1], pair[2], pair[3])
    end
    @lawcheck function complete_degenerate(pair=curved_degenerate_pair)
        return complete(pair[1], pair[2], pair[3])
    end
end

@testitem "GeomLaws C4: the report accounts for every curve" setup =
    [CommonTestSetup, LawsSetup, CurvedLawsSetup] tags = [:geomlaws] begin
    for gen in (curved_pair, curved_degenerate_pair)
        @lawcheck function accounted(pair=gen)
            A, B, (_, opc) = pair
            record_operands(A, B)
            return all((true, false)) do p
                report = Tuple[]
                regions = opc(A, B; report, partial=p)
                return report_accounts(regions, report, A, B)
            end
        end
    end
end

@testitem "GeomLaws C5: a result is a fixed point of re-union" setup =
    [CommonTestSetup, LawsSetup, CurvedLawsSetup] tags = [:geomlaws] begin
    for gen in (curved_pair, curved_degenerate_pair)
        @lawcheck function fixed_point(pair=gen)
            A, B, (op, opc) = pair
            record_operands(A, B)
            return all((true, false)) do p
                regions = opc(A, B; partial=p)
                return recovery_fixed_point(regions) &&
                       (op !== union2d || recovery_fixed_point(regions; whole=true))
            end
        end
    end
end

@testitem "GeomLaws C7: the result is valid" setup =
    [CommonTestSetup, LawsSetup, CurvedLawsSetup] tags = [:geomlaws] begin
    # Where arcs of the operands touch, partial recovery can make the result cross itself
    # (ledger L22, accepted), so the crossing check is skipped there.
    function valid(A, B, (_, opc))
        record_operands(A, B)
        touch = curves_touch(A, B)
        return all((true, false)) do p
            regions = opc(A, B; partial=p)
            return valid_curved_result(regions) &&
                   ((p && touch) || curved_result_simple(regions))
        end
    end
    for gen in (curved_pair, curved_degenerate_pair, curved_tangent_pair)
        @lawcheck function valid_result(pair=gen)
            return valid(pair[1], pair[2], pair[3])
        end
    end
    # A hole may reach a lattice unit outside its exterior (ledger L4), but not further, even
    # where all its vertices are inside: here its top edge crosses a notch in the exterior.
    exterior = GridPt[(0, 0), (100, 0), (100, 100), (60, 100), (60, 80), (40, 80)]
    append!(exterior, GridPt[(40, 100), (0, 100)])
    hole = reverse(GridPt[(30, 70), (70, 70), (70, 90), (30, 90)])
    @test all(q -> point_in_polygon_exact(q, exterior) === true, hole)
    @test !hole_inside(hole, exterior)
    @test hole_inside(reverse(GridPt[(-1, 10), (10, 10), (10, 20), (1, 20)]), exterior)
    @test !hole_inside(reverse(GridPt[(-5, 10), (10, 10), (10, 20), (1, 20)]), exterior)
    # Where the crossing check is skipped, C7 still rejects a loop whose discretization has no
    # area, and checks the winding of a loop with a repeated vertex. The L22 ledger entry has
    # a crossed loop that passes.
    flat = [
        CurvilinearRegion(CurvilinearPolygon(Point.([(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)])))
    ]
    @test !valid_curved_result(flat)
    @test !crosses_itself(GridPt[(0, 0), (0, 10), (0, 10), (10, 0)])
    @test crosses_itself(GridPt[(0, 0), (20, 20), (20, 0), (0, 10)])
end

@testitem "GeomLaws C8: difference and intersection tile the operand" setup =
    [CommonTestSetup, LawsSetup, CurvedLawsSetup] tags = [:geomlaws] begin
    # The pair's operation is unused: the law is about two operations. Only `partial`
    # moves cut vertices; without it, C1 puts each result within 1 pm of the plain one,
    # and the B laws make the plain difference and intersection tile A.
    for gen in (curved_pair, curved_degenerate_pair)
        @lawcheck function tiles(pair=gen)
            A, B = pair
            record_operands(A, B)
            return curved_tiles(A, B)
        end
    end
end
