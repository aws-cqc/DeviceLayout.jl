@testitem "Deprecations" setup = [CommonTestSetup] begin
    # Every deprecation is asserted here, so that the rest of the suite can stay quiet by
    # calling only current spellings. `@test_deprecated` covers `Base.depwarn` sites, which
    # fire under `--depwarn=yes` (as `Pkg.test` runs) and are silent otherwise; deprecations
    # with a new behavior to opt into warn at default visibility and are checked directly.

    @testset "cell -> structure" begin
        c = Cell("deprecations", nm)
        ref = sref(c)
        @test (@test_deprecated cell(ref)) === c
        @test structure(ref) === c
    end
end
