# GeomLaws — shared setup for property-based geometry laws.

@testsnippet LawsSetup begin
    using Supposition
    using Supposition: Data
    using Random
    using DeviceLayout: Polygons
    include("lawslib.jl")
end

# The curve laws' generators and checks, for test_curved.jl and the ledger.
@testsnippet CurvedLawsSetup begin
    include("curvedlib.jl")
end
