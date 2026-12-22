module FaceCuttersTests

using Test

@testset "Predicates" begin include("PredicatesTests.jl") end
@testset "ConformityChecks" begin include("ConformityChecksTests.jl") end
@testset "Cutter" begin include("CutterTests.jl") end
@testset "Topology" begin include("TopologyTests.jl") end
@testset "Diagnostics" begin include("DiagnosticsTests.jl") end
@testset "GenusRemoval" begin include("GenusRemovalTests.jl") end

end # module
