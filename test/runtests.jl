module STLCuttersTests

using Test

@testset "STLs" begin include("STLsTests.jl") end
@testset "SimplexFaces" begin include("SimplexFacesTests.jl") end
@testset "PlaneLists" begin include("PlaneListsTests.jl") end

@testset "Polyhedra" begin include("PolyhedraTests.jl") end

@testset "NonConvexClip" begin include("NonConvexClipTests.jl") end
@testset "PolygonClip" begin include("PolygonClipTests.jl") end
@testset "ConvexDecomposition" begin include("ConvexDecompositionTests.jl") end
@testset "InteriorSimplices" begin include("InteriorSimplicesTests.jl") end
@testset "Kernels" begin include("KernelsTests.jl") end
@testset "Quadratures" begin include("QuadraturesTests.jl") end
@testset "ImmersedCuts" begin include("ImmersedCutsTests.jl") end
@testset "FaceCutters" begin include("FaceCuttersTests/runtests.jl") end
@testset "SubTriangulations" begin include("SubTriangulationsTests.jl") end
@testset "Rotations" begin include("Rotations.jl") end
@testset "SampleGeometries" begin include("SampleGeometriesTests.jl") end

@testset "Integration" begin include("Integration.jl") end
@testset "Poisson" begin include("Poisson.jl") end
@testset "PoissonAgFEM" begin include("PoissonAgFEM.jl") end

@testset "Embedded" begin include("EmbeddedTests.jl") end
@testset "CutFacets" begin include("CutFacetsTests.jl") end
@testset "DistanceFunctions" begin include("DistanceFunctionsTests.jl") end
@testset "KnownIssues" begin include("KnownIssuesTests.jl") end
@testset "Geometries" begin include("GeometriesTests.jl") end

@testset "Distributed" begin include("DistributedTests/runtests.jl") end

include(joinpath(@__DIR__,"..","examples","runexamples.jl"))

# Battery on 200 real-world models, against a recorded reference: long, on demand (at
# milestones, not at every change; see Thingi10K/README.md)
if get(ENV,"STLCUTTERS_THINGI10K_TESTS","0") == "1"
  include("Thingi10K/runtests.jl")
end

end # module
