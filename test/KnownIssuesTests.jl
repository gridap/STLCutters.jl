module KnownIssuesTests

# One test per confirmed defect of the list in the clean-up review, written as the behaviour
# we want and marked broken. Fixing a defect makes its test an "unexpected pass": move it
# then to the test file of its feature.

using Test
using Gridap
using Gridap.ReferenceFEs
using Gridap.Geometry
using STLCutters

using STLCutters: STL, Polyhedron, get_stl

geo = STLGeometry(joinpath(@__DIR__,"data/cube.stl"))
stlmodel = get_stl(geo)
stl = STL(stlmodel)

# B11: a closed surface must not be reported as open
@test_broken !isopen(Polyhedron(stl))

end # module
