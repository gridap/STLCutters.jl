module EmbeddedTests

# The GridapEmbedded interface of the cutter: `cut`, `cut_facets`, `aggregate`,
# `check_requisites` on an `STLGeometry`.

using Test
using Gridap
using GridapEmbedded
using STLCutters

geo = STLGeometry(joinpath(@__DIR__,"data/cube.stl"))
pmin,pmax = get_bounding_box(geo)
Δ = (pmax-pmin)*0.2
bgmodel = CartesianDiscreteModel(pmin-Δ,pmax+Δ,(6,6,6))
cutter = STLCutter(showprogress=false)

cutgeo = cut(cutter,bgmodel,geo)
@test cutgeo.cut.subcells.cell_to_points == cut(bgmodel,geo).cut.subcells.cell_to_points

# The cut of the background facets, with a cutter that carries options and without
cutfacets = cut_facets(cutter,bgmodel,geo)
@test cutfacets.subfacets.cell_to_points == cut_facets(bgmodel,geo).subfacets.cell_to_points
@test cutfacets.subfacets.cell_to_points == cut_facets(cutgeo).subfacets.cell_to_points

# Aggregates, with the geometry given by its name
name = only(get_geometry_names(geo))
aggregates = aggregate(AggregateAllCutCells(),cutgeo,name,IN)
@test aggregates == aggregate(AggregateAllCutCells(),cutgeo)
@test length(aggregates) == num_cells(bgmodel)

# The keyword arguments of the requisites reach the checks
printed = mktemp() do path,io
  redirect_stdout(()->check_requisites(geo,bgmodel;verbose=true),io)
  flush(io)
  filesize(path) > 0
end
@test printed
@test_throws Exception check_requisites(geo,bgmodel;max_num_facets=0)

end # module
