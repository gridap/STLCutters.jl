# Polytopal models for the tests, from Gridap's tools. Included in the module of each test
# file.

using Gridap.Geometry: PolytopalDiscreteModel, PatchTopology

# The fine model with its cells merged by blocks of 2^D (the fine model must be the
# polytopal version of a Cartesian one with `n` cells per direction, `n` even): in every
# block all the cells but the last are merged into one cell, which is not convex (an L in
# 2D, a cube without an octant in 3D), and the last one is kept. Returns the model, the
# fine cells of each of its cells and the linear ids of the fine cells.
function merge_blocks(fine::PolytopalDiscreteModel{D},n) where D
  id = LinearIndices(ntuple(i->n,D))
  cell_to_fine_cells = Vector{Int}[]
  for block in CartesianIndices(ntuple(i->n÷2,D))
    cells = [ id[(2 .* (Tuple(block) .- 1) .+ Tuple(k))...] for k in CartesianIndices(ntuple(i->2,D)) ]
    push!(cell_to_fine_cells,cells[1:end-1],cells[end:end])
  end
  patches = PatchTopology(get_grid_topology(fine),Table(cell_to_fine_cells))
  Gridap.Adaptivity.coarsen(fine,patches), cell_to_fine_cells, id
end

# The unit box in `nb` blocks per direction
function blocks_model(D,nb)
  n = 2nb
  fine = PolytopalDiscreteModel(CartesianDiscreteModel(Tuple(repeat([0,1],D)),ntuple(i->n,D)))
  merge_blocks(fine,n)
end
