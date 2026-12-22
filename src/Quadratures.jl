# Quadratures on polytopal meshes with all the points inside the cells (or faces) and no
# negative weight: `interior_quadrature` of every polytope of a triangulation, as a Gridap
# `CellQuadrature`.

"""
    interior_quadrature(trian::Triangulation,degree;kwargs...) -> CellQuadrature

  Quadrature of the given `degree` on a triangulation of a polytopal model (its cells, its
  boundary, its skeleton, ...), with all the points of each cell inside it and no negative
  weight, whether the cells are convex or not. To be used in place of
  `CellQuadrature(trian,degree)`, e.g. `dΩ = Measure(interior_quadrature(Ω,degree))`.

  `kwargs` are those of `convex_decomposition`.
"""
function interior_quadrature(trian::Triangulation,degree;kwargs...)
  type_to_quad = map( p -> interior_quadrature(p,degree;kwargs...), get_polytopes(trian) )
  cell_to_quad = expand_cell_data(type_to_quad,get_cell_type(trian))
  CellQuadrature(trian,cell_to_quad)
end

# The reference polytopes (segments, simplices, n-cubes) are convex: Gridap's quadrature
interior_quadrature(p::Polytope,degree;kwargs...) = Quadrature(p,degree)
