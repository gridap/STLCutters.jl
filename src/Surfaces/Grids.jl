# Helpers on Gridap grids and models used across the package: cells and faces as values,
# bounding boxes, measures, the length scale of a grid (`eps`, `min_height`, `max_length`),
# closest points on a surface model, and the constructors of surface models and grids from
# coordinates and connectivity.

function is_simplex(grid::Grid{D},i) where D
  @check length(get_reffes(grid)) == 1
  reffe = get_reffes(grid)[1]
  p = get_polytope(reffe)::ExtrusionPolytope{D}
  is_simplex(p)
end

# The cells of a polytopal grid are general polytopes, whatever their shape
is_simplex(grid::PolytopalGrid,i) = false

function is_simplex(topo::GridTopology,i)
  @check length(get_polytopes(topo)) == 1
  is_simplex(get_polytopes(topo)[1])
end

function get_bounding_box!(cache,grid::Grid,i::Integer)
  T = get_cell_node_ids(grid)
  X = get_node_coordinates(grid)
  nodes = getindex!(cache,T,i)
  xi = lazy_map(Reindex(X),nodes)
  get_bounding_box(xi)
end

function get_bounding_box!(cache,topo::GridTopology,i::Integer)
  T = get_cell_vertices(topo)
  X = get_vertex_coordinates(topo)
  verts = getindex!(cache,T,i)
  xi = lazy_map(Reindex(X),verts)
  get_bounding_box(xi)
end

function get_cell_cache(grid::Grid)
  T = get_cell_node_ids(grid)
  array_cache(T)
end

function get_cell!(c,grid::Grid{D},i::Integer) where D
  @check length(get_reffes(grid)) == 1
  reffe = get_reffes(grid)[1]
  T = get_cell_node_ids(grid)
  X = get_node_coordinates(grid)
  p = get_polytope(reffe)::ExtrusionPolytope{D}
  get_cell!(c,X,T,p,i)
end

function get_facet_cache(model::DiscreteModel)
  Dc = num_dims(model)
  get_dface_cache(model,Dc-1)
end

function get_dface_cache(model::DiscreteModel,d)
  topo = get_grid_topology(model)
  T = get_face_vertices(topo,d)
  array_cache(T)
end

function get_facet!(c,model::DiscreteModel{Dc},i) where Dc
  get_dface!(c,model,i,Val{Dc-1}())
end

function get_dface!(c,model::DiscreteModel,i,::Val{d}) where d
  topo = get_grid_topology(model)
  Dc = num_dims(model)
  PT = ExtrusionPolytope{Dc}
  T = get_face_vertices(topo,d)
  X = get_vertex_coordinates(topo)
  p = get_polytope( only(get_reffes(model)) )::PT
  get_dface!(c,X,T,p,i,Val{d}())
end

function get_dface(model::DiscreteModel,i,::Val{d}) where d
  c = get_dface_cache(model,d)
  get_dface!(c,model,i,Val{d}())
end

function get_edge(stl::DiscreteModel,edge::Integer)
  get_dface(stl,edge,Val{1}())
end

function get_facet(stl::DiscreteModel{Dc},facet::Integer) where Dc
  get_dface(stl,facet,Val{Dc-1}())
end

function get_cell(stl::DiscreteModel{Dc},cell::Integer) where Dc
  get_dface(stl,cell,Val{Dc}())
end

"""
    closest_point!(cache,point::Point,stl::DiscreteModel,[faces])

  It returns the closest point to `point` in the `stl`.

  # Optional arguments
  - `faces::Vector{Int}`: List of faces to search the closest point.
"""
function closest_point!(cache,p::Point,stl::DiscreteModel,cells=1:num_cells(stl))
  dist = Inf
  closest_p = p
  for c in cells
    cell = get_cell!(cache,stl,c)
    cp = closest_point(p,cell)
    d = distance(p,cp)
    if d < dist
      closest_p = cp
      dist = d
    end
  end
  closest_p
end

"""
    closest_point(points,stl::DiscreteModel)

  It returns an array of `Point` which are the
  [`closest_point!`](@ref) in the `stl` for each
  element in `points` .

  # Optional arguments
  - `point_to_faces`: Vector of vectors of the `stl` faces to search for each point.
"""
function closest_point(coords::AbstractVector{<:Point},stl::DiscreteModel)
  cache = get_cell_cache(stl)
  map(coords) do x
    closest_point!(cache,x,stl)
  end
end

function closest_point(
  coords::AbstractVector{<:Point},
  stl::DiscreteModel,
  point_to_cells)

  cache = get_cell_cache(stl)
  map(coords,point_to_cells) do x,cells
    closest_point!(cache,x,stl,cells)
  end
end

"""
    Base.eps(T::Type{<:AbstractFloat},grid::Grid)

  Return the machine roundoff error of a `Grid`. It returns `eps()` of the
  maximum length of the bounding box of the `Grid`.
"""
function Base.eps(T::Type{<:AbstractFloat},grid::Grid)
  num_cells(grid) > 0 || return zero(T)
  pmin,pmax = get_bounding_box(grid)
  vmax = max(abs.(Tuple(pmin))...,abs.(Tuple(pmax))...)
  eps(T(vmax))
end

Base.eps(grid::Grid) = eps(Float64,grid)

Base.eps(model::DiscreteModel) = eps(get_grid(model))

"""
    compute_stl_model(coordinates,connectivity)

  Compute a `DiscreteModel` from `coordinates` and `connectivity`. It assumes
  that the model is surface composed of simplex faces.
"""
function compute_stl_model(
  vertex_to_coordinates::Vector{<:Point{D}},
  cell_to_vertices::Table) where D

  p = Polytope( tfill(TET_AXIS,Val{D-1}()) )
  compute_model(vertex_to_coordinates,cell_to_vertices,p)
end

"""
    compute_model(coordinates,connectivity,polytope)

  Compute a `DiscreteModel` from `coordinates`, `connectivity` and `polytope`.
  It assumes that all the cells of the model have the same polytope.
"""
function compute_model(
  vertex_to_coordinates::Vector{<:Point},
  cell_to_vertices::Table,
  p::Polytope)

  grid = compute_grid(vertex_to_coordinates,cell_to_vertices,p)
  UnstructuredDiscreteModel(grid)
end

"""
    compute_grid(coordinates,connectivity,polytope)

  Compute a `Grid` from `coordinates`, `connectivity` and `polytope`.
  It assumes that all the cells of the grid have the same polytope.
"""
function compute_grid(
  node_to_coordinates::Vector{<:Point},
  cell_to_nodes::AbstractArray,
  p::Polytope)

  T = Table(cell_to_nodes)
  X = node_to_coordinates
  reffes = [LagrangianRefFE(p)]
  cell_types = fill(1,length(T))
  UnstructuredGrid(X,T,reffes,cell_types)
end

function get_bounding_box(mesh::Grid)
  pmin = get_node_coordinates(mesh)[1]
  pmax = get_node_coordinates(mesh)[1]
  for vertex in get_node_coordinates(mesh)
    pmin = Point(min.(Tuple(pmin),Tuple(vertex)))
    pmax = Point(max.(Tuple(pmax),Tuple(vertex)))
  end
  pmin,pmax
end

function get_bounding_box(model::DiscreteModel)
  get_bounding_box(get_grid_topology(model))
end

function get_bounding_box(msh::GridTopology)
  vertices = get_vertex_coordinates(msh)
  get_bounding_box(vertices)
end

function get_bounding_box(vertices::AbstractVector{<:VectorValue})
  pmin = pmax = vertices[1]
  for vertex in vertices
    pmin = Point( min.( Tuple(pmin), Tuple(vertex) ) )
    pmax = Point( max.( Tuple(pmax), Tuple(vertex) ) )
  end
  pmin,pmax
end

"""
    measure(a::Grid,mask)

  Compute the sum of the cell measures of a grid. It only considers the
  cells which are `true` in the `mask`.
"""
function measure(a::Grid,mask)
  m = BigFloat(0.0,precision=128)
  p = get_polytope(only(get_reffes(a)))
  if is_simplex(p)
    T = get_cell_node_ids(a)
    X = get_node_coordinates(a)
    c = array_cache(T)
    for i in 1:num_cells(a)
      if mask[i]
        f = get_cell!(c,X,T,p,i)
        m += measure(f)
      end
    end
    Float64(m)
  else
    model = UnstructuredDiscreteModel(a)
    trian = Triangulation(model,findall(mask))
    dt = Measure(trian,2)
    sum(∫(1)dt)
  end
end

function measure(a::Grid,cell_to_inoutcut,inoutcut::Symbol)
  inout_dict = Dict{Symbol,Int8}(
    :in => FACE_IN,
    :out => FACE_OUT,
    :cut => FACE_CUT )
  measure(a,cell_to_inoutcut,inout_dict[inoutcut])
end

function measure(a::Grid,cell_to_val,val)
  measure(a,lazy_map(isequal(val),cell_to_val))
end

function measure(a::Grid)
  measure(a,Trues(1:num_cells(a)))
end

"""
    volume(a::Grid)

  Compute the volume of a grid. It returns the [`measure`](@ref) of the grid.
"""
volume(a::Grid{D,D},args...) where D = measure(a,args...)

"""
    surface(a::Grid)

  Compute the surface of a grid. It returns the [`measure`](@ref) of a surface
  grid, i.e-, Dc=D-1.
"""
function surface(a::Grid{Df,Dp},args...) where {Df,Dp}
  @notimplementedif Df ≠ Dp-1
  measure(a,args...)
end

surface(a::DiscreteModel) = surface(get_grid(a))

function measures(a::Grid,cell_to_inoutcut)
  measure(a,cell_to_inoutcut,FACE_IN),
  measure(a,cell_to_inoutcut,FACE_OUT),
  measure(a,cell_to_inoutcut,FACE_CUT)
end

volumes(a::Grid{D,D},args...) where D = measures(a,args...)

function surfaces(a::Grid{Df,Dp},args...) where {Df,Dp}
  @notimplementedif Df ≠ Dp-1
  measures(a,args...)
end

"""
    min_height(grid::Grid)

  Compute the minimum of minimum heights of the cells of a grid.
"""
function min_height(grid::Grid)
  min_h = Inf
  c = get_cell_cache(grid)
  for i in 1:num_cells(grid)
    cell = get_cell!(c,grid,i)
    h = min_height(cell)
    if h < min_h
      min_h = h
    end
  end
  min_h
end

min_height(model::DiscreteModel) = min_height(get_grid(model))

"""
    max_length(grid::Grid)

  Compute the maximum of maximum length of the cells of a grid.
"""
function max_length(grid::Grid)
  max_len = 0.0
  c = get_cell_cache(grid)
  for i in 1:num_cells(grid)
    if is_simplex(grid,i)
      cell = get_cell!(c,grid,i)
      max_len = max(max_len,max_length(cell))
    else
      pmin,pmax = get_bounding_box!(c,grid,i)
      max_len = max(max_len,maximum(pmax-pmin))
    end
  end
  max_len
end

max_length(model::DiscreteModel) = max_length(get_grid(model))

"""
    min_box_side(grid::Grid)

  The smallest side of the bounding boxes of the cells of a grid.
"""
function min_box_side(grid::Grid)
  min_side = Inf
  c = get_cell_cache(grid)
  for i in 1:num_cells(grid)
    pmin,pmax = get_bounding_box!(c,grid,i)
    min_side = min(min_side,minimum(Tuple(pmax-pmin)))
  end
  min_side
end

function get_bounding_box(grid::CartesianGrid)
  desc = get_cartesian_descriptor(grid)
  pmin = desc.origin
  pmax = desc.origin + VectorValue(desc.partition .* desc.sizes)
  pmin,pmax
end

function measure(a::CartesianGrid)
  pmin,pmax = get_bounding_box(a)
  measure(pmin,pmax)
end

function measure(a::CartesianGrid{D,T,typeof(identity)},mask) where {D,T}
  cell_vol = prod( get_cartesian_descriptor(a).sizes )
  cell_vol * count(mask)
end

"""
    compute_cartesian_descriptor(pmin,pmax;nmin,nmax)

Compute `CartesianDescriptor` in a bounding box
with the same cell size (h) in all directions:

  h = min( max((pmin-pmax)/nmax), min((pmax-pmin)/nmin) )
"""
function compute_cartesian_descriptor(pmin::Point,pmax::Point;kwargs...)
  CartesianDescriptor( _compute_cartesian_description(pmin,pmax;kwargs...) ... )
end

function _compute_cartesian_description(
  pmin::Point{D},
  pmax::Point{D};
  nmin=10,
  nmax=100) where D

  s = pmax - pmin
  s = Tuple(s)
  h = maximum(s)/nmax
  p = ( s./maximum(s) ) .* nmax
  p = ceil.(p)
  if minimum(p) < nmin
    p = ( s./minimum(s) ) .* nmin
    h = minimum(s) / nmin
  end
  origin = pmin
  sizes = tfill(h,Val{D}())
  partition = Int.(ceil.(p))
  origin,sizes,partition
end
