# Candidate search: for each background cell, the STL facets that may touch it
# (`compute_cell_to_facets`), on Cartesian and unstructured backgrounds, and the index-map
# utilities it is built with.

"""
    compute_cell_to_facets(a::DiscreteModel,b::Grid,args...)

  Compute a map of cells in `a` to the cells in `b` which potentially intersect.
  It is designed to filter the STL faces (in `b`) colliding each background cell
  in `a`. The output is a vector of vectors.

!!! note
    This function allows **false positives**.
"""
function compute_cell_to_facets(model_a::DiscreteModel,grid_b,args...;kwargs...)
  grid_a = get_grid(model_a)
  compute_cell_to_facets(grid_a,grid_b,args...;kwargs...)
end

"""
    compute_cell_to_facets(a::CartesianGrid,b::Grid[,a_mask,b_mask])

  [`compute_cell_to_facets`](@ref) computes the cells in `b` colliding
  each cell in `a` using optimizations for a `CartesianGrid`.
  The output is a vector of vectors.

  With `bounding_box=true` only the bounding boxes of the cells of `b` are compared with
  the cells of `a`: `b` can then be any grid (e.g. of general polytopes).

  !!! note
  This function allows **false positives**.
"""
function compute_cell_to_facets(
  grid::CartesianGrid,
  stl,
  cell_mask=Trues(num_cells(grid)),
  facet_mask=Trues(num_cells(stl));
  bounding_box=false)

  CELL_EXPANSION_FACTOR = 1e-3
  desc = get_cartesian_descriptor(grid)
  @assert length(get_reffes(grid)) == 1
  p = get_polytope(get_cell_reffe(grid)[1])
  @notimplementedif desc.map !== identity
  n = Threads.maxthreadid()
  thread_to_cells = [ Int32[] for _ in 1:n ]
  thread_to_stl_facets = [ Int32[] for _ in 1:n ]
  coords = get_node_coordinates(grid)
  cell_to_nodes = get_cell_node_ids(grid) |> collect
  @check all(coords[1] .< coords[end] )
  c = [ ( get_cell_cache(stl), array_cache(cell_to_nodes) ) for _ in 1:n ]
  δ = CELL_EXPANSION_FACTOR
  Threads.@threads for stl_facet in 1:num_cells(stl)
    facet_mask[stl_facet] || continue
    i = Threads.threadid()
    cc,nc = c[i]
    if !bounding_box && is_simplex(stl,stl_facet)
      f = get_cell!(cc,stl,stl_facet)
    end
    pmin,pmax = get_bounding_box!(cc,stl,stl_facet)
    cells_aroud = get_cells_around(desc,pmin,pmax)
    for cid in cells_aroud
      cell = LinearIndices(desc.partition)[cid.I...]
      cell_mask[cell] || continue
      nodes = getindex!(nc,cell_to_nodes,cell)
      cmin = coords[nodes[1]]
      cmax = coords[nodes[end]]
      Δ = (cmax - cmin) * δ
      cmin -= Δ
      cmax += Δ
      if (bounding_box && voxel_intersection(pmin,pmax,cmin,cmax)) ||
         (!bounding_box && voxel_intersection(f,cmin,cmax,p))

        push!(thread_to_cells[i],cell)
        push!(thread_to_stl_facets[i],stl_facet)
      end
    end
  end
  ncells = num_cells(grid)
  assemble_threaded_sparse_map(thread_to_cells,thread_to_stl_facets,ncells)
end

"""
    compute_cell_to_facets(a::CartesianPortion,b::Grid)

  [`compute_cell_to_facets`](@ref) computes the cells in `b` colliding
  each cell in `a:CartesianPortion`.
  The output is a vector of vectors.

!!! note
    This function allows **false positives**.
"""
function compute_cell_to_facets(grid::GridPortion,stl;kwargs...)
  pgrid = grid.parent
  pcell_mask = falses(num_cells(pgrid))
  pcell_mask[grid.cell_to_parent_cell] .= true
  pcell_to_facets = compute_cell_to_facets(pgrid,stl,pcell_mask;kwargs...)
  map(Reindex(pcell_to_facets),grid.cell_to_parent_cell)
end

"""
    compute_cell_to_facets(a::Grid,b::Grid[,a_mask];bounding_box=false)

  [`compute_cell_to_facets`](@ref) computes the cells in `b` colliding
  each cell in `a`, any grid. The output is a vector of vectors.

  With `bounding_box=true` only the bounding boxes of the cells are compared: `a` and `b`
  can then be any grids (e.g. of general polytopes).

!!! note
    This function uses a `CartesianGrid` internally. It is not optimized
    for higly irregular grids.

!!! note
    This function allows **false positives**.
"""
function compute_cell_to_facets(a::Grid,b,a_mask=Trues(num_cells(a));bounding_box=false)
  tmp = cartesian_bounding_model(a)
  tmp_to_a = compute_cell_to_facets(tmp,a,Trues(num_cells(tmp)),a_mask;bounding_box=true)
  tmp_to_b = compute_cell_to_facets(tmp,b;bounding_box=true)
  a_to_tmp = inverse_index_map(tmp_to_a,num_cells(a))
  a_to_b = compose_index_map(a_to_tmp,tmp_to_b)
  a_to_b = filter_intersections(a,b,a_to_b;bounding_box)
  a_to_b
end

function filter_intersections(a::Grid,b,a_to_b;bounding_box=false)
  CELL_EXPANSION_FACTOR = 1e-3
  n = Threads.maxthreadid()
  t_as = map(_->Int32[],1:n)
  t_bs = map(_->Int32[],1:n)
  t_c = map(_->(get_cell_cache(a),get_cell_cache(b),array_cache(a_to_b)),1:n)
  Threads.@threads for ai in 1:num_cells(a)
    i = Threads.threadid()
    ca,cb,c = t_c[i]
    as = t_as[i]
    bs = t_bs[i]
    pmin,pmax = get_bounding_box!(ca,a,ai)
    Δ = (pmax - pmin) * CELL_EXPANSION_FACTOR
    pmin = pmin - Δ
    pmax = pmax + Δ
    a_is_simplex = !bounding_box && is_simplex(a,ai)
    if a_is_simplex
      cell_a = get_cell!(ca,a,ai)
      cell_a = expand_face(cell_a,norm(Δ))
    end
    for bi in getindex!(c,a_to_b,ai)
      if bounding_box
        qmin,qmax = get_bounding_box!(cb,b,bi)
        hit = voxel_intersection(qmin,qmax,pmin,pmax)
      else
        cell_b = get_cell!(cb,b,bi)
        hit = a_is_simplex ? has_intersection(cell_a,cell_b) : voxel_intersection(cell_b,pmin,pmax)
      end
      if hit
        push!(as,ai)
        push!(bs,bi)
      end
    end
  end
  assemble_threaded_sparse_map(t_as,t_bs,num_cells(a))
end

function cartesian_bounding_model(grid::Grid)
  h = max_length(grid)
  pmin,pmax = get_bounding_box(grid)
  s = Tuple(pmax-pmin)
  partition = Int.( ceil.( s ./ h  ))
  CartesianDiscreteModel(pmin,pmax,partition)
end

function inverse_index_map(
  a_to_b::AbstractVector{<:AbstractVector},
  nb=maximum(maximum(a_to_b)))

  na = length(a_to_b)
  as = Int32[]
  bs = Int32[]
  cache = array_cache(a_to_b)
  for a in 1:na
    for b in getindex!(cache,a_to_b,a)
      push!(as,a)
      push!(bs,b)
    end
  end
  assemble_sparse_map(bs,as,nb)
end

function compose_index_map(
  a_to_b::AbstractVector{<:AbstractVector},
  b_to_c::AbstractVector{<:AbstractVector})

  na = length(a_to_b)
  as = Int32[]
  cs = Int32[]
  cache_ab = array_cache(a_to_b)
  cache_bc = array_cache(b_to_c)
  for a in 1:na
    for b in getindex!(cache_ab,a_to_b,a)
      for c in getindex!(cache_bc,b_to_c,b)
        push!(as,a)
        push!(cs,c)
      end
    end
  end
  assemble_sparse_map(as,cs,na)
end

function assemble_threaded_sparse_map(tas,tbs,na=maximum(maximum,tas))
  a_to_b = map(_->Int32[],1:na)
  for (as,bs) in zip(tas,tbs)
    assemble_sparse_map!(a_to_b,as,bs)
  end
  a_to_b
end

function assemble_sparse_map(as,bs,na=maximum(as))
  a_to_b = map(_->Int32[],1:na)
  assemble_sparse_map!(a_to_b,as,bs)
  a_to_b
end

function assemble_sparse_map!(a_to_b,as,bs)
  for (a,b) in zip(as,bs)
    if b ∉ a_to_b[a]
      push!(a_to_b[a],b)
    end
  end
  a_to_b
end

function get_cells_around(desc::CartesianDescriptor{D},pmin::Point,pmax::Point) where D
  cmin,_ = get_cell_bounds(desc,pmin)
  _,cmax = get_cell_bounds(desc,pmax)
  cmin = CartesianIndices(desc.partition)[cmin]
  cmax = CartesianIndices(desc.partition)[cmax]
  ranges = map( (i,j)-> i:j, cmin.I, cmax.I )
  CartesianIndices( ranges )
end

function get_cell_bounds(desc::CartesianDescriptor,p::Point)
  function _get_cell(cell)
    cell = Int.(cell)
    cell = max.(cell,1)
    cell = min.(cell,desc.partition)
    LinearIndices(desc.partition)[cell...]
  end
  tol = 0.1
  coords = Tuple(p-desc.origin)./desc.sizes
  cell = floor.(coords).+1
  cell_min = cell .- ( (coords.-(floor.(coords))) .< tol )
  cell_max = cell .+ ( (coords.-(floor.(coords))) .> (1-tol) )
  _get_cell(cell_min),_get_cell(cell_max)
end
