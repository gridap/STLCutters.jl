# Repair of a surface read from a file: merge of repeated nodes, collapse of small facets,
# removal of duplicated faces, split of the faces with hanging vertices, split into connected
# parts.

"""
    merge_and_collapse(stl::DiscreteModel)

  Merge close nodes and collapse small facets (convert into points or edges)
  of the `stl`.
"""
function merge_and_collapse(stl::DiscreteModel;atol=eps(Float32,stl))
  stl = merge_nodes(stl;atol)
  collapse_small_facets!(stl;atol)
  stl = merge_nodes(stl;atol)
  stl = delete_duplicated_faces(stl)
  preprocess_small_facets(stl;atol)
end

"""
    collapse_small_facets!(stl::DiscreteModel)

  Convert small facets of the `stl` into edges or points.
"""
function collapse_small_facets!(stl::DiscreteModel;atol)
  D = num_dims(stl)
  stl_topo = get_grid_topology(stl)
  coords = get_vertex_coordinates(stl_topo)
  f_to_v = get_faces(stl_topo,D,0)
  f_to_e = get_faces(stl_topo,D,D-1)
  e_to_v = get_faces(stl_topo,D-1,0)
  fv_c = array_cache(f_to_v)
  fe_c = array_cache(f_to_e)
  ev_c = array_cache(e_to_v)
  c = get_facet_cache(stl)
  for f in 1:num_cells(stl)
    for v in getindex!(fv_c,f_to_v,f)
      vertex = coords[v]
      for e in getindex!(fe_c,f_to_e,f)
        vertices = getindex!(ev_c,e_to_v,e)
        v ∉ vertices || continue
        edge = get_facet!(c,stl,e)
        if distance(vertex,edge) < atol
          _vertex = projection(vertex,edge)
          coords[v] = _vertex
        end
      end
    end
  end
  stl
end

"""
    merge_nodes(stl::DiscreteModel [,atol])

  Merge close nodes of the `stl` which are closer than a tolerance `atol`.
"""
function merge_nodes(stl::DiscreteModel;atol=eps(Float32,stl))
  X,T = delete_repeated_vertices(stl;atol)
  compute_stl_model(X,T)
end

"""
    delete_repeated_vertices(stl::DiscreteModel [,atol])

  Find vertices closer than a tolerance `atol` and delete the repeated ones.
"""
function delete_repeated_vertices(stl::DiscreteModel;atol)
  vertex_to_equal = _map_equal_vertices_from_cloud(stl;atol)
  topo = get_grid_topology(stl)
  X = get_vertex_coordinates(topo)
  T = get_cell_vertices(topo)
  X,T = _delete_vertices(X,T,vertex_to_equal)
  _delete_empty_cells!(T)
  T = Table(T)
  X,T
end

"""
    _map_equal_vertices_from_cloud(stl::DiscreteModel;atol])

  Find vertices closer than a tolerance `atol`. It returns a vector from each
  vector to the index of a vertex which is closer than `atol`.

  In order to find the vertices without quadratic complexity, it requires
  to group the vertices in a grid  with an arbitrary tolerance `> atol`.
"""
function _map_equal_vertices_from_cloud(stlmodel::DiscreteModel;atol)
  stl = get_grid(stlmodel)
  group_to_vertices =  _group_vertices(stl;atol=atol*10)
  vertices_map = collect(1:num_nodes(stl))
  for _vertices in group_to_vertices
    for i in 1:length(_vertices), j in i+1:length(_vertices)
      if _vertices[i] != _vertices[j]
        vi = get_node_coordinates(stl)[_vertices[i]]
        vj = get_node_coordinates(stl)[_vertices[j]]
        if vertices_map[_vertices[i]] == _vertices[i] &&
           vertices_map[_vertices[j]] == _vertices[j]

          if distance(vi,vj) < atol
            vertices_map[_vertices[j]] = vertices_map[_vertices[i]]
          end
        end
      end
    end
  end
  for i in 1:length(vertices_map)
    nmax = 10
    n = 0
    v = i
    while vertices_map[v] != v
      v = vertices_map[v]
      n += 1
      @assert n < nmax
    end
    if vertices_map[i] != v
      vertices_map[i] = v
    end
  end
  vertices_map
end

function _delete_vertices(X,T,vertex_to_equal_vertex)
  u = unique(vertex_to_equal_vertex)
  m = vertex_to_equal_vertex .== 1:length(vertex_to_equal_vertex)
  m = cumsum(m) .* m
  vertices_map = m[vertex_to_equal_vertex]
  @assert count(iszero,vertices_map) == 0
  X = X[u]
  T = map( i -> vertices_map[i], T )
  X,T
end

function _delete_empty_cells!(T)
  filter!( f -> length(f) == _num_uniques(f) , T )
end

function _num_uniques(a::AbstractVector)
  c = 0
  for i in 1:length(a)
    if a[i] ∉ view(a,1:i-1)
      c += 1
    end
  end
  c
end

"""
    _group_vertices(grid::Grid;atol)

  Group a list of vertices which are closer than `atol`.
  It returns a vector of vectors with the indices of grouped vertices.

  To perform the classification, this function utilizes an auxiliar
  `CartesianGrid` of size `h>atol`.
"""
function _group_vertices(stl::Grid{Dc,D};atol) where {Dc,D}
  min_length = _compute_min_length(stl;atol)
  digits = -Int(floor(log10(min_length)))
  pmin, pmax = get_bounding_box(stl)
  corners = CartesianIndices( tfill(2,Val{D}()) )
  cell_to_group = Dict{NTuple{D,Int},Int}()
  group_to_vertices = Vector{Int}[]
  for (iv,v) in enumerate(get_node_coordinates(stl))
    p = v-pmin
    for i in corners
      f = d -> i.I[d] == 1 ? floor(p[d];digits) : ceil(p[d];digits)
      c = ntuple( f, Val{D}() )
      c = Int.(round.(exp10(digits).*c)).+1
      group = get!(cell_to_group,c) do
        push!(group_to_vertices,Int[])
        length(group_to_vertices)
      end
      push!(group_to_vertices[group],iv)
    end
  end
  group_to_vertices
end

function _compute_min_length(mesh::Grid;atol)
  min_length = Inf
  for nodes in get_cell_node_ids(mesh)
    for i in 1:length(nodes), j in i+1:length(nodes)
      vi = get_node_coordinates(mesh)[nodes[i]]
      vj = get_node_coordinates(mesh)[nodes[j]]
      dist = distance(vi,vj)
      if dist < min_length && dist > atol
        min_length = dist
      end
    end
  end
  min_length
end

"""
    preprocess_small_facets(stl::DiscreteModel;atol)

  Fix small facet problems of a quasi-degenerated stl.

  If an edge and an opposite vertes are closer than `atol`, the edge and the
  face are split. The conformity is kept in the surrounding faces.
"""
function preprocess_small_facets(stl::DiscreteModel;atol)
  @notimplementedif !is_edge_manifold(stl) "The geometry is not edge manifold"
  @notimplementedif !is_water_tight(stl) "The geometry is not watter tight"
  max_iters = 100
  for i in 1:max_iters
    stl,incomplete = _preprocess_small_facets(stl;atol)
    incomplete || return stl
  end
  @warn "Unable to fix small facets in $max_iters iterations"
  stl
end

function _preprocess_small_facets(stl::DiscreteModel{Dc};atol) where Dc
  @notimplementedif Dc ≠ 2
  hang_v,cut_e = get_hanging_vertices_and_edges(stl;atol)
  _stl = stl
  incomplete = false
  if !isempty(hang_v)
    incomplete = true
    touched = falses(num_cells(stl))
    topo = get_grid_topology(stl)
    f_to_v = get_faces(topo,Dc,0)
    e_to_v = get_faces(topo,Dc-1,0)
    e_to_f = get_faces(topo,Dc-1,Dc)
    fv = array_cache(f_to_v)
    ev = array_cache(e_to_v)
    ef = array_cache(e_to_f)
    c = get_facet_cache(stl)
    X = get_vertex_coordinates(topo)
    T = Vector( f_to_v )
    Tnew = Vector{Int32}[]
    for (v,e) in zip(hang_v,cut_e)
      edge = get_facet!(c,stl,e)
      p = projection(X[v],edge)
      X[v] = p
      faces_around = getindex!(ef,e_to_f,e)
      if any(f->touched[f],faces_around)
        continue
      end
      for f in faces_around
        touched[f] = true
        ks = split_face!(fv,ev,f_to_v,e_to_v,f,e,v)
        push!(Tnew,ks...)
      end
    end
    deleteat!(T,touched)
    append!(T,Tnew)
    _delete_empty_cells!(T)
    _stl = compute_stl_model(X,Table(T))
    _stl = merge_nodes(_stl;atol)
    _stl = delete_duplicated_faces(_stl)
    if !is_water_tight(_stl)
      _stl = stl
      incomplete = false
    end
  end
  _stl,incomplete
end

function delete_duplicated_faces(stl::DiscreteModel)
  topo = get_grid_topology(stl)
  D = num_dims(stl)
  v_to_f = get_faces(topo,0,D)
  f_to_v = get_faces(topo,D,0)
  vf = array_cache(v_to_f)
  fvi = array_cache(f_to_v)
  fvj = array_cache(f_to_v)
  is_duplicated = falses(num_cells(stl))
  for v in 1:num_vertices(topo)
    facets = getindex!(vf,v_to_f,v)
    for i in 1:length(facets), j in i+1:length(facets)
      fi = facets[i]
      fj = facets[j]
      fi ≠ fj || continue
      vi = getindex!(fvi,f_to_v,fi)
      vj = getindex!(fvj,f_to_v,fj)
      if vi ⊆ vj
        is_duplicated[fi] = is_duplicated[fj] = true
      end
    end
  end
  facets = findall(d->!d,is_duplicated)
  T = f_to_v[facets]
  X = get_vertex_coordinates(topo)
  compute_stl_model(X,T)
end

function split_face!(fv,ev,f_to_v,e_to_v,f,e,v)
  facet = getindex!(fv,f_to_v,f)
  edge = getindex!(ev,e_to_v,e)
  replace( facet, edge[1] => v ),
  replace( facet, edge[2] => v )
end

function get_hanging_vertices_and_edges(stl::DiscreteModel{Dc};atol) where Dc
  @notimplementedif Dc ≠ 2
  topo = get_grid_topology(stl)
  vertex_coordinates = get_vertex_coordinates(topo)
  f_to_e = get_faces(topo,Dc,Dc-1)
  f_to_v = get_faces(topo,Dc,0)
  e_to_v = get_faces(topo,Dc-1,0)
  ce = array_cache(f_to_e)
  cv = array_cache(f_to_v)
  _cv = array_cache(e_to_v)
  c = get_facet_cache(stl)
  hanging_vertices = Int32[]
  cut_edges = Int32[]
  for f in 1:num_cells(stl)
    min_dist = Inf
    hang_v = UNSET
    cut_e = UNSET
    for e in getindex!(ce,f_to_e,f)
      for v in getindex!(cv,f_to_v,f)
        _vertices = getindex!(_cv,e_to_v,e)
        v ∉ _vertices || continue
        edge = get_facet!(c,stl,e)
        point = vertex_coordinates[v]
        dist = distance(edge,point)
        if dist < min_dist
          min_dist = dist
          hang_v = v
          cut_e = e
        end
      end
    end
    if min_dist < atol
      push!(hanging_vertices,hang_v)
      push!(cut_edges,cut_e)
    end
  end
  hanging_vertices,cut_edges
end

"""
    split_disconnected_parts(stl::DiscreteModel)

  Given a `stl` with disconnected parts, it returns an array of `DiscreteModel`.
"""
function split_disconnected_parts(stl::DiscreteModel)
  Dc = num_dims(stl)
  f_to_v = get_faces(get_grid_topology(stl),Dc,0)
  v_to_f = get_faces(get_grid_topology(stl),0,Dc)
  v_to_part = fill(UNSET,num_vertices(stl))
  f_to_part = fill(UNSET,num_cells(stl))
  num_parts = 0
  stack = Int[]
  for f in 1:num_cells(stl)
    f_to_part[f] == UNSET || continue
    num_parts += 1
    f_to_part[f] = num_parts
    empty!(stack)
    push!(stack,f)
    while !isempty(stack)
      f_curr = pop!(stack)
      for v in f_to_v[f_curr]
        v_to_part[v] = num_parts
        for f_neig in v_to_f[v]
          f_curr ≠ f_neig || continue
          f_to_part[f_neig] == UNSET || continue
          f_to_part[f_neig] = num_parts
          push!(stack,f_neig)
        end
      end
    end
  end
  @assert all(!isequal(UNSET),v_to_part)
  @assert all(!isequal(UNSET),f_to_part)
  coords = get_vertex_coordinates(get_grid_topology(stl))
  stls = typeof(stl)[]
  for part in 1:num_parts
    faces = findall(isequal(part),f_to_part)
    vertices = findall(isequal(part),v_to_part)
    v_to_part_v = fill(UNSET,length(v_to_part))
    v_to_part_v[vertices] = 1:length(vertices)
    _f_to_v = Table(map(i->v_to_part_v[i],f_to_v[faces]))
    _coords = coords[vertices]
    _stl = compute_stl_model(_coords,_f_to_v)
    push!(stls,_stl)
  end
  stls
end
