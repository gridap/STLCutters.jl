# The sub-mesh of a cut cell (simplices of its polyhedra) and the arrays where the sub-meshes
# of all the cells are accumulated, per thread, and joined.

function save_cell_submesh!(submesh,io_arrays,stl,p,cell,Kn_in,Kn_out,Γk;
  surfacesource)

  !isnothing(Kn_in) || return
  bgcell_to_ioc, bgcell_node_to_io, bgcell_facet_to_ioc = io_arrays
  Xin,Tin = simplexify_interior(Kn_in)
  Xout,Tout = simplexify_interior(Kn_out)
  B = _simplexify_boundary(Kn_in,Kn_out,Γk,stl;surfacesource)
  X_Fin,T_Fin,f_to_lbgfin = simplexify_cell_boundary(Kn_in,p)
  X_Fout,T_Fout,f_to_lbgfout = simplexify_cell_boundary(Kn_out,p)
  X_Γ,T_Γ,f_to_f,f_to_ios = B
  bgcell_to_ioc[cell] = _get_cell_io(T_Γ,Kn_in,Kn_out)
  bgcell_to_ioc[cell] == FACE_CUT || return
  D = num_dims(stl)
  f_to_f .-= get_offset(stl,D)
  n_to_io = get_cell_nodes_to_inout(Kn_in,Kn_out,p)
  f_to_ioc = get_cell_facets_to_inoutcut(Kn_in,Kn_out,p)

  f_to_iscut = _get_cell_facets_to_iscut(Γk,p;surfacesource)
  for (f,iscut) in enumerate(f_to_iscut)
    if iscut
      f_to_ioc[f] = FACE_CUT
    end
  end

  cells_in = (Xin,Tin)
  cells_out = (Xout,Tout)
  faces = (X_Γ,T_Γ,f_to_f,f_to_ios)
  bfaces_in = (X_Fin,T_Fin,f_to_lbgfin)
  bfaces_out = (X_Fout,T_Fout,f_to_lbgfout)
  _append_submesh!(submesh,cells_in,cells_out,faces,bfaces_in,bfaces_out,cell)

  for i in 1:num_vertices(p)
    bgcell_node_to_io[i,cell] = n_to_io[i]
  end
  for i in 1:num_facets(p)
    bgcell_facet_to_ioc[i,cell] = f_to_ioc[i]
  end
end

function delete_small_subcells!(bgmodel,X,T,arrays...)
  delete_small_subfaces!(bgmodel,X,T,TET,arrays...)
end

function delete_small_subfacets!(bgmodel,X,T,arrays...)
  delete_small_subfaces!(bgmodel,X,T,TRI,arrays...)
end

function max_length(model::CartesianDiscreteModel)
  float(get_cartesian_descriptor(model).sizes[1])
end

function max_length(model::DiscreteModelPortion)
  max_length(model.parent_model)
end

function delete_small_subfaces!(bgmodel,X,T,p::Polytope{D},arrays...) where D
  h = max_length(bgmodel)
  c = array_cache(T)
  ids = findall( i -> measure(get_cell!(c,X,T,p,i)) < eps(h^D), 1:length(T) )
  deleteat!(T,ids)
  for array in arrays
    deleteat!(array,ids)
  end
end

function _get_threaded_empty_arrays(stl::STL)
  n = Threads.maxthreadid()
  [ _get_empty_arrays(stl::STL) for _ in 1:n ]
end

function _get_empty_arrays(stl::STL)
  P = eltype( get_vertex_coordinates(stl) )

  X = P[]
  T = Vector{Int32}[]
  k_to_io = Int8[]
  k_to_bgcell = Int32[]

  Xf = P[]
  Tf = Vector{Int32}[]
  f_to_bgcell = Int32[]
  f_to_stlf = Int32[]
  f_to_ios = Int8[]

  Xb = P[]
  Tb = Vector{Int32}[]
  fb_to_lbgf = Int32[]
  fb_to_io = Int8[]
  fb_to_bgcell = Int32[]

  (X,T,k_to_io,k_to_bgcell),
  (Xf,Tf,f_to_stlf,f_to_ios,f_to_bgcell),
  (Xb,Tb,fb_to_lbgf,fb_to_io,fb_to_bgcell)
end

function _init_io_arrays(model::DiscreteModel,p::Polytope)
  ncells = num_cells(model)
  nnodes_x_cell = num_vertices(p)
  nfacets_x_cell = num_facets(p)

  bgcell_to_ioc = fill(Int8(UNSET),ncells)
  bgcell_node_to_io = fill(Int8(UNSET),nnodes_x_cell,ncells)
  bgcell_facet_to_ioc = fill(Int8(UNSET),nfacets_x_cell,ncells)
  bgcell_to_ioc, bgcell_node_to_io, bgcell_facet_to_ioc
end

function _get_cell_io(T_Γ,Kn_in,Kn_out)
  if !isnothing(T_Γ) && length(T_Γ) > 0
    FACE_CUT
  else
    if length(Kn_in) > 0 && length(Kn_out) == 0
      FACE_IN
    elseif length(Kn_in) == 0 && length(Kn_out) > 0
      FACE_OUT
    else
      vin = volume(Kn_in)
      vout = volume(Kn_out)
      vin > vout ? FACE_IN : FACE_OUT
    end
  end
end

function _append_submesh!(submesh,cells_in,cells_out,faces,bfaces_in,bfaces_out,bgcell)

  i = Threads.threadid()
  _submesh = submesh[i]
  _append_subcells!(_submesh,cells_in...,FACE_IN,bgcell)
  _append_subcells!(_submesh,cells_out...,FACE_OUT,bgcell)
  _append_subfacets!(_submesh,faces...,bgcell)
  _append_boundary_facets!(_submesh,bfaces_in...,FACE_IN,bgcell)
  _append_boundary_facets!(_submesh,bfaces_out...,FACE_OUT,bgcell)
end

function _append_subcells!(submesh_arrays,Xn,Tn,io,bgcell)
  subcells,subfacets,bfacets = submesh_arrays
  sc = (Xn,Tn,Fill(io,length(Tn)),Fill(bgcell,length(Tn)))
  _append_grids!(subcells,sc)
  submesh_arrays
end

function _append_subfacets!(submesh_arrays,Xfn,Tfn,fn_to_f,fn_to_ios,bgcell)
  subcells,subfacets,bfacets = submesh_arrays
  sf = (Xfn,Tfn,fn_to_f,fn_to_ios,Fill(bgcell,length(Tfn)))
  _append_grids!(subfacets,sf)
end

function _append_boundary_facets!(submesh_arrays,X,T,f_to_lbgf,io,bgcell)
  subcells,subfacets,bfacets = submesh_arrays
  bf = X,T,f_to_lbgf,Fill(io,length(T)),Fill(bgcell,length(T))
  _append_grids!(bfacets,bf)
  submesh_arrays
end

function _append_threaded_submesh!(submesh)
  n = Threads.maxthreadid()
  for i in 2:n
    _append_submesh_arrays!(submesh[1],submesh[i])
  end
  submesh[1]
end

function _append_submesh_arrays!(a,b)
  for (ai,bi) in zip(a,b)
    _append_grids!(ai,bi)
  end
  a
end

function _append_grids!(
  a::Tuple{Vector{<:VectorValue},Vector{<:Vector},Vararg{<:Vector}},
  b::Tuple{AbstractVector{<:VectorValue},AbstractVector,Vararg})

  Xa,Ta,Va... = a
  Xb,Tb,Vb... = b
  nnodes = length(Xa)
  map!(i->map!(j->j+nnodes,i,i),Tb,Tb)
  append!(Ta,Tb)
  append!(Xa,Xb)
  for (va,vb) in zip(Va,Vb)
    append!(va,vb)
  end
  a
end

function _reduce_io_arrays(model::DiscreteModel,io_arrays)
  bgcell_to_io, bgcell_node_to_io, bgcell_facet_to_io = io_arrays
  D = num_dims(model)
  topo = get_grid_topology(model)
  bgnode_to_io = fill(Int8(UNSET),num_vertices(topo) )
  bgfacet_to_io = fill(Int8(UNSET),num_facets(topo) )
  c_to_n = get_cell_vertices(topo)
  c_to_f = get_faces(topo,D,D-1)
  nc = array_cache(c_to_n)
  nf = array_cache(c_to_f)
  for cell in 1:num_cells(model)
    for (i,bg_n) in enumerate( getindex!(nc,c_to_n,cell) )
      io = bgcell_node_to_io[i,cell]
      io ≠ UNSET || continue
      bgnode_to_io[bg_n] ≠ FACE_CUT || continue
      if bgnode_to_io[bg_n] ∉ (UNSET,io)
        io = FACE_CUT
      end
      bgnode_to_io[bg_n] = io
    end
    for (i,bg_f) in enumerate( getindex!(nf,c_to_f,cell) )
      io = bgcell_facet_to_io[i,cell]
      if bgfacet_to_io[bg_f] ∉ (UNSET,io)
        io = FACE_CUT
      end
      bgfacet_to_io[bg_f] = io
    end
  end
  bgcell_to_io, bgnode_to_io, bgfacet_to_io
end

function _simplexify_boundary(Kn_in,Kn_out,Γk,stl;surfacesource)
  if surfacesource == :both
    S = (Kn_in,Kn_out,Γk)
    l = (FACE_IN,FACE_OUT,FACE_CUT)
    X_Γ,T_Γ,f_to_f,f_to_ios = simplexify_boundary(S,l,stl)
  else
    if surfacesource == :skin
      S = Γk
      ios = FACE_CUT
    elseif surfacesource == :interior
      S = Kn_in
      ios = FACE_IN
    elseif surfacesource == :exterior
      S = Kn_out
      ios = FACE_OUT
    else
      @notimplemented "surfacesource=$surfacesource is not implemented"
    end
    X_Γ,T_Γ,f_to_f = simplexify_boundary(S,stl)
    f_to_ios = isnothing(T_Γ) ? nothing : fill(Int8(ios),length(T_Γ))
  end
  X_Γ,T_Γ,f_to_f,f_to_ios
end

function _get_cell_facets_to_iscut(Γk,p;surfacesource)
  f_to_iscut = falses( num_facets(p) )
  if surfacesource == :skin
    v_to_Π = Γk.metadata.vertex_to_planes
    for v in 1:length(v_to_Π)
      for Π in v_to_Π[v]
        if is_cell_facet(Π,num_facets(p))
          f_to_iscut[ cell_facet(Π) ] = true
        end
      end
    end
  end
  f_to_iscut
end
