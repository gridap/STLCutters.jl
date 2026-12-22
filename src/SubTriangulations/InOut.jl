# Inside / outside / cut labels: of the nodes and facets of a cut cell, from its polyhedra;
# and of the cells that are not cut, propagated from the cut ones.

function propagate_inout!(bgmodel,bgcell_to_ioc,bgnode_to_io;all_defined)
  propagate_inout!(bgmodel,bgcell_to_ioc,bgnode_to_io,FACE_IN)
  if all_defined
    replace!(bgcell_to_ioc, UNSET => FACE_OUT )
  else
    propagate_inout!(bgmodel,bgcell_to_ioc,bgnode_to_io,FACE_OUT)
  end
  bgcell_to_ioc
end

"""
    propagate_inout!(bgmocel,bgcell_to_inoutcut,bgnode_to_inoutcut,in_or_out)

  Propagates IN or OUT (`in_or_out`) label of each backgroun cell
  (`bgcell_to_inoutcut`) through the nodes of the background
  model (`bgnode_to_inoutcut`).
  It overwrites `bgcell_to_inoutcut``.


  It is implemented with a deep-first search algorithm that stops at CUT cells.
"""
function propagate_inout!(bgmodel,bgcell_to_ioc,bgnode_to_io,in_or_out)
  D = num_dims(bgmodel)
  grid_topology = get_grid_topology(bgmodel)
  stack = Int32[]
  n_to_c = get_faces(grid_topology,0,D)
  c_to_n = get_faces(grid_topology,D,0)
  node_cache = array_cache(c_to_n)
  neig_node_cache = array_cache(c_to_n)
  neig_cell_cache = array_cache(n_to_c)
  for cell in 1:num_cells(grid_topology)
    if bgcell_to_ioc[cell] ∈ (FACE_CUT,in_or_out)
      resize!(stack,0)
      push!(stack,cell)
      while !isempty(stack)
        current_cell = pop!(stack)
        for node in getindex!(node_cache,c_to_n,current_cell)
          if bgnode_to_io[node] == in_or_out ||
             ( bgcell_to_ioc[cell] == in_or_out &&
               bgnode_to_io[node] == UNSET )

            for neig_cell in getindex!(neig_cell_cache,n_to_c,node)
              if bgcell_to_ioc[neig_cell] == UNSET
                bgcell_to_ioc[neig_cell] = in_or_out
                push!(stack,neig_cell)
                for neig_node in getindex!(neig_node_cache,c_to_n,neig_cell)
                  if bgnode_to_io[neig_node] == UNSET
                    bgnode_to_io[neig_node] = in_or_out
                  end
                end
              end
            end
          end
        end
      end
    end
  end
  bgcell_to_ioc
end

function set_facets_as_inout!(bgmodel,bgcell_to_ioc,bgfacet_to_ioc)
  D = num_dims(bgmodel)
  grid_topology = get_grid_topology(bgmodel)
  c_to_f = get_faces(grid_topology,D,D-1)
  cache = array_cache(c_to_f)
  for cell in 1:num_cells(grid_topology)
    bgcell_to_ioc[cell] ≠ FACE_CUT || continue
    for facet in getindex!(cache,c_to_f,cell)
      bgfacet_to_ioc[facet] = bgcell_to_ioc[cell]
    end
  end
  bgfacet_to_ioc
end

function get_cell_nodes_to_inout(polys_in,polys_out,p::Polytope)
  node_to_inout = fill(UNSET,num_vertices(p))

  complete_nodes_to_inout!(node_to_inout,polys_in,FACE_IN,p)
  complete_nodes_to_inout!(node_to_inout,polys_out,FACE_OUT,p)
  node_to_inout
end

function get_cell_facets_to_inoutcut(polys_in,polys_out,p::Polytope)
  facet_to_inoutcut = fill(UNSET,num_facets(p))

  complete_facets_to_inoutcut!(facet_to_inoutcut,polys_in,FACE_IN,p)
  complete_facets_to_inoutcut!(facet_to_inoutcut,polys_out,FACE_OUT,p)
  @assert UNSET ∉ facet_to_inoutcut
  facet_to_inoutcut
end

function complete_nodes_to_inout!(node_to_inout,polys,inout,p::Polytope)
  for poly in polys
    v_to_Π = poly.metadata.vertex_to_planes
    for v in 1:num_vertices(poly)
      isactive(poly,v) || continue
      node = find_polytope_vertex(v_to_Π[v],p)
      if node != UNSET
        _inout = inout
        if node_to_inout[node] ∉ (inout,UNSET)
          _inout = FACE_CUT
        end
        node_to_inout[node] = _inout
      end
    end
  end
  node_to_inout
end

function find_polytope_vertex(planes,p::Polytope)
  if is_n_cube(p)
    _find_n_cube_vertex(planes,p)
  else
    _find_polytope_vertex(planes,p)
  end
end

function _find_polytope_vertex(planes,p::Polytope)
  D = num_dims(p)
  n_facets = num_faces(p,D-1)
  if count(Π -> is_cell_facet(Π,n_facets),planes) == D
    f_to_v = get_faces(p,D-1,0)
    v_to_f = get_faces(p,0,D-1)
    i = findfirst(Π -> Π < 0,planes)
    f = cell_facet(planes[i])
    for v in f_to_v[f]
      if all(f->cell_facet_id(f) ∈ planes,v_to_f[v])
        return v
      end
    end
  end
  UNSET
end

function _find_n_cube_vertex(planes,p::Polytope)
  @notimplementedif !is_n_cube(p)
  D = num_dims(p)
  if count(Π -> is_cell_facet(Π,2*D),planes) == D
    i = 0
    node = 0
    for _ in 1:D
      i = findnext(Π -> Π < 0, planes,i+1)
      f = cell_facet(planes[i])
      d = D - ((f-1)>>1)
      ud = iseven(f)
      node |= ud<<(d-1)
    end
    node += 1
  else
    node = UNSET
  end
  node
end

function complete_facets_to_inoutcut!(facet_to_inoutcut,polys,inout,p::Polytope)
  nf = num_facets(p)
  facet_list = Int32[]
  for poly in polys
    v_to_Π = poly.metadata.vertex_to_planes
    foreach_face(poly) do face
      copy!(facet_list,v_to_Π[first(face)])
      filter!(Π->is_cell_facet(Π,nf),facet_list)
      for v in face
        filter!(in(v_to_Π[v]),facet_list)
      end
      !isempty(facet_list) || return
      f = cell_facet( only(facet_list) )
      if facet_to_inoutcut[f] == UNSET
        facet_to_inoutcut[f] = inout
      elseif facet_to_inoutcut[f] ≠ inout
        facet_to_inoutcut[f] = FACE_CUT
      end
    end
  end
  facet_to_inoutcut
end
