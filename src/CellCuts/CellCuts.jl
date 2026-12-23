# The cut of one background cell by the surface: the surface restricted to the cell is
# clipped by the planes of the cell, and the cell is split by the planes of the surface
# (facets and reflex edges) into convex pieces inside and outside (`compute_polyhedra!`,
# `refine`, `decompose`).

# The polyhedra of one cell

function compute_polyhedra!(caches,Γ0,stl,p,f_to_isempty,Πf,Πr,
  c_to_stlf,node_to_coords,cell_to_nodes,cell;atol,kdtree)

  cell_coords = _get_cell_coordinates!(caches,node_to_coords,cell_to_nodes,cell)

   _faces = _get_cell_faces!(caches,stl,c_to_stlf,cell,f_to_isempty)
  facets,empty_facets,reflex_faces = _faces

  Πk = cell_plane_list(p,cell_coords)
  Πk⁺ = expand(Πk,atol)
  Πkf = surface_plane_list(stl,Πr,reflex_faces,Πf,facets)

  K = Polyhedron(p,cell_coords;metadata=clipping)
  Γk0 = restrict(Γ0,stl,c_to_stlf[cell])

  for poly in (Γk0,K)
    compute_distances!(poly,Πk)
    compute_distances!(poly,Πkf)
  end

  _merge_coplanar_planes!(Γk0,K,stl,Πk,Πr,Πf;atol)

  compute_distances!(Γk0,Πk⁺)
  Γk = clip(Γk0,Πk⁺,boundary=true)

  if isnothing(Γk)
    return nothing,nothing,nothing
  end

  planes = get_active_planes(Γk,K,stl)

  restrict_planes!(Γk0,planes)
  restrict_planes!(K,planes)

  merge_coplanar_planes!(Γk0,K,stl,Πr,Πf;atol)

  compute_distances!(Γk0,Πk⁺)
  Γk = clip(Γk0,Πk⁺,boundary=true)

  if isnothing(Γk) || isempty(get_original_facets(Γk,stl))
    nothing,nothing,nothing
  else
    if kdtree
      Γv,Kv = refine_by_vertices(Γk,K,atol)
      Γv,Kv = convert(Vector{typeof(Γk)},Γv),convert(Vector{typeof(K)},Kv)
    else
      Γv,Kv = [Γk],[K]
    end
    Kn_in = typeof(K)[]
    Kn_out = typeof(K)[]
    for (γk,k) in zip(Γv,Kv)
      k_in = refine(k,γk,stl,reflex_faces,empty_facets,inside=true)
      k_out = refine(k,γk,stl,reflex_faces,empty_facets,inside=false)
      append!(Kn_in,k_in)
      append!(Kn_out,k_out)
    end

    Γk = clip(Γk0,Πk)

    Kn_in,Kn_out,Γk
  end
end

# Its inputs: the coordinates of the cell, the surface faces that touch it, their planes

function _get_threaded_caches(c_to_n)
  n = Threads.maxthreadid()
  [ _get_caches(c_to_n) for _ in 1:n ]
end

function _get_caches(c_to_n)
  nc = array_cache(c_to_n)
  facets = Int32[]
  empty_facets = Int32[]
  reflex_faces = Int32[]
  nc,facets,empty_facets,reflex_faces
end

function _get_cell_coordinates!(caches,node_to_coords,cell_to_nodes,cell)
  i = Threads.threadid()
  nc, = caches[i]
  cell_nodes = getindex!(nc,cell_to_nodes,cell)
  cell_coords = view(node_to_coords,cell_nodes)
  map(i->Point(float.(Tuple(i))),cell_coords)
end

function _get_cell_faces!(caches,stl,c_to_stlf,cell,f_to_isempty)
  i = Threads.threadid()
  _,facets,empty_facets,reflex_faces = caches[i]
  D = num_dims(stl)
  get_reflex_faces!(reflex_faces,stl,c_to_stlf,cell)
  copy!(facets,c_to_stlf[cell])
  copy!(empty_facets,c_to_stlf[cell])
  filter!(f->f_to_isempty[f],empty_facets)
  map!(i->i+get_offset(stl,D),facets,facets)
  map!(i->i+get_offset(stl,D),empty_facets,empty_facets)
  map!(i->i+get_offset(stl,D-1),reflex_faces,reflex_faces)
  facets,empty_facets,reflex_faces
end

function get_reflex_faces!(rfaces,stl,c_to_stlf,cell)
  D = num_dims(stl)
  f_to_r = get_faces(stl,D,D-1)
  r_to_f = get_faces(stl,D-1,D)
  rc = array_cache(f_to_r)
  fc = array_cache(r_to_f)
  empty!(rfaces)
  for f in c_to_stlf[cell]
    for r in getindex!(rc,f_to_r,f)
      facets = getindex!(fc,r_to_f,r)
      r += get_offset(stl,D-2)
      if r ∉ rfaces && all( i -> i ∈ c_to_stlf[cell], facets )
        push!(rfaces,r)
      end
    end
  end
  rfaces
end

function filter_face_planes(
  stl::STL,
  reflex_planes::AbstractVector,
  reflex_faces::AbstractVector{<:Integer},
  facet_planes::AbstractVector,
  facets::AbstractVector{<:Integer})

  Dc = num_dims(stl)
  Πr = view(reflex_planes,reflex_faces .- get_offset(stl,Dc-1))
  Πf = view(facet_planes,facets .- get_offset(stl,Dc))
  lazy_append(Πr,Πf),lazy_append(reflex_faces,facets)
end

"""
    surface_plane_list(stl,reflex_planes,reflex_faces,facet_planes,facets) -> PlaneList

  The planes of the surface that cut a background cell: the bisector planes of the edges
  `reflex_faces` and the planes of `facets`, both given by their face id in `stl`, which is
  also the id of their plane.
"""
function surface_plane_list(stl::STL,reflex_planes,reflex_faces,facet_planes,facets)
  planes,ids = filter_face_planes(stl,reflex_planes,reflex_faces,facet_planes,facets)
  PlaneList(collect(Int32,ids),identity.(planes),fill(true,length(ids)))
end

# The cell split by the planes of the surface (refine), after the reflex edges (decompose)

function refine(
  K::Polyhedron,
  Γ::Polyhedron,
  stl::STL,
  reflex_faces::AbstractVector,
  empty_facets::AbstractVector=[],
  ;inside::Bool)

  reflex_faces = filter( f -> is_reflex(Γ,stl,f;inside), reflex_faces )
  K = copy(K)
  Γn,Kn = decompose(Γ,K,reflex_faces,empty_facets,stl)
  Kn_clip = empty(Kn)
  for (i,(Γi,Ki)) in enumerate(zip(Γn,Kn))
    facets = get_original_facets(Γi,stl)
    _clear_empty_facets!(facets,empty_facets)
    facets = _add_missing_facets(Γi,stl,facets,reflex_faces,empty_facets)
    @assert !isempty(facets)
    part_to_facets = get_disconnected_facets(Γi,stl)
    colour_to_facets = colour_facing_facets(Γi,facets,part_to_facets;inside)
    for facets in colour_to_facets
      Ki_clip = clip(Ki,facets;inside)
      !isnothing(Ki_clip) || continue
      push!(Kn_clip,Ki_clip)
    end
  end
  Kn_clip
end

# The pieces still to split wait in a stack instead of in recursive calls: a piece is
# referenced from nowhere once it is split, so its memory can be freed (the depth is up
# to the number of reflex faces). Last in, first out, the negative side on top: depth
# first, as the recursion it replaces, with the same pieces in the same order.
function decompose(surf::Polyhedron,cell::Polyhedron,rfaces,empty_facets,stl)
  Sr,Kr = typeof(surf)[],typeof(cell)[]
  # (surface piece, cell piece, first of `rfaces` still to try on them)
  stack = [(surf,cell,1)]
  while !isempty(stack)
    s,k,first_rface = pop!(stack)
    i = findnext(rf->has_original_reflex_face(s,rf,empty=false), rfaces, first_rface )
    if i === nothing
      push!(Sr,s)
      push!(Kr,k)
      continue
    end
    delete_inactive_planes!(s,k,stl)
    rf = rfaces[i]
    if !has_coplanars(s.metadata,rf) || !contains_coplanars(s.metadata,rf)
      s⁻,s⁺ = split_overlapping(s,rf)
      k⁻,k⁺ = split(k,rf)
      S = [s⁻,s⁺]
      K = [k⁻,k⁺]
      if any(isnothing,S) || any(!has_facets,S)
        S,K = _split_reflex_face(S,K,s,k,stl,rf,empty_facets)
      end
      if any(isnothing,K)
        j = findfirst(!isnothing,K)
        S,K = [S[j]],[K[j]]
      end
    else
      S,K = [s],[k]
    end
    # no piece is missing by now: the vectors are of polyhedra
    S = convert(Vector{typeof(surf)},S)
    K = convert(Vector{typeof(cell)},K)
    for j in reverse(eachindex(S))
      push!(stack,(S[j],K[j],i+1))
    end
  end
  Sr,Kr
end

function is_reflex(poly::Polyhedron,stl::STL,reflex_face;inside)
  Dc = num_dims(stl)
  rf = reflex_face - get_offset(stl,Dc-1)
  length(get_faces(stl,Dc-1,Dc)[rf]) == 2 || return false
  f1 = get_faces(stl,Dc-1,Dc)[rf][1] + get_offset(stl,Dc)
  f2 = get_faces(stl,Dc-1,Dc)[rf][2] + get_offset(stl,Dc)
  has_plane(poly.metadata,f1) || return false
  has_plane(poly.metadata,f2) || return false
  is_facet_in_facet(poly,f1,f2;inside) || return true
  is_facet_in_facet(poly,f2,f1;inside) || return true
  false
end

# refine: the facets whose planes cut the cell

function _clear_empty_facets!(facets::Vector,empty_facets::Vector)
  if length(facets) > 1
    ids = findall(in(empty_facets),facets)
    if length(ids) < length(facets)
      deleteat!(facets,ids)
    end
  end
  facets
end

function _add_missing_facets(
  surf::Polyhedron,
  stl::STL,
  facets,
  reflex_faces,
  empty_facets)

  D = num_dims(stl)
  rf_offset = get_offset(stl,D-1)
  f_offset = get_offset(stl,D)
  for f in facets
    has_coplanars(surf.metadata,f) || continue
    contains_coplanars(surf.metadata,f) || continue
    for rf in get_faces(stl,D,D-1)[f-f_offset]
      rf += rf_offset
      rf ∉ reflex_faces || continue
      has_original_reflex_face(surf,rf,empty=false) || continue
      for neig_f in get_faces(stl,D-1,D)[rf-rf_offset]
        neig_f += f_offset
        neig_f ∉ facets || continue
        if has_original_facet(surf,neig_f,empty=true)
          if neig_f ∈ empty_facets
            for e in get_faces(stl,D,D-1)[neig_f-f_offset]
              e += rf_offset
              e ≠ rf || continue
              for neig_neig_f in get_faces(stl,D-1,D)[e-rf_offset]
                neig_neig_f += f_offset
                neig_neig_f ≠ neig_f || continue
                neig_neig_f ∉ facets || continue
                if has_original_facet(surf,neig_neig_f,empty=true)
                  @notimplementedif neig_neig_f ∈ empty_facets
                  push!(facets,neig_neig_f)
                end
              end
            end
          else
            push!(facets,neig_f)
          end
        end
      end
    end
  end
  facets
end

# decompose: the split by one reflex edge

function _split_reflex_face(
  S,K,
  surf::Polyhedron,
  cell::Polyhedron,
  stl::STL,
  reflex_face::Integer,
  empty_facets::AbstractVector)

  D = num_dims(stl)
  rface_offset = get_offset(stl,D-1)
  facet_offset = get_offset(stl,D)
  neig_facets = get_faces(stl,D-1,D)[reflex_face-rface_offset]
  if !any(i->has_original_facet(surf,i+facet_offset),neig_facets) ||
     !has_original_reflex_face(surf,reflex_face,empty=false)

    Sr,Kr = [surf],[cell]
  else
    @notimplementedif count(in(empty_facets),neig_facets) > 1
    cond =
      f->!has_original_facet(surf,f+facet_offset) ||
        f+facet_offset∈empty_facets
    j = findfirst(cond,neig_facets)
    !isnothing(j) || error("Degenerated facet or sharp edge")
    missing_facet = neig_facets[j] + facet_offset
    _surf = _one_face_polyhedron(surf,missing_facet)
    j = findfirst(i->isnothing(i)||!has_facets(i),S)
    Sr,Kr = [surf,surf],K
    Sr[j] = _surf
  end
  Sr,Kr
end

function _one_face_polyhedron(poly::Polyhedron,face::Integer)
  v_to_f = get_metadata(poly).vertex_to_original_faces
  nodes = Int32[]
  for v in 1:num_vertices(poly)
    isactive(poly,v) || continue
    if face ∈ v_to_f[v]
      push!(nodes,v)
    end
  end
  sort!(nodes)
  r = restrict(poly,nodes)
  for v in 1:num_vertices(r)
    r.metadata.vertex_to_original_faces[v] = [face]
  end
  r
end

# refine: the connected parts of the surface, coloured by which ones face each other

function colour_facing_facets(poly::Polyhedron,facets,part_to_facets;inside)
  length(part_to_facets) > 1 || return [facets]
  f_to_part, parts = _get_facet_to_part(facets,part_to_facets)
  length(parts) > 1 || return [facets]
  p_to_p_to_facing = _get_part_to_part_to_facing(poly,facets,f_to_part,parts;inside)
  p_to_colour = fill(UNSET,length(parts))
  colour = Int32[]
  ids = Int32[]
  num_colours = 0
  for p in 1:length(parts)
    p_to_colour[p] == UNSET || continue
    num_colours += 1
    empty!(colour)
    push!(colour,p)
    for i in 1:length(parts)
      if p_to_p_to_facing[p][i] && p_to_p_to_facing[i][p] && i ∉ colour
        push!(colour,i)
      end
    end
    empty!(ids)
    for (i,p_i) in enumerate(colour)
      for p_j in colour
        if !p_to_p_to_facing[p_j][p_i]
          push!(ids,i)
          break
        end
      end
    end
    deleteat!(colour,ids)
    for p_i in colour
      p_to_colour[p_i] == UNSET || error("
      Ambiguity in colouring, check whether the STL geometry is a polyhedron, i.e., is solid and manifold. I.e., no self-intersections, no degenerate faces, water tight, manifold and no sharp edges.
      Run `check_requisites(geo,bgmodel)` (not checking self-intersections currently)")
      p_to_colour[p_i] = num_colours
    end
  end
  colour_to_facets = [ Int32[] for _ in 1:num_colours ]
  for (i,f) in enumerate(facets)
    g = p_to_colour[f_to_part[i]]
    push!(colour_to_facets[g],f)
  end
  colour_to_facets
end

function _get_facet_to_part(facets,part_to_facets)
  f_to_part = fill(UNSET,length(facets))
  for (i,f) in enumerate(facets)
    f_to_part[i] = findfirst( p -> f ∈ p, part_to_facets )
  end
  parts = unique(f_to_part)
  length(parts) > 1 || return f_to_part,parts
  for i in 1:length(facets)
    p = findfirst(isequal(f_to_part[i]),parts)
    f_to_part[i] = p
  end
  f_to_part,parts
end

function _get_part_to_part_to_facing(poly,facets,f_to_part,parts;inside)
  p_to_p_to_facing = [ trues(length(parts)) for _ in 1:length(parts) ]
  for (i,fi) in enumerate(facets), (j,fj) in enumerate(facets)
    fi ≠ fj || continue
    f_to_part[i] ≠ f_to_part[j] || continue
    if !is_facet_in_facet(poly,fj,fi;inside)
      p_to_p_to_facing[f_to_part[i]][f_to_part[j]] = false
    end
  end
  p_to_p_to_facing
end

function get_disconnected_facets(poly::Polyhedron,stl::STL)
  v_to_pv = poly.metadata.vertex_to_parent_vertex
  v_to_f = poly.metadata.vertex_to_original_faces
  facets = get_original_facets(poly,stl,empty=true)
  facet_to_part = fill(UNSET,length(facets))
  stack = Int32[]
  num_parts = 0
  for (i,facet) in enumerate(facets)
    facet_to_part[i] == UNSET || continue
    num_parts += 1
    facet_to_part[i] = num_parts
    empty!(stack)
    push!(stack,facet)
    while !isempty(stack)
      current_facet = pop!(stack)
      v,vnext = get_facet_onset(poly,current_facet) # reduce calls
      vcurrent = v
      while true
        if v_to_pv[vcurrent] ≠ v_to_pv[vnext]
          for fi in v_to_f[vcurrent]
            fi ≠ current_facet || continue
            for fj in v_to_f[vnext]
              fj ≠ current_facet || continue
              if fi == fj
                fi ∈ facets || continue
                _i = findfirst(isequal(fi),facets)
                facet_to_part[_i] == UNSET || continue
                facet_to_part[_i] = num_parts
                push!(stack,fi)
              end
            end
          end
        end
        vcurrent,vnext = vnext,next_vertex(poly,vcurrent,vnext)
        vcurrent ≠ v || break
      end
    end
  end
  part_to_facets = [ Int32[] for _ in 1:num_parts ]
  for (i,facet) in enumerate(facets)
    push!(part_to_facets[facet_to_part[i]],facet)
  end
  part_to_facets
end

function get_facet_onset(poly::Polyhedron,facet::Integer)
  v_to_pv = poly.metadata.vertex_to_parent_vertex
  v_to_f = poly.metadata.vertex_to_original_faces
  for v in 1:num_vertices(poly)
    if isactive(poly,v) && facet ∈ v_to_f[v]
      for vneig in get_graph(poly)[v]
        vneig ∉ (OPEN,UNSET) || continue
        if facet ∈ v_to_f[vneig]
          vcurrent = v
          vnext = vneig
          while vnext ≠ v
            vcurrent,vnext = vnext,next_vertex(poly,vcurrent,vnext)
            vnext ∉ (UNSET,OPEN) || break
            facet ∈ v_to_f[vnext] || break
          end
          if vnext == v
            return v,vneig
          end
        end
      end
    end
  end
end

function is_facet_in_facet(poly::Polyhedron,facet,plane;inside,atol=0)
  if has_coplanars(poly.metadata,plane)
    if are_coplanar(poly.metadata,facet,plane)
      return true
    end
  end
  v_to_f = get_metadata(poly).vertex_to_original_faces
  distances = get_plane_distances(get_metadata(poly),plane)
  smax = -Inf
  smin = Inf
  for v in 1:num_vertices(poly)
    isactive(poly,v) || continue
    if facet ∈ v_to_f[v] && plane ∉ v_to_f[v]
      smin = min(smin,distances[v])
      smax = max(smax,distances[v])
    end
  end
  ( smin ≥ 0 && smax ≥ atol ) && return !inside
  ( smin ≤ 0 && smax ≤ -atol ) && return inside
  false
end
