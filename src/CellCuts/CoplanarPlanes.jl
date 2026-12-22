# Planes that coincide up to the tolerance (two facets of the surface, a facet and a facet of
# the cell) are linked to one representative, and the distances to them are made consistent,
# so that every decision of the cell cut sees one plane.

function _merge_coplanar_planes!(Γk0,K,stl,Πk,Πr,Πf;atol)
  snap_distances!(Γk0,K;atol=atol/10)
  Π_to_qp_Π = merge_coplanar_with_cell_planes(Γk0,K,stl,Πk,Πr,Πf;atol)
  correct_plane_distances!(Γk0,Π_to_qp_Π,stl;atol)
  set_linked_planes!(Γk0,Π_to_qp_Π)
  set_linked_planes!(K,Π_to_qp_Π)
end

function snap_distances!(P,Q;atol)
  snap_distances!(P;atol)
  snap_distances!(Q;atol)
end

function snap_distances!(P;atol)
  Π_to_v_to_dist = get_plane_distances(P.metadata)
  for i in 1:length(Π_to_v_to_dist)
    v_to_dist = Π_to_v_to_dist[i]
    for v in 1:length(v_to_dist)
      if abs(v_to_dist[v]) < atol
        v_to_dist[v] = 0.0
      end
    end
  end
end

function merge_coplanar_with_cell_planes(S,K,stl,Πk,Πr,Πf;atol)
  planes = S.metadata.plane_to_ids
  plane_to_qp_plane = fill(Int32(UNSET),length(planes))
  for (i,Πi) in enumerate(planes)
    Πi < 0 || continue
    for (j,Πj) in enumerate(planes)
      Πj > 0 || continue
      if are_quasi_coplanar(K,S,Πi,Πj,stl;atol,restrict=true)
        s = relative_orientation(Πi,Πj,Πk,Πr,Πf,stl;atol)
        plane_to_qp_plane[j] = i * s
        plane_to_qp_plane[i] = i
      end
    end
  end
  plane_to_qp_plane
end

function relative_orientation(i,j,Πk,Πr,Πf,stl;atol)
  Πi = _get_plane(i,Πk,Πr,Πf,stl)
  Πj = _get_plane(j,Πk,Πr,Πf,stl)
  relative_orientation(Πi,Πj;atol)
end

function _get_plane(fi,Πk,Πr,Πf,stl)
  D = num_dims(stl)
  facedims = get_facedims(stl)
  rf_offset = get_offset(stl,D-1)
  f_offset = get_offset(stl,D)
  if fi < 0
    Πi = Πk[ abs(fi) ]
  else
    Πi = facedims[fi] == D ? Πf[fi-f_offset] : Πr[fi-rf_offset]
  end
  Πi
end

function correct_plane_distances!(S,plane_to_qp_plane,stl;atol)
  plane = S.metadata.plane_to_ids
  Π_to_v_to_dist = S.metadata.plane_to_vertex_to_distances
  v_to_f = S.metadata.vertex_to_original_faces
  for (i,qp_i) in enumerate( plane_to_qp_plane )
    qp_i ≠ 0 || continue
    v_to_dist = Π_to_v_to_dist[ abs(qp_i) ]
    for v in 1:length(v_to_dist)
      if plane[i] ∈ v_to_f[v]
        v_to_dist[v] = 0.0
      end
    end
  end
end

function set_linked_planes!(poly::Polyhedron,Π_to_qp_Π)
  planes = poly.metadata.plane_to_ids
  set_linked_planes!(poly,Π_to_qp_Π,planes)
end

function are_quasi_coplanar(K,S,Πi,Πj,stl;atol,restrict=false)
  distance_between_planes(S,Πi,Πj,stl;restrict) < atol && return true
  distance_between_planes(K,Πi,Πj,stl;restrict) < atol && return true
  false
end

function merge_coplanar_planes!(Γk0,K,stl,Πr,Πf;atol)
  Π_to_refΠ,Πs = link_planes!(Γk0,K,stl,Πr,Πf;atol)
  set_linked_planes!(Γk0,Π_to_refΠ,Πs)
  set_linked_planes!(K,Π_to_refΠ,Πs)
end

function link_planes!(surf::Polyhedron,cell::Polyhedron,stl::STL,Πr,Πf;atol)
  planes = surf.metadata.plane_to_ids
  default_out = fill(UNSET,length(planes)), planes
  Π_to_faces = find_faces_on_planes!(surf,stl;atol)
  maximum(length,Π_to_faces) > 0 || return default_out
  Π_to_coplanar_Π = link_coplanar_planes(surf,cell,stl,Π_to_faces;atol)
  maximum(length,Π_to_coplanar_Π) > 0 || return default_out
  Π_to_ref_Π =  group_coplanar_planes(planes,Π_to_coplanar_Π)
  merge_faces!(Π_to_faces,planes,Π_to_ref_Π)
  correct_distances!(surf,Π_to_ref_Π,Π_to_faces)
  Π_to_ref_Π = mark_inverted_planes!(Π_to_ref_Π,planes,Πr,Πf,stl;atol)

  Π_to_ref_Π, planes
end

function find_faces_on_planes!(surf::Polyhedron,stl::STL;atol)
  planes = surf.metadata.plane_to_ids
  v_to_f = surf.metadata.vertex_to_original_faces
  f_to_v = get_face_vertices(stl)
  c = array_cache(f_to_v)
  vertices = Int32[]
  Π_to_faces = [ Int32[] for _ in 1:length(planes) ]
  for (i,Π) in enumerate(planes)
    Π > 0 || continue
    faces = Π_to_faces[i]
    dists = get_plane_distances(surf.metadata,Π)
    empty!(vertices)
    for v in 1:num_vertices(surf)
      @assert isactive(surf,v)
      if abs(dists[v]) < atol/10
        push!(vertices,v)
        dists[v] = 0
      end
    end
    for v in vertices
      for f in v_to_f[v]
        Π ≠ f || continue
        f ∉ faces || continue
        f ∈ planes || continue
        face_on_plane = true
        for _v in getindex!(c,f_to_v,f)
          if !any( i-> first(v_to_f[i]) == _v, vertices )
            face_on_plane = false
            break
          end
        end
        if face_on_plane
          push!(faces,f)
        end
      end
    end
  end
  Π_to_faces
end

function link_coplanar_planes(surf,cell,stl,Π_to_faces;atol)
  planes = surf.metadata.plane_to_ids
  Π_to_ref_Π = surf.metadata.plane_to_ref_plane
  Π_to_coplanar_Π = [ Int32[] for _ in 1:length(planes) ]
  D = num_dims(stl)
  facedims = get_facedims(stl)
  for (i,Π) in enumerate(planes)
    Π > 0 || continue
    Π_to_ref_Π[i] == UNSET || continue
    faces = Π_to_faces[i]
    for f in faces
      d = facedims[f]
      j = findfirst(isequal(f),planes)
      Π_to_ref_Π[j] == UNSET || continue
      if d == D-1
        if Π ∈ Π_to_faces[j] && are_quasi_coplanar(surf,cell,Π,f,stl;atol)
          push!(Π_to_coplanar_Π[i],f)
        end
      elseif d == D
        if are_quasi_coplanar(surf,cell,Π,f,stl;atol)
          push!(Π_to_coplanar_Π[i],f)
        end
      end
    end
  end
  for (i,Πi) in enumerate(planes)
    Πi > 0 || continue
    for Πj in Π_to_coplanar_Π[i]
      j = findfirst(isequal(Πj),planes)
      if Πi ∉ Π_to_coplanar_Π[j]
        push!(Π_to_coplanar_Π[j],Πi)
      end
    end
  end
  Π_to_coplanar_Π
end

function group_coplanar_planes(planes,Π_to_coplanar_Π)
  Π_to_ref_Π = collect(1:length(planes))
  stack = Int32[]
  for (i,Πi) in enumerate(planes)
    Πi > 0 || continue
    Π_to_ref_Π[i] == i || continue
    empty!(stack)
    push!(stack,i)
    while !isempty(stack)
      j = pop!(stack)
      for Πk in Π_to_coplanar_Π[j]
        k = findfirst(isequal(Πk),planes)
        i ≠ k || continue
        Π_to_ref_Π[k] == k || continue
        Π_to_ref_Π[k] = i
        push!(stack,k)
      end
    end
  end
  for i in reverse(1:length(Π_to_ref_Π))
    if Π_to_ref_Π[i] > 0 && Π_to_ref_Π[i] ≠ i
      Π_to_ref_Π[ Π_to_ref_Π[i] ] = -Π_to_ref_Π[i]
      Π_to_ref_Π[i] = -Π_to_ref_Π[i]
    end
  end
  for i in 1:length(Π_to_ref_Π)
    if Π_to_ref_Π[i] > 0
      Π_to_ref_Π[i] = UNSET
    else
      Π_to_ref_Π[i] = -Π_to_ref_Π[i]
    end
  end
  Π_to_ref_Π
end

function merge_faces!(Π_to_faces,planes,Π_to_ref_Π)
  for (i,Πi) in enumerate(planes)
    Πi > 0 || continue
    Π_to_ref_Π[i] ≠ i || continue
    Π_to_ref_Π[i] ≠ UNSET || continue
    for f in Π_to_faces[i]
      if f ∉ Π_to_faces[Π_to_ref_Π[i]]
        push!(Π_to_faces[Π_to_ref_Π[i]],f)
      end
    end
  end
end

function correct_distances!(surf,Π_to_ref_Π,Π_to_faces)
  planes = surf.metadata.plane_to_ids
  v_to_f = surf.metadata.vertex_to_original_faces
  for (i,Πi) in enumerate(planes)
    Πi > 0 || continue
    Π_to_ref_Π[i] == i || continue
    !isempty(Π_to_faces[i]) || continue
    dists = get_plane_distances(surf.metadata,Πi)
    for v in 1:num_vertices(surf)
      dists[v] ≠ 0 || continue
      if any( f-> f ∈ v_to_f[v], Π_to_faces[i] )
        dists[v] = 0
      end
    end
  end
end

function mark_inverted_planes!(Π_to_ref_Π,planes,Πr,Πf,stl;atol)
  D = num_dims(stl)
  facedims = get_facedims(stl)
  rf_offset = get_offset(stl,D-1)
  f_offset = get_offset(stl,D)
  for i in 1:length(Π_to_ref_Π)
    Π_to_ref_Π[i] ∉ (UNSET,i) || continue
    j = Π_to_ref_Π[i]
    fi = planes[i]
    fj = planes[j]
    Πi = facedims[fi] == D ? Πf[fi-f_offset] : Πr[fi-rf_offset]
    Πj = facedims[fj] == D ? Πf[fj-f_offset] : Πr[fj-rf_offset]
    if relative_orientation(Πi,Πj;atol) < 0
      Π_to_ref_Π[i] = -Π_to_ref_Π[i]
    end
  end
  Π_to_ref_Π
end

function relative_orientation(Π1,Π2;atol)
  d = normal(Π1) ⋅ normal(Π2)
  @assert abs(d) > atol
  sign(d)
end

function distance_between_planes(poly::Polyhedron,Π1,Π2,stl;restrict=false)
  v_to_Π = poly.metadata.vertex_to_planes
  v_to_of = poly.metadata.vertex_to_original_faces
  if restrict
    @assert Π1 < 0
    @assert Π2 > 0
    if get_facedims(stl)[Π2] == 1
      e = Π2 - get_offset(stl,1)
      f1,f2 = get_faces(stl,1,num_dims(stl))[e]
      f1,f2 = (f1,f2) .+ get_offset(stl,num_dims(stl))
    else
      f1,f2 = Π2,Π2
    end
  end
  dist1 = get_plane_distances(poly.metadata,Π1)
  dist2 = get_plane_distances(poly.metadata,Π2)
  max_dist_a = 0.0
  for v in 1:num_vertices(poly)
    if !restrict || any( Π -> Π ∈ v_to_Π[v] || Π ∈ v_to_of[v], (Π1,f1,f2) )
      _d = abs(dist1[v] - dist2[v])
      max_dist_a = max(max_dist_a,_d)
    end
  end
  max_dist_b = 0.0
  for v in 1:num_vertices(poly)
    if !restrict || any( Π -> Π ∈ v_to_Π[v] || Π ∈ v_to_of[v], (Π1,f1,f2) )
      _d = abs(dist1[v] + dist2[v])
      max_dist_b = max(max_dist_b,_d)
    end
  end
  min( max_dist_a, max_dist_b)
end

function set_linked_planes!(poly::Polyhedron,Π_to_ref_Π,planes)
  _Π_to_ref_Π = poly.metadata.plane_to_ref_plane
  _planes = poly.metadata.plane_to_ids
  Π_to_v_to_dist = poly.metadata.plane_to_vertex_to_distances
  for (i,Π) in enumerate(planes)
    Π_to_ref_Π[i] ≠ UNSET || continue
    ref_Π = planes[abs(Π_to_ref_Π[i])]
    j = findfirst(isequal(Π),_planes)
    ref_j = findfirst(isequal(ref_Π),_planes)
    _Π_to_ref_Π[j] = ref_j * sign(Π_to_ref_Π[i])

    for v in 1:length(Π_to_v_to_dist[j])
      Π_to_v_to_dist[j][v] =  Π_to_v_to_dist[ref_j][v] * sign(Π_to_ref_Π[i])
    end
  end
end
