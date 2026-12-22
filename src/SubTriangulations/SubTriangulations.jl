# `subtriangulate`: the cut of every background cell touched by the surface, assembled into
# three simplicial grids (sub-cells, surface pieces, pieces of the background facets) and
# their labels.

const DEFAULT_TOL_FACTOR = 1e3

const FACE_CUT = -1

const FACE_IN = 1

const FACE_OUT = 2

"""
    SubtriangulationLabels

  Labels for the sub grids of [`subtriangulate`](@ref).

  It stores the following fields:
  - `cell_to_bgcell`: subcell to background cell
  - `cell_to_io`: subcell to IN/OUT
  - `face_to_stlface`: subface to STL face
  - `face_to_bgcell`: subface to background cell
  - `face_to_ios`: subface to surface source (IN,OUT,SKIN)
  - `bgcell_to_ioc`: background cell to IN/OUT/CUT
  - `bgface_to_ioc`: background face to IN/OUT/CUT
  - `bface_to_lbgface`: subface to local background face
  - `bface_to_bgcell`: subface to background cell
  - `bface_to_io`: subface to IN/OUT
"""
struct SubtriangulationLabels
  cell_to_bgcell::Vector{Int32}
  cell_to_io::Vector{Int8}
  face_to_stlface::Vector{Int32}
  face_to_bgcell::Vector{Int32}
  face_to_ios::Vector{Int8}
  bgcell_to_ioc::Vector{Int8}
  bgface_to_ioc::Vector{Int8}
  bface_to_lbgface::Vector{Int32}
  bface_to_bgcell::Vector{Int32}
  bface_to_io::Vector{Int8}
end

"""
    subtriangulate(bgmodel::DiscreteModel,stl::DiscreteModel;kwargs...)

  Intersection of each background cell in `bgmodel` with domain bounded by the
  `stl` surface.

  It returns a three grids and set of lables:
  - `cell_grid`: cell-wise volume grid of the intersection of each background cell and the interior of the domain.
  - `face_grid`: cell-wise surface grid of the intersection of each background cell and the `stl` surface.
  - `bface_grid`: facet-wise surface grid of the intersection of each background (d-1)-face and the interior of the domain.
  - `labels`: [`SubtriangulationLabels`](@ref) label IN/OUT/CUT, background cell, background face or STL face.


  # Optional keywords arguments:
  - `kdtree`: (default `false`) if `true` it uses a kdtree as a first step
  - `tolfactor`: (default `1e3`) relative tolerance with respect to machine
     precision (e.g., `1e-16*max_length(bgmodel)`)
  - `surfacesource`: (default `:skin`) source of the `face_grid`.
      - `:skin`: the intersection of the `stl` surface with each background cell
      - `:interior`: the part of the boundary of the interior `cell_grid` that lies on the surface
      - `:exterior`: the same, from the exterior `cell_grid`
      - `:both`: `:skin`, `:interior` and `:exterior` together, each with its label (debugging only)
  - `showprogress`: (default `true`) show progress bar
  - `all_defined`: (default `true`) if `true` all cells are defined as `IN`, `OUT` or `CUT`. If `false` undefined cells are allowed (only used for distributed meshes)
  - `cell_to_facets`: (default [`compute_cell_to_facets`](@ref)) precomputed cell to stl facets mapping.
"""
function subtriangulate(
  bgmodel::DiscreteModel,
  stlmodel::DiscreteModel;
  kdtree=false,
  tolfactor=DEFAULT_TOL_FACTOR,
  surfacesource=:skin,
  showprogress=true,
  all_defined=true,
  cell_to_facets=compute_cell_to_facets(bgmodel,STL(stlmodel)))

  grid = get_grid(bgmodel)
  p = get_polytope(only(get_reffes(bgmodel)))
  node_to_coords = get_node_coordinates(grid)
  cell_to_nodes = get_cell_node_ids(grid)
  stl = STL(stlmodel)
  atol = eps(grid)*tolfactor

  f_to_isempty = get_facet_to_isempty(stl;atol)
  Πf = get_facet_planes(stl)
  Πf = correct_small_facets_planes!(stl,Πf,f_to_isempty;atol)
  Πr = get_reflex_planes(stl,Πf)

  c_to_stlf = cell_to_facets

  Γ0 = Polyhedron(stl;metadata=clipping)

  submesh = _get_threaded_empty_arrays(stl)
  io_arrays = _init_io_arrays(bgmodel,p)
  caches = _get_threaded_caches(cell_to_nodes)

  cut_cells = filter(i->!isempty(c_to_stlf[i]),1:num_cells(grid))
  progress = progress_bar(cut_cells;showprogress)
  Threads.@threads for cell in cut_cells
    save_cell_submesh!(submesh,io_arrays,stl,p,cell,
      compute_polyhedra!(caches,Γ0,stl,p,f_to_isempty,Πf,Πr,
        c_to_stlf,node_to_coords,cell_to_nodes,cell;atol,kdtree)...
        ;surfacesource )
    next!(progress)
  end

  submesh = _append_threaded_submesh!(submesh)
  io_arrays = _reduce_io_arrays(bgmodel,io_arrays)
  bgcell_to_ioc, bgnode_to_io, bgfacet_to_ioc = io_arrays

  (X,T,k_to_io,k_to_bgcell), (Xf,F,f_to_stlf,f_to_ios,f_to_bgcell),
  (Xb,Tb,fb_to_lbg,fb_to_io,fb_to_bgcell) = submesh

  propagate_inout!(bgmodel,bgcell_to_ioc,bgnode_to_io;all_defined)
  set_facets_as_inout!(bgmodel,bgcell_to_ioc,bgfacet_to_ioc)

  delete_small_subcells!(bgmodel,X,T,k_to_io,k_to_bgcell)
  delete_small_subfacets!(bgmodel,Xf,F,f_to_stlf,f_to_ios,f_to_bgcell)
  delete_small_subfacets!(bgmodel,Xb,Tb,fb_to_lbg,fb_to_io,fb_to_bgcell)

  cell_grid = compute_grid(X,Table(T),TET)
  face_grid = compute_grid(Xf,Table(F),TRI)
  bface_grid = compute_grid(Xb,Table(Tb),TRI)

  labels = SubtriangulationLabels(
    k_to_bgcell, k_to_io,
    f_to_stlf, f_to_bgcell, f_to_ios,
    bgcell_to_ioc, bgfacet_to_ioc,
    fb_to_lbg,fb_to_bgcell,fb_to_io)

  cell_grid, face_grid, bface_grid, labels
end

function subtriangulate(bgmodel::DiscreteModel,args...;kwargs...)
  stlmodel = _to_stl_model(args...)
  subtriangulate(bgmodel,stlmodel;kwargs...)
end

function _to_stl_model(filename::AbstractString)
  X,T,N = read_stl(filename)
  stl = compute_stl_model(X,T)
  stl = merge_and_collapse(stl)
  stl
end

function progress_bar(a::AbstractVector;kw...)
  progress_bar(length(a);kw...)
end

function progress_bar(n::Integer;showprogress)
  p = Progress(n,
    desc="STLCutter: ",
    dt = 0.5,
    barglyphs=BarGlyphs("[=> ]"),
    barlen=40,
    color=:none,
    enabled=showprogress)
end
