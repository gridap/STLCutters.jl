# Benchmarks of the cut on geometries of test/data: how times and allocations evolve between
# changes, for the whole cut and for its pieces.
#
#   julia -t 1 --project=benchmark benchmark/benchmarks.jl <label> [reps=5] [budget=60] [cases=all]
#
# writes benchmark/results/<label>.tsv (one line per case and stage); compare two of them with
#
#   julia benchmark/compare.jl <old label> <new label>
#
# See README.md.

using STLCutters, Gridap, GridapEmbedded, Dates
using Gridap.Geometry, Gridap.ReferenceFEs
using STLCutters: STL, Polyhedron, get_stl, compute_cell_to_facets, subtriangulate

const DATA = joinpath(@__DIR__,"..","test","data")
const RESULTS = joinpath(@__DIR__,"results")

# name, file, cells along the longest side, kind of background. The first seven resolve the
# geometry (2 to 23 STL facets per cut cell on average, as in test/GeometriesTests.jl);
# `bunny_80` does not quite (18 on average, up to 88): the regime where the cell cut is slow.
const CASES = [
  (name="cube_20",             file="cube.stl",          n=20,  bg=:hex),
  (name="rabbit_40",           file="Bunny-LowPoly.stl", n=40,  bg=:hex),
  (name="wine_glass_40",       file="wine_glass.stl",    n=40,  bg=:hex),
  (name="chichen_itza_40",     file="47076.stl",         n=40,  bg=:hex),
  (name="chichen_itza_80",     file="47076.stl",         n=80,  bg=:hex),
  (name="chichen_itza_20_tet", file="47076.stl",         n=20,  bg=:tet),
  (name="eiffel_40",           file="550964.stl",        n=40,  bg=:hex),
  (name="knot_40",             file="37384.stl",         n=40,  bg=:hex),
  (name="bunny_80",            file="Bunny.stl",         n=80,  bg=:hex),
]

"Box 1.4 times the bounding box of `geo`, cubic cells, `n` along its longest side."
function background(geo,n,bg)
  pmin,pmax = get_bounding_box(geo)
  Δ = (pmax-pmin)*0.2
  pmin,pmax = pmin-Δ,pmax+Δ
  sides = Tuple(pmax-pmin)
  h = maximum(sides)/n
  partition = map(s->max(1,ceil(Int,s/h)),sides)
  model = CartesianDiscreteModel(pmin,pmin+VectorValue(partition.*h),partition)
  bg == :tet ? simplexify(model,positive=true) : model
end

"""
Minimum time [s] and bytes of `f()` after one warm-up run: over `reps` runs, or over fewer
(at least one) once they add up to `budget` seconds. Returns also the number of runs.
"""
function time_min(f,reps,budget)
  f()
  t,b,total,n = Inf,typemax(Int),0.0,0
  while n < reps && total < budget
    GC.gc()
    s = @timed f()
    t,b = min(t,s.time),min(b,s.bytes)
    total += s.time
    n += 1
  end
  t,b,n
end

# The three pieces of `subtriangulate`, called as it calls them (src/SubTriangulations.jl).
# They follow the kernel: when its functions change, so do these.

"What the cut needs from the surface, once: its planes and the surface as a polyhedron."
function surface_setup(stlmodel,atol)
  stl = STL(stlmodel)
  f_to_isempty = STLCutters.get_facet_to_isempty(stl;atol)
  Πf = STLCutters.get_facet_planes(stl)
  Πf = STLCutters.correct_small_facets_planes!(stl,Πf,f_to_isempty;atol)
  Πr = STLCutters.get_reflex_planes(stl,Πf)
  Γ0 = Polyhedron(stl;metadata=STLCutters.clipping)
  (;stl,f_to_isempty,Πf,Πr,Γ0)
end

"The polyhedra of every cut cell: inside and outside pieces and the surface in the cell."
function cell_cuts(model,surface,cell_to_facets,atol)
  (;stl,f_to_isempty,Πf,Πr,Γ0) = surface
  grid = get_grid(model)
  p = get_polytope(only(get_reffes(model)))
  node_to_coords,cell_to_nodes = get_node_coordinates(grid),get_cell_node_ids(grid)
  caches = STLCutters._get_threaded_caches(cell_to_nodes)
  map(filter(i->!isempty(cell_to_facets[i]),1:num_cells(grid))) do cell
    cell => STLCutters.compute_polyhedra!(caches,Γ0,stl,p,f_to_isempty,Πf,Πr,
      cell_to_facets,node_to_coords,cell_to_nodes,cell;atol,kdtree=false)
  end
end

"Sub-cells, surface pieces, cut background facets and labels from the polyhedra of the cells."
function cell_meshes(model,surface,cuts)
  stl = surface.stl
  p = get_polytope(only(get_reffes(model)))
  submesh = STLCutters._get_threaded_empty_arrays(stl)
  io_arrays = STLCutters._init_io_arrays(model,p)
  for (cell,polyhedra) in cuts
    STLCutters.save_cell_submesh!(submesh,io_arrays,stl,p,cell,polyhedra...;surfacesource=:skin)
  end
  submesh
end

"""
The stages of a cut, each timed on its own: `load` (read the file, build the surface),
`candidates` (STL facets near each cell), `subtriangulate` (everything after the
candidates) and `cut` (everything after loading, as the user calls it); and the pieces of
`subtriangulate`: `surface_setup`, `cell_cuts`, `cell_meshes` (the rest of it is the
assembly of the arrays and the propagation of in/out to the cells that are not cut).
"""
function stages(c)
  file = joinpath(DATA,c.file)
  geo = STLGeometry(file)
  model = background(geo,c.n,c.bg)
  stlmodel = get_stl(geo)
  cell_to_facets = compute_cell_to_facets(model,STL(stlmodel))
  atol = eps(get_grid(model))*STLCutters.DEFAULT_TOL_FACTOR
  surface = surface_setup(stlmodel,atol)
  cuts = cell_cuts(model,surface,cell_to_facets,atol)
  cutter = STLCutter(showprogress=false)
  info = (ncells=num_cells(model), nfacets=num_cells(stlmodel), ncut=count(!isempty,cell_to_facets))
  info, (
    load           = () -> STLGeometry(file),
    candidates     = () -> compute_cell_to_facets(model,STL(stlmodel)),
    surface_setup  = () -> surface_setup(stlmodel,atol),
    cell_cuts      = () -> cell_cuts(model,surface,cell_to_facets,atol),
    cell_meshes    = () -> cell_meshes(model,surface,cuts),
    subtriangulate = () -> subtriangulate(model,stlmodel;showprogress=false,cell_to_facets),
    cut            = () -> cut(cutter,model,geo),
  )
end

function commit()
  try
    readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`)*
      (isempty(readchomp(`git -C $(@__DIR__) status --porcelain -- src`)) ? "" : "+dirty")
  catch
    "unknown"
  end
end

function main(label;reps=5,budget=60.0,cases=CASES)
  out = joinpath(mkpath(RESULTS),"$label.tsv")
  open(out,"w") do io
    println(io,"# label=$label date=$(now()) commit=$(commit()) julia=$VERSION threads=$(Threads.nthreads()) reps=$reps budget=$budget cpu=$(Sys.cpu_info()[1].model)")
    println(io,join(("case","stage","time_s","bytes","ncells","ncut","nfacets","runs"),'\t'))
    for c in cases
      info,fs = stages(c)
      for (stage,f) in pairs(fs)
        t,b,runs = time_min(f,reps,budget)
        println(io,join((c.name,stage,t,b,info.ncells,info.ncut,info.nfacets,runs),'\t')); flush(io)
        println(rpad(c.name,21),rpad(stage,16),lpad(round(t,sigdigits=4),10)," s ",lpad(round(b/2^20,digits=1),10)," MiB")
        flush(stdout)
      end
    end
  end
  println("→ $out")
end

if abspath(PROGRAM_FILE) == @__FILE__
  isempty(ARGS) && error("usage: benchmarks.jl <label> [reps=5] [budget=60] [cases=name1,name2]")
  opts = Dict(split(a,"=";limit=2) for a in ARGS[2:end])
  names = haskey(opts,"cases") ? split(opts["cases"],",") : [c.name for c in CASES]
  main(ARGS[1];reps=parse(Int,get(opts,"reps","5")),
    budget=parse(Float64,get(opts,"budget","60")),cases=filter(c->c.name in names,CASES))
end
