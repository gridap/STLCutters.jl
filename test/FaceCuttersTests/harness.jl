# Common to the tests of the face cutter: cut, run the conformity battery
# (`ConformityChecks.jl`, from EmbeddedPolytopal.jl), report. Included in the module of
# each test file.
using Gridap, LinearAlgebra, Test
using Gridap.Geometry, Gridap.ReferenceFEs
using STLCutters
using STLCutters.FaceCutters
using STLCutters.FaceCutters: surface_volume, surface_area, bounding_box

include("ConformityChecks.jl")

"""
    run_case(S, bgmodel; verbose=true) -> (result, report)

Cuts `bgmodel` with the surface `S` and runs the conformity battery, plus:
volumes per background cell, IN volume = enclosed volume, interface area = surface area.
"""
function run_case(S, bgmodel; verbose=true, name="", cutter=face_cut, kwargs...)
  t = @elapsed res = cutter(bgmodel,S;kwargs...)
  bgvol = [prod(Tuple(x[8]-x[1])) for x in get_cell_coordinates(bgmodel)]
  r = check_polytopal_mesh(res.model; cell_to_parent=res.cell_to_bgcell, parent_volume=bgvol)
  check_inout!(r,res.model,res.cell_to_inout,surface_volume(S),surface_area(S))
  # FE-readiness of Gridap's *default* quadratures (a Gridap issue, not a mesh defect):
  # recorded as statistics, not as errors.
  rq = check_quadratures!(MeshCheckReport(),res.model)
  r.stats[:gridap_face_quad_failures] = get(rq.errors,:face_quadrature,0)
  r.stats[:cell_quad_failures] = get(rq.errors,:cell_quadrature,0)
  r.stats[:num_cut_cells] = length(unique(res.cell_to_bgcell[res.cell_is_cut]))
  r.stats[:num_aux_faces] = length(res.cc.aux_lines)
  r.stats[:time_cut] = round(t,digits=3)
  if verbose
    println("=== $name")
    print_report(r)
  end
  return res, r
end

# The STL files of test/data
const STL_MESHES = Dict(:rabbit=>"293137",:eiffel=>"550964",:statue=>"252119",:heart=>"65904",:triumph=>"551021")
load_stl(name::Symbol) = TriSurface(STLGeometry(joinpath(@__DIR__,"..","data",STL_MESHES[name]*".stl")))

# Background: the bounding box of the surface enlarged by `margin`
function stl_bg(S,n;margin=1.0)
  pmin, pmax = bounding_box(S)
  CartesianDiscreteModel(pmin .- margin, pmax .+ margin, n)
end

# Combinatorial signature of a model: faces/edges of every cell as vertex sets
function topology_signature(model)
  topo = get_grid_topology(model)
  sig = Dict{Int,Any}()
  for d in (1,2)
    f2v = get_faces(topo,d,0)
    c2f = get_faces(topo,3,d)
    sig[d] = Set([ sort([sort(collect(f2v[f])) for f in c2f[c]]) for c in 1:num_cells(model) ])
    sig[10+d] = length(f2v)
  end
  return sig
end
