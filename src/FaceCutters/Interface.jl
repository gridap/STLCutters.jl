#
# The face cutter as a cutter of GridapEmbedded.
#

"""
    FaceCutter(;genus_free=false,options...)

  Cutter that returns a conforming polytopal model:

      cut(FaceCutter(),bgmodel,geo::STLGeometry) -> FaceCutResult

  `result.model` is a `PolytopalDiscreteModel` with the uncut cells of the Cartesian
  `bgmodel` and, for every cut cell, its polytopes inside and outside the surface;
  `result.cell_to_bgcell`, `result.cell_to_inout` (GridapEmbedded's `IN` / `OUT`) and
  `result.cell_is_cut` describe its cells.

  With `genus_free=true` the cells with tunnels are split ([`face_cut_genus_free`](@ref)).
  The `options` are those of [`face_cut`](@ref) (`merge_tol`, `collapse_tol`, ...).
"""
struct FaceCutter{T} <: Cutter
  genus_free::Bool
  options::T
end

FaceCutter(;genus_free=false,options...) = FaceCutter(genus_free,options)

function cut(cutter::FaceCutter,bgmodel::DiscreteModel,geo::STLGeometry)
  cut(cutter,bgmodel,TriSurface(geo))
end

function cut(cutter::FaceCutter,bgmodel::DiscreteModel,S::TriSurface)
  cutting = cutter.genus_free ? face_cut_genus_free : face_cut
  result = cutting(bgmodel,S;cutter.options...)
  cell_to_inout = map( l -> Int8( l == IN ? GridapEmbedded.Interfaces.IN : GridapEmbedded.Interfaces.OUT ), result.cell_to_inout )
  FaceCutResult(result.model,result.cell_to_bgcell,cell_to_inout,result.cell_is_cut,result.cc)
end
