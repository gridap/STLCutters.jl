# Reading and writing STL files, and the download of models of the Thingi10K dataset.

"""
    read_stl(filename)

  Read STL file with `MeshIO.jl` and `Gridap.jl` arrays:
  - `vertex_to_coordinates` is a vector of `Point{3,Float64}`
  - `facet_to_vertices` is a `Gridap.Table` of `Int`
  - `facet_to_normals` is a vector of `VectorValue{3,Float64}`
"""
function read_stl(filename::String)
  mesh = _load(filename)
  vertex_to_coordinates = MeshIO.decompose(MeshIO.Point3,mesh)
  facet_to_vertices = MeshIO.decompose(MeshIO.TriangleFace,mesh)
  vertex_to_normals = MeshIO.decompose_normals(mesh)
  vertex_to_coordinates = Vector{Point{3,Float64}}( vertex_to_coordinates )
  facet_to_vertices = Table( Vector{Vector{Int}}( facet_to_vertices ) )
  vertex_to_normals = Vector{VectorValue{3,Float64}}( vertex_to_normals )
  facet_to_normals = vertex_to_normals[1:3:end]
  vertex_to_coordinates,facet_to_vertices,facet_to_normals
end

function _load(filename)
  if Sys.islinux()
    F = _file_format(filename)
    load(File{F}(filename))
  else
    load(filename)
  end
end

function _file_format(filename)
  ext =  lowercase(last(splitext(filename)))
  stl,obj = ".stl",".obj"
  ext == stl && !_is_binary(filename) && return format"STL_ASCII"
  ext == stl && _is_binary(filename) && return format"STL_BINARY"
  ext == obj && return format"OBJ"
  msg = "Invalid file format: $filename"
  @unreachable msg
end

function _get_encoding(filename)
  @notimplementedif !Sys.islinux()
  cmd = `file --mime-encoding $filename`
  read(cmd,String)
end

_is_binary(filename) = contains(_get_encoding(filename),"binary")

function Base.convert(::Type{Point{D,T}},x::MeshIO.Point{D}) where {D,T}
  Point{D,T}(x.data)
end

function Base.convert(::Type{Vector{T}},x::MeshIO.TriangleFace) where T
  convert.(T,collect(x))
end

"""
    save_as_stl(stl::DiscreteModel,filename)

  Save `DiscreteModel{2,3}` into a STL file.
"""
function save_as_stl(stl::DiscreteModel{Dc,Dp},filename) where {Dc,Dp}
  (Dc == 2 && Dp == 3 ) || error("Geometry incompatible with STL format")
  filename *= ".stl"
  file = File{format"STL_BINARY"}(filename)
  facetype = MeshIO.GLTriangleFace
  pointtype = MeshIO.Point3f
  normaltype = MeshIO.Vec3f
  faces = Array{facetype}(undef, num_cells(stl))
  vertices = Array{pointtype}(undef, num_cells(stl) * 3)
  normals = Array{normaltype}(undef, num_cells(stl) * 3)
  for i in 1:num_cells(stl)
    faces[i] = facetype( (i-1)*3+1,(i-1)*3+2, (i-1)*3+3 )
    n = normal(get_cell(stl,i))
    normals[ (i-1)*3+1 ] = normaltype(Tuple(n)...)
    normals[ (i-1)*3+2 ] = normals[ (i-1)*3+1 ]
    normals[ (i-1)*3+3 ] = normals[ (i-1)*3+1 ]
    coords = get_cell_coordinates(stl)[i]
    vertices[ (i-1)*3+1 ] = pointtype(Tuple(coords[1])...)
    vertices[ (i-1)*3+2 ] = pointtype(Tuple(coords[2])...)
    vertices[ (i-1)*3+3 ] = pointtype(Tuple(coords[3])...)
  end
  mesh = MeshIO.Mesh(vertices, faces; normals=normals)
  save(file,mesh)
  filename
end

"""
    save_as_stl(stl::Vector{<:DiscreteModel},filename)

  Save a list of `DiscreteModel{2,3}` into STL files. It save the files as
  `filename_1.stl`, `filename_2.stl`,..., `filename_n.stl``.
"""
function save_as_stl(stls::Vector{<:DiscreteModel},filename)
  files = []
  for (i,stl) in enumerate(stls)
    f = save_as_stl(stl,filename*"_$i")
    push!(files,f)
  end
  files
end

"""
    download_thingi10k(id;path"")

Dowloads surface model from [thingiverse](https://www.thingiverse.com)
indexed by FileID at [Thingi10K](https://ten-thousand-models.appspot.com).

It returns the path to the downloaded file.

# Example

```@repl
julia> download_thingi10k(293137)
"293137.stl"
```
"""
function download_thingi10k(id;path="")
  url = "https://www.thingiverse.com/download:$id"
  r = Downloads.request(url)
  if 200 ≤ r.status ≤ 399
    _,ext = splitext(r.url)
    ext, = split(ext,'?')
    mkpath(path)
    filename = joinpath(path,"$id$ext")
    Downloads.download(url,filename)
  else
    @warn "$id is no longer available on Thingiverse (ERROR $(r.status))"
    filename = nothing
  end
  filename
end
