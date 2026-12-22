# Downloads a selection of the Thingi10K dataset (Zhou & Jacobson 2016) into the data folder.
#
#   julia test/Thingi10K/download.jl [nfiles=50] [max_faces=20000] [seed=1] [ids=...]
#
#   nfiles     number of models to sample from the valid set (`all` for every one)
#   max_faces  discard models with more triangles (`Inf` for no limit)
#   seed       seed of the random sample
#   ids        comma-separated file ids, downloaded as given (skips the sampling)
#
# Source: the HuggingFace mirror https://huggingface.co/datasets/Thingi10K/Thingi10K, which
# serves every model as `raw_meshes/<file_id>.<ext>` and the metadata as CSV. (The original
# Thingiverse links used by `STLCutters.download_thingi10k` now answer 403.) The Python
# package `thingi10k` wraps the same mirror; we only need two CSVs and single files, so
# plain HTTP from Julia avoids a Python dependency and the 9.6 GB tarball.
# (Script taken from EmbeddedPolytopal.jl, reports/02_thingi10k.)
#
# Valid set: the models that fulfil the input requirements of the cutters, as in Badia,
# Martorell & Verdugo (JCP 2022, §4.3): closed, edge- and vertex-manifold, oriented, no
# self-intersections, no degenerate or duplicated faces, solid and PWN. It has 4963 models,
# the number reported in the paper.
#
# Output, under `STLCUTTERS_THINGI10K` (default `<repo>/../data/thingi10k`, outside the repository:
# the models are not committed, for their size and licences):
#   metadata/{geometry_data,input_summary}.csv
#   raw_meshes/<file_id>.<ext>
#   selection.csv     file_id,num_faces,num_components,path (downloaded ones)
#
# The reference of the battery (reference.tsv) was recorded with `nfiles=200 max_faces=20000 seed=1`.
using Downloads, Random

const URL = "https://huggingface.co/datasets/Thingi10K/Thingi10K/resolve/main"
const ROOT = get(ENV,"STLCUTTERS_THINGI10K",
  normpath(joinpath(@__DIR__,"..","..","..","data","thingi10k")))

function parse_args(args)
  opts = Dict("nfiles"=>"50","max_faces"=>"20000","seed"=>"1","ids"=>"")
  for a in args
    k, v = split(a,"=";limit=2)
    haskey(opts,k) || error("Unknown option $k (valid: $(join(keys(opts),", ")))")
    opts[k] = v
  end
  return opts
end

function fetch(url,path;retries=3)
  isfile(path) && filesize(path) > 0 && return path
  for i in 1:retries
    try
      Downloads.download(url,path*".part")
      mv(path*".part",path;force=true)
      return path
    catch e
      i == retries && (@warn "Download failed: $url" exception=e; return nothing)
      sleep(2^i)
    end
  end
end

# Minimal CSV reader: the metadata files have no quoted fields
function read_csv(path)
  lines = readlines(path)
  header = split(lines[1],",")
  rows = [split(l,",") for l in lines[2:end] if !isempty(l)]
  return header, rows
end

"""
    valid_models() -> Vector{NamedTuple}

Models of Thingi10K that fulfil the input requirements (see the header), with their number
of faces, components and file extension.
"""
function valid_models()
  meta = mkpath(joinpath(ROOT,"metadata"))
  for f in ("geometry_data.csv","input_summary.csv")
    fetch("$URL/metadata/$f",joinpath(meta,f)) === nothing && error("Cannot download metadata $f")
  end
  # File extensions, from the original links (ID, Thing ID, License, Link, 7 boolean flags)
  _, srows = read_csv(joinpath(meta,"input_summary.csv"))
  ext = Dict(r[1] => lowercase(last(split(join(r[4:end-7],","),"."))) for r in srows)
  header, rows = read_csv(joinpath(meta,"geometry_data.csv"))
  col = Dict(String(h) => i for (i,h) in enumerate(header))
  val(r,k) = parse(Float64,r[col[k]])
  valid = filter(rows) do r
    val(r,"num_boundary_edges") == 0 && val(r,"vertex_manifold") == 1 &&
    val(r,"edge_manifold") == 1 && val(r,"oriented") == 1 &&
    val(r,"num_self_intersections") == 0 && val(r,"num_geometrical_degenerated_faces") == 0 &&
    val(r,"num_combinatorial_degenerated_faces") == 0 && val(r,"num_duplicated_faces") == 0 &&
    val(r,"solid") == 1 && val(r,"PWN") == 1
  end
  map(valid) do r
    id = String(r[col["file_id"]])
    (id=id, num_faces=Int(val(r,"num_faces")), num_components=Int(val(r,"num_connected_components")),
     ext=get(ext,id,"stl"))
  end
end

function main(args=ARGS)
  opts = parse_args(args)
  models = valid_models()
  println("Valid models: $(length(models))")
  if !isempty(opts["ids"])
    ids = Set(split(opts["ids"],","))
    chosen = filter(m -> m.id in ids, models)
    length(chosen) < length(ids) && @warn "Not in the valid set: $(setdiff(ids,Set(m.id for m in chosen)))"
  else
    maxf = parse(Float64,opts["max_faces"])
    pool = sort!(filter(m -> m.num_faces <= maxf, models); by=m->parse(Int,m.id))
    println("With at most $(opts["max_faces"]) faces: $(length(pool))")
    n = opts["nfiles"] == "all" ? length(pool) : min(parse(Int,opts["nfiles"]),length(pool))
    chosen = sort!(shuffle(MersenneTwister(parse(Int,opts["seed"])),pool)[1:n]; by=m->parse(Int,m.id))
  end
  dir = mkpath(joinpath(ROOT,"raw_meshes"))
  paths = asyncmap(chosen; ntasks=8) do m
    fetch("$URL/raw_meshes/$(m.id).$(m.ext)",joinpath(dir,"$(m.id).$(m.ext)"))
  end
  # The selection accumulates over calls: every valid model present on disk
  ondisk = filter(m -> isfile(joinpath(dir,"$(m.id).$(m.ext)")), models)
  open(joinpath(ROOT,"selection.csv"),"w") do io
    println(io,"file_id,num_faces,num_components,path")
    for m in ondisk
      println(io,"$(m.id),$(m.num_faces),$(m.num_components),$(joinpath(dir,"$(m.id).$(m.ext)"))")
    end
  end
  nfail = count(isnothing,paths)
  println("Downloaded $(length(chosen)-nfail)/$(length(chosen)) ($nfail failed); $(length(ondisk)) models in $(joinpath(ROOT,"selection.csv"))")
end

if abspath(PROGRAM_FILE) == @__FILE__
  main()
end
