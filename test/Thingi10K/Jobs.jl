# The Thingi10K battery: where the models are, which jobs, and how to run a list of them.

include(joinpath(@__DIR__,"..","Battery.jl"))

"Folder with `raw_meshes/<id>.stl`; `STLCUTTERS_THINGI10K` overrides the default."
data_dir() = get(ENV,"STLCUTTERS_THINGI10K",
  normpath(joinpath(@__DIR__,"..","..","..","data","thingi10k")))

model_file(id) = joinpath(data_dir(),"raw_meshes","$id.stl")

"Ids of the models on disk, sorted."
function available_models()
  dir = joinpath(data_dir(),"raw_meshes")
  isdir(dir) || return Int[]
  sort!([parse(Int,first(splitext(f))) for f in readdir(dir) if endswith(f,".stl")])
end

"""
Jobs that cannot be run today, left out of the battery (see README.md). A job comes back
when the cause is fixed: delete it from here and record its line in the reference.
"""
const EXCLUDED_JOBS = [
  # Too much memory: a few cut cells with 700 to 1800 STL facets each.
  (1063853,10,:hex),            # more than 40 GiB
  (1063853,10,:unstructured),   # 30 GiB
  (1063854,10,:hex),            # more than 40 GiB
  (1063854,10,:unstructured),   # more than 40 GiB
]

"""
The jobs of the battery: every model on `ns` Cartesian backgrounds, plus other kinds at
`n_other`, without `EXCLUDED_JOBS`.
"""
function battery_jobs(ids=available_models();ns=(10,20,40),others=(:tet,:unstructured),n_other=10)
  jobs = Tuple{Int,Int,Symbol}[]
  for id in ids
    append!(jobs,((id,n,:hex) for n in ns))
    append!(jobs,((id,n_other,bg) for bg in others))
  end
  filter!(!in(EXCLUDED_JOBS),jobs)
end

"""
    run_battery(jobs; out=nothing, skip=Set())

`jobs`: iterable of `(id, n, bg)`. Returns the results; with `out`, appends one line per
job to that file as it goes (a stopped run can be resumed with `skip = keys(read_results(out))`).
"""
function run_battery(jobs;out=nothing,skip=Set())
  results = []
  io = out === nothing ? devnull : open(out,"a")
  out !== nothing && filesize(out) == 0 && println(io,join(COLUMNS,'\t'))
  for (id,n,bg) in jobs
    (id,n,bg) in skip && continue
    r = run_job(model_file(id),n;bg,id)
    print_row(io,r)
    push!(results,r)
  end
  out === nothing || close(io)
  results
end
