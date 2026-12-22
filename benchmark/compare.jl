# julia benchmark/compare.jl <old label> <new label>: time and allocation ratios new/old.

function read_results(label)
  lines = readlines(joinpath(@__DIR__,"results","$label.tsv"))
  header = lines[1]
  rows = Dict{Tuple{String,String},Tuple{Float64,Float64}}()
  order = Tuple{String,String}[]
  for l in lines[3:end]
    f = split(l,'\t')
    key = (String(f[1]),String(f[2]))
    rows[key] = (parse(Float64,f[3]),parse(Float64,f[4]))
    push!(order,key)
  end
  header,rows,order
end

function main(old,new)
  ho,ro,order = read_results(old)
  hn,rn,_ = read_results(new)
  println(ho); println(hn); println()
  println(rpad("case",21),rpad("stage",16),lpad("old [s]",10),lpad("new [s]",10),lpad("time ×",9),lpad("bytes ×",9))
  for key in order
    haskey(rn,key) || continue
    (to,bo),(tn,bn) = ro[key],rn[key]
    println(rpad(key[1],21),rpad(key[2],16),lpad(round(to,sigdigits=4),10),lpad(round(tn,sigdigits=4),10),
      lpad(round(tn/to,digits=2),9),lpad(round(bn/max(bo,1),digits=2),9))
  end
end

main(ARGS[1],ARGS[2])
