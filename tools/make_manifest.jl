using SHA, JSON3
root=dirname(@__DIR__)
files=vcat(["Project.toml","Manifest.toml","entry.jl","VERSION","RULESET_REVISION"],
    ["src/"*n for n in readdir(joinpath(root,"src")) if endswith(n,".jl")],
    ["test/"*n for n in readdir(joinpath(root,"test")) if endswith(n,".jl")],
    ["tools/"*n for n in readdir(joinpath(root,"tools")) if endswith(n,".jl") || endswith(n,".py")],
    ["references/manifest.json"])
manifest=Dict("version"=>strip(read(joinpath(root,"VERSION"),String)),"implementation_language"=>"Julia",
    "integrated_v403_commit"=>"81c1ace80b3260a34298c10d0ddb2ef390ac28c0",
    "python_oracle_commit"=>"7439304d867ab0adac761f0cdf68540cf18659b8",
    "files"=>Dict(n=>bytes2hex(sha256(read(joinpath(root,n)))) for n in sort(files)))
write(joinpath(root,"SOURCE_MANIFEST.json"),JSON3.write(manifest)*"\n")
println("Wrote ",length(files)," source/dependency/reference hashes.")
