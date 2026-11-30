using SHA, JSON3
root=dirname(@__DIR__)
files=vcat(["Project.toml","Manifest.toml","entry.jl","VERSION"],
    ["src/"*n for n in readdir(joinpath(root,"src")) if endswith(n,".jl")],
    ["test/runtests.jl"],
    ["tools/"*n for n in readdir(joinpath(root,"tools")) if endswith(n,".jl") || n=="parity_oracle.py"],
    ["scft_phase_identifier_v3/vendor/reference2d_20231228.mat","scft_phase_identifier_v3/vendor/reference3d_20240111.mat"])
manifest=Dict("version"=>"v4.0.2-beta","implementation_language"=>"Julia",
    "python_oracle_commit"=>"4e8d66fdf57d4dfb7cde578bd1badf17ca6e66b8",
    "files"=>Dict(n=>bytes2hex(sha256(read(joinpath(root,n)))) for n in sort(files)))
write(joinpath(root,"SOURCE_MANIFEST.json"),JSON3.write(manifest)*"\n")
println("Wrote ",length(files)," source/dependency/reference hashes.")
