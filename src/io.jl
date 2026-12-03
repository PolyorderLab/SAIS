sha(path)=bytes2hex(SHA.sha256(read(path)))
metadata_path(directory,stem)=joinpath(directory,isfile(joinpath(directory,stem*".yml")) ? stem*".yml" : stem*".json")
function loadfields(path)
    path=abspath(path)
    if isdir(path)
        f=h5open(joinpath(path,"densities.h5"),"r") do h
            [Float64.(read(h[k])) for k in sort(collect(keys(h))) if startswith(k,"phi")]
        end
        summary_path=metadata_path(path,"summary")
        u=YAML.load_file(summary_path)["lattice"]["unitcell"];d=Int(u["dim"]);a=Float64(u["a"]);A=fill(a,1,1)
        if d>=2;b=Float64(u["b"]);g=Float64(u["γ"]);A=[a b*cos(g);0 b*sin(g)];end
        if d==3
            c=Float64(u["c"]);al=Float64(u["α"]);be=Float64(u["β"]);x=c*cos(be);y=c*(cos(al)-cos(be)*cos(g))/sin(g)
            A=[A[1,1] A[1,2] x;0 A[2,2] y;0 0 sqrt(c*c-x*x-y*y)]
        end
        h=Dict{String,Any}(basename(p)=>sha(p) for p in (joinpath(path,"densities.h5"),summary_path))
    elseif HDF5.ishdf5(path)
        f,A=h5open(path,"r") do h
            refs=vec(read(h["component"]));([Float64.(read(h[r])) for r in refs],inv(transpose(read(h["M"]))))
        end;h=D();h[basename(path)]=sha(path)
    else
        data=MAT.matread(path);raw=data["A"];A=raw isa Number ? fill(Float64(raw),1,1) : Matrix{Float64}(raw);f=[Float64.(data[k]) for k in ("phiA","phiB","phiC") if haskey(data,k)]
        size(A,1)==1 && (f=[vec(x) for x in f]);h=D();h[basename(path)]=sha(path)
    end
    f,Matrix{Float64}(A),h
end
function read_references(path)
    h5open(path,"r") do f
        function readref(r)
            a=read(f[r]);eltype(a)<:HDF5.Reference ? [readref(v) for v in vec(a)] : a
        end
        out=Dict{String,Any}()
        for name in keys(f["dict"])
            pair=vec(read(f["dict/"*name]));p,m=pair;pattern=read(f[p]);rs=Any[]
            for i in axes(pattern,1)
                flag,hr=pattern[i,1],pattern[i,2];groups=readref(hr)
                groups isa AbstractArray{<:Number} && (groups=[groups])
                push!(rs,(Float64(first(vec(readref(flag)))),[Int.(vec(g)) for g in groups]))
            end
            out[name]=(rs,Matrix{Float64}(read(f[m])))
        end;out
    end
end
function reference_paths(;directory=get(ENV,"SAIS_REFERENCE_DIR",nothing))
    directory===nothing || isabspath(directory) || throw(ArgumentError("SAIS_REFERENCE_DIR must be an absolute directory path"))
    manifest=readjson(joinpath(ROOT,"references","manifest.json"));paths=Dict{Int,String}()
    for item in manifest["files"]
        path=directory===nothing ? item["path"] : joinpath(directory,item["filename"])
        paths[Int(item["dimension"])]=path
    end
    Set(keys(paths))==Set([2,3]) || throw(ArgumentError("Reference manifest must specify dimensions 2 and 3"))
    paths
end
function checked_reference_paths(;directory=get(ENV,"SAIS_REFERENCE_DIR",nothing))
    paths=reference_paths(;directory);manifest=readjson(joinpath(ROOT,"references","manifest.json"))
    for item in manifest["files"]
        path=paths[Int(item["dimension"])]
        isfile(path) || throw(ArgumentError("Private reference library not found: $path. Set SAIS_REFERENCE_DIR to an authorized local directory; libraries are not bundled or downloaded."))
        filesize(path)==item["size"] || throw(ArgumentError("Reference library size mismatch: $path"))
        sha(path)==item["sha256"] || throw(ArgumentError("Reference library SHA-256 mismatch: $path"))
    end
    paths
end
function reference_libraries(;directory=get(ENV,"SAIS_REFERENCE_DIR",nothing))
    Dict(d=>read_references(path) for (d,path) in checked_reference_paths(;directory))
end
function plain(x)
    x isa AbstractDict && return Dict(string(k)=>plain(v) for (k,v) in x)
    x isa NamedTuple && return Dict(string(k)=>plain(v) for (k,v) in pairs(x))
    x isa AbstractArray && return ndims(x)==1 ? [plain(v) for v in x] : [plain(collect(selectdim(x,1,i))) for i in axes(x,1)]
    x isa Tuple && return [plain(v) for v in x]
    x isa AbstractFloat && !isfinite(x) && return nothing
    x
end
writejson(p,x)=write(p,JSON3.write(plain(x)))
readjson(p)=plain(JSON3.read(read(p,String)))
