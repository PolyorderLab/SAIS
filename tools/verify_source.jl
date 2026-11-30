using SHA, JSON3
root=dirname(@__DIR__)
manifest=JSON3.read(read(joinpath(root,"SOURCE_MANIFEST.json"),String))
for (name,expected) in manifest.files
    path=joinpath(root,String(name))
    bytes2hex(sha256(read(path)))==expected || error("Source hash mismatch: $name")
end
println("Verified ",length(manifest.files)," source/dependency/reference files.")
