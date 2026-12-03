using SAIS402Beta
paths=SAIS402Beta.checked_reference_paths()
for dim in sort(collect(keys(paths)))
    println("Verified private ",dim,"D reference library: ",paths[dim])
end
