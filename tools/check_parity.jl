# Oracle-generated fixtures are used only for development validation.
using SAIS402Beta, Test, LinearAlgebra
const S=SAIS402Beta
function nested(x)
    ns=Int[];v=x
    while v isa AbstractVector;push!(ns,length(v));v=first(v);end
    a=zeros(Tuple(ns))
    for I in CartesianIndices(a);a[I]=foldl((v,k)->v[k],Tuple(I);init=x);end;a
end
path=abspath(ARGS[1])
if !("--reference-only" in ARGS || "--cases-only" in ARGS) && isfile(joinpath(path,"numeric.json"))
@testset "Numerical primitives against frozen oracle" begin
    for row in S.readjson(joinpath(path,"numeric.json"))
        @test S.hnf(Int.(nested(row["Hinput"])))==nested(row["H"])
        @test S.assignment(nested(row["cost"]))≈row["assignment"]
        @test S.euler6(nested(row["mask"]).>0)==row["euler"]
        haskey(row,"topology") && @test S.topology(nested(row["mask"]).>0)[3]==row["topology"]
        ix,ps,ls,rs=S.peaks(row["v"];prominence=.05)
        @test ix.-1==row["peaks"]
        @test ps≈row["prominence"]
        @test [S.peakwidth(row["v"],p,pr,l,r,.5)[1] for (p,pr,l,r) in zip(ix,ps,ls,rs)]≈row["widths"]
    end
end
end
if !("--reference-only" in ARGS || "--cases-only" in ARGS) && isfile(joinpath(path,"acceptance.json"))
@testset "Acceptance against frozen oracle" begin
    for c in S.readjson(joinpath(path,"acceptance.json"))
        f=nested.(c["fields"]);A=nested(c["A"]);r=S.apply_acceptance(S.D(candidate=c["phase"],status="scattering_supported"),f,A)
        @test (c["id"],r["candidate"],r["acceptance_evidence"]["reason"])==(c["id"],c["candidate"],c["reason"])
    end
end
end
refs=S.reference_libraries();out=joinpath(path,"julia");mkpath(out);deltas=Any[]
if isfile(joinpath(path,"references.json"))
    @testset "Reference MAT parsing parity" begin
        expected=S.readjson(joinpath(path,"references.json"))
        for (ds,rs) in expected, (name,(pattern,M)) in rs
            jp,jm=refs[parse(Int,ds)][name]
            @test jm==nested(M)
            @test S.plain(jp)==pattern
        end
    end
end
"--reference-only" in ARGS && exit(0)
@testset "End-to-end oracle parity" begin
    for c in S.readjson(joinpath(path,"cases.json"))["cases"]
        println("Julia: ",c["id"]);flush(stdout)
        r=S.identify_case(c;refs);S.writejson(joinpath(out,c["id"]*".json"),r);oracle=S.readjson(joinpath(path,"oracle",c["id"]*".json"))
        ks=["candidate","status","morphology_candidate","morphology_status","scattering_candidate","reference_key"]
        differences=[k for k in ks if get(r,k,nothing)!=get(oracle,k,nothing)]
        isempty(differences) || push!(deltas,S.D(id=c["id"],differences=differences))
        @test isempty(differences)
    end
end
S.writejson(joinpath(path,"deltas.json"),deltas)
