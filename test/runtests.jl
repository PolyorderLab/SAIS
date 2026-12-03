using Test, SAIS402Beta, LinearAlgebra, Statistics, HDF5, MAT, YAML
const S=SAIS402Beta
include("cell_scope.jl")
function spheres(points;n=24,sigma=.065,weights=ones(size(points,1)))
    v=zeros(n,n,n)
    for I in CartesianIndices(v),j in axes(points,1)
        delta=mod.((collect(Tuple(I)).-1)./n-points[j,:].+.5,1).-.5
        v[I]+=weights[j]*exp(-sum(abs2,delta)/(2sigma^2))
    end
    v=.01 .+.95 .*v./maximum(v);[v,1 .-v],Matrix{Float64}(I,3,3)
end
@testset "Numerical conventions" begin
    @test S.freq(6)==[0,1,2,-3,-2,-1]
    @test S.freq(5)==[0,1,2,-2,-1]
    @test S.hnf([2 0 2;0 3 3])==[2 0;0 3]
    @test S.assignment([1. 5;3 2])==[1.,2.]
    @test S.align_peaks([1.,2.,3.],[1.,1.,1.],[1.,2.,3.])==0
    @test S.canonical("LAMs")=="LAM"
    @test S.canonical("PtS2")=="PtS"
    @test S.euler6(trues(3,3,3))==1
    m=falses(12,12,12);m[1:3,:,:].=true
    @test S.periodic_euler(m)==0
    @test S.topology(m)[3]["spanning_axes"]==[1,2]
end
@testset "Layer routing and repeat checks" begin
    x=collect(0:134)./135;a=.3 .+.2 .*cos.(4pi.*x);f=[a,1 .-a];A=fill(6.,1,1)
    @test S.lamellar(f)!==nothing
    @test S.lam_family(f,A)["verified_repeats"]==2
    @test S.lamellar([a+.08*cos.(2pi.*x),1 .-a-.08*cos.(2pi.*x)])===nothing
    single=.3 .+.2 .*cos.(2pi.*x)
    @test S.peak_diagnostic([single,1 .-single],A)["width_cv"]===nothing
    small,B,info=S.reduce_supercell(f,A)
    @test info["reduced"] && info["repeats"]==[2]
    @test B≈fill(3.,1,1)
    v=[.3+.15cos(2pi*(i+j)/24) for i in 0:23,j in 0:23];v3=repeat(reshape(v,24,24,1),1,1,4)
    fs,B,route=S.project([v3,1 .-v3],Matrix{Float64}(I,3,3))
    @test route["effective_dimension"]==2 && size(B)==(2,2)
    @test S.lamellar(fs)!==nothing
    vals,check=S.transform_fields([v,1 .-v],[1. 1;0 1])
    @test check["accepted"] && vals!==nothing
end
@testset "Conservative particle acceptance" begin
    for phase in ("SC","BCC","FCC")
        f,A=spheres(S.PROTOTYPES[phase]);r=S.apply_acceptance(S.D(candidate=phase,status="scattering_supported"),f,A)
        @test r["candidate"]==phase
        r2=S.apply_acceptance(S.D(candidate=phase,status="scattering_supported"),[circshift(v,(3,0,0)) for v in f],A)
        @test r2["candidate"]==phase
        @test !S.accept_network(f,A,"SG")["passed"]
    end
    f,A=spheres(S.PROTOTYPES["FCC"];weights=[1.,1,1,.98])
    @test S.apply_acceptance(S.D(candidate="FCC",status="scattering_supported"),f,A)["candidate"]===nothing
    @test S.apply_acceptance(S.D(candidate="BCC",status="review_conflict"),f,A)["status"]=="review_conflict"
    @test S.pointfit(S.PROTOTYPES["HCP"].+.13,Matrix(Diagonal([1.,sqrt(3),2.4])),S.PROTOTYPES["HCP"];full=true,name="HCP")<1e-10
    @test S.pointfit(S.PROTOTYPES["HCP"],Matrix{Float64}(I,3,3),S.PROTOTYPES["HCP"];full=true,name="HCP")===nothing
    x=collect(0:31).*2pi./32
    g=[sin(a)*cos(b)+sin(b)*cos(c)+sin(c)*cos(a) for a in x,b in x,c in x];v=(g.-minimum(g))./S.ptp(g)
    @test S.accept_network([v,1 .-v],Matrix{Float64}(I,3,3),"SG")["passed"]
end
@testset "Periodic morphology descriptors" begin
    n=24;v=zeros(n,n,n)
    for I in CartesianIndices(v)
        x,y,z=(collect(Tuple(I)).-1)./n
        dist(a,b)=abs(mod(a-b+.5,1)-.5)
        v[I]=min(hypot(dist(y,.2),dist(z,.2)),hypot(dist(x,.2),dist(z,.7)),hypot(dist(x,.7),dist(y,.7)))<.07 ? 1. : 0.
    end
    names=S.classify_topology(S.tri_audit([v,1 .-v],Matrix{Float64}(I,3,3)),Matrix{Float64}(I,3,3))
    @test length(names)==1 && names[1]["structure_name"]=="TriCylinder"
    for I in CartesianIndices(v)
        x,y,z=(collect(Tuple(I)).-1)./n .-.5;v[I]=hypot(hypot(x,y)-.24,z)<.07 ? 1. : 0.
    end
    names=S.classify_topology(S.tri_audit([v,1 .-v],Matrix{Float64}(I,3,3)),Matrix{Float64}(I,3,3))
    @test length(names)==1 && names[1]["structure_name"]=="Torus"
end
function joint_fixture(p;amp=.003,F=7.64000013,status="JuPolyorder.Successful()",residual=1e-7)
    config=S.D(system=S.D(components=[S.D(type="BCP",volume_fraction=1.,length=1.,blocks=[S.D(segment="A",length=.2),S.D(segment="B",length=.8)])],chain_density=1.,χN_map=[["A","B",54.]]),scft=S.D(tolmode="Residual",relative=false,tol=1e-4),cellopt=S.D(gtol=1e-5))
    summary=S.D(F=F,residual=residual,stress_norm=1e-6,convergence=status,lattice=S.D(unitcell=S.D(dim=1,a=6.)))
    YAML.write_file(joinpath(p,"config.yml"),config);YAML.write_file(joinpath(p,"summary.yml"),summary)
    a=.2 .+amp.*cos.(2pi.*collect(0:79)./40);[a,1 .-a]
end
@testset "Energy and convergence do not create phase labels" begin
    mktempdir() do p
        model=S.D(candidate="LAM",status="one_dimensional_structure_supported")
        f=joint_fixture(p);r=S.apply_joint(model,f,p)
        @test r["status"]=="review_DIS_vs_weak_order" && r["candidate"]===nothing
        f=joint_fixture(p;amp=1e-9,F=7.64);r=S.apply_joint(S.D(candidate=nothing,status="DIS_candidate"),f,p)
        @test r["candidate"]=="DIS"
        f=joint_fixture(p;amp=.15,F=7.);r=S.apply_joint(model,f,p)
        @test r["candidate"]=="LAM" && !r["database_written"]
        @test !r["joint_evidence"]["thermodynamic_global_stability_proven"]
        @test S.apply_joint(S.D(candidate="HEX",status="review_conflict"),f,p)["candidate"]===nothing
        f=joint_fixture(p;amp=.15,F=7.,residual=.1)
        @test S.apply_joint(model,f,p)["status"]=="review_convergence_unverified"
        f=joint_fixture(p;amp=.15,F=7.7)
        @test S.apply_joint(model,f,p)["status"]=="review_above_DIS_energy"
        h5open(joinpath(p,"densities.h5"),"w") do h;h["phiA"]=f[1];h["phiB"]=f[2];end
        loaded,A,before=S.loadfields(p);@test loaded==f && A==fill(6.,1,1)
        @test S.loadfields(p)[3]==before
        MAT.matwrite(joinpath(p,"legacy.mat"),Dict("A"=>A,"phiA"=>f[1],"phiB"=>f[2]);version="v4")
        mf,ma,_=S.loadfields(joinpath(p,"legacy.mat"));@test mf==f && ma==A
        B=[1. -.5;0 sqrt(3)/2];v=reshape(collect(1.:20.),4,5)
        h5open(joinpath(p,"objects.mat"),"w") do h
            h["phiA"]=v;h["phiB"]=1 .-v;h["M"]=Matrix(inv(transpose(B)))
            h["component"]=[HDF5.Reference(h,"phiA"),HDF5.Reference(h,"phiB")]
        end
        mf,ma,_=S.loadfields(joinpath(p,"objects.mat"));@test mf==[v,1 .-v] && ma≈B
    end
    tr=Dict("trace_cell.csv"=>S.D(last_record=S.D(unitcell="[1,2]",nevals_solve="10")),"trace_solve.csv"=>S.D(last_record=Dict("unit cell"=>"[1,2]","nevals"=>"10","residual"=>"0.01")))
    conv=S.D(passed=true,residual_tolerance=1e-4)
    @test S.trace_audit(tr,conv)["conflict"]
    tr["trace_solve.csv"]["last_record"]["nevals"]="9"
    @test !S.trace_audit(tr,conv)["conflict"]
    if all(isfile,values(S.reference_paths()))
        @test length(S.reference_libraries()[3])==25
    else
        @test_skip false # Optional integration check; requires authorized private libraries.
    end
end

@testset "External reference configuration" begin
    paths=S.reference_paths(;directory=nothing)
    @test Set(keys(paths))==Set([2,3])
    @test all(startswith(p,"/home/zyc/polymer-db/") for p in values(paths))
    @test_throws ArgumentError S.reference_paths(;directory="relative/path")
    mktempdir() do p
        resolved=S.reference_paths(;directory=p)
        @test all(dirname(v)==p for v in values(resolved))
        @test_throws ArgumentError S.checked_reference_paths(;directory=p)
        for v in values(resolved);write(v,"not a reference library");end
        @test_throws ArgumentError S.checked_reference_paths(;directory=p)
    end
end
