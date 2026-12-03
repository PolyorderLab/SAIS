function scope_config()
    S.D(scft=S.D(tol=1e-7,relative=false,tolmode="Residual"),cellopt=S.D(tol_stress=1e-5),system=S.D(components=[S.D(type="BCP",volume_fraction=1.,length=1.,blocks=[S.D(segment="A",length=.4),S.D(segment="B",length=.6)])],chain_density=1.,χN_map=[["A","B",30.]]))
end
scope_summary()=S.D(convergence="Polyorder.Successful()",residual=1e-8,stress_norm=.3,F=5.,lattice=S.D(unitcell=S.D(dim=1,a=6.)))
@testset "v4.0.3 explicit cell scope" begin
    fixed=S.D(kind="fixed_cell");optimized=S.D(kind="cell_optimized");c=scope_config();s=scope_summary()
    ev=S.convergence_evidence(s,c,fixed)
    @test ev["passed"] && !ev["stress_required"] && ev["stress_norm"]==.3
    @test !S.convergence_evidence(s,c,optimized)["passed"]
    @test !S.convergence_evidence(s,c)["passed"]
    s["stress_norm"]=1e-6
    @test S.convergence_evidence(s,c,optimized)["passed"]
    s["residual"]=1e-6
    @test !S.convergence_evidence(s,c,optimized)["passed"]
    c=scope_config();c["cellopt"]=S.D(gtol=1e-5);s=scope_summary();s["stress_norm"]=1e-6;s["convergence"]="JuPolyorder.Successful()"
    @test S.convergence_evidence(s,c)["passed"]
    for context in (S.D(kind="unknown"),S.D(),Any[],S.D(kind=nothing))
        @test !S.convergence_evidence(scope_summary(),scope_config(),context)["passed"]
    end
    for status in ("Polyorder.Acceptable()","JuPolyorder.Acceptable()","Successful","Polyorder.NeedMoreIteration()",nothing)
        s=scope_summary();s["convergence"]=status
        @test !S.convergence_evidence(s,scope_config(),fixed)["passed"]
    end
    for residual in (-1.,NaN,Inf,1e-5)
        s=scope_summary();s["residual"]=residual
        @test !S.convergence_evidence(s,scope_config(),fixed)["passed"]
    end
    c=scope_config();c["scft"]["relative"]=true
    @test !S.convergence_evidence(scope_summary(),c,fixed)["passed"]
    c=scope_config();c["cellopt"]["gtol"]=1e-3;s=scope_summary();s["stress_norm"]=1e-6
    @test !S.convergence_evidence(s,c,optimized)["passed"]
    c=scope_config();c["cellopt"]["gtol"]=1e-5*(1+5e-13)
    @test S.convergence_evidence(s,c,optimized)["passed"]
    s=scope_summary();delete!(s,"stress_norm")
    @test S.convergence_evidence(s,scope_config(),fixed)["passed"]
    @test !S.convergence_evidence(s,scope_config(),optimized)["passed"]
    for stress in (-1.,NaN,Inf)
        s=scope_summary();s["stress_norm"]=stress
        @test !S.convergence_evidence(s,scope_config(),fixed)["passed"]
    end
    c=scope_config();c["calculation"]=fixed
    @test S.convergence_evidence(scope_summary(),c)["passed"]
    @test !S.convergence_evidence(scope_summary(),c,optimized)["passed"]
    mktempdir() do p
        v=.4 .+.15 .*cos.(collect(0:63).*2pi./64);fields=[v,1 .-v];c=scope_config();s=scope_summary()
        S.writejson(joinpath(p,"config.json"),c);S.writejson(joinpath(p,"summary.json"),s);S.writejson(joinpath(p,"calculation.json"),fixed)
        h5open(joinpath(p,"densities.h5"),"w") do h;h["phiA"]=v;h["phiB"]=1 .-v;end
        loaded,A,hashes=S.loadfields(p)
        @test loaded==fields && A==fill(6.,1,1) && haskey(hashes,"summary.json")
        model=S.D(candidate="LAM",status="one_dimensional_structure_supported");r=S.apply_joint(model,fields,p)
        @test r["candidate"]=="LAM" && r["status"]=="joint_ordered_supported"
        @test haskey(r["joint_evidence"]["metadata_hashes"],joinpath(p,"calculation.json"))
        @test r["ruleset_revision"]==S.RULESET_REVISION && !r["database_written"]
        s["F"]=7.;S.writejson(joinpath(p,"summary.json"),s);r=S.apply_joint(model,fields,p)
        @test r["status"]=="review_above_DIS_energy" && r["candidate"]===nothing
        s["F"]=5.;S.writejson(joinpath(p,"summary.json"),s);S.writejson(joinpath(p,"calculation.json"),Any[]);r=S.apply_joint(model,fields,p)
        @test r["candidate"]===nothing && !isempty(r["joint_evidence"]["metadata_errors"])
        S.writejson(joinpath(p,"calculation.json"),optimized)
        @test S.apply_joint(model,fields,p)["candidate"]===nothing
        s["stress_norm"]=1e-6;S.writejson(joinpath(p,"summary.json"),s)
        @test S.apply_joint(model,fields,p)["candidate"]=="LAM"
    end
end
