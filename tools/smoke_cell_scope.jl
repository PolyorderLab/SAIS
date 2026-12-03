using SAIS402Beta, HDF5, Test
const S=SAIS402Beta
@testset "v4.0.3 full batch with explicit scope" begin
    mktempdir() do root
        cases=Any[];expected=Dict{String,Any}()
        specifications=[("fixed","fixed_cell",.3,false,"Polyorder.Successful()","LAM"),
            ("optimized_bad","cell_optimized",.3,false,"Polyorder.Successful()",nothing),
            ("optimized_good","cell_optimized",1e-6,false,"Polyorder.Successful()","LAM"),
            ("legacy_strict",nothing,.3,false,"Polyorder.Successful()",nothing),
            ("failed","fixed_cell",.3,false,"Polyorder.Acceptable()",nothing),
            ("uniform","fixed_cell",.3,true,"Polyorder.Successful()","DIS"),
            ("unknown","unknown",.3,false,"Polyorder.Successful()",nothing),
            ("legacy_success",nothing,1e-6,false,"JuPolyorder.Successful()","LAM")]
        for (id,kind,stress,uniform,status,label) in specifications
            p=joinpath(root,id);mkdir(p);v=uniform ? fill(.4,64) : .4 .+.15 .*cos.(collect(0:63).*2pi./64)
            h5open(joinpath(p,"densities.h5"),"w") do h;h["phiA"]=v;h["phiB"]=1 .-v;end
            config=S.D(system=S.D(chain_density=1.,components=[S.D(type="BCP",volume_fraction=1.,length=1.,blocks=[S.D(segment="A",length=.4),S.D(segment="B",length=.6)])],χN_map=[["A","B",30.]]),scft=S.D(tol=1e-7,relative=false,tolmode="Residual"),cellopt=S.D(tol_stress=1e-5))
            summary=S.D(convergence=status,residual=1e-8,stress_norm=stress,F=uniform ? 6.2 : 5.,lattice=S.D(unitcell=S.D(dim=1,a=6.)))
            S.writejson(joinpath(p,"config.json"),config);S.writejson(joinpath(p,"summary.json"),summary)
            kind!==nothing && S.writejson(joinpath(p,"calculation.json"),S.D(kind=kind,source="synthetic integration control"))
            push!(cases,S.D(id=id,input=p));expected[id]=label
        end
        batch=joinpath(root,"batch.json");S.writejson(batch,S.D(cases=cases));output=joinpath(root,"reports")
        results=S.run_batch(batch,output)
        for r in results
            @test r["candidate"]==expected[r["id"]]
            detail=S.readjson(joinpath(output,r["id"]*".json"))
            @test detail["release_version"]=="v4.0.3" && detail["ruleset_revision"]==S.RULESET_REVISION
            @test detail["input_hashes_before"]==detail["input_hashes_after"] && !detail["database_written"]
        end
    end
end
