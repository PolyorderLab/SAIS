function tri_audit(fields,A)
    out=Any[]
    for (ci,v) in enumerate(fields)
        checks=Any[]
        for level in LEVELS
            labs,ids,t=topology(v.>level);row=merge(D(level=level),t);domains=Any[]
            for id in ids
                _,_,dt=topology(labs.==id);push!(domains,merge(dt,D(center=vec(centers(labs,[id])))))
            end
            row["individual_domains"]=domains
            if t["isolated"]
                c=centers(labs,ids);es=Int[]
                for (j,id) in enumerate(ids)
                    shift=collect(size(v)).÷2 .- round.(Int,c[j,:].*collect(size(v)))
                    push!(es,euler6(circshift(labs.==id,Tuple(shift))))
                end
                merge!(row,D(centers=rows(c),neighbors=neighbors(c,A),isolated_domain_euler=es))
                if length(ids)==8
                    best=1.
                    for perm in perms([1,2,3]),origin in eachrow(c),anchor in eachrow(PROTOTYPES["A15"][:,perm])
                        T=PROTOTYPES["A15"][:,perm];cost=zeros(8,8)
                        for i in 1:8,j in 1:8
                            delta=(c[i,:]-origin)-(T[j,:]-anchor);delta.-=round.(delta);cost[i,j]=norm(A*delta)/mean(norm(A[:,k]) for k in 1:3)
                        end
                        best=min(best,maximum(assignment(cost)))
                    end
                    row["A15_position_error_cell_fraction"]=best
                end
            end
            push!(checks,row)
        end
        push!(out,D(component="phi"*string(Char(64+ci)),checks=checks))
    end;out
end
function layer_description(fields,A)
    out=Any[]
    for (ci,v) in enumerate(fields)
        ndims(v)==3 || continue;checks=Any[]
        for level in LEVELS
            _,_,t=topology(v.>level);row=merge(D(level=level),t)
            if length(t["spanning_axes"])==2
                keep=t["spanning_axes"].+1;ax=only(setdiff(1:3,keep));profile=vec(mean(v;dims=Tuple(keep)));n=length(profile)
                ps=peaks(repeat(profile,3);prominence=.05*ptp(profile))[1];ps=[i-n for i in ps if n<i<=2n]
                B=Matrix(cholesky(Symmetric(A[:,keep]'*A[:,keep])).U);planes=Any[];regs=Any[]
                for z in ps
                    plane=selectdim(v,ax,z);hl,hi,ht=topology(plane.<level)
                    push!(planes,D(index=z-1,holes=length(hi),isolated_holes=ht["isolated"],hole_neighbors=ht["isolated"] ? neighbors(centers(hl,hi),B) : Int[]))
                end
                for (z,w) in zip(ps,circshift(ps,-1))
                    a=selectdim(v,ax,z);b=selectdim(v,ax,w);a=a.-mean(a);b=b.-mean(b)
                    corr=real.(ifft(fft(a).*conj.(fft(b))))./max(norm(a)*norm(b),1e-30);ix=pickmax(corr)
                    push!(regs,D(from_index=z-1,to_index=w-1,zero_shift=corr[1,1],best=corr[ix],shift_grid=collect(Tuple(ix)).-1,shape=collect(size(a))))
                end
                merge!(row,D(normal_axis=ax-1,planes=planes,registry=regs))
            end
            push!(checks,row)
        end
        push!(out,D(component="phi"*string(Char(64+ci)),checks=checks))
    end;out
end
function classify_topology(audit,A)
    answers=Any[];G=A'*A;edges=sqrt.(diag(G));cubic=maximum(abs.(G./(edges*edges').-Matrix{Float64}(I,3,3)))<=.001 && ptp(edges)/mean(edges)<.01
    for comp in audit
        votes=Any[];evidence=Any[]
        for row in comp["checks"]
            domains=row["individual_domains"];rods=filter(d->length(d["spanning_axes"])==1 && sort(d["doubled_counts"])==[1,2,2],domains);balls=filter(d->d["isolated"],domains)
            axes=sort([d["spanning_axes"][1] for d in rods]);name=nothing;extra=D()
            if axes==[0,1,2] && length(domains)==3
                name="TriCylinder";extra["interpretation"]="three disconnected singly spanning domains"
            elseif axes==[0,1,2] && length(domains)==5 && length(balls)==2 && cubic
                delta=balls[1]["center"].-balls[2]["center"];delta.-=round.(delta);err=maximum(abs.(abs.(delta).-.5))
                if err<.03;name="TriCylinder+BCC";extra["body_center_position_error_fraction"]=err;end
            elseif row["isolated"]
                es=get(row,"isolated_domain_euler",Int[])
                if !isempty(es) && all(e->e in (0,1),es) && 0 in es
                    name=all(==(0),es) ? "Torus" : "Torus-containing mixed domains";merge!(extra,D(ring_topology_domains=count(==(0),es),other_isolated_domains=count(==(1),es)))
                end
            end
            push!(votes,name);push!(evidence,merge(D(level=row["level"],descriptor=name),extra))
        end
        length(votes)==3 && votes[1]!==nothing && length(unique(votes))==1 && push!(answers,D(component=comp["component"],structure_name=votes[1],checks=evidence))
    end;answers
end
"""Structural inference only. Does not claim convergence or thermodynamic stability."""
function classify_fields(fields,A;refs=reference_libraries())
    g=guard(fields);r=D(candidate=nothing,status=g["decision"])
    g["decision"]=="native_required" || return merge(r,D(reference_key=nothing,candidate_before_normalization=nothing,physical_phase_candidate=nothing))
    fs,B,route=project(fields,A);ld=lam_family(fs,B);fs,B,sup=select_representation(fs,B,refs);lam=lamellar(fs)
    if lam!==nothing
        r=D(candidate="LAM",status="one_dimensional_structure_supported",evidence=lam)
    elseif ld!==nothing && ld["family_supported"]
        r=D(candidate="LAM",status=ld["verified_repeats"]===nothing ? "review_layer_repeat_unverified" : "one_dimensional_structure_supported",evidence=ld)
    else
        r=haskey(refs,size(B,1)) ? scattering(fs[1],B,refs[size(B,1)]) : D(candidate=nothing,status="review_low_dimension")
        r["scattering_candidate"]=r["candidate"];ev=planar(fs,B)
        isempty(ev) && get(r,"status",nothing)=="review_insufficient_peaks" && (ev=planar(fs,B;relative=true))
        r["planar_evidence"]=ev
        if !isempty(ev) && length(unique(e["candidate"] for e in ev))==1
            merge!(r,D(candidate=ev[1]["candidate"],structural_components=[e["component"] for e in ev],status=length(fs)>2 ? "component_geometry_supported_joint_review" : "planar_structure_supported"))
        elseif !isempty(ev);merge!(r,D(candidate=nothing,status="review_multicomponent_distinct_arrangements"));end
        if size(B,1)==3 && get(r,"candidate",nothing) in ("SC","BCC","FCC","HCP","HCP1","A15","Sigma","Sigma1","PtS","PtS1","PtS2","DSc","iHPa","iHPa1")
            audit=tri_audit(fs,B);r["independent_topology"]=audit
            if !any(all(t["isolated"] && all(==(1),get(t,"isolated_domain_euler",Int[])) for t in comp["checks"]) for comp in audit)
                merge!(r,D(candidate=nothing,status="review_particle_candidate_but_nonisolated_domains"))
            end
        end
    end
    if ld!==nothing;r["lam_diagnostic"]=ld;ld["family_supported"] && (r["morphology_family"]="LAM");end
    r["dimensional_routing"]=route;r["supercell_reduction"]=sup
    if size(B,1)==3 && r["candidate"]===nothing
        layer=layer_description(fs,B);r["layer_evidence"]=layer
        for component in layer
            cs=component["checks"]
            if all(!isempty(get(t,"planes",Any[])) && all(p["isolated_holes"] && !isempty(p["hole_neighbors"]) && all(==(4),p["hole_neighbors"]) for p in t["planes"]) for t in cs)
                regs=cs[1]["registry"];stack=all(t["zero_shift"]>.999 for t in regs) ? "AA_periodic" : all(t["best"]>.999 && all(abs.(t["shift_grid"]./t["shape"].-.5).<=.020005) for t in regs) ? "AB_half_cell_shift" : "undetermined"
                merge!(r,D(candidate="PL",status="layer_geometry_supported",structural_description="four-neighbor perforated layers",stacking=stack,structural_component=component["component"]));break
            end
        end
    end
    if size(B,1)==3
        audit=get(r,"independent_topology",nothing);audit===nothing && (audit=tri_audit(fs,B));r["independent_topology"]=audit
        desc=classify_topology(audit,B);r["structure_matches"]=desc
        if length(desc)==1
            merge!(r,D(structure_name=desc[1]["structure_name"],structural_component=desc[1]["component"]))
            if r["structure_name"] in ("TriCylinder","TriCylinder+BCC","Torus");merge!(r,D(candidate=r["structure_name"],status="topology_supported_morphology"))
            else;r["status"]="mixed_morphology_identified_phase_unresolved";end
        end
        r=annotate_extinction(apply_particle(r,fs,B),fs)
    end
    r["reference_key"]=get(r,"scattering_candidate",nothing);r=apply_acceptance(r,fs,B)
    r["candidate_before_normalization"]=r["candidate"];r["candidate"]=canonical(r["candidate"]);r["physical_phase_candidate"]=r["candidate"];r
end
"""Read-only identification; all output is a proposal, never a database label."""
function identify_case(c;refs=reference_libraries())
    path=c["input"];f,A,before=loadfields(path);r=classify_fields(f,A;refs)
    r=apply_joint(r,f,path,get(c,"metadata_dir",nothing));_,_,after=loadfields(path)
    before==after || error("Input changed during identification")
    merge!(r,D(release_version=VERSION_STRING,implementation_language="Julia",baseline_commit=BASELINE_COMMIT,id=c["id"],input_hashes_before=before,input_hashes_after=after,confirmed_label=nothing,database_written=false));r
end
function resolved_output(path)
    parent=abspath(path);tail=String[]
    while !ispath(parent)
        pushfirst!(tail,basename(parent));parent=dirname(parent)
    end
    joinpath(realpath(parent),tail...)
end
function run_batch(batch,out)
    cases=readjson(batch)["cases"];out=resolved_output(out);ispath(out) && error("Output directory already exists")
    for c in cases
        p=realpath(c["input"]);isdir(p) && (out==p || startswith(out,p*string(Base.Filesystem.path_separator))) && error("Output cannot be inside an input directory")
        occursin(r"^[A-Za-z0-9_.-]+$",c["id"]) || error("Invalid case id")
    end
    length(unique(c["id"] for c in cases))==length(cases) || error("Duplicate case ids")
    refs=reference_libraries();mkpath(out);summary=Any[]
    for c in cases
        r=identify_case(c;refs);writejson(joinpath(out,c["id"]*".json"),r);push!(summary,D(id=c["id"],candidate=r["candidate"],status=r["status"]));println(c["id"]," ",r["candidate"]);flush(stdout)
    end
    writejson(joinpath(out,"summary.json"),summary);summary
end
function main(args=ARGS)
    if isempty(args) || "--help" in args
        println("SAIS ",VERSION_STRING," (Julia)\nUsage: julia --project=. entry.jl --batch cases.json --out new-output-directory");return
    end
    length(args)==4 && args[1]=="--batch" && args[3]=="--out" || error("Expected --batch PATH --out PATH; use --help")
    run_batch(args[2],args[4])
end
