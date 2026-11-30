const LEVELS=(.35,.5,.65)
const PROTOTYPES=Dict(
 "SC"=>[0. 0 0],"BCC"=>[0. 0 0;.5 .5 .5],"FCC"=>[0. 0 0;0 .5 .5;.5 0 .5;.5 .5 0],
 "DSc"=>[0. 0 0;0 .5 .5;.5 0 .5;.5 .5 0;.25 .25 .25;.25 .75 .75;.75 .25 .75;.75 .75 .25],
 "A15"=>[0. 0 0;.5 .5 .5;0 .5 .25;0 .5 .75;.25 0 .5;.75 0 .5;.5 .25 0;.5 .75 0],
 "HCP"=>[0. 0 0;.5 .5 0;0 2/3 .5;.5 1/6 .5],"iHPa"=>[0. 0 0;.5 .5 0],"PtS"=>[0. 0 0;0 0 .5;.5 0 .25;0 .5 .75])
const PARTICLE_POLICY=D(relative_levels=collect(LEVELS),metric_tolerance=.001,center_tolerance=.02,centering_power_tolerance=1e-8,minimum_shells=3,maximum_size_cv=.15,maximum_axis_ratio=4.)
const ACCEPTANCE_POLICY=merge(copy(PARTICLE_POLICY),D(cubic_power_tolerance=1e-3,maximum_domains=64))
function guard(fields)
    config=D(dis_ptp=1e-5,dis_std=1e-6,review_ptp=1e-4,review_std=1e-5,fraction_sum_tolerance=1e-3)
    r=D(version="all-component-amplitude-guard-v1",config=config,thresholds_are_validated_physical_phase_boundary=false)
    if !(length(fields) in (2,3)) || isempty(fields[1]) || any(size(a)!=size(fields[1]) || !all(isfinite,a) for a in fields)
        return merge(r,D(decision="review_invalid_input",reason="invalid component count, shape or nonfinite values"))
    end
    stats=[D(component="phi"*string(Char(64+i)),min=minimum(a),max=maximum(a),mean=mean(a),ptp=ptp(a),std=pstd(a)) for (i,a) in enumerate(fields)]
    error=maximum(abs.(sum(fields).-1));merge!(r,D(components=stats,total_component_fraction_error=error,dimension=ndims(fields[1]),peak_to_peak_max=maximum(x["ptp"] for x in stats),std_max=maximum(x["std"] for x in stats)))
    decision=error>1e-3 ? "review_input_quality" : all(s["ptp"]<=1e-5 && s["std"]<=1e-6 for s in stats) ? "DIS_candidate" : all(s["ptp"]<=1e-4 && s["std"]<=1e-5 for s in stats) ? "review_weak_amplitude" : "native_required"
    merge!(r,D(decision=decision));r
end
function project(fields,A)
    d=size(A,1);size(A)==(d,d) && all(isfinite,A) && abs(det(A))>=1e-14 || error("Invalid cell basis")
    all(ndims(x)==d && size(x)==size(fields[1]) && all(isfinite,x) for x in fields) || error("Invalid fields")
    info=D(original_dimension=d,effective_dimension=d,reduced=false,config=D(absolute_tolerance=1e-10,relative_tolerance=1e-10,geometry_tolerance=1e-10))
    d==3 || return fields,A,merge(info,D(reason="input_not_3d"))
    variations=[[maximum(maximum(a;dims=ax).-minimum(a;dims=ax)) for a in fields] for ax in 1:3];limits=[1e-10+1e-10*ptp(x) for x in fields]
    axes=[ax for ax in 1:3 if size(fields[1],ax)>=2 && all(variations[ax].<=limits)]
    merge!(info,D(axis_variations=variations,component_limits=limits,invariant_axes=axes.-1))
    length(axes)==1 || return fields,A,merge(info,D(reason="requires_exactly_one_invariant_axis"))
    ax=axes[1];keep=filter(!=(ax),collect(1:3));L=sqrt.(sum(abs2,A;dims=1))[:];cross=maximum(abs(dot(A[:,ax],A[:,j]))/(L[ax]*L[j]) for j in keep);info["axis_plane_cosine_max"]=cross
    cross<=1e-10 || return fields,A,merge(info,D(reason="oblique_axis_not_supported"))
    gram=A[:,keep]'*A[:,keep];B=Matrix(cholesky(Symmetric(gram)).U);f=[dropdims(mean(a;dims=ax);dims=ax) for a in fields]
    errors=[maximum(abs.(a.-reshape(b,ntuple(i->i==ax ? 1 : size(a,i),3)))) for (a,b) in zip(fields,f)]
    merge!(info,D(reduced=true,effective_dimension=2,removed_axis=ax-1,retained_axes=keep.-1,original_plane_gram=rows(gram),projected_basis=rows(B),reconstruction_errors=errors,reason="resolved_2d_in_orthogonal_extrusion"));f,B,info
end
function lamellar(fields)
    a=fields[1];d=ndims(a)
    length(fields)==2 && d in (1,2) && minimum(ptp(x) for x in fields)>=1e-4 || return nothing
    power=abs2.(fft(a.-mean(a)));hs=hvector(pickmax(power),size(a));direction=hs.÷max(foldl(gcd,abs.(hs)),1)
    on=map(i->d==1 || hvector(i,size(a))[1]*direction[2]==hvector(i,size(a))[2]*direction[1],CartesianIndices(a))
    leak=maximum(begin p=abs2.(fft(x.-mean(x)));sum(p[.!on])/max(sum(p),1e-30) end for x in fields)
    leak<=1e-8 || return nothing
    phase=map(i->cis(2pi*dot(hvector(i,size(a)),hs)/dot(hs,hs)),CartesianIndices(a))
    error=maximum(maximum(abs.(x.-real.(ifft(fft(x).*phase))))/ptp(x) for x in fields)
    error<=1e-3 ? D(model="LAM",reciprocal_mode=hs,off_axis_power_fraction=leak,continuous_translation_error=error) : nothing
end
function segments(v,level,L)
    up=Float64[];down=Float64[];n=length(v)
    for i in 1:n
        a,b=v[i],v[mod1(i+1,n)]
        a<=level<b && push!(up,((i-1)+(level-a)/(b-a))/n)
        a>level>=b && push!(down,((i-1)+(level-a)/(b-a))/n)
    end
    isempty(up) || length(up)!=length(down) ? (return nothing) : nothing
    aw=[minimum(mod.(down.-u,1)) for u in up];starts=sort(up);sp=length(up)==1 ? [1.] : mod.(circshift(starts,-1).-starts,1);bw=sp.-aw
    D(layer_count=length(up),A_widths=aw.*L,B_widths=bw.*L,repeat_spacings=sp.*L,A_width_cv=cv(aw),B_width_cv=cv(bw),spacing_cv=cv(sp))
end
function peak_diagnostic(fields,A)
    ci=argmin(mean.(fields));v=fields[ci];ndims(v)==1 && length(v)>=12 && all(isfinite,v) && ptp(v)>=.01 || return nothing
    n=length(v);L=norm(A[:,1]);dx=L/n;tile=repeat(v,3);is,prs,lbs,rbs=peaks(tile;prominence=.05*ptp(v));keep=findall(i->n<i<=2n,is);is=is[keep];prs=prs[keep];lbs=lbs[keep];rbs=rbs[keep]
    isempty(is) && return D(component=ci-1,peak_count=0,status="no_resolved_peaks")
    halfs=Float64[];lefts=Float64[];rights=Float64[];out=Any[];sp=length(is)==1 ? [n] : mod.(circshift(is,-1).-is,n)
    for j in eachindex(is)
        w,l,r=peakwidth(tile,is[j],prs[j],lbs[j],rbs[j],.5);_,l10,r10=peakwidth(tile,is[j],prs[j],lbs[j],rbs[j],.1);_,l90,r90=peakwidth(tile,is[j],prs[j],lbs[j],rbs[j],.9)
        push!(halfs,w);push!(lefts,l10-l90);push!(rights,r90-r10)
        push!(out,D(position=(is[j]-1-n)*dx,height=tile[is[j]],prominence=prs[j],relative_prominence=prs[j]/maximum(prs),weak=prs[j]<.5*maximum(prs),half_height_width=w*dx,half_height_grid_points=w,left_interface_grid_points=l10-l90,right_interface_grid_points=r90-r10,next_peak_distance=sp[j]*dx))
    end
    mw=minimum(halfs);mi=min(minimum(lefts),minimum(rights));sampling=mw<4 || mi<2 ? "coarse" : mw<6 || mi<3 ? "borderline" : "resolved_by_screen"
    dif=String[];any(x["weak"] for x in out) && push!(dif,"strong_weak_peaks")
    for (xs,name) in ((sp,"unequal_spacing"),(prs,"unequal_prominence"),(halfs,"unequal_width"));v=cv(xs);v!==nothing && v>.05 && push!(dif,name);end
    D(component=ci-1,component_name=ci==1 ? "phiA" : "phiB",grid_points=n,grid_spacing=dx,peak_count=length(out),weak_peak_count=count(x->x["weak"],out),peaks=out,prominence_cv=cv(prs),spacing_cv=cv(sp),width_cv=cv(halfs),differences=dif,sampling=sampling,min_half_width_grid_points=mw,min_interface_grid_points=mi,interpretation="Screening diagnostics only; interpolation does not establish grid convergence.")
end
function lam_family(fields,A)
    length(fields)==2 && ndims(fields[1])==1 || return nothing
    a=fields[1];n=length(a);reason="family_quality_checks_not_passed";counts=Any[]
    eligible=n>=12 && all(size(x)==size(a) && all(isfinite,x) for x in fields)
    if eligible
        spans=ptp.(fields);L=norm(A[:,1]);masks=[segments(a,minimum(a)+t*ptp(a),L) for t in LEVELS]
        counts=[m===nothing ? nothing : m["layer_count"] for m in masks]
        if any(isnothing,counts);reason="missing_consistent_interfaces"
        elseif length(unique(counts))!=1;reason="layer_count_changes_with_threshold"
        elseif n/counts[1]<6;reason="insufficient_grid_points_per_layer"
        else
            F=fft.(fields);h=freq(n);p=abs2.(F[1]);p[1]=0;high=sum(p[abs.(h).>.4*n])/max(sum(p),1e-30)
            if high>.01;reason="high_frequency_content"
            elseif minimum(spans)>=.01 && maximum(pstd.(fields))>=.003 && maximum(abs.(sum(fields).-1))<=1e-3 && all(minimum(x)>=-1e-3 && maximum(x)<=1.001 for x in fields)
                trials=Any[]
                for repeats in 2:min(64,n÷6)
                    phase=cis.(2pi.*h./repeats);errors=[maximum(abs.(x.-real.(ifft(z.*phase))))/s for (x,z,s) in zip(fields,F,spans)]
                    push!(trials,D(repeats=repeats,period=L/repeats,grid_points=n/repeats,normalized_error=maximum(errors),passed=maximum(errors)<=1e-3))
                end
                passed=filter(x->x["passed"],trials);chosen=isempty(passed) ? nothing : last(passed)
                pos=abs2.(rfft(a.-mean(a)));ord=sortperm(pos[2:end];rev=true).+1;prominent=[i-1 for i in ord[1:min(8,end)] if pos[i]>maximum(pos)*1e-6]
                return D(morphology_family="LAM",family_supported=true,evidence_scope="binary one-dimensional layered density; simulation may constrain dimension",dominant_mode=abs(h[pickmax(p)[1]]),significant_modes=prominent,cell_length=L,layer_checks=masks,high_frequency_power_fraction=high,repeat_trials=trials,verified_repeats=chosen===nothing ? nothing : chosen["repeats"],verified_period=chosen===nothing ? nothing : chosen["period"],period_status=chosen===nothing ? "short_repeat_unverified" : "nontrivial_repeat_verified",whole_cell_shift_not_used_as_validation=true,thermodynamic_stability="not_assessed",peak_diagnostic=peak_diagnostic(fields,A),repeat_error_tolerance=1e-3,relative_interface_levels=collect(LEVELS))
            end
        end
    end
    D(family_supported=false,morphology_family=nothing,reason=reason,layer_counts=counts,thermodynamic_stability="not_assessed")
end
function planar(fields,A;relative=false)
    size(A,1)==2 || return Any[];evidence=Any[]
    for (ci,v) in enumerate(fields)
        ptp(v)>=1e-4 || continue;checks=Any[]
        for t in LEVELS
            level=relative ? minimum(v)+t*ptp(v) : t;labs,ids,top=topology(v.>level);top["isolated"] || break
            c=centers(labs,ids);nn=neighbors(c,A);roundness=Float64[];valid=true
            for id in ids
                original=labs.==id;tiled=repeat(original,3,3);labels,_=periodic_labels(tiled;periodic=false);seed=first(i for i in pyindices(size(v)) if original[i]);seed=CartesianIndex(Tuple(collect(Tuple(seed)).+collect(size(v))));mask=labels.==labels[seed]
                if any(any(selectdim(mask,ax,k)) for ax in 1:2 for k in (1,size(mask,ax))) || !hole_free(mask);valid=false;break;end
                inds=findall(mask);length(inds)>=6 || (valid=false;break)
                pos=matrixof([[ (I[j]-1)/size(v,j) for j in 1:2] for I in inds],2)*A';E=eigvals(Symmetric(cov(pos)));ratio=E[end]/max(E[1],1e-20);push!(roundness,ratio)
                if relative && ratio>1.3;valid=false;break;end
            end
            valid || break
            name=all(==(3),nn) ? "C3" : all(==(6),nn) ? "HEX" : nothing
            push!(checks,D(level=level,domains=length(ids),neighbors=nn,candidate=name,centers=rows(c),covariance_ratios=roundness,hole_free=true))
        end
        if length(checks)==3 && checks[1]["candidate"]!==nothing && length(unique(x["candidate"] for x in checks))==1
            push!(evidence,D(component="phi"*string(Char(64+ci)),candidate=checks[1]["candidate"],checks=checks,relative_levels=relative))
        end
    end;evidence
end
function compatible(A,name)
    L=[norm(A[:,i]) for i in axes(A,2)];cos=A'*A./(L*L');isapprox(cos,Matrix{Float64}(I,3,3);atol=1e-3,rtol=1e-5) || return false
    name in ("SC","BCC","FCC","DSc","A15") && return ptp(L)/mean(L)<1e-3
    name in ("HCP","iHPa") && return abs(L[2]/L[1]-sqrt(3))<1e-3
    name=="PtS" && abs(L[1]/L[2]-1)<1e-3
end
function pointfit(c,A,T;full=false,name="",allorigins=false)
    size(c,1)==size(T,1) || return nothing;best=Inf;d=size(A,1);scale=mean(norm(A[:,i]) for i in 1:d)
    ps=full ? perms(collect(1:d)) : [collect(1:d)]
    for perm in ps
        B=A[:,perm];full && !compatible(B,name) && continue;cp=c[:,perm]
        signs=full ? [collect(s) for s in Iterators.product(ntuple(_->(-1,1),d)...)] : [ones(Int,d)]
        for sign in signs
            points=mod.(cp.*permutedims(sign),1)
            for origin in (allorigins ? eachrow(points) : eachrow(points[1:1,:])),anchor in (full ? eachrow(T) : eachrow(T[1:1,:]))
                cost=zeros(size(c,1),size(T,1))
                for i in axes(c,1),j in axes(T,1)
                    delta=(points[i,:]-origin)-(T[j,:]-anchor);delta.-=round.(delta);cost[i,j]=norm(B*delta)/scale
                end
                best=min(best,maximum(assignment(cost)))
            end
        end
    end;isfinite(best) ? best : nothing
end
function domains(v,level,A;allowed_counts=(1,2,4))
    mask=v.>(minimum(v)+level*ptp(v));lab,ids=periodic_labels(mask);r=D(level=level,count=length(ids),fits=D())
    length(ids) in allowed_counts || return r
    c=centers(lab,ids);sizes=Int[];es=Int[];ratios=Float64[];isolated=true;ns=collect(size(v))
    for (j,id) in enumerate(ids)
        m=lab.==id;inds=findall(m);shift=ns.÷2-round.(Int,c[j,:].*ns);centered=circshift(m,Tuple(shift))
        isolated &= all(!any(selectdim(centered,ax,k)) for ax in 1:3 for k in (1,size(centered,ax)))
        push!(es,euler6(centered));xyz=matrixof([mod.([(I[k]-1)/ns[k] for k in 1:3]-c[j,:].+.5,1).-.5 for I in inds],3)*A';E=eigvals(Symmetric(xyz'*xyz/max(size(xyz,1),1)));push!(ratios,E[end]/max(E[1],1e-15));push!(sizes,length(inds))
    end
    fits=D()
    for name in ("SC","BCC","FCC");size(PROTOTYPES[name],1)==size(c,1) && (fits[name]=min(1.,pointfit(c,A,PROTOTYPES[name])));end
    merge(r,D(fits=fits,centers=rows(c),isolated=isolated,eulers=es,size_cv=pstd(sizes)/mean(sizes),axis_ratio=maximum(ratios)))
end
function particle_description(fields,A)
    size(A)==(3,3) && length(fields)==2 && all(ndims(x)==3 && all(isfinite,x) for x in fields) || return nothing
    L=[norm(A[:,i]) for i in 1:3];metric=max(ptp(L)/mean(L),maximum(abs.(A'*A./(L*L').-Matrix{Float64}(I,3,3))));metric<=.001 || return nothing
    v=fields[argmin(mean.(fields))];ptp(v)>=1e-5 || return nothing;checks=[domains(v,t,A) for t in LEVELS]
    names=["SC","BCC","FCC"]
    matches=[n for n in names if all(get(t["fits"],n,1)<.02 && get(t,"isolated",false) && all(==(1),get(t,"eulers",Int[])) && get(t,"size_cv",1)<.15 && get(t,"axis_ratio",1e9)<4 for t in checks)]
    arrangements=[n for n in names if all(get(t["fits"],n,1)<.02 for t in checks)];fractions=D();counts=D();ps=[abs2.(fft(x.-mean(x))) for x in fields];ns=size(v)
    for n in names
        allow=map(CartesianIndices(v)) do I
            h=hvector(I,ns);n=="BCC" ? iseven(sum(h)) : n=="FCC" ? mod(h[1],2)==mod(h[2],2)==mod(h[3],2) : true
        end
        fractions[n]=maximum(sum(p[.!allow])/max(sum(p),1e-30) for p in ps)
        p=ps[argmin(mean.(fields))];shells=Dict{Int,Float64}()
        for I in CartesianIndices(v);allow[I] || continue;q2=sum(abs2,hvector(I,ns));shells[q2]=get(shells,q2,0.)+p[I];end
        shells[0]=0;maxshell=maximum(values(shells);init=0.);counts[n]=count(>(max(maxshell,1e-30)*1e-4),values(shells))
    end
    D(policy=PARTICLE_POLICY,metric_error=metric,relative_topology=checks,arrangements=arrangements,geometry_matches=matches,forbidden_power=fractions,resolved_allowed_shells=counts)
end
function network_evidence(fields)
    cs=[D(component=i-1,checks=[merge(D(level=t),topology(v.>(minimum(v)+t*ptp(v)))[3]) for t in LEVELS]) for (i,v) in enumerate(fields)]
    passed=length(cs)>=2 && all(all(x["domains"]==1 && x["spanning_axes"]==[0,1,2] for x in c["checks"]) for c in cs)
    D(passed=passed,components=cs,scope="necessary periodic bicontinuity; not sufficient for gyroid identity")
end
function cubic_power_error(fields)
    a=fields[1];ndims(a)==3 || return nothing;k=min(8,minimum(size(a))÷2-1);k>=2 || return nothing
    hs=offsets(3,k);N=collect(size(a));largest=0.
    for v in fields
        power=abs2.(fft(v.-mean(v)));p=[power[CartesianIndex(Tuple(mod.(h,N).+1))] for h in hs];den=max(norm(p),1e-30)
        for perm in perms([1,2,3]),sign in Iterators.product((-1,1),(-1,1),(-1,1))
            q=[power[CartesianIndex(Tuple(mod.(h[perm].*collect(sign),N).+1))] for h in hs];largest=max(largest,norm(q-p)/den)
        end
    end;largest
end
function accept_particle(r,fields,A,name)
    fields,A=particle_acceptance_fields(r,fields,A);size(A)==(3,3) || return D(passed=false,reason="particle_cell_not_3d")
    checks=Any[];matches=Int[]
    for ci in sortperm(mean.(fields))
        rs=Any[]
        for t in LEVELS
            d=domains(fields[ci],t,A;allowed_counts=1:64);fit=pointfit(matrixof(get(d,"centers",Any[]),3),A,PROTOTYPES[name];full=true,name=name);d["prototype_error"]=fit
            solid=get(d,"isolated",false) && all(==(1),get(d,"eulers",Int[])) && get(d,"axis_ratio",1e9)<4;equal=name=="A15" || get(d,"size_cv",1)<.15
            d["passed"]=solid && equal && fit!==nothing && fit<.02;push!(rs,d);d["passed"] || break
        end
        push!(checks,D(component=ci-1,rows=rs))
        if length(rs)==3 && all(x["passed"] for x in rs);push!(matches,ci-1);break;end
    end
    ev=D(passed=!isempty(matches),reason=isempty(matches) ? "relative_particle_motif_not_verified" : "relative_solid_domains_and_point_motif",matching_components=matches,components=checks)
    if name in ("BCC","FCC","DSc")
        fractions=Float64[]
        for v in fields
            p=abs2.(fft(v.-mean(v)));allow=map(CartesianIndices(v)) do I
                h=hvector(I,size(v));name=="BCC" ? iseven(sum(h)) : mod(h[1],2)==mod(h[2],2)==mod(h[3],2)
            end
            push!(fractions,sum(p[.!allow])/max(sum(p),1e-30))
        end
        ev["centering_forbidden_fractions"]=fractions;maximum(fractions)>1e-8 && merge!(ev,D(passed=false,reason="full_signed_centering_power_conflict"))
    end
    if name in ("SC","BCC","FCC","DSc","A15")
        err=cubic_power_error(fields);ev["cubic_power_error"]=err
        (err===nothing || err>1e-3) && merge!(ev,D(passed=false,reason="cubic_directional_power_conflict"))
    end;ev
end
function accept_network(fields,A,name)
    L=[norm(A[:,i]) for i in axes(A,2)];d=length(L)
    d==3 && ptp(L)/mean(L)<=1e-3 && isapprox(A'*A./(L*L'),Matrix{Float64}(I,3,3);atol=1e-3,rtol=1e-5) || return D(passed=false,reason="network_conventional_cell_not_verified")
    rs=[D(component=i-1,rows=[merge(D(level=t,euler=periodic_euler(v.>(minimum(v)+t*ptp(v)))),topology(v.>(minimum(v)+t*ptp(v)))[3]) for t in LEVELS]) for (i,v) in enumerate(fields)]
    expected=Dict("SG"=>-4,"DG"=>-8,"DD"=>-2)[name];counts=[Tuple(x["domains"] for x in r["rows"]) for r in rs]
    correct=name=="DG" ? sort(counts)==[(1,1,1),(2,2,2)] : all(==((1,1,1)),counts)
    passed=length(rs)==2 && correct && all(x["euler"]==expected && x["spanning_axes"]==[0,1,2] for r in rs for x in r["rows"])
    D(passed=passed,reason=passed ? "network_components_and_periodic_euler_supported" : "network_topology_not_persistent",components=rs,expected_periodic_solid_euler=expected,scope="necessary reference-cell topology; not a sufficient skeleton identity proof")
end
function accept_planar(fields,A,name)
    size(A,1)==2 || return D(passed=false,reason="planar_cell_not_verified")
    if name in ("HEX","C3")
        ev=planar(fields,A;relative=true);passed=!isempty(ev) && Set(x["candidate"] for x in ev)==Set([name]);return D(passed=passed,reason=passed ? "relative_planar_domains_supported" : "relative_planar_geometry_conflict",components=ev)
    end
    L=[norm(A[:,i]) for i in 1:2];square=ptp(L)/mean(L)<1e-3 && isapprox(A'*A./(L*L'),Matrix{Float64}(I,2,2);atol=1e-3,rtol=1e-5);rs=Any[]
    for (ci,v) in enumerate(fields)
        cs=Any[]
        for t in LEVELS;lab,ids,top=topology(v.>(minimum(v)+t*ptp(v)));push!(cs,merge(D(level=t,neighbors=neighbors(centers(lab,ids),A)),top));end
        push!(rs,D(component=ci-1,rows=cs))
    end
    passed=square && any(all(x["isolated"] && x["domains"]==1 && x["neighbors"]==[4] for x in c["rows"]) for c in rs)
    D(passed=passed,reason=passed ? "primitive_square_domains_supported" : "square_motif_or_representation_unverified",components=rs)
end
function apply_acceptance(result,fields,A)
    r=copy(result);name=get(r,"candidate",nothing);status=get(r,"status","")
    (name===nothing || startswith(status,"review_") || name=="DIS") && return r
    name=canonical(name)
    ev=if name=="LAM"
        d=get(r,"lam_diagnostic",nothing);failed=d!==nothing && get(d,"family_supported",nothing)===false;D(passed=!failed,reason=failed ? "layer_diagnostic_conflict" : "existing_layer_and_repeat_evidence_retained")
    elseif haskey(PROTOTYPES,name);accept_particle(r,fields,A,name)
    elseif name in ("SG","DG","DD");accept_network(fields,A,name)
    elseif name in ("HEX","C3","SPC");accept_planar(fields,A,name)
    else;D(passed=false,reason="dedicated_variant_or_morphology_identity_not_verified")
    end
    r["acceptance_evidence"]=merge(D(policy=ACCEPTANCE_POLICY,phase_tested=name),ev)
    !ev["passed"] && merge!(r,D(candidate=nothing,status="review_acceptance_"*ev["reason"],withheld_morphology_candidate=name,withheld_morphology_status=status));r
end
