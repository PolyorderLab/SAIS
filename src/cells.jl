function reduce_supercell(fields,A;power_threshold=1e-12,relative_tolerance=1e-6)
    ns=size(fields[1]);d=length(ns);info=D(version=VERSION_STRING,reduced=false,method="all-component verified axis translations",power_threshold=power_threshold,relative_tolerance=relative_tolerance,scope="integer repeats along saved cell vectors",axis_checks=Any[])
    any(size(x)!=ns || !all(isfinite,x) for x in fields) && return fields,A,merge(info,D(reason="invalid_fields"))
    Fs=[fft(x)./length(x) for x in fields];repeats=Int[]
    for ax in 1:d
        g=0
        for F in Fs
            p=abs2.(F);p[first(CartesianIndices(ns))]=0;spectrum=zeros(ns[ax])
            for I in CartesianIndices(ns);spectrum[I[ax]]+=p[I];end
            peak=maximum(spectrum)
            if peak>1e-24
                for (i,pow) in enumerate(spectrum);pow>power_threshold*peak && (g=gcd(g,abs(freq(ns[ax])[i])));end
            end
        end
        g=max(1,g);errors=Float64[]
        if g>1
            phase=map(I->cis(2pi*freq(ns[ax])[I[ax]]/g),CartesianIndices(ns))
            errors=[maximum(abs.(real.(ifft(F.*phase)).*length(x).-x))/max(ptp(x),1e-12) for (x,F) in zip(fields,Fs)]
        end
        accepted=g>1 && maximum(errors;init=0.)<=relative_tolerance
        push!(info["axis_checks"],D(axis=ax-1,proposed_repeats=g,translation_errors=errors,accepted=accepted));push!(repeats,accepted ? g : 1)
    end
    info["repeats"]=repeats;maximum(repeats)==1 && return fields,A,merge(info,D(reason="no_verified_axis_supercell"))
    keep=map(I->all(mod.(hvector(I,ns),repeats).==0),CartesianIndices(ns));errors=[maximum(abs.(real.(ifft(F.*keep)).*length(x).-x))/max(ptp(x),1e-12) for (x,F) in zip(fields,Fs)];info["reconstruction_errors"]=errors
    maximum(errors)>relative_tolerance && return fields,A,merge(info,D(reason="combined_translation_reconstruction_failed"))
    newshape=ntuple(i->repeats[i]==1 ? ns[i] : 2*(ns[i]÷2÷repeats[i])+1,d);reduced=Any[]
    for F in Fs
        small=zeros(ComplexF64,newshape)
        for I in CartesianIndices(ns)
            keep[I] || continue;h=hvector(I,ns).÷repeats;J=CartesianIndex(Tuple(mod.(h,collect(newshape)).+1));small[J]+=F[I]
        end
        push!(reduced,real.(ifft(small)).*prod(newshape))
    end
    B=A*Diagonal(1 ./repeats);merge!(info,D(reduced=true,reason="verified",original_shape=collect(ns),reduced_shape=collect(newshape),original_cell=rows(A),reduced_cell=rows(B)));reduced,B,info
end
alignment_score(r)=minimum((x["median_alignment"] for x in get(r,"ranking",Any[]));init=Inf)
function primitive_basis(fields,A)
    d=size(A,1);ns=size(fields[1]);active=falses(ns)
    for x in fields;p=abs2.(fft(x.-mean(x))./length(x));maximum(p)>1e-24 && (active .|= p.>maximum(p)*1e-12);end
    hs=[hvector(I,ns) for I in pyindices(ns) if active[I]];isempty(hs) && return nothing,nothing
    H=hnf(reduce(hcat,hs));size(H)==(d,d) || return nothing,nothing;T=inv(Float64.(H))';B=A*T
    for iteration in 1:60
        order=sortperm(vec(sum(abs2,B;dims=1)));B=B[:,order];T=T[:,order];changed=false
        for j in 2:d,i in (j-1):-1:1
            q=round(Int,dot(B[:,i],B[:,j])/dot(B[:,i],B[:,i]));if q!=0;B[:,j].-=q.*B[:,i];T[:,j].-=q.*T[:,i];changed=true;end
        end
        changed || break
    end;B,T
end
function transform_fields(fields,T;relative_tolerance=1e-6,max_voxels=8_000_000)
    ns=size(fields[1]);d=length(ns);integer=Array{Vector{Int}}(undef,ns);keep=falses(ns)
    for I in CartesianIndices(ns);h=T'*hvector(I,ns);integer[I]=round.(Int,h);keep[I]=maximum(abs.(h.-integer[I]))<1e-7;end
    Fs=[fft(x)./length(x) for x in fields];errors=[maximum(abs.(x.-real.(ifft(F.*keep)).*length(x)))/max(ptp(x),1e-12) for (x,F) in zip(fields,Fs)]
    maximum(errors)>relative_tolerance && return nothing,D(accepted=false,reason="nonperiodic_components",errors=errors)
    mapped=[integer[I] for I in CartesianIndices(ns) if keep[I]];newshape=Tuple(2*maximum(abs(v[i]) for v in mapped)+1 for i in 1:d)
    prod(newshape)>max_voxels && return nothing,D(accepted=false,reason="grid_budget",shape=collect(newshape))
    out=Any[]
    for F in Fs
        small=zeros(ComplexF64,newshape)
        for I in CartesianIndices(ns);keep[I] || continue;small[CartesianIndex(Tuple(mod.(integer[I],collect(newshape)).+1))]+=F[I];end
        wave=ifft(small).*prod(newshape);imagerr=maximum(abs.(imag.(wave)))/max(ptp(real.(wave)),1e-12)
        imagerr>relative_tolerance && return nothing,D(accepted=false,reason="nonreal_spectral_mapping",relative_imaginary=imagerr)
        push!(out,real.(wave))
    end
    out,D(accepted=true,errors=errors,shape=collect(newshape),basis_transform=rows(T))
end
function candidate_cells(fields,A;max_candidates=18)
    B,T=primitive_basis(fields,A);B===nothing && return Any[];d=size(A,1)
    coeff=[v for v in offsets(d,2) if any(!iszero,v) && first(filter(!iszero,v))>0];lens=[norm(B*v) for v in coeff];order=sortperm(lens);coeff=coeff[order];lens=lens[order];keep=lens.<=lens[1]*3.01;coeff=coeff[keep];found=Dict{Any,Any}();n=length(coeff)
    choices=d==2 ? ((i,j) for i in 1:n for j in i+1:n) : ((i,j,k) for i in 1:n for j in i+1:n for k in j+1:n)
    for ids in choices
        K=reduce(hcat,coeff[collect(ids)]);mult=abs(round(Int,det(K)));0<mult<=16 || continue;V=B*K;ls=[norm(V[:,i]) for i in 1:d];cos=V'*V./(ls*ls')
        if d==2
            c=cos[1,2]
            if abs(c)<1e-3
            elseif abs(abs(c)-.5)<1e-3 && abs(ls[1]/ls[2]-1)<1e-3
                if c>0;K[:,2].*=-1;V[:,2].*=-1;end
            else;continue;end
        elseif !all(abs(cos[i,j])<1e-3 for (i,j) in ((1,2),(1,3),(2,3)))
            match=nothing
            for (i,j,k) in ((1,2,3),(1,3,2),(2,3,1))
                if abs(ls[i]/ls[j]-1)<1e-3 && abs(abs(cos[i,j])-.5)<1e-3 && max(abs(cos[k,i]),abs(cos[k,j]))<1e-3;match=[i,j,k];break;end
            end
            match===nothing && continue;K=K[:,match];V=V[:,match]
            if dot(V[:,1],V[:,2])>0;K[:,2].*=-1;V[:,2].*=-1;end
        end
        kind=cell_system(V);kind=="other" && continue;gram=V'*V;key=Tuple(round.(vec(permutedims(gram));digits=8));haskey(found,key) || (found[key]=(mult,kind,V,T*K))
    end
    ordered=sort(collect(values(found));by=z->(z[1],z[2] in ("cubic","hexagonal") ? 0 : 1,Tuple(diag(z[3]'*z[3]))));ordered[1:min(max_candidates,end)]
end
function compatible_references(B,refs)
    G=B'*B;G./=tr(G);out=Dict{String,Any}()
    for (name,(pattern,M)) in refs
        C=inv(M)';size(C)==size(B) || continue;Q=C'*C;Q./=tr(Q)
        maximum(abs.(abs.(G).-abs.(Q)))<=1e-3 && (out[name]=(pattern,M))
    end;out
end
function select_representation(fields,A,refs)
    reduced,B,info=reduce_supercell(fields,A);chosen=fields;cell=A
    if info["reduced"]
        if !haskey(refs,size(A,1));return reduced,B,info;end
        old=scattering(fields[1],A,refs[size(A,1)]);new=scattering(reduced[1],B,refs[size(A,1)]);os,ns=alignment_score(old),alignment_score(new);info["original_alignment"]=isfinite(os) ? os : nothing;info["reduced_alignment"]=isfinite(ns) ? ns : nothing
        if ns<os-1e-10;chosen=reduced;cell=B;info["selection"]="verified_reduction_improves_reference_alignment"
        else;merge!(info,D(reduced=false,verified_reduction_available=true,selection="retain_original_conventional_cell",reason="no_alignment_improvement"));end
    end
    haskey(refs,size(A,1)) || return chosen,cell,info
    baseline=scattering(chosen[1],cell,refs[size(A,1)]);score=alignment_score(baseline)
    (score<=1e-10 || size(cell,1)==2 && !isempty(planar(chosen,cell))) && return chosen,cell,info
    if size(cell,1)==3 && any(all(length(topology(v.>t)[3]["spanning_axes"])==2 for t in LEVELS) for v in chosen)
        ev=layer_description(chosen,cell)
        if any(all(!isempty(get(row,"planes",Any[])) && all(p["isolated_holes"] && !isempty(p["hole_neighbors"]) && all(==(4),p["hole_neighbors"]) for p in row["planes"]) for row in c["checks"]) for c in ev)
            info["selection"]="retain_verified_layer_geometry";return chosen,cell,info
        end
    end
    trials=Any[];best=nothing;names=Set{Any}()
    for (index,(mult,kind,B,T)) in enumerate(candidate_cells(fields,A))
        vals,check=transform_fields(fields,T);t=D(index=index-1,primitive_multiplicity=mult,cell_system=kind,validation=check)
        if vals===nothing;push!(trials,t);continue;end
        compatible=compatible_references(B,refs[size(A,1)]);t["metric_compatible_templates"]=sort(collect(keys(compatible)))
        if isempty(compatible);t["reason"]="no_metric_compatible_reference";push!(trials,t);continue;end
        r=scattering(vals[1],B,compatible);s=alignment_score(r);merge!(t,D(candidate=get(r,"candidate",nothing),alignment=isfinite(s) ? s : nothing));push!(trials,t)
        if s<score-1e-10;score=s;best=(vals,B,T,check,index-1);names=Set([get(r,"candidate",nothing)])
        elseif best!==nothing && abs(s-score)<=1e-10;push!(names,get(r,"candidate",nothing));end
    end
    info["mixed_basis_trials"]=trials
    if length(unique(canonical.(collect(names))))>1;info["mixed_basis_search"]="conflicting_equal_score_candidates";return chosen,cell,info;end
    if best!==nothing
        vals,B,T,check,index=best;merge!(info,D(reduced=true,selection="verified_integer_mixed_basis",scope="axis repeats and bounded integer mixed bases",selected_trial=index,basis_transform=rows(T),reconstruction_errors=check["errors"],reduced_cell=rows(B),reduced_shape=check["shape"]));return vals,B,info
    end
    info["mixed_basis_search"]="no_improving_validated_representation";chosen,cell,info
end
function apply_particle_in_cell(result,fields,A)
    r=copy(result);candidate=get(r,"candidate",nothing);status=get(r,"status","");sg=candidate=="SG" || get(r,"scattering_candidate",nothing)=="SG";network=sg ? network_evidence(fields) : nothing
    network!==nothing && (r["SG_network_evidence"]=network);ev=particle_description(fields,A);ev!==nothing && (r["particle_evidence"]=ev)
    if candidate=="SC" && (ev===nothing || !("SC" in ev["geometry_matches"]))
        merge!(r,D(candidate=nothing,status="review_SC_center_arrangement_unverified",particle_decision="SC_requires_single_equivalent_isolated_solid_ball_per_cubic_cell_at_all_relative_levels"));return r
    end
    candidate=="SG" && !network["passed"] && merge!(r,D(candidate=nothing,status="review_SG_network_topology_conflict",particle_decision="SG_requires_periodic_bicontinuous_network_not_disconnected_balls"))
    ev===nothing && return r
    supported=[n for n in ev["geometry_matches"] if n in ("BCC","FCC") && ev["forbidden_power"][n]<=1e-8 && ev["resolved_allowed_shells"][n]>=3]
    length(supported)==1 || return r
    eligible=candidate in ("BCC","FCC",nothing) && status in ("review_reflection_or_threshold_conflict","review_scattering_ambiguity","review_particle_candidate_but_nonisolated_domains","review_insufficient_peaks")
    conflict=sg && !network["passed"] && (candidate=="SG" || startswith(status,"review_"))
    (eligible || conflict) && merge!(r,D(candidate=supported[1],status="particle_centering_and_topology_supported",particle_decision="weak_allowed_reflections_checked_against_centering_and_relative_topology",prior_scattering_candidate=candidate,prior_scattering_status=status));r
end
const APPROX_POLICY=D(axis_spectrum_proposal_threshold=1e-8,maximum_discarded_power_fraction=1e-8,maximum_normalized_point_error=1e-3,minimum_primitive_grid_points=12,maximum_domains=64,relative_levels=[.25,.35,.5,.65,.75],center_tolerance_primitive_fraction=.02,maximum_size_cv=.15,maximum_axis_ratio=4.)
function approximate_particle(fields,A)
    ev=D(policy=APPROX_POLICY,accepted=false,scope="approximate axis-repeat SC particle hypothesis; not exact symmetry or global stability proof")
    length(fields)==2 && size(A)==(3,3) && all(ndims(x)==3 && all(isfinite,x) for x in fields) || return nothing,ev
    small,B,validation=reduce_supercell(fields,A;power_threshold=1e-8,relative_tolerance=1e-3);ev["translation_validation"]=validation
    validation["reduced"] || return nothing,merge(ev,D(reason="no_approximate_repeat_proposal"))
    repeats=validation["repeats"];n=prod(repeats);ns=collect(size(fields[1]))
    n>1 && n<=64 && minimum(ns./repeats)>=12 || return nothing,merge(ev,D(reason="repeat_count_or_primitive_sampling_unsupported"))
    L=[norm(B[:,i]) for i in 1:3];metric=max(ptp(L)/mean(L),maximum(abs.(B'*B./(L*L').-Matrix{Float64}(I,3,3))));ev["primitive_metric_error"]=metric
    metric<=.001 || return nothing,merge(ev,D(reason="primitive_cell_not_cubic"))
    keep=map(i->all(mod.(hvector(i,Tuple(ns)),repeats).==0),CartesianIndices(Tuple(ns)));fractions=[begin p=abs2.(fft(v.-mean(v)));sum(p[.!keep])/max(sum(p),1e-30) end for v in fields];ev["discarded_power_fraction"]=fractions
    maximum(fractions)<=1e-8 || return nothing,merge(ev,D(reason="nonperiodic_power_exceeds_limit"))
    primitive_ev=particle_description(small,B);ev["primitive_geometry"]=primitive_ev
    primitive_ev!==nothing && "SC" in primitive_ev["geometry_matches"] && primitive_ev["resolved_allowed_shells"]["SC"]>=3 || return nothing,merge(ev,D(reason="primitive_SC_geometry_or_spectrum_unverified"))
    ci=argmin(mean.(fields));v=fields[ci];T=matrixof([collect(p) for p in Iterators.product((collect(0:r-1)./r for r in repeats)...)],3);cs=Any[]
    for t in APPROX_POLICY["relative_levels"]
        d=domains(v,t,A;allowed_counts=1:64);push!(cs,d)
        if !(d["count"]==n && get(d,"isolated",false) && all(==(1),get(d,"eulers",Int[])) && get(d,"size_cv",1)<=.15 && get(d,"axis_ratio",1e9)<=4)
            return nothing,merge(ev,D(reason="original_domains_not_equivalent_solid_balls",original_component=ci-1,original_checks=cs))
        end
        c=asmat(d["centers"]);err=Inf
        for origin in eachrow(c)
            cost=[norm(A*(mod.(c[i,:]-origin-T[j,:].+.5,1).-.5))/mean(L) for i in axes(c,1),j in axes(T,1)];err=min(err,maximum(assignment(cost)))
        end
        d["SC_repeat_grid_error_primitive_fraction"]=err
        err<=.02 || return nothing,merge(ev,D(reason="original_center_grid_mismatch",original_component=ci-1,original_checks=cs))
    end
    merge!(ev,D(accepted=true,reason="SC_repeat_geometry_and_small_nonperiodic_power_supported",original_component=ci-1,original_checks=cs,repeats=repeats));(small,B),ev
end
function apply_particle(result,fields,A)
    original=particle_description(fields,A);validation=D()
    if original===nothing || isempty(original["geometry_matches"])
        small,B,validation=reduce_supercell(fields,A)
        if validation["reduced"]
            primitive_ev=particle_description(small,B)
            if primitive_ev!==nothing && length(primitive_ev["geometry_matches"])==1
                r=apply_particle_in_cell(result,small,B);r["particle_geometry_representation"]=D(selection="verified_axis_primitive_cell",validation=validation,original_geometry=original,scope="geometry only; scattering and physical quality gates retain their input evidence");return r
            end
        end
    end
    r=apply_particle_in_cell(result,fields,A)
    if get(result,"candidate",nothing)=="SC" && !startswith(get(result,"status",""),"review_") && get(r,"candidate",nothing)===nothing
        proposal,approx=approximate_particle(fields,A);r["approximate_particle_supercell"]=approx
        if proposal!==nothing
            merge!(r,D(candidate="SC",status="approximate_SC_supercell_geometry_supported",particle_decision="SC_supported_by_original_repeat_grid_and_bounded_nonperiodic_power",particle_evidence=approx["primitive_geometry"],particle_geometry_representation=D(selection="approximate_axis_primitive_cell",validation=approx)))
        end
    end
    !isempty(validation) && !get(get(r,"approximate_particle_supercell",D()),"accepted",false) && (r["particle_geometry_representation"]=D(selection="saved_cell",validation=validation,reason="no_unique_verified_primitive_particle_geometry"));r
end
function particle_acceptance_fields(r,fields,A)
    selection=get(get(r,"particle_geometry_representation",D()),"selection",nothing)
    if selection in ("verified_axis_primitive_cell","approximate_axis_primitive_cell")
        approx=startswith(selection,"approximate");f,B,info=reduce_supercell(fields,A;power_threshold=approx ? 1e-8 : 1e-12,relative_tolerance=approx ? 1e-3 : 1e-6)
        info["reduced"] && return f,B
    end;fields,A
end
function extinction_diagnose(fields,name)
    name in ("BCC","FCC") && all(ndims(v)==3 && all(isfinite,v) for v in fields) || return nothing
    ns=size(fields[1]);N=collect(ns);H=map(i->hvector(i,ns),CartesianIndices(ns));allowed=map(h->name=="BCC" ? iseven(sum(h)) : mod(h[1],2)==mod(h[2],2)==mod(h[3],2),H);q2=map(h->sum(abs2,h),H);normq=map(h->maximum(abs.(h)./(N./2)),H);comps=Any[];shifts=name=="BCC" ? [[.5,.5,.5]] : [[0,.5,.5],[.5,0,.5],[.5,.5,0]]
    for v in fields
        F=fft(v.-mean(v))./length(v);p=abs2.(F);total=sum(p);total>1e-30 || return nothing;bad=p.*(.!allowed);bp=sum(bad);ss=Any[]
        for t in shifts
            error=ifft(F.*map(h->cis(2pi*dot(h,t))-1,H)).*length(v);push!(ss,D(translation=t,rms=sqrt(mean(abs2,error)),method=all(isapprox.(N.*t,round.(N.*t))) ? "exact_grid_shift" : "bandlimited_interpolant_not_independent_measurement"))
        end
        ord=sort(vec(collect(pyindices(ns)));by=i->bad[i],rev=true);strong=[D(h=H[i],fraction=bad[i]/total) for i in ord[1:min(4,end)]]
        push!(comps,D(forbidden_fraction=bp/total,low_q_fraction=sum(bad[q2.<=16])/total,interior_fraction=sum(bad[normq.<=.5])/total,outer_band_share=bp>0 ? sum(bad[normq.>.5])/bp : 0.,strongest_modes=strong,translation_mismatch=ss))
    end
    fraction=maximum(c["forbidden_fraction"] for c in comps);odd=any(isodd,N);tail=all(c["outer_band_share"]>=.9 for c in comps)
    category=fraction<=1e-8 ? "centering_within_strict_gate" : odd ? (tail ? "odd_grid_tail_dominated_ambiguity" : "odd_grid_low_and_high_frequency_ambiguity") : "commensurate_grid_symmetry_violation_origin_unresolved"
    D(phase_tested=name,grid_shape=N,half_cell_grid_commensurate=!odd,category=category,components=comps,physical_distortion_proven=false,numerical_origin_proven=false,decision_effect="diagnostic_only_no_threshold_waiver")
end
function annotate_extinction(r,fields)
    ev=get(r,"particle_evidence",nothing);ev===nothing && return r;phases=[n for n in ev["arrangements"] if n in ("BCC","FCC")];isempty(phases) && return r
    r=copy(r);r["extinction_diagnostics"]=[extinction_diagnose(fields,n) for n in phases];r
end
