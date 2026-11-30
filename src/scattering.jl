function align_peaks(q,p,expected;tolerance=.01)
    m,n=length(q),length(expected);weights=p./(sum(p)==0 ? 1 : sum(p));dp=fill(Inf,m+1,n+1);dp[1,1]=0
    for i in 0:m,j in 0:n
        i<m && (dp[i+2,j+1]=min(dp[i+2,j+1],dp[i+1,j+1]+weights[i+1]))
        j<n && (dp[i+1,j+2]=min(dp[i+1,j+2],dp[i+1,j+1]+1/max(n,1)))
        if i<m && j<n
            delta=abs(q[i+1]/expected[j+1]-1)
            delta<=tolerance && (dp[i+2,j+2]=min(dp[i+2,j+2],dp[i+1,j+1]+weights[i+1]*(max(0,delta-.001)/tolerance)^2))
        end
    end;dp[end,end]
end
function cell_system(A)
    g=A'*A;e=sqrt.(diag(g));c=g./(e*e');d=length(e)
    if isapprox(c,Matrix{Float64}(I,d,d);atol=1e-3,rtol=1e-5)
        return d==3 && ptp(e)/mean(e)<1e-3 ? "cubic" : "orthogonal"
    end
    if d>=2 && abs(e[1]/e[2]-1)<1e-3 && abs(abs(c[1,2])-.5)<1e-3
        (d==2 || max(abs(c[1,3]),abs(c[2,3]))<1e-3) && return "hexagonal"
    end;"other"
end
function scattering(field,A,refs)
    power=abs2.(fft(field.-mean(field))./length(field));peak=maximum(power);d=ndims(field);ns=size(field)
    peak<1e-16 && return D(status="no_resolved_scattering",candidate=nothing)
    transforms=[Matrix{Int}(I,d,d)];prims=Matrix{Int}[]
    for threshold in (1e-5,1e-4,1e-3)
        hs=[hvector(i,ns) for i in pyindices(ns) if power[i]>threshold*peak]
        H=hnf(isempty(hs) ? zeros(Int,d,0) : reduce(hcat,hs))
        size(H)==(d,d) && push!(prims,H)
    end
    if length(prims)==3 && all(==(prims[1]),prims) && 1<abs(det(prims[1]))<=64;push!(transforms,prims[1]);end
    trials=Any[]
    for H in transforms
        kind=cell_system(A*inv(Float64.(H))');kind=="other" && continue
        for name in sort(collect(keys(refs)))
            pattern,M=refs[name];size(M)==(d,d) && cell_system(inv(M)')==kind || continue
            hs=Vector{Int}[];mapped=Vector{Int}[]
            for t in Iterators.product(ntuple(_->(0:11),d)...)
                h=collect(t);all(iszero,h) && continue;v=H*h
                all(abs.(v).<=collect(ns).÷2) || continue;push!(hs,h);push!(mapped,v)
            end
            qs=[norm(M*h) for h in hs];ps=[power[CartesianIndex(Tuple(mod.(v,collect(ns)).+1))] for v in mapped]
            shells=Vector{Float64}[]
            for idx in sortperm(qs)
                if !isempty(shells) && abs(qs[idx]-shells[end][1])<=.001*shells[end][1];shells[end][2]+=ps[idx]
                else;push!(shells,[qs[idx],ps[idx]]);end
            end
            rq=[norm(M*hs[1][1:d]) for (flag,hs) in pattern];flags=[flag>0 for (flag,hs) in pattern];limit=rq[min(10,length(rq))]
            for threshold in (1e-6,1e-5,1e-4)
                obs=[s[1] for s in shells if s[2]>threshold*peak];usable=[s for s in shells if s[1]<=limit*(1+1e-6) && s[2]>threshold*peak]
                score=align_peaks([s[1] for s in usable],[s[2] for s in usable],[q for (q,f) in zip(rq,flags) if f && q<=limit*(1+1e-6)])
                expected=rq[flags];n=min(10,length(obs),length(expected));epsilon=n>0 ? norm(1 ./obs[1:n]-1 ./expected[1:n])/n : nothing
                checks=Any[]
                for (q,f) in zip(rq[1:min(10,end)],flags[1:min(10,end)])
                    value=sum((s[2] for s in shells if abs(s[1]-q)<=.001*q);init=0.)
                    push!(checks,D(q=q,expected=f,relative_power=value/peak,observed=value>threshold*peak))
                end
                push!(trials,D(phase=name,transform=rows(H),cell_system=kind,threshold=threshold,alignment_score=score,epsilon=epsilon,Nq=n,observed_q=obs[1:min(10,end)],expected_q=expected[1:min(10,end)],mismatches=count(x->x["expected"]!=x["observed"],checks),checks=checks))
            end
        end
    end
    common=minimum((x["Nq"] for x in trials);init=0) # corrected below for nonempty trial sets.
    !isempty(trials) && (common=minimum(x["Nq"] for x in trials))
    for row in trials
        row["comparison_Nq"]=common;row["comparison_epsilon"]=common>0 ? norm(1 ./row["observed_q"][1:common]-1 ./row["expected_q"][1:common])/common : nothing
    end
    ranked=Any[]
    for name in sort(collect(keys(refs))),H in transforms
        rs=[x for x in trials if x["phase"]==name && x["transform"]==rows(H) && common>=4];length(rs)==3 || continue
        cs=rs[1]["checks"];forbidden=sum((x["relative_power"] for x in cs if !x["expected"]);init=0.);total=sum((x["relative_power"] for x in cs);init=0.)
        push!(ranked,D(phase=name,transform=rows(H),comparison_Nq=common,forbidden_shell_power_fraction=total>0 ? forbidden/total : nothing,strongest_forbidden_relative_power=maximum((x["relative_power"] for x in cs if !x["expected"]);init=0.),median_epsilon=median([x["comparison_epsilon"] for x in rs]),alignment_scores=[x["alignment_score"] for x in rs],median_alignment=median([x["alignment_score"] for x in rs]),mismatches=[x["mismatches"] for x in rs],epsilons=[x["epsilon"] for x in rs]))
    end
    sort!(ranked;by=x->(x["median_alignment"],x["median_epsilon"],x["phase"]))
    tied=isempty(ranked) ? Any[] : [x for x in ranked if abs(x["median_alignment"]-ranked[1]["median_alignment"])<1e-12 && abs(x["median_epsilon"]-ranked[1]["median_epsilon"])<1e-12]
    candidate=length(unique([x["phase"] for x in tied]))==1 ? ranked[1]["phase"] : nothing
    status=candidate===nothing ? (common<4 ? "review_insufficient_peaks" : "review_scattering_ambiguity") : maximum(ranked[1]["mismatches"])==0 ? "scattering_supported" : "review_reflection_or_threshold_conflict"
    D(status=status,candidate=candidate,ranking=ranked,primitive_transforms=[rows(h) for h in transforms],trials=trials,selection_rule="intensity-weighted monotone peak alignment; Eq6 secondary diagnostic; experimental extension")
end
