const JOINT_POLICY=D(dis_ptp=1e-5,dis_std=1e-6,weak_ptp=.01,weak_std=.003,energy_review_tolerance=1e-6,composition_tolerance=1e-4,density_tolerance=.001)
function finite_number(v)
    x=v isa AbstractString ? parse(Float64,v) : Float64(v);isfinite(x) || error("nonfinite scalar");x
end
function read_yaml(path,hashes)
    isfile(path) || return nothing;hashes[path]=sha(path);v=YAML.load_file(path);v isa AbstractDict || error("YAML must contain a mapping");v
end
function dis_baseline(config,fields)
    system=config["system"];components=system["components"];length(components)==1 && length(fields)==2 || error("unsupported mixture or component count")
    c=components[1];c["type"]=="BCP" || error("unsupported molecule type");vf,alpha,density=finite_number.((c["volume_fraction"],c["length"],system["chain_density"]))
    abs(vf-1)<=1e-10 && alpha>0 && density>0 || error("not a supported single-polymer melt")
    fractions=Dict{String,Float64}()
    for b in c["blocks"]
        l=finite_number(b["length"]);l>0 || error("nonpositive block length");s=b["segment"];fractions[s]=get(fractions,s,0.)+l
    end
    Set(keys(fractions))==Set(["A","B"]) && abs(sum(values(fractions))-1)<=1e-8 || error("unsupported species or block-length normalization")
    pairs=system["χN_map"];length(pairs)==1 && Set(pairs[1][1:2])==Set(["A","B"]) || error("unsupported interaction map");chi=finite_number(pairs[1][3])
    all(abs(mean(a)-fractions[s])<=1e-4 for (a,s) in zip(fields,("A","B"))) || error("configuration composition does not match density")
    ideal=vf/alpha*(log(density*vf/alpha)-1)
    D(value=chi*fractions["A"]*fractions["B"]+ideal,convention="JuPolyorder F_DIS = enthalpy_FH + F_ig",f_A=fractions["A"],f_B=fractions["B"],chi_N=chi,ideal_gas_term=ideal,relative_chain_length=alpha,chain_density=density)
end
function convergence_evidence(summary,config,calculation=nothing)
    (summary===nothing || config===nothing) && return D(passed=false,reason="missing_summary_or_config")
    try
        s=config["scft"];context=calculation===nothing ? get(config,"calculation",nothing) : calculation
        if context===nothing
            kind="cell_optimized";scope_source="legacy_strict_default"
        elseif !(context isa AbstractDict) || !(get(context,"kind",nothing) in ("fixed_cell","cell_optimized"))
            return D(passed=false,reason="invalid_or_unknown_calculation_kind")
        else
            kind=context["kind"];scope_source="explicit_calculation_metadata"
        end
        residual=finite_number(summary["residual"]);tol=finite_number(s["tol"])
        mode=get(s,"tolmode",nothing)=="Residual" && get(s,"relative",nothing)===false
        reported=get(summary,"convergence",nothing);status=reported in ("JuPolyorder.Successful()","Polyorder.Successful()")
        cell=get(config,"cellopt",nothing);cell===nothing && (cell=D())
        stress=haskey(summary,"stress_norm") ? finite_number(summary["stress_norm"]) : nothing
        valid_stress=stress===nothing || stress>=0;gtol=nothing;tolerance_field=nothing;stress_required=kind=="cell_optimized"
        if stress_required
            tolerances=[(k,finite_number(cell[k])) for k in ("gtol","tol_stress") if haskey(cell,k)]
            isempty(tolerances) && return D(passed=false,reason="missing_cell_stress_tolerance",calculation_kind=kind)
            first_tol=tolerances[1][2]
            if any(v<=0 for (_,v) in tolerances) || any(abs(v-first_tol)>1e-12*max(abs(v),abs(first_tol)) for (_,v) in tolerances)
                return D(passed=false,reason="invalid_or_conflicting_stress_tolerance",calculation_kind=kind)
            end
            tolerance_field,gtol=tolerances[1];stress_pass=stress!==nothing && stress>=0 && stress<=gtol
        else
            stress_pass=true
        end
        valid=residual>=0 && tol>0 && valid_stress;passed=valid && mode && status && residual<=tol && stress_pass
        D(passed=passed,reported_status=reported,residual=residual,residual_tolerance=tol,stress_norm=stress,stress_tolerance=gtol,stress_tolerance_field=tolerance_field,stress_required=stress_required,stress_gate_passed=stress_pass,calculation_kind=kind,scope_source=scope_source,supported_stopping_convention=mode,reason=passed ? (stress_required ? "field_and_cell_stress_pass" : "field_residual_pass_fixed_cell") : "convergence_not_verified")
    catch
        D(passed=false,reason="invalid_or_missing_convergence_metadata")
    end
end
function parse_trace_row(line)
    values=String[];buffer=IOBuffer();quoted=false;i=firstindex(line)
    while i<=lastindex(line)
        c=line[i]
        if c=='"'
            j=nextind(line,i)
            if quoted && j<=lastindex(line) && line[j]=='"';write(buffer,'"');i=j
            else;quoted=!quoted;end
        elseif c=='\t' && !quoted;push!(values,String(take!(buffer)))
        else;write(buffer,c);end
        i=nextind(line,i)
    end
    push!(values,String(take!(buffer)));values
end
function trace_evidence(metadata,hashes)
    r=D(amplitude_history_available=false)
    for name in ("trace_cell.csv","trace_solve.csv")
        path=joinpath(metadata,name);isfile(path) || continue;hashes[path]=sha(path)
        try
            lines=readlines(path);isempty(lines) && (r[name]=D(records=0,last_record=D(),usage="context_only_not_final_amplitude_or_stopping_proof");continue)
            names=parse_trace_row(replace(lines[1],'\ufeff'=>""));count=0;last=D()
            for line in lines[2:end]
                isempty(line) && continue;values=parse_trace_row(line);last=Dict{String,Any}(k=>(i<=length(values) ? values[i] : nothing) for (i,k) in enumerate(names));count+=1
            end
            r[name]=D(records=count,last_record=last,usage="context_only_not_final_amplitude_or_stopping_proof")
        catch;r[name]=D(reason="unreadable_trace");end
    end;r
end
function trace_vector(v)
    try
        x=v isa AbstractString ? JSON3.read(v) : v
        x isa AbstractVector && !isempty(x) || return nothing
        vals=finite_number.(collect(x));all(isfinite,vals) ? vals : nothing
    catch;nothing;end
end
function trace_audit(traces,conv)
    cell=get(get(traces,"trace_cell.csv",D()),"last_record",D());solve=get(get(traces,"trace_solve.csv",D()),"last_record",D());a=trace_vector(get(cell,"unitcell",nothing));b=trace_vector(get(solve,"unit cell",nothing))
    r=D(status="not_comparable",conflict=false,interpretation="Trace samples are not guaranteed to be final solver state.")
    try
        t=parse(Int,string(solve["nevals"]));f=parse(Int,string(cell["nevals_solve"]));merge!(r,D(trace_evaluation=t,final_evaluation=f))
        t==f || return merge(r,D(status="trace_evaluation_mismatch_not_final_state"))
    catch;return merge(r,D(status="trace_evaluation_alignment_unknown"));end
    (a===nothing || b===nothing || length(a)!=length(b)) && return r
    same=all(abs(x-y)<=max(1e-9*max(abs(x),abs(y)),1e-12) for (x,y) in zip(a,b));r["same_final_cell"]=same;same || return r
    try
        res=finite_number(solve["residual"]);tol=finite_number(conv["residual_tolerance"]);res>=0 && tol>0 || error("Invalid trace residual")
        conflict=get(conv,"passed",false) && res>tol
        merge(r,D(trace_residual=res,residual_tolerance=tol,trace_residual_over_tolerance=res/tol,status=conflict ? "final_cell_trace_requires_verification" : "no_residual_conflict_detected",conflict=conflict))
    catch;merge(r,D(status="invalid_trace_residual",conflict=true));end
end
function apply_joint(result,fields,source,metadata_dir=nothing)
    metadata=metadata_dir===nothing ? source : metadata_dir;hashes=D();errors=String[];summary=nothing;config=nothing;calculation=nothing
    try
        isdir(source) && (summary=read_yaml(metadata_path(source,"summary"),hashes))
        if isdir(metadata)
            config=read_yaml(metadata_path(metadata,"config"),hashes)
            calculation=read_yaml(joinpath(metadata,"calculation.json"),hashes)
        end
    catch e;push!(errors,sprint(showerror,e));end
    valid=length(fields)==2 && all(!isempty(a) && all(isfinite,a) && size(a)==size(fields[1]) for a in fields)
    stats=valid ? [D(min=minimum(a),max=maximum(a),mean=mean(a),ptp=ptp(a),std=pstd(a)) for a in fields] : Any[]
    valid && (valid=maximum(abs.(sum(fields).-1))<=.001 && all(minimum(x)>=-.001 && maximum(x)<=1.001 for x in fields))
    uniform=valid && all(x["ptp"]<=1e-5 && x["std"]<=1e-6 for x in stats);weak=valid && all(x["ptp"]<=.01 && x["std"]<=.003 for x in stats)
    conv=convergence_evidence(summary,config,calculation);energy=D(available=false)
    if valid && summary!==nothing && config!==nothing
        try
            base=dis_baseline(config,fields);value=finite_number(summary["F"]);energy=D(available=true,F=value,baseline=base,delta_F=value-base["value"],tolerance=1e-6,tolerance_is_physical_or_rigorous_error_bound=false)
        catch e;energy["reason"]=sprint(showerror,e);end
    else;energy["reason"]="missing_metadata_or_invalid_density";end
    morphology=get(result,"status","")=="DIS_candidate" ? "DIS" : get(result,"candidate",nothing);proposal=morphology
    status=if !isempty(errors);"review_missing_or_unsupported_metadata"
    elseif !valid;"review_invalid_density"
    elseif config===nothing || summary===nothing || !energy["available"];"review_missing_or_unsupported_metadata"
    elseif !conv["passed"];"review_convergence_unverified"
    elseif uniform
        st=abs(energy["delta_F"])<=1e-6 ? "joint_DIS_supported" : "review_uniform_energy_conflict";st=="joint_DIS_supported" && (proposal="DIS");st
    elseif weak && energy["delta_F"]>=-1e-6;"review_DIS_vs_weak_order"
    elseif energy["delta_F"]>1e-6;"review_above_DIS_energy"
    elseif morphology===nothing || startswith(get(result,"status",""),"review_");"review_structure_unresolved"
    elseif weak;"review_weak_order_below_DIS"
    elseif energy["delta_F"]>=-1e-6;"review_ordered_energy_near_DIS"
    else;"joint_ordered_supported";end
    supported=status in ("joint_DIS_supported","joint_ordered_supported");r=copy(result)
    merge!(r,D(version=VERSION_STRING,morphology_candidate=morphology,morphology_status=get(result,"status",nothing),candidate=supported ? proposal : nothing,physical_phase_candidate=morphology,status=status,review_category=!valid ? "numerical_quality" : !conv["passed"] ? "convergence" : weak ? "near_DIS" : status=="review_above_DIS_energy" ? "stability" : !supported ? "structure" : nothing,confirmed_label=nothing,database_written=false,training_label_written=false))
    traces=isdir(metadata) ? trace_evidence(metadata,hashes) : D();audit=trace_audit(traces,conv)
    r["ruleset_revision"]=RULESET_REVISION
    r["joint_evidence"]=D(policy=JOINT_POLICY,density_valid=valid,amplitude=stats,numerically_uniform=uniform,weak_amplitude=weak,convergence=conv,energy=energy,metadata_errors=errors,traces=traces,metadata_hashes=hashes,thermodynamic_global_stability_proven=false,interpretation="Proposal only. Lower than DIS does not establish global stability.",trace_consistency=audit)
    if audit["conflict"];merge!(r,D(prior_gate_status=r["status"],prior_gate_candidate=r["candidate"],candidate=nothing,status="review_convergence_trace_conflict",review_category="convergence"));end
    r
end
