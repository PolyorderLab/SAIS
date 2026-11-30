# Numerical conventions deliberately match the frozen Python oracle.
D(;kw...) = Dict{String,Any}(string(k)=>v for (k,v) in kw)
ptp(a)=maximum(a)-minimum(a)
pstd(a)=std(a;corrected=false)
cv(a)=length(a)<2 ? nothing : pstd(a)/max(abs(mean(a)),1e-15)
canonical(x)=get(D(LAMs="LAM",PtS1="PtS",PtS2="PtS"),x,x)
freq(n)=[i<=(n-1)÷2 ? i : i-n for i in 0:n-1]
hvector(I,ns)=[I[k]-1<=(ns[k]-1)÷2 ? I[k]-1 : I[k]-1-ns[k] for k in eachindex(ns)]
pyindices(ns)=(CartesianIndex(reverse(Tuple(i))) for i in CartesianIndices(reverse(ns)))
perms(v::Vector{Int})=isempty(v) ? [Int[]] : [vcat(x,p) for x in v for p in perms(filter(!=(x),v))]
offsets(d,k=1)=[collect(t) for t in Iterators.product(ntuple(_->(-k:k),d)...)]
rows(M)=[collect(M[i,:]) for i in axes(M,1)]
asmat(v)=reduce(vcat,[permutedims(Float64.(r)) for r in v])
function matrixof(points,d)
    isempty(points) ? zeros(0,d) : reduce(vcat,[permutedims(Float64.(p)) for p in points])
end
function pickmax(a)
    best=first(pyindices(size(a)));value=a[best]
    for i in pyindices(size(a))
        if a[i]>value;best=i;value=a[i];end
    end
    best
end
function hnf(input)
    # Integer column operations; bottom-up positive pivots and reduced residues.
    A=BigInt.(input);m,n=size(A);k=n+1
    for i in m:-1:1
        k-=1
        k<1 && return zeros(Int,m,0)
        for j in (k-1):-1:1
            b=A[i,j];iszero(b) && continue
            a=A[i,k];g,s,t=gcdx(a,b);u=copy(A[:,k]);v=copy(A[:,j])
            A[:,k]=s*u+t*v;A[:,j]=(-b÷g)*u+(a÷g)*v
        end
        if A[i,k]<0;A[:,k].*=-1;end
        if iszero(A[i,k]);k+=1;continue;end
        for j in k+1:n;A[:,j].-=fld(A[i,j],A[i,k]).*A[:,k];end
    end
    Int.(A[:,k:n])
end
function assignment(cost)
    # Shortest augmenting path assignment, O(n^3), no external solver/Python.
    n,m=size(cost);n==m || error("Assignment must be square")
    u=zeros(n+1);v=zeros(m+1);p=zeros(Int,m+1);way=zeros(Int,m+1)
    for i in 1:n
        p[1]=i;j0=1;minv=fill(Inf,m+1);used=falses(m+1)
        while true
            used[j0]=true;i0=p[j0];delta=Inf;j1=0
            for j in 2:m+1
                used[j] && continue
                cur=cost[i0,j-1]-u[i0+1]-v[j]
                if cur<minv[j];minv[j]=cur;way[j]=j0;end
                if minv[j]<delta;delta=minv[j];j1=j;end
            end
            for j in 1:m+1
                if used[j];u[p[j]+1]+=delta;v[j]-=delta;else;minv[j]-=delta;end
            end
            j0=j1;p[j0]==0 && break
        end
        while true;j1=way[j0];p[j0]=p[j1];j0=j1;j0==1 && break;end
    end
    pairs=[(p[j],j-1) for j in 2:m+1];sort!(pairs;by=first)
    [cost[i,j] for (i,j) in pairs]
end
function periodic_labels(mask::AbstractArray{Bool,N};periodic=true) where N
    ns=size(mask);d=N;lab=zeros(Int,ns);count=0;queue=CartesianIndex{N}[]
    steps=[CartesianIndex(ntuple(k->k==ax ? sign : 0,Val(N))) for ax in 1:N for sign in (-1,1)]
    for I in pyindices(ns)
        (!mask[I] || lab[I]!=0) && continue
        count+=1;empty!(queue);push!(queue,I);lab[I]=count;head=1
        while head<=length(queue)
            P=queue[head];head+=1
            for step in steps
                J=P+step
                checkbounds(Bool,mask,J) || continue
                if mask[J] && lab[J]==0;lab[J]=count;push!(queue,J);end
            end
        end
    end
    if periodic
        par=collect(0:count)
        function root(i)
            while par[i+1]!=i;par[i+1]=par[par[i+1]+1];i=par[i+1];end;i
        end
        for ax in 1:d
            lo=selectdim(lab,ax,1);hi=selectdim(lab,ax,ns[ax])
            for (a,b) in zip(lo,hi)
                if a>0 && b>0;x=root(a);y=root(b);x!=y && (par[y+1]=x);end
            end
        end
        for I in eachindex(lab);lab[I]=root(lab[I]);end
    end
    lab,sort(filter(>(0),unique(lab)))
end
function topology(mask)
    labs,ids=periodic_labels(mask);n=length(ids)
    doubled=[length(periodic_labels(cat(mask,mask;dims=ax))[2]) for ax in 1:ndims(mask)]
    labs,ids,D(domains=n,doubled_counts=doubled,isolated=n>0 && all(==(2*n),doubled),spanning_axes=[i-1 for (i,x) in enumerate(doubled) if n>0 && x==n])
end
function centers(lab,ids)
    d=ndims(lab);out=zeros(length(ids),d);ns=size(lab)
    for (j,id) in enumerate(ids)
        inds=findall(==(id),lab)
        for ax in 1:d;out[j,ax]=mod(angle(mean(cis(2pi*(I[ax]-1)/ns[ax]) for I in inds))/(2pi),1);end
    end
    out
end
function neighbors(c,A)
    d=size(A,1);out=Int[]
    for i in axes(c,1)
        ds=[norm(A*(c[j,:]+o-c[i,:])) for o in offsets(d) for j in axes(c,1)]
        filter!(>(1e-6),ds)
        push!(out,isempty(ds) ? 0 : count(<=(minimum(ds)*1.05),ds))
    end;out
end
function periodic_euler(mask)
    d=ndims(mask);total=0
    for bits in 0:(2^d-1)
        a=copy(mask);n=0
        for ax in 1:d
            if (bits>>(ax-1))&1==1
                shift=zeros(Int,d);shift[ax]=1;a .|= circshift(a,Tuple(shift));n+=1
            end
        end
        total+=(-1)^(d-n)*count(a)
    end;total
end
# Configuration coefficients: scikit-image; see THIRD_PARTY_NOTICES.md.
const EULER26 = [0,1,1,0,1,0,-2,-1,1,-2,0,-1,0,-1,-1,0,1,0,-2,-1,-2,-1,-1,-2,-6,-3,-3,-2,-3,-2,0,-1,1,-2,0,-1,-6,-3,-3,-2,-2,-1,-1,-2,-3,0,-2,-1,0,-1,-1,0,-3,-2,0,-1,-3,0,-2,-1,0,1,1,0,1,-2,-6,-3,0,-1,-3,-2,-2,-1,-3,0,-1,-2,-2,-1,0,-1,-3,-2,-1,0,0,-1,-3,0,0,1,-2,-1,1,0,-2,-1,-3,0,-3,0,0,1,-1,4,0,3,0,3,1,2,-1,-2,-2,-1,-2,-1,1,0,0,3,1,2,1,2,2,1,1,-6,-2,-3,-2,-3,-1,0,0,-3,-1,-2,-1,-2,-2,-1,-2,-3,-1,0,-1,0,4,3,-3,0,0,1,0,1,3,2,0,-3,-1,-2,-3,0,0,1,-1,0,0,-1,-2,1,-1,0,-1,-2,-2,-1,0,1,3,2,-2,1,-1,0,1,2,2,1,0,-3,-3,0,-1,-2,0,1,-1,0,-2,1,0,-1,-1,0,-1,-2,0,1,-2,-1,3,2,-2,1,1,2,-1,0,2,1,-1,0,-2,1,-2,1,1,2,-2,3,-1,2,-1,2,0,1,0,-1,-1,0,-1,0,2,1,-1,2,0,1,0,1,1,0]
function euler6(mask)
    # Ohser/Nagel/Schladitz local-configuration coefficients, dual 6/26 adjacency.
    if ndims(mask)!=3
        # Nonperiodic cubical Euler is sufficient for 1D/2D hole checks below.
        _,ids=periodic_labels(mask;periodic=false)
        return length(ids)
    end
    ns=size(mask);total=0
    for i in 0:ns[1],j in 0:ns[2],k in 0:ns[3]
        code=0
        for (dx,dy,dz,bit) in ((0,0,0,1),(0,1,0,2),(0,0,1,4),(0,1,1,8),(1,0,0,16),(1,1,0,32),(1,0,1,64),(1,1,1,128))
            a,b,c=i+dx,j+dy,k+dz
            if 1<=a<=ns[1] && 1<=b<=ns[2] && 1<=c<=ns[3] && mask[a,b,c];code+=bit;end
        end
        total+=EULER26[256-code]
    end
    div(total,8)
end
function hole_free(mask)
    invmask=.!mask;labs,ids=periodic_labels(invmask;periodic=false);boundary=Set{Int}()
    for ax in 1:ndims(mask),side in (1,size(mask,ax));union!(boundary,selectdim(labs,ax,side));end
    all(id in boundary for id in ids)
end
function peaks(v;prominence=0.)
    # Plateau center and prominence bounded by a strictly higher peak.
    inds=Int[];prom=Float64[];leftbase=Int[];rightbase=Int[];i=2;n=length(v)
    while i<n
        if v[i]>v[i-1]
            j=i;while j<n && v[j+1]==v[i];j+=1;end
            if j<n && v[j]>v[j+1]
                p=(i+j)÷2;l=p;r=p;lm=v[p];rm=v[p];lb=p;rb=p
                while l>1 && v[l-1]<=v[p];l-=1;if v[l]<lm;lm=v[l];lb=l;end;end
                while r<n && v[r+1]<=v[p];r+=1;if v[r]<rm;rm=v[r];rb=r;end;end
                pr=v[p]-max(lm,rm)
                if pr>=prominence;push!(inds,p);push!(prom,pr);push!(leftbase,lb);push!(rightbase,rb);end
            end
            i=j
        end;i+=1
    end
    inds,prom,leftbase,rightbase
end
function peakwidth(v,p,pr,lb,rb,rel)
    level=v[p]-rel*pr;l=p;r=p
    while l>lb && v[l]>level;l-=1;end
    left=Float64(l);v[l]<level && (left+=(level-v[l])/(v[l+1]-v[l]))
    while r<rb && v[r]>level;r+=1;end
    right=Float64(r);v[r]<level && (right-=(level-v[r])/(v[r-1]-v[r]))
    right-left,left,right
end
