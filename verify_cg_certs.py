"""Independent verifier (no SciPy, no LP solver) for cut-based lower-bound proofs at any L.
For each class: (1) every stored dual is exactly optimal-dual feasible with objective q_LP;
 (2) gap identity  =>  any cover with N masks uses only masks of slack <= N-q_LP in every stored dual and covers every event with w>N-q_LP
     (in some dual) exactly once, at most one mask per prime;
 (3) the rows of that system are rebuilt; every zero-half cut is re-derived (parity + rounding) exactly;
 (4) the stored final dual y proves  sum x >= bound > N for every integral x satisfying the rows  => no cover with <= N masks;
 (5) the explicit wheel is verified from the definition => q_DP <= its size.  Reports the exactly proven q_DP lower bound / value."""
import json, math
from fractions import Fraction as F
from sympy import isprime
from audit_masks import *
from stageC_lib import build, check_dual
pk=lambda s:tuple(map(int,s.split(":")))
C=json.load(open("cg_certs2.json")); census=json.load(open(f"census_L{L}.json"))
done=0; exact=0; partial=[]
for w,ct in sorted(C.items()):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); q=F(ct["q_lp"]); N=ct["N"]; b=N-q
    Ds=[]
    for X in ct["duals"]:
        W={e:F(0) for e in ev}; LAM={p:F(0) for p in EXCEPTIONAL}
        for k,x in X["w"].items(): W[pk(k)]=F(x)
        for k,x in X["lam"].items(): LAM[int(k)]=F(x)
        assert check_dual(v,ev,q,W,LAM),(w,"dual"); Ds.append((W,LAM))
    slk=lambda j,D_:1+(D_[1][v[j][0]] if v[j][2]=='e' else 0)-sum(D_[0][e] for e in v[j][1])
    T=[j for j in range(nm) if all(slk(j,D_)<=b for D_ in Ds)]; Fo={e for e in ev if any(D_[0][e]>b for D_ in Ds)}
    m=len(T); rows=[]; rhs=[]; names=[]
    for e in ev:
        a=[1 if e in v[j][1] else 0 for j in T]
        if e in Fo: rows+= [a,[-t for t in a]]; rhs+=[1,-1]; names+=[("eq+",e),("eq-",e)]
        else: rows.append(a); rhs.append(1); names.append(("cov",e))
    for p in EXCEPTIONAL:
        a=[-1 if (v[j][0]==p and v[j][2]=='e') else 0 for j in T]
        if any(a): rows.append(a); rhs.append(-1); names.append(("cap",p))
    for k in range(m): a=[0]*m; a[k]=-1; rows.append(a); rhs.append(-1); names.append(("ub",k))
    index={n:i for i,n in enumerate(names)}
    def ref(desc):
        kind,x=desc
        return (kind,pk(x)) if kind in("eq+","eq-","cov") else (kind,int(x))
    for it,cu in enumerate(ct["cuts"]):                       # (3) re-derive each zero-half cut
        sel=[index[ref(r)] for r in cu["rows"]]; assert len(set(sel))==len(sel)
        tot=[sum(rows[i][j] for i in sel) for j in range(m)]; B=sum(rhs[i] for i in sel)
        assert all(t%2==0 for t in tot),(w,"parity fails")
        s=[t//2 for t in tot]; assert s==cu["s"] and -(-B//2)==cu["rhs"],(w,"cut mismatch")
        rows.append(s); rhs.append(cu["rhs"]); names.append(("cut",it)); index[("cut",it)]=len(rows)-1
    y={index[ref(r)]:F(val) for r,val in ct["final_dual"]}                       # (4) final dual
    assert all(val>=0 for val in y.values())
    assert all(sum(val*rows[i][j] for i,val in y.items())<=1 for j in range(m)),(w,"dual infeasible")
    bound=sum(val*rhs[i] for i,val in y.items()); assert bound>N and bound==F(ct["bound"]),(w,bound)
    lb=N+1; val=census[w]["q_dp"]; line=f"{w}: q_LP={q}, no cover with <= {N} masks ({m} allowed masks, {len(Fo)} forced events, {len(ct['cuts'])} cut(s), {len(Ds)} stored dual(s), bound {float(bound):.3f})"
    if "wheel" in ct:                                                              # (5) wheel from the definition
        ps=ct["wheel"]["primes"]; Wm=int(ct["wheel"]["W"]); x0=int(ct["wheel"]["x0"])
        assert len(set(ps))==len(ps) and all(isprime(p) for p in ps) and math.prod(ps)==Wm
        B_,A_=word_data(d); assert (R*x0+B_)%Wm==0
        for i in range(L):
            xi=((x0-A_[i])*pow(10,-i,Wm))%Wm
            assert all(xi%p!=d[i]%p for p in ps) and all(any(xi%p==e%p for p in ps) for e in D if e!=d[i])
        if len(ps)==lb: exact+=1; line+=f"  =>  q_DP = {lb}"
        else: partial.append(w); line+=f"  =>  q_DP >= {lb} (wheel has {len(ps)} primes; remaining levels not proved)"
    done+=1
print(f"VERIFIED {done} certificates; q_DP determined exactly for {exact}; partial (needs a further level): {len(partial)} {partial}")
