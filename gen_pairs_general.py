"""Exact support audit at any L: for each class with s_min>=2, every S subset of P_exc with |S|<=s_min:
 'attains' (exact dual supported in S with objective q_LP) or 'below' (exact S-restricted primal with value < q_LP)."""
import json, sys
from fractions import Fraction as F
from itertools import combinations
from audit_masks import *
from stageC_lib import build, check_dual
from gen_certs import solve
c=json.load(open(f"census_L{L}.json")); key=lambda e:f"{e[0]}:{e[1]}"
def audit(w,kmax):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); q=F(c[w]["q_lp"]); out={}
    for k in range(kmax+1):
        for S in combinations(EXCEPTIONAL,k):
            r,_,_=solve(d,S); done=None
            for den in (10**3,10**4,10**6,10**9):
                rat=lambda x:F(float(x)).limit_denominator(den)
                if abs(r.fun-float(q))<1e-7:
                    wv={e:rat(-g) for e,g in zip(ev,r.ineqlin.marginals[:len(ev)])}; lam={p:F(0) for p in EXCEPTIONAL}
                    for p,g in zip(S,r.ineqlin.marginals[len(ev):]): lam[p]=rat(-g)
                    if check_dual(v,ev,q,wv,lam): done=("attains",None); break
                else:
                    y=[rat(x) for x in r.x]; cov=min(sum(y[j] for j,(p,m,kk) in enumerate(v) if e in m) for e in ev)
                    if cov>0:
                        y=[t/cov for t in y] if cov<1 else y
                        ok=all(sum(y[j] for j,(p,m,kk) in enumerate(v) if e in m)>=1 for e in ev) and all(sum(y[j] for j,(pp,m,kk) in enumerate(v) if pp==p and kk=='e')<=1 for p in S) and sum(y)<q
                        if ok: done=("below",None); break
            assert done,(w,S); out[S]=done[0]
    return out
if __name__=="__main__":
    for w,r in sorted(c.items()):
        if r.get("status")=="lp_feasible" and r["s_min"]>=2:
            o=audit(w,r["s_min"]); km=r["s_min"]
            assert all(t=="below" for S,t in o.items() if len(S)<km)
            att=[S for S,t in o.items() if len(S)==km and t=="attains"]
            print(w,"q_LP",r["q_lp"],"s_min",km,"| all supports of size <",km,"certified below q_LP | attaining supports of size",km,":",att)
