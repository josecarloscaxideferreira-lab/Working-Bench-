"""Length-L census (L from env WL). Per rotation class: local feasibility, LP feasibility (exact certificates),
q_LP (exact), s_min (exact, upper+lower certificates), q_DP (DP for L<=5, MILP for larger L), explicit-wheel semantic check."""
import json, math, sys, os, time
from fractions import Fraction as F
from itertools import product, combinations
import numpy as np
from audit_masks import *
from stageC_lib import build, min_cover_w, check_cover
from verify_lib import verify_optimality_certificate, verify_farkas_certificate, Q
from all_certs import farkas, optim
from lower_bounds import restricted_cert
from gen_certs import solve
from wheel_semantic import wheel_check
from scipy.optimize import milp, LinearConstraint, Bounds
use_dp = L<=5
def rots(d): return {d[k:]+d[:k] for k in range(L)}
words=list(product(D,repeat=L)); seen=set(); reps=[]
for d in words:
    if d in seen: continue
    o=rots(d); seen|=o; reps.append((d,len(o)))
SL=os.environ.get('SLICE'); 
if SL:
    a,b=map(int,SL.split(':')); reps_all=reps; reps=reps[a:b]
print(f"L={L}: {len(words)} words, {len(reps)} rotation classes; exceptional primes {EXCEPTIONAL}",flush=True)
res={}; t0=time.time()
for n,(d,orb) in enumerate(reps):
    w="".join(map(str,d)); v=build(d); ev=event_list(d)
    unc=[e for e in ev if not any(e in m for p,m,k in v)]
    rec={"orbit":orb,"n_masks":len(v)}
    if unc:
        rec.update(status="locally_infeasible",uncovered=[f"{i}:{e}" for i,e in unc])
        # exact Farkas: alpha=1 on one uncovered event, beta=0
        e=unc[0]; verify_farkas_certificate(d,{"alpha":{f"{e[0]}:{e[1]}":"1"},"beta":{}})
    else:
        full,_,_=solve(d,EXCEPTIONAL)
        if not full.success:
            c=farkas(d); assert c is not None; verify_farkas_certificate(d,c); rec.update(status="lp_infeasible_locally_coverable")
        else:
            cert,s=optim(d); assert cert is not None
            r=verify_optimality_certificate(d,cert,max_support=len(EXCEPTIONAL)); q=Q(r["objective"]); k=len(r["support"])
            # exact lower bound on support: every (k-1)-subset has a restricted primal strictly below q
            for S in (combinations(EXCEPTIONAL,k-1) if k>0 else []):
                assert restricted_cert(d,S,q) is not None,(w,S)
            rec.update(status="lp_feasible",q_lp=str(q),s_min=k,support=r["support"])
            # integer optimum + explicit wheel
            if use_dp:
                qdp,cover=min_cover_w(v,ev,set(range(len(v))),set(),False)
            else:
                A=[[1.0 if e in m else 0.0 for p,m,kk in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
                for p in EXCEPTIONAL:
                    A.append([1.0 if (pp==p and kk=='e') else 0.0 for pp,m,kk in v]); lo.append(0); hi.append(1)
                mr=milp(np.ones(len(v)),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(len(v)),bounds=Bounds(0,1))
                qdp=round(mr.fun) if mr.success else None; cover=[j for j,x in enumerate(mr.x) if x>0.5] if mr.success else None
            if qdp is None: rec.update(q_dp=None,integer_infeasible=True)
            else:
                assert check_cover(v,ev,cover,size=qdp); W,x0=wheel_check(d,cover,v,ev)
                rec.update(q_dp=qdp,wheel_bits=W.bit_length(),dp_method="exhaustive DP" if use_dp else "MILP (solver-reported; wheel verified)")
    res[w]=rec
    if n%50==0: print(n,w,rec.get("status"),rec.get("q_lp"),rec.get("q_dp"),rec.get("s_min"),round(time.time()-t0),flush=True)
json.dump(res,open(f"census_L{L}"+(("_"+SL.replace(":","_")) if SL else "")+".json","w"))
from collections import Counter
st=Counter(); wd=Counter()
for w,r in res.items(): st[r["status"]]+=1; wd[r["status"]]+=r["orbit"]
print("class status:",dict(st)); print("word status:",dict(wd))
feas=[r for r in res.values() if r["status"]=="lp_feasible"]
print("integer-infeasible (LP-feasible) classes:",sum(1 for r in feas if r.get("integer_infeasible")))
print("s_min classes:",dict(Counter(r["s_min"] for r in feas)),"| words:",dict(sum((Counter({r['s_min']:r['orbit']}) for r in feas),Counter())))
print("gap q_DP-q_LP:",dict(Counter(str(F(r['q_dp'])-F(r['q_lp'])) for r in feas if r.get('q_dp') is not None)))
print("DONE",flush=True)
