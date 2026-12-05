"""Out-of-sample test at L=8: all half-periodic classes (d[:4]==d[4:]) + 250 random other classes."""
import json, math, random, time
from fractions import Fraction as F
from itertools import product, combinations
import numpy as np
from audit_masks import *
from stageC_lib import build, check_cover
from verify_lib import verify_optimality_certificate, verify_farkas_certificate, Q
from all_certs import farkas, optim
from lower_bounds import restricted_cert
from gen_certs import solve
from wheel_semantic import wheel_check
from scipy.optimize import milp, LinearConstraint, Bounds
rot=lambda d:min(d[k:]+d[:k] for k in range(L))
half=sorted({rot(d+d) for d in product(D,repeat=L//2)})
random.seed(7)
import os
NS=int(os.environ.get('NSAMP','250')); allw=[tuple(random.choice(D) for _ in range(L)) for _ in range(NS)]
others=sorted({rot(d) for d in allw if d[:L//2]!=d[L//2:]})
print(f"L={L}: {len(half)} half-periodic classes, {len(others)} random other classes; exceptional {EXCEPTIONAL}",flush=True)
out={}; t0=time.time()
for tag,lst in (("half",half),("other",others)):
    for n,d in enumerate(lst):
        w="".join(map(str,d)); v=build(d); ev=event_list(d)
        rec={"tag":tag}
        unc=[e for e in ev if not any(e in m for p,m,k in v)]
        if unc: rec["status"]="locally_infeasible"
        else:
            full,_,_=solve(d,EXCEPTIONAL)
            if not full.success:
                c=farkas(d); assert c is not None; verify_farkas_certificate(d,c); rec["status"]="lp_infeasible"
            else:
                cert,s=optim(d); assert cert is not None
                r=verify_optimality_certificate(d,cert,max_support=len(EXCEPTIONAL)); q=Q(r["objective"]); k=len(r["support"])
                for S in (combinations(EXCEPTIONAL,k-1) if k>0 else []): assert restricted_cert(d,S,q) is not None,(w,S)
                A=[[1.0 if e in m else 0.0 for p,m,kk in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
                for p in EXCEPTIONAL:
                    A.append([1.0 if (pp==p and kk=='e') else 0.0 for pp,m,kk in v]); lo.append(0); hi.append(1)
                mr=milp(np.ones(len(v)),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(len(v)),bounds=Bounds(0,1))
                qdp=round(mr.fun) if mr.success else None
                if qdp is not None:
                    cover=[j for j,x in enumerate(mr.x) if x>0.5]; assert check_cover(v,ev,cover,size=qdp); wheel_check(d,cover,v,ev)
                ordm,exc=generate_masks(d); act=[p for p in EXCEPTIONAL if exc[p]]
                nexc=sum(len(exc[p]) for p in act); big=sum(1 for p in act for m in exc[p] if len(m)>=3)
                rec.update(status="lp_feasible",q_lp=str(q),s_min=k,q_dp=qdp,eps=None if qdp is None else qdp-math.ceil(q),
                           nord=len(ordm),nexc=nexc,big=big,act=len(act))
        out[w]=rec
        json.dump(out,open(f'census_L{L}_sample.json','w')) if n%50==0 else None
        if n%50==0: print(tag,n,w,rec.get("status"),rec.get("q_lp"),rec.get("q_dp"),rec.get("s_min"),round(time.time()-t0),flush=True)
        pass
json.dump(out,open(f"census_L{L}_sample.json","w")); print("DONE",flush=True)
