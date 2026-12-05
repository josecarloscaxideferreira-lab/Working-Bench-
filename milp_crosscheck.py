"""Second, independent solver (MILP) vs the exhaustive DP for q_DP on ALL 689 feasible rotation classes of L=6."""
import json, numpy as np
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build
from scipy.optimize import milp, LinearConstraint, Bounds
c=json.load(open("gap_census.json")); bad=[]
for n,(w,r) in enumerate(sorted(c.items())):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d)
    A=[[1.0 if e in m else 0.0 for p,m,k in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
    for p in EXCEPTIONAL:
        A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); lo.append(0); hi.append(1)
    mr=milp(np.ones(len(v)),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(len(v)),bounds=Bounds(0,1))
    if not mr.success or round(mr.fun)!=r["q_dp"]: bad.append((w,r["q_dp"],mr.fun if mr.success else None))
print("classes checked:",len(c),"| MILP vs DP mismatches:",bad)
