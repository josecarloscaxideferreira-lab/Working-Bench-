import json, math
from fractions import Fraction as F
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from audit_masks import *
from stageC_lib import build, check_cover
from wheel_semantic import wheel_check
c=json.load(open("census_L10.json")); certs=json.load(open("cg_certs2.json"))
for w,ct in certs.items():
    if "failed" in ct or "wheel" in ct: continue
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); q=c[w]["q_dp"]
    A=[[1.0 if e in m else 0.0 for p,m,k in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
    for p in EXCEPTIONAL: A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); lo.append(0); hi.append(1)
    mr=milp(np.ones(nm),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(nm),bounds=Bounds(0,1))
    cover=[j for j,x in enumerate(mr.x) if x>0.5]; assert len(cover)==q and check_cover(v,ev,cover,size=q)
    W,x0=wheel_check(d,cover,v,ev); ct["wheel"]={"primes":sorted(v[j][0] for j in cover),"W":str(W),"x0":str(x0)}
json.dump(certs,open("cg_certs2.json","w")); print("wheels added:",sum(1 for v in certs.values() if "wheel" in v))
