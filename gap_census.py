import json, math, sys, time
from fractions import Fraction as F
from itertools import product
from audit_masks import *
from stageC_lib import build, min_cover
arch=json.load(open("all_certificates.json"))["optimality"]; lb=json.load(open("lower_bound_certificates.json"))
rot=lambda s:min(s[k:]+s[:k] for k in range(6))
reps=sorted({rot(w) for w in arch})
print(len(reps),"rotation classes of LP-feasible words",flush=True)
out={}
t0=time.time()
for n,w in enumerate(reps):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); q=F(arch[w]["objective"])
    k=len([1 for x in arch[w]["dual"]["penalties"].values() if F(x)>0])
    qdp=min_cover(v,ev,set(range(len(v))),set(),False)
    out[w]={"q_lp":str(q),"q_dp":qdp,"s_min":k}
    if n%25==0:
        print(n,w,out[w],round(time.time()-t0),flush=True); json.dump(out,open("gap_census.json","w"))
json.dump(out,open("gap_census.json","w")); print("DONE",flush=True)
