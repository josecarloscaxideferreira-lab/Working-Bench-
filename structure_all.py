import json, math, glob, sys, time
from fractions import Fraction as F
from collections import Counter
from audit_masks import *
from stageC_lib import build
import cores_general as cg
c=json.load(open(f"census_L{L}.json")); pk=lambda s:tuple(map(int,s.split(":")))
cores={}
for f in glob.glob(f"cores_L{L}_*_*.json"): cores.update(json.load(open(f)))
import os
res=json.load(open("structure_all.json")) if os.path.exists("structure_all.json") else {}
t0=time.time()
for w,levels in sorted(cores.items()):
    if w in res or time.time()-t0>240: continue
    r=c[w]; q=F(r["q_lp"]); d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v)
    D_=cg.collect_duals(v,ev,q); rows=[]
    sl=lambda j,Dl:1+(Dl[1][v[j][0]] if v[j][2]=='e' else 0)-sum(Dl[0][e] for e in v[j][1])
    for N,a in levels:
        if isinstance(a,str): continue
        b=N-q; al=[j for j in range(nm) if all(sl(j,Dl)<=b for Dl in D_)]; C={pk(x) for x in a["core"]}
        multi=sorted((len(set(v[j][1])&C),v[j][0],v[j][2]) for j in al if len(set(v[j][1])&C)>=2)
        rows.append(dict(N=N,core=len(C),kind=a["kind"],multi=multi))
    res[w]=rows; json.dump(res,open("structure_all.json","w"),default=str)
print("processed",len(res),"of",len(cores))
