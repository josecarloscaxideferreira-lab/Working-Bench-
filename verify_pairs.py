"""Exact verifier for pair_certificates.json (no SciPy). Derives s_min and the attaining pair(s) from certificates alone."""
import json
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from audit_masks import *
from stageC_lib import build, check_dual
pk=lambda s:tuple(map(int,s.split(":")))
P=json.load(open("pair_certificates.json")); arch=json.load(open("all_certificates.json"))["optimality"]
dist=Counter()
for w,o in sorted(P.items()):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); q=F(arch[w]["objective"])   # q_LP itself is certified in all_certificates.json
    assert set(o)=={",".join(map(str,S)) or "empty" for k in (0,1,2) for S in combinations(EXCEPTIONAL,k)}
    attain=[]
    for name,c in o.items():
        S=set() if name=="empty" else set(map(int,name.split(",")))
        if c["type"]=="attains":
            wv={e:F(0) for e in ev}; lam={p:F(0) for p in EXCEPTIONAL}
            for k,x in c["w"].items(): wv[pk(k)]=F(x)
            for k,x in c["lam"].items(): lam[int(k)]=F(x)
            assert set(p for p,x in lam.items() if x>0)<=S and check_dual(v,ev,q,wv,lam),(w,name); attain.append(name)
        else:
            y=[F(t) for t in c["primal"]]; assert all(t>=0 for t in y)
            assert all(sum(y[j] for j,(p,m,k) in enumerate(v) if e in m)>=1 for e in ev)
            assert all(sum(y[j] for j,(pp,m,k) in enumerate(v) if pp==p and k=='e')<=1 for p in S)
            assert sum(y)<q,(w,name)
    assert all(len(a.split(","))==2 for a in attain) and len(attain)==1,(w,attain)
    dist[attain[0]]+=1
    print("OK",w,"s_min=2, unique attaining pair",attain[0])
print("pair distribution:",dict(dist)); print("ALL 15 VERIFIED EXACTLY")
