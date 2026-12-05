"""Generate proof certificates (L=10) for the two classes whose lower bound has a SIZE-INDEPENDENT core."""
import json, math
from fractions import Fraction as F
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from audit_masks import *
from stageC_lib import build, check_dual, check_cover
from wheel_semantic import wheel_check
import cores_general as cg
c=json.load(open("census_L10.json")); pk=lambda s:tuple(map(int,s.split(":"))); key=lambda e:f"{e[0]}:{e[1]}"
cores={}
import glob
for f in glob.glob("cores_L10_*_*.json"): cores.update(json.load(open(f)))
out={}
for w in ("1197911979","1173333997"):
    r=c[w]; q=F(r["q_lp"]); N=int(q); d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v)
    Ds=cg.collect_duals(v,ev,q); n=len(Ds)
    W={e:sum(D_[0][e] for e in ev_ and [0]) for e,ev_ in []} if False else {e:sum(D_[0][e] for D_ in Ds)/n for e in ev}
    LAM={p:sum(D_[1][p] for D_ in Ds)/n for p in EXCEPTIONAL}; assert check_dual(v,ev,q,W,LAM)
    lv=[a for N_,a in cores[w] if not isinstance(a,str)][0]
    A=[[1.0 if e in m else 0.0 for p,m,k in v] for e in ev]; lo=[1.0]*len(ev); hi=[np.inf]*len(ev)
    for p in EXCEPTIONAL:
        A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); lo.append(0); hi.append(1)
    mr=milp(np.ones(nm),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(nm),bounds=Bounds(0,1))
    cover=[j for j,x in enumerate(mr.x) if x>0.5]; assert len(cover)==N+1 and check_cover(v,ev,cover,size=N+1)
    Wv,x0=wheel_check(d,cover,v,ev)
    # the wheel's primes (exceptional primes appear once)
    primes=sorted(v[j][0] for j in cover)
    out[w]={"q_lp":str(q),"N":N,"dual_w":{key(e):str(x) for e,x in W.items()},"dual_lambda":{str(p):str(x) for p,x in LAM.items()},
            "core":lv["core"],"wheel":{"primes":primes,"W":str(Wv),"x0":str(x0)}}
    print(w,"certificate built; wheel of",len(primes),"primes verified from the definition")
json.dump(out,open("proof_certs_L10.json","w"))
