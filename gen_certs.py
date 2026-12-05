"""Discovery step (uses SciPy). Writes certificates.json; verify_all.py checks it exactly."""
import json, pickle
from fractions import Fraction as F
from itertools import combinations, product
import numpy as np
from scipy.optimize import linprog
from audit_masks import *
from verify_lib import verify_optimality_certificate

def build(d):
    o,e = generate_masks(d)
    return [(p,m,'o') for p,m in o.items()]+[(p,m,'e') for p,ms in e.items() for m in ms]
def solve(d,S):
    v=build(d); ev=event_list(d)
    A=[[-1.0 if x in m else 0.0 for p,m,k in v] for x in ev]; b=[-1.0]*len(ev)
    for p in S:
        A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); b.append(1.0)
    return linprog(np.ones(len(v)),A_ub=np.array(A),b_ub=np.array(b),bounds=(0,None),method="highs"),v,ev
def key(e): return f"{e[0]}:{e[1]}"

def residual_reps():
    rot=lambda d:min(d[k:]+d[:k] for k in range(L))
    res=[d for d in product(D,repeat=L) if len(domination_profile(d))>=3]
    return sorted({rot(d) for d in res})

def make_cert(d):
    full,v,ev=solve(d,EXCEPTIONAL)
    if not full.success: return None
    for k in (0,1,2):
        for S in combinations(EXCEPTIONAL,k):
            r,v2,ev2=solve(d,S)
            if not (r.success and abs(r.fun-full.fun)<1e-7): continue
            for den in (10**3,10**4,10**6,10**9):
                rat=lambda x:F(float(x)).limit_denominator(den)
                prim=[(p,m,rat(x)) for (p,m,kk),x in zip(v,full.x) if rat(x)>0]
                w={e:rat(-g) for e,g in zip(ev,r.ineqlin.marginals[:len(ev)])}
                lam={p:rat(-g) for p,g in zip(S,r.ineqlin.marginals[len(ev):]) if rat(-g)>0}
                cert={"objective":str(sum(q for *_,q in prim)),
                      "primal":[{"p":p,"mask":[key(x) for x in sorted(m)],"value":str(q)} for p,m,q in prim],
                      "dual":{"weights":{key(e):str(x) for e,x in w.items() if x>0},
                              "penalties":{str(p):str(x) for p,x in lam.items()}}}
                try:
                    verify_optimality_certificate(d,cert,max_support=2); return cert
                except AssertionError: pass
    raise RuntimeError("no certificate for "+str(d))

FARKAS={
 "111111":({(2,7):"1",(3,7):"2",(4,7):"2",(5,7):"1"},{11:"3",37:"2"}),
 "191919":({(0,7):"1",(2,7):"1",(4,7):"1"},{13:"1",37:"1"}),
 "777777":({**{(i,1):"5/4" for i in range(6)},**{(i,9):"3/4" for i in range(5)}},{7:"2",11:"15/4",13:"2",37:"5/2"}),
 "999999":({(2,3):"1",(3,3):"2",(4,3):"2",(5,3):"1"},{11:"3",37:"2"}),
}
if __name__=="__main__":

    out={"optimality":{},"infeasibility":{}}
    for d in residual_reps():
        w="".join(map(str,d))
        if w in FARKAS:
            a,b=FARKAS[w]
            out["infeasibility"][w]={"alpha":{key(e):x for e,x in a.items()},"beta":{str(p):x for p,x in b.items()}}
        else:
            out["optimality"][w]=make_cert(d)
    json.dump(out,open("certificates.json","w"),indent=1)
    print(len(out["optimality"]),len(out["infeasibility"]))
