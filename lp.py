import pickle
from fractions import Fraction as F
from itertools import combinations
import numpy as np
from scipy.optimize import linprog
from audit_masks import *

profiles = pickle.load(open("profiles.pkl","rb"))
res = [d for d,p in profiles.items() if len(p)>=3]
def rot(d): return min(d[k:]+d[:k] for k in range(L))
reps = sorted({rot(d) for d in res})
print(len(res), len(reps)); print(["".join(map(str,r)) for r in reps])
# is the residual set closed under rotation?
print("closed under rotation:", all(rot(d) in {rot(x) for x in res} and all(d[k:]+d[:k] in res for k in range(L)) for d in res))

def build(d):
    o,e = generate_masks(d)
    vars_=[(p,m,'o') for p,m in o.items()]+[(p,m,'e') for p,ms in e.items() for m in ms]
    return vars_

def solve(d, support):
    v = build(d); ev = event_list(d)
    A=[[-1.0 if x in m else 0.0 for p,m,k in v] for x in ev]; b=[-1.0]*len(ev)
    for p in support:
        A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); b.append(1.0)
    return linprog(np.ones(len(v)),A_ub=np.array(A),b_ub=np.array(b),bounds=(0,None),method="highs"), v, ev

def rat(x): return F(float(x)).limit_denominator(10**6)

def exact_check(d, support, r, v, ev):
    # primal: full LP feasibility with all 5 capacities; dual with penalties on support
    prim = {}
    for (p,m,k),x in zip(v,r.x):
        q=rat(x)
        if q>0: prim[(p,m,k)]=q
    for e in ev:
        if sum(q for (p,m,k),q in prim.items() if e in m)<1: return None
    for p in EXCEPTIONAL:
        if sum(q for (pp,m,k),q in prim.items() if pp==p and k=='e')>1: return None
    w={e:rat(-mg) for e,mg in zip(ev,r.ineqlin.marginals[:len(ev)])}
    lam={p:rat(-mg) for p,mg in zip(sorted(support),r.ineqlin.marginals[len(ev):])}
    for p in EXCEPTIONAL: lam.setdefault(p,F(0))
    if any(x<0 for x in w.values()) or any(x<0 for x in lam.values()): return None
    for p,m,k in v:
        lhs=sum(w[e] for e in m)-(lam[p] if k=='e' else 0)
        if lhs>1: return None
    po=sum(prim.values()); do=sum(w.values())-sum(lam.values())
    if po!=do: return None
    return po, tuple(p for p in EXCEPTIONAL if lam[p]>0)

if __name__!="__main__": raise SystemExit
out={}
for d in reps:
    w="".join(map(str,d))
    full,v,ev = solve(d,EXCEPTIONAL)
    if not full.success:
        out[w]=("LP-infeasible",full.status); continue
    best=None
    for k in (0,1,2):
        for S in combinations(EXCEPTIONAL,k):
            r,v2,ev2=solve(d,S)
            if r.success and abs(r.fun-full.fun)<1e-7:
                c=exact_check(d,S,r,v2,ev2)
                if c: best=(S,c); break
        if best: break
    out[w]=(str(rat(full.fun)),best)
    print(w,out[w],flush=True)
pickle.dump(out,open("lpout.pkl","wb"))
