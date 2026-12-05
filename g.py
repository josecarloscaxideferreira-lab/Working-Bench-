import numpy as np, pickle
from fractions import Fraction as F
from itertools import combinations
from scipy.optimize import linprog
from audit_masks import *
def build(d):
    o,e = generate_masks(d)
    return [(p,m,'o') for p,m in o.items()]+[(p,m,'e') for p,ms in e.items() for m in ms]
# 177177: exact LP via Fraction-based check with larger denominators and each support
def solve(d,S):
    v=build(d); ev=event_list(d)
    A=[[-1.0 if x in m else 0.0 for p,m,k in v] for x in ev]; b=[-1.0]*len(ev)
    for p in S:
        A.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); b.append(1.0)
    return linprog(np.ones(len(v)),A_ub=np.array(A),b_ub=np.array(b),bounds=(0,None),method="highs"),v,ev
d=(1,7,7,1,7,7)
full,_,_=solve(d,EXCEPTIONAL); print("full",full.fun)
for k in (1,2):
  for S in combinations(EXCEPTIONAL,k):
    r,v,ev=solve(d,S)
    if not r.success or abs(r.fun-full.fun)>1e-7: continue
    for den in (10**3,10**4,10**6,10**9):
        rat=lambda x:F(float(x)).limit_denominator(den)
        prim=[(p,m,k,rat(x)) for (p,m,k),x in zip(v,r.x) if rat(x)>0]
        w={e:rat(-g) for e,g in zip(ev,r.ineqlin.marginals[:len(ev)])}
        lam={p:rat(-g) for p,g in zip(S,r.ineqlin.marginals[len(ev):])}
        for p in EXCEPTIONAL: lam.setdefault(p,F(0))
        ok=all(sum(q for p,m,k,q in prim if e in m)>=1 for e in ev)
        ok&=all(sum(q for pp,m,k,q in prim if pp==p and k=='e')<=1 for p in EXCEPTIONAL)
        ok&=all(sum(w[e] for e in m)-(lam[p] if k=='e' else 0)<=1 for p,m,k in v)
        po=sum(q for *_,q in prim); do=sum(w.values())-sum(lam.values())
        print(S,den,ok,po,do,[p for p in EXCEPTIONAL if lam[p]>0])
print("---diag")
S=(7,11); r,v,ev=solve(d,S)
rat=lambda x:F(float(x)).limit_denominator(10**6)
prim=[(p,m,k,rat(x)) for (p,m,k),x in zip(v,r.x) if rat(x)>0]
w={e:rat(-g) for e,g in zip(ev,r.ineqlin.marginals[:len(ev)])}
lam={p:rat(-g) for p,g in zip(S,r.ineqlin.marginals[len(ev):])}
for p in EXCEPTIONAL: lam.setdefault(p,F(0))
print("cover fails",[e for e in ev if sum(q for p,m,k,q in prim if e in m)<1])
print("cap fails",[p for p in EXCEPTIONAL if sum(q for pp,m,k,q in prim if pp==p and k=='e')>1],{p:sum(q for pp,m,k,q in prim if pp==p and k=='e') for p in EXCEPTIONAL})
print("dual fails",[(p,k,sorted(m),sum(w[e] for e in m)-(lam[p] if k=='e' else 0)) for p,m,k in v if sum(w[e] for e in m)-(lam[p] if k=='e' else 0)>1])
print("neg",[x for x in list(w.values())+list(lam.values()) if x<0])
print("---pair")
fr,v,ev=solve(d,EXCEPTIONAL)
for den in (10**3,10**6):
    rat=lambda x:F(float(x)).limit_denominator(den)
    prim=[(p,m,k,rat(x)) for (p,m,k),x in zip(v,fr.x) if rat(x)>0]
    c1=all(sum(q for p,m,k,q in prim if e in m)>=1 for e in ev)
    c2=all(sum(q for pp,m,k,q in prim if pp==p and k=='e')<=1 for p in EXCEPTIONAL)
    print(den,c1,c2,sum(q for *_,q in prim))
