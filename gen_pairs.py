"""Exact audit of minimum dual support for every class with s_min=2.
For every S subset of P_exc with |S|<=2 (16 subsets, ALL five exceptional primes, not just 'eligible' ones):
  either an exact dual with penalties supported in S attaining q_LP   ('attains'),
  or an exact primal feasible for the S-restricted LP with value < q_LP ('below')."""
import json
from fractions import Fraction as F
from itertools import combinations
import numpy as np
from scipy.optimize import linprog
from audit_masks import *
from stageC_lib import build, check_dual, check_primal
from gen_certs import solve
census=json.load(open("gap_census.json")); arch=json.load(open("all_certificates.json"))["optimality"]
key=lambda e:f"{e[0]}:{e[1]}"

def restricted_primal_ok(v,ev,S,y,q):
    if any(t<0 for t in y): return False
    for e in ev:
        if sum(y[j] for j,(p,m,k) in enumerate(v) if e in m)<1: return False
    for p in S:
        if sum(y[j] for j,(pp,m,k) in enumerate(v) if pp==p and k=='e')>1: return False
    return sum(y)<q

def audit(w):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); q=F(arch[w]["objective"]); out={}
    for k in (0,1,2):
        for S in combinations(EXCEPTIONAL,k):
            r,_,_=solve(d,S); done=None
            for den in (10**3,10**4,10**6,10**9):
                rat=lambda x:F(float(x)).limit_denominator(den)
                if abs(r.fun-float(q))<1e-7:      # candidate 'attains': build exact dual supported in S
                    wv={e:rat(-g) for e,g in zip(ev,r.ineqlin.marginals[:len(ev)])}
                    lam={p:F(0) for p in EXCEPTIONAL}
                    for p,g in zip(S,r.ineqlin.marginals[len(ev):]): lam[p]=rat(-g)
                    if check_dual(v,ev,q,wv,lam):
                        done={"type":"attains","w":{key(e):str(x) for e,x in wv.items() if x},"lam":{str(p):str(x) for p,x in lam.items() if x}}; break
                else:                              # 'below': exact restricted primal with value < q (scale to restore coverage)
                    y=[rat(x) for x in r.x]
                    cov=min(sum(y[j] for j,(p,m,kk) in enumerate(v) if e in m) for e in ev)
                    if cov>0:
                        y=[t/cov for t in y] if cov<1 else y
                        if restricted_primal_ok(v,ev,S,y,q):
                            done={"type":"below","primal":[str(t) for t in y],"value":str(sum(y))}; break
            assert done,(w,S)
            out[",".join(map(str,S)) or "empty"]=done
    return out

if __name__=="__main__":
    two=sorted(w for w,r in census.items() if r["s_min"]==2)
    print(len(two),"classes with s_min=2")
    store={}
    for w in two:
        o=audit(w); store[w]=o
        att=[S for S,c in o.items() if c["type"]=="attains"]
        singles=[S for S in o if S!="empty" and "," not in S]
        assert all(o[S]["type"]=="below" for S in ["empty"]+singles)
        print(w,"q_LP",arch[w]["objective"],"q_DP",census[w]["q_dp"],"| every singleton & empty support strictly below q_LP: True | attaining pairs:",att)
    json.dump(store,open("pair_certificates.json","w"))
