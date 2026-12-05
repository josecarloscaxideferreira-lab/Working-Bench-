"""Certificate for EVERY word in D^6. Writes all_certificates.json (verified exactly in-process)."""
import json, sys
from fractions import Fraction as F
from itertools import combinations, product
from multiprocessing import Pool
import numpy as np
from scipy.optimize import linprog
from audit_masks import *
from verify_lib import verify_optimality_certificate, verify_farkas_certificate
from gen_certs import build, solve, key

def farkas(d):
    v=build(d); ev=event_list(d); ne=len(ev); idx={e:i for i,e in enumerate(ev)}
    # vars: alpha (18), beta (5); maximize sum alpha - sum beta ; 0<=alpha<=1
    rows=[];rhs=[]
    for p,m,k in v:
        r=[0.0]*(ne+5)
        for e in m: r[idx[e]]=1.0
        if k=='e': r[ne+EXCEPTIONAL.index(p)]=-1.0
        rows.append(r); rhs.append(0.0)
    c=[-1.0]*ne+[1.0]*5
    res=linprog(c,A_ub=np.array(rows),b_ub=np.array(rhs),bounds=[(0,1)]*ne+[(0,None)]*5,method="highs")
    if not res.success or -res.fun<1e-9: return None
    for den in (10**3,10**4,10**6,10**9):
        rat=lambda x:F(float(x)).limit_denominator(den)
        cert={"alpha":{key(e):str(rat(x)) for e,x in zip(ev,res.x[:ne]) if rat(x)>0},
              "beta":{str(p):str(rat(x)) for p,x in zip(EXCEPTIONAL,res.x[ne:]) if rat(x)>0}}
        try: verify_farkas_certificate(d,cert); return cert
        except AssertionError: pass
    return None

def optim(d):
    full,v,ev=solve(d,EXCEPTIONAL)
    for k in range(0,6):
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
                  "dual":{"weights":{key(e):str(x) for e,x in w.items() if x>0},"penalties":{str(p):str(x) for p,x in lam.items()}}}
                try: verify_optimality_certificate(d,cert,max_support=5); return cert,len(lam)
                except AssertionError: pass
    return None,None

def work(d):
    w="".join(map(str,d))
    full,_,_=solve(d,EXCEPTIONAL)
    if full.success:
        c,s=optim(d)
        return w,("opt",c,s)
    return w,("inf",farkas(d),None)

if __name__=="__main__":
    words=list(product(D,repeat=L))
    with Pool() as pool: out=pool.map(work,words,chunksize=16)
    res={"optimality":{},"infeasibility":{}}; bad=[]; sup={}
    for w,(t,c,s) in out:
        if c is None: bad.append(w); continue
        if t=="opt": res["optimality"][w]=c; sup[s]=sup.get(s,0)+1
        else: res["infeasibility"][w]=c
    json.dump(res,open("all_certificates.json","w"))
    print("optimality",len(res["optimality"]),"infeasible",len(res["infeasibility"]),"failed",len(bad),bad[:10])
    print("minimal-found support sizes",dict(sorted(sup.items())))
