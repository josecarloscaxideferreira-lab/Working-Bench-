import json, math, time, io, contextlib, sys, os
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
import cg_search as cs
from audit_masks import *
c=cs.c; key=lambda e:f"{e[0]}:{e[1]}"
def rat_vec(x,den_list=(10**2,10**3,10**4,10**6)):
    for den in den_list: yield [F(float(t)).limit_denominator(den) for t in x]
def build_cert(w,N):
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf): out=cs.run(w,N=N,maxcuts=14,tlim=30)
    Nn,v,ev,T,Fo,rows,rhs,desc,cuts,r=out
    if r.status!=0 or r.fun<=N+1e-7: return None
    G=[[F(int(a)) for a in row] for row in rows]; g=[F(int(b)) for b in rhs]; m=len(T)
    y=-np.array(r.ineqlin.marginals)           # dual of  -Gx <= -g
    for yy in rat_vec(y):
        if any(t<0 for t in yy): continue
        if all(sum(yy[i]*G[i][j] for i in range(len(G)))<=1 for j in range(m)) and sum(yy[i]*g[i] for i in range(len(G)))>N:
            DL=cs.LAST_DUALS
            def dd(d):
                kind,x=d
                return [kind, key(x) if kind in ("eq+","eq-","cov") else x]
            return {"N":N,"q_lp":c[w]["q_lp"],"duals":[{"w":{key(e):str(t) for e,t in W.items()},"lam":{str(p):str(t) for p,t in LAM.items()}} for W,LAM in DL],
                    "cuts":[{"rows":[dd(d) for d in cu["rows"]],"s":cu["s"],"rhs":cu["rhs"]} for cu in cuts],
                    "final_dual":[[dd(desc[i]),str(yy[i])] for i in range(len(yy)) if yy[i]!=0],"bound":str(sum(yy[i]*g[i] for i in range(len(G))))}
    return None
if __name__=="__main__":
    classes=[w for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]>math.ceil(F(r["q_lp"]))]
    classes=[w for w in classes if w not in ("1197911979","1173333997")]
    res=json.load(open("cg_certs2.json")) if os.path.exists("cg_certs2.json") else {}
    t0=time.time()
    for w in sorted(classes):
        if w in res or time.time()-t0>240: continue
        N=math.ceil(F(c[w]["q_lp"]))
        try: cert=build_cert(w,N)
        except Exception as ex: cert=None; print(w,"error",str(ex)[:60])
        res[w]=cert if cert else {"failed":True}
        json.dump(res,open("cg_certs2.json","w"))
    print("built",sum(1 for v in res.values() if "failed" not in v),"certificates;",sum(1 for v in res.values() if "failed" in v),"failed; of",len(classes))
