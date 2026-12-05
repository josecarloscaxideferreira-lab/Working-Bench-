import json, sys, numpy as np
from fractions import Fraction as F
from itertools import product
from scipy.optimize import linprog
from stageC_lib import *
arch=json.load(open("all_certificates.json"))["optimality"]
BIG=60
def rats(x):
    for den in (10**2,10**3,10**4,10**6):
        yield [F(float(t)).limit_denominator(den) for t in x]

def analyse(w):
    d=tuple(map(int,w)); ev=event_list(d); v=build(d); ne=len(ev); nm=len(v)
    q=F(arch[w]["objective"]); qf=float(q)
    # ---- dual face
    nv=ne+5
    rows=[]
    for p,m,k in v:
        r=[0.0]*nv
        for e in m: r[ev.index(e)]=1.0
        if k=='e': r[ne+EXCEPTIONAL.index(p)]=-1.0
        rows.append(r)
    A_eq=[[1.0]*ne+[-1.0]*5]; b_eq=[qf]
    duals={}
    def try_dual(x):
        for xr in rats(x):
            wv={e:xr[i] for i,e in enumerate(ev)}; lam={p:xr[ne+j] for j,p in enumerate(EXCEPTIONAL)}
            if check_dual(v,ev,q,wv,lam):
                duals[tuple(xr)]=(wv,lam); return True
        return False
    objs=[]   # (kind, index, coefficient vector to MINIMISE)
    for j,r in enumerate(rows): objs.append(("mask",j,r))
    for i in range(nv):
        c=[0.0]*nv; c[i]=-1.0; objs.append(("var",i,c))
    cert_fail=0
    for kind,i,c in objs:
        r=linprog(c,A_ub=rows,b_ub=[1.0]*nm,A_eq=A_eq,b_eq=b_eq,bounds=[(0,BIG)]*nv,method="highs")
        if not r.success: cert_fail+=1; continue
        if not try_dual(r.x): cert_fail+=1
    D=list(duals.values())
    excl,forced=derive(v,ev,D)
    # dual-face constraint rows & which are certified positive-slack
    cert_pos=[False]*(nm+nv)
    for wv,lam in D:
        x=[wv[e] for e in ev]+[lam[p] for p in EXCEPTIONAL]
        for j,(p,m,k) in enumerate(v):
            if 1+(lam[p] if k=='e' else 0)-sum(wv[e] for e in m)>0: cert_pos[j]=True
        for i in range(nv):
            if x[i]>0: cert_pos[nm+i]=True
    allrows=[ [F(t) for t in r] for r in rows]+[[F(1 if t==i else 0) for t in range(nv)] for i in range(nv)]
    impl=[allrows[i] for i in range(nm+nv) if not cert_pos[i]]
    obj_row=[F(1)]*ne+[F(-1)]*5
    dim_dual=nv-exact_rank([obj_row]+impl)
    # ---- primal face
    prim={}
    Aub=[[-1.0 if e in m else 0.0 for p,m,k in v] for e in ev]; bub=[-1.0]*ne
    for p in EXCEPTIONAL:
        Aub.append([1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v]); bub.append(1.0)
    Aeq=[[1.0]*nm]
    pobjs=[]
    for j in range(nm):
        c=[0.0]*nm; c[j]=-1.0; pobjs.append(("y",j,c))
    for i,e in enumerate(ev):
        pobjs.append(("cov",i,[-1.0 if e in v[j][1] else 0.0 for j in range(nm)]))
    for jj,p in enumerate(EXCEPTIONAL):
        pobjs.append(("cap",jj,[1.0 if (v[j][0]==p and v[j][2]=='e') else 0.0 for j in range(nm)]))
    for kind,i,c in pobjs:
        r=linprog(c,A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=[qf],bounds=[(0,BIG)]*nm,method="highs")
        if not r.success: cert_fail+=1; continue
        ok=False
        for yr in rats(r.x):
            if check_primal(v,ev,q,yr): prim[tuple(yr)]=yr; ok=True; break
        if not ok: cert_fail+=1
    P=list(prim.values())
    ppos=[False]*(nm+ne+5)
    for y in P:
        for j in range(nm):
            if y[j]>0: ppos[j]=True
        for i,e in enumerate(ev):
            if sum(y[j] for j in range(nm) if e in v[j][1])>1: ppos[nm+i]=True
        for jj,p in enumerate(EXCEPTIONAL):
            if sum(y[j] for j in range(nm) if v[j][0]==p and v[j][2]=='e')<1: ppos[nm+ne+jj]=True
    prows=[[F(1 if t==j else 0) for t in range(nm)] for j in range(nm)]
    prows+= [[F(1 if e in v[j][1] else 0) for j in range(nm)] for e in ev]
    prows+= [[F(1 if (v[j][0]==p and v[j][2]=='e') else 0) for j in range(nm)] for p in EXCEPTIONAL]
    pimpl=[prows[i] for i in range(len(prows)) if not ppos[i]]
    dim_primal=nm-exact_rank([[F(1)]*nm]+pimpl)
    allowed=set(range(nm))-excl
    qdp=min_cover(v,ev,set(range(nm)),forced,False)
    tight_exact=min_cover(v,ev,allowed,forced,True)
    tight_relax=min_cover(v,ev,allowed,forced,False)
    import math
    out=dict(word=w,q=str(q),ceil=math.ceil(q),qdp=qdp,gap=str(qdp-q),n_masks=nm,n_allowed=len(allowed),n_forced=len(forced),
        tight_exact=tight_exact,tight_relax=tight_relax,dim_dual=dim_dual,dim_primal=dim_primal,
        cert_fail=cert_fail,n_duals=len(D),n_primals=len(P))
    store=dict(word=w,q=str(q),
        duals=[{"w":{f"{e[0]}:{e[1]}":str(x) for e,x in wv.items() if x},"lam":{str(p):str(x) for p,x in lam.items() if x}} for wv,lam in D],
        result=out)
    return out,store

if __name__=="__main__":
    rot=lambda s:min(s[k:]+s[:k] for k in range(6))
    words=sorted({rot("".join(map(str,b+b))) for b in product((1,3,7,9),repeat=3)}&set(arch))
    res=[];stores={}
    for w in words:
        o,s=analyse(w); res.append(o); stores[w]=s; print(o,flush=True)
    json.dump(stores,open("stageC2_certificates.json","w"))
    json.dump(res,open("stageC2_table.json","w"),indent=1)
