import json, math, sys
from fractions import Fraction as F
from itertools import product
import numpy as np, sympy
from scipy.optimize import linprog
from stageC_lib import *
arch=json.load(open("all_certificates.json"))["optimality"]
BIG=60
def rats(x):
    for den in (10**2,10**3,10**4,10**6): yield [F(float(t)).limit_denominator(den) for t in x]
mk=lambda e:f"{e[0]}:{e[1]}"

def collect(w):
    d=tuple(map(int,w)); ev=event_list(d); v=build(d); ne=len(ev); nm=len(v); nv=ne+5
    q=F(arch[w]["objective"]); qf=float(q)
    rows=[]
    for p,m,k in v:
        r=[0.0]*nv
        for e in m: r[ev.index(e)]=1.0
        if k=='e': r[ne+EXCEPTIONAL.index(p)]=-1.0
        rows.append(r)
    A_eq=[[1.0]*ne+[-1.0]*5]; duals={}; fails=0
    objs=[rows[j] for j in range(nm)]+[[-1.0 if t==i else 0.0 for t in range(nv)] for i in range(nv)]
    for c in objs:
        r=linprog(c,A_ub=rows,b_ub=[1.0]*nm,A_eq=A_eq,b_eq=[qf],bounds=[(0,BIG)]*nv,method="highs")
        ok=False
        if r.success:
            for xr in rats(r.x):
                wv={e:xr[i] for i,e in enumerate(ev)}; lam={p:xr[ne+j] for j,p in enumerate(EXCEPTIONAL)}
                if check_dual(v,ev,q,wv,lam): duals[tuple(xr)]=(wv,lam); ok=True; break
        fails+=(not ok)
    Aub=[[-1.0 if e in m else 0.0 for p,m,k in v] for e in ev]+[[1.0 if (pp==p and k=='e') else 0.0 for pp,m,k in v] for p in EXCEPTIONAL]
    bub=[-1.0]*ne+[1.0]*5; prim={}
    pobj=[[-1.0 if t==j else 0.0 for t in range(nm)] for j in range(nm)]
    pobj+=[[-1.0 if e in v[j][1] else 0.0 for j in range(nm)] for e in ev]
    pobj+=[[1.0 if (v[j][0]==p and v[j][2]=='e') else 0.0 for j in range(nm)] for p in EXCEPTIONAL]
    for c in pobj:
        r=linprog(c,A_ub=Aub,b_ub=bub,A_eq=[[1.0]*nm],b_eq=[qf],bounds=[(0,BIG)]*nm,method="highs")
        ok=False
        if r.success:
            for yr in rats(r.x):
                if check_primal(v,ev,q,yr): prim[tuple(yr)]=yr; ok=True; break
        fails+=(not ok)
    return d,ev,v,q,list(duals.values()),list(prim.values()),fails

def classify(v,ev,q,D,P):
    nm=len(v)
    cov=lambda y,e:sum(y[j] for j in range(nm) if e in v[j][1])
    cap=lambda y,p:sum(y[j] for j in range(nm) if v[j][0]==p and v[j][2]=='e')
    sl=lambda j,Dl:1+(Dl[1][v[j][0]] if v[j][2]=='e' else 0)-sum(Dl[0][e] for e in v[j][1])
    excl=[j for j in range(nm) if any(sl(j,Dl)>0 for Dl in D)]
    tight=[j for j in range(nm) if any(y[j]>0 for y in P)]       # certified: slack 0 in EVERY optimal dual
    forced=[i for i,e in enumerate(ev) if any(Dl[0][e]>0 for Dl in D)]
    nonforced=[i for i,e in enumerate(ev) if any(cov(y,e)>1 for y in P)]
    pen=[p for p in EXCEPTIONAL if any(Dl[1][p]>0 for Dl in D)]
    nopen=[p for p in EXCEPTIONAL if any(cap(y,p)<1 for y in P)]
    return excl,tight,forced,nonforced,pen,nopen

def rankcert(rows,n):
    M=sympy.Matrix([[sympy.Rational(x.numerator,x.denominator) for x in r] for r in rows])
    r,idx=rank_info(rows,n)
    ns=[[F(int(t.p),int(t.q)) for t in z] for z in M.nullspace()]
    return {"basis_rows":idx,"null_basis":[[str(x) for x in z] for z in ns]}

def record(w):
    d,ev,v,q,D,P,fails=collect(w); nm=len(v); ne=len(ev); nv=ne+5
    excl,tight,forced,nonforced,pen,nopen=classify(v,ev,q,D,P)
    complete=(set(excl)|set(tight)==set(range(nm)) and set(forced)|set(nonforced)==set(range(ne))
              and set(pen)|set(nopen)==set(EXCEPTIONAL) and not set(excl)&set(tight)
              and not set(forced)&set(nonforced) and not set(pen)&set(nopen))
    # dual-face equality rows: objective, tight masks, zero events, zero lambdas
    one=lambda i,n:[F(1 if t==i else 0) for t in range(n)]
    drows=[[F(1)]*ne+[F(-1)]*5]
    for j in tight:
        r=[F(0)]*nv
        for e in v[j][1]: r[ev.index(e)]=F(1)
        if v[j][2]=='e': r[ne+EXCEPTIONAL.index(v[j][0])]=F(-1)
        drows.append(r)
    for i in nonforced: drows.append(one(i,nv))
    for p in nopen: drows.append(one(ne+EXCEPTIONAL.index(p),nv))
    prows=[[F(1)]*nm]+[one(j,nm) for j in excl]
    for i in forced: prows.append([F(1 if ev[i] in v[j][1] else 0) for j in range(nm)])
    for p in pen: prows.append([F(1 if (v[j][0]==p and v[j][2]=='e') else 0) for j in range(nm)])
    dc=rankcert(drows,nv); pc=rankcert(prows,nm)
    allowed=set(tight) if complete else set(range(nm))-set(excl)
    fset={ev[i] for i in forced}
    qdp,wq=min_cover_w(v,ev,set(range(nm)),set(),False)
    te,wt=min_cover_w(v,ev,allowed,fset,True)
    tr,wr=min_cover_w(v,ev,allowed,fset,False)
    N=math.ceil(q); trace=[]
    while True:
        b=N-q
        sl=lambda j,Dl:1+(Dl[1][v[j][0]] if v[j][2]=='e' else 0)-sum(Dl[0][e] for e in v[j][1])
        al={j for j in range(nm) if all(sl(j,Dl)<=b for Dl in D)}
        fo={e for e in ev if any(Dl[0][e]>b for Dl in D)}
        m=min_cover(v,ev,al,fo,True); trace.append([N,m])
        if m is not None and m<=N: break
        N+=1
    names=[{"p":p,"kind":k,"mask":[mk(e) for e in sorted(m)]} for p,m,k in v]
    return {"word":w,"q_lp":str(q),"ceil_q_lp":math.ceil(q),"q_dp":qdp,"gap":str(qdp-q),
      "masks":names,
      "dual_certificates":[{"w":{mk(e):str(x) for e,x in wv.items() if x},"lam":{str(p):str(x) for p,x in lam.items() if x}} for wv,lam in D],
      "primal_certificates":[[str(x) for x in y] for y in P],
      "complete_by_strict_complementarity":complete,
      "usable_masks":tight,"excluded_masks":excl,"forced_events":[mk(ev[i]) for i in forced],"nonforced_events":[mk(ev[i]) for i in nonforced],
      "positive_penalty_primes_possible":pen,"penalty_zero_primes":nopen,
      "tight_family_min":te,"relaxed_tight_min":tr,
      "witnesses":{"q_dp":wq,"tight_family":wt,"relaxed_tight":wr},
      "dual_face_dim":len(drows[0])-rank_info(drows,nv)[0],"primal_face_dim":nm-rank_info(prows,nm)[0],
      "rank_certificates":{"dual":dc,"primal":pc},
      "budget_trace":trace,"certified_qdp_lower_bound":N,"lp_cert_failures":fails}

if __name__=="__main__":
    rot=lambda s:min(s[k:]+s[:k] for k in range(6))
    words=sorted({rot("".join(map(str,b+b))) for b in product((1,3,7,9),repeat=3)}&set(arch))
    out={}
    for w in words:
        out[w]=record(w); r=out[w]
        print(w,"complete",r["complete_by_strict_complementarity"],"dims",r["dual_face_dim"],r["primal_face_dim"],"qdp",r["q_dp"],"LB",r["certified_qdp_lower_bound"],"fails",r["lp_cert_failures"],flush=True)
    json.dump(out,open("stageC3_records.json","w"))
