"""Obstruction cores for beyond-ceiling classes at any L (budget test with exact duals; branching search, no bitmask DP)."""
import json, math, sys, time, signal
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from audit_masks import *
from stageC_lib import build, check_dual
INF=10**6; BIG=60
def rats(x):
    for den in (10**2,10**3,10**4,10**6): yield [F(float(t)).limit_denominator(den) for t in x]
def collect_duals(v,ev,q):
    ne=len(ev); nm=len(v); nv=ne+len(EXCEPTIONAL); qf=float(q)
    rows=[]
    for p,m,k in v:
        r=[0.0]*nv
        for e in m: r[ev.index(e)]=1.0
        if k=='e': r[ne+EXCEPTIONAL.index(p)]=-1.0
        rows.append(r)
    duals={}
    objs=[rows[j] for j in range(nm)]+[[-1.0 if t==i else 0.0 for t in range(nv)] for i in range(nv)]
    for c in objs:
        r=linprog(c,A_ub=rows,b_ub=[1.0]*nm,A_eq=[[1.0]*ne+[-1.0]*len(EXCEPTIONAL)],b_eq=[qf],bounds=[(0,BIG)]*nv,method="highs")
        if not r.success: continue
        for xr in rats(r.x):
            wv={e:xr[i] for i,e in enumerate(ev)}; lam={p:xr[ne+j] for j,p in enumerate(EXCEPTIONAL)}
            if check_dual(v,ev,q,wv,lam): duals[tuple(xr)]=(wv,lam); break
    return list(duals.values())
def feasible(v,need,allowed,forced,caps,N):
    idx=sorted(allowed)
    def cov(ch,e): return sum(1 for j in ch if e in v[j][1])
    def blocked(ch,j):
        p,m,k=v[j]
        if k=='e' and p in caps and any(v[i][0]==p and v[i][2]=='e' for i in ch): return True
        return any(e in forced and any(e in v[i][1] for i in ch) for e in m)
    def rec(ch):
        unc=[e for e in need if cov(ch,e)==0]
        if not unc: return True
        if len(ch)>=N: return False
        cand={e:[j for j in idx if e in v[j][1] and j not in ch and not blocked(ch,j)] for e in unc}
        e=min(unc,key=lambda x:len(cand[x]))
        return any(rec(ch+[j]) for j in cand[e])
    return rec([])
class TO(Exception): pass
signal.signal(signal.SIGALRM,lambda s,f:(_ for _ in ()).throw(TO()))
lab=lambda e:f"{e[0]}:{e[1]}"
def analyse(w,q,qdp,tlimit=40):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v)
    D_=collect_duals(v,ev,q)
    sl=lambda j,Dl:1+(Dl[1][v[j][0]] if v[j][2]=='e' else 0)-sum(Dl[0][e] for e in v[j][1])
    out=[]
    for N in range(math.ceil(q),qdp):
        b=N-q
        al={j for j in range(nm) if all(sl(j,Dl)<=b for Dl in D_)}; fo={e for e in ev if any(Dl[0][e]>b for Dl in D_)}
        caps=set(EXCEPTIONAL)
        signal.alarm(tlimit)
        try:
            if feasible(v,ev,al,fo,caps,N): signal.alarm(0); out.append((N,"level feasible?!")); continue
            C=list(ev)
            for e in list(C):
                T=[x for x in C if x!=e]
                if not feasible(v,T,al,fo,caps,N): C=T
            fo2=set(fo)
            for e in sorted(fo):
                if not feasible(v,C,al,fo2-{e},caps,N): fo2.discard(e)
            caps2=set(caps)
            for p in EXCEPTIONAL:
                if not feasible(v,C,al,fo2,caps2-{p},N): caps2.discard(p)
            npure=not feasible(v,C,al,fo2,caps2,INF); signal.alarm(0)
        except TO: out.append((N,"timeout")); continue
        kind="counting" if not npure else ("odd/overlap" if not caps2 else ("capacity" if not fo2 else "capacity+overlap"))
        out.append((N,dict(core=[lab(e) for e in C],overlap=[lab(e) for e in sorted(fo2)],caps=sorted(caps2),kind=kind,allowed=len(al),forced=len(fo))))
    return out
if __name__=="__main__":
    c=json.load(open(f"census_L{L}.json")); t0=time.time(); res={}
    pos=sorted([(r["q_dp"],w) for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]>math.ceil(F(r["q_lp"]))])
    todo=[w for _,w in pos][int(sys.argv[1]):int(sys.argv[2])]
    for w in todo:
        if time.time()-t0>225: break
        r=c[w]; out=analyse(w,F(r["q_lp"]),r["q_dp"]); res[w]=out
        for N,a in out:
            print(w,"q_LP",r["q_lp"],"q_DP",r["q_dp"],"s_min",r["s_min"],"N",N,"->",a if isinstance(a,str) else f"core {len(a['core'])} ev, overlap {a['overlap']}, caps {a['caps']}, {a['kind']}",flush=True)
    json.dump(res,open(f"cores_L{L}_{sys.argv[1]}_{sys.argv[2]}.json","w"),default=str)
