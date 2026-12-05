import json, math
from fractions import Fraction as F
from itertools import product
from audit_masks import *
from stageC_lib import build
R=json.load(open("stageC3_records.json")); pk=lambda s:tuple(map(int,s.split(":"))); lab=lambda e:f"{e[0]}:{e[1]}"
def data(w,N):
    r=R[w]; d=tuple(map(int,w)); ev=event_list(d); v=build(d); nm=len(v); q=F(r["q_lp"])
    Ds=[]
    for X in r["dual_certificates"]:
        wv={e:F(0) for e in ev}; lam={p:F(0) for p in EXCEPTIONAL}
        for k,x in X["w"].items(): wv[pk(k)]=F(x)
        for k,x in X["lam"].items(): lam[int(k)]=F(x)
        Ds.append((wv,lam))
    sl=lambda j,D:1+(D[1][v[j][0]] if v[j][2]=='e' else 0)-sum(D[0][e] for e in v[j][1])
    b=N-q
    al=sorted(j for j in range(nm) if all(sl(j,D)<=b for D in Ds)); fo={e for e in ev if any(D[0][e]>b for D in Ds)}
    return d,ev,v,al,fo,b
def emax(v,al,fo,ev,N):
    """max extra size  sum(|M|-2)^+  over families of <=N allowed masks, forced events covered <=1x, capacity <=1 per exc prime"""
    best=[-1,None]
    def rec(i,ch,exc,cov,extra):
        if extra+sum(max(len(v[j][1])-2,0) for j in al[i:])<=best[0] and False: pass
        if i==len(al):
            if extra>best[0]: best[0]=extra; best[1]=list(ch)
            return
        rec(i+1,ch,exc,cov,extra)
        j=al[i]; p,m,k=v[j]
        if len(ch)<N and not(k=='e' and p in exc) and all(not(e in fo and cov.get(e,0)>=1) for e in m):
            c2=dict(cov)
            for e in m: c2[e]=c2.get(e,0)+1
            rec(i+1,ch+[j],exc|({p} if k=='e' else set()),c2,extra+max(len(m)-2,0))
    rec(0,[],set(),{},0); return best
for w,N in [("193193",7),("177177",8),("379379",7),("379379",8)]:
    d,ev,v,al,fo,b=data(w,N)
    print(f"\n=== {w} N={N} budget {b}: allowed {len(al)} masks, forced {len(fo)}/18 events")
    sizes=sorted((len(v[j][1]),v[j][0],'E' if v[j][2]=='e' else 'o') for j in al)
    print("sizes (size,prime,kind):",sizes[::-1])
    eb=emax(v,al,fo,ev,N); print("max total extra size sum(|M|-2)^+ over feasible <=N-families:",eb[0])
    if len(fo)==18 and b==0: print("  exact cover: sum|M|=18 needs 2N+extra>=18 ; N=",N,"gives 2N+extra_max=",2*N+eb[0])
