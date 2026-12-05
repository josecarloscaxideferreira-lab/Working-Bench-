import json, math
from fractions import Fraction as F
from collections import Counter
from audit_masks import *
c=json.load(open("gap_census.json"))
rows=[]
for w,r in c.items():
    d=tuple(map(int,w)); q=F(r["q_lp"]); eps=r["q_dp"]-math.ceil(q); s=r["s_min"]
    if s==0: continue
    ordm,exc=generate_masks(d); nd=domination_profile(d); ev=event_list(d)
    allm=[("o",p,m) for p,m in ordm.items()]+[("e",p,m) for p,ms in exc.items() for m in ms]
    deg={e:sum(1 for k,p,m in allm if e in m) for e in ev}
    act=[p for p in EXCEPTIONAL if exc[p]]
    maxexc=max((len(m) for p in act for m in exc[p]),default=0)
    big=sum(1 for p in act for m in exc[p] if len(m)>=3)
    rows.append(dict(w=w,eps=eps,s=s,q=q,nd=len(nd),act=len(act),maxexc=maxexc,nexc=sum(len(exc[p]) for p in act),big=big,
                     mind=min(deg.values()),nuniq=sum(1 for v in deg.values() if v==1),nord=len(ordm),
                     frac=int(q.denominator>1),p3=int(w[:3]==w[3:])))
pos=[r for r in rows if r["eps"]>0]; neg=[r for r in rows if r["eps"]==0]
print(len(rows),"classes with s_min>=1 at L=6:",len(pos),"with eps>0,",len(neg),"with eps=0")
for f in ["s","nd","act","maxexc","nexc","big","mind","nuniq","nord","frac","p3"]:
    P=sorted(Counter(r[f] for r in pos).items()); N=Counter(r[f] for r in neg)
    print(f"{f:7} eps>0: {dict(P)} | eps=0: {dict(sorted(N.items()))}")
# perfect single-feature thresholds?
for f in ["s","nd","act","maxexc","nexc","big","mind","nuniq","nord"]:
    lo=min(r[f] for r in pos); hi=max(r[f] for r in pos)
    inside=[r for r in neg if lo<=r[f]<=hi]
    print(f"feature {f}: eps>0 range [{lo},{hi}] ; eps=0 classes inside that range: {len(inside)}")
json.dump(rows,open("eps_features.json","w"),default=str)
