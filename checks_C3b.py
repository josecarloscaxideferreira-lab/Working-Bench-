import json, math, sys, itertools
from fractions import Fraction as F
from itertools import product
from audit_masks import *
from stageC_lib import build, check_dual, check_primal, derive
R=json.load(open("stageC3_records.json")); pk=lambda s:tuple(map(int,s.split(":")))

# ---------- A. rotation equivariance on ALL 4096 words and all 6 rotations ----------
def system(d):
    o,e=generate_masks(d)
    return ({p:frozenset(m) for p,m in o.items()}, {p:frozenset(frozenset(m) for m in ms) for p,ms in e.items()})
cache={d:system(d) for d in product(D,repeat=L)}
bad=0
for d in cache:
    for k in range(1,L):
        d2=d[k:]+d[:k]                       # rotate word: new stage i = old stage i+k
        sh=lambda m:frozenset(((i-k)%L,e) for i,e in m)
        o,e=cache[d]; o2,e2=cache[d2]
        oo={p:sh(m) for p,m in o.items()}
        ee={p:frozenset(sh(m) for m in ms) for p,ms in e.items()}
        if oo!=o2 or ee!=e2: bad+=1
print("A. rotation equivariance: mismatches =",bad,"of",len(cache)*(L-1),"(word,rotation) pairs")

# ---------- B. independent DFS solver (different algorithm from the bitmask DP) ----------
def dfs_min(v,ev,allowed,forced,exact,limit):
    """smallest cover size <= limit (or None) by branching on an uncovered event; no DP, no bitmasks."""
    idxs=sorted(allowed); best=[None]
    def rec(chosen,cnt,used_exc):
        if best[0] is not None and cnt>=best[0]: return
        unc=[e for e in ev if cnt_cov(chosen,e)==0]
        if not unc:
            best[0]=cnt; return
        if cnt>=limit: return
        # branch on uncovered event with fewest candidate masks
        cand={e:[j for j in idxs if e in v[j][1] and j not in chosen and ok(chosen,used_exc,j)] for e in unc}
        e=min(unc,key=lambda x:len(cand[x]))
        for j in cand[e]:
            rec(chosen+[j],cnt+1,used_exc|({v[j][0]} if v[j][2]=='e' else set()))
    def cnt_cov(chosen,e): return sum(1 for j in chosen if e in v[j][1])
    def ok(chosen,used_exc,j):
        p,m,k=v[j]
        if k=='e' and p in used_exc: return False
        if exact:
            for e in m:
                if e in forced and cnt_cov(chosen,e)>=1: return False
        return True
    rec([],0,set()); return best[0]
allbad=0
for w,r in sorted(R.items()):
    d=tuple(map(int,w)); ev=event_list(d); v=build(d); nm=len(v); q=F(r["q_lp"])
    allowed=set(r["usable_masks"]); forced={pk(k) for k in r["forced_events"]}
    qdp=dfs_min(v,ev,set(range(nm)),set(),False,12)
    te=dfs_min(v,ev,allowed,forced,True,12); tr=dfs_min(v,ev,allowed,forced,False,12)
    ok=(qdp,te,tr)==(r["q_dp"],r["tight_family_min"],r["relaxed_tight_min"])
    allbad+=(not ok)
    if not ok: print("MISMATCH",w,(qdp,te,tr),(r["q_dp"],r["tight_family_min"],r["relaxed_tight_min"]))
print("B. independent DFS agrees with DP on q_DP / tight / relaxed for all 21 classes:",allbad==0)

# ---------- C. single strictly complementary pair per class ----------
for w,r in sorted(R.items()):
    d=tuple(map(int,w)); ev=event_list(d); v=build(d); nm=len(v); q=F(r["q_lp"])
    Ds=[]
    for X in r["dual_certificates"]:
        wv={e:F(0) for e in ev}; lam={p:F(0) for p in EXCEPTIONAL}
        for k,x in X["w"].items(): wv[pk(k)]=F(x)
        for k,x in X["lam"].items(): lam[int(k)]=F(x)
        Ds.append((wv,lam))
    Ps=[[F(x) for x in y] for y in r["primal_certificates"]]
    n,m=len(Ds),len(Ps)
    wv={e:sum(D_[0][e] for D_ in Ds)/n for e in ev}; lam={p:sum(D_[1][p] for D_ in Ds)/n for p in EXCEPTIONAL}
    y=[sum(P[j] for P in Ps)/m for j in range(nm)]
    assert check_dual(v,ev,q,wv,lam) and check_primal(v,ev,q,y)          # average of optimal solutions is optimal (exact)
    for j,(p,msk,k) in enumerate(v):                                      # y_j * s_j = 0  and  y_j + s_j > 0
        s=1+(lam[p] if k=='e' else 0)-sum(wv[e] for e in msk)
        assert y[j]*s==0 and y[j]+s>0,(w,"mask",j)
    for e in ev:                                                          # w_e * (cov-1) = 0 and w_e + (cov-1) > 0
        t=sum(y[j] for j in range(nm) if e in v[j][1])-1
        assert wv[e]*t==0 and wv[e]+t>0,(w,"event",e)
    for p in EXCEPTIONAL:                                                 # lam_p * (1-cap) = 0 and lam_p + (1-cap) > 0
        t=1-sum(y[j] for j in range(nm) if v[j][0]==p and v[j][2]=='e')
        assert lam[p]*t==0 and lam[p]+t>0,(w,"prime",p)
print("C. one exact strictly complementary primal-dual pair verified for all 21 classes")
