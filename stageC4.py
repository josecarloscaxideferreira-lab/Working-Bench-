import json, math
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build
R=json.load(open("stageC3_records.json")); pk=lambda s:tuple(map(int,s.split(":"))); lab=lambda e:f"{e[0]}:{e[1]}"

def feasible(v,need,allowed,forced,N):
    """exists <=N masks from allowed, <=1 per exceptional prime, forced events covered <=1x, all of `need` covered?"""
    idx=sorted(allowed)
    def cov(ch,e): return sum(1 for j in ch if e in v[j][1])
    def rec(ch,exc):
        unc=[e for e in need if cov(ch,e)==0]
        if not unc: return True
        if len(ch)>=N: return False
        cand={}
        for e in unc:
            cand[e]=[j for j in idx if e in v[j][1] and j not in ch and not (v[j][2]=='e' and v[j][0] in exc)
                     and all(not(x in forced and cov(ch,x)>=1) for x in v[j][1])]
        e=min(unc,key=lambda x:len(cand[x]))
        return any(rec(ch+[j],exc|({v[j][0]} if v[j][2]=='e' else set())) for j in cand[e])
    return rec([],set())

def core(v,ev,allowed,forced,N):
    C=list(ev)
    assert not feasible(v,C,allowed,forced,N)
    for e in list(C):
        T=[x for x in C if x!=e]
        if not feasible(v,T,allowed,forced,N): C=T
    return C

for w in ["113113","119119","173173","179179","799799"]:
    r=R[w]; d=tuple(map(int,w)); ev=event_list(d); v=build(d); nm=len(v); q=F(r["q_lp"])
    Ds=[]
    for X in r["dual_certificates"]:
        wv={e:F(0) for e in ev}; lam={p:F(0) for p in EXCEPTIONAL}
        for k,x in X["w"].items(): wv[pk(k)]=F(x)
        for k,x in X["lam"].items(): lam[int(k)]=F(x)
        Ds.append((wv,lam))
    sl=lambda j,D:1+(D[1][v[j][0]] if v[j][2]=='e' else 0)-sum(D[0][e] for e in v[j][1])
    N=math.ceil(q); b=N-q
    al={j for j in range(nm) if all(sl(j,D)<=b for D in Ds)}; fo={e for e in ev if any(D[0][e]>b for D in Ds)}
    C=core(v,ev,al,fo,N)
    print(f"\n=== {w}: q_LP={q}, test N={N} (budget {b}), q_DP={r['q_dp']} ===")
    print(f"allowed masks {len(al)}/{nm}, events forced exact-once {len(fo)}/18")
    print("minimal infeasible core (events that cannot all be covered):",[lab(e) for e in C],f"({len(C)} events)")
    cm=[j for j in sorted(al) if set(v[j][1])&set(C)]
    for j in cm:
        p,m,k=v[j]; print(f"   {'EXC' if k=='e' else 'ord'} p={p:<5} size {len(m)}  events in core: {[lab(e) for e in sorted(m) if e in C]}  other: {[lab(e) for e in sorted(m) if e not in C]}")
    wit=r["witnesses"]["q_dp"]
    print("optimal integer cover (q_DP witness):",[(v[j][0],v[j][2]) for j in wit])
    print("  uses non-usable masks:",[(v[j][0],v[j][2]) for j in wit if j not in set(r["usable_masks"])],"| doubly-covered events:",[lab(e) for e in ev if sum(1 for j in wit if e in v[j][1])>1])
