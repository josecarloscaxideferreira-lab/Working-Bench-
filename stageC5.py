import json, math, sys
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build
R=json.load(open("stageC3_records.json")); pk=lambda s:tuple(map(int,s.split(":"))); lab=lambda e:f"{e[0]}:{e[1]}"
INF=10**6

def feasible(v,need,allowed,forced,caps,N,trace=None):
    """cover all of `need` with <=N masks of `allowed`; forced events covered <=1x; primes in `caps` used <=1x (exceptional masks)."""
    idx=sorted(allowed)
    def cov(ch,e): return sum(1 for j in ch if e in v[j][1])
    def blocked(ch,j):
        p,m,k=v[j]
        if k=='e' and p in caps:
            for i in ch:
                if v[i][0]==p and v[i][2]=='e': return ("cap",p,i)
        for e in m:
            if e in forced:
                for i in ch:
                    if e in v[i][1]: return ("ovl",e,i)
        return None
    def rec(ch,depth):
        unc=[e for e in need if cov(ch,e)==0]
        if not unc: return True
        if len(ch)>=N:
            if trace is not None: trace.append("  "*depth+f"size limit {N} reached with {len(unc)} events uncovered")
            return False
        cand={e:[j for j in idx if e in v[j][1] and j not in ch and blocked(ch,j) is None] for e in unc}
        e=min(unc,key=lambda x:len(cand[x]))
        if trace is not None and not cand[e]:
            why=[(j,blocked(ch,j)) for j in idx if e in v[j][1] and j not in ch]
            trace.append("  "*depth+f"event {lab(e)} cannot be covered: "+"; ".join(
              (f"{v[j][0]}{'(exc)' if v[j][2]=='e' else ''} blocked by "+(f"capacity of prime {b[1]} (already using {v[b[2]][0]})" if b[0]=='cap' else f"overlap on {lab(b[1])} with {v[b[2]][0]}")) for j,b in why))
        for j in cand[e]:
            if trace is not None: trace.append("  "*depth+f"cover {lab(e)} with {v[j][0]}{'(exc)' if v[j][2]=='e' else ''} {[lab(x) for x in sorted(v[j][1])]}")
            if rec(ch+[j],depth+1): return True
        return False
    return rec([],0)

def analyse(w,N,record,show=False):
    d=tuple(map(int,w)); ev=event_list(d); v=build(d); nm=len(v); q=F(record["q_lp"])
    Ds=[]
    for X in record["dual_certificates"]:
        wv={e:F(0) for e in ev}; lam={p:F(0) for p in EXCEPTIONAL}
        for k,x in X["w"].items(): wv[pk(k)]=F(x)
        for k,x in X["lam"].items(): lam[int(k)]=F(x)
        Ds.append((wv,lam))
    sl=lambda j,D:1+(D[1][v[j][0]] if v[j][2]=='e' else 0)-sum(D[0][e] for e in v[j][1])
    b=N-q
    al={j for j in range(nm) if all(sl(j,D)<=b for D in Ds)}; fo={e for e in ev if any(D[0][e]>b for D in Ds)}
    caps=set(EXCEPTIONAL)
    assert not feasible(v,ev,al,fo,caps,N),"level is not infeasible"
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
    npure=not feasible(v,C,al,fo2,caps2,INF)            # still infeasible with no size limit?
    kind=("counting" if not npure else ("odd/overlap" if not caps2 else ("capacity" if not fo2 else "capacity+overlap")))
    if show:
        tr=[]; feasible(v,C,al,fo2,caps2,N,tr); print("\n".join(tr))
    return dict(word=w,N=N,core=[lab(e) for e in C],overlap_events=[lab(e) for e in sorted(fo2)],capacity_primes=sorted(caps2),
                N_independent=npure,kind=kind,allowed=len(al),forced=len(fo))

rows=[]
for w,r in sorted(R.items()):
    q=F(r["q_lp"]); c=math.ceil(q)
    if r["q_dp"]<=c: continue
    for N in range(c,r["certified_qdp_lower_bound"]):
        a=analyse(w,N,r); rows.append(a)
        print(f"{w} N={N}: core {a['core']}  needs overlap on {a['overlap_events']}  capacity of {a['capacity_primes']}  size-independent={a['N_independent']}  => {a['kind']}")
print("\n--- case tree for 799799 (N=8) ---")
analyse("799799",8,R["799799"],show=True)
json.dump(rows,open("stageC5_table.json","w"),indent=1)
