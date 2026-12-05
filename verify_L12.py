import itertools, signal, json, math
from audit_masks import *
from stageC_lib import build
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

c=json.load(open("census_L12_sample.json"))
inf=[w for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is None]
print("integer-infeasible (LP-feasible) classes:",inf)
for w in inf:
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nord=sum(1 for p,m,k in v if k=='o')
    groups=[[None]+[j for j,(p,m,k) in enumerate(v) if p==q and k=='e'] for q in EXCEPTIONAL]
    # exact check only meaningful when there are no ordinary masks
    if nord==0:
        found=sum(1 for combo in itertools.product(*groups) if len(set().union(*[set(v[j][1]) for j in combo if j is not None]))==len(ev))
        print(" ",w,"no ordinary masks; combinations",math.prod(len(g) for g in groups),"covers found",found)
    else: print(" ",w,"has",nord,"ordinary masks (exhaustive enumeration not applicable)")
class TO(Exception): pass
signal.signal(signal.SIGALRM,lambda s,f:(_ for _ in ()).throw(TO()))
pos=sorted([(r["q_dp"],w) for w,r in c.items() if r.get("eps") and r["eps"]>0])[:3]
for qdp,w in pos:
    d=tuple(map(int,w)); v=build(d); ev=event_list(d)
    try:
        signal.alarm(70); lo=not feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),qdp-1); hi=feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),qdp); signal.alarm(0)
        print(w,"q_LP",c[w]["q_lp"],"q_DP(MILP)",qdp,"| DFS: no cover <=",qdp-1,":",lo,"| cover <=",qdp,"exists:",hi,flush=True)
    except TO: print(w,"DFS timed out",flush=True)
