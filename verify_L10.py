import itertools, signal, json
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
class S5: feasible=staticmethod(feasible)
# (1) 9999999999: exact exhaustive proof that no integer cover exists
d=tuple(9 for _ in range(L)); v=build(d); ev=event_list(d)
assert not any(k=='o' for p,m,k in v), "has ordinary masks"
groups=[[None]+[j for j,(p,m,k) in enumerate(v) if p==q] for q in EXCEPTIONAL]
sizes=[len(g) for g in groups]; found=0
for combo in itertools.product(*groups):
    u=set()
    for j in combo:
        if j is not None: u|=set(v[j][1])
    if len(u)==len(ev): found+=1
print("9999999999: masks per exceptional prime",{q:len(g)-1 for q,g in zip(EXCEPTIONAL,groups)},"| combinations checked",len(list(itertools.product(*groups))) if False else __import__('math').prod(sizes),"| covers found:",found)
# (2) independent branching search: no cover with <= q_DP-1 masks for the smallest eps>0 classes
c=json.load(open("census_L10_sample.json"))
pos=sorted([(r["q_dp"],w) for w,r in c.items() if r.get("eps") and r["eps"]>0])[:4]
class TO(Exception): pass
def handler(s,f): raise TO()
signal.signal(signal.SIGALRM,handler)
for qdp,w in pos:
    d=tuple(map(int,w)); v=build(d); ev=event_list(d)
    try:
        signal.alarm(50); ok_lower=not S5.feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),qdp-1); ok_upper=S5.feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),qdp); signal.alarm(0)
        print(w,"q_DP(MILP)",qdp,"| DFS: no cover with <=",qdp-1,"masks:",ok_lower,"| cover with <=",qdp,"exists:",ok_upper,flush=True)
    except TO: print(w,"DFS timed out",flush=True)
