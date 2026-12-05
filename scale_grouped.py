import json, time, math, sys, random
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build
sys.path.insert(0,"/home/claude/w")
from grouped_dp import min_cover_group_w
c=json.load(open(f"census_L{L}.json"))
random.seed(3)
if L==10:
    gap=sorted([w for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]>math.ceil(F(r["q_lp"]))],key=lambda w:c[w]["q_dp"])[:6]
    rnd=random.sample([w for w,r in c.items() if r["status"]=="lp_feasible"],6)
    ws=gap+rnd
else:
    ws=random.sample([w for w,r in c.items() if r["status"]=="lp_feasible"],int(sys.argv[1]))
t0=time.time(); bad=0; n=0; mx=0
for w in ws:
    if time.time()-t0>240: break
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); t=time.time()
    b,_=min_cover_group_w(v,ev,set(range(len(v))),set(),False); n+=1; mx=max(mx,min_cover_group_w.max_states)
    ok=(b==c[w]["q_dp"]); bad+=(not ok)
    if L==10: print(w,"q_LP",c[w]["q_lp"],"grouped-DP q_DP",b,"MILP q_DP",c[w]["q_dp"],"OK" if ok else "MISMATCH",f"states {min_cover_group_w.max_states} {time.time()-t:.1f}s",flush=True)
print(f"L={L}: grouped DP vs stored q_DP on {n} classes: mismatches {bad} | largest state set {mx} | {time.time()-t0:.0f}s")
