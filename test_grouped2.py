import json, time, sys
from audit_masks import *
from stageC_lib import build
from grouped_dp import min_cover_group_w
c=json.load(open("gap_census.json")); bad=[]; t0=time.time(); mx=0
for w,r in sorted(c.items()):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d)
    b,_=min_cover_group_w(v,ev,set(range(len(v))),set(),False); mx=max(mx,min_cover_group_w.max_states)
    if b!=r["q_dp"]: bad.append((w,b,r["q_dp"]))
print(f"L=6: grouped DP vs census q_DP on all {len(c)} classes: mismatches {bad} | max states {mx} | {time.time()-t0:.0f}s")
