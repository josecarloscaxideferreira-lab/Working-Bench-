import json, math, time
from audit_masks import *
from stageC_lib import build
from grouped_dp import min_cover_group_w, prune_dominated
R6=json.load(open("stageC3_records.json")); pk=lambda s:tuple(map(int,s.split(":")))
bad=[]; n=0; removed=0; total=0; ts=[0,0]; st=[0,0]
for w,r in sorted(R6.items()):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); usable=set(r["usable_masks"]); forced={pk(x) for x in r["forced_events"]}
    for al,fo,ex in [(set(range(nm)),set(),False),(usable,forced,True),(usable,forced,False)]:
        kp=prune_dominated(v,al,fo,ex); removed+=len(al)-len(kp); total+=len(al)
        t=time.time(); a,_=min_cover_group_w(v,ev,al,fo,ex); ts[0]+=time.time()-t; st[0]=max(st[0],min_cover_group_w.max_states)
        t=time.time(); b,_=min_cover_group_w(v,ev,kp,fo,ex); ts[1]+=time.time()-t; st[1]=max(st[1],min_cover_group_w.max_states)
        n+=1
        if a!=b: bad.append((w,ex,a,b))
print(f"dominance pruning on {n} problems (21 records x 3 variants): mismatches {bad}; masks removed {removed}/{total}")
print(f"time without pruning {ts[0]:.2f}s, with pruning {ts[1]:.2f}s; largest state set {st[0]} -> {st[1]}")
# the NAIVE rule (ignoring the forced-event condition) in exact mode: is it actually unsafe?
naive_bad=[]
for w,r in sorted(R6.items()):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); usable=set(r["usable_masks"]); forced={pk(x) for x in r["forced_events"]}
    kp=set(usable); by={}
    for j in sorted(usable): by.setdefault(v[j][0],[]).append(j)
    for p,js in by.items():
        for a in js:
            for b in js:
                if a!=b and set(v[a][1])<=set(v[b][1]) and (set(v[a][1])!=set(v[b][1]) or b<a): kp.discard(a); break
    x,_=min_cover_group_w(v,ev,usable,forced,True); y,_=min_cover_group_w(v,ev,kp,forced,True)
    if x!=y: naive_bad.append((w,x,y))
print("naive dominance (no forced-event condition) in the exact-once variant changes the answer for:",naive_bad)
