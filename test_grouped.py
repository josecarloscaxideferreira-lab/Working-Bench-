import json, math, time, itertools
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build, min_cover_w, check_cover
from grouped_dp import min_cover_group_w
R6=json.load(open("stageC3_records.json")); pk=lambda s:tuple(map(int,s.split(":")))
ok=0; mism=[]; t_old=t_new=0; wit=0; combos_tot=0; combos_max=0; maxstates=0; infeas=0
for w,r in sorted(R6.items()):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v)
    allm=set(range(nm)); usable=set(r["usable_masks"]); forced={pk(x) for x in r["forced_events"]}
    # claimed counts: exceptional-choice combinations for the unrestricted problem
    import math as m
    g=[1+sum(1 for j in range(nm) if v[j][0]==p and v[j][2]=='e') for p in EXCEPTIONAL]; pr=m.prod(g); combos_tot+=pr; combos_max=max(combos_max,pr)
    for name,(al,fo,ex),key in [("unres",(allm,set(),False),"q_dp"),("tight",(usable,forced,True),"tight_family_min"),("relax",(usable,forced,False),"relaxed_tight_min")]:
        t=time.time(); a=min_cover_w(v,ev,al,fo,ex)[0]; t_old+=time.time()-t
        t=time.time(); b,wi=min_cover_group_w(v,ev,al,fo,ex); t_new+=time.time()-t; maxstates=max(maxstates,min_cover_group_w.max_states)
        if b is None: infeas+=1
        else: wit+=1
        if not (a==b==r[key]): mism.append((w,name,a,b,r[key]))
        ok+=(a==b==r[key])
print("records x variants matching stored values:",ok,"/ 63 | mismatches:",mism)
print("finite witnesses validated:",wit,"| infeasible variants detected:",infeas)
print("exceptional-choice combinations (unrestricted, 21 records): total",combos_tot,"| largest",combos_max)
print("largest grouped-DP state set:",maxstates)
print(f"wall clock over the 63 problems:  old numpy DP {t_old:.1f}s   grouped dict DP {t_new:.1f}s")
