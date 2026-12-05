import json, math
from fractions import Fraction as F
from collections import Counter
from audit_masks import *
f="gap_census.json" if L==6 else f"census_L{L}.json"
c=json.load(open(f)); tab=Counter(); eps=Counter(); viol=0; n=0; s0_gap=[]; act=Counter()
for w,r in c.items():
    if L!=6 and r.get("status")!="lp_feasible": continue
    d=tuple(map(int,w)); q=F(r["q_lp"]); s=r["s_min"]; dp=r["q_dp"]
    nd=domination_profile(d); _,exc=generate_masks(d); a=[p for p in EXCEPTIONAL if exc[p]]
    n+=1; tab[(len(nd),s)]+=1; act[(len(a),s)]+=1
    if s>len(nd): viol+=1
    e=dp-math.ceil(q); eps[(s,e)]+=1
    if s==0 and F(dp)!=q: s0_gap.append((w,str(q),dp))
print(f"L={L} ({n} feasible classes): violations of s_min <= #non-dominated primes: {viol}")
print("  (#non-dominated exceptional primes, s_min):",dict(sorted(tab.items())))
print("  (#active exceptional primes, s_min):",dict(sorted(act.items())))
print("  (s_min, eps=q_DP-ceil(q_LP)):",dict(sorted(eps.items())))
print("  s_min=0 classes with q_DP != q_LP:",s0_gap)
