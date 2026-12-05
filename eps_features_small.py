import json, math
from fractions import Fraction as F
from audit_masks import *
c=json.load(open(f"census_L{L}.json"))
for w,r in c.items():
    if r.get("status")!="lp_feasible" or r["s_min"]==0: continue
    d=tuple(map(int,w)); ordm,exc=generate_masks(d); act=[p for p in EXCEPTIONAL if exc[p]]
    nexc=sum(len(exc[p]) for p in act); big=sum(1 for p in act for m in exc[p] if len(m)>=3)
    print(f"L={L} {w} s={r['s_min']} eps={r['q_dp']-math.ceil(F(r['q_lp']))} nord={len(ordm)} nexc={nexc} big={big} share={nexc/(nexc+len(ordm)):.2f}")
