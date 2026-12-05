import json, math, sys
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build, check_dual
import cores_general as cg
c=json.load(open(f"census_L{L}.json")); pk=lambda s:tuple(map(int,s.split(":"))); lab=lambda e:f"{e[0]}:{e[1]}"
w=sys.argv[1]; r=c[w]; q=F(r["q_lp"]); N=math.ceil(q); assert q==N
d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v)
Ds=cg.collect_duals(v,ev,q)
# single strictly-complementary-type dual: exact average of all collected optimal duals
n=len(Ds); W={e:sum(D_[0][e] for D_ in Ds)/n for e in ev}; LAM={p:sum(D_[1][p] for D_ in Ds)/n for p in EXCEPTIONAL}
assert check_dual(v,ev,q,W,LAM)
slack=lambda j:1+(LAM[v[j][0]] if v[j][2]=='e' else 0)-sum(W[e] for e in v[j][1])
tight={j for j in range(nm) if slack(j)==0}; forced={e for e in ev if W[e]>0}
cores=json.load(open(sys.argv[2])); core=[pk(x) for x in cores[w][0][1]["core"]]; ov=[pk(x) for x in cores[w][0][1]["overlap"]]
print(f"{w}: q_LP={q} -> q_DP={r['q_dp']};  suppose a cover with N={N} masks.")
print(f"Exact optimal dual (average of {n} verified optimal duals): sum w - sum lambda = {sum(W.values())-sum(LAM.values())};  lambda>0 on primes {[p for p in EXCEPTIONAL if LAM[p]>0]}; events with w>0: {len(forced)}/{len(ev)}")
print("Gap identity: N - q_LP = 0 = sum_masks y_M*slack_M + sum_e w_e*(cover_e-1) + sum_p lambda_p*(1-c_p), all terms >=0")
print("  => every used mask is TIGHT (slack 0); every event with w>0 is covered EXACTLY once; each prime with lambda>0 has its capacity SATURATED (exactly one of its masks used).")
print("core events:",[lab(e) for e in core])
for e in core:
    print(f" event {lab(e)} (w={W[e]}): covering masks:")
    for j in range(nm):
        if e in v[j][1]: print(f"    prime {v[j][0]}{' (exc)' if v[j][2]=='e' else ''}  events {[lab(x) for x in sorted(v[j][1])]}  slack {slack(j)} -> {'TIGHT' if j in tight else 'excluded (slack>0)'}")
