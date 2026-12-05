"""Single reproducibility command:  python verify_all.py   (needs sympy only)."""
import json, sys
from itertools import product
from collections import Counter
from audit_masks import *
from verify_lib import verify_optimality_certificate, verify_farkas_certificate

EXPECTED={0:2748,1:1158,2:123,3:58,4:8,5:1}
def need(c,msg):
    if not c: print("FAIL:",msg); sys.exit(1)

words=list(product(D,repeat=L)); counts=Counter(); resid=[]
for d in words:
    need(check_exceptional_generator(d)==0,f"mask mismatch {d}")
    n=len(domination_profile(d)); counts[n]+=1
    if n>=3: resid.append(d)
print(f"PASS: exceptional direct-recurrence cross-check on all {len(words)} words ({len(words)*5} comparisons)")
need(dict(counts)==EXPECTED,f"census {dict(counts)}")
print("PASS: domination census", dict(sorted(counts.items())), "-> at most two non-dominated primes in",sum(counts[k] for k in (0,1,2)),"words")
rot=lambda d:min(d[k:]+d[:k] for k in range(L))
reps=sorted({rot(d) for d in resid})
need(len(resid)==67 and len(reps)==27 and all(d[k:]+d[:k] in set(resid) for d in resid for k in range(L)),"residual classes")
print("PASS: 27 residual rotation classes (67 words, closed under rotation)")
arch=json.load(open("certificates.json"))
names={"".join(map(str,d)) for d in reps}
need(set(arch["optimality"])|set(arch["infeasibility"])==names and not set(arch["optimality"])&set(arch["infeasibility"]),"certificate index != 27 classes")
rows=[]
for w,c in sorted(arch["optimality"].items()):
    r=verify_optimality_certificate(tuple(map(int,w)),c,max_support=2); rows.append((w,r["objective"],r["support"]))
print(f"PASS: exact rational primal-dual certificates on {len(rows)} feasible classes (full LP, <=2 positive penalties)")
for w,o,s in rows: print("   ",w,"q_LP =",o,"support",s)
for w,c in sorted(arch["infeasibility"].items()):
    r=verify_farkas_certificate(tuple(map(int,w)),c); print("   Farkas",w,"gap",r["gap"])
print(f"PASS: exact rational Farkas certificates on {len(arch['infeasibility'])} infeasible classes")
print("ALL STAGES PASSED")
