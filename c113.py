import json, itertools
from fractions import Fraction as F
from itertools import combinations, product
from audit_masks import *
from gen_certs import build, solve
d=(1,1,3,1,1,3); ev=event_list(d)
ordinary,exceptional=generate_masks(d)
print("ordinary primes:",sorted(ordinary))
print("exc counts:",{p:len(m) for p,m in exceptional.items()})
for p in (11,13):
    for m in exceptional[p]: print(p,sorted(m))
w={(0,3):F(1),(0,7):F(4,5),(0,9):F(3,5),(1,3):F(0),(1,7):F(1),(1,9):F(1),(2,1):F(0),(2,7):F(3,5),(2,9):F(1),(3,3):F(0),(3,7):F(1,5),(3,9):F(1,5),(4,3):F(2,5),(4,7):F(0),(4,9):F(0),(5,1):F(1),(5,7):F(0),(5,9):F(0)}
lam={11:F(3,5),13:F(1,5)}
assert set(w)==set(ev)
ok=True
for p,ms in exceptional.items():
    for m in ms:
        v=sum(w[e] for e in m)-lam.get(p,0)
        if v>1: ok=False; print("exc viol",p,sorted(m),v)
for p,m in ordinary.items():
    v=sum(w[e] for e in m)
    if v>1: ok=False; print("ord viol",p,sorted(m),v)
print("dual feasible:",ok,"objective:",sum(w.values())-sum(lam.values()))
# restricted values Q(S) for S subset {7,11,13}
for k in range(4):
    for S in combinations((7,11,13),k):
        r,_,_=solve(d,S); print("Q",S,round(r.fun,6))
# 8-prime wheel
wheel=[17,83,137,139,569,827,4561,4651]
cnt={e:0 for e in ev}
for p in wheel:
    assert p in ordinary
    for e in ordinary[p]: cnt[e]+=1
print("wheel covers each event exactly once:",all(v==1 for v in cnt.values()),sorted(set(cnt.values())))
print("wheel masks sizes",{p:len(ordinary[p]) for p in wheel})
# primal claimed
y={('e',11,(0,9)):F(1,2),('e',11,(1,3)):0}
