from itertools import product
from audit_masks import *
cache={}
def system(d):
    o,e=generate_masks(d); return ({p:frozenset(m) for p,m in o.items()},{p:frozenset(frozenset(m) for m in ms) for p,ms in e.items()})
bad=0; n=0
for d in product(D,repeat=L): cache[d]=system(d)
for d in cache:
    for k in range(1,L):
        d2=d[k:]+d[:k]; sh=lambda m:frozenset(((i-k)%L,e) for i,e in m); o,e=cache[d]; o2,e2=cache[d2]
        n+=1; bad+=({p:sh(m) for p,m in o.items()}!=o2 or {p:frozenset(sh(m) for m in ms) for p,ms in e.items()}!=e2)
print(f"L={L}: rotation-equivariance mismatches {bad} of {n}")
