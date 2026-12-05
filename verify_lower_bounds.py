"""Exact check: s_min(w)=k for every LP-feasible word (upper bound from all_certificates.json, lower bound from lower_bound_certificates.json)."""
import json
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from audit_masks import *
from verify_lib import verify_optimality_certificate, Q, pk
ub=json.load(open("all_certificates.json"))["optimality"]; lb=json.load(open("lower_bound_certificates.json"))
sizes=Counter()
for w,cert in sorted(ub.items()):
    d=tuple(map(int,w)); r=verify_optimality_certificate(d,cert,max_support=2); k=len(r["support"]); q=Q(r["objective"])
    if k==0: sizes[0]+=1; continue
    ent=lb[w]; assert ent["s_min"]==k
    ordinary,exceptional=generate_masks(d); events=event_list(d)
    adm={(p,frozenset(m)) for p,m in ordinary.items()}|{(p,frozenset(m)) for p,ms in exceptional.items() for m in ms}
    exc={(p,frozenset(m)) for p,ms in exceptional.items() for m in ms}
    need={frozenset(S) for S in combinations(EXCEPTIONAL,k-1)}; got=set()
    for c in ent["lower_bound_certs"]:
        S=frozenset(c["S"]); got.add(S); prim={}
        for row in c["primal"]:
            key=(int(row["p"]),frozenset(pk(x) for x in row["mask"])); y=Q(row["value"])
            assert y>=0 and key in adm; prim[key]=prim.get(key,F(0))+y
        for e in events: assert sum(y for (p,m),y in prim.items() if e in m)>=1
        for p in S: assert sum(y for (pp,m),y in prim.items() if pp==p and (pp,m) in exc)<=1
        assert sum(prim.values(),F(0))<q
    assert got==need,(w,)
    sizes[k]+=1
print("PASS: exact s_min determined for all",sum(sizes.values()),"LP-feasible words; distribution",dict(sorted(sizes.items())))
