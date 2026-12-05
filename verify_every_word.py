"""Independent exact check of all_certificates.json against regenerated masks for all 4096 words. sympy only."""
import json, sys
from itertools import product
from collections import Counter
from audit_masks import D, L
from verify_lib import verify_optimality_certificate, verify_farkas_certificate
arch=json.load(open("all_certificates.json"))
words={"".join(map(str,d)) for d in product(D,repeat=L)}
o,i=set(arch["optimality"]),set(arch["infeasibility"])
assert o|i==words and not (o&i), "index does not partition D^6"
sizes=Counter()
for w in sorted(o):
    r=verify_optimality_certificate(tuple(map(int,w)),arch["optimality"][w],max_support=2); sizes[len(r["support"])]+=1
for w in sorted(i):
    verify_farkas_certificate(tuple(map(int,w)),arch["infeasibility"][w])
print("PASS: every word has an exact certificate:",len(o),"LP-feasible (<=2 positive penalties; by size",dict(sorted(sizes.items())),"),",len(i),"LP-infeasible (Farkas)")
