"""Recompute the headline census from stored exact data only.
 s_min per word  := #positive penalties in the exact optimality certificate (all_certificates.json; re-verified by verify_every_word.py)
                    with the matching lower bound from lower_bound_certificates.json (re-verified by verify_lower_bounds.py)
 q_LP per word   := certified objective;   q_DP per class := census value, cross-validated by explicit wheels (upper) + DP + MILP (lower)."""
import json
from fractions import Fraction as F
from collections import Counter
arch=json.load(open("all_certificates.json")); opt=arch["optimality"]; inf=arch["infeasibility"]
lb=json.load(open("lower_bound_certificates.json")); census=json.load(open("gap_census.json")); wheels=json.load(open("explicit_wheels.json"))
rot=lambda s:min(s[k:]+s[:k] for k in range(6))
smin={w:len([1 for x in c["dual"]["penalties"].values() if F(x)>0]) for w,c in opt.items()}
for w,k in smin.items():
    if k>0: assert lb[w]["s_min"]==k                      # lower bound certificate present and consistent
word_dist=Counter(smin.values()); assert dict(word_dist)=={0:3027,1:950,2:72}
classes=sorted({rot(w) for w in opt}); assert len(classes)==689 and set(classes)==set(census)
cls_dist=Counter(smin[w] for w in classes); assert dict(cls_dist)=={0:511,1:163,2:15},cls_dist
# s_min and q_LP are rotation invariant: check on every word
for w in opt:
    r=rot(w); assert smin[w]==smin[r] and opt[w]["objective"]==opt[r]["objective"]
gaps=Counter()
for w in classes:
    q=F(opt[w]["objective"]); assert F(census[w]["q_lp"])==q and census[w]["s_min"]==smin[w]
    assert wheels[w]["q_dp"]==census[w]["q_dp"]           # explicit verified wheel of exactly this size
    gaps[str(F(census[w]["q_dp"])-q)]+=1
assert dict(gaps)=={"0":674,"1/2":7,"1":3,"3/2":4,"2":1},gaps
# 700 classes = 689 feasible + 11 infeasible; 47 infeasible words
allclasses={rot("".join(map(str,d))) for d in __import__("itertools").product((1,3,7,9),repeat=6)}
infclasses={rot(w) for w in inf}; assert len(allclasses)==700 and len(infclasses)==11 and allclasses==set(classes)|infclasses and len(inf)==47
print("VERIFIED: 700 classes = 689 feasible + 11 infeasible (47 words); s_min words",dict(word_dist),"classes",dict(cls_dist),"; gap histogram",dict(gaps))
