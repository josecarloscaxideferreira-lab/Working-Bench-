from itertools import product
from audit_masks import *
bad=0;n=0
for d in product(D,repeat=L):
    bad+=check_exceptional_generator(d); n+=len(EXCEPTIONAL)
print(f"L={L}: exceptional-mask direct-recurrence comparisons {n}, mismatches {bad}")
