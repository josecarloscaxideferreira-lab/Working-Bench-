import math
from itertools import product
from sympy import factorint, isprime
from audit_masks import *
bad=0;n=0
for d in product(D,repeat=L):
    B,A=word_data(d)
    for i in range(L):
        for e in D:
            N=B+R*(A[i]+e*10**i); f=factorint(N); n+=1
            if math.prod(p**k for p,k in f.items())!=N or not all(isprime(p) for p in f): bad+=1
print(f"L={L}: factorization completeness: {n} event integers, failures {bad}")
