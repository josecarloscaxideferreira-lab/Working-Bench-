"""Standalone verification of explicit wheels, from the DEFINITION only (no masks, no LP, no DP).
Input: explicit_wheels.json  {word: {primes, W, x0}}.   For each word d (digits low-order first):
  R=10^6-1, B=sum d_i 10^i, A_i=sum_{j<i} d_j 10^j, W=prod(primes) (distinct primes coprime to 10),
  endpoint condition R*x0+B = 0 (mod W);  x_i=(x0-A_i)*10^{-i} (mod W);
  for each stage i: the selected ending d_i is congruent to x_i modulo NO prime of the wheel, and every other digit e in {1,3,7,9}
  is congruent to x_i modulo SOME prime of the wheel.
Then combine with exact LP certificates:  ceil(q_LP) <= q_DP <= #primes ; equality => q_DP certified without any search."""
import json, math
from fractions import Fraction as F
from sympy import isprime
L=6; R=10**L-1; D=(1,3,7,9)
wheels=json.load(open("explicit_wheels.json")); arch=json.load(open("all_certificates.json"))["optimality"]
cert_exact=[];not_exact=[]
for w,r in sorted(wheels.items()):
    d=tuple(map(int,w)); ps=r["primes"]; W=int(r["W"]); x0=int(r["x0"])
    assert len(set(ps))==len(ps) and all(isprime(p) and math.gcd(p,10)==1 for p in ps) and math.prod(ps)==W
    B=sum(x*10**i for i,x in enumerate(d)); A=[sum(d[j]*10**j for j in range(i)) for i in range(L)]
    assert (R*x0+B)%W==0
    for i in range(L):
        xi=((x0-A[i])*pow(10,-i,W))%W
        for p in ps: assert xi%p!=d[i]%p,(w,i,p,"selected ending intercepted")
        for e in D:
            if e!=d[i]: assert any(xi%p==e%p for p in ps),(w,i,e,"rejected ending not intercepted")
    q=F(arch[w]["objective"]); lb=math.ceil(q)
    assert lb<=len(ps)
    (cert_exact if lb==len(ps) else not_exact).append((w,str(q),len(ps)))
print(f"{len(wheels)} wheels verified from the definition.")
print(f"q_DP certified EXACTLY by (exact LP certificate) + (verified wheel): {len(cert_exact)} classes")
print(f"remaining classes (q_DP > ceil(q_LP)): {len(not_exact)} ->",not_exact)
