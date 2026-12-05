"""End-to-end semantic audit, independent of the mask machinery.
(1) For every LP-feasible rotation class: take an optimal integer cover (DP witness), build the explicit wheel
    (modulus W = product of selected primes, x0 by CRT) and verify FROM THE DEFINITION that
      R*x0+B = 0 (mod W);  x_i=(x0-A_i)/10^i;  selected d_i is intercepted by no prime of W;  every rejected e!=d_i is intercepted by some prime of W.
(2) Factorization completeness: every event integer N_{i,e} equals the product of its listed prime powers and each factor is prime."""
import json, math, sys
from fractions import Fraction as F
from itertools import product
from sympy import factorint, isprime
from sympy.ntheory.modular import crt
from audit_masks import *
from stageC_lib import build, min_cover_w, check_cover
arch=json.load(open("all_certificates.json"))["optimality"]
rot=lambda s:min(s[k:]+s[:k] for k in range(L))

def wheel_check(d,cover,v,ev):
    B,A=word_data(d); picks=[]
    for j in cover:
        p,m,k=v[j]
        if k=='o': r=(-B*pow(R,-1,p))%p
        else:
            rs={(A[i]+e*10**i)%p for i,e in m}; assert len(rs)==1,"exceptional mask is not a single residue class"; r=rs.pop()
        picks.append((p,r))
    ps=[p for p,_ in picks]; assert len(set(ps))==len(ps)
    W=math.prod(ps); x0,mod=crt(ps,[r for _,r in picks]); x0=int(x0); assert int(mod)==W
    assert math.gcd(W,10)==1 and (R*x0+B)%W==0                                  # endpoint condition
    inv10=pow(10,-1,W); x=x0
    for i in range(L):                                                            # recurrence closes after L steps
        assert x==((x0-A[i])*pow(inv10,i,W))%W
        for p in ps:
            if x%p==d[i]%p: raise AssertionError(f"selected ending {d[i]} intercepted at stage {i} by {p}")
        for e in D:
            if e!=d[i]: assert any(x%p==e%p for p in ps),f"rejected ending ({i},{e}) not intercepted"
        x=((x-d[i])*inv10)%W
    assert x==x0
    return W,x0

if __name__=="__main__":
    # (2) factorization completeness over all words
    nbad=0; nnum=0
    for d in product(D,repeat=L):
        B,A=word_data(d)
        for i in range(L):
            for e in D:
                N=B+R*(A[i]+e*10**i); f=factorint(N); nnum+=1
                if math.prod(p**k for p,k in f.items())!=N or not all(isprime(p) for p in f): nbad+=1
    print(f"(2) factorization completeness: {nnum} event integers, failures = {nbad}",flush=True)
    # (1) explicit wheels
    reps=sorted({rot(w) for w in arch}); out={}; maxbits=0
    for n,w in enumerate(reps):
        d=tuple(map(int,w)); v=build(d); ev=event_list(d)
        qdp,cover=min_cover_w(v,ev,set(range(len(v))),set(),False)
        assert check_cover(v,ev,cover,size=qdp)
        W,x0=wheel_check(d,cover,v,ev); maxbits=max(maxbits,W.bit_length())
        out[w]={"q_dp":qdp,"primes":sorted(v[j][0] for j in cover),"W":str(W),"x0":str(x0)}
        if n%100==0: print(n,w,qdp,flush=True)
    json.dump(out,open("explicit_wheels.json","w"))
    print(f"(1) explicit wheels verified from the definition for {len(out)} rotation classes; largest modulus has {maxbits} bits")
    census=json.load(open("gap_census.json")); assert all(out[w]["q_dp"]==census[w]["q_dp"] for w in out)
    print("    wheel sizes equal the census q_DP for every class")
