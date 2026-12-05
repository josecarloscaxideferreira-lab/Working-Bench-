"""Exact lower-bound certificates: for each LP-feasible word with certified support size k>=1,
for every S subset of P_exc with |S|=k-1, an exact rational primal y feasible for the S-restricted LP
(coverage>=1, capacity<=1 only for p in S) with objective < q_LP. By monotonicity this shows s_min = k."""
import json, sys
from fractions import Fraction as F
from itertools import combinations
from multiprocessing import Pool
from audit_masks import *
from gen_certs import build, solve, key
from verify_lib import Q, pk

def restricted_cert(d,S,q):
    r,v,ev=solve(d,S)
    if not r.success: return None
    for den in (10**3,10**4,10**6,10**9):
        rat=lambda x:F(float(x)).limit_denominator(den)
        prim=[(p,m,rat(x)) for (p,m,kk),x in zip(v,r.x) if rat(x)>0]
        cov=min(sum(y for p,m,y in prim if e in m) for e in ev)
        if cov<=0: continue
        sc=F(1) if cov>=1 else 1/cov
        prim=[(p,m,y*sc) for p,m,y in prim]
        if sum(y for *_,y in prim)<q:
            c={"S":list(S),"primal":[{"p":p,"mask":[key(x) for x in sorted(m)],"value":str(y)} for p,m,y in prim]}
            try: verify_lb(d,c,q); return c
            except AssertionError: pass
    return None

def verify_lb(d,c,q):
    ordinary,exceptional=generate_masks(d); events=event_list(d); S=set(c["S"])
    adm={(p,frozenset(m)) for p,m in ordinary.items()}|{(p,frozenset(m)) for p,ms in exceptional.items() for m in ms}
    exc={(p,frozenset(m)) for p,ms in exceptional.items() for m in ms}
    prim={}
    for row in c["primal"]:
        k=(int(row["p"]),frozenset(pk(x) for x in row["mask"])); y=Q(row["value"])
        assert y>=0 and k in adm; prim[k]=prim.get(k,F(0))+y
    for e in events: assert sum(y for (p,m),y in prim.items() if e in m)>=1
    for p in S: assert sum(y for (pp,m),y in prim.items() if pp==p and (pp,m) in exc)<=1
    assert sum(prim.values(),F(0))<q
    return True

def work(a):
    w,q=a; d=tuple(map(int,w)); k=None
    return w,q

def job(a):
    w,cert=a; d=tuple(map(int,w)); q=Q(cert["objective"])
    k=len([x for x in cert["dual"]["penalties"] if Q(cert["dual"]["penalties"][x])>0])
    if k==0: return w,k,[]
    out=[]
    for S in combinations(EXCEPTIONAL,k-1):
        c=restricted_cert(d,S,q)
        if c is None: return w,k,None
        out.append(c)
    return w,k,out

if __name__=="__main__":
    arch=json.load(open("all_certificates.json"))["optimality"]
    items=sorted(arch.items())
    with Pool() as pool: res=pool.map(job,items,chunksize=8)
    lb={}; fail=[]
    for w,k,o in res:
        if o is None: fail.append(w)
        elif k>0: lb[w]={"s_min":k,"lower_bound_certs":o}
    json.dump(lb,open("lower_bound_certificates.json","w"))
    print("words with k>=1:",len(lb),"failed:",len(fail),fail[:10])
