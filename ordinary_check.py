"""Independent check of ordinary masks by direct recurrence simulation (no N_{i,e} formula).
(a) COMPLETENESS for all primes p<=PMAX: simulated masks == generated masks, for all 4096 words.
(b) SOUNDNESS for every generated prime of any size: simulation reproduces its mask exactly."""
import numpy as np
from itertools import product
from sympy import primerange
from audit_masks import *
PMAX=300000
P=np.array([p for p in primerange(7,PMAX) if R%p],dtype=np.int64)
invR=np.array([pow(R%int(p),-1,int(p)) for p in P],dtype=np.int64)
inv10=np.array([pow(10,-1,int(p)) for p in P],dtype=np.int64)

def sim_vec(d):
    B=sum(x*10**i for i,x in enumerate(d))
    x=(-(B%P)*invR)%P            # x_0 from R*x0+B = 0 (mod p)
    mask=[np.zeros(len(P),bool) for _ in range(L*4)]
    killed=np.zeros(len(P),bool); ev={}
    for i in range(L):
        killed|=(x==d[i]%P)      # selected ending intercepted -> inadmissible
        for e in D:
            if e!=d[i]: ev[(i,e)]=(x==(e%P))
        x=((x-d[i])*inv10)%P
    return killed,ev

def sim_one(d,p):
    B=sum(x*10**i for i,x in enumerate(d)); x=(-B*pow(R,-1,p))%p; ev=set()
    for i in range(L):
        if x==d[i]%p: return None
        for e in D:
            if e!=d[i] and x==e%p: ev.add((i,e))
        x=((x-d[i])*pow(10,-1,p))%p
    return frozenset(ev)

nA=nB=0; maxgen=0
for d in product(D,repeat=L):
    ordm,_=generate_masks(d)
    killed,ev=sim_vec(d)
    sim={}
    keys=list(ev); H=np.array([ev[k] for k in keys])
    for j in np.nonzero(H.any(axis=0)&~killed)[0]:
        sim[int(P[j])]=frozenset(k for t,k in enumerate(keys) if H[t,j])
    gen={p:m for p,m in ordm.items() if p<PMAX}
    assert sim==gen,(d,set(sim)^set(gen))
    nA+=1
    for p,m in ordm.items():           # soundness for every generated prime, any size
        assert sim_one(d,p)==m,(d,p); nB+=1; maxgen=max(maxgen,p)
print(f"PASS completeness (all primes 7<=p<{PMAX}, p∤R) on {nA} words")
print(f"PASS soundness: {nB} generated (word,prime) masks reproduced by simulation; largest prime {maxgen}")
