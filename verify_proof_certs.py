"""Independent verifier (no SciPy, no LP): proves q_DP = N+1 for classes with a small size-independent core.
 1. exact dual feasibility and objective == N (= q_LP, an integer);
 2. gap identity => any N-mask cover uses only masks of slack 0, covers every event with w>0 exactly once, <=1 mask per prime;
 3. exhaustive case analysis of the core events over the remaining (tight) masks: no consistent choice  => no cover with <= N masks;
 4. an explicit wheel with N+1 primes verified from the definition  => q_DP = N+1."""
import json, math
from fractions import Fraction as F
from sympy import isprime
from audit_masks import *
from stageC_lib import build, check_dual
pk=lambda s:tuple(map(int,s.split(":"))); lab=lambda e:f"{e[0]}:{e[1]}"
P=json.load(open("proof_certs_L10.json"))
for w,c in P.items():
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); N=c["N"]
    W={pk(k):F(x) for k,x in c["dual_w"].items()}; LAM={int(k):F(x) for k,x in c["dual_lambda"].items()}
    assert set(W)==set(ev) and check_dual(v,ev,F(N),W,LAM)                           # step 1
    slack=lambda j:1+(LAM[v[j][0]] if v[j][2]=='e' else 0)-sum(W[e] for e in v[j][1])
    tight=[j for j in range(nm) if slack(j)==0]; forced={e for e in ev if W[e]>0}   # step 2
    core=[pk(x) for x in c["core"]]
    def search(chosen):                                                              # step 3
        unc=[e for e in core if not any(e in v[j][1] for j in chosen)]
        if not unc: return True
        e=unc[0]
        for j in tight:
            if e not in v[j][1] or j in chosen: continue
            p,m,k=v[j]
            if k=='e' and any(v[i][0]==p and v[i][2]=='e' for i in chosen): continue
            if any(x in forced and any(x in v[i][1] for i in chosen) for x in m): continue
            if search(chosen+[j]): return True
        return False
    assert not search([]), "case analysis does not close"
    # step 4: wheel from the definition
    ps=c["wheel"]["primes"]; Wm=int(c["wheel"]["W"]); x0=int(c["wheel"]["x0"])
    assert len(ps)==N+1 and len(set(ps))==len(ps) and all(isprime(p) for p in ps) and math.prod(ps)==Wm
    B,A=word_data(d); assert (R*x0+B)%Wm==0
    for i in range(L):
        xi=((x0-A[i])*pow(10,-i,Wm))%Wm
        assert all(xi%p!=d[i]%p for p in ps)
        assert all(any(xi%p==e%p for p in ps) for e in D if e!=d[i])
    print(f"VERIFIED {w}: q_LP = {N} (exact dual), no integer cover with <= {N} masks (core {c['core']}, {len(tight)} tight masks, {len(forced)}/{len(ev)} events forced), explicit wheel with {N+1} primes  =>  q_DP = {N+1}")
