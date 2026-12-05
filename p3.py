import json, itertools, numpy as np
from fractions import Fraction as F
from audit_masks import *
from gen_certs import build, solve
from verify_lib import Q
arch=json.load(open("all_certificates.json"))["optimality"]
blocks="113 119 133 137 139 173 179 193 197 199 337 377 379 397 779 799".split()

def dp_int(d):
    """exact min integer cover: <=1 mask per exceptional prime, ordinary primes one mask each (cover, not exact)."""
    ordinary,exceptional=generate_masks(d); ev=event_list(d); idx={e:i for i,e in enumerate(ev)}
    bm=lambda m:sum(1<<idx[e] for e in m)
    ordm=[bm(m) for m in ordinary.values()]
    groups=[[0]+[bm(m) for m in ms] for p,ms in exceptional.items() if ms]
    full=(1<<len(ev))-1; INF=99; best=INF
    # base DP over ordinary masks: dp[s]=min #ordinary masks to cover superset-of s (cover exactly set reach)
    dp=np.full(1<<len(ev),INF,dtype=np.int16); dp[0]=0
    S=np.arange(1<<len(ev))
    for m in ordm:
        new=dp.copy(); np.minimum.at(new,S|m,dp+1); dp=new
    # dp[s]= min ordinary masks whose union == s ; need supersets: suffix-min over superset closure
    for b in range(len(ev)):
        bit=1<<b; sub=(S&bit)==0
        dp[S[sub]]=np.minimum(dp[S[sub]],dp[S[sub]|bit])   # covering superset covers subset
    for combo in itertools.product(*groups):
        u=0
        for m in combo: u|=m
        c=sum(1 for m in combo if m)+int(dp[full&~u])
        best=min(best,c)
    return best

if __name__!="__main__": raise SystemExit
rows=[]
for b in blocks:
    d=tuple(int(c) for c in b)*2; w="".join(map(str,d))
    B,A=word_data(d); ordinary,exceptional=generate_masks(d)
    act=[p for p in EXCEPTIONAL if B%p==0]
    if w in arch:
        c=arch[w]; q=Q(c["objective"]); pen=sorted(int(p) for p,v in c["dual"]["penalties"].items() if Q(v)>0)
    else: q=None;pen=None
    rows.append((w,act,{p:len(exceptional[p]) for p in act},q and str(q),pen,dp_int(d) if q is not None else None))
    print(rows[-1],flush=True)
