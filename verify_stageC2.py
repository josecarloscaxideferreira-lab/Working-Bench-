"""Independent verifier for Stage C2. Reads stageC2_certificates.json (exact rational duals) only.
Re-checks each dual exactly, re-derives usable/forced sets, re-runs the exact DPs, and computes the
budget-test lower bound  q_DP >= N*  (valid for fractional and integral q_LP)."""
import json, math
from fractions import Fraction as F
from stageC_lib import *
st=json.load(open("stageC2_certificates.json")); table={r["word"]:r for r in json.load(open("stageC2_table.json"))}
pk=lambda s:tuple(map(int,s.split(":")))
rowsout=[]
for w,s in sorted(st.items()):
    d=tuple(map(int,w)); ev=event_list(d); v=build(d); nm=len(v); q=F(s["q"])
    duals=[]
    for D in s["duals"]:
        wv={e:F(0) for e in ev}; lam={p:F(0) for p in EXCEPTIONAL}
        for k,x in D["w"].items(): wv[pk(k)]=F(x)
        for k,x in D["lam"].items(): lam[int(k)]=F(x)
        assert check_dual(v,ev,q,wv,lam),("bad dual",w)
        duals.append((wv,lam))
    slack=lambda j,D:1+(D[1][v[j][0]] if v[j][2]=='e' else 0)-sum(D[0][e] for e in v[j][1])
    excl,forced=derive(v,ev,duals); allowed=set(range(nm))-excl
    qdp=min_cover(v,ev,set(range(nm)),set(),False)
    te=min_cover(v,ev,allowed,forced,True); tr=min_cover(v,ev,allowed,forced,False)
    t=table[w]; assert (qdp,te,tr)==(t["qdp"],t["tight_exact"],t["tight_relax"]),(w,qdp,te,tr,t)
    # budget test
    N=math.ceil(q); Lb=None; trace=[]
    while True:
        b=N-q
        al={j for j in range(nm) if all(slack(j,D)<=b for D in duals)}
        fo={e for e in ev if any(D[0][e]>b for D in duals)}
        m=min_cover(v,ev,al,fo,True); trace.append((N,m))
        if m is not None and m<=N: Lb=N;break
        N+=1
    assert Lb<=qdp,(w,Lb,qdp)
    rowsout.append((w,str(q),math.ceil(q),Lb,qdp,te,t["dim_dual"],t["dim_primal"]))
    print(w,"q_LP",q,"ceil",math.ceil(q),"certified q_DP>=",Lb,"exact q_DP",qdp,"| tight-exact",te,"| trace",trace,flush=True)
print("ALL DUALS RE-VERIFIED EXACTLY; DP results match stored table")
json.dump(rowsout,open("stageC2_final.json","w"))
