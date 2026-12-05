"""Verifier for Stage C3 records (stageC3_records.json). Uses only stored rational data + regenerated masks; no SciPy."""
import json, math
from fractions import Fraction as F
from stageC_lib import *
R=json.load(open("stageC3_records.json")); pk=lambda s:tuple(map(int,s.split(":"))); mk=lambda e:f"{e[0]}:{e[1]}"
summary=[]
for w,r in sorted(R.items()):
    d=tuple(map(int,w)); ev=event_list(d); v=build(d); nm=len(v); ne=len(ev); nv=ne+5; q=F(r["q_lp"])
    # 0. stored mask list equals regenerated masks
    assert r["masks"]==[{"p":p,"kind":k,"mask":[mk(e) for e in sorted(m)]} for p,m,k in v],w
    # 1. exact verification of every dual and primal
    D=[]
    for X in r["dual_certificates"]:
        wv={e:F(0) for e in ev}; lam={p:F(0) for p in EXCEPTIONAL}
        for k,x in X["w"].items(): wv[pk(k)]=F(x)
        for k,x in X["lam"].items(): lam[int(k)]=F(x)
        assert check_dual(v,ev,q,wv,lam),("dual",w); D.append((wv,lam))
    P=[[F(x) for x in y] for y in r["primal_certificates"]]
    assert all(check_primal(v,ev,q,y) for y in P),("primal",w)
    # 2. re-derive classification and the strict-complementarity dichotomy
    cov=lambda y,e:sum(y[j] for j in range(nm) if e in v[j][1]); cap=lambda y,p:sum(y[j] for j in range(nm) if v[j][0]==p and v[j][2]=='e')
    sl=lambda j,Dl:1+(Dl[1][v[j][0]] if v[j][2]=='e' else 0)-sum(Dl[0][e] for e in v[j][1])
    excl={j for j in range(nm) if any(sl(j,Dl)>0 for Dl in D)}; tight={j for j in range(nm) if any(y[j]>0 for y in P)}
    forced={e for e in ev if any(Dl[0][e]>0 for Dl in D)}; nonforced={e for e in ev if any(cov(y,e)>1 for y in P)}
    pen={p for p in EXCEPTIONAL if any(Dl[1][p]>0 for Dl in D)}; nopen={p for p in EXCEPTIONAL if any(cap(y,p)<1 for y in P)}
    assert not (excl&tight) and not (forced&nonforced) and not (pen&nopen)       # complementary slackness sanity
    assert excl|tight==set(range(nm)) and forced|nonforced==set(ev) and pen|nopen==set(EXCEPTIONAL),("incomplete",w)
    assert (sorted(tight),sorted(excl))==(r["usable_masks"],r["excluded_masks"]) and {mk(e) for e in forced}==set(r["forced_events"])
    # 3. face dimensions via rank certificates (affine dimension of the optimal face = n - rank(implicit equalities))
    one=lambda i,n:[F(1 if t==i else 0) for t in range(n)]
    drows=[[F(1)]*ne+[F(-1)]*5]
    for j in sorted(tight):
        row=[F(0)]*nv
        for e in v[j][1]: row[ev.index(e)]=F(1)
        if v[j][2]=='e': row[ne+EXCEPTIONAL.index(v[j][0])]=F(-1)
        drows.append(row)
    for e in ev:
        if e in nonforced: drows.append(one(ev.index(e),nv))
    for p in EXCEPTIONAL:
        if p in nopen: drows.append(one(ne+EXCEPTIONAL.index(p),nv))
    prows=[[F(1)]*nm]+[one(j,nm) for j in sorted(excl)]
    for e in ev:
        if e in forced: prows.append([F(1 if e in v[j][1] else 0) for j in range(nm)])
    for p in EXCEPTIONAL:
        if p in pen: prows.append([F(1 if (v[j][0]==p and v[j][2]=='e') else 0) for j in range(nm)])
    dd=check_rank_certificate(drows,nv,r["rank_certificates"]["dual"]); pd=check_rank_certificate(prows,nm,r["rank_certificates"]["primal"])
    assert (dd,pd)==(r["dual_face_dim"],r["primal_face_dim"]),(w,dd,pd)
    # 4. integer problems: recompute optima, check witnesses against ORIGINAL constraints
    allowed=set(tight)
    qdp,_=min_cover_w(v,ev,set(range(nm)),set(),False); assert qdp==r["q_dp"]
    assert check_cover(v,ev,r["witnesses"]["q_dp"],size=qdp)
    te,_=min_cover_w(v,ev,allowed,forced,True); tr,_=min_cover_w(v,ev,allowed,forced,False)
    assert (te,tr)==(r["tight_family_min"],r["relaxed_tight_min"])
    if te is not None: assert check_cover(v,ev,r["witnesses"]["tight_family"],size=te,allowed=allowed,forced=forced)
    else: assert r["witnesses"]["tight_family"] is None
    if tr is not None: assert check_cover(v,ev,r["witnesses"]["relaxed_tight"],size=tr,allowed=allowed)
    # 5. budget-test lower bound on q_DP (valid for integral and fractional q_LP)
    N=math.ceil(q)
    while True:
        b=N-q
        al={j for j in range(nm) if all(sl(j,Dl)<=b for Dl in D)}; fo={e for e in ev if any(Dl[0][e]>b for Dl in D)}
        m=min_cover(v,ev,al,fo,True)
        if m is not None and m<=N: break
        N+=1
    assert N==r["certified_qdp_lower_bound"] and N<=qdp
    summary.append((w,r["q_lp"],qdp,N,len(tight),len(forced),te,tr,dd,pd))
    print("OK",w,"q_LP",r["q_lp"],"q_DP",qdp,"cert LB",N,"|usable|",len(tight),"|forced|",len(forced),"tight",te,"relaxed",tr,"dims(dual,primal)",(dd,pd),flush=True)
print("ALL 21 RECORDS VERIFIED")
