"""Search for a short zero-half Chvatal-Gomory proof that no exact cover with <= N masks exists (integral q_LP = N, budget 0)."""
import json, math, sys, time
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from audit_masks import *
from stageC_lib import build, check_dual
import cores_general as cg
c=json.load(open(f"census_L{L}.json")); lab=lambda e:f"{e[0]}:{e[1]}"
def setup(w,N=None):
    r=c[w]; q=F(r["q_lp"]); N=math.ceil(q) if N is None else N; b=N-q
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); Ds=cg.collect_duals(v,ev,q); n=len(Ds)
    W={e:sum(D_[0][e] for D_ in Ds)/n for e in ev}; LAM={p:sum(D_[1][p] for D_ in Ds)/n for p in EXCEPTIONAL}; assert check_dual(v,ev,q,W,LAM)
    sl=lambda j:1+(LAM[v[j][0]] if v[j][2]=='e' else 0)-sum(W[e] for e in v[j][1])
    # budget test over the collected optimal duals: mask allowed iff slack<=b in EVERY dual; event forced iff w>b in SOME dual.
    # Then keep a small subset of the duals that reproduces exactly the same (T,Fo) -- these are the stored certificate duals.
    slk=lambda j,D_:1+(D_[1][v[j][0]] if v[j][2]=='e' else 0)-sum(D_[0][e] for e in v[j][1])
    T=[j for j in range(nm) if all(slk(j,D_)<=b for D_ in Ds)]; Fo=[e for e in ev if any(D_[0][e]>b for D_ in Ds)]
    need_ex={j for j in range(nm) if j not in set(T)}; need_fo=set(Fo); chosen=[]
    while need_ex or need_fo:
        best=max(Ds,key=lambda D_:len({j for j in need_ex if slk(j,D_)>b})+len({e for e in need_fo if D_[0][e]>b}))
        gain=({j for j in need_ex if slk(j,best)>b},{e for e in need_fo if best[0][e]>b})
        if not gain[0] and not gain[1]: break
        chosen.append(best); need_ex-=gain[0]; need_fo-=gain[1]
    global LAST_DUALS; LAST_DUALS=chosen
    return N,v,ev,T,Fo
def run(w,N=None,maxcuts=30,tlim=60):
    N,v,ev,T,Fo=setup(w,N); m=len(T)
    # rows in >= form:  G x >= g.   kinds: eq(+), eq(-), cap, ub, cover(>=1 for non-forced events)
    rows=[];rhs=[];desc=[]
    for e in ev:
        a=[1 if e in v[j][1] else 0 for j in T]
        if e in Fo: rows.append(a); rhs.append(1); desc.append(("eq+",e)); rows.append([-t for t in a]); rhs.append(-1); desc.append(("eq-",e))
        else: rows.append(a); rhs.append(1); desc.append(("cov",e))
    for p in EXCEPTIONAL:
        a=[-1 if (v[j][0]==p and v[j][2]=='e') else 0 for j in T]
        if any(a): rows.append(a); rhs.append(-1); desc.append(("cap",p))
    for k in range(m): a=[0]*m; a[k]=-1; rows.append(a); rhs.append(-1); desc.append(("ub",k))
    nbase=len(rows); cuts=[]
    def lp():
        G=np.array(rows,float); g=np.array(rhs,float)
        r=linprog(np.ones(m),A_ub=-G,b_ub=-g,bounds=(0,None),method="highs"); return r
    r=lp(); print(w,"N =",N,"| allowed masks",m,"| forced events",len(Fo),"| LP value",(round(r.fun,6) if r.status==0 else r.status),flush=True)
    for it in range(maxcuts):
        if r.fun>N+1e-7: break
        xs=r.x; R=len(rows); G=np.array(rows,float); g=np.array(rhs,float)
        # variables: t (R binary) | s (m integer) | k (int) | rr (binary)
        nv=R+m+2; cvec=np.zeros(nv); cvec[R:R+m]=xs; cvec[R+m]=-1; cvec[R+m+1]=-1     # minimise  sum s x* - k - rr  (= -violation)
        A=[];lo=[];hi=[]
        for j in range(m):          # sum_i G_ij t_i - 2 s_j = 0
            row=np.zeros(nv); row[:R]=G[:,j]; row[R+j]=-2; A.append(row); lo.append(0); hi.append(0)
        row=np.zeros(nv); row[:R]=g; row[R+m]=-2; row[R+m+1]=-1; A.append(row); lo.append(0); hi.append(0)   # sum g_i t_i = 2k + rr
        for a_,b_ in [(i,i2) for i in range(len(desc)) for i2 in range(len(desc)) if i<i2 and desc[i][0]=="eq+" and desc[i2][0]=="eq-" and desc[i][1]==desc[i2][1]]:
            row=np.zeros(nv); row[a_]=1; row[b_]=1; A.append(row); lo.append(0); hi.append(1)
        integ=np.ones(nv); lb=np.concatenate([np.zeros(R),-20*np.ones(m),[-60],[0]]); ub=np.concatenate([np.ones(R),20*np.ones(m),[60],[1]])
        mr=milp(cvec,constraints=LinearConstraint(np.array(A),lo,hi),integrality=integ,bounds=Bounds(lb,ub),options={"time_limit":tlim})
        if not mr.success or -mr.fun<1e-6: print("  no violated zero-half cut found (iteration",it,")"); break
        z=np.round(mr.x).astype(int); t=z[:R]; s=z[R:R+m]; k=int(z[R+m]); rr=int(z[R+m+1])
        rows.append([int(a) for a in s]); rhs.append(k+rr); desc.append(("cut",it)); cuts.append(dict(rows=[desc[i] for i in range(R) if t[i]],s=[int(a) for a in s],rhs=k+rr))
        r=lp(); print(f"  cut {it+1}: uses {int(t.sum())} rows, violation {-mr.fun:.3f}, new LP value {r.fun:.6f}",flush=True)
    print("final LP value",round(r.fun,6),"> N" if r.fun>N+1e-7 else "(not above N)")
    return N,v,ev,T,Fo,rows,rhs,desc,cuts,r
if __name__=="__main__": run(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else None)
