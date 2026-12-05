"""Chvatal-Gomory cuts with multipliers in {0,1/k,...,(k-1)/k} for k in KS, iterated; attempts the budget>=1 'second level' problems."""
import json, math, sys, time
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
import cg_search as cs
from audit_masks import *
def build_rows(w,N):
    N,v,ev,T,Fo=cs.setup(w,N); m=len(T); rows=[];rhs=[]
    for e in ev:
        a=[1 if e in v[j][1] else 0 for j in T]
        if e in Fo: rows+=[a,[-t for t in a]]; rhs+=[1,-1]
        else: rows.append(a); rhs.append(1)
    for p in EXCEPTIONAL:
        a=[-1 if (v[j][0]==p and v[j][2]=='e') else 0 for j in T]
        if any(a): rows.append(a); rhs.append(-1)
    for k in range(m): a=[0]*m; a[k]=-1; rows.append(a); rhs.append(-1)
    return N,m,rows,rhs,len(Fo)
def lp(rows,rhs,m):
    G=np.array(rows,float); g=np.array(rhs,float)
    return linprog(np.ones(m),A_ub=-G,b_ub=-g,bounds=(0,None),method="highs")
def find_cut(rows,rhs,m,xs,k,tlim):
    R=len(rows); G=np.array(rows,float); g=np.array(rhs,float); nv=R+m+2   # mult(R) | s(m) | K | z
    cvec=np.zeros(nv); cvec[R:R+m]=xs; cvec[R+m]=-1; cvec[R+m+1]=-1
    A=[];lo=[];hi=[]
    for j in range(m):
        row=np.zeros(nv); row[:R]=G[:,j]; row[R+j]=-k; A.append(row); lo.append(0); hi.append(0)
    # sum m_i g_i = k K + r, 0<=r<=k-1, z=1 iff r>0 :   r = sum m g - k K ;  z <= r <= (k-1) z
    row=np.zeros(nv); row[:R]=g; row[R+m]=-k; row[R+m+1]=-(k-1); A.append(row); lo.append(-np.inf); hi.append(0)     # r <= (k-1) z
    row=np.zeros(nv); row[:R]=g; row[R+m]=-k; row[R+m+1]=-1; A.append(row); lo.append(0); hi.append(np.inf)           # r >= z
    row=np.zeros(nv); row[:R]=g; row[R+m]=-k; A.append(row); lo.append(0); hi.append(k-1)                                  # 0 <= r <= k-1
    lb=np.concatenate([np.zeros(R),-30*np.ones(m),[-80],[0]]); ub=np.concatenate([(k-1)*np.ones(R),30*np.ones(m),[80],[1]])
    mr=milp(cvec,constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(nv),bounds=Bounds(lb,ub),options={"time_limit":tlim})
    if not mr.success or -mr.fun<1e-6: return None
    z=np.round(mr.x).astype(int); return [int(a) for a in z[R:R+m]], int(z[R+m])+int(z[R+m+1]), -mr.fun
def attempt(w,N,KS=(2,3,4,5,6),maxcuts=12,tlim=20,budget=60):
    N,m,rows,rhs,nf=build_rows(w,N); r=lp(rows,rhs,m); t0=time.time(); used=[]
    for it in range(maxcuts):
        if r.status!=0 or r.fun>N+1e-7: break
        for k in KS:
            if time.time()-t0>budget: break
            cut=find_cut(rows,rhs,m,r.x,k,tlim)
            if cut: rows.append(cut[0]); rhs.append(cut[1]); used.append((k,round(cut[2],3))); r=lp(rows,rhs,m); break
        else: break
        if time.time()-t0>budget: break
    return N,nf,m,used,(None if r.status!=0 else round(r.fun,4))
if __name__=="__main__":
    for w in sys.argv[1:]:
        c=cs.c; q=F(c[w]["q_lp"]); N=math.ceil(q)+1
        N,nf,m,used,val=attempt(w,N)
        print(f"{w}: q_LP {q}, second level N={N}, allowed {m}, forced {nf}: cuts {used}, final LP bound {val}",("-> PROVED" if (val is None or val>N+1e-7) else "-> not above N"),flush=True)
