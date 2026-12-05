"""Exact (no-SciPy) library for Stage C2."""
import itertools
from fractions import Fraction as F
import numpy as np
from audit_masks import *

def build(d):
    o,e = generate_masks(d)
    return [(p,frozenset(m),'o') for p,m in o.items()]+[(p,frozenset(m),'e') for p,ms in e.items() for m in ms]

def check_dual(v,ev,q,w,lam):
    """exact: w:{event:F}, lam:{p:F}. returns True iff dual feasible with objective == q."""
    if any(x<0 for x in w.values()) or any(x<0 for x in lam.values()): return False
    for p,m,k in v:
        if sum(w[e] for e in m)-(lam[p] if k=='e' else 0)>1: return False
    return sum(w.values())-sum(lam.values())==q

def check_primal(v,ev,q,y):
    if any(x<0 for x in y): return False
    for e in ev:
        if sum(y[j] for j,(p,m,k) in enumerate(v) if e in m)<1: return False
    for p in EXCEPTIONAL:
        if sum(y[j] for j,(pp,m,k) in enumerate(v) if pp==p and k=='e')>1: return False
    return sum(y)==q

def derive(v,ev,duals):
    """duals: list of (w,lam). returns (excluded mask idx, forced event set, positive-slack info)."""
    excl=set(); forced=set()
    for w,lam in duals:
        for j,(p,m,k) in enumerate(v):
            if 1+(lam[p] if k=='e' else 0)-sum(w[e] for e in m)>0: excl.add(j)
        for e in ev:
            if w[e]>0: forced.add(e)
    return excl,forced

def min_cover(v,ev,allowed,forced,exact):
    n=len(ev); idx={e:i for i,e in enumerate(ev)}
    bm=lambda m:sum(1<<idx[e] for e in m)
    Fb=sum(1<<idx[e] for e in forced) if exact else 0
    full=(1<<n)-1; INF=99
    S=np.arange(1<<n,dtype=np.int64)
    dp=np.full(1<<n,INF,dtype=np.int16); dp[0]=0
    for j in sorted(allowed):
        p,m,k=v[j]
        if k!='o': continue
        mb=bm(m); ok=S[(S&(mb&Fb))==0]
        new=dp.copy(); np.minimum.at(new,ok|mb,dp[ok]+1); dp=new
    groups=[[0]+[bm(v[j][1]) for j in sorted(allowed) if v[j][0]==p and v[j][2]=='e'] for p in EXCEPTIONAL]
    best=INF
    for combo in itertools.product(*groups):
        u=0; ok=True
        for mb in combo:
            if u&mb&Fb: ok=False;break
            u|=mb
        if not ok: continue
        need=full&~u
        cond=((S&need)==need)&((S&u&Fb)==0)
        c=dp[cond]
        if c.size: best=min(best,sum(1 for mb in combo if mb)+int(c.min()))
    return best if best<INF else None

def exact_rank(rows):
    import sympy
    return sympy.Matrix(rows).rank() if rows else 0

# ---------- Stage C3 additions ----------
def min_cover_w(v,ev,allowed,forced,exact):
    """Like min_cover but returns (best, witness mask-index list)."""
    n=len(ev); idx={e:i for i,e in enumerate(ev)}
    bm=lambda m:sum(1<<idx[e] for e in m)
    Fb=sum(1<<idx[e] for e in forced) if exact else 0
    full=(1<<n)-1; INF=99
    S=np.arange(1<<n,dtype=np.int64)
    dp=np.full(1<<n,INF,dtype=np.int16); dp[0]=0
    items=[j for j in sorted(allowed) if v[j][2]=='o']; snaps=[dp.copy()]
    for j in items:
        mb=bm(v[j][1]); ok=S[(S&(mb&Fb))==0]
        new=dp.copy(); np.minimum.at(new,ok|mb,dp[ok]+1); dp=new; snaps.append(dp.copy())
    groups=[[(None,0)]+[(j,bm(v[j][1])) for j in sorted(allowed) if v[j][0]==p and v[j][2]=='e'] for p in EXCEPTIONAL]
    best=INF; arg=None
    for combo in itertools.product(*groups):
        u=0; ok=True
        for j,mb in combo:
            if u&mb&Fb: ok=False;break
            u|=mb
        if not ok: continue
        need=full&~u
        cond=np.nonzero(((S&need)==need)&((S&u&Fb)==0))[0]
        if cond.size==0: continue
        k=cond[np.argmin(dp[cond])]; c=int(dp[k])
        if c>=INF: continue
        tot=c+sum(1 for j,mb in combo if j is not None)
        if tot<best: best=tot; arg=(combo,int(k),c)
    if arg is None: return None,None
    combo,s,c=arg; wit=[j for j,mb in combo if j is not None]
    for t in range(len(items),0,-1):
        j=items[t-1]; mb=bm(v[j][1]); prev=snaps[t-1]
        if prev[s]==c: continue
        cand=np.nonzero((prev==c-1)&((S|mb)==s)&((S&mb&Fb)==0))[0]
        assert cand.size; wit.append(j); s=int(cand[0]); c-=1
    assert s==0 and c==0
    return best,sorted(wit)

def check_cover(v,ev,wit,size=None,allowed=None,forced=None):
    """verify witness against ORIGINAL constraints (and optional tight-family restrictions)."""
    if len(set(wit))!=len(wit): return False
    if size is not None and len(wit)!=size: return False
    for e in ev:
        if not any(e in v[j][1] for j in wit): return False
    for p in EXCEPTIONAL:
        if sum(1 for j in wit if v[j][0]==p and v[j][2]=='e')>1: return False
    if allowed is not None and not set(wit)<=set(allowed): return False
    if forced is not None:
        for e in forced:
            if sum(1 for j in wit if e in v[j][1])!=1: return False
    return True

def rank_info(rows,ncols):
    """exact Gaussian elimination over Fractions: returns (rank, indices of independent rows)."""
    basis=[]; piv=[]; indep=[]
    for i,r in enumerate(rows):
        r=[F(x) for x in r]
        for (b,pc) in zip(basis,piv):
            if r[pc]!=0:
                f=r[pc]/b[pc]; r=[x-f*y for x,y in zip(r,b)]
        nz=[k for k,x in enumerate(r) if x!=0]
        if nz: basis.append(r); piv.append(nz[0]); indep.append(i)
    return len(basis),indep

def check_rank_certificate(rows,ncols,cert):
    """cert={'basis_rows':[...],'null_basis':[[...]...]}: rank = len(basis_rows) proven by independence of those rows
    (rank >= r) and n-r independent vectors annihilated by every row (rank <= r)."""
    br=cert["basis_rows"]; Z=[[F(x) for x in z] for z in cert["null_basis"]]
    r=len(br)
    rr,_=rank_info([rows[i] for i in br],ncols)
    if rr!=r: return None
    for z in Z:
        for row in rows:
            if sum(F(a)*b for a,b in zip(row,z))!=0: return None
    zr,_=rank_info(Z,ncols) if Z else (0,[])
    if zr!=len(Z) or len(Z)!=ncols-r: return None
    return ncols-r
