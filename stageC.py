import numpy as np, math
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from audit_masks import *
from gen_certs import build, solve
TOL=1e-7
def analyse(w):
    d=tuple(map(int,w)); ev=event_list(d); v=build(d); ne=len(ev); nv=ne+5; nm=len(v)
    q=solve(d,EXCEPTIONAL)[0].fun
    Aub=[];bub=[]
    for p,m,k in v:
        r=[0.0]*nv
        for e in m: r[ev.index(e)]=1.0
        if k=='e': r[ne+EXCEPTIONAL.index(p)]=-1.0
        Aub.append(r); bub.append(1.0)
    Aub.append([-1.0]*ne+[1.0]*5); bub.append(-(q-TOL))
    # events that carry weight in some optimal dual
    Epos=[]
    for i,e in enumerate(ev):
        c=[0.0]*nv; c[i]=-1.0
        r=linprog(c,A_ub=Aub,b_ub=bub,bounds=(0,ne+5),method="highs")
        if r.success and -r.fun>1e-6: Epos.append(i)
    # masks that can have zero slack in all optimal duals?  mask usable iff slack==0 in EVERY optimal dual -> max slack = 0
    usable=[]
    for j,(p,m,k) in enumerate(v):
        c=[0.0]*nv
        for e in m: c[ev.index(e)]+=1.0
        if k=='e': c[ne+EXCEPTIONAL.index(p)]-=1.0
        r=linprog(c,A_ub=Aub,b_ub=bub,bounds=(0,ne+5),method="highs")   # minimize mask weight-lambda -> maximize slack
        slack=1-(r.fun if r.success else 1)
        if r.success and slack<=1e-6: usable.append(j)
    def mi(masks,exact_once,target):
        A=[];lo=[];hi=[]
        for i,e in enumerate(ev):
            A.append([1.0 if (j in masks and e in v[j][1]) else 0.0 for j in range(nm)])
            lo.append(1.0); hi.append(1.0 if (exact_once and i in Epos) else np.inf)
        for p in EXCEPTIONAL:
            A.append([1.0 if (j in masks and v[j][0]==p and v[j][2]=='e') else 0.0 for j in range(nm)]); lo.append(0); hi.append(1)
        ub=np.array([1.0 if j in masks else 0.0 for j in range(nm)])
        r=milp(np.ones(nm),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(nm),bounds=Bounds(0,ub))
        return round(r.fun) if r.success else None
    U=set(usable)
    return dict(word=w,q=q,nmasks=nm,n_usable=len(U),n_Epos=len(Epos),
        cover_with_usable=mi(U,False,None),exactonce_with_usable=mi(U,True,None),
        qDP=mi(set(range(nm)),False,None),
        usable_by_prime={p:sum(1 for j in U if v[j][0]==p) for p in sorted({v[j][0] for j in U}) if p in EXCEPTIONAL or True} if False else None)
for w in ["113113","193193","379379","177177","377377","779779"]:
    print(analyse(w),flush=True)
