import json, math, time, io, contextlib
from fractions import Fraction as F
import cg_search as cs
c=cs.c
ws=sorted([w for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]-math.ceil(F(r["q_lp"]))>=2])
print(len(ws),"classes with eps=2:",ws,flush=True)
t0=time.time()
for w in ws:
    N=math.ceil(F(c[w]["q_lp"]))+1
    if time.time()-t0>230: break
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf): out=cs.run(w,N=N,maxcuts=25,tlim=40)
    val=out[-1].fun
    print(w,"q_LP",c[w]["q_lp"],"second level N =",N,"| cuts",len(out[8]),"| allowed",len(out[3]),"forced",len(out[4]),"| LP after cuts",None if val is None else round(val,4),"| proved" if (val is None or val>N+1e-7) else "| NOT proved",f"{time.time()-t0:.0f}s",flush=True)
