import json, math, time, io, contextlib, sys
from fractions import Fraction as F
import cg_search as cs
c=cs.c
pos=sorted([w for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]>math.ceil(F(r["q_lp"])) and F(r["q_lp"]).denominator>1],key=lambda w:c[w]["q_dp"])
print(len(pos),"L=10 gap classes with integral q_LP",flush=True)
res=json.load(open("cg_batch_frac.json")) if __import__("os").path.exists("cg_batch_frac.json") else {}
t0=time.time()
for w in pos:
    if w in res or time.time()-t0>235: continue
    lv={}
    for Nn in range(math.ceil(F(c[w]['q_lp'])),c[w]['q_dp']):
        buf=io.StringIO()
        try:
            with contextlib.redirect_stdout(buf): out=cs.run(w,N=Nn,maxcuts=14,tlim=30)
            val=out[-1].fun; lv[Nn]={'ncuts':len(out[8]),'lp_after':(round(val,6) if val is not None else None),'proved':(val is None) or bool(val>Nn+1e-7)}
        except Exception as ex: lv[Nn]={'error':str(ex)[:80]}
    res[w]=lv
    json.dump(res,open("cg_batch_frac.json","w"))
from collections import Counter
print('done',len(res),'of',len(pos));
for w,lv in res.items(): print(' ',w,c[w]['q_lp'],'->',c[w]['q_dp'],lv)
