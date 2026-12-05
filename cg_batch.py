import json, math, time, io, contextlib, sys
from fractions import Fraction as F
import cg_search as cs
c=cs.c
pos=sorted([w for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]>math.ceil(F(r["q_lp"])) and F(r["q_lp"]).denominator==1],key=lambda w:c[w]["q_dp"])
print(len(pos),"L=10 gap classes with integral q_LP",flush=True)
res=json.load(open("cg_batch.json")) if __import__("os").path.exists("cg_batch.json") else {}
t0=time.time()
for w in pos:
    if w in res or time.time()-t0>235: continue
    buf=io.StringIO()
    try:
        with contextlib.redirect_stdout(buf): out=cs.run(w,maxcuts=12,tlim=30)
        N=out[0]; val=out[-1].fun; ncut=len(out[8])
        res[w]={"N":N,"ncuts":ncut,"lp_after":round(val,6),"proved":bool(val>N+1e-7)}
    except Exception as ex: res[w]={"error":str(ex)[:80]}
    json.dump(res,open("cg_batch.json","w"))
from collections import Counter
print("done",len(res),"of",len(pos),"| proved by zero-half cuts:",sum(1 for r in res.values() if r.get("proved")),"| cuts used:",dict(Counter(r["ncuts"] for r in res.values() if r.get("proved"))),"| not proved/errors:",[(w,r) for w,r in res.items() if not r.get("proved")][:5])
