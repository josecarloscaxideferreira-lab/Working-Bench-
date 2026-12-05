import signal, json, math, os, time
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build
assert L==10
src=open("verify_L10.py").read(); exec(src[src.index("def feasible"):src.index("class S5")])
signal.signal(signal.SIGALRM,lambda s,f:(_ for _ in ()).throw(TimeoutError()))
c=json.load(open("census_L10.json"))
pos=sorted([w for w,r in c.items() if r["status"]=="lp_feasible" and r["q_dp"] is not None and r["q_dp"]>math.ceil(F(r["q_lp"]))],key=lambda w:c[w]["q_dp"])
res=json.load(open("verify_L10_all.json")) if os.path.exists("verify_L10_all.json") else {}
t0=time.time()
for w in pos:
    if w in res or time.time()-t0>255: continue
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); q=c[w]["q_dp"]
    try:
        signal.alarm(25); lo=not feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),q-1); signal.alarm(0); res[w]="confirmed" if lo else "REFUTED"
    except TimeoutError: res[w]="timeout"
    json.dump(res,open("verify_L10_all.json","w"))
from collections import Counter
print(len(pos),"eps>0 classes; processed",len(res),dict(Counter(res.values())))
