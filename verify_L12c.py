import signal, json, math
from audit_masks import *
from stageC_lib import build
assert L==12
src=open("verify_L10.py").read(); exec(src[src.index("def feasible"):src.index("class S5")])
class TO(Exception): pass
signal.signal(signal.SIGALRM,lambda s,f:(_ for _ in ()).throw(TO()))
c=json.load(open("census_L12_sample.json"))
for w in ("177777793193","173797971793"):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); q=c[w]["q_dp"]
    nord=sum(1 for p,m,k in v if k=='o')
    try:
        signal.alarm(125); lo=not feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),q-1); signal.alarm(0)
        print(w,"q_LP",c[w]["q_lp"],"q_DP(MILP)",q,f"({nord} ordinary masks) | exhaustive search: no cover with <= {q-1} masks:",lo,flush=True)
    except TO: print(w,"q_LP",c[w]["q_lp"],"q_DP(MILP)",q,"| independent search timed out (lower bound not independently confirmed)",flush=True)
