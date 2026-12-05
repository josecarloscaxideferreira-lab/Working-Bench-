import signal, json
from audit_masks import *
from stageC_lib import build
assert L==10
src=open("verify_L10.py").read(); exec(src[src.index("def feasible"):src.index("class S5")])
signal.signal(signal.SIGALRM,lambda s,f:(_ for _ in ()).throw(TimeoutError()))
c=json.load(open("census_L10.json"))
for w in ("1173333997","1193119917"):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); q=c[w]["q_dp"]; nord=sum(1 for p,m,k in v if k=='o')
    try:
        signal.alarm(130); lo=not feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),q-1); signal.alarm(0)
        print(w,"q_LP",c[w]["q_lp"],"q_DP(MILP)",q,f"({nord} ordinary masks) | exhaustive search: no cover with <= {q-1} masks:",lo,flush=True)
    except TimeoutError: print(w,"q_LP",c[w]["q_lp"],"q_DP(MILP)",q,"| search timed out (not independently confirmed)",flush=True)
