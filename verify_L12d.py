import signal, json
from audit_masks import *
from stageC_lib import build
assert L==12
src=open("verify_L10.py").read(); exec(src[src.index("def feasible"):src.index("class S5")])
c=json.load(open("census_L12_sample.json")); w="191919191919"; d=tuple(map(int,w)); v=build(d); ev=event_list(d)
signal.signal(signal.SIGALRM,lambda s,f:(_ for _ in ()).throw(TimeoutError()))
try:
    signal.alarm(120); lo=not feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),8); hi=feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),9); signal.alarm(0)
    print(w,"q_LP",c[w]["q_lp"],"s_min",c[w]["s_min"],"| no cover with <=8 masks:",lo,"| cover with <=9 exists:",hi)
except TimeoutError: print(w,"timed out")
