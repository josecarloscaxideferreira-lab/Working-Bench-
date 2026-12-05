import signal, json, math, itertools
from audit_masks import *
from stageC_lib import build
print("L =",L,flush=True); assert L==12
src=open("verify_L10.py").read(); exec(src[src.index("def feasible"):src.index("class S5")])
class TO(Exception): pass
signal.signal(signal.SIGALRM,lambda s,f:(_ for _ in ()).throw(TO()))
for w in ("999999999999","111111111111","777777777777"):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d)
    nord=sum(1 for p,m,k in v if k=='o'); nexc=sum(1 for p,m,k in v if k=='e')
    try:
        signal.alarm(80); r=feasible(v,ev,set(range(len(v))),set(),set(EXCEPTIONAL),len(ev)); signal.alarm(0)
        print(w,f"masks: {nord} ordinary, {nexc} exceptional | exhaustive branching search finds an integer cover:",r,flush=True)
    except TO: print(w,"search timed out",flush=True)
