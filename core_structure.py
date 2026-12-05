import json, math, sys
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build
import cores_general as cg
c=json.load(open(f"census_L{L}.json")); lab=lambda e:f"{e[0]}:{e[1]}"
def show(w):
    r=c[w]; q=F(r["q_lp"]); N=math.ceil(q); d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v)
    D_=cg.collect_duals(v,ev,q); b=N-q
    sl=lambda j,Dl:1+(Dl[1][v[j][0]] if v[j][2]=='e' else 0)-sum(Dl[0][e] for e in v[j][1])
    al={j for j in range(nm) if all(sl(j,Dl)<=b for Dl in D_)}; fo={e for e in ev if any(Dl[0][e]>b for Dl in D_)}
    caps=set(EXCEPTIONAL); C=list(ev)
    for e in list(C):
        T=[x for x in C if x!=e]
        if not cg.feasible(v,T,al,fo,caps,N): C=T
    Cs=set(C)
    print(f"\n{w}: q_LP {q}, level N={N}, core {len(C)} events (= N+{len(C)-N}); allowed masks {len(al)}, forced events {len(fo)}/{len(ev)}")
    inter=[(len(set(v[j][1])&Cs),v[j][0],v[j][2],len(v[j][1]),len({e for e in v[j][1] if e in fo})) for j in sorted(al) if set(v[j][1])&Cs]
    print(" masks meeting the core: (|M∩C|, prime, kind, |M|, |M∩forced|):",sorted(inter,reverse=True))
    multi=[(i,p,k) for i,p,k,s,f in inter if i>=2]
    print(" masks covering >=2 core events:",len(multi),multi)
for w in sys.argv[1:]: show(w)
