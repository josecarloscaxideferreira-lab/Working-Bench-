import json, math, itertools, sys
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build
from cores_general import collect_duals
c=json.load(open(f"census_L{L}.json")); lab=lambda e:f"{e[0]}:{e[1]}"
def exact_cover_sizes(w):
    r=c[w]; q=F(r["q_lp"]); assert q.denominator==1; N=int(q)
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); nm=len(v); D_=collect_duals(v,ev,q)
    sl=lambda j,Dl:1+(Dl[1][v[j][0]] if v[j][2]=='e' else 0)-sum(Dl[0][e] for e in v[j][1])
    al=[j for j in range(nm) if all(sl(j,Dl)==0 for Dl in D_)]; fo={e for e in ev if any(Dl[0][e]>0 for Dl in D_)}
    big=[j for j in al if len(v[j][1])>=3]; two=[j for j in al if len(v[j][1])==2]; one=[j for j in al if len(v[j][1])==1]
    res=set()
    for rr in range(len(big)+1):
        for S in itertools.combinations(big,rr):
            used=set(); exc=set(); ok=True
            for j in S:
                p,m,k=v[j]
                if k=='e':
                    if p in exc: ok=False;break
                    exc.add(p)
                if used&{e for e in m if e in fo} : ok=False;break
                used|={e for e in m if e in fo}
            if not ok: continue
            rem=len(fo)-sum(len(v[j][1]&fo) for j in S)
            res.add((tuple(sorted(len(v[j][1]) for j in S)),rem))
    return N,len(al),len(fo),sorted(len(v[j][1]) for j in al),sorted(res)
for w in sys.argv[1:]:
    N,na,nf,sizes,res=exact_cover_sizes(w)
    print(f"{w}: N={N}, usable masks {na}, forced events {nf}; sizes of usable masks {sizes}")
    print("   (sizes of big masks chosen, #forced events left for size<=2 masks):",res)
