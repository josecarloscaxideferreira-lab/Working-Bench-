import json, itertools
from fractions import Fraction as F
from inspect_counting import data, lab
from audit_masks import EXCEPTIONAL

def report(w,N):
    d,ev,v,al,fo,b=data(w,N)
    print(f"\n### {w}, level N={N}, budget {b}; allowed {len(al)}, forced {len(fo)}/18")
    big=[j for j in al if len(v[j][1])>=3]
    print(" masks of size >=3:",[(v[j][0],'E' if v[j][2]=='e' else 'o',len(v[j][1])) for j in big])
    # pairwise compatibility among big masks (overlap on forced event OR same exceptional prime)
    for a,c in itertools.combinations(big,2):
        same=(v[a][0]==v[c][0] and v[a][2]=='e' and v[c][2]=='e'); ov=[lab(e) for e in v[a][1]&v[c][1] if e in fo]
        print(f"   {v[a][0]}{len(v[a][1])} vs {v[c][0]}{len(v[c][1])}: {'SAME PRIME' if same else ('overlap '+str(ov) if ov else 'COMPATIBLE')}")
    return d,ev,v,al,fo,b
for w,N in [("193193",7),("177177",8),("379379",7)]: report(w,N)

# arithmetic certificate: all sizes of allowed masks, exact cover => sum |M| = 18.  enumerate achievable (a-multiset) -> min #masks
def min_masks_by_size(w,N):
    d,ev,v,al,fo,b=data(w,N); assert len(fo)==18
    sizes={}
    best=None
    # enumerate compatible subsets of the size>=3 masks (small), then fill remaining with size-2 masks
    big=[j for j in al if len(v[j][1])>=3]
    two=[j for j in al if len(v[j][1])==2]
    res=set()
    for r in range(len(big)+1):
        for S in itertools.combinations(big,r):
            ok=True; used=set(); exc=set()
            for j in S:
                p,m,k=v[j]
                if k=='e':
                    if p in exc: ok=False;break
                    exc.add(p)
                if used&set(m): ok=False;break
                used|=set(m)
            if not ok: continue
            rem=18-sum(len(v[j][1]) for j in S)
            if rem>=0 and rem%2==0: res.add((tuple(sorted(len(v[j][1]) for j in S)),rem//2))
    return sorted(res)
for w,N in [("193193",7),("177177",8),("379379",7)]:
    print(f"\n{w}: (sizes of >=3 masks used, #size-2 masks needed) consistent with sum=18:",min_masks_by_size(w,N))
