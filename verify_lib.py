from fractions import Fraction
from collections import defaultdict
from audit_masks import generate_masks, event_list, EXCEPTIONAL

def Q(v): return Fraction(str(v))
def pk(s): i,e=s.split(":"); return (int(i),int(e))
def mw(mask,w): return sum((w[e] for e in mask),Fraction(0))

def verify_optimality_certificate(d,cert,max_support=2):
    ordinary,exceptional=generate_masks(d); events=event_list(d)
    admissible={(p,frozenset(m)) for p,m in ordinary.items()}
    for p,ms in exceptional.items():
        for m in ms: admissible.add((p,frozenset(m)))
    prim=defaultdict(Fraction)
    for row in cert["primal"]:
        p=int(row["p"]); m=frozenset(pk(x) for x in row["mask"]); v=Q(row["value"])
        if v<0: raise AssertionError("negative primal")
        if (p,m) not in admissible: raise AssertionError(f"inadmissible mask p={p}")
        prim[p,m]+=v
    for e in events:
        if sum(v for (p,m),v in prim.items() if e in m)<1: raise AssertionError(f"event {e} uncovered")
    for p in EXCEPTIONAL:
        if sum(v for (pp,m),v in prim.items() if pp==p and m in {frozenset(x) for x in exceptional[p]})>1:
            raise AssertionError(f"capacity exceeded p={p}")
    po=sum(prim.values(),Fraction(0))
    w={e:Fraction(0) for e in events}
    for k,v in cert["dual"]["weights"].items():
        e=pk(k)
        if e not in w: raise AssertionError("unknown event")
        w[e]=Q(v)
    lam={p:Fraction(0) for p in EXCEPTIONAL}
    for k,v in cert["dual"]["penalties"].items():
        if int(k) not in lam: raise AssertionError("bad penalty prime")
        lam[int(k)]=Q(v)
    if any(x<0 for x in w.values()) or any(x<0 for x in lam.values()): raise AssertionError("negative dual")
    supp={p for p,x in lam.items() if x>0}
    if len(supp)>max_support: raise AssertionError(f"{len(supp)} positive penalties")
    for p,ms in exceptional.items():
        for m in ms:
            if mw(m,w)-lam[p]>1: raise AssertionError(f"exc dual fails p={p}")
    for p,m in ordinary.items():
        if mw(m,w)>1: raise AssertionError(f"ord dual fails p={p}")
    do=sum(w.values(),Fraction(0))-sum(lam.values(),Fraction(0))
    if po!=do: raise AssertionError(f"gap {po} vs {do}")
    if po!=Q(cert["objective"]): raise AssertionError("objective mismatch")
    return {"objective":str(po),"support":sorted(supp)}

def verify_farkas_certificate(d,cert):
    ordinary,exceptional=generate_masks(d); events=event_list(d)
    a={e:Fraction(0) for e in events}
    for k,v in cert["alpha"].items():
        e=pk(k)
        if e not in a: raise AssertionError("unknown event")
        a[e]=Q(v)
    b={p:Fraction(0) for p in EXCEPTIONAL}
    for k,v in cert["beta"].items(): b[int(k)]=Q(v)
    if any(x<0 for x in a.values()) or any(x<0 for x in b.values()): raise AssertionError("negative multiplier")
    for p,ms in exceptional.items():
        for m in ms:
            if mw(m,a)>b[p]: raise AssertionError(f"exc fails p={p}")
    for p,m in ordinary.items():
        if mw(m,a)>0: raise AssertionError(f"ord fails p={p}")
    gap=sum(a.values(),Fraction(0))-sum(b.values(),Fraction(0))
    if gap<=0: raise AssertionError("gap not positive")
    return {"gap":str(gap)}
