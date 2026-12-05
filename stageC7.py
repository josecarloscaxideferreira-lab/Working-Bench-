import json, itertools
from inspect_counting import data, lab
from audit_masks import EXCEPTIONAL
T=json.load(open("stageC5_table.json"))
def core_of(w,N): return [tuple(map(int,x.split(":"))) for r in T if r["word"]==w and r["N"]==N for x in r["core"]]
def maxcov(v,al,fo,C,k,c7,c13):
    """max # of core events covered by <=k allowed masks: forced events covered <=1x, <=1 mask per exceptional prime;
       branch: prime-7 mask = c7 (None => none allowed), prime-13 mask = c13 (None => none allowed)."""
    Cs=set(C); rest=[j for j in al if not (v[j][2]=='e' and v[j][0] in (7,13))]
    ch=[j for j in (c7,c13) if j is not None]
    def okset(chosen,j):
        p,m,kk=v[j]
        if kk=='e' and any(v[i][2]=='e' and v[i][0]==p for i in chosen): return False
        return all(not(e in fo and any(e in v[i][1] for i in chosen)) for e in m)
    base=[]
    for j in ch:
        if not okset(base,j): return -1
        base.append(j)
    rest=sorted(rest,key=lambda j:-len(set(v[j][1])&Cs)); best=[0]
    def rec(i,chosen,cov):
        best[0]=max(best[0],len(cov))
        if len(chosen)>=k or i>=len(rest): return
        ub=len(cov)+sum(len(set(v[j][1])&Cs-cov) for j in rest[i:i+(k-len(chosen))])
        if ub<=best[0]: return
        for t in range(i,len(rest)):
            j=rest[t]
            if okset(chosen,j): rec(t+1,chosen+[j],cov|(set(v[j][1])&Cs))
    cov0=set()
    for j in base: cov0|=set(v[j][1])&Cs
    rec(0,list(base),cov0); return best[0]
def table(w,N):
    d,ev,v,al,fo,b=data(w,N); C=core_of(w,N)
    p7=[j for j in al if v[j][2]=='e' and v[j][0]==7]; p13=[j for j in al if v[j][2]=='e' and v[j][0]==13]
    print(f"\n### {w}  level N={N}  (core {len(C)} events; allowed {len(al)}; forced exact-once {len(fo)})")
    print(f"{'branch':14} {'k='+str(N):>6} {'k='+str(N+1):>6}   (need {len(C)} to cover the core)")
    for name,c7,c13 in [("neither",[None],[None]),("7 only",p7,[None]),("13 only",[None],p13),("both",p7,p13)]:
        r=[max([maxcov(v,al,fo,C,k,a,c) for a in c7 for c in c13]) for k in (N,N+1)]
        print(f"{name:14} {r[0]:>6} {r[1]:>6}")
    # event flexibility d(e): masks covering e, split (other primes | prime 7 | prime 13)
    print("event flexibility d(e) = (#other-prime masks, #prime-7, #prime-13):")
    row=[]
    for e in C:
        o=sum(1 for j in al if e in v[j][1] and not(v[j][2]=='e' and v[j][0] in (7,13)))
        a=sum(1 for j in p7 if e in v[j][1]); c=sum(1 for j in p13 if e in v[j][1]); row.append((lab(e),o,a,c))
    print("  "+"  ".join(f"{l}:({o},{a},{c})" for l,o,a,c in row))
for w,N in [("193193",7),("379379",7),("379379",8)]: table(w,N)
