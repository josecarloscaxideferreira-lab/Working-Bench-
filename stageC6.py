"""Stage C6: (a) epsilon/tight/relaxed/core/u_min table for the 21 period-three classes; (b) 379379 N=8 four-branch analysis."""
import json, math, itertools
import numpy as np
from fractions import Fraction as F
from audit_masks import *
from stageC_lib import build
R=json.load(open("stageC3_records.json"))
core={"113113":3,"119119":3,"173173":3,"177177":9,"179179":3,"193193":8,"379379":"8 (N=7), 14 (N=8)","799799":4}   # from stageC5_report.txt
def umin(v,ev,usable):
    n=len(ev); idx={e:i for i,e in enumerate(ev)}; bm=lambda m:sum(1<<idx[e] for e in m)
    full=(1<<n)-1; INF=10**8; S=np.arange(1<<n,dtype=np.int64)
    dp=np.full(1<<n,INF,dtype=np.int64); dp[0]=0
    for j,(p,m,k) in enumerate(v):
        if k!='o': continue
        c=1000+(0 if j in usable else 1); mb=bm(m)
        new=dp.copy(); np.minimum.at(new,S|mb,dp+c); dp=new
    groups=[[(0,0)]+[(bm(v[j][1]),1000+(0 if j in usable else 1)) for j,(pp,m,k) in enumerate(v) if pp==p and k=='e'] for p in EXCEPTIONAL]
    best=INF
    for combo in itertools.product(*groups):
        u=0;c=0
        for mb,cc in combo: u|=mb;c+=cc
        need=full&~u; best=min(best,c+int(dp[((S&need)==need)].min()))
    return best//1000,best%1000
print(f"{'word':7} {'q_LP':>5} {'ceil':>4} {'q_DP':>4} {'eps':>3} {'tight':>5} {'relax':>5} {'c_min':>18} {'u_min':>5}")
for w,r in sorted(R.items()):
    d=tuple(map(int,w)); v=build(d); ev=event_list(d); q=F(r["q_lp"]); c=math.ceil(q); dp=r["q_dp"]
    cnt,u=umin(v,ev,set(r["usable_masks"])); assert cnt==dp
    print(f"{w:7} {str(q):>5} {c:>4} {dp:>4} {dp-c:>3} {str(r['tight_family_min']):>5} {str(r['relaxed_tight_min']):>5} {str(core.get(w,'-')):>18} {u:>5}")
# (b) 379379 N=8
from inspect_counting import data
from stageC5 import analyse
d,ev,v,al,fo,b=data("379379",8); a=analyse("379379",8,R["379379"]); C=set(tuple(map(int,x.split(":"))) for x in a["core"])
cm={j:frozenset(v[j][1])&C for j in al}
p7=[j for j in al if v[j][2]=='e' and v[j][0]==7]; p13=[j for j in al if v[j][2]=='e' and v[j][0]==13]
rest=[j for j in al if j not in p7 and j not in p13]
def best(c7,c13,k=8):
    top=0
    for a7 in c7:
        for a13 in c13:
            fx=[j for j in (a7,a13) if j is not None]
            for S in itertools.combinations(rest,min(k-len(fx),len(rest))):
                u=set()
                for j in fx+list(S): u|=cm[j]
                top=max(top,len(u))
    return top
print("BRANCH 379379 N=8 core events",len(C))
for name,c7,c13 in [("neither",[None],[None]),("prime-7 only",p7,[None]),("prime-13 only",[None],p13),("both",p7,p13)]:
    print(f"BRANCH {name}: max core events covered by 8 masks = {best(c7,c13)} (need {len(C)})")
