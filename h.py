from fractions import Fraction as F
from audit_masks import *
def chk(ws,alpha,beta):
    d=tuple(int(c) for c in ws); o,e=generate_masks(d)
    a={x:F(0) for x in event_list(d)}
    for k,v in alpha.items(): assert k in a,k; a[k]=F(v)
    b={p:F(0) for p in EXCEPTIONAL}; 
    for k,v in beta.items(): b[k]=F(v)
    bad=[]
    for p,ms in e.items():
        for m in ms:
            if sum(a[x] for x in m)>b[p]: bad.append(('exc',p,sorted(m)))
    for p,m in o.items():
        if sum(a[x] for x in m)>0: bad.append(('ord',p,sorted(m)))
    return bad, sum(a.values())-sum(b.values())
print(chk("111111",{(2,7):1,(3,7):2,(4,7):2,(5,7):1},{11:3,37:2}))
print(chk("191919",{(0,7):1,(2,7):1,(4,7):1},{13:1,37:1}))
al={}
for i in range(5): al[(i,1)]=F(5,4); al[(i,9)]=F(3,4)
al[(5,1)]=F(5,4)
print(chk("777777",al,{7:2,11:F(15,4),13:2,37:F(5,2)}))
print(chk("999999",{(2,3):1,(3,3):2,(4,3):2,(5,3):1},{11:3,37:2}))
