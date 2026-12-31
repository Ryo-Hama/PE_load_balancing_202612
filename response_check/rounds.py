"""Exact slot complexity. Requires only Python 3."""
from fractions import Fraction as F
from math import prod
import csv
from pathlib import Path
root=Path(__file__).resolve().parent

def optimum(n,r):
    m=(n+1)//2
    for s in range(r,m+r):
        q,b=divmod(s,r)
        rad=[q+1]*(r-b)+[q+2]*b
        if prod(rad)>=m:return s,rad
def dp(m,r):
    # Independent DP, capped state = how many prefix positions can be reached.
    v={1:0}
    for _ in range(r):
        u={}
        for k,c in v.items():
            for b in range(2,max(2,(m+k-1)//k)+1):
                j=min(m,k*b)
                u[j]=min(u.get(j,10**9),c+b-1)
        v=u
    return v[m]
def verify(m,rad):
    info=[{i} for i in range(m)]
    step=1
    for b in rad:
        new=[x.copy() for x in info]
        for j in range(1,b):
            seen=set()
            for i in range(j*step,m):
                src=i-j*step
                assert src not in seen and not new[i].intersection(info[src])
                seen.add(src);new[i].update(info[src])
        info=new;step*=b
        assert all(y==set(range(max(0,i+1-step),i+1)) for i,y in enumerate(info))
    assert all(len(y)==i+1 for i,y in enumerate(info))
front=[];grid=[]
for n in [40,96,272]:
    m=(n+1)//2
    cand=[]
    for r in range(1,(m-1).bit_length()+1):
        s,rad=optimum(n,r)
        assert dp(m,r)==s
        verify(m,rad);verify(n-m,rad)
        cand.append((s,r));front.append([n,r,s,' '.join(map(str,rad))])
    if n==272:
        print(cand)
        for speed in (10,100,1000):
            t=F(1024,speed*1000)
            for tau in (1,10,100):
                lo=7*t+F('0.03846')*tau;hi=7*t+F('0.03922')*tau
                crit=max((hi-s*t)/(r-1) for s,r in cand if r>=2)
                print(speed,tau,'1-round beats upper?',135*t>hi,'guard',float(crit))
                for us in (0,10,25,50,100,200,250,300,500,600,1000,2000,4000):
                    u,r=min((s*t+(r-1)*F(us,1000),r) for s,r in cand)
                    tag='local' if u>=hi else 'exact' if u<=lo else 'unresolved'
                    grid.append([speed,tau,us,r,float(u),float(lo),float(hi),tag])
for name,head,data in [('rounds','N rounds total_slots radices',front),('guard','Mbps service_ms barrier_us best_rounds exact_ms local_lb_ms local_ub_ms faster',grid)]:
    with (root/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(head.split());w.writerows(data)
