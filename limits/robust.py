from fractions import Fraction as Q
from math import comb
import csv
src=open('audit.py').read().split('winners={}')[0]
exec(src)
lines=sum([open(data+x).readlines() for x in ['policies','extpol','fixedpol','boost']],[])
rows=list(csv.DictReader(open(data+'certified.csv')))
with open("robust.csv","w") as f:
 w=csv.writer(f);w.writerow(['id','row','lo','hi','rlo','rhi','gain_pct_floor','wait_per_job_floor'])
 for key in [40021,40028,4391,40014]:
  for base in ([350,400] if key in (40021,40028) else [425]):
   ix=min((i for i,r in enumerate(rows) if int(r['id'])==key and Q(r['a'])==Q(base,1000)),key=lambda i:Q(rows[i]['upper_B']))
   n,t,i,_,*p=lines[ix].split();n=int(n);H=set(samples[key]);k=len(H);c=n//k-1
   P=poly(n,H,list(map(int,p)));s=len(rows[ix]['packing'].split())
   def coeff(l,r):
    # Bernstein coefficients by forward differences
    a=[];b=[]
    for j in range(11):
     x=l+(r-l)*j/10
     a.append(P(x,(Q(1,2)-x)/c));b.append(s*x*(1-x))
    def convert(y):
     Z=[Q(0)]*11;M=[Q(1)]
     for h in range(11):
      for u,z in enumerate(M):
       for j in range(u,11):Z[j]+=y[0]*z*Q(comb(j,u),comb(10,u))
      M=[(10*x-h*v)/(h+1) for x,v in zip([Q(0)]+M,M+[Q(0)])]
      y=[v-u for u,v in zip(y,y[1:])]
     return Z
    return list(zip(convert(a),convert(b)))
   for radius in (0,5,10,20,25):
    l=Q(base-radius,1000);r=Q(base+radius,1000)
    z=coeff(l,r);g=min(1-x/y for x,y in z);d=min(y-x for x,y in z)/(2*k)
    if g>0:w.writerow([key,ix,l,r,2*c*l/(1-2*l),2*c*r/(1-2*r),int(g*1000000)/10000,int(d*10**7)/10**7])
