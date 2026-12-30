from fractions import Fraction as F
import csv
from collections import defaultdict
def point(n,j):
 k=8 if n==40 else 16;M=8 if n==40 else 20
 a=F(j,480);b=(F(1,2)-a)*k/(n-k)
 x=(1-2*a)**k*(1-2*b)**(n-k)
 # ceil(A_upper * 10^9)
 l=0;r=10**10
 while l<r:
  m=(l+r)//2;y=1-F(4*m,M*10**9)
  if y<=0 or y**(M//2)<=x:r=m
  else:l=m+1
 return a/b,F(l,10**9)
W=defaultdict(dict)
for name in ['all','selected']:
 for row in list(csv.reader(open(name+'.csv')))[1:]:
  x,j,t=map(int,row);n=x if name=='all' else 96
  ratio,u=point(n,j+1)
  lower=F(t,10**15)-F(400*n,8*480**2)
  W[x][j]=[ratio,lower,u]
with open('bands.csv','w') as f:
 w=csv.writer(f);w.writerow(['population_or_id','j','ratio_through','B_lower','A_upper','A_gain_floor_pct'])
 for x,v in W.items():
  stop=None
  for j,(r,l,u) in sorted(v.items()):
   if stop is None and l<=u:stop=j
   w.writerow([x,j,str(r),float(l),float(u),float(100*(1-u/l))])
  n=x if x in [40,96] else 96
  print(x,stop,float(point(n,stop or max(v)+1)[0]),'worst gain to r3',min(float(100*(1-u/l)) for j,(r,l,u) in v.items() if j<(103 if n==40 else 90)))
