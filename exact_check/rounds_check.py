from itertools import combinations,product
from math import prod,comb
import csv
from pathlib import Path
old=Path('../response13')
if not old.exists():old=Path('../response_check')
def compositions(s,r):
 for cuts in combinations(range(1,s),r-1):
  yield tuple(y-x for x,y in zip((0,)+cuts,cuts+(s,)))
def protocol(n,caps):
 # Linear simulation: one independent formal variable per participant.
 seq=list(range(n))[::2],list(range(n))[1::2]
 forms=[1<<i for i in range(n)]
 stride=1
 for cap in caps:
  before=forms.copy()
  for k in range(1,cap+1):
   out=set();into=set()
   for group in seq:
    for src,dst in zip(group,group[k*stride:]):
     assert src not in out and dst not in into and not forms[dst]&before[src]
     out.add(src);into.add(dst);forms[dst]^=before[src]
  stride*=cap+1
 for g in seq:
  mask=0
  for v in g:
   mask|=1<<v
   assert mask==forms[v]
 if n<=14:
  for x in range(1<<n):
   D=sum((1 if i%2 else -1)*(-1)**((x&t).bit_count()) for i,t in enumerate(forms) if (x>>i)&1)
   assert abs(D)==x.bit_count()%2
with open('front.csv','w') as f:
 w=csv.writer(f);w.writerow('N rounds slots schedules_checked optimal_orders'.split())
 for n,r,s,rad in list(csv.reader(open(old/'rounds.csv')))[1:]:
  n,r,s=map(int,(n,r,s));count=ok=0
  for total in range(r,s+1):
   for v in compositions(total,r):
    count+=1
    if 2*prod(i+1 for i in v)>=n:
     assert total==s
     protocol(n,v);ok+=1
  assert ok and count==comb(s,r)
  caps=[int(t)-1 for t in rad.split()];assert sum(caps)==s and len(caps)==r
  protocol(n,caps);w.writerow([n,r,s,count,ok])
for n in range(1,15):
 protocol(n,[(n-1)//2]);protocol(n,[1,0,1,1])
print('ok')
