"""Regenerate previous optimal schedules by enumerating factorizations of the achieved reach."""
import csv,math
def split(y,r):
 if r==1:
  if y>=2:yield (y,)
  return
 for a in range(2,y//(2**(r-1))+1):
  if y%a==0:
   for rest in split(y//a,r-1):yield (a,)+rest
checked=0
for row in csv.DictReader(open('../exact_check/front.csv')):
 n,r,s,_,cnt=map(int,row.values())
 maxspan=(1+s//r)**(r-s%r)*(2+s//r)**(s%r)
 feasible=[v for m in range(n//2,maxspan+1) for v in split(m,r) if sum(v)-r<=s]
 assert len(feasible)==cnt
 for v in feasible:
  assert sum(v)-r==s
  # Every backward path has unique distance expressed in mixed-radix digits.
  dist=[sum(((i//math.prod(v[:j]))%a)*math.prod(v[:j]) for j,a in enumerate(v)) for i in range(math.prod(v))]
  assert sorted(dist)==list(range(math.prod(v))) and len(dist)>=n//2
  checked+=1
assert checked==129
print(checked)
