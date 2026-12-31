import csv,math
from fractions import Fraction as F
from certify import upper
from itertools import combinations
rules={(40,5):[0,1,3,7,17,28],(96,8):[0,1,3,7,12,20,30,46,61],(192,9):[0,1,6,10,23,26,34,41,53,55]}
for (n,d),s in rules.items():
 for k in range(1,d+1):
  O=[{(i-x)%n for x in s[:k+1]} for i in range(n)]
  assert all(len(z)==k+1 and (i-1)%n in z for i,z in enumerate(O))
  assert max(len(u&v) for u,v in combinations(O,2))==1
  assert all(sum(i in r for r in O)==k+1 for i in range(n))
data={}
for x in csv.DictReader(open('degrees.csv')):
 key=tuple(int(x[j]) for j in ('N','M','d'))
 data[key]=list(map(F,[x['exact_L'],x['exact_B'],x['exact_S']]))
for x in csv.DictReader(open('results.csv')):
 n,m=int(x['N']),int(x['M'])
 u,s=upper(n,m,4)
 assert u==F(x['A_exact'])
 data[n,m,4]=[F(x['class_exact']),u,s]
assert len(data)==32
def needed(L,T,n,m):
 a=F(3*m,2*n)
 b=max(0,L-T)*m/50
 # no reciprocal: k^2 a^3 >= b^2
 k=0
 while k*k*a**3<b*b:k+=1
 return math.ceil(b/a),k
with open('summary.csv','w') as f:
 w=csv.writer(f);w.writerow('N M d class_lower_ms block_ms sliding_ms better_ms gap_ms target7.5 pairs_any7.5 pairs_nonrecip7.5 pairs_any_match pairs_nonrecip_match'.split())
 for (n,m,d),(L,B,S) in sorted(data.items()):
  U=min(B,S)
  assert (U<L)==(d>=2)
  t=F(15,2)
  vals=[n,m,d,*map(float,[L,B,S,U,L-U]),'separated' if U<=t<L else 'open',*needed(L,t,n,m),*needed(L,U,n,m)]
  print(n,m,d,*[round(float(v),3) for v in (L,U,L-U)],*vals[8:]);w.writerow(vals)
