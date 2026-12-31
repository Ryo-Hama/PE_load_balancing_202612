from fractions import Fraction as F
from math import comb,ceil,isqrt
import csv
def moments(n,d,p,q,block):
 S={0:(1,0,0)}
 for i in range(n):
  T={}
  for word,(w,x,y) in S.items():
   sign=(-1)**word.bit_count()
   for flag,r in [(0,q-p),(1,p)]:
    a=0 if block and (i+1)%(d+1)==0 else (2*word+flag)%(2**d)
    j,k,l=T.get(a,(0,0,0)); s=sign*flag
    T[a]=j+w*r,k+(x+s*w)*r,l+(y+2*s*x+s*s*w)*r
  S=T
 W,X,Y=map(sum,zip(*S.values()));assert W==q**n
 return F(W*Y-X*X,W*W)
def calc(n,m,d):
 Q=14*n;D=2*d+2
 def value(x,block):
  a=m*(20+x)
  return 2*(moments(n//4,d,a,Q,block)+moments(n//4,d,28*m-a,Q,block))
 # polynomial on z in [0,1], sampled also at integer extrapolation nodes
 vals=[value(i,False) for i in range(D+2)]
 coeff=[F(0)]*(D+1);term=[F(1)]
 for i in range(D+1):
  for k,y in enumerate(term):coeff[k]+=vals[0]*y
  vals=[y-x for x,y in zip(vals,vals[1:])]
  term=[(x-i*y)/(i+1) for x,y in zip([F(0)]+term,term+[F(0)])]
 assert vals==[0]
 upper=max(sum(coeff[j]*F(comb(k,j),comb(D,j)) for j in range(k+1)) for k in range(D+1))
 prob=F(0)
 for p in [F(20*m,Q),F(8*m,Q)]:
  for i in range(n//2):prob+=p*(1-2*prob)
 return [(y-prob)*25/m for y in [value(0,True),upper]]
R={}
for row in csv.DictReader(open('degrees.csv')):
 key=tuple(int(row[x]) for x in ('N','M','d'))
 R[key]=[F(row['exact_'+j]) for j in 'LBS']
for row in csv.DictReader(open('results.csv')):
 R[int(row['N']),int(row['M']),4]=[F(row['class_exact']),F(row['A_exact']),None]
def pairs(n,m,z):
 p=F(3*m,2*n);w=m*max(0,z)/50
 v=w*w/p**3
 return ceil(w/p),isqrt(ceil(v)-1)+1 if v else 0
for r in csv.reader(open('summary.csv')):
 if r[0]=='N':continue
 n,m,d=map(int,r[:3]);l,b,s=R[n,m,d];x,y=calc(n,m,d)
 assert b==x and (y==s if s is not None else float(y)==float(r[5]))
 u=min(x,y);ks=(*pairs(n,m,l-F(15,2)),*pairs(n,m,l-u))
 assert ks==tuple(map(int,r[-4:]))
 assert (l>u)==(d>=2)
 print(n,m,d,'checked',*ks,flush=True)
with open('double.csv','w') as f:
 w=csv.writer(f);w.writerow('N M d 2d upper lower gap pairs_any pairs_no_reciprocal gap_exact'.split())
 for (n,m,d),(L,B,S) in sorted(R.items()):
  if (n,m,2*d) not in R:continue
  U=B if S is None else min(S,B);ll=R[n,m,2*d][0];delta=ll-U
  w.writerow([n,m,d,2*d,float(U),float(ll),float(delta),*pairs(n,m,delta),delta])
for r in csv.DictReader(open('large.csv')):
 x,d,t,l,v=map(F,r.values());a=3*x/2;b=x/2
 h=(a*(1-a)+b*(1-b))/2;u=(a*a+b*b)/2
 if t>0:assert 4*l*l*d*a<(1-a)*(1-t*t)*(1-2*l)**2
 assert 4*(d+1)*(h*l*(2-l)-d*u*l*l*(1+t)/(1+t-2*l))==v>1
 assert 4*h>u/h and 64*h>3+15*u/h
with open('asym.csv','w') as f:
 w=csv.writer(f);w.writerow('density v c d_sufficient limiting_ratio'.split())
 for x in [F(1,10),F(1,12),F(5,32),F(1,6)]:
  v=x-5*x*x/4;c=x/v-1
  assert 4*v>2*c
  d=ceil((3-4*v)/(4*v-2*c))
  assert 4*(d+1)*v>=3+2*d*c
  w.writerow([x,v,c,d,2*v/c])
