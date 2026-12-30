from fractions import Fraction as F
import csv,math
from itertools import product
def half(i):return F((i+1)//2,2)
def lo(k,a):
 # after conditioning on all other bits, an odd slope has magnitude 1 or >=3
 return k*a*(1-a)+(max(0,F(1,2)-k*(F(1,2)-a))**2 if k%2 else 0)
def ub(k,m,n,a,b):
 r=2*a*(1-a);s=k-m;t=k-2*s
 # assign plus/minus within pair groups and singletons. t is even. s odd leaves one pair to balance
 bias=min(abs((s-2*i)*r+(t-2*j)*a+(n-k-2*l)*b) for i in range(s+1) for j in range(t+1) for l in [(n-k)//2])
 return s*r*(1-r)+t*a*(1-a)+(n-k)*b*(1-b)+bias**2
with open('outcomes.csv','w') as f:
 w=csv.writer(f);w.writerow('n a b B_certified B_at_least10pct A_certified unknown'.split())
 for n,k in [(40,8),(96,16)]:
  C=[list(map(int,row)) for row in list(csv.reader(open('sets%d.csv'%n)))[1:]]
  assert all(p==c and d<=m for p,c,m,d,v in C)
  for i in (500,499,495,490,480,475,450,400):
   a=F(i,1000);b=k*(F(1,2)-a)/(n-k)
   D={m:ub(k,m,n,a,b) for m in range(k//2,k+1)}
   B=sum(v for p,c,m,d,v in C if lo(p,a)>D[m])
   sig=sum(v for p,c,m,d,v in C if 9*lo(p,a)>=10*D[m])
   A=sum(v for p,c,m,d,v in C if half(d)>half(c)) if not b else 0
   w.writerow([n,float(a),float(b),B,sig,A if not b else 'NA',20000-A-B if not b else 'NA'])
  diff=[(half(d)-half(c),v) for p,c,m,d,v in C]
  print(n,'B-A lower',sum(x*v for x,v in diff)/20000,'mean upper A',sum(half(c)*v for p,c,m,d,v in C)/20000)
  # test null E[B_lower-A_upper]<=0. X>=-k/4
  assert min(x for x,v in diff)>=-k/4
  E=math.prod((1+F(1,5)*x)**v for x,v in diff)
  print('log10 e',math.log10(E.numerator)-math.log10(E.denominator))
  assert E>10**8
  # homogeneous A feasible vs B dual at mean
  p=F(k,2*n);q=1-p
  u=sum(num*(1-(1-2*p)**(2*r))/4 for num,r in ([(8,5)] if n==40 else [(16,5),(4,4)]))
  # B point certificate with exact rational via simple integer representation
  lam=F(3345 if n==40 else 3784,10000)
  z=1/p;assert z.denominator==1;z=int(z)
  weights=[(z-1)**(4-j.bit_count()) for j in range(16)]
  bmat=[[w if j>>h&1 else -w//(z-1) for j,w in enumerate(weights)] for h in range(4)]
  def cert(s):
   dot=lambda v:sum(a*b for a,b in zip(s,v))
   x=F(dot(weights),z**4);b=[F(dot(v),z**4) for v in bmat]
   return (1-x*x)/q-sum(y*y for y in b)+2*lam*(x-sum(map(abs,b)))-lam**2
  l=n*p*q*min(cert((1,)+s) for s in product((1,-1),repeat=15))
  assert l>u
  print('uniform',n,float(u),float(l),float(100*(1-u/l)))
