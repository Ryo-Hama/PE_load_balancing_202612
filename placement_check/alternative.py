from math import comb,prod,factorial
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
def hist(k,n):
 def rec(l,r,row):
  if l==k:
   h=row+[r]
   ways=factorial(n)*prod(comb(k,i)**u for i,u in enumerate(h))//prod(map(factorial,h))
   yield sum(i*u for i,u in enumerate(h)),h,ways
  else:
   for z in range(r+1):yield from rec(l+1,r-z,row+[z])
 return rec(0,n,[])
def run(m):
 # packed homogeneous coefficients in (1-z,z) over the entire interval
 R=1<<180;Q=14*96;one=(1+R)*Q
 a=m*(20+21*R);b=m*(8+7*R)
 # independent parity recursion, unnormalized odd and even mass
 T={}
 for k in (1,5):
  for j in range(k+1):
   o,e=0,1
   for p in [a]*j+[b]*(k-j):o,e=o*(one-p)+e*p,e*(one-p)+o*p
   T[j,k]=o*one**(5-k)
 A=defaultdict(list)
 for z,h,w in hist(1,1): A[z].append((h,w))
 count=weight=0;best=F(0);scale=one**5
 for z,h,w in hist(5,19):
  for g,v in A[48-z]:
   count+=1;weight+=v*w
   # exact signed total second moment from each block, alternating signs
   mean=sq=0;s=1;done=False
   for j,k in [(0,1),(1,1)]+[(u,5) for u in range(6)]:
    t=T[j,k];n=(h if k==5 else g)[j]
    if k==5 and n and s==-1 and not done:
     sq+=t*scale-2*t*mean;mean-=t;n-=1;done=True
    sq+=n*t*scale
    if n%2:
     sq+=2*s*t*mean-(n-1)*t*t
     mean+=s*t;s=-s
    else:sq-=n*t*t
   assert s==-1 and done
   for i in range(11):
    q=sq%R;sq//=R
    assert 0<=q<=400*comb(10,i)*Q**10<R
    if q*best.denominator>best.numerator*comb(10,i):best=F(q,comb(10,i));arg=(h,g,i)
   assert sq==0
 assert weight==comb(96,48)
 odd=(1-((1-F(20*m,7*96))*(1-F(8*m,7*96)))**48)/2
 U=(best/Q**10-odd)*25/m
 print(m,count,weight,arg,float(U),U,flush=True)
 assert U>0
for m in (15,16,18,20,22,24):run(m)
