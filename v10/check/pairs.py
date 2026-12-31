# Exhaustive local residual check on five independent input bits, d_i<=2.
from fractions import Fraction as F
from itertools import combinations,product
import csv
from math import prod,ceil
def residual(i,I):
 sig=[]
 for f in product([-1,1],repeat=2**len(I)):
  X=[x[i]*f[sum(x[j]<<k for k,j in enumerate(I))] for x in bits]
  mu=sum(w*y for w,y in zip(weights,X))
  slope={j:sum(w*y*(10*x[j]-p[j]) for x,y,w in zip(bits,X,weights))*10//(p[j]*(10-p[j])) for j in I+(i,)}
  R=[10*(scale*y-mu)-sum(c*(10*x[j]-p[j]) for j,c in slope.items()) for y,x in zip(X,bits)]
  assert sum(w*r for w,r in zip(weights,R))==0
  assert all(sum(w*r*x[j] for w,r,x in zip(weights,R,bits))==0 for j in range(5))
  sig.append(R)
 return sig
bits=list(product((0,1),repeat=5));scale=10**5
for p in [[1,2,3,1,2],[3,1,2,2,3],[1,1,1,1,1]]:
 weights=[prod(y if z else 10-y for y,z in zip(p,x)) for x in bits]
 def tables(i):
  return {I:residual(i,I) for k in range(3) for I in combinations(sorted(set(range(5))-{i}),k)}
 A=tables(0);B=tables(1);stats=[0]*4
 for I,X in A.items():
  for J,Y in B.items():
   shared=len(set(I+(0,))&set(J+(1,)))
   direct=int(1 in I)+int(0 in J)
   for u,v in product(X,Y):
    val=F(abs(sum(w*r*s for w,r,s in zip(weights,u,v))),scale**3*100)
    bound=F(max(p),10)
    assert (not val if shared<=1 else val**2<=bound**(4-direct))
    stats[0 if shared<=1 else direct+1]+=1
 print(p,stats)
# explicit nonempty NDCS graph and K for the ring
for n,d,S in [(40,5,[0,1,3,7,17,28]),(96,8,[0,1,3,7,12,20,30,46,61]),(192,9,[0,1,6,10,23,26,34,41,53,55])]:
 for k in range(1,d+1):
  assert len({(i-j)%n for i,j in product(S[:k+1],repeat=2) if i!=j})==k*(k+1)
  assert 1 in S[:k+1]
# exact scaling test. The A parity term at N=96 is added back before scaling.
for row in csv.DictReader(open('double.csv')):
 if F(row['gap_exact'])<=0:continue
 m=int(row['M']);a=F(10*m,672);b=F(m,48)-a
 A=F(next(r['A_exact'] for r in csv.DictReader(open('results.csv')) if int(r['M'])==m))
 L=A+F(row['gap_exact'])
 assert A<F(69,10)<L
 U=A+F(25,2*m)*(1-((1-2*a)*(1-2*b))**48)
 V=L+F(25,2*m)
 if m==16:assert U<F(15,2)<V-F(25,6*m)
 assert U<F(77,10)<V-F(25,26*m)
 print(m,float(U),float(V),float(V-U),float((V-U)*m/50/(F(m,64))))
