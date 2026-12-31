from fractions import Fraction as F
from math import comb,prod,gcd
from itertools import combinations_with_replacement
from collections import Counter
for n,S in [(96,[0,1,3,7,12,20,30,46,61]),(192,[0,1,4,13,28,33,47,54,64,70,72]),(272,[i for i in range(272) if i%17==pow(3,i,17)][:15])]:
 S=[(t-S[0])%n for t in S]; assert gcd(n,*S)==1 and len({(x-y)%n for x in S for y in S if x!=y})==len(S)*(len(S)-1)
 print(n,S)
for line in open('repeat'):
 if not line.startswith('original'):assert line in open('more').readlines()
def v(m):
 Q=14*96
 # direct product of parity means, via integer interpolation
 rows=[r for r in combinations_with_replacement(range(6),19) if sum(r) in (47,48)]
 assert len(rows)==2330
 signs=[1,-1]+[-1,1]*9
 vals=[]
 for z in range(11):
  a=Q-2*m*(20+z);b=Q-2*m*(8-z)
  t=[a**i*b**(5-i) for i in range(6)]
  col=[]
  for r in rows:
   y=[(a if sum(r)==47 else b)*Q**4]+[t[i] for i in r]
   col.append(20*Q**10-sum(i*i for i in y)+sum(i*j for i,j in zip(y,signs))**2)
  vals.append(col)
 # certify all coefficients of max - polynomial via Newton expansion
 import numpy as np
 V=np.array(vals,dtype=object); P=np.zeros_like(V); b=[F(1)]
 for i in range(11):
  for k,c in enumerate(b):P[k]+=int(c*3628800)*V[0]
  V=np.diff(V,axis=0);b=[(x-i*y)/(i+1) for x,y in zip([0]+b,b+[0])]
 M=max(vals[1])
 for i in range(11):
  assert max(sum(comb(10-k,i-k)*P[k] for k in range(i+1)))<=M*3628800*comb(10,i)
 J=F(M,4*Q**10)
 odd=lambda z:(1-(F(Q-2*m*(20+z),Q)*F(Q-2*m*(8-z),Q))**48)/2
 U=(J-odd(0))*25/m
 assert U==F(next(l for l in open('alt.log') if l.startswith(str(m)+' ')).split()[-1])
 print(m,float(U),float((J-odd(1))*25/m))
for m in (15,16,18,20,22,24):v(m)
p=F(1,4);q=F(1,12)
J=sum(n*(1-((1-2*p)**j*(1-2*q)**(k-j))**2)/4 for n,k,j in [(12,5,2),(4,5,3),(4,4,3)])
e=(J-(1-((1-2*p)*(1-2*q))**48)/2)*25/16
assert e>F(69,10)
print('counterexample',float(e))
