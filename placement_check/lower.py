# Independent verification. Homogeneous polynomials as arrays, no bit packing.
from fractions import Fraction as F
from itertools import product
from math import comb
import csv,numpy as np
def arr(x):return np.array(x,dtype=object)
mul=np.convolve
def elevate(x,k):return mul(x,arr([comb(k,i) for i in range(k+1)]))
def mass(q,inputs):
 L={0:arr([1])}
 for p,w in inputs:
  R={}
  for t,v in L.items():
   for j,x in ((t,q-p),(t+w,p)):
    R[j]=R.get(j,0)+mul(v,x)
  L=R
 return L
def cases(d,t,P,q,ll):
 if d<4:
  inputs=[(P[int(j<t)],1<<j) for j in range(d)]
  L=mass(q,inputs)
  others=[mass(q,inputs[:j]+inputs[j+1:]) for j in range(d)]
  for s in product((-1,1),repeat=1<<d):
   mu=sum(s[k]*v for k,v in L.items())
   z=0; b=0
   for j,(p,w) in enumerate(inputs):
    g=sum((s[k+w]-s[k])*v for k,v in others[j].items())
    var=mul(p,q-p)
    z+=mul(var,abs(g))*ll[int(j<t)]
    b+=mul(var,mul(g,g))
   yield mu,z,b
 else:
  for i,j in product(range(t+1),range(d-t+1)):
   inputs=[(P[1],ll[1])]*i+[(P[1],-ll[1])]*(t-i)+[(P[0],ll[0])]*j+[(P[0],-ll[0])]*(d-t-j)
   L=mass(q,inputs)
   center=sum(p*w for p,w in inputs)
   # traverse in ascending order, i.e. start with +1 signs
   M=sum(L.values()); total=sum(M)
   Z=0;med=None
   yield M,arr([0]*(d+2)),0
   for rank in sorted(L):
    M=M-2*L[rank]
    Z=Z+2*mul(L[rank],center-q*rank)
    if med is None and sum(M)<0:med=rank
    yield M,Z,0
   assert all(Z==0) and sum(M)==-total
   yield arr([0]*(d+1)),mul(q,sum(abs(k-med)*v for k,v in L.items())),0
def lp(X,Y,d):
 # primal LP: at vertex one of two classes uses single type, other <=2 types
 R=[]
 for A,B in [(X,Y),(Y,X)]:
  for t,a in enumerate(A):
   z=d-t
   R.append(F(a+B[z]))
   for i in range(z):
    for j in range(z+1,d+1):
     R.append(a+F((j-z)*B[i]+(z-i)*B[j],j-i))
 return min(R)
def piece(n,m,d,ll,c,base=40,den=28):
 Q=den*n; q=arr([Q,Q]); W=100000
 a=arr([m*(base+c),m*(base+1+c)])
 P=[arr([2*den*m]*2)-a,a]
 v=[mul(p,q-p) for p in P]
 M=elevate(arr([Q**d]),d);R=mul(M,M)
 best=[[],[]]
 for t in range(d+1):
  B=[None,None]
  for mu,Z,b in cases(d,t,P,q,ll):
   mm=mul(mu,mu)
   absolute=mul(mu if sum(mu)>=0 else -mu,M)
   for h in range(2):
    p=P[h];l=ll[h]
    z=mul(v[h],2*W*l*absolute-l*l*R)-2*W*mul(p,mul(M,Z))
    if d<4:z+=W**2*(mul(mul(p,q),R-mm)-mul(mul(p,p),b))
    else:z+=W**2*mul(v[h],R-mm)
    B[h]=z if B[h] is None else np.minimum(B[h],z)
  for h in range(2):best[h].append(B[h])
 D=2*d+2
 return min(lp(list(X),list(Y),d)/(2*comb(D,k)*Q**D*W**2) for k,(X,Y) in enumerate(zip(zip(*best[0]),zip(*best[1]))))
def evaluate(n,m,d,ll):
 return min(piece(n,m,d,ll,c) for c in range(2))
def run():
 for row in csv.DictReader(open('extra.csv')):
  d=int(row['d']);v=evaluate(40,4,d,[29500,26000]);assert v==F(row['L_per_source']) and v>F(1,4*d+4)
  print('extra',d,v,flush=True)
 params={}
 for f in ['trial.log','small.log']:
  for line in open(f):
   d,n,m,H,L,*_=line.split()
   params[int(n),int(m),int(d)]=[int(F(x)*100000) for x in (L,H)]
 for row in reversed(list(csv.DictReader(open('degrees.csv')))):
  n,m,d=[int(row[k]) for k in ('N','M','d')]
  B=(n*evaluate(n,m,d,params[n,m,d])-F(1,2))*25/m
  print(n,m,d,B,B==F(row['exact_L']),flush=True)
  assert B==F(row['exact_L'])
if __name__=='__main__':run()
