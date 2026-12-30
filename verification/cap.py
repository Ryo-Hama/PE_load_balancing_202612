# Verify a global cap on B's possible gain. Float only selects candidate multipliers.
import numpy as np, csv
from itertools import combinations
from math import comb
from functools import lru_cache
def prod(a,b):
 z=np.zeros(a.shape[:-1]+(a.shape[-1]+b.shape[-1]-1,),dtype=object)
 for j in range(a.shape[-1]):z[...,j:j+b.shape[-1]]+=a[...,j,None]*b
 return z
def hom(k):return np.array([comb(k,i) for i in range(k+1)],object)
def powq(i,k=4):return np.pad(hom(k-i),(0,i))
def transform(a,b):
 # homogeneous degree 9, denominator 10000
 return np.array([[sum(comb(i,k)*a**(i-k)*b**k*comb(9-i,j-k)*(10000-a)**(9-i-j+k)*(10000-b)**(j-k) for k in range(max(0,j-9+i),min(i,j)+1)) for j in range(10)] for i in range(10)],object)
def tables():
 seen=set()
 for s in range(0,65536,2):
  m=[0]*5;b=[[0]*5 for _ in range(4)]
  for i in range(16):
   f=1-2*((s>>i)&1);t=i.bit_count();m[t]+=f
   for k in range(4):
    if i>>k&1:b[k][t]+=f
    else:b[k][t+1]-=f
  seen.add((tuple(m),tuple(sorted(map(tuple,b)))))
 return np.array([m for m,b in seen],object),np.array([b for m,b in seen],object)
M,B=tables();R=hom(4);Q=np.array([1,0],object)
MM=prod(M,M)
H=prod(prod(R,R)-MM,hom(1))-prod(prod(B,B).sum(1),Q)
P=prod(prod(M,R),Q)
U=prod(prod(B,R),Q)
Z=prod(MM,Q)
def candidates(n):
 # U_A/p, homogenized to degree 9
 h=n//2;V=[2*powq(min(j,4))-R for j in range(h)]
 sm=sum(prod(x,x) for x in V)+2*sum(prod(V[j],R+V[i]) for i in range(h) for j in range(max(i-4,0),i))
 ring=n*hom(9)-2*np.pad(sm,(1,0))
 alt=np.zeros(10,object)
 for j in (1,3,5,7):alt[j-1]=n*comb(8,j)//8
 four=prod(alt[:8],hom(2))
 m=n//10*10 if n==40 else 80
 five=np.array([m*comb(10,j)//10 if j%2 else 0 for j in range(1,11)],object)+four*(n-m)//n
 return [np.array(list(map(int,x)),object) for x in [ring,four,five]]
def test(n,a,b,gain,w):
 # target 10000*LB_B >= (10000-gain)*U_A
 T=transform(a,b);A=min(candidates(n),key=lambda x:sum(x@T))
 p=(a+b)/20000;q=1-p;v=np.array([p**i*q**(9-i) for i in range(10)])
 h=H.astype(float)@v;u=abs(U.astype(float)@v).sum(1)
 if b<=1500:X=P;Y=np.broadcast_to(prod(prod(R,R),Q),Z.shape)
 else:X=Z;Y=Z
 x=X.astype(float)@v-u;y=Y.astype(float)@v
 def cost(l):return (h+(2*l/10000)*x-(l/10000)**2*y).min()
 L=0;D=10000
 while D-L>6:
  l=(2*L+D)//3;r=(L+2*D)//3
  if cost(l)<cost(r):L=l
  else:D=r
 t=max(range(L,D+1),key=cost)
 # exact integer check, coefficientwise absolute values
 F=(10**8*H+20000*t*X-t*t*Y)@T-20000*t*abs(U@T).sum(1)
 z=(n*F-10000*(10000-gain)*(A@T)).min()
 if z<=0:
  if b-a<=1: print('fail',n,a,b,gain,flush=True);raise ValueError()
  c=(a+b)//2;test(n,a,c,gain,w);test(n,c,b,gain,w)
 else:w.writerow([n,a,b,gain,t,('ring' if list(A)==list(candidates(n)[0]) else 'block45'),z])
with open('cap.csv','w') as f:
 w=csv.writer(f);w.writerow('N l r max_gain multiplier policy margin'.split())
 for n in [40,96]:
  for a,b,g in [(0,150,150 if n==40 else 35),(150,300,150 if n==40 else 0),(300,800,0),(800,1000,0),(1000,1500,0),(1500,3000,0)]:
   print(n,a,b,g,flush=True);test(n,a,b,g,w)
