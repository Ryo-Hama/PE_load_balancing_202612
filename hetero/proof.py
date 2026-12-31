"""Conditional covariance for reverse direction; direct pair sums for forward direction."""
import numpy as np,csv,itertools as it
from fractions import Fraction as F
from math import prod,comb
from functools import lru_cache
W=10**10
def rules(n,plan):
 q=n//4
 l=[0,3]+[6]*(q-2);h=[0,3]+[6,2,2,6]*2 if n==40 else ([0,3,6]*q)[:q]
 return h+([15-i for i in l+h] if plan=='X' else [15-i for i in h+l])+l
def y(t,x,b,c):return x*(1 if t&(8>>(2*b+c)) else -1)
@lru_cache(None)
def upper(t,p):
 z=F(0)
 for i,T in enumerate(t):
  for k in range(3):
   j=(i-k)%len(t);S=t[j];v=F(0)
   for u in it.product([0,1],repeat=k+3):
    f=y(T,*u[:3]);g=y(S,*u[k:])
    if f*g:v+=f*g*prod(p[i-l] if b else 1-p[i-l] for l,b in enumerate(u))
   def mean(i):
    a,b,c=p[i],p[i-1],p[i-2]
    return a*sum(y(t[i],1,r,s)*(b if r else 1-b)*(c if s else 1-c) for r,s in it.product(range(2),repeat=2))
   z+=(1+(k>0))*(v-mean(i)*mean(j))
 return z
# evaluations at z=j/6 -> exact inverse Bernstein matrix
V=[[F(comb(6,k)*j**k*(6-j)**(6-k),6**6) for k in range(7)]+[F(j==k) for k in range(7)] for j in range(7)]
for j in range(7):
 V[j]=[x/V[j][j] for x in V[j]]
 for k in range(7):
  if j!=k:V[k]=[x-V[k][j]*u for x,u in zip(V[k],V[j])]
def bern(v):return [sum(x*u for x,u in zip(row[7:],v)) for row in V]
signs=np.array(list(it.product([-1,1],repeat=4)),dtype=object)
@lru_cache(None)
def components(p,q,r):
 u=signs@np.array([(1-q)*(1-r),(1-q)*r,q*(1-r),q*r],dtype=object)
 return p-(p*u)**2,u,p*((signs[:,2]-signs[:,0])*(1-r)+(signs[:,3]-signs[:,1])*r),p*((signs[:,1]-signs[:,0])*(1-q)+(signs[:,3]-signs[:,2])*q)
@lru_cache(None)
def tensors(keys):
 samples=[]
 for key in keys:
  prev,a,b,c,d,e,f=key
  v,u,l,r=components(d,c,f)
  samples.append([v,2*c*(1-c)*np.outer(components(c,b,e)[1],l),2*d*(1-d)*np.outer(components(b,a,d)[3],u),2*c*(1-c)*np.outer(components(a,prev,c)[3],l)])
 coeffs=[]
 for mat in zip(*samples):
  coeffs.append([np.array((v*W)//1,dtype='int64') for v in bern(mat)])
 return [v[None,None,None,:]+x[None,None,:,:]+y[None,:,None,:]+z[:,None,None,:] for v,x,y,z in zip(*coeffs)]
def period(costs):
 h=np.zeros((16,)*3,dtype='int64')
 best=-10**18
 for _ in range(4):
  old=h
  for c in costs:h=(h[...,None]+c).min(0)
  best=max(best,int((h-old).min()))
 return F(best,W)
def run(n,m,plan):
 high=([1,0,1,0] if plan=='X' else [1,1,0,0]);t=tuple(rules(n,plan))
 ps=[tuple(F(m*(120+z if high[i//(n//4)] else 48-z),84*n) for i in range(n)) for z in range(7)]
 assert all(sum(p)==m for p in ps)
 ub=bern([upper(t,p) for p in ps])
 matrices=[tensors(tuple(tuple(p[(i+j)%n] for j in range(-4,3)) for p in ps)) for i in range(n)]
 lb=[period(x) for x in zip(*matrices)]
 odd=(1-prod(1-2*x for x in ps[0]))/2
 return ub,lb,odd
if __name__=='__main__':
 with open('twolevel.csv','w') as f:
  w=csv.writer(f);w.writerow('N M plan upper_ms lower_ms gap_ms upper_J lower_J'.split())
  for n,m in [(40,4),(96,15),(96,16),(272,51)]:
   for plan in 'XY':
    a,b,o=run(n,m,plan);up=25*(max(a)-o)/m;lo=25*(min(b)-F(1,2))/m
    print(n,m,plan,float(up),float(lo),float(lo-up),flush=True)
    assert up<11<lo
    w.writerow([n,m,plan,(up*1000).__ceil__()/1000,(lo*1000).__floor__()/1000,((lo-up)*1000).__floor__()/1000,' '.join(map(str,a)),' '.join(map(str,b))])
