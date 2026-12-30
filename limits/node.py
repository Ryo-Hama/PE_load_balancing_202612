import csv
def rows(n):
 I=[[] for _ in range(n)]
 for size,g,u,v in list(csv.reader(open("../matched/edges.csv")))[1:]:
  if g=="B" and int(size)==n:I[int(v)].append(int(u))
 return I
import numpy as np,csv
from scipy.optimize import linprog
X=np.arange(16)[:,None]>>np.arange(4)&1
F=1.-2.*(np.arange(0,65536,2)[:,None]>>np.arange(16)&1)
def tables(a,b):
 T=[]
 for t in range(5):
  P=np.array([a]*t+[b]*(4-t));v=P*(1-P);w=np.prod(np.where(X,P,1-P),axis=1)
  M=F@w;Z=F@((X-P)*w[:,None])
  for p in [a,b]:
   s=p*(1-p);V=p*(1-M*M)-p**2*(Z**2/v).sum(1)
   # keep nondominated functions via box over possible multipliers
   D=np.column_stack((V,2*s*abs(M),-2*p*abs(Z)))
   good=np.ones(len(D),bool)
   for l in [.25,.32,.37,.42,.45,.5]:
    y=D[(D[:,0]+l*D[:,1:].sum(1)).argmin()]
    good&=(D[:,0]-y[0]+np.minimum(.15*(D[:,1:]-y[1:]),.65*(D[:,1:]-y[1:])).sum(1)<=1e-12)
   ii=np.where(good)[0];V=D[ii];import itertools;L=np.array(list(itertools.product([.2,.3,.4,.5],repeat=5)));g=set();
   for y in np.array_split(L,32):g.update(ii[(V[:,0,None]+V[:,1:]@y.T).argmin(0)])
   T.append(D[sorted(g)])
 return T
def calc(n,k,r,H,I,T):
 b=k/2/(n-k+k*r);a=r*b
 p=np.array([a if i in H else b for i in range(n)]);v=p*(1-p)
 J=np.array([[i]+sorted(x,key=lambda j:-p[j]) for i,x in enumerate(I)])
 typ=[2*len(H&set(x))+(i not in H) for i,x in enumerate(I)]
 L=np.where(p==a,.323,.417)
 best=0
 for _ in range(110):
  val=0;g=-2*v*L;val=-(v*L**2).sum()
  for t in set(typ):
   ix=J[np.array(typ)==t];d=T[t]
   z=d[:,0,None]+d[:,1:]@L[ix].T
   y=z.argmin(0);val+=z.min(0).sum();np.add.at(g,ix,d[y,1:])
  if val>best:best=val;arg=L.copy()
  L=np.clip(L+g*(.4/(1+_*0.05)),.15,.65)
 return best,arg
if __name__=='__main__':
 n=96;k=16;I=rows(n)
 with open('multipliers','w') as out:
  for j in range(72,102,2):
   a=(j+1)/480;b=(.5-a)/5;r=a/b;T=tables(a,b);zmin=100
   for z in list(csv.reader(open('placements.csv')))[1:]:
    H=set(map(int,z[1].split()))
    if len(H)!=k:continue
    v,L=calc(n,k,r,H,I,T)
    print(j,z[0],*map(int,np.round(L*1000)),file=out)
    zmin=min(v,zmin)
   print(j,zmin,flush=True)
