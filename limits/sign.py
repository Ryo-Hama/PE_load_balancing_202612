import numpy as np
from scipy.optimize import linprog
X=np.arange(16)[:,None]>>np.arange(4)&1
F=1.-2.*(np.arange(0,65536,2)[:,None]>>np.arange(16)&1)
def tables(k,a,b):
 r=b/a
 mtx=[]
 for t in range(5):
  P=np.array([a]*t+[b]*(4-t));v=P*(1-P);w=np.prod(np.where(X,P,1-P),axis=1)
  M=F@w;Z=F@((X-P)*w[:,None])
  for p in [a,b]:
   s=p*(1-p);V=p*(1-M*M)-p**2*(Z**2/v).sum(1)
   L=-2*p*np.array([abs(Z[:,:t]).sum(1),abs(Z[:,t:]).sum(1)]).T
   L[:,int(p==b)]+=2*s*abs(M)
   mtx.append(np.column_stack((V,L)))
 return mtx
def run(n,k,a,b):
 if a==b:a+=1e-8
 T=tables(k,a,b)
 # optimize dual through cuts
 obj=[0,0,0,0,-k,-(n-k),-4*k]
 eq=[];y=[]
 l=np.array([.38,.38])
 for _ in range(8):
  for i,d in enumerate(T):
   j=i%2;p=[a,b][j];v=p*(1-p)
   z,x,w=d[(d[:,0]+d[:,1]*l[0]+d[:,2]*l[1]).argmin()]
   line=np.array([-x,-w,0.,0.,int(j==0),int(j==1),i//2])
   line[j]+=2*v*l[j];eq.append(line);y.append(z+v*l[j]**2)
  R=linprog(obj,A_ub=eq,b_ub=y,bounds=[(0,1)]*2+[(None,None)]*5)
  l=R.x[:2]
 lo=-R.fun
 sizes=[5]*(n//5);sizes=[5]*16+[4]*4 if n==96 else sizes
 # Jensen log 
 U=len(sizes)*(1-((1-2*a)**k*(1-2*b)**(n-k))**(2/len(sizes)))/4
 print(n,round(a*480-0.5),round(1000*l[0]),round(1000*l[1]),round(1e9*R.x[-1]),flush=True)
if __name__=='__main__':
 for n,k in [(40,8),(96,16)]:
  for j in range(48 if n==40 else 40,115 if n==40 else 90):
   a=(j+.5)/480;run(n,k,a,(.5-a)/(n//k-1))
