import numpy as np, scipy.optimize as op
from math import comb
def things(d,t,a,b,ratio):
 # lambda high/low
 Q=[];A=[];B=[]
 for j in range(t+1):
  for k in range(d-t+1):
   W=[]
   for n,p in [(j,a),(t-j,a),(k,b),(d-t-k,b)]:
    W.append(np.array([comb(n,i)*p**i*(1-p)**(n-i) for i in range(n+1)]))
   x,y,z,r=np.indices([len(w) for w in W])
   H=x-y;L=z-r
   P=np.einsum('i,j,k,l->ijkl',*W)
   ids=np.argsort((H*ratio+L).flatten())[::-1]
   P=P.flatten()[ids]; H=H.flatten()[ids]-a*(2*j-t);L=L.flatten()[ids]-b*(2*k-d+t)
   u=2*P.cumsum()-1;v=2*(P*H).cumsum();w=2*(P*L).cumsum()
   idx=u.searchsorted(0)
   V=v[idx]-u[idx]*H[idx];W=w[idx]-u[idx]*L[idx]
   Q.extend([0,*u[idx:]]);A.extend([V,*v[idx:]]);B.extend([W,*w[idx:]])
 return np.array(Q),np.array(A),np.array(B)
def calc(n,m,d,r=2.75):
 a=2*m/n*r/(1+r);b=2*m/n-a
 def run(ratio):
  data=[]
  for t in range(d+1):
   u,v,w=things(d,t,a,b,ratio)
   for i,p in enumerate([a,b]):
    y=p*(1-p)
    data.append((t,i,y*(1-u*u),-2*p*v+(i==0)*2*y*u,-2*p*w+(i==1)*2*y*u,y))
  def cost(x):
   h,l,s=x
   rows=[(c+h*A+l*B).min()-y*x[i]**2-s*t for t,i,c,A,B,y in data]
   return -min(rows[0::2])-min(rows[1::2])-s*d
  res=op.minimize(cost,[.35,.4,-.005],method='Nelder-Mead',options={'maxiter':300,'xatol':1e-7})
  return res.x,(-res.fun*n/2-.5)*25/m
 x,_=run(.8);x,v=run(x[0]/x[1])
 a=10*m/(7*n);b=2*m/n-a
 k,l=divmod(n//4,d+1)
 J=sum((1-(1-2*p)**(2*i))/2 for i in [d+1]*k+[l] for p in (a,b))
 odd=(1-((1-2*a)*(1-2*b))**(n//2))/2
 return x,v,25*(J-odd)/m
if __name__=='__main__':
 for d in range(1,10):
  for n,m in [(40,4),(96,8),(96,15),(96,16)]:
   if n<=d*(d+1):continue
   x,v,A=calc(n,m,d)
   print(d,n,m,*np.round(x,5),round(v,4),round(A,4),round(v-A,4),flush=True)
