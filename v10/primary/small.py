import numpy as np
from scipy.optimize import minimize
def opt(n,m,d,r):
 a=2*m/n*r/(1+r);b=2*m/n-a
 bits=np.arange(1<<d)[:,None]>>np.arange(d)&1
 S=1.-2*(np.arange(1<<(2**d-1))[:,None]>>np.arange(1<<d)&1)
 data=[]
 for t in range(d+1):
  q=np.array([a]*t+[b]*(d-t));w=np.prod(np.where(bits,q,1-q),axis=1)
  mu=abs(S@w);D=abs(S@(w[:,None]*(bits-q)))
  for i,p in enumerate([a,b]):
   v=p*(1-p)
   data.append((i,t,p*(1-mu**2)-p*p*(D**2@(1/(q*(1-q)))), -2*p*D[:,:t].sum(1)+(i==0)*2*v*mu,-2*p*D[:,t:].sum(1)+(i==1)*2*v*mu,v))
 def obj(x):
  h,l,s=x
  rows=[(z+h*A+l*B).min()-v*x[i]**2-s*t for i,t,z,A,B,v in data]
  return -min(rows[0::2])-min(rows[1::2])-s*d
 res=min((minimize(obj,[v,v,-.005],method='Nelder-Mead',options={'xatol':1e-9}) for v in (.27,.5,.75)),key=lambda z:z.fun)
 return res.x,(-res.fun*n/2-.5)*25/m
for d in range(1,4):
 for n,m in [(40,4),(96,8),(96,15),(96,16)]:
  x,v=opt(n,m,d,2.75)
  print(d,n,m,*np.round(x,5),round(v,4))
