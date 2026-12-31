"""Low-load cross-check: direct evaluation on the all-zero to all-one vertex lattice at seven arguments."""
from proof import *
@lru_cache(None)
def triple(probs,k):
 out=np.zeros((16,16),dtype=object)
 for x in it.product((0,1),repeat=3+k):
  if x[0] and x[k]:
   w=prod(b if a else 1-b for a,b in zip(x,probs))
   out+=w*np.outer(signs[:,2*x[k+1]+x[k+2]],signs[:,2*x[1]+x[2]])
 a=probs[k]*components(*probs[k:k+3])[1]
 b=probs[0]*components(*probs[:3])[1]
 return (out-np.outer(a,b))*(1+(k>0))
@lru_cache(None)
def terms(P):
 z=[]
 for k in range(3):
  q=bern([triple(x[:3+k],k) for x in P])
  z.append([((v*W)//1).astype('int64') for v in q])
 return [np.diag(a)[None,None,:]+b[None,:,:]+c[:,None,:] for a,b,c in zip(*z)]
for x in 'XY':
 n=96; Q='HLHL' if x=='X' else 'HHLL'
 P=[[F(120+j if Q[i//24]=='H' else 48-j,1008) for i in range(96)] for j in range(7)]
 L=[]
 for t in zip(*[terms(tuple(tuple(p[i-k] for k in range(5)) for p in P)) for i in range(96)]):
  v=np.zeros((16,16),dtype='int64');best=-10**17
  for _ in range(4):
   old=v
   for y in t:v=(v[...,None]+y).min(0)
   best=max(best,int((v-old).min()))
  L.append(F(best,W))
 print(x,float(25*(min(L)-F(1,2))/8),float(25*(min(run(96,8,x)[1])-F(1,2))/8))
