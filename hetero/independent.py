"""Independent direct joint distribution: integer Bernstein products, no imports of proof.py or previous verifier."""
import numpy as np,itertools as it,csv
from math import comb
from fractions import Fraction as Q
from functools import lru_cache
S=10**10
def mul(a,b):
 v=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):v[i+j]+=x*y
 return v
def add(a,b):return [x+y for x,y in zip(a,b)]
def times(c,x):return [v*c for v in x]
@lru_cache(None)
def joint(seq,offs,k):
 left=tuple(-k+j for j in offs);right=offs
 ids=sorted(set(left+right));base=min(ids)
 # seq = pairs of scaled endpoint probabilities, denominator last
 den=seq[-1];out=np.zeros((7,16,16),dtype=object)
 def fill(ids1,ids2,ind):
  corners=list(dict.fromkeys(ids1+ids2))
  for bits in it.product((0,1),repeat=len(corners)):
   d=dict(zip(corners,bits))
   if not d[ids1[0]]*d[ids2[0]]:continue
   v=[1]
   for i,b in d.items():
    z=seq[i%100-20-base]
    v=mul(v,z if b else [den-a for a in z])
   for _ in range(6-len(corners)):v=mul(v,[den,den])
   def signs(s):
    t=d[s[1]]*2+d[s[2]]
    return np.array([2*((i>>(3-t))%2)-1 for i in range(16)],dtype=object)
   out[:]+=np.array(times(-1 if ind else 1,v),dtype=object)[:,None,None]*np.outer(signs(ids1),signs(ids2))
 # positive indices avoid ambiguity between shared variables and independent copies
 fill(tuple(i+20 for i in left),tuple(i+20 for i in right),False)
 fill(tuple(i+20 for i in left),tuple(i+120 for i in right),True)
 return out
def arrays(p,den,offsets):
 k=max(offsets)-min(offsets)
 ans=[]
 for i in range(len(p)):
  ans.append([joint(tuple(p[(i+t)%len(p)] for t in range(min(offsets)-j,max(offsets)+1))+(den,),offsets,j) for j in range(k+1)])
 return ans
def forward(n,plan):
 a=[0,3,6,2,2,6,6,2,2,6] if n==40 else [0,3,6]*((n//4+2)//3)
 a=a[:n//4];b=[0]+[3]+[6]*(n//4-2)
 return a+[15-x for x in (b+a if plan=='X' else a+b)]+b
def val(t,r,j,den):
 return Q(sum(int((1+(k>0))*z[j,r[i-k],r[i]]) for i,g in enumerate(t) for k,z in enumerate(g)),comb(6,j)*den**6)
def arc(y,j,den,scale=S,roundup=False):
 terms=[((1+(k>0))*z[j]*scale//(comb(6,j)*den**6)).astype('int64') for k,z in enumerate(y)]
 a,b,c,d=terms
 return np.diag(a)[None,None,None,:]+b[None,None,:,:]+c[None,:,None,:]+d[:,None,None,:]
def checknew():
 for row in csv.DictReader(open('twolevel.csv')):
  n,m=int(row['N']),int(row['M']);plan=row['plan']
  typ='HLHL' if plan=='X' else 'HHLL'
  p=[(20*m,21*m) if typ[i*4//n]=='H' else (8*m,7*m) for i in range(n)]
  den=14*n
  a=arrays(p,den,(0,-1,-2));b=arrays(p,den,(0,-1,2));r=forward(n,plan)
  for j in range(7):
   assert val(a,r,j,den)==Q(row['upper_J'].split()[j])
   mats={};path=[]
   for z in b:
    key=tuple(map(id,z))
    if key not in mats:mats[key]=arc(z,j,den)
    path.append(mats[key])
   # paths from all possible starting vertices: retain potential after each full tour
   v=np.zeros((4096,),dtype=np.int64);best=-10**18
   for repeat in range(4):
    old=v
    for c in path:
     v=(v.reshape(16,256,1)+c.reshape(16,256,16)).min(axis=0).ravel()
    best=max(best,int(min(v-old)))
   assert Q(best,S)==Q(row['lower_J'].split()[j])
  print('two-level',n,m,plan,'OK',flush=True)
def previous():
 for l in range(10,20):
  a=arrays([(l,l+1)],100,(0,-1,-2));b=arrays([(l,l+1)],100,(0,-1,2))
  group=[z for z in csv.DictReader(open('../direction/interval.csv')) if int(z['left_pct'])==l];W=60*100**6
  for j in range(7):
   c=arc(b[0],j,100,W)
   t=int(group[0]['B_coeff_lower_scaled'].split()[j])
   # use exact per-edge lower costs; interval length independent
   v=np.zeros((16,16,16),dtype=np.int64)
   for _ in range(300):
    q=(v[...,None]+c-t).min(0)
    if (q>=v).all():break
    v=np.minimum(q,v)
   else:raise AssertionError
   for row in group:
    n=int(row['N']);m=n//2
    u=([0,3]+[6]*m,[0,3,6]+[2,2,6,6]*((n-8)//8)+[6],[0,3,6]*(m//3)+[6]*(m%3))
    for ii in {1,int(row['pattern'])}:
     f=u[ii][:m];x=val(a*n,f+[15-r for r in f],j,100)
     diff=25*(Q(t,W)-x/n)/Q(6*l+j,600)
     if ii==1:assert diff>=Q('1.0445')
     if ii==int(row['pattern']):assert x*W==int(row['A_coeff_total_scaled'].split()[j]) and diff>=Q(row['gap_floor_ms'])
   assert 25*(Q(t,W)-val(a*4,[2,2,6,6],j,100)/4)>=Q('1.0445')*Q(6*l+j,600)
 print('previous sweep OK',flush=True)
if __name__=='__main__':previous();checknew()
