"""Independent integer polynomial interpolation from evaluations outside [0,1]."""
import csv
from math import comb, factorial
from fractions import Fraction as F
import numpy as np
def read(x):return list(csv.DictReader(open('../verification/'+x+'.csv')))
def edges(n):
 G=[ [set([i]) for i in range(n)] for _ in 'AB']
 for r in csv.DictReader(open('../matched/edges.csv')):
  if int(r['N'])==n:G[r['graph']=='B'][int(r['recipient'])].add(int(r['source']))
 return G
def rotation(n):
 A,B=edges(n);H={}
 for z in read('rotation'):
  if int(z['N'])!=n:continue
  i,j=map(int,(z['sender'],z['recipient']))
  assert i in B[j] and i!=j
  H.setdefault(z['phase'],[]).extend([i,j])
 assert sorted(sum(H.values(),[]))==list(range(n))
 for x in H.values():
  assert all(len(y.intersection(x))<=1 for y in A)
  assert all((i+n//2)%n in x for i in x)
  assert len(x)%4==0
 k=len(x); assert all(len(t)==k for t in H.values())
 count=0
 for row in read('bounds'):
  if int(row['N'])!=n:continue
  count+=1
  a,b=map(F,(row['hot'],row['background']))
  # exact convolutions of the number of requests and signed pair output
  def moments(groups):
   d={0:F(1)}
   for u in groups:
    z={}
    for x,v in d.items():
     for y,w in u.items():z[x+y]=z.get(x+y,0)+v*w
    d=z
   return sum(x*v for x,v in d.items()),sum(x*x*v for x,v in d.items())
  mu,ss=moments([{0:1-a,1:a}]*k+[{0:1-b,1:b}]*(n-k))
  if b<F(3,10):
   pair={0:(1-a)**2+a*a,1:2*a*(1-a)}
   u=moments([ {x*s:y for x,y in g.items()} for g in [pair]*(k//4)+[{0:1-b,1:b}]*((n-k)//2) for s in (-1,1)])[1]
   l=k*a*(1-a);name='B'
  else:
   l=F(11,100)*2*mu;u=F(n,16);name='A'
  assert row['better']==(name if u<l else '?')
  for v,y in zip(list(row.values())[3:5]+list(row.values())[6:],[mu/n,mu,u,l,100*(1-u/l),(l-u)/4,100*(l-u)/(ss-2*mu+l)]):
   assert abs(F(v)-y)<F(1,10**11)
 return count
def interpolate():
 # Evaluate all 65536 tables at p=1,...,10. Orient signs according to f(0).
 f=1-2*(np.arange(65536)[:,None]>>np.arange(16)&1)
 f=f*f[:,:1]
 def m(p):
  return f@np.array([p**x.bit_count()*(1-p)**(4-x.bit_count()) for x in range(16)])
 def b(j,p):
  return (f[:,[x|1<<j for x in range(16) if not x>>j&1]]-f[:,[x for x in range(16) if not x>>j&1]])@np.array([p**(1+x.bit_count())*(1-p)**(3-x.bit_count()) for x in range(8)])
 M=np.stack([m(p) for p in range(1,11)],1)
 B=np.stack([np.stack([b(j,p) for p in range(1,11)],1) for j in range(4)],1)
 idx=set((tuple(row),tuple(sorted(map(tuple,z)))) for row,z in zip(M.tolist(),B.tolist()))
 return np.array([x for x,y in idx],object),np.array([y for x,y in idx],object)
def u(n,p,ring):
 q=1-p
 if not ring:
  z=0
  for size,num in ([(5,8)] if n==40 else [(5,16),(4,4)]):
   r=sum(comb(size,k)*p**k*q**(size-k) for k in range(1,size+1,2))
   z+=num*r*(1-r)
  assert z%p==0;return z//p
 # dynamic program over runs since latest success
 d={4:(1,0,0)}
 for _ in range(n//2):
  a={}
  for run,(w,x,y) in d.items():
   for r,pr,s in [(min(4,run+1),q,0),(0,p,1 if run==4 else -1)]:
    i,j,k=a.get(r,(0,0,0));a[r]=(i+pr*w,j+pr*(x+s*w),k+pr*(y+2*s*x+s*s*w))
  d=a
 _,x,y=map(sum,zip(*d.values()))
 return 2*(y-x*x)//p
# Lagrange interpolation in t, p=(l+r*t)/(10000+10000*t)
def matrix(l,r):
 a=[]
 for i in range(1,11):
  c=[1]
  for j in range(1,11):
   if j!=i:c=[(l-10000*j)*x+(r-10000*j)*y for x,y in zip(c+[0],[0]+c)]
  a.append([v*comb(9,i-1)*(-1)**(10-i) for v in c])
 return np.array(a,object)
if __name__=='__main__':
 M,B=interpolate();q=np.array(list(range(0,-10,-1)),object)
 h=1-M*M-q*(B*B).sum(1);S=q*B
 print('signatures',len(M))
 with open('audit.csv','w') as f:
  w=csv.writer(f);w.writerow(['n','l','r','minimum','same'])
  for n in (40,96):
   print('rotation',n,rotation(n),flush=True);last=0
   for row in read('cap'):
    if int(row['N'])!=n:continue
    l,r,g,t=map(int,list(row.values())[1:5]);assert last==l;last=r
    z=1 if r<=1500 else M
    base=10**8*h+t*q*z*(20000*M-t*z)
    U=np.array([u(n,p,row['policy']=='ring') for p in range(1,11)],object)
    T=matrix(l,r)
    margin=(n*(base@T-20000*t*abs(S@T).sum(1))-10000*(10000-g)*(U@T)).min()
    assert margin>0 and margin==factorial(9)*int(row['margin']),(row,margin)
    w.writerow([n,l,r,margin//factorial(9),True])
   assert last==3000
