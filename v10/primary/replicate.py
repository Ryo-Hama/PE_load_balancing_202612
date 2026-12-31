# Independent replication: no orbit generator, aggregate masks by sufficient integer signatures;
# multiply homogeneous polynomials by Kronecker substitution, solve by a support line.
import json,csv
from math import comb,lcm,prod
from fractions import Fraction as F
from itertools import product
U=2**256
def unpack(x,d):
 for i in range(d+1):
  c=(x+U//2)%U-U//2;yield c;x=(x-c)//U
 assert x==0
def hist(t):
 keys=[((k%(1<<t)).bit_count(),(k>>t).bit_count()) for k in range(16)]
 def counts(s,ids):
  d={}
  for i in ids:d[keys[i]]=d.get(keys[i],0)+s[i]
  return tuple(sorted(d.items()))
 H=set()
 for m in range(1<<15):
  s=[1-2*((m>>i)&1) for i in range(16)]
  def group(js):
   return tuple(sorted(counts([s[k|1<<j]-s[k] for k in range(16)],(k for k in range(16) if not k>>j&1)) for j in js))
  H.add((counts(s,range(16)),group(range(t)),group(range(t,4))))
 return H
def calculate(n,m,cell):
 l1,l0=json.load(open('params.json'))[str(m)][cell];L=[l0+1,l1-1];w=10000
 Q=28*n
 pH=[(40+cell+i)*m for i in (0,1)]
 p=[[2*m*28-v for v in pH],pH]
 one=1+U; q=Q*one
 P=[a+b*U for a,b in p];V=[v*(q-v) for v in P]
 D=Q**10*w**2
 R=[[[] for _ in range(2)] for _ in range(11)]
 for t,S in enumerate(signatures):
  def poly(s,a,b):
   return sum(v*P[1]**i*(q-P[1])**(a-i)*P[0]**j*(q-P[0])**(b-j) for (i,j),v in s)
  cache={}
  def grad(x,h):
   if (x,h) not in cache:
    g=poly(x,t-h,3-t+h)
    ab=sum(abs(z)*U**i for i,z in enumerate(unpack(g,3)))
    cache[x,h]=V[h]*g*g,L[h]*V[h]*ab
   return cache[x,h]
  B=[[None]*11 for _ in range(2)]
  for s,a,b in S:
   mu=poly(s,t,4-t); sign=1 if sum(unpack(mu,4))>=0 else -1
   sq,lin=map(sum,zip(*(grad(x,h) for h,G in enumerate((b,a)) for x in G)))
   for h in (0,1):
    Y=P[h];v=V[h];l=L[h]
    f=Y*(q**8-mu**2)*w*w*q-Y**2*sq*w*w+v*(2*l*sign*w*mu*q**4-l*l*q**8)-2*Y*lin*w*q**4
    for k,z in enumerate(unpack(f,10)):
     if B[h][k] is None or B[h][k]>z:B[h][k]=z
  for h in (0,1):
   for k,z in enumerate(B[h]):R[k][h].append(z)
 def support(rows):
  slopes={F(a[i]-a[j],i-j) for a in rows for i in range(5) for j in range(i)}
  return max(4*s+sum(min(y-i*s for i,y in enumerate(a)) for a in rows) for s in slopes)
 return min(support(rows)*n/(2*D*comb(10,k)) for k,rows in enumerate(R))
if __name__=='__main__':
 signatures=list(map(hist,range(5)));print(list(map(len,signatures)),flush=True)
 for r in csv.DictReader(open('results.csv')):
  n,m=int(r['N']),int(r['M'])
  B=25*(min(calculate(n,m,c) for c in range(2))-F(1,2))/m
  assert B==F(r['class_exact'])
  print(n,m,float(B),B,flush=True)
