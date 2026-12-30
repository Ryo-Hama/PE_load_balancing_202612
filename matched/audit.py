from itertools import product,combinations
from math import comb
import csv
def conv(x,y):
 z=[0]*(len(x)+len(y)-1)
 for i,a in enumerate(x):
  for j,b in enumerate(y):z[i+j]+=a*b
 return z
def plus(*args):return [sum(x[i] for x in args if i<len(x)) for i in range(max(map(len,args)))]
def mul(c,x):return [c*v for v in x]
def qpow(t):return [(-1)**j*comb(t,j) for j in range(t+1)]
def bern(x,l,r,d):
 # homogeneous numerator for p=(l+r*t)/(d+d*t)
 m=len(x)-1
 return [sum(x[j]*d**(m-j)*sum(comb(j,k)*l**(j-k)*r**k*comb(m-j,i-k) for k in range(max(0,i-m+j),min(i,j)+1)) for j in range(m+1)) for i in range(m+1)]
def oldG():
 # for fixed z and s, all changes of nearest permissible g, ties simultaneous
 out=set()
 for k in range(5):
  masks=range(16);t=[x.bit_count() for x in masks];s=[2*(x%(2**k)).bit_count()-t[x] for x in masks]
  g=[-v for v in t];events={}
  for i in masks:
   for v in range(-t[i],t[i],2):events.setdefault((v+1,-s[i]),[]).append(i)
  for e in [None]+sorted(events):
   if e:
    for i in events[e]:g[i]+=2
   w=[[0]*a+qpow(4-a) for a in t]
   m=plus(*(mul(g[i],w[i]) for i in masks))
   z=plus(*(conv(w[i],[g[i]**2,-4*g[i]*s[i],4*g[i]*(2*k-4)]) for i in masks))
   out.add(tuple(plus(z,mul(-1,conv(m,m)),[0]*11)))
 return out
def var(rows):
 # signed Y=-X+2 X prod(1-Xj), compute each covariance by event intersection
 z=[0]*11
 for i,x in enumerate(rows):
  for j,y in enumerate(rows):
   if not x&y:continue
   for a,u in [(-1,set()),(2,x-{i})]:
    for b,v in [(-1,set()),(2,y-{j})]:
     if not {i,j}&(u|v):z=plus(z,[0]*len({i,j})+mul(a*b,qpow(len(u|v))))
     z=plus(z,[0,0]+mul(-a*b,qpow(len(u)+len(v))))
 return z
def oldH(n):return mul(2,var([{i-k for k in [0,1,4,9,11] if k<=i} for i in range(n//2)]))
def low():
 P=oldG();print('old G',len(P))
 V={n:oldH(n) for n in (40,48,56,96,104,160)}
 V[8]=plus(V[56],mul(-1,V[48]))
 for n in (96,104,160): assert V[n]==plus(V[48],mul((n-48)//8,V[8]))
 with open('audit_low.csv','w') as f:
  w=csv.writer(f);w.writerow('N l r reduction_per10000 min_coeff'.split())
  for n,l,r,v in [(40,64,96,38),(48,64,96,38),(96,120,180,300),(96,100,250,240),(96,64,96,200)]:
   for m in ([n,8] if n!=40 else [40]):
    a=min(min(bern(plus(mul((10000-v)*(m//4),x),mul(-10000,V[m]))[1:],l,r,10000)) for x in P)
    assert a>0;w.writerow([m,l,r,v,a])
def high():
 # signed directional derivatives and worst sign projections in ordinary powers
 tables=set()
 for t in range(32768):
  a=[1-2*(t>>i&1) for i in range(16)]
  m=[0]*5;b=[[0]*5 for _ in range(4)]
  for i,f in enumerate(a):
   k=i.bit_count()
   for j in range(k,5):
    v=f*comb(4-k,j-k)*(-1)**(j-k);m[j]+=v
    for r in range(4):
     if i>>r&1:b[r][j]+=v
     elif j<4 and j>=k:b[r][j+1]-=f*comb(3-k,j-k)*(-1)**(j-k)
  tables.add((tuple(m),tuple(sorted(map(tuple,b)))))
 print('tables',len(tables),flush=True)
 with open('audit_high.csv','w') as f:
  w=csv.writer(f);w.writerow('left_pct lambda_milli v_milli minimum'.split())
  for i,(lam,v) in enumerate([(270,455),(264,450),(258,445),(256,440),(248,430),(234,410)],6):
   M=[bern([0]*a+[1]+[0]*(9-a),i,i+1,20) for a in range(10)]
   def transform(x):return [sum(u*y for u,y in zip(x,col)) for col in zip(*M)]
   cache={};mn=10**40
   for m,b in tables:
    mm=conv(m,m)
    F=plus([10**6],mul(-10**6,mm),conv([1,-1],plus([-1000*v],mul(lam*(2000-lam),mm),*(mul(-10**6,conv(x,x)) for x in b))))
    for x in b:
     if x not in cache:cache[x]=list(map(abs,transform(conv([1,-1],x))))
    mn=min(mn,min(c-2000*lam*sum(z) for c,*z in zip(transform(F),*(cache[x] for x in b))))
   assert mn>0;w.writerow([i*5,lam,v,mn])
if __name__=='__main__':low();high()
