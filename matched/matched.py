from audit import *
from graphs import make
from fractions import Fraction as F
from collections import Counter
def val(x,p):return sum(y*p**i for i,y in enumerate(x))
def cutdp(n):
 # first four and last four bits, positive count
 d={(i,i,i.bit_count()):sum(((i>>j)^(i>>k))&1 for j,k in combinations(range(4),2)) for i in range(16)}
 for _ in range(n-4):
  nxt={}
  for (first,w,t),a in d.items():
   for bit in (0,1):
    z=(first,(w*2+bit)%16,t+bit)
    nxt[z]=min(nxt.get(z,10000),a+(w^(15*bit)).bit_count())
  d=nxt
 result={}
 for (f,w,t),a in d.items():
  v=a+sum(((w>>j)^(f>>(3-k)))&1 for j in range(4) for k in range(4-j))
  result[t]=min(result.get(t,10000),v)
 assert min(x+(n//2-t)**2 for t,x in result.items())==20
 return result
def independent(rows):
 # for each output pair enumerate the actual bits observed by either
 z=[0]*11
 for i,x in enumerate(rows):
  for j in range(i+1):
   y=rows[j];u=list(x|y)
   def mask(s):return sum(1<<u.index(k) for k in s)
   a,b,c,d=mask({i}),mask(x-{i}),mask({j}),mask(y-{j})
   counts=[0]*(len(u)+1)
   for t in range(1<<len(u)):
    if t&a and t&c: counts[t.bit_count()]+=1 if bool(t&b)==bool(t&d) else -1
   z=plus(z,*(mul(v*(1 if i==j else 2),[0]*k+qpow(len(u)-k)) for k,v in enumerate(counts)))
 m=plus(*([0]+plus([-1],mul(2,qpow(len(x)-1))) for x in rows))
 return mul(2,plus(z,mul(-1,conv(m,m))))
with open('net.csv','w') as f,open('points.csv','w') as g,open('interval.csv','w') as c,open('edges.csv','w') as e:
 w=csv.writer(f);w.writerow('N graph edges mutual distinct overlap0 overlap1 overlap2 overlap3 overlap4 redundancy'.split())
 a=csv.writer(g);a.writerow('N p winner winner_upper loser_lower min_reduction_pct waiting_saved_lower'.split())
 b=csv.writer(c);b.writerow('N left right winner reduction_per10000 min_coeff'.split())
 r=csv.writer(e);r.writerow(['N','graph','source','recipient'])
 for n in (40,96):
  A,B=make(n);h=n//2;cuts=cutdp(n)
  for name,M in zip('AB',[A,B]):
   o=Counter(len(x&y) for x,y in combinations(M,2))
   w.writerow([n,name,4*n,0,4*n,*[o[i] for i in range(5)],sum(v*comb(k,2) for k,v in o.items())])
   for i,x in enumerate(M):
    for j in sorted(x-{i}):r.writerow([n,name,j,i])
  U=independent([x&set(range(h)) for x in B[:h]])
  assert U==mul(2,var([x&set(range(h)) for x in B[:h]]))
  assert [set(j-h for j in x if j>=h) for x in B[h:]]==[x&set(range(h)) for x in B[:h]]
  L=plus([0,n,-17*n-80],[0,0]+mul(160,qpow(4)),[0,0,0]+mul(36*(4*n-20)+24*n,qpow(7)))
  for l,t,v in [(32,48,29),(64,96,28)] if n==40 else [(32,48,13),(20,60,10)]:
   mn=min(bern(plus(mul(10000-v,L),mul(-10000,U)),l,t,10000))
   assert mn>0;b.writerow([n,l/10000,t/10000,'B',v,mn])
  for j in [20,32,40,48,60,64,80,96,100,3000,4000,5000,6000]:
   p=F(j,10000);q=1-p
   if j<=100:lo=val(L,p);up=val(U,p);name='B'
   else:
    lo=n*p*q*F({3000:455,4000:450,5000:440,6000:410}[j],1000)
    up=n*p*q*sum((1-2*p)**(2*k) for k in range(4))/4;name='A'
   a.writerow([n,float(p),name if lo>up else '?',float(up),float(lo),float(100*(1-up/lo)),float((lo-up)/4)])
