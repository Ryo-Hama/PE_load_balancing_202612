"""Independent arithmetic using interpolation, conditional marginal products and integer potentials."""
import csv,itertools as it,numpy as np
from fractions import Fraction as F
from math import factorial,comb,prod
from pathlib import Path
def rows(name):return list(csv.DictReader(open(name+'.csv')))
old=Path('../exact_check')
for s,t in zip(rows(str(old/'graphs')),csv.reader(open('counted.csv')),strict=True):
 assert [s[j] for j in ('n','feasible','min_d','min_messages','min_overlap','cover_but_infeasible')]==t
for row in rows(str(old/'equal')):
 n=int(row['n']);m=n//2
 edges={(j,(j+t)%n) for j in range(n) for t in range(1,m)}
 if row['graph']=='B':
  flip={(i,(i+m-1)%n) for i in range(n)}
  edges=(edges-flip)|{(j,i) for i,j in flip}
 assert len(edges)==int(row['distinct_pairs']) and not any((j,i) in edges for i,j in edges)
 sets=[{i}|{j for j in range(n) if (j,i) in edges} for i in range(n)]
 assert all(len(a)==int(row['d'])+1 for a in sets)
 union=[len(a|b) for a,b in it.combinations(sets,2)]
 assert union.count(n)==int(row['covering_pairs']) and sum(u<=n-2 for u in union)==int(row['K'])
for row in rows(str(old/'front')):
 n,r,s,num,ok=map(int,row.values());m=n//2
 def ways(x,a,y):
  if a==1:return int(1<=x and x+1>=y)
  return sum(ways(x-j,a-1,(y+j)//(j+1)) for j in range(1,x-a+2))
 assert comb(s,r)==num and ways(s,r,m)==ok and not ways(s-1,r,m)
 assert all(2*((1+t//r)**(r-t%r))*((2+t//r)**(t%r))<n for t in range(r,s))
# For each pattern evaluate covariances at p=0,...,6 (formal polynomial).
def eval_at(o,p):
 def mean(s,fix):
  w=0
  for x in it.product([0,1],repeat=3):
   if not x[0] or any(x[i]!=fix[y] for i,y in enumerate(o) if y in fix):continue
   sign=1 if s&(8>>(2*x[1]+x[2])) else -1
   w+=sign*prod(p if x[i] else 1-p for i,y in enumerate(o) if y not in fix)
  return w
 def vec(f):return np.array([mean(s,f) for s in range(16)],dtype=object)
 a=vec({});out=[p-a*a]
 for k in range(1,max(o)-min(o)+1):
  overlap=set(o)&{x-k for x in o}
  t=-np.outer(a,a)
  for bits in it.product((0,1),repeat=len(overlap)):
   q=dict(zip(overlap,bits))
   t+=np.outer(vec({x+k:y for x,y in q.items()}),vec(q))*p**sum(bits)*(1-p)**bits.count(0)
  out.append(t*2)
 return out
def interpol(o):return list(zip(*(eval_at(o,x) for x in range(7))))
aa=interpol((0,-1,-2));bb=interpol((0,-1,2))
def coef(l,h,k):
 # [t^k] in (1+t)^6 P((l+ht)/(100+100t)); Lagrange interpolation
 u=[]
 for j in range(7):
  r=[1];d=1
  for i in range(7):
   if i==j:continue
   d*=j-i
   r=[x*(l-100*i)+y*(h-100*i) for x,y in zip(r+[0],[0]+r)]
  u.append(F(r[k]*60,d*comb(6,k)))
 return u
def table(st,u):
 a=[]
 for terms in st:
  z=sum(x*y for x,y in zip(terms,u))
  assert all(v.denominator==1 and abs(v)<10**15 for v in z.flat)
  a.append(z.astype('int64'))
 return a
def checkpot(t,lower):
 # reverse Bellman sweep, independent of original incoming-edge sweep
 c=t[0][None,None,None,:]+t[1][None,None,:,:]+t[2][None,:,None,:]+t[3][:,None,None,:]-lower
 assert abs(c).max()<10**15
 v=np.zeros((16,16,16),dtype=np.int64)
 for j in range(200):
  z=(c+v[None,...]).min(3)
  if np.all(z>=v):return
  v=np.minimum(v,z)
 raise ValueError('potential failed')
def J(t,r):
 return sum(int(t[0][v])+sum(int(t[k][r[i-k],v]) for k in range(1,len(t))) for i,v in enumerate(r))
def fixed(n):
 s=[0,3,6]+[2,2,6,6]*((n-8)//8)+[6]
 return s+[15-x for x in s]
def lagrange(x):
 return [prod((x-i)/(j-i) for i in range(7) if i!=j)*x.denominator**6 for j in range(7)]
for row in rows('point'):
 p=F(row['p']);n=int(row['N']);d=p.denominator**6
 ta,tb=[table(z,lagrange(p)) for z in (aa,bb)]
 if n!=40:
  r=[2,11,8,15,13,4,7,0];cost=J(tb,r)
  checkpot([8*x for x in tb],cost)
  lb=F(cost,8*d)
 else:
  q=int(F(row['B_lb'])*p/25*d+(1-(1-2*p)**n)*d/(2*n)+F(1,2))
  # use same denominator 60*d for decimal lattice
  q=round((F(row['B_lb'])*p/25+(1-(1-2*p)**n)/(2*n))*60*d)
  checkpot([60*x for x in tb],q);lb=F(q,60*d)
 assert abs(25*(lb-(1-(1-2*p)**n)/(2*n))/p-F(row['B_lb']))<F(1,10**12)
 # last of each half ignores first, others alternate
 m=n//2
 vals=[(x+(-1)**x*y+(-1)**y*z,(p if x else 1-p)*(p if z else 1-p)*(1+(-1)**y*(1-2*p)**(m-2))/2) for x,y,z in it.product(range(2),repeat=3)]
 D2=sum((a-b)**2*u*v for a,u in vals for b,v in vals)
 assert abs(25*(D2-(1-(1-2*p)**n)/2)/(n*p)-F(row['dense_ub']))<F(1,10**12)
U=60*100**6
assert (1-F(4,5)**40)/2>F(4999,10000)
with open('fixed.csv','w') as f:
 w=csv.writer(f);w.writerow('lo hi N gap_min_ms A_upper_ms B_lower_ms'.split())
 for lo in range(10,20):
  R=[r for r in rows('interval') if int(r['left_pct'])==lo]
  summary={n:[] for n in (40,96,272,0)}
  for k,b in enumerate(map(int,R[0]['B_coeff_lower_scaled'].split())):
   u=coef(lo,lo+1,k);t=table(aa,u);checkpot(table(bb,u),b)
   p=F(6*lo+k,600);c=J(t,[2,2,6,6])
   for n in (40,96,272,0):
    a=F(J(t,fixed(n)),n) if n else F(c,4)
    if n:assert J(t,fixed(n))==J(t,fixed(40))+(n-40)//4*c
    gap=25*(b-a)/(U*p)
    assert gap>=F(10445,10000)
    summary[n].append((gap,25*(a/U-(F(4999,10000*n) if n else 0))/p,25*(F(b,U)-(F(1,2*n) if n else 0))/p))
   for row in R:
    n=int(row['N']);ix=int(row['pattern']);m=n//2
    s=[[0,3]+[6]*(m-2),fixed(n)[:m],[0,3,6]*(m//3)+[6]*(m%3)][ix]
    a=J(t,s+[15-x for x in s])
    assert a==int(row['A_coeff_total_scaled'].split()[k]) and F(row['gap_floor_ms'])<=25*(b-F(a,n))/(U*p)
  for n,z in summary.items():
   g,a,b=zip(*z)
   w.writerow([lo,lo+1,n,float(min(g)),float(max(a)),float(min(b))])
print('verified')
