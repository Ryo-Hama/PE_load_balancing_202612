"""Exact certificates. Only the output formatting uses floats."""
import numpy as np, csv, itertools as it
from fractions import Fraction as Q
from math import comb
I=np.int64
U=np.array(list(it.product([-1,1],repeat=4)),dtype=I)
def vector(offset,i,x):
 return x[i]*U[:,2*x[i+offset[1]]+x[i+offset[2]]]
def data(offset):
 # terms E ZiZj, and independent products E Zi E Zj (six independent inputs).
 terms=[]
 for j in range(max(offset)-min(offset)+1):
  pair=[]
  for k in [j,10]:
   keys=sorted(set(offset)|set(i+k for i in offset))
   m=np.zeros((7,16,16),dtype=I)
   for bits in it.product([0,1],repeat=6):
    x=dict(zip(keys,bits));m[sum(bits)]+=np.outer(vector(offset,0,x),vector(offset,k,x))
   pair.append(m)
  terms.append(pair[0]-pair[1])
 return terms
A=data((0,-1,-2));B=data((0,-1,2))
def kernel(lo,hi,d):
 # Coefficients for six bits mixed between lo/d and hi/d. Average over all high-position sets for a fixed outcome.
 return np.array([[sum(comb(j,a)*comb(6-j,k-a)*hi**a*(d-hi)**(k-a)*lo**(j-a)*(d-lo)**(6-k-j+a) for a in range(max(0,k+j-6),min(j,k)+1))*(60//comb(6,k)) for j in range(7)] for k in range(7)],dtype=I)
def tables(Z,h):
 return [np.tensordot(h,t,axes=1) for t in Z]
def edges(t):
 c=t[0].diagonal()
 for k,s in enumerate(t[1:],1):c=c[None,...]+2*s.reshape([16]+[1]*(k-1)+[16])
 return c
def candidates(n):
 a=n//2
 return [[0,3]+[6]*(a-2),[0,3,6]+[2,2,6,6]*((a-4)//4)+[6],[0,3,6]*(a//3)+[6]*(a%3)]
def var(t,r):
 return sum(int(t[0][v,v])+2*sum(int(t[j][r[i-j],v]) for j in range(1,len(t))) for i,v in enumerate(r))
def lower(c,t):
 # integer difference constraints, potentials on all 4096 vertices
 assert abs(t)<10**15 and np.max(abs(c))<10**15
 v=np.zeros((16,16,16),dtype=I)
 for j in range(100):
  z=np.minimum(v,(v[...,None]+c-t).min(axis=0))
  if np.array_equal(z,v):
   assert np.all(v[...,None]+c-t>=v[None,...])
   return True
  v=z
 return False
def find(c,unit):
 # maximum certified lower bound to 1e-7, no need to attain it
 a,b=0,2000000
 while b>a+1:
  f=(a+b)//2
  if lower(c,int(unit)*f//10000000):a=f
  else:b=f
 val=int(unit)*a//10000000
 assert lower(c,val)
 return val
Ns=(40,96,272)
with open('interval.csv','w') as f:
 w=csv.writer(f);w.writerow(['left_pct','right_pct','N','pattern','gap_floor_ms','B_coeff_lower_scaled','A_coeff_total_scaled'])
 for lo in range(10,20):
  unit=60*100**6;L=[];Y={n:[[],[],[]] for n in Ns}
  for h in kernel(lo,lo+1,100):
   L.append(find(edges(tables(B,h)),unit))
   for n in Ns:
    for i,r in enumerate(candidates(n)):
     Y[n][i].append(var(tables(A,h),r+[15-j for j in r]))
  for n in Ns:
   gap,i=max((min(Q(25*(n*b-a)*600,unit*n*(6*lo+j)) for j,(b,a) in enumerate(zip(L,X))),i) for i,X in enumerate(Y[n]))
   w.writerow([lo,lo+1,n,i,str((gap*10000//1)/10000),' '.join(map(str,L)),' '.join(map(str,Y[n][i]))])
   print(lo,n,i,float(gap),flush=True)
with open('point.csv','w') as f:
 w=csv.writer(f);w.writerow('N p M A_ub B_lb B_ub gap_lb gap_ub A_total_ub B_total_lb pct_lb dense_ub'.split())
 for n,p in [(40,Q(1,10)),(96,Q(15,96)),(96,Q(1,6)),(272,Q(3,16))]:
  a=p.numerator;d=p.denominator;h=kernel(a,a,d)[0];unit=60*d**6
  R=[2,11,8,15,13,4,7,0]
  tb=tables(B,h);c=edges(tb)
  ja=Q(min(var(tables(A,h),r+[15-j for j in r]) for r in candidates(n)),unit)
  if n%8==0 and lower(c,var(tb,R)//8) and var(tb,R)%8==0:
   jb=jc=Q(n*var(tb,R),unit*8)
  else:
   jb=Q(n*find(c,unit),unit)
   r=([7,1,3,7,7,7,5]*n)[:n//2]
   jc=Q(var(tb,r+[15-j for j in r]),unit)
  assert jb<=jc and jb>ja
  M=n*p;o=(1-(1-2*p)**n)/2
  t=Q(5)+Q(128*2,12500)+100+25*(M*M-M-n*p*p+o)/M
  v,b,e=[25*(j-o)/M for j in (ja,jb,jc)]
  u=(1-(1-2*p)**(n//2))/2
  r0=(1-2*p)**(n//2-2)
  dense=25*(4*p*p*(1+(1-2*u)*r0)-8*p**4*r0*r0)/M
  la=Q(n*find(edges(tables(A,h)),unit),unit)
  assert la<=ja
  w.writerow([n,p,float(M),*map(float,[v,b,e,b-v,25*(jc-la)/M,t+v,t+b,100*(b-v)/(t+b),dense])])
