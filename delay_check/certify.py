from math import comb,prod
from fractions import Fraction as F
from itertools import product
import csv
from replicate import hist
U=2**352; one=U+1
def decode(x,d):
 for _ in range(d+1):
  y=x%U
  if y>=U//2:y-=U
  yield y;x=(x-y)//U
 assert not x
def mag(x,d):
 return sum(abs(v)*U**i for i,v in enumerate(decode(x,d)))
def direction(x,d):
 return 1 if sum(decode(x,d))>=0 else -1
def bound(n,m,d,cell,H,L,base=40,den=28):
 W=100000;Q=den*n; q=Q*one
 a=m*(base+cell+(base+1+cell)*U);b=2*den*m*one-a
 P=[b,a]; V=[x*(q-x) for x in P];lam=[L,H]
 D=2*d+2
 best=[[[10**500]*(D+1) for i in range(2)] for t in range(d+1)]
 def record(t,i,x):
  dst=best[t][i]
  for k,z in enumerate(decode(x,D)):
   if z<dst[k]:dst[k]=z
 for t in range(d+1):
  if d<=3:
   probs=[a]*t+[b]*(d-t)
   def dist(P):
    return [prod(p if k>>i&1 else q-p for i,p in enumerate(P)) for k in range(1<<len(P))]
   w=dist(probs)
   for mask in range(1<<(2**d-1)):
    s=[1-2*(mask>>i&1) for i in range(2**d)]
    mu=sum(x*y for x,y in zip(w,s));ss=direction(mu,d)
    lin=sq=0
    for j,p in enumerate(probs):
     g=sum((s[k+(1<<j)]-s[k])*w[k] for k in range(1<<d) if not k>>j&1)//(q-p)
     sq+=p*(q-p)*g*g;lin+=p*(q-p)*lam[int(j<t)]*mag(g,d-1)
    for i,y in enumerate(P):
     l=lam[i]
     record(t,i,W*W*(y*q*(q**(2*d)-mu*mu)-y*y*sq)+V[i]*(2*W*l*ss*mu*q**d-l*l*q**(2*d))-2*W*y*lin*q**d)
  else:
   for j in range(t+1):
    for k in range(d-t+1):
     if (j,k)>(t-j,d-t-k):continue
     law={}
     for u,v,w,g in product(range(j+1),range(t-j+1),range(k+1),range(d-t-k+1)):
      rank=H*(u-v)+L*(w-g)
      law[rank]=law.get(rank,0)+comb(j,u)*comb(t-j,v)*comb(k,w)*comb(d-t-k,g)*a**(u+v)*(q-a)**(t-u-v)*b**(w+g)*(q-b)**(d-t-w-g)
     center=H*(2*j-t)*a+L*(2*k-d+t)*b
     mu=-q**d; Z=0; median=None
     for rank in sorted(law,reverse=True):
      mu+=2*law[rank];Z+=2*law[rank]*(q*rank-center)
      sig=direction(mu,d)
      if sig>0 and median is None:median=rank
      for i,y in enumerate(P):
       l=lam[i]
       record(t,i,V[i]*((W*W-l*l)*q**(2*d)-W*W*mu**2+2*W*l*sig*mu*q**d)-2*y*W*Z*q**d)
     assert Z==0 and mu==q**d
     z0=sum(abs(rank-median)*p for rank,p in law.items())
     for i,y in enumerate(P):
      record(t,i,V[i]*(W*W-lam[i]**2)*q**(2*d)-2*y*W*z0*q**(d+1))
 def solve(k):
  B=[[best[t][i][k] for t in range(d+1)] for i in (0,1)]
  slopes={F(row[i]-row[j],i-j) for row in B for i in range(d+1) for j in range(i)}
  return max(d*s+sum(min(v-s*i for i,v in enumerate(row)) for row in B) for s in slopes)*n/(2*comb(D,k)*W**2*Q**D)
 return min(solve(k) for k in range(D+1))
def upper(n,m,d):
 a=F(10*m,7*n);b=F(2*m,n)-a
 odd=(1-((1-2*a)*(1-2*b))**(n//2))/2
 count,r=divmod(n//4,d+1)
 block=sum((1-(1-2*p)**(2*k))/2 for k in [d+1]*count+[r] for p in (a,b))
 # sliding rule in each quarter, centered second moment using active pair correlations
 q=28*n;A=m*(40+42*U);B=56*m*one-A
 J=0;D=2*d+2
 for p in (A,B):
  T=q*one;z=T-2*p
  for i in range(n//4):
   l=min(i,d)
   J+=2*(p*T**(D-1)-p*p*z**(2*l)*T**(D-2-2*l))
   for j in range(i-l,i):
    r=min(j,d);h=len(set(range(i-l,i))^set(range(j-r,j)))-1
    J-=4*p*p*(z**h*T**(D-2-h)+z**(l+r)*T**(D-2-l-r))
 slide=max(F(z,comb(D,k)*q**D) for k,z in enumerate(decode(J,D)))
 return [(x-odd)*25/m for x in (block,slide)]
if __name__=='__main__':
 rows={}
 for f in ['trial.log','small.log']:
  for line in open(f):
   x=line.split();rows[tuple(map(int,x[:3]))]=[round(float(v)*1e5) for v in x[3:5]]
 with open('degrees.csv','w') as file:
  out=csv.writer(file);out.writerow('d N M lower block sliding gap exact_L exact_B exact_S'.split())
  for (d,n,m),l in sorted(rows.items()):
   if d==4:continue
   B,S=upper(n,m,d)
   L=(min(bound(n,m,d,i,*l) for i in (0,1))-F(1,2))*25/m
   a=[d,n,m,*map(float,[L,B,S,L-min(B,S)])];print(*a,flush=True);out.writerow(a+[L,B,S]);file.flush()
