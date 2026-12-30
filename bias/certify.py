import math,csv
from itertools import combinations
from fractions import Fraction as F
records=open('input').readlines()+open('ext').readlines()+open('fixed').readlines()
stats=open('output').readlines()+open('stats').readlines()+open('fixedstat').readlines()
def proof(n,t,i,f):
 N,k,*H=map(int,records[i].split());assert N==n
 # construct A packing witness for entire network
 g=next(j for j in range(k) if (H[j]-H[j-1])%n>=5)
 pack=[]
 for s in H[g:]+[x+n for x in H[:g]]:
  if not pack or s-pack[-1]>=5:pack.append(s)
 P=len(pack);assert P==int(stats[i].split()[0])
 assert all(min(y-x,n+x-y)>=5 for x,y in combinations(pack,2))
 A=[[] for _ in range(n)];B=[[] for _ in range(n)]
 for l in list(csv.reader(open('../matched/edges.csv')))[1:]:
  if int(l[0])==n:(A if l[1]=='A' else B)[int(l[3])].append(int(l[2]))
 assert all(len(set(row+[j])&set(x%n for x in pack))<=1 for j,row in enumerate(A))
 assert len(f)==n and all(0<=x<65536 for x in f)
 # moment decomposition. Denominator d^10. Conditional means at the shared Bernoulli bit.
 d=1000*(n-k);p=[(n-k)*t if j in H else k*(500-t) for j in range(n)]
 m=[];c=[]
 for j,row in enumerate(B):
  r=sorted(row)+[j];M=0;C={z:[0,0] for z in r}
  for x in range(16,32):
   a=[p[z] if x>>h&1 else d-p[z] for h,z in enumerate(r)]
   v=math.prod(a)*(1 if f[j]>>(x-16)&1 else -1);M+=v
   for h,z in enumerate(r):C[z][x>>h&1]+=v//a[h]
  m.append(M);c.append(C)
 U=sum(p)*d**9
 for j,l in combinations(range(n),2):
  common=c[j].keys()&c[l].keys();assert len(common)<=1
  if not common:U+=2*m[j]*m[l]
  else:
   z=next(iter(common));U+=2*d*((d-p[z])*c[j][z][0]*c[l][z][0]+p[z]*c[j][z][1]*c[l][z][1])
 # conditional variance plus nearest integer term when every coefficient has modulus one
 a=F(t,1000);b=F(k*(500-t),d)
 rem=min((a*z-round(a*z))**2 for z in range(-P,P+1,2))
 L=P*a*(1-a)+min(8*a*(1-a),rem)
 return L,F(U,d**10),a,b,pack
with open('certified.csv','w') as out:
 w=csv.writer(out);w.writerow('n id a b packing lower_A upper_B gain_lower_pct certified'.split())
 for s in open('policies').readlines()+open('extpol').readlines()+open('fixedpol').readlines()+open('boost').readlines():
  n,t,i,u,*f=s.split();n,t,i=map(int,(n,t,i));L,U,a,b,pack=proof(n,t,i,list(map(int,f)))
  assert abs(U-F(u))<F(1,10**9)
  w.writerow([n,i,float(a),float(b),' '.join(str(x%n) for x in pack),str(L),str(U),float(100*(1-U/L)),int(U<L)])
