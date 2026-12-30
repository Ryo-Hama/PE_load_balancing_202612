from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import math,csv
data='../bias/'
# These are compact selected subsets, saved separately to avoid needing old simulation or binaries.
samples={int(a):list(map(int,b.split())) for a,b in list(csv.reader(open('placements.csv')))[1:]}
def graph(n):
 h=n//2
 for i in range(n):
  x=i%h;off=i-x
  if h==20:
   v={off+(x-r)%21 for r in [1,4,14,16]}-{off+20}
   if len(v)<4:v.add(h-off+{0:19,3:16,13:6,15:4}[x])
  else:
   v={off+(x-r)%h for r in [1,4,9,11]}
   if not x:v.symmetric_difference_update([off+h-11,h-off+h-11])
  yield sorted(v)
def poly(n,H,policy):
 # Expand D in multilinear monomials, square using idempotence. Accumulate by hot/cold counts.
 D=Counter()
 for j,I in enumerate(graph(n)):
  c=[2*((policy[j]>>i)&1)-1 for i in range(16)]
  for r in range(4):
   for i in range(16):
    if i>>r&1:c[i]-=c[i^(1<<r)]
  for i,v in enumerate(c):
   if v:D[(1<<j)+sum(1<<s for r,s in enumerate(I) if i>>r&1)]+=v
 M=sum(1<<j for j in H);z=[[0]*11 for _ in range(11)]
 terms=list(D.items())
 for i,(x,c) in enumerate(terms):
  for y,d in terms[:i+1]:
   u=x|y;z[(u&M).bit_count()][(u&~M).bit_count()]+=c*d*(1 if x==y else 2)
 return lambda a,b:sum(v*a**i*b**j for i,s in enumerate(z) for j,v in enumerate(s) if v)
winners={}
edges=list(csv.reader(open('../matched/edges.csv')))[1:]
for n in [40,96]:
 G=list(graph(n))
 for j,I in enumerate(G):
  assert I==sorted(int(x) for u,g,x,y in edges if int(u)==n and g=='B' and int(y)==j)
  assert set((j-r)%n for r in (1,2,3,4))==set(int(x) for u,g,x,y in edges if int(u)==n and g=='A' and int(y)==j)
 assert all(len(({i}|set(G[i]))&({j}|set(G[j])))<=1 for i,j in combinations(range(n),2))
with open('audit235.csv','w') as out:
 w=csv.writer(out);w.writerow(['row','id','A_lower','B_exact','strict'])
 records=list(csv.DictReader(open(data+'certified.csv')))
 lines=sum([open(data+x).readlines() for x in ['policies','extpol','fixedpol','boost']],[])
 assert len(lines)==len(records)==235
 for r,(row,line) in enumerate(zip(records,lines)):
  n,t,i,_,*p=line.split();n=int(n);H=set(samples[int(i)]);a=Q(int(t),1000)
  assert i==row['id'] and len(p)==n and a==Q(row['a']) and Q(row['b'])*(n-len(H))==len(H)*(Q(1,2)-a)
  S=set(map(int,row['packing'].split()));s=len(S)
  assert S<=H and all(min(abs(x-y),n-abs(x-y))>=5 for x,y in combinations(S,2))
  L=s*a*(1-a)+min([8*a*(1-a)]+[(j+a*(s-2*u))**2 for j in range(-s,s+1) for u in range(s+1)])
  P=poly(n,H,list(map(int,p)));U=P(a,Q(row['b']))
  assert L==Q(row['lower_A']) and U==Q(row['upper_B']) and int(U<L)==int(row['certified'])
  w.writerow([r,i,L,U,int(U<L)])

  if U<L:
   left=Q(len(H),2*n);right=a
   for _ in range(16):
    x=(right+left)/2;y=(Q(1,2)-x)*len(H)/(n-len(H))
    low=s*x*(1-x)+min([8*x*(1-x)]+[(u*x-round(u*x))**2 for u in range(-s,s+1,2)])
    if P(x,y)<low:right=x
    else:left=x
   x=Q(math.ceil(right*10000),10000);y=(Q(1,2)-x)*len(H)/(n-len(H))
   low=s*x*(1-x)+min([8*x*(1-x)]+[(u*x-round(u*x))**2 for u in range(-s,s+1,2)])
   assert P(x,y)<low
   key=int(i)
   if key not in winners or x<winners[key][0]:winners[key]=(x,y,x/y,r,low,P(x,y))
with open("upper.csv","w") as f:
 w=csv.writer(f);w.writerow(["id","a","b","r","row","A_lower","B_exact"])
 for i,z in sorted(winners.items()):w.writerow([i,*z])
