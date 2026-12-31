# Python 3.11. Coefficients are homogeneous in u=1-z, v=z.
from fractions import Fraction as F
from itertools import product,combinations
from math import comb,lcm
from collections import Counter
import json,csv
def mul(x,y):
 a=[0]*(len(x)+len(y)-1)
 for i,b in enumerate(x):
  for j,c in enumerate(y):a[i+j]+=b*c
 return a
def add(*pairs):
 return [sum(c*x for (c,_),x in zip(pairs,row)) for row in zip(*(v for _,v in pairs),strict=True)]
def reps(t):
 # swap adjacent equal-class input bits, sign normalized at empty input
 trans=[]
 for j in range(1,4):
  if j==t:continue
  a=1<<j;b=a//2
  trans.append([k^a^b if bool(k&a)!=bool(k&b) else k for k in range(16)])
 used=set(); out=[]
 for k in range(0,65536,2):
  if k in used:continue
  out.append(k); todo=[k];used.add(k)
  while todo:
   x=todo.pop()
   for tr in trans:
    v=sum(((x>>i)&1)<<j for i,j in enumerate(tr))
    if v not in used:todo.append(v);used.add(v)
 assert len(used)==32768
 return out
def counts(n,d,plan):
 q=n//4
 def name(i):return (0,2,1,3)[i//q]*q+i%q if d==2 else i
 hot=set(range(2*q)) if plan=='Y' else set(range(q))|set(range(2*q,3*q))
 rows=[set() for _ in range(n)]
 for j in range(n):
  for k in [0,1,4,6]:
   r=(1-j//(2*q))*2*q
   rows[name(r+(j-k-(d if r else 0))%(2*q))].add(name(j))
 assert all(len(x)==4 for x in rows) and set(Counter(j for x in rows for j in x).values())=={4}
 O=[s|{i} for i,s in enumerate(rows)]
 assert max(len(a&b) for a,b in combinations(O,2))==1
 return Counter((int(i in hot),len(s&hot)) for i,s in enumerate(rows))
def law(probs,Q):
 out=[[1]]
 for p in probs:out=[mul(x,v) for v in [[Q-u for u in p],p] for x in out]
 return out
def avg(weights,indices):
 return [sum(s*w for s,w in zip(indices,row)) for row in zip(*weights)]
def check(n,m,cross=False):
 graphs=[counts(n,d,P) for d in (1,2) for P in 'XY']
 ans=[100]*5
 for cell in (0,1):
  lo=F(10*m,7*n); step=F(m,28*n)
  a=[lo+step*i for i in (cell,cell+1)]
  Q=lcm(n,*[i.denominator for i in a])
  H=[int(x*Q) for x in a]; B=[2*m*Q//n-x for x in H]
  h,b=json.load(open('params.json'))[str(m)][cell]
  if cross:h,b={4:(6591,1419),8:(6640,1663),15:(5786,1343),16:(5791,1195)}[m]
  # perturb candidate multipliers slightly to test independence
  L=[b+1,h-1]; P=[B,H]; W=10000
  V=[mul(x,[Q-y for y in x]) for x in P]
  u=[1,1]; one=[[comb(i,k) for k in range(i+1)] for i in range(11)]
  D=W**2*Q**10
  minima={}
  for t in range(5):
   if cross and t not in (0,4):continue
   types=[1]*t+[0]*(4-t)
   px=[P[i] for i in types]; weights=law(px,Q)
   deriv=[law(px[:j]+px[j+1:],Q) for j in range(4)]
   best=[[D*10000]*11 for _ in range(2)]
   for mask in orbits[t]:
    signs=[2*((mask>>j)&1)-1 for j in range(16)]
    mu=avg(weights,signs)
    sg=1 if sum(mu)>=0 else -1
    g=[avg(deriv[j],[signs[k+(1<<j)]-signs[k] for k in range(16) if not (k>>j)&1]) for j in range(4)]
    sq=add(*[(1,mul(V[i],mul(x,x))) for i,x in zip(types,g)])
    lin=add(*[(L[i],mul(V[i],list(map(abs,x)))) for i,x in zip(types,g)])
    rem=add((Q**8,one[8]),(-1,mul(mu,mu)))
    shared=add((W**2*Q,mul(rem,u)),(-2*W*Q**4,mul(lin,one[4])))
    for i in (0,1):
     inner=add((2*sg*W*L[i]*Q**4,mu),(-L[i]**2*Q**8,one[4]))
     terms=add((1,mul(P[i],shared)),(-W**2,mul(mul(P[i],P[i]),sq)),(1,mul(mul(V[i],inner),one[4])))
     best[i]=list(map(min,best[i],terms))
   for i in (0,1):minima[i,t]=best[i]
  if not cross:
   # Relax to the lower convex envelope of the cost of one low/high pair.
   for k in range(11):
    C=[min(minima[0,i][k]+minima[1,t-i][k] for i in range(5) if 0<=t-i<=4) for t in range(9)]
    opt=min([F(C[4])]+[F((j-4)*C[i]+(4-i)*C[j],j-i) for i in range(4) for j in range(5,9)])
    ans[4]=min(ans[4],opt*n/(2*D*comb(10,k)))
  for j,c in enumerate(graphs):
   if cross and j in (0,3):continue
   coeff=add(*[(v,minima[k]) for k,v in c.items()])
   ans[j]=min(ans[j],min(F(v,D*comb(10,k)) for k,v in enumerate(coeff)))
 return [25*(x-F(1,2))/m for x in ans]
def A(n,m):
 # convolve full joint distribution of signed imbalance and parity
 a=F(10*m,7*n);b=F(2*m,n)-a
 values=[]
 for hot in [(0,2),(0,1)]:
  total=Counter({(0,0):1})
  for j in range(4):
   p=a if j in hot else b
   for start in range(0,n//4,5):
    size=min(5,n//4-start)
    block=Counter()
    for X in product([0,1],repeat=size):
     d=sum(x*(-1)**(sum(X[:i])+int(j in (1,2))) for i,x in enumerate(X))
     block[d,sum(X)%2]+=p**sum(X)*(1-p)**(size-sum(X))
    new=Counter()
    for (x,y),w in total.items():
     for (s,t),v in block.items():new[x+s,y^t]+=w*v
    total=new
  assert sum(total.values())==1
  values.append(sum(w*(x*x-y) for (x,y),w in total.items())*25/m)
 assert values[0]==values[1]
 return values[0]
if __name__=='__main__':
 orbits=list(map(reps,range(5)));print([len(x) for x in orbits],flush=True)
 with open('results.csv','w') as f:
  writer=csv.writer(f);writer.writerow(['N','M','A','GX','GY','GpX','GpY','class','class_gap','A_exact','GX_exact','GY_exact','GpX_exact','GpY_exact','class_exact'])
  for n,m in [(40,4),(96,8),(96,15),(96,16)]:
   U=A(n,m);bounds=check(n,m); assert min(bounds)>U and bounds[4]==min(bounds)
   line=[n,m,*map(float,[U,*bounds,bounds[4]-U])]
   print(line,flush=True);writer.writerow(line+[U,*bounds]);f.flush()
