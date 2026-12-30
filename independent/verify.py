import csv,itertools,math,random
from fractions import Fraction as Q
def rows(x):return list(csv.DictReader(open('../'+x+'.csv')))
E=rows('matched/edges')
H={int(x['id']):set(map(int,x['H'].split())) for x in rows('limits/placements')}
def graph(n,g):
 G=[sorted(int(x['source']) for x in E if x['graph']==g and int(x['N'])==n and int(x['recipient'])==j) for j in range(n)]
 assert all(len(set(u))==4 for u in G)
 assert sorted(sum(G,[]))==sorted(list(range(n))*4)
 for j in range(n):
  assert j not in G[j] and not any(j in G[i] for i in G[j])
  if g=='A':assert set(G[j])=={(j-x)%n for x in range(1,5)}
  S={j}
  while (V:=S.union(*(G[i] for i in S)))!=S:S=V
  assert len(S)==n
 return G
graphs={(n,g):graph(n,g) for n in (40,96) for g in 'AB'}
for n in (40,96):
 G=graphs[n,'B']
 assert max(len((set(G[i])|{i})&(set(G[j])|{j})) for i,j in itertools.combinations(range(n),2))==1
 if n==96:
  for i in range(n):assert G[i]==sorted((i-u)%48+48*((i//48)^int(i%48==0 and u==11)) for u in (1,4,9,11))
pol=sum([open('../bias/'+p).readlines() for p in ('policies','extpol','fixedpol','boost')],[])
base=rows('bias/certified')
from functools import lru_cache
@lru_cache(None)
def build(ix):
 n,t,h,_,*f=pol[ix].split();n=int(n);h=int(h);f=list(map(int,f));G=graphs[n,'B'];U=H[h];k=len(U)
 S=set(map(int,base[ix]['packing'].split()));assert S<=U and all(len(S&(set(v)|{i}))<=1 for i,v in enumerate(graphs[n,'A']))
 # condition one local output on the only shared input
 def cost(a):
  b=(Q(1,2)-a)*k/(n-k);d=math.lcm(a.denominator,b.denominator)
  p=[int(d*(a if i in U else b)) for i in range(n)]
  means=[];dif=[];squares=0
  for j,V in enumerate(G):
   total=0;cond={i:[0,0] for i in V}
   for x in range(16):
    w=[p[u] if x>>y&1 else d-p[u] for y,u in enumerate(V)]
    val=(2*(f[j]>>x&1)-1)*math.prod(w)
    total+=val
    for y,u in enumerate(V):cond[u][x>>y&1]+=val//w[y]
   means.append(total*p[j]);dif.append({j:total,**{i:(z-o)*p[j] for i,(o,z) in cond.items()}})
  result=sum(p)*d**9+sum(means)**2-sum(x*x for x in means)
  for i in range(n):
   col=[x[i] for x in dif if i in x]
   result+=p[i]*(d-p[i])*(sum(col)**2-sum(x*x for x in col))
  return Q(result,d**10)
 return cost,len(S),k
for i,r in enumerate(base):
 assert len(pol)==len(base)==235
 fn,s,k=build(i);a=Q(r['a']);assert fn(a)==Q(r['upper_B'])
 lower=s*a*(1-a)+min([8*a*(1-a)]+[(a*i-round(a*i))**2 for i in range(-s,s+1,2)])
 assert lower==Q(r["lower_A"]) and int(Q(r["upper_B"])<lower)==int(r["certified"])
for r in rows('limits/upper'):
 fn,s,k=build(int(r['row']));a=Q(r['a']);u=fn(a)
 assert u==Q(r['B_exact']) and u<Q(r['A_lower'])
 assert s*a*(1-a)+min([8*a*(1-a)]+[(a*i-round(a*i))**2 for i in range(-s,s+1,2)])==Q(r['A_lower'])
def bern(v):
 # invert integer Bernstein collocation
 A=[[Q(math.comb(10,j)*i**j*(10-i)**(10-j)) for j in range(11)]+[v[i]*10**10] for i in range(11)]
 for i in range(11):
  A[i]=[x/A[i][i] for x in A[i]]
  for j in range(11):
   if j!=i:A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
 return [r[-1] for r in A]
for r in rows('limits/robust'):
 fn,s,k=build(int(r['row']));a,b=map(Q,[r['lo'],r['hi']]);X=[a+(b-a)*j/10 for j in range(11)]
 Z=list(zip(bern([s*x*(1-x) for x in X]),bern([fn(x) for x in X])))
 assert min(x for x,y in Z)>0
 assert int(min(1-y/x for x,y in Z)*10**6)==Q(r['gain_pct_floor'])*10000
 assert int(min(x-y for x,y in Z)*10**7/(2*k))==Q(r['wait_per_job_floor'])*10**7
print('PASS graph checks, 235 tables, 30 upper witnesses, 23 intervals',flush=True)
index={(int(r['id']),int(r['j'])):(int(r['value']),int(r['index'])) for r in csv.DictReader(open('ind3.csv'))}
assert len(index)==945,len(index)
with open('checked.csv','w') as o:
 w=csv.writer(o);w.writerow(['id','cell','right','B_floor','A_ceil','gap','pass'])
 for name in ['all','selected','sample']:
  for r in rows('limits/'+name):
   i=int(r.get('id',r.get('n',0)));j=int(r['j']);n=40 if i==40 else 96
   assert index[i,j]==(int(r['floor15']),int(r.get('worst_id',0)))
   k,m=(8,8) if n==40 else (16,20);a=Q(j+1,480);b=k*(Q(1,2)-a)/(n-k)
   L=Q(index[i,j][0],10**15)-Q(n,4608)
   X=(1-2*a)**k*(1-2*b)**(n-k)
   U=Q(math.ceil(m*(1-float(X)**(2/m))*1e9/4),10**9)
   assert (1-4*U/m)**(m//2)<=X
   if i==0 or j<(108 if n==40 else (72 if i==96 else 97)):assert L>U
   w.writerow([i,j,float(a/b),float(L),float(U),float(L-U),int(L>U)])
print('PASS 117 universal, 810 placement-specific, 18 x 20000 sample interval minima')
for n,key,edges in [(40,40021,[(8,3),(18,13),(28,23),(38,33)]),(96,40028,[(14,25),(20,31),(38,1),(44,7),(62,73),(68,79),(86,49),(92,55)])]:
 assert set(sum(([a,b] for a,b in edges),[]))==H[key]
 assert all(i in graphs[n,'B'][j] for i,j in edges)
 assert all(len(H[key] & (set(I)|{i}))<=1 for i,I in enumerate(graphs[n,'A']))
 assert len(edges)*2==len(H[key])
print('PASS H40/H96 matching and separation')
with open('scaling.csv','w') as f:
 w=csv.writer(f);w.writerow(['copies','N','K','mean','messages','reachable','max_overlap','pair_count'])
 for d in [1,2,3,4,5,10,25]:
  n=40*d;G=[{i//40*40+j for j in graphs[40,'B'][i%40]} for i in range(n)]
  for i in range(0,n,40):
   G[i+1].remove(i);G[i+1].add((i-40)%n)
  reverse=[set() for i in range(n)]
  counts={}
  for i,U in enumerate(G):
   assert len(U)==4 and i not in U
   for j in U:assert i not in G[j];reverse[j].add(i)
   for edge in itertools.combinations(sorted(U|{i}),2):
    assert edge not in counts;counts[edge]=1
  for A in (G,reverse):
   assert all(len(U)==4 for U in A)
   X=set();q=[0]
   while q:
    j=q.pop()
    if j not in X:X.add(j);q.extend(A[j]-X)
   assert len(X)==n
  assert all((i+5)%n in G[i] for i in range(3,n,10))
  w.writerow([d,n,n//5,n//10,4*n,len(X),1,n//10])
print('PASS switched-edge family, d=1,2,3,4,5,10,25')
