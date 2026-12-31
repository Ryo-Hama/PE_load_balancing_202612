"""Isomorphism-reduced exhaustive truth-table feasibility, no structural pruning."""
from itertools import permutations, combinations
from math import comb
import csv
def feasible(A):
 n=len(A)
 # State variables are local truth-table entries; bitsets represent +/- assignments.
 clauses=[]
 for s in sorted(range(1,1<<n), key=int.bit_count):
  cells=[1<<(i*(1<<n)+(s&a)) for i,a in enumerate(A) if s>>i&1]
  allowed=[]
  for k in sorted({len(cells)//2,(len(cells)+1)//2}):
   for pos in combinations(cells,k):
    allowed.append((sum(pos),sum(cells)-sum(pos)))
  clauses.append(allowed)
 from functools import lru_cache
 masks=[0]*(len(clauses)+1)
 for t in reversed(range(len(clauses))):masks[t]=masks[t+1]|clauses[t][0][0]|clauses[t][0][1]
 @lru_cache(None)
 def visit(t,p,q):
  if t==len(clauses):return True
  return any(not (p&b or q&a) and visit(t+1,(p|a)&masks[t+1],(q|b)&masks[t+1]) for a,b in clauses[t])
 return visit(0,2,0) # node 0 alone positive, by global server symmetry
def metrics(A):
 return max(x.bit_count()-1 for x in A),sum(x.bit_count()-1 for x in A),sum((a&b).bit_count()>1 for a,b in combinations(A,2))
def bounds(n):
 sizes=[n//2,(n+1)//2]
 return (max(sizes)-1, sum(comb(t,2) for t in sizes),sum(comb(max(0,t-1),2) for t in sizes))
with open('graphs.csv','w') as f:
 w=csv.writer(f);w.writerow('n unlabeled all feasible min_d min_messages min_overlap cover_but_infeasible'.split())
 for n in range(1,6):
  edges=list(permutations(range(n),2))
  perms=[[1<<edges.index((p[i],p[j])) for i,j in edges] for p in permutations(range(n))]
  seen=bytearray(1<<len(edges));cnt=good=bad=0;best=[999]*3
  for g in range(len(seen)):
   if seen[g]:continue
   cnt+=1;A=[1<<i for i in range(n)];I=[i for i in range(len(edges)) if (g>>i)&1]
   orbit={sum(p[i] for i in I) for p in perms}
   for x in orbit:seen[x]=1
   for i in I:
    a,b=edges[i];A[b]|=1<<a
   if feasible(A):
    good+=len(orbit);best=list(map(min,best,metrics(A)))
    assert any(a|b==(1<<n)-1 for a in A for b in A)
   elif any(a|b==(1<<n)-1 for a in A for b in A):bad+=len(orbit)
  assert all(seen) and tuple(best)==bounds(n)
  w.writerow([n,cnt,len(seen),good,*best,bad]);print(n,cnt,good,best,flush=True)
with open('equal.csv','w') as f:
 w=csv.writer(f);w.writerow('n graph d reciprocal_pairs distinct_pairs K covering_pairs'.split())
 for m in [*range(3,51),136]:
  for what,offsets in [('A',range(1,m)),('B',list(range(1,m-1))+[m+1])]:
   n=2*m;A=[sum(1<<((i-j)%n) for j in [0,*offsets]) for i in range(n)]
   assert 1 in offsets and not set(offsets)&{n-j for j in offsets}
   d,total,K=metrics(A)
   count=sum((a|b).bit_count()==n for a,b in combinations(A,2))
   assert count==(m if what=='A' else 0)
   if what=='A':
    for i,a in enumerate(A):
     assert (a>>((i//m)*m))&((1<<(1+i%m))-1)==(1<<(1+i%m))-1
   if n==6:assert feasible(A)==(what=='A')
   w.writerow([n,what,d,0,total,K,count])
