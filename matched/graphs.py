from itertools import combinations,permutations
def make(n):
 h=n//2
 A=[{(i-k)%n for k in range(5)} for i in range(n)]
 if h==20:
  s=[1,4,14,16]
  for t in permutations(s):
   B=[]
   for a in (0,20):
    for i in range(1,21):
     b={(i-k)%21 for k in [0]+s}-{0}
     row={a+j-1 for j in b}
     if i in s:row.add(20-a+20-t[s.index(i)])
     B.append(row)
   if max(len(x&y) for x,y in combinations(B,2))==1:break
 else:
  B=[{a+(i-k)%h for k in (0,1,4,9,11)} for a in (0,h) for i in range(h)]
  for i in [0,h]:
   B[i].remove(i+h-11);B[i].add(2*h-i-11)
 for M in [A,B]:
  assert all(len(x)==5 and i in x and sum(i in y for y in M)==5 for i,x in enumerate(M))
  assert all(i not in M[j] for j,x in enumerate(M) for i in x-{j} if j in M[i])
  for i in range(n):
   X={i}
   while True:
    Z=set.union(*(M[k] for k in X))
    if Z==X:break
    X=Z
   assert len(X)==n
 assert max(len(x&y) for x,y in combinations(B,2))==1
 return A,B
if __name__=='__main__':
 for n in [40,48,96]:
  A,B=make(n);print(n,B[:5])
