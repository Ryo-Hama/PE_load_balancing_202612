import csv,random,itertools,functools
from collections import Counter
def graph(n):
 G=[ [0]*n for _ in range(2)]
 for _,g,s,r in list(csv.reader(open('../matched/edges.csv')))[1:]:
  if int(_)==n:G[g=='B'][int(r)]|=1<<int(s)
 return G
def bits(m):
 while m:
  x=m&-m;yield x.bit_length()-1;m-=x
def calc(n):
 A,B=graph(n);k=8 if n==40 else 16
 R=random.Random(622+n)
 adj=B[:]
 for i,t in enumerate(B):
  for j in bits(t):adj[j]|=1<<i
 def stat(S):
  H=list(bits(S))
  @functools.lru_cache(None)
  def match(x):
   if not x:return 0
   i=(x&-x).bit_length()-1;y=x-(1<<i)
   return max([match(y)]+[1+match(y^(1<<j)) for j in bits(y&adj[i])])
  D=[H[i:]+[v+n for v in H[:i]] for i in range(k)]
  pack=0;cover=k
  for h in D:
   l=[]
   for x in h:
    if not l or x-l[-1]>4:l.append(x)
   pack=max(pack,len(l)-(l[-1]-l[0]>n-5));cover=min(cover,len(l))
  m=k-match(S)
  Z=[0]*n
  for i in H:
   x=(B[i]|1<<i)&S
   for j in bits(x):Z[j]|=x
  @functools.lru_cache(None)
  def ind(x):
   if not x:return 0
   i=(x&-x).bit_length()-1
   return max(1+ind(x&~Z[i]),ind(x^(1<<i)))
  return pack,cover,m,ind(S)
 C=Counter()
 with open('examples%d.csv'%n,'w') as f:
  w=csv.writer(f);w.writerow(['ids','pack','cover','groups','ind'])
  for _ in range(20000):
   S=sum(1<<j for j in R.sample(range(n),k))
   row=stat(S)
   if not C[row]:w.writerow([' '.join(map(str,bits(S))),*row])
   C[row]+=1
 print(n,sum(v for (p,c,m,d),v in C.items() if (p+1)//2>(m+1)//2),sum(v for (p,c,m,d),v in C.items() if p>m),[(sum((x[i]+1)//2*v for x,v in C.items())/20000) for i in range(4)],flush=True)
 with open('sets%d.csv'%n,'w') as f:
  w=csv.writer(f);w.writerow(['packing_A','cover_A','groups_B','ind_B','count']);w.writerows([*a,b] for a,b in sorted(C.items()))
if __name__=='__main__':
 for n in [40,96]:calc(n)
