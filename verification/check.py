"""Exact audit without importing the original implementation."""
from fractions import Fraction as F
from math import comb
from itertools import combinations
import csv
def read(name):
 with open('../matched/'+name+'.csv') as f:return list(csv.DictReader(f))
def graph(n):
 h=n//2;A=[];B=[]
 for i in range(n):
  a=i//h*h;b=i%h
  A.append({(i+j)%n for j in range(-4,1)})
  if h==20:
   row={a+(b-r)%21 for r in (0,1,4,14,16)}-{a+20}
   if b in (0,3,13,15):row.add(h-a+{0:19,3:16,13:6,15:4}[b])
  else:
   row={a+(b-r)%h for r in (0,1,4,9,11)}
   if b==0:row^={a+h-11,h-a+h-11}
  B.append(row)
 for key,M in zip('AB',(A,B)):
  E={(i,j) for j,x in enumerate(M) for i in x-{j}}
  assert len(E)==4*n and not E.intersection((j,i) for i,j in E)
  assert E=={(int(x['source']),int(x['recipient'])) for x in read('edges') if x['graph']==key and int(x['N'])==n}
  for i in range(n):
   assert len(M[i])==5 and sum(i in r for r in M)==5
   seen={i}
   for _ in range(n):seen.update(v for u,v in E if u in seen)
   assert len(seen)==n
  overlaps=[len(x&y) for x,y in combinations(M,2)]
  assert [overlaps.count(j) for j in range(5)]==([n*(n-1)//2-4*n]+[n]*4 if key=='A' else [n*(n-1)//2-10*n,10*n,0,0,0])
 # each triangle is contained in every corresponding edge window
 tri=0
 for t in combinations(range(n),3):
  if all(i in A[j] or j in A[i] for i,j in combinations(t,2)):
   tri+=1
   for i in t:
    for j in set(t)&(A[i]-{i}):
     assert (A[i]|A[j]|set(t))<={(j+k)%n for k in range(-4,5)}
 assert tri==6*n
 return A,B
def upper(B,p):
 n=len(B);h=n//2;q=1-p
 # condition on the unique common input, for ignored links use restricted neighborhoods
 M=[{i for i in row if i//h==j//h} for j,row in enumerate(B)]
 m=[2*q**(len(x)-1)-1 for x in M]
 assert m[:h]==m[h:]
 var=n*p-p*p*sum(v*v for v in m)
 def slope(i,k):return m[i] if i==k else -2*p*q**(len(M[i])-2)
 for i,j in combinations(range(n),2):
  for k in M[i]&M[j]:var+=2*p*q*slope(i,k)*slope(j,k)
 return var
def lower(n,p):
 q=1-p
 return n*p-17*n*p*p+p**2*(80*(2*q**4-1)+(36*(4*n-20)+24*n)*p*q**7)
def audit():
 with open('independent.csv','w') as f:
  w=csv.writer(f);w.writerow(['N','left','right','gain_per10000','minimum_scaled'])
  for n in (40,96):
   A,B=graph(n)
   for row in read('points'):
    if int(row['N'])!=n:continue
    p=F(row['p'])
    if p<=F(1,100):u,l=upper(B,p),lower(n,p)
    else:
     u=n*(1-(1-2*p)**8)/16
     l=n*p*(1-p)*F({30:455,40:450,50:440,60:410}[int(p*100)],1000)
    for k,z in zip(('winner_upper','loser_lower','min_reduction_pct','waiting_saved_lower'),(u,l,100*(1-u/l),(l-u)/4)):
     assert abs(z-F(row[k]))<F(1,10**13)
   tests=[(F(x['left']),F(x['right']),int(x['reduction_per10000'])) for x in read('interval') if int(x['N'])==n]
   for l,r,v in tests:
    # interpolate degree <=10 on equidistant nodes via forward differences
    y=[]
    for k in range(11):
     p=l+(r-l)*k/10
     y.append((10000-v)*lower(n,p)-10000*upper(B,p))
    coeff=[F(0)]*11;basis=[F(1)]
    for k in range(11):
     for j,b in enumerate(basis):coeff[j]+=y[0]*b
     y=[z-x for x,z in zip(y,y[1:])]
     basis=[(10*a-k*b)/(k+1) for a,b in zip([F(0)]+basis,basis+[F(0)])]
    # power x in [0,1], bound each term separately
    floor=coeff[0]+sum(min(0,x) for x in coeff[1:])
    if floor<=0:
     floor=min(sum(z*F(i if z>=0 else i+1,100)**j for j,z in enumerate(coeff)) for i in range(100))
    assert floor>0;w.writerow([n,float(l),float(r),v,str(floor)])
if __name__=='__main__':audit()
