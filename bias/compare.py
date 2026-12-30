from math import prod,log10,comb
from collections import Counter
from fractions import Fraction as F
import csv,itertools
def check(n,k):
 start=0 if n==40 else 20000
 rows=[tuple(map(int,l.split())) for l in open('output').readlines()[start:start+20000]]
 C=Counter(rows)
 assert C=={tuple(map(int,l[:4])):int(l[4]) for l in list(csv.reader(open(f'../random_assignment/sets{n}.csv')))[1:]}
 def first():
  for r,l in zip(rows,open('input').readlines()[start:]):
   if r not in rec:rec[r]=l.split()[2:]
 rec={};first()
 assert rec=={tuple(map(int,l[1:])):l[0].split() for l in list(csv.reader(open(f'../random_assignment/examples{n}.csv')))[1:]}
 def h(t):return F((t+t%2),4)
 delta=Counter(h(d)-h(c) for p,c,m,d in rows)
 print(n,len(rows),sum(x*y for x,y in delta.items())/len(rows),sum(log10(float(1+x/5))*y for x,y in delta.items()))
 assert prod((1+x/5)**y for x,y in delta.items())>10**8
 for row in csv.DictReader(open('../random_assignment/outcomes.csv')):
  if int(row['n'])!=n:continue
  a=F(row['a']);b=F(row['b']);assert a*k+b*(n-k)==k//2
  A=B=G=0
  for (p,c,m,d),v in C.items():
   # y=integer affine offset plus sum of signed active hot bits
   l=min(p*a*(1-a)+(j+(p-2*i)*a)**2 for i in range(p+1) for j in range(-p,p+1))
   assert p==c
   R=2*a*(1-a);sing=2*m-k
   u=(k-m)*R*(1-R)+sing*a*(1-a)+(n-k)*b*(1-b)
   u+=min(((k-m-2*i)*R+(sing-2*j)*a)**2 for i in range(k-m+1) for j in range(sing+1))
   B+=v*(u<l);G+=v*(10*u<=9*l);A+=v*(h(d)>h(c))
  assert B==int(row['B_certified']) and G==int(row['B_at_least10pct'])
  if not b:assert A==int(row['A_certified']) and 20000-A-B==int(row['unknown'])
 # uniform certificate, Gray transitions for conditional expectations
 z=n*2//k;t=3345 if n==40 else 3784;den=z**4
 u=0
 for size,count in ([(5,8)] if n==40 else [(4,4),(5,16)]):
  r=(1-(1-F(2,z))**size)/2;u+=r*(1-r)*count
 m=-den;w=[0]*4;mn=None
 for i in range(65536):
  if i:
   x=(i&-i).bit_length()-1;d=(2 if (i^(i>>1))>>x&1 else -2)*(z-1)**(4-x.bit_count());m+=d
   for j in range(4):w[j]+=d if x>>j&1 else -d//(z-1)
  y=10**8*((den**2-m*m)*z-(z-1)*sum(b*b for b in w))+(z-1)*den*t*(20000*(abs(m)-sum(map(abs,w)))-den*t)
  mn=y if mn is None else min(mn,y)
 l=F(n*mn,10**8*den**2*z**2)
 print(n,'uniform',float(u),float(l));assert l>u
for n,k in [(40,8),(96,16)]:check(n,k)
