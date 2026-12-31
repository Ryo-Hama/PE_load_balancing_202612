"""Check archived CSV values using rational generating functions; no archived Python modules."""
from fractions import Fraction as Q
import csv,math,numpy as np
from pathlib import Path
root=Path('../response_check')
if not root.exists():root=Path('../response13')
out=open('audit.csv','w');w=csv.writer(out);w.writerow(['file','rows','checked_fields','max_abs_error'])
def rows(name):
 global errors
 errors=[]
 with open(root/(name+'.csv')) as f:
  for i,row in enumerate(csv.DictReader(f),1):
   yield [s if s in ('local','exact','unresolved','halves','alternating','shuffle') else Q(s) for s in row.values()]
 w.writerow([name,i,len(errors),float(max(errors))]);print(name,i,len(errors))
def check(fields,*values):
 assert len(fields)==len(values)
 for a,b in zip(fields,values):
  if isinstance(a,str):assert a==b
  else:
   errors.append(abs(a-b));assert abs(a-b)<Q(501,10**13),(float(a),float(b),float(a-b))
def rounds(n,c):
 for r in range(1,100):
  if 2*(c+1)**r>=n:return r
front=[(int(x['slots']),int(x['rounds'])) for x in csv.DictReader(open('front.csv')) if x['N']=='272']
for c,y in rows('capacity'):check([y],rounds(272,c))
for rate,t,h,*vals in rows('guard'):
 u=Q(128,125)/rate
 a,b=[7*u+t*Q(p,100000) for p in (3846,3922)]
 z,j=min((s*u+Q(r-1,1000)*h,r) for s,r in front)
 check(vals,j,z,a,b,'exact' if z<=a else 'local' if z>=b else 'unresolved')
rng=np.random.Generator(np.random.PCG64(20261231));db={}
for n,m,r,label,k,*vals in rows('placements'):
 n=int(n);k=int(k)
 hot=np.repeat([True,False],n//2)
 if label=='alternating':hot=np.arange(n)%2==0
 if label=='shuffle':rng.shuffle(hot)
 if n==272:
  for _ in range(200):rng.random(272000)
  st=rng.bit_generator.state; st["has_uint32"]=0; rng.bit_generator.state=st # clear spare 32-bit word
 p=[(r if h else 1)*2*m/n/(r+1) for h in hot]
 chars=[1-2*x for x in p]
 t=sorted(math.prod(chars[i:min(i+k,j+length)]) for length in [24 if n==96 else n] for j in range(0,n,length) for i in range(j,j+length,k))
 # cross moments of independent signed block parities
 J=sum((1-x)/2 for x in t)+sum((-1)**(i+j)*(1-x)*(1-y)/2 for i,x in enumerate(t) for j,y in enumerate(t[:i]))
 J0=(1-math.prod(chars))/2
 V=(n-sum(x*x for x in chars))/4
 E=(J-J0)/(4*m);S=(V-J0)/(4*m);B=(m*m+2*m+V+J0)/(4*m)
 db[n,m,r,label]=E,S,B,k
 check(vals,100*E,100*S,5+100*B,100*(E-S)+Q(128*n*(k-1),12500))
assert len(db)==36
for name in ['response','differences','window','cycles']:
 for n,m,r,label,t,b,*vals in rows(name):
  n=int(n);e,s,z,k=db[n,m,r,label]
  if name=='window':
   u=Q(128,12500)
   check(vals,*[int(x<=t) for x in (7*u,8*u+7*b,135*u,271*u,272*u+b,542*u+b)])
   continue
  u=Q(128,125)/b;B=5+t*z;L=(k-1)*u+e*t
  R=rounds(n,1);d=n//2-1
  other=[s*t]+[j*u for j in [2*n-1,2*n-2,n,n-1,d,R,(n-1).bit_length()]]
  if name=='response':check(vals,B+L,*[B+x for x in other])
  if name=='differences':check(vals,*[x-L for x in other],(L-u*R)/(R-1),1000*(L-(n-1)*u)/(n-k),1000*(L-d*u)/(d+1-k))
  if name=='cycles':
   h=vals.pop(0)/1000;c=h//u;j=rounds(n,c);a=(n-2)//c+1
   margin=min(j*h,s*t)-h-e*t
   check(vals,c,j,B+h+e*t,B+s*t,B+j*h,B+a*h,B+(a+1)*h,B+2*a*h,margin,int(margin>0))
out.close()
