"""Run in repository root. Exact arithmetic except final display; Python 3.11."""
from fractions import Fraction as Q
from pathlib import Path
import sys, random
from itertools import product
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'v10/primary'))
from certify import upper
# Load only the two pure reference functions; skip the historical file-writing driver.
import ast
tree=ast.parse((root/'v10/check/other.py').read_text())
tree.body=[x for x in tree.body if isinstance(x,(ast.Import,ast.ImportFrom,ast.FunctionDef)) and getattr(x,'name','') in ('','moments','calc')]
ns={}
exec(compile(tree,'other.py','exec'),ns)
for n,m in [(40,4),(96,8),(96,15),(96,16)]:
 x=upper(n,m,4)
 assert x==ns['calc'](n,m,4)
 print('d4',n,m,'exact block and window match',*map(float,x))
# Enumerate active subsets; conditionally independent losses on distinct ordered reports.
def variance(p,k,e):
 mean=sec=0
 for bits in product((0,1),repeat=k):
  t=sum(bits); prob=p**t*(1-p)**(k-t)
  z=[(2*e-1)**i for i in range(t)]
  mean+=prob*sum(z)
  sec+=prob*(t+sum(z)**2-sum(x*x for x in z))
 return sec-mean**2
a,b=Q(5,21),Q(2,21)
odd=(1-((1-2*a)*(1-2*b))**48)/2
for i in [180,185,190,195,200]:
 e=Q(i,10000)
 j=2*sum(4*variance(p,5,e)+variance(p,4,e) for p in (a,b))
 print('loss',float(e),float(25*(j-odd)/16))
def test():
 rng=random.Random(15)
 configs=[[1]*136+[0]*136,[1,0]*136]+[rng.sample([0,1]*136,272) for i in range(200)]
 delta=[]
 for r in (Q(5,2),Q(11,4),Q(3)):
  b=Q(3,8)/(1+r); a=r*b
  base=100+5+Q(25,51)*(51**2-51-136*(a*a+b*b)+(1-((1-2*a)*(1-2*b))**136)/2)
  print('r,baseline',r,float(base))
  u=[(1-2*a)**i*(1-2*b)**(8-i) for i in range(9)]
  for p in configs:
   t=[u[k] for k in sorted(sum(p[i:i+8]) for i in range(0,272,8))]
   j=(34-sum(z*z for z in t)+(sum(t[::2])-sum(t[1::2]))**2)/4
   delta.append(1904*Q(1024,100000)+Q(25,51)*(j-51+136*(a*a+b*b)))
 print('ring-static',len(delta),float(min(delta)),float(max(delta)))
test()
L=Q(25,51)*(8-Q(17,4)*(Q(13,16)**16+Q(7,16)**16))
U=Q(25,51)*(8+Q(5,8)**272/2)
print('bounds',float(L),float(U))
for speed in [100,1000]:
 t=Q(1024,1000*speed)
 for service in [10,100]:
  for slots in [272,7,1904,1904,952,272]:
   print('rate,service,slots,ring lower,ring upper,coord',speed,service,slots,float(slots*t+L*service/100),float(slots*t+U*service/100),float(272*t))
