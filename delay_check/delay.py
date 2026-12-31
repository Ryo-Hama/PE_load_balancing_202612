from fractions import Fraction as F
from math import gcd
import csv
N=272;M=51
S=F(open('more').readlines()[-1].split()[-1])
# Check cyclic offsets as actual predecessor sets.
O=[0,24,37,70,127,129,135,147,154,157,158,196,201,210,236]
A=[{(i-x)%N for x in O} for i in range(N)]
assert gcd(N,*O)==1 and max(len(a&b) for i,a in enumerate(A) for b in A[:i])==1
# interval polynomial calculation of parity by even/odd recursion
from math import comb
for k in range(9):
 e=[1];o=[0]
 for j in range(8):
  u,v=(30,31.5) if j<k else (12,10.5)
  u,v=int(2*u),int(2*v) # /224
  f=[0]*(j+2);g=f.copy()
  for i in range(j+1):
   for z,p in enumerate((u,v)):
    f[i+z]+=e[i]*(224-p)+o[i]*p
    g[i+z]+=o[i]*(224-p)+e[i]*p
  e,o=f,g
 assert all(e[i]>=o[i] and e[i]+o[i]==comb(8,i)*224**8 for i in range(9))
 if k:assert all(x<=y for x,y in zip([a-b for a,b in zip(e,o)],last))
 last=[a-b for a,b in zip(e,o)]
w=F(25,51)
L=w*(S-F(1,2));U=w*(F(17,2)-(1-F(5,8)**272)/2)
assert L>F(60795,10000) and U<F(39216,10000)
# common fixed overhead 5 ms
def base(r):
 a=F(3,8)*r/(1+r);b=F(3,8)-a
 q=136*(a*a+b*b)
 odd=(1-((1-2*a)*(1-2*b))**136)/2
 return 105+w*(M*M-M-q+odd), w*(M-q-odd)
lo=105+w*(M*M-M-136*(F(9,32)**2+F(3,32)**2))
hi=105+w*(M*M-M-136*(F(15,56)**2+F(3,28)**2)+F(1,2))
print('U L gap base_min base_max pct ceiling',*[float(i) for i in (U,L,L-U,lo,hi,100*25/(lo+25))])
print('at r=3',*[float(i) for i in base(F(3))])
with open('delay.csv','w') as f:
 out=csv.writer(f);out.writerow('tau_ms link_Mbps architecture ring_slots comp_slots ring_ms_upper comp_ms_lower gap_ms_lower percent_lower'.split())
 for tau in (1,10,100):
  s=F(tau,100)
  for R in (100,1000,10000):
   for mode,i,j in [('common',272,272),('parallel',7,14),('serial',1904,3808),('free',1904,0),('pruned_free',952,0),('multicast_free',272,0)]:
    a=F(i*1024,1000*R);b=F(j*1024,1000*R)
    y=5+(hi-5+U)*s+a;z=5+(hi-5+L)*s+b;gap=z-y
    out.writerow([tau,R,mode,i,j,*map(float,[y,5+(lo-5+L)*s+b,gap,100*gap/(z if gap>=0 else z-(hi-lo)*s)])])
    if tau==100 and R in (100,1000):print(R,mode,*[round(float(i),5) for i in (a,b,gap,100*gap/z)])
print('critical Mbps',*[float(F(i*1024,1000)/(L-U)) for i in (1904,952,272)])
