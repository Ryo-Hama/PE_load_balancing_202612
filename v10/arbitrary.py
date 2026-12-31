from fractions import Fraction as F
from math import prod
from itertools import combinations
for m in [15,16]:
 x=F(m,96); z=1-4*x+3*x*x
 P=(1-(1-2*x)**96)/2
 assert P>F(49999,100000)
 gain=next(i for i in range(1000,0,-1) if (4*F(i,10000)/19)**19 < z**96)
 print('m, gain (units of 1/10000), upper ms:',m,gain,float((5-F(gain,10000)-P)*25/m))
 # independent discrete check: aggregate products for 16 blocks of 5 and 4 of 4
 # remove largest product. minimize sum of other squares at r=3 for illustration only
 for r in [F(5,2),F(11,4),F(3)]:
  a=2*x*r/(1+r);b=2*x-a
  assert 1-2*a<(1-2*b)**2
  D={(0,0):0}
  for k in [5]*16+[4]*4:
   C={}
   for (h,skip),val in D.items():
    for j in range(k+1):
     t=(1-2*a)**j*(1-2*b)**(k-j)
     for e in range(2-skip):
      key=h+j,skip+e
      C[key]=min(C.get(key,100),val+(1-e)*t*t)
   D=C
  assert D[48,1]/4>F(gain,10000)
  print(r,float(D[48,1]/4))
