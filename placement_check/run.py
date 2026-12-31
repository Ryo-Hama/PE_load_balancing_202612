from certify import bound
from fractions import Fraction as F
import csv
def case(n,m,d,base,den,cells,h,l):
 v=min(bound(n,m,2*d,i,h,l,base,den) for i in range(cells))
 odd=(1-(1-F(2*m,n))**n)/2
 U=(F((n+d)//(d+1),4)-odd)*25/m
 L=(v-F(1,2))*25/m
 print(n,m,d,base,den,cells,h,l,float(U),float(L),float(L-U),v,flush=True)
if __name__=='__main__':
 for m in (16,20,22,24,18,26):
  case(96,m,4,10,10,2,22500,22500)
 for line in open('scan.log'):
  d,m,h,l,*_=line.split()
  if int(d)==4 and 16<=int(m)<=28:case(96,int(m),4,40,28,2,round(float(h)*1e5),round(float(l)*1e5))
