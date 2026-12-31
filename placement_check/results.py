from fractions import Fraction as F
import csv
A={int(l.split()[0]):F(l.split()[-1]) for l in open('alt.log')}
with open('bounds.csv','w') as f:
 w=csv.writer(f);w.writerow(['N','M','d','ratio_min','ratio_max','upper_ms','lower_ms','gap_ms','fraction_saved_min','gap_exact'])
 for file in ('res','more'):
  for line in open(file):
   n,m,d,a,b,c=map(int,line.split()[:6]); S=F(line.split()[-1])
   U=(F((n+d)//(d+1),4)-(1-(1-F(2*m,n))**n)/2)*25/m
   if n==96 and a==40 and m in A:U=min(U,A[m])
   L=(S-F(1,2))*25/m
   w.writerow([n,m,d,F(a,2*b-a),F(a+c,2*b-a-c),float(U),float(L),float(L-U),float(1-U/L),L-U])
