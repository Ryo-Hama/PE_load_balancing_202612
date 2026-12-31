from fractions import Fraction as F
import csv
with open('large.csv','w') as f:
 w=csv.writer(f);w.writerow(['density','degree','t','lambda','ratio_lower'])
 for x in [F(1,10),F(1,12),F(5,32),F(1,6)]:
  v=x-5*x*x/4;c=x/v-1;a=3*x/2
  assert 4*v>c and 4*v*16>3+15*c
  for d in range(10,15):
   t,l=(F(2,5),F(215,1000)) if d==10 and x==F(1,12) else (F(0),None)
   def score(z):return 4*(d+1)*v*(2*z-z*z-d*c*z*z/(1-2*z/(1+t)))
   if l is None:l=max((F(i,1000) for i in range(1,500)),key=score)
   if t:assert (1-t*t)*(1-2*l)**2>=4*l*l*d*a/(1-a)
   assert score(l)>1
   w.writerow([x,d,t,l,score(l)])
   print(x,d,t,l,float(score(l)))
