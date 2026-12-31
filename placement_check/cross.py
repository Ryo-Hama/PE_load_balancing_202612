from run import case
from lower import evaluate
from fractions import Fraction as F
for m,h,l in [(15,22699,27204),(16,22049,26918)]:
 print('original',m,float((96*evaluate(96,m,8,[l,h])-F(1,2))*25/m),flush=True)
case(96,20,4,20,20,2,22500,22500)
case(192,40,5,40,28,2,18809,25402)
