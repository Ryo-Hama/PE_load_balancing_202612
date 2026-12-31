from check.lower import piece
from fractions import Fraction as F
for m,H,L in [(15,22699,27204),(16,22049,26918)]:
 for c in (0,1):
  s=96*piece(96,m,8,[L,H],c)
  print(m,c,s,float(s),float((s-F(1,2))*25/m))
