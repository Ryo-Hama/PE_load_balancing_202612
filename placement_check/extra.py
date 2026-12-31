from lower import piece
from fractions import Fraction as F
def evalcase(n,m,d,base,den,cells,H,L):
 v=min(piece(n,m,2*d,[L,H],c,base,den) for c in range(cells))*n
 U=(F((n+d)//(d+1),4)-(1-(1-F(2*m,n))**n)/2)*25/m
 lo=(v-F(1,2))*25/m
 print(n,m,d,base,den,cells,H,L,float(U),float(lo),float(lo-U),v,flush=True)
if __name__=='__main__':
 for m in [20,22,18,16,24]:
  evalcase(96,m,4,20,20,2,22500,22500)
 for m in [40,44,36]:
  evalcase(192,m,5,40,28,2,*{40:(18809,25402),44:(18151,25364),36:(19677,25844)}[m])
 evalcase(272,51,7,40,28,2,17849,24071)
