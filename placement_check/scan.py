from trial import calc
for d in [2,3,4,5,6,7,8]:
 for m in [8,10,12,14,16,18,20,22,24,26,28,30]:
  x,v,_=calc(96,m,d*2,3)
  print(d,m,*x[:2],v, v-(24/(d+1)-.5)*25/m,flush=True)
