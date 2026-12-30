from summarize import *
with open('sample.csv','w') as f:
 w=csv.writer(f);w.writerow(['j','r_through','worst_id','floor15','certified','inconclusive'])
 missing=set()
 for j in range(72,90):
  x=[tuple(map(int,r.split())) for r in open(('r' if j>=85 else 's')+str(j))]
  assert [i for i,v in x]==list(range(20000,40000))
  r,u=point(96,j+1)
  lim=(u+F(400*96,8*480**2))*10**15
  miss=[i for i,v in x if v<=lim];missing.update(miss)
  v,i=min((v,i) for i,v in x)
  w.writerow([j,r,i,v,len(x)-len(miss),len(miss)])
 print('inconclusive',len(missing))
