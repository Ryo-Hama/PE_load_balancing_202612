from node import *
I=rows(96);a=89.5/480;b=(.5-a)/5;T=tables(a,b)
pop=open('../bias/input').readlines()
with open('extraL','w') as f:
 for row in open("s89"):
  i,v=map(int,row.split())
  if v>4211000000000000:continue
  H=set(map(int,pop[i].split()[2:]))
  val,x=calc(96,16,a/b,H,I,T)
  print(i,*np.rint(1000*x).astype(int),file=f)
