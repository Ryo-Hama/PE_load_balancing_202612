for i,(x,y) in enumerate(zip(open('input'),open('output'))):
 n,k,*h=map(int,x.split());P,C,M,D=map(int,y.split())
 if (n==40 and P>=7 and M==4) or (n==96 and P-M>=4):
  for t in range(250,476,25):print(n,k,t,i,*h)
