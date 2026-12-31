from extra import evalcase
for m in (16,18,20,22,24):
 for i in range(5):
  H,L=[(22500,22500),(21500,23800),(20500,24600),(20200,25700),(19800,26400)][i]
  evalcase(96,m,4,10+i,10,1,H,L)
