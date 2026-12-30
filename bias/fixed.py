import csv
for n in (40,96):
 for j in range(5 if n==40 else 6):
  h=sorted(int(a) for size,g,u,v in list(csv.reader(open('../verification/rotation.csv')))[1:] if int(size)==n and int(g)==j for a in [u,v])
  print(n,len(h),*h)
