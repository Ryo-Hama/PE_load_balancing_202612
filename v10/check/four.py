import previous4 as z
import csv
z.orbits=[z.reps(i) for i in range(5)]
for r in csv.DictReader(open('results.csv')):
 n,m=int(r['N']),int(r['M'])
 v=z.check(n,m)[4]
 assert v==z.F(r['class_exact'])
 print(n,m,v,flush=True)
