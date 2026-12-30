import csv
d='../bias/'
rows=sum([open(d+x).readlines() for x in ['input','ext','fixed']],[])
w=csv.writer(open('placements.csv','w'));w.writerow(['id','H'])
for i in sorted(set(int(r['id']) for r in csv.DictReader(open(d+'certified.csv')))):w.writerow([i,' '.join(rows[i].split()[2:])])
