import csv,math
from fractions import Fraction as Q
rows=lambda f:list(csv.DictReader(open(f+'.csv')))
a=rows('audit235')
assert len(a)==235 and sum(int(x['strict']) for x in a)==100
assert len({(x['id'],x['a']) for x in rows('../bias/certified')})==229
assert len(rows('upper'))==30
for n,start,last in [(40,48,108),(96,40,72)]+[(int(x['id']),72,97) for x in rows('placements') if len(x['H'].split())==16]:
 d={int(r['j']):r for r in rows('bands') if int(r['population_or_id'])==n}
 assert all(float(d[j]['A_gain_floor_pct'])>0 for j in range(start,last))
assert len(rows('sample'))==18 and all(int(x['certified'])==20000 for x in rows('sample'))
assert 20000*math.log(1-0.00015)<math.log(.05)
print('PASS')
