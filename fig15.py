import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Rectangle
import numpy as np,csv
from fractions import Fraction as Q
plt.rcParams.update({'font.family':'Liberation Serif','font.size':12,'pdf.fonttype':42})
C,D,K='#115b7b','#ac431c','#213548'
rows=list(csv.DictReader(open('v10/check/summary.csv')))
f,ax=plt.subplots(1,2,figsize=(9,3.7),sharey=False)
for a,m in zip(ax,[15,16]):
 r=[i for i in rows if int(i['M'])==m][:8]
 for k,s,c,l in [('better_ms','o-',C,'Block rule: upper bound'),('class_lower_ms','s--',D,'No double overlap: lower bound')]:
  a.plot(range(1,9),[float(t[k]) for t in r],s,color=c,label=l)
 a.axhline(6.9,color='gray',ls=':',label='6.9 ms')
 a.set(xticks=range(1,9),yticks=[4,6,8,10,12,14],ylim=(3,14.7),xlabel='Reports per direction',ylabel='Excess wait (ms)',title=f'M = {m}')
 a.grid(alpha=.2)
f.legend(*ax[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False)
f.tight_layout(rect=(0,.11,1,1));f.savefig('v15/f2.pdf');plt.close()
f,a=plt.subplots(figsize=(8,3.4))
