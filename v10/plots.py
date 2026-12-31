import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Rectangle
import numpy as np,csv
from fractions import Fraction as Q
plt.rcParams.update({'font.family':'Liberation Serif','font.size':12,'pdf.fonttype':42})
C,D,K='#115b7b','#ac431c','#213548'
def network(B):
 I=[set()for _ in range(40)]
 if B:
  for h in [0,20]:
   for j in range(20):
    for s in [1,4,14,16]:
     i=(j+s)%21
     if i<20:I[h+i].add(h+j)
   for i,j in zip([0,3,13,15],[19,16,6,4]):I[h+i].add(20-h+j)
 else:
  for i in range(40):I[i]={(i-k)%40 for k in range(1,5)}
 assert all(len(row)==4 and sum(i in r for r in I)==4 for i,row in enumerate(I))
 return I
f=plt.figure(figsize=(9.4,6.35));a=f.add_axes([0,0,1,1]);a.set_xlim(0,100);a.set_ylim(0,68);a.axis('off')
def txt(x,y,t,sz=12,c=K,ha='center',bold=False):
 a.text(x,y,t,ha=ha,va='center',fontsize=sz,color=c,fontweight='bold' if bold else 'normal')
def box(x,y,w,h,t,c=C):
 a.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0.18,rounding_size=0.85',fc=c,ec='none'));txt(x,y,t,12,'white')
def arrow(x,y,X,Y,c=C,ls='-'):
 a.annotate('',(X,Y),(x,y),arrowprops=dict(arrowstyle='-|>',color=c,lw=1.45,ls=ls,shrinkA=0,shrinkB=0))
txt(1,66,'(a) One decision at dispatcher 8 in A',14,ha='left',bold=True)
for j in range(4):
 y=60-5*j;box(10,y,17,3.85,'Dispatcher '+str(4+j));arrow(19,y,40,55-1.7*j)
txt(30,62.5,'Four status bits',12,C)
box(51,52.5,21,9.3,'Dispatcher 8\nchoose if active',K)
txt(51,63,'Own request bit');arrow(51,61,51,57.7,K)
for i in range(2):
 y=59-13*i;box(90,y,17,6,'Server '+str(i+1),D);arrow(62,54-3*i,81,y,D,'--')
txt(73,52.5,'One job',12,D)
txt(50,41.6,'All dispatchers exchange status once. Each active dispatcher then sends its job to just one server.',12)
a.plot([1,99],[39.5]*2,c='#b9c6cb',lw=.9)
for h,name in enumerate(['(b) A: consecutive peers','(c) B: dispersed peers']):
 I=network(h);X=24.5+51*h
 txt(X,36.6,name,14,bold=True)
 for j in range(40):
  for i in I[j]:
   a.add_patch(Rectangle((X-12+i*.6,33.2-(j+1)*.55),.6,.55,fc=D if j in [8,9] else C,ec='none'))
 a.add_patch(Rectangle((X-12,11.2),24,22,fill=False,ec='#718793',lw=.7))
 for j in [0,19,39]:
  txt(X-11.7+j*.6,34.4,str(j),9);txt(X-13.6,32.925-j*.55,str(j),9)
 a.text(X-16.2,22,'Receiver',rotation=90,ha='center',va='center',color=K)
 txt(X,9.35,'Sender ID',11)
 for j in [8,9]:
  txt(X,6.3-(j-8)*3,'Receiver '+str(j)+' sees  '+', '.join(map(str,sorted(I[j]|{j}))),12,D)
f.savefig('f1.pdf',bbox_inches='tight',pad_inches=.03);plt.close()
rows=list(csv.DictReader(open('check/summary.csv')))
f,ax=plt.subplots(1,2,figsize=(9,3.7),sharey=False)
for a,m in zip(ax,[15,16]):
 r=[i for i in rows if int(i['M'])==m][:8]
 for k,s,c,l in [('better_ms','o-',C,'Ring upper bound'),('class_lower_ms','s--',D,'No double overlap: lower bound')]:
  a.plot(range(1,9),[float(t[k]) for t in r],s,color=c,label=l)
 a.axhline(6.9,color='gray',ls=':',label='6.9 ms')
 a.set(xticks=range(1,9),yticks=[4,6,8,10,12,14],ylim=(3,14.7),xlabel='Reports per direction',ylabel='Excess wait (ms)',title=f'M = {m}')
 a.grid(alpha=.2)
f.legend(*ax[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False)
f.tight_layout(rect=(0,.11,1,1));f.savefig('f2.pdf');plt.close()
f,a=plt.subplots(figsize=(8,3.4))
h=np.arange(1,31)
for l,c,s,y in [('Four reports, ring',C,'o',7.281426+0*h),('Eight reports, no double overlap',D,'s',7.762428-.78125/h)]:
 a.plot(96*h,y,marker=s,ms=3,color=c,label=l)
a.axhline(7.5,color='gray',ls=':');a.set(xlabel='Dispatchers',ylabel='Excess wait bound (ms)',xticks=96*np.array([1,3,6,10,15,20,25,30]))
a.legend(loc='lower right',frameon=False);a.grid(alpha=.2);f.tight_layout();f.savefig('f3.pdf')
