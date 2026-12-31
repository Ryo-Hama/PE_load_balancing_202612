"""Python 3 + NumPy (only to reconstruct the fixed random placements)."""
import csv,itertools,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent

def export(name,rows):
    with (root/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        for row in rows:w.writerow({k:format(float(v),'.10f') if isinstance(v,F) else v for k,v in row.items()})

def exact(n,m,k,r,layout,rng):
    hot=np.arange(n)<n//2
    if layout=='alternating':hot=np.arange(n)%2==0
    if layout=='shuffle':rng.shuffle(hot)
    a=F(2*m,n)*r/(1+r);b=a/r
    p=[a if x else b for x in hot]
    def odd(ps):
        u=0
        for x in ps:u=u*(1-x)+(1-u)*x
        return u
    jf=odd(p)
    u=sorted(odd(p[i:min(i+k,end)]) for end in ([24,48,72,96] if n==96 else [n]) for i in range(end-(24 if n==96 else n),end,k))
    # DP for signed block imbalance, independent check by moments
    law={0:F(1)}
    for i,z in enumerate(u):
        out={}
        for d,v in law.items():
            for h,q in [(d,1-z),(d+(-1)**i,z)]:out[h]=out.get(h,0)+q*v
        law=out
    j=sum(d*d*v for d,v in law.items())
    assert sum(law.values())==1 and j==sum(z*(1-z) for z in u)+(sum(u[::2])-sum(u[1::2]))**2
    js=sum(x*(1-x) for x in p)
    return (j-jf)/(4*m),(js-jf)/(4*m),1+(m*m-2*m+js+jf)/(4*m)

def structural(n):
    # Each half computes inclusive prefix sets by one-port doubling.
    g=(n+1)//2; R=(g-1).bit_length()
    for size in [g,n-g]:
        s=[{i} for i in range(size)]
        for r in range(R):
            h=1<<r
            s=[t if i<h else t|s[i-h] for i,t in enumerate(s)]
        assert all(t==set(range(i+1)) for i,t in enumerate(s))
    assert n<=2*2**R and (R==0 or n>2*2**(R-1))
    return g-1,R

def check():
    for n in range(2,15):
        g=(n+1)//2;structural(n)
        for x in itertools.product((0,1),repeat=n):
            d=sum(z*(-1)**sum(x[:i]) if i<g else -z*(-1)**sum(x[g:i]) for i,z in enumerate(x))
            assert d*d==sum(x)%2
    # Finitely check impossibility via full mixed difference for every possible pair of supports.
    for n in range(3,11):
        d=(n+1)//2-2
        supports=list(map(set,itertools.combinations(range(n),d+1)))
        assert all(len(i|j)<n for i in supports for j in supports)
        assert sum((-1)**(n-i)*math.comb(n,i)*(i%2) for i in range(n+1))==(-2)**(n-1)
check()
rng=np.random.default_rng(20261231)
rows=[];xrows=[];crit=[];wrows=[]
for n,m,k in [(272,51,8),(96,16,5),(96,15,5),(40,4,5)]:
    d,R=structural(n)
    for r,layout in itertools.product([F(5,2),F(11,4),F(3)],['halves','alternating','shuffle']):
        e,static,base=exact(n,m,k,r,layout,rng)
        if n==272:
            rng.bit_generator.advance(272*200000)
            assert F(3846,1000)<100*e<F(3922,1000)
        # for 96, v13 quarter blocks; sort signs by odd probabilities
        label=dict(N=n,M=m,ratio=r,placement=layout)
        xrows.append(dict(**label,block_max=k,excess100=100*e,static100=100*static,common100=5+100*base,
                          serial_minus_static100=100*(e-static)+F(1024*n*(k-1),100000)))
        for tau,rate in itertools.product([1,10,100],[10,100,1000]):
            U=F(1024,1000*rate);B=5+base*tau;E=e*tau;L=(k-1)*U+E
            modes={'local':L,'static':static*tau,'central_review':(2*n-1)*U,'central_embedded':(2*n-2)*U,
                   'central_bitmap':n*U,'all_direct':(n-1)*U,'two_halves':d*U,'prefix':R*U,
                   'all_multiround':(n-1).bit_length()*U}
            rows.append(dict(**label,tau_ms=tau,Mbps=rate,**{name+'_ms':B+q for name,q in modes.items()}))
            crit.append(dict(**label,tau_ms=tau,Mbps=rate,
                 **{name+'_minus_local_ms':q-L for name,q in modes.items() if name!='local'},
                 prefix_barrier_break_even_ms=(L-R*U)/(R-1),
                 all_receive_per_extra_us=1000*(L-(n-1)*U)/(n-k),
                 half_receive_per_extra_us=1000*(L-d*U)/(d-k+1)))
            if n==272 and rate==100 and tau==100:
                for window in (F('0.1'),F('1'),F('2'),F('3'),F('6')):
                    for barrier in [F(0),F('0.1'),F('0.6')]:
                        times={'local':7*U,'prefix':8*U+7*barrier,'two_halves':135*U,'all':271*U,'central_bitmap':272*U+barrier,'central':542*U+barrier}
                        wrows.append(dict(**label,window_ms=window,barrier_ms=barrier,**{name:int(v<=window) for name,v in times.items()}))
export('response',rows);export('differences',crit);export('placements',xrows);export('window',wrows)
# Rational uniform certificate for N=272, including strict rounded bounds
low=F(25,51)*(F(34,4)*(1-((F(13,16))**16+F(7,16)**16)/2)-F(1,2))
high=F(25,51)*(F(34,4)-(1-F(5,8)**272)/2)
assert low>F('3.846') and high<F('3.922')
for extra in [535,536,265,264,128,1,2]:
    print(extra,float(extra*F('1.024')/high),float(extra*F('1.024')/low))
print(len(rows),len(wrows),float(low),float(high))
