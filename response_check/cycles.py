"""Synchronous receive budget per decision cycle; one nonadaptive exchange per cycle."""
from compare import exact, F, np, export, math, itertools
results=[];reserves=[]
rng=np.random.default_rng(20261231)
for n,m,k in [(272,51,8),(96,16,5),(96,15,5),(40,4,5)]:
    for r,layout in itertools.product([F(5,2),F(11,4),F(3)],['halves','alternating','shuffle']):
        e,static,base=exact(n,m,k,r,layout,rng)
        if n==272:rng.bit_generator.advance(272*200000)
        for tau,rate,us in itertools.product([1,10,100],[10,100,1000],[50,100,125,250,500,750,1000,2000,5000]):
            period=F(us,1000);slot=F(1024,1000*rate)
            cap=int(period//slot)
            if cap<k-1:continue
            cycles=1
            while (1+cap)**cycles<n//2: cycles+=1
            # rank by minimizing counts per release, central replies charged one extra cycle
            # after last status. Static has no barrier, a conservative baseline.
            B=5+tau*base
            times=dict(local=period+e*tau,static=static*tau,exact=period*cycles,
                all_direct=period*math.ceil(F(n-1,cap)),
                center_bitmap=period*(math.ceil(F(n-1,cap))+1),
                center_unicast=period*2*math.ceil(F(n-1,cap)))
            gain=min(v for key,v in times.items() if key in ('exact','static'))-times['local']
            results.append(dict(N=n,M=m,ratio=r,placement=layout,tau_ms=tau,Mbps=rate,
                    period_us=us,cap=cap,min_exact_cycles=cycles,**{j+'_ms':B+v for j,v in times.items()},
                    margin_ms=gain,local_wins=int(gain>0)))
for use in [7,8,14,24,48,60,97,120,135,136,271]:
    p=1
    while (1+use)**p<136:p+=1
    reserves.append(dict(usable_slots=use,min_exact_cycles=p))
export('cycles',results);export('capacity',reserves)
print(len(results))
