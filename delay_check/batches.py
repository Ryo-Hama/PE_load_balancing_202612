import numpy as np,csv
rng=np.random.default_rng(20261231)
with open('batches.csv','w') as f:
 w=csv.writer(f);w.writerow(['ratio','layout','M','ideal_ms','ring_excess_ms','static_excess_ms','serial100_ring_ms','static_ms','paired_difference_ms','se_difference'])
 for r in [2.5,2.75,3]:
  for kind in ['halves','alternating','shuffle']:
   hot=np.arange(272)<136
   if kind=='alternating':hot=np.arange(272)%2==0
   if kind=='shuffle':rng.shuffle(hot)
   p=np.where(hot,r,1)*.375/(1+r)
   fixed=np.ones(272,int)
   for c in [hot,~hot]:fixed[np.flatnonzero(c)[::2]]=-1
   signs=np.ones(34,int);signs[np.argsort(hot.reshape(-1,8).sum(1),kind='stable')[::2]]=-1
   out=[]
   for _ in range(80):
    X=rng.random((2500,272))<p
    T=X.sum(1);D=X@fixed
    active=X.reshape(-1,34,8)
    B=((active.sum(2)%2)@signs)
    W=25*(T*T+T%2-2*T)
    out.append(np.stack([T,W,25*(B*B-T%2),25*(D*D-T%2)],axis=1))
   T,W,R,S=np.concatenate(out).T
   z=(R-S)/T.mean();delta=z.mean()
   se=(z-delta*T/T.mean()).std(ddof=1)/np.sqrt(len(z))
   t=T.sum();b=105+W.sum()/t
   w.writerow([r,kind,T.mean(),b,R.sum()/t,S.sum()/t,b+R.sum()/t+19.49696,b+S.sum()/t,delta+19.49696,se])
