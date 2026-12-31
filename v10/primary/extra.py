from certify import *
with open('extra.csv','w') as f:
 out=csv.writer(f);out.writerow('d L_per_source U_per_source min_gap_ms'.split())
 for d in range(6,10):
  L=min(bound(40,4,d,i,26000,29500) for i in range(2))/40
  U=F(1,4*(d+1))
  assert L>U
  out.writerow([d,L,U,(L-U)*250]);print(d,float(L),float(U),float((L-U)*250),flush=True)
