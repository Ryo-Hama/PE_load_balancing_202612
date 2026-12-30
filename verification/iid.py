import numpy as np
import csv
from check import graph,upper,F
def scan():
 x=np.arange(16)[:,None]>>np.arange(4)&1
 t=x.sum(axis=1)
 signs=1.-2*(np.arange(32768)[:,None]>>np.arange(16)&1)
 with open('iid.csv','w') as f:
  w=csv.writer(f);w.writerow('N p A_upper B_relaxed_lower B_upper max_possible_B_gain_pct'.split())
  for n in (40,96):
   A,B=graph(n);h=n//2
   for j in (4,8,10,15,20,25,30,35,40,45,50,60,70,80,90,100,120,150,200):
    p=j/1000;q=1-p;weights=p**t*q**(4-t)
    m=signs@weights;b=signs@(weights[:,None]*(x-p)/q)
    r=(1-m*m)/q-(b*b).sum(axis=1)
    s=abs(m)-abs(b).sum(axis=1)
    lo=max((r+2*l*s).min()-l*l for l in np.arange(0,1.0001,.002))*n*p*q
    # A: same-half rule, optional number of predecessors
    u=min(float(upperA(A,k,F(j,1000))) for k in range(1,5))
    u=min(u,n*(1-(1-2*p)**8)/16)
    w.writerow([n,p,u,lo,float(upper(B,F(j,1000))),100*(1-lo/u)])
def upperA(A,k,p):
 n=len(A);h=n//2;q=1-p
 m=[2*q**min(i,k)-1 for i in range(h)]
 # adjacent pair j<i: if j active then i flips, regardless of other inputs
 return 2*(h*p-p*p*sum(x*x for x in m)-2*p*p*sum(m[j]*(1+m[i]) for i in range(h) for j in range(max(0,i-k),i)))
if __name__=='__main__':scan()
