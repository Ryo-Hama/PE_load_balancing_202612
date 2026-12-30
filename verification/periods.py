from check import *
def schedule(n):
 if n==40:return [[(i+5,i),(i+15,i+10)] for i in range(5)]
 return [[(i,(i+11)%48) for i in group] for group in [(0,6,22,28),(2,8,26,32),(4,24,30,46),(10,16,34,40),(12,18,36,42),(14,20,38,44)]]
def cases():
 with open('rotation.csv','w') as f,open('bounds.csv','w') as g:
  w=csv.writer(f);w.writerow('N phase sender recipient'.split())
  out=csv.writer(g);out.writerow('N background hot mean_p expected_count better upper lower min_gain_percent wait_diff wait_gain_percent'.split())
  for n in [40,96]:
   A,B=graph(n);seen=[]
   for t,pairs in enumerate(schedule(n)):
    H=set()
    for a in [0,n//2]:
     for i,j in pairs:
      assert i+a in B[j+a]
      H.update([i+a,j+a]);seen.extend([i+a,j+a]);w.writerow([n,t,i+a,j+a])
    assert all(len(x&H)<=1 for x in A)
    assert len(H)==n//len(schedule(n))
   assert sorted(seen)==list(range(n))
   k=len(H);m=n-k
   for a in [F(2,5),F(1,2)]:
    for i in [0,1,5,10,15,20,25,30,40,50,100,200,300,350,400,450,500]:
     b=F(i,1000)
     T=k*a+m*b;V=k*a*(1-a)+m*b*(1-b)
     r=2*a*(1-a);L=k*a*(1-a);U=k*r*(1-r)/2+m*b*(1-b)
     name='B'
     if b>=F(3,10):
      name='A'
      L=F(44,400)*2*T
      U=F(n,16)
     out.writerow([n,float(b),float(a),float(T/n),float(T),name if L>U else '?',float(U),float(L),float(100*(1-U/L)),float((L-U)/4),float(100*(L-U)/(T*T+V-2*T+L))])
if __name__=='__main__':cases()
