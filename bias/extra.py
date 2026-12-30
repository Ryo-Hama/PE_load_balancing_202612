import random
for n,k in [(40,8),(96,16)]:
 r=random.Random(20261230+n)
 for _ in range(200000):
  h=sorted(r.sample(range(n),k));i=next(i for i in range(k) if (h[i]-h[i-1])%n>=5);last=-10;s=0
  for x in h[i:]+[j+n for j in h[:i]]:
   if x-last>=5:last=x;s+=1
  if s>=(8 if n==40 else 14):print(n,k,*h)
