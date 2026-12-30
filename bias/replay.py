import random
for n,k in [(40,8),(96,16)]:
 r=random.Random(622+n)
 for _ in range(20000):print(n,k,*sorted(r.sample(range(n),k)))
