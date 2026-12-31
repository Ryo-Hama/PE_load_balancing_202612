from independent import *
def sweep(y,j,d,W):
 if len(y)==4:return arc(y,j,d,W)
 a,b,c=[((1+(k>0))*z[j]*W//(comb(6,j)*d**6)).astype('int64') for k,z in enumerate(y)]
 return np.diag(a)[None,None,:]+b[None,:,:]+c[:,None,:]
def auditpoint():
 for z in csv.DictReader(open('../direction/point.csv')):
  n=int(z['N']);m=n//2;p=Q(z['p']);d=p.denominator;u=p.numerator;t=60*d**6
  o=(1-(1-2*p)**n)/2
  def get(h):
   x=arrays([(u,u)],d,h)
   c=sweep(x[0],0,d,t)
   def f(a):
    v=np.zeros(c.shape[1:],dtype='int64')
    for _ in range(110):
     q=(c-a+v[None,...]).min(-1)
     if (q>=v).all():return True
     v=np.minimum(q,v)
    return False
   l=0;r=2000000
   while r>l+1:
    j=(l+r)//2
    if f(t*j//10**7):l=j
    else:r=j
   def ev(r):return val(x*len(r),r,0,d)
   return Q(n*(t*l//10**7),t),ev,f
  la,a,_=get((0,-1,-2));lb,b,test=get((0,-1,2))
  ua=min(a(r+[15-x for x in r]) for r in [[0,3]+[6]*(m-2),[0,3,6]+[2,2,6,6]*((m-4)//4)+[6],[0,3,6]*(m//3)+[6]*(m%3)])
  if n!=40:
   ub=b([2,11,8,15,13,4,7,0]*(n//8));assert (ub*t/n).denominator==1 and test(int(ub*t/n));lb=ub
  else:
   r=([7,1,3,7,7,7,5]*n)[:m];ub=b(r+[15-x for x in r])
  # dense first/last/interior-parity model
  a0=[(i+(-1)**i*j+(-1)**j*k,(p if i else 1-p)*(p if k else 1-p)*(1+(-1)**j*(1-2*p)**(m-2))/2) for i,j,k in it.product(range(2),repeat=3)]
  zz=sum((i-j)**2*w*v for i,w in a0 for j,v in a0)
  base=105+Q(256,12500)+25*(n*n*p*p-n*p-n*p*p+o)/(n*p)
  va,vb,vc,vd,ve=[25*(j-o)/(n*p) for j in (ua,lb,ub,la,zz)]
  for h,q in zip(list(z.values())[3:],[va,vb,vc,vb-va,vc-vd,va+base,vb+base,100*(vb-va)/(vb+base),ve],strict=True):assert abs(Q(h)-q)<Q(1,10**11)
  print('point',n,p,'OK')
def low():
 for plan in ('HLHL','HHLL'):
  n=96;m=8
  p=[(20*m,21*m) if plan[i//24]=='H' else (8*m,7*m) for i in range(n)]
  for offs in [(0,-1,-2),(0,-1,2)]:
   mat=arrays(p,14*n,offs);L=[]
   for j in range(7):
    memo={};path=[]
    for y in mat:
     key=tuple(map(id,y))
     if key not in memo:memo[key]=sweep(y,j,14*n,S)
     path.append(memo[key])
    v=np.zeros(path[0].shape[1:],dtype='int64');best=-10**18
    for k in range(4):
     old=v
     for c in path:v=(c+v[...,None]).min(0)
     best=max(best,int((v-old).min()))
    L.append(Q(best,S))
   print(plan,offs,'lower',float(25*(min(L)-Q(1,2))/m))
auditpoint();low()
