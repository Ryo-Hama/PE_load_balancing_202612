#include<bits/stdc++.h>
using namespace std;
using Z=__int128_t;using L=long long;using V=vector<int>;
using A=array<L,6>;
string P="../limits/";
struct Family{
 vector<A> hull;L var;
 void insert(A a){
  for(size_t z=0;z<min(size_t(24),hull.size());z++){auto &b=hull[z];
   L u=a[0]-b[0];
   for(int i=1;i<6;i++)u+=(a[i]-b[i])*(a[i]<b[i]?650:150);
   if(u>=0)return;
  }
  hull.push_back(a);
  if(hull.size()>1){
   auto norm=[](A&b){return b[0]+380*accumulate(b.begin()+1,b.end(),0LL);};
   if(norm(hull.back())<norm(hull[0]))swap(hull.back(),hull[0]);
  }
 }
 L val(int own,const int*q){
  L best=LONG_MAX;assert(own>=150&&own<=650);
  for(auto&a:hull)best=min(best,a[0]+a[1]*own+a[2]*q[0]+a[3]*q[1]+a[4]*q[2]+a[5]*q[3]);
  return best*1000-var*own*own;
 }
} F[2][10];
void make(int c,int j){
 L d=480*c;Z d6=1;for(int i=0;i<6;i++)d6*=d;
 Z d8=d6*d*d,step=d8*d*d/1000000000;
 for(int t=0;t<=4;t++){
  L W[2][16],p[2][2]={{j*c,240-j},{(j+1)*c,239-j}};
  for(int e:{0,1}){
   for(int z:{0,1})F[e][2*t+z].hull.clear();
   for(int x=0;x<16;x++){L w=1;for(int k=0;k<4;k++){L u=p[e][k>=t];w*=x&(1<<k)?u:d-u;}W[e][x]=w;}
  }
  for(int iter=0;iter<32768;iter++){int mask=iter^16383;
   L m[2]={};int f[16];
   for(int x=0;x<16;x++){f[x]=1-2*((mask>>x)&1);for(int e:{0,1})m[e]+=W[e][x]*f[x];}
   for(int e:{0,1}){
    Z energy=0;L cov[4];
    for(int k=0;k<4;k++){
     L s=p[e][k>=t],g=0;
     for(int x=0;x<16;x++)if(x&(1<<k))g+=(f[x]-f[x^(1<<k)])*(W[e][x]/s);
     cov[k]=abs(g)*s*(d-s);energy+=Z(cov[k])*abs(g);
    }
    for(int z:{0,1}){
     L a=p[e][z],var=a*(d-a);auto &h=F[e][2*t+z];
     h.var=(var*d8+step-1)/step;
     A b{};b[0]=((a*d*(d8-Z(m[e])*m[e])-a*a*energy)/step)*1000;
     b[1]=Z(m[0]+m[1]<0?-2:2)*m[e]*var*(d6/d/d)/step-1;
     for(int i=0;i<4;i++)b[i+2]=-((2*Z(a)*cov[i]*(d6/d/d)+step-1)/step);
     h.insert(b);
    }
   }
  }
 }
}
int main(){
 ifstream Ls(P+"lambdas"),M(P+"multipliers"),Y(P+"extraL"),s(P+"placements.csv");
 int n,j,h,l,id;L z;string line;map<int,V> sets,extra;map<int,map<int,V>> mm;
 ofstream out("ind3.csv");out<<"id,j,value,index\n";
 while(Ls>>n>>j>>h>>l>>z){
  int K=n==40?8:16;make(n/K-1,j);L minimum=LONG_MAX;
  for(int e:{0,1}){
   L sum=4*K*z*1000000;
   for(int b:{0,1}){
    L best=LONG_MAX;int q[4]={l,l,l,l};
    for(int t=0;t<=4;t++){best=min(best,F[e][2*t+b].val(b?l:h,q)-1000000*z*t);if(t<4)q[t]=h;}
    sum+=(b?n-K:K)*best;
   }
   minimum=min(minimum,sum);
  }
  out<<n<<","<<j<<","<<minimum<<",0"<<endl;
 }
 getline(s,line);while(getline(s,line)){line[line.find(',')]=' ';istringstream in(line);in>>id;V a(96);while(in>>h)a[h]=1;sets[id]=a;}
 while(M>>j>>id){V u(96);for(int&v:u)M>>v;mm[j][id]=mm[j+1][id]=u;}
 while(Y>>id){V u(96);for(int&v:u)Y>>v;extra[id]=u;}
 for(id=20000;id<40000;id++){V a(96);for(int r=0;r<16;r++){cin>>h;a[h]=1;}assert(accumulate(a.begin(),a.end(),0)==16);sets[id]=a;}
 int G[96][4];for(int i=0;i<96;i++){int r=0;for(int u:{1,4,9,11})G[i][r++]=((i+48-u)%48)+48*((i/48)^(u==11&&i%48==0));}
 for(j=72;j<102;j++){
  make(5,j);map<array<int,6>,pair<L,L>> cache;
  auto evaluate=[&](V&a,V&u){
   L x=0,y=0;
   for(int i=0;i<96;i++){
    array<int,6> key{};int left=0,right=3;
    for(int k:G[i])key[a[k]?left++:right--]=u[k];
    key[4]=u[i];key[5]=2*left+1-a[i];
    auto [it,newrow]=cache.try_emplace(key);
    if(newrow)it->second={F[0][key[5]].val(u[i],key.data()),F[1][key[5]].val(u[i],key.data())};
    x+=it->second.first;y+=it->second.second;
   }
   return min(x,y);
  };
  for(auto&[i,u]:mm[j])out<<i<<","<<j<<","<<evaluate(sets.at(i),u)<<",0"<<endl;
  if(j>=90)continue;
  pair<L,int> least={LONG_MAX,0};
  for(int i=20000;i<40000;i++){
   V &a=sets.at(i),u(96);int w[]={410,440,340,375,290,310,240,250,220,220};
   for(int k=0;k<96;k++){int t=1-a[k];for(int o:G[k])t+=2*a[o];u[k]=(385*(89-j)+w[t]*(j-40)+24)/49;}
   L v=evaluate(a,u);
   if(j>=85&&v<=4211000000000000LL&&extra.count(i))v=max(v,evaluate(a,extra.at(i)));
   least=min(least,{v,i});
  }
  out<<"0,"<<j<<","<<least.first<<","<<least.second<<endl;
 }
}
