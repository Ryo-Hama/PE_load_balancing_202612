#include<bits/stdc++.h>
using namespace std;
using I=__int128_t; using L=long long;
struct Row{L H,M,B[4];};
struct Table{vector<Row> f;L v;};
Table T[2][10]; // endpoints and type (2*number of hot observations + cold self)
void build(int n,int j){
 L c=n==40?4:5,d=480*c;I d2=d*d,d4=d2*d2,d8=d4*d4,unit=d8*d2/1000000000;
 assert(unit*1000000000==d8*d2);
 for(int k=0;k<=4;k++){
 L m[2],g[2][4]={},wt[2][16],dw[2][16][4],a[2],b[2],v[2][4];
 for(int e:{0,1}){
  m[e]=-d4;a[e]=(j+e)*c;b[e]=240-j-e;
  for(int x=0;x<16;x++){
   L w=1;for(int h=0;h<4;h++){L r=h<k?a[e]:b[e];w*=(x>>h&1)?r:d-r;v[e][h]=r*(d-r);}
   wt[e][x]=w;for(int h=0;h<4;h++){L r=h<k?a[e]:b[e];dw[e][x][h]=(x>>h&1)?w/r:-w/(d-r);}
  }
  for(int z:{0,1})T[e][2*k+z].f.clear();
 }
 for(int s=0;s<32768;s++){
  if(s){int x=1+__builtin_ctz(s),u=((s^(s>>1))>>(x-1)&1)?2:-2;
   for(int e:{0,1}){m[e]+=u*wt[e][x];for(int h=0;h<4;h++)g[e][h]+=u*dw[e][x][h];}}
  int sg=m[0]+m[1]>=0?1:-1;
  for(int e:{0,1}){
   I R=0;for(int h=0;h<4;h++)R+=I(v[e][h])*g[e][h]*g[e][h];
   for(int z:{0,1}){
    L p=z?b[e]:a[e],V=p*(d-p);auto &t=T[e][2*k+z];
    I H=I(p)*d*(d8-I(m[e])*m[e])-p*p*R;
    assert(H>=0);Row r;r.H=H/unit;r.M=I(2*sg)*V*m[e]*d4/unit-1;
    t.v=(I(V)*d8+unit-1)/unit;
    for(int h=0;h<4;h++)r.B[h]=(I(2)*p*v[e][h]*abs(g[e][h])*d4+unit-1)/unit;
    t.f.push_back(r);
   }
  }
 }
 }
}
L local(int e,int t,int l,const int y[]){
 const auto &a=T[e][t];L best=LLONG_MAX;
 for(auto &r:a.f){
  L u=r.H*1000+r.M*l;
  for(int i=0;i<4;i++)u-=r.B[i]*y[i];
  best=min(best,u);
 }
 return best*1000-a.v*l*l;
}
int main(){
 int n,j,l,m;L slope;ifstream in("lambdas");ofstream out("all.csv");
 out<<"n,j,floor15\n";
 while(in>>n>>j>>l>>m>>slope){
  assert(l>=0&&l<=650&&m>=0&&m<=650);
  build(n,j);int K=n==40?8:16;L bound=LLONG_MAX;
  for(int e:{0,1}){
   L y[2]={LLONG_MAX,LLONG_MAX};
   for(int t=0;t<10;t++){
    int u[4];for(int h=0;h<4;h++)u[h]=h<t/2?l:m;
    y[t%2]=min(y[t%2],local(e,t,t%2?m:l,u)-slope*1000000*(t/2));
   }
   bound=min(bound,y[0]*K+y[1]*(n-K)+slope*1000000*4*K);
  }
  out<<n<<","<<j<<","<<bound<<"\n";
 }
 out.close();
 map<int,set<int>> H;string line;ifstream src("placements.csv");getline(src,line);
 while(getline(src,line)){replace(line.begin(),line.end(),',',' ');istringstream ss(line);int id,x;ss>>id;while(ss>>x)H[id].insert(x);}
 vector<int> E[96];ifstream edges("../matched/edges.csv");getline(edges,line);
 while(getline(edges,line)){replace(line.begin(),line.end(),',',' ');int u,x,y;char g;istringstream(line)>>u>>g>>x>>y;if(u==96&&g=='B')E[y].push_back(x);}
 ifstream mul("multipliers");ofstream ans("selected.csv");ans<<"id,j,floor15\n";
 map<int,vector<int>> lam[120];int id;
 while(mul>>j>>id){
  vector<int>x(96);for(auto &v:x){mul>>v;assert(v>=0&&v<=650);}lam[j][id]=lam[j+1][id]=x;
 }
 for(int i=72;i<102;i++){
  build(96,i);
  for(auto &[key,Lam]:lam[i]){
   auto &hot=H[key];assert(hot.size()==16);L bound=LLONG_MAX;
   for(int e:{0,1}){
    L total=0;
    for(int r=0;r<96;r++){
     int t=0,y[4],z=3;
     for(int x:E[r]){if(hot.count(x))y[t++]=Lam[x];else y[z--]=Lam[x];}
     assert(z==t-1);total+=local(e,2*t+!hot.count(r),Lam[r],y);
    }
    bound=min(total,bound);
   }
   ans<<key<<","<<i<<","<<bound<<"\n";
  }
 }
 return 0;
}
