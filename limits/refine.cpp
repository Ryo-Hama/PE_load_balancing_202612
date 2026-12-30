#define main other
#include "bound.cpp"
#undef main
int main(){
 vector<array<int,96>> inputs;int n,k,i;
 while(cin>>n>>k){
  array<int,96> a{};while(k--){cin>>i;a[i]=1;}
  if(n==96) inputs.push_back(a);
 }
 assert(inputs.size()==20000);
 vector<int>E[96];string line;ifstream edges("../matched/edges.csv");getline(edges,line);
 while(getline(edges,line)){replace(line.begin(),line.end(),',',' ');int u,x,y;char g;istringstream(line)>>u>>g>>x>>y;if(u==96&&g=='B')E[y].push_back(x);}
 map<int,array<int,96>> Ls;
 ifstream in("extraL");while(in>>i)for(int &v:Ls[i]){in>>v;assert(v>=150&&v<=650);}
 for(int j=89;j>=85;j--){
  build(96,j);int w[]={410,440,340,375,290,310,240,250,220,220};
  for(int &r:w)r=round(385+(r-385)*(j-40)/49.);
  if(false) for(int e:{0,1})for(auto &a:T[e]){
   auto score=[&](const Row&r){return r.H*1000+r.M*w[&a-T[e]];};
   vector<Row> use;
   for(auto &r:a.f){
    bool discard=false;
    for(auto &q:use){
     L diff=score(r)-score(q);
     for(int h=0;h<4;h++)diff+=(q.B[h]-r.B[h])*(q.B[h]<r.B[h]?500:150);
     if(diff>=0){discard=true;break;}
    }
    if(!discard)use.push_back(r);
   }
   a.f.swap(use);
  }
  map<array<int,5>,array<L,2>>cache;int fail=0;L low=LLONG_MAX;int idx=20000;
  ifstream old("s"+to_string(j));ofstream out("r"+to_string(j));
  for(auto &a:inputs){
   int t[96];for(int i=0;i<96;i++){t[i]=1-a[i];for(int u:E[i])t[i]+=2*a[u];}
   int id;L before;old>>id>>before;assert(id==idx);
   if(before>4211000000000000LL||!Ls.count(id)){out<<idx++<<" "<<before<<"\n";continue;}
   auto &x=Ls.at(id);
   L s[2]={};
   for(int i=0;i<96;i++){
    int y[4],l=0,h=3;
    for(int u:E[i])y[a[u]?l++:h--]=x[u];
    for(int e:{0,1})s[e]+=local(e,t[i],x[i],y);
   }
   L val=max(before,min(s[0],s[1]));out<<idx++<<" "<<val<<"\n";low=min(low,val);if(val<4211000000000000LL)fail++;
  }
  cout<<j<<" "<<low<<" "<<fail<<endl;
 }
}
