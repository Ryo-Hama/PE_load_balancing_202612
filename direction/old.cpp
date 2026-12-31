// g++ -std=c++17 -O3 old.cpp -o old && ./old
#include <bits/stdc++.h>
using namespace std;
int n,ob[8],val[512],lo[128],hi[128];
vector<int> occ[512],order;
bool dfs(int pos){
 if(pos==(int)order.size())return true;
 int x=order[pos];
 for(int s:{1,-1}){
  bool ok=true;
  for(int i:occ[x]){lo[i]+=s+1;hi[i]+=s-1;if(lo[i]>1||hi[i]<-1)ok=false;}
  if(ok&&dfs(pos+1))return true;
  for(int i:occ[x]){lo[i]-=s+1;hi[i]-=s-1;}
  if(!pos)break;
 }
 return false;
}
bool possible(){
 for(auto &a:occ)a.clear();order.clear();
 for(int i=1;i<(1<<n);i++){
  hi[i]=__builtin_popcount(i);lo[i]=-hi[i];
  for(int j=0;j<n;j++)if(i>>j&1)occ[64*j+(i&ob[j])].push_back(i);
 }
 for(int i=0;i<512;i++)if(!occ[i].empty())order.push_back(i);
 stable_sort(order.begin(),order.end(),[](int a,int b){return occ[a].size()>occ[b].size();});
 return dfs(0);
}
int main(){
 for(n=1;n<=5;n++){
 int L=1<<(n*(n-1));vector<char> ok(L,0);int tot=0,bad=0,dd=99,ee=99,kk=99;
 for(int g=0;g<L;g++){
  int idx=0,d=0,k=0;bool cov=false;
  for(int i=0;i<n;i++){ob[i]=1<<i;for(int j=0;j<n;j++)if(i!=j && (g>>idx++&1))ob[i]|=1<<j;
  d=max(d,__builtin_popcount(ob[i])-1);
  for(int j=0;j<i;j++){cov|=(ob[i]|ob[j])==(1<<n)-1;k+=__builtin_popcount(ob[i]&ob[j])>=2;}}
  if(!ok[g])ok[g]=possible();
  if(ok[g]){
   for(int b=1;b<L;b<<=1)ok[g|b]=1;
   tot++;dd=min(dd,d);ee=min(ee,__builtin_popcount(g));kk=min(kk,k);
  }else if(cov)bad++;
 }
 cout<<n<<","<<tot<<","<<dd<<","<<ee<<","<<kk<<","<<bad<<endl;
 }
 n=6;
 for(int s:{2,4}){
  for(int i=0;i<n;i++)ob[i]=(1<<i)|(1<<((i+5)%6))|(1<<((i+6-s)%6));
  assert(possible()==(s==2));
 }
}
