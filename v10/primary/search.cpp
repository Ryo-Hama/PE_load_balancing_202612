#include <iostream>
#include <algorithm>
using namespace std;
typedef unsigned long long B;
int a[12]={0},n=96;
bool go(int k,B seen,int step){
 if(k==10){for(int i=0;i<10;i++)cout<<a[i]<<" ";cout<<endl;return true;}
 for(int i=a[k-1]+step;i<=96-(10-k)*step;i++){
  B mask=seen;
  int j=0;
  for(;j<k;j++){int v=i-a[j];v=min(v,96-v); if(v==48||mask>>v&1)break;mask|=1ULL<<v;}
  if(j!=k)continue;
  a[k]=i;if(go(k+1,mask,step))return true;
 }
 return false;
}
int main(){for(int t=1;t<=3;t++){a[1]=t;if(go(2,1ULL<<t,t))return 0;}cout<<"none"<<endl;}
