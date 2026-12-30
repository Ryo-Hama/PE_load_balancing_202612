#include <iostream>
#include <cassert>
#include <cstdlib>
using namespace std;
using I=__int128;
using L=long long;
int main(){
 const L h=2000,r=h*h*h*h;
 int lambda[]={270,264,258,256,248,234},target[]={455,450,445,440,430,410};
 cout<<"left_percent,right_percent,lambda_milli,lower_milli,grid_margin_floor_1e9,interpolation_upper_1e9,checks\n";
 for(int j=0;j<6;j++){
  I den=I(r)*r*h*1000000,mn=den;int lam=lambda[j];
  for(int p=600+100*j;p<=700+100*j;p++){
   L q=h-p,w[16],d[16][4];
   for(int a=0;a<16;a++){
    w[a]=1;
    for(int b=0;b<4;b++)w[a]*=(a>>b&1)?p:q;
    for(int b=0;b<4;b++)d[a][b]=(a>>b&1)?w[a]:-w[a]/q*p;
   }
   L M=-r,B[4]={};
   for(int f=0;f<65536;f++){
    if(f){
     int u=__builtin_ctz(f),sgn=((f^(f>>1))>>u&1)?2:-2;
     M+=sgn*w[u];for(int b=0;b<4;b++)B[b]+=sgn*d[u][b];
    }
    I mm=I(M)*M,val=(I(r)*r-mm)*h*1000000+q*(lam*(2000-lam)*mm-target[j]*1000*I(r)*r);
    for(auto b:B)val-=q*(I(b)*b*1000000+2000*lam*I(r)*llabs(b));
    if(val<mn)mn=val;
   }
  }
  // |F''| <= 4096, at step 1/2000, error <= 0.000128
  L lower=(L)(mn/(den/1000000000));
  cout<<30+5*j<<","<<35+5*j<<","<<lam<<","<<target[j]<<","<<lower<<",128000,"<<101*65536<<endl;
  assert(lower>128000);
 }
}
