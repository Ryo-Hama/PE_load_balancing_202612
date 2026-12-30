#include<bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int trials=atoi(argv[1]),n,k,t,id;mt19937 rng(34);
 vector<int> rows[100][100];string r;ifstream edges("../matched/edges.csv");getline(edges,r);
 while(getline(edges,r)){replace(r.begin(),r.end(),',',' ');int u,s,v;char g;istringstream(r)>>u>>g>>s>>v;if(g=='B') rows[u][v].push_back(s);}
 while(cin>>n>>k>>t>>id){
 double a=t/1000.,b=k*(.5-a)/(n-k);vector<double> p(n,b);
 for(int j=0,i;j<k;j++){cin>>i;p[i]=a;}
 int in[96][5];double d[96][5][16],w[96][16];
 for(int i=0;i<n;i++){
  sort(rows[n][i].begin(),rows[n][i].end());in[i][4]=i;for(int j=0;j<4;j++)in[i][j]=rows[n][i][j];
  for(int x=0;x<16;x++){
   double z=p[i];for(int j=0;j<4;j++)z*=x>>j&1?p[in[i][j]]:1-p[in[i][j]];
   w[i][x]=z;
   for(int j=0;j<5;j++){double y=p[in[i][j]];d[i][j][x]=z*((j==4||((x>>j)&1))?1/y:-1/(1-y));}
  }
 }
 vector<int> order(n),save; iota(order.begin(),order.end(),0);double best=1e9;
 for(int run=0;run<trials;run++){
  double mu=0,m[96]={},s[96]={},v[96][5]={};vector<int> f(n,-1);
  auto change=[&](int i,int mask){
   mu-=m[i];m[i]=0;for(int j=0;j<5;j++){s[in[i][j]]-=v[i][j];v[i][j]=0;}
   for(int x=0;x<16;x++){
    int l=mask>>x&1?1:-1;m[i]+=l*w[i][x];
    for(int j=0;j<5;j++)v[i][j]+=l*d[i][j][x];
   }
   f[i]=mask;mu+=m[i];for(int j=0;j<5;j++)s[in[i][j]]+=v[i][j];
  };
  for(int i=0;i<n;i++)change(i,run%2?rng()%65536:rng()%2*65535);
  for(int h=0;h<30;h++){
   shuffle(order.begin(),order.end(),rng);bool diff=false;
   for(int i:order){
    double base=mu-m[i];double y[5];for(int j=0;j<5;j++){int r=in[i][j];y[j]=s[r]-v[i][j];base-=y[j]*p[r];}
    int mask=0;for(int x=0;x<16;x++){
     double z=base+y[4];for(int j=0;j<4;j++)if(x>>j&1)z+=y[j];
     if(z<-1e-12||(abs(z)<=1e-12&&(f[i]>>x&1)))mask|=1<<x;
    }
    if(mask!=f[i]){change(i,mask);diff=true;}
   }if(!diff)break;
  }
  double J=mu*mu;
  for(int i=0;i<n;i++){
   J+=p[i]-m[i]*m[i]+p[i]*(1-p[i])*s[i]*s[i];
   for(int j=0;j<5;j++){double y=p[in[i][j]];J-=y*(1-y)*v[i][j]*v[i][j];}
  }
  if(J<best){best=J;save=f;}
 }
 cout<<n<<" "<<t<<" "<<id<<" "<<setprecision(12)<<best;for(int z:save)cout<<" "<<z;cout<<endl;
 }}
