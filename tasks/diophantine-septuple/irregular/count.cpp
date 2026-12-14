#include <gmp.h>
#include <cstdio>
#include <vector>
#include <cmath>
#include <numeric>
#include <unordered_map>
using Int=__int128;
struct Legs {int m,n,c;};
long long N2=0,N3=0;
int main(){
std::unordered_map<int,std::vector<Legs>> bucket;
int n2=0,n3=0;
for(int n=2;n<10000;n++){
 for(int m=1;m<n;m++){
   int c2=n*n+m*m; if(c2>10000*10000) break;
   int c=std::sqrt(c2); if(c*c!=c2 || std::gcd(m,n)!=1) continue;
   n2+=(c<=5000);n3++;
   std::vector<int> div={1}; int b=m*n;
   for(int l=2;b>=l;l++){
     if(l*l>b) l=b;
     if(b%l==0){
      int count=div.size();
      for(int k=0;k<count;k++)div.push_back(div[k]*l);
      do b/=l;while (b%l==0);
     }
   }
   for(int d:div)bucket[d].push_back({m,n,c});
 }
}
std::printf("legs %d %d\n",n2,n3);
const int bound=20000;
std::vector<int> core(bound+1);
for(int x=1;x<=bound;x++){
 int y=x,r=1;
 for(int f=2;f*f<=y;f++){
   int e=0;
   while(y%f==0){y/=f;e^=1;}
   if(e)r*=f;
 }
 core[x]=r*y;
}
mpz_t z;mpz_init(z);bool sq[64]={};for(int m=0;m<64;m++)sq[(m*m)%64]=true;
for(int i=2;i<=10000;i++){
 for(int j=1;j<i;j++){
   if(std::gcd(i,j)!=1)continue;
   int a=core[i-j],b=core[i+j],g=std::gcd(a,b),key=(a/g)*(b/g);
   auto row=bucket.find(key);if(row==bucket.end())continue;
   for(auto legs:row->second){
     const auto [m,n,c]=legs;
     N3+=2; if(i<=7000&&c<=5000)N2+=2;
     for(int rev=0;rev<2;rev++){
       int u=rev?i:j,v=rev?j:i;
       long long d=(long long)u*u-v*v;
       Int den=(Int)v*v*m*n, num=(Int)c*c*u;
       Int A=den*den+num*num*d;
       if(d<0)A=-A;
       if(A<=0)continue;
       unsigned int y=((unsigned long long)A*(unsigned long long)std::abs(d))&63;
       if(!sq[y])continue;
       mpz_import(z,1,1,sizeof(A),0,0,&A);mpz_mul_ui(z,z,std::abs(d));
       if(mpz_perfect_square_p(z)) std::printf("%d %d %d %d %d\n",m,n,c,u,v);
     }
   }
 }
}
std::printf("counts %lld %lld\n",N2,N3);
}
