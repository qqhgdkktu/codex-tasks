// Exact evaluation of a tensor power on representatives of symmetric coefficients.
// Python checks max row l1 norms so all partial sums fit in signed 128-bit.
#include <cstdint>
#include <vector>
#include <cassert>
#include <algorithm>
using namespace std;
using Wide=__int128;
struct Edge {int j; Wide c;};
extern "C" int power(int64_t* A,int32_t* words,int n,int32_t* lut,int32_t* binom,int32_t* digits,int d,uint64_t* out){
  vector<Edge> options[42];
  for(int i=0;i<42;i++)for(int j=0;j<42;j++)
    if(A[42*i+j])options[i].push_back({j,A[42*i+j]});
  vector<Wide> g(n);vector<int> seen(n,-1),touch;
  for(int i=0;i<n;i++){
    touch.clear();
    auto w=words+5*i;
    for(auto a:options[w[0]])for(auto b:options[w[1]])for(auto c:options[w[2]])for(auto r:options[w[3]])for(auto e:options[w[4]]){
       int z[5]={a.j,b.j,c.j,r.j,e.j};
       sort(z,z+5);
       int h=0;
       for(int l=0;l<5;l++)h+=binom[l*42+z[l]];
       int k=lut[h];
       if(k<0)continue;
       if(k>=n)return -1;
       if(seen[k]!=i){seen[k]=i;touch.push_back(k);}
       g[k]+=a.c*b.c*c.c*r.c*e.c;
    }
    vector<Wide> s(d);
    for(int k:touch){
       for(int p=0;p<d;p++)s[p]+=g[k]*digits[d*k+p];
       g[k]=0;
    }
    for(int p=0;p<d;p++){
       unsigned __int128 v=(unsigned __int128)s[p];
       out[2*(i*d+p)]=(uint64_t)v;
       out[2*(i*d+p)+1]=(uint64_t)(v>>64);
    }
  }
  return 0;
}
