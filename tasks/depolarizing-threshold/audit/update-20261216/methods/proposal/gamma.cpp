#include <algorithm>
#include <vector>
#include <cstdio>
#include <cmath>
#include <cassert>
using namespace std;
struct Edge{int dst;double val;};
extern "C" int build(double* G,int* h,int n,int* lut,double* wt,int* rank,int* out,int* col,double* data,int maxnnz){
  vector<Edge> sel[42];
  for(int i=0;i<42;i++)for(int j=0;j<42;j++)
     if(G[42*i+j])sel[i].push_back({j,G[42*i+j]});
  vector<double> s(n);
  vector<int> seen(n,-1),touch;
  int p=0;out[0]=0;
  for(int i=0;i<n;i++){
     touch.clear();
     for(auto a:sel[h[5*i]])for(auto b:sel[h[5*i+1]])for(auto c:sel[h[5*i+2]])for(auto d:sel[h[5*i+3]])for(auto e:sel[h[5*i+4]]){
       int v[]={a.dst,b.dst,c.dst,d.dst,e.dst};
       auto co=[&](int a,int b){int x=v[a],y=v[b];v[a]=min(x,y);v[b]=max(x,y);};
       co(0,3);co(1,4);co(0,2);co(1,3);co(0,1);co(2,4);co(1,2);co(3,4);co(2,3);
       int k=lut[rank[v[0]]+rank[42+v[1]]+rank[84+v[2]]+rank[126+v[3]]+rank[168+v[4]]];
       assert(k>=0 && k<n);
       if(seen[k]!=i){seen[k]=i;touch.push_back(k);}
       s[k]+=a.val*b.val*c.val*d.val*e.val;
     }
     sort(touch.begin(),touch.end());
     for(int k:touch){
        double x=s[k]*wt[i]/wt[k];s[k]=0;
        if(abs(x)>1e-12){
            if(p>=maxnnz)return -1;
            data[p]=x;col[p]=k;p++;
        }
     }
     out[i+1]=p;
  }
  return p;
}
