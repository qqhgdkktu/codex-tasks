#include <cstdio>
#include <vector>
#include <cassert>
using namespace std;
using Z=long long;
int main() {
  int p,a,b,q,x0;
  while(scanf("%d%d%d%d%d",&p,&a,&b,&q,&x0)==5){
    vector<unsigned char> square(p);
    vector<int> inv(p),dbl(p+1);
    inv[1]=1;
    for(int i=2;i<p;i++)inv[i]=p-Z(p/i)*inv[p%i]%p;
    for(int i=0;i<=(p-1)/2;i++)square[Z(i)*i%p]=1;
    auto eval=[&](int x){return Z(x)*((Z(x)*(x+a)+b)%p)%p;};
    auto bit=[&](Z u){u=(u%p+p)%p;assert(u);return 1-square[u];};
    dbl[p]=p; // sentinel for infinity
    int n=1;
    // Forward tangent slope formula on every affine abscissa.
    for(int x=0;x<p;x++){
      Z f=eval(x);
      if(!square[f]){dbl[x]=-1;continue;}
      n+=1+(f!=0);
      if(!f){dbl[x]=p;continue;}
      Z d=(Z(x)*(3*x+2*a)+b)%p;
      dbl[x]=(d*d%p*inv[4*f%p]+3*p-2*x-a)%p;
    }
    assert(x0 && dbl[x0]>=0 && dbl[x0]<p);
    if(q>=0) assert(q && !eval(q));
    int sig[10],cnt[10];
    for(int j=0;j<10;j++){sig[j]=1;cnt[j]=1;} // infinity
    for(int x=0;x<p;x++){
      if(dbl[x]<0)continue;
      int h=bit(x?x:b);
      if(q>=0) h+=2*bit(x==q ? Z(q)*(2*q+a) : x-q);
      int y=x;
      for(int j=0;j<10;j++){
        y=dbl[y];assert(y>=0);
        if(y==p||y==dbl[x0]){sig[j]|=1<<h;cnt[j]+=1+(dbl[x]!=p);}
      }
    }
    printf("%d %d",p,n);
    for(int j=0;j<10;j++)printf(" %d",sig[j]);
    for(int j=0;j<10;j++)printf(" %d",cnt[j]);
    puts("");
  }
}
