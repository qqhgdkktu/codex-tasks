#include "matrix.h"
#include <cfenv>
#include <limits>
using Tri=array<Node,3>;
double dot(Node x,Node y){return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];}
Node mid(Node x, Node y){for(int i=0;i<3;i++)x[i]=(x[i]+y[i])/2;return x;}
Node unit(Node x){double d=sqrt(dot(x,x));for(auto& u:x)u/=d;return x;}
Tri sub(Tri q,int k){
  Node a=q[k%3],b=q[(k+1)%3],c=q[(k+2)%3];
  return {k==3?mid(b,c):a,mid(a,b),mid(a,c)};
}
struct Check{
  Work W;
  Node R[6],c;
  long long cost=0,leaves=0,highest=0,half=0;
  uint64_t mass=0;
  void nodes(Tri T){
    c={};
    for(int i=0;i<3;i++){
      R[i+3]=unit(T[i]);
      for(int k=0;k<3;k++)c[k]+=R[i+3][k];
    }
    c=unit(c);
    for(int i=0;i<3;i++){
      double d=dot(c,T[i]);
      for(int k=0;k<3;k++)R[i][k]=T[i][k]/d;
    }
  }
  bool attempt(const Tet& t,P x,int s,int q,int mode,bool single){
      Frame f;
      gr.set(f,gr.rho(gr.input(x,x,c)),mode);
      auto test=[&](int i,int j){
        for(int k=0;k<6;k++){
          ++cost;
          if(!W.test(f,gr.input(t[i],t[j],R[k]),mode))return false;
        }
        return true;
      };
      if(!test(s,q))return false;
      if(single)return true;
      for(int loop=0;loop<2;loop++)for(int i=0;i<4;i++)for(int j=0;j<=i;j++)
        if((i==j)==loop && !(i==s&&j==q) && !test(i,j))return false;
      return true;
  }
  long long parts=0;
  bool visit(const Tet& t,const Tri& g,int depth){
    nodes(g);
    double mg=-1;int left=-1,right=-1;
    for(int i=1;i<3;i++)for(int j=0;j<i;j++){
      double z=2.-2*dot(R[3+i],R[3+j]);
      if(z>mg){mg=z;left=i;right=j;}
    }
    if(depth>47)throw runtime_error("uncovered");
    double mx=-1;int s=-1,q=-1;
    P x={};
    for(int i=0;i<4;i++){
      for(int h=0;h<4;h++)x[h]+=t[i][h]*.25;
      for(int j=0;j<i;j++){
        double z=dist(t[i],t[j]);
        if(z>mx){mx=z;s=i;q=j;}
      }
    }
    if(mx<.22 && mg<.3){
      bool done=attempt(t,x,s,q,0,false);
      if(done||attempt(t,x,s,q,1,false)){
        ++leaves;half+=!done;if(leaves%500==0)cerr<<"leaves "<<leaves<<" cost "<<cost<<" depth "<<highest<<" time "<<chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count()<<endl;mass+=uint64_t(1)<<(48-depth);highest=max(depth,(int)highest);return true;
      }
    }
    ++parts;
    if(.23*mg>mx){
      Node y=mid(g[left],g[right]);
      for(int h:{left,right}){Tri w=g;w[h]=y;visit(t,w,depth+1);}
      return true;
    }
    P mid;for(int k=0;k<4;k++)mid[k]=(t[s][k]+t[q][k])*.5;
    for(int h:{s,q}){Tet w=t;w[h]=mid;if(!visit(w,g,depth+1))return false;}
    return true;
  }
};
auto t0=chrono::steady_clock::now();
double now(){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}
int main(int argc,char**argv){
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 require(fegetround()==FE_TONEAREST && argc>1,"rounding or arguments");
 for(int h=1;h<argc;h++){
    Tri t={Node{1,0,0},Node{0,1,0},Node{0,0,1}};
    string z=argv[h];
    for(auto i:z){require(i>='0'&&i<='3',"bad index");t=sub(t,i-'0');}
    Check c;c.visit(start,t,0);
    require(c.mass==(1ULL<<48)&&c.parts+1==c.leaves,"incomplete");
    cout<<z<<" PASS "<<c.leaves<<" half "<<c.half<<" checks "<<c.cost<<" depth "<<c.highest<<" time "<<now()<<endl;
 }
}
